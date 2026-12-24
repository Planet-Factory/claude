'''Moving a running model onto a different grid: more (or fewer) pixels,
and/or a different number of layers.

The main use is a cheap 'spin-up': a model started from rest takes 2-3
months of model time for its lower atmosphere to settle into a steady
climate. That takes ~2 minutes at 150 pixels, but about an hour at 2,400. So
run at low resolution until the climate has settled, then move onto the
high-resolution grid and carry on from there:

    atmosphere = grid.build_atmosphere(150)
    ... run for 60 days ...
    atmosphere = regrid.change_resolution(atmosphere, 2400)
    ... carry on (the model time and the sun's position carry over) ...

Each variable is interpolated from the old pixel (or boundary) positions to
the new ones. A smooth low-resolution state has no weather systems in it;
at high resolution they grow from small disturbances, so a little random
noise is added to the temperature to start them off.

On a planet with terrain, the new grid's terrain is sampled afresh from the
height map (given as terrain, the [terrain] settings), as its pixels see more
(or less) detail than the old ones; the surface pressure is moved across as
the pressure at sea level, then brought up to the new ground, so the air
stays in balance over it. Without terrain settings, the old grid's terrain is
interpolated like everything else.'''
import numpy as np
from scipy.interpolate import RBFInterpolator

from convection import convective_adjustment
from dynamics import update_density, update_geopotential
import claude_constants as constants
from grid import PIXEL_FIELDS, build_atmosphere, set_radiation
from moisture import BUCKET_CAPACITY

# variables of the terrain, which come from the height map (if there is one)
# rather than from the old grid
TERRAIN_FIELDS = ('surface_height', 'land_fraction', 'ground_heat_capacity')

# number of nearby points each interpolated value is calculated from
INTERPOLATION_NEIGHBOURS = 30


def change_resolution(atmosphere, n_points, n_levels=None, extra_points=None, seed_noise=0.1, random_seed=0,
                      terrain=None, terrain_points=0, settings_folder=None, level_spacing=None):
    '''a new atmosphere with n_points pixels (plus any extra_points, as in
    build_atmosphere) and n_levels layers (by default, the same as now),
    holding the state of the given atmosphere. With terrain (the [terrain]
    settings), the new grid's terrain comes from the height map, with
    terrain_points extra pixels placed for it (see grid.build_atmosphere).

    seed_noise: size (standard deviation, K) of the random noise added to
    the air temperature, to start weather systems off at the new resolution.
    0 for none.'''

    # (the same layers as now, unless others are asked for: n_levels, spaced
    # as level_spacing or grid.LEVEL_SPACING)
    if n_levels is None and level_spacing is None:
        level_spacing = list(atmosphere.interfaces[1:-1])
    if n_levels is None:
        n_levels = atmosphere.n_levels
    new = build_atmosphere(n_points, gradient_method=atmosphere.recipe['gradient_method'],
                           n_levels=n_levels, extra_points=extra_points, terrain=terrain,
                           terrain_points=terrain_points, settings_folder=settings_folder,
                           level_spacing=level_spacing)

    old_pixels, new_pixels = np.array(atmosphere.cartesian_coords), np.array(new.cartesian_coords)
    old_boundaries = np.array(atmosphere.cartesian_coords_boundaries)
    new_boundaries = np.array(new.cartesian_coords_boundaries)

    # every pixel variable: across to the new pixels, then (for variables
    # that vary with height) onto the new layers
    for name, (shape, _) in PIXEL_FIELDS.items():
        if terrain is not None and name in TERRAIN_FIELDS:
            continue
        old_values = getattr(atmosphere.pixel_fields, name)
        if name == 'surface_pressure':
            # as the pressure at sea level (see sea_level_log_pressure)
            old_values = sea_level_log_pressure(atmosphere.pixel_fields)
        values = interpolate(old_pixels, new_pixels, old_values)
        if shape == 'layers':
            values = change_levels(values, atmosphere.levels, new.levels)
        elif shape == 'interfaces':
            values = change_levels(values, atmosphere.interfaces, new.interfaces, log_sigma=False)
        getattr(new.pixel_fields, name)[:] = values
    # (interpolation can overshoot a little: water and cloud kept within bounds)
    fields = new.pixel_fields
    # A negative running water column gives NaN when raised to a
    # fractional power in set_radiation. Bound the history itself so the
    # bad value cannot persist for months after a change of grid.
    np.maximum(fields.greenhouse_water, 0.0, out=fields.greenhouse_water)
    np.maximum(fields.greenhouse_days, 0.0, out=fields.greenhouse_days)
    np.maximum(fields.humidity, 0.0, out=fields.humidity)
    np.clip(fields.cloud_fraction, 0.0, 1.0, out=fields.cloud_fraction)
    np.clip(fields.cloud_cover, 0.0, 1.0, out=fields.cloud_cover)
    np.clip(fields.soil_water, 0.0, BUCKET_CAPACITY, out=fields.soil_water)
    fields.soil_water[fields.land_fraction == 0] = 0.0
    np.maximum(fields.snow, 0.0, out=fields.snow)
    fields.snow[fields.land_fraction == 0] = 0.0

    # the wind, as a 3D vector (smooth everywhere, even across the poles),
    # then back into east and south components at each new boundary
    old_east, old_south = atmosphere.ops.boundary_east, atmosphere.ops.boundary_south
    wind = (atmosphere.boundary_fields.wind_u[:, :, None]*old_east[:, None, :]
            + atmosphere.boundary_fields.wind_v[:, :, None]*old_south[:, None, :])
    wind = interpolate(old_boundaries, new_boundaries, wind.reshape(len(old_boundaries), -1))
    wind = change_levels(wind.reshape(len(new_boundaries), atmosphere.n_levels, 3).transpose(0, 2, 1),
                         atmosphere.levels, new.levels).transpose(0, 2, 1)
    new.boundary_fields.wind_u[:] = (wind*new.ops.boundary_east[:, None, :]).sum(axis=2)
    new.boundary_fields.wind_v[:] = (wind*new.ops.boundary_south[:, None, :]).sum(axis=2)

    # the surface pressure: from sea level up to the new grid's ground
    fields = new.pixel_fields
    fields.surface_pressure[:] -= constants.GRAVITY*fields.surface_height / (constants.SPEC_GAS_CONST*fields.air_temp[:, 0])

    # the total mass of the atmosphere (sum of surface pressure x area) must
    # not change
    old_mass = np.sum(np.exp(atmosphere.pixel_fields.surface_pressure) * atmosphere.pixel_area)
    new_mass = np.sum(np.exp(new.pixel_fields.surface_pressure) * new.pixel_area)
    new.pixel_fields.surface_pressure += np.log(old_mass / new_mass)

    if seed_noise > 0:
        noise = np.random.default_rng(random_seed).normal(0.0, seed_noise, new.pixel_fields.air_temp.shape)
        new.pixel_fields.air_temp += noise

    # interpolation (or the noise) can leave a few slightly unstable layers
    convective_adjustment(new)
    set_radiation(new)
    update_geopotential(new)
    update_density(new)
    return new


def sea_level_log_pressure(fields):
    '''ln of the pressure the air would have at sea level, below each pixel's
    ground: the surface pressure, brought down by the hydrostatic equation
    with the temperature of the lowest layer'''
    return fields.surface_pressure + constants.GRAVITY*fields.surface_height / (constants.SPEC_GAS_CONST*fields.air_temp[:, 0])


def interpolate(old_points, new_points, values):
    '''values (one row per old point, any number of columns) at new points,
    by local interpolation (thin plate spline radial basis functions) from
    the nearest old points. Points are 3D unit vectors.'''
    neighbours = min(INTERPOLATION_NEIGHBOURS, len(old_points))
    flat = values.reshape(len(old_points), -1)
    result = RBFInterpolator(old_points, flat, neighbors=neighbours, kernel='thin_plate_spline')(new_points)
    return result.reshape((len(new_points),) + values.shape[1:])


def change_levels(values, old_sigma, new_sigma, log_sigma=True):
    '''values on old_sigma levels (last axis) onto new_sigma levels, by linear
    interpolation in ln(sigma) (roughly, in height), keeping the end values
    beyond the old levels. (Interpolating temperature this way, from 20
    layers to 40 and back, changed it by 0.2 K rms; linearly in sigma, or
    as potential temperature, by 2.5 K or more, because these curve sharply
    near the top of the model.) log_sigma=False for values on the
    interfaces, which include sigma = 0.'''
    if len(old_sigma) == len(new_sigma) and np.allclose(old_sigma, new_sigma):
        return values
    if log_sigma:
        old_sigma, new_sigma = np.log(old_sigma), np.log(new_sigma)
    # interpolation needs increasing coordinates; sigma decreases upward
    order = np.argsort(old_sigma)
    old, flat = old_sigma[order], values[..., order].reshape(-1, len(old_sigma))
    position = np.clip(np.searchsorted(old, new_sigma) - 1, 0, len(old) - 2)
    weight = np.clip((new_sigma - old[position]) / (old[position + 1] - old[position]), 0, 1)
    result = flat[:, position]*(1 - weight) + flat[:, position + 1]*weight
    return result.reshape(values.shape[:-1] + (len(new_sigma),))
