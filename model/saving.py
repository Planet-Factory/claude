'''Saving and loading the state of the model, so that a run can be stopped
and carried on later, shared, or used to start a run at a different
resolution (see regrid.py).

A saved state is a single compressed numpy file (.npz) holding:
  - how the grid was made (number of points, extra points, number of
    layers, gradient method), so that exactly the same grid can be rebuilt
    (or, for a grid with pixels placed for the terrain, the pixel centres
    themselves);
  - the terrain (each pixel's surface_height and land_fraction, with the
    other pixel variables), so a run with terrain carries on without its
    height map;
  - every variable of every pixel and boundary (atmosphere.pixel_fields and
    atmosphere.boundary_fields);
  - the model time, the position of the sun and the timestep;
  - the planet's main constants, as a check when loading.

    saving.save_state('day_100.npz', atmosphere, time, sun_lon)
    atmosphere, time, sun_lon = saving.load_state('day_100.npz')

The file can be opened without the model, e.g. np.load('day_100.npz'),
whose keys are e.g. 'pixel/air_temp' (one row per pixel, one column per
layer) and 'boundary/wind_u'.'''
import numpy as np

import claude_constants
from grid import BOUNDARY_FIELDS, PIXEL_FIELDS, build_atmosphere, set_radiation

# change this if what is saved changes, so old files can be recognised
FORMAT_VERSION = 1

# constants saved with the state; loading warns if the model's values differ
PLANET_CONSTANTS = ['PLANETARY_RADIUS', 'DAY', 'YEAR', 'AXIAL_TILT', 'GRAVITY', 'LUMINOSITY', 'SPEC_GAS_CONST', 'SPEC_HC_DRY_AIR',
                    'ALBEDO', 'SURFACE_ALBEDO', 'OPTICAL_DEPTH_EQUATOR', 'OPTICAL_DEPTH_POLE', 'SURFACE_PRESSURE',
                    'GREENHOUSE_GASES']


def save_state(path, atmosphere, time, sun_lon):
    recipe = atmosphere.recipe
    data = {
        'format_version': FORMAT_VERSION,
        'time': time,
        'sun_lon': sun_lon,
        'dt': atmosphere.dt,
        'grid/n_points': recipe['n_points'],
        'grid/n_levels': recipe['n_levels'],
        'grid/level_interfaces': atmosphere.interfaces,
        'grid/gradient_method': recipe['gradient_method'],
        'grid/smoothing': recipe.get('smoothing', 0),
        'grid/extra_points': np.array(recipe['extra_points'], dtype=float).reshape(-1, 2),
        'grid/terrain_points': recipe.get('terrain_points', 0),
        'grid/explicit_points': recipe.get('explicit_points', False),
        'grid/pixel_colatitude': atmosphere.pixel_colatitude,
        'grid/pixel_longitude': atmosphere.pixel_longitude,
        # (not needed to load the state, which rebuilds the grid; for reading it
        # without the model, e.g. by the visualiser: where each boundary's
        # winds are, and the sigma of the middle of each layer)
        'grid/boundary_colatitude': atmosphere.boundary_colatitude,
        'grid/boundary_longitude': np.array(atmosphere.boundary_longitudes),
        'grid/levels': atmosphere.levels,
        # (the sea is shallower during the spin-up: see land_sea_processes)
        'surface/sea_depth_fraction': getattr(atmosphere, 'sea_depth_fraction', 1.0),
    }
    # The thermocline relaxes towards a periodically refreshed target.
    # Keep both arrays and the refresh phase to resume mid-cycle.
    state = getattr(atmosphere, 'thermocline', None)
    if state is not None:
        for name in ('depth', 'target', 'steps'):
            data['thermocline/' + name] = state[name]
    for name in PIXEL_FIELDS:
        data['pixel/' + name] = getattr(atmosphere.pixel_fields, name)
    for name in BOUNDARY_FIELDS:
        data['boundary/' + name] = getattr(atmosphere.boundary_fields, name)
    for name in PLANET_CONSTANTS:
        data['constant/' + name] = getattr(claude_constants, name)
    np.savez_compressed(path, **data)


def load_state(path):
    '''rebuild the grid of a saved state and fill it with the saved values.
    Returns (atmosphere, time, sun_lon)'''
    with np.load(path) as file:
        data = {name: file[name] for name in file.files}
    version = int(data['format_version'])
    if version != FORMAT_VERSION:
        raise ValueError(f'{path} was saved in format version {version}; this model reads version {FORMAT_VERSION}')

    for name in PLANET_CONSTANTS:
        if 'constant/' + name not in data:
            # (saved before this constant was recorded, e.g. AXIAL_TILT)
            continue
        saved, current = float(data['constant/' + name]), float(getattr(claude_constants, name))
        if not np.isclose(saved, current):
            print(f'WARNING: {path} was saved with {name} = {saved:g}, but the model now has {current:g}')

    extra_points = [tuple(point) for point in data['grid/extra_points']]
    # (a grid with pixels placed for the terrain: from its saved pixel centres)
    points = None
    if bool(data.get('grid/explicit_points', False)):
        points = np.stack([data['grid/pixel_longitude'], data['grid/pixel_colatitude']], axis=1)
    atmosphere = build_atmosphere(int(data['grid/n_points']), gradient_method=str(data['grid/gradient_method']),
                                  n_levels=int(data['grid/n_levels']), extra_points=extra_points or None,
                                  # (states saved before grids could be smoothed: not smoothed)
                                  smoothing=int(data.get('grid/smoothing', 0)),
                                  dt=float(data['dt']), points=points,
                                  # (states saved before the layers could be spaced unevenly: evenly)
                                  level_spacing=list(data['grid/level_interfaces'][1:-1])
                                  if 'grid/level_interfaces' in data else 'even')
    atmosphere.recipe['terrain_points'] = int(data.get('grid/terrain_points', 0))

    # the rebuilt grid must be exactly the same as the saved one
    if (len(atmosphere.pixels) != len(data['grid/pixel_colatitude'])
            or not np.allclose(atmosphere.pixel_colatitude, data['grid/pixel_colatitude'], rtol=0, atol=1e-9)
            or not np.allclose(atmosphere.pixel_longitude, data['grid/pixel_longitude'], rtol=0, atol=1e-9)):
        raise ValueError(f'the grid rebuilt from {path} does not match the saved one '
                         '(has the way grids are made changed since it was saved?)')

    for prefix, fields, specification in (('pixel/', atmosphere.pixel_fields, PIXEL_FIELDS),
                                          ('boundary/', atmosphere.boundary_fields, BOUNDARY_FIELDS)):
        for name in specification:
            if prefix + name in data:
                getattr(fields, name)[:] = data[prefix + name]
            else:
                print(f'NOTE: {path} has no saved values of {name}; using the default')
    if 'thermocline/depth' in data:
        atmosphere.thermocline = {
            'depth': data['thermocline/depth'],
            'target': data['thermocline/target'],
            'steps': int(data['thermocline/steps']),
        }
    # (the greenhouse effect depends on the height of the ground)
    set_radiation(atmosphere)
    atmosphere.sea_depth_fraction = float(data.get('surface/sea_depth_fraction', 1.0))
    # (the albedo, from the land, sea and ice; set_radiation set the planet's everywhere)
    import land_sea_processes
    if land_sea_processes.has_sea(atmosphere):
        land_sea_processes.surface_properties(atmosphere)

    return atmosphere, float(data['time']), float(data['sun_lon'])
