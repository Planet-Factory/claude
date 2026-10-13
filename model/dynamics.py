'''The dynamics of the air: hydrostatic balance (geopotential), the
continuity equation (vertical velocity and surface pressure), and the
horizontal winds. Calculated for every pixel / boundary at once.'''
import numpy as np

from advection import vertical_advection
from claude_constants import (SPEC_GAS_CONST,
                              FRICTION_TIMESCALE,
                              FRICTION_TOP,
                              SPONGE_TIMESCALE,
                              SPONGE_BOTTOM)
import claude_constants as constants


def update_geopotential(atmosphere):
    '''hydrostatic balance on the Lorenz grid (Simmons and Burridge, 1981):
    integrate up through the interfaces, from zero at the ground, then
    each layer's value is a fraction alpha of the way through the layer'''
    air_temp = atmosphere.pixel_fields.air_temp
    geopotential_interfaces = np.zeros((len(atmosphere.pixels), atmosphere.n_levels))
    geopotential_interfaces[:, 1:] = np.cumsum(
        SPEC_GAS_CONST * air_temp[:, :-1] * atmosphere.log_ratio, axis=1)
    atmosphere.pixel_fields.geopotential[:] = geopotential_interfaces + \
        atmosphere.alpha * SPEC_GAS_CONST * air_temp


def update_density(atmosphere):
    atmosphere.pixel_fields.density[:] = np.exp(atmosphere.pixel_fields.surface_pressure)/constants.GRAVITY


def update_sigma_dot(atmosphere):
    '''continuity equation for each layer (Satoh eq. 22.2.4):
      d(ln ps)/dt + G_k + (sigma_dot above - sigma_dot below) / thickness = 0
    where G_k = div(ps v_k) / ps is the layer's horizontal mass divergence
    (from advection.calculate_advection). Summed over all layers (with
    sigma_dot = 0 at the ground and the top) this gives d(ln ps)/dt, and
    summing from the ground gives sigma_dot'''
    fields = atmosphere.pixel_fields
    fields.dlogps_dt[:] = -np.sum(fields.mass_div * atmosphere.layer_thickness, axis=1)

    fields.sigma_dot[:, 0] = 0.0
    fields.sigma_dot[:, 1:] = np.cumsum(
        (fields.dlogps_dt[:, None] + fields.mass_div) * atmosphere.layer_thickness, axis=1)
    fields.sigma_dot[:, -1] = 0.0     # (zero apart from rounding errors)

    # v.grad(ln ps) = div(ps v)/ps - div(v), for omega/p in thermodynamics.update_temp
    fields.v_grad_logps[:] = fields.mass_div - fields.horiz_div


def zonal_bin_count(n_boundaries):
    '''number of equal-width latitude bands for zonal means (more, narrower
    bands at higher resolution: ~10 boundaries in each polar band)'''
    return int(min(36, max(12, np.sqrt(n_boundaries) / 2)))


def update_overturning(atmosphere):
    '''DIAGNOSTIC (the model's own equations don't use any of this): the
    zonal-mean overturning circulation (Hadley, Ferrel and polar cells),
    stored in atmosphere.overturning for plotting, and an estimate of the
    upward velocity wind_w in every pixel.

    Boundaries are put into latitude bands, and the mass streamfunction
    (kg s^-1) is integrated down from the top, where it is zero:

        psi(lat, sigma) = 2 pi a cos(lat) / g * integral from 0 to sigma of [ps v_north] dsigma

    where [ ] is the mean over the band. The air flows along lines of
    constant psi, with

        [ps] v_north     =  g / (2 pi a cos(lat)) * dpsi/dsigma
        [ps] sigma_dot   = -g / (2 pi a^2 cos(lat)) * dpsi/dlat

    NB wind_w is NOT the model's local vertical velocity. It is calculated
    from this zonal-mean sigma_dot, which
      - is the same at every longitude in a band (so says nothing about
        rising or sinking in individual weather systems),
      - comes from the zonal-mean continuity equation with d(ps)/dt left
        out, so it is only consistent with the model's own sigma_dot (in
        dynamics.update_sigma_dot) when the circulation is steady, and
      - is converted to ms^-1 assuming omega = ps sigma_dot (leaving out
        sigma dps/dt) and w = -omega / (rho g), i.e.
        w = -R T sigma_dot / (g sigma), with each pixel's own T.
    It is meant for showing the overall circulation, not for physics.'''

    ops = atmosphere.ops
    n_bins = zonal_bin_count(len(atmosphere.boundaries))
    band = np.minimum((atmosphere.boundary_colatitude / np.pi * n_bins).astype(int), n_bins - 1)
    count = np.bincount(band, minlength=n_bins)
    occupied = count > 0

    def zonal_mean(values):
        sums = np.zeros((n_bins,) + values.shape[1:])
        np.add.at(sums, band, values)
        return (sums / np.maximum(count, 1).reshape((-1,) + (1,) * (values.ndim - 1)))[occupied]

    latitude = np.pi / 2 - zonal_mean(atmosphere.boundary_colatitude)     # (radians)
    surface_pressure = ops.pixel_to_boundary @ np.exp(atmosphere.pixel_fields.surface_pressure)
    mean_ps = zonal_mean(surface_pressure)
    # (wind_v is southward positive)
    mass_flux_north = zonal_mean(-surface_pressure[:, None] * atmosphere.boundary_fields.wind_v)

    # streamfunction on the interfaces (index 0 is the ground, the last is the top)
    to_kg_per_s = 2 * np.pi * constants.PLANETARY_RADIUS * np.cos(latitude)[:, None] / constants.GRAVITY
    psi = np.zeros((len(latitude), atmosphere.n_levels + 1))
    psi[:, :-1] = to_kg_per_s * np.cumsum(
        (mass_flux_north * atmosphere.layer_thickness)[:, ::-1], axis=1)[:, ::-1]

    # velocities along the streamlines, at the layer midpoints
    v_north = mass_flux_north / mean_ps[:, None]
    sigma_dot_interfaces = -np.gradient(psi, latitude, axis=0) / \
        (to_kg_per_s * constants.PLANETARY_RADIUS * mean_ps[:, None])
    sigma_dot = 0.5 * (sigma_dot_interfaces[:, :-1] + sigma_dot_interfaces[:, 1:])

    # wind_w: the band's sigma_dot, interpolated to each pixel's latitude
    order = np.argsort(latitude)
    pixel_latitude = np.pi / 2 - atmosphere.pixel_colatitude
    pixel_sigma_dot = np.column_stack([np.interp(pixel_latitude, latitude[order], sigma_dot[order, k])
                                       for k in range(atmosphere.n_levels)])
    atmosphere.pixel_fields.wind_w[:] = -SPEC_GAS_CONST * atmosphere.pixel_fields.air_temp * \
        pixel_sigma_dot / (constants.GRAVITY * atmosphere.levels)

    atmosphere.overturning = {
        'latitude': np.degrees(latitude),       # centre of each band (degrees)
        'streamfunction': psi,                  # on the interfaces (kg s^-1)
        'v_north': v_north,                     # northward wind, at the layer midpoints (ms^-1)
        'sigma_dot': sigma_dot,                 # at the layer midpoints (s^-1, positive downward)
    }


def update_surface_pressure(atmosphere):
    '''d(ps)/dt = ps * d(ln ps)/dt = - sum over layers of div(ps v) * thickness,
    from the same fluxes through the boundaries as sigma_dot, so mass is
    conserved exactly'''
    fields = atmosphere.pixel_fields
    surface_pressure = np.exp(fields.surface_pressure) * (1 + atmosphere.dt * fields.dlogps_dt)
    if np.any(surface_pressure <= 0):
        raise RuntimeError(
            f'Surface pressure in pixel {int(np.argmin(surface_pressure))} became negative: '
            'the simulation has become unstable. This usually means the '
            f'timestep ({atmosphere.dt:.0f} s) is too long for the pixel spacing (fast pressure '
            'waves cross more than about one pixel per timestep) - try a smaller one.')
    fields.surface_pressure[:] = np.log(surface_pressure)


def update_winds(atmosphere):
    '''update horizontal winds at every boundary and level at once, using
    equation 3.3.54 of Satoh (2014) with the Lagrangian
    derivative written out, and surface friction as the force F:

        du/dt = - (v.grad v)_east  - sigma_dot du/dsigma
                - f v - dPhi/dx - R T d(ln ps)/dx - k u
        dv/dt = - (v.grad v)_south - sigma_dot dv/dsigma
                + f u - dPhi/dy - R T d(ln ps)/dy - k v

    where x is eastward and y is southward (increasing colatitude). Arrays
    have one row per boundary (or pixel) and one column per level.

    Horizontal advection of the wind, v.grad v, is calculated for the wind
    as a 3D vector (see wind_advection), which includes the 'curvature'
    terms that arise because east and south point in different directions
    at different places on a sphere.'''

    ops = atmosphere.ops
    dt = atmosphere.dt

    air_temp = atmosphere.pixel_fields.air_temp
    geopotential = atmosphere.pixel_fields.geopotential
    log_ps = atmosphere.pixel_fields.surface_pressure
    u = atmosphere.boundary_fields.wind_u.copy()
    v = atmosphere.boundary_fields.wind_v.copy()
    f = atmosphere.boundary_f[:, None]
    # sigma_dot (from the previous timestep, on the layer interfaces) at the boundaries
    sigma_dot = ops.pixel_to_boundary @ atmosphere.pixel_fields.sigma_dot

    # gradients needed for the momentum equation
    u_advection, v_advection = wind_advection(ops, u, v)
    dgeopotential_dlon = ops.pixel_to_boundary_dlon @ geopotential
    dgeopotential_dlat = ops.pixel_to_boundary_dlat @ geopotential
    dlogps_dlon = (ops.pixel_to_boundary_dlon @ log_ps)[:, None]
    dlogps_dlat = (ops.pixel_to_boundary_dlat @ log_ps)[:, None]
    air_temp_boundary = ops.pixel_to_boundary @ air_temp
    u_vertical_advection = vertical_advection(u, sigma_dot, atmosphere.interfaces)
    v_vertical_advection = vertical_advection(v, sigma_dot, atmosphere.interfaces)

    # every term of the equations above except the Coriolis force (-f v and
    # + f u) and friction, which are applied below
    u_tendency = (u_advection + u_vertical_advection
                  - dgeopotential_dlon
                  - SPEC_GAS_CONST*air_temp_boundary*dlogps_dlon)
    v_tendency = (v_advection + v_vertical_advection
                  - dgeopotential_dlat
                  - SPEC_GAS_CONST*air_temp_boundary*dlogps_dlat)

    # The Coriolis force turns the wind without changing its speed: on its
    # own, du/dt = - f v and dv/dt = + f u rotate (u, v) at a rate f. Simply
    # stepping these forward (u_new = u - dt f v, v_new = v + dt f u) would
    # make the wind a little faster every step, like drawing a circle with
    # straight lines that each overshoot. Instead the Coriolis force is
    # applied 'implicitly' (Crank-Nicolson), using the average of the wind
    # before and after the step:
    #     u_new = u + dt (u_tendency - f (v + v_new)/2)
    #     v_new = v + dt (v_tendency + f (u + u_new)/2)
    # This rotates the wind exactly, without changing its speed, at any
    # timestep. Solving these two equations for u_new and v_new, with
    # c = f dt / 2:
    c = f*dt/2
    a = u + dt*u_tendency - c*v
    b = v + dt*v_tendency + c*u
    u = (a - c*b) / (1 + c**2)
    v = b + c*u

    # surface friction (Held and Suarez, 1994): damping rate k is 1/FRICTION_TIMESCALE
    # at the ground, falling linearly to zero at sigma = FRICTION_TOP.
    # Plus a sponge layer near the lid: damping rate 1/SPONGE_TIMESCALE at
    # sigma = 0, falling linearly to zero at sigma = SPONGE_BOTTOM.
    # Applied implicitly, u_new = u / (1 + k dt), which is stable for any k
    levels = atmosphere.levels
    k = np.maximum(0.0, (levels - FRICTION_TOP)/(1 - FRICTION_TOP)) / FRICTION_TIMESCALE \
        + np.maximum(0.0, (SPONGE_BOTTOM - levels)/SPONGE_BOTTOM) / SPONGE_TIMESCALE
    u /= 1 + k*dt
    v /= 1 + k*dt

    # hyperviscosity: a del^4 diffusion of the wind, damping grid-scale
    # noise (see gradient_operators.hyperviscosity). Applied implicitly,
    # wind_new = (I + dt H)^-1 wind, which is stable for any timestep, to
    # the wind as a 3D vector (u east + v south), whose components are
    # smooth everywhere, even across the poles
    east, south = ops.boundary_east[:, None, :], ops.boundary_south[:, None, :]
    wind = u[:, :, None]*east + v[:, :, None]*south          # (boundary, level, xyz)
    n_boundaries, n_levels = u.shape
    wind = ops.hyperviscosity_step(dt, wind.reshape(n_boundaries, 3*n_levels)).reshape(n_boundaries, n_levels, 3)

    atmosphere.boundary_fields.wind_u[:] = (wind*east).sum(axis=2)
    atmosphere.boundary_fields.wind_v[:] = (wind*south).sum(axis=2)


def wind_advection(ops, u, v):
    '''horizontal advection of the wind, -v.grad v, as its east and south
    components (u, v) at every boundary and level.

    The east and south directions differ from place to place on a sphere,
    so advecting u and v as if they were ordinary numbers misses part of
    the change in the wind's direction as air moves: the 'curvature' (or
    'metric') terms, e.g. + u v tan(latitude) / R in du/dt. Written out in
    latitude and longitude these become infinite at the poles. Instead, the
    wind is turned into a 3D vector (x, y, z components, which are smooth
    everywhere), each component is advected as an ordinary number, and
    the result is turned back into east and south components. Its part
    pointing straight up (out of the sphere) is the centripetal
    acceleration needed to keep air on the curved surface, which gravity
    provides, so it is left out.'''
    east, south = ops.boundary_east[:, None, :], ops.boundary_south[:, None, :]
    wind = u[:, :, None]*east + v[:, :, None]*south          # (boundary, level, xyz)
    n_boundaries, n_levels = u.shape
    flat = wind.reshape(n_boundaries, 3*n_levels)
    dwind_dx = (ops.boundary_to_boundary_dlon @ flat).reshape(n_boundaries, n_levels, 3)
    dwind_dy = (ops.boundary_to_boundary_dlat @ flat).reshape(n_boundaries, n_levels, 3)
    advection = -(u[:, :, None]*dwind_dx + v[:, :, None]*dwind_dy)
    return (advection*east).sum(axis=2), (advection*south).sum(axis=2)


def update_surface_wind(atmosphere):
    '''wind speed in the lowest layer at each pixel centre, for the
    surface heat flux. The wind is interpolated as a 3D vector, which
    is smooth everywhere (even across the poles)'''
    ops = atmosphere.ops
    u = atmosphere.boundary_fields.wind_u[:, 0]
    v = atmosphere.boundary_fields.wind_v[:, 0]
    wind = u[:, None]*ops.boundary_east + v[:, None]*ops.boundary_south
    atmosphere.pixel_fields.surface_wind_speed[:] = np.linalg.norm(ops.boundary_to_pixel @ wind, axis=1)
