'''The dynamics of the air: hydrostatic balance (geopotential), the
continuity equation (vertical velocity and surface pressure), and the
horizontal winds. Calculated for every pixel / boundary at once.'''
import numpy as np

from advection import boundary_pressure, upwind_pressure, vertical_advection
from claude_constants import SPEC_HC_DRY_AIR
from claude_constants import (SPEC_GAS_CONST,
                              FRICTION_TIMESCALE,
                              FRICTION_TIMESCALE_SEA,
                              SURFACE_MIN_WIND_SPEED,
                              FRICTION_TOP,
                              SPONGE_TIMESCALE,
                              SPONGE_BOTTOM)
import claude_constants as constants
import trisk

# how the momentum equation is calculated:
#   'trisk': only the wind across each boundary is stepped forward, with the
#            momentum equation in 'vector-invariant' form (see
#            update_winds_trisk); the force and the movement of air match
#            boundary by boundary
#   'rbf':   the full wind vector at each boundary, with gradients from
#            RBF-FD stencils (see update_winds_rbf)
MOMENTUM_SCHEME = 'trisk'
# number of passes used to solve for the Coriolis term's average of the
# wind before and after the step (see update_winds_trisk)
CORIOLIS_ITERATIONS = 3
# the sponge near the lid damps either the whole wind (False), or only its
# departures from the zonal mean, i.e. the waves (True). Damping the whole
# wind also slows the jets, taking angular momentum out of the atmosphere,
# which the surface winds must then put back: so the surface winds are
# easterly almost everywhere. Damping only the waves keeps the angular
# momentum, as Held and Suarez (1994) intended (they have no sponge at all).
SPONGE_WAVES_ONLY = True
# ...and the zonal mean only slowly: at this fraction of the sponge's rate
# (~10 days at the lid). Not damped at all, the zonal-mean wind in the top
# layer could grow without limit where the air there cools strongly: on a
# cold Mars-like planet it reached 200 m/s, then ran away (to >1000 m/s in
# half a day) and the model blew up; on Earth the winter vortex over
# Antarctica reached ~150-230 m/s there. Damped at this rate, the Mars run
# carried on (strongest winds ~80 m/s)
SPONGE_MEAN_FRACTION = 0.1
# surface friction: 'linear', Held and Suarez's (1994) damping at a fixed rate
# (FRICTION_TIMESCALE; as in their benchmark); 'quadratic', the bulk formula
# (a drag ~ |v| v; see claude_constants.DRAG_COEFFICIENT_LAND) everywhere; or
# 'mixed', the bulk formula over land and the fixed rate over the sea (set by
# run_settings.apply_physics: 'mixed' for a planet with terrain, 'linear' for
# a flat one). In Earth runs with terrain (averages over 50 days of southern
# winter, 1200 pixels), near-ground winds over Antarctica (mean / largest):
# linear 32 / 101 m/s, mixed 16 / 66, quadratic 17 / 44 (observed ~10-15 /
# 20-30); but the bulk formula over the sea, which grows with the gusts of
# passing weather systems, also damps them, and the mid-latitude surface
# westerlies fell from ~10 to ~3 m/s (observed ~7), where 'mixed' kept 7-10
SURFACE_DRAG = 'linear'
# over terrain, remove the error the pressure force has on the sloping layers
# for a reference atmosphere (see reference_pressure_force)
PRESSURE_FORCE_CORRECTION = True


def damping_rates(levels, land_fraction=None, atmosphere=None):
    '''the damping rates (1/s) of the wind in each layer:
    - surface friction (Held and Suarez, 1994): 1/FRICTION_TIMESCALE at the
      ground over land, 1/FRICTION_TIMESCALE_SEA over the sea (and in
      proportion between, for land_fraction, one value per boundary; if it
      is not given, all land), falling linearly to zero at sigma = FRICTION_TOP;
      or, with SURFACE_DRAG 'quadratic' (given the atmosphere), the same
      shape at the rate set by the bulk formula (see quadratic_drag_rate);
    - a sponge layer near the lid: 1/SPONGE_TIMESCALE at sigma = 0, falling
      linearly to zero at sigma = SPONGE_BOTTOM.
    Both are applied implicitly, u_new = u / (1 + k dt), which is stable for any k'''
    profile = np.maximum(0.0, (levels - FRICTION_TOP)/(1 - FRICTION_TOP))
    if SURFACE_DRAG == 'quadratic' and atmosphere is not None:
        friction = profile[None, :]*quadratic_drag_rate(atmosphere, profile, land_fraction)[:, None]
    elif SURFACE_DRAG == 'mixed' and atmosphere is not None:
        # quadratic over land, linear (FRICTION_TIMESCALE_SEA) over the sea
        land = np.ones(len(atmosphere.boundaries)) if land_fraction is None else land_fraction
        rate = land*quadratic_drag_rate(atmosphere, profile, np.ones_like(land)) + (1 - land)/FRICTION_TIMESCALE_SEA
        friction = profile[None, :]*rate[:, None]
    elif land_fraction is None:
        friction = profile / FRICTION_TIMESCALE
    else:
        rate = land_fraction/FRICTION_TIMESCALE + (1 - land_fraction)/FRICTION_TIMESCALE_SEA
        friction = profile[None, :]*rate[:, None]
    sponge = np.maximum(0.0, (SPONGE_BOTTOM - levels)/SPONGE_BOTTOM) / SPONGE_TIMESCALE
    return friction, sponge


def quadratic_drag_rate(atmosphere, profile, land_fraction):
    '''the damping rate (1/s) at the ground, at each boundary, that takes
    momentum from the air below FRICTION_TOP (damped at rate x profile) as
    fast as the bulk formula's surface stress, rho C_D |v| v (rho the air's
    density at the ground, v the wind in the lowest layer): with the air's
    mass ps dsigma / g in each layer, rate = g C_D |v| / (R T sum(profile
    dsigma)), with T the temperature of the lowest layer. |v| is at least
    SURFACE_MIN_WIND_SPEED (gusts), as for the surface heat flux'''
    winds = atmosphere.boundary_fields
    speed = np.sqrt(winds.wind_u[:, 0]**2 + winds.wind_v[:, 0]**2 + SURFACE_MIN_WIND_SPEED**2)
    if land_fraction is None:
        land_fraction = np.ones(len(speed))
    coefficient = (land_fraction*constants.DRAG_COEFFICIENT_LAND
                   + (1 - land_fraction)*constants.DRAG_COEFFICIENT_SEA)
    temp = atmosphere.pixel_fields.air_temp[:, 0]
    temp = 0.5*(temp[atmosphere.boundary_pixels[:, 0]] + temp[atmosphere.boundary_pixels[:, 1]])
    depth = np.sum(profile*atmosphere.layer_thickness)
    return constants.GRAVITY*coefficient*speed/(SPEC_GAS_CONST*temp*depth)


def boundary_land_fraction(atmosphere):
    '''the land fraction at each boundary: the mean of its two pixels'''
    land = atmosphere.pixel_fields.land_fraction
    return 0.5*(land[atmosphere.boundary_pixels[:, 0]] + land[atmosphere.boundary_pixels[:, 1]])


def zonal_mean_at_boundaries(atmosphere, values):
    '''the mean of values (one row per boundary) over each band of latitude
    (zonal_bin_count bands), at every boundary in the band'''
    if getattr(atmosphere, 'boundary_band', None) is None:
        n_bins = zonal_bin_count(len(atmosphere.boundaries))
        atmosphere.boundary_band = np.minimum((atmosphere.boundary_colatitude/np.pi*n_bins).astype(int), n_bins - 1)
    band = atmosphere.boundary_band
    totals = np.zeros((band.max() + 1,) + values.shape[1:])
    np.add.at(totals, band, values)
    counts = np.bincount(band)
    return (totals/np.maximum(counts, 1).reshape((-1,) + (1,)*(values.ndim - 1)))[band]


def update_geopotential(atmosphere):
    '''hydrostatic balance on the Lorenz grid (Simmons and Burridge, 1981):
    integrate up through the interfaces, from the ground's geopotential
    (g x its height) at the bottom, then each layer's value is a fraction
    alpha of the way through the layer'''
    air_temp = atmosphere.pixel_fields.air_temp
    geopotential_interfaces = np.zeros((len(atmosphere.pixels), atmosphere.n_levels))
    geopotential_interfaces[:, 0] = constants.GRAVITY*atmosphere.pixel_fields.surface_height
    geopotential_interfaces[:, 1:] = geopotential_interfaces[:, :1] + np.cumsum(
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
    '''step the horizontal winds forward one timestep, with the scheme
    chosen by MOMENTUM_SCHEME'''
    if MOMENTUM_SCHEME == 'trisk':
        update_winds_trisk(atmosphere)
    elif MOMENTUM_SCHEME == 'rbf':
        atmosphere.closed_boundaries = None
        update_winds_rbf(atmosphere)
    else:
        raise ValueError(f'unknown momentum scheme: {MOMENTUM_SCHEME}')


def update_winds_trisk(atmosphere):
    '''update the wind across every boundary, u, in every layer at once,
    with the momentum equation in 'vector-invariant' form (Satoh (2014)
    eq. 3.3.54, with v.grad v = zeta k x v + grad(v^2/2)):

        du/dt = (zeta + f) u_perp - d(K + Phi)/dn - R T d(ln ps)/dn
                - sigma_dot du/dsigma - k u

    where u_perp is the wind along the boundary, zeta the relative
    vorticity, K = v^2/2 the kinetic energy, and d/dn the gradient across
    the boundary. The first term is the Coriolis force together with the
    'advection' of the wind by itself turning it (the vorticity); the
    kinetic energy gradient is the rest of that advection. Written this way,
    there are no curvature terms: they are part of zeta and K.

    This is the 'TRiSK' scheme (see trisk.py): every term is a difference
    between two neighbouring pixels or corners, and (zeta + f) u_perp is
    built from the same flow of air across the boundaries as the
    continuity equation uses, so that the Coriolis force does no work and
    turns the air consistently with how it moves.

    wind_u and wind_v hold the full wind at each boundary: the wind across
    it, which this steps forward, and the wind along it, rebuilt from the
    winds across the neighbouring boundaries.

    Energy: the kinetic energy this gives or takes from the wind is
    accounted for exactly, so that heat + kinetic energy is conserved (see
    NEXT_STEPS.md, 1.7, and advection.calculate_advection):
    - the work done by the pressure force is taken from the heat of the air
      (compression heating; see conversion_heating), using the same terms;
    - the kinetic energy removed by surface friction, the sponge and the
      hyperviscosity heats the air where it is lost;
    - the Coriolis and vorticity term does almost no work, and what it does
      comes from the heat of the air (see coriolis below);
    - the kinetic energy lost by the upwind vertical advection is returned
      as heat too.
    The heating is stored in fields.dynamics_heating (K/s), and added to the
    temperature with the advection.'''
    ops = atmosphere.ops
    tk = ops.trisk
    dt = atmosphere.dt
    fields = atmosphere.pixel_fields
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
    # no air crosses the very short boundaries removed from the TRiSK
    # operators (see trisk.build_trisk), in the continuity equation too
    atmosphere.closed_boundaries = ~tk.active

    # the wind across each boundary (from the first pixel to the second)
    u = trisk.across(tk, atmosphere.boundary_fields.wind_u, atmosphere.boundary_fields.wind_v)
    pressure = np.exp(fields.surface_pressure)
    # the surface pressure at each boundary: the mean of its two pixels (used
    # for the flow of air across it, here and in the continuity equation)
    pressure_boundary = boundary_pressure(atmosphere, pressure)[:, None]

    # kinetic energy at the pixels, and the pressure gradient force
    kinetic_energy = tk.kinetic_energy @ u**2
    air_temp_boundary = 0.5*(fields.air_temp[first] + fields.air_temp[second])
    pressure_force = (- tk.gradient @ fields.geopotential
                      - SPEC_GAS_CONST*air_temp_boundary*(tk.gradient @ fields.surface_pressure)[:, None])
    # (over terrain: less its error for the reference atmosphere)
    correction = None
    if PRESSURE_FORCE_CORRECTION and np.any(fields.surface_height):
        correction = -reference_pressure_force(atmosphere, pressure)
    tendency = pressure_force - tk.gradient @ kinetic_energy
    if correction is not None:
        tendency += correction

    # vertical advection, with the vertical flow of air (from the previous
    # timestep) at the boundaries, as sigma_dot = (ps sigma_dot) / ps there.
    # (Upwind, as in vertical_advection. The energy-conserving centred form of
    # Simmons and Burridge (1981) made the winds grow without limit where air
    # crossed more than about half a layer per timestep, e.g. in the violent
    # summer convection of a planet tilted by 90 degrees; this one loses a
    # little kinetic energy instead.)
    vertical_flow = boundary_pressure(atmosphere, pressure[:, None]*fields.sigma_dot)
    vertical = vertical_advection(u, vertical_flow/pressure_boundary, atmosphere.interfaces)
    tendency += vertical
    # the kinetic energy the upwind scheme removes, beyond what the
    # energy-conserving centred form would (its numerical smoothing), heats
    # the air, like friction
    lost_vertically = tk.kinetic_energy @ (2*u*(centred_vertical_advection(u, vertical_flow, pressure_boundary,
                                                                            atmosphere.layer_thickness) - vertical))

    # the absolute vorticity per unit mass at the corners, q = (zeta + f) / ps,
    # and at the boundaries (mean of the two corners)
    vorticity = tk.curl @ u
    q = (vorticity + tk.vertex_f[:, None]) / (tk.cell_to_vertex @ pressure)[:, None]
    q_boundary = tk.vertex_to_edge @ q

    def coriolis(wind, direction):
        '''(zeta + f) u_perp: the flow of air across the neighbouring
        boundaries, F = ps u (with ps from the pixel the air comes from, as in
        the continuity equation, so that the force matches how the air moves:
        this is what keeps the atmosphere's angular momentum), turned to lie
        along each boundary by the TRiSK weights, times q. Averaging q this
        way (half q at the boundary, half q at each neighbour) makes it do
        almost no work: none at all if F used the mean surface pressure of
        the two pixels, as the kinetic energy does. (The mean in both
        made the model unstable in very strong winds, ~100 m/s; the mean in
        the Coriolis term alone created angular momentum. So the little work
        it does is taken from the heat of the air instead; see below.)'''
        flow = upwind_pressure(atmosphere, pressure, direction)*wind
        return 0.5*(q_boundary*(tk.perp @ flow) + tk.perp @ (q_boundary*flow))

    # The Coriolis term only turns the wind, so (as in update_winds_rbf) it is
    # applied with the average of the wind before and after the step
    # (Crank-Nicolson), which neither speeds up nor slows down the wind:
    #     u_new = u + dt (tendency + coriolis((u + u_new)/2))
    # Here coriolis mixes neighbouring boundaries, so instead of solving for
    # u_new directly, it is found by repeated substitution, starting from
    # u_new = u. Each pass shrinks the error ~10-fold (by about f dt / 2).
    u_new = u
    for _ in range(CORIOLIS_ITERATIONS):
        u_new = u + dt*(tendency + coriolis(0.5*(u + u_new), u_new))
    # the (small) work done by the Coriolis term: its kinetic energy, per unit mass
    coriolis_work = tk.kinetic_energy @ (2*0.5*(u + u_new)*coriolis(0.5*(u + u_new), u_new))


    # surface friction and the sponge (see damping_rates)
    before_damping = u_new
    friction, sponge = damping_rates(atmosphere.levels, boundary_land_fraction(atmosphere), atmosphere)
    u_new = u_new/(1 + friction*dt)
    if SPONGE_WAVES_ONLY:
        east, south = trisk.full_wind(tk, u_new)
        mean = (zonal_mean_at_boundaries(atmosphere, east)*tk.normal_east[:, None]
                + zonal_mean_at_boundaries(atmosphere, south)*tk.normal_south[:, None])*tk.active[:, None]
        u_new = mean/(1 + SPONGE_MEAN_FRACTION*sponge*dt) + (u_new - mean)/(1 + sponge*dt)
    else:
        u_new = u_new/(1 + sponge*dt)

    # hyperviscosity: a del^4 diffusion of the wind, built from its
    # divergence and vorticity (see trisk.build_hyperviscosity), applied implicitly
    u_new = trisk.hyperviscosity_step(tk, dt, u_new)

    # the heat taken from the air by the pressure force's work on the wind,
    # calculated with the new wind (the one the continuity equation will use).
    # (With the wind at the middle of the step, whose kinetic energy changes
    # by exactly that work, energy would be conserved to rounding error; but
    # the temperature then lags the motion, and fast gravity waves near the
    # model top grew without limit within days. With the new wind, energy is
    # conserved to within the timestep error: ~0.01 W/m^2.)
    heating = conversion_heating(atmosphere, u_new, pressure, pressure_boundary, pressure_force)
    # the work of the correction to the force, too
    if correction is not None:
        heating -= (2*tk.kinetic_energy @ (pressure_boundary*u_new*correction)) / (SPEC_HC_DRY_AIR*pressure[:, None])
    # the kinetic energy removed by friction, the sponge and hyperviscosity
    # heats the air where it was lost (as friction does): per unit mass, the
    # loss of each pixel's kinetic energy, dT = -dK / cp
    heating += (tk.kinetic_energy @ (before_damping**2 - u_new**2)) / (SPEC_HC_DRY_AIR*dt)
    heating += lost_vertically / SPEC_HC_DRY_AIR
    # the work done by the Coriolis term comes from the heat of the air
    heating -= coriolis_work / SPEC_HC_DRY_AIR
    fields.dynamics_heating[:] = heating

    # the full wind: across each boundary, and along it (rebuilt)
    atmosphere.boundary_fields.wind_u[:], atmosphere.boundary_fields.wind_v[:] = trisk.full_wind(tk, u_new)


def reference_pressure_force(atmosphere, pressure):
    '''the pressure force (as in update_winds_trisk) of a reference
    atmosphere at rest: the planet's mean temperature at each pressure
    (T_ref(p): each layer's mean temperature at its mean pressure), with
    the surface pressure that air at those temperatures has over each
    pixel's ground (the sea-level pressure, falling with height by the
    hydrostatic equation). In such air the true force is zero. On the
    model's layers, which follow the ground, the force is the difference of
    two large terms (-dPhi/dn and -R T d(ln ps)/dn), and over steep slopes
    what is left of it is not zero but an error, which drives spurious
    winds (in a test with a 5 km mountain two pixels wide, ~30 m/s within
    10 days). The model's force has this reference's subtracted, so that
    for air at the reference temperatures the error is removed, and in the
    real atmosphere only departures from them give any. (The 'reference
    atmosphere' method, e.g. Gary 1973, Mon. Wea. Rev. 101, 893.)

    The reference has its own surface pressure, fixed by the ground, not the
    model's: built on the model's own surface pressure, the subtraction would
    cancel the force that pushes air back into a pixel that has lost air,
    and the model blew up within days over a 5 km mountain.'''
    tk = atmosphere.ops.trisk
    fields = atmosphere.pixel_fields
    levels = atmosphere.levels
    area = atmosphere.pixel_area
    # the reference temperatures: each layer's mean, at the layer's mean pressure
    mean_pressure = np.sum(pressure*area)/np.sum(area)
    profile_temp = np.sum(fields.air_temp*area[:, None], axis=0)/np.sum(area)
    profile_log_p = np.log(levels*mean_pressure)                    # (falling with height)
    lapse = (profile_temp[1] - profile_temp[0])/(profile_log_p[1] - profile_log_p[0])

    def reference_temp(log_p):
        # (at the same rate of change below the lowest layer, and the same
        # temperature above the top one)
        temp = np.interp(log_p, profile_log_p[::-1], profile_temp[::-1])
        below = log_p > profile_log_p[0]
        return np.where(below, profile_temp[0] + lapse*(log_p - profile_log_p[0]), temp)

    # its surface pressure over each pixel's ground: the geopotential of
    # each pressure, from 0 at sea level, by the hydrostatic equation
    # (d Phi = -R T d ln p), on a fine table of pressures
    ground = constants.GRAVITY*fields.surface_height
    sea_level = np.log(constants.SURFACE_PRESSURE)
    top = sea_level - ground.max()/(SPEC_GAS_CONST*150.0) - 0.1
    bottom = sea_level - min(ground.min(), 0.0)/(SPEC_GAS_CONST*150.0) + 0.1
    table_log_p = np.linspace(bottom, top, 400)
    table_temp = reference_temp(table_log_p)
    table_phi = np.concatenate([[0.0], np.cumsum(0.5*(table_temp[1:] + table_temp[:-1])*np.diff(-table_log_p))])*SPEC_GAS_CONST
    table_phi -= np.interp(sea_level, table_log_p[::-1], table_phi[::-1])
    log_ps = np.interp(ground, table_phi, table_log_p)
    # its temperatures, geopotential (as update_geopotential) and pressure force
    temp = reference_temp(np.log(levels)[None, :] + log_ps[:, None])
    interfaces = np.zeros_like(temp)
    interfaces[:, 0] = ground
    interfaces[:, 1:] = interfaces[:, :1] + np.cumsum(SPEC_GAS_CONST*temp[:, :-1]*atmosphere.log_ratio, axis=1)
    geopotential = interfaces + atmosphere.alpha*SPEC_GAS_CONST*temp
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
    temp_boundary = 0.5*(temp[first] + temp[second])
    return (- tk.gradient @ geopotential
            - SPEC_GAS_CONST*temp_boundary*(tk.gradient @ log_ps)[:, None])


def centred_vertical_advection(u, vertical_flow, pressure, thickness):
    '''-sigma_dot du/dsigma in the centred form of Simmons and Burridge
    (1981), which conserves kinetic energy: each layer k changes by
        [ M_top (u_above - u) + M_bottom (u - u_below) ] / (2 ps dsigma_k)
    where M = ps sigma_dot is the flow of air down through each interface
    (vertical_flow, on the interfaces from the ground up). Used only to
    measure the kinetic energy lost by the upwind scheme (stepping this form
    forward made the winds grow without limit in very strong convection).
    u: one row per boundary; pressure: a column of the surface pressure at
    each boundary.'''
    tendency = np.zeros_like(u)
    across = vertical_flow[:, 1:-1]*(u[:, 1:] - u[:, :-1])        # at the interfaces between layers
    tendency[:, :-1] += across                   # the top interface of each layer but the top one
    tendency[:, 1:] += across                    # the bottom interface of each layer but the lowest
    return tendency/(2*pressure*thickness[None, :])


def conversion_heating(atmosphere, u, pressure, pressure_boundary, pressure_force):
    '''the heating (K/s) of the air that exactly balances the work done by
    the pressure force on the wind u (the wind across each boundary): the
    'compression heating' kappa T omega / p of the temperature equation,
    calculated from the same terms. (Its total over the atmosphere is minus
    the work, so heat + kinetic energy is conserved.)

    The work done by the force of each boundary is shared between the two
    pixels either side. The R T d(ln ps)/dn part heats them directly. The
    geopotential part, -d(Phi)/dn, does work on the whole column: with the
    geopotential from the hydrostatic equation (update_geopotential, after
    Simmons and Burridge 1981), it equals the heating of each layer k by
        - R T_k / (cp ps dsigma_k) [ ln(sigma_k / sigma_(k+1)) sum over layers j
                                     above k of D_j dsigma_j + alpha_k D_k dsigma_k ]
    where D_j = div(ps v) in layer j: the vertical part of kappa T omega / p.

    The ground's own geopotential, Phi_s, is part of Phi: its force on the
    wind is balanced not by heat but by the potential energy Phi_s ps / g of
    the air as it moves over higher or lower ground (moved by the continuity
    equation). They balance exactly if the same flow of air is used for both;
    the continuity equation carries the upwind surface pressure, and the
    force's work here the mean, so the (small) difference is taken from, or
    given to, the heat of the air, as for the Coriolis term.'''
    ops = atmosphere.ops
    tk = ops.trisk
    fields = atmosphere.pixel_fields
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
    cp = SPEC_HC_DRY_AIR
    flow = pressure_boundary*u                  # ps u across each boundary
    # the R T d(ln ps)/dn part: half of each boundary's work to each pixel
    # (2 x tk.kinetic_energy shares l d / (2 A) to each of the two pixels)
    air_temp_boundary = 0.5*(fields.air_temp[first] + fields.air_temp[second])
    lnps_force = -SPEC_GAS_CONST*air_temp_boundary*(tk.gradient @ fields.surface_pressure)[:, None]
    heating = -(2*tk.kinetic_energy @ (flow*lnps_force)) / (cp*pressure[:, None])
    # the geopotential part, from the divergence of ps v in each layer
    thickness = atmosphere.layer_thickness
    divergence = (tk.divergence @ flow)*thickness[None, :]          # D_j dsigma_j
    above = np.cumsum(divergence[:, ::-1], axis=1)[:, ::-1] - divergence     # sum over layers above each
    log_ratio = np.append(atmosphere.log_ratio, 0.0)               # (none above the top layer)
    heating -= SPEC_GAS_CONST*fields.air_temp*(log_ratio[None, :]*above + atmosphere.alpha[None, :]*divergence) \
        / (cp*pressure[:, None]*thickness[None, :])
    # the ground's geopotential: the work done with the mean flow, less the
    # potential energy gained with the upwind flow of the continuity equation
    if np.any(fields.surface_height):
        ground_force = -(tk.gradient @ (constants.GRAVITY*fields.surface_height))[:, None]
        difference = flow - upwind_pressure(atmosphere, pressure, u)*u
        heating -= (2*tk.kinetic_energy @ (difference*ground_force)) / (cp*pressure[:, None])
    return heating


def update_winds_rbf(atmosphere):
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

    # surface friction and the sponge (see damping_rates)
    friction, sponge = damping_rates(atmosphere.levels, boundary_land_fraction(atmosphere), atmosphere)
    u /= 1 + friction*dt
    v /= 1 + friction*dt
    if SPONGE_WAVES_ONLY:
        u_mean, v_mean = zonal_mean_at_boundaries(atmosphere, u), zonal_mean_at_boundaries(atmosphere, v)
        u = u_mean/(1 + SPONGE_MEAN_FRACTION*sponge*dt) + (u - u_mean)/(1 + sponge*dt)
        v = v_mean/(1 + SPONGE_MEAN_FRACTION*sponge*dt) + (v - v_mean)/(1 + sponge*dt)
    else:
        u /= 1 + sponge*dt
        v /= 1 + sponge*dt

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
