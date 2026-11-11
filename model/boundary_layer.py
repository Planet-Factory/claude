'''The boundary layer: the turbulent mixing of heat, water and momentum in
the lowest kilometre or two of the air, by the eddies the ground stirs up
(by day, as rising thermals; by wind, as the drag of the ground). Without it
the heat the ground gives the air stays in the lowest layer (unless that
becomes unstable), and the drag of the ground is spread through the lowest
~3 km as a fixed damping (dynamics.damping_rates).

With BOUNDARY_LAYER on ([physics] boundary_layer), the scheme is a K-profile
one, as in Frierson, Held and Zurita-Gotor's (2006) grey moist model (after
Troen and Mahrt 1986, and Holtslag and Boville 1993):
  - the top of the boundary layer, h, is where the bulk Richardson number of
    the air above the lowest layer, g z (theta_v(z) - theta_v(surface)) /
    (theta_v(surface) |V(z)|^2), reaches CRITICAL_RICHARDSON; by day the
    surface's air is warmer than the lowest layer's by the 'thermal excess'
    of rising thermals, so h grows with the heating;
  - inside it the eddy diffusivity is K(z) = kappa w z (1 - z/h)^2, with w
    the friction velocity u* (from the drag of the ground, sqrt(C_D) |V|)
    or, by day, the larger velocity of the convection that the heating
    drives (u*^3 + 0.6 w*^3)^(1/3); at night, in stable air, divided by
    (1 + 5 z/L) (L the Monin-Obukhov length);
  - dry static energy (cp T + g z, so energy is conserved) and water vapour
    are mixed through each column of pixels, and the wind through each
    column at the boundaries (with the mean of its two pixels'
    diffusivities), implicitly (stable for any timestep), each conserving
    the column's total;
  - the drag of the ground acts on the lowest layer only, by the bulk
    formula rho C_D |v| v (C_D: claude_constants.DRAG_COEFFICIENT_LAND and
    _SEA), instead of the fixed damping: the mixing carries it upwards.
The height of the boundary layer is kept for each pixel (boundary_layer_height).
'''
import numpy as np

import claude_constants as constants
from claude_constants import SPEC_GAS_CONST, SPEC_HC_DRY_AIR

# the scheme on (True) or off (False: the fixed friction of dynamics.damping_rates, and no mixing)
BOUNDARY_LAYER = True
# the bulk Richardson number at the top of the boundary layer (Frierson et al. 2006: 1)
CRITICAL_RICHARDSON = 1.0
VON_KARMAN = 0.4
# the thermal excess of rising air over the surface, by day: THERMAL_EXCESS x
# the surface's heat flux / (rho cp w) (Holtslag and Boville 1993: 8.5), at most MAX_THERMAL_EXCESS K
THERMAL_EXCESS = 8.5
MAX_THERMAL_EXCESS = 3.0
MAX_MOISTURE_EXCESS = 0.003         # kg/kg
# the highest the boundary layer can reach (sigma): ~5 km
HIGHEST_TOP = 0.5
# the least wind (m/s) in the bulk Richardson number and drag (gusts)
MIN_WIND = 1.0


def wind_speeds(atmosphere):
    '''the wind speed in every layer at the pixels (interpolated as 3D vectors, as dynamics.update_surface_wind)'''
    ops = atmosphere.ops
    u, v = atmosphere.boundary_fields.wind_u, atmosphere.boundary_fields.wind_v
    n = atmosphere.n_levels
    # (boundaries x layers x 3) -> (pixels x layers x 3)
    wind = u[:, :, None]*ops.boundary_east[:, None, :] + v[:, :, None]*ops.boundary_south[:, None, :]
    at_pixels = (ops.boundary_to_pixel @ wind.reshape(len(u), n*3)).reshape(-1, n, 3)
    return np.linalg.norm(at_pixels, axis=2)


def drag_coefficient(land):
    return land*constants.DRAG_COEFFICIENT_LAND + (1 - land)*constants.DRAG_COEFFICIENT_SEA


def update(atmosphere):
    '''work out the mixing (the boundary layer's height and the diffusivity
    on each interface of each pixel), and mix heat and water through it.
    Called once each timestep, after the surface fluxes (thermodynamics.update_temp)'''
    if not BOUNDARY_LAYER:
        return
    fields = atmosphere.pixel_fields
    dt = atmosphere.dt
    g = constants.GRAVITY
    kappa = SPEC_GAS_CONST/SPEC_HC_DRY_AIR
    sigma = atmosphere.levels
    surface_pressure = np.exp(fields.surface_pressure)
    temp = fields.air_temp
    q = np.maximum(fields.humidity, 0.0)
    # heights of the layers' middles above the ground, and of the interfaces between them
    height = np.maximum(fields.geopotential/g - fields.surface_height[:, None], 1.0)
    interface_height = 0.5*(height[:, :-1] + height[:, 1:])
    theta_v = temp/sigma[None, :]**kappa*(1 + 0.61*q)
    speed = np.maximum(wind_speeds(atmosphere), MIN_WIND)

    # the surface: friction velocity, the heat flux (W/m^2: sensible, and the latent's buoyancy), stability
    density = surface_pressure/(SPEC_GAS_CONST*temp[:, 0]/sigma[0]**kappa)
    friction_velocity = np.sqrt(drag_coefficient(fields.land_fraction))*speed[:, 0]
    heat_flux = fields.sensible_heat_flux + 0.61*temp[:, 0]*SPEC_HC_DRY_AIR*fields.evaporation
    kinematic = heat_flux/(density*SPEC_HC_DRY_AIR)                     # (K m/s)
    unstable = kinematic > 0
    # the Monin-Obukhov length (m): positive in stable air
    obukhov = -friction_velocity**3*theta_v[:, 0]/(VON_KARMAN*g*np.where(kinematic == 0, 1e-12, kinematic))
    excess = np.where(unstable, np.minimum(THERMAL_EXCESS*kinematic/np.maximum(friction_velocity, 0.1),
                                           MAX_THERMAL_EXCESS), 0.0)
    surface_theta = theta_v[:, 0] + excess
    # (kept for convection's rising air: see moisture.CONVECTION_PARCEL_EXCESS; the moisture's as Holtslag and Boville)
    fields.thermal_excess[:] = excess
    fields.moisture_excess[:] = np.where(unstable, np.minimum(
        THERMAL_EXCESS*np.maximum(fields.evaporation, 0.0)/(density*np.maximum(friction_velocity, 0.1)), MAX_MOISTURE_EXCESS), 0.0)

    # the top of the boundary layer: where the bulk Richardson number reaches the critical value
    richardson = g*height*(theta_v - surface_theta[:, None])/(surface_theta[:, None]*speed**2)
    richardson[:, 0] = np.minimum(richardson[:, 0], CRITICAL_RICHARDSON - 1e-6)
    above = richardson >= CRITICAL_RICHARDSON
    above[:, sigma < HIGHEST_TOP] = True
    first = np.argmax(above, axis=1)                                   # (the first layer above the top)
    first = np.where(above.any(axis=1), np.maximum(first, 1), len(sigma) - 1)
    rows = np.arange(len(first))
    r0, r1 = richardson[rows, first - 1], richardson[rows, first]
    z0, z1 = height[rows, first - 1], height[rows, first]
    fraction = np.clip((CRITICAL_RICHARDSON - r0)/np.maximum(r1 - r0, 1e-9), 0.0, 1.0)
    top = z0 + fraction*(z1 - z0)
    fields.boundary_layer_height[:] = top

    # the diffusivity (m^2/s) on each interface inside the boundary layer
    convective = np.where(unstable, np.cbrt(np.maximum(g/theta_v[:, 0]*kinematic*top, 0.0)), 0.0)
    velocity = np.cbrt(friction_velocity**3 + 0.6*convective**3)
    z = interface_height
    shape = z*np.clip(1 - z/top[:, None], 0.0, 1.0)**2
    stable_factor = np.where(unstable[:, None], 1.0, 1/(1 + 5*z/np.maximum(np.abs(obukhov), 1.0)[:, None]))
    diffusivity = VON_KARMAN*velocity[:, None]*shape*stable_factor
    # as a conductance between layers (kg m^-2 s^-1): rho K / dz
    interface_density = surface_pressure[:, None]*atmosphere.interfaces[None, 1:-1] \
        / (SPEC_GAS_CONST*0.5*(temp[:, :-1] + temp[:, 1:]))
    conductance = interface_density*diffusivity/np.maximum(height[:, 1:] - height[:, :-1], 1.0)
    atmosphere.boundary_layer_conductance = conductance

    # mix dry static energy (cp T + g z) and water vapour
    mass = surface_pressure[:, None]*atmosphere.layer_thickness[None, :]/g
    geopotential = fields.geopotential
    static = SPEC_HC_DRY_AIR*temp + geopotential
    static = diffuse(static, mass, conductance, dt)
    fields.air_temp[:] = (static - geopotential)/SPEC_HC_DRY_AIR
    if np.any(fields.humidity):
        fields.humidity[:] = diffuse(fields.humidity, mass, conductance, dt)


def boundary_conductance(atmosphere):
    '''the mixing at the boundaries (the mean of their two pixels'), for the wind (see dynamics.update_winds)'''
    conductance = getattr(atmosphere, 'boundary_layer_conductance', None)
    if conductance is None:
        return None
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
    return 0.5*(conductance[first] + conductance[second])


def diffuse(values, mass, conductance, dt):
    '''one implicit (backward Euler) step of vertical diffusion of values
    (rows: columns; columns: layers, from the ground up), with the layers'
    masses (kg/m^2) and the conductances between them (kg m^-2 s^-1, one
    fewer column): m_k (x_k' - x_k) = dt (c_k (x'_k+1 - x'_k) - c_k-1 (x'_k - x'_k-1)).
    It keeps sum(m x) of each column exactly. Solved by the Thomas algorithm,
    all columns at once'''
    n = values.shape[1]
    c = dt*conductance
    lower = np.zeros_like(values)           # (coefficient of x'_k-1)
    upper = np.zeros_like(values)           # (of x'_k+1)
    lower[:, 1:] = -c
    upper[:, :-1] = -c
    diagonal = mass.copy()
    diagonal[:, :-1] += c
    diagonal[:, 1:] += c
    right = mass*values
    # forward sweep
    upper_prime = np.empty_like(values)
    right_prime = np.empty_like(values)
    upper_prime[:, 0] = upper[:, 0]/diagonal[:, 0]
    right_prime[:, 0] = right[:, 0]/diagonal[:, 0]
    for k in range(1, n):
        denominator = diagonal[:, k] - lower[:, k]*upper_prime[:, k - 1]
        upper_prime[:, k] = upper[:, k]/denominator
        right_prime[:, k] = (right[:, k] - lower[:, k]*right_prime[:, k - 1])/denominator
    result = np.empty_like(values)
    result[:, -1] = right_prime[:, -1]
    for k in range(n - 2, -1, -1):
        result[:, k] = right_prime[:, k] - upper_prime[:, k]*result[:, k + 1]
    return result
