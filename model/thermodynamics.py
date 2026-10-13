'''The temperature equation: heating and cooling of the air and the ground
by radiation, by compression and expansion of the air, and by the flow of
heat from the ground into the air. Calculated for every pixel at once.'''
import numpy as np

from claude_constants import (SPEC_GAS_CONST,
                              SPEC_HC_DRY_AIR,
                              STEFAN_BOLTZMANN,
                              SURFACE_HEAT_TRANSFER_COEFF,
                              SURFACE_MIN_WIND_SPEED)
import claude_constants as constants


def update_temp(atmosphere, sun_lon: float, time: float = 0.0, compression: bool = True):
    '''radiation, adiabatic heating/cooling, and the surface heat flux, for
    every pixel at once. (With compression False, the heating and cooling
    by compression and expansion of the air is left out: with the 'trisk'
    scheme it is calculated with the winds, see dynamics.conversion_heating.)

    NB the grey radiation model here is based on Frierson, Held, and
    Zurita-Gotor, J. of the Atmos. Sci. (2006), with some modifications
    https://www.gfdl.noaa.gov/bibliography/related_files/dmwf0601.pdf'''

    fields = atmosphere.pixel_fields
    dt = atmosphere.dt
    kappa = SPEC_GAS_CONST/SPEC_HC_DRY_AIR
    air_temp = fields.air_temp
    surface_pressure = np.exp(fields.surface_pressure)[:, None]

    # each layer transmits a fraction exp(-optical thickness) of the
    # radiation passing through it, and emits the rest of what a black
    # body at the layer's temperature would emit
    transmission = np.exp(-(atmosphere.optical_depth[:, :-1] - atmosphere.optical_depth[:, 1:]))
    emission = STEFAN_BOLTZMANN * air_temp**4 * (1 - transmission)

    # calculate LW upward radiation on the interfaces, starting with
    # thermal radiation from the surface, then add contributions from
    # successive layers
    upward_radiation = np.zeros((len(atmosphere.pixels), atmosphere.n_levels + 1))
    upward_radiation[:, 0] = STEFAN_BOLTZMANN*(fields.ground_temp**4)
    for k in range(atmosphere.n_levels):
        upward_radiation[:, k+1] = upward_radiation[:, k]*transmission[:, k] + emission[:, k]

    # calculate LW downward radiation, starting with thermal radiation
    # from top layer, then add contributions from successive layers,
    # working down through the atmosphere
    # NB downward radiation is defined as 0 at top-of-atmosphere
    # (incoming radiation is shortwave)
    downward_radiation = np.zeros_like(upward_radiation)
    for k in range(atmosphere.n_levels)[::-1]:
        downward_radiation[:, k] = downward_radiation[:, k+1]*transmission[:, k] + emission[:, k]

    # insolation: sunlight arriving at the ground (before reflection) is
    # LUMINOSITY x cos(angle of the sun from overhead), where that is positive.
    # The sun is overhead at latitude 'declination', which moves between
    # +AXIAL_TILT and -AXIAL_TILT over a year, giving the seasons (time 0 is
    # the northern spring equinox, when the sun is overhead at the equator)
    declination = np.radians(constants.AXIAL_TILT) * np.sin(2 * np.pi * time / constants.YEAR)
    # (sin(longitude - sun_lon) is the cosine of the 'hour angle': 1 where it is midday)
    cos_hour_angle = np.sin(atmosphere.pixel_longitude - sun_lon)
    cos_sun_angle = np.cos(atmosphere.pixel_colatitude) * np.sin(declination) \
        + np.sin(atmosphere.pixel_colatitude) * np.cos(declination) * cos_hour_angle
    solar = constants.LUMINOSITY * np.maximum(0, cos_sun_angle)
    fields.solar_heating[:] = solar

    # heating of each layer by the net LW flux into it through its lower
    # interface minus that out through its upper interface:
    # dT/dt = (g / (cp * ps)) * (flux difference) / (sigma thickness)
    net_flux = upward_radiation - downward_radiation
    heating = constants.GRAVITY * (net_flux[:, :-1] - net_flux[:, 1:]) / \
        (SPEC_HC_DRY_AIR * surface_pressure * atmosphere.layer_thickness)

    # adiabatic term is kappa*T*omega/p, with omega/p from Satoh eq. 3.3.60:
    # omega/p = sigma_dot/sigma + d(ln ps)/dt + v.grad(ln ps). The
    # sigma_dot/sigma part is included in the vertical advection of
    # potential temperature (see advection.calculate_vertical_advection)
    omega_over_p = fields.dlogps_dt[:, None] + fields.v_grad_logps if compression else 0.0
    air_temp += (SPEC_GAS_CONST*air_temp*omega_over_p/SPEC_HC_DRY_AIR + heating) * dt

    # sensible heat flux from the ground into the lowest layer, from the
    # bulk formula H = density * cp * C_H * |V| * (T_ground - T_air), with
    # T_air the lowest layer's air brought (adiabatically) down to the ground
    surface_pressure = surface_pressure[:, 0]
    exner_lowest = atmosphere.levels[0]**kappa
    surface_air_temp = air_temp[:, 0] / exner_lowest
    air_density = surface_pressure / (SPEC_GAS_CONST * surface_air_temp)
    wind_speed = np.sqrt(fields.surface_wind_speed**2 + SURFACE_MIN_WIND_SPEED**2)
    exchange = air_density * SPEC_HC_DRY_AIR * SURFACE_HEAT_TRANSFER_COEFF * wind_speed
    # heat capacity (per unit area) of the lowest layer, as felt by surface_air_temp
    air_heat_capacity = SPEC_HC_DRY_AIR * surface_pressure * atmosphere.layer_thickness[0] / constants.GRAVITY * exner_lowest
    # solved implicitly, so the ground and air cannot overshoot each
    # other whatever the timestep
    fields.sensible_heat_flux[:] = exchange * (fields.ground_temp - surface_air_temp) / \
        (1 + dt * exchange * (1/fields.ground_heat_capacity + 1/air_heat_capacity))
    air_temp[:, 0] += dt * fields.sensible_heat_flux * constants.GRAVITY / \
        (SPEC_HC_DRY_AIR * surface_pressure * atmosphere.layer_thickness[0])

    fields.ground_temp += dt * (
        (1-fields.albedo)*solar +
        downward_radiation[:, 0] - upward_radiation[:, 0]
        - fields.sensible_heat_flux
    ) / fields.ground_heat_capacity


def energy_budget(atmosphere):
    '''the planet's global-mean energy budget now (useful when designing a
    planet: averaged over a year, once the climate has settled, the sunlight
    absorbed and the heat radiated to space should balance):
        absorbed:   sunlight absorbed, W/m^2 (after reflection)
        outgoing:   longwave (heat) radiation leaving the top of the atmosphere, W/m^2
        surface:    mean ground temperature, K
        surface_air: mean temperature of the lowest layer, brought down to the ground, K
        air:        mean temperature of the whole atmosphere (weighted by mass), K'''
    fields = atmosphere.pixel_fields
    area = atmosphere.pixel_area
    transmission = np.exp(-(atmosphere.optical_depth[:, :-1] - atmosphere.optical_depth[:, 1:]))
    outgoing = STEFAN_BOLTZMANN*fields.ground_temp**4
    for k in range(atmosphere.n_levels):
        outgoing = outgoing*transmission[:, k] + STEFAN_BOLTZMANN*fields.air_temp[:, k]**4*(1 - transmission[:, k])
    mass = np.exp(fields.surface_pressure)[:, None]*atmosphere.layer_thickness[None, :]*area[:, None]
    mean = lambda values: np.sum(values*area)/np.sum(area)
    return {'absorbed': mean((1 - fields.albedo)*fields.solar_heating), 'outgoing': mean(outgoing),
            'surface': mean(fields.ground_temp),
            'surface_air': mean(fields.air_temp[:, 0]/atmosphere.levels[0]**(SPEC_GAS_CONST/SPEC_HC_DRY_AIR)),
            'air': np.sum(fields.air_temp*mass)/np.sum(mass)}
