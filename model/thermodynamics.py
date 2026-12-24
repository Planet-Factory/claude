'''The temperature equation: heating and cooling of the air and the ground
by radiation, and by the flow of heat from the ground into the air. Calculated for every pixel at once.'''
import numpy as np

from claude_constants import (SPEC_GAS_CONST,
                              SPEC_HC_DRY_AIR,
                              STEFAN_BOLTZMANN,
                              SURFACE_HEAT_TRANSFER_COEFF,
                              SURFACE_MIN_WIND_SPEED)
import claude_constants as constants
import moisture


def solar_declination(time: float) -> float:
    """Latitude of the overhead sun in radians, from the spring equinox.

    For a circular orbit the component of the star direction along the
    spin axis is sin(tilt) sin(orbital longitude). See Berger (1978),
    https://doi.org/10.1175/1520-0469(1978)035<2362:LTVODI>2.0.CO;2
    The original approximation varies the latitude itself sinusoidally.
    """
    tilt = np.radians(constants.AXIAL_TILT)
    phase = np.sin(2 * np.pi * time / constants.YEAR)
    if constants.SEASONS == 'circular':
        return np.arcsin(np.sin(tilt) * phase)
    return tilt * phase


def update_temp(atmosphere, sun_lon: float, time: float = 0.0):
    '''radiation and the surface heat fluxes (sensible, and latent: the heat
    taken by evaporation, see moisture.surface_fluxes), for every pixel at
    once. (The heating and cooling by compression and expansion of the air
    is calculated with the winds: see dynamics.conversion_heating.)

    NB the grey radiation model here is based on Frierson, Held, and
    Zurita-Gotor, J. of the Atmos. Sci. (2006), with some modifications
    https://www.gfdl.noaa.gov/bibliography/related_files/dmwf0601.pdf'''

    fields = atmosphere.pixel_fields
    dt = atmosphere.dt
    kappa = SPEC_GAS_CONST/SPEC_HC_DRY_AIR
    air_temp = fields.air_temp
    surface_pressure = np.exp(fields.surface_pressure)[:, None]
    # (the greenhouse effect from the gases in the air now: see update_optical_depth)
    update_optical_depth(atmosphere, advance=True)

    # the longwave (heat) radiation up and down through each interface, in one band or two (see longwave_fluxes)
    upward_radiation, downward_radiation = longwave_fluxes(atmosphere)
    fields.outgoing_longwave[:] = upward_radiation[:, -1]
    fields.surface_longwave[:] = upward_radiation[:, 0] - downward_radiation[:, 0]

    # insolation: sunlight arriving at the ground (before reflection) is
    # LUMINOSITY x cos(angle of the sun from overhead), where that is positive.
    # The sun is overhead at latitude 'declination', which moves between
    # +AXIAL_TILT and -AXIAL_TILT over a year, giving the seasons (time 0 is
    # the northern spring equinox, when the sun is overhead at the equator)
    declination = solar_declination(time)
    if not constants.SPIN_UP_SEASONS and getattr(atmosphere, 'sea_depth_fraction', 1.0) < 1:
        # (spinning up without seasons: see constants.SPIN_UP_SEASONS)
        declination = 0.0
    # (sin(longitude - sun_lon) is the cosine of the 'hour angle': 1 where it is midday)
    cos_hour_angle = np.sin(atmosphere.pixel_longitude - sun_lon)
    cos_sun_angle = np.cos(atmosphere.pixel_colatitude) * np.sin(declination) \
        + np.sin(atmosphere.pixel_colatitude) * np.cos(declination) * cos_hour_angle
    solar = constants.LUMINOSITY * np.maximum(0, cos_sun_angle)
    fields.solar_heating[:] = solar
    # the part of it absorbed by the air's water vapour, warming the air (the rest goes on to the clouds and ground)
    if moisture.VAPOUR_ABSORBS_SUNLIGHT and moisture.has_water(atmosphere):
        fields.sunlight_in_air[:] = moisture.sunlight_in_air(atmosphere, solar, cos_sun_angle)
    else:
        fields.sunlight_in_air[:] = 0.0

    # heating of each layer by the net LW flux into it through its lower
    # interface minus that out through its upper interface:
    # dT/dt = (g / (cp * ps)) * (flux difference) / (sigma thickness)
    net_flux = upward_radiation - downward_radiation
    heating = constants.GRAVITY * (net_flux[:, :-1] - net_flux[:, 1:]) / \
        (SPEC_HC_DRY_AIR * surface_pressure * atmosphere.layer_thickness)

    air_temp += heating * dt

    # sensible heat flux from the ground into the lowest layer, from the
    # bulk formula H = density * cp * C_H * |V| * (T_ground - T_air), with
    # T_air the lowest layer's air brought (adiabatically) down to the ground
    surface_pressure = surface_pressure[:, 0]
    exner_lowest = atmosphere.levels[0]**kappa
    surface_air_temp = air_temp[:, 0] / exner_lowest
    air_density = surface_pressure / (SPEC_GAS_CONST * surface_air_temp)
    wind_speed = np.sqrt(fields.surface_wind_speed**2 + SURFACE_MIN_WIND_SPEED**2)
    # (how stable the air just above the ground is: stronger exchange by day,
    # weaker on still nights; see constants.SURFACE_STABILITY. Applied as a
    # factor on the wind speed, so evaporation has it too)
    height = np.maximum(fields.geopotential[:, 0]/constants.GRAVITY - fields.surface_height, 10.0)
    richardson = constants.GRAVITY*height*(surface_air_temp - fields.ground_temp) \
        / (0.5*(surface_air_temp + fields.ground_temp)*wind_speed**2)
    if constants.SURFACE_STABILITY:
        wind_speed = wind_speed*stability_factor(richardson)
    exchange = air_density * SPEC_HC_DRY_AIR * heat_transfer_coefficient(atmosphere) * wind_speed
    # heat capacity (per unit area) of the lowest layer, as felt by surface_air_temp
    air_heat_capacity = SPEC_HC_DRY_AIR * surface_pressure * atmosphere.layer_thickness[0] / constants.GRAVITY * exner_lowest
    # solved implicitly, so the ground and air cannot overshoot each
    # other whatever the timestep
    fields.sensible_heat_flux[:] = exchange * (fields.ground_temp - surface_air_temp) / \
        (1 + dt * exchange * (1/fields.ground_heat_capacity + 1/air_heat_capacity))
    air_temp[:, 0] += dt * fields.sensible_heat_flux * constants.GRAVITY / \
        (SPEC_HC_DRY_AIR * surface_pressure * atmosphere.layer_thickness[0])

    # evaporation, and the heat it takes from the ground
    if moisture.EVAPORATION and moisture.has_water(atmosphere):
        latent_heat_flux = moisture.surface_fluxes(atmosphere, surface_air_temp, wind_speed, surface_pressure)
    else:
        latent_heat_flux = 0.0

    into_ground = sunlight_absorbed(atmosphere, solar - fields.sunlight_in_air) + \
        downward_radiation[:, 0] - upward_radiation[:, 0] - fields.sensible_heat_flux - latent_heat_flux
    if constants.GROUND_LAYERS == 2:
        # the land's surface layer gives heat to (or takes it from) the deep
        # layer below it (see constants.GROUND_LAYERS), solved implicitly
        deep = fields.deep_ground_temp
        deep[:] = np.where(deep > 0, deep, fields.ground_temp)
        omega = 2*np.pi/constants.DAY
        conductance = fields.land_fraction*omega*constants.GROUND_DAILY_HEAT_CAPACITY      # (W m^-2 K^-1 of the pixel)
        deep_capacity = np.maximum(fields.land_fraction, 1e-9)*2*np.pi*constants.GROUND_DAILY_HEAT_CAPACITY
        surface = fields.ground_temp + dt*into_ground/fields.ground_heat_capacity
        # (the two layers relax towards each other, keeping their total heat)
        total = fields.ground_heat_capacity*surface + deep_capacity*deep
        weight = conductance*dt*(1/fields.ground_heat_capacity + 1/deep_capacity)
        difference = (surface - deep)/(1 + weight)
        mean = total/(fields.ground_heat_capacity + deep_capacity)
        fields.ground_temp[:] = mean + difference*deep_capacity/(fields.ground_heat_capacity + deep_capacity)
        deep[:] = mean - difference*fields.ground_heat_capacity/(fields.ground_heat_capacity + deep_capacity)
    else:
        fields.ground_temp += dt*into_ground/fields.ground_heat_capacity

    # the air 2 m above the ground (diagnosed: see air_temp_2m)
    fields.air_temp_2m[:] = air_temp_2m(atmosphere, air_temp[:, 0]/exner_lowest, height, richardson)


def heat_transfer_coefficient(atmosphere):
    '''the bulk coefficient for the exchange of heat (and water) between the
    ground and the lowest layer of air, each pixel: the sea's
    (SURFACE_HEAT_TRANSFER_COEFF) and the land's (constants.SURFACE_HEAT_TRANSFER_COEFF_LAND,
    0: the same), in proportion'''
    land_coefficient = constants.SURFACE_HEAT_TRANSFER_COEFF_LAND or SURFACE_HEAT_TRANSFER_COEFF
    land = atmosphere.pixel_fields.land_fraction
    return land*land_coefficient + (1 - land)*SURFACE_HEAT_TRANSFER_COEFF


def stability_factor(richardson):
    '''the factor on the surface's exchange coefficient for how stable the
    air just above it is (see constants.SURFACE_STABILITY)'''
    stable = 1/(1 + constants.STABLE_RICHARDSON_FACTOR*np.maximum(richardson, 0.0))
    unstable = 1 + 15*np.maximum(-richardson, 0.0)/(1 + 10*np.sqrt(np.maximum(-richardson, 0.0)))
    return np.where(richardson > 0, stable, unstable)


def air_temp_2m(atmosphere, lowest_air, height, richardson):
    '''the temperature of the air 2 m above the ground (K), between the
    ground's (and sea's) surface temperature and the lowest layer's air
    (brought down to the ground's pressure: lowest_air, at height metres up),
    by Monin-Obukhov similarity: T(z) - T_ground in proportion to
    ln(z / z0h) - psi_h(z / L), with z0h the roughness length for heat (the
    land's and the sea's, in proportion: constants.ROUGHNESS_HEAT_*) and the
    Obukhov length L from the bulk Richardson number (stable: z/L = Ri /
    (1 - 5 Ri), at most ~19; unstable: z/L = Ri). On a still, clear night it
    is nearly the ground's temperature; by day, between the two. (Weather
    stations measure at 2 m: this is what the climate tool compares with them)'''
    fields = atmosphere.pixel_fields
    land = fields.land_fraction
    roughness = np.exp(land*np.log(constants.ROUGHNESS_HEAT_LAND) + (1 - land)*np.log(constants.ROUGHNESS_HEAT_SEA))
    ri = np.clip(richardson, -10.0, 0.19)
    zeta = np.where(ri > 0, ri/(1 - 5*ri), ri)            # (height / L)

    def psi(z):
        x = np.sqrt(np.sqrt(np.maximum(1 - 16*z, 1.0)))
        return np.where(z > 0, -5*z, 2*np.log((1 + x*x)/2))
    share = (np.log(2.0/roughness) - psi(zeta*2.0/height))/(np.log(height/roughness) - psi(zeta))
    ground = fields.ground_temp
    return ground + np.clip(share, 0.0, 1.0)*(lowest_air - ground)


def longwave_fluxes(atmosphere):
    '''the longwave radiation upward and downward through each interface
    (W/m^2; pixels x interfaces, from the ground up), in one band (grey),
    grey with a band of water vapour's own (constants.VAPOUR_BAND_SHARE), or
    two or three (see constants.LONGWAVE_BANDS)'''
    fields = atmosphere.pixel_fields
    ground = STEFAN_BOLTZMANN*fields.ground_temp**4
    air = STEFAN_BOLTZMANN*fields.air_temp**4
    if constants.LONGWAVE_BANDS == 3:
        return three_band_fluxes(atmosphere, ground, air)
    if constants.LONGWAVE_BANDS != 2:
        share = constants.VAPOUR_BAND_SHARE
        if share <= 0:
            return band_fluxes(atmosphere.optical_depth, ground, air)
        # (grey, and a share in water vapour's band: see constants.VAPOUR_BAND_SHARE)
        grey_up, grey_down = band_fluxes(constants.VAPOUR_BAND_GREY_SCALE*atmosphere.optical_depth,
                                         (1 - share)*ground, (1 - share)*air)
        vapour_up, vapour_down = band_fluxes(constants.VAPOUR_BAND_ABSORPTION*vapour_path(atmosphere)
                                             + cloud_optical_depth(atmosphere), share*ground, share*air)
        return grey_up + vapour_up, grey_down + vapour_down
    clouds = cloud_optical_depth(atmosphere)
    window = constants.WINDOW_FRACTION
    opaque_up, opaque_down = band_fluxes(constants.OPAQUE_DEPTH_SCALE*atmosphere.optical_depth + clouds,
                                         (1 - window)*ground, (1 - window)*air)
    window_up, window_down = band_fluxes(window_optical_depth(atmosphere) + clouds, window*ground, window*air)
    return opaque_up + window_up, opaque_down + window_down


_planck_table = {}


def planck_shares(temp):
    '''each band's share (window, carbon dioxide's, water vapour's strong,
    water vapour's weak: the rest) of a black body's emission at temp (K),
    from Planck's law over constants.BAND_WAVENUMBERS (tabulated once, from
    50 to 500 K, and interpolated)'''
    key = str(constants.BAND_WAVENUMBERS)
    if key not in _planck_table:
        h, c, k = 6.62607015e-34, 2.99792458e8, 1.380649e-23
        nu = np.linspace(1.0, 5000.0, 50000)*100.0                  # (m^-1)
        grid = np.arange(50.0, 501.0)
        shares = np.zeros((len(grid), 4))
        for i, t in enumerate(grid):
            radiance = nu**3/np.expm1(h*c*nu/(k*t))
            total = np.trapezoid(radiance, nu)
            for j, name in enumerate(('window', 'co2', 'strong')):
                for low, high in constants.BAND_WAVENUMBERS[name]:
                    inside = (nu >= low*100) & (nu < high*100)
                    shares[i, j] += np.trapezoid(radiance[inside], nu[inside])/total
            shares[i, 3] = 1 - shares[i, :3].sum()
        _planck_table[key] = (grid, shares)
    grid, shares = _planck_table[key]
    return [np.interp(temp, grid, shares[:, j]) for j in range(4)]


def three_band_fluxes(atmosphere, ground, air):
    '''the longwave fluxes with three bands, each from the gases in the air
    (see constants.LONGWAVE_BANDS): the window, carbon dioxide's band and
    water vapour's (as a weak and a strong band: VAPOUR_STRONG_FRACTION)'''
    fields = atmosphere.pixel_fields
    clouds = cloud_optical_depth(atmosphere)
    scale = atmosphere.greenhouse_pressure_scale[:, None]
    window = constants.WINDOW_FRACTION
    co2 = constants.CO2_BAND_FRACTION
    strong = constants.VAPOUR_STRONG_FRACTION
    vapour = 1 - window - co2 - strong
    if constants.PLANCK_BANDS:
        # (each body's shares from its own temperature: see constants.PLANCK_BANDS)
        ground_shares = planck_shares(fields.ground_temp)
        air_shares = planck_shares(fields.air_temp)
        shares = [(g, a) for g, a in zip(ground_shares, air_shares)]
    else:
        shares = [(window, window), (co2, co2), (strong, strong), (vapour, vapour)]
    # the window: well-mixed gases and the water vapour continuum (each layer's own humidity)
    q = np.maximum(fields.humidity, 0.0) if moisture.has_water(atmosphere) else np.zeros_like(fields.air_temp)
    continuum = constants.WINDOW_VAPOUR_DEPTH*(q/constants.VAPOUR_REFERENCE_HUMIDITY)**2
    if constants.WINDOW_CONTINUUM_TEMPERATURE > 0:
        # (weaker in warmer air: see constants.WINDOW_CONTINUUM_TEMPERATURE)
        continuum = continuum*np.exp(constants.WINDOW_CONTINUUM_TEMPERATURE*(1/fields.air_temp - 1/288.0))
    # (the well-mixed gases' share of the window grows with them as carbon dioxide's band does: see CO2_BAND_GAS_EXPONENT)
    per_sigma = constants.WINDOW_GAS_DEPTH*constants.GREENHOUSE_GASES**constants.CO2_BAND_GAS_EXPONENT + continuum
    window_depth = from_top(scale*per_sigma*atmosphere.layer_thickness[None, :])
    # carbon dioxide's band: linear in pressure
    co2_depth = scale*constants.CO2_BAND_DEPTH*constants.GREENHOUSE_GASES**constants.CO2_BAND_GAS_EXPONENT         * atmosphere.interfaces[None, :]
    # water vapour's bands: each layer's water, broadened by its pressure
    path = vapour_path(atmosphere)
    vapour_depth = constants.VAPOUR_BAND_ABSORPTION*path
    strong_depth = constants.VAPOUR_STRONG_ABSORPTION*path
    up, down = 0.0, 0.0
    for (ground_share, air_share), depth in zip(shares, (window_depth, co2_depth, strong_depth, vapour_depth)):
        band_up, band_down = band_fluxes(depth + clouds, ground_share*ground, air_share*air)
        up, down = up + band_up, down + band_down
    return up, down


def vapour_path(atmosphere):
    '''the path of water vapour from the top down to each interface (kg/m^2),
    each layer's broadened by its pressure (/ 1000 hPa), ^VAPOUR_BAND_EXPONENT:
    water vapour's bands' optical depth, per m^2/kg of absorption'''
    fields = atmosphere.pixel_fields
    q = np.maximum(fields.humidity, 0.0) if moisture.has_water(atmosphere) else np.zeros_like(fields.air_temp)
    surface = np.exp(fields.surface_pressure)[:, None]
    water = q*surface*atmosphere.layer_thickness[None, :]/constants.GRAVITY
    return from_top(water*surface*atmosphere.levels[None, :]/1E5)**constants.VAPOUR_BAND_EXPONENT


def band_fluxes(depth, ground, air):
    '''the radiation of one band up and down through each interface, for the
    optical depth from the top down to each interface, depth, with the
    ground and each layer emitting ground and air (W/m^2) as black bodies
    would in this band. Each layer transmits a fraction exp(-its optical
    thickness) of the radiation passing through it, and emits the rest of
    what a black body at its temperature would. Upward: from the ground's
    emission, adding each layer's going up; downward: none from space (the
    sunlight is shortwave), adding each layer's going down'''
    transmission = np.exp(-(depth[:, :-1] - depth[:, 1:]))
    emission = air*(1 - transmission)
    n_levels = air.shape[1]
    upward = np.zeros((len(air), n_levels + 1))
    upward[:, 0] = ground
    for k in range(n_levels):
        upward[:, k+1] = upward[:, k]*transmission[:, k] + emission[:, k]
    downward = np.zeros_like(upward)
    for k in range(n_levels)[::-1]:
        downward[:, k] = downward[:, k+1]*transmission[:, k] + emission[:, k]
    return upward, downward


def from_top(layers):
    '''the optical depth from the top down to each interface, from each layer's own (pixels x layers)'''
    depth = np.zeros((len(layers), layers.shape[1] + 1))
    depth[:, :-1] = np.cumsum(layers[:, ::-1], axis=1)[:, ::-1]
    return depth


def cloud_optical_depth(atmosphere):
    '''the clouds' longwave optical depth from the top down to each interface
    (see constants.CLOUD_LONGWAVE_DEPTH): none without clouds'''
    fields = atmosphere.pixel_fields
    if constants.CLOUD_LONGWAVE_DEPTH <= 0 or not moisture.clouds_on(atmosphere):
        return 0.0
    thickness = constants.CLOUD_LONGWAVE_DEPTH
    if constants.COLD_CLOUDS_THINNER > 0:
        # (cold clouds hold little water: see constants.COLD_CLOUDS_THINNER)
        pressure = np.exp(fields.surface_pressure)[:, None]*atmosphere.levels[None, :]
        saturation = moisture.saturation_humidity(fields.air_temp, pressure)
        thickness = thickness*np.minimum(1.0, np.sqrt(saturation/constants.COLD_CLOUDS_THINNER))
    opaque = longwave_clouds(atmosphere)*(1 - np.exp(-thickness))
    return from_top(-np.log(np.maximum(1 - opaque, 1e-6)))


def longwave_clouds(atmosphere):
    '''the cloud fraction of each layer that holds in longwave radiation: all
    of it, or none below constants.CLOUD_LONGWAVE_HIGHEST_SIGMA'''
    fraction = atmosphere.pixel_fields.cloud_fraction
    if constants.CLOUD_LONGWAVE_HIGHEST_SIGMA < 1:
        fraction = np.where(atmosphere.levels[None, :] < constants.CLOUD_LONGWAVE_HIGHEST_SIGMA, fraction, 0.0)
    return fraction


def window_optical_depth(atmosphere):
    '''the optical depth of the atmospheric window from the top down to each
    interface, without clouds (see constants.LONGWAVE_BANDS): the well-mixed
    gases', evenly through the air, and water vapour's continuum, with the
    square of the humidity (the mean around the line of latitude)'''
    per_sigma = constants.WINDOW_GAS_DEPTH*constants.GREENHOUSE_GASES         * np.ones((len(atmosphere.pixel_area), atmosphere.n_levels))
    if moisture.has_water(atmosphere):
        humidity = zonal_mean(atmosphere, np.maximum(atmosphere.pixel_fields.humidity, 0.0))
        per_sigma = per_sigma + constants.WINDOW_VAPOUR_DEPTH*(humidity/constants.VAPOUR_REFERENCE_HUMIDITY)**2
    return from_top(atmosphere.greenhouse_pressure_scale[:, None]*per_sigma*atmosphere.layer_thickness[None, :])


def update_optical_depth(atmosphere, advance=False):
    '''the greenhouse effect computed from the gases in the air now
    (constants.GREENHOUSE_SCHEME 'computed'; with 'fixed' it was set once, by
    grid.set_radiation): the longwave optical depth of each layer is
        (a GREENHOUSE_GASES + b q) x its thickness in sigma
    (Byrne and O'Gorman 2013), a the well-mixed gases', b water vapour's
    (per unit specific humidity q), scaled for each pixel's surface pressure
    as the fixed greenhouse effect is (see grid.set_radiation). Stored as the
    optical depth from the top of the atmosphere down to each interface'''
    if constants.GREENHOUSE_SCHEME != 'computed':
        return
    fields = atmosphere.pixel_fields
    if constants.VAPOUR_PROFILE == 'column':
        # (from the water in the whole column, with the fixed greenhouse effect's shape: see VAPOUR_PROFILE)
        water = np.sum(np.maximum(fields.humidity, 0.0)*moisture.layer_mass(atmosphere), axis=1)
        if constants.VAPOUR_GREENHOUSE_DAYS > 0 and not advance and np.any(fields.greenhouse_days > 0):
            water = fields.greenhouse_water.copy()
        elif constants.VAPOUR_GREENHOUSE_DAYS > 0 and advance:
            # (averaged over time, see VAPOUR_GREENHOUSE_DAYS: the mean of all
            # the run so far until that is VAPOUR_GREENHOUSE_DAYS long, then
            # a running mean over the last VAPOUR_GREENHOUSE_DAYS; advanced
            # once each timestep)
            days = atmosphere.dt/constants.EARTH_DAY
            fields.greenhouse_days[:] = np.minimum(fields.greenhouse_days + days, constants.VAPOUR_GREENHOUSE_DAYS)
            fields.greenhouse_water += days/fields.greenhouse_days*(water - fields.greenhouse_water)
            water = fields.greenhouse_water.copy()
        if constants.VAPOUR_GREENHOUSE_ZONAL > 0:
            zonal = constants.VAPOUR_GREENHOUSE_ZONAL
            water = (1 - zonal)*water + zonal*zonal_mean(atmosphere, water[:, None])[:, 0]
        # (the water already grows with the surface pressure: only the
        # pressure broadening is added, one power fewer than for the gases)
        broadening = atmosphere.greenhouse_pressure_scale**((constants.GREENHOUSE_PRESSURE_EXPONENT - 1)
                                                            / constants.GREENHOUSE_PRESSURE_EXPONENT)
        vapour = broadening*constants.COLUMN_VAPOUR_OPTICAL_DEPTH \
            * (water/constants.COLUMN_VAPOUR_REFERENCE)**constants.COLUMN_VAPOUR_EXPONENT
        well_mixed = atmosphere.greenhouse_pressure_scale*constants.WELL_MIXED_OPTICAL_DEPTH*constants.GREENHOUSE_GASES
        fl = constants.OPTICAL_DEPTH_LINEAR_FRACTION
        sigma = atmosphere.interfaces[None, :]
        # (the well-mixed gases evenly through the air's mass, as Byrne and
        # O'Gorman; the water vapour mostly low down, in the fixed greenhouse effect's shape)
        depth = well_mixed[:, None]*sigma + vapour[:, None]*(fl*sigma + (1 - fl)*sigma**4)
        if constants.CLOUD_LONGWAVE_DEPTH > 0 and moisture.clouds_on(atmosphere) and constants.LONGWAVE_BANDS == 1:
            opaque = longwave_clouds(atmosphere)*(1 - np.exp(-constants.CLOUD_LONGWAVE_DEPTH))
            clouds = -np.log(np.maximum(1 - opaque, 1e-6))
            depth[:, :-1] += np.cumsum(clouds[:, ::-1], axis=1)[:, ::-1]
        atmosphere.optical_depth = depth
        return
    q0 = constants.VAPOUR_REFERENCE_HUMIDITY
    humidity = np.maximum(fields.humidity, 0.0)
    if constants.VAPOUR_GREENHOUSE_ZONAL > 0:
        zonal = constants.VAPOUR_GREENHOUSE_ZONAL
        humidity = (1 - zonal)*humidity + zonal*zonal_mean(atmosphere, humidity)
    per_sigma = constants.WELL_MIXED_OPTICAL_DEPTH*constants.GREENHOUSE_GASES \
        + constants.VAPOUR_OPTICAL_DEPTH*q0*(humidity/q0)**constants.VAPOUR_EXPONENT
    layers = atmosphere.greenhouse_pressure_scale[:, None]*per_sigma*atmosphere.layer_thickness[None, :]
    # (clouds: see CLOUD_LONGWAVE_DEPTH)
    if constants.CLOUD_LONGWAVE_DEPTH > 0 and moisture.clouds_on(atmosphere) and constants.LONGWAVE_BANDS == 1:
        opaque = longwave_clouds(atmosphere)*(1 - np.exp(-constants.CLOUD_LONGWAVE_DEPTH))
        layers = layers - np.log(np.maximum(1 - opaque, 1e-6))
    depth = np.zeros((len(layers), atmosphere.n_levels + 1))
    depth[:, :-1] = np.cumsum(layers[:, ::-1], axis=1)[:, ::-1]
    atmosphere.optical_depth = depth


def zonal_mean(atmosphere, values):
    '''values (one row per pixel, one column per layer) averaged around each
    line of latitude: area-weighted means in bands about two pixels wide,
    interpolated linearly in latitude between the bands' centres (so there
    are no steps at their edges)'''
    bands = getattr(atmosphere, 'zonal_bands', None)
    if bands is None:
        latitude = np.pi/2 - atmosphere.pixel_colatitude
        count = max(4, int(round(np.sqrt(len(latitude))/2)))
        edges = np.linspace(-np.pi/2, np.pi/2, count + 1)
        band = np.clip(np.searchsorted(edges, latitude) - 1, 0, count - 1)
        weight = np.bincount(band, weights=atmosphere.pixel_area, minlength=count)
        centre = np.bincount(band, weights=atmosphere.pixel_area*latitude, minlength=count)/weight
        bands = atmosphere.zonal_bands = (latitude, band, weight, centre, count)
    latitude, band, weight, centre, count = bands
    result = np.empty_like(values)
    for k in range(values.shape[1]):
        means = np.bincount(band, weights=atmosphere.pixel_area*values[:, k], minlength=count)/weight
        result[:, k] = np.interp(latitude, centre, means)
    return result


def sunlight_absorbed(atmosphere, solar):
    '''the sunlight absorbed by the ground (W/m^2), from what arrives (solar,
    before reflection): less what the ground's albedo reflects, and with
    clouds what they reflect (see moisture.sunlight_absorbed)'''
    if moisture.clouds_on(atmosphere):
        return moisture.sunlight_absorbed(atmosphere, solar)
    return (1-atmosphere.pixel_fields.albedo)*solar


def energy_budget(atmosphere):
    '''the planet's global-mean energy budget now (useful when designing a
    planet: averaged over a year, once the climate has settled, the sunlight
    absorbed and the heat radiated to space should balance):
        absorbed:   sunlight absorbed, W/m^2 (after reflection), by the ground and the air
        outgoing:   longwave (heat) radiation leaving the top of the atmosphere, W/m^2
        surface:    mean ground temperature, K
        surface_air: mean temperature of the lowest layer, brought down to the ground, K
        air:        mean temperature of the whole atmosphere (weighted by mass), K'''
    fields = atmosphere.pixel_fields
    area = atmosphere.pixel_area
    outgoing = longwave_fluxes(atmosphere)[0][:, -1]
    mass = np.exp(fields.surface_pressure)[:, None]*atmosphere.layer_thickness[None, :]*area[:, None]
    mean = lambda values: np.sum(values*area)/np.sum(area)
    return {'absorbed': mean(sunlight_absorbed(atmosphere, fields.solar_heating - fields.sunlight_in_air)
                             + fields.sunlight_in_air), 'outgoing': mean(outgoing),
            'surface': mean(fields.ground_temp),
            'surface_air': mean(fields.air_temp[:, 0]/atmosphere.levels[0]**(SPEC_GAS_CONST/SPEC_HC_DRY_AIR)),
            'air': np.sum(fields.air_temp*mass)/np.sum(mass)}
