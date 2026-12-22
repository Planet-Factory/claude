'''Water: water vapour carried by the winds, evaporation from the sea and
from wet ground, condensation and precipitation (rain), moist convection,
and clouds, which reflect sunlight. Calculated for every pixel at once.

Each process can be switched off (in [physics] in the settings, or the
switches below), and with MOISTURE False there is no water at all: the model
is then exactly the dry model.

The water vapour in each layer is its specific humidity, q (kg of vapour per
kg of air: fields.humidity). Its total, the mass of water in the air, changes
only by evaporation (E) and precipitation (P): the winds carry it in flux
form, with the same flow of air as the heat (advection.horizontal_transport),
so they neither create nor destroy any. The water in the air is not part of
its mass (the surface pressure), as in most simple models; it is at most a
few per cent of it.

Energy: water vapour holds the heat taken from the ground to evaporate it,
L q per kg of air (latent heat). Condensation gives it back to the air, so
the moist enthalpy cp T + L q is conserved by condensation and convection,
and the ground loses the latent heat flux L E. The rain falls out at once,
taking nothing with it (its own heat is left out).

The processes, in the order they are done each timestep:
  - evaporation (surface_fluxes, from thermodynamics.update_temp, beside the
    sensible heat flux): from the sea and sea ice at the bulk formula's
    rate; from land as much as its soil water allows (a 'bucket': Manabe 1969);
  - transport by the winds (advect, after the air temperature's);
  - then, once the surface pressure has been updated for the timestep (so
    that the rain takes exactly the water lost from the air; see rain):
  - moist convection (convect): the simplified Betts-Miller scheme of
    Frierson (2007), which relaxes columns where rising air would be
    buoyant towards a moist adiabat, and rains out the water this condenses;
  - large-scale condensation (condense): air saturated with water vapour
    condenses the excess, warming by its latent heat, and rains it out;
  - clouds (update_clouds): from the relative humidity of each layer, and
    from moist convection; they reflect sunlight (CLOUD_ALBEDO), the only
    effect of clouds in the model (none on the longwave radiation, whose
    greenhouse effect is set by the planet's settings).

A planet with no sea has no water (has_water): nothing here happens, and
its albedo stays the planet's.

Rain on land fills its soil water (up to BUCKET_CAPACITY; the rest runs off
into the sea, and is not followed further); rain on the sea is lost to it.
Water that falls as snow is treated as rain (the heat of melting is left out).
'''
import numpy as np

from claude_constants import (SPEC_GAS_CONST,
                              SPEC_HC_DRY_AIR,
                              SURFACE_HEAT_TRANSFER_COEFF)
import claude_constants as constants
import advection
import snow

# ---- the switches (see run_settings.apply_physics) ----

# water at all: with False, none of the processes below happen, and the
# model is exactly the dry model
MOISTURE = True
# evaporation from the sea, sea ice and wet ground
EVAPORATION = True
# large-scale condensation: saturated air rains out its excess water
CONDENSATION = True
# moist convection (simplified Betts-Miller)
MOIST_CONVECTION = True
# clouds, reflecting sunlight
CLOUDS = True
# water vapour absorbing sunlight, warming the air (see sunlight_in_air)
VAPOUR_ABSORBS_SUNLIGHT = True
# deep convection carries momentum: see convective_momentum_transport
CONVECTIVE_MOMENTUM_TRANSPORT = True
# ...mixing the wind through the convecting layers over this time (s)
CMT_TIMESCALE = 12*3600.0

# ---- water and its vapour ----

# latent heat of vaporisation of water (J/kg)
LATENT_HEAT = 2.5E6
# ratio of the molar masses of water and dry air (the gas constant of dry
# air over that of water vapour)
EPSILON = 0.622
# the saturation vapour pressure is held below this fraction of the air's
# pressure (the saturation humidity below ~0.065): in air much hotter than
# Earth's (above ~45 C at 1000 hPa), or much thinner (an ocean under Mars's 6
# hPa would boil), water vapour would be a large part of the air, which the
# model's equations (where the air's mass is its dry air, and water vapour a
# small addition to it) cannot represent. (On Earth it is at most ~6%.) With
# 0.5, a stress test with an ocean under 6 hPa of air filled the air with
# 300 g of water per kg, and the model failed after 20 days
MAX_VAPOUR_PRESSURE_FRACTION = 0.1
# (and the temperatures the saturation vapour pressure is calculated for are
# kept within these, K: outside them Bolton's formula is meaningless, and
# below ~30 K it overflows)
VAPOUR_PRESSURE_TEMPERATURES = (100.0, 400.0)

# ---- evaporation ----

# the bulk formula's transfer coefficient for water vapour (C_E): the same
# as for heat (as in most models)
EVAPORATION_COEFF = SURFACE_HEAT_TRANSFER_COEFF
# the most water the ground holds (kg/m^2, i.e. mm), and the fraction of it
# at which the ground evaporates as freely as the sea (Manabe 1969: 150 mm and 0.75)
BUCKET_CAPACITY = 150.0
BUCKET_FREE_FRACTION = 0.75
# runoff: the share of the rain on land that runs off at once, instead of
# soaking into the ground, is RUNOFF x (soil water / BUCKET_CAPACITY)^RUNOFF_EXPONENT
# (wetter ground sheds more, as more of it is saturated; e.g. VIC, Liang et
# al. 1994). Besides it, rain that would overfill the bucket runs off, as
# always. 0: only that (Manabe 1969). On Earth about a third of the rain on
# land runs off to the rivers; without this, the model's land re-evaporates
# almost all of it
RUNOFF = 0.0
RUNOFF_EXPONENT = 1.0
# a resistance to the land's evaporation (s/m), in series with the air's
# (1 / (C_E |V|), typically 100-300 s/m): the plants' stomata and the soil's
# pores, which water must pass to evaporate (as Penman-Monteith's surface
# resistance; grass and crops ~50-100 s/m, forest ~100-200). 0: the land
# evaporates as freely as the sea, limited only by its soil water (beta).
# Default 100 since 2 Nov 2026 (DYNAMICS_ASSESSMENT section 18: +1.5-2 graded
# points at 2,400 pixels; 50-200 give about the same)
LAND_SURFACE_RESISTANCE = 100.0
# how steeply that resistance rises as the soil dries: it is
# LAND_SURFACE_RESISTANCE x exp(SOIL_DRYNESS_RESISTANCE x (1 - wetness)),
# wetness = min(1, soil water / (BUCKET_FREE_FRACTION x BUCKET_CAPACITY)), as
# for bare soil, whose dry crust holds its water back (Sellers et al. 1992:
# exp(8.206 - 4.255 W), so 4.255 is their slope, x70 from wet to dry). It
# acts besides beta. 0: the same resistance whatever the soil water
SOIL_DRYNESS_RESISTANCE = 0.0

# ---- moist convection (simplified Betts-Miller, Frierson 2007) ----

# the relative humidity convection relaxes the air towards
CONVECTION_RELATIVE_HUMIDITY = 0.7
# how quickly (seconds)
CONVECTION_TIMESCALE = 2*3600.0
# the trigger: convection happens only where air rising from the lowest
# layer would be buoyant even while mixing in the air around it on the way up
# ('entrainment'), at this rate (per metre: the fraction mixed in over a
# height dz is 1 - exp(-CONVECTION_ENTRAINMENT dz)). Air rising through dry
# air (e.g. the sinking air of the subtropics) is diluted by it, and stops
# being buoyant, so it rains much less there than in the moist tropics; 0 for
# no entrainment: convection wherever undiluted air would be buoyant (as in
# Frierson 2007). (The convection itself still relaxes the column towards the
# undiluted air's temperature: only where it happens changes.)
CONVECTION_ENTRAINMENT = 0.0
# the air convection lifts: the lowest layer's (False), or (True) the lowest
# layer's with the boundary layer's thermal and moisture excess added (see
# boundary_layer.py: the warmer, moister air rising from a heated surface, as
# in the NCAR model CAM), so that the ground heated by the sun, mostly over
# land by day, can set off convection, as on Earth. (The lowest layer is
# ~450 m thick: its mean air is cooler and drier than what rises from a hot
# surface. Tropical land was dry, sinking on average, with the rain over the
# sea instead: DYNAMICS_ASSESSMENT.md)
CONVECTION_PARCEL_EXCESS = False
# how fast convection works, by how moist its whole column is (True), or at
# the same rate everywhere (False: CONVECTION_TIMESCALE). Observed rain rises
# very steeply with the column's water as a fraction of what it could hold
# (its 'saturation fraction', Bretherton, Peters and Back 2004): little below
# ~0.7, heavy above ~0.8. So the rate is x exp(COLUMN_MOISTURE_RATE (r -
# COLUMN_MOISTURE_CRITICAL)), at most 1, r the saturation fraction of the
# layers the convection would mix (from the ground to the parcel's top):
# the moist columns of the tropics' rain belts and monsoons convect fully,
# the drier ones of the subtropics and continental interiors hardly at all.
# (With the same rate everywhere, convection rained almost everywhere, ~90%
# of all rain, the subtropics' too: the deserts were too wet,
# DYNAMICS_ASSESSMENT.md)
CONVECTION_COLUMN_MOISTURE = False
COLUMN_MOISTURE_CRITICAL = 0.8
COLUMN_MOISTURE_RATE = 15.0
# ...and the share of the boundary layer's excess used (at the full excess, up
# to 3 K and 3 g/kg, convection fired so readily that Earth cooled by 6 C
# through the extra cloud)
CONVECTION_EXCESS_SCALE = 1.0
# shallow convection (columns that would not rain) only as deep as the
# level where the drying of the air below it and the moistening above it
# balance, Frierson's (2007) 'shallower' scheme: it moistens only the lowest
# layers, leaving the air above (e.g. over the subtropical seas) as dry as
# the sinking air makes it. False: as deep as the rising air is buoyant
CONVECTION_SHALLOWER = False
# whether deep convection may moisten the layers below cloud base (where the
# rising air is not yet saturated) towards CONVECTION_RELATIVE_HUMIDITY, as in
# Frierson (2007). Over hot dry land (near-surface relative humidity ~0.4) it
# then pumps water down into the air near the ground, which the boundary
# layer mixes back up: a loop real convection, whose downdraughts dry the air
# below cloud base, does not have. False: there it only dries them
CONVECTION_MOISTENS_SUBCLOUD = True
# over land, the temperature convection's reference humidity is taken at: 0
# on the lifted air's moist adiabat everywhere (Frierson 2007), up to 1 on
# the air's own temperature, in proportion to each pixel's land. On the
# adiabat, the day's heating of the lowest layer warms the reference, so the
# column must hold more water before it rains: the land's convection rained
# mostly at night, when its air is least buoyant (Earth's rains in the
# afternoon; DYNAMICS_ASSESSMENT.md section 24). On the air's own temperature,
# colder than the buoyant air's, the reference is drier where the air is most
# buoyant, so the day's convection rains
CONVECTION_LAND_REFERENCE = 0.0
# below cloud base, convection relaxes the air this share of the way towards
# the air of its downdraughts (0: off, Frierson's reference; in the spirit of
# Betts and Miller 1986, whose scheme had them): air from the layer of least
# moist static energy above cloud base, sinking while keeping its moist
# static energy, with rain evaporating into it to keep its relative humidity
# at CONVECTION_DOWNDRAUGHT_RH. Only where it arrives colder than the air
# (else it would not sink); elsewhere the air below cloud base is left alone.
# Over hot dry land the downdraughts cool the air below cloud base strongly,
# which counts against the column's heating, so it stays shallow and
# rainless; over moist land by day they dry it, which adds to the rain; at
# night (the air below cloud base already cool) they don't reach it. On
# (> 0), CONVECTION_MOISTENS_SUBCLOUD has no effect
CONVECTION_DOWNDRAUGHT = 0.0
CONVECTION_DOWNDRAUGHT_RH = 0.7
# passes of Newton's method finding the temperature of saturated rising air
MOIST_ADIABAT_ITERATIONS = 3
# ... and the water condensed by large-scale condensation (4: within 1E-9 of
# saturation even from 150% relative humidity; 2 left 2E-4)
CONDENSATION_ITERATIONS = 4

# ---- clouds ----

# a layer starts to have cloud above this relative humidity (the air in a
# pixel hundreds of km across is not all equally humid: some of it
# saturates, and makes cloud, before the whole does). Its cloud fraction is
# ((RH - CLOUD_RH)/(1 - CLOUD_RH))^2, all of it at saturation
CLOUD_RH = 0.8
# no cloud above this level (sigma): the stratosphere's air is very dry
CLOUD_TOP_SIGMA = 0.1
# low cloud over the sea under a strong inversion (stratocumulus: the decks
# off California, Peru, Namibia and western Australia, over cold water
# under the sinking air of the subtropical highs; and over the cold polar
# seas), which the humidity alone misses (the inversion holding the moist
# air beneath it is far thinner than a layer). True: its cover is Klein and
# Hartmann's (1993) fit to the lower troposphere's stability, the potential
# temperature at sigma 0.7 less the sea's surface temperature, LTS (K):
#     STRATOCUMULUS_SLOPE x LTS - STRATOCUMULUS_OFFSET (0.057, 0.5573)
# (0 below ~10 K, ~0.6 at 20 K), at most STRATOCUMULUS_MAX, over the
# pixel's sea, in the layers between STRATOCUMULUS_SIGMA (beneath the
# inversion). Low and warm, it reflects sunlight but holds in little heat:
# it cools the sea beneath it, strengthening the eastern sides of the highs.
STRATOCUMULUS = True
STRATOCUMULUS_SLOPE = 0.057
STRATOCUMULUS_OFFSET = 0.5573
STRATOCUMULUS_MAX = 0.8
STRATOCUMULUS_SIGMA = (0.8, 0.93)
# how clouds are worked out: 'humidity' (each layer's cloud from its relative
# humidity, CLOUD_RH; the cloud of moist convection added to the column's
# cover at random; and stratocumulus, as switched on), or 'diagnostic', less
# tied to the relative humidity (as Slingo 1987 and the NCAR model CAM3):
#   - each layer's cloud from its relative humidity above CLOUD_RH_LOW (below
#     sigma CLOUD_LOW_SIGMA) or CLOUD_RH_HIGH (above), as 'humidity';
#   - low cloud thinner where the air holds little water ('freeze-dry',
#     Vavrus and Waliser 2008): x the humidity / FREEZE_DRY_HUMIDITY, at least
#     FREEZE_DRY_LEAST, at most 1 (the cold polar air is often near
#     saturation, and its humidity alone made deep, extensive clouds that,
#     holding in heat, made high-latitude winters ~10 C too warm);
#   - the cloud of deep convection (its cover from its rain, as Slingo) as
#     layers: anvils, from the convection's top down ANVIL_DEPTH in sigma
#     (so it has a height, and holds in heat, as the tropics' high cloud does);
#   - stratocumulus (STRATOCUMULUS);
#   - the column's cover from the layers alone (maximum-random overlap).
CLOUD_SCHEME = 'humidity'
CLOUD_RH_LOW = 0.8
CLOUD_RH_HIGH = 0.8
CLOUD_LOW_SIGMA = 0.75
FREEZE_DRY_HUMIDITY = 0.003
FREEZE_DRY_LEAST = 0.15
ANVIL_DEPTH = 0.15
# the cloud of moist convection, covering this fraction of a column
# (Slingo 1987): 0.245 + 0.125 ln(rain in mm/day), between 0 and CONVECTIVE_CLOUD_MAX
CONVECTIVE_CLOUD_MAX = 0.8
# the fraction of sunlight a cloud reflects (averaged over the times of day
# and the thicknesses of clouds). 0.47 gives Earth a planetary albedo of
# 0.291 (as measured from space: 0.29-0.30) with ~61% of the sky clouded
# (measured: ~67%). It was 0.3, calibrated before water vapour absorbed
# sunlight and before the boundary layer and sea ice with latent heat: by
# October 2026 that gave 0.24, and the ground ~40 W/m^2 too much sunlight,
# which it lost by evaporating (the water cycle at 1.7 times Earth's;
# DYNAMICS_ASSESSMENT.md)
CLOUD_ALBEDO = 0.47
# sunlight absorbed high up, above OZONE_SIGMA (on Earth by ozone, in the
# stratosphere: ~15-20 W/m^2, ~5% of the sunlight arriving), before it
# reaches the water vapour and the clouds; spread through those layers by
# their mass. 0: none. Without it the air absorbed ~50 W/m^2 of sunlight
# (Earth: ~75), and the ground too much. Put in the stratosphere (above
# sigma 0.1), it leaves the upper troposphere coolest, and the mid
# latitudes least stable, of the places tried (through the whole column, the
# upper troposphere warmed; above sigma 0.2, the tropical upper troposphere
# too); but a grey stratosphere can hardly radiate it away, so the top two
# layers settle ~40 K too warm (DYNAMICS_ASSESSMENT.md). (With water only:
# this is part of the air's absorption of sunlight, see sunlight_in_air)
OZONE_ABSORPTION = 0.05
OZONE_SIGMA = 0.1
# sunlight absorbed by the clouds themselves (their droplets and ice
# absorb a little of it, as well as reflecting it): this fraction of the
# sunlight reaching the clouds (after the ozone and the water vapour), x the
# cloud cover, warming the cloudy layers (in proportion to their cloud and
# mass). 0: none. On Earth clouds absorb ~5-10 W/m^2; with it the air
# absorbs ~75 W/m^2 of sunlight in all, as measured, and the ground less
CLOUD_ABSORPTION = 0.0


def has_water(atmosphere):
    '''whether the planet has water: water on, and some sea (its only source)'''
    return MOISTURE and bool(np.any(atmosphere.pixel_fields.land_fraction < 1))


def clouds_on(atmosphere):
    '''whether the model makes its own clouds (on a planet with water)'''
    return CLOUDS and has_water(atmosphere)


def soil_wetness(fields):
    '''how wet each pixel's soil is, from 0 (dry) to 1 (at or above
    BUCKET_FREE_FRACTION of the bucket's capacity): the evaporation's beta over
    land, and the dry land's albedo (land_sea_processes.DRY_LAND_ALBEDO)'''
    return np.minimum(1.0, fields.soil_water/(BUCKET_FREE_FRACTION*BUCKET_CAPACITY))


def surface_albedo(atmosphere):
    '''the albedo of land and open sea: the planet's albedo
    (constants.ALBEDO, which also stands for its clouds), or, with clouds of
    the model's own (which then reflect sunlight themselves), the albedo of
    the clear-sky surface (constants.SURFACE_ALBEDO). (A planet with no water
    has no clouds, so its albedo stays the planet's.)'''
    return constants.SURFACE_ALBEDO if clouds_on(atmosphere) else constants.ALBEDO


def saturation_vapour_pressure(temp):
    '''over liquid water (Pa), Bolton (1980); used below freezing too'''
    temp = np.clip(temp, *VAPOUR_PRESSURE_TEMPERATURES)
    return 611.2*np.exp(17.67*(temp - 273.15)/(temp - 29.65))


def saturation_humidity(temp, pressure, derivative=False):
    '''the specific humidity of saturated air (kg/kg) at temp (K) and
    pressure (Pa); with derivative, also its rate of change with temperature
    (per K)'''
    vapour = saturation_vapour_pressure(temp)
    lowest, highest = VAPOUR_PRESSURE_TEMPERATURES
    capped = (vapour > MAX_VAPOUR_PRESSURE_FRACTION*pressure) | (temp < lowest) | (temp > highest)
    vapour = np.minimum(vapour, MAX_VAPOUR_PRESSURE_FRACTION*pressure)
    dry = pressure - (1 - EPSILON)*vapour
    q = EPSILON*vapour/dry
    if not derivative:
        return q
    # dq/dT = dq/de de/dT, with de/dT = e 17.67 x 243.5 / (T - 29.65)^2
    dq_dvapour = EPSILON*pressure/dry**2
    dvapour_dtemp = np.where(capped, 0.0, vapour*17.67*243.5/(np.clip(temp, lowest, highest) - 29.65)**2)
    return q, dq_dvapour*dvapour_dtemp


def layer_pressure(atmosphere):
    '''the pressure (Pa) in the middle of every layer of every pixel'''
    return np.exp(atmosphere.pixel_fields.surface_pressure)[:, None]*atmosphere.levels[None, :]


def layer_mass(atmosphere):
    '''the mass of air (kg/m^2) in every layer of every pixel'''
    return np.exp(atmosphere.pixel_fields.surface_pressure)[:, None]*atmosphere.layer_thickness[None, :] \
        / constants.GRAVITY


def relative_humidity(atmosphere):
    fields = atmosphere.pixel_fields
    return fields.humidity/saturation_humidity(fields.air_temp, layer_pressure(atmosphere))


# ---- evaporation ----

def surface_fluxes(atmosphere, surface_air_temp, wind_speed, surface_pressure):
    '''evaporation (kg m^-2 s^-1, from each pixel's sea, sea ice and land, in
    proportion to each) into the lowest layer, by the bulk formula
        E = density x C_E x |V| x beta x (q_sat(T_ground) - q_air)
    where beta is 1 over the sea and ice, and over land min(1, soil water /
    (BUCKET_FREE_FRACTION x BUCKET_CAPACITY)). Solved implicitly in the
    lowest layer's humidity, so it cannot overshoot whatever the timestep;
    land evaporates at most the water it has. Negative E is dew (or frost),
    which also falls on land as if from saturated air (beta 1), into its soil.

    Returns the latent heat flux L E (W/m^2) the ground loses (called from
    thermodynamics.update_temp, with the lowest layer's air brought down to
    the ground, the wind speed used for the sensible heat flux, and the
    surface pressure)'''
    fields = atmosphere.pixel_fields
    dt = atmosphere.dt
    land = fields.land_fraction
    density = surface_pressure/(SPEC_GAS_CONST*surface_air_temp)
    # (over land, rougher: see constants.SURFACE_HEAT_TRANSFER_COEFF_LAND)
    land_coefficient = constants.SURFACE_HEAT_TRANSFER_COEFF_LAND*EVAPORATION_COEFF/SURFACE_HEAT_TRANSFER_COEFF         if constants.SURFACE_HEAT_TRANSFER_COEFF_LAND > 0 else EVAPORATION_COEFF
    coefficient = fields.land_fraction*land_coefficient + (1 - fields.land_fraction)*EVAPORATION_COEFF
    exchange = density*coefficient*wind_speed           # kg m^-2 s^-1 per unit q
    mass = surface_pressure*atmosphere.layer_thickness[0]/constants.GRAVITY
    deficit = saturation_humidity(fields.ground_temp, surface_pressure) - fields.humidity[:, 0]
    # beta: how freely each part of the pixel evaporates (dew falls freely everywhere)
    wetness = soil_wetness(fields)
    land_beta = np.where(deficit > 0, wetness, 1.0)
    if LAND_SURFACE_RESISTANCE > 0:
        # land and sea each with their own exchange: the land's through the air's resistance and
        # its surface's in series (not for dew, which falls on the surface)
        air_resistance = 1/np.maximum(land_coefficient*wind_speed, 1e-9)
        surface_resistance = LAND_SURFACE_RESISTANCE*np.exp(SOIL_DRYNESS_RESISTANCE*(1 - wetness))             if SOIL_DRYNESS_RESISTANCE > 0 else LAND_SURFACE_RESISTANCE
        land_rate = np.where(deficit > 0, density/(air_resistance + surface_resistance),
                             density*land_coefficient*wind_speed)*land_beta
        sea_rate = density*EVAPORATION_COEFF*wind_speed
        rate = land*land_rate + (1 - land)*sea_rate
        evaporation = rate*deficit/(1 + dt*rate/mass)
        land_evaporation = evaporation*np.where(rate > 0, land_rate/np.where(rate > 0, rate, 1.0), 0.0)
    else:
        beta = land*land_beta + (1 - land)
        rate = exchange*beta
        evaporation = rate*deficit/(1 + dt*rate/mass)
        # the land's evaporation (per unit area of land): its share of the
        # pixel's, at most the water it has
        share = np.where(beta > 0, land_beta/np.where(beta > 0, beta, 1.0), 0.0)
        land_evaporation = evaporation*share
    excess = np.maximum(land_evaporation - fields.soil_water/dt, 0.0)
    land_evaporation -= excess
    evaporation = evaporation - land*excess
    fields.soil_water[:] = np.where(land > 0, np.clip(fields.soil_water - dt*land_evaporation, 0.0, BUCKET_CAPACITY),
                                    0.0)
    fields.humidity[:, 0] += dt*evaporation/mass
    fields.evaporation[:] = evaporation
    fields.latent_heat_flux[:] = LATENT_HEAT*evaporation
    return fields.latent_heat_flux


# ---- transport ----

def advect(atmosphere, order=2):
    '''carry the water vapour with the winds, in flux form with the flow of
    air found for the air temperature (call after
    advection.calculate_vertical_advection), so water is conserved exactly.
    The limited reconstruction keeps it from overshooting, but flux form can
    still leave a tiny negative humidity where air diverges strongly: that is
    filled from the rest of the column (fill_negative)'''
    fields = atmosphere.pixel_fields
    flux = advection.horizontal_transport(atmosphere, fields.humidity, order=order)
    advection.vertical_transport(atmosphere, fields.humidity, flux)
    fields.humidity += atmosphere.dt*flux
    fill_negative(atmosphere)


def fill_negative(atmosphere):
    '''set any negative humidity to zero, taking the water this adds from
    the rest of its column (in proportion to what each layer holds), so the
    total is unchanged. Where the whole column has too little (a column of
    almost dry air), it is set to zero, and the rest is taken from all the
    water in the air, in proportion (typically ~1E-5 of it a day, in the
    first weeks of a run, while the air is still very dry)'''
    q = atmosphere.pixel_fields.humidity
    negative = q < 0
    if not np.any(negative):
        return
    columns = np.any(negative, axis=1)
    mass = atmosphere.layer_thickness[None, :]           # (the surface pressure is common to the column)
    column_q = q[columns]
    debt = -np.sum(np.where(column_q < 0, column_q, 0.0)*mass, axis=1)
    held = np.sum(np.where(column_q > 0, column_q, 0.0)*mass, axis=1)
    scale = np.where(held > debt, 1 - debt/np.where(held > 0, held, 1.0), 0.0)
    q[columns] = np.maximum(column_q, 0.0)*scale[:, None]
    # what the columns could not supply, from all the air's water (in
    # proportion to each column's mass of air: with the surface pressure as
    # it will be at the end of the timestep, which the humidity carried by the
    # winds is for)
    fields = atmosphere.pixel_fields
    pressure = np.exp(fields.surface_pressure)*(1 + atmosphere.dt*fields.dlogps_dt)
    column_air = pressure*atmosphere.pixel_area
    left = np.sum(np.maximum(debt - held, 0.0)*column_air[columns])
    if left > 0:
        q *= 1 - left/np.sum(q*atmosphere.layer_thickness[None, :]*column_air[:, None])


# ---- large-scale condensation ----

def condense(atmosphere):
    '''air holding more water vapour than saturated air can (in any layer)
    condenses the excess, which warms it by L/cp per kg condensed, which in
    turn lets it hold a little more: the amount condensed, dq, solves
        q - dq = q_sat(T + L dq / cp)
    found by Newton's method. The water falls out as rain at once (its
    re-evaporation as it falls through drier air below is left out).
    Returns the rain (kg m^-2 s^-1)'''
    fields = atmosphere.pixel_fields
    pressure = layer_pressure(atmosphere)
    q, temp = fields.humidity, fields.air_temp
    condensed = np.zeros_like(q)
    for _ in range(CONDENSATION_ITERATIONS):
        q_sat, dq_dT = saturation_humidity(temp + LATENT_HEAT*condensed/SPEC_HC_DRY_AIR, pressure, derivative=True)
        excess = q - condensed - q_sat
        condensed = condensed + np.maximum(excess, -condensed)/(1 + LATENT_HEAT/SPEC_HC_DRY_AIR*dq_dT)
        condensed = np.clip(condensed, 0.0, q)
    fields.humidity -= condensed
    fields.air_temp += LATENT_HEAT*condensed/SPEC_HC_DRY_AIR
    return np.sum(condensed*layer_mass(atmosphere), axis=1)/atmosphere.dt


# ---- moist convection ----

def lifted_parcel(atmosphere, temp, q, entrainment=0.0, rows=None):
    '''the temperature and humidity of air from the lowest layer (temp, q:
    each a column per pixel) lifted to every layer above: unsaturated, it
    cools at the dry adiabatic rate, keeping its water; once saturated, it
    keeps its moist static energy, cp T + g z + L q, condensing water as it
    cools (which falls out). Step by step, layer to layer, with the height
    gained from the hydrostatic equation. With entrainment (per metre), at
    each layer it mixes in a fraction 1 - exp(-entrainment dz) of the air
    around it (keeping the moist static energy and water of the mixture).
    Returns (temperature, humidity), one row per pixel (or per pixel in rows),
    one column per layer'''
    fields = atmosphere.pixel_fields
    pressure = layer_pressure(atmosphere)
    around_temp, around_q = fields.air_temp, fields.humidity
    if rows is not None:
        pressure, around_temp, around_q = pressure[rows], around_temp[rows], around_q[rows]
    cp, R, L = SPEC_HC_DRY_AIR, SPEC_GAS_CONST, LATENT_HEAT
    parcel_temp = np.empty_like(around_temp)
    parcel_q = np.empty_like(around_temp)
    parcel_temp[:, 0], parcel_q[:, 0] = temp, q
    log_ratio = np.log(atmosphere.levels[:-1]/atmosphere.levels[1:])
    for k in range(1, atmosphere.n_levels):
        below_temp, below_q = parcel_temp[:, k - 1], parcel_q[:, k - 1]
        half = 0.5*R*log_ratio[k - 1]           # g dz = R (T_below + T) / 2 ln(p_below / p)
        # its moist static energy: cp T + g z + L q, with g z measured from the layer below
        energy = cp*below_temp + L*below_q - half*below_temp
        # unsaturated: the water stays in the air
        dry_temp = (energy - L*below_q)/(cp + half)
        saturated = saturation_humidity(dry_temp, pressure[:, k]) < below_q
        temp_k, q_k = dry_temp, below_q
        if np.any(saturated):
            t = dry_temp[saturated]
            p = pressure[saturated, k]
            e = energy[saturated]
            # (between the unsaturated temperature, and that with all its
            # water condensed: kept within them, Newton's method can't run away)
            lowest, highest = t, t + L*below_q[saturated]/(cp + half)
            for _ in range(MOIST_ADIABAT_ITERATIONS):
                q_sat, dq_dT = saturation_humidity(t, p, derivative=True)
                t = np.clip(t - (cp*t + half*t + L*q_sat - e)/(cp + half + L*dq_dT), lowest, highest)
            temp_k = temp_k.copy()
            q_k = q_k.copy()
            temp_k[saturated] = t
            q_k[saturated] = np.minimum(saturation_humidity(t, p), below_q[saturated])
        if entrainment > 0:
            # (mixing in the air around it, over the height risen: cp T + L q and q mix, at the same height)
            dz = 2*half*0.5*(around_temp[:, k - 1] + around_temp[:, k])/constants.GRAVITY
            mixed = 1 - np.exp(-entrainment*dz)
            q_mixed = (1 - mixed)*q_k + mixed*around_q[:, k]
            temp_k = ((1 - mixed)*(cp*temp_k + L*q_k) + mixed*(cp*around_temp[:, k] + L*around_q[:, k])
                      - L*q_mixed)/cp
            q_k = q_mixed
        parcel_temp[:, k], parcel_q[:, k] = temp_k, q_k
    return parcel_temp, parcel_q


def downdraught_air(atmosphere, temp, q, pressure, below_base, within):
    '''the air of convective downdraughts (see CONVECTION_DOWNDRAUGHT), for
    columns (temp, q, pressure: a row per column, a column per layer):
    air from the layer of least moist static energy h = cp T + g z + L q
    above cloud base (not below_base) and within the convection (within),
    brought down to every layer keeping its h. It keeps its water while its
    relative humidity stays above CONVECTION_DOWNDRAUGHT_RH; below that,
    rain evaporates into it, keeping it there: cp T + g z + L RH q_sat(T) = h.
    Heights from the hydrostatic equation, as in lifted_parcel.
    Returns (temperature, humidity, whether the column has a source layer)'''
    cp, R, L = SPEC_HC_DRY_AIR, SPEC_GAS_CONST, LATENT_HEAT
    log_ratio = np.log(atmosphere.levels[:-1]/atmosphere.levels[1:])
    # g z above the lowest layer's middle
    gz = np.zeros_like(temp)
    gz[:, 1:] = np.cumsum(0.5*R*(temp[:, :-1] + temp[:, 1:])*log_ratio[None, :], axis=1)
    energy = cp*temp + gz + L*q
    candidates = np.where(within & ~below_base, energy, np.inf)
    source = np.argmin(candidates, axis=1)
    rows = np.arange(len(temp))
    has_source = np.isfinite(candidates[rows, source])
    source_energy = np.where(has_source, energy[rows, source], energy[:, 0])[:, None]
    source_q = np.where(has_source, q[rows, source], q[:, 0])[:, None]
    # sinking with its own water (warming at the dry adiabatic rate)
    down_temp = (source_energy - gz - L*source_q)/cp
    down_q = np.broadcast_to(source_q, temp.shape).copy()
    wet = source_q < CONVECTION_DOWNDRAUGHT_RH*saturation_humidity(down_temp, pressure)
    if np.any(wet):
        # (Newton's method from the dry temperature: f(T) = cp T + L RH q_sat(T) - (h - g z)
        # rises ever faster with T, so from above it comes down without overshooting)
        t, p, target = down_temp[wet], pressure[wet], (source_energy - gz)[wet]
        for _ in range(MOIST_ADIABAT_ITERATIONS + 2):
            q_sat, dq_dT = saturation_humidity(t, p, derivative=True)
            t = t - (cp*t + L*CONVECTION_DOWNDRAUGHT_RH*q_sat - target)/(cp + L*CONVECTION_DOWNDRAUGHT_RH*dq_dT)
        down_temp[wet] = t
        down_q[wet] = CONVECTION_DOWNDRAUGHT_RH*saturation_humidity(t, p)
    return down_temp, down_q, has_source


def convect(atmosphere):
    '''moist convection: the simplified Betts-Miller scheme of Frierson
    (2007). Air from the lowest layer is lifted (lifted_parcel); where it is
    warmer than the air around it (buoyant), from the ground up to the
    highest layer where it still is, convection relaxes the column towards
    the parcel's temperature and a relative humidity of
    CONVECTION_RELATIVE_HUMIDITY (over land, see CONVECTION_LAND_REFERENCE;
    below cloud base, see CONVECTION_DOWNDRAUGHT), over CONVECTION_TIMESCALE. Only columns
    with convective available potential energy (CAPE) convect.

    Deep convection: if this both dries the column (the water lost, P_q) and
    warms it (P_T, in kg of water whose latent heat would warm it as much),
    the reference temperature is shifted by the same amount in every layer
    so that P_T = P_q: the heat released is exactly the latent heat of the
    water that rains out, P_q, conserving cp T + L q. Shallow convection
    (otherwise): both reference profiles are shifted so that the column
    neither gains nor loses heat or water: it only moves them up and down
    (Frierson's 'shallow convection' scheme 1).

    Returns the rain (kg m^-2 s^-1)'''
    fields = atmosphere.pixel_fields
    n = atmosphere.n_levels
    temp, q = fields.air_temp, fields.humidity
    pressure = layer_pressure(atmosphere)
    start_temp, start_q = temp[:, 0], q[:, 0]
    if CONVECTION_PARCEL_EXCESS:
        # (the air rising from the heated surface: see CONVECTION_PARCEL_EXCESS)
        kappa = SPEC_GAS_CONST/SPEC_HC_DRY_AIR
        start_temp = start_temp + CONVECTION_EXCESS_SCALE*fields.thermal_excess*atmosphere.levels[0]**kappa
        start_q = start_q + CONVECTION_EXCESS_SCALE*fields.moisture_excess
    parcel_temp, parcel_q = lifted_parcel(atmosphere, start_temp, start_q)
    buoyant = parcel_temp > temp
    buoyant[:, 0] = True
    # the top of the convection: the highest layer where the parcel is buoyant
    # (with the layer above it, where it is not, the level of neutral buoyancy)
    layers = np.arange(n)
    top = np.max(np.where(buoyant, layers[None, :], 0), axis=1)
    within = layers[None, :] <= top[:, None]
    # CAPE: R (T_parcel - T) d ln p, over the buoyant layers within it
    d_log_p = np.log(atmosphere.interfaces[:-1]/np.maximum(atmosphere.interfaces[1:], 1e-12))
    d_log_p[-1] = np.log(atmosphere.interfaces[-2]/atmosphere.levels[-1])      # (the top layer: to its middle)
    cape = np.sum(np.where(within & buoyant, SPEC_GAS_CONST*(parcel_temp - temp), 0.0)*d_log_p[None, :], axis=1)
    # (only where the rising air saturates, below the top: dry convection is
    # left to the dry convective adjustment)
    saturates = np.any(within & (parcel_q < start_q[:, None]), axis=1)
    convecting = (cape > 0) & (top > 0) & saturates
    # the trigger: only where air rising while mixing in the air around it is
    # also buoyant somewhere above the lowest layer (see CONVECTION_ENTRAINMENT)
    if CONVECTION_ENTRAINMENT > 0 and np.any(convecting):
        rows = np.flatnonzero(convecting)
        diluted, _ = lifted_parcel(atmosphere, temp[rows, 0], q[rows, 0], CONVECTION_ENTRAINMENT, rows)
        lifted = diluted > temp[rows]
        lifted[:, 0] = False
        convecting[rows] = np.any(lifted & within[rows], axis=1)
    fields.convection_top[:] = 1.0
    if not np.any(convecting):
        fields.convective_precipitation[:] = 0.0
        return np.zeros(len(temp))
    c = convecting
    inside = within[c]
    mass = layer_mass(atmosphere)[c]*inside           # (zero outside the convecting layers)
    total_mass = np.sum(mass, axis=1)
    reference_temp = parcel_temp[c]
    humidity_temp = reference_temp
    if CONVECTION_LAND_REFERENCE > 0:
        # (over land: see CONVECTION_LAND_REFERENCE)
        share = CONVECTION_LAND_REFERENCE*fields.land_fraction[c][:, None]
        humidity_temp = reference_temp + share*(temp[c] - reference_temp)
    reference_q = CONVECTION_RELATIVE_HUMIDITY*saturation_humidity(humidity_temp, pressure[c])
    t, h = temp[c], q[c]
    if not CONVECTION_MOISTENS_SUBCLOUD:
        # (below cloud base, where the rising air is not yet saturated: drying only)
        below_base = parcel_q[c] >= start_q[c][:, None]
        reference_q = np.where(below_base, np.minimum(reference_q, h), reference_q)
    if CONVECTION_DOWNDRAUGHT > 0:
        # (below cloud base: towards the downdraughts' air, where it sinks;
        # elsewhere left alone. See CONVECTION_DOWNDRAUGHT)
        below_base = parcel_q[c] >= start_q[c][:, None]
        down_temp, down_q, has_source = downdraught_air(atmosphere, t, h, pressure[c], below_base, within[c])
        sinks = below_base & has_source[:, None] & (down_temp < t)
        reference_temp = np.where(sinks, t + CONVECTION_DOWNDRAUGHT*(down_temp - t), np.where(below_base, t, reference_temp))
        reference_q = np.where(sinks, h + CONVECTION_DOWNDRAUGHT*(down_q - h), np.where(below_base, h, reference_q))
    fraction = min(1.0, atmosphere.dt/CONVECTION_TIMESCALE)
    if CONVECTION_COLUMN_MOISTURE:
        # (slower in drier columns: see CONVECTION_COLUMN_MOISTURE)
        # (over the layers it would mix: the stratosphere above, holding
        # almost no water, would otherwise make every column look dry)
        saturation = np.sum(h*mass, axis=1)/np.maximum(
            np.sum(saturation_humidity(t, pressure[c])*mass, axis=1), 1e-30)
        fraction = fraction*np.minimum(1.0, np.exp(COLUMN_MOISTURE_RATE*(saturation - COLUMN_MOISTURE_CRITICAL)))[:, None]
    # the water each would rain out, and the heating as water rained out (kg/m^2)
    rain_q = np.sum((h - reference_q)*mass, axis=1)
    if CONVECTION_SHALLOWER and np.any(rain_q <= 0):
        # (shallow: only up to the highest layer where the water the layers
        # below would lose, summed from the ground up, is still positive)
        shallow = rain_q <= 0
        losing = (np.cumsum((h - reference_q)*mass, axis=1) > 0) & inside
        new_top = np.max(np.where(losing, np.arange(n)[None, :], 0), axis=1)
        inside = np.where(shallow[:, None], np.arange(n)[None, :] <= new_top[:, None], inside)
        # (columns where it would be only the lowest layer don't convect)
        keep = ~shallow | (new_top > 0)
        inside &= keep[:, None]
        mass = layer_mass(atmosphere)[c]*inside
        total_mass = np.maximum(np.sum(mass, axis=1), 1e-30)
        rain_q = np.where(keep, np.sum((h - reference_q)*mass, axis=1), 0.0)
    rain_t = np.sum(SPEC_HC_DRY_AIR/LATENT_HEAT*(reference_temp - t)*mass, axis=1)
    deep = (rain_q > 0) & (rain_t > 0)
    # deep: the reference temperature shifted so that the heating is the latent heat of the rain
    shift_t = np.where(deep, (rain_q - rain_t)*LATENT_HEAT/SPEC_HC_DRY_AIR/total_mass,
                       -rain_t*LATENT_HEAT/SPEC_HC_DRY_AIR/total_mass)
    shift_q = np.where(deep, 0.0, rain_q/total_mass)
    reference_temp = reference_temp + shift_t[:, None]
    reference_q = reference_q + shift_q[:, None]
    # (shallow convection that would leave a layer with negative humidity
    # leaves the water alone)
    keep_water = ~deep & np.any(inside & (reference_q < 0), axis=1)
    reference_q = np.where(keep_water[:, None], h, reference_q)
    change_t = np.where(inside, fraction*(reference_temp - t), 0.0)
    change_q = np.where(inside, fraction*(reference_q - h), 0.0)
    # deep convection that would leave the humidity negative is scaled back
    change_q = np.maximum(change_q, -h)
    rain = -np.sum(change_q*mass, axis=1)
    # (exactly the heat of the water rained out: P_T = P_q, also after the changes above)
    heat = np.sum(change_t*mass, axis=1)
    target = np.where(deep, rain*LATENT_HEAT/SPEC_HC_DRY_AIR, 0.0)
    change_t += np.where(inside, ((target - heat)/total_mass)[:, None], 0.0)
    temp[c] = t + change_t
    q[c] = h + change_q
    rain = np.where(deep, rain, 0.0)
    result = np.zeros(len(temp))
    result[c] = rain/atmosphere.dt
    fields.convective_precipitation[:] = result
    # (the top of the deep convection, for its clouds)
    highest = np.max(np.where(inside, np.arange(n)[None, :], 0), axis=1)
    rows = np.flatnonzero(c)
    fields.convection_top[rows] = np.where(deep & (rain > 0), atmosphere.levels[highest], 1.0)
    return result


# ---- clouds ----

def update_clouds(atmosphere):
    '''the cloud fraction of each layer, from its relative humidity (see
    CLOUD_RH), and the cloud cover of each column: layers of cloud next to
    each other overlap as much as they can (they are the same clouds),
    separate ones at random ('maximum-random overlap', Geleyn and
    Hollingsworth 1979), with the cloud of moist convection (Slingo 1987)
    added at random'''
    fields = atmosphere.pixel_fields
    rh = relative_humidity(atmosphere)
    diagnostic = CLOUD_SCHEME == 'diagnostic'
    if diagnostic:
        # (see CLOUD_SCHEME: a critical humidity for low and high cloud, and low cloud freeze-dried)
        low_layers = atmosphere.levels > CLOUD_LOW_SIGMA
        critical = np.where(low_layers, CLOUD_RH_LOW, CLOUD_RH_HIGH)[None, :]
        fraction = np.clip((rh - critical)/(1 - critical), 0.0, 1.0)**2
        dryness = np.clip(np.maximum(fields.humidity, 0.0)/FREEZE_DRY_HUMIDITY, FREEZE_DRY_LEAST, 1.0)
        fraction[:, low_layers] *= dryness[:, low_layers]
    else:
        fraction = np.clip((rh - CLOUD_RH)/(1 - CLOUD_RH), 0.0, 1.0)**2
    fraction[:, atmosphere.levels < CLOUD_TOP_SIGMA] = 0.0
    if STRATOCUMULUS:
        # (see STRATOCUMULUS: from the stability of the lower troposphere, over the sea)
        kappa = SPEC_GAS_CONST/SPEC_HC_DRY_AIR
        k700 = int(np.argmin(np.abs(atmosphere.levels - 0.7)))
        theta700 = fields.air_temp[:, k700]/atmosphere.levels[k700]**kappa
        stability = theta700 - fields.ground_temp
        deck = np.clip(STRATOCUMULUS_SLOPE*stability - STRATOCUMULUS_OFFSET, 0.0, STRATOCUMULUS_MAX)*(1 - fields.land_fraction)
        low = (atmosphere.levels > STRATOCUMULUS_SIGMA[0]) & (atmosphere.levels < STRATOCUMULUS_SIGMA[1])
        fraction[:, low] = np.maximum(fraction[:, low], deck[:, None])
    rain_mm_per_day = fields.convective_precipitation*86400.0
    with np.errstate(divide='ignore'):
        convective = np.where(rain_mm_per_day > 0.0,
                              np.clip(0.245 + 0.125*np.log(np.maximum(rain_mm_per_day, 1e-30)), 0.0, CONVECTIVE_CLOUD_MAX),
                              0.0)
    if diagnostic:
        # (deep convection's anvils, from its top down ANVIL_DEPTH)
        top = fields.convection_top[:, None]
        anvil = (atmosphere.levels[None, :] >= top) & (atmosphere.levels[None, :] <= top + ANVIL_DEPTH) & (top < 1.0)
        fraction = np.where(anvil, np.maximum(fraction, convective[:, None]), fraction)
        convective = np.zeros_like(convective)
    fields.cloud_fraction[:] = fraction
    # the clear sky, layer by layer up the column
    clear = np.ones(len(fraction))
    below = np.zeros(len(fraction))
    for k in range(atmosphere.n_levels):
        layer = np.minimum(fraction[:, k], 1 - 1e-9)
        clear *= (1 - np.maximum(layer, below))/(1 - below)
        below = layer
    fields.cloud_cover[:] = 1 - clear*(1 - convective)


def sunlight_in_air(atmosphere, solar, cos_sun):
    '''the sunlight (W/m^2) absorbed by the water vapour in each column, on
    its way down, and the warming of the air it gives (each layer in
    proportion to its water), from the sunlight arriving at the top (solar)
    with the sun at cos_sun from overhead. The fraction absorbed is Lacis and
    Hansen's (1974):
        A = 2.9 y / ((1 + 141.5 y)^0.635 + 5.925 y)
    of the water in the sun's slanting path, y = M u (u: the column's water,
    in cm; M = 35 / sqrt(1224 cos_sun^2 + 1), longer than the vertical path
    when the sun is low): ~15% of the sunlight in the moist tropics, ~5% over
    the poles. On Earth the air absorbs ~75 W/m^2 of sunlight (~20%), most of
    it by water vapour (the rest by ozone, high up, and clouds and dust,
    left out here)'''
    fields = atmosphere.pixel_fields
    mass = layer_mass(atmosphere)
    # (high up first: see OZONE_ABSORPTION)
    ozone = OZONE_ABSORPTION*solar
    if OZONE_ABSORPTION > 0:
        high = (atmosphere.levels < OZONE_SIGMA)[None, :]*mass
        fields.air_temp += atmosphere.dt*ozone[:, None]*high/np.sum(high, axis=1, keepdims=True)/(SPEC_HC_DRY_AIR*mass)
    water = np.maximum(fields.humidity, 0.0)*mass                           # (kg/m^2 in each layer)
    column = np.sum(water, axis=1)
    path = 35/np.sqrt(1224*np.maximum(cos_sun, 0.0)**2 + 1)*column/10       # (cm)
    absorbed = (solar - ozone)*2.9*path/((1 + 141.5*path)**0.635 + 5.925*path)
    share = water/np.maximum(column, 1e-30)[:, None]
    fields.air_temp += atmosphere.dt*absorbed[:, None]*share/(SPEC_HC_DRY_AIR*mass)
    # (the clouds' own absorption: see CLOUD_ABSORPTION)
    by_clouds = 0.0
    if CLOUD_ABSORPTION > 0 and clouds_on(atmosphere):
        by_clouds = CLOUD_ABSORPTION*fields.cloud_cover*(solar - ozone - absorbed)
        cloudy = fields.cloud_fraction*mass
        weight = np.where(np.sum(cloudy, axis=1, keepdims=True) > 0, cloudy, water)      # (no layered cloud: by the water)
        weight = weight/np.maximum(np.sum(weight, axis=1, keepdims=True), 1e-30)
        fields.air_temp += atmosphere.dt*by_clouds[:, None]*weight/(SPEC_HC_DRY_AIR*mass)
    return absorbed + ozone + by_clouds


def sunlight_absorbed(atmosphere, solar):
    '''the sunlight absorbed by the ground (W/m^2) from solar arriving (before
    reflection): the clouds reflect cloud_cover x CLOUD_ALBEDO of it, the
    ground its albedo of what gets through, and the clouds that much again
    of what the ground reflects, and so on'''
    fields = atmosphere.pixel_fields
    cloud = fields.cloud_cover*CLOUD_ALBEDO
    return solar*(1 - cloud)*(1 - fields.albedo)/(1 - fields.albedo*cloud)


# ---- rain evaporating as it falls ----

# rain falling through air that is not saturated partly evaporates on the
# way down, moistening and cooling that air: in the dry subtropics and
# continental interiors much of the rain never reaches the ground, while in
# the humid tropics little is lost. Rain falls from the layers it formed in
# (where convection and condensation took water from the air), and in each
# layer below, the rain arriving from above loses the fraction
#     RAIN_EVAPORATION (1 - relative humidity) x the layer's thickness in
#     sigma x (1 mm/day / the rain, in mm/day)^(1/2)
# (at most all of it, and no more than brings the layer to saturation): so
# light rain through dry air evaporates most, as drops are smaller and
# fewer (as Kessler 1969 and Sundqvist 1988). 0: none (all the rain reaches
# the ground). With 2, 1 mm/day of rain falling through 500 hPa of air at
# 50% relative humidity loses ~half; 20 mm/day through the humid air below
# tropical cloud (~100 hPa at 80%) ~1%. Water and moist enthalpy are
# conserved (the evaporated rain returns to the air, and its latent heat
# cools it). Default 4 since 4 Nov 2026 (DYNAMICS_ASSESSMENT section 21: on
# Earth at 2,400 pixels, a small gain over three years, and a drier Sahara)
RAIN_EVAPORATION = 4.0


def evaporate_rain(atmosphere, humidity_before, precipitation):
    '''let the rain (kg m^-2 s^-1 at the ground, each pixel) partly evaporate
    as it falls (see RAIN_EVAPORATION), from the layers it formed in
    (where the humidity fell from humidity_before); returns the rain
    reaching the ground'''
    fields = atmosphere.pixel_fields
    if RAIN_EVAPORATION <= 0 or not np.any(precipitation > 0):
        return precipitation
    dt = atmosphere.dt
    mass = layer_mass(atmosphere)
    # where it formed: the water each layer lost (kg/m^2/s), in proportion, adding up to the rain
    formed = np.maximum((humidity_before - fields.humidity)*mass, 0.0)/dt
    total = np.sum(formed, axis=1)
    formed *= np.where(total > 0, precipitation/np.maximum(total, 1e-30), 0.0)[:, None]
    pressure = layer_pressure(atmosphere)
    falling = np.zeros(len(precipitation))
    for k in range(atmosphere.n_levels - 1, -1, -1):
        # the rain arriving from above evaporates in this layer
        if np.any(falling > 0):
            q, t = fields.humidity[:, k], fields.air_temp[:, k]
            saturation = saturation_humidity(t, pressure[:, k])
            dryness = np.clip(1 - q/saturation, 0.0, 1.0)
            mm_per_day = np.maximum(falling*86400.0, 1e-6)
            share = np.minimum(1.0, RAIN_EVAPORATION*dryness*atmosphere.layer_thickness[k]/np.sqrt(mm_per_day))
            # (no more than brings it to saturation, allowing for the cooling: dq_sat/dT)
            _, dq_dt = saturation_humidity(t, pressure[:, k], derivative=True)
            room = np.maximum(saturation - q, 0.0)/(1 + LATENT_HEAT/SPEC_HC_DRY_AIR*dq_dt)*mass[:, k]/dt
            evaporated = np.minimum(share*falling, room)
            fields.humidity[:, k] += evaporated*dt/mass[:, k]
            fields.air_temp[:, k] -= LATENT_HEAT*evaporated*dt/(SPEC_HC_DRY_AIR*mass[:, k])
            falling = falling - evaporated
        falling = falling + formed[:, k]
    return np.maximum(falling, 0.0)


def convective_momentum_transport(atmosphere):
    '''the momentum that deep convection's updraughts and downdraughts carry
    (convective momentum transport): where deep convection rains
    (fields.convection_top < 1), the wind on each boundary (both
    components), in the layers the convection spans (the deeper of the
    boundary's two pixels'), is relaxed towards its mass-weighted mean over
    them, over CMT_TIMESCALE. The column's momentum is kept; the kinetic
    energy lost returns as heat (to the two pixels, a pixel's share the mean
    over its boundaries). Without it the trade winds' momentum stays near
    the ground and the upper tropical winds are too strong; with it the
    rain over the tropical seas is less excessive'''
    top = atmosphere.pixel_fields.convection_top
    b = atmosphere.boundary_pixels
    boundary_top = np.minimum(top[b[:, 0]], top[b[:, 1]])
    rows = boundary_top < 1.0
    if not np.any(rows):
        return
    inside = atmosphere.levels[None, :] >= boundary_top[rows][:, None]
    weight = atmosphere.layer_thickness[None, :]*inside
    share = min(1.0, atmosphere.dt/CMT_TIMESCALE)
    fields = atmosphere.boundary_fields
    lost = 0.0
    for name in ('wind_u', 'wind_v'):
        wind = getattr(fields, name)
        old = wind[rows]
        mean = np.sum(old*weight, axis=1)/np.maximum(np.sum(weight, axis=1), 1e-30)
        new = np.where(inside, old + share*(mean[:, None] - old), old)
        lost = lost + 0.5*(old**2 - new**2)
        wind[rows] = new
    n = len(top)
    count = np.bincount(b[:, 0], minlength=n) + np.bincount(b[:, 1], minlength=n)
    gain = np.zeros((n, lost.shape[1]))
    np.add.at(gain, b[rows, 0], lost)
    np.add.at(gain, b[rows, 1], lost)
    atmosphere.pixel_fields.air_temp[:] += gain/np.maximum(count, 1)[:, None]/SPEC_HC_DRY_AIR


# ---- each timestep ----

def rain(atmosphere):
    '''moist convection, then large-scale condensation (as switched on), and
    the rain they make: into the soil water of each pixel's land (the rest
    running off), and the precipitation fields'''
    fields = atmosphere.pixel_fields
    precipitation = np.zeros(len(atmosphere.pixels))
    humidity_before = fields.humidity.copy() if RAIN_EVAPORATION > 0 else None
    if MOIST_CONVECTION:
        precipitation += convect(atmosphere)
        if CONVECTIVE_MOMENTUM_TRANSPORT:
            convective_momentum_transport(atmosphere)
    else:
        fields.convective_precipitation[:] = 0.0
    if CONDENSATION:
        precipitation += condense(atmosphere)
    if RAIN_EVAPORATION > 0:
        # (some evaporates as it falls: see RAIN_EVAPORATION; the convective part in proportion)
        reaching = evaporate_rain(atmosphere, humidity_before, precipitation)
        fields.convective_precipitation[:] *= np.where(precipitation > 0, reaching/np.maximum(precipitation, 1e-30), 0.0)
        precipitation = reaching
    fields.precipitation[:] = precipitation
    fields.precipitation_total += precipitation*atmosphere.dt
    land = fields.land_fraction > 0
    # (on land: some runs off at once (RUNOFF), the rest soaks in, and what would overfill the bucket runs off;
    # below freezing, with snow on land, it is kept as snow instead: see snow.py)
    rain_on_land = snow.catch(atmosphere, precipitation*atmosphere.dt)
    soaking = rain_on_land*(1 - RUNOFF*(fields.soil_water/BUCKET_CAPACITY)**RUNOFF_EXPONENT) if RUNOFF > 0 else rain_on_land
    filled = fields.soil_water + soaking
    fields.runoff_total += np.where(land, rain_on_land - soaking + np.maximum(filled - BUCKET_CAPACITY, 0.0), 0.0)
    fields.soil_water[:] = np.where(land, np.minimum(filled, BUCKET_CAPACITY), 0.0)


def water_in_air(atmosphere):
    '''the total mass of water vapour in the atmosphere (kg)'''
    return np.sum(atmosphere.pixel_fields.humidity*layer_mass(atmosphere)*atmosphere.pixel_area[:, None])
