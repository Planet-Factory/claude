'''Snow on land ([physics] snow_on_land; on by default since 9 Dec 2026).

Where the air 2 m above the land is below freezing (SNOWFALL_TEMP), the
land's precipitation falls as snow: it is kept in a store (fields.snow, kg
of water per m^2 of land, i.e. mm) instead of soaking into the soil. The
snow melts when the ground warms above 0 C, the latent heat of melting
taken from the ground and the water given to the soil (what would overfill
the soil runs off). The store is capped at SNOW_MOST (the rest runs off, as
glaciers flow away).

Snow covers the land in proportion to snow/SNOW_MASKING_DEPTH, raising its
albedo (see add_albedo) towards SNOW_ALBEDO, open snow (tundra, ice
sheets), or FOREST_SNOW_ALBEDO where forests stand above it: where the
warmest month (fields.warmest_month: the yearly peak of a 30-day running
mean of the 2 m air, fields.month_temp, falling WARMEST_MONTH_FALL a year
so that it follows a changing climate) is warmer than TREE_LINE_TEMP, the
tree line of Koppen's climates. Melting snow is darker: its albedo falls
towards MELTING_SNOW_ALBEDO as the ground warms from -10 C to 0 C.

Without snow the land's albedo is the same everywhere (0.13), so Antarctica
and the winter continents absorb as much sunlight as a forest in summer:
the ice sheets came out as tundra and the boreal winters too mild.'''
import numpy as np

import claude_constants as constants

# snow on land at all (set from [physics] snow_on_land)
SNOW_ON_LAND = True
# below this 2 m air temperature (K) the land's precipitation is snow
SNOWFALL_TEMP = 273.15
# the most snow kept (kg m^-2, i.e. mm of water); the rest runs off
SNOW_MOST = 2000.0
# snow this deep (mm of water) covers the land completely
SNOW_MASKING_DEPTH = 20.0
# the albedo of open snow (tundra, ice sheets) and of snow under forests
SNOW_ALBEDO = 0.65
FOREST_SNOW_ALBEDO = 0.35
# ...falling to this as the ground warms from -10 C to 0 C (melting snow)
MELTING_SNOW_ALBEDO = 0.45
# forests where the warmest month is warmer than this (K): 10 C, the tree line
TREE_LINE_TEMP = 283.15
# the warmest month's running mean (s), and how fast its peak falls (K per year)
MONTH = 30*86400.0
WARMEST_MONTH_FALL = 5.0
# on a start with no warmest month yet (e.g. from a state saved without
# snow), the warmest month is taken as this far above the 2 m air (K), so
# that the forests start where they are and are not first taken for tundra
WARMEST_MONTH_START = 30.0
# latent heat of melting (J per kg of water)
LATENT_HEAT_FUSION = 3.34e5


def catch(atmosphere, falling):
    '''the precipitation reaching the land in this timestep (kg m^-2, an
    array per pixel) that falls as snow goes into the snow store; returns
    the rest, which falls as rain (all of it with SNOW_ON_LAND off)'''
    if not SNOW_ON_LAND:
        return falling
    fields = atmosphere.pixel_fields
    cold = (fields.land_fraction > 0) & (fields.air_temp_2m < SNOWFALL_TEMP)
    snow = fields.snow + np.where(cold, falling, 0.0)
    fields.runoff_total += np.maximum(snow - SNOW_MOST, 0.0)
    fields.snow[:] = np.minimum(snow, SNOW_MOST)
    return np.where(cold, 0.0, falling)


def update(atmosphere):
    '''each timestep, after the ground's temperature is updated: the snow
    that the ground's heat above melting melts (its water into the soil),
    and the warmest month (for the tree line)'''
    if not SNOW_ON_LAND:
        return
    import moisture
    fields = atmosphere.pixel_fields
    land = fields.land_fraction
    snow = fields.snow
    # heat above melting in the ground's surface layer (J per m^2 of pixel)
    spare = np.maximum(fields.ground_temp - 273.15, 0.0)*fields.ground_heat_capacity
    melt = np.where((land > 0) & (snow > 0), np.minimum(spare, snow*LATENT_HEAT_FUSION*land), 0.0)
    fields.ground_temp[:] -= melt/np.maximum(fields.ground_heat_capacity, 1.0)
    water = melt/LATENT_HEAT_FUSION/np.maximum(land, 1e-9)        # mm over the land
    fields.snow[:] = np.where(land > 0, snow - water, 0.0)
    filled = fields.soil_water + water
    fields.runoff_total += np.where(land > 0, np.maximum(filled - moisture.BUCKET_CAPACITY, 0.0), 0.0)
    fields.soil_water[:] = np.where(land > 0, np.minimum(filled, moisture.BUCKET_CAPACITY), 0.0)
    # the warmest month: a 30-day running mean of the 2 m air, and its peak
    new = fields.month_temp == 0
    if np.any(new):
        fields.month_temp[new] = fields.air_temp_2m[new]
        fields.warmest_month[new] = fields.air_temp_2m[new] + WARMEST_MONTH_START
    dt = atmosphere.dt
    # The tree line follows the seasonal peak. Keep the historical
    # averaging times on the original seasonal scheme.
    orbital = constants.SEASONS == 'circular'
    year = constants.YEAR if orbital else 365 * constants.EARTH_DAY
    month = year / 12 if orbital else MONTH
    fields.month_temp += min(dt/month, 1.0)*(fields.air_temp_2m - fields.month_temp)
    fields.warmest_month[:] = np.maximum(fields.month_temp,
                                         fields.warmest_month - dt*WARMEST_MONTH_FALL/year)


def add_albedo(atmosphere, base):
    '''raise the albedo of each pixel's land (base: the bare land's) by its
    snow cover (see the module's explanation)'''
    if not SNOW_ON_LAND:
        return
    fields = atmosphere.pixel_fields
    cover = np.clip(fields.snow/SNOW_MASKING_DEPTH, 0.0, 1.0)
    albedo = np.where(fields.warmest_month > TREE_LINE_TEMP, FOREST_SNOW_ALBEDO, SNOW_ALBEDO)
    cold = np.clip((273.15 - fields.ground_temp)/10.0, 0.0, 1.0)
    albedo = np.minimum(albedo, MELTING_SNOW_ALBEDO + (albedo - MELTING_SNOW_ALBEDO)*cold)
    fields.albedo[:] += fields.land_fraction*cover*np.maximum(albedo - base, 0.0)
