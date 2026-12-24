'''Processes of the planet's surface that depend on whether it is land or
sea, and change it as the climate changes: what the surface is like (how
much heat it holds, how much sunlight it reflects) in each pixel.

Each process is a function of its own below, with its constants beside it,
and update() runs them all once per timestep (from simulation.run, after the
temperature of the ground has changed). To add one (e.g. snow on land), write
a function like update_sea_ice that changes the pixel fields it needs, call
it from update(), and, if it changes the surface's heat capacity or albedo,
include it in surface_properties().

What a pixel is made of (see grid.set_terrain and terrain.py):
  - land_fraction: the fraction of it that is land; the rest is sea;
  - sea_ice: the fraction of it that is sea covered by ice (at most
    1 - land_fraction).

Processes:
  - sea ice (update_sea_ice).
'''
import numpy as np

import claude_constants as constants
import moisture
import snow

# ---- sea ice ----

# the sea freezes when its surface cools to this temperature (K; sea water,
# being salty, freezes a little below 273 K), and thaws when it warms above it
FREEZING_TEMPERATURE = 271.0
# how much sunlight a pixel's ice reflects (0-1). This takes the place of the
# planet's albedo (claude_constants.ALBEDO, 0.3 for Earth, which also stands
# for its clouds; or, with clouds, SURFACE_ALBEDO) over the ice: sea ice
# itself reflects ~0.5-0.7, fresh snow on it more
SEA_ICE_ALBEDO = 0.6
# the heat capacity of the surface of ice (J m^-2 K^-1): the ice cuts the air
# off from the water below, so its surface warms and cools like land's,
# rather than like the 50 m of sea under it
SEA_ICE_HEAT_CAPACITY = constants.GROUND_HEAT_CAPACITY
# switch sea ice off (False) to leave the sea open at any temperature
SEA_ICE = True
# ...and how it forms and melts. False: at once, all of a pixel's sea, at
# FREEZING_TEMPERATURE (update_sea_ice, as before). True: as ice does (update_ice_thickness):
#   - freezing takes the latent heat of the ice that forms: open water
#     cooled below freezing is held there, its lost heat freezing ice
#     (ICE_LATENT_HEAT per m^3), so the ice thickens over weeks, not at once;
#   - the ice covers its share of the sea in proportion to its thickness,
#     all of it from COVERING_THICKNESS (so the ice edge is gradual);
#   - under ice, the water stays at freezing, and heat conducts up through
#     the ice to its surface, ICE_CONDUCTIVITY (T_freezing - T_surface) /
#     thickness, thickening it from below and keeping its surface from
#     cooling as far as land would;
#   - ice warmed to MELTING_TEMPERATURE melts, its latent heat taken from the
#     surface (which stays at melting until the ice has gone).
# Without the latent heat and the heat from below, the sea froze over far
# too readily: on Earth, around Antarctica, out to ~55 S, its surface down to
# -25 C (RADIATION_ASSESSMENT.md / SURFACE_PRESSURE_OPTIONS.md)
SEA_ICE_THERMODYNAMICS = True
ICE_LATENT_HEAT = 917*3.34E5        # J per m^3 of ice
COVERING_THICKNESS = 0.5            # m
ICE_CONDUCTIVITY = 2.0              # W m^-1 K^-1
MELTING_TEMPERATURE = 273.15        # K: the ice's surface
MIN_THICKNESS = 0.05                # m: (for the conduction, so it stays bounded)


def update_ice_thickness(atmosphere):
    '''sea ice that forms and melts with its latent heat (see
    SEA_ICE_THERMODYNAMICS): changes the ice's thickness, the surface's
    temperature, and the fraction of the pixel the ice covers'''
    fields = atmosphere.pixel_fields
    dt = getattr(atmosphere, 'dt', 0.0) or 0.0      # (none while the grid is being built)
    sea = 1 - fields.land_fraction
    has_sea = sea > 0
    sea_share = np.maximum(sea, 1e-9)
    thickness = fields.ice_thickness
    temp = fields.ground_temp
    capacity = fields.ground_heat_capacity
    cover = np.clip(thickness/COVERING_THICKNESS, 0.0, 1.0)
    # 1. heat conducted up through the ice (from the water below, at freezing) to its surface, where it is colder
    conducted = np.where(has_sea & (thickness > 0),
                         ICE_CONDUCTIVITY*np.maximum(FREEZING_TEMPERATURE - temp, 0.0)
                         / np.maximum(thickness, MIN_THICKNESS), 0.0)*sea*cover*dt     # (J per m^2 of the pixel)
    conducted = np.minimum(conducted, capacity*np.maximum(FREEZING_TEMPERATURE - temp, 0.0))
    temp += conducted/capacity
    thickness += conducted/(sea_share*ICE_LATENT_HEAT)
    # 2. open water cooled below freezing: held at freezing, the heat it lost freezing ice
    open_water = has_sea & (cover < 1)
    deficit = np.where(open_water, capacity*np.maximum(FREEZING_TEMPERATURE - temp, 0.0), 0.0)
    temp[:] = np.where(deficit > 0, FREEZING_TEMPERATURE, temp)
    thickness += deficit/(sea_share*ICE_LATENT_HEAT)
    # 3. ice warmed above melting: melts, the surface held at melting until it has gone
    excess = np.where(has_sea & (thickness > 0), capacity*np.maximum(temp - MELTING_TEMPERATURE, 0.0), 0.0)
    melt = np.minimum(excess, thickness*sea_share*ICE_LATENT_HEAT)
    temp -= melt/capacity
    thickness -= melt/(sea_share*ICE_LATENT_HEAT)
    thickness[:] = np.where(has_sea, np.maximum(thickness, 0.0), 0.0)
    fields.sea_ice[:] = sea*np.clip(thickness/COVERING_THICKNESS, 0.0, 1.0)


def update_sea_ice(atmosphere):
    '''sea ice, crudely: the sea in each pixel is frozen while the surface
    is at or below FREEZING_TEMPERATURE, and open above it, at once in
    either direction (the heat taken to freeze and given back to thaw it is
    left out). All of a pixel's sea freezes or thaws together, so the ice
    covers its sea fraction, 1 - land_fraction'''
    if SEA_ICE and SEA_ICE_THERMODYNAMICS:
        update_ice_thickness(atmosphere)
        return
    fields = atmosphere.pixel_fields
    sea = 1 - fields.land_fraction
    frozen = SEA_ICE & (fields.ground_temp <= FREEZING_TEMPERATURE)
    fields.sea_ice[:] = np.where(frozen, sea, 0.0)


# ---- what the surface is like, from all the processes ----

# dry land is brighter than wet: bare sand and rock reflect 30-40% of the
# sunlight (the Sahara, Arabia), soil under vegetation ~10-15%. With
# DRY_LAND_ALBEDO > 0 (and the model's own clouds and soil water), the land's
# albedo rises from SURFACE_ALBEDO, with wet soil, to DRY_LAND_ALBEDO, with
# none, in proportion to the soil's dryness (1 - wetness, the wetness as in
# the evaporation's beta: moisture.soil_wetness). The extra sunlight
# reflected cools the column, which sinks and dries further (Charney 1975).
# 0: the land's albedo is SURFACE_ALBEDO, whatever its soil water
DRY_LAND_ALBEDO = 0.0
# ...and which soil counts as dry. 0: as the evaporation's (above). > 0 (mm of
# soil water): only soil drier than this brightens, in proportion to
# 1 - soil water/DRY_LAND_SOIL, so that bare desert does, but not the
# seasonally dry soil of savanna and forest (most land's soil is below the
# evaporation's threshold, BUCKET_FREE_FRACTION of the bucket, some of the year)
DRY_LAND_SOIL = 0.0

def land_dryness(fields):
    '''how dry each pixel's soil is for its albedo, 0 (wet) to 1 (no water):
    see DRY_LAND_SOIL'''
    if DRY_LAND_SOIL > 0:
        return np.clip(1 - fields.soil_water/DRY_LAND_SOIL, 0.0, 1.0)
    return 1 - moisture.soil_wetness(fields)

def surface_properties(atmosphere):
    '''set each pixel's albedo and the heat capacity of its surface, from its
    land, open sea and sea ice, in proportion to each:
      - albedo: the planet's (ALBEDO; or, when the model has clouds of its own,
        SURFACE_ALBEDO: see moisture.surface_albedo) over land and open sea,
        SEA_ICE_ALBEDO over ice;
      - heat capacity: land GROUND_HEAT_CAPACITY (or its surface layer's,
        GROUND_DAILY_HEAT_CAPACITY, with two layers), open sea SEA_HEAT_CAPACITY
        (times atmosphere.sea_depth_fraction, less than 1 during the spin-up;
        see model_run), ice SEA_ICE_HEAT_CAPACITY'''
    fields = atmosphere.pixel_fields
    land, ice = fields.land_fraction, fields.sea_ice
    open_sea = 1 - land - ice
    depth = getattr(atmosphere, 'sea_depth_fraction', 1.0)
    fields.albedo[:] = (land + open_sea)*moisture.surface_albedo(atmosphere) + ice*SEA_ICE_ALBEDO
    land_base = moisture.surface_albedo(atmosphere)
    if DRY_LAND_ALBEDO > 0 and moisture.clouds_on(atmosphere):
        # (dry land brighter: see DRY_LAND_ALBEDO)
        brightening = (DRY_LAND_ALBEDO - constants.SURFACE_ALBEDO)*land_dryness(fields)
        fields.albedo[:] += land*brightening
        # Snow replaces the dry soil's reflectivity on the covered area.
        land_base = land_base + brightening
    # (snow-covered land brighter, if on: see snow.py)
    snow.add_albedo(atmosphere, land_base)
    # (land: its surface layer, with two layers of ground: see constants.GROUND_LAYERS)
    land_capacity = constants.GROUND_DAILY_HEAT_CAPACITY if constants.GROUND_LAYERS == 2 else constants.GROUND_HEAT_CAPACITY
    fields.ground_heat_capacity[:] = (land*land_capacity
                                      + open_sea*constants.SEA_HEAT_CAPACITY*depth
                                      + ice*SEA_ICE_HEAT_CAPACITY)


def has_sea(atmosphere):
    return bool(np.any(atmosphere.pixel_fields.land_fraction < 1))


def update(atmosphere):
    '''all the land and sea processes, once per timestep (on a planet that is
    all land, only its albedo, which depends on whether there are clouds)'''
    if has_sea(atmosphere):
        update_sea_ice(atmosphere)
    surface_properties(atmosphere)
