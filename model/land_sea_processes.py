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

# ---- sea ice ----

# the sea freezes when its surface cools to this temperature (K; sea water,
# being salty, freezes a little below 273 K), and thaws when it warms above it
FREEZING_TEMPERATURE = 271.0
# how much sunlight a pixel's ice reflects to space (0-1). This takes the
# place of the planet's albedo (claude_constants.ALBEDO, 0.3 for Earth, which
# also stands for its clouds) over the ice: sea ice itself reflects ~0.5-0.7,
# fresh snow on it more
SEA_ICE_ALBEDO = 0.6
# the heat capacity of the surface of ice (J m^-2 K^-1): the ice cuts the air
# off from the water below, so its surface warms and cools like land's,
# rather than like the 50 m of sea under it
SEA_ICE_HEAT_CAPACITY = constants.GROUND_HEAT_CAPACITY
# switch sea ice off (False) to leave the sea open at any temperature
SEA_ICE = True


def update_sea_ice(atmosphere):
    '''sea ice, crudely: the sea in each pixel is frozen while the surface
    is at or below FREEZING_TEMPERATURE, and open above it, at once in
    either direction (the heat taken to freeze and given back to thaw it is
    left out). All of a pixel's sea freezes or thaws together, so the ice
    covers its sea fraction, 1 - land_fraction'''
    fields = atmosphere.pixel_fields
    sea = 1 - fields.land_fraction
    frozen = SEA_ICE & (fields.ground_temp <= FREEZING_TEMPERATURE)
    fields.sea_ice[:] = np.where(frozen, sea, 0.0)


# ---- what the surface is like, from all the processes ----

def surface_properties(atmosphere):
    '''set each pixel's albedo and the heat capacity of its surface, from its
    land, open sea and sea ice, in proportion to each:
      - albedo: the planet's (ALBEDO) over land and open sea, SEA_ICE_ALBEDO
        over ice;
      - heat capacity: land GROUND_HEAT_CAPACITY, open sea SEA_HEAT_CAPACITY
        (times atmosphere.sea_depth_fraction, less than 1 during the spin-up;
        see model_run), ice SEA_ICE_HEAT_CAPACITY'''
    fields = atmosphere.pixel_fields
    land, ice = fields.land_fraction, fields.sea_ice
    open_sea = 1 - land - ice
    depth = getattr(atmosphere, 'sea_depth_fraction', 1.0)
    fields.albedo[:] = (land + open_sea)*constants.ALBEDO + ice*SEA_ICE_ALBEDO
    fields.ground_heat_capacity[:] = (land*constants.GROUND_HEAT_CAPACITY
                                      + open_sea*constants.SEA_HEAT_CAPACITY*depth
                                      + ice*SEA_ICE_HEAT_CAPACITY)


def has_sea(atmosphere):
    return bool(np.any(atmosphere.pixel_fields.land_fraction < 1))


def update(atmosphere):
    '''all the land and sea processes, once per timestep (nothing to do on a
    planet that is all land)'''
    if not has_sea(atmosphere):
        return
    update_sea_ice(atmosphere)
    surface_properties(atmosphere)
