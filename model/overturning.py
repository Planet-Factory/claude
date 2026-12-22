'''The ocean's overturning circulation, for the slab sea (the one layer of
water whose temperature is the sea's surface temperature): a cold sink that
carries heat from the warm seas to the cold ones, and keeps the sea ice at a
sensible extent. Off by default ([physics] ocean_overturning = "off").

Without it the slab sea cannot move heat at all, so every sea is in balance
with the air above it alone: on Earth the seas poleward of ~50 degrees
(the Southern Ocean, the North Atlantic and the Nordic seas) freeze far
too much, as they lose the ~2 PW the real ocean brings them.

How it works (the same in both modes): water sinks where the sea is
coldest, flows along the bottom, and upwells where it is warm. A volume
OVERTURNING_STRENGTH sverdrups (1 Sv = 1e6 m^3/s) of water upwells, spread
over the upwelling region by its area of open water, and cools each pixel
by rho c V (T_water - T_deep), V its share of the flow and T_deep the
temperature of the water that sank (only where the water is warmer than
that). The same heat is given back to the return region, the cold seas,
where the warm surface water flows to replace the water that sank: there it
melts the sea ice from below first, then warms the water. So the ocean as a
whole neither gains nor loses heat: the scheme only moves it. The cold
seas' temperatures are running means over OVERTURNING_DAYS, so the regions
change slowly, with the seasons.

The two modes:
  "latitudes" (an Earth-like planet): upwelling over the open sea within
      OVERTURNING_UPWELLING_LATITUDE degrees of the equator; the water sinks
      from the open sea poleward of OVERTURNING_SINK_LATITUDE (T_deep its
      mean temperature) and the heat goes back to all the sea, open or
      frozen, poleward of OVERTURNING_RETURN_LATITUDE; each hemisphere has
      its own overturning, the strength shared by their areas of upwelling.
      It assumes the poles are the cold places, so it is only for planets
      like Earth: on a tidally locked planet (cold on the night side) or
      one tilted so far that its poles are warmer than its equator, it puts
      the sinking in the wrong place.
  "coldest" (any planet: no geography assumed): the water sinks from the
      coldest OVERTURNING_SINK_FRACTION of the open sea (by area, and by its
      running-mean temperature), upwells over all the open sea, and the heat
      goes back to the coldest OVERTURNING_RETURN_FRACTION of the open sea:
      the edge of the sea ice, wherever it is. It finds the cold sea
      wherever the planet puts it: near the terminator of a tidally locked
      planet, in the winter hemisphere, or at the equator of one tipped on
      its side.

What it does (polar/NOTES.md, the overturn cold sink tests, 30 Nov - 2 Dec
2026): on Earth, 20-40 Sv carries 1-3 PW out of the tropics (Earth's ocean:
~2-3 PW) and thins the sea ice; it warms the planet, which the clouds then
amplify (they thin as it warms), so the planet warms for years; with
greenhouse_gases 0.88 it drifts no faster than the model without it. On a
tidally locked aquaplanet, "coldest" keeps the sea open on the day side,
where without it the ice spreads over it.
'''
import numpy as np

OVERTURNING = 'off'                  # 'off', 'latitudes' or 'coldest' (above)
OVERTURNING_TYPES = ('off', 'latitudes', 'coldest')
OVERTURNING_STRENGTH = 20.0          # Sv (1e6 m^3/s) of water upwelling over the whole planet
OVERTURNING_DAYS = 30.0              # the cold seas' temperatures are running means over this many days
# "latitudes"
OVERTURNING_UPWELLING_LATITUDE = 15.0    # degrees: upwelling over the open sea within this of the equator
OVERTURNING_SINK_LATITUDE = 50.0         # ...sinking from the open sea poleward of this
OVERTURNING_RETURN_LATITUDE = 35.0       # ...the heat back to the sea poleward of this
# "coldest"
OVERTURNING_SINK_FRACTION = 0.1          # the coldest fraction of the open sea, by area, sinks
OVERTURNING_RETURN_FRACTION = 0.25       # the heat goes back to the coldest fraction of the open sea

WATER_DENSITY = 1025.0               # kg/m^3 (sea water)
WATER_HEAT_CAPACITY = 3990.0         # J/kg/K (sea water)


def coldest(values, weights, fraction):
    '''the pixels holding the coldest fraction of the weight (e.g. of the open sea's area)'''
    weights = np.where(weights > 0, weights, 0.0)
    order = np.argsort(values)
    total = np.cumsum(weights[order])
    found = np.zeros(len(values), bool)
    if total[-1] <= 0:
        return found
    found[order[:int(np.searchsorted(total, fraction*total[-1])) + 1]] = True
    return found & (weights > 0)


WARN_TILT = 45.0    # degrees: "latitudes" warns above this axial tilt (above ~54 the poles get more sunlight over a year than the equator)


def warn(atmosphere, key, message):
    '''print a warning once per run (atmosphere)'''
    said = getattr(atmosphere, 'overturning_warned', set())
    if key not in said:
        print('WARNING: ' + message)
        said.add(key)
        atmosphere.overturning_warned = said


def check_latitudes(atmosphere, mean, open_sea, latitude, whole_sea=None):
    '''"latitudes" assumes an Earth-like planet, with its cold seas near the
    poles: warn if the settings or the planet's own climate say otherwise'''
    import claude_constants as constants
    suggestion = ('consider ocean_overturning = "coldest", which finds the cold seas wherever they are '
                  '(see overturning.py)')
    if abs(constants.AXIAL_TILT) > WARN_TILT:
        warn(atmosphere, 'tilt', f'ocean_overturning = "latitudes" assumes an Earth-like planet, but the axial tilt is '
             f'{constants.AXIAL_TILT:g} degrees, so the poles may be warmer than the equator: {suggestion}')
    # once the running means have settled, look at each hemisphere's water
    if getattr(atmosphere, 'overturning_time', 0.0) < 2*OVERTURNING_DAYS*86400:
        return
    whole_sea = open_sea if whole_sea is None else whole_sea
    tropics = np.abs(latitude) < OVERTURNING_UPWELLING_LATITUDE
    if np.sum(whole_sea[tropics]) > 0 and np.sum(open_sea[tropics]) < 0.75*np.sum(whole_sea[tropics]):
        warn(atmosphere, 'tropics', f'ocean_overturning = "latitudes": over a quarter of the sea within '
             f'{OVERTURNING_UPWELLING_LATITUDE:g} degrees of the equator is frozen, so the planet\'s cold seas are not '
             f'just near its poles (as on a tidally locked planet): {suggestion}')
    for name, hemisphere in (('northern', latitude >= 0), ('southern', latitude < 0)):
        up = hemisphere & (np.abs(latitude) < OVERTURNING_UPWELLING_LATITUDE)
        sink = hemisphere & (np.abs(latitude) >= OVERTURNING_SINK_LATITUDE)
        if np.sum(open_sea[up]) <= 0:
            continue
        if np.sum(whole_sea[sink]) <= 0:
            warn(atmosphere, name, f'ocean_overturning = "latitudes": the {name} hemisphere has no sea poleward '
                 f'of {OVERTURNING_SINK_LATITUDE:g} degrees for the water to sink from, so its overturning carries '
                 f'no heat: {suggestion}')
        elif np.sum(open_sea[sink]) <= 0:
            continue    # the polar sea is all frozen: cold, as the scheme assumes
        elif (np.sum((open_sea*mean)[sink])/np.sum(open_sea[sink])
              >= np.sum((open_sea*mean)[up])/np.sum(open_sea[up]) - 1.0):
            warn(atmosphere, name, f'ocean_overturning = "latitudes": the {name} sea poleward of '
                 f'{OVERTURNING_SINK_LATITUDE:g} degrees is not colder than the tropical sea, so the overturning '
                 f'carries little or no heat (as on a tidally locked or strongly tilted planet): {suggestion}')


def update(atmosphere):
    '''move the sea's heat by the overturning (see above), for one timestep:
    changes the sea part of each pixel's ground_temp and the sea ice'''
    if OVERTURNING == 'off':
        return
    import land_sea_processes as lsp
    fields = atmosphere.pixel_fields
    dt = getattr(atmosphere, 'dt', 0.0) or 0.0
    n = len(fields.ground_temp)
    sea = np.clip(1 - fields.land_fraction, 0.0, 1.0)
    if dt <= 0 or not np.any(sea > 0):
        return
    freezing = lsp.FREEZING_TEMPERATURE
    cover = np.where(sea > 0, np.clip(fields.ice_thickness/lsp.COVERING_THICKNESS, 0.0, 1.0), 0.0)
    water = np.maximum(fields.ground_temp, freezing)         # the open water's temperature
    # the running mean of the open water's temperature (started afresh on each grid)
    mean = getattr(atmosphere, 'overturning_mean', None)
    if mean is None or len(mean) != n:
        mean = water.copy()
        atmosphere.overturning_time = 0.0
    mean += min(dt/(OVERTURNING_DAYS*86400), 1.0)*(water - mean)
    atmosphere.overturning_mean = mean
    atmosphere.overturning_time = getattr(atmosphere, 'overturning_time', 0.0) + dt
    area = atmosphere.pixel_area
    latitude = 90 - np.degrees(atmosphere.pixel_colatitude)
    open_sea = sea*(1 - cover)*area                          # m^2 of open water
    whole_sea = sea*area
    if OVERTURNING == 'latitudes':
        check_latitudes(atmosphere, mean, open_sea, latitude, whole_sea)
        upwelling = np.where(np.abs(latitude) < OVERTURNING_UPWELLING_LATITUDE, open_sea, 0.0)
        sinks = (np.abs(latitude) >= OVERTURNING_SINK_LATITUDE) & (open_sea > 0)
        returns = np.where(np.abs(latitude) >= OVERTURNING_RETURN_LATITUDE, whole_sea, 0.0)
        groups = [latitude >= 0, latitude < 0]
    else:
        upwelling = open_sea
        sinks = coldest(mean, open_sea, OVERTURNING_SINK_FRACTION)
        returns = np.where(coldest(mean, open_sea, OVERTURNING_RETURN_FRACTION), whole_sea, 0.0)
        groups = [np.ones(n, bool)]
    heat = np.zeros(n)                                       # W into each pixel's sea
    all_upwelling = np.sum(upwelling)
    for group in groups:
        up = np.where(group, upwelling, 0.0)
        sink_area = np.where(group & sinks, open_sea, 0.0)
        back = np.where(group, returns, 0.0)
        if np.sum(up) <= 0 or np.sum(back) <= 0:
            continue
        volume = OVERTURNING_STRENGTH*1e6*np.sum(up)/all_upwelling      # m^3/s
        deep = np.sum(sink_area*mean)/np.sum(sink_area) if np.sum(sink_area) > 0 else freezing
        cooling = WATER_DENSITY*WATER_HEAT_CAPACITY*volume*up/np.sum(up)*np.maximum(water - deep, 0.0)
        heat += np.sum(cooling)*back/np.sum(back) - cooling
    # per square metre of the pixel: heat given to the sea melts its ice first
    energy = heat*dt/area
    to_ice = np.where((energy > 0) & (fields.ice_thickness > 0), energy*cover, 0.0)
    melt = np.minimum(to_ice, fields.ice_thickness*sea*lsp.ICE_LATENT_HEAT)
    has_sea = sea > 0
    fields.ice_thickness[:] = np.where(has_sea, np.maximum(
        fields.ice_thickness - melt/(np.maximum(sea, 1e-9)*lsp.ICE_LATENT_HEAT), 0.0), 0.0)
    fields.ground_temp[:] += np.where(has_sea, (energy - melt)/np.maximum(fields.ground_heat_capacity, 1.0), 0.0)
    fields.sea_ice[:] = sea*np.clip(fields.ice_thickness/lsp.COVERING_THICKNESS, 0.0, 1.0)
    fields.overturning_heat_flux[:] = heat/area
    lsp.surface_properties(atmosphere)
