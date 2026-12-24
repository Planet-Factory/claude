'''The ocean's heat transport, for the sea's 'mixed layer' (the slab of
water whose temperature is the sea's surface temperature, the sea part of
each pixel's ground_temp). Without it the sea is still water: it cannot carry
heat polewards, and it has no currents and no upwelling, so there are no
cold eastern oceans (which hold the subtropical highs over the east of each
basin, and make the coastal deserts: the Atacama, the Namib, Baja
California, western Australia).

With OCEAN_TRANSPORT on ([physics] ocean_transport), each timestep:
  - DIFFUSION: the mixed layer's heat spreads between neighbouring pixels of
    sea, as the ocean's eddies and gyres carry it, at OCEAN_DIFFUSIVITY
    (m^2/s): 2E4 carries ~1 PW across the mid-latitudes, the order of
    Earth's ocean heat transport;
  - EKMAN TRANSPORT: the wind's stress on the sea, tau = rho_air C_D |v| v
    (the wind in the lowest layer), drives the surface water at right angles
    to it, M = tau x up / f (kg m^-1 s^-1; to the right of the wind in the
    north, the left in the south), carrying the mixed layer's heat with it
    (f, the Coriolis parameter, at least its value at EKMAN_LATITUDE
    degrees: at the equator the transport would be unbounded);
  - UPWELLING: where that transport diverges (along the eastern coasts of
    the oceans under winds blowing towards the equator, and along the
    equator under the trade winds), water rises from below the mixed layer
    to replace it, UPWELLING_CONTRAST K colder (but not below freezing), and
    cools the surface; where it converges, the surface water sinks;
  - the planet's ocean as a whole neither gains nor loses heat: what
    upwelling takes from the surface is returned to it where the surface
    water converges and sinks (HEAT_RETURN), as the real ocean's gyres carry
    the cold upwelled water there and warm it, so it only moves heat around.
On Earth (SURFACE_PRESSURE_OPTIONS.md) it carries ~40-50 W/m^2 out of the
equatorial seas, as the real ocean does, but at 1200 pixels it cannot make
the cold eastern oceans (off Peru, California, Namibia: still ~27 C, against
~19), and the climates came out ~1 point worse than with no transport: so
it is off by default.
All of it from the planet's own winds, coasts and rotation: it works the
same on any planet with seas.
'''
import numpy as np
from scipy import sparse
from scipy.sparse import linalg as sparse_linalg

import claude_constants as constants

# the scheme on (True) or off (False: the sea's mixed layer stays where it is)
OCEAN_TRANSPORT = False
# the eddy diffusivity of the mixed layer's heat (m^2/s)
OCEAN_DIFFUSIVITY = 2E4
# the depth of the mixed layer (m): its heat capacity per area is SEA_HEAT_CAPACITY (4.2E6 J/m^3/K x this)
MIXED_LAYER_DEPTH = 50.0
WATER_HEAT_CAPACITY = 4000.0        # J/kg/K (sea water)
# Ekman transport: the least |latitude| (degrees) whose Coriolis parameter is used
EKMAN_LATITUDE = 5.0
# how much colder the water upwelling from below the mixed layer is (K)
UPWELLING_CONTRAST = 10.0
FREEZING = 271.0
# where the heat upwelling takes from the surface (and any other imbalance) is
# returned: 'uniform', spread evenly over all the sea; or 'sinking', where the
# surface water converges and sinks (under the subtropical highs, where the
# Ekman transport from the trade winds and the westerlies meets), in
# proportion to how much sinks, as the cold upwelled water is carried there
# and warmed in the real ocean's gyres. Spread evenly, the heat taken from the
# equator warmed the eastern oceans and the Southern Ocean instead (~6 C),
# weakening the southern jet by a third (SURFACE_PRESSURE_OPTIONS.md)
HEAT_RETURN = 'sinking'
# ('thermocline', with UPWELLING_SOURCE 'thermocline': where the surface water
# sinks over a deep thermocline, in proportion to how much sinks and how
# warm the water below the mixed layer is there (1 - the upwelling's
# contrast / THERMOCLINE_CONTRAST): the warm pools in the west of the oceans,
# where the warm water the winds push west collects, not the cold east)
# ('west': into the western boundary currents of the gyres (within
# GYRE_BOUNDARY_WIDTH spacings of a western coast, in proportion to how close),
# which carry it poleward (with GYRES on): on Earth the heat the ocean takes
# in where cold water upwells leaves it in the western boundary currents and
# at high latitudes (the Gulf Stream, the Kuroshio), not under the highs. An
# ocean with no gyres (no coasts) falls back to 'sinking')
# With RETURN_BY_TRANSPORT, each western boundary's share is also in
# proportion to the water its gyre carries there (psi, Sverdrup's
# streamfunction), counting only the anticyclonic (subtropical) gyres, which
# carry the warm water poleward: their currents take the heat, not the short
# stretches of sea between the coasts round a polar continent or the subpolar
# gyres (without it, half the heat went into the seas round Antarctica)
RETURN_BY_TRANSPORT = False
RETURN_SMOOTHING = 6       # (passes of smoothing between neighbouring corners: spreads the heat over a few pixels)
# With RETURN_EQUATORWARD_OF_WESTERLIES (and RETURN_BY_TRANSPORT), only the
# gyres equatorward of each hemisphere's westerlies (the latitude where the
# zonal-mean eastward stress of the wind is greatest) take the heat: the
# subtropical gyres, not the thin anticyclonic strip under the polar
# easterlies along a polar coast (on Earth, Antarctica's), which took ~0.4 PW
RETURN_EQUATORWARD_OF_WESTERLIES = False

# ---- the wind-driven gyres (GYRES: on with the ocean transport, or not) ----
# The oceans' basin-wide circulation, driven by the curl of the wind's
# stress: the subtropical gyres (under the highs: equatorward in the east of
# each basin, carrying cold water from higher latitudes, and poleward in a
# narrow, warm current along each western coast) and the subpolar gyres.
# Sverdrup's balance, beta V = curl(tau) / RHO_WATER (V the northward
# transport, m^2/s), gives the streamfunction psi (m^3/s; V = d(psi)/dx) of
# the interior of each basin by integrating westward from its eastern coast
# (where psi = 0), along each band of latitude (bands one pixel spacing
# wide, at the pixels' corners); the water it moves north or south returns
# in a western boundary current, where psi falls back to 0 at the western
# coast over GYRE_BOUNDARY_WIDTH pixel spacings (Stommel's (1948) solution,
# psi_Sverdrup (1 - exp(-distance from the western coast / width)); a
# pixel or two wide, against Earth's ~100 km). An ocean round the planet
# (a band with no coast, or a stretch of ocean longer than
# GYRE_LONGEST_STRETCH of its band, as the Southern Ocean between the tips
# of the continents) has no gyre: its flow is not Sverdrup's (on Earth the
# Antarctic Circumpolar Current); nor do latitudes beyond GYRE_LATITUDE,
# where beta, and so the balance, vanishes. psi is
# smoothed between neighbouring bands by GYRE_SMOOTHING passes. The water
# crossing each boundary between its two corners is the difference of psi
# there, so the flow is exactly non-divergent and only moves heat. The
# gyres carry the mixed layer's heat with GYRE_HEAT_FRACTION of their
# transport (the rest of the wind-driven flow is deeper than the mixed
# layer). Only the planet's rotation, its coasts and its own winds: the same
# on any planet. (The bands and coasts are worked out once.)
# (A Stommel equation solved for psi, r del^2 psi + beta d(psi)/dx =
# curl(tau)/rho, was tried first: at this resolution the friction, a pixel
# or two wide, overwhelmed the Sverdrup balance in the open ocean.)
GYRES = False
GYRE_BOUNDARY_WIDTH = 1.5
GYRE_HEAT_FRACTION = 0.3
GYRE_SMOOTHING = 2
GYRE_LONGEST_STRETCH = 0.75
GYRE_LATITUDE = 75.0
RHO_WATER = 1025.0
# ---- where upwelling water comes from ----
# 'contrast': UPWELLING_CONTRAST K colder than the surface (above); 'deep':
# from below the mixed layer, between the surface's temperature and the deep
# water's, a fraction UPWELLING_MIX of the way to the deep water's (the deep
# water is the coldest surface water, the coldest DEEP_WATER_AREA of the sea,
# where it sinks: near freezing on Earth, warmer on a planet with no ice)
UPWELLING_SOURCE = 'contrast'
UPWELLING_MIX = 0.4
DEEP_WATER_AREA = 0.1
# 'thermocline': the water entrained from below the mixed layer is colder the
# shallower the thermocline (the top of the cold water below the warm upper
# ocean) is there: THERMOCLINE_CONTRAST x exp(-(h - MIXED_LAYER_DEPTH) /
# THERMOCLINE_SCALE) K colder than the surface, h the thermocline's depth (at
# least the mixed layer's). h comes from the planet's own winds, as in a
# 'one-and-a-half layer' ocean (a warm upper layer over still, cold water,
# REDUCED_GRAVITY its buoyancy): in the gyres, Sverdrup's balance (see GYRES)
# gives h^2 = h_E^2 + 2 f psi / g' (psi the Sverdrup streamfunction, 0 at
# each eastern coast, where h = THERMOCLINE_EAST_DEPTH): shallow in the east
# of the subtropical oceans, deepening westward to several hundred metres,
# and rising to the surface in the subpolar gyres; near the equator (within
# about THERMOCLINE_EQUATOR_LATITUDE, where Sverdrup's balance fails), the
# trade winds' stress piles the warm water up in the west: h^2 = h_E^2 +
# 2 X / (rho g'), X the eastward stress integrated westward from the eastern
# coast (negative under easterlies). So upwelling brings up cold water in the
# east of the oceans (Peru, California, Namibia, the equatorial cold tongue)
# and warm water in the west (the warm pools), as on Earth. Oceans round the
# planet and the poles keep h_E. h follows its target slowly, over
# THERMOCLINE_DAYS (the real thermocline adjusts over months to years, as
# waves cross the ocean), and is worked out again every THERMOCLINE_EVERY_HOURS
# (needs the gyres' geometry; the gyres themselves need not be on). The
# upwelled water's temperature is the sea's below the mixed layer, not the
# local surface's: the mean surface temperature of the open sea at its
# latitude (the same all round), less the contrast (and never warmer than
# the local surface): so the sea cools until it reaches it, and no further
# (a sea cooled by upwelling isn't cooled ever more). Oceans round the
# planet and the polar seas (no gyre) have a thermocline
# THERMOCLINE_OPEN_DEPTH deep (their upwelling water, e.g. round Antarctica,
# barely colder than the surface)
THERMOCLINE_CONTRAST = 15.0
THERMOCLINE_SCALE = 100.0
THERMOCLINE_EAST_DEPTH = 80.0
REDUCED_GRAVITY = 0.02
THERMOCLINE_EQUATOR_LATITUDE = 8.0
THERMOCLINE_DAYS = 90.0
THERMOCLINE_EVERY_HOURS = 6.0
THERMOCLINE_OPEN_DEPTH = 300.0


def deep_water_temperature(atmosphere, temp, sea):
    '''the temperature of the deep water (K): the mean of the coldest
    DEEP_WATER_AREA of the sea's surface (open or frozen; the water under
    ice is at freezing)'''
    fields = atmosphere.pixel_fields
    water = np.maximum(temp, FREEZING)
    sea_area = (1 - fields.land_fraction)*atmosphere.pixel_area
    order = np.argsort(water)
    cumulative = np.cumsum(sea_area[order])
    coldest = order[cumulative <= DEEP_WATER_AREA*cumulative[-1] + sea_area[order][0]]
    return np.sum(water[coldest]*sea_area[coldest])/np.sum(sea_area[coldest])


def gyre_operators(atmosphere):
    '''the gyres' geometry, worked out once for the coasts (see GYRES): the
    corners in bands of latitude, each band's ocean stretches between
    coasts, and the smoothing'''
    cached = getattr(atmosphere, 'gyre_operators', None)
    land = atmosphere.pixel_fields.land_fraction > 0.5
    if cached is not None and np.array_equal(cached['land'], land):
        return cached
    tk = atmosphere.ops.trisk
    n_vertices = len(tk.vertex_area)
    radius = constants.PLANETARY_RADIUS
    corners = tk.vertices
    lat = np.arcsin(np.clip(corners[:, 2], -1, 1))
    lon = np.arctan2(corners[:, 1], corners[:, 0])
    # corners touching land are coast (psi = 0)
    touching = abs(tk.cell_to_vertex).astype(bool).astype(float) @ land.astype(float)
    sea = touching == 0
    spacing = np.sqrt(np.mean(atmosphere.pixel_area))
    n_bands = max(4, int(round(np.pi*radius/spacing)))
    band = np.clip(((lat + np.pi/2)/np.pi*n_bands).astype(int), 0, n_bands - 1)
    # in each band, the corners from east to west (longitude falling), and for
    # each sea corner the distance westward to it from the next coast to its
    # east (dx, m, along the band) and from its own western coast
    order, upstream, length, west_distance = [], [], [], np.zeros(n_vertices)
    weight = np.zeros(n_vertices)              # (each sea corner's share of the eastward distance to the corner before it)
    previous = np.full(n_vertices, -1)         # (the corner east of each sea corner in its stretch, -1 at the eastern coast)
    open_ocean = np.zeros(n_vertices, dtype=bool)   # (corners in an ocean round the planet: no gyre)
    for b in range(n_bands):
        members = np.flatnonzero(band == b)
        if len(members) == 0 or np.all(sea[members]):
            continue                            # (no coast in the band: no gyre)
        members = members[np.argsort(-lon[members])]
        # start just west of a coast corner, and go round the band westward once
        start = np.flatnonzero(~sea[members])[0]
        members = np.roll(members, -start)
        circle = radius*np.cos(lat[members].mean())
        gap = np.mod(lon[members] - np.roll(lon[members], -1), 2*np.pi)*circle     # (to the next corner west)
        # (each stretch of ocean between coasts: too long, it goes round the planet)
        stretch_start, stretch_length = None, 0.0
        for k in range(1, len(members) + 1):
            v = members[k % len(members)]
            if k < len(members) and sea[v]:
                if stretch_start is None:
                    stretch_start, stretch_length = k, 0.0
                stretch_length += gap[k - 1]
                previous[v] = members[k - 1] if sea[members[k - 1]] else -1
                weight[v] = gap[k - 1]
                continue
            if stretch_start is not None:
                stretch_length += gap[k - 1]
                if stretch_length > GYRE_LONGEST_STRETCH*2*np.pi*circle:
                    open_ocean[members[stretch_start:k]] = True
                stretch_start = None
        # distance from each sea corner to its western coast
        distance = 0.0
        for k in range(len(members) - 1, 0, -1):
            v = members[k]
            if not sea[v]:
                distance = 0.0
                continue
            distance += gap[k]
            west_distance[v] = distance
        order.append(members)
    # smoothing between neighbouring corners (the mean of the corners sharing a boundary), on the sea's corners only
    rows = np.concatenate([tk.v_minus, tk.v_plus]); columns = np.concatenate([tk.v_plus, tk.v_minus])
    keep = sea[rows] & sea[columns]
    neighbours = sparse.csr_matrix((np.ones(keep.sum()), (rows[keep], columns[keep])), shape=(n_vertices, n_vertices))
    count = np.asarray(neighbours.sum(axis=1)).ravel()
    smooth = sparse.diags(1/np.maximum(count + 1, 1)) @ (neighbours + sparse.identity(n_vertices))
    beta = 2*constants.ANGULAR_SPEED*np.cos(lat)/radius
    gyre = sea & ~open_ocean & (np.abs(np.degrees(lat)) < GYRE_LATITUDE)
    cached = {'land': land, 'sea': sea, 'gyre': gyre, 'order': order, 'previous': previous, 'weight': weight,
              'taper': 1 - np.exp(-west_distance/(GYRE_BOUNDARY_WIDTH*spacing)),
              'beta': beta, 'smooth': smooth.tocsr(), 'n_vertices': n_vertices}
    atmosphere.gyre_operators = cached
    return cached


def gyre_streamfunction(atmosphere, stress, taper=True):
    '''psi (m^3/s) at every corner (0 at the coasts), from the wind's stress
    at each boundary (a 3D vector, N/m^2: see update)'''
    gyre = gyre_operators(atmosphere)
    tk = atmosphere.ops.trisk
    curl = tk.curl @ np.einsum('ij,ij->i', stress, tk.normal/np.linalg.norm(tk.normal, axis=1, keepdims=True))
    # d(psi)/dx = V = curl / (rho beta): psi at each corner is the sum, from the eastern coast westward, of -V dx
    # (psi rising westward where V is southward... : psi(x) = -integral from x to the coast east of V dx)
    v_flow = curl/(RHO_WATER*np.maximum(gyre['beta'], 1e-13))
    psi = integrate_westward(gyre, v_flow)
    if taper:
        psi *= gyre['taper']
    for _ in range(GYRE_SMOOTHING):
        psi = np.where(gyre['sea'], gyre['smooth'] @ psi, 0.0)
    return psi


def integrate_westward(gyre, rate):
    '''-(the integral of rate dx from each gyre corner eastward to its
    eastern coast), along its band (0 at the coast and outside the gyres)'''
    total = np.zeros(gyre['n_vertices'])
    for members in gyre['order']:
        for v in members:
            if not gyre['gyre'][v]:
                continue
            before = gyre['previous'][v]
            before = before if before >= 0 and gyre['gyre'][before] else -1
            east = total[before] if before >= 0 else 0.0
            east_rate = rate[before] if before >= 0 else rate[v]
            total[v] = east - 0.5*(rate[v] + east_rate)*gyre['weight'][v]
    return total


def zonal_sea_temperature(atmosphere, temp, sea):
    '''the mean surface temperature of the open sea at each pixel's latitude
    (in bands about two pixel spacings wide; K)'''
    lat = 90 - np.degrees(atmosphere.pixel_colatitude)
    n_bands = max(4, int(round(np.pi*constants.PLANETARY_RADIUS/np.sqrt(np.mean(atmosphere.pixel_area))/2)))
    band = np.clip(((lat + 90)/180*n_bands).astype(int), 0, n_bands - 1)
    weight = sea*atmosphere.pixel_area
    total = np.bincount(band, weight*temp, n_bands); amount = np.bincount(band, weight, n_bands)
    mean = np.where(amount > 0, total/np.maximum(amount, 1e-9), np.nan)
    # (bands with no sea: the nearest band's)
    have = np.flatnonzero(amount > 0)
    mean = np.interp(np.arange(n_bands), have, mean[have])
    return mean[band]


def thermocline_target(atmosphere, stress):
    '''the thermocline's depth (m) at each pixel that the winds' stress (a 3D
    vector at each boundary, N/m^2) would hold it at (see
    UPWELLING_SOURCE 'thermocline')'''
    gyre = gyre_operators(atmosphere)
    tk = atmosphere.ops.trisk
    # Sverdrup's streamfunction (not tapered at the western coasts: the
    # thermocline stays deep in the western boundary currents)
    psi = gyre_streamfunction(atmosphere, stress, taper=False)
    corners = tk.vertices/np.linalg.norm(tk.vertices, axis=1, keepdims=True)
    lat = np.arcsin(np.clip(corners[:, 2], -1, 1))
    f = 2*constants.ANGULAR_SPEED*np.sin(lat)
    # the eastward stress at each corner (the mean of its boundaries')
    east = np.stack([-np.sin(np.arctan2(corners[:, 1], corners[:, 0])), np.cos(np.arctan2(corners[:, 1], corners[:, 0])),
                     np.zeros(len(corners))], axis=1)
    total, count = np.zeros((len(corners), 3)), np.zeros(len(corners))
    for ends in (tk.v_minus, tk.v_plus):
        np.add.at(total, ends, stress)
        np.add.at(count, ends, 1)
    eastward = np.einsum('ij,ij->i', total/np.maximum(count, 1)[:, None], east)
    pushed = integrate_westward(gyre, eastward)
    for _ in range(GYRE_SMOOTHING):
        pushed = np.where(gyre['sea'], gyre['smooth'] @ pushed, 0.0)
    equatorial = np.exp(-(np.degrees(lat)/THERMOCLINE_EQUATOR_LATITUDE)**2)
    squared = THERMOCLINE_EAST_DEPTH**2 + (1 - equatorial)*2*f*psi/REDUCED_GRAVITY \
        + equatorial*2*pushed/(RHO_WATER*REDUCED_GRAVITY)
    depth = np.where(gyre['gyre'] | ~gyre['sea'], np.sqrt(np.maximum(squared, 0.0)), THERMOCLINE_OPEN_DEPTH)
    # at each pixel, the mean of its corners
    corners_of = abs(tk.cell_to_vertex).astype(bool).astype(float)
    return np.asarray(corners_of.T @ depth).ravel()/np.maximum(np.asarray(corners_of.sum(axis=0)).ravel(), 1)


def western_boundary(atmosphere, sea, stress=None):
    '''each pixel's share of the gyres' western boundary currents (m^2 of
    sea, weighted by how close to the western coast, and with
    RETURN_BY_TRANSPORT by the gyre's transport there: see HEAT_RETURN 'west')'''
    cached = getattr(atmosphere, 'western_boundary', None)
    if cached is not None and cached[0] is atmosphere.pixel_fields.land_fraction:
        weight = cached[1]
    else:
        gyre = gyre_operators(atmosphere)
        tk = atmosphere.ops.trisk
        closeness = np.where(gyre['gyre'], 1 - gyre['taper'], 0.0)
        corners_of = abs(tk.cell_to_vertex).astype(bool).astype(float)
        weight = np.asarray(corners_of.T @ closeness).ravel()/np.maximum(np.asarray(corners_of.sum(axis=0)).ravel(), 1)
        atmosphere.western_boundary = (atmosphere.pixel_fields.land_fraction, weight)
    if RETURN_BY_TRANSPORT and stress is not None:
        tk = atmosphere.ops.trisk
        gyre = gyre_operators(atmosphere)
        # (anticyclonic gyres only, f psi > 0, where the thermocline is deepened: the subtropical gyres carry the
        # warm water poleward; the subpolar gyres, e.g. round Antarctica, don't), spread over neighbouring corners
        # (RETURN_SMOOTHING)
        corners = tk.vertices/np.linalg.norm(tk.vertices, axis=1, keepdims=True)
        psi = gyre_streamfunction(atmosphere, stress, taper=False)
        transport = np.where(gyre['gyre'], np.maximum(np.sign(corners[:, 2])*psi, 0.0)*(1 - gyre['taper']), 0.0)
        for _ in range(RETURN_SMOOTHING):
            transport = np.where(gyre['sea'], gyre['smooth'] @ transport, 0.0)
        if RETURN_EQUATORWARD_OF_WESTERLIES:
            corner_latitude = np.degrees(np.arcsin(np.clip(corners[:, 2], -1, 1)))
            transport *= np.abs(corner_latitude) <= westerlies_latitude(atmosphere, stress, corner_latitude)
        corners_of = abs(tk.cell_to_vertex).astype(bool).astype(float)
        weight = np.asarray(corners_of.T @ transport).ravel()/np.maximum(np.asarray(corners_of.sum(axis=0)).ravel(), 1)
    return weight*sea*atmosphere.pixel_area


def westerlies_latitude(atmosphere, stress, corner_latitude):
    '''at each corner, the |latitude| (degrees) of its hemisphere's westerlies: where the zonal-mean eastward
    stress of the wind (stress: a 3D vector at each boundary, N/m^2) is greatest, between 20 and 70 degrees'''
    tk = atmosphere.ops.trisk
    midpoint = np.array(atmosphere.cartesian_coords_boundaries)
    midpoint /= np.linalg.norm(midpoint, axis=1, keepdims=True)
    eastward = np.einsum('ij,ij->i', stress, atmosphere.ops.boundary_east)
    latitude = np.degrees(np.arcsin(np.clip(midpoint[:, 2], -1, 1)))
    result = np.zeros(len(corner_latitude))
    for sign in (-1, 1):
        edges = np.arange(20.0, 72.5, 2.5)
        means = [np.mean(eastward[(sign*latitude >= a) & (sign*latitude < a + 2.5)]) if np.any((sign*latitude >= a) &
                 (sign*latitude < a + 2.5)) else -np.inf for a in edges]
        result[np.sign(corner_latitude) == sign] = edges[int(np.argmax(means))] + 1.25
    result[corner_latitude == 0] = 90.0
    return result


def thermocline_depth(atmosphere, stress):
    '''the thermocline's depth (m) at each pixel, following its target slowly (see THERMOCLINE_DAYS)'''
    state = getattr(atmosphere, 'thermocline', None)
    every = max(1, int(round(THERMOCLINE_EVERY_HOURS*3600/atmosphere.dt)))
    if state is None or state['depth'].shape != atmosphere.pixel_fields.ground_temp.shape:
        target = thermocline_target(atmosphere, stress)
        state = {'depth': target, 'target': target, 'steps': 0}
        atmosphere.thermocline = state
    elif state['steps'] % every == 0:
        state['target'] = thermocline_target(atmosphere, stress)
    state['steps'] += 1
    state['depth'] += (state['target'] - state['depth'])*min(1.0, atmosphere.dt/(THERMOCLINE_DAYS*86400))
    return state['depth']


def gyre_heat(atmosphere, stress, temp):
    '''the heat (W) the gyres carry into each pixel's mixed layer (see GYRES)'''
    tk = atmosphere.ops.trisk
    psi = gyre_streamfunction(atmosphere, stress)
    atmosphere.gyre_psi = psi
    # (water crossing each boundary, from its first pixel to its second, m^3/s)
    flow = psi[tk.v_minus] - psi[tk.v_plus]
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
    water = np.maximum(temp, FREEZING)
    upwind = np.where(flow > 0, water[first], water[second])
    # (in flux form: what leaves one pixel enters the other; the flow is
    # non-divergent, so a sea of one temperature is unchanged)
    carried = GYRE_HEAT_FRACTION*RHO_WATER*WATER_HEAT_CAPACITY*flow*upwind
    heat = np.zeros(len(temp))
    np.add.at(heat, second, carried)
    np.add.at(heat, first, -carried)
    return heat


def ekman_coriolis(sine_latitude):
    """Limit the magnitude near the equator for either rotation direction.

    Apply the latitude cutoff before multiplying by signed angular speed.
    Assign points exactly on the equator to the northern side as before.
    """
    cutoff = np.sin(np.radians(EKMAN_LATITUDE))
    bounded = np.where(sine_latitude >= 0, np.maximum(sine_latitude, cutoff),
                       np.minimum(sine_latitude, -cutoff))
    return 2 * constants.ANGULAR_SPEED * bounded


def update(atmosphere):
    '''carry the mixed layer's heat (see above) for one timestep: changes the sea part of each pixel's ground_temp'''
    fields = atmosphere.pixel_fields
    fields.ocean_heat_flux.fill(0.)
    if not OCEAN_TRANSPORT:
        return
    sea = (1 - fields.land_fraction)*(1 - np.where(fields.land_fraction < 1,
                                                    fields.sea_ice/np.maximum(1 - fields.land_fraction, 1e-9), 0.0))
    # (open sea only: under ice the water is cut off from the wind, and its surface is the ice's)
    if not np.any(sea > 0):
        return
    tk = atmosphere.ops.trisk
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
    temp = fields.ground_temp
    area = atmosphere.pixel_area
    # (the open sea both sides share, as the width of water the heat crosses by)
    shared = np.minimum(sea[first], sea[second])
    width = tk.l*shared
    heat_flux = np.zeros(len(temp))         # W into each pixel's sea

    # diffusion: rho c H K (T2 - T1) / d across each boundary, W per metre of it
    capacity = constants.SEA_HEAT_CAPACITY      # (J m^-2 K^-1: rho c H)
    across = capacity*OCEAN_DIFFUSIVITY*(temp[second] - temp[first])/tk.d*width
    np.add.at(heat_flux, first, across)
    np.add.at(heat_flux, second, -across)

    # Ekman transport, from the wind's stress at each boundary (the lowest layer's wind)
    winds = atmosphere.boundary_fields
    ops = atmosphere.ops
    wind = winds.wind_u[:, 0, None]*ops.boundary_east + winds.wind_v[:, 0, None]*ops.boundary_south
    speed = np.sqrt(np.sum(wind**2, axis=1) + constants.SURFACE_MIN_WIND_SPEED**2)
    midpoint = np.array(atmosphere.cartesian_coords_boundaries)
    midpoint /= np.linalg.norm(midpoint, axis=1, keepdims=True)
    pressure = 0.5*(np.exp(fields.surface_pressure[first]) + np.exp(fields.surface_pressure[second]))
    air_temp = 0.5*(fields.air_temp[first, 0] + fields.air_temp[second, 0])
    density = pressure/(constants.SPEC_GAS_CONST*air_temp)
    stress = density[:, None]*constants.DRAG_COEFFICIENT_SEA*speed[:, None]*wind     # (N/m^2, as a 3D vector)
    f = ekman_coriolis(midpoint[:, 2])
    transport = np.cross(stress, midpoint)/f[:, None]            # (kg m^-1 s^-1)
    # across each boundary, from the first pixel to the second (kg/s), through the open sea both share
    flow = np.einsum('ij,ij->i', transport, tk.normal)*width
    # (the heat it carries: the water's temperature where it comes from)
    upwind = np.where(flow > 0, temp[first], temp[second])
    carried = WATER_HEAT_CAPACITY*flow*upwind
    np.add.at(heat_flux, first, -carried)
    np.add.at(heat_flux, second, carried)
    # the water each pixel loses (kg/s): replaced from below, at the upwelling water's temperature
    out = np.zeros(len(temp))
    np.add.at(out, first, flow)
    np.add.at(out, second, -flow)
    rising = np.maximum(out, 0.0)
    sinking = np.maximum(-out, 0.0)
    if UPWELLING_SOURCE == 'deep':
        below = temp - UPWELLING_MIX*(temp - deep_water_temperature(atmosphere, temp, sea))
    elif UPWELLING_SOURCE == 'thermocline':
        depth = np.maximum(thermocline_depth(atmosphere, stress), MIXED_LAYER_DEPTH)
        contrast = THERMOCLINE_CONTRAST*np.exp(-(depth - MIXED_LAYER_DEPTH)/THERMOCLINE_SCALE)
        below = np.minimum(temp, np.maximum(zonal_sea_temperature(atmosphere, temp, sea) - contrast, FREEZING))
    else:
        below = np.maximum(temp - UPWELLING_CONTRAST, FREEZING)
    heat_flux += WATER_HEAT_CAPACITY*(rising*below - sinking*temp)

    # the gyres (see GYRES)
    if GYRES:
        heat_flux += gyre_heat(atmosphere, stress, temp)

    # (per square metre of the pixel; the ocean as a whole neither gains nor loses heat)
    per_area = heat_flux/area
    sea_area = sea*area
    western = western_boundary(atmosphere, sea, stress) if HEAT_RETURN == 'west' else None
    if western is not None and np.sum(western) > 0:
        per_area -= np.sum(per_area*area)*western/np.sum(western)/area
    elif HEAT_RETURN == 'thermocline' and UPWELLING_SOURCE == 'thermocline' and \
            np.sum(sinking*(1 - contrast/THERMOCLINE_CONTRAST)) > 0:
        warm_sinking = sinking*(1 - contrast/THERMOCLINE_CONTRAST)
        per_area -= np.sum(per_area*area)*warm_sinking/np.sum(warm_sinking)/area
    elif HEAT_RETURN in ('sinking', 'thermocline', 'west') and np.sum(sinking) > 0:
        per_area -= np.sum(per_area*area)*sinking/np.sum(sinking)/area
    elif sea_area.sum() > 0:
        per_area -= sea*np.sum(per_area*area)/sea_area.sum()
    fields.ocean_heat_flux[:] = np.where(sea > 0, per_area/np.maximum(sea, 1e-9), 0.0)
    fields.ground_temp += atmosphere.dt*per_area/fields.ground_heat_capacity
