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


def gyre_streamfunction(atmosphere, stress):
    '''psi (m^3/s) at every corner (0 at the coasts), from the wind's stress
    at each boundary (a 3D vector, N/m^2: see update)'''
    gyre = gyre_operators(atmosphere)
    tk = atmosphere.ops.trisk
    curl = tk.curl @ np.einsum('ij,ij->i', stress, tk.normal/np.linalg.norm(tk.normal, axis=1, keepdims=True))
    # d(psi)/dx = V = curl / (rho beta): psi at each corner is the sum, from the eastern coast westward, of -V dx
    # (psi rising westward where V is southward... : psi(x) = -integral from x to the coast east of V dx)
    v_flow = curl/(RHO_WATER*np.maximum(gyre['beta'], 1e-13))
    psi = np.zeros(gyre['n_vertices'])
    for members in gyre['order']:
        for v in members:
            if not gyre['gyre'][v]:
                continue
            before = gyre['previous'][v]
            before = before if before >= 0 and gyre['gyre'][before] else -1
            east = psi[before] if before >= 0 else 0.0
            east_flow = v_flow[before] if before >= 0 else v_flow[v]
            psi[v] = east - 0.5*(v_flow[v] + east_flow)*gyre['weight'][v]
    psi *= gyre['taper']
    for _ in range(GYRE_SMOOTHING):
        psi = np.where(gyre['sea'], gyre['smooth'] @ psi, 0.0)
    return psi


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


def update(atmosphere):
    '''carry the mixed layer's heat (see above) for one timestep: changes the sea part of each pixel's ground_temp'''
    if not OCEAN_TRANSPORT:
        return
    fields = atmosphere.pixel_fields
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
    f = 2*constants.ANGULAR_SPEED*midpoint[:, 2]
    least = 2*constants.ANGULAR_SPEED*np.sin(np.radians(EKMAN_LATITUDE))
    f = np.where(f >= 0, np.maximum(f, least), np.minimum(f, -least))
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
    else:
        below = np.maximum(temp - UPWELLING_CONTRAST, FREEZING)
    heat_flux += WATER_HEAT_CAPACITY*(rising*below - sinking*temp)

    # the gyres (see GYRES)
    if GYRES:
        heat_flux += gyre_heat(atmosphere, stress, temp)

    # (per square metre of the pixel; the ocean as a whole neither gains nor loses heat)
    per_area = heat_flux/area
    sea_area = sea*area
    if HEAT_RETURN == 'sinking' and np.sum(sinking) > 0:
        per_area -= np.sum(per_area*area)*sinking/np.sum(sinking)/area
    elif sea_area.sum() > 0:
        per_area -= sea*np.sum(per_area*area)/sea_area.sum()
    fields.ocean_heat_flux[:] = np.where(sea > 0, per_area/np.maximum(sea, 1e-9), 0.0)
    fields.ground_temp += atmosphere.dt*per_area/fields.ground_heat_capacity
