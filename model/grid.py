'''The structure of the simulated atmosphere: the grid of Pixels and the
Boundaries between them, the vertical layers, and where each variable is
stored. build_atmosphere() constructs it all.

The physics that changes these variables each timestep is in
thermodynamics.py, dynamics.py, advection.py and convection.py, called in
order by simulation.run().'''
import math

import numpy as np
from numpy._typing import NDArray
from scipy.interpolate import RBFInterpolator
from scipy.spatial import SphericalVoronoi, cKDTree, geometric_slerp

from claude_constants import (DT, GROUND_HEAT_CAPACITY, OPTICAL_DEPTH_LINEAR_FRACTION)
import claude_constants as constants
from common_functions import cartesian_to_polar, polar_to_cartesian
from dynamics import update_density, update_geopotential
from fibonacci_spiral import fibonacci
from gradient_operators import build_operators


# how the layers are spaced (see level_interfaces): "even" in sigma, "stretched",
# or a list of the sigma of the interfaces between the layers (set from the
# [grid] settings: see run_settings.apply_grid)
LEVEL_SPACING = 'even'
# the stretched spacing (see level_interfaces): (scale heights, surface share, exponent)
STRETCH = (3.0, 0.2, 2.5)


def level_interfaces(n_levels, spacing='even'):
    '''the sigma of the n_levels + 1 interfaces between layers, from 1 (the
    ground) to 0 (the top):
        "even": evenly spaced in sigma (equal masses of air). In height,
            this is already finer near the ground than aloft (with 20
            layers: the lowest ~400 m thick, the highest ~5 km).
        "stretched": finer near the ground and towards the top, as in
            Isca's "uneven sigma" (Vallis et al. 2018): with zeta evenly
            spaced from 0 to 1, z = s zeta + (1 - s) zeta^e and sigma =
            exp(-H z) (STRETCH: H, s, e), the top interface at 0.
        a list of numbers: the sigma of the interfaces between the layers,
            from the ground up (n_levels - 1 of them, each between 0 and 1,
            decreasing); a list for another number of layers (e.g. the
            spin-up's) is not used: that grid is evenly spaced.'''
    if isinstance(spacing, str) and spacing == 'stretched':
        scale_heights, surface_share, exponent = STRETCH
        zeta = np.arange(n_levels + 1)/n_levels
        z = surface_share*zeta + (1 - surface_share)*zeta**exponent
        interfaces = np.exp(-scale_heights*z)
        interfaces[-1] = 0.0
        return interfaces
    if not isinstance(spacing, str):
        inner = np.asarray(spacing, dtype=float)
        if len(inner) == n_levels - 1:
            return np.concatenate([[1.0], inner, [0.0]])
    return np.linspace(1, 0, n_levels + 1)


def check_spacing(spacing):
    '''raise a ValueError explaining why a level spacing can't be used'''
    if isinstance(spacing, str):
        if spacing not in ('even', 'stretched'):
            raise ValueError('grid.level_spacing must be "even", "stretched" or a list of sigma values')
        return
    inner = np.asarray(spacing, dtype=float)
    if inner.ndim != 1 or len(inner) < 1 or np.any(inner <= 0) or np.any(inner >= 1) or np.any(np.diff(inner) >= 0):
        raise ValueError('grid.level_spacing, as a list, must be the sigma of the interfaces between the layers, '
                         'from the ground up: each between 0 and 1, decreasing')


def vertical_grid(n_levels, spacing=None):
    '''the Lorenz grid: n_levels layers between n_levels + 1 interfaces,
    from sigma 1 (the ground) to 0 (the top), spaced as LEVEL_SPACING (or
    spacing: see level_interfaces). Temperature and winds are held at the
    middle of each layer ('levels'), and sigma_dot on the interfaces. See
    Satoh (2014), section 22.2.

    alpha sets where in each layer its geopotential (and so its midpoint)
    lies, following Simmons and Burridge (1981): this choice makes the
    hydrostatic equation consistent with conservation of energy.'''

    interfaces = level_interfaces(n_levels, LEVEL_SPACING if spacing is None else spacing)
    thickness = interfaces[:-1] - interfaces[1:]

    alpha = np.empty(n_levels)
    log_ratio = np.log(interfaces[:-2] / interfaces[1:-1])
    alpha[:-1] = 1 - interfaces[1:-1] / thickness[:-1] * log_ratio
    alpha[-1] = math.log(2)          # top layer, which extends to sigma = 0

    levels = interfaces[:-1] * np.exp(-alpha)
    return interfaces, levels, thickness, alpha


class Fields:
    '''the values of variables at every pixel (or every boundary), stored
    together so the physics can be calculated for all of them at once: one
    row per pixel (or boundary) and, for variables that vary with height,
    one column per layer (or per interface).

    Each Pixel / Boundary still has its own attributes (e.g. pixel.air_temp,
    boundary.wind_u), which read and write its row of these arrays.'''
    pass


def _linked(name, doc):
    '''an attribute of a Pixel or Boundary that is stored in its row of the
    shared Fields arrays (see Fields)'''
    def get(self):
        return getattr(self._fields, name)[self._index]

    def set(self, value):
        getattr(self._fields, name)[self._index] = value
    return property(get, set, doc=doc)


def _new_fields(specification, n_layers, count=1):
    '''Fields with count rows, from {name: (shape, initial value)} where shape
    is 'layers', 'interfaces' or 'scalar' (one value per pixel/boundary)'''
    fields = Fields()
    for name, (shape, initial) in specification.items():
        columns = {'layers': (n_layers,), 'interfaces': (n_layers + 1,), 'scalar': ()}[shape]
        setattr(fields, name, np.full((count,) + columns, initial, dtype=float))
    return fields


# variables held at each boundary: (shape, initial value)
BOUNDARY_FIELDS = {
    'wind_u': ('layers', 0.0),          # east-west velocity at boundary centre (ms^-1)
    'wind_v': ('layers', 0.0),          # north-south velocity (southward positive) (ms^-1)
}

# variables held at each pixel: (shape, initial value)
PIXEL_FIELDS = {
    'air_temp': ('layers', 273.0),               # average temperature of air in each layer (K)
    'ground_temp': ('scalar', 270.0),            # average temperature of the ground (K)
    'deep_ground_temp': ('scalar', 0.0),         # the land's deeper ground, with two layers (K; 0: as the surface)
    'surface_pressure': ('scalar', math.log(101300)),   # NB stored as log of pressure (Pa)
    'geopotential': ('layers', 0.0),             # geopotential in each layer (m^2 s^-2)
    'sigma_dot': ('interfaces', 0.0),            # vertical velocity in sigma coordinates (s^-1)
    'wind_w': ('layers', 0.0),                   # upward velocity, from the zonal-mean overturning (ms^-1)
    'horiz_div': ('layers', 0.0),                # horizontal wind divergence D (s^-1)
    'mass_div': ('layers', 0.0),                 # horizontal mass divergence, div(ps v)/ps (s^-1)
    'v_grad_logps': ('layers', 0.0),             # v.grad(ln ps), for omega/p (s^-1)
    'dlogps_dt': ('scalar', 0.0),                # d(ln ps)/dt (s^-1)
    'flux': ('layers', 0.0),                     # rate of change of the advected property (e.g. K/s)
    'dynamics_heating': ('layers', 0.0),         # compression and frictional heating, from the winds (K/s)
    'tracer': ('layers', 0.0),                   # value of abstract tracer
    'solar_heating': ('scalar', 0.0),            # sunlight arriving at the top of the air, before reflection (W m^-2)
    'sunlight_in_air': ('scalar', 0.0),          # the part of it absorbed by the air's water vapour (W m^-2)
    'outgoing_longwave': ('scalar', 0.0),        # longwave (heat) radiation leaving the top of the atmosphere (W m^-2)
    'surface_longwave': ('scalar', 0.0),         # net longwave radiation the ground loses (up - down, W m^-2)
    'greenhouse_water': ('scalar', 0.0),         # the column's water, averaged over time, for the greenhouse effect (kg m^-2)
    'greenhouse_days': ('scalar', 0.0),          # ...over how many days so far
    'surface_wind_speed': ('scalar', 0.0),       # wind speed in the lowest layer (ms^-1)
    'sensible_heat_flux': ('scalar', 0.0),       # heat flux from the ground into the air (W m^-2)
    'density': ('scalar', 101300/constants.GRAVITY),          # mass of the air column per unit area (kg m^-2)
    'ground_heat_capacity': ('scalar', GROUND_HEAT_CAPACITY),   # heat capacity of the ground (J m^-2 K^-1)
    'albedo': ('scalar', 0.3),                   # how reflective the ground is (0-1)
    'surface_height': ('scalar', 0.0),           # height of the ground above sea level (m)
    'land_fraction': ('scalar', 1.0),            # fraction of the pixel that is land, not sea (0-1)
    'sea_ice': ('scalar', 0.0),                  # fraction of the pixel that is sea covered by ice (0-1)
    'ice_thickness': ('scalar', 0.0),            # the sea ice's mean thickness over the pixel's sea (m; see land_sea_processes)
    # water (see moisture.py; all zero in a dry run)
    'humidity': ('layers', 0.0),                 # water vapour: specific humidity (kg per kg of air)
    'soil_water': ('scalar', 0.0),               # water held by the pixel's land (kg per m^2 of land, i.e. mm)
    'evaporation': ('scalar', 0.0),              # from the surface, in the last timestep (kg m^-2 s^-1; negative: dew)
    'latent_heat_flux': ('scalar', 0.0),         # heat taken from the surface by evaporation (W m^-2)
    'precipitation': ('scalar', 0.0),            # rain (and snow), in the last timestep (kg m^-2 s^-1, i.e. mm/s)
    'convective_precipitation': ('scalar', 0.0),  # the part of it from moist convection (kg m^-2 s^-1)
    'convection_top': ('scalar', 1.0),           # the top of deep moist convection (sigma; 1: none)
    'precipitation_total': ('scalar', 0.0),      # all the rain since the run began (kg m^-2, i.e. mm)
    'runoff_total': ('scalar', 0.0),             # all the water run off the land since the run began (kg per m^2 of land)
    'cloud_fraction': ('layers', 0.0),           # fraction of each layer that is cloud (0-1)
    'cloud_cover': ('scalar', 0.0),              # fraction of the sky covered by cloud, seen from the ground (0-1)
    'air_temp_2m': ('scalar', 0.0),              # the air 2 m above the ground (K; diagnosed: thermodynamics.air_temp_2m)
    'boundary_layer_height': ('scalar', 0.0),    # the top of the boundary layer above the ground (m; see boundary_layer.py)
    'thermal_excess': ('scalar', 0.0),           # how much warmer rising air from the heated surface is than the lowest layer (K)
    'moisture_excess': ('scalar', 0.0),          # ...and moister (kg/kg)
    'ocean_heat_flux': ('scalar', 0.0),          # heat the ocean brings to each pixel's open sea (W per m^2 of it; see ocean.py)
    'overturning_heat_flux': ('scalar', 0.0),    # heat the overturning brings to each pixel's sea (W per m^2 of the pixel; see overturning.py)
    # snow on land (see snow.py; all zero with it off)
    'snow': ('scalar', 0.0),                     # snow on the pixel's land (kg of water per m^2 of land, i.e. mm)
    'month_temp': ('scalar', 0.0),               # 30-day running mean of the 2 m air (K; 0: not yet begun)
    'warmest_month': ('scalar', 0.0),            # ...its yearly peak, the warmest month, for the tree line (K)
}

# the temperature the air starts at (K), everywhere
INITIAL_TEMP = 273.0
# the temperature the surface of the sea starts at (K): above freezing, so
# that the sea starts open and freezes only where the climate makes it
INITIAL_SEA_TEMP = 285.0


class Boundary:

    wind_u = _linked('wind_u', 'east-west velocity at boundary centre (ms^-1)')
    wind_v = _linked('wind_v', 'north-south velocity at boundary centre, southward positive (ms^-1)')

    def __init__(self, lat: float, lon: float, length: float, levels: int):
        # length of this boundary (metres)
        self.length = length
        # latitude of the boundary centre (radians)
        self.latitude = lat
        # longitude of the boundary centre (radians)
        self.longitude = lon
        self.f = 2 * constants.ANGULAR_SPEED * math.cos(self.latitude)

        self.x, self.y, self.z = polar_to_cartesian(
            [self.latitude, self.longitude])
        self._coords = [self.x, self.y, self.z]
        self.coords = np.reshape(self._coords, (-1, 3))

        # winds etc. are stored in Fields (until the boundary is added to an
        # atmosphere, in a set of Fields of its own)
        self._fields = _new_fields(BOUNDARY_FIELDS, levels)
        self._index = 0

        # list of pixels that share this boundary
        self.bordering_pixels: set[Pixel] = set()
        # does Boundary go over the pole from a pixel?
        self.is_polar = False
        # store relative position relative to bordering pixels
        self.relative_pos = [[-1.0, 0.0, 0.0], [-2.0, 0.0, 0.0]]

        # identify Boundary for debugging
        self.name = 0

    def add_pixel(self, pixel):
        # associate pixel with boundary
        # s.t. every boundary has two associated pixels (either side)
        self.bordering_pixels.add(pixel)


class Pixel:

    # each pixel's variables, stored in its row of the atmosphere's Fields
    air_temp = _linked('air_temp', 'average temperature of air in each layer above pixel (K)')
    ground_temp = _linked('ground_temp', 'average temperature of the ground in the pixel (K)')
    deep_ground_temp = _linked('deep_ground_temp', "the land's deeper ground, with two layers (K)")
    air_temp_2m = _linked('air_temp_2m', 'the air 2 m above the ground (K)')
    boundary_layer_height = _linked('boundary_layer_height', 'the top of the boundary layer above the ground (m)')
    thermal_excess = _linked('thermal_excess', 'how much warmer rising air from the heated surface is than the lowest layer (K)')
    moisture_excess = _linked('moisture_excess', '...and moister (kg/kg)')
    ocean_heat_flux = _linked('ocean_heat_flux', 'heat the ocean brings to the open sea (W m^-2)')
    overturning_heat_flux = _linked('overturning_heat_flux', 'heat the overturning brings to the sea (W m^-2 of the pixel)')
    surface_pressure = _linked('surface_pressure', 'average surface pressure, stored as log of pressure (Pa)')
    geopotential = _linked('geopotential', 'geopotential in each layer (m^2 s^-2)')
    sigma_dot = _linked('sigma_dot', 'vertical velocity in sigma coordinates, on the layer interfaces (s^-1)')
    wind_w = _linked('wind_w', 'upward velocity in each layer, from the zonal-mean overturning '
                               '(see dynamics.update_overturning) (ms^-1)')
    horiz_div = _linked('horiz_div', 'horizontal wind divergence D in each layer (s^-1)')
    mass_div = _linked('mass_div', 'horizontal mass divergence div(ps v)/ps in each layer (s^-1)')
    v_grad_logps = _linked('v_grad_logps', 'v.grad(ln ps) in each layer (s^-1)')
    dlogps_dt = _linked('dlogps_dt', 'd(ln ps)/dt (s^-1)')
    flux = _linked('flux', 'rate of change of the advected property due to advection (e.g. K/s)')
    dynamics_heating = _linked('dynamics_heating', 'compression and frictional heating from the winds (K/s)')
    tracer = _linked('tracer', 'value of abstract tracer in each layer')
    solar_heating = _linked('solar_heating', 'sunlight arriving at the top of the air, before reflection (W m^-2)')
    sunlight_in_air = _linked('sunlight_in_air', "the part of it absorbed by the air's water vapour (W m^-2)")
    outgoing_longwave = _linked('outgoing_longwave', 'longwave radiation leaving the top of the atmosphere (W m^-2)')
    surface_longwave = _linked('surface_longwave', 'net longwave radiation the ground loses (up - down, W m^-2)')
    greenhouse_water = _linked('greenhouse_water', "the column's water averaged over time, for the greenhouse effect (kg m^-2)")
    greenhouse_days = _linked('greenhouse_days', 'over how many days so far')
    surface_wind_speed = _linked('surface_wind_speed', 'wind speed in the lowest layer (ms^-1)')
    sensible_heat_flux = _linked('sensible_heat_flux', 'sensible heat flux from the ground into the air (W m^-2)')
    density = _linked('density', 'mass of the air column per unit area (kg m^-2)')
    ground_heat_capacity = _linked('ground_heat_capacity', 'heat capacity of the ground (J m^-2 K^-1)')
    albedo = _linked('albedo', 'how reflective the ground in this pixel is (0-1)')
    surface_height = _linked('surface_height', 'height of the ground above sea level (m)')
    land_fraction = _linked('land_fraction', 'fraction of the pixel that is land, not sea (0-1)')
    sea_ice = _linked('sea_ice', 'fraction of the pixel that is sea covered by ice (0-1)')
    ice_thickness = _linked('ice_thickness', "the sea ice's mean thickness over the pixel's sea (m)")
    humidity = _linked('humidity', 'water vapour in each layer: specific humidity (kg/kg)')
    soil_water = _linked('soil_water', "water held by the pixel's land (kg per m^2 of land)")
    evaporation = _linked('evaporation', 'evaporation from the surface in the last timestep (kg m^-2 s^-1)')
    latent_heat_flux = _linked('latent_heat_flux', 'heat taken from the surface by evaporation (W m^-2)')
    precipitation = _linked('precipitation', 'rain (and snow) in the last timestep (kg m^-2 s^-1)')
    convective_precipitation = _linked('convective_precipitation', 'the part of it from moist convection (kg m^-2 s^-1)')
    convection_top = _linked('convection_top', 'the top of deep moist convection (sigma; 1: none)')
    precipitation_total = _linked('precipitation_total', 'all the rain since the run began (kg m^-2)')
    runoff_total = _linked('runoff_total', 'all the water run off the land since the run began (kg per m^2 of land)')
    cloud_fraction = _linked('cloud_fraction', 'fraction of each layer that is cloud (0-1)')
    cloud_cover = _linked('cloud_cover', 'fraction of the sky covered by cloud (0-1)')
    snow = _linked('snow', "snow on the pixel's land (kg of water per m^2 of land)")
    month_temp = _linked('month_temp', '30-day running mean of the 2 m air (K)')
    warmest_month = _linked('warmest_month', 'the warmest month: the yearly peak of month_temp (K)')

    def __init__(self, lat: float, lon: float, init_temps: NDArray):
        # latitude of pixel centre (radians)
        self.latitude = lat
        # longitude of pixel centre (radians)
        self.longitude = lon
        # list of boundaries to this pixel
        self.boundaries: list[Boundary] = []
        # area of the pixel (square metres)
        self.area = 0.0

        self.x, self.y, self.z = polar_to_cartesian(
            [self.latitude, self.longitude])
        self._coords = [self.x, self.y, self.z]
        self.coords = np.reshape(self._coords, (-1, 3))

        # temperatures etc. are stored in Fields (until the pixel is added to
        # an atmosphere, in a set of Fields of its own)
        n_layers = len(init_temps)
        self._fields = _new_fields(PIXEL_FIELDS, n_layers)
        self._index = 0
        self.air_temp = init_temps

        # does the pixel contain a pole of the planet?
        self.is_polar = False

        # identify the pixel for debugging
        self.name = 0

    def __str__(self):
        return "Pixel " + str(self.name)

    def add_boundary(self, boundary_point):
        self.boundaries.append(boundary_point)


class Atmosphere:

    def __init__(self, n_levels: int = 20, level_spacing=None):

        # list of pixels (horizontal grid points) in the atmosphere
        self.pixels: list[Pixel] = []

        # list of locations of those pixels (latitude, longitude)
        self.pixel_locations = []
        self.latitudes = []
        self.longitudes = []
        self.cartesian_coords = []
        self.cartesian_coords_boundaries = []

        # introduce sigma coordinates
        # sigma = 1 is ground
        # sigma = 0 is top of atmosphere

        # the atmosphere is divided into n_levels layers (the Lorenz grid, see
        # vertical_grid): 'levels' are the layer midpoints, from the ground up,
        # and 'interfaces' the n_levels + 1 boundaries between layers
        self.n_levels = n_levels
        self.interfaces, self.levels, self.layer_thickness, self.alpha = vertical_grid(n_levels, level_spacing)
        self.log_ratio = np.log(self.interfaces[:-2] / self.interfaces[1:-1])

        # longwave optical depth on the interfaces of each pixel: set by
        # set_radiation(), once the pixels are known
        self.optical_depth = None

        # list of boundaries between pixels (contain velocity data) (ms^-1)
        self.boundaries: list[Boundary] = []
        # list of locations of those boundaries (latitude, longitude)
        self.boundary_locations = []
        self.boundary_latitudes = []
        self.boundary_longitudes = []

        # the variables at every pixel and every boundary (see Fields),
        # created by link_fields() once the grid is complete
        self.pixel_fields = None
        self.boundary_fields = None

        # lists of values at every pixel / boundary, one list per level, for
        # plotting and saving (filled by the fetch_ functions)
        # list of temperatures in pixels (K)
        self.ground_temperature = []
        # list of temperatures above pixels (K)
        self.air_temperature: list = [[] for x in range(self.n_levels)]

        # list of geopotential above pixels (m^2 s^-2)
        self.geopotential: list = [[] for x in range(self.n_levels)]

        # list of east-west winds (u) at boundary locations (ms^-1)
        self.wind_u: list = [[] for x in range(self.n_levels)]
        # list of north-south winds (v) at boundary locations (ms^-1)
        self.wind_v: list = [[] for x in range(self.n_levels)]
        # list of down-up winds (w) within pixels (ms^-1)
        self.wind_w: list = [[] for x in range(self.n_levels)]

        # thermal flux within pixels (Kelvin per second)
        self.flux: list = [[] for x in range(self.n_levels)]
        self.div: list = [[] for x in range(self.n_levels)]
        self.sigma_dot: list = [[] for x in range(self.n_levels + 1)]
        # concentration of abstract tracer within pixels
        self.tracer: list = [[] for x in range(self.n_levels)]

        # precomputed gradient / interpolation matrices (see gradient_operators.py)
        self.ops = None

        self.winds = [self.wind_u, self.wind_v, self.wind_w]

    def add_pixel(self, pixel, name):
        pixel.name = name
        self.pixels.append(pixel)
        self.pixel_locations.append((pixel.latitude, pixel.longitude))
        self.latitudes.append(pixel.latitude)
        self.longitudes.append(pixel.longitude)

    def add_boundary(self, boundary_point, name):
        self.boundaries.append(boundary_point)
        self.boundary_locations.append(
            (boundary_point.latitude, boundary_point.longitude))
        self.boundary_latitudes.append(boundary_point.latitude)
        self.boundary_longitudes.append(boundary_point.longitude)
        self.boundaries[-1].name = name

    def link_fields(self):
        '''once the grid is complete: gather every pixel's and boundary's
        variables into shared arrays (see Fields), and fixed properties of
        the grid that the physics needs, as arrays'''

        for owners, specification, attribute in ((self.pixels, PIXEL_FIELDS, 'pixel_fields'),
                                                  (self.boundaries, BOUNDARY_FIELDS, 'boundary_fields')):
            fields = _new_fields(specification, self.n_levels, len(owners))
            for i, owner in enumerate(owners):
                for name in specification:
                    getattr(fields, name)[i] = getattr(owner, name)
                owner._fields, owner._index = fields, i
            setattr(self, attribute, fields)

        self.pixel_colatitude = np.array([pixel.latitude for pixel in self.pixels])
        self.pixel_longitude = np.array([pixel.longitude for pixel in self.pixels])
        self.pixel_area = np.array([pixel.area for pixel in self.pixels])
        self.boundary_f = np.array([boundary.f for boundary in self.boundaries])
        self.boundary_colatitude = np.array([boundary.latitude for boundary in self.boundaries])

        # for each boundary: the pixel on each side, and the (east, south)
        # direction from the first pixel to the second (scaled by the
        # boundary's length; see relative_pos), so that wind . direction is
        # the flow out of the first pixel through the boundary (m^2 s^-1)
        self.boundary_pixels = np.array([[int(side[0]) for side in boundary.relative_pos]
                                         for boundary in self.boundaries])
        self.boundary_direction = np.array([boundary.relative_pos[0][1:]
                                            for boundary in self.boundaries])

    # the fetch_ functions collect values from every pixel / boundary into
    # lists (one per level), for plotting and saving

    def fetch_temps(self):
        self.ground_temperature = self.pixel_fields.ground_temp.tolist()
        self.air_temperature = self.pixel_fields.air_temp.T.tolist()

    def fetch_solar(self):
        self.solar_heating = self.pixel_fields.solar_heating.tolist()

    def fetch_geopotential(self):
        self.geopotential = self.pixel_fields.geopotential.T.tolist()

    def fetch_u(self):
        self.wind_u = self.boundary_fields.wind_u.T.tolist()

    def fetch_v(self):
        self.wind_v = self.boundary_fields.wind_v.T.tolist()

    def fetch_tracer(self):
        self.tracer = self.pixel_fields.tracer.T.tolist()

    def fetch_winds(self):
        self.wind_w = self.pixel_fields.wind_w.T.tolist()
        self.winds = [self.wind_u, self.wind_v, self.wind_w]

    def fetch_flux(self):
        self.flux = self.pixel_fields.flux.T.tolist()

    def fetch_div(self):
        self.div = self.pixel_fields.horiz_div.T.tolist()

    def fetch_sigma_dot(self):
        self.sigma_dot = self.pixel_fields.sigma_dot.T.tolist()

    def fetch_surface_pressure(self):
        self.surface_pressure = self.pixel_fields.surface_pressure.tolist()

    def fetch_surface_temp(self):
        self.ground_temperature = self.pixel_fields.ground_temp.tolist()

    def interpolator(self, values):
        '''smooth interpolator of pixel values anywhere on the sphere, for
        plotting maps (not used in the simulation itself)'''
        return RBFInterpolator(y=self.cartesian_coords, d=values, kernel='linear')


def add_extra_points(points_list, extra_points, closeness=0.7):
    '''add extra pixel locations, (longitude, colatitude), to the evenly
    spaced ones. Any original point closer to an extra point than closeness
    times that extra point's distance to its nearest fellow extra point is
    removed: otherwise two pixel centres can end up only a few tens of km
    apart, and the timestep would have to be tiny to keep the model stable.'''

    to_xyz = lambda pts: np.array([polar_to_cartesian([colat, lon]) for lon, colat in pts])
    extra_xyz = to_xyz(extra_points)
    if len(extra_points) > 1:
        extra_spacing = cKDTree(extra_xyz).query(extra_xyz, 2)[0][:, 1]
    else:
        extra_spacing = np.zeros(1)
    distance, nearest_extra = cKDTree(extra_xyz).query(to_xyz(points_list))
    keep = distance >= closeness * extra_spacing[nearest_extra]

    return [point for point, k in zip(points_list, keep) if k] + \
        [tuple(point) for point in extra_points]


# number of smoothing passes for grids with extra points (see smooth_points);
# grids made only from the Fibonacci spiral are not smoothed
SMOOTHING_PASSES = 20


def smooth_points(points_list, passes, neighbour_passes=40):
    '''move pixel centres towards the centres of their Voronoi cells ('Lloyd's
    algorithm'), so that each pixel centre ends up at the centre of mass of
    its own cell (a 'centroidal' grid). The centres of mass are weighted by
    the pixel density the grid is meant to have, so that refined regions stay
    refined: that density is worked out from the starting grid (from each
    cell's area, as density ~ 1/spacing^4, the rule for such grids), smoothed
    over neighbouring cells so that the change in pixel size becomes gradual
    rather than abrupt.

    Where extra points are added to the spiral, the pixels at the edge of the
    refined region are otherwise far from centroidal (their centres up to a
    whole cell width from their cells' centres of mass), and the change in
    pixel size is abrupt; both make the numerics there less accurate. E.g.
    with 500 extra points in a 20 degree cap: the largest jump in pixel size
    between neighbours falls from 5.2x to 1.8x, and the largest stencil
    self-weight of the RBF-FD gradient stencils from 11 to 3.3.

    The price: the gradual transition is made from the same points, so the
    region at full resolution is smaller than the cap the extra points were
    put in (e.g. ~13 rather than 20 degrees in radius, with the same pixel
    size at its centre). Ask for a cap ~5 degrees larger than needed.
    points_list is (longitude, colatitude) pairs; returns the same.'''
    xyz = np.array([polar_to_cartesian([colat, lon]) for lon, colat in points_list])

    # the density the grid should have, from the starting grid's cell areas,
    # smoothed (in log) over neighbouring cells
    voronoi = SphericalVoronoi(xyz, radius=1.0, threshold=1e-6)
    log_spacing = 0.5 * np.log(voronoi.calculate_areas())
    _, neighbours = cKDTree(xyz).query(xyz, 7)
    for _ in range(neighbour_passes):
        log_spacing = log_spacing[neighbours].mean(axis=1)
    target_tree, target_density = cKDTree(xyz), np.exp(-4 * log_spacing)

    for _ in range(passes):
        voronoi = SphericalVoronoi(xyz, radius=1.0, threshold=1e-6)
        voronoi.sort_vertices_of_regions()
        new = np.empty_like(xyz)
        for i, region in enumerate(voronoi.regions):
            # the cell as a fan of triangles from its centre; each triangle
            # weighted by its area and the target density there
            corners = voronoi.vertices[region]
            nxt = np.roll(corners, -1, axis=0)
            centres = (xyz[i] + corners + nxt) / 3
            areas = 0.5 * np.linalg.norm(np.cross(corners - xyz[i], nxt - xyz[i]), axis=1)
            weights = areas * target_density[target_tree.query(centres)[1]]
            centre = (weights[:, None] * centres).sum(axis=0)
            new[i] = centre / np.linalg.norm(centre)
        xyz = new

    colatitude = np.arccos(np.clip(xyz[:, 2], -1, 1))
    longitude = np.arctan2(xyz[:, 1], xyz[:, 0])
    return list(zip(longitude, colatitude))


def reference_surface_pressure(surface_height):
    '''the surface pressure (Pa) of ground at surface_height (m), in an
    atmosphere at rest at INITIAL_TEMP: the planet's sea-level pressure,
    falling with height by the hydrostatic equation'''
    return constants.SURFACE_PRESSURE*np.exp(-constants.GRAVITY*surface_height
                                             / (constants.SPEC_GAS_CONST*INITIAL_TEMP))


def set_terrain(atmosphere, surface_height, land_fraction):
    '''give the planet terrain: the height of the ground (m) and the
    fraction of land (the rest is sea) in each pixel (see terrain.py). The
    ground's heat capacity and albedo (land_sea_processes.surface_properties)
    and the surface friction (dynamics.damping_rates) are in proportion to
    the land fraction, between land and sea values. The sea starts at
    INITIAL_SEA_TEMP (so it doesn't all start frozen), the land at the
    ground's usual starting temperature. The air starts at rest, at
    INITIAL_TEMP, in hydrostatic balance: lower surface pressure over high
    ground'''
    import land_sea_processes
    fields = atmosphere.pixel_fields
    fields.surface_height[:] = surface_height
    fields.land_fraction[:] = land_fraction
    fields.deep_ground_temp[:] = 0.0          # (as the surface: see thermodynamics.update_temp)
    fields.ground_temp[:] = (fields.land_fraction*PIXEL_FIELDS['ground_temp'][1]
                             + (1 - fields.land_fraction)*INITIAL_SEA_TEMP)
    land_sea_processes.update_sea_ice(atmosphere)
    land_sea_processes.surface_properties(atmosphere)
    fields.surface_pressure[:] = np.log(reference_surface_pressure(fields.surface_height))
    set_radiation(atmosphere)
    update_geopotential(atmosphere)
    update_density(atmosphere)


def set_radiation(atmosphere):
    '''the planet's albedo (for every pixel: see moisture.surface_albedo)
    and the longwave optical depth
    on the interfaces of every pixel (shape: pixels x interfaces), from the
    planet's constants. The optical depth from the top of the atmosphere
    down to sigma is tau0 (fl sigma + (1 - fl) sigma^4), with tau0 varying
    from OPTICAL_DEPTH_EQUATOR to OPTICAL_DEPTH_POLE as sin^2(latitude)
    (Frierson, Held and Zurita-Gotor 2006), scaled for the surface pressure
    of each pixel (see claude_constants.GREENHOUSE_PRESSURE_EXPONENT): the
    planet's sea-level pressure, less over high ground (as in
    reference_surface_pressure, so it doesn't change as the weather moves
    the pressure about). The sigma^4 part puts most of
    the absorption low down, where water vapour would be; the small linear
    part fl (OPTICAL_DEPTH_LINEAR_FRACTION) gives the stratosphere enough to
    reach equilibrium in months rather than decades. (That is the 'fixed'
    greenhouse effect; the 'computed' one, from the gases in the air, is
    worked out each timestep: see constants.GREENHOUSE_SCHEME and
    thermodynamics.update_optical_depth.)'''
    import moisture
    import thermodynamics
    atmosphere.pixel_fields.albedo[:] = moisture.surface_albedo(atmosphere)
    # (for each pixel's surface pressure: see GREENHOUSE_PRESSURE_EXPONENT)
    pressure = reference_surface_pressure(atmosphere.pixel_fields.surface_height*constants.GREENHOUSE_LOCAL_PRESSURE)
    atmosphere.greenhouse_pressure_scale = (pressure/constants.GREENHOUSE_REFERENCE_PRESSURE) \
        ** constants.GREENHOUSE_PRESSURE_EXPONENT
    if constants.GREENHOUSE_SCHEME == 'computed':
        # (from the gases in the air, updated each timestep)
        thermodynamics.update_optical_depth(atmosphere)
        return
    sin2 = np.cos(atmosphere.pixel_colatitude)**2
    tau0 = constants.OPTICAL_DEPTH_EQUATOR + (constants.OPTICAL_DEPTH_POLE - constants.OPTICAL_DEPTH_EQUATOR)*sin2
    tau0 = tau0*atmosphere.greenhouse_pressure_scale
    fl = constants.OPTICAL_DEPTH_LINEAR_FRACTION
    sigma = atmosphere.interfaces[None, :]
    atmosphere.optical_depth = tau0[:, None] * (fl*sigma + (1 - fl)*sigma**4)
    # (the stratosphere's own: see constants.STRATOSPHERE_OPTICAL_DEPTH)
    if constants.STRATOSPHERE_OPTICAL_DEPTH > 0:
        atmosphere.optical_depth = atmosphere.optical_depth + atmosphere.greenhouse_pressure_scale[:, None] \
            * constants.STRATOSPHERE_OPTICAL_DEPTH*np.minimum(sigma, constants.STRATOSPHERE_SIGMA)/constants.STRATOSPHERE_SIGMA


def build_atmosphere(n_points: int, gradient_method: str = 'rbffd',
                     n_levels: int = 20, extra_points=None, dt=None, smoothing=None,
                     terrain=None, terrain_points=0, points=None, settings_folder=None,
                     level_spacing=None) -> Atmosphere:
    # gradient_method: how horizontal gradients are calculated, one of
    # 'rbffd' (default), 'global_cubic' or 'global_linear' (the original
    # scheme) - see gradient_operators.py
    # n_levels: number of vertical layers, spaced as level_spacing (by
    # default LEVEL_SPACING: see level_interfaces)
    # extra_points: optional list of additional pixel locations, as
    # (longitude, colatitude) in radians, added to the evenly spaced spiral
    # (e.g. to increase the resolution in one region)
    # smoothing: number of smoothing passes (see smooth_points). By default
    # SMOOTHING_PASSES if there are extra points, otherwise 0 (the spiral on
    # its own is already very nearly centroidal)
    # dt: the timestep in seconds. By default, DT (in claude_constants.py),
    # or a whole number of minutes short enough to be stable on this grid if
    # DT is too long (see below); stored as atmosphere.dt
    # terrain: the [terrain] settings (see terrain.py and settings.toml), for
    # a planet with terrain made from a height map; None for a flat one.
    # terrain_points: extra pixels placed where the terrain needs them (see
    # terrain.place_pixels), as well as the n_points evenly spaced ones.
    # settings_folder: where the terrain's pictures are looked for, if their
    # paths are not absolute
    # points: the pixel centres, (longitude, colatitude), exactly as given
    # (e.g. rebuilding a saved grid), instead of making them

    atmosphere = Atmosphere(n_levels, level_spacing)

    # atmosphere is initialised to be isothermal (at INITIAL_TEMP)

    # construct fibonacci sphere of points (longitude, colatitude)
    if points is not None:
        points_list, smoothing = [tuple(point) for point in np.asarray(points, dtype=float)], 0
    elif terrain is not None and terrain_points > 0 and terrain['seas'] != 'everywhere':
        import terrain as terrain_module
        points_list = [tuple(point) for point in terrain_module.place_pixels(
            terrain, n_points, int(terrain_points), settings_folder=settings_folder)]
        smoothing = 0
    else:
        points_list = fibonacci(n_points)
        if extra_points is not None:
            points_list = add_extra_points(points_list, extra_points)
        if smoothing is None:
            smoothing = SMOOTHING_PASSES if extra_points else 0
        if smoothing:
            points_list = smooth_points(points_list, smoothing)

    # add each point to the atmosphere object as a pixel
    for i, point in enumerate(points_list):
        atmosphere.add_pixel(Pixel(point[1], point[0], np.ones(atmosphere.n_levels)*INITIAL_TEMP), i)

    # create voronoi pattern around pixel points to calculate boundaries
    sv = SphericalVoronoi(
        [polar_to_cartesian(point) for point in atmosphere.pixel_locations],
        radius=1.0, threshold=1e-6
    )
    sv.sort_vertices_of_regions()
    pixel_areas = sv.calculate_areas() * constants.PLANETARY_RADIUS ** 2

    # loop through each pixel
    boundary_of_pixel_pair = {}
    for i, region in enumerate(sv.regions):

        atmosphere.pixels[i].area = pixel_areas[i]
        atmosphere.cartesian_coords.append([
            atmosphere.pixels[i].x,
            atmosphere.pixels[i].y,
            atmosphere.pixels[i].z
        ])

        # each edge of the pixel's Voronoi region, between two vertices, is a
        # boundary with one other pixel: the one whose region shares both
        n = len(region)  # number of boundaries to that region
        for j in range(n):

            vertex1 = region[j]
            vertex2 = region[(j+1) % n]

            matching = []
            for k in range(len(sv.regions)):
                if vertex1 in sv.regions[k]:
                    if vertex2 in sv.regions[k]:
                        matching.append(k)
            matching.remove(i)
            other = matching[0]

            # Each boundary is identified by the pair of pixels it separates
            # (comparing locations instead failed on the longitude seam at
            # +-pi, where the same boundary can be calculated as +pi from one
            # pixel and -pi from the other). If the boundary is new it is
            # created and added to the atmosphere; either way, the current
            # pixel is associated with it.
            pixel_pair = (min(i, other), max(i, other))
            if pixel_pair not in boundary_of_pixel_pair:

                # the boundary is located halfway between the two pixel centres
                boundary_lat, boundary_lon = cartesian_to_polar(
                    geometric_slerp(
                        polar_to_cartesian(points_list[i][::-1]),
                        polar_to_cartesian(points_list[other][::-1]),
                        0.5
                    )
                )[1:]

                # its length is the great-circle distance between the vertices
                boundary_length = math.acos(
                    np.dot(sv.vertices[vertex1], sv.vertices[vertex2])
                ) * constants.PLANETARY_RADIUS

                boundary = Boundary(lat=boundary_lat, lon=boundary_lon,
                                    length=boundary_length, levels=atmosphere.n_levels)
                atmosphere.add_boundary(boundary, len(atmosphere.boundaries))
                boundary_of_pixel_pair[pixel_pair] = boundary

            boundary_of_pixel_pair[pixel_pair].add_pixel(atmosphere.pixels[i])

    # for each boundary, add it to whichever pixels it borders
    for boundary in atmosphere.boundaries:

        x, y, z = polar_to_cartesian([boundary.latitude, boundary.longitude])
        atmosphere.cartesian_coords_boundaries.append([x, y, z])

        for pixel in boundary.bordering_pixels:
            pixel.add_boundary(boundary)

    # which pixels contain a pole (used by some diagnostic plots): the pixel
    # nearest each pole, and its boundaries on the far side of the pole
    for pole in ([0, 0, 1], [0, 0, -1]):
        pixel = atmosphere.pixels[int(np.argmax(np.array(atmosphere.cartesian_coords) @ pole))]
        pixel.is_polar = True
        for boundary in pixel.boundaries:
            if abs((boundary.longitude - pixel.longitude + math.pi) % (2*math.pi) - math.pi) > math.pi/2:
                boundary.is_polar = True

    # calculate the relative position vectors for advection
    for pixel in atmosphere.pixels:
        for boundary in pixel.boundaries:

            other_pixel = boundary.bordering_pixels.difference([pixel]).pop()

            # unit normal to the boundary, pointing from this pixel to the
            # other one: the direction between the pixel centres, projected
            # onto the tangent plane at the boundary centre. Working in 3D
            # avoids any wrap-around at longitude +-pi or over the poles.
            boundary_centre = boundary.coords[0]
            normal = other_pixel.coords[0] - pixel.coords[0]
            normal -= np.dot(normal, boundary_centre) * boundary_centre
            normal /= np.linalg.norm(normal)

            # express the normal in the local (east, colatitude) directions
            # used by wind_u and wind_v at the boundary centre
            east = np.array([-math.sin(boundary.longitude),
                             math.cos(boundary.longitude), 0.0])
            south = np.array([math.cos(boundary.latitude)*math.cos(boundary.longitude),
                              math.cos(boundary.latitude)*math.sin(boundary.longitude),
                              -math.sin(boundary.latitude)])
            lon_diff = np.dot(normal, east)
            lat_diff = np.dot(normal, south)

            # scale by boundary length, so that u.rp is the flux through it
            sep_mag = 1.0 / boundary.length

            if boundary.relative_pos[0][0] == -1:
                boundary.relative_pos[0][0] = pixel.name
                boundary.relative_pos[0][1] = lon_diff / sep_mag
                boundary.relative_pos[0][2] = lat_diff / sep_mag
            else:
                boundary.relative_pos[1][0] = pixel.name
                boundary.relative_pos[1][1] = lon_diff / sep_mag
                boundary.relative_pos[1][2] = lat_diff / sep_mag

    # the grid is now complete: gather every pixel's and boundary's variables
    # into shared arrays, so the physics can be calculated for all at once
    atmosphere.link_fields()
    # the planet's surface pressure, everywhere to begin with
    atmosphere.pixel_fields.surface_pressure[:] = math.log(constants.SURFACE_PRESSURE)
    set_radiation(atmosphere)
    update_geopotential(atmosphere)
    update_density(atmosphere)         # (the column mass depends on the planet's gravity)

    # the grid is now fixed, so precompute the gradient operators
    atmosphere.ops = build_operators(atmosphere, method=gradient_method)

    # the terrain, sampled from the height map (and land map) onto the pixels
    # (or, with seas "everywhere", an ocean planet: sea level everywhere)
    if terrain is not None and terrain['seas'] == 'everywhere':
        set_terrain(atmosphere, np.zeros(len(atmosphere.pixels)), np.zeros(len(atmosphere.pixels)))
        print('An ocean planet: sea everywhere')
    elif terrain is not None:
        import terrain as terrain_module
        height, land_fraction, notes = terrain_module.sample_terrain(
            terrain, list(zip(atmosphere.pixel_longitude, atmosphere.pixel_colatitude)), settings_folder)
        set_terrain(atmosphere, height, land_fraction)
        print('Terrain from ' + '; '.join(notes) + f': highest pixel {height.max():.0f} m, '
              f'land {np.sum(land_fraction*atmosphere.pixel_area)/np.sum(atmosphere.pixel_area):.0%} of the surface')

    # the longest stable timestep is set by the closest pair of pixel centres:
    # stress tests found the model stable up to ~2.2 seconds per km of this
    # distance (fast pressure waves must cross less than ~1 pixel per step)
    closest = min(math.acos(np.clip(np.dot(*[p.coords[0] for p in b.bordering_pixels]), -1, 1))
                  for b in atmosphere.boundaries) * constants.PLANETARY_RADIUS
    atmosphere.max_timestep = 2.0 * closest / 1000
    if dt is None:
        # A small planet or a closely spaced pair can require less than a minute.
        limit = atmosphere.max_timestep
        dt = min(DT, 60 * math.floor(limit / 60) if limit >= 60 else limit)
    if not math.isfinite(dt) or dt <= 0:
        raise ValueError('The timestep must be finite and positive')
    atmosphere.dt = float(dt)

    # how the grid was made, so that it can be made again (see saving.py)
    # (a grid of given points, or with pixels placed for the terrain, is
    # rebuilt from its saved pixel centres: 'explicit_points')
    atmosphere.recipe = {'n_points': n_points, 'n_levels': n_levels, 'gradient_method': gradient_method,
                         'level_interfaces': atmosphere.interfaces.copy(),
                         'smoothing': int(smoothing),
                         'extra_points': [] if extra_points is None else [tuple(map(float, p)) for p in extra_points],
                         'terrain_points': int(terrain_points) if terrain is not None else 0,
                         'explicit_points': points is not None or (terrain is not None and terrain_points > 0)}

    print('Atmosphere constructed, ' + str(len(atmosphere.pixels))+' points, '
          + str(len(atmosphere.boundaries)) + ' boundaries')
    print(f'Closest pixel centres are {closest/1000:.0f} km apart, so the timestep should be '
          f'below about {atmosphere.max_timestep:.0f} s: using {atmosphere.dt:.0f} s')
    if atmosphere.dt > atmosphere.max_timestep:
        print('WARNING: this timestep is probably too long to be stable on this grid')

    return atmosphere
