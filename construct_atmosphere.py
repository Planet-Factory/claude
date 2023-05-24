from claude_constants import *
from common_functions import *
from fibonacci_spiral import fibonacci
from scipy.spatial import SphericalVoronoi, geometric_slerp
from scipy.interpolate import RBFInterpolator
import numpy as np
import math


class Boundary:

    def __init__(self, lat: float, lon: float, length: float, levels: int):
        self.length = length                                    # length of this boundary (metres)
        self.latitude = lat                                     # latitude of the boundary centre (radians)
        self.longitude = lon                                    # longitude of the boundary centre (radians)
        self.f = 2 * ANGULAR_SPEED * math.cos(self.latitude)

        self.x, self.y, self.z = polar_to_cartesian([self.latitude, self.longitude])
        self.coords = [self.x, self.y, self.z]
        self.coords = np.reshape(self.coords, (-1, 3))

        self.lat_plus_coords = [polar_to_cartesian([self.latitude+0.01, self.longitude])]
        self.lat_plus_coords = np.reshape(self.lat_plus_coords, (-1, 3))

        self.lat_minus_coords = [polar_to_cartesian([self.latitude-0.01, self.longitude])]
        self.lat_minus_coords = np.reshape(self.lat_minus_coords, (-1, 3))

        self.lon_plus_coords = [polar_to_cartesian([self.latitude, self.longitude+0.01])]
        self.lon_plus_coords = np.reshape(self.lon_plus_coords, (-1, 3))

        self.lon_minus_coords = [polar_to_cartesian([self.latitude, self.longitude-0.01])]
        self.lon_minus_coords = np.reshape(self.lon_minus_coords, (-1, 3))

        self.wind_u = np.zeros(levels)                          # east-west velocity at boundary centre (metres per second)
        self.wind_v = np.zeros(levels)                          # north-south velocity at boundary centre (metres per second)

        self.bordering_pixels: set[Pixel] = set()               # list of pixels that share this boundary
        self.is_polar = False                                   # does Boundary go over the pole from a pixel?
        self.relative_pos = [[-1, 0, 0], [-2, 0, 0]]            # store relative position relative to bordering pixels

        self.name = 0                                           # identify Boundary for debugging

    def add_pixel(self, pixel):
        # associate pixel with boundary
        # s.t. every boundary has two associated pixels (either side)
        self.bordering_pixels.add(pixel)

    def dT_dlat(self, atmosphere):
        res = 0.01  # increment in latitude either side of the boundary centre used to calculate the gradient

        lat_shift_plus = self.latitude + res
        lat_shift_minus = self.latitude - res

        lon_plus = self.longitude
        lon_minus = self.longitude

        if lat_shift_plus > np.pi:
            lat_shift_plus = math.pi - (lat_shift_plus - math.pi)
            lon_plus = (lon_plus + math.pi) % 2*math.pi - math.pi

        if lat_shift_minus < 0:
            lat_shift_minus *= -1
            lon_minus = (lon_minus + 2*math.pi) % 2*math.pi - math.pi

        output = np.zeros(atmosphere.n_levels)

        for k in range(atmosphere.n_levels):
            output[k] = (
                atmosphere.temperature_interp[k](self.lat_plus_coords)[0]
                - atmosphere.temperature_interp[k](self.lat_minus_coords)[0]
                )/(2*res*PLANETARY_RADIUS)

        return output

    def dT_dlon(self, atmosphere):
        res = 0.01  # increment in longitude either side of the boundary centre used to calculate the gradient

        lon_shift_plus = self.longitude + res
        lon_shift_minus = self.longitude - res

        output = np.zeros(atmosphere.n_levels)

        for k in range(atmosphere.n_levels):
            output[k] = (
                atmosphere.temperature_interp[k](self.lon_plus_coords)[0]
                - atmosphere.temperature_interp[k](self.lon_minus_coords)[0]
                )/(2*res*PLANETARY_RADIUS*math.sin(self.latitude))

        return output

    def update_wind(self, atmosphere):
        self.wind_u += DT * (- self.f * self.wind_v - self.dT_dlon(atmosphere) - self.wind_u*1E-5)
        self.wind_v += DT * (+ self.f * self.wind_u - self.dT_dlat(atmosphere) - self.wind_v*1E-5)


class Pixel:

    def __init__(self, lat: float, lon: float, levels: int):
        self.latitude = lat                                                 # latitude of pixel centre (radians)
        self.longitude = lon                                                # longitude of pixel centre (radians)
        self.boundaries = []                                                # list of boundaries to this pixel
        self.area = 0.0                                                     # area of the pixel (square metres)

        self.x, self.y, self.z = polar_to_cartesian([self.latitude, self.longitude])

        self.ground_temp = 270 + 20 * math.sin(self.latitude)               # average temperature of pixel (Kelvin)
        self.air_temp = [270 + 10 * math.sin(self.latitude)] * levels       # average temperature of air above pixel
        self.wind_w = [0.0] * levels                                        # up-down velocity in pixel centre (metres per second)

        self.ground_heat_capacity = 1E5                                     # unit heat capacity of material (Joules per kilo per Kelvin)
        self.air_heat_capacity = 1E4                                        # unit heat capacity of material (Joules per kilo per Kelvin)
        self.albedo = 0.3                                                   # how reflective the ground in this pixel is (0-1)

        self.flux = np.zeros(levels)                                        # magnitude of thermal flux into pixel (Kelvin per second)
        self.tracer = np.zeros(levels)                                      # value of abstract tracer in pixel

        self.is_polar = False                                               # does the pixel contain a pole of the planet?

        self.name = 0                                                       # identify the pixel for debugging

    def __str__(self):
        return "Pixel " + str(self.name)

    def update_temp(self, sun_lon: float):
        self.ground_temp += DT * (
            LUMINOSITY * (1 - self.albedo) *               # energy in from sun
            max(0, math.sin(self.latitude)) *              # geometry of sphere
            max(0, math.sin(self.longitude - sun_lon))     # geometry of sphere
            + STEFAN_BOLTZMANN * 0.5 * (self.air_temp[0]**4)  # energy in from atmospheric blackbody radiation
            - STEFAN_BOLTZMANN * (self.ground_temp**4)     # energy out from blackbody radiation
            ) / self.ground_heat_capacity

        for k in range(len(self.air_temp)):
            self.air_temp[k] += DT * (
                STEFAN_BOLTZMANN * 0.75 * (self.ground_temp**4)
                - STEFAN_BOLTZMANN * (self.air_temp[k]**4)
                ) / self.air_heat_capacity

    def add_boundary(self, boundary_point):
        self.boundaries.append(boundary_point)

    def calculate_advection(self, attr_name):

        self.flux = np.zeros(len(self.air_temp))

        # get value of advected property (e.g. tracer, air_temp)
        # in this pixel
        own_property = getattr(self, attr_name)

        for boundary in self.boundaries:

            # get value of advected property in pixel on the other
            # side of this boundary
            neighbour_property = getattr(
                boundary.bordering_pixels.difference([self]).pop(),
                attr_name)

            if boundary.relative_pos[0][0] == self.name:
                rp = boundary.relative_pos[0][1:]
            else:
                rp = boundary.relative_pos[1][1:]

            for k in range(len(self.flux)):
                # dot product of velocity vector and normalised relative
                # position vector of the boundary
                # positive if out of pixel, negative if into pixel
                contribution = np.dot(
                    [boundary.wind_u[k], boundary.wind_v[k]], rp
                    )

                # to represent u and v being "flipped" when going over the pole
                if boundary.is_polar and self.is_polar:
                    contribution *= -1

                # add contribution of this boundary to total flux into
                # or out of pixel

                if contribution > 0:
                    self.flux[k] -= contribution*own_property[k]
                else:
                    self.flux[k] -= contribution*neighbour_property[k]

        # scale total influx or outflux by pixel area
        self.flux /= self.area


class Atmosphere:

    def __init__(self):

        self.pixels: list[Pixel] = []                               # list of pixels (horizontal grid points) in the atmosphere

        self.pixel_locations = []                                   # list of locations of those pixels (latitude, longitude)
        self.latitudes = []
        self.longitudes = []
        self.cartesian_coords = []

        self.pressure_levels = [1000, 950, 900, 800, 700, 500, 250, 100, 50, 10, 1]
        self.pressure_levels *= 100
        self.n_levels = len(self.pressure_levels)

        self.boundaries: list[Boundary] = []                        # list of boundaries between pixels (contain velocity data) (metres per second)
        self.boundary_locations = []                                # list of locations of those boundaries (latitude, longitude)
        self.boundary_latitudes = []
        self.boundary_longitudes = []

        self.ground_temperature = []                                # list of temperatures in pixels (K)
        self.air_temperature = [[] for x in range(self.n_levels)]   # list of temperatures above pixels (K)

        self.wind_u = [[] for x in range(self.n_levels)]            # list of east-west winds (u) at boundary locations (metres per second)
        self.wind_v = [[] for x in range(self.n_levels)]            # list of north-south winds (v) at boundary locations (metres per second)
        self.wind_w = [[] for x in range(self.n_levels)]            # list of down-up winds (w) within pixels (metres per second)

        self.flux = [[] for x in range(self.n_levels)]              # thermal flux within pixels (Kelvin per second)
        self.tracer = [[] for x in range(self.n_levels)]            # concentration of abstract tracer within pixels

        self.temperature_interp = [None] * self.n_levels
        self.tracer_interp = [None] * self.n_levels
        self.flux_interp = [None] * self.n_levels

        self.winds = [self.wind_u, self.wind_v, self.wind_w]

    def add_pixel(self, pixel, name):
        pixel.name = name
        self.pixels.append(pixel)
        self.pixel_locations.append((pixel.latitude, pixel.longitude))
        self.latitudes.append(pixel.latitude)
        self.longitudes.append(pixel.longitude)

    def add_boundary(self, boundary_point, name):
        self.boundaries.append(boundary_point)
        self.boundary_locations.append((boundary_point.latitude, boundary_point.longitude))
        self.boundary_latitudes.append(boundary_point.latitude)
        self.boundary_longitudes.append(boundary_point.longitude)
        self.boundaries[-1].name = name

    def fetch_temps(self):
        for k in range(self.n_levels):
            self.air_temperature[k] = [pixel.air_temp[k] for pixel in self.pixels]
            self.temperature_interp[k] = RBFInterpolator(
                y=self.cartesian_coords, d=self.air_temperature[k], kernel='linear')

    def fetch_tracer(self):
        for k in range(self.n_levels):
            self.tracer[k] = [pixel.tracer[k] for pixel in self.pixels]
            self.tracer_interp[k] = RBFInterpolator(
                y=self.cartesian_coords, d=self.tracer[k], kernel='linear')

    def fetch_winds(self):
        for k in range(self.n_levels):
            self.wind_u[k] = [boundary.wind_u[k] for boundary in self.boundaries]
            self.wind_v[k] = [boundary.wind_v[k] for boundary in self.boundaries]
            self.wind_w[k] = [pixel.wind_w[k] for pixel in self.pixels]

        self.winds = [self.wind_u, self.wind_v, self.wind_w]

    def fetch_flux(self):
        for k in range(self.n_levels):
            self.flux[k] = [pixel.flux[k] for pixel in self.pixels]
            self.flux_interp[k] = RBFInterpolator(
                y=self.cartesian_coords, d=self.flux[k], kernel='linear')

        for pixel in self.pixels:
            pixel.air_temp += pixel.flux*DT


def build_atmosphere(n_points: int) -> list:

    atmosphere = Atmosphere()

    # construct fibonacci sphere of points, record lats and lons for plotting
    points_list = fibonacci(n_points)
    longitudes = []
    latitudes = []
    for point in points_list:
        longitudes.append(point[1])
        latitudes.append(point[0])

    # add each fibonacci point to the atmosphere object
    i = 0
    for point in points_list:
        atmosphere.add_pixel(Pixel(point[1], point[0], atmosphere.n_levels), i)
        i += 1

    # create voronoi pattern around pixel points to calculate boundaries
    sv = SphericalVoronoi(
        [polar_to_cartesian(point) for point in atmosphere.pixel_locations],
        radius=1.0, threshold=1e-6
        )
    sv.sort_vertices_of_regions()
    pixel_areas = sv.calculate_areas() * PLANETARY_RADIUS ** 2

    # loop through each pixel
    ii = 0
    for i, region in enumerate(sv.regions):

        atmosphere.pixels[i].area = pixel_areas[i]
        atmosphere.cartesian_coords.append([
            atmosphere.pixels[i].x,
            atmosphere.pixels[i].y,
            atmosphere.pixels[i].z
            ])

        n = len(region)  # number of boundaries to that region
        for j in range(n):

            # for each Voronoi vertex,
            # connect to the next vertex to create a boundary,
            # calculate the centre of this boundary and its length
            boundary_lat, boundary_lon = cartesian_to_polar(
                geometric_slerp(sv.vertices[region][j], sv.vertices[region][(j + 1) % n], 0.5)
                )[1:]
            boundary_length = math.acos(
                np.dot(
                    sv.vertices[region][j], sv.vertices[region][(j + 1) % n]
                    )
                ) * PLANETARY_RADIUS

            # create boundary object
            boundary_point = Boundary(
                lat=boundary_lat, lon=boundary_lon, length=boundary_length,
                levels=atmosphere.n_levels
                )

            # Check if the boundary is already represented in the atmosphere
            # object - if the pixel IS new it is added to the atmosphere and a
            # pixel associated. If the pixel is NOT new, the current pixel is
            # associated with the boundary. Note the tiny variation in location
            # (<0.001 radians) permitted, when a == statement was used, points
            # were not recognised.

            new_boundary = True
            for existing_boundary in atmosphere.boundaries:
                lat_tolerance = abs(
                    existing_boundary.latitude - boundary_point.latitude
                    )
                if lat_tolerance < 0.001:
                    lon_tolerance = abs(
                        existing_boundary.longitude - boundary_point.longitude
                        )
                    if lon_tolerance < 0.001:
                        existing_boundary.add_pixel(atmosphere.pixels[i])
                        new_boundary = False
            if new_boundary:
                atmosphere.add_boundary(boundary_point, ii)
                atmosphere.boundaries[-1].add_pixel(atmosphere.pixels[i])
                ii += 1

    # for each boundary, add it to whichever pixels it borders
    for boundary in atmosphere.boundaries:
        for pixel in boundary.bordering_pixels:
            pixel.add_boundary(boundary)

    # now find out which pixels contain the poles
    for pixel in atmosphere.pixels:

        # firstly calculate distance from boundary centre
        # to pixel centre

        # if a boundary is anomalously far away, it is possible
        # that has been moved pi radians in longitude by being
        # on the other side of a pole

        avg_sep_sq = []

        for boundary in pixel.boundaries:

            dlat = boundary.latitude - pixel.latitude
            dlon = boundary.longitude - pixel.longitude

            # if boundary is almost on the other side of the planet
            # this means it's over the longitude boundary and so 
            # can be corrected to remove false positives

            if dlon > 1.5*math.pi:
                dlon -= 2*math.pi
            elif dlon < -1.5*math.pi:
                dlon += 2*math.pi

            avg_sep_sq.append(dlat**2 + dlon**2)

        # run through all boundaries at least oncee
        # if necessary make repeated runs to make
        # sure no polar boundaries are missed

        num_changes = 0
        first_time = True

        while num_changes > 0 or first_time:
            num_changes = 0
            first_time = False        
            for i in range(len(pixel.boundaries)):

                mean = np.mean(avg_sep_sq)
                boundary = pixel.boundaries[i]

                # if boundary is anomalously far away
                if avg_sep_sq[i] > mean:

                    # move boundary along by pi radians
                    boundary.longitude += math.pi
                    if boundary.longitude > math.pi:
                        boundary.longitude -= 2*math.pi

                    # see if new location is closer to pixel
                    new_test = (boundary.longitude - pixel.longitude)**2
                    + (boundary.latitude - pixel.latitude)**2
                    if new_test < avg_sep_sq[i]:

                        # this boundary goes over the pole, so
                        # this pixel contains the pole

                        # update list of distances
                        avg_sep_sq[i] = new_test

                        # update pixel and boundary information
                        pixel.polar = True
                        boundary.is_polar = True

                        # note that we have confirmed one boundary is polar
                        num_changes += 1

                    # reset boundary position
                    boundary.longitude -= math.pi
                    if boundary.longitude < -math.pi:
                        boundary.longitude += 2*math.pi

        for boundary in pixel.boundaries:

            lon_diff = boundary.longitude - pixel.longitude
            lat_diff = boundary.latitude - pixel.latitude

            # check if boundary goes over longitude (circular)
            # boundary and move boundary to effective location
            if lon_diff < - 1.75*math.pi:
                lon_diff += 2*math.pi
            elif lon_diff > 1.75*math.pi:
                lon_diff -= 2*math.pi

            # check if boundary goes over the pole and
            # move boundary to effective location
            if boundary.is_polar:
                lon_diff -= math.pi
                if boundary.latitude < 0.5*math.pi:
                    lat_diff += 2*boundary.latitude
                elif boundary.latitude > 0.5*math.pi:
                    lat_diff += 2*(math.pi - boundary.latitude)

            sep_mag = math.sqrt(lon_diff**2 + lat_diff**2)
            sep_mag /= boundary.length

            if boundary.relative_pos[0][0] == -1:
                boundary.relative_pos[0][0] = pixel.name
                boundary.relative_pos[0][1] = lon_diff / sep_mag
                boundary.relative_pos[0][2] = lat_diff / sep_mag
            else:
                boundary.relative_pos[1][0] = pixel.name
                boundary.relative_pos[1][1] = lon_diff / sep_mag
                boundary.relative_pos[1][2] = lat_diff / sep_mag

    print('Atmosphere constructed, ' + str(len(atmosphere.pixels))+' points, '
          + str(len(atmosphere.boundaries)) + ' boundaries')

    return atmosphere
