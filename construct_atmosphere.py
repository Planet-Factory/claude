from pixel import *
from claude_constants import *
from fibonacci_spiral import fibonacci
from scipy.spatial import SphericalVoronoi, geometric_slerp
import numpy as np
import math


class Boundary:

    def __init__(self, lat: float, lon: float, length: float):
        self.length = length                                    # length of this boundary (metres)
        self.latitude = lat                                     # latitude of the boundary centre (radians)
        self.longitude = lon + np.pi                            # longitude of the boundary centre (radians)
        self.f = 2 * ANGULAR_SPEED * math.cos(self.latitude)

        self.wind_u = 0.0                                       # east-west velocity at boundary centre (metres per second)
        self.wind_v = 0.0                                       # north-south velocity at boundary centre (metres per second)

        self.bordering_pixels = []                              # list of pixels that share this boundary

    def add_pixel(self, pixel):                                 # associate pixel with boundary
        self.bordering_pixels.append(pixel)                     # s.t. every boundary has two associated pixels (either side)

    def update_wind(self):
        pass


class Atmosphere:

    def __init__(self):
        self.pixels = []                        # list of pixels (horizontal grid points) in the atmosphere
        self.pixel_locations = []               # list of locations of those pixels (latitude, longitude)
        self.latitudes = []
        self.longitudes = []

        self.boundaries = []                    # list of boundaries between boundaries (contain velocity data) (metres per second)
        self.boundary_locations = []            # list of locations of those boundaries (latitude, longitude)

        self.temperature = []                   # list of temperatures in pixels (K)

        self.wind_u = []                        # list of east-west winds (u) at boundary locations (metres per second)
        self.wind_v = []                        # list of north-south winds (v) at boundary locations (metres per second)
        self.wind_w = []                        # list of down-up winds (w) in pixels (metres per second)

        self.winds = [self.wind_u, self.wind_v, self.wind_w]

    def add_pixel(self, pixel):
        self.pixels.append(pixel)
        self.pixel_locations.append((pixel.latitude, pixel.longitude))
        self.latitudes.append(pixel.latitude)
        self.longitudes.append(pixel.longitude)

    def add_boundary(self, boundary_point):
        self.boundaries.append(boundary_point)
        self.boundary_locations.append(
            (boundary_point.latitude, boundary_point.longitude)
            )

    def fetch_temps(self):
        self.temperature = [pixel.temp for pixel in self.pixels]

    def fetch_winds(self):
        self.wind_u = [boundary.wind_u for boundary in self.boundaries]
        self.wind_v = [boundary.wind_v for boundary in self.boundaries]
        self.wind_w = [pixel.wind_w for pixel in self.pixels]

        self.winds = [self.wind_u, self.wind_v, self.wind_w]

    def locations_cartesian(self):
        '''NB assumes unit sphere'''
        output = []
        for location in self.pixel_locations:
            x = math.sin(location[0]) * math.cos(location[1])
            y = math.sin(location[0]) * math.sin(location[1])
            z = math.cos(location[0])
            output.append((x, y, z))
        return output


def cartesian_to_polar(input_array: list):
    '''convert from 3D Cartesian coordinates to spherical polars'''
    x, y, z = input_array
    r = 1.0
    theta = np.arctan2(math.sqrt(x**2 + y**2), z)
    lambd = np.arctan2(y, x)

    return (r, theta, lambd)


def polar_to_cartesian(input_array: list):
    '''convert from spherical polar coordinates to 3D Cartesian'''
    if len(input_array) == 2:
        theta, lambd = input_array
    else:
        radius, theta, lambd = input_array

    x = math.sin(theta) * math.cos(lambd)
    y = math.sin(theta) * math.sin(lambd)
    z = math.cos(theta)

    return (x, y, z)


def build_atmosphere(n_points: int) -> list:
    atmosphere = Atmosphere()

    # construct fibonacci sphere of points, record lats and lons for plotting
    points_list = fibonacci(n_points)
    longitudes = []
    latitudes = []
    for point in points_list:
        longitudes.append(point[0])
        latitudes.append(point[1])

    # add each fibonacci point to the atmsophere object
    for point in points_list:
        atmosphere.add_pixel(Pixel(point[0], point[1]))

    # create voronoi pattern around pixel points to calculate boundaries
    sv = SphericalVoronoi(
        [polar_to_cartesian(point) for point in atmosphere.pixel_locations],
        radius=1.0, threshold=1e-6
        )
    sv.sort_vertices_of_regions()
    pixel_areas = sv.calculate_areas() * PLANETARY_RADIUS ** 2

    # a map from the coordinates to the actual object
    seen_boundaries = dict()

    # loop through each pixel
    for i, region in enumerate(sv.regions):

        atmosphere.pixels[i].area = pixel_areas[i]

        n = len(region)  # number of boundaries to that region
        for j in range(n):

            # for each Voronoi vertex,
            # connect to the next vertex to create a boundary,
            # calculate the centre of this boundary and its length

            # We choose an arbitrary but consistent order for the endpoints of
            # the boundary here to avoid numerical errors when computing the
            # same boundary from its other region.

            a = sv.vertices[region][j]
            b = sv.vertices[region][(j + 1) % n]

            # compare the two endpoints lexicographically, and swap them so
            # that the smaller one is a and the larger one is b
            idx = np.where((a > b) != (a < b))[0][0]
            a, b = min(a, b, key=lambda p: p[idx]), max(a, b, key=lambda p: p[idx])

            boundary_lat, boundary_lon = cartesian_to_polar(geometric_slerp(a, b, 0.5))[1:]
            boundary_length = math.acos(np.dot(a, b)) * PLANETARY_RADIUS

            # create boundary object
            boundary_point = Boundary(
                boundary_lat, boundary_lon, boundary_length
                )

            # add boundary to associated pixel object
            atmosphere.pixels[i].add_boundary(boundary_point)

            # check if the boundary is already represented in the atmosphere
            # object - if the pixel IS new it is added to the atmosphere and a
            # pixel associated, if the pixel is NOT new, the current pixel is
            # associated with the boundary
            try:
                # attempt to look up the point in seen_boundaries
                existing_boundary = seen_boundaries[(boundary_lat, boundary_lon)]
                existing_boundary.add_pixel(atmosphere.pixels[i])
            except KeyError:
                # it's not in seen_boundaries, hence it's a new point
                atmosphere.add_boundary(boundary_point)
                atmosphere.boundaries[-1].add_pixel(atmosphere.pixels[i])
                seen_boundaries[(boundary_lat, boundary_lon)] = atmosphere.boundaries[-1]

    print('Atmosphere constructed, ' + str(len(atmosphere.pixels))+' points, '
          + str(len(atmosphere.boundaries)) + ' boundaries')

    return atmosphere
