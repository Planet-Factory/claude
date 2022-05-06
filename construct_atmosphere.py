from pixel import *
from claude_constants import *
from fibonacci_spiral import fibonacci
from scipy.spatial import SphericalVoronoi, geometric_slerp
import numpy as np

class Boundary:

    def __init__(self, lat: float, lon: float, length: float):
        self.length = length                                    # length of this boundary (metres)
        self.latitude = lat                                     # latitude of the boundary centre (radians)
        self.longitude = lon                                    # longitude of the boundary centre (radians)

        self.wind_u = 0                                         # east-west velocity at boundary centre (metres per second)
        self.wind_v = 0                                         # north-south velocity at boundary centre (metres per second)

        self.bordering_pixels = []                              # list of pixels that share this boundary

    def add_pixel(self, pixel):                                 # associate pixel with boundary
        self.bordering_pixels.append(pixel)                     # s.t. every boundary has two associated pixels (either side)


class Atmosphere:

    def __init__(self):
        self.pixels = []                        # list of pixels (horizontal grid points) in the atmosphere
        self.pixel_locations = []               # list of locations of those pixels (latitude, longitude)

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

        self.winds = [wind_u, wind_v, wind_w]

    def locations_cartesian(self):
        '''NB assumes unit sphere'''
        output = []
        for location in self.pixel_locations:
            x = math.sin(location[0]) * math.cos(location[1])
            y = math.sin(location[0]) * math.sin(location[1])
            z = math.cos(location[0])
            output.append((x, y, z))
        return output


def cartesian_to_polar(input_array):
    '''convert from 3D Cartesian coordinates to spherical polars'''
    x, y, z = input_array
    r = 1.0
    theta = np.arctan2(math.sqrt(x**2 + y**2), z)
    lambd = np.arctan2(y, x)

    return (r, theta, lambd)


def polar_to_cartesian(input_array):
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

    points_list = fibonacci(n_points)
    longitudes = []
    latitudes = []
    for point in points_list:
        longitudes.append(point[0])
        latitudes.append(point[1])

    for point in points_list:
        atmosphere.add_pixel(Pixel(point[0], point[1]))

    sv = SphericalVoronoi(
        [polar_to_cartesian(point) for point in atmosphere.pixel_locations],
        radius=1.0, threshold=1e-6)
    sv.sort_vertices_of_regions()
    pixel_areas = sv.calculate_areas() * PLANETARY_RADIUS**2

    for i, region in enumerate(sv.regions):

        atmosphere.pixels[i].area = pixel_areas[i]

        n = len(region)  # number of boundaries to that region
        for j in range(n):

            boundary_lat, boundary_lon = cartesian_to_polar(
                geometric_slerp(sv.vertices[region][j], sv.vertices[region][(j + 1) % n], 0.5))[1:]
            boundary_length = math.acos(np.dot(sv.vertices[region][j], sv.vertices[region][(j + 1) % n])) * PLANETARY_RADIUS

            boundary_point = Boundary(boundary_lat, boundary_lon, boundary_length)

            atmosphere.pixels[i].add_boundary(boundary_point)

            new_boundary = True
            for existing_boundary in atmosphere.boundaries:
                if abs(existing_boundary.latitude - boundary_point.latitude) < 0.001:
                    if abs(existing_boundary.longitude - boundary_point.longitude) < 0.001:
                        existing_boundary.add_pixel(atmosphere.pixels[i])
                        new_boundary = False
            if new_boundary:
                atmosphere.add_boundary(boundary_point)
                atmosphere.boundaries[-1].add_pixel(atmosphere.pixels[i])    

    print('Atmosphere constructed, ' + str(len(atmosphere.pixels))+' points, '
          + str(len(atmosphere.boundaries)) + ' boundaries')

    return atmosphere
