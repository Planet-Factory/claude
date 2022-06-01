from pixel import *
from claude_constants import *
from fibonacci_spiral import fibonacci
from scipy.spatial import SphericalVoronoi, geometric_slerp
import numpy as np
import math

class Boundary(Pixel):

    def __init__(self, lat: float, lon: float, length: float):
        self.length = length                                    # length of this boundary (metres)
        self.latitude = lat                                     # latitude of the boundary centre (radians)
        self.longitude = lon                                    # longitude of the boundary centre (radians)
        self.f = 2 * ANGULAR_SPEED * math.cos(self.latitude)

        self.wind_u = 0.0                                       # east-west velocity at boundary centre (metres per second)
        self.wind_v = 0.0                                       # north-south velocity at boundary centre (metres per second)
        self.est_temp = 0.0

        self.bordering_pixels: set[Pixel] = set()                              # list of pixels that share this boundary

    def add_pixel(self, pixel):                                 # associate pixel with boundary
        self.bordering_pixels.add(pixel)                     # s.t. every boundary has two associated pixels (either side)

    def find_nearest_points(self, atmosphere):
        self.nearest_points = []
        self.distance_to_nearest_points = []

        min_dist = 0
        all_distances = []

        for pixel in atmosphere.pixels:

            # delta_lon = (self.longitude - pixel.longitude) % 2*math.pi

            # dist = math.acos(
            #     math.sin(pixel.latitude - math.pi/2)
            #     * math.sin(self.latitude - math.pi/2)
            #     + math.cos(pixel.latitude - math.pi/2)
            #     * math.cos(self.latitude - math.pi/2)
            #     * math.cos(abs(delta_lon))
            #     ) * PLANETARY_RADIUS

            all_distances.append(great_circle(self, pixel))

        nearest_indices = np.asarray(
            np.where(all_distances <= np.sort(all_distances)[3])
            )[0]

        for i in nearest_indices:
            self.nearest_points.append(atmosphere.pixels[i])
            self.distance_to_nearest_points.append(all_distances[i])

        self.inverse_of_total_inverse_distance = [1 / x for x in self.distance_to_nearest_points]
        self.inverse_of_total_inverse_distance = np.sum(self.inverse_of_total_inverse_distance)
        self.inverse_of_total_inverse_distance = 1 / self.inverse_of_total_inverse_distance

        print('Location: (', round(self.latitude*180/math.pi - 90, 1), ',', round(self.longitude*180/math.pi, 1), ')')
        print('Distance to nearest pixels:')
        output = '('
        for dist in np.sort(self.distance_to_nearest_points):
            output += str(round(dist/1000, 1)) + ', '
        output = output[:-2]
        output += ') km'
        print(output)

    def estimate_temp(self):
        self.est_temp = 0
        for i, point in enumerate(self.nearest_points):
            self.est_temp += point.temp / self.distance_to_nearest_points[i]
        self.est_temp *= self.inverse_of_total_inverse_distance

    def dT_dlat(self):
        output = 0
        for i, point in enumerate(self.nearest_points):
            output += (point.temp - self.est_temp) / ((point.latitude - self.latitude) * self.distance_to_nearest_points[i])
        output *= self.inverse_of_total_inverse_distance
        return output

    def dT_dlon(self):
        output = 0
        for i, point in enumerate(self.nearest_points):
            output += (point.temp - self.est_temp) / ((point.longitude - self.longitude) * self.distance_to_nearest_points[i])
        output *= self.inverse_of_total_inverse_distance
        return output

    def update_wind(self):
        self.estimate_temp()
        self.wind_u += DT * (+ self.f * self.wind_v - self.dT_dlon())
        self.wind_v += DT * (- self.f * self.wind_u - self.dT_dlat())


class Atmosphere:

    def __init__(self):
        self.pixels: list[Pixel] = []                        # list of pixels (horizontal grid points) in the atmosphere
        self.pixel_locations = []               # list of locations of those pixels (latitude, longitude)
        self.latitudes = []
        self.longitudes = []

        self.boundaries: list[Boundary] = []                    # list of boundaries between boundaries (contain velocity data) (metres per second)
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

    # loop through each pixel
    for i, region in enumerate(sv.regions):

        atmosphere.pixels[i].area = pixel_areas[i]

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
                boundary_lat, boundary_lon, boundary_length
                )

            # add boundary to associated pixel object
            atmosphere.pixels[i].add_boundary(boundary_point)

            # check if the boundary is already represented in the atmosphere
            # object - if the pixel IS new it is added to the atmosphere and a
            # pixel associated, if the pixel is NOT new, the current pixel is
            # associated with the boundary note the tiny variation in location
            # (<0.001 radians) permitted, when a == statement was used, points
            # were not recognised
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
                atmosphere.add_boundary(boundary_point)
                atmosphere.boundaries[-1].add_pixel(atmosphere.pixels[i])

    for boundary in atmosphere.boundaries:
        boundary.find_nearest_points(atmosphere)

    print('Atmosphere constructed, ' + str(len(atmosphere.pixels))+' points, '
          + str(len(atmosphere.boundaries)) + ' boundaries')

    return atmosphere


from claude_constants import *
from math import sin, cos, atan2, sqrt, pi

from pixel import Pixel

### Calculate Distance using the Great Circle Method outlined here: https://en.wikipedia.org/wiki/Great-circle_distance
### Heavily Based on this code https://github.com/geopy/geopy/blob/ade9c1b68c83a1fc76d90bc0ff603f6b34dfbbbf/geopy/distance.py#L445
def great_circle(a: Pixel, b: Pixel, radius: float = PLANETARY_RADIUS):
    lat_a, lon_a = a.latitude, a.longitude
    lat_b, lon_b = b.latitude, b.longitude

    # Currently the Rest of the System exists in 0 <-> pi space, but this only works in -pi/2 <-> pi/2 space
    lat_a -= pi/2
    lat_b -= pi/2
    lon_a -= pi/2
    lon_b -= pi/2

    sin_lat_a, cos_lat_a = sin(lat_a), cos(lat_a)
    sin_lat_b, cos_lat_b = sin(lat_b), cos(lat_b)

    delta_lon = b.longitude - a.longitude
    cos_delta_lon, sin_delta_lon = cos(delta_lon), sin(delta_lon)

    d = atan2(sqrt((cos_lat_b * sin_delta_lon) ** 2 +
                    (cos_lat_a * sin_lat_b -
                    sin_lat_a * cos_lat_b * cos_delta_lon) ** 2),
                sin_lat_a * sin_lat_b + cos_lat_a * cos_lat_b * cos_delta_lon)

    return radius * d