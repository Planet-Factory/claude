from claude_constants import *
from common_functions import *
from fibonacci_spiral import fibonacci
from scipy.spatial import SphericalVoronoi, geometric_slerp
from scipy.interpolate import RBFInterpolator
import numpy as np
import math


class Boundary:

    def __init__(self, lat: float, lon: float, length: float):
        self.length = length                                    # length of this boundary (metres)
        self.latitude = lat                                     # latitude of the boundary centre (radians)
        self.longitude = lon + math.pi                          # longitude of the boundary centre (radians)
        self.f = 2 * ANGULAR_SPEED * math.cos(self.latitude)

        self.x, self.y, self.z = polar_to_cartesian([self.latitude, self.longitude])
        self.coords = [self.x,self.y,self.z]
        self.coords = np.reshape(self.coords, (-1, 3))

        self.lat_plus_coords = [polar_to_cartesian([self.latitude+0.01, self.longitude])]
        self.lat_plus_coords = np.reshape(self.lat_plus_coords, (-1, 3))

        self.lat_minus_coords = [polar_to_cartesian([self.latitude-0.01, self.longitude])]
        self.lat_minus_coords = np.reshape(self.lat_minus_coords, (-1, 3))

        self.lon_plus_coords = [polar_to_cartesian([self.latitude, self.longitude+0.01])]
        self.lon_plus_coords = np.reshape(self.lon_plus_coords, (-1, 3))

        self.lon_minus_coords = [polar_to_cartesian([self.latitude, self.longitude-0.01])]
        self.lon_minus_coords = np.reshape(self.lon_minus_coords, (-1, 3))

        self.wind_u = 0.0                                       # east-west velocity at boundary centre (metres per second)
        self.wind_v = 0.0                                       # north-south velocity at boundary centre (metres per second)
        self.est_temp = 0.0

        self.bordering_pixels: set[Pixel] = set()               # list of pixels that share this boundary
        self.name = 0

    def add_pixel(self, pixel):
        # associate pixel with boundary
        # s.t. every boundary has two associated pixels (either side)
        self.bordering_pixels.add(pixel)

    def find_nearest_points(self, atmosphere):
        self.nearest_points = []
        self.distance_to_nearest_points = []

        min_dist = 0
        all_distances = []

        for pixel in atmosphere.pixels:
            all_distances.append(great_circle(self, pixel))

        nearest_indices = np.asarray(
            np.where(all_distances <= np.sort(all_distances)[1])
            )[0]

        for i in nearest_indices:
            self.nearest_points.append(atmosphere.pixels[i])
            self.distance_to_nearest_points.append(all_distances[i])

    def estimate_temp(self, atmosphere):
        self.est_temp = atmosphere.temperature_interp(self.coords)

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

        output = (
            atmosphere.temperature_interp(self.lat_plus_coords)[0]
            - atmosphere.temperature_interp(self.lat_minus_coords)[0]
            )/(2*res*PLANETARY_RADIUS)

        return output

    def dT_dlon(self, atmosphere):
        res = 0.01  # increment in longitude either side of the boundary centre used to calculate the gradient

        lon_shift_plus = self.longitude + res
        lon_shift_minus = self.longitude - res

        output = (
            atmosphere.temperature_interp(self.lon_plus_coords)[0]
            - atmosphere.temperature_interp(self.lon_minus_coords)[0]
            )/(2*res*PLANETARY_RADIUS*math.sin(self.latitude))

        return output

    def update_wind(self, atmosphere):
        self.estimate_temp(atmosphere)
        self.wind_u += DT * (- self.f * self.wind_v - self.dT_dlon(atmosphere) - self.wind_u*1E-5)
        self.wind_v += DT * (+ self.f * self.wind_u - self.dT_dlat(atmosphere) - self.wind_v*1E-5)


class Pixel:

    def __init__(self, lon: float, lat: float):
        self.latitude = lat                                                 # latitude of pixel centre (radians)
        self.longitude = lon                                                # longitude of pixel centre (radians)
        self.boundaries = []                                                # list of boundaries to this pixel
        self.area = 0                                                       # area of the pixel (square metres)

        self.x, self.y, self.z = polar_to_cartesian([self.latitude, self.longitude])

        self.ground_temp = 270 + 20 * math.sin(self.latitude)               # average temperature of pixel (Kelvin)
        self.air_temp = 270 + 10 * math.sin(self.latitude)                  # average temperature of air above pixel
        self.wind_w = 0                                                     # up-down velocity in pixel centre (metres per second)

        self.ground_heat_capacity = 1E5                                            # unit heat capacity of material (Joules per kilo per Kelvin)
        self.air_heat_capacity = 1E4                                            # unit heat capacity of material (Joules per kilo per Kelvin)
        self.albedo = 0.3

        self.name = 0
        self.flux = 0

    def __str__(self):
        return "Pixel " + str(self.name)

    def update_temp(self, sun_lon: float):
        self.ground_temp += DT * (
            LUMINOSITY * (1 - self.albedo) *                                                # energy in from sun
            max(0, math.sin(self.latitude)) * max(0, math.sin(self.longitude - sun_lon))    # geometry of sphere
            + STEFAN_BOLTZMANN * 0.5 * (self.air_temp**4)                                   # energy in from atmospheric blackbody radiation
            - STEFAN_BOLTZMANN * (self.ground_temp**4)                                      # energy out from blackbody radiation
            ) / self.ground_heat_capacity

        self.air_temp += DT * (
            STEFAN_BOLTZMANN * 0.75 * (self.ground_temp**4)
            - STEFAN_BOLTZMANN * (self.air_temp**4)
            ) / self.air_heat_capacity

    def add_boundary(self, boundary_point):
        self.boundaries.append(boundary_point)                              # add boundary point to list of boundaries of this pixel

    def calculate_advection(self):

        self.flux = 0

        for boundary in self.boundaries:

            lon_diff = (self.longitude - boundary.longitude)  # % 2*math.pi
            lat_diff = self.latitude - boundary.latitude

            theta = math.atan(lon_diff/lat_diff)  # angle between boundary point and pixel centre

            neighbour = boundary.bordering_pixels.difference([self]).pop()
            neighbour_temp = neighbour.air_temp

            self.flux += (

                # u contribution
                abs(math.sin(theta))*(

                    # if boundary is to west
                    ((lon_diff + abs(lon_diff))/2)*(((boundary.wind_u + abs(boundary.wind_u))/2)*neighbour_temp + ((boundary.wind_u - abs(boundary.wind_u))/2)*self.air_temp)

                    # if boundary is to east
                    - ((lon_diff - abs(lon_diff))/2)*(((boundary.wind_u + abs(boundary.wind_u))/2)*self.air_temp + ((boundary.wind_u - abs(boundary.wind_u))/2)*neighbour_temp)

                    )

                # v contribution
                + abs(math.cos(theta))*(

                    # if boundary is to south
                    ((lat_diff + abs(lat_diff))/2)*(((boundary.wind_v + abs(boundary.wind_v))/2)*neighbour_temp + ((boundary.wind_v - abs(boundary.wind_v))/2)*self.air_temp)

                    # if boundary is to north
                    - ((lat_diff - abs(lat_diff))/2)*(((boundary.wind_v + abs(boundary.wind_v))/2)*self.air_temp + ((boundary.wind_v - abs(boundary.wind_v))/2)*neighbour_temp)

                    )

                )*boundary.length

        self.flux /= self.area


class Atmosphere:

    def __init__(self):

        self.pixels: list[Pixel] = []           # list of pixels (horizontal grid points) in the atmosphere
        self.pixel_locations = []               # list of locations of those pixels (latitude, longitude)
        self.latitudes = []
        self.longitudes = []
        self.cartesian_coords = []

        self.boundaries: list[Boundary] = []    # list of boundaries between pixels (contain velocity data) (metres per second)
        self.boundary_locations = []            # list of locations of those boundaries (latitude, longitude)

        self.ground_temperature = []                   # list of temperatures in pixels (K)
        self.air_temperature = []                   # list of temperatures in pixels (K)

        self.wind_u = []                        # list of east-west winds (u) at boundary locations (metres per second)
        self.wind_v = []                        # list of north-south winds (v) at boundary locations (metres per second)
        self.wind_w = []                        # list of down-up winds (w) within pixels (metres per second)
        self.flux = []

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
            (boundary_point.latitude, boundary_point.longitude)
            )
        self.boundaries[-1].name = name

    def fetch_temps(self):
        self.air_temperature = [pixel.air_temp for pixel in self.pixels]
        self.temperature_interp = RBFInterpolator(
            y=self.cartesian_coords, d=self.air_temperature, kernel='linear')

    def fetch_winds(self):
        self.wind_u = [boundary.wind_u for boundary in self.boundaries]
        self.wind_v = [boundary.wind_v for boundary in self.boundaries]
        self.wind_w = [pixel.wind_w for pixel in self.pixels]

        self.winds = [self.wind_u, self.wind_v, self.wind_w]

    def fetch_flux(self):
        self.flux = [pixel.flux for pixel in self.pixels]
        total_flux = np.sum(self.flux)
        if total_flux != 0:
            for pixel in self.pixels:
                pixel.flux += total_flux/len(self.pixels)

        self.flux_interp = RBFInterpolator(
            y=self.cartesian_coords, d=self.flux, kernel='linear')

        for pixel in self.pixels:
            pixel.air_temp += pixel.flux*DT

    def locations_cartesian(self):
        '''NB assumes unit sphere'''
        output = []
        for location in self.pixel_locations:
            x = math.sin(location[0]) * math.cos(location[1])
            y = math.sin(location[0]) * math.sin(location[1])
            z = math.cos(location[0])
            output.append((x, y, z))
        return output


def build_atmosphere(n_points: int) -> list:
    atmosphere = Atmosphere()

    # construct fibonacci sphere of points, record lats and lons for plotting
    points_list = fibonacci(n_points)
    longitudes = []
    latitudes = []
    for point in points_list:
        longitudes.append(point[0])
        latitudes.append(point[1])

    # add each fibonacci point to the atmosphere object
    i = 0
    for point in points_list:
        atmosphere.add_pixel(Pixel(point[0], point[1]), i)
        i += 1

    # create voronoi pattern around pixel points to calculate boundaries
    sv = SphericalVoronoi(
        [polar_to_cartesian(point) for point in atmosphere.pixel_locations],
        radius=1.0, threshold=1e-6
        )
    sv.sort_vertices_of_regions()
    pixel_areas = sv.calculate_areas() * PLANETARY_RADIUS ** 2

    ii = 0

    # loop through each pixel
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
                boundary_lat, boundary_lon, boundary_length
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

    print('Atmosphere constructed, ' + str(len(atmosphere.pixels))+' points, '
          + str(len(atmosphere.boundaries)) + ' boundaries')

    return atmosphere
