from pixel import *
from claude_constants import *
from fibonacci_spiral import fibonacci


class Boundary:

    def __init__(self, lat: float, lon: float, length: float, orientation: float):
        self.length = length                                    # length of this boundary (metres)
        self.latitude = lat                                     # latitude of the boundary centre (radians)
        self.longitude = lon                                    # longitude of the boundary centre (radians)
        self.orientation = orientation                          # angle boundary makes with the vertical (radians)

        self.wind_u = 0                                         # east-west velocity at boundary centre (metres per second)
        self.wind_v = 0                                         # north-south velocity at boundary centre (metres per second)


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
        self.boundary_locations.append((boundary.latitude, boundary.longitude))

    def fetch_temps(self):
        self.temperature = [pixel.temp for pixel in self.pixels]

    def fetch_winds(self):

        self.wind_u = [boundary.wind_u for boundary in self.boundaries]
        self.wind_v = [boundary.wind_v for boundary in self.boundaries]
        self.wind_w = [pixel.wind_w for pixel in self.pixels]

        self.winds = [wind_u, wind_v, wind_w]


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

    print('Atmosphere constructed, '+str(len(points_list))+' points')

    del points_list, longitudes, latitudes

    # code goes here to calculate boundaries and add to atmosphere object

    return atmosphere
