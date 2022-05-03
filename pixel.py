import numpy as np
from claude_constants import *


class Pixel:

    def __init__(self, lon: float, lat: float):
        self.latitude = lat                                                 # latitude of pixel centre (radians)
        self.longitude = lon                                                # longitude of pixel centre (radians)
        self.boundaries = []                                                # list of boundaries to this pixel

        self.temp = 270 + 20 * np.sin(self.latitude)                        # average temperature of pixel (Kelvin)
        self.wind_w = 0                                                     # up-down velocity in pixel centre (metres per second)

        self.heat_capacity = 1E5                                            # unit heat capacity of material (Joules per kilo per Kelvin)
        self.albedo = 0.3
        self.f = 2 * ANGULAR_SPEED * np.cos(self.latitude)                  # Coriolis parameter of point (inverse seconds)


    def update_temp(self, sun_lon: float):
        self.temp += DT * (
            LUMINOSITY * (1 - self.albedo) *                                            # energy in from sun
            max(0, np.sin(self.latitude)) * max(0, np.sin(self.longitude - sun_lon))    # geometry of sphere
            - STEFAN_BOLTZMANN * (self.temp**4)                                         # energy out from blackbody radiation
            ) / self.heat_capacity

    def add_boundary(self,boundary_point):
        self.boundaries.append(boundary_point)                              # add boundary point to list of boundaries of this pixel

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
        self.pixels = []                # list of pixels (horizontal grid points) in the atmosphere
        self.pixel_locations = []       # list of locations of those pixels (latitude, longitude)

        self.boundaries = []            # list of boundaries between boundaries (contain velocity data) (metres per second)
        self.boundary_locations = []    # list of locations of those boundaries (latitude, longitude)

        self.temperature = []           # list of temperatures in pixels (K)

        self.wind_u = []                # list of east-west winds (u) at boundary locations (metres per second) 
        self.wind_v = []                # list of north-south winds (v) at boundary locations (metres per second) 
        self.wind_w = []                # list of down-up winds (w) in pixels (metres per second) 

    def add_pixel(self,pixel):
        self.pixels.append(pixel)
        self.pixel_locations.append((pixel.latitude,pixel.longitude))

    def add_boundary(self,boundary_point):
        self.boundaries.append(boundary_point)
        self.boundary_locations.append((boundary.latitude,boundary.longitude))

    def fetch_temps(self):
        self.temperature = []
        for pixel in self.pixels:
            self.temperature.append(pixel.temp) 

    def fetch_winds(self):

        self.wind_u = []
        self.wind_v = []
        self.wind_w = []

        for boundary in self.boundaries:
            self.wind_u.append(boundary.wind_u)
            self.wind_v.append(boundary.wind_v)

        for pixel in self.pixels:
            self.wind_w.append(pixel.wind_w)
