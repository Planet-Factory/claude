import numpy as np
from claude_constants import *


class Pixel:

    def __init__(self, lon, lat):
        self.lat = lat                                                      # latitude of point (radians)
        self.lon = lon                                                      # longitude of point (radians)

        self.temp = 270 + 20 * np.sin(self.lat)                             # temperature of point (Kelvin)

        self.heat_capacity = 1E5                                            # unit heat capacity of material (Joules per kilo per Kelvin)
        self.albedo = 0.3
        self.f = 2 * ANGULAR_SPEED * np.cos(self.lat)                       # Coriolis parameter of point (inverse seconds)

    def update_temp(self, sun_lon):
        self.temp += DT * (
            LUMINOSITY * (1 - self.albedo) *                                # energy in from sun
            max(0, np.sin(self.lat)) * max(0, np.sin(self.lon - sun_lon))   # geometry of sphere
            - STEFAN_BOLTZMANN * (self.temp**4)                             # energy out from blackbody radiation
            ) / self.heat_capacity
