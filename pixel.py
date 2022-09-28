import math
from claude_constants import *


class Pixel:

    def __init__(self, lon: float, lat: float):
        self.latitude = lat                                                 # latitude of pixel centre (radians)
        self.longitude = lon                                                # longitude of pixel centre (radians)
        self.boundaries = []                                                # list of boundaries to this pixel
        self.area = 0                                                       # area of the pixel (square metres)

        self.temp = 270 + 20 * math.sin(self.latitude)                      # average temperature of pixel (Kelvin)
        self.wind_w = 0                                                     # up-down velocity in pixel centre (metres per second)

        self.heat_capacity = 1E5                                            # unit heat capacity of material (Joules per kilo per Kelvin)
        self.albedo = 0.3

    def update_temp(self, sun_lon: float):
        self.temp += DT * (
            LUMINOSITY * (1 - self.albedo) *                                                # energy in from sun
            max(0, math.sin(self.latitude)) * max(0, math.sin(self.longitude - sun_lon))    # geometry of sphere
            - STEFAN_BOLTZMANN * (self.temp**4)                                             # energy out from blackbody radiation
            ) / self.heat_capacity

    def add_boundary(self, boundary_point):
        self.boundaries.append(boundary_point)                              # add boundary point to list of boundaries of this pixel

    def get_neighbours(self):
        neighbours = []
        for boundary in self.boundaries:
            diff = boundary.bordering_pixels - {self};
            if bool(len(diff) - 1):
                raise Exception("This Boundary Doesn't Contain Self!")
            else:
                neighbours.append(diff.pop())

        return neighbours;
            
