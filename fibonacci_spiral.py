import math
import numpy as np

class Fibonacci():
    def __init__(self, samples: int):
        self.points_cartesian = []
        self.points_polar = []
        phi = math.pi * (3. - math.sqrt(5.))  # golden angle in radians

        for i in range(samples):
            golden = phi * i  # golden angle increment

            y = 1 - (i / float(samples - 1)) * 2  # y goes from 1 to -1
            radius = math.sqrt(1 - y * y)  # radius at y
            x = math.cos(golden) * radius
            z = math.sin(golden) * radius

            theta = math.acos(z)
            varphi = np.arctan2(y, x)

            threshold = 0.0*np.pi
            if theta > threshold and theta < np.pi-threshold:
                self.points_cartesian.append([x, y, z])
                self.points_polar.append([varphi, theta])
                
        self.points_cartesian = np.array(self.points_cartesian)
        self.points_polar = np.array(self.points_polar)

    def get_cartesian(self):
        return self.points_cartesian
    
    def get_polar(self):
        return self.points_polar
