import math
import numpy as np


def fibonacci(samples):

    points = []

    index = 0

    phi = math.pi * (3. - math.sqrt(5.))  # golden angle in radians

    for i in range(samples):

        y = 1 - (i / float(samples - 1)) * 2  # y goes from 1 to -1
        radius = math.sqrt(1 - y * y)  # radius at y

        golden = phi * i  # golden angle increment

        x = math.cos(golden) * radius
        z = math.sin(golden) * radius

        theta = math.acos(z)
        varphi = np.arctan2(y, x) + np.pi

        threshold = 0.0*np.pi

        if theta > threshold and theta < np.pi-threshold:
            # points.append((x, y, z))
            points.append((varphi, theta))

    return points
