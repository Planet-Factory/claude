import math

import numpy as np


def fibonacci(samples):

    points = []

    index = 0

    phi = math.pi * (3. - math.sqrt(5.))  # golden angle in radians

    for i in range(samples):

        # y goes from just below 1 to just above -1. Offsetting by half a
        # step (rather than starting exactly at y = 1) gives a much more even
        # grid near the ends of the spiral, which otherwise produce lopsided
        # gradient stencils and made the model unstable there
        y = 1 - ((i + 0.5) / float(samples)) * 2
        radius = math.sqrt(1 - y * y)  # radius at y

        golden = phi * i  # golden angle increment

        x = math.cos(golden) * radius
        z = math.sin(golden) * radius

        theta = math.acos(z)
        varphi = np.arctan2(y, x)

        threshold = 0.0*np.pi

        if theta > threshold and theta < np.pi-threshold:
            # points.append((x, y, z))
            points.append((varphi, theta))

    return points
