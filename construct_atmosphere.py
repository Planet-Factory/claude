from pixel import Pixel
from claude_constants import *
from fibonacci_spiral import fibonacci


def build_atmosphere(n_points: int) -> list:
    atmosphere = []

    points_list = fibonacci(n_points)
    longitudes = []
    latitudes = []
    for point in points_list:
        longitudes.append(point[0])
        latitudes.append(point[1])

    for point in points_list:
        atmosphere.append(Pixel(point[0], point[1]))

    print('Atmosphere constructed, '+str(len(points_list))+' points')

    return atmosphere
