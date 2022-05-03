from pixel import *
from claude_constants import *
from fibonacci_spiral import fibonacci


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
