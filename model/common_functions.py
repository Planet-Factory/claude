import math
from typing import Tuple

import claude_constants as constants


def cartesian_to_polar(input_array: list):
    '''convert from 3D Cartesian coordinates to spherical polars'''
    x, y, z = input_array
    r = 1.0
    theta = math.atan2(math.sqrt(x**2 + y**2), z)
    lambd = math.atan2(y, x)

    return (r, theta, lambd)


def polar_to_cartesian(input_array: list | Tuple):
    '''convert from spherical polar coordinates to 3D Cartesian'''

    if isinstance(input_array[0], (list, tuple)):

        output = []

        for loc in input_array:
            if len(loc) == 2:
                theta, lambd = loc
            else:
                radius, theta, lambd = loc

            x = math.sin(theta) * math.cos(lambd)
            y = math.sin(theta) * math.sin(lambd)
            z = math.cos(theta)
            output.append((x, y, z))

        return output

    else:
        if len(input_array) == 2:
            theta, lambd = input_array
        else:
            radius, theta, lambd = input_array

        x = math.sin(theta) * math.cos(lambd)
        y = math.sin(theta) * math.sin(lambd)
        z = math.cos(theta)

        return (x, y, z)


# Calculate Distance using the Great Circle Method outlined here:
# https://en.wikipedia.org/wiki/Great-circle_distance
# Heavily Based on this code:
# https://github.com/geopy/geopy/blob/ade9c1b68c83a1fc76d90bc0ff603f6b34dfbbbf/geopy/distance.py#L445
def great_circle(a, b, radius: float = constants.PLANETARY_RADIUS):
    lat_a, lon_a = a.latitude, a.longitude
    lat_b, lon_b = b.latitude, b.longitude

    # Currently the Rest of the System exists in 0 <-> pi space,
    # but this only works in -pi/2 <-> pi/2 space
    lat_a -= math.pi/2
    lat_b -= math.pi/2
    lon_a -= math.pi/2
    lon_b -= math.pi/2

    sin_lat_a, cos_lat_a = math.sin(lat_a), math.cos(lat_a)
    sin_lat_b, cos_lat_b = math.sin(lat_b), math.cos(lat_b)

    delta_lon = b.longitude - a.longitude
    cos_delta_lon, sin_delta_lon = math.cos(delta_lon), math.sin(delta_lon)

    d = math.atan2(math.sqrt((cos_lat_b * sin_delta_lon) ** 2 +
                   (cos_lat_a * sin_lat_b -
                   sin_lat_a * cos_lat_b * cos_delta_lon) ** 2),
                   sin_lat_a * sin_lat_b + cos_lat_a * cos_lat_b * cos_delta_lon
                   )

    return radius * d
