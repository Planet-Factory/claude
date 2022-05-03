import math
from pixel import Pixel
from claude_plotting import plotting
from claude_constants import *


def run(sun_lon: float, time: float, atmosphere):

    for pixel in atmosphere.pixels:
        pixel.update_temp(sun_lon)

    ###

    plotting()

    ###

    sun_lon += DT * 2 * math.pi / DAY
    time += DT

    return sun_lon, time
