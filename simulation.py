import math
import numpy as np
from pixel import Pixel
from claude_plotting import plotting
from claude_constants import *


def run(sun_lon: float, time: float, atmosphere: list):

    for point in atmosphere:
        point.update_temp(sun_lon)

    ###

    plotting()

    ###

    sun_lon += DT * 2 * np.pi / DAY
    time += DT

    return sun_lon, time
