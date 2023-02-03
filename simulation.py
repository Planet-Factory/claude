import math
from claude_plotting import plotting
from claude_constants import *
from scipy.interpolate import CloughTocher2DInterpolator


def run(sun_lon: float, time: float, atmosphere, fig):

    for pixel in atmosphere.pixels:
        pixel.update_temp(sun_lon)

    atmosphere.fetch_temps()

    for boundary in atmosphere.boundaries:
        boundary.update_wind(atmosphere)

    for pixel in atmosphere.pixels:
        pixel.calculate_advection()

    atmosphere.fetch_winds()
    atmosphere.fetch_flux()

    ###

    plotting(fig, atmosphere, time)

    ###

    sun_lon += DT * 2 * math.pi / DAY
    time += DT

    return sun_lon, time
