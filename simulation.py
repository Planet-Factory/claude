import math
from claude_plotting import plotting, advection_diagnostic_plotting, polar_diagnostic_plotting
from claude_constants import *
from scipy.interpolate import CloughTocher2DInterpolator


def run(sun_lon: float, time: float, atmosphere, fig):

    for pixel in atmosphere.pixels:
        pixel.update_temp(sun_lon)

    atmosphere.pixels[92].tracer[0] = 10.0

    atmosphere.fetch_temps()

    for boundary in atmosphere.boundaries:
        boundary.update_wind(atmosphere)

    for pixel in atmosphere.pixels:
        pixel.calculate_advection("air_temp")   # 'air_temp'

    atmosphere.fetch_winds()
    atmosphere.fetch_flux()
    atmosphere.fetch_tracer()

    ###

    plotting(fig, atmosphere, time)
    # advection_diagnostic_plotting(fig, atmosphere)

    ###

    sun_lon += DT * 2 * math.pi / DAY
    time += DT

    return sun_lon, time
