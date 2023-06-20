import math

import numpy as np

from claude_constants import DAY, DT
from claude_plotting import (plotting, zonal_visualisation,
                             advection_diagnostic_plotting)


def run(sun_lon: float, time: float, atmosphere, fig):

    for pixel in atmosphere.pixels:
        pixel.update_temp(np.array(atmosphere.pressure_levels), sun_lon)
        pixel.update_geopotential(np.array(atmosphere.pressure_levels))

    atmosphere.pixels[92].tracer[0] = 10.0

    atmosphere.fetch_temps()
    atmosphere.fetch_geopotential()

    for boundary in atmosphere.boundaries:
        boundary.update_wind(atmosphere)

    for pixel in atmosphere.pixels:
        pixel.calculate_advection("air_temp")   # 'tracer'

    atmosphere.fetch_winds()
    atmosphere.fetch_flux()
    atmosphere.fetch_tracer()

    ###

    # plotting(fig, atmosphere, time)
    zonal_visualisation(fig, atmosphere, time)
    # advection_diagnostic_plotting(fig, atmosphere)

    ###

    sun_lon += DT * 2 * math.pi / DAY
    time += DT

    return sun_lon, time
