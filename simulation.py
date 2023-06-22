import math

import numpy as np

from claude_constants import DAY, DT
from claude_plotting import (plotting, zonal_visualisation,
                             advection_diagnostic_plotting)


def run(sun_lon: float, time: float, atmosphere, fig):

    for pixel in atmosphere.pixels:
        p_levels = np.array(atmosphere.pressure_levels)
        pixel.update_temp(p_levels, sun_lon)
        pixel.update_geopotential(p_levels)
        pixel.update_potential_temp(p_levels)
        pixel.calculate_w(p_levels)
        pixel.calculate_vertical_flux(p_levels)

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
