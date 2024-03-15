import math
import json

import numpy as np

from claude_constants import DAY, DT
from claude_plotting import plotting, zonal_visualisation, advection_diagnostic_plotting
from common_functions import cartesian_to_polar, polar_to_cartesian
from scipy.interpolate import RBFInterpolator


def run(sun_lon: float, time: float, atmosphere, fig):

    for pixel in atmosphere.pixels:
        p_levels = np.array(atmosphere.pressure_levels)
        pixel.update_temp(p_levels, sun_lon)
        pixel.update_potential_temp(p_levels)
        pixel.update_geopotential(p_levels)
        pixel.update_density(p_levels)

        # for k in range(len(atmosphere.pressure_levels)):
            # if pixel.tracer[k] < 0.0: pixel.tracer[k] = 0.0

    atmosphere.pixels[92].tracer[1] = 10.0

    atmosphere.fetch_temps()
    atmosphere.fetch_geopotential()
    atmosphere.fetch_surface_pressure()

    atmosphere.fetch_u()
    atmosphere.fetch_v()
    atmosphere.fetch_omega()

    for boundary in atmosphere.boundaries:
        boundary.update_wind(atmosphere)

    for pixel in atmosphere.pixels:
        pl = np.array(atmosphere.pressure_levels)
        pixel.calculate_advection("air_temp", pl)   # 'tracer'
        pixel.update_omega(pl)
        pixel.calculate_vertical_advection(pl)

    for pixel in atmosphere.pixels:
        pixel.update_surface_pressure(p_levels)

    atmosphere.fetch_flux()
    atmosphere.fetch_tracer()
    atmosphere.fetch_div()
    # atmosphere.fetch_u()
    # atmosphere.fetch_v()
    # atmosphere.fetch_omega()
    atmosphere.fetch_winds()
    atmosphere.fetch_surface_temp()

    ###

    plotting(fig, atmosphere, time, plot_index=-10)
    # zonal_visualisation(fig, atmosphere, time)
    # advection_diagnostic_plotting(fig, atmosphere, 68)

    ###

    sun_lon += DT * 2 * math.pi / DAY
    time += DT

    return sun_lon, time


def save(sun_lon: float, time: float, atmosphere):

    python_data = {
        'time': time,
        'sun_lon': sun_lon,
        'pixel_latitudes': atmosphere.latitudes,
        'pixel_longitudes': atmosphere.longitudes,
        'boundary_latitudes': atmosphere.boundary_latitudes,
        'boundary_longitudes': atmosphere.boundary_longitudes,
        'u': atmosphere.wind_u,
        'v': atmosphere.wind_v,
        'air_temp': atmosphere.air_temperature,
        'ground_temp': atmosphere.ground_temperature
        }

    with open('data.json', 'w') as file:
        json.dump(python_data, file)


def load(atmosphere):

    with open("data.json", "r") as f:
        my_dict = json.load(f)

    n_pixels = len(my_dict["air_temp"][0])
    n_boundaries = len(my_dict["u"][0])

    for i in range(n_pixels):
        atmosphere.pixels[i].ground_temperature = my_dict["ground_temp"][i]
        for j in range(atmosphere.n_levels):
            atmosphere.pixels[i].air_temperature = my_dict["air_temp"][j][i]
    for i in range(n_boundaries):
        for j in range(atmosphere.n_levels):
            atmosphere.boundaries[i].wind_u[j] = my_dict["u"][j][i]
            atmosphere.boundaries[i].wind_v[j] = my_dict["v"][j][i]

    # FUTURE GOAL:
    # interpolate data - this updates values in pixels/boundaries
    # but also allows for changing resolution of model between runs
    # e.g. can run a lower resolution model for a long time to 
    # establish a climatology, then upscale to a higher resolution
    # model to study a more mature climate

    # pixel_locs = []
    # for i in range(n_pixels):
    #     pixel_locs.append(polar_to_cartesian((my_dict['pixel_latitudes'][i], my_dict['pixel_longitudes'][i])))

    # boundary_locs = []
    # for j in range(n_boundaries):
    #     boundary_locs.append(polar_to_cartesian((my_dict['boundary_latitudes'][j], my_dict['boundary_longitudes'][j])))

    # # RBF interpolator doesn't work with single resampling

    # for k in range(atmosphere.n_levels):
    #     temp_interp = RBFInterpolator(
    #         y=pixel_locs,
    #         d=atmosphere.air_temperature[k],
    #         kernel='linear'
    #         )

    time = my_dict['time']
    sun_lon = my_dict['sun_lon']

    return time, sun_lon
