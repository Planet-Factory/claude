import math
import json
import time as timelib
import numpy as np

from claude_constants import DAY, DT
from claude_plotting import plotting, zonal_visualisation, advection_diagnostic_plotting
from common_functions import cartesian_to_polar, polar_to_cartesian
from scipy.interpolate import RBFInterpolator

TIMING_ALL_PIXEL_UPDATES = 'timing_all_pixel_updates'
TIMING_PIXEL_TEMP_UPDATES = 'timing_pixel_temp_updates'
TIMING_PIXEL_GEOPOTENTIAL_UPDATES = 'timing_pixel_geopotential_updates'
TIMING_PIXEL_DENSITY_UPDATES = 'timing_pixel_density_updates'
TIMING_PIXEL_ADVECTION_UPDATES = 'timing_pixel_advection_updates'
TIMING_PIXEL_SIGMA_DOT_UPDATES = 'timing_pixel_sigma_dot_updates'
TIMING_PIXEL_VERTICAL_ADVECTION_UPDATES = 'timing_pixel_vertical_advection_updates'
TIMING_PIXEL_SURFACE_PRESSURE_UPDATES = 'timing_pixel_surface_pressure_updates'
TIMING_ATMOSPHERE_UPDATE_WIND = 'timing_atmosphere_update_wind'
TIMING_PLOTTING = 'timing_plotting'

def run(sun_lon: float, time: float, atmosphere, fig):
    timings = {}
    levels = atmosphere.levels

    time_start_pixel_updates = timelib.time()
    total_time_temp_updates = 0
    total_time_geopot_updates = 0
    total_time_density_updates = 0
    for pixel in atmosphere.pixels:
        time_temp_start = timelib.time()
        pixel.update_temp(levels, sun_lon)
        total_time_temp_updates += timelib.time() - time_temp_start
        time_geopot_start = timelib.time()
        pixel.update_geopotential(levels)
        total_time_geopot_updates += timelib.time() - time_geopot_start
        time_density_start = timelib.time()
        pixel.update_density(levels)
        total_time_density_updates += timelib.time() - time_density_start
    
    timings[TIMING_PIXEL_TEMP_UPDATES] = total_time_temp_updates
    timings[TIMING_PIXEL_GEOPOTENTIAL_UPDATES] = total_time_geopot_updates
    timings[TIMING_PIXEL_DENSITY_UPDATES] = total_time_density_updates

    atmosphere.pixels[92].tracer[1] = 10.0

    atmosphere.fetch_temps()
    atmosphere.fetch_geopotential()
    atmosphere.fetch_surface_pressure()

    atmosphere.fetch_u()
    atmosphere.fetch_v()
    atmosphere.fetch_sigma_dot()
    atmosphere.fetch_winds()

    total_time_wind_updates = 0
    for boundary in atmosphere.boundaries:
        time_start_wind_update = timelib.time()
        boundary.update_wind(atmosphere)
        total_time_wind_updates += timelib.time() - time_start_wind_update
    timings[TIMING_ATMOSPHERE_UPDATE_WIND] = total_time_wind_updates

    total_time_advection_updates = 0
    total_time_sigma_dot_updates = 0
    total_time_vertical_advection_updates = 0
    for pixel in atmosphere.pixels:
        time_advection_start = timelib.time()
        pixel.calculate_advection("air_temp", levels)   # 'tracer'
        total_time_advection_updates += timelib.time() - time_advection_start
        time_sigma_dot_start = timelib.time()
        pixel.update_sigma_dot(levels, atmosphere)
        total_time_sigma_dot_updates += timelib.time() - time_sigma_dot_start
        time_vertical_advection_start = timelib.time()
        pixel.calculate_vertical_advection(levels)
        total_time_vertical_advection_updates += timelib.time() - time_vertical_advection_start

    timings[TIMING_PIXEL_ADVECTION_UPDATES] = total_time_advection_updates
    timings[TIMING_PIXEL_SIGMA_DOT_UPDATES] = total_time_sigma_dot_updates
    timings[TIMING_PIXEL_VERTICAL_ADVECTION_UPDATES] = total_time_vertical_advection_updates

    total_time_surface_pressure = 0
    for pixel in atmosphere.pixels:
        time_start_surface_pressure = timelib.time()
        pixel.update_surface_pressure(levels)
        total_time_surface_pressure += timelib.time() - time_start_surface_pressure

    timings[TIMING_PIXEL_SURFACE_PRESSURE_UPDATES] = timelib.time() - time_start_surface_pressure
    timings[TIMING_ALL_PIXEL_UPDATES] = timelib.time() - time_start_pixel_updates

    atmosphere.fetch_flux()
    # atmosphere.fetch_tracer()
    # atmosphere.fetch_div()
    # atmosphere.fetch_surface_temp()

    ###

    time_start_plotting = timelib.time()
    if fig is not None:
        # plotting(fig, atmosphere, time, plot_index=-2)
        zonal_visualisation(fig, atmosphere, time)
        # advection_diagnostic_plotting(fig, atmosphere, 68)
    timings[TIMING_PLOTTING] = timelib.time() - time_start_plotting


    ###
    sun_lon, time = iterate_time(sun_lon, time)

    return sun_lon, time, timings

def iterate_time(sun_lon, time):
    sun_lon += DT * 2 * math.pi / DAY
    time += DT
    
    return sun_lon, time

def reverse_time_and_sun_lon(sun_lon, time):
    sun_lon -= 2* (DT * 2 * math.pi / DAY)
    time -= 2 * DT
    
    return sun_lon, time 

def visualise(time: float, atmosphere, fig):
    zonal_visualisation(fig, atmosphere, time)
    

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
