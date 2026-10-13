import math
import json
import time as timelib
import numpy as np

from claude_constants import DAY
import thermodynamics
import dynamics
import advection
import convection
from claude_plotting import plotting, zonal_visualisation, advection_diagnostic_plotting, plot_voxel
from common_functions import cartesian_to_polar, polar_to_cartesian
from scipy.interpolate import RBFInterpolator

TIMING_ALL_PIXEL_UPDATES = 'timing_all_pixel_updates'
TIMING_PIXEL_TEMP_UPDATES = 'timing_pixel_temp_updates'
TIMING_PIXEL_GEOPOTENTIAL_UPDATES = 'timing_pixel_geopotential_updates'
TIMING_PIXEL_DENSITY_UPDATES = 'timing_pixel_density_updates'

# advect air temperature horizontally (set False to switch off). Vertical
# advection (of potential temperature) is always applied, as it includes the
# cooling of rising air and warming of sinking air
ADVECT_TEMPERATURE = True
# horizontal advection scheme (see advection.calculate_advection): 2 is less
# diffusive, 1 is the original first-order upwind scheme
HORIZONTAL_ADVECTION_ORDER = 2
# mix statically unstable layers (dry convective adjustment)
CONVECTIVE_ADJUSTMENT = True

def run(sun_lon: float, time: float, atmosphere, fig):
    # each step below acts on every pixel (or boundary) at once
    timings = {}

    # wind speed near the ground, for the surface heat flux in update_temp
    dynamics.update_surface_wind(atmosphere)

    time_start_pixel_updates = timelib.time()
    thermodynamics.update_temp(atmosphere, sun_lon)
    time_geopot_start = timelib.time()
    dynamics.update_geopotential(atmosphere)
    time_density_start = timelib.time()
    dynamics.update_density(atmosphere)
    time_end_pixel_updates = timelib.time()
    timings[TIMING_ALL_PIXEL_UPDATES] = time_end_pixel_updates - time_start_pixel_updates
    timings[TIMING_PIXEL_TEMP_UPDATES] = time_geopot_start - time_start_pixel_updates
    timings[TIMING_PIXEL_GEOPOTENTIAL_UPDATES] = time_density_start - time_geopot_start
    timings[TIMING_PIXEL_DENSITY_UPDATES] = time_end_pixel_updates - time_density_start

    # atmosphere.pixels[92].tracer[1] = 10.0

    atmosphere.fetch_temps()
    atmosphere.fetch_geopotential()
    atmosphere.fetch_surface_pressure()

    atmosphere.fetch_u()
    atmosphere.fetch_v()
    atmosphere.fetch_sigma_dot()
    atmosphere.fetch_winds()

    dynamics.update_winds(atmosphere)

    advection.calculate_advection(atmosphere, "air_temp", advect=ADVECT_TEMPERATURE,
                                  order=HORIZONTAL_ADVECTION_ORDER)   # 'tracer'
    dynamics.update_sigma_dot(atmosphere)
    advection.calculate_vertical_advection(atmosphere, "air_temp")

    advection.apply_advection(atmosphere, "air_temp")
    if CONVECTIVE_ADJUSTMENT:
        convection.convective_adjustment(atmosphere)
    dynamics.update_surface_pressure(atmosphere)
    # diagnostic only (nothing above uses it): the zonal-mean overturning, and wind_w
    dynamics.update_overturning(atmosphere)

    atmosphere.fetch_flux()
    # atmosphere.fetch_tracer()
    # atmosphere.fetch_div()
    # atmosphere.fetch_surface_temp()

    ###

    if fig is not None:
        # plotting(fig, atmosphere, time, plot_index=-2)
        # zonal_visualisation(fig, atmosphere, time)
        # advection_diagnostic_plotting(fig, atmosphere, 68)
        plot_voxel(fig, atmosphere, 9)

    ###
    sun_lon, time = iterate_time(sun_lon, time, atmosphere.dt)

    return sun_lon, time, timings

def iterate_time(sun_lon, time, dt):
    sun_lon += dt * 2 * math.pi / DAY
    time += dt
    
    return sun_lon, time

def reverse_time_and_sun_lon(sun_lon, time, dt):
    sun_lon -= 2* (dt * 2 * math.pi / DAY)
    time -= 2 * dt
    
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
