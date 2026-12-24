import math
import time as timelib
import numpy as np

import claude_constants as constants
import boundary_layer
import ocean
import overturning
import thermodynamics
import dynamics
import advection
import convection
import land_sea_processes
import snow
import moisture
from claude_plotting import plotting, zonal_visualisation, advection_diagnostic_plotting, plot_voxel

TIMING_ALL_PIXEL_UPDATES = 'timing_all_pixel_updates'
TIMING_PIXEL_TEMP_UPDATES = 'timing_pixel_temp_updates'
TIMING_PIXEL_GEOPOTENTIAL_UPDATES = 'timing_pixel_geopotential_updates'
TIMING_PIXEL_DENSITY_UPDATES = 'timing_pixel_density_updates'

# advect air temperature horizontally (set False to switch off). Vertical
# advection is always applied
ADVECT_TEMPERATURE = True
# horizontal advection scheme (see advection.calculate_advection): 2 is less
# diffusive, 1 is the original first-order upwind scheme
HORIZONTAL_ADVECTION_ORDER = 2
# mix statically unstable layers (dry convective adjustment)
CONVECTIVE_ADJUSTMENT = True

def run(sun_lon: float, time: float, atmosphere, fig, *, collect_lists=True):
    """Advance the array fields. Direct callers also get the historical
    list snapshots unless they opt out. ModelRun reads the fields directly
    and fetches temperatures only when drawing a zonal plot.
    """
    # each step below acts on every pixel (or boundary) at once
    timings = {}

    # wind speed near the ground, for the surface heat flux in update_temp
    dynamics.update_surface_wind(atmosphere)

    time_start_pixel_updates = timelib.time()
    # (the temperature equation conserves energy: compression heating is
    # calculated with the winds, and heat is carried in flux form; see
    # dynamics.update_winds)
    thermodynamics.update_temp(atmosphere, sun_lon, time)
    # snow on land melting, as the ground warms (if on)
    snow.update(atmosphere)
    # the ocean's transport of heat in the sea's mixed layer (if on)
    ocean.update(atmosphere)
    # the boundary layer's mixing of the heat and water the surface gave the lowest layer (if on)
    boundary_layer.update(atmosphere)
    # what the surface is like, as the climate changes it (e.g. sea ice)
    land_sea_processes.update(atmosphere)
    # the ocean's overturning circulation: heat from the warm seas to the cold ones (if on)
    overturning.update(atmosphere)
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

    if collect_lists:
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
    # water: carried by the same flow of air (see moisture.py)
    water = moisture.has_water(atmosphere)
    if water:
        moisture.advect(atmosphere, order=HORIZONTAL_ADVECTION_ORDER)
    if CONVECTIVE_ADJUSTMENT:
        convection.convective_adjustment(atmosphere)
    dynamics.update_surface_pressure(atmosphere)
    # moist convection and condensation, the rain they make, and the clouds
    # (with the new surface pressure, which the humidity carried by the winds
    # is now for, so that the rain takes exactly the water lost from the air)
    if water:
        moisture.rain(atmosphere)
        if moisture.clouds_on(atmosphere):
            moisture.update_clouds(atmosphere)
    # diagnostic only (nothing above uses it): the zonal-mean overturning, and wind_w
    dynamics.update_overturning(atmosphere)

    if collect_lists:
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
    # the sun moves westward across the sky, as the planet turns eastward (the
    # way its rotation, constants.ANGULAR_SPEED, turns the winds: as Earth's).
    # (Before October 2026 it moved eastward, so each place's day ran
    # backwards relative to the planet's rotation)
    # (a planet spinning the other way, constants.ANGULAR_SPEED < 0: eastward)
    sun_lon -= dt * math.copysign(2 * math.pi / constants.DAY, constants.ANGULAR_SPEED)
    time += dt
    
    return sun_lon, time

def reverse_time_and_sun_lon(sun_lon, time, dt):
    sun_lon += 2* (dt * math.copysign(2 * math.pi / constants.DAY, constants.ANGULAR_SPEED))
    time -= 2 * dt
    
    return sun_lon, time 

def visualise(time: float, atmosphere, fig):
    zonal_visualisation(fig, atmosphere, time)
