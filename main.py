import construct_atmosphere as cs
import simulation as simulation
from claude_constants import DAY
from claude_plotting import plotting_init, pixel_boundaries_viz, visualise_pixels
import json

# initialise atmosphere, create points at initial temperatures
atmosphere = cs.build_atmosphere(150)

# for pixel in atmosphere.pixels:
#     print(pixel.name)
#     pixel_boundaries_viz(pixel)

visualise_pixels(atmosphere)
# polar_diagnostic_plotting(atmosphere)
fig = plotting_init(atmosphere)

sun_lon = 0  # where the sun is initially overhead
time = 0     # start the clock

# time, sun_lon = simulation.load(atmosphere)

while True:

    # output how far we are into the simulation
    print('TIME: ', str(round(time / DAY, 2)).zfill(2), "days")

    # perform calculations, move onto the next time step
    sun_lon, time = simulation.run(sun_lon, time, atmosphere, fig)

    simulation.save(sun_lon, time, atmosphere)
