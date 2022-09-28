import math
import construct_atmosphere as cs
import simulation as simulation
from claude_constants import *
from claude_plotting import *

# initialise atmosphere, create points at initial temperatures
atmosphere = cs.build_atmosphere(275)

test_neighbours = True;
if test_neighbours:
    test = atmosphere.pixels[0].get_neighbours()
    print(test)
    quit()

# visualise_pixels(atmosphere)
fig = plotting_init(atmosphere)

sun_lon = 0                                                         # where the sun is initially overhead
time = 0                                                            # start the clock

while True:

    print('TIME: ', str(round(time / DAY, 2)).zfill(2), "days")     # output how far we are into the simulation

    sun_lon, time = simulation.run(sun_lon, time, atmosphere, fig)  # perform calculations, move onto the next time step
