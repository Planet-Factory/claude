import math
import construct_atmosphere as cs
import simulation as simulation
from claude_constants import *
from claude_plotting import *

atmosphere = cs.build_atmosphere(20)                               # initialise atmosphere, create points at initial temperatures

visualise_pixels(atmosphere)

sun_lon = 0                                                         # where the sun is initially overhead
time = 0                                                            # start the clock

while True:

    print('TIME: ', str(round(time / DAY, 2)).zfill(2), "days")     # output how far we are into the simulation

    sun_lon, time = simulation.run(sun_lon, time, atmosphere)       # perform calculations, move onto the next time step
