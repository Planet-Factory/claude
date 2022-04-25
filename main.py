import math
import construct_atmosphere as cs
import simulation as simulation
from claude_constants import *


atmosphere = cs.build_atmosphere(2500)

sun_lon = 0
time = 0

while True:

    print('TIME: ', str(round(time/DAY, 2)).zfill(2), "days")

    sun_lon, time = simulation.run(sun_lon, time, atmosphere)
