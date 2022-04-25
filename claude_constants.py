import numpy as np


STEFAN_BOLTZMANN = 5.67E-8			# (Watts per m**2 per Kelvin**4)

###

DAY = 60*60*24						# length of day on planet (s)
YEAR = DAY*365.25					# length of year on planet (s)
ANGULAR_SPEED = 2*np.pi/DAY			# angular speed of planet (inverse s)

###

LUMINOSITY = 1370					# (watts per square metre)

###

DT = 60*14							# time step (s)
