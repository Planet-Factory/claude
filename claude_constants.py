import numpy as np


STEFAN_BOLTZMANN = 5.67E-8			# (Watts per metre**2 per Kelvin**4)

###

DAY = 60*60*24						# length of day on planet (seconds)
YEAR = DAY*365.25					# length of year on planet (seconds)
ANGULAR_SPEED = 2*np.pi/DAY			# angular speed of planet (inverse seconds)

###

LUMINOSITY = 1370					# (watts per square metre)
PLANETARY_RADIUS = 6.4E6 			# radius of planet (metres)

###

DT = 60*14							# time step (seconds)
