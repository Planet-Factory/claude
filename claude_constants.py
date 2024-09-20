import numpy as np

STEFAN_BOLTZMANN = 5.67E-8			# (Watts per metre**2 per Kelvin**4)
SPEC_HC_DRY_AIR = 1E3 				# specific heat capacity of dry air (J/kg)
SPEC_GAS_CONST = 287.0				# specific gas constant for dry air (J/kg K)

###

DAY = 60*60*24						# length of day on planet (seconds)
YEAR = DAY*365.25					# length of year on planet (seconds)
ANGULAR_SPEED = 2*np.pi/DAY			# angular speed of planet (inverse seconds)

###

# incoming short wave radiation (watts per square metre)
LUMINOSITY = 1000.0
PLANETARY_RADIUS = 6.4E6 			# radius of planet (metres)
GROUND_HEAT_CAPACITY = 1e5
AIR_HEAT_CAPACITY = 1e4
PLANETARY_ALBEDO = 0.3

###

DT = 60.0*14.0						# time step (seconds)
