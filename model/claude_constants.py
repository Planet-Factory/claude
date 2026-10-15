import numpy as np

STEFAN_BOLTZMANN = 5.67E-8			# (Watts per metre**2 per Kelvin**4)
SPEC_HC_DRY_AIR = 1E3 				# specific heat capacity of dry air (J/kg)
SPEC_GAS_CONST = 287.0				# specific gas constant for dry air (J/kg K)
GRAVITY = 9.81						# acceleration due to gravity (m s^-2)

###

DAY = 60*60*24						# length of day on planet, sunrise to sunrise (seconds)
EARTH_DAY = 60*60*24				# for timescales below, which don't change with the planet
YEAR = DAY*365.25					# length of year on planet (seconds)
AXIAL_TILT = 23.5					# tilt of the planet's axis (degrees): gives seasons
ANGULAR_SPEED = 2*np.pi/DAY			# angular speed of planet (inverse seconds)

###

# sunlight arriving at the planet, where the sun is overhead (W/m^2): Earth's
# 'solar constant'. With ALBEDO 0.3 the planet absorbs 238 W/m^2 on average,
# as Earth does (CERES satellite measurements)
LUMINOSITY = 1361.0
ALBEDO = 0.3                        # fraction of sunlight reflected (each pixel starts with this)

# the planet's greenhouse effect: the longwave optical depth of the whole
# atmosphere, at the equator and at the poles (in between it varies as
# sin^2(latitude), as in Frierson, Held and Zurita-Gotor (2006), where it
# stands for water vapour, which is concentrated in the warm tropics). Their
# values, 6 and 1.5, give an Earth-like climate: a global-mean surface air
# temperature of 288 K, ~300 K at the equator and ~250 K at the poles
OPTICAL_DEPTH_EQUATOR = 6.0
OPTICAL_DEPTH_POLE = 1.5

# the mean sea-level pressure of the planet's atmosphere (Pa): the surface
# pressure where the ground is at sea level (height 0). Where the ground is
# higher, the surface pressure starts lower, by the hydrostatic equation
# (see grid.set_terrain); on a flat planet every pixel starts with it, and it
# sets the amount of air (per square metre, ps / g).
SURFACE_PRESSURE = 101300.0
# The optical depths above are for an atmosphere with this surface pressure
# (Earth's). A thicker atmosphere absorbs more: the amount of absorbing gas
# grows with the surface pressure, and so does the absorption by each
# molecule (pressure broadening), so the optical depth is scaled by
# (surface pressure / GREENHOUSE_REFERENCE_PRESSURE)^GREENHOUSE_PRESSURE_EXPONENT,
# with the surface pressure of each pixel: thinner air over mountains has a
# weaker greenhouse effect
GREENHOUSE_REFERENCE_PRESSURE = 101300.0
GREENHOUSE_PRESSURE_EXPONENT = 2.0
GREENHOUSE_LOCAL_PRESSURE = True    # (testing: scale by each pixel's pressure, or only the planet's)

# fraction of the longwave optical depth that varies linearly with sigma
# (the rest varies as sigma^4), as in Frierson, Held and Zurita-Gotor (2006).
# The linear part gives the stratosphere enough optical depth to reach
# radiative equilibrium in months rather than decades
OPTICAL_DEPTH_LINEAR_FRACTION = 0.1
PLANETARY_RADIUS = 6.4E6 			# radius of planet (metres)

###

# surface friction (Held and Suarez, 1994): winds are damped below sigma =
# FRICTION_TOP, increasing linearly to a timescale of FRICTION_TIMESCALE at
# the ground, with no friction above
FRICTION_TIMESCALE = EARTH_DAY		# damping timescale at the ground (seconds), over land
# over the sea, which is smoother (its drag coefficient is ~1/2 to 1/3 that
# of land); where a pixel is partly sea, the damping rate is in proportion
FRICTION_TIMESCALE_SEA = 2.5*EARTH_DAY
FRICTION_TOP = 0.7					# top of the frictional boundary layer (sigma)
# ...or (see dynamics.SURFACE_DRAG) the drag of the surface on the air from
# the bulk formula: a stress rho C_D |v| v, with v the wind in the lowest
# layer, taken from the air below FRICTION_TOP in the same shape (most at the
# ground). So strong winds are slowed much more than weak ones: over land, a
# 10 m/s wind ~3 times as fast as by the 1-day damping, an 80 m/s wind ~25
# times. C_D, the drag coefficient, is larger over rough land (5E-3: hills,
# forests, the slopes of ice sheets) than over the sea. It holds back the
# cold air flowing down the slopes of the Antarctic ice sheet in winter:
# with the 1-day damping it reached ~100 m/s near the ground (observed:
# 20-30 m/s at most)
DRAG_COEFFICIENT_LAND = 5E-3
DRAG_COEFFICIENT_SEA = 1.2E-3

# sensible heat flux from the ground into the lowest layer of air, from the
# bulk formula H = air density * cp * C_H * |wind| * (T_ground - T_air)
SURFACE_HEAT_TRANSFER_COEFF = 1E-3	# C_H, dimensionless
SURFACE_MIN_WIND_SPEED = 1.0		# minimum (gustiness) wind speed in the formula (ms^-1)

# heat capacity of the ground, per unit area: how much heat it takes to warm
# the layer of ground that heats up and cools down each day by 1 K. 1E6 is
# typical of land (about 0.5 m of soil), giving a daily swing in ground
# temperature of ~10 K in the tropics. (1E5 gave swings of ~60 K and midday
# temperatures of 350 K, which were useful for stress-testing the model.)
# Each pixel has its own value (pixel.ground_heat_capacity), set from how
# much of it is land (see grid.set_terrain).
GROUND_HEAT_CAPACITY = 1E6			# (J m^-2 K^-1)
# the sea: a 50 m deep 'mixed layer' of water (4.2E6 J m^-3 K^-1 x 50 m), which
# warms and cools much more slowly than land (taking ~1 year to settle).
# Pixels that are partly sea have heat capacity in proportion
SEA_HEAT_CAPACITY = 2E8			# (J m^-2 K^-1)
# during the spin-up (on its cheaper grid), the sea is this much shallower,
# so that it settles to the planet's climate within weeks rather than years
# (it starts at the same temperature as the ground; the full depth takes
# over on the full grid)
SPIN_UP_SEA_FRACTION = 0.1

# sponge layer: winds are also damped above sigma = SPONGE_BOTTOM, increasing
# linearly to a timescale of SPONGE_TIMESCALE at the model lid. Without it,
# spurious winds build up just below the (rigid) lid
SPONGE_TIMESCALE = EARTH_DAY		# damping timescale at the lid (seconds)
SPONGE_BOTTOM = 0.2					# bottom of the sponge layer (sigma)

# hyperviscosity: damps grid-scale noise in the winds (del^4 diffusion). The
# finest scale the grid can represent is damped on HYPERVISCOSITY_TIMESCALE
# where pixels are HYPERVISCOSITY_REFERENCE_SPACING apart, and in proportion
# to the local spacing elsewhere (twice as fast where pixels are half as far
# apart), because the spurious growth it must outpace scales as wind speed /
# spacing. Larger scales are damped much more slowly (time ~ wavelength^4).
# 0.1 days at ~1850 km (150 pixels) keeps the model stable for winds up to
# ~60 m/s (weaker values blew up within 40 days). This is for the 'rbf'
# momentum scheme, whose stencils make grid-scale noise grow.
HYPERVISCOSITY_TIMESCALE = 0.1*EARTH_DAY	# (seconds)
# The same for the 'trisk' scheme, which has no such growth and needs much
# less: with 0.1 days, weather systems at 1200 pixels were damped within ~1
# day, and in the Held and Suarez (1994) test their eddies were 3-5x too weak,
# with no eddy-driven jets and a spurious westerly wind over the equator. With
# 1 day the test matches Held and Suarez: jets near 45 degrees, surface
# westerlies at 35-65 degrees and trade winds, with the grid-scale roughness
# of the winds only ~40% higher (3 days was also stable, but rougher)
TRISK_HYPERVISCOSITY_TIMESCALE = 1.0*EARTH_DAY	# (seconds)
HYPERVISCOSITY_REFERENCE_SPACING = 1.85E6	# (metres)

###

# the longest timestep (seconds). Each grid uses this, or a shorter timestep
# if its pixels are too close together for this to be stable (see
# build_atmosphere and atmosphere.dt)
DT = 60.0*17
