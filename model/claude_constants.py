import numpy as np

STEFAN_BOLTZMANN = 5.67E-8			# (Watts per metre**2 per Kelvin**4)
SPEC_HC_DRY_AIR = 1E3 				# specific heat capacity of dry air (J/kg)
SPEC_GAS_CONST = 287.0				# specific gas constant for dry air (J/kg K)
GRAVITY = 9.81						# acceleration due to gravity (m s^-2)

###

DAY = 60*60*24						# length of day on planet, sunrise to sunrise (seconds)
EARTH_DAY = 60*60*24				# for timescales below, which don't change with the planet
SEASONS = 'sinusoidal'             # or 'circular' for orbital declination and a local snow calendar
YEAR = DAY*365.25					# length of year on planet (seconds)
AXIAL_TILT = 23.5					# tilt of the planet's axis (degrees): gives seasons
ANGULAR_SPEED = 2*np.pi/DAY			# angular speed of planet (inverse seconds)

###

# sunlight arriving at the planet, where the sun is overhead (W/m^2): Earth's
# 'solar constant'. With ALBEDO 0.3 the planet absorbs 238 W/m^2 on average,
# as Earth does (CERES satellite measurements)
LUMINOSITY = 1361.0
ALBEDO = 0.3                        # fraction of sunlight reflected (each pixel starts with this)
# the albedo of the ground and sea under a clear sky, used instead of ALBEDO
# (which also stands for the clouds) when the model has clouds of its own
# (see moisture.py). Earth's is ~0.13-0.15 (including the sky's own
# scattering, ~0.05; the sea alone reflects ~0.06, land ~0.2)
SURFACE_ALBEDO = 0.13

# the planet's greenhouse effect: how opaque its air is to longwave (heat)
# radiation, its 'optical depth' (see thermodynamics.update_optical_depth and
# RADIATION_ASSESSMENT.md). GREENHOUSE_SCHEME is how it is worked out:
#   'fixed': set by the planet's settings, OPTICAL_DEPTH_EQUATOR and
#       OPTICAL_DEPTH_POLE (below), whatever the air holds. For another planet
#       they have to be chosen to suit it. Until 18 Nov 2026 the default; but
#       a dry column can't radiate more than a moist one at its latitude, so
#       the subtropical deserts gained energy and the air rose over them, and
#       the water cycle ran ~25% too strong (DYNAMICS_ASSESSMENT.md, section 32).
#   'computed' (the default): from the gases in the air, with nothing to calibrate for each
#       planet: the well-mixed gases (carbon dioxide, methane...), the same
#       everywhere, GREENHOUSE_GASES (how much of them, as a multiple of
#       Earth's) x WELL_MIXED_OPTICAL_DEPTH; plus water vapour, from the water
#       in the air (see VAPOUR_PROFILE). So a dry planet has only the first;
#       a warmer, moister one a stronger greenhouse effect (the water vapour
#       feedback); and it follows the water from latitude to latitude.
GREENHOUSE_SCHEME = 'computed'
GREENHOUSE_GASES = 1.06    # Earth's, calibrated with snow on land and convective momentum transport (DYNAMICS_ASSESSMENT.md, sections 41-42)
# the well-mixed gases' optical depth on Earth, spread evenly through the
# air (linear in sigma): Byrne and O'Gorman's (2013) a (0.8678, which holds
# in ~70 W/m^2 of Earth's greenhouse effect), x 1.25, which with
# COLUMN_VAPOUR_OPTICAL_DEPTH 2.5 and each column's own water gives the
# climate the fixed greenhouse effect had (2 m air ~13.6 C at 2400 points;
# DYNAMICS_ASSESSMENT.md, section 32). (GREENHOUSE_GASES ~1.06 holds in ~3.7
# W/m^2 more: about doubled carbon dioxide. VAPOUR_PROFILE 'layers' was
# tuned with 0.8678)
WELL_MIXED_OPTICAL_DEPTH = 1.0848
# water vapour's part (with 'computed'). VAPOUR_PROFILE 'column' (the
# default): its total optical depth from the water in the column, W (kg/m^2,
# i.e. mm), COLUMN_VAPOUR_OPTICAL_DEPTH (W / COLUMN_VAPOUR_REFERENCE)^
# COLUMN_VAPOUR_EXPONENT, spread through the column in the shape of the
# fixed greenhouse effect (mostly low down, where the water is: Frierson et
# al. 2006), with W
#   - each pixel's own (VAPOUR_GREENHOUSE_ZONAL 0, the default), or the mean
#     around the line of latitude (1: in bands, interpolated smoothly; in
#     between, a blend). Each pixel's own lets a dry desert column radiate
#     more than a moist one, and scored ~2 points better than the fixed
#     greenhouse effect (the mean around the latitude only matched it;
#     DYNAMICS_ASSESSMENT.md, section 32). In October 2026, on older
#     defaults and with the weaker strengths below, it ran away (a dry patch
#     held in little heat, cooled, convected less, rained less and dried
#     further: the Amazon turned to desert); on the current defaults, over
#     two years at 2400 points, it doesn't;
#   - averaged over VAPOUR_GREENHOUSE_DAYS (a year: the mean of the run so
#     far until then), as following the water through the seasons made each
#     continent's dry winter colder and drier still (the seasons ~6 C too
#     strong over land), while a year's mean follows the planet's climate as
#     it settles, or changes.
# Fitted (with the well-mixed gases' part) to the fixed greenhouse effect
# that best matches Earth, 6 and 1.5, over columns from polar to tropical
# (1.47 and 1.09; colder than ~-3 C the well-mixed gases alone are enough),
# then strengthened so that the climate it settles into has the fixed one's
# temperature: 1.8 with the mean around the latitude (the water vapour
# feedback: 1.47 settled ~4 C colder, 1.7 ~1 C); 2.5 (with the well-mixed
# gases x 1.25) with each pixel's own, on the defaults of November 2026
# (with 1.8, the dry deserts and subtropics let out ~20 W/m^2 more).
# Or VAPOUR_PROFILE 'layers': each layer's own optical depth, from its
# humidity q, as in Byrne and O'Gorman (2013): VAPOUR_OPTICAL_DEPTH q0
# (q / q0)^VAPOUR_EXPONENT per unit sigma (q0 = VAPOUR_REFERENCE_HUMIDITY;
# they used exponent 1 and 1997.9, which ran away to 27 C here; 0.5, the
# square-root growth of saturated absorption lines, and 320 give Earth's
# temperature, but the seasons too strong and the biomes much less accurate)
VAPOUR_PROFILE = 'column'
COLUMN_VAPOUR_OPTICAL_DEPTH = 2.5
COLUMN_VAPOUR_REFERENCE = 25.0
COLUMN_VAPOUR_EXPONENT = 1.09
VAPOUR_GREENHOUSE_ZONAL = 0.0
VAPOUR_GREENHOUSE_DAYS = 365.0
VAPOUR_OPTICAL_DEPTH = 320.0
VAPOUR_EXPONENT = 0.5
VAPOUR_REFERENCE_HUMIDITY = 0.01
# clouds (with 'computed' and the model's own clouds): a cloud this
# optically thick to longwave radiation fills the part of each layer that is
# cloud, so the layer passes 1 - cloud_fraction (1 - exp(-CLOUD_LONGWAVE_DEPTH))
# of the radiation its gases would. 0 (the default): none (tested: even 0.3
# warmed Earth by ~7 C, with the water vapour feedback)
CLOUD_LONGWAVE_DEPTH = 0.0
# only the clouds in layers above this sigma hold in longwave radiation
# (1, the default: all of them). Below ~0.5, as a cloud's top is about as
# warm as the ground, it changes the OLR little but adds to the downward
# longwave: so 0.5 gives high clouds their greenhouse effect (and its
# change as they move) without warming the ground under the low clouds of
# the storm tracks and the poles (which melts the sea ice)
CLOUD_LONGWAVE_HIGHEST_SIGMA = 1.0

# longwave radiation in one band (1: grey, all of it as opaque as the
# greenhouse effect above) or two (2): an 'atmospheric window' (on Earth
# ~8-12 micrometres) carrying WINDOW_FRACTION of what each layer and the
# ground emit, through which the clear, dry air is nearly transparent, and
# the rest, as opaque as the greenhouse effect above times
# OPAQUE_DEPTH_SCALE (more than 1, to keep the planet as warm with part of
# its radiation escaping through the window). In the window:
#   - the well-mixed gases, WINDOW_GAS_DEPTH x GREENHOUSE_GASES, evenly
#     through the air (ozone and the edges of carbon dioxide's band);
#   - water vapour's 'continuum', growing with the square of the humidity
#     (WINDOW_VAPOUR_DEPTH (q / VAPOUR_REFERENCE_HUMIDITY)^2 per unit sigma,
#     q the mean around the line of latitude at that height, as for the
#     greenhouse effect above): ~1 in the moist tropics, ~0.1 at mid
#     latitudes, almost none at the poles;
#   - clouds (with the model's own clouds), as opaque as
#     CLOUD_LONGWAVE_DEPTH, in both bands: so cloudy nights are warmer, and
#     high cloud holds in heat.
# With one band, the surface can hardly lose heat by radiation (the air
# just above it is nearly as warm, and opaque), so it loses it by
# evaporation instead: the water cycle ran at ~1.7 times Earth's (rain 4.8
# mm/day, against ~2.7), with convection almost everywhere, moist
# subtropics and a weak Hadley circulation (SURFACE_PRESSURE_OPTIONS.md)
LONGWAVE_BANDS = 1
WINDOW_FRACTION = 0.25
WINDOW_GAS_DEPTH = 0.1
WINDOW_VAPOUR_DEPTH = 2.5
OPAQUE_DEPTH_SCALE = 1.0
# ...or three (LONGWAVE_BANDS = 3), each from the gases in the air, with
# nothing fixed for the planet: the window (WINDOW_FRACTION of each layer's
# emission; as above, but with each layer's own humidity); carbon dioxide's
# band (CO2_BAND_FRACTION), well mixed, its optical depth CO2_BAND_DEPTH x
# GREENHOUSE_GASES^(1/2) at the ground, falling linearly with pressure (so
# even the stratosphere's thin air is opaque enough in it to radiate, and
# cool: the cold tropopause, and a higher one at mid latitudes, that grey
# radiation cannot give); and water vapour's bands (the rest), from each
# layer's own water, VAPOUR_BAND_ABSORPTION (m^2 per kg of water) x its
# mass of water x (its pressure / 1000 hPa) (pressure broadening): so dry
# air (as in the sinking air of the subtropics) holds in less heat, and
# radiates more of the ground's away, cooling, as on Earth (with one band,
# following the local humidity ran away: a dry patch cooled, sank, dried
# further; with the other bands holding the rest, it cannot). Clouds add to
# all three (CLOUD_LONGWAVE_DEPTH), thinner where cold (COLD_CLOUDS_THINNER).
# (The fraction of each body's emission in each band is fixed, as for
# Earth's temperatures)
CO2_BAND_FRACTION = 0.2
CO2_BAND_DEPTH = 4.0
# how carbon dioxide's band deepens with the gases (GREENHOUSE_GASES^this):
# 0.5 gave doubled gases a forcing of ~6.6 W/m^2 (Earth's for doubled carbon
# dioxide: ~3.7, as the band's centre is already saturated and only its
# edges widen, ~logarithmically); ~0.28 gives Earth's
CO2_BAND_GAS_EXPONENT = 0.5
VAPOUR_BAND_ABSORPTION = 0.3
# ...and water vapour's strong bands (its far-infrared rotational band):
# VAPOUR_STRONG_FRACTION of the emission, absorbing VAPOUR_STRONG_ABSORPTION
# m^2 per kg of water (also broadened by pressure), so opaque even with the
# little water high in the troposphere, which radiates in it to space and
# cools (~1-2 K/day, as on Earth; a single weaker vapour band left the upper
# troposphere hardly cooling). The weaker band (VAPOUR_BAND_ABSORPTION) has
# what is left (1 - the window, carbon dioxide's and this): where the air is
# dry it opens, and the ground and lower air cool through it
VAPOUR_STRONG_FRACTION = 0.25
VAPOUR_STRONG_ABSORPTION = 20.0
# how both water vapour bands' optical depth grows with the water above
# (broadened by pressure): absorption x path^VAPOUR_BAND_EXPONENT, the path
# from the top down (kg/m^2). 1: in proportion (each layer adding its own);
# 0.5: as the square root, as a band's mean absorption grows once its
# strongest lines are saturated (the 'curve of growth'). In proportion, the
# water vapour feedback was far too strong: halving carbon dioxide's band
# cooled Earth by ~14 C (Earth: ~3 for halved carbon dioxide)
VAPOUR_BAND_EXPONENT = 1.0
# with one band (grey), a share of each body's emission can instead be in a
# band of water vapour's own (VAPOUR_BAND_SHARE; 0: off), its opacity from
# each layer's water as water vapour's bands above (VAPOUR_BAND_ABSORPTION,
# VAPOUR_BAND_EXPONENT), the rest grey (its optical depth x
# VAPOUR_BAND_GREY_SCALE, so the greenhouse effect can be kept as it was).
# Water vapour thins out with height, and where the water above becomes too
# little to hold it in, its band radiates to space: that is what cools the
# real upper troposphere (~2 K/day), and with it the sinking that dries the
# air above the subtropics. A grey absorber, its opacity fixed whatever the
# air holds, can't do that: above the deserts it cooled the air at sigma
# 0.3 by only ~0.5 K/day, the air hardly sank there, and stayed as moist as
# the tropics' (DYNAMICS_ASSESSMENT.md, section 14). With the grey band
# holding the rest, a dry patch can't run away (as with only water vapour's).
# Clouds add to the vapour band (only) with CLOUD_LONGWAVE_DEPTH
VAPOUR_BAND_SHARE = 0.0
VAPOUR_BAND_GREY_SCALE = 1.0
# the bands' shares of each body's emission: fixed (False: WINDOW_FRACTION,
# CO2_BAND_FRACTION, VAPOUR_STRONG_FRACTION and the rest), or (True) from
# Planck's law at the body's own temperature, for the bands' wavenumbers
# (cm^-1, BAND_WAVENUMBERS): cold air emits more in the far infrared (water
# vapour's strong band: 30% at 200 K, 19% at 300 K), warm ground more in the
# window (14% at 200 K, 29% at 300 K). So a warmer surface sends more of its
# heat straight to space through the window, and the cold upper troposphere
# radiates more in water vapour's strong band: both damp the water vapour
# feedback, which with fixed shares was far too strong
PLANCK_BANDS = False
# the window's water vapour continuum weakens as the air warms (the
# self-continuum's coefficient falls as exp(WINDOW_CONTINUUM_TEMPERATURE (1/T
# - 1/288)), ~1800 K): with it, the continuum grows more slowly with warming
# than the square of the humidity alone, a weaker feedback. 0: off
WINDOW_CONTINUUM_TEMPERATURE = 0.0
BAND_WAVENUMBERS = {'window': [(800, 1250)], 'co2': [(550, 800)], 'strong': [(0, 350), (1400, 1800)]}
# clouds' longwave optical depth, with two or three bands, scaled by
# (q_sat / COLD_CLOUD_REFERENCE)^(1/2), at most 1, q_sat the saturation
# humidity of the cloud's layer: cold clouds hold little water, and are
# thin to heat radiation (polar clouds from the humidity alone, deep and
# extensive, otherwise held in so much heat that high-latitude winters
# were ~10 C too warm). 0: off
COLD_CLOUDS_THINNER = 0.0

# the fixed greenhouse effect (GREENHOUSE_SCHEME 'fixed'): the longwave optical depth of the whole
# atmosphere, at the equator and at the poles (in between it varies as
# sin^2(latitude), as in Frierson, Held and Zurita-Gotor (2006), where it
# stands for water vapour, which is concentrated in the warm tropics). Their
# values, 6 and 1.5, give an Earth-like climate for a dry planet. Earth with
# its water, as reflective as Earth (moisture.CLOUD_ALBEDO) and with ozone
# (moisture.OZONE_ABSORPTION), needs 7.5 and 1.9 (2 m air ~14.4 C;
# DYNAMICS_ASSESSMENT.md), the defaults (set by the settings, planet.greenhouse_*)
OPTICAL_DEPTH_EQUATOR = 7.5
OPTICAL_DEPTH_POLE = 1.9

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
# extra longwave optical depth in the stratosphere, above sigma
# STRATOSPHERE_SIGMA (spread evenly through its mass), with the 'fixed'
# greenhouse effect: the carbon dioxide there, which lets the stratosphere
# radiate away the sunlight its ozone absorbs (moisture.OZONE_ABSORPTION).
# Without it, the grey stratosphere is so nearly transparent that it can
# hardly cool, and with ozone's heating settled ~40 K too warm
STRATOSPHERE_OPTICAL_DEPTH = 0.0
STRATOSPHERE_SIGMA = 0.1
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
# times. C_D, the drag coefficient, is larger over rough land (hills,
# forests, the slopes of ice sheets) than over the sea. It holds back the
# cold air flowing down the slopes of the Antarctic ice sheet in winter:
# with the 1-day damping it reached ~100 m/s near the ground (observed:
# 20-30 m/s at most). 2.5E-3 (with the boundary layer, which mixes the drag
# up through the lowest kilometre or two); 5E-3 before it, which with the
# boundary layer weakened the northern westerlies too much
# (SURFACE_PRESSURE_OPTIONS.md, section 4)
DRAG_COEFFICIENT_LAND = 2.5E-3
DRAG_COEFFICIENT_SEA = 1.2E-3

# sensible heat flux from the ground into the lowest layer of air, from the
# bulk formula H = air density * cp * C_H * |wind| * (T_ground - T_air)
SURFACE_HEAT_TRANSFER_COEFF = 1E-3	# C_H, dimensionless
# ...over land (for heat and water: in proportion to each pixel's land),
# which is far rougher than the sea (forests, hills: a roughness length of
# ~0.1-1 m, against ~0.0001 m), and so exchanges heat and water with the
# air several times as readily: for the lowest layer, ~220 m up, Monin-
# Obukhov similarity gives ~3-4E-3 over land, ~0.8E-3 over the sea. 0: the
# same as over the sea (SURFACE_HEAT_TRANSFER_COEFF). With the sea's over
# land, the ground got ~7-10 K hotter than the air above it by day (on
# Earth, over forests, ~1-2 K), and radiated the heat away rather than
# handing it to the air (DYNAMICS_ASSESSMENT.md)
SURFACE_HEAT_TRANSFER_COEFF_LAND = 0.0
SURFACE_MIN_WIND_SPEED = 1.0		# minimum (gustiness) wind speed in the formula (ms^-1)
# ...and how it depends on how stable the air just above the ground is
# (SURFACE_STABILITY): by day, ground warmer than the air above it stirs it
# (convection), and the exchange is stronger; on still, clear nights, air
# colder near the ground than above it hardly mixes, and the ground (and the
# air just above it) cools on its own. C_H is multiplied by f(Ri), with Ri the
# bulk Richardson number between the ground and the lowest layer,
# g z (theta_air - T_ground) / (T U^2): stable (Ri > 0) f = 1 / (1 + 10 Ri),
# a 'long tail' (as in ECMWF's model), so that the polar night doesn't cut the
# ground off entirely; unstable f = 1 + 15 |Ri| / (1 + 10 sqrt(|Ri|)) (Louis
# 1979). The same factor applies to evaporation. False (the default): C_H as
# it is. (Tested on Earth, October 2026: it halved the gap between the ground
# and the air, but made the seasons over land ~1-2 C too strong and the biomes
# ~2-3 points less accurate, and added nothing to the 2 m air's daily cycle:
# better with a boundary-layer scheme that mixes the heat upwards)
SURFACE_STABILITY = False
STABLE_RICHARDSON_FACTOR = 10.0
# the roughness lengths for heat over land and sea (m): for the 2 m
# temperature (thermodynamics.air_temp_2m), interpolated between the ground and
# the lowest layer by Monin-Obukhov similarity
ROUGHNESS_HEAT_LAND = 0.01
ROUGHNESS_HEAT_SEA = 1E-4

# heat capacity of the ground, per unit area: how much heat it takes to warm
# the layer of ground that heats up and cools down each day by 1 K. 1E6 is
# typical of land (about 0.5 m of soil), giving a daily swing in ground
# temperature of ~10 K in the tropics. (1E5 gave swings of ~60 K and midday
# temperatures of 350 K, which were useful for stress-testing the model.)
# Each pixel has its own value (pixel.ground_heat_capacity), set from how
# much of it is land (see grid.set_terrain).
GROUND_HEAT_CAPACITY = 1E6			# (J m^-2 K^-1)
# ...or, with GROUND_LAYERS 2 (the default), the land's ground as two layers
# ('force-restore', Deardorff 1978, written so that it conserves energy): a
# thin surface layer that warms and cools each day, of heat capacity
# GROUND_DAILY_HEAT_CAPACITY, C1 (the thermal inertia of soil, ~1400 J m^-2
# K^-1 s^-1/2, times sqrt(day / 2 pi): the ~10 cm the daily cycle reaches),
# over a deep layer of 2 pi C1 (~1E6, as the single slab), heat flowing
# between them at omega C1 (T_surface - T_deep) (omega = 2 pi / day). The
# surface swings each day ~5 times as far as the single slab did (Earth's
# land: ~10-20 K), while the deep layer keeps the daily mean. 1: the single
# slab, GROUND_HEAT_CAPACITY. (The sea and sea ice are unchanged.)
GROUND_LAYERS = 2
GROUND_DAILY_HEAT_CAPACITY = 1.6E5	# (J m^-2 K^-1)
# the sea: a 50 m deep 'mixed layer' of water (4.2E6 J m^-3 K^-1 x 50 m), which
# warms and cools much more slowly than land (taking ~1 year to settle).
# Pixels that are partly sea have heat capacity in proportion
SEA_HEAT_CAPACITY = 2E8			# (J m^-2 K^-1)
# during the spin-up (on its cheaper grid), the sea is this much shallower,
# so that it settles to the planet's climate within weeks rather than years
# (it starts at the same temperature as the ground; the full depth takes
# over on the full grid)
SPIN_UP_SEA_FRACTION = 0.1
# seasons during the spin-up (while the sea is shallower). Without them (False)
# the spin-up settles towards the yearly-mean climate, the same in both
# hemispheres, and the seasons start when the full grid takes over. With them,
# the shallow sea swings far through the year (at 45-75 degrees from ~+30 to
# ~-45 C), and at the switch to the full grid (at the northern spring
# equinox, after a whole year) the north is frozen and the south warm: the
# ice's albedo can hold that difference for years (RADIATION_ASSESSMENT.md)
SPIN_UP_SEASONS = False

# sponge layer: winds are also damped above sigma = SPONGE_BOTTOM, increasing
# linearly to a timescale of SPONGE_TIMESCALE at the model lid. Without it,
# spurious winds build up just below the (rigid) lid
SPONGE_TIMESCALE = EARTH_DAY		# damping timescale at the lid (seconds)
SPONGE_BOTTOM = 0.2					# bottom of the sponge layer (sigma)

# hyperviscosity: damps grid-scale noise in the winds (del^4 diffusion; see
# trisk.build_hyperviscosity). The finest scale the grid can represent is
# damped on HYPERVISCOSITY_TIMESCALE where pixels are
# HYPERVISCOSITY_REFERENCE_SPACING apart, and in proportion to the local
# spacing elsewhere (twice as fast where pixels are half as far apart).
# Larger scales are damped much more slowly (time ~ wavelength^4). With 0.1
# days (what the earlier 'rbf' wind scheme needed), weather systems at 1200
# pixels were damped within ~1 day, and in the Held and Suarez (1994) test
# their eddies were 3-5x too weak, with no eddy-driven jets and a spurious
# westerly wind over the equator. With 1 day the test matches Held and
# Suarez: jets near 45 degrees, surface westerlies at 35-65 degrees and trade
# winds, with the grid-scale roughness of the winds only ~40% higher. 3 days
# (the default, with the boundary layer) is also stable, a little rougher,
# and gives Earth stronger weather systems and the best climates
# (SURFACE_PRESSURE_OPTIONS.md, section 4)
HYPERVISCOSITY_TIMESCALE = 3.0*EARTH_DAY	# (seconds)
HYPERVISCOSITY_REFERENCE_SPACING = 1.85E6	# (metres)

###

# the longest timestep (seconds). Each grid uses this, or a shorter timestep
# if its pixels are too close together for this to be stable (see
# build_atmosphere and atmosphere.dt)
DT = 60.0*17
