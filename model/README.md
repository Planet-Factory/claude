# CLimate Analysis using Digital Estimations (CLAuDE)

This folder relates to a project to model the climates of hypothetical planets, which could be Earth with slightly different parameters or entirely alien worlds.

The tool which we'll use to accomplish this is CLimate Analysis using Digital Estimations (CLAuDE), an intuitive, simplistic model of atmospheric dynamics. For simplicity this is usually written as CLAUDE.

**The purpose of CLAuDE is to be:**

- versatile, such that users customise which modules of code will be used in a given simulation
- a teaching tool, both for programming and climate physics
- accessible, designed to run even on basic machines with appropriate parameters
- understandable, such that users can clearly see a key dynamic/equation (e.g. acceleration of air parcels) in a single function

**Objectives**

- Modular, so users can customise the complexity of the model and write their own modules.
- To answer questions through YouTube videos about hypothetical planets, that would use the output of CLAuDE

Beyond these goals, we hope that it can become a useful resource for teachers and students discussing climate and atmospheric dynamics.

It is because of both of these goals that the project is written in python, which is perhaps the most accessible language even if it is not the fastest.

## Running it

Python 3.11 or later, with the packages in requirements.txt (pip install -r requirements.txt). Tested with Python 3.11 (numpy 1.24, scipy 1.10, matplotlib 3.7) and Python 3.14 (numpy 2.5, scipy 1.18, matplotlib 3.11).

Everything about a run - the grid, how long to run, a spin-up at lower resolution, what to save and plot, which physics to switch on, and the planet - is set in a settings file. settings.toml explains each setting.

- python main.py: run with the settings in settings.toml (150 pixels for 120 days, with a live zonal-mean plot).
- python main.py examples/weather_1200.toml: run with another settings file (see the examples folder).
- python main.py --gui: the same, but showing the settings in a window first, where they can be changed, and running in the window.
- python check_model.py: checks of the physics against exact answers (about 30 seconds).
- python regression_test.py: checks that the model's results haven't changed (about 15 seconds).

## Guide to the existing files

- advection.py: horizontal and vertical advection of properties such as air temperature (and the flow of air through each Pixel's Boundaries, for the continuity equation).
- claude_constants.py: a file containing some physical constants, including some (e.g. planetary_radius, luminosity) which could be varied over different runs to simulate different planets.
- claude_plotting.py: various plotting functions, both to display data in real-time, and for diagnostic purposes.
- common_functions.py: simple functions used in calculations elsewhere, such as converting from polar to cartesian coordinates
- construct_atmosphere.py: kept so that existing scripts that use construct_atmosphere.build_atmosphere() still work; it re-exports the contents of grid.py.
- convection.py: dry convective adjustment.
- check_model.py: automatic checks of the physics against exact answers (hydrostatic balance, energy budget, an atmosphere at rest stays at rest, convective adjustment, conservation of mass, advection, curvature terms, saving and loading, changing resolution). Run it after changing the physics.
- dynamics.py: hydrostatic balance (geopotential), the continuity equation (vertical velocity and surface pressure), and the horizontal winds.
- examples/: example settings files (mid-latitude weather at 1200 pixels, a spin-up into 2400 pixels, a faster-spinning planet).
- fibonacci_spiral.py: a function which takes in a number, and outputs the locations of that number of points evenly distributed on a sphere (via a Fibonacci spiral).
- gradient_operators.py: builds, once at startup, the matrices used to calculate horizontal gradients and to interpolate between Pixels and Boundaries (see "Horizontal gradients" below).
- grid.py: definitions of the Atmosphere, Pixel, and Boundary classes (and Fields, where their variables are stored), and the function build_atmosphere() that constructs the grid and initiates the simulation.
- gui.py: the graphical interface (python main.py --gui): a window showing the run settings, then one that runs the model with a live plot, with buttons to run, pause, step forwards and back, and save the state.
- main.py: the program to run: reads a settings file and runs the model (see Running it, above).
- model_run.py: ModelRun, a whole run as set up in a settings file: builds the grid (or loads a saved state), steps the model forward, switches from the spin-up grid to the full grid, and saves the state regularly. Used by main.py and gui.py.
- regression_test.py, regression_baseline.npz: a 10-day run whose results are compared with a saved baseline, to catch any unintended change to the model's results.
- regrid.py: moving a model state onto a different grid (more or fewer pixels and/or layers), e.g. after a spin-up at low resolution.
- run_settings.py: reading (and writing) settings files, and the default settings.
- saving.py: saving the model state to a file and loading it again, so a run can be carried on later.
- settings.toml: the settings for a run, with an explanation of each.
- simulation.py: contains the basic functions governing the simulation, including run(), which moves the model forward one timestep.
- standard_atmosphere.txt: global reference for Earth's atmosphere of three variables at specified heights (in km). These variables are, in order: temperature (in Kelvin), density (in kg/m^3), and pressure (in Pa).
- thermodynamics.py: the temperature equation - radiation, heating/cooling by compression/expansion of the air, and the sensible heat flux from the ground.

## How the code works

CLAUDE simulates the atmosphere of a perfectly spherical terrestrial planet. 

The surface of this planet is divided into an irregular grid, with each grid cell referred to as a Pixel. Each Pixel() object contains arrays of values of variables such as air temperature, density, and net mass flux at a list of vertical levels. 

All the physics is calculated for every Pixel (or Boundary) at once, by functions in thermodynamics.py, dynamics.py, advection.py and convection.py (e.g. thermodynamics.update_temp(atmosphere, sun_lon), dynamics.update_winds(atmosphere)), called in order by simulation.run(), working on arrays with one row per Pixel (or Boundary) and one column per layer. These arrays are held in atmosphere.pixel_fields and atmosphere.boundary_fields (see the Fields class), and each Pixel and Boundary's own attributes (e.g. pixel.air_temp, pixel.ground_temp, boundary.wind_u) read and write its row of them, so values can still be looked at or changed one Pixel at a time.

The atmosphere above each Pixel is divided into layers, evenly spaced in sigma coordinates, i.e. the value of the coordinate is the fraction of atmospheric depth (pressure / surface pressure) at that altitude. E.g. sigma=1 is ground level, and sigma=0 is the top of the atmosphere. CLAuDE uses a Lorenz grid (see section 22.2 of Satoh (2014), and vertical_grid() in grid.py): temperature and horizontal winds are held at the middle of each layer (Atmosphere.levels), while vertical velocity (sigma_dot) is held on the interfaces between layers (Atmosphere.interfaces), including the ground and the top, where it is zero. The number of layers is set by build_atmosphere(n, n_levels=...). The Atmosphere() object also holds lists of Pixels in the atmosphere, and 'master' lists of each variable (e.g. air temperature, geopotential) at each layer, to aid in plotting.

Vertical motion is calculated as sigma_dot, on the layer interfaces above each Pixel. Each Pixel also has an upward velocity in m/s (wind_w), but this is only a diagnostic for plotting: it is estimated from the zonal-mean overturning circulation (the mass streamfunction; see dynamics.update_overturning()), so it is the same at every longitude in a latitude band and is not used by the model's equations. Horizontal air velocity (wind_u and wind_v for zonal and meridional velocity respectively) are instead calculated at the midpoint of the interface between Pixels. These locations are referred to as Boundary() objects. Each Boundary is associated with its two neighbouring Pixels, and contains values of horizontal velocity in each layer.

The file fibonacci_spiral.py evenly distributes a set number of points around the planet (using the 'offset' form of the spiral, which avoids an irregular cluster of points at each end of the spiral that made the model unstable) such that the Pixels, bounded by the Boundary objects, form a Voronoi pattern. Extra points can be added with build_atmosphere(n, extra_points=[(longitude, colatitude), ...]), e.g. to increase the resolution around a key dynamical feature such as extreme orography; any original point very close to an extra point is removed, so that no two pixel centres end up much closer together than the extra points' own spacing.

### Physics specifics

- Radiation model
    - A grey radiation model based on Frierson, Held, and Zurita-Gotor, J. of the Atmos. Sci. (2006), with some modifications. See https://www.gfdl.noaa.gov/bibliography/related_files/dmwf0601.pdf
    - Calculated in thermodynamics.update_temp(): longwave fluxes are calculated on the layer interfaces (each layer transmits exp(-optical thickness) of the radiation passing through it and emits the rest as a black body), each layer is heated by the net flux into it, and the ground temperature is updated from incoming short wavelength radiation, the balance of long wavelength radiation at the surface, and the sensible heat flux.
    - The longwave optical depth is 4 at the ground and falls with height as a mix of sigma and sigma^4, with the linear fraction set by OPTICAL_DEPTH_LINEAR_FRACTION (0.1, as in the paper). Without the linear part (fraction 0) the stratosphere is almost transparent and takes decades to reach radiative equilibrium, so it stays close to its initial temperature.

- Surface sensible heat flux
    - Heat passes from the ground to the lowest layer of air according to the bulk formula H = air density * cp * C_H * |wind| * (T_ground - T_air), with C_H = SURFACE_HEAT_TRANSFER_COEFF and a minimum wind speed SURFACE_MIN_WIND_SPEED. It is solved implicitly, so it is stable for any timestep. Convective adjustment then carries the heat upward.

- Horizontal velocity calculation
    - Calculated for every Boundary and layer at once in dynamics.update_winds(), using equation 3.3.54 of Satoh (2014) and the Lagrangian derivative, including vertical advection of momentum.
    - Horizontal advection of momentum (dynamics.wind_advection()) treats the wind as a 3D vector: its x, y and z components are each advected, and the result is turned back into east and south components. This includes the 'curvature' terms (e.g. u v tan(latitude) / R), which arise because east and south point in different directions at different places on the sphere, without the tan(latitude) that becomes infinite at the poles. For a steadily rotating atmosphere in balance, leaving them out left an unbalanced force of ~5E-5 m/s^2 at every resolution; with them, the imbalance is 2.6E-6 at 150 pixels and falls to 4E-8 at 2400.
    - Surface friction follows Held and Suarez (1994): winds are damped only below sigma = 0.7 (FRICTION_TOP), with the damping rate increasing linearly to 1/day (FRICTION_TIMESCALE) at the ground. Above that there is no friction, so jets can form aloft.
    - A sponge layer damps winds above sigma = 0.2 (SPONGE_BOTTOM), increasing linearly to a 1-day timescale (SPONGE_TIMESCALE) at the top. Without it, a spurious wind grew slowly just below the rigid lid near the equator (to ~95 m/s after 80 days, and still growing).
    - Hyperviscosity (a del^4 diffusion of the wind, built in gradient_operators.hyperviscosity()) damps grid-scale noise, which would otherwise build up and blow up the model. It is applied to the wind as a 3D vector, so it behaves correctly across the poles.
    - It is built as H = L G L from a simple symmetric 'graph' Laplacian L (each boundary linked to its 8 nearest neighbours, with weight 1/(spacing_i spacing_j), where spacing is the local distance between pixels at each end of the link) and a diagonal matrix G of coefficients, and applied implicitly, wind_new = (I + DT H)^-1 wind. Because H is symmetric and positive semi-definite, this damps every pattern and amplifies none, for any timestep and however much the resolution varies. (An earlier version using the more accurate RBF-FD Laplacian, applied explicitly, was unstable on grids with varying resolution: it amplified some patterns and was too stiff for the timestep. Link weights of 1/distance^2 damped the ring where the resolution changes 8-14x harder than elsewhere, because a large cell's links to its small neighbours are short; with weights based on the local spacing it is within a factor of 2.)
    - Where the resolution changes, the gradient stencils are lopsided, and the weight each gives to the point itself (see below) is 10-25x larger than anywhere on a uniform grid. So each boundary's coefficient is also multiplied by its stencil's self-weight x spacing / SELF_WEIGHT_REFERENCE (0.8, just above the largest value on uniform grids) where that is more than 1: uniform grids are unaffected, and the extra damping goes exactly where the extra growth is. Without it (and with the spacing-weighted links), grids with a refined region blew up days to months after weather systems formed in the refined region; with it, they ran for 60-240 days. (Multiplying by the square of the ratio, i.e. much more damping there, also blew up.) Large jumps in resolution (e.g. 1850 km to 100 km pixels) can still produce brief, unphysical wind spikes (up to ~100 m/s for a day) at single boundaries in the transition ring; a more gradual change in resolution should avoid them.
    - Why it is needed: on a scattered grid, each RBF-FD gradient stencil gives a non-zero weight to the point itself, so the momentum advection term u.grad(u) contains a u^2 'self-advection' part, whose spurious growth rate is roughly (wind speed / pixel spacing). The finest scale is therefore damped at a rate proportional to 1/(local pixel spacing): on HYPERVISCOSITY_TIMESCALE (0.1 days) where pixels are HYPERVISCOSITY_REFERENCE_SPACING (1850 km, i.e. 150 pixels) apart, twice as fast where they are half as far apart. This keeps the model stable for winds up to about 60 m/s at any resolution, and also works with variable resolution. (A fixed timescale at all resolutions was stable at 150 pixels but blew up at 300.)

- Horizontal gradients
    - Because the grid never moves, every horizontal gradient (and every interpolation between Pixels and Boundaries) is a fixed linear map. gradient_operators.py builds these as matrices once, in build_atmosphere(), and each timestep applies them to whole fields with a matrix multiplication.
    - The default method is local RBF-FD: weights from a stencil of at least 25 nearby points, using r^3 radial basis functions plus polynomials up to cubic. Stencils are built from the grid itself: a point's immediate neighbours, then their neighbours, and so on (rather than simply the nearest points, which where the resolution changes all lie on the finer side, giving lopsided stencils that made the model unstable). The neighbours are placed on a flat map around each point that keeps their true distance and direction (azimuthal equidistant projection; a simple projection onto the tangent plane folds back on itself for stencils reaching more than 90 degrees, as they do on coarse grids, and gave 24% errors in gradients at 50 pixels). This is sparse, and gets more accurate as resolution increases. The original global linear interpolation ('global_linear') and a more accurate global cubic interpolation ('global_cubic', only practical for small grids) can be chosen with build_atmosphere(n, gradient_method=...).

- Mass, continuity and vertical velocity
    - In advection.calculate_advection() the flow of air through every Boundary in each layer is added up for the Pixels either side, giving the layer's divergence D and mass divergence G = div(ps v)/ps (the mass flux through a Boundary uses the surface pressure of the upwind Pixel, the same on both sides, so mass is conserved exactly).
    - dynamics.update_sigma_dot() then applies the continuity equation layer by layer (Satoh eq. 22.2.4): the rate of change of surface pressure is minus the sum of G over all layers, and sigma_dot on each interface is the running sum of (G + d(ln ps)/dt) from the ground up. Surface pressure, sigma_dot and the v.grad(ln ps) term are therefore all exactly consistent.
    - Hydrostatic balance (dynamics.update_geopotential()) integrates up through the interfaces, with each layer's geopotential a fraction alpha of the way through it (Simmons and Burridge, 1981).
    - The heating/cooling of air as it is compressed/expanded is kappa*T*omega/p, with omega/p from equation 3.3.60 (not the equivalent 3.3.61, whose divergence term responded to a grid-scale vertical 'zigzag' that made the model blow up). The sigma_dot/sigma part of omega/p is included in the vertical advection of potential temperature.

- Advection
    - Horizontal advection is calculated in advection.calculate_advection(), and vertical advection in advection.calculate_vertical_advection(); advection.apply_advection() then updates the property.
    - Horizontal advection is calculated from the value of the property carried across each Boundary by the air, which comes from the upwind Pixel (the one the air is coming from). By default (HORIZONTAL_ADVECTION_ORDER = 2 in simulation.py) this is the upwind Pixel's value extrapolated to the Boundary using its gradient (from the RBF-FD operators), limited to lie between the values in the two Pixels so that it cannot create new maxima or minima (advection.boundary_values()). This is the horizontal equivalent of the vertical scheme below. The original first-order upwind scheme (order 1: the upwind Pixel's own value) is much more diffusive: carrying a smooth blob once around the planet at 150 pixels (check 7 in check_model.py), 16% of its peak survives with order 1 and 70% with order 2. Less smearing keeps the equator-to-pole temperature contrast sharper, so the jet streams are stronger with order 2.
    - It is calculated in advective form, -v.grad(T); the flux form, -div(vT), includes a -T div(v) term that is not a tendency of temperature, and this made the model blow up. (Water vapour, when added, should be advected in a conservative flux form, with the same reconstruction of values at the Boundaries.)
    - Vertical advection (vertical_advection()) reconstructs the value at each interface from the layer the air is coming from, using that layer's slope limited by a van Leer limiter (a 'MUSCL' scheme). It is second-order accurate where profiles are smooth but never creates new maxima or minima (which would appear as spurious unstable layers). In single-column tests against an exact solution it was 5-10 times more accurate than first-order upwind.
    - Air temperature is advected vertically as potential temperature, which is conserved by rising and sinking air; this includes the adiabatic cooling of rising air.
    - Edge directions are calculated in 3D and expressed in each Boundary's local east/south frame, so no special treatment is needed near the poles.
    - The function calculate_advection() can be used to track advection of any scalar quantity - the one we are most interested in is air_temp but we can also track a tracer (for diagnostics) or - in the future - water vapour.
    - Horizontal advection of air temperature can be switched off with ADVECT_TEMPERATURE in simulation.py (vertical advection of potential temperature is always applied).

- Convection
    - Heating from below makes the lowest layers statically unstable (potential temperature decreasing with height). Real convection overturns this on scales much smaller than a Pixel, which a hydrostatic model cannot represent, so without a scheme the model develops grid-scale overturning cells that grow without limit (at every vertical resolution tested, and sooner with more layers).
    - convection.convective_adjustment() applies dry convective adjustment (Manabe and Strickler, 1964): any unstable layers are mixed to a common potential temperature, conserving their heat content. The result (the closest stable profile with the same heat content) is calculated for all columns at once from a direct formula, rather than by mixing pairs of layers one at a time. It can be switched off with CONVECTIVE_ADJUSTMENT in simulation.py.

- Timestep
    - The model steps forward explicitly, so the timestep must be short enough that fast pressure waves cross less than about one pixel per step. Stress tests on uniform and variable-resolution grids found the longest stable timestep to be 2.2-2.5 seconds per km of the closest distance between two pixel centres. build_atmosphere() works out a recommended maximum (2 s per km, stored as atmosphere.max_timestep), and each grid uses DT (17 minutes, in claude_constants.py) or, if that is too long for the grid, the longest whole number of minutes below its maximum (stored as atmosphere.dt, and used by all the physics). E.g. 150 pixels (closest centres 1619 km): 1020 s (stable up to at least 3570 s, unstable at 4080 s); 2400 pixels (404 km): 780 s (stable at 680 s, unstable at 1020 s). A different timestep can be given with build_atmosphere(n, dt=...) or in the settings file. If the timestep is too long the surface pressure oscillates with growing amplitude and the model stops with an error explaining this.
    - Apart from this limit, results hardly depend on DT: 80-day runs with DT from 255 s to 3570 s gave the same climate to within 0.1 K.

### Saving, loading and changing resolution

- saving.save_state(path, atmosphere, time, sun_lon) saves every variable of every pixel and boundary, the model time, and how the grid was made, in one compressed numpy file (.npz). saving.load_state(path) rebuilds exactly the same grid and fills it in: a run saved, loaded and carried on gives exactly the same results as one that wasn't interrupted. The file can also be read without the model (np.load), e.g. for analysis.
- regrid.change_resolution(atmosphere, n_points, n_levels) moves a model state onto a different grid: each variable is interpolated from the old pixel (or boundary) positions to the new ones (thin plate spline radial basis functions, from the 30 nearest points), the wind as a 3D vector, and, if the number of layers changes, in the vertical (linearly in ln(sigma), roughly height); the surface pressure is then scaled so that the total mass of the atmosphere is unchanged, and any unstable layers are mixed (convective adjustment). A little random noise (spin_up.seed_noise in the settings, 0.1 K by default) is added to the temperature, to start off mid-latitude weather systems, which a smooth low-resolution state does not contain.
- This allows a cheap 'spin-up': the [spin_up] settings run the model on a cheaper grid first, while the climate settles, then switch to the full grid. A run can also carry on from a saved state (run.start_from), on the same grid or (if [grid] is different) on a new one.

## Currently missing features that would be essential to add in the future
- The ability to load a custom map for the planet's surface, indicating oceans and continents. This would alter the thermal properties of the ground, and the friction characteristics (impacting horizontal velocities).
- Terrain, impacting initial surface temperature as well as vertical and horizontal velocity. This could also be added to the simulation using a height map, as with the above point.
- Water vapour as a scalar variable which can be added in the bottom grid cell (through evapotranspiration), and removed throughout the water column (through precipitation) with associated latent heat fluxes. 
- Related to the above, when the right conditions are met, water vapour could form clouds, impacting short wavelength radiation reaching the surface.
- Presently the greenhouse effect is represented through a global optical depth. It would be desirable to separate this out into the effects of different components - water vapour, methane, carbon dioxide, etc.

## Current issues
- Angular momentum: the model creates westerly angular momentum that the equations say should not exist (about 1.5E19 N m at 150-300 pixels, about a third of the surface friction torque; smaller at 600-1200 pixels). It comes from the Coriolis term: each Boundary holds the full wind vector, but only the component across the Boundary moves air, so the Coriolis force does not exactly match the north-south movement of mass. The sponge layer currently removes it, so the surface winds are easterly at almost every latitude, and there are westerlies over the equator aloft (strongest at low resolution). Removing the sponge lets the upper winds grow without limit. A fix (winds stored as their component across each Boundary, with the along-Boundary part reconstructed so as to conserve energy and angular momentum, as in 'TRiSK' schemes) is the main next step for the dynamics; see NEXT_STEPS.md.
- Resolution and mid-latitude weather: vigorous baroclinic eddies (mid-latitude weather systems) form from about day 40 at 1200-2400 pixels (~650-460 km spacing), with local winds of 30-40 m/s and a strong poleward eddy heat flux. At coarser resolution they form later and stay weaker (day ~60-70 at 600 pixels, ~110 at 300, ~200 at 150).
- Grids with a refined region (build_atmosphere(n, extra_points=...)) are stable in tests of up to 240 days, but where the resolution changes abruptly (e.g. 18:1) brief unphysical wind spikes can occur at single boundaries in the transition ring (see Hyperviscosity, above). Extra points should be added with a gradual change in spacing where possible.
- The ground is on average 15-18 K warmer than the lowest layer of air (whose midpoint is ~200 m up). With no water there is no evaporation, which on Earth carries more heat away from the ground than the sensible heat flux does, and near-surface winds are light, so the sensible heat flux (C_H = 1E-3) needs a large temperature difference to carry the heat the ground absorbs.
- The ground heat capacity (GROUND_HEAT_CAPACITY in claude_constants.py) is 1E6 J m^-2 K^-1, typical of land, giving a daily swing in ground temperature of ~10 K in the tropics. (It was 1E5 while the dynamics were being debugged: the resulting ~60 K daily swings were a useful stress test.)
- The timestep must be shorter as resolution increases (see Timestep above; it is now chosen automatically), which makes high resolution expensive; a semi-implicit treatment of the fast pressure waves would remove this limit.
- Most of each timestep (~85% at 1200+ pixels) is now the implicit hyperviscosity step in dynamics.update_winds(), a sparse linear solve (direct below ~3000 boundaries, conjugate gradients above). Typical times per step: 14 ms at 150 pixels, 130 ms at 1200, 290 ms at 2400.
- There is still some code commented out, mainly in claude_plotting.py, which represents older versions of the plots or options which are currently inactive. It would be desirable to tidy up the code such that only 'active' lines are present.

## References

- Satoh, M. (2014). Atmospheric Circulation Dynamics and General Circulation Models, 2nd edition. Springer-Praxis. Equation and section numbers in the code ("Satoh eq. 22.2.4" etc.) refer to this book.
- Frierson, D. M. W., Held, I. M. and Zurita-Gotor, P. (2006). A gray-radiation aquaplanet moist GCM. Part I. Journal of the Atmospheric Sciences, 63, 2548-2566.
- Held, I. M. and Suarez, M. J. (1994). A proposal for the intercomparison of the dynamical cores of atmospheric general circulation models. Bulletin of the American Meteorological Society, 75, 1825-1830.
- Manabe, S. and Strickler, R. F. (1964). Thermal equilibrium of the atmosphere with a convective adjustment. Journal of the Atmospheric Sciences, 21, 361-385.
- Simmons, A. J. and Burridge, D. M. (1981). An energy and angular-momentum conserving vertical finite-difference scheme and hybrid vertical coordinates. Monthly Weather Review, 109, 758-766.
