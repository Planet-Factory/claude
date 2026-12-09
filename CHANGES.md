# What changed: from the original CLAuDE to this version

When this work started, CLAuDE did not run usefully:
- On current Python it crashed on the first timestep.
- With older libraries it ran, but:
  - with advection switched on, as the README suggested, it blew up within a simulated day, with temperatures of 23 K and 753 K and winds over 10,000 m/s;
  - even without advection, temperatures drifted in ways that are physically impossible.

This version:
- runs stably for hundreds of simulated days;
- conserves the total mass of the atmosphere to within rounding error;
- passes automatic checks against exact answers (`model/check_model.py`);
- is about 100 times faster per timestep at the default resolution.

At high enough resolution it produces recognisable features of Earth's circulation: jet streams, trade winds, the Hadley circulation and mid-latitude weather systems.

The changes fall into three groups:
1. **Physics:** what the model calculates and how.
2. **Structure:** how the code is organised.
3. **Speed:** how fast it runs.

---

## A few terms used below

- **Pixel:** one cell of the model's grid. The planet's surface is divided into about 150 to 5,000 irregular cells, like a soccer ball with more patches. Each pixel holds a column of air divided into **layers** (20 by default).
- **Boundary:** the edge shared by two neighbouring pixels. Wind speeds are stored on boundaries, because wind is what carries air from one pixel to the next.
- **Timestep:** the model advances in fixed jumps of simulated time, by default 17 minutes. Each jump updates every number in the model once.
- **Blow-up:** a numerical instability. A small error feeds back on itself and grows exponentially until values become absurd and the run crashes. Much of this work was finding and removing the causes of blow-ups.
- **σ (sigma):** the model's vertical coordinate. It is the pressure as a fraction of the pressure at the ground: 1 at the ground, 0 at the top of the atmosphere, and about 0.5 at roughly 5 km up.

---

## 1. Physics changes

### 1a. Bugs that stopped the model working

These were errors in the original code: places where it did not calculate what it was meant to.

| Problem | Effect | Fix |
|---|---|---|
| Used `np.trapz`, which recent numpy removed | Crash on the first timestep with current Python | Replaced (the calculation was later rewritten anyway) |
| Latitude and longitude passed in the wrong order when setting up wind calculations | Every wind gradient was computed at the wrong place on the globe, so it was effectively random noise | Corrected the order |
| The direction across each boundary between pixels ignored the planet's curvature (lines of longitude get closer together towards the poles) | Air appeared to be created or destroyed even in flows that should conserve it, up to 15% errors | Directions now calculated exactly in 3D. Mass is now conserved to within rounding error (about 1 part in 10¹⁵). |
| Sign error in the vertical motion | Rising air *warmed* instead of cooling. Warm air rises, so it warmed further and rose faster: a runaway that was the main reason the model exploded. | Signs corrected to match the textbook equations |
| Radiation heated the air about 10,000 times too weakly, and the outgoing heat to space came out negative | The air never warmed while the ground reached 344 K; the planet's energy balance was meaningless | Rewrote the heat-transfer calculation; it now passes an exact energy-budget check |
| Several smaller bugs: every layer used the top layer's temperature in the wind calculation, an off-by-one error in a vertical sum, a missing gravity factor | Wrong answers throughout | Fixed |
| A "zigzag" pattern (values alternating up and down between neighbouring layers) was turned into heating by one formula | After the above fixes, the model still blew up after 3 days | Switched to a mathematically equivalent formula that the zigzag cannot affect |

### 1b. Physical processes added

These are processes the original model did not include, which a realistic atmosphere needs.

- **Advection: air carrying its properties with it.** Wind now moves heat around the globe, both sideways and up and down. Previously the wind blew but carried nothing, so warm air could never reach the poles. Up-and-down movement accounts for air cooling as it rises (it expands) and warming as it sinks.
- **Convection.** When the ground heats the air above it, warm air ends up under cold air. In reality it overturns within hours, in thunderstorm-sized plumes far smaller than a pixel. The model can't represent plumes that small, and without help it tried to overturn whole pixels at once, which made it blow up. The standard fix, *convective adjustment*, mixes any upside-down layers to a stable profile while conserving their total heat.
- **Friction near the ground only.** Originally the wind was slowed at every height. Now only the lowest ~2.5 km feels friction from the ground, as in a standard model test setup (Held and Suarez, 1994). This lets jet streams form higher up.
- **Heat exchange between ground and air.** Previously the ground could only heat the air by radiation, so at midday the ground reached 357 K while the air above it stayed near 290 K. A standard formula now moves heat from the ground into the lowest layer of air, faster when the wind is stronger.
- **Upper-atmosphere absorption of sunlight.** A parameter from the source paper (Frierson et al., 2006) was set to zero. With its published value (0.1), the model develops a *tropopause*: temperature falls with height up to about 12 km and then stops falling, as on Earth. Before, the upper atmosphere stayed near its starting temperature.
- **A damping layer at the top of the model (a "sponge").** The top of the model is an artificial rigid lid. Waves reflect off it, and a spurious wind had been growing steadily just underneath it, reaching 95 m/s after 80 days. Winds above about 12 km are now gently damped towards zero, which is common practice in atmospheric models.
- **Diagnosing the overturning circulation.** The model now calculates the large-scale circulation pattern averaged around each latitude: the Hadley cells, where air rises at the equator and sinks around 30°. This is shown as arrows on the zonal-mean plot, and is used to fill in an approximate vertical wind speed (`wind_w`) for each pixel. It is for display only. The model's own equations use a more exact vertical velocity, and the code comments say so.

### 1c. How the equations are solved (numerical methods)

These changes don't alter the physics being modelled, but they decide whether the computer's approximation to it is accurate and stable.

- **Calculating gradients on an irregular grid.** Physics needs rates of change in space ("how fast does pressure change as you move east?"). On an irregular grid this is hard. The original code fitted one smooth surface through *every* pixel on the planet and differentiated it. That was slow and only moderately accurate. The new method (*RBF-FD*, a standard technique for scattered points) fits a small local surface through about 25 nearby pixels. It is 4 to 15 times more accurate at the default resolution, and gets more accurate as you add pixels.
  - Which pixels count as "nearby" is decided by the grid's connections (neighbours, then their neighbours), not by straight-line distance. Where small pixels meet large ones, picking the nearest points by distance gave lopsided groups and made the model unstable there.
  - Neighbouring pixels are mapped onto a flat sheet in a way that preserves true distances and directions. A simpler projection folded back on itself on coarse grids, giving 24% errors.
- **Smoothing out grid-scale noise ("hyperviscosity").** Any grid model generates noise at the scale of a single pixel, and here a feature of the gradient method makes that noise feed on itself. A smoothing step removes it. Its design went through three versions:
  1. **Same strength everywhere:** a fixed amount of smoothing worked at 150 pixels but blew up at 300. The noise grows faster on finer grids.
  2. **Scaled to pixel size:** the strength now scales with each pixel's local size, so it works at any resolution and on grids mixing large and small pixels.
  3. **Damping guaranteed:** it is now built from a simple symmetric matrix that can mathematically only damp, never amplify, and applied *implicitly*, by solving a linear system rather than taking a direct step. That keeps it stable for any timestep. The earlier, more accurate version amplified some patterns on mixed-size grids.
- **Vertical layout (the "Lorenz grid").** Originally every variable was stored at the same heights, including one level exactly at the ground and one exactly at the top of the atmosphere (zero pressure). Many quantities can't be calculated at zero pressure, so the top level had to be frozen at 273 K. Now the atmosphere is split into layers:
  - temperature and wind are stored at the middle of each layer;
  - vertical motion is stored at the interfaces between layers, where it is naturally zero at the ground and the top.

  This is the standard layout in weather and climate models (Simmons and Burridge, 1981). It removed several special cases and makes the up-and-down movement of heat conserve energy exactly.
- **More accurate vertical movement of heat.** It uses a "slope-limited" scheme. That gives second-order accuracy where profiles are smooth, but it never invents new peaks or dips: a spurious dip would look like an unstable layer and trigger the convection scheme. It was 3 to 12 times more accurate than the first scheme in single-column tests against exact solutions. Heat is moved as *potential temperature*, a quantity that stays the same when air rises or sinks without heating, which makes the calculation simpler and more accurate.
- **The grid itself.**
  - The points are placed on a Fibonacci spiral. Its two ends had sat on the equator, where the grid was irregular and every blow-up had started, so the spiral is now offset.
  - Pixel boundaries that cross the ±180° longitude line weren't recognised as the same edge, which crashed grid construction for some pixel counts.
  - When extra pixels are added to refine a region, original pixels that end up very close to new ones are now removed.
- **Timestep rule.** Stress tests on many grids found a simple rule: the model is stable if the timestep is at most about 2.2 to 2.5 seconds per km of the smallest distance between pixel centres. When the grid is built the model now prints a recommended maximum, using 2 s per km for a safety margin. If the timestep is too long, it stops with a plain-English error explaining this instead of "math domain error".

### 1d. How this was verified

- **Exact checks** (`model/check_model.py`, about a minute to run):
  - hydrostatic balance (the pressure–height relationship);
  - energy conservation in the radiation and ground–air heat exchange;
  - an atmosphere at rest stays at rest;
  - convection conserves heat and matches a simple reference algorithm;
  - total mass is conserved.
- **Stress tests**, about 60 runs of up to 200 simulated days:
  - 3 to 80 layers;
  - 30 to 2,400 pixels;
  - grids with up to 1,500 extra pixels packed into one region, including over a pole and across the ±180° line;
  - timesteps from 4 minutes to an hour.

  All runs were stable within the timestep rule above. The average climate barely changed between them: mean surface air temperature 272.2 to 272.7 K across all pixel counts at day 80.
- **Refactor checks:** every structural change and speed-up was checked against the previous version's output, matching to within rounding error.

---

## 2. Structural changes

### Before

Almost everything was in one file, `construct_atmosphere.py` (921 lines). It held:
- the `Pixel`, `Boundary` and `Atmosphere` classes;
- all the physics, as methods on each `Pixel` and `Boundary` object (e.g. `pixel.update_temp()`, `boundary.update_wind()`), so the main loop called them once per object, in Python;
- the grid-building code, with commented-out alternatives and dead code mixed in.

### After

| File | Lines | Contents |
|---|---|---|
| `grid.py` | 556 | Data structures (`Pixel`, `Boundary`, `Atmosphere`, `Fields`) and grid construction (`build_atmosphere`) |
| `thermodynamics.py` | 88 | Temperature: radiation, heating from compression, ground–air heat exchange |
| `dynamics.py` | 223 | Wind, pressure, vertical motion, and the overturning diagnostic |
| `advection.py` | 114 | Air carrying heat (or anything else) with it, sideways and vertically |
| `convection.py` | 52 | Convective adjustment |
| `gradient_operators.py` | 350 | Builds the gradient and smoothing matrices once at startup (new) |
| `construct_atmosphere.py` | 14 | Kept only so old scripts still work; it re-exports from `grid.py` |
| `simulation.py` | 167 | The main loop: calls each piece of physics in order, once per timestep |
| `check_model.py`, `run_zonal.py` | — | New: physics checks, and a live zonal-mean plot with command-line options |

Key design decisions:

- **Each area of physics is a plain function in its own short file** that takes the whole atmosphere, e.g. `dynamics.update_winds(atmosphere)`. Someone adding water vapour, for example, can write a `moisture.py` alongside `convection.py` without touching a large class. This follows the project's stated goals of being modular and readable, so that one piece of physics can be understood from one function.
- **Data is stored as arrays, but objects still work.** Every variable is held once for the whole planet, as a numpy array with one row per pixel (or boundary) and one column per layer, in `atmosphere.pixel_fields` / `atmosphere.boundary_fields`. That is what makes the physics fast (section 3). Code that works with individual objects, such as plotting, the GUI or inspecting one pixel, still uses `pixel.air_temp` or `boundary.wind_u`. These are Python properties that read and write that object's row of the shared array, so the two views can't get out of step.
- **Gradients are precomputed matrices.** The grid never moves, so every gradient calculation is a fixed linear map, built once as a sparse matrix in `gradient_operators.py` and applied each step with one matrix multiply.
- **Tunable settings live in `claude_constants.py`,** with comments explaining each one: friction, sponge, smoothing strength, ground–air heat exchange and the radiation parameter. Surface properties (albedo, ground heat capacity) are now stored per pixel, ready for land/sea maps.
- **Switches** in `simulation.py` turn advection and convection on or off, for experiments.
- **Dead code removed** from the grid construction, including a 60-line heuristic for finding the poles. It was replaced with an exact rule, which also fixed a case where it picked the wrong pixel.
- **The README** now documents every file and every piece of physics, including the known limitations.

**Not changed:** the timestepping method (simple "forward Euler", one step at a time) and the overall entry points (`main.py`, `gui.py`). Plotting functions were kept, with fixes to the zonal-mean plot:
- the latitude axis was in radians and back to front;
- the latitude bands didn't reach the poles;
- the wind contour range was capped at ±15 m/s;
- the arrows didn't show vertical motion.

---

## 3. Speed improvements

| Pixels | Original | After precomputed gradients | Now | Overall |
|---|---|---|---|---|
| 150 (then the default) | 1.6–2.3 s per step | 0.17 s | **0.014 s** | ~110–160× faster |
| 1,200 | (impractical) | ~0.67 s | **0.13 s** | — |
| 2,400 | (impractical) | ~1.2 s | **0.29 s** | — |

(Benchmarked on the development machine with 20 layers. Later changes between these stages also added physics, so the stages aren't purely speed work.)

In practical terms, an 80-day run at the default resolution took about **3 hours** originally, if it hadn't blown up first. It now takes about **1.5 minutes**.

Where the speed came from:

1. **Precomputing the gradient calculations (about 10× faster).** The original code made about 405,000 separate calls to a scipy interpolation routine each timestep, each evaluating a single point. Three quarters of the run time was call overhead. Because the grid is fixed, each of these calculations reduces to a fixed matrix, which is built once at startup. Each timestep then does a handful of sparse matrix multiplications covering every boundary and every layer at once.
2. **Replacing per-object Python loops with whole-array numpy operations (4–5× faster).** Physics that ran once per pixel or boundary, in Python, now runs once for the whole planet. Some needed new algorithms rather than straight translation:
   - **Convection** originally mixed layers in a loop, column by column. It now uses a closed-form formula for the nearest stable profile, computed for every column at once. It matches the loop version to within 10⁻¹² K.
   - **Summing the flow through every boundary** into its two neighbouring pixels uses scatter-add (`np.add.at`).
3. **Choosing the right linear solver.** After step 2, about 85% of the time on large grids went into the implicit smoothing step, which solves a sparse linear system. On small grids a direct sparse factorisation (LU) is computed once and reused. On large grids (above about 3,000 boundaries) the factorisation becomes much denser than the matrix itself, so an iterative method (conjugate gradients) is used instead, which is about 2.4× faster there. All three wind components are solved together.

The remaining cost is dominated by that smoothing solve and by the sparse matrix multiplies. Both scale roughly in proportion to the number of pixels × layers. See `PERFORMANCE.md` for timings by configuration.

---

## 4. Second round (October 2026)

Changes made after this folder was first shared, in the same three groups. `HISTORY.md` has them in order, with what was found while testing them.

### Physics
- **Ground heat capacity** raised to a realistic value for land (1E6 J m⁻² K⁻¹, from a deliberately low stress-test value): the ground's daily temperature swing fell from about 60 K to about 10 K.
- **Less diffusive horizontal advection** (second order, limited), the horizontal equivalent of the vertical scheme. A smooth blob carried once around the planet keeps 70% of its peak, against 16% before. Weather systems now form sooner and at lower resolution.
- **Curvature terms** in the wind equations, by advecting the wind as a 3D vector. A balanced, steadily rotating atmosphere now stays balanced, to an accuracy that improves with resolution.
- **The smoothing** no longer over-damps winds where small pixels meet large ones in general (8–14× too strong before, within 2× now), but deliberately damps more at the few boundaries where the numerics are least accurate: long tests showed that without this, grids with a refined region blew up once weather systems formed in them.
- **Seasons:** the planet's axial tilt (23.5° by default) and year length are now settings; the sun moves between the tropics over the year.
- **Implicit Coriolis:** the Coriolis force now turns the wind exactly, without changing its speed, at any timestep (Crank–Nicolson).
- **Grid smoothing** for grids with extra points: pixel centres are moved to their cells' centres of mass and the change in pixel size made gradual (the largest stencil self-weight on refined grids falls 3–6×). Uniform grids are not smoothed (tests showed no meaningful difference).
- **New wind scheme ('TRiSK', now the default; `trisk.py`):** only the wind across each boundary is stepped forward, with the Coriolis force built from the same flow of air as the continuity equation, so it does no work and turns the air consistently with how it moves. This fixed the numerical source of angular momentum (from ~0.1 to ~0.005-0.03 m/s per day at 150 pixels, now too small to matter). The old scheme remains as an option.
- **Hyperviscosity for the new scheme:** leaves the solid-body rotation of the atmosphere (and so its angular momentum) alone, and is 10x weaker than the old scheme needed. With it, the Held and Suarez (1994) benchmark is matched at 1200 pixels: eddy-driven jets near 45 degrees, surface westerlies at 35-65 degrees and trade winds.
- **The sponge** at the top now damps only waves by default, keeping the jets' angular momentum. Its zonal mean is damped too, but ten times more slowly: undamped, it could run away where the air at the top cools strongly (a stress test on a cold Mars-like planet blew up).
- **Radiation calibrated:** sunlight, albedo and the greenhouse effect are now planet settings; with Earth's values (1361 W/m^2, 0.3, and optical depths 6 at the equator and 1.5 at the poles) the global-mean surface air temperature is 288 K, as on Earth (it was ~20 K too cold). `thermodynamics.energy_budget()` reports a planet's energy budget.
- **Default resolution 1200 pixels** (150 was too coarse for a realistic circulation), with a 90-day spin-up on 300 pixels.
- **Surface pressure** is a planet setting (how much air the planet has), and the greenhouse effect scales with it, as (surface pressure / 1013 hPa)^2. The plots show pressure as well as sigma.
- **Terrain** (`terrain.py`; settings `[terrain]`, and a Terrain tab in the GUI): mountains and seas from pictures. A greyscale height map (latitude-longitude, 2:1) gives the height of the ground: each pixel gets the map's average height over its area, then features too small for the grid are smoothed away, keeping broad plateaus. Seas come from a land map (or are wherever the ground is below sea level); each pixel has a land fraction, so coasts are gradual. Optionally, extra pixels are placed where the ground is steepest, in the arrangement that best represents the terrain for their number. The ground's height enters the hydrostatic equation, the air starts at lower pressure over high ground, and `planet.surface_pressure` is now the sea-level pressure (Earth's mean surface pressure comes out at 986 hPa, as observed). Over steep slopes the pressure force's numerical error is removed for a reference atmosphere (spurious winds over a steep test mountain: from 30 m/s to 2 m/s in 10 days; over the same mountain smoothed as usual, from 3 to 0.3 m/s), and energy is still conserved, counting the potential energy of the air over the ground. Land and sea differ in heat capacity (sea: a 50 m layer of water) and surface friction (sea smoother). The default planet is still flat and all land; `examples/earth.toml` runs Earth with its terrain and seas (maps bundled in `model/maps/`). With terrain, the surface drag is the bulk formula (drag ~ wind speed squared) over land and the fixed-rate damping over the sea (`physics.surface_drag`, "auto"): with the fixed rate everywhere, the cold air flowing down the Antarctic ice sheet in winter reached ~100 m/s near the ground; with the bulk formula over land, a mean of 16 m/s (observed 10-15). Flat planets keep the fixed rate, as in the Held and Suarez benchmark. **Sea ice** (`land_sea_processes.py`, where further land and sea processes will go): below 271 K the sea freezes, reflecting more sunlight and cooling like land; without it the Arctic Ocean stayed above freezing all winter and the northern jet was half Earth's strength. Known problem: with no evaporation, the seas are far too warm (310-328 K in the tropics and subtropics); this waits for water vapour.
- **Energy conservation** (with the new wind scheme): heat is carried in flux form with exactly the continuity equation's flow of air, the compression heating is calculated from the same terms as the pressure force's work, and the kinetic energy removed by friction and smoothing heats the air. Total energy is now conserved to ~0.01 W/m^2 (it lost ~1.5 W/m^2 before), and the same transport will carry water vapour.
- **Found while testing:** the model's own radiation gives a cold (~222 K mean), very stable atmosphere with weak weather systems; this is the next step (`NEXT_STEPS.md`, 1.5). And 150 pixels is too coarse for a realistic circulation (1.6).

### Structure
- **Settings files** (`settings.toml`, `examples/`): everything about a run in one commented file, read by `main.py` and shown in the GUI. Planets can be changed there (radius, day length, gravity, sunlight).
- **`saving.py`**: save and load the model state (exactly: a resumed run is identical to an uninterrupted one).
- **`regrid.py`** and the `[spin_up]` settings: start on a cheap grid while the climate settles, then switch to the full grid; or resume a saved state at a different resolution.
- **`model_run.py`**: a whole run (build or load, step, switch grid, save) in one class, used by both `main.py` and the GUI.
- **The GUI** was rebuilt around the settings (in tabs: Run, Planet and Terrain), no longer freezes while running, and has a 'Back to settings' button to set up another run, on any planet, without restarting. While running, the plot is redrawn at most every 2 seconds of real time (`output.plot_every_seconds`; drawing it is slow, so redrawing every so many steps would slow small grids by up to half), with its layout worked out once rather than at every redraw. A 'globe' plot shows any of the map variables on a globe that can be turned by clicking and dragging (`globe_plot.py`). With terrain, the map and globe can draw the coastlines, traced from the land map. The old pixel-inspection window was removed.
- **Planet constants are read when used** (`constants.GRAVITY` etc.), so a planet can be changed part-way through a session.
- **Each grid has its own timestep** (`atmosphere.dt`), chosen automatically, and gravity is a named constant.
- **Automatic checks** on GitHub for every push and pull request: `check_model.py` (18 checks, including the angular momentum created by the numerics, and either momentum scheme) and `regression_test.py` (results unchanged).
- Removed: `run_zonal.py` (replaced by settings files), and the old JSON save/load, which no longer worked.

### Speed
- The new wind scheme is ~40% faster per step than the old one (11 against 18 ms at 150 pixels).
- **Spin-up** roughly halves the time to a settled high-resolution climate (e.g. 2,400 pixels: 64 instead of 100 minutes for 120 days, with the same climate at the end).
- The automatic timestep means high-resolution runs no longer need hand-tuning, or blow up because the timestep was left too long.
- **Several processor cores** (`parallel.py`; setting `run.cores`, "auto" by default: half the processors the computer reports, usually one per physical core). The hyperviscosity's direct solve, the largest single cost of a timestep, treats each layer separately, so groups of 4 layers are solved at the same time on different cores (with threads: scipy's solve lets go of Python's lock while it works). The groups are the same whatever the number of cores, so the results are exactly the same with any number. On a 6-core computer, a timestep is 1.3× faster at 1,200 pixels, 1.4× at 2,400 and 1.6× at 4,800 (numpy 1.24); with numpy 2.x, which adds up the flow through the boundaries (`np.add.at`) ~5× faster, 1.7×, 1.8× and 1.9×. The default run takes 7.2 instead of 9.1 minutes. See `PERFORMANCE.md`.

---

## 5. Water (October 2026)

### Physics
- **Water vapour, evaporation, rain, moist convection and clouds** (`model/moisture.py`; see the README's Water section). Water vapour is carried by the winds with the same flux-form transport as heat, so water is conserved exactly (the water in the air changes by evaporation less rain, to ~1e-15). It evaporates from the sea, sea ice and wet ground (a 150 mm soil-water 'bucket' on land), taking its latent heat from the ground; it condenses where the air is saturated, and in moist convection (the simplified Betts-Miller scheme of Frierson 2007), releasing that heat into the air, and rains out. Clouds form from the relative humidity and from convection, and reflect sunlight (with clouds, the planet's albedo is replaced by the clear-sky ground's, `planet.surface_albedo`). Each process can be switched off in the settings and the settings window, and with water off (or a planet with no sea) the model is exactly the dry model.
- **On Earth** (`MOISTURE_ASSESSMENT.md`): the dry model's worst fault, seas 20-35 K too warm, is gone (tropical sea surface 27 C, Earth 27-28 C), and the ground is closer to the air's temperature; the main climate type is right at 53% of 118 places (44% dry). New faults: with the greenhouse settings calibrated for the dry model the planet is ~4 K too cold, the rain ~60% too heavy, and the subtropics too wet (only the Sahara is clearly a desert). With the greenhouse settings raised to 7 and 2.5 (tested, not made the default), the global temperature is right, the temperature errors at the 118 places fall by a quarter, and western Europe is much less cold. The missing mid-latitude westerlies and the small daily cycle are unchanged.
- **An ocean planet** (`[terrain] seas = "everywhere"`): sea everywhere, with no height map needed.

### Structure
- **The old 'rbf' wind scheme was removed** (with its operators, hyperviscosity, checks and setting; old settings files with `momentum_scheme` still load), leaving one wind scheme, TRiSK, which moisture was then added to. The temperature equation lost its non-conservative paths with it.
- **Checks 19-25** (`check_model.py`): the saturation humidity, condensation, moist convection, clouds, evaporation and the energy budget with latent heat, the conservation of water, water off giving the dry model exactly, and saving, loading and changing resolution with water. `regression_test.py` now has a dry run and a moist one (an ocean planet).
- The settings window has the water switches (greyed out when water is off), the albedo with and without clouds, and the map and globe show humidity, relative humidity, cloud, cloud cover, precipitation, evaporation and soil water.

### Speed
- Water adds ~6-35 ms per step: +100% at 150 pixels, +33% at 1,200, +25% at 2,400 (`PERFORMANCE.md`). The sums over each pixel's boundaries now use a sparse matrix instead of `np.add.at`, which saves ~8 ms per step at 1,200 pixels, dry or not.

## 6. Radiation, layers and convection (October 2026)

All judged by how well the model recreates Earth's biomes and climates (`RADIATION_ASSESSMENT.md`; `Diagnostic-tools/earth_score.py`).

### Physics
- **Sunlight absorbed by water vapour** (`[physics] vapour_absorbs_sunlight`, on by default): Lacis and Hansen's (1974) fraction for the water in the sun's path, warming the air rather than the ground (~55 W/m^2 on Earth). With the fixed greenhouse effect back at 6 and 1.5 (the defaults), Earth's biomes are matched on 42.6% of its land, from 39.6%, and the rain falls from 5.2 to 4.5 mm/day.
- **The greenhouse effect from the gases in the air** (`[planet] greenhouse = "computed"`, and `greenhouse_gases`, the well-mixed gases as a multiple of Earth's): well-mixed gases plus water vapour from the water in the air (the zonal, yearly mean of each column's), with no calibrating for each planet. The default stays `"fixed"`, the more accurate for Earth's biomes; older settings files that set the fixed values keep them.
- **Uneven layers** (`[grid] level_spacing`: `"even"`, `"stretched"` or a list of sigma values), saved with each state. 20 even layers stay the default; 15 stretched ones are nearly as accurate at three-quarters of the cost.
- **Convection trigger options** (`moisture.CONVECTION_ENTRAINMENT`, `CONVECTION_SHALLOWER`; off): tested, not adopted.
- **The sun moves westward** across the sky, as the planet's rotation needs (it moved eastward, so each place's day ran backwards).

### Structure
- **Checks 26-29**: the computed greenhouse effect, sunlight absorbed by water vapour, uneven layers (exact hydrostatic balance; saved, loaded and regridded), and the convection options (heat and water conserved).
- The settings window has the new settings (layer spacing, sunlight absorbed, greenhouse scheme and gases).
- `Diagnostic-tools/earth_score.py`: scores a run of Earth against the observed Köppen-Geiger map and 118 weather stations.

### Speed
- The new radiation costs nothing measurable; the cost per step is close to proportional to the number of layers (10: 0.53 of 20's, 15: 0.72, 30: 1.52).

## 7. The ground, the air near it, and a boundary layer (October 2026)

- **Two layers of ground** on land (`GROUND_LAYERS = 2`, the default): a daily surface layer over a deep one (force-restore, written to conserve energy). The ground's daily cycle over land rises from ~6 to ~14 C, and the 2 m air's to ~4 C (from ~1).
- **The 2 m temperature** (`pixel/air_temp_2m`), by Monin-Obukhov similarity; the climate tool, the biome map and `earth_score.py` use it where states have it.
- **Options, off by default:** the heat exchange depending on the air's stability (`SURFACE_STABILITY`: halved the gap between ground and air but made the seasons over land too strong), and a **boundary-layer scheme** (`boundary_layer.py`, `[physics] boundary_layer`; check 30).
- On Earth (`RADIATION_ASSESSMENT.md` and the tests behind it): the biomes are as accurate as before within the noise with the two layers.

## 8. Surface winds and pressure: new defaults (October 2026)

From the work on the subtropical highs and the westerlies (`SURFACE_PRESSURE_OPTIONS.md`, section 4):
- **The spin-up has no seasons** (`SPIN_UP_SEASONS = False`). Starting at the equinox with a thin sea had locked one hemisphere cold through its sea ice.
- **The boundary layer is on** (`[physics] boundary_layer = true`). With it, the hyperviscosity is 3 days (was 1) and land's drag coefficient 2.5E-3 (was 5E-3). On Earth, the northern surface westerlies rise from +0.5 to +2.7 m/s (Earth +4.5), the weather systems are stronger and the biomes are unchanged (36%, within noise).
- **Sea ice forms and melts with its latent heat** (`[physics] sea_ice_thermodynamics = true`, `land_sea_processes.update_ice_thickness`; check 32). It removes the aquaplanet's lopsided seasons; neutral to slightly better on Earth.
- **Ocean heat transport** (`ocean.py`, `[physics] ocean_transport`; check 31): diffusion, Ekman transport and upwelling from the model's own winds. An option, off: on Earth it moves the heat as it should but the climates come out 1-5 points worse; its strength needs tuning.
- The 3-day hyperviscosity roughly doubles the small easterly drift created by the numerics (check 12: -0.056 against -0.025 m/s per day); check 12 is measured at the 1-day setting it was calibrated with. Checks 1-29 run without the boundary layer and the new sea ice, as written. The regression baselines are updated for the new defaults.
- Still wrong: the southern westerlies and subpolar low (Antarctica's height is a fifth of it), and subtropical highs 4-5 hPa too weak.

## 9. Energy flows, the sponge and the angular momentum budget: new defaults (October 2026)

From `DYNAMICS_ASSESSMENT.md`:
- **The planet reflects as much sunlight as Earth.** The clouds' reflectivity (`moisture.CLOUD_ALBEDO`) had drifted from its calibration and gave a planetary albedo of 0.24. The ground got ~42 W/m^2 too much sunlight and lost it by evaporating: the water cycle ran at 1.7 times Earth's. Now 0.47, giving an albedo of 0.291.
- **Ozone's sunlight** (`moisture.OZONE_ABSORPTION`, 5%, above sigma 0.1). The air now absorbs 63 W/m^2 (was 51; Earth ~75). Known artefact: the grey stratosphere cannot radiate it away, so the top two layers are ~40 K too warm.
- **The greenhouse effect is 7.5 / 1.9** (was 6 / 1.5) to keep the temperature (2 m air 14.4 C). A dry planet is still Earth-like with 6 / 1.5.
- **Stratocumulus** (`moisture.STRATOCUMULUS`; check 34): low cloud over the sea under a strong inversion (Klein and Hartmann 1993). It seldom forms on Earth yet, as the eastern tropical seas are too warm.
- **The sponge conserves momentum** (`dynamics.SPONGE_CONSERVES_MOMENTUM`). It had taken ~22 Hadley units of westerly momentum out of the stratospheric jets, and the surface winds ran net easterly to put it back. Now the surface wind belts have Earth's pattern in both hemispheres.
- **Biomes 42.3%** (41.2% in a third year), from 36.0%.
- **New options, off:**
  - two longwave bands, with a window and the clouds' longwave effect (`LONGWAVE_BANDS`; check 33): fixes the water cycle, but warms the high latitudes;
  - a stratospheric optical depth;
  - the ocean transport's heat returned where the surface water sinks (`ocean.HEAT_RETURN`, now its default).
- **New pixel fields:** `outgoing_longwave`, `surface_longwave`.
- **Checks:** checks 1-29 run without stratocumulus and ozone, as written; the regression baselines are updated.
- **Still wrong:**
  - the eastern tropical seas are ~7 C too warm (a slab ocean);
  - the mid-latitude upper troposphere is too warm, so the troposphere is too stable and the southern storms too weak (grey radiation);
  - the numerics create westerly momentum (+6.5 Hadley).

## 10. Ocean gyres, rain and a graded biome score (October 2026)

From `DYNAMICS_ASSESSMENT.md`, sections 8-10. None of these changes the defaults (the results are unchanged; the regression baselines too).
- **A graded biome score** in the climate tool (`Diagnostic-tools/earth_score.py`): partial credit for a Köppen-Geiger class that is close (0.5 for the main group, 0.3 more for the second letter, 0.2 for the third), and where the credit is lost, by what the first wrong letter says (temperature, or rain: too wet, too dry, when it rains...). It shows three-quarters of the remaining error is rain, most of it land too wet to be desert or steppe.
- **Wind-driven ocean gyres** (`ocean.GYRES`, with `[physics] ocean_transport`; check 35): Sverdrup's balance from the model's own wind stress, closed by a western boundary current, for any geography. Correct (check 35, and Earth's gyres turn the right ways), but at 1200 pixels they do not cool the eastern oceans, and the climates are no better: off.
- **Deep-water upwelling** (`ocean.UPWELLING_SOURCE = 'deep'`): off.
- **Rain evaporating as it falls** (`moisture.RAIN_EVAPORATION`; check 36): water and moist enthalpy conserved. It moves the rain rather than reducing it: off.
- **The clouds absorbing sunlight** (`moisture.CLOUD_ABSORPTION`; in check 33): warms the planet through the clouds thinning: off.
- **Tested, not adopted:**
  - a smaller land bucket;
  - the entrainment trigger;
  - two longwave bands with less opaque poles;
  - a lower evaporation coefficient (7E-4 with greenhouse 7.25 / 1.65). This slows the water cycle by ~12% and brings the stations' rain from 1.75 to 1.4 times observed, but the biomes do not change beyond the year-to-year noise.
- **The year-to-year noise** in the biome score can reach ~4 points: compare runs over several years.

## 11. Non-grey longwave radiation, as an option (October 2026)

From `DYNAMICS_ASSESSMENT.md`, section 12. Off by default (the results and the regression baselines are unchanged).
- **The scheme:** `claude_constants.LONGWAVE_BANDS = 3`, four bands from the gases in the air (check 37): the window, carbon dioxide's band, and water vapour's weak and strong bands, each layer's own humidity setting its opacity.
- **Its settings:** `CO2_BAND_FRACTION`, `CO2_BAND_DEPTH`, `VAPOUR_BAND_ABSORPTION`, `VAPOUR_STRONG_FRACTION`, `VAPOUR_STRONG_ABSORPTION` and `VAPOUR_BAND_EXPONENT`, with clouds thinner to longwave where cold (`COLD_CLOUDS_THINNER`).
- **What it fixes:** at Earth's temperature it gives the upper troposphere its radiative cooling and the mid latitudes Earth's stability, and slows the water cycle (latent heat 96 W/m², from 121).
- **Why it is off:** the biomes are 9-10 points worse, and the water vapour feedback is far too strong (halving carbon dioxide's band cooled Earth by ~14 C).
- **Ruled out:** a full radiation code (RRTMG): not available for Python 3.14 on Windows outside conda.

## 12. Towards a usable non-grey scheme: options (October 2026)

From `DYNAMICS_ASSESSMENT.md`, section 13. All off by default (the defaults, their results and the regression baselines are unchanged).
- **The four-band longwave scheme:**
  - the bands' shares from Planck's law (`PLANCK_BANDS`; check 38);
  - the continuum weakening in warm air (`WINDOW_CONTINUUM_TEMPERATURE`);
  - carbon dioxide's forcing as Earth's (`CO2_BAND_GAS_EXPONENT`);
  - water vapour's lines saturating (`VAPOUR_BAND_EXPONENT`);
  - cold clouds thinner to longwave (`COLD_CLOUDS_THINNER`).
- **A diagnostic cloud scheme** (`moisture.CLOUD_SCHEME = 'diagnostic'`; check 39): critical humidities for low and high cloud, freeze-dried low cloud, convective anvils as layers (new field `convection_top`).
- **Rough land's heat and water exchange** (`SURFACE_HEAT_TRANSFER_COEFF_LAND`).
- **Convection lifting air from the heated surface** (`moisture.CONVECTION_PARCEL_EXCESS`, `CONVECTION_EXCESS_SCALE`; new fields `thermal_excess`, `moisture_excess`).
- **Findings:**
  - With these, the four-band scheme gets Earth's temperatures, water cycle and mid-latitude stability, but the biomes are ~5 points worse than grey's (tropical land too dry).
  - Its climate sensitivity is 3-5 times Earth's: the feedbacks of the humidity-based clouds, sea ice and the polar lapse rate, which the grey scheme's excessive stability had hidden.
  - So it stays an option.

## 13. Convection by the column's moisture, as an option (October 2026)

From `DYNAMICS_ASSESSMENT.md`, section 14. Off by default (the results and the regression baselines are unchanged).
- **The option:** `moisture.CONVECTION_COLUMN_MOISTURE` (check 40). Convection's rate is scaled by `exp(COLUMN_MOISTURE_RATE (r - COLUMN_MOISTURE_CRITICAL))`, at most 1. Here r is the saturation fraction of the layers it would mix, as in Bretherton, Peters and Back (2004).
- **Why it is off:** it doesn't make the deserts drier, and the biomes are 2-8 points worse. Large-scale condensation rains out the water instead, and the moister air makes more cloud and cools the planet.
- **Also tested, not adopted:** thinner layers near the ground (22 layers, the lowest 1%, 1.5% and 2.5% of the air, via `[grid] level_spacing`): ~2 points worse over three years.

## 14. The deserts: options tested, not adopted (October 2026)

From `DYNAMICS_ASSESSMENT.md`, section 15. Every option is off by default, so the results and the regression baselines are unchanged.

- **`constants.VAPOUR_BAND_SHARE`, `VAPOUR_BAND_GREY_SCALE` (check 41):** a band whose opacity is set by water vapour, carrying a share of the emission on top of grey. It gives Earth-like upper-tropospheric cooling and a reasonable sensitivity, but ~4 biome points worse over three years, and the deserts don't dry. `thermodynamics.vapour_path` is shared with the three-band scheme (the change is exact).
- **`terrain.WHOLE_PIXELS`:** each pixel all land or all sea. The deserts dry, but the tropics dry too and the climate is too continental (biomes 40.6, graded 47.2).
- **`moisture.CONVECTION_MOISTENS_SUBCLOUD` (True, as before; check 42):** False lets convection only dry the layers below cloud base. Dry-land convection then rains, and the deserts almost vanish (38.9 / 47.9).
- **Diagnostic tools: `earth_score.LAND_BLEND` (on):** at coasts the score blends only land pixels; `--any-pixels` restores the old behaviour. The defaults move from 42.3 / 50.1 to 42.2 / 50.2.

## 15. Terrain: the flow of air between pixels upwinds the departure from the terrain's pressure (October 2026)

From `DYNAMICS_ASSESSMENT.md`, section 16. **On by default since 28 Oct**; False gives the old scheme. Results with terrain change; the regression baselines (flat terrain) do not.

- **`advection.UPWIND_RELATIVE_TO_TERRAIN` (check 43):** `upwind_pressure` upwinds ps / ps_ref(terrain) and multiplies it by the mean of the two pixels' reference pressures, instead of upwinding ps itself. Upwinding ps across a steep step pumped air uphill and drove a growing numerical mode over high ground (from rest, doubling every 1–3 days). Exact on flat ground. With it on, four years from scratch score 42.5 / 52.9 (years 2–4; defaults 41.8 / 49.6), and 45.3 / 54.7 at 2,400 pixels (defaults 40.5 / 48.9); and the Asian monsoon, the southern highs and the coastal upwelling winds are much closer to Earth.
- **`dynamics.reference_pressure_force`** now keeps its terrain reference as `atmosphere.reference_log_ps`, for the above.
- **`moisture.CONVECTION_MOISTENS_SUBCLOUD`** and check 42 are in section 14.

## 16. A second-order option for the surface pressure carried between pixels (October 2026)

From `DYNAMICS_ASSESSMENT.md`, section 17. **Off by default** (`UPWIND_PRESSURE_ORDER = 1`), so the results and the regression baselines are unchanged.

- **`advection.UPWIND_PRESSURE_ORDER`:** 2 replaces the upwind pixel's ps / ps_ref in `upwind_pressure` with a limited second-order estimate at the boundary (from `boundary_values`). It is neutral on the climate (1,200 pixels, years 2 and 3: 40.5 / 51.5 and 41.6 / 51.2, against 43.0 / 53.5 and 41.5 / 52.2; 2,400 pixels: 45.6 / 54.2 against 45.3 / 54.7) and changes neither the highs nor the subpolar trough. **It is unstable at the automatic timestep at 2,400 and 5,000 pixels** (a grid-scale pressure mode within ~20 days), and needs about half the timestep. Not recommended.
- If it is ever adopted, check 43 must pin `UPWIND_PRESSURE_ORDER = 1` for its "off" case: order 2 alone also removes the terrain mode, so the check's "off" run no longer grows.
- **Known problem (not fixed):** a run started from a saved state keeps the state's timestep; `[grid] timestep` is applied only when the run switches from the spin-up grid to the full grid. To change the timestep of a run carried on from a state, change `dt` in the state file.

## 17. The land's rain: a surface resistance to evaporation (on by default) and runoff (an option) (November 2026)

From `DYNAMICS_ASSESSMENT.md`, section 18. **The surface resistance is on by default since 2 Nov 2026** (100 s/m; 0 gives the old results). Runoff is off by default. Results with land and water change. The regression baselines don't: the dry run has no water and the moist run no land, so the regression test still passes unchanged (checked, and the baselines kept).

- **`moisture.RUNOFF`, `moisture.RUNOFF_EXPONENT` (check 44):** a share `RUNOFF (soil / capacity)^RUNOFF_EXPONENT` of the rain on land runs off before it reaches the bucket, as in VIC. Not recommended: the bucket's overflow already runs off 31% of the land's rain (Earth ~35%), and runoff adds ~0.7 points.
- **`moisture.LAND_SURFACE_RESISTANCE` (s/m, check 45):** a resistance in series with the air's, 1/(C_E|V|), for evaporation on land only, as in Penman-Monteith. Old code path when 0. **Default 100** (anything from 50 to 200 gives about the same): +1.5-2 graded points over three years at 2,400 pixels (confirmed by an independent pair, years 4-6), and a warmer, less biased land. It doesn't make deserts: they rain back their own evaporation.
- **New pixel field `runoff_total`:** all the water run off the land since the run began (overflow and runoff), kg per m² of land. States saved before it load as before.
- **Also tested, not adopted:** `EVAPORATION_COEFF` 7E-4, with the greenhouse retuned. It equals the resistance on land, but changes the sea too.

## 18. A soil resistance that rises as the soil dries (an option, off) (November 2026)

- New `moisture.SOIL_DRYNESS_RESISTANCE` (default 0). With it, the land's surface resistance is `LAND_SURFACE_RESISTANCE × exp(SOIL_DRYNESS_RESISTANCE × (1 − wetness))`, with wetness as in beta. It is a bare-soil-style resistance that rises steeply as the soil dries (Sellers et al. 1992 have a slope of 4.255). It acts only where LAND_SURFACE_RESISTANCE > 0. At 0 the model is unchanged.
- New check 46 (`check_model.py`): full soil is unchanged, drier soil follows the formula, and the sea is unchanged. All 46 checks pass, and the regression test is unchanged (its baselines are kept).
- Tested at 2,400 pixels for three years with k = 2, 4.255, and 4.255 with a 50 s/m base (DYNAMICS_ASSESSMENT section 20). The score was neutral: the pooled graded scores were 53.5-54.2 against the control's 54.1. The option limits itself (the soil stays wetter), and it trades missing deserts for false ones in Brazil and India. **Not adopted.**
- DYNAMICS_ASSESSMENT section 20 also maps where the graded score is lost on the new defaults. The missing subtropical deserts (~18 of the ~47 points lost) get about twice the rain the Köppen B limit allows.

## 19. Rain evaporates as it falls: on by default (November 2026)

From `DYNAMICS_ASSESSMENT.md`, section 21. **`moisture.RAIN_EVAPORATION` is 4 by default since 4 Nov 2026** (it was 0, which gives the old results).

- **What it does.** Rain falling through unsaturated air below the layers it formed in partly evaporates, most where the rain is light and the air dry. It is the option added in section 10 (check 36); only its default changes.
- **Why.** On Earth at 2,400 pixels over three years:
  - graded 54.0 and biome 45.4, against 53.6 and 44.4 (pooled: 54.7 / 44.3 against 53.5 / 43.1);
  - the Sahara's rain falls from 1.66 to 1.17 mm/day, and the share of North Africa and Arabia made desert rises from 56% to 68%;
  - temperatures and the global rain are unchanged.
- **Checks.** Checks 1-35 and 37-46 run without it, as written (check 36 tests it). All pass.
- **Regression.** The moist regression baseline (an ocean planet) is updated. The dry one is unchanged.
- **The stand-alone program** is rebuilt.
- **Also tested, not adopted:** `CONVECTION_COLUMN_MOISTURE` at 2,400 pixels (critical 0.65-0.75). The deserts get wetter, as at 1,200 pixels (section 13).

## 20. Dry land brighter (an option, off) (November 2026)

- **New `land_sea_processes.DRY_LAND_ALBEDO`** (default 0 = off). With the model's own clouds, the land's albedo rises from `SURFACE_ALBEDO` towards it as the soil dries: `SURFACE_ALBEDO + (DRY_LAND_ALBEDO − SURFACE_ALBEDO) × dryness`, set each step in `surface_properties`.
- **New `land_sea_processes.DRY_LAND_SOIL`** (mm, default 0). At 0 the dryness is 1 − wetness, the evaporation's beta. Above 0 it is 1 − soil water/DRY_LAND_SOIL, so that only nearly empty soil brightens. The dryness is computed in the new `land_dryness`.
- **New `moisture.soil_wetness`**, shared by the evaporation's beta and the albedo. The evaporation is unchanged.
- **New check 47** (`check_model.py`): off, the albedo doesn't depend on the soil; on, full soil is unchanged, drier soil follows the formula (with and without DRY_LAND_SOIL), dry land has DRY_LAND_ALBEDO, and the sea is unchanged. All 47 checks pass, and the regression test is unchanged.
- **Tested at 2,400 pixels** (DYNAMICS_ASSESSMENT section 22): 0.25-0.45, and 0.45 below 25 mm and 10 mm. It cools and dries the land where the model is already dry (the tropics' dry seasons), not the missing deserts: BA35 lost 2.5 graded points over three years, and the 10 mm version was neutral and 0.6 C colder. Even the albedo prescribed from Earth's deserts (a diagnostic, not an option) made none of Australia desert, lost ~1 point, and weakened the Sahara's descent and the Indian monsoon. **Not adopted.**

## 21. Convection over land rains on the air's own temperature (an option, off) (November 2026)

- **New `moisture.CONVECTION_LAND_REFERENCE`** (default 0 = off). Over land, the convection's reference humidity (CONVECTION_RELATIVE_HUMIDITY of saturation) is taken at the temperature `T_ref + share × (T_air − T_ref)`, with share = CONVECTION_LAND_REFERENCE × the pixel's land fraction: 0 on the lifted air's moist adiabat (as before), 1 on the air's own temperature. The reference temperature is unchanged, and so is the sea.
- **Why.** The land's convection rained mostly at night, though its air is most buoyant at midday (DYNAMICS_ASSESSMENT section 24). On the adiabat, the day's heating warms the reference, so the column must hold more water before it rains.
- **New check 48** (`check_model.py`): off gives the same rain as before; the sea columns are unchanged; at 1 the land columns rain more; moist enthalpy is conserved (to 1e-13). All 48 checks pass, and the regression test is unchanged.
- **Tested at 2,400 pixels** (DYNAMICS_ASSESSMENT section 24): a 3-hourly January brings 20-70% more rain into the land's middays, but the night's rain is hardly changed. Two years at 0.5 scored 55.4 then 53.4 graded (pooled 55.0 / 44.5), and at 1.0 53.6 then 54.7 (pooled 54.7 / 45.0), against the control's 54.5 then 52.7. Neutral to slightly better, within the noise; the circulation is unchanged. **Not adopted.**

## 22. Convective downdraughts below cloud base (an option, off) (November 2026)

- **New `moisture.CONVECTION_DOWNDRAUGHT`** (default 0 = off) and **`CONVECTION_DOWNDRAUGHT_RH`** (0.7). Below cloud base, convection relaxes the air this share of the way towards the air of its downdraughts, in the spirit of Betts and Miller (1986), whose scheme had them. The downdraught air comes from the layer of least moist static energy above cloud base. It sinks keeping its moist static energy, with rain evaporating into it to hold its relative humidity at CONVECTION_DOWNDRAUGHT_RH. It is used only where it arrives colder than the air (else it would not sink); elsewhere the air below cloud base is left alone. On, `CONVECTION_MOISTENS_SUBCLOUD` has no effect. New function `moisture.downdraught_air`.
- **Why.** The land's convection rained mostly at night (DYNAMICS_ASSESSMENT sections 24-25). By day the scheme moistened the hot, dry boundary layer towards 70%, and that water counted against the rain. Downdraughts were meant to dry and cool the sub-cloud air instead, so that the day's convection could rain without wetting the deserts.
- **New check 49** (`check_model.py`): off gives the same rain as before; the downdraught air keeps its source's moist static energy (to 4e-16) and is at least 70% humid; on, the sub-cloud layer cools and gains no water; moist enthalpy is conserved; columns dry aloft (30%) don't rain. All 49 checks pass, and the regression test is unchanged.
- **Tested at 2,400 pixels** (DYNAMICS_ASSESSMENT section 25). At 0.5 and 1.0 it cools the sub-cloud air so much that the tropical land's convection turns shallow and its rain halves. At 0.1, and at 0.2 with RH 0.5, a January moves part of the land's rain into the afternoon. Over two years they scored 54.0 / 43.2 and 55.0 / 43.0 (graded / biome, pooled), against the control's 54.2 / 43.8: neutral. They double the Amazon's rain (1.7 to 2.8-3.3 mm/day) but also wet Arabia, Australia and the Kalahari, and the share of desert falls from 15% to 10-12% of land (Earth 27%). **Not adopted.**

## 23. The ocean's thermocline and the heat's return to the western boundary currents (options, off) (November 2026)

All in `ocean.py`. The ocean transport stays off by default (`ocean_transport = false`), and its defaults are unchanged (`HEAT_RETURN = 'sinking'`, `UPWELLING_SOURCE = 'contrast'`, `GYRES = False`).
- **New `UPWELLING_SOURCE = 'thermocline'`:** a 1.5-layer ocean.
  - **The thermocline's depth h comes from the planet's own winds.** In the gyres, Sverdrup's balance gives h² = h_E² + 2fψ/g′. Within about THERMOCLINE_EQUATOR_LATITUDE (8°) of the equator, the zonal stress integrated westward from the eastern coast gives h² = h_E² + 2X/(ρg′). Oceans round the planet and the polar seas get THERMOCLINE_OPEN_DEPTH (300 m).
  - **h follows its target** over THERMOCLINE_DAYS (90), worked out again every THERMOCLINE_EVERY_HOURS (6).
  - **The upwelled water** is the zonal-mean open-sea temperature at its latitude less THERMOCLINE_CONTRAST (15 K) × exp(−(h − 50 m)/THERMOCLINE_SCALE (100 m)), and never warmer than the local surface.
  - Other settings: THERMOCLINE_EAST_DEPTH (h_E, 80 m) and REDUCED_GRAVITY (g′, 0.02 m/s²).
  - New functions `zonal_sea_temperature`, `thermocline_target` and `thermocline_depth`. The depth is kept on the atmosphere (`atmosphere.thermocline`) and isn't saved with the state, so a run restarted from a saved state begins at the target.
- **New `HEAT_RETURN` values:**
  - **'west'** returns the heat the upwelling takes, and the gyres' imbalance, into the gyres' western boundary currents (within GYRE_BOUNDARY_WIDTH spacings of a western coast, in proportion to closeness). An ocean with no gyres falls back to 'sinking'.
  - **'thermocline'** returns it where the surface water sinks over a deep thermocline.
  - New function `western_boundary`.
- **New `RETURN_BY_TRANSPORT`** (with 'west'): each western boundary's share also weighted by its gyre's transport, max(sign(f)ψ, 0), so anticyclonic gyres only, spread over RETURN_SMOOTHING (6) passes of smoothing between neighbouring corners.
- **New `RETURN_EQUATORWARD_OF_WESTERLIES`** (with RETURN_BY_TRANSPORT): only gyres equatorward of each hemisphere's westerlies take the heat. The westerlies' latitude is where the zonal-mean eastward wind stress is greatest, between 20° and 70°. This keeps the heat out of the anticyclonic strip under the polar easterlies along a polar coast (on Earth, Antarctica's: ~0.4 PW). New function `westerlies_latitude`.
- **New check 50** (`check_model.py`), in check 35's ocean under easterly trades and westerlies:
  - at 15-35° the thermocline is shallower in the east than in the west, in both hemispheres;
  - a still sea of one temperature is unchanged, and the ocean's heat is conserved;
  - the heat is returned in the west;
  - with RETURN_EQUATORWARD_OF_WESTERLIES, heat is still conserved and none is returned poleward of 70°.

  All 50 checks pass, and the regression test is unchanged.
- **Cost:** ocean.update takes ~8 ms more per step at 2,400 pixels (~3%).
- **Tested at 2,400 pixels** (DYNAMICS_ASSESSMENT sections 29-30). With the gyres, the thermocline and the transport-weighted west return, the eastern seas are 1-4 K cooler than the western, as on Earth, and the sea temperature RMSE falls from 2.30 to 2.02 K over three years. But the scheme moves ~4.7 PW out of the tropics (Earth ~2.9), and the planet drifts ~2 C warm over ~5 years. **Not adopted.**

## 24. The greenhouse effect from each column's own water: the default (November 2026)

No new physics: the defaults changed, after `DYNAMICS_ASSESSMENT.md` section 32.
- **`[planet] greenhouse` now defaults to `"computed"`** (was `"fixed"`), in `run_settings.py` and `settings.toml`, with the GUI's hint. A settings file that sets `greenhouse_equator` or `greenhouse_poles` but not `greenhouse` still keeps `"fixed"`, as before. To get the old climate, set `greenhouse = "fixed"`.
- **`claude_constants`:**
  - `GREENHOUSE_SCHEME` 'computed';
  - `VAPOUR_GREENHOUSE_ZONAL` 0 (was 1): each column's own water, not the zonal mean;
  - `COLUMN_VAPOUR_OPTICAL_DEPTH` 2.5 (was 1.8);
  - `WELL_MIXED_OPTICAL_DEPTH` 1.0848 (was 0.8678, Byrne and O'Gorman's a): a x 1.25, so that `greenhouse_gases` stays 1 for Earth. Section 32 tested 1.2 and 1.3 (as `greenhouse_gases`).
  - `VAPOUR_GREENHOUSE_DAYS` stays 365: the water's yearly running mean.
- **Why:** a dry column now holds in less heat and radiates more to space. Global rain falls from ~4.0 to ~3.3 mm/day, and the score rises ~2 points (biome and graded) over two years in three runs at 2,400 pixels. The zonal-mean version only matched the fixed greenhouse.
- **A planet without water** (moisture off, or no seas, as the flat all-land planet of `settings.toml`) now has only the well-mixed gases' greenhouse effect, so it is far colder (that planet: ~10 C against ~42 C with `"fixed"`, 2 m air, second year). For such a planet, use `"fixed"` (a dry planet: 6 and 1.5) or raise `greenhouse_gases`.
- **`check_model.py`:** checks 33 and 41 now set the fixed greenhouse effect (their energy budgets hold the opacity fixed through the step). All checks pass.
- **Regression baselines** (dry and moist) updated: both runs use the default greenhouse effect.
- **Safety tests from scratch** (1,200 pixels, two years, `main.py`): the Earth settings show no runaway (second year: 2 m air 12.1 C with `"computed"` and `"fixed"` alike; rain 3.5 against 4.0 mm/day; tropical land ~4 K warmer and a little drier, soil water ~80 against ~90 mm), and the flat all-land planet of `settings.toml` is steady at ~10 C (~42 C with `"fixed"`).
- The stand-alone program was rebuilt.

## 25. Only high clouds hold in longwave radiation (an option, off) (November 2026)

- **New `claude_constants.CLOUD_LONGWAVE_HIGHEST_SIGMA`** (default 1 = all clouds, as before). With `CLOUD_LONGWAVE_DEPTH` above 0, only the cloud in layers above this sigma holds in longwave radiation. It is used in all three longwave paths (the bands, the computed one-band greenhouse effect and the fixed one), through the new function `thermodynamics.longwave_clouds`.
- **Why.** A low cloud's top is about as warm as the ground, so it changes the OLR little but adds to the downward longwave. With all clouds holding in longwave, the low clouds of the storm tracks and the poles warm the ground and melt the sea ice. Above sigma ~0.5, the clouds give the tropics their high clouds' greenhouse effect, and its change as the clouds move, which offsets their reflection of sunlight (DYNAMICS_ASSESSMENT section 33).
- **New check 51** (`check_model.py`): at 0.5 the optical depth is the same as with the clouds below sigma 0.5 taken away (for the longwave only), no layer is more opaque than with all the clouds, and the downward longwave at the ground is less. All 51 checks pass, and the regression test is unchanged.
- **Tested at 2,400 pixels** (DYNAMICS_ASSESSMENT section 33): with `CLOUD_LONGWAVE_DEPTH` 1 above sigma 0.5 the tropical clouds' feedback turns negative, as on Earth, and the Sahara's OLR reaches Earth's (~294), but the poles warm by 3-5 K, the Sahara gets wetter and the biome score falls by ~3 points; above sigma 0.35 (depth 2) by ~2.3; with a gentler cloud ramp (`CLOUD_RH` 0.6, depth 0.5) by ~3. After five years none of them makes the planet less sensitive to a change in sunlight than the default. **Not adopted.**

## 26. The ocean's overturning circulation for the slab sea (an option, off) (December 2026)

- **New module `overturning.py`** and setting `[physics] ocean_overturning` (`"off"`, the default; `"latitudes"`; `"coldest"`), with `overturning_strength` (Sv, default 20). It moves heat in the slab sea from the warm seas to the cold ones, conserving energy: a volume of water upwells over the upwelling region and is cooled to the temperature of the water that sank; the heat goes back to the return region, melting the sea ice from below first. The cold seas are found from 30-day running means.
  - **`"latitudes"`** (Earth-like planets): upwelling within 15 degrees of the equator, sinking from the open sea poleward of 50, the heat back to all the sea poleward of 35, each hemisphere separately.
  - **`"coldest"`** (any planet, no geography assumed): sinking from the coldest 10% of the open sea, upwelling over all the open sea, the heat back to the coldest 25% of the open sea (the ice edge).
- Called each step after `land_sea_processes.update` (`simulation.py`). New pixel field `overturning_heat_flux` (W/m², saved in the states). The settings are in `run_settings.py`, `settings.toml` and the GUI's physics settings.
- **New check 52** (`check_model.py`): off changes nothing; in both modes the energy (the sea's heat plus the ice melted) is kept to ~1E-11 of the heat moved, the ice melts and the tropical sea cools. All checks pass, and the regression test is unchanged.
- **Tested** (DYNAMICS_ASSESSMENT section 38): on Earth it warms the planet (the clouds amplify it), so it settles only with `greenhouse_gases` lowered to ~0.88-0.90 (`coldest` 40 Sv: 16.5 C, 1.75 PW out of the tropics; `latitudes` 20 Sv: ~2.3 PW, Earth's shape), and scores about as the model without it. On a tidally locked aquaplanet `coldest` keeps the day side open (33-35 C) where without it the ice covers it. Started from scratch at 0.90, Earth settles in a colder climate (13 C, the Southern Ocean frozen) than when carried on from a warm state. **Not adopted as a default.**

- **A warning** (`overturning.check_latitudes`, added 2-3 Dec). `"latitudes"` assumes an Earth-like planet, so it prints a warning once, suggesting `"coldest"`, when the axial tilt is above 45 degrees. Once the running means have settled (after 60 days) it also warns when a hemisphere has no sea poleward of 50 degrees, when its polar sea is not colder than its tropical sea, or when over a quarter of the tropical sea is frozen (as on a tidally locked planet). On saved states it says nothing for Earth and warns for the locked planet.

## 27. Snow on land (an option, off) (December 2026)

- **New module `snow.py`** and setting `[physics] snow_on_land` (false). Where the 2 m air over land is below freezing (`SNOWFALL_TEMP`, 0 C), the land's precipitation is kept as snow (`snow.catch`, called from `moisture.rain`). It goes into a new pixel field `snow` (kg of water per m² of land, i.e. mm), up to `SNOW_MOST` (2,000 mm); the rest runs off, as glaciers flow away.
- **Melting** (`snow.update`, each step after the ground's temperature is updated): the ground's heat above 0 C melts the snow. The latent heat (3.34E5 J/kg) is taken from the ground, and the water goes to the soil (what would overfill it runs off).
- **Albedo** (`snow.add_albedo`, at the end of `land_sea_processes.surface_properties`): the land's albedo rises toward the snow's in proportion to its depth, fully at 20 mm (`SNOW_MASKING_DEPTH`).
  - The snow's albedo is 0.65 in the open (tundra, ice sheets) and 0.35 where forests stand above it.
  - It falls toward 0.45 as the ground warms from −10 to 0 C (melting snow).
  - Forests are where the warmest month is above 10 C, Köppen's tree line. New pixel fields: `month_temp`, a 30-day running mean of the 2 m air, and `warmest_month`, its yearly peak, which falls 5 K a year so that it follows a changing climate.
  - On a start without them (a state saved without snow), the warmest month starts 30 K above the 2 m air, so that the forests are not first taken for tundra.
- `regrid.py` keeps the snow non-negative and on land only. The settings are in `run_settings.py`, `settings.toml` and the GUI's physics settings, with the water processes.
- **New check 53** (`check_model.py`): off changes nothing; the snowfall's water is kept; the heat of melting equals the latent heat of the snow melted (to ~6E-13); the water is kept through melting; the albedo of open and forest snow is exact. All 54 checks pass, and the regression test is unchanged.
- **Why:** without snow all land reflects 13% of the sunlight, so the Antarctic interior was scored as tundra, and the winter continents absorbed as much sunlight as a forest in summer.
- **Tested** (DYNAMICS_ASSESSMENT sections 41-42): +3 to +4 biome alone. With the default greenhouse it cools the planet ~0.4 K a year through the Arctic sea ice, so it needs `greenhouse_gases` ~1.03 alone, or ~1.06 with convective momentum transport. **The default since 9 Dec 2026** (section 29).

## 28. Convective momentum transport (an option, off) (December 2026)

- **New function `moisture.convective_momentum_transport`** and setting `[physics] convective_momentum_transport` (false), called in `moisture.rain` straight after the convection.
  - Where deep convection rains (`convection_top` < 1), the wind on each boundary (both components) is relaxed toward its mass-weighted mean over the layers the convection spans (the deeper of the boundary's two pixels'), over `CMT_TIMESCALE` (12 hours).
  - The column's momentum is kept. The kinetic energy lost returns as heat to the two pixels (a pixel's share is the mean over its boundaries).
- **Why:** the updraughts and downdraughts of deep convection carry momentum (Gregory et al. 1997), and the model had none. On an aquaplanet, without it the tropical upper winds superrotate and the eddies' momentum flux runs equatorward; with it the trades, westerlies, subtropical highs and dry subtropics appear (DYNAMICS_ASSESSMENT section 41).
- **New check 54:** the column's momentum is kept, the wind is mixed toward its mean (to ~3E-15), the layers above the convection are unchanged, and the air is warmed by the energy lost.
- **Tested on Earth:** the winds barely change, but the excess rain falls (stations ×1.44 to ×1.1) and the biome score rises ~3 points over three years. It dries the monsoons too. **The default since 9 Dec 2026, with snow on land** (section 29).

## 29. Snow on land and convective momentum transport on by default, with `greenhouse_gases` 1.06 (December 2026)

- **New defaults:** `[physics] snow_on_land = true` (`snow.SNOW_ON_LAND`), `[physics] convective_momentum_transport = true` (`moisture.CONVECTIVE_MOMENTUM_TRANSPORT`), and `[planet] greenhouse_gases = 1.06` (`claude_constants.GREENHOUSE_GASES`), in the modules, `run_settings.py` and `settings.toml`. The GUI's explanation of the greenhouse gases now gives Earth's as 1.06.
- **Why:** over five years from the same settled state the two options together score 51.9 / 58.7 (biome / graded) at 1,200 pixels against the previous default's 46.1 / 55.7, 51.8 / 58.6 against 46.6 / 56.0 at 2,400, and 52.4 / 58.8 against 47.8 / 56.5 at 4,800 (DYNAMICS_ASSESSMENT sections 41-42). The snow cools the planet through the Arctic sea ice, and 1.06 holds the 2 m air steady at 1,200 pixels. At 2,400 pixels the planet still cools slowly (~0.1 K a year), and ~1.07 may suit it better; at 4,800 it cools ~0.4 K a year with either default.
- **For a planet without water** (or with both options off), 1.06 holds in ~3.7 W/m² more than 1: set `greenhouse_gases` 1 to keep the previous calibration.
- **`check_model.py`:** check 44 (runoff) now sets snow on land off, since it checks that all the rain reaches the soil (check 53 checks the snow). All 54 checks pass.
- **Regression baselines** (dry and moist) updated: the moist run has the convective momentum transport, and both the greater greenhouse gases.
- **Unchanged:** runs carried on from a state saved without snow start with no snow, and with the warmest month 30 K above the 2 m air (`snow.WARMEST_MONTH_START`).
