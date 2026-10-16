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

Changes made after this folder was first shared, in the same three groups. `NEXT_STEPS.md` has more detail on each, and on what was found while testing them.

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
