# Likely next steps

The "dry dynamical core" is stable and tested. This is the part that moves air around and handles heat, without water. Section 2 (infrastructure) is now done too: runs are set up in a settings file, can be saved, resumed, and spun up at low resolution, and are checked automatically.

The next steps fall into four groups:

1. finishing touches to the dry core: angular momentum (1.4), the radiation (1.5), the default resolution (1.6) and energy conservation (1.7) are done;
2. infrastructure (done);
3. new physics and features;
4. speed.

Each step below has a rough size:

| Size | Meaning |
|---|---|
| **S** | a day or two |
| **M** | about a week |
| **L** | several weeks, including testing |

Each step also lists what it depends on.

## Suggested order at a glance

```
 1. Realistic ground heat capacity           DONE
 2. Better horizontal advection              DONE
 3. Curvature terms; smoothing fix           DONE
 4. Save/load, spin-up, settings, tests      DONE
 5. Angular momentum: TRiSK winds            DONE (1.4)
 5a. Calibrate the radiation                 DONE (1.5)
 5b. Default resolution 1200                 DONE (1.6)
 5c. Energy conservation                     DONE (1.7)
 6. Seasons                                  DONE
 7. Land/sea and terrain maps                DONE (3.1)
 8. Terrain in the dynamics                  DONE (3.2)
 8a. Uneven layers: a resolved stratosphere (M)   ─► next dynamics task (1.8)
 9. Water vapour and rain                    (L)   ─► after 7; review the old wind scheme first
10. Clouds and separate greenhouse gases     (L)   ─► needs 9
11. Faster timestepping                      (M-L)  independent; makes everything at high resolution cheaper
```

---

## 1. Finish the dry core

### 1.1 Realistic ground heat capacity: DONE
Raised from the stress-test value of 1E5 to 1E6 J m⁻² K⁻¹, typical of land (`GROUND_HEAT_CAPACITY` in `claude_constants.py`). The daily swing in tropical ground temperature fell from about 60 K to about 10 K, and the hottest midday ground from about 350 K to 320 K. This is the first step towards an ocean: a simple "slab ocean" is the same idea with a much larger value, about 2×10⁸, equivalent to 50 m of water.

**Still open:** the ground stays 15–18 K warmer on average than the lowest layer of air. That isn't the heat capacity. The ground–air heat exchange is weak in light winds, and with no water there's no evaporation to carry heat away, which on Earth carries more heat than direct heating of the air does. Water vapour (3.3) is the main fix; the heat-exchange coefficient is worth revisiting with the land/sea map (3.1).

### 1.2 Less diffusive horizontal advection: DONE
Heat was carried sideways by a simple, very robust scheme ("first-order upwind") that smears features out. The default is now a second-order scheme that estimates the value at each boundary from the upwind pixel's value and gradient, limited so it can't overshoot (`HORIZONTAL_ADVECTION_ORDER` in `simulation.py`; set it to 1 for the old scheme). Carrying a smooth blob once around the planet keeps 70% of its peak instead of 16% (`check_model.py`, check 7). Weather systems now form at lower resolution and sooner (at 1,200 pixels, from about day 40 instead of 55), and are about twice as energetic.

**Still to do:** compare the jets against the published Held and Suarez (1994) benchmark (after 1.4).

### 1.3 Curvature terms and smoothing: DONE
- **Curvature terms:** the wind is now advected as a 3D vector (`dynamics.wind_advection`), which includes the terms that arise because east and south point in different directions around a sphere. A steadily rotating atmosphere in balance had a leftover force of 5×10⁻⁵ m/s² at every resolution without them; with them, it shrinks from 3×10⁻⁶ at 150 pixels to 4×10⁻⁸ at 2,400, as it should.
- **Over-damping where pixel sizes change:** the smoothing's links are now weighted by the local pixel spacing instead of 1/distance². It damped the ring where small pixels meet large ones 8–14× harder than elsewhere; now within 2×.
  - **But that over-damping was doing a job.** Long tests found refined grids then blew up, days to months after weather systems formed in the refined region. The cause: in the transition ring, the gradient stencils are lopsided and give the point itself 10–25× more weight than anywhere on a uniform grid, which makes the momentum advection's spurious growth that much faster. The fix targets this directly: each boundary's smoothing is increased in proportion to its stencil's self-weight, where that exceeds the largest value on uniform grids (so uniform grids are exactly unchanged). Refined grids then ran 60–240 days without problems.
  - **Then fixed at the root:** grids with extra points are now smoothed (1.4), making the change in pixel size gradual; the largest self-weight falls to ~3.3, and the brief wind spikes (up to ~100 m/s) seen on abruptly refined grids are gone (peak winds ~37 m/s in 100-180 day runs).
- **Better timestepping (RK3): decided against for now.** It would be more accurate, but harder to follow, which matters for a teaching model.

### 1.4 Angular momentum and the 'TRiSK' winds: DONE
**The problem was** that the model created westerly angular momentum (the "spin" of the atmosphere around the planet's axis) that the equations say shouldn't exist: ~0.1 m/s per day of equivalent uniform eastward acceleration at 150 pixels, from the Coriolis term not matching the movement of air between pixels. Together with the sponge (which then damped the whole wind), it made the surface winds easterly at almost every latitude.

**What was done** (October 2026):
- **The 'TRiSK' arrangement of the winds** (Thuburn et al. 2009, Ringler et al. 2010; `trisk.py`, `dynamics.update_winds_trisk`), now the default (`momentum_scheme = "trisk"`; the old scheme stays as `"rbf"`). Only the wind across each boundary is stepped forward; the momentum equation is in vector-invariant form; the Coriolis force is built from the same flow of air as the continuity equation, with weights that make it do no work. Checked exactly on the grid: areas, curl(grad) = 0, the weights' antisymmetry (1e-15), and a balanced flow staying balanced. It is ~40% faster than the old scheme.
- **Very short boundaries** (where four pixels almost meet; down to 1/1000 of the distance between pixel centres) are merged out of the dynamics (below 1% of that distance). The wind across them was free to drift to ~90 m/s. Merging more (up to 10%) made the pressure force create angular momentum.
- **The hyperviscosity was rebuilt** for the new winds, and two problems were found and fixed: setting its strength from the shortest boundaries left ordinary noise far too weakly damped (it grew to 70 m/s); and on a sphere del^4 damps the solid-body rotation of the whole atmosphere, which carries all of its net angular momentum (this took out ~0.07 m/s per day at 150 pixels, ten times more than the numerical source) - fixed, as in spectral models, by shifting the Laplacian by 2/R^2.
- **The hyperviscosity was 10x too strong for TRiSK** (0.1 days, needed by the old scheme): it damped weather systems at 1200 pixels within ~1 day. In the Held and Suarez (1994) benchmark this gave eddies 3-5x too weak and a spurious westerly wind over the equator. With 1 day (`TRISK_HYPERVISCOSITY_TIMESCALE`) the benchmark matches theirs well at 1200 pixels: eddy-driven jets of ~25 m/s near 45 degrees, surface westerlies at 35-65 degrees (up to +5 m/s), trade winds of -6 m/s, eddy momentum flux ~45 m^2/s^2, and no superrotation.
- **The sponge now damps only the waves** by default (`sponge = "waves"`), keeping the jets' angular momentum.

**What remains:** the scheme still creates a little angular momentum, ~0.015 m/s per day on average at 150 pixels in a balanced climate (from -0.002 to -0.030 over 30 days, varying with the weather), from the advection of the wind by itself (TRiSK's vorticity term). The Coriolis and pressure forces are close to exact. To balance it the surface winds need be only ~0.1 m/s more easterly, so it no longer matters for the climate; check 12 measures it (over 30 days; tolerance 0.04, against the original ~0.1). Its size shrinks only slowly with resolution, because TRiSK's rebuilt along-boundary wind is only ~1-3% accurate on these grids (which are not exactly 'centroidal'), and that error converges slowly; a more accurate reconstruction (e.g. Peixoto 2016) would be the next step if it ever matters.

### 1.5 Calibrate the radiation: DONE
The atmosphere was ~20 K too cold (mean 222 K) and too stable, so weather systems were weak. The cause was the forcing, not the dynamics: the sunlight (LUMINOSITY) was 1000 W/m^2 rather than Earth's 1361, and the greenhouse effect (longwave optical depth) was 4 everywhere rather than larger in the moist tropics. Both are now planet settings (`star_brightness`, `albedo`, `greenhouse_equator`, `greenhouse_poles`), so fictional planets can be set up from physical properties. With Earth's values (1361 W/m^2, albedo 0.3) and Frierson et al.'s optical depths (6 at the equator, 1.5 at the poles), the planet absorbs 238 W/m^2 as Earth does, and settles at a global-mean surface air temperature of 288 K (600 pixels, with seasons, a year's average), with the ground ~300-313 K at the equator and ~250 K at the poles. `thermodynamics.energy_budget()` reports a planet's global energy budget and temperatures.
Remaining: the ground is ~11 K warmer than the air above it (on Earth ~1-2 K), because without water the ground cannot lose heat by evaporation (~80 W/m^2 on Earth); this should come right with 3.3. And the outgoing radiation is ~5 W/m^2 less than the sunlight absorbed in a settled climate, partly from the energy leaks in 1.7.

### 1.6 Resolution: 150 pixels is too coarse for a realistic circulation: DONE (default now 1200)
At 150 pixels (~1850 km between pixels) the jets are close to the grid scale, the hyperviscosity damps them within hours, and every test gives easterly surface winds at all latitudes and an equatorial jet aloft. With the Held-Suarez heating, 600 pixels is borderline, 1200 pixels is good, and 2400 pixels is close to Held and Suarez's published climate. The default grid is now 1200 pixels (see settings.toml for the spin-up), and 150 pixels remains useful for quick tests and teaching the mechanics.

### 1.7 Energy conservation: DONE
**The problem.** With radiation, friction, the sponge and hyperviscosity all switched off, the total energy (heat of the air plus kinetic energy) should stay constant; it gained ~1.3 W/m^2 (150 pixels). And in a normal run, the ~1.5 W/m^2 of kinetic energy removed by friction, the sponge and hyperviscosity simply disappeared. An energy budget that split every step into its parts showed where: the transport of heat (+0.8-0.9 W/m^2: temperature was advected in 'advective' form), the conversion between heat and motion (+0.45-0.6: the compression heating was not calculated from the same quantities as the pressure force's work), the transport of kinetic energy (-0.06 to -0.15), and the Coriolis term (-0.06 to -0.13).

**What was done** (for the 'trisk' scheme; the 'rbf' scheme is unchanged):
1. **Heat from dissipation:** the kinetic energy removed by friction, the sponge and hyperviscosity heats the air where it is lost (`dynamics.update_winds_trisk`).
2. **Flux-form transport of heat:** heat is carried across each boundary and between layers with exactly the continuity equation's flow of air (`advection.calculate_advection` / `calculate_vertical_advection` with `conservative=True`), so the transport conserves it exactly and a uniform temperature stays uniform. The same code will carry water vapour (3.3).
3. **Energy-consistent compression heating:** calculated with the winds, from the same terms as the pressure force (`dynamics.conversion_heating`): the R T d(ln ps)/dn part shared between the two pixels of each boundary, the geopotential part in the form of Simmons and Burridge (1981), which matches the model's hydrostatic equation.
4. **The Coriolis term and the vertical advection of the wind:** the small kinetic energy the Coriolis term creates (its flow of air carries the upwind pixel's surface pressure, to match the continuity equation, while the kinetic energy is weighted by the mean of the two pixels), and the kinetic energy removed by the upwind vertical advection of the wind, are both measured each step and taken from (or returned to) the heat of the air.

**Results:** with radiation off (friction, sponge and hyperviscosity on), the total energy changes by ~0.01 W/m^2 (check 13; was ~1.5), the error of stepping forward in time. A uniform tracer stays exactly uniform, and the total of any tracer is conserved to rounding error (check 14). The angular momentum created by the numerics is about unchanged (~0.015 m/s per day on average, check 12).

**Lessons from the attempts that failed** (each found by the long runs, not by the checks):
- *Compression heating from the wind at the middle of the step* (whose kinetic energy changes by exactly the pressure force's work) conserved energy to rounding error, but the temperature then lagged the motion, and fast gravity waves near the model top grew without limit within days. It is calculated from the new wind (the one the continuity equation uses).
- *The mean surface pressure of the two pixels in the continuity equation's flow of air* (which would make the Coriolis term do no work, with no correction) made the model unstable in very strong winds (~100 m/s, in a planet tilted by 90 degrees): carried without the upwind pixel's damping, the simple forward timestep amplifies it. And using the mean in the Coriolis term alone (with upwind in the continuity equation) brought back the angular momentum source of 1.4 (~0.1 m/s per day). Hence the correction in 4.
- *The energy-conserving centred vertical advection of the wind* (Simmons and Burridge 1981) made the winds grow without limit where air crossed more than about half a layer per timestep, in very strong convection. It is upwind, with its small loss of kinetic energy returned as heat.

---|---|---|
| Transport of heat: horizontal + vertical advection + change of mass | +0.89 / +0.80 | Temperature is advected in 'advective' form (-v.grad T, and the vertical scheme similarly), which moves heat without conserving it: the heat carried into a pixel is not exactly what leaves its neighbour |
| Conversion: work done by the pressure force + heating by compression | +0.60 / +0.45 | The compression heating in the temperature equation (kappa T omega/p) is not calculated from the same discrete quantities as the pressure force's work on the wind, so the kinetic energy gained is not exactly the heat lost |
| Transport of kinetic energy | -0.15 / -0.06 | A small inconsistency in the vector-invariant form's kinetic energy terms |
| Coriolis force | -0.06 / -0.13 | The Coriolis term's flow of air uses the upwind surface pressure (as the continuity equation does) while the kinetic energy is weighted by the mean, so it does a little work |
| Time-stepping | ~0 | |

And in a normal run, a fifth item, larger than any of these: **the kinetic energy removed by surface friction, the sponge and hyperviscosity (~1.5 W/m^2) simply disappears**, instead of warming the air as friction does in reality. Altogether these are ~1% of the energy flowing through the climate (perhaps ~1 K in global-mean temperature), but for a teaching model energy budgets should close.

**Proposed fixes, in order:**
1. **Heat from dissipation (S, easy, the largest item).** Return the kinetic energy removed by friction, the sponge and hyperviscosity as heat, to the layer (and pixels) where it is lost: dT = -dK / cp. Standard in climate models (e.g. Becker 2003).
2. **Flux-form ('conservative') advection of potential temperature (M).** Carry the heat (as ps x theta) across each boundary with exactly the flow of air the continuity equation uses (and up and down with its vertical flow), with a limiter to avoid new maxima and minima. This conserves heat by construction, and keeps a uniform temperature uniform. **It is also what water vapour will need** (its total must be conserved exactly), so it is worth doing before 3.3: the same code would carry both. (An early version of a flux form blew up, but it was not consistent with the continuity equation; this one would be.)
3. **Energy-consistent compression heating (M-L).** Calculate kappa T omega/p from the same discrete pieces as the pressure force: its horizontal part from the flow across each boundary times the same difference in ln(ps) and the same boundary temperature, shared between the two pixels; its vertical part as in Simmons and Burridge (1981), whose vertical scheme the model already uses for hydrostatic balance. Then the kinetic energy gained by the pressure force is exactly the heat lost.
4. **Coriolis and kinetic energy consistency (S).** Weight the kinetic energy at each boundary by the same surface pressure the flow of air uses (or vice versa), so that the Coriolis term does no work at all.

### 1.8 Uneven layers: a resolved stratosphere (M)
**The problem.** The 20 layers are evenly spaced in sigma (each 5% of the surface pressure, ~50 hPa), and the lid is at zero pressure, so the top layer spans everything above ~50 hPa (~20 km up): the whole upper stratosphere is one layer, and the stratosphere two. Seen in the verification runs (October 2026, 2000 pixels), all in that top layer:
- Earth's winter vortex over Antarctica, ~150-230 m/s;
- on a cold Mars-like planet, a zonal-mean jet that ran away (200 m/s, then >1000 m/s in half a day) until the zonal mean was damped slowly too (`dynamics.SPONGE_MEAN_FRACTION`);
- over Arrakis's 9.5 km mountains, top-layer winds swinging between ~110 and ~210 m/s, probably mountain waves reaching the lid.

**To try:** layers evenly spaced in sigma through the troposphere (much as now), and thinner ones above, evenly spaced in ln(pressure), e.g. 6-8 between ~100 and ~1 hPa (26-28 layers in all; the run time grows with the number of layers, ~30-40% more; the timestep is set by the horizontal spacing, so wouldn't change).
- `grid.vertical_grid` makes the layers; a setting would choose the spacing. The hydrostatic equation (Simmons and Burridge) and the energy-conserving terms work with any spacing, and `regrid.change_levels` already moves a run between sets of layers.
- The sponge (`SPONGE_BOTTOM`, sigma 0.2) would then act over several thin layers, as intended, and mountain waves could spread out and break with height rather than piling up in one layer.
- Test: the Held and Suarez benchmark (jets, surface winds), the checks, and one of the verification runs (Earth, or Arrakis), comparing the top-layer winds.

**Limit:** in this dry, grey model the stratosphere has no ozone heating, so it won't warm with height as Earth's does: the gain is in the dynamics (vortex, waves, sponge), not a realistic stratospheric temperature. That would need shortwave absorption aloft (with 3.4).

---

## 2. Infrastructure: DONE

### 2.1 Save and load the model state: DONE
`saving.py` saves every variable, the model time and how the grid was made in one compressed numpy file (`.npz`), with a format version number, and loads it again. A run saved, loaded and carried on gives exactly the same results as one that wasn't interrupted (this needed two small fixes, so that building the same grid twice gives exactly the same numbers). The files can also be opened without the model (`np.load`) for analysis.

### 2.2 Spin up at low resolution, then switch to high resolution: DONE
`regrid.py` moves a model state onto a different grid (pixels and/or layers): every variable is interpolated, the wind as a 3D vector, the vertical in ln(σ), the atmosphere's total mass is kept exactly, and small random temperature disturbances start off weather systems. In a settings file:

```
[spin_up]
days = 60          # days on the cheaper grid first (0: none)
points = 150       # the cheaper grid
levels = 20
seed_noise = 0.1   # kelvin: disturbances that start weather systems on the new grid
```

Tested: after the switch the climate (averaged over days 100–120) matches a run started at high resolution from rest, to within the natural variability (0.6–0.7 K and 1 m/s rms), and the runs take 28 instead of 49 minutes (1,200 pixels) or 64 instead of 100 minutes (2,400 pixels). There is no "shock" at the switch. Weather systems form 10–12 days after it, whatever the noise (0 to 1 K): interpolation leaves enough small disturbances. Switching layers (20 to 40) works too.

A run can also carry on from a saved state at a different resolution (set `run.start_from` and a different `[grid]`). Not yet possible from a settings file: adding extra points in one region (`build_atmosphere(n, extra_points=...)` and `regrid.change_resolution` support it).

### 2.3 Regular output and run configuration: DONE
- One **settings file** (`settings.toml`, explained line by line) holds everything about a run: grid, run length, spin-up, output, physics switches and the planet (radius, day length, gravity, sunlight). A misspelt setting is an error, not silently ignored. `python main.py my_run.toml` runs it; `examples/` has three.
- The state (and a picture of the plot) is **saved every 10 days** by default.
- The **GUI** (`python main.py --gui`) shows the settings in a form, which can be changed or saved as a new settings file, then runs the model in the window, with buttons to run, pause, step forwards and back, and save the state. (It also fixes two older problems: the window froze while running, and the number-of-points slider was ignored.)
- The **timestep is chosen automatically** for each grid (the longest stable one, up to 17 minutes), so changing resolution needs no other changes.

### 2.4 Automated testing: DONE
- `.github/workflows/model_checks.yml` runs on every push and pull request (Python 3.11 and 3.13).
- `check_model.py` now has 11 checks (~30 s), including advection, the curvature terms, saving and loading, changing resolution, and that `settings.toml` matches the defaults.
- `regression_test.py` runs 10 days and compares with a saved baseline (`regression_baseline.npz`); different Python/numpy/scipy versions differ by ~1e-8, far inside the tolerance (1e-5), while any real change to the physics fails it. After an intended change: `python regression_test.py --update`.

---

## 3. New physics and features

### 3.1 / 3.2: DONE (October 2026)
Terrain and seas from pictures (`terrain.py`, settings `[terrain]`, the GUI's Terrain tab; see the model README, Terrain). Land and sea differ in heat capacity and surface friction, not albedo (the planet's albedo also stands for its clouds, so it waits for 3.4). Still to do from the plan below: the ground-air heat-exchange coefficient per surface type (one value for now), and ocean heat transport. Sea ice is in, crudely (`land_sea_processes.py`: frozen at or below 271 K, open above, at once; no heat of freezing). Snow cover on land would go in the same file, in the same way.

**Over steep slopes**, the reference-atmosphere correction (`dynamics.reference_pressure_force`) cuts the spurious winds over a test mountain ~15-fold, but some remain where the temperature departs from the planet's mean at each pressure (in the hardest test, with no radiation to damp them, ~2 m/s after 10 days over a 5 km mountain two pixels wide).

**Open problem: Antarctic winter winds.** In Earth runs at 1200 pixels the winds over the edge of the Antarctic ice sheet reach 70-100 m/s near the ground by midwinter (~20-25 m/s on the same planet without terrain; 20-30 m/s observed), and ~180 m/s near the model top. Tried, with little effect on this: a reference made from each pair of neighbouring pixels (rather than the planet's mean), and the pressure force on surfaces of equal pressure (interpolating each column's geopotential); stronger terrain smoothing (0.3) lowered it ~25%. The likely cause is the surface friction: the downslope push on the cold air (~0.004 m/s^2) is balanced by Held and Suarez's 1-day damping only at hundreds of m/s, where Earth's katabatic winds are held to 20-30 m/s by strong drag in a shallow layer. **Done:** a bulk surface drag (~ |v| v; `dynamics.quadratic_drag_rate`), over land only by default with terrain ('mixed'): the Antarctic near-ground winds fell to a mean of 16 m/s (largest 66) in 50-day averages, while the ocean's westerlies were kept (the bulk formula over the sea too damped them, from ~10 to ~3 m/s). Next: a drag coefficient that depends on the stability of the air, and mixing of momentum within the boundary layer; both are also needed for evaporation (3.3).

**Open problem: southern surface winds.** With terrain, Earth's southern mid-latitude surface winds come out easterly (40-50 S, ~-7 m/s) and its southern trade winds westerly, with the upper jet at ~75 S on the edge of Antarctica; without mountains they were Earth-like. Expected to improve with moisture (3.3), which should cool the seas and move the strongest temperature contrast off the ice sheet's edge: check it again then. If it remains: test the land drag, and the ice sheet's edge itself (e.g. Earth with terrain but Antarctica flattened).

**Extra pixels for the terrain** pay off less than they might, because the smallest pixels set the timestep everywhere; with local timestepping (step 11) they would be much cheaper.

### 3.1 Land/sea map uploaded by users (M, plus L for a full ocean) (the original plan)
**Already in place:** surface albedo (reflectivity) and ground heat capacity are stored separately for every pixel, so they can differ between land and sea.

**To add:**
1. **Read a map.** Accept an image in a standard latitude–longitude layout, for example a PNG where blue means sea. Look up the colour at each pixel's centre. Pixels are irregular, so averaging the image over each pixel's area is better than taking a single point. The pixel outlines are already known from grid construction.
2. **Set surface properties per surface type:**
   - albedo;
   - heat capacity (ocean much larger: see 1.1);
   - surface friction (rougher over land);
   - the ground–air heat-exchange coefficient.
   The friction and heat-exchange settings are currently single numbers in `claude_constants.py`, and would become per-pixel arrays.
3. **Later (L):** let ocean heat move sideways ("ocean heat transport"), and include sea ice.

With water vapour (3.3), the sea also becomes the main source of moisture.

**Resolution:** coastlines will be only as detailed as the pixels: at 150 pixels each is about 1,850 km across. `extra_points` can add resolution over a continent of interest.

### 3.2 Terrain: mountains (M, after 3.1)
The model's vertical coordinate (σ, pressure as a fraction of surface pressure) follows the terrain, so mountains fit in naturally:
- read a height map in the same way as the land/sea map;
- set the ground-level geopotential (currently zero everywhere) from the height;
- start with lower surface pressure over high ground.

**Known difficulty:** over steep slopes, this kind of coordinate computes the sideways pressure force as the small difference of two large terms, which creates spurious winds. Standard remedies are to smooth the terrain to the grid's resolution, and to test with a resting atmosphere over a mountain (it should stay at rest; this would be a new check). Adding extra pixels around major mountain ranges, as the README suggests, helps here.

### 3.3 Water vapour, evaporation and rain (L)
**Before starting:** review the old 'rbf' wind scheme (kept for comparison; `dynamics.update_winds_rbf`) and decide whether to remove it, so that moisture is only added to one scheme.

This is the largest and most valuable addition, and needs several pieces:

1. **Water vapour as a carried quantity.**
   - The advection code already handles any quantity (`advection.calculate_advection(atmosphere, "tracer")`).
   - The vertical scheme already conserves totals exactly.
   - Horizontal transport of water must also conserve the total exactly: no model should create or destroy water. That means switching it to a "flux form", which counts what crosses each boundary in mass-weighted amounts, reusing the boundary values from the less diffusive scheme in 1.2.
2. **Evaporation** from the surface, using the same kind of formula as the existing ground–air heat exchange; mainly from the sea, so it pairs with 3.1. This will also fix the seas' temperature: with no evaporation they are far too warm (310-328 K in the tropics and subtropics after a year's spin-up, ~20-35 K above Earth's), since evaporation is how Earth's oceans lose most of their heat (~100 W/m^2).
3. **Condensation and rain.** When air is saturated, remove the excess water as rain and release the stored latent heat into the air. This is a big energy source in the real atmosphere.
4. **Moist convection.** The existing dry convection scheme stays for dry air. Moist air needs its own scheme, because rising moist air releases heat as it condenses. The natural choice is the "simplified Betts–Miller" scheme from the same paper the radiation is based on (Frierson et al., 2006), or the simpler "moist convective adjustment" (Manabe, 1965).
5. **Radiation: couple the greenhouse effect to the water vapour.** Water vapour is the main greenhouse gas. At present its effect is imitated by a fixed latitude profile of optical depth (`greenhouse_equator` 6, `greenhouse_poles` 1.5; see 1.5). This doesn't happen automatically when water vapour is added: Frierson et al.'s own moist model kept the fixed profile, which leaves out water-vapour feedback. Proposal (as in later grey-radiation work, e.g. Byrne and O'Gorman 2013):
   - **Two parts to the optical depth of each column:**
     - **Background:** the well-mixed gases (CO2, methane etc.), the same everywhere, set by a planet setting (e.g. `greenhouse_gases`). A dry planet (e.g. Arrakis) uses only this.
     - **Water vapour:** proportional to the amount of vapour above each level, with an absorption coefficient calibrated so that the Earth set-up again settles at ~288 K global-mean surface air temperature (`thermodynamics.energy_budget()` and the calibration runs of 1.5 show how).
   - **Gains:**
     - the greenhouse effect follows the heat: e.g. in a 90° tilt world it would move to the summer pole, which the fixed profile can't do;
     - water-vapour feedback, the largest amplifier of climate change on Earth;
     - settings that suit fictional worlds better ("how much greenhouse gas", "how much water") than an Earth-specific latitude profile.
   - **Risks:**
     - a more sensitive climate: bright or hot planets can run away (a "runaway greenhouse"), which is real physics but needs a numerical safeguard (e.g. a cap on optical depth or on vapour), and a clear message when it happens;
     - recalibration against Earth;
     - grey radiation still has no atmospheric 'window'.
   - **Keep the fixed latitude profile as an option,** for dry planets or anyone wanting the simpler scheme.

**What it adds:** rainfall patterns, rain belts and deserts, and stronger, more realistic circulation. Hurricanes would still need pixels of about 50 km.

### 3.4 Clouds and separate greenhouse gases (L, after 3.3)
- Clouds reflect sunlight and trap heat, depending on height. Simple schemes based on humidity are a reasonable start.
- Splitting the single "greenhouse strength" into separate contributions (CO₂, water vapour, methane) needs a radiation scheme with more than one wavelength band. The README lists this as a goal; it matters for "what if" planets.

### 3.5 Seasons and other planets
- **Seasons: DONE.** `axial_tilt` (23.5 degrees) and `year_length` (365.25 days) in the `[planet]` settings. The sun's latitude moves between the tropics over the year, starting at the northern spring equinox; the global-mean sunlight is unchanged. Tested over a year: the extratropical surface air swings by ~70 K between summer and winter, much more than on Earth, because the planet is all land (see 3.1 for an ocean). Not yet included: an elliptical orbit (Earth's changes the sunlight by ±3.5% over the year).
- **Other planets:** radius, day length (rotation), gravity and the brightness of the star can now be set in the `[planet]` section of a settings file. Tested: 12- and 48-hour days, and a planet half Earth's size with 0.4× gravity, all stable over 120 days. Still to add as settings: the air's composition (gas constant, heat capacity), surface pressure, and the strength of the greenhouse effect (optical depth).

---

## 4. Speed

### 4.1 Longer timesteps (M–L)
The timestep is limited by the fastest waves in the model, pressure waves that move at hundreds of m/s. Halving the pixel size halves the timestep, which is the main reason high resolution is expensive. Weather models get around this with a "semi-implicit" method: the terms responsible for those fast waves are solved as a linear system instead of being stepped forward directly. That typically allows timesteps 3–6× longer. The model already solves a similar sparse system each step for the noise smoothing, so the building blocks are there. This is the single largest speed-up available.

### 4.2 Code-level speed-ups (S–M)
- **The remaining time** is dominated by sparse matrix multiplies and one sparse linear solve per step. These would transfer directly to a GPU (e.g. CuPy), or be accelerated with numba.
- **Several cores: DONE** for the solve (`parallel.py`, `run.cores`; 1.3-1.9× faster per step on 6 cores, more on larger grids; see `PERFORMANCE.md`). The rest of a timestep is many quick numpy operations, which gain nothing from being split between threads; running independent parts of the timestep at the same time would, but at the cost of making the timestep much harder to follow.
- **numpy 2.x** makes `np.add.at` (the sums of the flow through the boundaries) ~5× faster, a third of the time per step with numpy 1.24 at 1,200 pixels. Requiring numpy 2 (which needs Python 3.9 or later; the model already needs 3.11) would be the cheapest speed-up left.
- **Grid construction** takes about 40 s at 4,800 pixels. It builds the gradient matrices one point at a time in Python, and could be parallelised or cached to disk, since the same grid is often reused.

---

## Things to keep in mind throughout

- **Re-run `check_model.py` after every physics change,** and add a new check for each new process:
  - water should be conserved;
  - a resting atmosphere over a mountain should stay at rest.
- **Test at more than one resolution.** Several of the problems fixed so far only appeared at particular resolutions or with mixed pixel sizes. The stress-test approach used for this version, varying pixels, layers, refinement and timestep, has been the most effective way to find bugs.
- **Keep the readability goal.** One physical process per function and file, with the equations and references in the docstring. That makes the code usable for teaching, which is one of the project's aims.
