# Likely next steps

The "dry dynamical core" is stable and tested. This is the part that moves air around and handles heat, without water. Section 2 (infrastructure) is now done too: runs are set up in a settings file, can be saved, resumed, and spun up at low resolution, and are checked automatically.

The next steps fall into four groups:

1. finishing touches to the dry core, including one important problem found in testing (1.4);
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
 5. Angular momentum: fix its numerical source   (L)    most important next step (1.4);
                                                 groundwork (implicit Coriolis, grid smoothing) DONE
 6. Seasons                                  DONE
 7. Land/sea and terrain maps                (M-L) ─► mountains need 8
 8. Terrain in the dynamics                  (M)
 9. Water vapour and rain                    (L)   ─► best after 5 and 7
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

### 1.4 Angular momentum: a numerical source (L) — the most important next step
**The problem.** The model creates westerly angular momentum (the "spin" of the atmosphere around the planet's axis) that the equations say shouldn't exist. `check_model.py` check 12 measures it: with surface friction and the sponge switched off, it is **+0.10 m/s per day** of equivalent uniform eastward acceleration at 150 pixels (about +0.04 at 600; a conserving scheme would be near 0; the check's target is 0.005).

Consequences:
- The **sponge** at the top of the model (which damps winds above ~12 km to zero) is what currently removes it, so the steady state has **surface easterlies at almost every latitude** (on Earth: westerlies at 35–60°) and westerlies above the equator. Removing the sponge, or making it damp only waves, lets the upper winds grow steadily at low resolution, so the sponge must stay until the source is fixed. (At 1,200 pixels a wave-only sponge already levels off, at ~30 m/s at the top, with some surface westerlies.)
- Jet strengths and surface winds should be read with this in mind; temperatures, the overturning circulation and weather systems are less affected.

**What has been found** (October 2026):
1. **Where it is.** An angular-momentum budget that counts both the forces on the wind and the angular momentum carried by air moving between pixels pairs each force with its partner, which together should cancel. Advection and its partner cancel (to −0.0003 m/s per day); the pressure force alone gives +0.005; **the Coriolis force and its partner (the planet's angular momentum carried by moving air) leave +0.06: that is the source.**
2. **It is spatial, not timing.** Halving and quartering the timestep makes the old and the new (implicit, below) Coriolis schemes converge to the same value (~+0.11 at 150 pixels). The old scheme's smaller value at the normal timestep was its own timing error partly cancelling the source.
3. **A quick fix doesn't work.** Making the Coriolis force act on winds rebuilt from the across-boundary components (the ones that move air) left the source about the same; using only the across-boundary wind blew up within a day (it loses the balance between wind and pressure). What is needed is a Coriolis force that matches the continuity equation's movement of mass edge by edge *and* keeps that balance.
4. **Grid smoothing doesn't change it** (+0.096 against +0.085 at 150 pixels).

**Done as groundwork:**
- **Implicit Coriolis** (Crank–Nicolson): the Coriolis force now turns the wind exactly, without changing its speed, at any timestep (`dynamics.update_winds`). It barely changes the climate (jets within ~1 m/s, with the seasons off). TRiSK needs it.
- **Grid smoothing** for grids with extra points (see `grid.smooth_points`): TRiSK is accurate on 'centroidal' grids, and refined grids were far from it. Uniform grids are already nearly centroidal (pixel centres within 6% of a cell width of their cells' centres of mass); smoothing them changed the climate by no more than different weather does (1,200 pixels) or using 152 instead of 150 pixels (150 pixels), so they are not smoothed.

**The fix (Stage 3): the 'TRiSK' arrangement of the winds** (Thuburn, Ringler, Skamarock and Klemp, 2009; used in the MPAS model, on the same kind of Voronoi grid as CLAuDE's):
- each boundary stores only the wind across it, which is what the continuity equation already uses;
- the momentum equation in 'vector-invariant' form: the wind is pushed by the gradient of (kinetic energy + geopotential), a two-pixel difference across each boundary (no stencil self-weight: this also removes the cause of the refined-grid instability), and turned by the absolute vorticity;
- the Coriolis force rebuilt from neighbouring boundaries with weights designed so that it does no work and is consistent with the mass fluxes;
- full wind vectors rebuilt at pixels (from the across-boundary winds) for plots, the ground-air heat exchange and regridding.
Known risks: angular momentum is not guaranteed exactly (check 12 will measure it); the vector-invariant form can develop the slow 'Hollingsworth' instability if kinetic energy is calculated naively (there are published remedies); and the hyperviscosity would be rebuilt for the new arrangement. Success: check 12 within its tolerance, a balanced rotating atmosphere staying steady (Williamson test 2), energy conserved without friction or smoothing, the stress tests passing, and then, with a wave-only sponge at 1,200+ pixels, the Held and Suarez (1994) benchmark: surface westerlies at ~35–60°, trades in the tropics, jets of ~25–30 m/s near 45°.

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

### 3.1 Land/sea map uploaded by users (M, plus L for a full ocean)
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
This is the largest and most valuable addition, and needs several pieces:

1. **Water vapour as a carried quantity.**
   - The advection code already handles any quantity (`advection.calculate_advection(atmosphere, "tracer")`).
   - The vertical scheme already conserves totals exactly.
   - Horizontal transport of water must also conserve the total exactly: no model should create or destroy water. That means switching it to a "flux form", which counts what crosses each boundary in mass-weighted amounts, reusing the boundary values from the less diffusive scheme in 1.2.
2. **Evaporation** from the surface, using the same kind of formula as the existing ground–air heat exchange; mainly from the sea, so it pairs with 3.1.
3. **Condensation and rain.** When air is saturated, remove the excess water as rain and release the stored latent heat into the air. This is a big energy source in the real atmosphere.
4. **Moist convection.** The existing dry convection scheme stays for dry air. Moist air needs its own scheme, because rising moist air releases heat as it condenses. The natural choice is the "simplified Betts–Miller" scheme from the same paper the radiation is based on (Frierson et al., 2006), or the simpler "moist convective adjustment" (Manabe, 1965).
5. **Radiation:** water vapour is the main greenhouse gas, so the radiation's absorption should depend on it.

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
- **Grid construction** takes about 40 s at 4,800 pixels. It builds the gradient matrices one point at a time in Python, and could be parallelised or cached to disk, since the same grid is often reused.

---

## Things to keep in mind throughout

- **Re-run `check_model.py` after every physics change,** and add a new check for each new process:
  - water should be conserved;
  - a resting atmosphere over a mountain should stay at rest.
- **Test at more than one resolution.** Several of the problems fixed so far only appeared at particular resolutions or with mixed pixel sizes. The stress-test approach used for this version, varying pixels, layers, refinement and timestep, has been the most effective way to find bugs.
- **Keep the readability goal.** One physical process per function and file, with the equations and references in the docstring. That makes the code usable for teaching, which is one of the project's aims.
