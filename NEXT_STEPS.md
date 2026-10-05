# Likely next steps

The "dry dynamical core" is now stable and tested. This is the part that moves air around and handles heat, without water. The next steps fall into four groups:

1. finishing touches to that core;
2. infrastructure the bigger features depend on;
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
 1. Realistic ground heat capacity       (S)  ─┐
 2. Save / load model state              (S-M) ├─► 5. Low-res spin-up, then switch to high res (M)
 3. Better horizontal advection          (S)   │
 4. Seasons                              (S)  ─┘
 6. Land/sea and terrain maps            (M-L) ─► needs 1; mountains need 7
 7. Terrain in the dynamics              (M)
 8. Water vapour and rain                (L)  ─► needs 3; best after 6
 9. Clouds and separate greenhouse gases (L)  ─► needs 8
10. Faster timestepping                  (M-L)  independent; makes everything at high resolution cheaper
```

---

## 1. Finish the dry core

### 1.1 Realistic ground heat capacity (S)
The ground's heat capacity is deliberately set about 10–100× too low (`1E5` in `grid.py`). Its temperature therefore swings wildly between day and night, which was useful for flushing out instabilities. Now that the core is stable it should be raised to a realistic value, about 10⁶–10⁷ for land, and the stress tests re-run. This is the first step towards an ocean: a simple "slab ocean" is the same idea with a much larger value, about 2×10⁸, equivalent to 50 m of water.

### 1.2 Less diffusive horizontal advection (S)
Heat is currently carried sideways by a simple, very robust scheme ("first-order upwind") that smears features out. A more accurate version that reuses the existing gradient matrices has been prototyped and tested:
- it is 5× less diffusive;
- it was stable in 5 test runs;
- it strengthens the jet streams, which changes the model's climate.

It's left out until the team decides whether to adopt it. It also matters for water vapour (section 3.3), where smearing would spread humidity unrealistically.

### 1.3 Smaller dynamics improvements (S–M each)
- **Curvature terms:** the wind equations leave out some small terms that arise because the planet is a sphere. Treating the wind as a 3D vector when moving it around would include them naturally.
- **Better timestepping:** the model uses the simplest timestepping method (forward Euler), which slightly amplifies waves every step. A third-order Runge–Kutta method (RK3) is standard with this kind of grid. It costs about 3× per step, but would let the artificial smoothing and the damping at the top of the model both be weakened.
- **Over-damping where pixel sizes change:** the noise smoothing over-damps the wind slightly in the ring where small pixels meet large ones. A small change to how it weights each link would fix this.

---

## 2. Infrastructure

### 2.1 Save and load the model state (S–M)
`simulation.save()` / `load()` exist, but predate the current data layout and no longer match it. Since every variable now lives in a few numpy arrays (`atmosphere.pixel_fields`, `atmosphere.boundary_fields`), saving is straightforward: write those arrays, the grid definition and the model time to a file. A `.npz` file is simplest; netCDF is the standard in climate science and opens in common tools. Include a format version number. This step unlocks restarting long runs, sharing results, and the resolution switching in 2.2.

### 2.2 Spin up at low resolution, then switch to high resolution (M)
**Why:** a model started from rest takes 60–100 simulated days for the lower atmosphere to settle, and months for the upper atmosphere. At 150 pixels, 100 days takes about 2 minutes. At 2,400 pixels it takes about an hour. Spinning up cheaply and then switching to high resolution for the period you care about saves most of that time.

**How:**
1. Run at low resolution until the climate settles, and save the state (needs 2.1).
2. Build the high-resolution grid, and interpolate each field from the old pixel positions to the new ones. The code already has the tools for this: scattered-point interpolation is what `gradient_operators.py` is built on.
   - Interpolate temperature, the logarithm of surface pressure, and ground temperature at the pixel centres.
   - Winds live on boundaries and have a direction. Interpolate them as 3D vectors, then convert back to east/north components at each new boundary, so they behave correctly near the poles.
   - If the number of layers changes too, also interpolate in the vertical.
3. Rescale surface pressure so the total mass of the atmosphere is exactly the same as before.
4. Run a short settling-in period at the new resolution.

**Things to watch:**
- **Imbalance shock.** Interpolated fields won't be in exact balance on the new grid, which sets off fast pressure waves for the first few hours. Briefly increasing the noise smoothing usually handles this.
- **Weather systems need seeding.** A smooth low-resolution state contains no weather systems. At high resolution they grow from small disturbances, so add a little random noise to temperature when switching, so they form in days rather than weeks.
- **Validation:** compare a switched run with a run started at high resolution from rest. After the settling-in period they should have the same average climate.

A natural generalisation is the reverse direction, and "zooming": adding extra pixels over a region of interest partway through a run.

### 2.3 Regular output and run configuration (S–M)
- Write snapshots at a chosen interval, building on 2.1.
- Collect run settings in one configuration file (pixels, layers, timestep, physics switches, planet parameters), rather than spread across `claude_constants.py` and `simulation.py`.
- Expose them in the GUI. The README lists this as a goal.

### 2.4 Automated testing (S)
- Run `check_model.py` automatically on every pull request. The repository already has GitHub Actions workflows for linting.
- Add a short "regression" run that compares against saved results, so unintended changes to the climate are caught.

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
   - Horizontal transport of water must also conserve the total exactly: no model should create or destroy water. That means switching it to a "flux form", which counts what crosses each boundary in mass-weighted amounts, and probably using the less diffusive scheme from 1.2.
2. **Evaporation** from the surface, using the same kind of formula as the existing ground–air heat exchange; mainly from the sea, so it pairs with 3.1.
3. **Condensation and rain.** When air is saturated, remove the excess water as rain and release the stored latent heat into the air. This is a big energy source in the real atmosphere.
4. **Moist convection.** The existing dry convection scheme stays for dry air. Moist air needs its own scheme, because rising moist air releases heat as it condenses. The natural choice is the "simplified Betts–Miller" scheme from the same paper the radiation is based on (Frierson et al., 2006), or the simpler "moist convective adjustment" (Manabe, 1965).
5. **Radiation:** water vapour is the main greenhouse gas, so the radiation's absorption should depend on it.

**What it adds:** rainfall patterns, rain belts and deserts, and stronger, more realistic circulation. Hurricanes would still need pixels of about 50 km.

### 3.4 Clouds and separate greenhouse gases (L, after 3.3)
- Clouds reflect sunlight and trap heat, depending on height. Simple schemes based on humidity are a reasonable start.
- Splitting the single "greenhouse strength" into separate contributions (CO₂, water vapour, methane) needs a radiation scheme with more than one wavelength band. The README lists this as a goal; it matters for "what if" planets.

### 3.5 Seasons and other planets (S)
- **Seasons:** the sun is currently always overhead at the equator. An axial tilt and an orbit are a few lines in the sunlight calculation in `thermodynamics.py`, and the year length is already defined in `claude_constants.py`.
- **Other planets:** radius, rotation rate, day length, gravity and the brightness of the star are mostly already parameters, which suits the project's "hypothetical planets" goal. Gravity is still hard-coded as 9.81 in a few places and should become a named constant.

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
