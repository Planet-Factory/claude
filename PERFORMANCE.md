# Performance: how long runs take, and what you'll see

All timings were measured on one Windows 10 desktop, using Python 3.11 with 4 threads for numpy and scipy. A different machine will scale them roughly in proportion. The tables below were measured before the model could use several processor cores; see "Using several cores" for how much faster that makes them.

## The two settings that matter

- **Pixels** (horizontal resolution): `points` in the `[grid]` section of a settings file (or `build_atmosphere(n_points)`). More pixels means smaller pixels, so finer detail.
- **Layers** (vertical resolution): `levels` in `[grid]`. The default is 20.

The cost of a simulated day grows faster than the number of pixels, for two reasons:
- each timestep has more work to do;
- smaller pixels need shorter timesteps, so a simulated day takes more timesteps.

The timestep limit is roughly 2.5 seconds per km of the smallest distance between pixel centres (tested: 150 pixels stable at 4,080 s and unstable at 4,590 s; 1,200 pixels unstable at 1,500 s). The model picks a safe timestep for each grid automatically (2 s per km, up to 17 minutes), and prints it when it builds the grid.

## Timings

"Per simulated day" excludes plotting. Redrawing the plot costs about 0.1–0.4 s (the zonal-mean plot) or 0.1 s (the map, after a first draw of up to ~1 s), so the plot is redrawn by real time rather than every so many steps: at most once every output.plot_every_seconds (default 2 s), which adds roughly 10-20% at any grid size. The layout of the plot is worked out once (tight_layout, up to ~0.1 s) and reused while the same kind of plot is redrawn at the same size.

| Pixels | Layers | Typical pixel width | Setup | Timestep (automatic) | Time per step | **Per simulated day** | 30 days | 100 days | 1 year |
|---|---|---|---|---|---|---|---|---|---|
| 150 | 20 | 1,850 km | 1 s | 17 min | 16 ms | **1.3 s** | 39 s | 2 min | 8 min |
| 300 | 20 | 1,300 km | 1 s | 17 min | 38 ms | **3.3 s** | 2 min | 6 min | 20 min |
| 600 | 20 | 930 km | 3 s | 17 min | 101 ms | **8.5 s** | 4 min | 14 min | 52 min |
| 1,200 | 20 | 650 km | 6 s | 17 min | 136 ms | **11.5 s** | 6 min | 19 min | 70 min |
| 1,200 | 40 | 650 km | 6 s | 17 min | 291 ms | **24.7 s** | 12 min | 41 min | 2.5 h |
| 1,600 | 40 | 570 km | 9 s | 16 min | 420 ms | **37.8 s** | 19 min | 63 min | 3.8 h |
| 2,400 | 20 | 460 km | 14 s | 13 min | 285 ms | **31.5 s** | 16 min | 52 min | 3.2 h |
| 2,400 | 40 | 460 km | 14 s | 13 min | 595 ms | **65.9 s** | 33 min | 1.8 h | 6.7 h |
| 4,800 | 20 | 330 km | 37 s | 9 min | 605 ms | **96.7 s** | 48 min | 2.7 h | 9.8 h |

Measured with the final code of October 2026, with the old 'rbf' wind scheme (since removed; the second round's changes cost under 5% per step).

**With the 'trisk' wind scheme** (the only one since October 2026; 20 layers; before water was added, and before the use of several cores): 150 pixels 10 ms per step (0.9 s per simulated day), 600 pixels 52 ms (4.4 s), 1,200 pixels 117 ms (9.9 s), 2,400 pixels 306 ms (34 s), 4,800 pixels 732 ms (117 s). That is 35-50% faster than 'rbf' up to 1,200 pixels, about the same at 2,400, and ~8% slower at 4,800, where its hyperviscosity's direct (LU) solve takes most of the time (conjugate gradients, used by 'rbf' on large grids, converge too slowly for it). The default run (since October 2026: 120 days, of which 90 on a 300-pixel spin-up grid and 30 on 1,200 pixels) takes ~13 minutes without plotting. These figures match whole runs: with live plotting and saving, the then-default settings (150 pixels, 120 days) took 4.6 minutes, `examples/weather_1200.toml` 28 minutes, and `examples/spin_up_2400.toml` 41 minutes.

**Rules of thumb:**
- Doubling the pixels makes a simulated day about 3× slower.
- Doubling the layers makes it about 2× slower.

## How long a run needs to be

The model starts from a uniform, motionless atmosphere and has to "spin up" before its output means much:

| What | Approximate time to settle |
|---|---|
| Day/night heating cycle | Immediate (from day 1) |
| Basic pattern: warm tropics, cold poles, trade winds, Hadley circulation | 20–40 days |
| Lower atmosphere (where weather happens) close to a steady climate | 60–100 days |
| Mid-latitude weather systems first appear | About day 40 at 1,200–2,400 pixels; later, and weaker, at lower resolution (see below) |
| Upper atmosphere (above ~12 km) at equilibrium | Many months: still cooling at day 80 |

So a run of 100–120 days is a good default for looking at the lower atmosphere.

**Spin-up saves most of this wait.** Running the first 60 days on a 150-pixel grid, then switching to the full grid (the `[spin_up]` settings), gives the same climate by day 100–120 as running at full resolution from the start, in about half the time: 28 instead of 49 minutes at 1,200 pixels, 64 instead of 100 minutes at 2,400 pixels (measured with several runs sharing the computer; on their own both are faster). Weather systems form 10–12 days after the switch.

## What you will and won't see

### 150–600 pixels (930–1,850 km): the broad picture

**Visible:**
- warm equator and cold poles, with temperature falling with height, and a tropopause at about 12 km;
- the day/night cycle;
- the Hadley circulation: rising air at the equator and sinking air in the subtropics;
- broad westerly winds aloft, about 15 m/s in the zonal mean (Earth's jets: 30–50 m/s);
- the model's overall energy balance.

**Only weakly:** mid-latitude weather systems. These are the rotating high and low pressure systems, about 1,000–3,000 km across, that carry heat towards the poles. At these resolutions they appear late and stay weak: around day 60–70 at 600 pixels, day 110 at 300, and day 200 at 150 (with the less diffusive advection; before it, they never formed below ~650 km pixels).

**Good for:** quick experiments, testing code changes, teaching the basic structure of the atmosphere, changing planetary parameters to see the broad effect, and spinning up the climate before switching to a finer grid. A 100-day run at 150 pixels takes 2 minutes.

### 1,200–1,600 pixels (570–650 km): weather systems

**Visible:** everything above, plus vigorous mid-latitude weather systems, from about day 40 at 1,200 pixels.
- Once they form, the energy in the swirling motion rises about a hundredfold, to about 15 (m/s)² per unit mass.
- They carry much more heat towards the poles.
- Local winds reach 30–40 m/s; the zonal-mean jets stay around 15–17 m/s.
- In the live plot this shows as the zonal-mean picture becoming noisier from frame to frame; the "map" plot shows the systems themselves.

**Only approximately:** the systems are just barely resolved, a few pixels across, so they are smoother than real ones.

**Good for:** the smallest setup that shows realistic mid-latitude dynamics. A 120-day run takes about 28 minutes with 20 layers and live plotting, or about 15 with a 60-day spin-up at 150 pixels.

### 2,400–4,800 pixels (330–460 km): better-resolved weather

**Visible:**
- weather systems form at about the same time (day 35–40 at 2,400 pixels) but are more energetic (about 20 (m/s)²);
- they are better defined.

**Tested:** 2,400 pixels for 120 days (from rest and after a spin-up); 4,800 pixels for 20 days only.

**Good for:** detailed studies; use a spin-up (`examples/spin_up_2400.toml`).

### Mixing pixel sizes

`build_atmosphere(n, extra_points=[...])` adds extra pixels in one region. Tests with 150 to 1,500 extra points packed into a 20° or 30° cap, including over a pole and across the ±180° line, were stable for 60–240 days, but:
- the whole run must use the timestep for the *smallest* pixels (chosen automatically);
- the grid is smoothed, so that the pixel size changes gradually: the full-resolution region is then smaller than the cap the extra points are put in (e.g. ~13 rather than 20 degrees in radius), so ask for a cap ~5 degrees larger. Smoothed refined grids ran 100-180 days with peak winds of ~37 m/s.

Refined regions are not yet available from settings files (only from Python: `build_atmosphere(n, extra_points=...)`).

### More layers

20 layers is enough for the current physics: going from 20 to 80 layers changed temperatures by under 2 K, and 10 layers is about 1 K off. 40 layers gives smoother vertical profiles in plots but doubles the cost. More layers will matter more once water vapour and clouds are added.

### Not visible at any resolution yet

The physics for these isn't in the model, so no amount of resolution will produce them:

| Missing | Why |
|---|---|
| Clouds, rain and humidity, and the storms they power (hurricanes, thunderstorms) | No water vapour yet. Hurricanes would also need pixels of about 50 km or less. |
| Land/sea contrasts, monsoons, mountains | No surface map or terrain yet; the planet is a uniform, flat surface |
| Ocean | The ground has the heat capacity of land everywhere: it warms and cools each day, but stores little heat from one season to the next |
| Realistic seasons | The seasons (axial tilt 23.5° by default) are far stronger than Earth's: mid- and high-latitude surface air swings by about 70 K over the year, because the whole planet is land, which stores little heat. An ocean (NEXT_STEPS.md, 3.1) would moderate this |
| Realistic stratosphere | It takes many months to settle, and is deliberately damped above ~12 km |
| Realistic surface winds | Surface winds are easterly at almost every latitude (Earth has westerlies at 35–60°), because of a numerical source of angular momentum and the damping above 12 km that balances it; see NEXT_STEPS.md, 1.4 |

## Water (October 2026)

Water (`[physics] moisture`, on by default) adds the water vapour's transport, moist convection, condensation and the clouds to every timestep. Time per step on Earth with its terrain and seas, after 15 days from rest (so with rain and clouds), on the 6-core desktop below with `cores = "auto"`, 20 layers (each the faster of two 60-step measurements; the dry timings are the same model, from the same state, with water switched off):

| Pixels | Dry | With water | Extra | Per simulated day, dry / with water |
|---|---|---|---|---|
| 150 | 6.2 ms | 12.6 ms | +102% | 0.5 s / 1.1 s |
| 300 | 12.6 ms | 20.1 ms | +60% | 1.1 s / 1.7 s |
| 1,200 | 50.1 ms | 66.5 ms | +33% | 4.2 s / 5.6 s |
| 2,400 | 142 ms | 177 ms | +25% | 15.8 s / 19.6 s |

The extra is ~6-35 ms per step, growing slowly with the grid: most of it (~5 ms at 300 pixels) is moist convection lifting a parcel of air layer by layer (`moisture.lifted_parcel`, 20 small steps, each solving for the moist adiabat), whose cost is mostly Python's own overhead, not the arithmetic; the transport of the water vapour costs about as much as the temperature's. So water roughly doubles the cost of small grids and adds a quarter to a third on the grids used for climates. A whole 3-year Earth run (`examples/earth.toml`-like: a year on 300 pixels, then 2 years on 1,200) took 75 minutes dry and 82 minutes with water (the latter sharing the computer with other runs). A planet with no seas has no water, and costs the same as a dry run.

While adding water, the sums over each pixel's boundaries (and over bands of latitude) were changed from `np.add.at` to a sparse matrix made once per grid, which is several times faster: ~8 ms per step at 1,200 pixels, for dry runs too (the results are the same to rounding, ~1e-11 K after 10 days).

## Using several cores

`run.cores` in the settings (or "Most processor cores to use" in the window) sets the most cores a run uses; "auto" (the default) uses half the processors the computer reports, which is usually one per physical core. The results are exactly the same whatever the number.

Only part of each timestep is shared between cores: the hyperviscosity's direct solve, which treats each layer separately and is the largest single cost (about 40% of a timestep at 1,200 pixels, more on larger grids). It is solved in groups of 4 layers at the same time, so with 20 layers at most 5 cores are busy, and the rest of the timestep still runs on one. So more cores help most on large grids.

Time per step on a 6-core desktop (AMD Ryzen 5 3600X, 12 threads), 20 layers, before and after (October 2026):

| Pixels | Before | 1 core | 2 cores | 4 cores | 6 cores | Faster |
|---|---|---|---|---|---|---|
| 150 | 11 ms | 11 ms | 11 ms | 12 ms | 11 ms | - |
| 300 | 23 ms | 24 ms | 22 ms | 23 ms | 22 ms | 1.04× |
| 600 | 52 ms | 53 ms | 47 ms | 48 ms | 44 ms | 1.2× |
| 1,200 | 121 ms | 122 ms | 103 ms | 97 ms | 92 ms | 1.3× |
| 2,400 | 325 ms | 328 ms | 266 ms | 235 ms | 227 ms | 1.4× |
| 4,800 | 755 ms | 777 ms | 607 ms | 520 ms | 462 ms | 1.6× |

With 40 layers: 1.2× at 1,200 pixels and 1.5× at 2,400. More cores than this computer's 6 (its 12 threads) gained nothing more, and less at small sizes. The default run (90 days on 300 pixels, then 30 on 1,200, without plotting) took 7.2 minutes on 6 cores against 9.1 before.

**numpy 2.x helps more.** These timings use numpy 1.24, in which adding up the flow through every boundary into its two pixels (`np.add.at`) is slow: about a third of each timestep at 1,200 pixels. numpy 2.x does it ~5× faster, which leaves the shared solve a bigger part of the time. With numpy 2.5 and scipy 1.18 (Python 3.14), 6 cores make a timestep 1.7× faster at 1,200 pixels (81 to 48 ms), 1.8× at 2,400 (245 to 138 ms) and 1.9× at 4,800 (590 to 310 ms); compared with numpy 1.24 on one core, the time per step at 1,200 pixels falls from 121 to 48 ms. The checks and the regression test pass with both.

## Known performance limits

- **Most of the time** on large grids goes on one step: a sparse linear-system solve that smooths grid-scale noise in the winds. The rest is sparse matrix multiplies. Both grow in proportion to pixels × layers.
- **The timestep limit** is the main reason high resolution is expensive. A "semi-implicit" treatment of the fastest waves, standard in weather models, would allow timesteps several times longer (see NEXT_STEPS.md).
- **Cores:** the code runs in one process; only the hyperviscosity's solve is shared between cores (see "Using several cores"). Most of the rest is numpy arithmetic on whole arrays, each operation too quick to gain from being shared out. There is no GPU or multi-machine support.
- **Memory** is modest: the grid's matrices are sparse, so memory grows roughly in proportion to the number of pixels.
