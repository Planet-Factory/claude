# Performance: how long runs take, and what you'll see

All timings were measured on one Windows 10 desktop, using Python 3.11 with 4 threads for numpy and scipy. A different machine will scale them roughly in proportion.

## The two settings that matter

- **Pixels** (horizontal resolution): `points` in the `[grid]` section of a settings file (or `build_atmosphere(n_points)`). More pixels means smaller pixels, so finer detail.
- **Layers** (vertical resolution): `levels` in `[grid]`. The default is 20.

The cost of a simulated day grows faster than the number of pixels, for two reasons:
- each timestep has more work to do;
- smaller pixels need shorter timesteps, so a simulated day takes more timesteps.

The timestep limit is roughly 2.5 seconds per km of the smallest distance between pixel centres (tested: 150 pixels stable at 4,080 s and unstable at 4,590 s; 1,200 pixels unstable at 1,500 s). The model picks a safe timestep for each grid automatically (2 s per km, up to 17 minutes), and prints it when it builds the grid.

## Timings

"Per simulated day" excludes plotting. Redrawing the zonal-mean plot costs 0.15–0.5 s per redraw, so redrawing every 12 timesteps adds roughly 10%.

| Pixels | Layers | Typical pixel width | Setup | Timestep | Time per step | **Per simulated day** | 30 days | 100 days | 1 year |
|---|---|---|---|---|---|---|---|---|---|
| 150 (default) | 20 | 1,850 km | 1 s | 17 min | 15 ms | **1.3 s** | 40 s | 2 min | 8 min |
| 300 | 20 | 1,300 km | 1 s | 17 min | 36 ms | **3 s** | 1.5 min | 5 min | 19 min |
| 600 | 20 | 930 km | 3 s | 17 min | 97 ms | **8 s** | 4 min | 14 min | 50 min |
| 1,200 | 20 | 650 km | 6 s | 17 min | 132 ms | **11 s** | 6 min | 19 min | 1.1 h |
| 1,200 | 40 | 650 km | 7 s | 17 min | 288 ms | **24 s** | 12 min | 41 min | 2.5 h |
| 1,600 | 40 | 570 km | 9 s | 16 min | 406 ms | **37 s** | 18 min | 1 h | 3.7 h |
| 2,400 | 20 | 460 km | 15 s | 13 min | 296 ms | **33 s** | 16 min | 55 min | 3.3 h |
| 2,400 | 40 | 460 km | 15 s | 13 min | 646 ms | **72 s** | 36 min | 2 h | 7.3 h |
| 4,800 | 20 | 330 km | 37 s | 9 min | 585 ms | **94 s** | 47 min | 2.6 h | 9.5 h |

These figures match the live runs we've done. For example, 1,200 pixels with live plotting ran at about 12 s per simulated day.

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

**Good for:** the smallest setup that shows realistic mid-latitude dynamics. A 120-day run takes about 25 minutes with 20 layers, or about 15 with a 60-day spin-up at 150 pixels.

### 2,400–4,800 pixels (330–460 km): better-resolved weather

**Visible:**
- weather systems form at about the same time (day 35–40 at 2,400 pixels) but are more energetic (about 20 (m/s)²);
- they are better defined.

**Tested:** 2,400 pixels for 120 days (from rest and after a spin-up); 4,800 pixels for 20 days only.

**Good for:** detailed studies; use a spin-up (`examples/spin_up_2400.toml`).

### Mixing pixel sizes

`build_atmosphere(n, extra_points=[...])` adds extra pixels in one region. Tests with up to 1,500 extra points packed into a 20° cap were stable, but:
- the whole run must use the timestep for the *smallest* pixels (chosen automatically);
- the smoothing damps the wind up to about 2× harder in the ring where small and large pixels meet (it was 8–14× before this was fixed).

Refined regions are not yet available from settings files (only from Python: `build_atmosphere(n, extra_points=...)`).

### More layers

20 layers is enough for the current physics: going from 20 to 80 layers changed temperatures by under 2 K, and 10 layers is about 1 K off. 40 layers gives smoother vertical profiles in plots but doubles the cost. More layers will matter more once water vapour and clouds are added.

### Not visible at any resolution yet

The physics for these isn't in the model, so no amount of resolution will produce them:

| Missing | Why |
|---|---|
| Clouds, rain and humidity, and the storms they power (hurricanes, thunderstorms) | No water vapour yet. Hurricanes would also need pixels of about 50 km or less. |
| Land/sea contrasts, monsoons, mountains | No surface map or terrain yet; the planet is a uniform, flat surface |
| Seasons | The sun stays over the equator; there's no axial tilt |
| Ocean | The ground has the heat capacity of land everywhere: it warms and cools each day, but stores no heat between seasons |
| Realistic stratosphere | It takes many months to settle, and is deliberately damped above ~12 km |
| Realistic surface winds | Surface winds are easterly at almost every latitude (Earth has westerlies at 35–60°), because of a numerical source of angular momentum and the damping above 12 km that balances it; see NEXT_STEPS.md, 1.4 |

## Known performance limits

- **Most of the time** on large grids goes on one step: a sparse linear-system solve that smooths grid-scale noise in the winds. The rest is sparse matrix multiplies. Both grow in proportion to pixels × layers.
- **The timestep limit** is the main reason high resolution is expensive. A "semi-implicit" treatment of the fastest waves, standard in weather models, would allow timesteps several times longer (see NEXT_STEPS.md).
- **One process:** the code runs in one process, and numpy/scipy use a few threads. There is no GPU or multi-machine support.
- **Memory** is modest: the grid's matrices are sparse, so memory grows roughly in proportion to the number of pixels.
