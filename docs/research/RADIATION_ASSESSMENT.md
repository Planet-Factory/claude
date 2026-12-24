# Sunlight in the air, the greenhouse effect from the gases, the layers and the subtropics' rain

Overnight work, 19-20 October 2026, on the four items decided after the water was added
(`MOISTURE_ASSESSMENT.md`):

1. sunlight absorbed by the water vapour in the air;
2. the greenhouse effect split into the well-mixed gases (CO2, methane...) and water vapour, which
   follows the humidity, so fictional planets need no calibrating against a real one;
3. a smarter use of a given number of layers (one for the boundary layer, a few for the
   stratosphere, rather than even spacing);
4. the moist convection's trigger, for the subtropics' rain.

Each was judged by how well the model recreates **Earth's biomes**, as the most useful single
measure of whether it can say what a fictional world's climates and landscapes would be.

## Summary

| Item | Done | Verdict on Earth's biomes (share of the land the right biome; 39.6% before) |
|---|---|---|
| 1. Sunlight absorbed by water vapour | `[physics] vapour_absorbs_sunlight`, **on by default** | **Better: 42% over three years** with the fixed greenhouse effect back at 6 / 1.5 (the defaults); evaporation and rain fall towards Earth's. The main gain of the night |
| 2. The greenhouse effect from the gases | `[planet] greenhouse = "computed"`, `greenhouse_gases` (x Earth's; ~1.07 = doubled CO2) | Works for any planet without calibrating: **39-41%** on Earth once settled (years 2-4), 1-3 points behind the calibrated fixed effect, with better temperatures, rain and Köppen groups (66%). The default stays `"fixed"`; your choice (section 3.4). Following the water locally or through the seasons ran away in this grey scheme, so it follows the zonal, yearly mean of each column's water. **Since 18 Nov 2026 the default, following each column's own water** (recalibrated; on the newer defaults it doesn't run away and scores ~2 points better than `"fixed"`: `DYNAMICS_ASSESSMENT.md` section 32) |
| 3. The layers | `[grid] level_spacing`: even, stretched or a list | 20 even layers stay best. **15 stretched layers are within the noise of them at 72% of the cost**; 10 layers lose 3-4 points whatever their spacing (a boundary-layer layer and extra stratospheric ones made no difference); more layers tipped the model into a cold, cloudy climate |
| 4. The convection trigger | entrainment and 'shallower' options (off) | Neither helped: entrainment dries the subtropics but its water turns to cloud. The subtropics' rain was mostly an energy problem, fixed largely by item 1 |
| Also | the sun moved the wrong way (fixed); spin-ups must switch at whole years (or the model can fall into a cold, cloudy climate); `earth_score.py` | |

The best configuration (the new defaults) agrees with the observed map on 42% of the land's biomes,
64% of its main Köppen groups, and 31% of its full Köppen classes (year 3). Its largest remaining faults are
the deserts (16% of the land against 27%: Australia's interior, Arabia and southern Africa too wet)
and the too-small daily cycle; section 9 says what would fix them.

![Observed and modelled biomes, after](figures/RADIATION_ASSESSMENT_after_biomes.png)


## 1. How the model was judged

**`Diagnostic-tools/earth_score.py`** (new; usable on any run of Earth: `python earth_score.py
RUN_FOLDER --leave-out 365 --map scores.png`). The observed climates are the Köppen-Geiger map of
Kottek et al. (2006, 1951-2000, 0.5 degrees, 92,416 cells of land: `data/Koeppen-Geiger-ASCII.txt`).
At each cell the run's monthly temperature and precipitation come from the nearest model pixels,
blended as the biome map blends them, the temperature corrected for the real ground's height at
6.5 C per km. Its Köppen class is worked out as the climate tool does, and turned into a biome as
`biome_map.py` does. The scores are the share of the land, by area, where run and observations
agree: on the **biome** (the main score: rainforest, savanna, hot desert, steppe, Mediterranean,
temperate forest, taiga, tundra, ice...), on the main Köppen **group** (A tropical, B dry, C
temperate, D continental, E polar) and on the full **class**, with Cohen's kappa for the biomes
(agreement beyond chance). At the 118 weather stations of `data/earth_climates.csv` it also gives
the error in monthly temperature (bias, RMS, and in the seasonal range) and in yearly
precipitation (median ratio, run / observed).

How good is good? The score is demanding: a biome is decided by thresholds (e.g. taiga against
mixed forest by whether 4 months reach 10 C, a desert by the rain against twice the mean
temperature), so a climate a little off flips the class. For a sense of scale, the model before
this work scored **39.6%** on biomes and 63% on Köppen groups; agreement by chance would be ~10%.

**Runs.** Earth with its terrain and seas, 1,200 pixels and 20 layers unless said, one year of
spin-up on 300 pixels, then a year on 1,200 pixels, scored on that year (the final two
configurations three years). Some settings were first
screened on 300 pixels throughout (much cheaper), but 300 pixels is too coarse to judge rain and
convection (half its rain is large-scale, against an eighth at 1,200), so everything that mattered
was run at 1,200. The year-to-year noise in the scores, from the 3-year run made before (scored a
year at a time), is about +-1.5 points.

**A sensitivity found on the way: two climates.** The first runs switched from the spin-up to the
full grid at day 180, half-way through the year, when the spin-up's shallow sea is at its seasonal
coldest. The full-depth sea then kept that cold, and the model settled into a different climate: a
cloudier (three-quarters of the sky), colder one in which moist convection makes less than half the
rain, rather than the usual one (half the sky clouded, nearly 90% of the rain from convection).
It scored 29% instead of 40% with the same physics. Switching at day 365 (as the examples do)
avoids it. The same cold, cloudy climate appeared in two runs with other layers (30 even layers;
20 stretched ones), and is a real property of the model: low cloud and a cold sea hold each other
in place. **Runs should switch grids at a whole number of years**, and a run whose cloud cover is
above ~0.75 has probably fallen into it. All the comparisons below use the 365-day spin-up.

## 2. Sunlight absorbed by water vapour

`moisture.sunlight_in_air`, switch `[physics] vapour_absorbs_sunlight` (default on). The fraction
of the sunlight the column's water vapour absorbs is Lacis and Hansen's (1974),
A = 2.9 y / ((1 + 141.5 y)^0.635 + 5.925 y), with y the water in the sun's slanting path (cm; the
path lengthened by M = 35 / sqrt(1224 cos^2 + 1) when the sun is low): 15% of the sunlight for the
moist tropics' 50 mm, ~5% over the poles. It warms each layer in proportion to its water; the rest
goes on to the clouds and ground. In the runs the air absorbs **54-58 W/m^2** of sunlight (Earth:
~75 in all, of which water vapour ~50-60, the rest ozone, clouds and dust).

**Effect:** the ground has less heat to lose, so evaporation falls (latent heat 153 to 133 W/m^2,
Earth ~85) and the air is warmed from within. With the fixed greenhouse effect recalibrated to go
with it (6 and 1.5, the original values: the absorbed sunlight warms the planet, as the earlier
test found), it is the best run of the night:

| 1,200 pixels | Biome | Group | Class | Kappa | Deserts and steppes (obs. 27%) | Station T bias / RMS | Rain (mm/day) |
|---|---|---|---|---|---|---|---|
| Before: fixed 7 / 2.5, no absorption | 39.6% | 63.1% | 29.0% | 0.346 | 8% | -2.7 / 7.6 C | 5.2 |
| **Fixed 6 / 1.5, vapour absorbs sunlight** | **42.6%** | **64.8%** | **30.5%** | **0.376** | 10% | -2.8 / 8.2 C | 4.5 |

(The table is from before the sun's direction was fixed, section 6; with it, the same
configuration scored 40.4%, 43.4% and 42.2% in three successive years: 42% on average.)

**Recommended, and now the default.** It costs almost nothing (one sum per column).

## 3. The greenhouse effect from the gases: well-mixed gases and water vapour

`[planet] greenhouse = "computed"` and `greenhouse_gases` (the well-mixed gases, as a multiple of
Earth's); `thermodynamics.update_optical_depth`, constants in `claude_constants.py`. The fixed
greenhouse effect (`"fixed"`, the optical depth set by `greenhouse_equator` and `greenhouse_poles`)
stays, and stays the default: section 3.4.

### 3.1 What was tried

The aim: an optical depth that comes from what is in the air, the well-mixed gases (carbon dioxide,
methane...) plus water vapour, so that a fictional planet's greenhouse effect follows from its gases
and its water rather than being calibrated against a real planet. Each version was calibrated to
Earth's temperature and then judged on Earth's biomes (all with sunlight absorbed by water vapour).

| Version | How the water vapour's optical depth is worked out | What happened on Earth |
|---|---|---|
| 1. Byrne and O'Gorman (2013), as in Isca | each layer: b q per unit sigma (q its specific humidity), well-mixed gases a per unit sigma | with their b (1998) the planet ran away to 27 C and 56 kg/m^2 of water (Earth: 14.5 C, 25): far too strong a water vapour feedback. With 0.4 b: Earth's temperature and water, but the seasons 3-6 C too strong over land and the biomes much worse (21% at 300 pixels, against 32% fixed) |
| 2. As 1, the optical depth growing as the square root of the humidity | b q0 (q/q0)^0.5 (absorption lines saturating) | the seasons nearly right at b = 450, but far too warm; at Earth's temperature (b = 320) the seasons +3.8 C too strong. At 1,200 pixels: **29.6%**. The Amazon dried out to desert and savanna: a dry patch holds in little heat, cools, convects less, rains less, and dries further |
| 3. As 2, with clouds holding in heat too | cloud fraction x (1 - exp(-tau_c)) | even tau_c 0.3 warmed the planet ~7 C; at Earth's temperature no better |
| 4. As 2, from the zonal mean humidity | the humidity averaged around each line of latitude (smoothly) | the Amazon kept, but **32.8%**: the seasons still too strong |
| 5. From the column's water, in the fixed effect's shape | total c (W/25)^n from the column's water W, spread as the fixed effect (mostly low down) | **33.6%** (zonal) / 29.7% (local): the seasons ~6 C too strong over land, and the planet settled colder than fitted |
| 6. As 5, from the water averaged over a year | W the running mean of the last year (of the run so far until then) | **the seasons right** (+-1 C) and **the best station temperatures of any run** (RMS 6.8 C, against 8.2 fixed), but 34.3% on biomes: a too moist, too warm Arctic (14-18 kg/m^2 of water through the year, against ~4 with the fixed effect, ~5-8 on Earth), so too little taiga |
| 7. As 6, the well-mixed gases spread evenly (linear in sigma, as Byrne and O'Gorman), the vapour fitted again | as 6; c = 1.8, n = 1.09 | **33.2%** at c = 1.7 (a little cold); rain 3.2 mm/day (Earth 2.7), the station temperatures RMS 7.0 C, the seasons +2.8 C; `greenhouse_gases` now behaves like real well-mixed gases (below). The computed default: section 3.3 |

What these runs show about grey radiation with water vapour, which matters for any planet:

- **The water vapour feedback is the whole story.** Each version settles where its feedback lets it,
  not where it was fitted: a 10% change in the vapour's strength moved Earth by 2-5 C. Calibrating
  needs runs long enough to settle (two years), not a one-off fit.
- **Following the water locally or through the seasons runs away** in a grey scheme: dry air holds in
  little heat, cools and dries further; over land (whose soil dries out) and through continental
  winters this feedback is much stronger than on Earth, where the humidity high up (which decides
  the greenhouse effect) is far more evenly spread, and clouds hold heat in. The zonal, yearly mean
  of the water keeps what matters for other planets (it follows each latitude's climate, and the
  climate as it changes) without the runaway.
- **Where the absorption is matters as much as how much**: absorption high up (where the air is
  cold) holds in far more heat than the same optical depth low down. Water vapour's is mostly low
  down; the well-mixed gases' evenly spread.

### 3.2 What the computed greenhouse effect is now

The optical depth from the top of the air down to sigma:

    tau(sigma) = a G sigma  +  c (W / 25)^n (0.1 sigma + 0.9 sigma^4)

- a G: the well-mixed gases, G = `greenhouse_gases` (1: Earth's), a = 0.8678 (Byrne and O'Gorman's),
  spread evenly through the air's mass. In a typical Earth column they hold in ~70 W/m^2; G = 1.07
  holds in ~3.7 W/m^2 more, the forcing of doubled carbon dioxide (so G ~ 1 + 0.07 per doubling of
  CO2, roughly); G = 0 removes them.
- c (W/25)^n: water vapour, from W, the water in the column (kg/m^2), as its mean around the line of
  latitude, averaged over the last year (`VAPOUR_GREENHOUSE_ZONAL`, `VAPOUR_GREENHOUSE_DAYS`); c = 1.8,
  n = 1.09 (fitted to the fixed effect that best matches Earth, then strengthened so that the climate
  it settles into is as warm). In the fixed effect's shape, mostly low down where the water is.
- Both scaled for the surface pressure as before ((p/1013 hPa)^2 for the gases; the water already
  grows with the pressure, so only the broadening, (p/1013)^1, for it).
- A planet with no water has only the first part; a moister, warmer one a stronger greenhouse
  effect; a tilted planet's greenhouse effect follows where its water is over the year. The other
  versions remain as constants (`VAPOUR_PROFILE = 'layers'`, `VAPOUR_EXPONENT`, `CLOUD_LONGWAVE_DEPTH`...).

### 3.3 How it does on Earth

Three years at 1,200 pixels (after the year's spin-up), against the fixed greenhouse effect (6 and
1.5), both with sunlight absorbed by water vapour and the sun's direction fixed (section 6):

| | Biome, years 1 / 2 / 3 | Group (year 3) | Station T bias / RMS | Seasonal range | Station rain (median ratio) | Global rain | Deserts and steppes (obs. 27%) | Water in the air |
|---|---|---|---|---|---|---|---|---|
| Fixed 6 / 1.5 (default) | 40.4 / 43.4 / 42.2% | 64.1% | -1.3 / 7.5 C | +2.4 C | 1.55 | 4.5 mm/day | 16% | 32 kg/m^2 |
| **Computed** | 33.4 / 39.3 / 38.8% (year 4: 40.8%) | **65.3%** | **+0.6 / 6.3 C** | +2.7 C | **1.35** | **4.0** | 17% | 39 |
| Earth | | | | | 1 | 2.7 | 27% | 25 |

Computed, the model gets the temperatures at the weather stations closest of any run (RMS 6.3 C),
the rain nearer Earth's, and the Köppen group as often as the fixed effect; its biome score is ~3
points lower (the Arctic too warm and moist, so too little taiga and tundra, and the subtropics a
little worse: by latitude, its agreement is 0.43 / 0.23 / 0.35 / 0.60 in bands 0-15 / 15-35 / 35-55 /
55-90 degrees, the fixed effect's 0.41 / 0.26 / 0.39 / 0.71). Its first year is worse (its yearly
mean of the water starts from the dry air the run starts with), so it needs **two years to settle**.

**It was still slowly warming**: the global surface air 18.2, 20.0, 21.1 C in years 1-3 (the fixed:
18.5, 19.4, 19.7; this measure, the lowest layer brought down to the ground, reads ~3 C above Earth's
2 m temperature), its water 31, 34, 39 kg/m^2. A fourth year: 21.8 C and 41 kg/m^2, so the
warming is slowing (+1.8, +1.1, +0.7 C a year) as it settles towards ~22-23 C (a little warmer than
the fixed effect's climate; a slightly weaker water vapour part, c ~1.7, would match it); and its
biomes improved again: **40.8%**, with the Köppen group right on **66.4%** of the land (the best of
any run), station temperatures RMS 6.7 C, bias +1.0 C.

![The computed greenhouse effect's biomes](figures/RADIATION_ASSESSMENT_computed_biomes.png)


### 3.4 Which to use

- **Earth, or a planet like it: `"fixed"`, 6 and 1.5** (the default). The most accurate biomes found
  (42% of the land over three years, from 39.6%).
- **A planet unlike Earth** (other gases, much more or less water, a different star or orbit):
  **`"computed"`**, with `greenhouse_gases` for its carbon dioxide and methane. Its greenhouse effect
  then follows from what is in its air, with nothing to calibrate, and on Earth it is within 1-3
  points of the calibrated one once settled, with better temperatures, rain and Köppen groups. Run
  it for at least two years after the spin-up, and check that its temperature has settled (thermodynamics.energy_budget, or the
  climate tool on successive years).

Whether `"computed"` should be the default is your decision: it is the more general and nearly as
accurate on Earth; `"fixed"` is the more accurate on Earth and settles faster.

(Since 18 November 2026 `"computed"`, following each column's own water, is the default: `CHANGES.md` section 24, and section 10 below.)



## 4. The layers

`[grid] level_spacing`: `"even"` (as before), `"stretched"` (finer near the ground and towards
the top: Isca's "uneven sigma", `grid.STRETCH`), or a list of the sigma of the interfaces, e.g.
`[0.88, 0.76, 0.64, 0.52, 0.41, 0.31, 0.21, 0.13, 0.06]` for 10 layers. States save their
interfaces, so they reload exactly (`grid/level_interfaces`), and runs move between sets of layers
as they already moved between numbers of them.

First, what even spacing already does: layers of equal pressure thickness are already stretched in
height, thin near the ground and thick aloft. With 20, the lowest is ~400 m thick and the highest
~5 km, with 4 above 200 hPa; with 10, the lowest is ~800 m (already about a boundary layer) and 2
above 200 hPa. So the proposed design (a boundary-layer layer, a few in the stratosphere) is close
to what even spacing gives at 10 layers.

Earth, the model as it was (fixed greenhouse 7 / 2.5) so that only the layers differ:

| Layers | Spacing | Biome | Group | Station T RMS | Cloud | Run time (relative) |
|---|---|---|---|---|---|---|
| 10 | even (lowest 0-0.8 km, 2 above 200 hPa) | 35.9% | 61.0% | 7.2 C | 0.48 | 0.55 |
| 10 | ~1 km boundary layer, 3 above 200 hPa | 35.4% | 59.8% | 7.3 C | 0.48 | 0.54 |
| 10 | thin surface layer (0-0.2 km) | 36.6% | 62.3% | 7.8 C | 0.61 | 0.56 |
| 10 | stretched | 35.2% | 60.9% | 7.1 C | 0.48 | 0.54 |
| 15 | even | 37.3% | 61.9% | 7.2 C | 0.49 | 0.73 |
| 15 | **stretched** | **38.7%** | 62.7% | 7.6 C | 0.59 | 0.74 |
| 20 | even (the default) | **39.6%** | 63.1% | 7.6 C | 0.57 | 1 |
| 20 | stretched | 34.0% (*) | 54.8% | 9.6 C | 0.85 | 1 |
| 30 | even | 33.3% (*) | 53.5% | 9.7 C | 0.84 | 1.4 |

(*) these two fell into the cold, cloudy climate of section 1, so they say more about that
sensitivity than about the layers. (The run times are from runs sharing the computer, so only
roughly in proportion; the cost per step is close to proportional to the number of layers.)

**Findings.** The number of layers matters more than their arrangement: 10 layers lose 3-4 points
of the biome score against 20 whatever their spacing, and at 10 a boundary-layer layer and extra
stratospheric layers made no difference. At 15, stretched layers did better than even ones and
were within the noise of 20 even layers at three-quarters of the cost: **15 stretched layers are a
good choice when the run time matters** (e.g. long or high-resolution runs). More layers are not
better with the physics as it is: the cloud and convection schemes were tuned at 20 even layers,
and 20 stretched or 30 even ones tipped the model into its cold, cloudy climate. The default stays
20 even layers.

What the layers don't fix: the **daily cycle** of the air is far too small (0.5-1 C over land
against ~10 C on Earth) with any layers, even a lowest layer only 200 m thick. The ground's own
daily cycle is small (~3 C): its heat capacity (`GROUND_HEAT_CAPACITY`, 1E6 J/m^2/K, ~0.5 m of
soil) and the weak heat flux into the air hold it down. A boundary-layer scheme, and a thinner
active soil layer, are the levers for that, not the layers. And the stratosphere (NEXT_STEPS 1.8)
still has no ozone heating; the grey radiation makes it nearly isothermal however many layers it
has, which is why extra layers there changed nothing measurable at the ground.

## 5. The subtropics' rain and the convection trigger

The rain's breakdown in the model before (3-year run): 88% of all the rain came from moist
convection, everywhere: 5.4-5.9 mm/day over the subtropical seas (Earth ~1-2), and most of the
mid-latitudes' (on Earth mostly from fronts). The scheme convects wherever air lifted from the
lowest layer has any buoyancy. The free troposphere is far too humid: relative humidity 0.5-0.6 at
1-10 km in the subtropics (Earth ~0.2-0.4, the dry sinking air that makes the deserts), 0.7-0.9
near the tropical tropopause (Earth ~0.3-0.5).

Two changes to the trigger were added as options (`moisture.py`) and tested at 1,200 pixels:

- **Entrainment** (`CONVECTION_ENTRAINMENT`, per metre): convection only where air rising from the
  lowest layer would still be buoyant while mixing in the air around it (1 - exp(-rate dz) of it
  over each height dz), so that dry air above chokes it. The standard remedy for this fault in
  climate models.
- **'Shallower' shallow convection** (`CONVECTION_SHALLOWER`, Frierson 2007): convection that
  doesn't rain moistens only up to where the drying below and the moistening above balance.

| 1,200 pixels, fixed 7 / 2.5 | Biome | Rain | Subtropical sea | Cloud | Convective share |
|---|---|---|---|---|---|
| As before | **39.6%** | 5.2 | 5.9 mm/day | 0.57 | 85% |
| Entrainment 0.5 per km | 37.0% | 4.3 | 4.7 | 0.74 | 50% |
| Shallower shallow convection | 32.3% | 6.0 | 6.2 | 0.49 | 93% |
| Entrainment, with the computed greenhouse effect and sunlight absorbed | 30.2% (computed: 29.6%) | 2.8 | 3.0 | 0.51 | 91% |

Entrainment does what it should (a fifth less rain over the subtropical seas), but the water it
holds back condenses instead as large-scale cloud (cloud cover 0.57 to 0.74), which cools the planet
and costs biome accuracy. 'Shallower' moistened the lower air more and made it worse. **Neither is
recommended; both stay as options (off by default)** for further work: a trigger change needs the
cloud scheme retuned with it (clouds from the relative humidity, `CLOUD_RH` 0.8, respond to the
extra humidity).

The larger finding is that **the subtropics' rain was mostly an energy problem**: with all the
sunlight reaching the ground, it had ~70 W/m^2 more to lose than on Earth, and lost it by
evaporating. Sunlight absorbed in the air cuts global rain from 5.2 to 4.5 mm/day with the fixed
greenhouse effect, and to 4.0 with the computed one (2.9, Earth's 2.7, with the first, layer-by-layer
versions, where the subtropical seas got 3.0 mm/day).

## 6. Other findings

- **The sun moved the wrong way.** The point under the sun moved eastward (`simulation.iterate_time`
  added to its longitude), while the planet's rotation (the Coriolis force) is eastward, as Earth's,
  so the sun should cross the sky westward: each place's day ran backwards relative to the
  rotation. Fixed. On Earth it made no difference to the biomes beyond the noise (the default
  configuration: 42.6% and 42.9% in two years before, 40.4%, 43.4% and 42.2% in three after), and the air's daily
  cycle nearly doubled (still small). It would matter more for slowly rotating planets and for
  anything tied to the time of day. The climate tool's local times are now right for new runs (for
  runs made before, its morning and afternoon are swapped).
- **Two climates** (section 1): the model can settle into a cold, cloudy state with little
  convection. Switch grids after a whole number of years of spin-up; be wary of runs with more
  than ~0.75 of the sky clouded.
- **The daily cycle** of the air is ~0.5-1 C over land (Earth ~10 C) whatever the layers (section
  4): the next fix is in the ground and the boundary layer.
- **Rain is still too heavy where it rains**: even in the best runs the stations get ~1.5-1.7 times
  their rain (median), and Australia's interior, Arabia and the Kalahari's edges are wetter than on
  Earth (the subtropical highs are still too weak). The computed greenhouse effect gets the total
  nearer (4.0 mm/day, Earth 2.7) but the pattern no better.

## 7. Cost

| | ms per step (1,200 pixels, 2 cores, sharing the computer) | Relative |
|---|---|---|
| 10 layers | 47 | 0.53 |
| 15 layers (stretched) | 63 | 0.72 |
| **20 layers** | **88** | **1** |
| 30 layers | 134 | 1.52 |
| 20 layers, no sunlight absorbed | 82 | (within the noise) |
| 20 layers, computed greenhouse effect | 83 | (within the noise) |
| ... with entrainment | 91 | +10% (moist convection lifts a second parcel) |

The new radiation costs nothing measurable. A year at 1,200 pixels and 20 layers takes ~35
minutes on 4 cores.

## 8. Files and settings

- New settings: `[grid] level_spacing`; `[physics] vapour_absorbs_sunlight`; `[planet] greenhouse`,
  `greenhouse_gases` (also in the settings window). Constants for the computed greenhouse effect and
  the convection options are in `claude_constants.py` and `moisture.py`, each explained there.
- New checks 26-29 in `check_model.py` (all 29 pass); `regression_test.py`'s baselines updated (the
  default physics changed: sunlight absorbed by water vapour, the sun's direction). The stand-alone
  program (`model/dist/CLAuDE_model`) was rebuilt (its output folder kept), passes its self-test and opens its settings window (which reads and writes the new settings).
- `Diagnostic-tools/earth_score.py` and `data/Koeppen-Geiger-ASCII.txt`: the scoring.
- `docs/research/figures/RADIATION_ASSESSMENT_*_biomes.png`: the maps of observed and modelled biomes, before and after.
- The runs themselves (~70, 12 GB) are in the session's scratch folder, not kept with the model.
- Nothing is committed (branch claude-rework).

## 9. What next

In order of what they would do for the biomes:

1. **The subtropical highs and the rain's pattern**: the remaining largest fault (deserts 16% of the
   land, against 27%). With the energy at the surface now about right, the circulation is the place
   to look: the subtropical highs and trade winds are too weak, and the mid-latitude westerlies
   missing (MOISTURE_ASSESSMENT.md).
2. **Clouds that hold in heat, and a non-grey radiation scheme** (a window and separate bands for
   water vapour and CO2): what the computed greenhouse effect needs to follow the water through the
   seasons and from place to place without running away, and so to beat the fixed one on Earth.
3. **A boundary layer and a thinner active layer of ground**: the daily cycle.
4. **The cloud scheme retuned with the convection trigger**: entrainment does dry the subtropics, but
   its water ends up as cloud.

## 10. Later: benchmarks and the climate sensitivity (18-22 November 2026)

In full in `DYNAMICS_ASSESSMENT.md` section 33.

- **Benchmarks.** RRTMG could not be installed. Against the empirical clear-sky formulas (Dilley and O'Brien 1998, Prata 1996), the computed grey greenhouse is right in moist columns and too sensitive to the water in dry ones (Sahara: halving the water lowers the DLR by 52 W/m², the formulas by 12-22). Its clear-sky feedback is Earth's (+1.8 W/m²/K). The fixed profile's desert DLR was far too high (Sahara 396 against ~303).
- **Refits** of one and two bands, a layer-wise vapour, and cloud longwave are closed: each frees the deserts only by moving the air's cooling upward (warming the planet), or warms the poles.
- **The deserts' low OLR is their too-moist air**, not the scheme.
- **The Southern Ocean is frozen** (−12 C, 87% ice at 50-65°S): its OLR is Earth's while its air is ~14 K colder, so the computed greenhouse is too weak over cold, dry columns. Turning the ocean transport on thaws it only slowly and warms the whole planet (section 33.8).
- **The climate sensitivity is far too high** (effective feedback ~0.3-0.6 W/m²/K after five to eight years; Earth ~1.1-1.3), from the clouds' sunlight feedback and the 40-65° sea ice and ground-trapped warming. The longwave feedback is Earth-like.
- **New option, off:** `CLOUD_LONGWAVE_HIGHEST_SIGMA` (only clouds above this sigma hold in longwave; `CHANGES.md` section 25).

