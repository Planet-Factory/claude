# Next steps: the model's weaknesses, and what might fix them

The work so far, and what was tried and dropped, is in `HISTORY.md`; the details are in `CHANGES.md` and the assessments. This file lists only what is still wrong and the candidate fixes. Each fix has a rough size:

| Size | Meaning |
|---|---|
| **S** | a day or two |
| **M** | about a week |
| **L** | several weeks, including testing |

## Where the model stands (4 November 2026)

These are three years of Earth on the defaults, at 2,400 pixels (the resolution for judging options), scored together (`DYNAMICS_ASSESSMENT.md` section 21, run RE4).

| | Model | Earth |
|---|---|---|
| Biome / graded score | 44.3% / 54.7% | |
| Desert and steppe (Köppen B), % of land | 15 | 27 |
| Rain (mm/day) / latent heat (W/m²) | 4.06 / 117 | ~2.7 / ~85 |
| Stations: rain (median ratio) | ×1.70 | |
| Stations: temperature bias / annual RMSE (C) | −0.9 / 5.3 | |
| Sea-level pressure 25-40N / 55-70N / 25-40S / 50-65S (hPa) | 1016 / 1020 / 1014 / 1005 | ~1017 / ~1010 / ~1016 / ~990 |
| Surface wind 40-55N / 40-55S (m/s) | +1.0 / +4.3 | ~+4.5 / ~+7.5 |
| Jets N / S (m/s) | 24 / 27 | ~30 / ~30 |
| Eddy momentum flux N / S (m²/s²) | 10 / −22 | ~40 / ~−50 |
| Static stability 40-50N / S (K) | ~40 / ~37 | ~33 / ~33 |
| Sea surface: Peru / Namibia / eastern equatorial Pacific (C) | 25 / 25 / 29.5 | 19 / 18 / 24 |

**Where the graded score's 45 lost points go:**

| Loss | Points |
|---|---|
| Too wet: the run isn't desert or steppe where Earth is | 16.5 |
| Wrong temperature group (mostly D against C, at the boundaries) | 11.3 |
| When it rains (the second letter) | 8.6 |
| Too dry: the run is desert or steppe where Earth isn't | 4.7 |
| Desert against steppe | 2.4 |
| Other | 1.9 |

---

## 1. The missing subtropical deserts (the largest loss)

**What's wrong.** Australia, southern Africa and western North America are almost never desert in the run. North Africa and Arabia are desert in 68% of the land that should be. The missed deserts get about twice the rain the Köppen B limit allows. On average the air *rises* over Australia and the inland deserts, as strongly as over the rainforest. The Sahara's summer descent is ~40% of Earth's (`DYNAMICS_ASSESSMENT.md` sections 20-21).

**Already ruled out** (`HISTORY.md` 26 Oct - 5 Nov):
- the land's water budget: runoff, the evaporation coefficient, the surface resistance (adopted, but it doesn't make deserts), and the dry-soil resistance;
- bright deserts (`DRY_LAND_ALBEDO`, an option): even Earth's desert albedo, prescribed, made none of Australia desert, and weakened the Sahara's descent and the Indian monsoon (`DYNAMICS_ASSESSMENT.md` section 22);
- stricter convection triggers (column moisture, entrainment, sub-cloud drying);
- the convection's parameters (reference humidity, relaxation time, the surface parcel's excess): they set the temperature and the water cycle, but hardly move the Hadley cells, the monsoon or the deserts' descent (`DYNAMICS_ASSESSMENT.md` section 24);
- radiative cooling aloft (a vapour band, two attempts);
- the moisture transport's numerics;
- resolution;
- the ocean's heat (Q-flux).

**Candidates:**
- **Monsoon heating (tested 10 Nov: a weak lever on the deserts).**
  - **The problem:** the Indian monsoon is ~2 months late (India's rain peaks in August-October) and its winds are half Earth's. The monsoon's north-south upper-tropospheric temperature gradient reverses on time, in May, but reaches only ~1 K against Earth's ~4 K. The heating stops below 200 hPa, and the spring plateau is cloudy and rainy (`DYNAMICS_ASSESSMENT.md` section 23).
  - **Not the problem (checked 5 Nov):** Tibet's height on the grid (only ~470 m low) and its heating of the air above it (~5 K warmer than its latitude in summer, as on Earth).
  - **Why it matters:** Earth's monsoon heating drives descent over the Sahara and the eastern Mediterranean (Rodwell and Hoskins 1996). The bright-desert runs (`DYNAMICS_ASSESSMENT.md` section 22) support this in the model: cooling the land weakened the Indian monsoon, and the Sahara's summer descent weakened with it, to under a third when the monsoon failed.
  - **Next step (S):** find why the gradient is weak. Compare the north and south sides' upper-tropospheric temperatures with reanalysis, and check how deep the convective heating over India and the Bay of Bengal reaches. The convection's parameters hardly change the gradient (section 24).
  - **Tested (10 Nov, `DYNAMICS_ASSESSMENT.md` section 28):** heating the monsoon regions by 2-3 K/day in summer (a patch) gives right-signed descent over the Sahara, Arabia, the eastern Mediterranean and the eastern Atlantic, but only ~+0.5 to +1.5 ×10⁻² σ/day, and no more with stronger, deeper or higher heating; a stronger monsoon also draws the zonal-mean ascent north. So fixing the monsoon would help the Sahara only modestly, and not Australia, southern Africa or western North America. Tibet is ~5 K warm at 300 hPa in summer, as on Earth, but ~0 at 200 hPa.
- **Why the air rises over subtropical land (S to diagnose, then M).** This is the route for Australia and southern Africa.
  - **The problem:** the Hadley cells are about Earth's strength and width (`DYNAMICS_ASSESSMENT.md` section 24), and over the sea at 29-35S the air sinks. Over the land at those latitudes it rises.
  - **Diagnosed (6 Nov):** the whole column rises, through deep convection that fires mostly at night, over the Amazon, Congo and Australia alike (Earth's land rains in the afternoon). The air is most buoyant at midday, but the scheme rains only where the column holds more than 70% of saturation on the lifted air's moist adiabat, which the day's heating warms.
  - **Tried (6 Nov):** `CONVECTION_LAND_REFERENCE` (off), the reference humidity on the air's own temperature over land. More rain at midday, but the night's is unchanged and the land still rises (`DYNAMICS_ASSESSMENT.md` section 24).
  - **The main cause:** by day the scheme moistens the dry boundary layer (40-50% RH) towards 70%, which makes the convection shallow. The same moistening keeps the deserts dry: switching it off made them vanish (section 15).
  - **Tried (6-7 Nov):** no moistening below cloud base (afternoon rain, but the deserts vanish) and convective downdraughts (`CONVECTION_DOWNDRAUGHT`, off: neutral, and they wet Arabia and Australia) (`DYNAMICS_ASSESSMENT.md` section 25). Every change that brings the land's rain into the afternoon also wets the dry subtropics.
  - **What this means:** the model's deserts are dry because their convection is made shallow, not because air sinks over them as on Earth. The timing can't be fixed cheaply until something else keeps them dry: the descent (monsoon heating above, cooler eastern seas below).
  - **Also seen:** the Amazon gets about a third of Earth's rain all year (two-year mean 1.7 against ~6 mm/day), which empties its soil and heats its ground to 51 C at midday. Worth a diagnosis of its own (S): the moisture flowing in from the Atlantic, and the Andes.
- **Why the air doesn't sink under the highs (diagnosed 8-9 Nov; `DYNAMICS_ASSESSMENT.md` section 26).** Convection does descent's job there: it warms the lower and middle troposphere as Earth's sinking air does, and rains ~4-5 mm/day. It fires because there is no trade inversion. The eastern seas are too warm, and the tropical troposphere too cold (850 hPa 5-6 K) because the deep tropics' boundary layer is too dry (RH 0.62, θe ~332 K, against Earth's ~0.8 and ~345-350). Six changes to the convection and boundary-layer schemes did nothing for the descent.
  - **Why the tropical boundary layer is dry (9-10 Nov, section 27):** the tropical air's net radiative cooling is ~145 W/m² (Earth ~110-120), so the sea must evaporate ~40% more than Earth's, through a gap to saturation twice Earth's. Heating the tropical air makes the subtropics sink over 60 days, but on the slab ocean the subtropical seas then warm too and the gain is mostly lost within a year. Cloud absorption 0.06 is worth ~+0.5 graded / +1.5 biome over 3 years, mostly from warmth (an option, off). A lasting fix needs the subtropical seas kept cool relative to the tropics: section 4.
  - **What the descent hides (10 Nov, section 28):** under the eastern-basin highs the air sinks at ~+7 for ~70% of the time, and for ~30% grid-scale deep convective storms (lasting ~1 day, ~600 km) drive it up at ~−7 and give 93% of the rain. The storms make their own ascent; it follows their onset. There is no trade inversion (+1.5 K across σ 0.85; Earth +5-10), but patching one in doesn't reduce the rain. The SE Pacific's regional (zonally asymmetric) descent is ~0 against Earth's ~+2; the zonal (Hadley) part is about right.
  - **Possible routes in the convection (M-L):** deep plumes that feel the dry free troposphere through their rain efficiency and depth, not only the trigger (`CONVECTION_ENTRAINMENT`, which didn't help); or a closure that limits how fast convection consumes the boundary layer where the column above is dry. Future tests should report the share of time in deep convection alongside the mean descent.
- **Cooler eastern oceans and stratocumulus** (section 4), which strengthen the subtropical highs' eastern flanks. **Now the strongest lever found** (8-9 Nov): a year with the eastern seas cooled to about Earth's scores +1.4 graded, +3.2 biome.

## 2. The water cycle is too strong

**What's wrong:**
- the rain is ~1.5 times Earth's, and the stations' rain 1.7 times observed;
- the energy-flow fixes of 21-23 Oct (cloud albedo, ozone) brought it down from 1.7 times, but not to Earth's.

The global rain equals the atmosphere's net radiative cooling, so it is set mostly by the radiation, not the moisture scheme.

**Candidates:**
- **The four-band longwave scheme** (`LONGWAVE_BANDS = 3`, an option) gets Earth's water cycle, but is ~5 biome points worse and 3-5 times too sensitive (`DYNAMICS_ASSESSMENT.md` section 13). Making it usable means taming three feedbacks:
  - the humidity-based clouds' feedback (a cloud scheme tied to the inversion or the vertical motion rather than relative humidity);
  - sea ice;
  - the polar lapse rate.

  This is **L**, and it would also fix section 3's stability.
- **The clouds' longwave effect** in the grey scheme (it is tuned into the greenhouse settings now).

## 3. Storms too weak, subpolar lows missing

**What's wrong:**
- the northern subpolar low is absent in the annual mean (1,020 against ~1,010 hPa), and the southern trough is 15 hPa too shallow;
- the surface westerlies are a quarter (north) and half (south) of Earth's;
- the eddy momentum flux is a quarter to a half of Earth's.

**Likely causes:**
- **The mid-latitude troposphere is too stable** (~40 against ~33 K) because the grey scheme has no upper-tropospheric cooling: see section 2.
- **The numerics create westerly angular momentum** (+6.5 Hadley units; `DYNAMICS_ASSESSMENT.md` section 3). The candidate is an advection of the wind that conserves angular momentum, or a more accurate TRiSK reconstruction (Peixoto 2016). **M-L**, and previously left out on purpose.
- **Antarctica on the grid is a fifth of its real height**, which weakens the southern trough. Less smoothing, or extra pixels over the ice sheet's edge (**S** to test).

## 4. The eastern tropical oceans are too warm

**What's wrong.** The eastern boundary seas (Peru, Namibia, California) are 3-7 C too warm, and the eastern equatorial Pacific 5 C. The slab ocean has no upwelling cold tongue or equatorward currents. So there is little stratocumulus (the scheme exists but seldom forms), and the highs' eastern flanks are weak.

**Already tried:** `ocean_transport` (diffusion, Ekman, upwelling), the gyres, deep-water upwelling and a Q-flux. They move the heat as they should, but don't raise the score.

**Candidates:**
- tune the ocean transport against the observed sea surface temperatures rather than the score (**M**);
- a cold upwelling source tied to the coastal wind stress (**S-M**).

**Tested 8-9 Nov** (`DYNAMICS_ASSESSMENT.md` section 26). The five eastern basins were cooled by 80 W/m², about what upwelling removes: an Earth-specific patch, as a diagnostic. The seas reach about Earth's temperatures, the air over them sinks twice as fast and rains a third less, and Australia's rain falls by a fifth. One year scores 56.0 / 47.3 against the control's 54.6 / 44.1. Stratocumulus still doesn't form: the inversion is still missing (section 1).

**Under the highs, how often deep convection fires doesn't depend on the sea's absolute temperature** (25-36% of the time from 14 to 30 C; section 28), but on the sea relative to the air above. Warming the tropical air instead won't last, because the slab seas warm with it (section 27): the cooling has to come from the ocean.

**So this now comes first, as a general model feature (S-M).** The existing `ocean_transport` already has Ekman transport and upwelling, so first find why it doesn't cool these basins by ~3 K: their coast-parallel winds, the resolution of the coastal strip, the depth of the upwelled water. Then tune it against the observed sea temperatures (the first candidate above), or add a coastal upwelling source tied to the wind stress.

## 5. Temperatures

**What's wrong:**
- **11 points are lost to the wrong temperature group,** mostly D against C in northern Eurasia, Canada and Europe;
- **the stations' temperatures** are 0.9 C cold on average, with an annual RMSE of 5.3 C;
- **the land's seasonal range** is ~1 C too large;
- **the air's daily cycle is too weak:** the 2 m air varies by 5.5-6.5 K over tropical and summer land in January (Earth's ~8-15 K), with the ground swinging 15-20 K. The ground stores the day's heat and stays 3.5-5 K warmer than the air all night. Halving `GROUND_DAILY_HEAT_CAPACITY` gives 7.3-9 K and a neutral score over two years; a thinner lowest layer does nothing. It does not cause the night-time rain (`DYNAMICS_ASSESSMENT.md` section 25).

**Candidates:**
- **Snow on land (S-M).** At the moment all land reflects 13%, and snow is treated as rain. Snow cover would brighten the northern continents in winter and spring, with the heat of melting delaying the spring warm-up. It would go in `land_sea_processes.py`, beside sea ice.
- **The ground-air heat exchange per surface type.** An option exists for rough land (`SURFACE_HEAT_TRANSFER_COEFF_LAND`).
- Several of the rain fixes above also move the temperature boundaries.

## 6. Radiation and the stratosphere

**What's wrong:**
- **the grey scheme** has no window and one greenhouse strength;
- **the top two layers** are ~40 K too warm, because the grey stratosphere cannot radiate away ozone's sunlight;
- **the stratosphere** has only two layers (uneven layers exist as an option, but more layers tipped the model cold and cloudy, because the clouds and convection are tuned to 20 even ones).

**Candidates:**
- the four-band scheme (section 2);
- **the grey scheme's cooling profile:** in the deep tropics it cools σ 0.55-0.7 at ~4.5 K/day (Earth ~2) and almost nothing above σ 0.3, and the air's net radiative cooling is ~145 W/m² (Earth ~110-120); this keeps the tropical boundary layer dry (section 27). The vapour band fixes the profile offline, but did little in a 60-day test;
- a stratospheric optical depth (an option exists);
- retuning the clouds so that more layers can be used (**M**).

## 7. Features still missing

- **Snow on land** (section 5).
- **An elliptical orbit:** Earth's changes the sunlight by ±3.5% over the year (**S**).
- **More planet settings:** the air's composition (gas constant, heat capacity) for other planets (**S**).
- **Extra pixels from a settings file:** `build_atmosphere(n, extra_points=...)` supports them, but the settings don't (**S**).
- **Hurricanes** need pixels of ~50 km, out of reach without much faster timestepping.

## 8. Known problems in the code

- **A run carried on from a saved state keeps the state's timestep.** `[grid] timestep` is applied only at the switch from the spin-up grid. To change it, edit `dt` in the state file, or fix `model_run.py` (**S**).
- **`UPWIND_PRESSURE_ORDER = 2` is unstable at 2,400 pixels and above** at the automatic timestep. If it is ever adopted, check 43 must pin order 1 for its "off" case.
- **Check 12** (the numerics' angular momentum) is measured at the 1-day hyperviscosity it was calibrated with. The default 3 days roughly doubles the drift.

## 9. Speed

Three-year runs at 2,400 pixels take ~11 hours, which limits how many options can be tested.

- **Longer timesteps (M-L).** A semi-implicit treatment of the fast pressure waves typically allows timesteps 3-6 times longer. The model already solves a sparse system each step (the hyperviscosity), so the building blocks are there. This is the largest speed-up available.
- **Local timestepping (L).** The smallest pixels set the timestep everywhere, so extra pixels (for terrain, or Tibet) are expensive.
- **numpy 2.x everywhere (S).** It makes `np.add.at` ~5 times faster.
- **Grid construction** (~40 s at 4,800 pixels) could be cached to disk (**S**).
- **A GPU or numba** for the sparse multiplies and the solve (**M**).

---

## Things to keep in mind throughout

- **Re-run `check_model.py` after every physics change,** and add a check for each new process. **Update the regression baselines** only for intended changes, saying why.
- **Judge climate changes at 2,400 pixels over three years.** A single year varies by about ±1 graded point. Look at where the credit is lost (`lost_map`, `dry_ratio`), not just the total.
- **The score's ceiling is ~86 graded, not 100:** the real Earth's own station normals, classified the same way, score 86 graded and 82% biome against Kottek's map. Each monthly temperature also carries ~0.5 K of noise from the times of day the saved states sample. Saving an accumulated 2 m temperature, as the rain already is (`precipitation_total`), would remove that noise (S).
- **Test at more than one resolution and on mixed pixel sizes.** Several bugs appeared only there.
- **Many plausible fixes have moved the error rather than removed it.** For example, suppressed convection reappears as large-scale rain, and less evaporation gives less rain. Check the budget (where the water and the heat go) before trusting a score.
- **Keep the readability goal.** One physical process per function and file, with the equations and references in the docstring, and new options off until tested.
