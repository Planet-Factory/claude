# What we've done so far

This is a dated record of the work on CLAuDE, from the original code to the current model. It covers what was done, what each step fixed, and what was tried and dropped. The model's remaining weaknesses, and what might fix them, are in `NEXT_STEPS.md`.

Further detail is in four kinds of document:
- `CHANGES.md` lists every change to the code and settings, section by section.
- The assessments hold the tests behind each decision:
  - `WORK_REPORT.md`;
  - `DRY_CORE_ASSESSMENT.md`;
  - `MOISTURE_ASSESSMENT.md`;
  - `RADIATION_ASSESSMENT.md`;
  - `SURFACE_PRESSURE_OPTIONS.md`;
  - `DYNAMICS_ASSESSMENT.md`.
- `PERFORMANCE.md` has the timings.
- `model/README.md` explains how the model works now.

**How Earth runs are judged** (from 19 Oct). `Diagnostic-tools/earth_score.py` compares a run of Earth with two sets of observations:
- **the observed Köppen-Geiger climate map:**
  - "biome" is the share of land with the right class;
  - "graded" gives partial credit for a class that is nearly right (from 22 Oct).
- **118 weather stations:** temperature and rain.

A single year's score varies by about ±1 point, so options are compared over three years.

---

## 5 October: the original model, made to work

When the work began, CLAuDE crashed on the first timestep with current Python. With older libraries it blew up within a simulated day: temperatures of 23 K and 753 K, and winds over 10,000 m/s.

**Bugs fixed:**
- latitude and longitude swapped in the wind calculations;
- directions across pixel boundaries that ignored the planet's curvature (mass errors up to 15%);
- a sign error that made rising air warm instead of cool (the main cause of the blow-ups);
- radiation about 10,000 times too weak;
- several smaller errors.

**Physics added:**
- winds that carry heat (advection);
- convective adjustment;
- friction near the ground only (as in Held and Suarez 1994);
- heat exchange between the ground and the air;
- absorption of sunlight high in the atmosphere;
- a damping "sponge" under the lid.

**Numerics:**
- local RBF-FD gradients (4-15 times more accurate);
- an implicit smoothing (hyperviscosity) that can only damp;
- the standard Lorenz layout of the layers;
- a slope-limited vertical transport;
- a timestep rule (about 2 s per km of the closest pixel spacing).

**Structure:** the code was split into one short file per process (`grid.py`, `dynamics.py`, `thermodynamics.py`, ...), with the physics working on whole arrays.

**Speed:** about 100 times faster per step. At 150 pixels, a step takes 0.014 s against 1.6-2.3 s.

`CHANGES.md` sections 1-3.

## 5-7 October: the first round of improvements

**Ground heat capacity.** Raised to a realistic value for land (1E6 J m⁻² K⁻¹). The ground's daily swing fell from ~60 K to ~10 K.

**Second-order horizontal advection** (limited). A blob carried once around the planet keeps 70% of its peak, against 16% before. Weather systems form sooner and at lower resolution.

**Curvature terms.** The wind is advected as a 3D vector, so a balanced, rotating atmosphere stays balanced.

**Smoothing where pixel sizes change.** It was 8-14 times too strong there, and is now within 2 times. But the extra damping had been holding back an instability on refined grids, from lopsided gradient stencils. Targeted damping was added for it (later replaced by smoothing the grid itself).

**Infrastructure:**
- saving and loading (a resumed run is identical to an uninterrupted one);
- spin-up on a cheap grid, then a switch to the full grid (about half the time to a settled climate);
- one commented settings file per run;
- an automatic timestep;
- a rebuilt GUI;
- `check_model.py` (11 checks) and `regression_test.py`, run on GitHub for every push.

**Decided against:** RK3 timestepping, which is harder to follow for a teaching model.

**Found:** the model created westerly angular momentum numerically. The sponge removed it, which made the surface winds easterly almost everywhere.

`WORK_REPORT.md`.

## 8-9 October: the TRiSK wind scheme

The numerical source of angular momentum came from the Coriolis term not matching how air moves between pixels. It was fixed by the TRiSK arrangement of the winds (Thuburn et al. 2009, Ringler et al. 2010; `trisk.py`):
- only the wind across each boundary is stepped forward;
- the Coriolis force is built from the continuity equation's own flow of air, so it does no work.

The source fell from ~0.1 to ~0.015 m/s per day at 150 pixels. Three other changes came with it:
- **The hyperviscosity was rebuilt** to leave the atmosphere's solid-body rotation alone, and made 10 times weaker.
- **Very short boundaries are merged out** of the dynamics.
- **The sponge damps only waves**, keeping the jets' angular momentum.

With these, the Held and Suarez (1994) benchmark is matched at 1,200 pixels:
- jets of ~25 m/s near 45°;
- surface westerlies at 35-65°;
- trade winds;
- no superrotation.

TRiSK is also ~40% faster than the old scheme.

`DRY_CORE_ASSESSMENT.md`.

## 10-13 October: radiation, resolution, energy and seasons

**Radiation calibrated.** The atmosphere had been ~20 K too cold:
- the sunlight was 1,000 W/m² instead of 1,361;
- the greenhouse effect was uniform instead of stronger in the tropics.

Sunlight, albedo and the greenhouse strength became planet settings. With Earth's values the global mean is 288 K.

**Default resolution 1,200 pixels.** 150 pixels is too coarse for a realistic circulation.

**Energy conserved.** The model had gained ~1.3 W/m² with all forcing off, and lost ~1.5 W/m² of friction heating. Three changes fixed it:
- heat is carried in flux form with the continuity equation's flow;
- compression heating comes from the same terms as the pressure force's work;
- dissipated kinetic energy heats the air.

Total energy is now conserved to ~0.01 W/m². Three attempts failed, each found by long runs rather than the checks:
- **compression heating from the mid-step wind.** It conserved energy exactly, but the temperature lagged the motion, and fast waves near the top grew without limit;
- **the mean surface pressure of two pixels in the flow of air.** It was unstable in ~100 m/s winds;
- **the centred vertical advection of the wind** (Simmons and Burridge 1981). It was unstable where air crossed more than half a layer per step.

**Other changes:**
- seasons (axial tilt and year length);
- an implicit Coriolis force;
- smoothing of grids with extra points, which removed the wind spikes on refined grids;
- planet constants read when used, so the planet can change within a session;
- GUI tabs and a globe view;
- double-click launchers.

## 14-16 October: surface pressure, terrain, seas and sea ice, several cores

**Surface pressure** became a planet setting, and the greenhouse effect scales with it.

**Terrain and seas** come from pictures (`terrain.py`):
- a height map and a land map, averaged over each pixel's area;
- a land fraction for each pixel, so coasts are gradual;
- optional extra pixels where the ground is steepest.

Over steep slopes, a reference atmosphere removes most of the pressure force's numerical error: from 30 m/s to 2 m/s over a steep test mountain in 10 days. Land and sea differ in heat capacity (a 50 m water layer) and in friction.

**Antarctic winds.** The winter winds over the ice sheet's edge reached 70-100 m/s. A bulk surface drag over land brought them to a mean of 16 m/s.

**Sea ice**, crude at first: frozen below 271 K.

**Several cores** (`parallel.py`, `run.cores`). The hyperviscosity's solve is shared between cores: 1.3-1.9 times faster per step on 6 cores.

## 16-18 October: water

`moisture.py` adds water vapour, evaporation, rain, moist convection and clouds:
- **water vapour** carried in flux form (water conserved to ~1e-15);
- **evaporation** from the sea, sea ice and a 150 mm soil bucket;
- **large-scale condensation;**
- **moist convection:** the simplified Betts-Miller scheme (Frierson 2007);
- **clouds** from the relative humidity and convection, reflecting sunlight.

Each process can be switched off. With water off, the model is exactly the dry model. The old 'rbf' wind scheme was removed first.

On Earth, the dry model's worst fault was gone: tropical seas had been 20-35 K too warm, and were now 27 C. New faults appeared:
- the planet was ~4 K too cold;
- the rain was ~60% too heavy;
- the subtropics were too wet, with only the Sahara a clear desert.

`MOISTURE_ASSESSMENT.md`.

## 19-20 October: sunlight in the air, the greenhouse effect, the layers, the ground

**Adopted:**
- **Sunlight absorbed by water vapour** (Lacis and Hansen 1974). Biomes 42.6%, from 39.6%; rain from 5.2 to 4.5 mm/day.
- **The sun moves westward.** It had moved eastward, so each place's day ran backwards.
- **Two layers of ground** (force-restore). The land's daily cycle rose from ~6 to ~14 C.
- **A 2 m air temperature** (Monin-Obukhov), used by the scores.

**Options, not adopted:**
- **A greenhouse effect computed from the gases and the water** (`greenhouse = "computed"`). Following the water locally ran away in the grey scheme, so it follows the zonal, yearly mean. The fixed profile stays the default, as it is more accurate for Earth.
- **Uneven layers** (`level_spacing`). Stretched or extra layers tipped the model into a cold, cloudy climate.
- **Convection triggers** (entrainment, Frierson's "shallower") and **stability-dependent heat exchange.** No better.
- **A boundary-layer scheme** (adopted the next day).

**The Earth score** (`earth_score.py`) was written.

`RADIATION_ASSESSMENT.md`.

## 20-21 October: the subtropical highs and the surface winds

**Diagnosis** (`SURFACE_PRESSURE_OPTIONS.md`):
- the subtropical highs were too weak;
- the southern westerlies and subpolar low were missing;
- the spin-up locked one hemisphere cold.

**New defaults:**
- **a spin-up without seasons;**
- **the boundary layer on**, with a 3-day hyperviscosity and a lower land drag. The northern westerlies rose from +0.5 to +2.7 m/s;
- **sea ice that forms and melts with its latent heat.**

**Option:** ocean heat transport (`ocean.py`: diffusion, Ekman transport and upwelling). It moves the heat correctly, but the climates came out 1-5 points worse.

## 21-23 October: energy flows and the sponge

**The energy flows were wrong in a way the temperatures hid.**
- The planet's albedo was 0.24, because the cloud albedo had drifted.
- The air absorbed too little sunlight.
- So the ground got ~42 W/m² too much. It lost it by evaporation, and the water cycle ran at 1.7 times Earth's.

**The sponge drained the westerly momentum.** It took ~22 Hadley units out of the stratospheric jets, so the surface winds ran easterly to put it back.

**New defaults:**
- cloud albedo 0.47 (planetary albedo 0.291);
- ozone's sunlight (5%, above σ 0.1);
- greenhouse 7.5 / 1.9;
- stratocumulus (Klein and Hartmann 1993);
- a sponge that conserves momentum.

Biomes rose from **36.0% to 42.3%**, and the surface wind belts took Earth's pattern in both hemispheres.

**Option:** two longwave bands with a window. It fixes the water cycle but warms the high latitudes.

`DYNAMICS_ASSESSMENT.md` sections 1-7.

## 22-23 October: the graded score, ocean gyres, rain

**The graded score** showed that three-quarters of the remaining error is rain. Most of that is land too wet to be desert or steppe.

**Options, all correct but not adopted:**
- wind-driven ocean gyres (Sverdrup balance with a western boundary current);
- deep-water upwelling;
- rain evaporating as it falls (adopted on 4 Nov);
- clouds absorbing sunlight;
- a smaller bucket;
- a lower evaporation coefficient (7E-4). Over four years it slowed the water cycle by ~12%, but the biomes were unchanged.

`DYNAMICS_ASSESSMENT.md` sections 8-11.

## 23-26 October: non-grey radiation

**A four-band longwave scheme** (`LONGWAVE_BANDS = 3`): the window, carbon dioxide's band, and water vapour's weak and strong bands. Over the following days these were added:
- Planck shares;
- a continuum that weakens in warm air;
- carbon dioxide's forcing set to Earth's;
- clouds thinner when cold;
- a diagnostic cloud scheme;
- rough land's exchange;
- convection lifting air from a heated surface.

With all of them it gets Earth's temperatures, water cycle and mid-latitude stability. But it is an option, not the default, for two reasons:
- the biomes are ~5 points worse than with the grey scheme;
- the climate sensitivity is 3-5 times Earth's.

The grey scheme's excessive stability had been hiding the feedbacks of the humidity-based clouds, sea ice and the polar lapse rate. A full radiation code (RRTMG) was not available for this Python on Windows.

`DYNAMICS_ASSESSMENT.md` sections 12-13.

## 26-27 October: why the deserts are too wet

**Tested, not adopted:**
- **convection only in moist columns** (`CONVECTION_COLUMN_MOISTURE`). The water rains out as large-scale condensation instead, and the biomes are 2-8 points worse;
- **thinner layers near the ground;**
- **a water-vapour band** on top of grey. It gives Earth-like upper-level cooling, but scores ~4 points worse;
- **whole land or sea pixels.** The deserts dry, but so do the tropics;
- **convection that only dries below cloud base.** The deserts almost vanish.

**The score** was changed to blend only land pixels at coasts.

`DYNAMICS_ASSESSMENT.md` sections 14-15.

## 27-28 October: a numerical instability over steep terrain

Upwinding the surface pressure across a steep step pumped air uphill, and drove a growing mode over high ground: from rest, it doubled every 1-3 days. **The fix**, `advection.UPWIND_RELATIVE_TO_TERRAIN`, is on by default since 28 Oct. It upwinds the departure from the terrain's reference pressure instead.

This was the largest single gain:
- graded 52.9 at 1,200 pixels (from 49.6);
- 54.7 at 2,400 pixels (from 48.9);
- the Asian monsoon, the southern highs and the coastal upwelling winds much closer to Earth.

`DYNAMICS_ASSESSMENT.md` section 16.

## 28-29 October: the highs, resolution and the ocean

**Diagnosis:** the subtropical highs are still 1-2 hPa weak, and the subpolar lows far too weak.

**Tested:**
- **A second-order pressure upwinding.** Neutral, and unstable at 2,400 pixels: not recommended.
- **The vapour band again.** Not recommended.
- **Resolution.** 2,400 pixels is clearly better than 1,200, and became the resolution for judging options.
- **A prescribed ocean heat flux (Q-flux), as a diagnosis.** It improves the temperatures but not the score, so the ocean is not what holds the highs back.

`DYNAMICS_ASSESSMENT.md` section 17.

## 30 October - 2 November: the land's rain

**Tested:** runoff before the bucket, a land surface resistance, and the lower evaporation coefficient.
- The bucket's overflow already runs off 31% of the land's rain (Earth ~35%), so runoff isn't needed.
- **`LAND_SURFACE_RESISTANCE` = 100 s/m is the default since 2 Nov.** It gave +1.5-2 graded points, confirmed by an independent pair of runs.

**Found:** over the deserts, rain minus evaporation is ~0. They rain back their own evaporation, so making evaporation harder can't make deserts.

**The Q-flux on the new defaults** (2 Nov) no longer lowers the score, but still doesn't raise it.

`DYNAMICS_ASSESSMENT.md` sections 18-19.

## 2-3 November: where the score is lost

**A map of the lost credit.** The missing subtropical deserts lose ~18 of the ~47 points: North Africa and Arabia, Australia, southern Africa, Central Asia and western North America. They get about twice the rain the Köppen B limit allows. Halving the rain there would turn only 40% of them into desert.

**Tested:** a soil resistance that rises as the soil dries (`SOIL_DRYNESS_RESISTANCE`). Neutral, as it limits itself: an option, off.

`DYNAMICS_ASSESSMENT.md` section 20.

## 3-4 November: the convection trigger, the deserts' air, rain evaporation

**The stricter convection trigger, retested at 2,400 pixels:** the deserts get wetter again. Rejected.

**A humidity budget** of the deserts found two things:
- the moist air is not numerical, and is not carried in sideways;
- it comes from mean *ascent*. Over Australia the air rises as strongly as over the rainforest, and the Sahara's summer descent is ~40% of Earth's.

**The monsoon** is still ~2 months late, and Tibet's upper air is 6-9 K too cold.

**Rain evaporating as it falls: `RAIN_EVAPORATION` = 4 is the default since 4 Nov.** Over three years at 2,400 pixels it gave +1 biome and +0.4-1 graded. It dries the Sahara (rain from 1.66 to 1.17 mm/day), and leaves the heavy tropical rain alone.

`DYNAMICS_ASSESSMENT.md` section 21; `CHANGES.md` section 19.

## 4-5 November: bright deserts

**Tested: a land albedo that rises as the soil dries** (`DRY_LAND_ALBEDO`, the Charney feedback), at 0.25-0.45, and at 0.45 only below 25 mm or 10 mm of soil. Off: an option.
- Most land's soil is partly dry for some of the year, so the albedo rose everywhere. It cooled the land and dried the tropics' dry seasons, not the missing deserts, whose soil holds ~70 mm.
- At 0.35 it lost 2.5 graded points over three years. The 10 mm version was neutral and 0.6 C colder.

**A diagnostic: Earth's deserts made bright whatever the soil.** None of Australia became desert (its rain fell by a fifth to a quarter, against the half needed). The Sahara's summer descent *weakened*, and the Indian monsoon failed. Bright land is not what the missing deserts lack.

`DYNAMICS_ASSESSMENT.md` section 22; `CHANGES.md` section 20.

## 5 November: the check over Tibet

**Checked: Tibet's height on the grid, and how the plateau heats the air above it** (a run from March to December on the defaults). No code changed.
- **The grid's Tibet is only ~470 m low** (3,844 against 4,317 m over 28-38N 78-100E; the plateau's pixels average 4,334 m). Less smoothing would add ~3 K at most.
- **The plateau heats the air above it about as on Earth:** 500-200 hPa is ~5 K warmer than its latitude in June-July. The earlier "6-9 K colder" compared sigma levels (~205 against ~355 hPa), and some scratch scripts had the calendar ~2.6 months off (the model's day 0 is the March equinox). Both are fixed. The scores and seasonal maps were never affected.
- **What is wrong:** the warmth stops below 200 hPa, the spring plateau is cloudy and rainy with weak sensible heating, and the monsoon's north-south temperature gradient reaches only a quarter of Earth's. The monsoon is still late (India's rain peaks in August-October) and its winds half Earth's.

`DYNAMICS_ASSESSMENT.md` section 23.

## 5-6 November: the convection's parameters

**Tested: the convection scheme's reference humidity (0.6-0.9), its relaxation time (1-8 h), and lifting the heated surface's air (the boundary layer's excess, at 0.3-1.0).** Ten one-year runs at 2,400 pixels; then the best three, and the two best together, for three years. No code or defaults changed.
- Slower or moister convection cools the model by 2-4 C and loses 3-6 points. Faster or drier convection (1 h, 0.6) is neutral over three years but still warming. Both together lose ~2 points (+2 C, wetter). The surface excess drifts cold.
- **The circulation hardly moves:** the Hadley cells' strength by ±10%, their edges by ±2°. The monsoon's gradient stays ~1 K (Earth ~4), and the Sahara's descent never strengthens.
- **The Hadley cells are not too wide:** their strength is Earth-like, and their descent reaches ~30N and 27S. What is wrong is over land: at 29-33S the air sinks over the sea but rises over Australia, southern Africa and South America.
- **That land convects deeply, and mostly at night** (a 30-day January run saved every 3 hours). The Amazon, Congo, Australia and southern Africa rain 2-3 times as much at night as at midday, though their air is most buoyant at midday. Earth's land rains in the afternoon. The likely cause is the scheme's rule for when convection rains, which the day's heating makes harder to meet.
- **New option, off: `moisture.CONVECTION_LAND_REFERENCE`** (check 48), taking the land's reference humidity on the air's own temperature. It brings 20-70% more rain into the land's middays but leaves the night's. Over two years it is neutral to slightly better (pooled graded 55.0 at 0.5, 54.7 at 1.0), within the noise, and the circulation is unchanged. Not adopted.
- **The main cause is the scheme moistening the dry boundary layer below cloud base,** which makes the day's convection shallow. It is also what keeps the deserts dry (switching it off made them vanish, 27 Oct), so the fix would be convective downdraughts, a larger change.

`DYNAMICS_ASSESSMENT.md` section 24.

---

## 6 November: checking the Earth score (`earth_score.py`)

**Is the score judging the model fairly?** Yes, with three caveats. Nothing changed. Scripts in the scratchpad `night2/`: `score_audit.py`, `alias_check.py`.
- **The pipeline is right:** the rain is the exact total between saved states (not a snapshot), the temperature is the model's 2 m air, the months follow the model's calendar (day 0 = March equinox), only the land of nearby pixels is blended, the temperature is corrected for height at 6.5 K/km, and the cells are weighted by area. The Köppen rules are Kottek et al.'s, except the C/D boundary at 0 C (Kottek: −3 C) and the dry threshold's seasons split at 70% (Kottek: 2/3).
- **The real Earth does not score 100.** Classifying the 118 stations' own 1991-2020 normals with the same code, against Kottek's map (1951-2000) at the same place, agrees 79% by class, 91% by group, 82% by biome and **86% graded**: borderline climates (Af/Am, Mediterranean/steppe) and a city in a 0.5° cell. So the model's ~54 graded is about two thirds of what is reachable. Kottek's −3 C makes that test slightly worse (Beijing, Seoul and Stockholm, ~1 C warmer now than in 1951-2000, become C), so 0 C is kept.
- **The time of day sampled:** each month's ~6 states (every 5.125 days, 3 hours later each time) miss some times of day. From DI_C's diurnal cycle this puts ~0.5 K of noise (RMS; 95% of land under 1 K) into each monthly temperature, none into the annual mean. Runs from the same start sample the same hours, so comparisons between them are fair; it adds to the noise between years.
- **The stations' heights** come from the model's height map. It is within ~200 m of the real heights except at Cusco and Ulaanbaatar (~450 m too high: those two read ~3 K cold).
- **Seen on the way: the air's daily cycle is weak.** In January the 2 m air over the Amazon, Congo, Australia and southern Africa varies by 5.5-6.5 K (the lowest layer by only ~2-2.5 K), while the ground under it swings by 15-20 K (Earth's air there: ~8-15 K). (Corrected 7 Nov: this first gave the lowest layer's range as the air's.)

---

## 6-7 November: downdraughts, the sub-cloud layers and the land's daily cycle

**Can the land rain in the afternoon without wetting the deserts?** Not with these changes. Nothing adopted. Details in `DYNAMICS_ASSESSMENT.md` section 25 and `CHANGES.md` section 22.
- **(A) No moistening below cloud base** (`CONVECTION_MOISTENS_SUBCLOUD` False), retried on today's defaults: the land's rain moves to the afternoon, as on Earth, but the deserts almost vanish again (B climates 15% to 4% of land; graded 54.6 to 50.2).
- **(B) Convective downdraughts below cloud base:** new option `moisture.CONVECTION_DOWNDRAUGHT` (off; check 49). Strong, they stop the tropical land's convection. Weak (0.1; 0.2 with drier downdraughts), they bring the afternoon's rain up to the night's and nearly double the Amazon's rain, but wet Arabia and Australia. Two years pooled: 54.0 and 55.0 graded against the control's 54.2: neutral.
- **A thinner lowest layer** (~130 m under ~320 m) changes neither the timing nor the air's daily range; one year scores 54.1 (neutral). Land heat transfer 3.5 times as strong cools the midday ground by 7-10 K but not the timing, and the land ends 1 C colder (51.3).
- **What sets the air's daily cycle:** the ground's daily heat capacity. Halved, the 2 m range rises from 5.5-6.5 K to 7.3-9 K (Earth 8-15), but the rain's timing doesn't change. So the night-time rain is the convection scheme's own; the land surface sets only the size of the daily cycle. Two years with it halved score 53.7 / 44.5 (control 54.2 / 43.8): neutral, default kept.
- **The Amazon's soil is nearly empty because it rains a third of Earth's all year,** not because of the soil. The Congo, with full soil, rains at night too.
- **The control repeats exactly** (SW_C2 = SW_C, 54.6 / 44.1). All 49 checks pass, and the regression test is unchanged.

---

## 8-9 November: why the subtropical air doesn't sink (first investigations)

**Diagnostics only: no code or defaults changed.** Details in `DYNAMICS_ASSESSMENT.md` section 26.
- **Under the sea highs, convection does descent's job.** The radiation cools the air there about as on Earth. Convection, in a third or more of the pixels, warms the lower and middle troposphere instead of the descent, and rains ~4-5 mm/day (Earth 0.1-0.5). The descent there is only in the upper troposphere.
- **The convection fires because there is no trade inversion:** the surface air, lifted, stays buoyant from ~840 to ~630 hPa. Two reasons:
  - **the eastern seas are ~3-5 K too warm;**
  - **the tropical troposphere is too cold** (850 hPa 5-6 K, 500 hPa 3 K; the summer subtropics ~7 K), because the deep tropics' boundary layer is far too dry (RH 0.62 against Earth's ~0.8, θe ~332 against ~345-350 K). The subtropical seas' air is then nearly as buoyant as the tropics'.
- **Sixty-day tests, against the spread of three controls:** only removing the subtropics' convection (an artificial patch) or holding the eastern seas 3 K cooler makes the air sink. The cooler seas dry the SE Atlantic from ~4 to 0.8 mm/day. Six changes to the convection and boundary-layer schemes do nothing for the descent: no moistening below cloud base, leaving the sub-cloud air alone, reference humidity 0.6, entrainment, Frierson's 'shallower' scheme, and a shallower boundary layer.
- **A year with the eastern seas cooled by 80 W/m²** (an Earth-specific patch, as upwelling would; not a model feature): the seas reach about Earth's temperatures, the rain under the highs falls by a third, and the score rises from 54.6 / 44.1 to **56.0 / 47.3**. But stratocumulus still doesn't form, and the rain under the highs is still ~3 mm/day.
- **Nothing moved the subtropical highs:** their strength is a separate question (section 17).
- **Also found:** southern Africa's winter ascent is orographic, the trades forced up the eastern escarpment; and the boundary-layer scheme and the convection trade ~12 g/kg/day of water between them in the lowest layers.

---

## 9-10 November: why the tropical boundary layer is too dry; a sweep of cloud absorption

**No code or defaults changed.** Details in `DYNAMICS_ASSESSMENT.md` section 27.
- **The deep tropics' air near the sea is dry because the air needs too much heat from the sea.** Its net radiative cooling is ~145 W/m² (Earth ~110-120): the grey longwave cools the middle troposphere about twice as fast as Earth's and the air absorbs too little sunlight. The sea's latent heat is ~170 W/m² (Earth ~110-130), which needs a gap to saturation twice Earth's.
- **Sixty-day tests:** stronger surface exchange (×1.3, or `SURFACE_STABILITY`) raises θe only by evaporating more, and doesn't help the descent. Heating the tropical free troposphere (a patch) makes the subtropical seas' air sink and halves their rain. Of the radiative candidates, cloud absorption 0.08 gave half the patch's descent; the vapour band, despite an Earth-like cooling profile, did almost nothing. None moistened the boundary layer.
- **Three years of `CLOUD_ABSORPTION` at 0.02, 0.04, 0.06, 0.08 (and one year of 0.12):** the best is **0.06, at 54.4 / 46.0 on the yearly mean against the control's 53.8 / 44.6**. 0.08 drifts warm. Over years the subtropical seas warm with the tropics and the extra descent is mostly lost; the gain comes mainly from removing the cold bias (−0.8 C to about +0.4). The option stays off pending the user's decision.

---

## 10 November: what drives the subtropical descent

**No code or defaults changed.** Details in `DYNAMICS_ASSESSMENT.md` section 28.
- **Zonal against regional:** the Hadley cells' (zonal) share of the subtropical descent is about right, a little weak at 20-30S in the southern winter. The deficit is regional: the SE Pacific's regional descent is ~0 (Earth ~+2), and the Sahara's is negative.
- **Monsoon heating** (patches heating South Asia, Tibet, West Africa or Mexico by 2-3 K/day in summer): right-signed descent to the west (Sahara, Arabia, eastern Mediterranean, eastern Atlantic), but only ~+0.5 to +1.5, and it doesn't grow with more heating. A stronger monsoon also pulls the zonal-mean ascent north. Tibet's upper troposphere is warm at 300 hPa as on Earth (an apparent cold anomaly was an artefact of σ levels over the plateau), but not at 200 hPa.
- **The inversion:** the eastern basins have no trade inversion (+1.5 K across σ 0.85; Earth +5-10). Patching one in (cooling at the boundary layer's top, energy-neutral or not) doesn't reduce the rain. The rain comes from grid-scale deep convective storms in ~30% of the time, lasting about a day, which make their own ascent. The eastern seas, cooled relative to the air above, remain the leading lever.

---

## The score over time

Earth runs with the defaults of the time. The numbers are not strictly comparable: the runs, the years scored, the score itself (coastal blending from 27 Oct) and the judging resolution all changed along the way.
| Date | Model | Biome | Graded |
|---|---|---|---|
| 20 Oct | sunlight absorbed by vapour (1,200 pixels) | 42.6, from 39.6 | |
| 21 Oct | boundary layer, new spin-up | 36.0 | |
| 23 Oct | energy flows and sponge | 42.3 | 50.1 |
| 28 Oct | terrain fix (1,200 / 2,400 pixels) | 42.5 / 45.3 | 52.9 / 54.7 |
| 2 Nov | surface resistance (2,400, 3-yr) | 45.4 | 54.1 |
| 4 Nov | rain evaporation (2,400, 3-yr) | 45.4 | 54.0 (pooled 54.7) |
