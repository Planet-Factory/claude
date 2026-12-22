# Next steps: the model's weaknesses, and what might fix them

The work so far, and what was tried and dropped, is in `HISTORY.md`; the details are in `CHANGES.md` and the assessments. This file lists only what is still wrong and the candidate fixes. Each fix has a rough size:

| Size | Meaning |
|---|---|
| **S** | a day or two |
| **M** | about a week |
| **L** | several weeks, including testing |

## The new default (9 December 2026)

**Snow on land and convective momentum transport are now on by default, with `greenhouse_gases` 1.06** (`DYNAMICS_ASSESSMENT.md` sections 41-42, `CHANGES.md` section 29). Five years from the same settled state, biome / graded:

| Pixels | New default | Previous default | Gain |
|---|---|---|---|
| 1,200 | 51.9 / 58.7 | 46.1 / 55.7 | +5.8 / +3.0 |
| 2,400 | 51.8 / 58.6 | 46.6 / 56.0 | +5.1 / +2.6 |
| 4,800 | 52.4 / 58.8 | 47.8 / 56.5 | +4.7 / +2.3 |

- **What it changed:** the ice caps (the Antarctic interior was scored as tundra) and the boreal forests' edges; less excess rain (the stations' rain ×1.1-1.25, against ×1.35-1.5); arid climates over 22-28% of the land (Earth 27).
- **What it didn't:** the trades and eddies, the monsoon's timing, the subtropical highs.
- **New weaknesses:**
  - **more of the rain loss is now too dry** (~6.5 points at 1,200 pixels, ~9 at 2,400; previously ~5), largely the monsoons, which the convective momentum transport dries;
  - **taiga scored as tundra** (~3.5% of the land): the snow lingers and the summers are too cold;
  - **the northern sea ice grows slowly at higher resolution** (at 4,800 pixels 0.081 to 0.097 over five years, against 0.087 on the previous default; 2,400 pixels cools ~0.1 K a year, 4,800 ~0.4 K a year with either default): `greenhouse_gases` ~1.07 may suit 2,400 pixels and above better, and 4,800 needs a calibration of its own.
- **Next:** the too-wet tropics (savanna scored as rainforest; section 2).

The table below is the previous default's, measured on 23 November; it has not been measured again in full for the new one.

## Where the model stands (23 November 2026)

**The defaults since 18 November:** the greenhouse follows each column's own water (`greenhouse = "computed"`), with the ocean transport off and no snow on land. The table shows two years of Earth at 2,400 pixels (run NC3, days 10220-10951). It is measured like-for-like against a year of the old default (the fixed greenhouse, run OCY), with the same scripts (`DYNAMICS_ASSESSMENT.md` section 34). Eight run-years of the new default's control (NC, NCP, NC3) score biome 46.7-49.0 (mean ~47.6) and graded 54.7-57.1 (mean ~56). A single year varies by about ±1.5 points.

| | New default | Old default (fixed greenhouse) | Earth |
|---|---|---|---|
| Biome / graded score | 48.1% / 57.1% | 46.2% / 54.7% | |
| Desert and steppe (Köppen B), % of land | 20 | 14 | 27 |
| Rain (mm/day) / latent heat (W/m²) | 3.55 / 102 | 4.03 / 117 | ~2.7 / 80-88 |
| Sensible heat (W/m²) | 10.5 | 18.6 | 17-24 |
| The air's net radiative cooling (W/m²) | 113 | 136 | 98-112 |
| Stations: rain (median ratio) | ×1.37 | ×1.74 | |
| Stations: temperature bias / annual RMSE (C) | −0.1 / 7.0 | −0.9 / 5.1 | |
| Stations: tropics (\|lat\| < 25) bias (C) | +5.7 | +1.6 | |
| Stations north of 45N: winter (DJF) bias (C) | −13.8 | −9.0 | |
| Stations: seasonal range too large by (C) | 4.2 | 2.1 | |
| Tropical sea (\|lat\| < 15) surface (C) | 31.7 | 28.4 | ~28 |
| Open sea 60S-60N against OISST: bias / RMSE (K) | +1.6 / 3.6 | −0.3 / 2.3 | |
| Eastern basins: SE Pacific / SE Atlantic (C) | 26.0 / 25.7 | 24.2 / 24.2 | 21.9 / 21.7 |
| Subtropical seas, east minus west (K) | −0.4 to −2.0 | +0.3 to −0.7 | −3.2 to −4.5 |
| Southern sea ice (million km²) | 38-49 all year | | 3-19 |
| North Atlantic 50-65N sea ice, winter / summer | ~70% / ~60% | | ~10% / 0 |
| Sea 55-70N, winter / summer (hPa) | 1010-1019 / 1025-1026 | | ~1006 / ~1011 |
| Sea-level pressure 25-40N / 55-70N / 25-40S / 50-65S (hPa) | 1017 / 1019 / 1015 / 1009 | 1016 / 1020 / 1014 / 1006 | ~1017 / ~1010 / ~1016 / ~990 |
| Surface wind 40-55N / 40-55S (m/s) | +1.6 / +3.2 | +1.1 / +4.2 | ~+4.5 / ~+7.5 |
| Jets N / S (m/s) | 27 / 32 | 23 / 26 | ~30 / ~30 |
| Eddy momentum flux 30-45° N / S (m²/s²) | 18 / −25 | 7.5 / −24 | ~40 / ~−50 |
| Static stability 40-50N / S (K) | 46.5 / 45.5 | 40 / 37.5 | ~33 / ~33 |
| Equator-pole surface temperature N / S (K) | 55.5 / 65.2 | 50.0 / 56.6 | |
| 2 m air's daily cycle over land, \|lat\| < 55 (K) | 4.8 (ground 13.3) | 4.4 (ground 12.2) | ~8-15 |
| Rain: Amazon / India / Sahara / inland Australia (mm/day) | 3.6 / 1.9 / 0.4 / 3.1 | 3.5 / 2.7 / 1.1 / 3.8 | ~6 / ~3.3 / ~0.2 / ~1 |
| India's rain peaks in | September (3.8) | September (4.9) | July |

**What the new greenhouse changed.**
- **Better:**
  - the scores (+2);
  - the water cycle (−12%);
  - the Sahara;
  - the jets;
  - the northern eddies (more than doubled).
- **Worse:**
  - the tropics are 4 K too hot at the sea surface and +5.7 C at the stations;
  - the land north of 45N is 14 C too cold in winter;
  - the Southern Ocean is frozen;
  - the mid-latitudes are more stable;
  - the southern trough is weaker;
  - the sea temperatures are further from OISST.
- **Why the station temperatures look fine:** the near-zero station bias is these two errors cancelling. The annual RMSE is 7.0 C, against 5.1 on the old default.

**Where the graded score's 43 lost points go** (NC3, two years):

| Loss | Points |
|---|---|
| Too wet: the run isn't desert or steppe where Earth is | 11.9 |
| Wrong temperature group (mostly D against C, at the boundaries) | 10.9 |
| When it rains (the second letter) | 8.7 |
| Too dry: the run is desert or steppe where Earth isn't | 5.5 |
| Desert against steppe | 2.3 |
| Other | 3.6 |

**Tested 23-24 Nov** (two years each from NC3's start, `DYNAMICS_ASSESSMENT.md` section 34); none adopted:
- **the evaporation coefficient** (EV6, EV14): not the source of the excess rain (section 2);
- **cloud absorption 0.06** (CA6): within the noise, and warmer;
- **a greenhouse less steeply tied to the water** (the GX runs, eight variants): it fixes the hot tropics, much of the excess rain and part of the cold winters at once, but loses 2-6 biome points over two years in every version (section 5). The circulation (section 3) is the remaining common cause of the cold continental winters and the temperature-group loss.

---

## 1. The missing subtropical deserts (the largest loss)

**What's wrong.** Australia, southern Africa and western North America are almost never desert in the run. North Africa and Arabia are desert in 68% of the land that should be. The missed deserts get about twice the rain the Köppen B limit allows. On average the air *rises* over Australia and the inland deserts, as strongly as over the rainforest. The Sahara's summer descent is ~40% of Earth's (`DYNAMICS_ASSESSMENT.md` sections 20-21).

**Already ruled out** (`HISTORY.md` 26 Oct - 5 Nov):
- the land's water budget: runoff, the evaporation coefficient, the surface resistance (adopted, but it doesn't make deserts), and the dry-soil resistance;
- bright deserts (`DRY_LAND_ALBEDO`, an option) on the fixed greenhouse: even Earth's desert albedo, prescribed, made none of Australia desert, and weakened the Sahara's descent and the Indian monsoon (`DYNAMICS_ASSESSMENT.md` section 22). With a greenhouse that follows the water and a window it works dynamically but makes the deserts too cold (section 32, below);
- stricter convection triggers (column moisture, entrainment, sub-cloud drying);
- the convection's parameters (reference humidity, relaxation time, the surface parcel's excess): they set the temperature and the water cycle, but hardly move the Hadley cells, the monsoon or the deserts' descent (`DYNAMICS_ASSESSMENT.md` section 24);
- radiative cooling aloft (a vapour band, two attempts);
- the moisture transport's numerics (the vertical advection too: `DYNAMICS_ASSESSMENT.md` section 31);
- resolution;
- the ocean's heat (Q-flux);
- the stability (3 Dec, `DYNAMICS_ASSESSMENT.md` section 40): six patches that cut it by 5-12 K leave the deserts' rain unchanged;
- the deserts' soil (5 Dec, section 41): emptying it over Earth's deserts gains only 1-2 points.

**Candidates:**
- **The deserts' own loop of rain and evaporation (diagnosed 3 Dec, `DYNAMICS_ASSESSMENT.md` section 40).**
  - **The problem:** the deserts don't import moisture. They rain 1-3 mm/day of their own evaporation (Earth ~0.1-0.7), fed at low levels by the wet land around them.
  - **The winds:** weak, and westerly over the Sahara, Arabia, Australia and the Kalahari, where Earth's are the trades. Stronger trades would bring dry air in (section 3).
  - **Over SW Asia** the loop takes the spring heating as latent heat (Arabia 2.6 mm/day, Earth ~0.2), which may be why the monsoon is late (section 41).
- **Monsoon heating (tested 10 Nov: a weak lever on the deserts).**
  - **The problem:** the Indian monsoon is ~2 months late (India's rain peaks in August-October; on the new default in September, at 3.8 mm/day, with only 1.2-2.1 in June-July and a 1.9 mean against Earth's ~3.3) and its winds are half Earth's. The monsoon's north-south upper-tropospheric temperature gradient reverses on time, in May, but reaches only ~1 K against Earth's ~4 K. The heating stops below 200 hPa, and the spring plateau is cloudy and rainy (`DYNAMICS_ASSESSMENT.md` section 23).
  - **Not the problem (checked 5 Nov):** Tibet's height on the grid (only ~470 m low) and its heating of the air above it (~5 K warmer than its latitude in summer, as on Earth).
  - **Why it matters:** Earth's monsoon heating drives descent over the Sahara and the eastern Mediterranean (Rodwell and Hoskins 1996). The bright-desert runs (`DYNAMICS_ASSESSMENT.md` section 22) support this in the model: cooling the land weakened the Indian monsoon, and the Sahara's summer descent weakened with it, to under a third when the monsoon failed.
  - **Next step (S):** find why the gradient is weak. Compare the north and south sides' upper-tropospheric temperatures with reanalysis, and check how deep the convective heating over India and the Bay of Bengal reaches. The convection's parameters hardly change the gradient (section 24).
  - **Tested (10 Nov, `DYNAMICS_ASSESSMENT.md` section 28):** heating the monsoon regions by 2-3 K/day in summer (a patch) gives right-signed descent over the Sahara, Arabia, the eastern Mediterranean and the eastern Atlantic, but only ~+0.5 to +1.5 ×10⁻² σ/day, and no more with stronger, deeper or higher heating; a stronger monsoon also draws the zonal-mean ascent north. So fixing the monsoon would help the Sahara only modestly, and not Australia, southern Africa or western North America. Tibet is ~5 K warm at 300 hPa in summer, as on Earth, but ~0 at 200 hPa.
- **Why the air rises over subtropical land (S to diagnose, then M).** This is the route for Australia and southern Africa.
  - **Diagnosed (17-18 Nov, `DYNAMICS_ASSESSMENT.md` section 32): the deserts are energy sources** (+25 to +31 W/m² a year; Earth's Sahara ~−40). Their outgoing longwave is the same as wet land's (~255 W/m²), because the default `"fixed"` greenhouse ignores the air's water, and their ground is dark (albedo 0.13), which the control's excess desert cloud hides.
  - **With Earth's desert albedo prescribed and two longwave bands whose opaque band follows the water** (a diagnostic), every desert becomes a sink at about Earth's values, the air sinks over all of them, Australia included, and Australia becomes 43% desert (0% now). The dynamics are right.
  - **But the scores fall:** the bright deserts' ground goes ~13 K too cold, and dry climates spread. **Next (M):** radiation that keeps a bright, dry desert hot at the ground while it loses energy at the top (a better window: the four-band scheme of section 2 or `WINDOW_VAPOUR_DEPTH`), then a desert albedo from the model's own state.
  - **Tested (18-22 Nov, `DYNAMICS_ASSESSMENT.md` section 33): the radiation is not the lever.** On the new default, Earth's desert brightness makes the deserts sinks that stay hot (ground 27 C), but they rain as much as before. Refitted one- and two-band schemes and cloud longwave don't help. The desert OLR is low (Sahara ~276, Earth ~290-300) mostly because the desert air is too moist (column water 25 kg/m², Earth 15-18; upper air ~60% RH, Earth ~25%). So the lead is what moistens the desert air (the items below), not the radiation.
  - **The problem:** the Hadley cells are about Earth's strength and width (`DYNAMICS_ASSESSMENT.md` section 24), and over the sea at 29-35S the air sinks. Over the land at those latitudes it rises.
  - **Diagnosed (6 Nov):** the whole column rises, through deep convection that fires mostly at night, over the Amazon, Congo and Australia alike (Earth's land rains in the afternoon). The air is most buoyant at midday, but the scheme rains only where the column holds more than 70% of saturation on the lifted air's moist adiabat, which the day's heating warms.
  - **Tried (6 Nov):** `CONVECTION_LAND_REFERENCE` (off), the reference humidity on the air's own temperature over land. More rain at midday, but the night's is unchanged and the land still rises (`DYNAMICS_ASSESSMENT.md` section 24).
  - **The main cause:** by day the scheme moistens the dry boundary layer (40-50% RH) towards 70%, which makes the convection shallow. The same moistening keeps the deserts dry: switching it off made them vanish (section 15).
  - **Tried (6-7 Nov):** no moistening below cloud base (afternoon rain, but the deserts vanish) and convective downdraughts (`CONVECTION_DOWNDRAUGHT`, off: neutral, and they wet Arabia and Australia) (`DYNAMICS_ASSESSMENT.md` section 25). Every change that brings the land's rain into the afternoon also wets the dry subtropics.
  - **What this means:** the model's deserts are dry because their convection is made shallow, not because air sinks over them as on Earth. The timing can't be fixed cheaply until something else keeps them dry: the descent (monsoon heating above, cooler eastern seas below).
  - **Also seen:** the Amazon gets too little rain: 3.6 mm/day on the new default and 3.5 on the old (Earth ~6; the 4 Nov runs had 1.7, with an empty soil and the ground at 51 C at midday). Worth a diagnosis of its own (S): the moisture flowing in from the Atlantic, and the Andes.
- **Why the air doesn't sink under the highs (diagnosed 8-9 Nov; `DYNAMICS_ASSESSMENT.md` section 26).** Convection does descent's job there: it warms the lower and middle troposphere as Earth's sinking air does, and rains ~4-5 mm/day. It fires because there is no trade inversion. The eastern seas are too warm, and the tropical troposphere too cold (850 hPa 5-6 K) because the deep tropics' boundary layer is too dry (RH 0.62, θe ~332 K, against Earth's ~0.8 and ~345-350). Six changes to the convection and boundary-layer schemes did nothing for the descent.
  - **Why the tropical boundary layer is dry (9-10 Nov, section 27):** the tropical air's net radiative cooling is ~145 W/m² (Earth ~110-120), so the sea must evaporate ~40% more than Earth's, through a gap to saturation twice Earth's. Heating the tropical air makes the subtropics sink over 60 days, but on the slab ocean the subtropical seas then warm too and the gain is mostly lost within a year. Cloud absorption 0.06 is worth ~+0.5 graded / +1.5 biome over 3 years, mostly from warmth (an option, off). A lasting fix needs the subtropical seas kept cool relative to the tropics: section 4.
  - **What the descent hides (10 Nov, section 28):** under the eastern-basin highs the air sinks at ~+7 for ~70% of the time, and for ~30% grid-scale deep convective storms (lasting ~1 day, ~600 km) drive it up at ~−7 and give 93% of the rain. The storms make their own ascent; it follows their onset. There is no trade inversion (+1.5 K across σ 0.85; Earth +5-10), but patching one in doesn't reduce the rain. The SE Pacific's regional (zonally asymmetric) descent is ~0 against Earth's ~+2; the zonal (Hadley) part is about right.
  - **Possible routes in the convection (M-L):** deep plumes that feel the dry free troposphere through their rain efficiency and depth, not only the trigger (`CONVECTION_ENTRAINMENT`, which didn't help); or a closure that limits how fast convection consumes the boundary layer where the column above is dry. Future tests should report the share of time in deep convection alongside the mean descent.
- **What dry descending air would be worth (13-16 Nov, `DYNAMICS_ASSESSMENT.md` section 30):**
  - **The ceiling:** drying the free troposphere only over Earth's deserts (a patch) gains 4-5.5 biome and 5-6 graded points.
  - **Placed by the model:** drying it wherever the model's own air is sinking gains ~3 biome points in two successive years. That is worth a scheme (**M**): stronger subsidence drying, or less moistening of the sinking free troposphere.
  - **What doesn't work:** drying the whole 12-40° belt, or removing deep convection there, gains nothing.
  - **The rest needs the descent placed better:** the model's sinking air also covers the savanna and monsoon margins.
- **Levers on the sinking air (tested 16-17 Nov, `DYNAMICS_ASSESSMENT.md` section 31): none works.**
  - **Tried:** cooler eastern seas, a trade inversion, and weaker radiative cooling of the free troposphere. Each makes the convection under the highs fire less often and rain less, but none dries the free troposphere (RH ~0.55, deserts ~0.59) or gains beyond the noise.
  - **Over the sea** the convection's moistening (towards 70% of saturation) sets the humidity: without it the eastern seas' free troposphere dries to 0.45 and the descent strengthens 60%. A water-conserving way for the convection to detrain less into dry columns is the route there (**M**); a lower target humidity is not (it rains more).
  - **Over the deserts** the air is moistened from below, by the large-scale vertical advection and the boundary layer, because it doesn't sink there. So the placement of the descent over land (the item above on why the air rises over subtropical land) comes first.
- **Cooler eastern oceans and stratocumulus** (section 4), which strengthen the subtropical highs' eastern flanks. **Now the strongest lever found** (8-9 Nov): a year with the eastern seas cooled to about Earth's scores +1.4 graded, +3.2 biome. On the ocean-off defaults of 16 Nov the same patch gained only the noise (`DYNAMICS_ASSESSMENT.md` section 31).

## 2. The water cycle is too strong

**What's wrong:**
- the rain is ~1.3 times Earth's (3.55 against ~2.7 mm/day), and the stations' rain 1.37 times observed;
- the energy-flow fixes of 21-23 Oct (cloud albedo, ozone) and the computed greenhouse (18 Nov) brought it down from 1.7 times, but not to Earth's.

**How the energy budget sets the rain.** In the long run the latent heat equals the air's net radiative cooling less the sensible heat. On the new default the cooling is 113 W/m², within Earth's estimates (98 Trenberth 2009, 112 Stephens 2012). The sensible heat is 10.5 W/m² against Earth's 17-24, so the air gets ~10 W/m² too much of its heat as latent heat. With Earth's sensible heat the latent heat would be ~89 W/m², Earth's. **So the surface's split between latent and sensible heat is now as much to blame as the radiation.** The rest is the sea's: over the tropical seas (SST 31.7 C) the latent heat is 187 W/m² with sensible heat ~0, and the sensible heat is 7 W/m² over the open sea, against Earth's ~12. The land's split (54 / 24 W/m²) is close to Earth's (38 / 27).

**How the sea evaporates (checked 23 Nov).**
- **The formula:** a bulk formula, E = ρ C_E |V| (q_sat(T_ground) − q₁) (`moisture.surface_fluxes`).
  - q₁ and the wind are the lowest layer's (σ 0.975, ~200 m), with a 1 m/s gust, solved implicitly.
  - C_E = `EVAPORATION_COEFF` = 1E-3, the same as the heat's (`SURFACE_HEAT_TRANSFER_COEFF`).
  - Over land the surface resistance (`LAND_SURFACE_RESISTANCE` 100 s/m) and the soil's bucket are in series.
- **The coefficient is ~25% high for its height:** at a 200 m reference height the neutral coefficient over the sea is ~0.8E-3 (~1.2-1.3E-3 at 10 m). The unstable tropical surface layer partly makes up for it.
- **Over the tropical seas** the lowest layer is at 64% humidity, 12.8 g/kg short of saturation at the sea's temperature.

**Candidates:**
- **Convective momentum transport (the default since 9 Dec; `DYNAMICS_ASSESSMENT.md` sections 41-42).** The station rain fell from ×1.44 to ×1.1-1.2, and the too-wet loss by 2-3 points. But the monsoons dried, and the too-dry loss rose: a monsoon that survives it is the open question.
- **A lower evaporation coefficient (tested 23-24 Nov, `DYNAMICS_ASSESSMENT.md` section 34): not adopted.**
  - **It is a strong lever:** the surface sheds the heat as sensible heat and longwave instead, so the rain is not fixed by the radiation alone.
    - `EVAPORATION_COEFF` 0.6E-3 gives rain 2.85 mm/day, latent heat 83 and sensible heat ~19 W/m² (Earth's split), and the stations' rain ×1.12.
    - 1.4E-3 gives 3.90 mm/day.
  - **But the tropical sea warms** (to 34.6 C in year 2, already 4 K too hot), and the scores don't gain: in year 2, 46.0 / 55.9 at 0.6E-3 and 47.8 / 56.5 at 1.4E-3, against the control's 47.8 / 56.7. 1.4E-3 gives the best sea temperatures against OISST (bias +0.2, RMSE 2.9 K) but 7% more rain.
  - **So the evaporation scheme is not the source of the strong water cycle:** the water cycle follows the longwave. The flatter greenhouse (section 5) cuts the rain by up to 16% at the same coefficient. A coefficient that depends on the reference height and stability (Monin-Obukhov), with sensible heat and evaporation sharing it, would be the physical version (**S-M**).

- **The four-band longwave scheme** (`LONGWAVE_BANDS = 3`, an option) gets Earth's water cycle, but is ~5 biome points worse and 3-5 times too sensitive (`DYNAMICS_ASSESSMENT.md` section 13). Making it usable means taming three feedbacks:
  - the humidity-based clouds' feedback (a cloud scheme tied to the inversion or the vertical motion rather than relative humidity);
  - sea ice;
  - the polar lapse rate.

  This is **L**, and it would also fix section 3's stability.
- **The clouds' longwave effect** in the grey scheme (it is tuned into the greenhouse settings now).
- **The greenhouse that follows each column's own water (tested 17-18 Nov, `DYNAMICS_ASSESSMENT.md` section 32): the default since 18 Nov.** `greenhouse = "computed"` with `VAPOUR_GREENHOUSE_ZONAL` 0, `COLUMN_VAPOUR_OPTICAL_DEPTH` 2.5 and `greenhouse_gases` 1.2-1.3 brings global rain from 4.0 to ~3.3-3.55 mm/day and gains ~+2 biome and graded points over two years and three runs, with no runaway. The fixed profile was a compensating error: uncalibrated (1.5 K warm), the computed greenhouse scores no better, and the zonal-water version only matches the control.

## 3. Storms too weak, subpolar lows missing

**What's wrong:**
Measured again on the new default (23 Nov, the table above):
- **the northern subpolar low is still absent** in the annual mean (1,019 against ~1,010 hPa);
- **the southern trough is 19 hPa too shallow,** worse than the old default's 15 (1,009 against 1,006 and Earth's ~990);
- **the surface westerlies are about a third of Earth's in the north and under half in the south** (1.6 and 3.2 m/s);
- **the eddy momentum flux is under half of Earth's** (18 / −25 against ~40 / −50), though the northern flux has more than doubled from the old default's 7.5;
- **the jets are now about Earth's strength** (27 / 32 m/s).

**Not the temperature gradient** (tested 23-24 Nov, `DYNAMICS_ASSESSMENT.md` section 34.4): a flatter greenhouse cuts the equator-pole contrast by 5-13 K and the stability by 1-4 K, and the subpolar low (1,014-1,018 hPa) and the westerlies (1.5-2.1 m/s) don't change, while the jets and eddies weaken. This is now the likeliest common cause of the cold continental winters (no maritime air) and of the temperature-group loss.

**Tested 24-25 Nov** (`DYNAMICS_ASSESSMENT.md` section 35):
- **Not the damping.** The kinetic energy dissipated (~2.4 W/m²) is Earth's, though 40% of it is in the sponge and hyperviscosity. Weakening the hyperviscosity (9 days), the sea drag (0.8E-3) or the boundary layer's momentum mixing (×0.5), or lowering the sponge (σ 0.1), each for two years, stays within a point of the control: each damping term weakened is taken up by another. A 1-day hyperviscosity is neutral too. The dry core's Held-Suarez benchmark *does* depend on it: the 3-day default (from 21 Oct) moves its surface westerlies to 30-50°, and 1 day restores the documented result.
- **The stability is the lever.** Convection plays no part at 40-55°: the upper troposphere is ~10 K too warm in winter, a radiation error (section 2). Cooling it at 30-70° (a diagnostic patch, −0.3 and −0.6 K/day) lowers the stability by 4-7 K, doubles the northern eddy flux, strengthens the jets and southern westerlies and deepens the lows; −0.3 K/day gains +1.5 / +1.7 points over two years.
- **The missing northern low is mostly a summer high.** In June-August the pressure rises all the way to the pole (the sea at 55-70N 1,024-1,026 hPa, Earth ~1,011), with the seas 8-11 hPa above the land. It is the same in every run and on the old default; nothing tested moves it. In winter the lows are 4-13 hPa too shallow.
- **The northern seas are frozen** (section 5): a prescribed 60 W/m² into the North Atlantic and North Pacific (taken from the tropical sea) halves the ice and deepens the winter lows by 9 hPa (+1.8 graded), but leaves the storms and the summer high unchanged.
- **Sea drag 0.8E-3 and the sponge from σ 0.1 together** (CSP): two years 48.8 / 57.4 and 46.9 / 56.5 (mean 47.9 / 57.0, within the noise); the southern trough 3 hPa deeper and the southern westerlies and eddies stronger in both years, but more rain (3.75 mm/day) and 0.9 K warmer: not adopted.

**Tested 4-7 Dec** (`DYNAMICS_ASSESSMENT.md` section 41):
- **The trades are ~60% of Earth's** (−2.5 to −3 m/s against −4 to −5) and ~0 at ±25°.
  - **Not the drag:** the stress per unit of wind is Earth-like.
  - **The eddies are weak:** half Earth's kinetic energy and a quarter of its momentum convergence, though they carry Earth's heat.
- **On an aquaplanet the deep convection reverses the eddies' momentum flux,** and convective momentum transport fixes it.
  - On Earth the flux is already poleward, and convective momentum transport barely moves the winds.
  - Nor do limits on the deep convection, the sponge, the drag, the boundary layer, the hyperviscosity, rough land or 2,400 pixels.

**Likely causes:**
- **The mid-latitude troposphere is too stable** (~46 against ~33 K on the new default; ~40 on the old) because the grey scheme has no upper-tropospheric cooling: see section 2. Confirmed on 24-25 Nov as the main lever for the storms (`DYNAMICS_ASSESSMENT.md` section 35.5).
- **The numerics' angular momentum** (+6.5 to +9.8 Hadley units in the Earth runs; `DYNAMICS_ASSESSMENT.md` section 3) changes sign with the flow: in the dry core they remove westerly momentum (−5.4, section 35.1), so they are not a steady westerly source. An advection of the wind that conserves angular momentum, or a more accurate TRiSK reconstruction (Peixoto 2016), remains a candidate. **M-L**, and previously left out on purpose.
- **The summer polar high is in the moist atmosphere itself** (tested 25-26 Nov, `DYNAMICS_ASSESSMENT.md` section 36). It survives with Earth's sea temperatures north of 40N (pole 1,026 against 1,031 hPa), with no land (aquaplanets: pole 1,020-1,022) and on the Aqua-Planet Experiment's benchmark (QOBS), which the model fails: surface westerlies at 10-30°, easterlies from 30° to the pole, the eddy momentum flux equatorward at 25-60° and the pressure rising to 1,025 hPa at the pole. Not the type of greenhouse, the boundary layer, the hyperviscosity, the stability or the upper-tropospheric gradient (relaxed to Earth's: still equatorward). The dry core passes Held-Suarez. The frozen seas add ~5 hPa and remote terrain ~7 (half Tibet, Greenland none). The old terrain upwinding's relief of the high is its spurious stationary flux (section 16). **Next** (**M**): start from the Held-Suarez forcing and add the model's physics one piece at a time (surface fluxes, condensation, convection, radiation) until the eddy flux turns equatorward; the same cause probably weakens the storms.
- **Ocean heat into the northern seas** (section 4): fixes much of the northern winter, not the storms. The overturning option (`ocean_overturning`, off; `DYNAMICS_ASSESSMENT.md` section 38) now supplies it.
- **Antarctica on the grid is a fifth of its real height**, which weakens the southern trough. Less smoothing, or extra pixels over the ice sheet's edge (**S** to test).

## 4. The eastern tropical oceans are too warm

**What's wrong.** The eastern boundary seas (Peru, Namibia, California) are 3-7 C too warm, and the eastern equatorial Pacific 5 C. On the new default the eastern basins average 26.0 (SE Pacific) and 25.7 C (SE Atlantic), against Earth's ~22. That is 2 K warmer than on the old default, because the whole tropical sea is 31.7 C (Earth ~28). The subtropical seas are only 0.4-2 K cooler in the east than in the west (Earth 3-4.5). The slab ocean has no upwelling cold tongue or equatorward currents. So there is little stratocumulus (the scheme exists but seldom forms), and the highs' eastern flanks are weak.

**Already tried:** `ocean_transport` (diffusion, Ekman, upwelling), the gyres, deep-water upwelling and a Q-flux. They move the heat as they should, but don't raise the score. A two-layer ocean (a 300 m deep layer, 26-30 Nov, `DYNAMICS_ASSESSMENT.md` section 37) has no good equilibrium: with no cold source it only carries heat poleward and warms the planet.

**Candidates:**
- tune the ocean transport against the observed sea surface temperatures rather than the score (**M**);
- heat into the northern seas, as the Gulf Stream, North Atlantic Drift and Kuroshio bring: as a prescribed 60 W/m² (a patch, 25 Nov, `DYNAMICS_ASSESSMENT.md` section 35.6) it halves the northern sea ice and gains 1.8 graded points. **Now an option** (`ocean_overturning`, off; section 38): `latitudes` 20 Sv carries Earth-shaped heat (~2.3 PW out of the tropics) and scores about as the model without it, but it settles only with `greenhouse_gases` ~0.89, and from scratch the planet finds a colder climate. Adopting it needs a spin-up that starts warm (**S-M** to test);
- a cold upwelling source tied to the coastal wind stress (**S-M**).

**Tested 8-9 Nov** (`DYNAMICS_ASSESSMENT.md` section 26). The five eastern basins were cooled by 80 W/m², about what upwelling removes: an Earth-specific patch, as a diagnostic. The seas reach about Earth's temperatures, the air over them sinks twice as fast and rains a third less, and Australia's rain falls by a fifth. One year scores 56.0 / 47.3 against the control's 54.6 / 44.1. Stratocumulus still doesn't form: the inversion is still missing (section 1).

**Under the highs, how often deep convection fires doesn't depend on the sea's absolute temperature** (25-36% of the time from 14 to 30 C; section 28), but on the sea relative to the air above. Warming the tropical air instead won't last, because the slab seas warm with it (section 27): the cooling has to come from the ocean.

**The ocean's thermocline and western return (11-13 Nov, section 29) now make the east-west contrast** (options, off). But they bring their own weaknesses:
- **The planet settles ~1.35 K warm over the sea** (stations ~+1 C), even with the export from the tropics at Earth's ~2.9 PW (`EKMAN_LATITUDE` 12 or `THERMOCLINE_CONTRAST` 6, section 30). Against observed sea temperatures this is partly a correction:
  - the northern seas, 2.5-4.5 K too cold with the ocean off, come within 1 K of Earth's;
  - but the 20-65S seas are 1-2 K too warm (too much heat goes south: −1.2 PW at 30S against −0.8);
  - sea ice is under half of Earth's.
  The biome score comes back only to the ocean-off level (~45), because the land north of 40N is then too warm (tundra becomes boreal forest). The cold seas had been hiding that. Halving the gyres' heat (`GYRE_HEAT_FRACTION` 0.15) brings the transport at 30S to Earth's level, but the southern seas stay 1.5 K warm: the low cloud lost over the 40-60° seas matters more. Next: that cloud and the sea ice (**M**), and the land's warm bias (section 5).
- **Settling:** with the ocean on during the spin-up, a run from scratch settles within ~2 years. Switching the ocean on cold under a 50 m sea takes 5-8. A longer spin-up does not help (section 30).
- **No gyres where an ocean is wider than three-quarters of its latitude circle** (`GYRE_LONGEST_STRETCH`), so a planet with one small continent gets none of this.
- **No stratocumulus or trade inversion even over cooled eastern seas** (section 1).

## 5. Temperatures

**What's wrong:**
- **11 points are lost to the wrong temperature group,** mostly D against C in northern Eurasia, Canada and Europe;
- **the tropics are too hot:** on the new default the stations within 25° of the equator are +5.7 C (+6.7 in June-August; old default +1.6), and the tropical sea is 31.7 C (Earth ~28). The likely cause is the computed greenhouse's steep dependence on the water in moist columns (see GX6 below);
- **the Southern Ocean is frozen** on the new default (`DYNAMICS_ASSESSMENT.md` section 33.8): the 50-65°S sea averages −12 C with 87% ice cover (Earth ~0-3 C, ~10-30%), and the southern ice covers 38-49 million km² all year (Earth 3-19). The OLR there is Earth's while the air is ~14 K colder: the computed greenhouse is too weak in cold, dry columns. Most of the 40-65° surface-albedo feedback is this ice. The ocean transport (on, with or without the gyre settings) thaws it only slowly (−9 to −7 C and 64-69% ice after two years) and warms the whole planet by 0.8-1.7 K, still rising, costing 1-9 biome points (section 33.8);
- **the northern seas freeze too** (`DYNAMICS_ASSESSMENT.md` section 35.3 and 35.6): the North Atlantic at 50-65N is ~70% ice in winter, its surface at −20 C (Earth ~7 C, mostly open), and ~60% in summer; the North Pacific at 45-60N is ~50% and ~40%. So the continents downwind get no maritime air. A prescribed 60 W/m² of ocean heat halves the ice, brings the seasonal range 1.4 C closer and cuts the temperature loss by 1.7 points, but a third of the North Atlantic stays frozen. The cause (section 36.1): no ocean heat transport (the slab sea's annual budget closes at ~0, Earth's North Atlantic gives the air 50-80 W/m²), with the computed greenhouse doubling the ice; and the ice scheme has no ocean heat under the ice, no limit to its thickness (Arctic 9.5 m) and loses the mixed layer's heat store once frozen. A deeper mixed layer (×6) does little; 120 W/m² all year opens the seas but overheats them in summer. **Candidate** (**M**): a two-layer ocean, a thin surface layer that freezes over a deep layer that carries the transport and mixes up in winter, so that heat stored in summer reaches the winter sea and the underside of the ice;
- **the stations' temperatures** (new default): a bias of −0.1 C, but an annual RMSE of 7.0 C (old default −0.9 and 5.1). The two errors cancel:
  - the tropics are +5.7 C;
  - the stations north of 45N are −7.8 C, and −13.8 C in winter;
- **the land's seasonal range** is 4.2 C too large on average, and 12.7 C too large north of 45N (old default 2.1 and 10.5);
- **the air's daily cycle is too weak:** the 2 m air varies by ~4.8 K a day over land within 55° of the equator (Earth's ~8-15 K), while the ground swings ~13 K. In January it is 5.5-6.5 K over tropical and summer land, with the ground swinging 15-20 K. The ground stores the day's heat and stays 3.5-5 K warmer than the air all night. Halving `GROUND_DAILY_HEAT_CAPACITY` gives 7.3-9 K and a neutral score over two years; a thinner lowest layer does nothing. It does not cause the night-time rain (`DYNAMICS_ASSESSMENT.md` section 25).

**Candidates:**
- **A greenhouse less steeply tied to the water (tested 23-24 Nov, `DYNAMICS_ASSESSMENT.md` section 34): not adopted.** `COLUMN_VAPOUR_EXPONENT` 0.4-0.8 (from 1.09), with `COLUMN_VAPOUR_OPTICAL_DEPTH` recalibrated, with and without the ocean transport (runs GX4-GX8OC). The first run, GX6 (0.6, D 2.862, the default's global OLR), in year 1:
  - **What it does:** in a fixed-state calculation the tropics radiate 9 W/m² more and the 35-60° belt 6 W/m² less, and the downward longwave at 35° and poleward rises by 20-24 W/m².
  - **Year 1, better:**
    - the stations' annual RMSE falls from 7.05 to 5.6 C;
    - the winter north of 45N improves from −15.4 to −7.4 C, and the tropics from +5.3 to +4.5;
    - the equator-pole contrast falls from 54.6 to 46.7 K (north), and the stability from 46 to 43 K.
  - **Year 1, worse:**
    - the biome score falls by 5 points (42.3, against 47.5) and the graded score by 0.8, mostly through more land too dry (7.0);
    - the planet is 1.3 K warmer, and the Southern Ocean's ice is still shrinking (37.5 to 31.7 million km² at the same season).
  - **The other runs:**
    - **At the default's OLR every version warms the planet,** and with the ocean transport it keeps warming (~+0.9 K a year). The biome loss is at the taiga's southern edge: the warm runs' northern summers cross 10 C for a 4th month.
    - **Made cooler** (D 2.068 at exponent 0.6, with the ocean transport: GX6OK), year 1 matched the control's biome score with +2.5 graded, the tropics +1.8 C and rain 3.16 mm/day. But it drifts cold, and in year 2 it scores 42.9 / 54.5 (control 47.8 / 56.7), with the best temperatures so far: the tropics −0.1 C, a tropical sea of 27.6 C, and rain 2.98 mm/day with latent heat 86 W/m². GX8OC (0.8, D 2.220) is 43.8 / 56.2 in year 2.
    - **No version deepens the subpolar low or strengthens the westerlies;** the jets and eddies weaken as the gradient falls (section 3).
  - **Worth revisiting** once the circulation is better: it is the best setting for the temperatures and the water cycle, and needs no code (two constants).
- **Snow on land (the default since 9 Dec, `DYNAMICS_ASSESSMENT.md` sections 41-42).** It fixed the Antarctic interior (scored as tundra without it) and part of the boreal forests. It cools the planet through the Arctic sea ice, so the default greenhouse is 1.06. Left: taiga scored as tundra (~3.5% of land), where the snow lingers and the summers are too cold.
- **The ground-air heat exchange per surface type.** An option exists for rough land (`SURFACE_HEAT_TRANSFER_COEFF_LAND`).
- Several of the rain fixes above also move the temperature boundaries.

## 6. Radiation and the stratosphere

**What's wrong:**
- **the grey scheme** has no window and one greenhouse strength;
- **the grey band is too sensitive to the water in dry columns** (Sahara: halving the water lowers the DLR by 52 W/m², the empirical formulas by 12-22). Refitting within the one- and two-band family can't fix this without moving the air's cooling upward and warming the planet (`DYNAMICS_ASSESSMENT.md` section 33). It wasn't checked against a line-by-line-calibrated code (RRTMG was not available);
- **the model has two climates with the same settings** (`DYNAMICS_ASSESSMENT.md` section 38.3): at `greenhouse_gases` 0.90 with the overturning on, a run from scratch settles at 13 C with the Southern Ocean frozen, and one carried on from a warm state at 16.5 C. The ice and the clouds hold either;
- **the climate sensitivity is far too high** (section 33). ±2% sunlight runs are still drifting apart after eight years, with an effective feedback of ~0.3-0.6 W/m²/K (Earth ~1.1-1.3): over 6 K per doubled CO2. The longwave feedback is Earth-like. The excess has three parts: the clouds' sunlight feedback (~+0.75-0.95 W/m²/K, Earth ~+0.3), from the steep ramp of cloud with humidity (none at 80%, full at 100%) and clouds that hold in no longwave; at 40-65°, the sea ice (+0.4-0.5; there is no snow on land); and warming that stays at the ground there (lapse rate −0.2 to −0.5). The old fixed greenhouse hid it behind a longwave without a vapour feedback. This matters for planets far from Earth's climate more than for Earth. Measured again on 2-3 Dec (section 39): ~−1.4 W/m²/K in year 2, with the clouds' sunlight feedback ~+0.9 (by default they have no longwave effect);
- **the top two layers** are ~40 K too warm, because the grey stratosphere cannot radiate away ozone's sunlight;
- **the stratosphere** has only two layers (uneven layers exist as an option, but more layers tipped the model cold and cloudy, because the clouds and convection are tuned to 20 even ones).

**Candidates:**
- the four-band scheme (section 2);
- **the climate sensitivity (M-L):** the clouds, the 40-65° sea ice (the Southern Ocean's) and the high-latitude boundary layer together, or a greenhouse that holds up in cold, dry columns. Tried one at a time (section 33): a gentler cloud ramp (`CLOUD_RH` 0.6) halves the cloud feedback, and high clouds holding in longwave (`CLOUD_LONGWAVE_HIGHEST_SIGMA`, off) make the tropical one negative, but each loses 2-3 biome points and leaves the planet about as sensitive. Test with ±2% sunlight pairs over five years or more;
- **the grey scheme's cooling profile:** in the deep tropics it cools σ 0.55-0.7 at ~4.5 K/day (Earth ~2) and almost nothing above σ 0.3, and the air's net radiative cooling is ~145 W/m² (Earth ~110-120); this keeps the tropical boundary layer dry (section 27). The vapour band fixes the profile offline, but did little in a 60-day test;
- a stratospheric optical depth (an option exists);
- retuning the clouds so that more layers can be used (**M**).

## 7. Features still missing

- **An elliptical orbit:** Earth's changes the sunlight by ±3.5% over the year (**S**).
- **More planet settings:** the air's composition (gas constant, heat capacity) for other planets (**S**).
- **Extra pixels from a settings file:** `build_atmosphere(n, extra_points=...)` supports them, but the settings don't (**S**).
- **Hurricanes** need pixels of ~50 km, out of reach without much faster timestepping.

## 8. Known problems in the code

- **Planets tilted 90 degrees become unstable** after ~5 years at 1,200 pixels (surface pressure negative near a pole, at the automatic timestep; `DYNAMICS_ASSESSMENT.md` section 38.4). A shorter timestep is the first thing to try (**S**).
- **A run carried on from a saved state keeps the state's timestep.** `[grid] timestep` is applied only at the switch from the spin-up grid. To change it, edit `dt` in the state file, or fix `model_run.py` (**S**).
- **`UPWIND_PRESSURE_ORDER = 2` is unstable at 2,400 pixels and above** at the automatic timestep. If it is ever adopted, check 43 must pin order 1 for its "off" case.
- **Check 12** (the numerics' angular momentum) is measured at the 1-day hyperviscosity it was calibrated with. The default 3 days roughly doubles the drift.

## 9. Speed

**Speeds now (December 2026, Python 3.14 with numpy 2.5 and scipy 1.18, the default physics, several runs sharing a 6-core desktop):**

| Pixels | Cores per run | A simulated year |
|---|---|---|
| 1,200 | 2 | ~1 hour |
| 2,400 | 2-3 | ~3.5 hours |
| 4,800 | 3 | ~10 hours |

So a five-year run at 4,800 pixels takes about two days, and each greenhouse calibration there takes a day or more.

**Already gained: numpy 2.x.** The test runs since October and the packaged app (which bundles numpy 2.5.3) already use it, so the speeds above include its gain. Against numpy 1.24, a timestep at 1,200 pixels is ~1.5 times faster on one core (121 to 81 ms) and ~2.5 times with 6 cores (48 ms); at 4,800 pixels ~1.3 and ~2.5 times (777 to 590 and 310 ms; `PERFORMANCE.md`). What remains is only to *require* it: `requirements.txt` still allows numpy 1.24, and numpy 2.5 needs Python 3.12 or later. That is **S** (about 15 minutes and a run of the checks), helps only users on older installs, and makes our own runs no faster.

**More cores per run help little.** Only the hyperviscosity's solve is shared between cores, in groups of 4 layers, so with 20 layers at most 5 cores are busy and the rest of the timestep runs on one. Running several tests side by side, 2-4 cores each, uses a machine better than one run on all of it.

**The speed-ups still available:**
- **Longer timesteps (M-L).** A semi-implicit treatment of the fast pressure waves typically allows timesteps 3-6 times longer. The model already solves a sparse system each step (the hyperviscosity), so the building blocks are there. This is the largest speed-up available, and the one that would make 4,800 pixels routine.
- **Local timestepping (L).** The smallest pixels set the timestep everywhere, so extra pixels (for terrain, or Tibet) are expensive.
- **A GPU or numba (M)** for the sparse multiplies and the solve.
- **Sharing more of the timestep between cores (M).** The serial part (the sparse multiplies and the whole-array arithmetic) is now most of the time, but each operation is too quick to gain much from threads; this would need restructuring, at some cost to readability.
- **Caching the grid's construction (S):** ~40 s at the start of each run at 4,800 pixels, negligible for long runs.

---

## Things to keep in mind throughout

- **Re-run `check_model.py` after every physics change,** and add a check for each new process. **Update the regression baselines** only for intended changes, saying why.
- **Judge climate changes at 2,400 pixels over three years.** A single year varies by about ±1 graded point. Look at where the credit is lost (`lost_map`, `dry_ratio`), not just the total.
- **The score's ceiling is ~86 graded, not 100:** the real Earth's own station normals, classified the same way, score 86 graded and 82% biome against Kottek's map. Each monthly temperature also carries ~0.5 K of noise from the times of day the saved states sample. Saving an accumulated 2 m temperature, as the rain already is (`precipitation_total`), would remove that noise (S).
- **Test at more than one resolution and on mixed pixel sizes.** Several bugs appeared only there.
- **Many plausible fixes have moved the error rather than removed it.** For example, suppressed convection reappears as large-scale rain, and less evaporation gives less rain. Check the budget (where the water and the heat go) before trusting a score.
- **Keep the readability goal.** One physical process per function and file, with the equations and references in the docstring, and new options off until tested.
