# Water in CLAuDE: what was added, how it was checked, how close it brings Earth, and what it costs

*16-18 October 2026. The code is in `model/moisture.py` (and small changes elsewhere); how it works is in the README's Water section. Runs and checks were made with Python 3.14, numpy 2.5 and scipy 1.18 (the checks also with Python 3.11, numpy 1.24).*

## Summary

**Added**, each switchable in the settings and the settings window (`[physics]`), and all off with one switch for a dry run:
- **Water vapour** carried by the winds, with the same flux-form transport as heat: water is conserved exactly (to ~1e-15 over days).
- **Evaporation** from the sea, sea ice and wet ground (a soil-water 'bucket' on land), with its **latent heat** taken from the ground.
- **Condensation and rain**, releasing the latent heat into the air.
- **Moist convection**: the simplified Betts-Miller scheme of Frierson (2007).
- **Clouds**, from the relative humidity and from convection, reflecting sunlight.

The old 'rbf' wind scheme was removed first, leaving TRiSK as the only wind scheme.

**Verified**: 7 new automatic checks (25 in all, all passing), a dry and a moist regression test, and 18 stress tests on extreme planets (all stable). With water off, or on a planet with no sea, the model is exactly the dry model.

**Earth, with water, against 118 places and Earth's global numbers** (3-year runs, 1,200 pixels; section 5):
- **Fixed:** the dry model's worst fault, seas 20-35 K too warm (tropical sea surface: 45 C dry, 27 C with water, 27-28 C on Earth). The tropics are no longer far too hot, the ground is closer to the air's temperature, and the main climate type (Köppen A, C, D, E) is right at 69% of places (59% dry; deserts aside, which a dry model can't have).
- **New:** with the greenhouse settings calibrated for the dry model, the planet is ~4 K too cold (moist convection lifts heat to where it escapes to space more easily); the rain is ~60% too heavy (4.4 against 2.7 mm a day), mostly because all the sunlight reaches the ground; and the subtropics are too wet, over the sea and over land: of Earth's deserts only the Sahara is clearly dry, and only 2 of 30 desert and steppe places come out as such.
- **Not fixed by water alone:** western Europe still far too cold (London 1 C against 12 C; much better with the greenhouse recalibrated, below), the mid-latitude surface westerlies still missing, the air's daily cycle still tiny (~2 C, against 8-15 C inland on Earth). These come from the dynamics and the missing boundary layer, not from the lack of water.
- **Tested, not changed in the model** (section 6): with water, the greenhouse settings for Earth should be ~7 / 2.5 instead of 6 / 1.5. With them the global temperature is right (14.9 C), the temperature errors at the 118 places fall by a quarter (RMS 7.2 C, against 10.1 dry), and western Europe is much less cold (London 7.5 C, against -0.6 dry); the rain stays ~75% too heavy. Letting water vapour absorb sunlight takes ~10% off the rain.

**Cost** (section 7): water adds ~6-35 ms per step: +100% at 150 pixels, +60% at 300, +33% at 1,200, +25% at 2,400. A 3-year Earth run took 82 minutes instead of 75.

---

## 1. What was added

| Process | Scheme | Where |
|---|---|---|
| Water vapour | Specific humidity in every layer, carried in flux form with the continuity equation's flow of air (`advection.horizontal_transport`, `vertical_transport`); tiny negative values from the transport are filled from the rest of the column (or, rarely, from all the air's water) | `moisture.advect`, `fill_negative` |
| Saturation | Bolton (1980), q_sat = 0.622 e / (p - 0.378 e); held below 10% of the air's pressure (the equations treat vapour as a small addition to dry air) | `saturation_humidity` |
| Evaporation | Bulk formula, C_E = C_H = 1e-3, implicit in the lowest layer's humidity; sea and ice freely, land by a 150 mm bucket (Manabe 1969) and a surface resistance of 100 s/m in series with the air's (since 2 Nov 2026, `LAND_SURFACE_RESISTANCE`); dew allowed; latent heat L E from the ground | `surface_fluxes` (from `thermodynamics.update_temp`) |
| Moist convection | Simplified Betts-Miller (Frierson 2007): a parcel from the lowest layer, lifted dry then moist-adiabatically; columns with CAPE where it saturates relax over 2 h to its temperature and 70% relative humidity; deep (raining) with an enthalpy correction, shallow (redistributing) otherwise | `convect`, `lifted_parcel` |
| Condensation | Saturation adjustment by Newton's method; the water rains out at once | `condense` |
| Rain evaporating as it falls | Each layer below the rain's source takes RAIN_EVAPORATION (1 - RH) dsigma / sqrt(mm/day) of it (4 by default since 4 Nov 2026) | `evaporate_rain` |
| Clouds | ((RH - 0.8)/0.2)^2 in each layer, plus convective cloud (Slingo 1987), maximum-random overlap; cloud albedo 0.3 with the clear-sky ground's albedo (`planet.surface_albedo`, 0.13) | `update_clouds`, `sunlight_absorbed` |
| Ocean planet | `[terrain] seas = "everywhere"` | `grid.build_atmosphere` |

Design choices worth knowing:
- **Water comes only from the sea.** A planet with no sea (the default flat planet, the Arrakis runs) has no water, and gives exactly the dry model's results with water on or off.
- **The albedo:** without clouds, the planet's albedo (`planet.albedo`, 0.3 for Earth) stands for the clouds too, as before; with clouds of the model's own, the ground and sea get the clear-sky albedo (`planet.surface_albedo`, 0.13) and the clouds reflect their share. Both are in the Planet tab.
- **The greenhouse effect is unchanged:** still the fixed optical-depth profile, which stands for water vapour and clouds as well as CO2. The clouds affect only sunlight, as asked.
- **Rain falls out at once** (no re-evaporation as it falls), and snow is treated as rain.
- **Order in the timestep:** evaporation with the other surface fluxes; the vapour's transport after the heat's; moist convection and condensation after the surface pressure is updated (so the rain takes exactly the water lost from the air), then the clouds for the next step's sunlight.

## 2. Removing the 'rbf' wind scheme

Removed: `dynamics.update_winds_rbf` and `wind_advection`, the rbf hyperviscosity and RBF-FD wind stencils in `gradient_operators.py` (~150 lines), the advective-form transport and the compression term of the temperature equation that only rbf used, the `momentum_scheme` setting (old settings files with it still load), the rbf baseline and the rbf branches of the checks. `TRISK_HYPERVISCOSITY_TIMESCALE` is now `HYPERVISCOSITY_TIMESCALE`.

**Verified bit for bit:** the dry model's full saved state after 10 days (flat planet) and 3 days (Earth with terrain and seas) was recorded before any change, and after the removal every saved array was identical. Since then one deliberate change altered the dry model's rounding: the sums over each pixel's boundaries now use a sparse matrix instead of `np.add.at` (several times faster), which changes the results by ~1e-11 K after 10 days; the regression test passes against the old baseline.

## 3. Verification

| Check | What | Result |
|---|---|---|
| 19 | Saturation humidity at 300 K / 273 K, 1000 hPa; its derivative; the cap | 22.28 / 3.81 g/kg (tables: 22.3 / 3.8); derivative to 3e-9 |
| 20 | Condensation from up to 150% relative humidity | Exactly saturated after (to 4e-15); moist enthalpy unchanged (0); rain = water lost (2e-16) |
| 21 | Moist convection in tropical-like columns; dry and stable columns | Rains; moist enthalpy unchanged (2e-16); rain = water lost (9e-16); humidity stays positive; after a day no parcel is warmer than the air; dry and stable columns don't convect |
| 22 | Cloud overlap; sunlight under clear and cloudy skies | Adjacent half clouds cover 0.500, separate 0.750; clear sky exactly (1 - albedo) |
| 23 | Energy budget of the surface fluxes with latent heat; the bulk formula; the soil water | Budget to 6e-12; bulk formula exact; soil water loses exactly what evaporates |
| 24 | Water conservation over 3 days on an ocean planet; water off; a planet with no sea | Water in the air changes by evaporation - rain to 1e-15; water off: none anywhere; no sea: identical with water on or off |
| 25 | Saving, loading and changing resolution with water | Identical when carried on; humidity stays positive on a new grid; water changes by <0.1% |
| 1-18 | The dry checks | All pass (unchanged) |

`regression_test.py` now compares a dry run (the old baseline, which still passes) and a moist ocean-planet run (new baseline). Both also pass with Python 3.11 and numpy 1.24 (differences up to 1e-9).

**The settings window:** the water switches appear under the other physics switches, the four processes greyed out when water is off. Tested by driving the window: a run started with water off has no water anywhere; one with clouds off has rain but no clouds and the planet's albedo; the new map variables draw.

**Found and fixed while testing:**
- Water leaked at ~5e-4 of the air's water in 15 days: the negative humidity left by the transport in very dry columns was set to zero, creating water. Now taken from the rest of the column, or from all the air's water: conserved to rounding.
- Large-scale condensation with 2 passes of Newton's method left supersaturated air 2e-4 above saturation; 4 passes: 4e-15.
- An ocean under Mars-like air (6 hPa) filled the air with 300 g of water per kg (an ocean there would boil), and the moist adiabat's solver overflowed after 20 days: the saturation vapour pressure is now capped at 10% of the air's pressure (on Earth it never exceeds ~6%), the temperatures it is calculated for are bounded, and the solver is bracketed. That planet now runs.

## 4. Stress tests

All stable (nothing infinite, humidity never negative, relative humidity never above 1 after condensation, water conserved). 300 pixels unless stated; "shallow" is the spin-up's 5 m sea, so that the climate settles within the test.

| Planet | Days | Extremes | Water budget error |
|---|---|---|---|
| Earth-like ocean planet | 60 | air 207-284 K, wind 46 m/s, rain up to 18 mm/day | 5e-15 |
| ... for a year (150 pixels) | 365 | wind 57 m/s, rain up to 26 mm/day | 6e-10 |
| Hot ocean planet (1800 W/m2, greenhouse 8/4) | 60 | wind 63 m/s | 2e-15 |
| Very hot ocean planet (2600 W/m2, greenhouse 10/6) | 60 | wind 88 m/s | 4e-15 |
| Hot, shallow (2000 W/m2), 150 pixels | 150 | air up to 326 K, ground 355 K, 51 g/kg, 91 kg/m2 of vapour, rain up to 114 mm/day | 7e-9 |
| Near-snowball, shallow (900 W/m2), 150 pixels | 150 | air down to 181 K | 2e-14 |
| Ocean, 90 degree tilt, shallow, 150 pixels | 200 | air 165-369 K, ground up to 395 K, rain up to 537 mm/day in one pixel | 3e-9 |
| Earth, 90 degree tilt | 90 | ground up to 380 K, wind 82 m/s | 3e-8 |
| Mars-like ocean (6 hPa, 590 W/m2) | 60 | the vapour cap holds (see 3) | 8e-16 |
| Fast-spinning ocean planet | 60 | | 8e-16 |
| Arrakis (no sea: no water) | 30 | identical to dry | 0 |
| Earth, 40 layers | 30 | | 3e-9 |
| Earth, 2,400 pixels | 6 | | 2e-8 |
| Ocean, condensation and convection off | 40 | vapour builds up to 15x saturation, overcast; no rain (as asked) | 2e-16 |
| Ocean, moist convection off | 40 | rain from condensation alone | 2e-16 |
| Earth, evaporation off | 20 | no water enters the air; no clouds, so the clear-sky albedo: a warmer planet | 0 |
| Earth, clouds off | 30 | rain, no clouds, the planet's albedo | 8e-9 |
| Settings window: water off, then clouds off | | as above | |

(The larger budget errors, up to 3e-8, are from the water taken from all the air to fill negative humidity in nearly dry columns, which was weighted by the air's mass at the start of the step rather than the end; fixed after these tests: the near-snowball's error went from 4e-7 to 2e-14.)

## 5. Earth: dry and with water

Two 3-year runs of Earth with its terrain and seas (a year on 300 pixels with a shallow sea, then 2 years on 1,200 pixels), saved every 5.125 days, the same but for water: `Diagnostic-tools/example-run-earth` (dry, from before) and `example-run-earth-moist`. Averages over the last 1.8 years (days 425-1095), compared with Earth's observed values and with the 118 places in the climate tool (their 1991-2020 normals), each against its nearest model pixel.

### Global

| | Dry | With water | Earth |
|---|---|---|---|
| Surface air temperature (2 m, from the lowest layer) | 17.4 C | 10.8 C | ~14.5 C |
| Tropical sea surface (20 S - 20 N) | 45.3 C | 26.7 C | ~27 C |
| All seas' surface | 33.0 C | 18.9 C | ~18 C |
| Ground minus the lowest layer's air | 13.8 K | 8.5 K | ~1-2 K (2 m air) |
| Planetary albedo | 0.30 (set) | 0.27 | 0.29 |
| Precipitation = evaporation | - | 4.4 mm/day | 2.7 mm/day |
| Latent / sensible heat from the surface | 0 / 117 W/m2 | 128 / 43 W/m2 | ~85 / ~20 W/m2 |
| Cloud cover | - | 0.59-0.60 | ~0.67 |
| Water vapour in the air | - | 20 kg/m2 | ~25 kg/m2 |

### Against the 118 places

| | Dry | With water |
|---|---|---|
| Monthly temperature: bias / RMS error, all places | -1.5 / 10.1 C | -6.0 / 9.8 C |
| ... tropics (within 23.5 degrees) | +4.6 / 7.8 | -5.1 / 7.6 |
| ... subtropics (23.5-35) | -1.9 / 11.3 | -6.5 / 10.3 |
| ... mid-latitudes (35-60) | -4.1 / 8.9 | -5.6 / 8.3 |
| ... polar (60+) | -8.7 / 14.4 | -8.2 / 15.6 |
| Annual mean within 3 C of the place's | 25% | 28% |
| Main climate type right (A, C, D, E; deserts left out) | 59% | 69% |
| ... A (tropical) / C (temperate) / D (continental) / E (polar) | 90 / 38 / 60 / 70% | 57 / 70 / 75 / 80% |
| Deserts and steppes (B) | can't be told without rain | 2 of 30 |
| Annual precipitation: median model / place | - | 1,500 / 672 mm (79% of places too wet) |
| ... correlation of log totals (all; tropics) | - | 0.32; 0.47 |
| ... within a factor of 2 | - | 51% |
| ... the monthly cycle's correlation (median) | - | +0.39 |
| Day-night range of the air, inland | 1.7 C | 1.8 C (Earth: 8-15 C) |

The water fixes the warm bias of the tropics but overshoots, as the whole planet is now too cold (see 6). The mid-latitudes and the poles change little. Among the places:

| | Actual | Dry | With water |
|---|---|---|---|
| London | 11.7 C, 615 mm, Cfb | -0.6 C, ET | 1.2 C, 1,375 mm, Dfc |
| Paris | 12.8 C, 634 mm, Cfb | 4.1 C, D?b | 4.3 C, 1,783 mm, Dfc |
| Chicago | 11.4 C, 1,038 mm, Dfa | 10.1 C, D?a | 8.2 C, 1,004 mm, Cfb |
| Singapore | 27.8 C, 2,113 mm, Af | 35.7 C, A? | 21.7 C, 2,714 mm, Af |
| Manaus | 27.4 C, 2,362 mm, Am | 33.4 C, A? | 21.5 C, 3,462 mm, Af |
| Mumbai | 27.7 C, 2,502 mm, Am | 25.9 C, C?a | 20.2 C, 1,457 mm, Cwa |
| Cairo | 22.5 C, 25 mm, BWh | 20.4 C, C?a | 16.2 C, 1,191 mm, Csb |
| Sydney | 18.8 C, 1,147 mm, Cfa | 25.6 C, A? | 17.5 C, 1,665 mm, Cwb |
| Cape Town | 17.4 C, 493 mm, Csa | 26.2 C, A? | 16.7 C, 2,140 mm, Cfb |
| Tokyo | 15.8 C, 1,598 mm, Cfa | 20.7 C, C?a | 13.6 C, 2,515 mm, Cfb |
| Beijing | 13.1 C, 586 mm, Dwa | 12.8 C, D?a | 9.5 C, 1,306 mm, Dwb |
| Buenos Aires | 18.1 C, 1,258 mm, Cfa | 25.1 C, A? | 16.7 C, 1,096 mm, Cwb |

The map of rain (in the climate tool: Annual precipitation, and Climate class with precipitation) has a rain belt along the equator, with about the right rain over the Amazon (2,540 mm a year; Earth ~2,000-2,500) and the Congo (2,150; ~1,500-2,000), and the Sahara the driest land (280 mm; Earth <100). But the other deserts are much too wet (Arabia 760 mm, the Kalahari 760, central Australia 1,290, the Atacama's coast 3,560), as are the subtropical oceans (5.5 mm/day at 20-40 S, against ~2 on Earth; the subtropical south-east Pacific 2,200 mm a year, against ~300-700), and western Europe (1,350 mm; ~700-900). The subtropical highs, whose sinking air makes Earth's deserts, are too weak in this model (the trade winds too: 0 to -4 m/s, against ~-6).

### The known issues

| Issue (dry model) | With water |
|---|---|
| Seas far too warm (tropics 37-55 C) | **Fixed** (27 C) |
| Tropics too hot (Singapore ~36 C) | **Overshoots** (22 C): the whole planet is ~4 K too cold (6) |
| Ground much warmer than the air (14 K) | **Better** (8.5 K), still far from Earth's 1-2 K |
| No rain, so no deserts, no Köppen classes | **Rain**: an equatorial rain belt and about the right rain in the Amazon and Congo, but ~60% too much overall, and the subtropics too wet (only the Sahara dry) |
| Western Europe far too cold (London -0.6 C) | **Not fixed** (1.2 C); **much better with the greenhouse recalibrated** (7.5 C; section 6) |
| Mid-latitude surface westerlies missing (40-60 N: -0.7 m/s) | **Not fixed** (-0.2 m/s; Earth ~+5) |
| Tiny daily cycle of the air (~2 C) | **Not fixed** (needs a boundary layer) |

Why the planet is cold: it absorbs more sunlight than Earth (albedo 0.27) and radiates it away from a colder surface. Moist convection releases latent heat aloft (the tropical air at 500 hPa is at -10 C with water, -17 C dry), and with the greenhouse settings' optical depth falling off steeply with height (as sigma^4), heat released aloft escapes to space far more easily than heat at the ground. The settings (6 at the equator, 1.5 at the poles) were calibrated to give 288 K with the dry model's steeper lapse rate; with water they need to be larger, as Earth's real greenhouse effect is mostly water vapour, which the model doesn't yet calculate.

Why the rain is too heavy: in CLAuDE all the sunlight reaches the ground (on Earth the air, mostly its water vapour, absorbs ~75 W/m2 of it), so the ground has ~70 W/m2 more to lose, and evaporation takes most of it (128 W/m2, against Earth's ~85).

## 6. Two tested next steps

Four more 3-year Earth runs, the same as the run with water but for the greenhouse settings, and (as an experiment, not in the model) sunlight absorbed by water vapour: the fraction Lacis and Hansen (1974) give for the column's water vapour (~13% of the sunlight in the moist tropics), heating each layer in proportion to its water, before the clouds and ground take their share.

| | Dry (6 / 1.5) | Water, 6 / 1.5 (default) | **Water, 7 / 2.5** | Water, 8 / 3.5 | Water, 7 / 2.5, sunlight absorbed by vapour | Earth |
|---|---|---|---|---|---|---|
| Surface air (2 m), global | 17.4 C | 10.8 C | **14.9 C** | 18.0 C | 18.3 C | ~14.5 C |
| Tropical sea surface | 45.3 C | 26.7 C | **29.0 C** | 30.6 C | 30.6 C | ~27 C |
| Ground minus lowest air | 13.8 K | 8.5 K | **8.3 K** | 8.2 K | 6.6 K | |
| Precipitation | - | 4.4 mm/day | **4.8** | 5.2 | 4.4 | 2.7 |
| Latent heat flux | - | 128 W/m2 | **140** | 150 | 125 | ~85 |
| Cloud cover | - | 0.60 | **0.56** | 0.55 | 0.53 | ~0.67 |
| Water vapour in the air | - | 20 kg/m2 | **25** | 30 | 32 | ~25 |
| Places: temperature bias / RMS error | -1.5 / 10.1 C | -6.0 / 9.8 | **-1.9 / 7.2** | +1.3 / 7.3 | +1.6 / 6.9 | |
| ... tropics | +4.6 / 7.8 | -5.1 / 7.6 | **-2.3 / 5.9** | -0.1 / 5.4 | +1.4 / 5.5 | |
| ... mid-latitudes | -4.1 / 8.9 | -5.6 / 8.3 | **-1.5 / 6.0** | +1.9 / 6.3 | +1.8 / 6.0 | |
| ... polar | -8.7 / 14.4 | -8.2 / 15.6 | **+0.5 / 9.9** | +6.9 / 12.2 | +3.7 / 10.8 | |
| Annual mean within 3 C of the place's | 25% | 28% | **38%** | 47% | 44% | |
| Main climate type right (A, C, D, E) | 59% | 69% | **68%** | 60% | 57% | |
| Deserts and steppes right (of 30) | - | 2 | **2** | 3 | 6 | |
| London | -0.6 C | 1.2 C | **7.5 C** | 11.5 C | 9.1 C | 11.7 C |
| Singapore | 35.7 C | 21.7 C | **24.0 C** | 25.6 C | 28.3 C | 27.8 C |
| Europe (35-60 N, 10 W - 40 E), year / Jan / Jul | 6.2 / -2.1 / 14.9 C | 5.5 / -3.2 / 13.4 | **10.3 / 4.8 / 16.4** | 14.0 / 9.8 / 19.7 | 13.1 / 7.8 / 20.1 | ~10 / ~1 / ~20 |

**The greenhouse settings: with water, Earth needs ~7 at the equator and ~2.5 at the poles** (`[planet] greenhouse_equator = 7`, `greenhouse_poles = 2.5`), instead of 6 and 1.5 (which were calibrated with the dry model). With these the global temperature is right (14.9 C), the temperature errors at the 118 places fall by a quarter (RMS 9.8 to 7.2 C; 38% of places within 3 C of their annual mean, against 25% dry), the poles are about right, and western Europe is much less cold (London 7.5 C, from -0.6 dry; Europe's winters still too cold and summers too cool: the seasons there are too weak). The tropics are 2 C too cool on land but the tropical sea 1-2 C too warm. 8 / 3.5 is too warm everywhere (by ~3.5 K), though it happens to put London right. **Not changed in the model**: the defaults are still 6 and 1.5, so dry runs and existing settings files give what they did; it is a one-line change in settings.toml and run_settings.DEFAULTS if wanted (the dry model would then be ~7 K too warm, so dry runs of Earth would need 6 / 1.5).

**Sunlight absorbed by water vapour** takes ~10% off the rain at the same greenhouse settings (4.8 to 4.4 mm/day; latent heat 140 to 125 W/m2), and makes three times as many desert places right (6 of 30), but warms the planet by ~3.5 K (the air absorbs sunlight that the ground and clouds would have reflected): with it, the greenhouse would need to be weaker again (~6 / 1.5). It is physically right and cheap, but on its own it doesn't fix the rain: the rain is too heavy mainly because the subtropics, over the sea and land, rain as much as the tropics, which points to the circulation (too weak subtropical highs, trade winds of 0 to -4 m/s against Earth's ~-6, in every run) as much as to the energy at the surface.

## 7. Cost

| Pixels | Dry | With water | Extra |
|---|---|---|---|
| 150 | 6.2 ms per step | 12.6 ms | +102% |
| 300 | 12.6 ms | 20.1 ms | +60% |
| 1,200 | 50.1 ms | 66.5 ms | +33% |
| 2,400 | 142 ms | 177 ms | +25% |

Earth with terrain and seas, 6 cores, 20 layers, after 15 days from rest (with rain and clouds). Most of the extra is moist convection lifting a parcel layer by layer (20 small steps, each solving for the moist adiabat), whose cost is mostly Python's overhead, so it is a larger share on small grids; the vapour's transport costs about as much as the heat's. A whole 3-year Earth run took 82 minutes against 75 dry (sharing the computer with other runs, so the true difference is smaller). Fewer passes of the moist adiabat's solver would save ~2% (2 instead of 3: within 0.01 K), not done.

While adding water, the sums over each pixel's boundaries were changed from `np.add.at` to a sparse matrix, which saves ~8 ms per step at 1,200 pixels, dry or moist.

## 8. Recommendations

1. **Decide the greenhouse settings for Earth with water** (section 6): 7 / 2.5 is tested and recommended for the default (with water on) Earth; 6 / 1.5 stays right for dry runs.
2. **The subtropics' rain**: the largest remaining fault with water. Worth looking at the weak subtropical highs and trade winds (in the dry model too), and at the moist convection's trigger (it convects wherever a parcel has any CAPE; a threshold, or the 'shallower' shallow-convection option of Frierson 2007, would let the trade-wind layer stay dry).
3. **Sunlight absorbed by water vapour (and clouds)** (section 6): physically right, ~30 lines, takes ~10% off the rain, but needs the greenhouse recalibrating with it.
4. **A boundary layer scheme** (mixing the lowest few layers): the cause of the tiny daily cycle and of the ground being much warmer than the air, with or without water.
5. **The greenhouse effect from the humidity** (since done as an option: `RADIATION_ASSESSMENT.md` section 3): makes the greenhouse follow the water, e.g. onto a tilted planet's summer pole, and removes the need to recalibrate.
6. **The westerlies:** the mid-latitude surface westerlies are still missing in every run (~+0.5 m/s at 40-60 N, Earth ~+5), and weather systems are weak (pressure varies by only ±3 hPa at Chicago, against ~±10 on Earth): not a moisture problem; the next place to look is the surface drag over the sea.
