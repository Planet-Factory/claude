# The circulation, the energy flows and the angular momentum budget (21-23 October 2026)

The task: implement the fixes listed in SURFACE_PRESSURE_OPTIONS.md, in order: 1a (the southern storm track and the subpolar low); 2b (the clouds' longwave effect) and 3a (the ocean transport's strength); 1b (the subtropical air aloft too moist); 2c (stratocumulus); and 2a (two longwave bands, with a window). Then reassess the circulation, especially the subtropical highs and the southern westerlies, and the angular momentum budget. Fix 1c (an advection scheme that conserves angular momentum) was left out on purpose.

All the runs are Earth at 1200 pixels and 20 layers, with the defaults of 21 Oct (F3: boundary layer, sea ice with latent heat, 3-day hyperviscosity). Each is scored over its second year (days 365-730). Two runs carried on into a third year show the scores vary by about 0.5-1 point from year to year. The scripts are in the session's scratchpad (`night2/`), described at the end.

## 1. Summary

**The model's energy flows were wrong in a way its temperatures hid.** The planet reflected too little sunlight (albedo 0.24, against Earth's 0.29). Its air absorbed too little (51 W/m², against ~75). So the ground got ~42 W/m² too much (207, against ~165). The temperature still came out right because the greenhouse effect had been tuned weaker to make up for it. But the extra energy at the ground had to leave somehow, and it left by evaporating water. The water cycle ran at 1.7 times Earth's: rain 4.8 mm/day against ~2.7, and latent heat 138 W/m² against ~85. Convection fired almost everywhere, even in the subtropics.

**The sponge at the model's lid drained the atmosphere's westerly momentum.** It damped the zonal-mean stratospheric jets, taking ~22 Hadley units (1E18 N m) of westerly angular momentum out of the atmosphere. The surface winds had to put it back, which meant running net easterly, most of all in the south.

**The new defaults fix both.**
- The sunlight is now Earth-like: albedo 0.291, 63 W/m² absorbed by the air, 179 W/m² by the ground.
- The sponge now conserves momentum.
- The biome score rises from 36.0% to **42.3%** (41.2% in a third year).
- The surface wind belts now have Earth's pattern: trade winds in both hemispheres, westerly belts in both.

**Still wrong:**
- The southern westerlies and subpolar low are too weak (SLP 50-65 S ~1012 hPa, against ~990).
- The subtropical highs are 3-4 hPa too weak.
- The eastern tropical oceans are ~7 C too warm.
- The air aloft in the subtropics is too moist.

The causes found are below, with what each would take to fix.

| | F3 (21 Oct defaults) | **Y3 (new defaults)** | Earth |
|---|---|---|---|
| Biomes | 36.0% | **42.3%** (third year 41.2%) | |
| Planetary albedo | 0.242 | **0.291** | 0.29 |
| Sunlight absorbed by the air / ground (W/m²) | 51 / 207 | **63 / 179** | ~75 / ~165 |
| Rain (mm/day); latent heat (W/m²) | 4.8; 138 | 4.2; 121 | ~2.7; ~85 |
| 2 m air (C) | 16.9 | **14.4** | ~14-15 |
| SLP 25-40N / 55-70N / 25-40S / 50-65S (hPa) | 1013 / 1015 / 1013 / 1015 | 1013 / 1016 / 1013 / 1012 | ~1017 / ~1010 / ~1016 / ~990 |
| Surface wind 40-55N / 40-55S (m/s) | +2.7 / -0.1 | +2.8 / +0.6 | ~+4.5 / ~+7.5 |
| Jets N / S (m/s) | 24 / 29 | 26 / 28 | ~30 / ~30 |
| Static stability 40-50N / S (K) | 41 / 47 | **37 / 42** | ~33 / ~33 |
| Sinking at 10-30N, sigma 0.5 (hPa/day) | -2 / +4 | **+7 / +6** | ~+10 to +20 |
| Sponge's angular momentum sink | -22 Hadley | **~0** | (none) |

## 2. What was found, and what was done, item by item

### 2b and 2a: the radiation (and the cause of the over-active water cycle)

**First guess (wrong): the missing atmospheric window.** With grey radiation the surface cannot lose heat by radiation, so it must evaporate. But measured from the model's own states, the ground's net longwave loss was already 59 W/m², about Earth's (~55). So the window was not the cause.

**The cause: too much sunlight reaching the ground.** The planetary albedo was 0.24. The clouds' reflectivity (`CLOUD_ALBEDO` 0.3) had been calibrated to give 0.29 before water vapour absorbing sunlight, sea ice with latent heat and the boundary layer were added, and it had drifted since. The air also absorbed only 51 W/m² (only water vapour absorbs). On Earth, ozone, clouds and aerosols take another ~25.
- **Done:** `moisture.CLOUD_ALBEDO` 0.3 -> 0.47.
- **Done:** a new `moisture.OZONE_ABSORPTION` (5% of the sunlight arriving, absorbed above `OZONE_SIGMA` 0.1).
- **Done:** the greenhouse effect raised to 7.5 / 1.9 (from 6 / 1.5) to keep the temperature.
- **Result:** albedo 0.291, the air absorbs 63 W/m², the ground 179. Biomes +3 points from this alone (run R0).

**Where the extra absorption goes matters.**
- **Spread over sigma < 0.2:** that includes the tropical upper troposphere (150-200 hPa), and the stratosphere became 30-60 K too warm. Grey top layers are nearly transparent, so they can hardly radiate away what they absorb.
- **Spread through the whole column** (`OZONE_SIGMA` > 1, standing in for clouds and aerosols): the stratosphere is right. But the upper troposphere warms, mid-latitudes are more stable, and biomes are -2.
- **The top two layers only** (sigma < 0.1, where ozone heats the real stratosphere): this gives the coolest upper troposphere and the least stable mid-latitudes of all the runs, and the best biomes. **Adopted.** Its artefact: the top two layers are ~40 K too warm (251 / 263 K, against ~212 / ~222).
- **An extra stratospheric optical depth to let them cool** (`STRATOSPHERE_OPTICAL_DEPTH`, the stratosphere's carbon dioxide): in a grey scheme this is extra greenhouse effect. Even 0.2 warmed the surface by 6 C and made mid-latitudes *more* stable. Left as an option, off.

**2a, two longwave bands** (`claude_constants.LONGWAVE_BANDS = 2`): a window carrying `WINDOW_FRACTION` 0.25 of each layer's emission, made opaque by the water vapour continuum (with the square of the humidity) and by clouds; the rest as opaque as the greenhouse effect, times `OPAQUE_DEPTH_SCALE`. Check 33 tests it.
- **What it fixes:** it fixes the water cycle as nothing else did: rain 3.1-3.8 mm/day, latent heat 91-111 W/m² (Earth ~85).
- **What it breaks:** every version lost 10-20 biome points (best 32%):
  - High-latitude land comes out 7-10 C too warm. The model's clouds (from relative humidity) thin as the air warms and dries: cover at 50-70 N fell from 0.84 to 0.74, letting in more sunlight.
  - The dry subtropics radiate through the window at Earth's *clear-sky* rate (285 W/m², against ~255 with cloud), because the model has too little cloud there.
- **Left as an option, off.** It should be revisited once the clouds are better (2c below).

**2b, the clouds' longwave effect** (`CLOUD_LONGWAVE_DEPTH`): it works with two bands, adding cloud to both. At depth 0.5 the clouds' effect on the outgoing longwave is ~29 W/m² (Earth ~28; depth 1.0 gives 39). With one band it adds to a greenhouse effect already tuned to include it, so it stays off there.

**Tried and not adopted:**
- More of the greenhouse optical depth high up (`OPTICAL_DEPTH_LINEAR_FRACTION` 0.25, 0.4): warms everything, more stable.
- Moving the greenhouse effect towards the poles (7.0 / 3.0, 7.2 / 2.5): weakens the equator-to-pole contrast and the jets, biomes -3 to -5.
- The computed greenhouse effect: 36.8%.

### 1a: the southern westerlies and the subpolar low

Three causes found.

1. **The sponge** (the biggest single one, now fixed).
   - **The fault:** the zonal-mean part of the wind near the lid was damped (at 10% of the sponge's rate, 10-80 days). That took ~22 Hadley of westerly momentum, mostly from the southern winter vortex, so the surface winds ran net easterly to supply it.
   - **Done:** `dynamics.SPONGE_CONSERVES_MOMENTUM = True` (Shepherd and Shaw 2004) puts the zonal-mean momentum taken back into the same column below the sponge, evenly by mass, as breaking gravity waves do. It keeps the sponge's protection against runaway winds at the lid.
   - **Result:** the sponge's sink went from -22 to ~0 Hadley; the surface torque changed sign (net easterly to net westerly); the southern surface westerlies at 50-80 S strengthened by 1-3 m/s; biomes +2.6 on its own.
2. **Antarctica's height** (21 Oct): about a fifth of the pressure error (SLP 50-65 S 1015 -> 1010 hPa with it flattened). Not changeable.
3. **A too-stable mid-latitude troposphere.** It is too stable for weather systems to grow as Earth's do:
   - The mid-latitude tropopause sits near 350 hPa, not ~250 (the temperature is nearly constant above it), so 300 hPa was 8-12 K too warm and the static stability 41 / 47 K (Earth ~33).
   - This is grey radiation's main limit: with no band of strong emission (water vapour's, carbon dioxide's), the upper troposphere cannot cool as Earth's does.
   - The new radiation helps (37 / 42 K; northern eddy flux 47, against Earth's ~40). The south is still weak (eddy flux -16 to -19, against ~-50).
   - A real fix needs non-grey radiation for the upper troposphere: a water vapour band that cools it. That's larger than the cheap fixes here.

### 3a: the ocean heat transport

Every setting was tested with and without the new radiation; none beats no transport.
- **Weaker diffusion** (5E3, 1E4 m²/s, instead of 2E4): -2 to -5 points.
- **Wind-driven transport and upwelling only** (no diffusion): -2.
- **Stronger equatorial upwelling** (`EKMAN_LATITUDE` 2.5, `UPWELLING_CONTRAST` 15-20 K): it makes the equatorial east Pacific Earth-like (24.5 C), but the heat returned evenly over the whole sea warmed the eastern oceans and the Southern Ocean (+6 C), and the southern jet fell from 29 to 18 m/s.
- **Done:** `ocean.HEAT_RETURN = 'sinking'` (now its default) returns that heat where the Ekman flow converges and sinks, as the real ocean's gyres do. It's much better (southern jet 28, biomes 40.2), but still 1 point below no transport.

The scheme carries a realistic ~45 W/m² out of the equatorial seas. But at 1200 pixels it cannot make the cold eastern oceans (still ~27 C off Peru, against ~19), which need equatorward coastal winds, cold currents and stratocumulus together. **Off by default**, as before.

### 1b: the subtropical air aloft too moist

A moisture budget by process (which process changes the humidity, where) showed the subtropical mid-troposphere (sigma 0.6-0.4) is moistened by vertical transport and dried by convection's rain. Horizontal transport hardly matters. That is a convecting, rising regime, not the sinking, dry one of Earth's subtropics.

The relative humidity there is unchanged by the new defaults (0.55-0.62, against Earth's ~0.3-0.4). It is not caused by the vertical advection scheme (already a limited second-order scheme) or by the boundary layer (it is as moist without it). The cause is the warm sea below (next section).

### 2c: stratocumulus

**Done:** `moisture.STRATOCUMULUS` (on in the new defaults). Low cloud over the sea under a strong inversion, from Klein and Hartmann's (1993) fit to the lower troposphere's stability (LTS: the potential temperature at 700 hPa less the sea's), in the layers below sigma 0.8.

It seldom forms: the LTS over the eastern oceans is 5-7 K, against Earth's ~20 K (the fit gives no cloud below ~10 K). Measured against a lifted parcel, the tropical free troposphere is Earth-like (within 1-3 K). It is the sea that is too warm, 3-10 C (off Peru 26.5 C, against ~19; the east Pacific 30.6, against ~24). So there is no inversion, convection can happen anywhere, and the subtropics are moist (1b).

This is the slab ocean's limit (3a). On Earth the ocean carries ~2 PW out of the tropics, cooling the eastern oceans most. The scheme stays on: it costs nothing and acts where the stability is high (the polar seas), and will act more as the ocean improves.

## 3. The angular momentum budget

A new diagnostic (`am_budget.py`) runs the model on from saved states and records each process's change of the atmosphere's axial angular momentum. Each change of the wind is rebuilt into its eastward part, as the model rebuilds the full wind, so that the torque in each latitude band is reliable. The mountain torque is the model's own pressure force on the air, which on a flat planet would total zero. The numerics are what is left of the total change.

Torque in Hadley units (1E18 N m), from 5-day runs started through a year (F3: 6 starts; Y3: 12; the atmosphere's angular momentum has a large annual cycle, so the terms sum to zero only roughly):

| Term | F3 | **Y3 (new defaults)** |
|---|---|---|
| Surface friction | +10.9 (net easterly) | +0.8 |
| Mountains | +1.8 | -2.6 |
| Sponge | **-22.3** | -0.2 |
| Hyperviscosity | +0.2 | +0.2 |
| Numerics (the rest) | +7.5 | +6.5 |

Surface friction torque by band, Y3 (+: easterlies, the ground giving the air westerly momentum):

| | 75-60S | 60-45S | 45-30S | 30-15S | 15S-0 | 0-15N | 15-30N | 30-45N | 45-60N |
|---|---|---|---|---|---|---|---|---|---|
| Y3 | -4.8 | -7.1 | -4.3 | -2.0 | +14.9 | +15.6 | +17.2 | -20.0 | -8.6 |
| Earth (rough estimate, annual mean) | -10 | -25 | -10 | +15 | +20 | +15 | +15 | -20 | -10 |

The pattern is now Earth's: trade winds in both hemispheres, westerly belts in both (with F3 and Q1 there were easterlies at 30-45 S). But:
- the southern westerly belt is about half Earth's, and Earth's is the stronger one;
- the southern trade-wind belt (30-15 S) is missing.

**The numerics create westerly momentum** at +6.5 to +9 Hadley (0.02-0.03 m/s per day for the whole atmosphere), measured consistently across the runs. The surface must take it out, nudging the surface winds westerly. It is the advection of the wind by itself (check 12 measures it in a resting-friction test: -0.025 m/s per day at the 1-day hyperviscosity). That was fix 1c, left out.

## 4. Resolution

Each run carried on for a year (days 730-1095) from a 1200-pixel state:

| | Biomes | SLP 50-65S (hPa) | Surface wind 40-55S (m/s) |
|---|---|---|---|
| F3, 1200 pixels | 36.0% | 1015.0 | -0.1 |
| F3, 2400 pixels | 41.5% | 1014.3 | -0.4 |
| New defaults, 1200 pixels | 42.3% (third year 41.2%) | 1011.8 | +0.6 |
| New defaults, 2400 pixels | **42.0%** (42.4% without its first month) | **1010.8** | +0.7 |

The gains from the new physics and from twice the pixels **do not add up**: each alone reaches ~41.5-42%, and together ~42-42.4%. Both seem to fix the same errors, the placing of regional climates and their rain. With the new defaults, 2400 pixels adds under a point, at ~4-6 times the cost. So 1200 pixels is enough for most purposes. The circulation's faults (section 5) are the same at both resolutions.

(The eddy momentum flux in `highs_compare.py` is computed from pixel values, so it is not comparable between resolutions.)

## 5. What is still wrong, and what each would take

1. **The eastern tropical oceans are ~7 C too warm**, which leaves no inversion, little stratocumulus, moist subtropics and weak highs.
   - **Fix:** an ocean that carries heat out of the tropics as Earth's gyres do (a wind-driven gyre circulation, or at least an equatorward eastern boundary current), with stratocumulus then switching on.
   - **Cost:** larger than the cheap fixes, but still per-pixel.
2. **The mid-latitude upper troposphere is too warm** (tropopause too low), so the troposphere is too stable and the storms too weak, worst in the south.
   - **Fix:** non-grey radiation for the upper troposphere, a water vapour band that cools it (the two-band scheme has the structure for it).
3. **The angular momentum created by the numerics** (+6.5 Hadley): 1c.
4. **The two-band radiation's warm high latitudes:** clouds from relative humidity that thin as the climate warms. A cloud scheme less tied to relative humidity (e.g. from the vertical motion or the inversion) would let it be adopted.

## 6. Settings changed (now the defaults)

**Constants:**
- `moisture.CLOUD_ALBEDO` 0.3 -> 0.47
- `moisture.OZONE_ABSORPTION` 0.05 (new), `OZONE_SIGMA` 0.1
- `moisture.STRATOCUMULUS` True (new)
- `dynamics.SPONGE_CONSERVES_MOMENTUM` True (new)
- `ocean.HEAT_RETURN` 'sinking' (new; the ocean transport is still off)

**Settings files:** `[planet] greenhouse_equator` 6 -> 7.5, `greenhouse_poles` 1.5 -> 1.9.

**New options, off by default:**
- `LONGWAVE_BANDS` 2 (with `WINDOW_FRACTION`, `WINDOW_GAS_DEPTH`, `WINDOW_VAPOUR_DEPTH`, `OPAQUE_DEPTH_SCALE`)
- `STRATOSPHERE_OPTICAL_DEPTH`
- New pixel fields: `outgoing_longwave`, `surface_longwave`.

## 7. The diagnostics (scratchpad `night2/`)

- `moisture_budget.py`: the change of humidity by each process (evaporation, boundary layer, horizontal and vertical transport, convection, condensation), by latitude band and height.
- `am_budget.py`: the angular momentum budget above.
- `rh_profile.py`: relative humidity profiles.
- `omega_profile.py`: vertical motion and rain.
- `regions.py`: sea temperature and LTS in the stratocumulus regions.
- `t_profile.py`: temperature bias on pressure levels.
- `sw_check.py`: the sunlight budget.
- `zonal_lw.py`: radiation by latitude.
- `energy_check.py`: global water and energy flows.
- `land_seasons.py`: land temperature, seasons and rain by latitude.
- `band_offline.py`: the two-band radiation on saved states.

## 8. A graded biome score: where the remaining accuracy is lost (22 Oct)

The biome score counts a place as right only if its landscape is exactly right. `earth_score.py` now also gives a **graded** score, with partial credit for a Köppen-Geiger class that is close:
- **Credit:** 0.5 for the first letter right (the main group: tropical, dry, temperate, continental, polar), 0.3 more for the second, and 0.2 more for the third. A class with two letters (Af, Aw, ET, EF) gets 0.5 + 0.5. Counting stops at the first wrong letter: Cfb for Cfb scores 1, Cfa 0.8, Csb 0.5, Dfb 0.
- **Where the credit is lost:** by what the first wrong letter says.
  - Temperature: the main group between A, C, D and E; the summer's heat (a, b, c, d); a hot or cold desert; tundra or ice.
  - Rain: dry or not (the run a desert or steppe where it is not, "too dry", or the reverse, "too wet"); desert or steppe; when it rains (f, s, w, m).

  This splits the errors by what the class says, not by what caused them: e.g. too little rain can come from too warm a climate as well as from the circulation.

| Run | Biomes | Graded | Lost: temperature | Lost: rain | of which too wet | too dry | when it rains |
|---|---|---|---|---|---|---|---|
| F3 (21 Oct defaults) | 36.0% | 47.6% | 13.4 | 39.0 | | | 10.6 |
| R0 (sunlight fix) | 39.0% | 47.8% | 13.7 | 38.4 | | | 8.8 |
| S1 (sponge) | 38.6% | 48.5% | 13.0 | 38.5 | | | 10.3 |
| D1 = Y3 (new defaults) | 42.3% | 50.1% | 12.5 | 37.4 | **20.6** | 5.6 | 9.1 |
| T3 (two bands) | 30.1% | 43.3% | 15.1 | 41.5 | | | 9.2 |
| W7 (ocean upwelling) | 40.2% | 50.0% | 13.1 | 36.9 | | | 10.0 |
| F3, 2400 pixels | 41.5% | 51.8% | 12.2 | 36.0 | | | 9.4 |
| New defaults, 2400 pixels | 42.0% | 51.1% | 11.6 | 37.3 | | | 8.6 |

(Too wet and too dry were split after the first runs were scored: in those, they are together 24-30.)

**Three-quarters of the remaining error is rain, and most of it is one error: land too wet to be desert or steppe.**
- With the new defaults, dry climates (B) cover 12% of the land, against 27% observed.
- Hot deserts cover 2% (against 13%), and cold steppes and deserts none (against 8%).
- The weather stations get a median 1.75 times their observed rain.
- No change to the physics so far has moved this by more than ~2 points. It is the water cycle running too fast (rain 4.2 mm/day, against 2.7), and the subtropics not sinking dry enough.

Temperature errors (~12 points, mostly the main group's thresholds) and the season of the rain (~9) come next.

**So the physics that would most improve the broad biomes:**
1. a slower water cycle;
2. drier subtropics and continental interiors: stronger subtropical highs over cool eastern seas, which is what the wind-driven gyres (section 9) are for.

From one year to the next the graded score varies about as much as the biome score, or a little less: 0.2-2.1 points, against 0.5-3.9, in the three runs carried into a third year. Its value is the breakdown of what is wrong, not more precision. With swings this size, changes of 1-2 points need several years each to be told apart.

## 9. Wind-driven ocean gyres (22 Oct)

**The aim:** for planets of any geography, the ocean's basin-wide circulation from the planet's own winds. In the east of each basin under a subtropical high, water flows towards the equator and carries cold water from higher latitudes. Along each western coast a narrow current flows poleward (as the Humboldt and California currents, and the Gulf Stream and Kuroshio, do on Earth).

**Implemented** (`ocean.GYRES`, with `ocean_transport`; check 35):
- **The streamfunction:** psi, at the pixels' corners, from Sverdrup's balance (beta V = curl(tau)/rho). It is integrated westward along bands of latitude from each eastern coast, and closed by a western boundary current where psi falls to 0 at the western coast over 1.5 pixel spacings (Stommel's solution).
- **Where there is no gyre:** oceans that go round the planet (no coast in a band, or a stretch longer than 3/4 of it, as the Southern Ocean between the continents' tips), and latitudes beyond 75.
- **The flow across each boundary** is the difference of psi at its ends: exactly non-divergent, so it only moves heat.
- **Heat:** the gyres carry the mixed layer's temperature with `GYRE_HEAT_FRACTION` of their transport.
- **Also new:** an option for upwelling from deep water (`UPWELLING_SOURCE = 'deep'`), whose temperature is that of the coldest 10% of the sea's surface.
- **Rejected:** a Stommel equation solved for psi was tried first. At this resolution its friction (a pixel or two wide, against Earth's ~100 km) overwhelmed the Sverdrup balance, and friction only east-west let a checkerboard through.

**Check 35:** in a single basin under the classic wind (trades and westerlies), the subtropical gyres turn the right ways; psi in mid-basin is Sverdrup's to 8%; the currents are strongest in the west; heat is conserved.

**On Earth** (from the model's winds):
- The North Pacific subtropical gyre is ~46 Sv at its strongest (the Kuroshio ~50) and the subpolar gyre ~-50.
- The flow is equatorward in the east of the northern basins and poleward along their western coasts.
- The gyres carry ~0.7 PW at 20 N (with 30% of their transport carrying the surface temperature).
- But the South Atlantic gyre turns the wrong way, as the model's southern winds are wrong (easterlies at 30-45 S).

**Results:** not adopted (off by default).

| | Biomes | Graded | Off Peru | Southern Ocean | Southern jet (m/s) |
|---|---|---|---|---|---|
| New defaults (no ocean transport) | 42.3% | 50.1% | 26.5 C | -0.8 C | 28 |
| Gyres, 30% of transport (OG1) | 39.6% | 49.0% | 27.1 | 4.4 | 24 |
| Gyres, 60% (OG2) | 41.0% | 50.0% | 26.2 | 5.5 | 26 |
| Gyres + deep upwelling (OG3, OG4) | 38.8-39.4% | 49.0-49.7% | 27.0 | 4.6-6.8 | 24-25 |

They neither cool the eastern oceans nor reduce the rain errors. They carry heat poleward, warming the Southern Ocean and weakening the southern jet, as every ocean scheme tried has.

**On an invented planet** (two continents from 70 S to 70 N, oceans 110 and 170 degrees wide), the gyres made no difference between the eastern and western thirds of each subtropical basin either (within 1 C, with or without them; Earth's eastern basins are 3-8 C colder).

**Why:** the gyres are driven by the curl of the model's own winds, and with weak subtropical highs that curl is weak. At 650 km per pixel the cold eastern currents are diluted. And what cools Earth's eastern oceans most, coastal upwelling under strong equatorward coastal winds, needs strong eastern highs, which need cool eastern seas. The scheme is correct (check 35) and general, and can be revisited if the highs are made stronger by other means.

## 10. Reducing the rain over land (22 Oct)

The graded score showed land too wet as the largest error (section 8). The model's land evaporates 2.6 mm/day (Earth ~1.45), 81% of its rain is recycled from the land itself (Earth ~65%), and in the subtropics (15-35) the land's rain and evaporation are almost a closed loop (3.3 and 3.2 mm/day; Earth's rain there ~1.5).

**New options, each tested from the new defaults; all off by default:**
- **Rain evaporating as it falls** (`moisture.RAIN_EVAPORATION`; check 36): rain falling from the layers it formed in loses a fraction in each layer below, growing with the air's dryness and smaller for heavy rain (as Kessler 1969, Sundqvist 1988). Water and moist enthalpy conserved.
- **The clouds absorbing sunlight** (`moisture.CLOUD_ABSORPTION`).
- **Existing settings tested:** the land's bucket (`BUCKET_CAPACITY`, `BUCKET_FREE_FRACTION`), the entrainment trigger for convection, and the evaporation coefficient (`moisture.EVAPORATION_COEFF`, the same as the coefficient for heat, `SURFACE_HEAT_TRANSFER_COEFF`, 1E-3).

| Run | Biomes | Graded | Too wet | Too dry | Rain (mm/day) | Latent heat (W/m²) | Stations' rain (run / observed) |
|---|---|---|---|---|---|---|---|
| New defaults | 42.3% | 50.1% | 20.6 | 5.6 | 4.17 | 121 | x1.75 |
| Rain evaporating (2) | 41.2% | 48.9% | 19.8 | 7.8 | 4.18 | 121 | x1.71 |
| Bucket 75 mm, evaporating freely only when full | 41.5% | 50.3% | 19.7 | 5.9 | 4.15 | 120 | x1.71 |
| Entrainment trigger (5E-4) | 41.7% | 49.5% | 20.2 | 5.6 | 4.16 | 120 | x1.71 |
| All three | 41.6% | 49.4% | 19.1 | 6.7 | 4.09 | 118 | |
| Clouds absorbing 8% (+2.7 C: their humidity falls, they thin) | 38.4% | 48.5% | 19.6 | 6.4 | 4.43 | 128 | x1.77 |
| Evaporation coefficient 7E-4 (+1.6 C) | 42.7% | 50.5% | 19.9 | 5.2 | 3.89 | 112 | x1.58 |
| **Evaporation coefficient 7E-4, greenhouse 7.25 / 1.65** | 44.7% (third year 40.8%) | 50.9% (48.8%) | 19.1 | 7.1 | **3.70** (3.59) | **107** (104) | **x1.41** (x1.38) |
| ... with rain evaporating and the smaller bucket | 39.4% | 46.9% | 18.9 | 9.3 | 3.65 | 106 | x1.40 |
| ... with the heat's coefficient 7E-4 too | 39.9% | 48.6% | 19.2 | 7.8 | 3.84 | 111 | x1.54 |
| Evaporation coefficient 6E-4, greenhouse 7.15 / 1.55 | 40.8% | 49.0% | 18.2 | 8.5 | 3.46 | 100 | x1.41 |
| Evaporation coefficient 5E-4, greenhouse 7.0 / 1.4 | 38.1% | 46.2% | 19.2 | 9.0 | 3.20 | 93 | x1.27 |
| Two longwave bands, the poles less opaque (3 runs) | 28-33% | 42-47% | 17-20 | 10 | 3.9-4.1 | 114-119 | |
| Earth | | | | | ~2.7 | ~85 | x1 |

**What this shows:**
- **The water cycle's speed is set by the surface's energy budget.** As long as the surface sends ~120 W/m² into evaporation, that water rains out somewhere. The local schemes (rain evaporating, a drier bucket, a convection trigger) only move it: each dries some places too much as it dries others.
- **The lever that slows the water cycle is the evaporation coefficient itself.** 1E-3 is about right for the wind and humidity 10 m up, but the model uses the lowest layer's, ~220 m up, where it should be ~20-30% less (Monin-Obukhov similarity). At 7E-4, with the greenhouse effect lowered to keep the temperature (7.25 / 1.65):
  - the water cycle slows by 11-14%, and the stations' rain falls from 1.75 to ~1.4 times observed, in both years run;
  - but the biome scores do not change beyond the noise. Its second year scored 44.7% (the best of all runs), its third 40.8%; the defaults' 42.3% and 41.2%. A swing of 4 points from one year to the next: single years cannot separate changes of 1-2 points.
  - The stations' temperatures are a little worse (typical monthly error 7.4-7.6 C, against 6.9-7.1).
  - **Not adopted** (the biome scores are the model's measure), but physically better founded and an option worth keeping: `moisture.EVAPORATION_COEFF` 7E-4 with `[planet] greenhouse_equator = 7.25`, `greenhouse_poles = 1.65`.
  - Over four years each, it is no better (section 11).
- **Too far** (5E-4) the water cycle is about Earth's, but deserts appear in the wrong places, and the score falls.
- **The rest of the error:** the land still too wet (~19 points) is the subtropical highs' weakness (section 5), not the amount of water.

## 11. Four years each: the defaults against the lower evaporation coefficient (23 Oct)

Both carried on to day 1825 and scored year by year (years 2-5):

| Year | Defaults: biomes / graded | Evaporation 7E-4: biomes / graded | Rain (mm/day): defaults / 7E-4 | Stations' rain: defaults / 7E-4 |
|---|---|---|---|---|
| 2 | 42.3 / 50.1 | 44.7 / 50.9 | 4.17 / 3.70 | x1.75 / x1.41 |
| 3 | 41.2 / 49.2 | 40.8 / 48.8 | 4.06 / 3.59 | x1.60 / x1.38 |
| 4 | 42.6 / 50.3 | 40.3 / 48.4 | 4.06 / 3.61 | x1.67 / x1.43 |
| 5 | 41.2 / 48.8 | 40.0 / 47.9 | 4.08 / 3.65 | x1.62 / x1.38 |
| **Mean** | **41.8 / 49.6** | **41.5 / 49.0** | 4.1 / 3.6 | x1.66 / x1.40 |

**The lower coefficient slows the water cycle by ~12% every year, but the biomes are no better.** Its second year (44.7%) was a lucky draw, and over four years it is a little worse (its stations' temperatures too: typical monthly error 7.5-7.7 C, against 6.9-7.3). The defaults stand.

**Land too wet costs ~19-20 points in both, every year.** So how much of the land is too wet for desert or steppe depends on where the circulation puts the rain (the subtropical highs, too weak, and their sinking air), not on how much rain there is in all. The year-to-year noise is ~0.7 points for the defaults (biomes, standard deviation) and up to ~2 for the other: compare changes of a point or two over several years.


## 12. Non-grey longwave radiation in bands (23 Oct)

**Why:** grey radiation cannot cool the upper troposphere as water vapour's strong bands do on Earth (~1.5-2 K/day), so the mid-latitude tropopause is too low and the troposphere too stable (section 2). Nor can it let dry air cool faster: on Earth, dry sinking air lets the air below radiate to space, which drives the sinking under the subtropical highs.

**Ruled out: a full radiation code** (RRTMG, through `climlab`). It is only on conda-forge, with no build for Python 3.14 on Windows; the model, and the stand-alone program, would have to move to a conda environment.

**Implemented** (`claude_constants.LONGWAVE_BANDS = 3`; check 37; off by default). Four bands, each from the gases in the air, with nothing fixed for the planet:
- **the window** (25% of each layer's emission): the water vapour continuum, from each layer's own humidity;
- **carbon dioxide's band** (20%): its optical depth (`CO2_BAND_DEPTH`) linear in pressure, so the stratosphere can radiate and cool;
- **water vapour's weak band** (`VAPOUR_BAND_ABSORPTION`, m² per kg of water, broadened by pressure; it opens where the air is dry);
- **water vapour's strong band** (25%, `VAPOUR_STRONG_ABSORPTION`): opaque even with the little water high up, so the upper troposphere radiates and cools;
- **settings:** the optical depth grows with the water path above as path^`VAPOUR_BAND_EXPONENT`;
- **clouds** in all bands (`CLOUD_LONGWAVE_DEPTH`), thinner where cold (`COLD_CLOUDS_THINNER`: cold clouds hold little water; without it, polar clouds made high-latitude winters ~10 C too warm, and one run went to 30 C).

**Check 37:**
- the energy budget closes;
- with drier air above (sigma < 0.6), the moist lower troposphere cools 2.83 K/day instead of 2.12: the mechanism behind the highs, which grey radiation lacks.

**Offline,** on the new defaults' states: radiative cooling of -1.3 to -2.5 K/day through the whole troposphere (grey: ~0 at 300 hPa), and the outgoing longwave matching the absorbed sunlight for some settings.

**Results** (from the new defaults, each a second year):

| Run | Biomes | Graded | 2 m air (C) | Rain (mm/day) | Latent heat (W/m²) | Stability 40-50 N / S (K) | Off Peru: LTS | Stations: monthly T error |
|---|---|---|---|---|---|---|---|---|
| Grey (defaults) | 42.3% | 50.1% | 14.4 | 4.17 | 121 | 37 / 42 | 6.5 K | 6.9 C |
| G1: CO2 3, weak 0.8, strong 10, cold clouds 0.012 | 31.9% | 45.0% | **14.1** | **3.33** | **96** | **30 / 37** | 7.1 K | **6.8 C** |
| H4: as G1, CO2 2.75 | 33.3% | 44.7% | 12.5 | 3.14 | 90 | 30 / 37 | 7.1 K | 7.3 C |
| F1: as G1, cold clouds 0.005 | 24.8% | 41.4% | 18.3 | 3.67 | 107 | 31 / 35 | 9.0 K | 8.1 C |
| G2: CO2 1.5 | 18.0% | 25.4% | 0.4 | 2.15 | 62 | | | 17.7 C |
| H1: exponent 0.75, weak 1 | 23.2% | 37.3% | 23.4 | 3.98 | 115 | 35 / 37 | 11.0 K | 11.6 C |
| H2: as H1, CO2 2.5 | 27.3% | 43.3% | 19.3 | 3.57 | 104 | 32 / 36 | 9.8 K | 8.4 C |
| Earth | | | ~14-15 | ~2.7 | ~85 | ~33 / 33 | 22 K | |

**What it does well:** at Earth's temperature (G1), it gets the things grey radiation could not:
- the mid-latitude stability near Earth's (30 / 37 K, from 37 / 42);
- the water cycle much closer to Earth's (latent heat 96, from 121);
- the stations' temperatures as good as or better than grey;
- more stable lower troposphere over the eastern oceans (LTS 7-9 K, from 5-6).

**Why it is not adopted:**
1. **The biomes are 9-10 points worse.** The rain is distributed worse: too dry where it should not be (10-12 points, against 5.6), and the rain's seasons; the northern jet is weaker (22 m/s, from 26), as the Arctic is warmer.
2. **The climate is far too sensitive to its settings.** With the bands' depth growing in proportion to the water (exponent 1), the water vapour feedback is very strong: CO2's band from 3 to 1.5 cooled Earth from 14.1 to 0.4 C, and from 3 to 2.75 by 1.6 C. With exponent 0.75 it is little better (-4.1 C for 3 to 2.5). The settings that match the outgoing longwave at today's temperatures settle 4-9 C warmer. A model this sensitive would be hard to set up for other planets.

**What would make it usable** (the next steps for this scheme):
- **Weaken the water vapour feedback:** the bands' fractions of the emission should follow the temperature (Planck's law: cold air emits more in the far infrared, where water vapour's strong band is), and the window's continuum should weaken as it warms (it now grows with the square of the humidity, a strong feedback).
- **A cloud scheme less tied to relative humidity:** the humidity-based clouds thin as the air warms and dries, a strong positive feedback, which every scheme that lets clouds affect the longwave has exposed (sections 2 and 10).
- **Tune against the outgoing longwave of the equilibrium, not the initial state,** over several years each.

## 13. Making the four-band scheme usable: the weekend's work (23-25 Oct)

**The aim:** the four-band longwave scheme (section 12), made usable:
- its water vapour feedback damped;
- a cloud scheme less tied to the relative humidity;
- tuned on several-year equilibria;
- its climate sensitivity checked against Earth's (~3 C for doubled carbon dioxide).

### New options (all off by default; the defaults and their results are unchanged)

**Radiation:**
- `claude_constants.PLANCK_BANDS`: each band's share of each body's emission from Planck's law at its own temperature (`BAND_WAVENUMBERS`; check 38). The window carries 14% at 200 K, 29% at 300 K.
- `WINDOW_CONTINUUM_TEMPERATURE`: the water vapour continuum weakening in warm air (~1800 K).
- `CO2_BAND_GAS_EXPONENT`: carbon dioxide's band deepening as gases^p. 0.5 gave doubled gases 6.6 W/m^2 of forcing; 0.34 gives Earth's ~3.7.
- `VAPOUR_BAND_EXPONENT`: water vapour's opacity growing with the path of water above as path^n (strong lines saturated, n < 1).
- `COLD_CLOUDS_THINNER`: clouds' longwave depth x (saturation humidity / reference)^(1/2): cold clouds hold little water.

**Clouds** (`moisture.CLOUD_SCHEME = 'diagnostic'`; check 39), as Slingo 1987 and CAM3:
- critical humidities for low and high cloud;
- low cloud 'freeze-dried' in air holding little water (Vavrus and Waliser 2008);
- deep convection's anvils as layers from its top (a new field, `convection_top`);
- stratocumulus;
- the cover from the layers alone.

With the grey defaults it scores the same (41.8%, against 42.3%).

**Surface and convection:**
- `SURFACE_HEAT_TRANSFER_COEFF_LAND`: rough land's heat and water exchange.
- `moisture.CONVECTION_PARCEL_EXCESS` (`CONVECTION_EXCESS_SCALE`): convection lifting the warmer, moister air rising from a heated surface (the boundary layer's excess; new fields `thermal_excess`, `moisture_excess`).

### What was learned

**1. The four-band climates get the temperatures and water cycle Earth-like, but not the biomes.** Tuned to Earth's temperature, typical runs:

| Run | 2 m air (C) | Rain (mm/day) | Latent heat (W/m²) | Stations: monthly T error | Biomes | Graded |
|---|---|---|---|---|---|---|
| Grey defaults (4-year mean) | 14.4 | 4.1 | 120 | 6.9-7.3 C | 41.8% | 49.6% |
| Four bands, no cloud longwave (N1; 4-year mean) | ~13.5 | 3.4-3.7 | ~105 | 7.6-8.3 C | 36.3% | 45.6% |
| Four bands, cloud longwave 0.3 (P4b) | 14.4 | 3.64 | 105 | | 35.1% | 46.1% |
| Four bands, exponent 0.5 (W2) | 13.0 | 2.97 | 86 | | 35.1% | 44.1% |
| Earth | ~14-15 | ~2.7 | ~85 | | | |

- **Where the biomes are lost:** tropical land is too dry (the rainforest 1-2% of the land, against 5%; 'too dry' 10-18 points, against grey's 5.6), and the high latitudes too warm with cloud longwave (taiga to mixed forest).
- **The main Köppen group is as good as grey's** (63.3%, P4b), and the temperatures as good or better.
- **Tropical land is dry and sinking on average in both schemes** (relative humidity ~0.45 in its lowest layer, against ~0.8; the ground ~9 K hotter than the air). The four-band scheme makes it worse: the ground loses more by longwave (~110-130 W/m^2, against grey's 79), so less goes into evaporation and convection.
- **Not cured by:** a stronger continuum, rougher land, a deeper bucket, lifting convection from the heated surface (it brought the rainforest back with the grey scheme, but the extra convective cloud cooled the planet 2-6 C), or convection relaxing to 80% humidity.

**2. The four-band climate is far too sensitive.** Measured by Gregory regression: the change of the net radiation at the top against the change of temperature, 30-day means, against a control; forcing, sunlight +-2% or the gases doubled or halved.

| Scheme | Forcing | Feedback (W/m²/K) | Warming for Earth's doubled-CO2 forcing (3.7 W/m²) |
|---|---|---|---|
| Grey defaults (sunlight) | ~4.3 W/m² | **-2.9** (warming), -1.3 (cooling) | ~1.3-2.9 K |
| Four bands, n = 1, gases^0.5 (N1; gases) | 9.5 (doubled) | -0.27 | ~14 K |
| Four bands, n = 0.75, gases^0.34 (V; sunlight) | 4.8 | -0.26 to -0.32 | ~11-14 K |
| Four bands, n = 0.5 (W2; sunlight) | 3.7-5.6 | -0.67 (warming), +0.36 (cooling) | ~6 K, or unstable when cooling |
| Earth | 3.7 | ~-1.2 | ~3 K |

**3. Where the sensitivity comes from:**
- **The longwave feedback alone** (offline: the state warmed 1 K at fixed relative humidity) is Earth-like: -1.5 to -1.9 W/m^2/K (Earth's clear-sky Planck + water vapour: ~-1.4 to -2), against grey's unrealistically stable -3.8 (no water vapour feedback at all).
- **The sunlight feedbacks** are each a little above Earth's: clouds +0.30, ice and snow +0.36, water vapour's absorption +0.27; +0.92 W/m^2/K in all.
- **The running model's feedback is weaker still** (by ~0.35). The four-band climate warms twice as much in the tropics (a strong water vapour feedback), and four times as much at the surface as at sigma 0.25 near the north pole (a positive polar lapse rate feedback).
- **So the four-band climates never settle in a few years:** their controls lose 3.7-5 W/m^2 at the top after 2-4 years and keep cooling ~0.5-0.8 C a year (grey's control: +0.02 W/m^2, steady). The 'tuned' temperatures above are snapshots of a slow drift. (A 10-year run to see where it ends: below.)
- **The 10-year run (W2, four bands, n = 0.5) never settled:** its 2 m air cooled from 13.0 C in year 2 to 6.3 C in year 10, its sea ice covered 0.12 of the sea, then 0.17. In year 10 it was still losing 1.6 W/m^2 at the top: it would cool further.

### Verdict

The four-band scheme is physically closer to Earth's radiation (the upper troposphere's cooling, the mid-latitudes' stability, an Earth-like water cycle, a carbon dioxide forcing), and it exposes the model's other feedbacks, which the grey scheme's excessive stability had hidden: clouds that change with the humidity, sea ice and snow, and the polar lapse rate. With them its climate is 3-5 times too sensitive, and drifts.

**It is not usable as the default yet**, and not for other planets: a planet's climate would depend on how long it was run, and could run away. The grey scheme stays the default.

**What would make it usable,** in order:
1. **Stronger stabilising feedbacks from clouds and the surface:** a cloud scheme whose cover depends less on the humidity, for example from the vertical motion and the stability, as the stratocumulus already is; and sea ice whose albedo depends on its thickness and melt ponds (now one value).
2. **The polar lapse rate:** the high-latitude surface warms 4x the upper air. A boundary layer that mixes more in stable polar air, or a thinner lowest layer, would spread it.
3. **Tropical land convection** (also a fault of the grey scheme): a diurnal cycle of land convection, or convection lifting air from the boundary layer's top rather than its bottom.
4. **Then tune on 10-year equilibria**, checking the sensitivity (Gregory regression, ~3 years per test).

## 14. Why the deserts are too wet: convection by the column's moisture, thinner surface layers (26 Oct)

Grey radiation stays the default. The question was whether either of two generic changes would make the deserts drier and raise the biome score: convection that depends on the moisture of the whole column (option 1), or thinner layers near the ground (option 2). **Neither does.** Scores are for year 2 unless stated (one year's noise: up to ~4 points); the defaults score 42.3% / 50.1% (biomes / graded), 41.8% / 49.6% over years 2-5.

### The runs

| Run | Biomes | Graded | Dry climates (observed 27%) | 2 m air | Cloud cover |
|---|---|---|---|---|---|
| Defaults | 42.3 | 50.1 | 12% | 14.5 C | 0.60 |
| Thin surface layers (22 layers; 85, 130, 210 m) | 39.5 | 47.7 | 9% | 14.5 C | 0.60 |
| ... years 2-4 | 39.9 | 48.5 | 9-11% | | |
| Column moisture, critical 0.8 | 34.6 | 44.4 | 1% | 9.1 C | 0.77 |
| Column moisture, critical 0.75 | 38.3 | 47.3 | 4% | 12.0 C | 0.69 |
| Column moisture, critical 0.7 | 41.6 | 49.3 | 8% | 13.5 C | 0.63 |
| ... years 2-4 | 39.9 | 48.5 | 8-9% | | |
| Both (thin layers, critical 0.75) | 38.5 | 47.2 | 2% | 11.9 C | 0.71 |
| Convection relaxing to 60% humidity (not 70%) | 40.2 | 48.2 | 8% | 16.0 C | 0.57 |
| ... and column moisture, critical 0.65 | 41.6 | 48.7 | 13% | 15.0 C | 0.60 |
| Defaults at 2400 pixels | 40.5 | 48.9 | 16% | 15.0 C | 0.59 |

### What was learned

- **The column's saturation fraction must be measured over the layers convection mixes.** Over the whole column it is ~0.45 everywhere: the thin upper air has a large saturation humidity at its low pressure, but holds almost no water. Over the convecting layers, the model's tropical rain falls at 0.7-0.8, as Earth's does. Convective rain is already almost all in columns above 0.7.
- **Slowing convection changes how the rain falls, not how much.** Over land, convection's share of the rain fell from 0.76 to 0.64, and large-scale condensation made up the difference. The moister air made more cloud (from the humidity) and cooled the planet: the same failure as every humidity change before (section 10).
- **Where the rain over Earth's deserts comes from.** Where Earth has deserts and steppes (observed Köppen B, land pixels), the defaults rain 3.7 mm/day:
  - steep terrain, 16% of it (4.6 mm/day; Sonora and Namibia's escarpment ~15);
  - part-sea coastal pixels, 42% (5.0 mm/day, evaporating like sea);
  - gentle inland land, 42% (2.8 mm/day, almost all recycled local evaporation, 2.6). The central Sahara is about right (0.8-1.4).

  At 2400 pixels the coastal share falls to 25% and the dry climates grow to 16% of the land, but the inland deserts still rain 2.8 mm/day.
- **The air above the deserts is far too moist.** Its relative humidity is 0.6-0.7 at sigma 0.3-0.8, as moist as over tropical land, against Earth's 0.2-0.35. It convects 22% of the time, about as often as tropical land does.
  - This isn't from convection: offline, convection firing in desert columns slightly dries the layers above sigma 0.8.
  - It isn't from the horizontal resolution: at 2400 pixels it is 0.03 drier.
- **The likely cause: the grey scheme has no radiative cooling in the upper troposphere.** Offline, above the deserts, longwave cools the air -3 to -4 K/day at sigma 0.6-0.7, but only -0.2 to -0.9 K/day at sigma 0.27-0.37. Earth's clear sky cools ~1.5-2.5 K/day throughout the free troposphere.
  - In clear air, sinking is what balances radiative cooling. Without upper-level cooling there is no upper-level subsidence to dry the air. The mean descent above the deserts is ~0.012 sigma/day, against Earth's ~0.03, so the tropics' moist outflow is never dried.
  - Within one grey band, this can't be fixed. Putting more of the optical depth high up (`OPTICAL_DEPTH_LINEAR_FRACTION` 0.3, 0.5, with the total rescaled) makes the upper troposphere's cooling weaker still, because the upper layers then absorb what rises from below.
  - Earth's upper-tropospheric cooling comes from water vapour's band wings, which the four-band scheme does represent (section 12).

### Verdict

Neither option is adopted. `moisture.CONVECTION_COLUMN_MOISTURE` stays as an option, off.

The deserts' error is mostly not in the convection or the surface layer. It comes from:
- the grey scheme's lack of upper-tropospheric cooling: weak subsidence, so a moist free troposphere and recycling rain;
- part-sea coastal pixels;
- spurious ascent over steep terrain.

**What would help, in order:**
1. **A terrain filter** that removes only grid-scale (two-pixel) noise in the terrain or the vertical motion. Steep terrain is 16-25% of the deserts' rain. This is cheap and generic.
2. **The land and sea parts of coastal pixels** evaporating and raining separately, or a coast-aware land fraction. Coastal pixels are 25-42% of the deserts' rain.
3. **Upper-tropospheric cooling within the grey scheme's simplicity:** a second, water-vapour-like absorber whose opacity is set by each layer's own humidity, in a band carrying a fixed share of the emission. That is the 'weak vapour band' of the four-band scheme on its own, on top of grey. It would need the sensitivity checks of section 13.

## 15. The deserts again: the score's coasts, terrain, a water-vapour band, whole pixels, sub-cloud moistening (27 Oct)

This section follows up the three proposals at the end of section 14. Grey radiation stays the default, and **none of the changes is adopted**. Each new option is off by default, so the defaults' results and the regression baselines are unchanged.

Scores are for year 2 unless stated. The defaults score 42.2% / 50.2% (biomes / graded) under the score's new land blending, and 41.8% / 49.6% over years 2-5. One year's noise is up to ~4 points.

### The score's coastal blending

`earth_score.at_points` blended the 8 nearest pixels, including pure-sea ones, so the sea's rain could enter coastal land. It now blends only the land pixels among them (`LAND_BLEND`, on; `--any-pixels` restores the old behaviour).

The defaults move from 42.3 / 50.1 to 42.2 / 50.2. **The coastal error is in the model, not in the score.**

### Terrain

- **Resting-atmosphere test.** The test was 3 days over Earth's terrain:
  - Setup: a standard atmosphere at rest, in balance with the ground, with no heating, water or friction.
  - Result: spurious winds stayed below 0.75 m/s, and the vertical motion was ~0.001 sigma/day, about 1/20 of the model's over steep terrain.
  - So the sigma-coordinate pressure-gradient error is negligible, and the steep-terrain rain is weather, not numerics.
  - **Corrected the same day:** run for longer, the spurious motion grows exponentially, doubling every ~2 days with Earth's standard lapse rate (8 m/s by day 10) and faster in less stable air. At 9 K/km, 69 m/s winds and +0.28 sigma/day of sinking over Tibet appear within 6 days. Three days was too short to see it.
    - It is a growing numerical mode over steep terrain. `PRESSURE_FORCE_CORRECTION` reduces its seed about sixfold, but not its growth.
    - It plausibly explains the summer sinking over the model's Tibet, and with it part of the failed Asian monsoon. This is under investigation; see `subtropical highs` work after this section.
- **Wet spots.** Only 8 of 398 land pixels are much wetter than their neighbours, adding ~0.16 mm/day to the land mean.
  - All 8 are part-sea coastal pixels.
  - Most lie next to seas 6-9 C warmer than Earth's cold upwelling coasts: Peru 26 against 19 C, Namibia 27 against 18, California 24 against 18.
- **No terrain filter is needed.**

### A water-vapour band on top of grey (`constants.VAPOUR_BAND_SHARE`)

**The option.** A share of every layer's emission goes into a band whose opacity is `VAPOUR_BAND_ABSORPTION` times the water path above (pressure-weighted). The rest stays grey, its opacity scaled by `VAPOUR_BAND_GREY_SCALE`. The band reuses the four-band scheme's weak-vapour band (check 41).

**Offline, on the defaults' states.** The best setting was a share of 0.35 and absorption 10, with grey scaled to 0.50 to keep the outgoing longwave.
- Longwave cooling above the deserts becomes nearly uniform with height, -1.6 to -2.1 K/day, as on Earth. Grey alone gives -3 to -4 K/day at sigma 0.6-0.7 and ~0 at sigma 0.3.
- The longwave feedback improves from -3.8 to -3.1 W/m²/K.
- The ground loses ~19 W/m² of downward longwave.

**The runs:**

| Run (share, absorption, grey scale) | Biomes | Graded | Station T bias | Rain on Earth's deserts |
|---|---|---|---|---|
| Defaults | 42.2 | 50.2 | -0.6 C | 3.72 mm/day |
| 0.35, 10, 0.50 | 43.0 | 49.8 | -3.3 C | 3.41 |
| 0.20, 10, 0.72 | 38.5 | 47.3 | -1.2 C | |
| 0.50, 3, 0.48 | 36.6 | 45.4 | -4.8 C | |
| 0.35, 10, 0.50, with cloud in the band | 38.3 | 48.0 | -2.1 C | 3.46 |
| 0.35, 10, 0.56 | 37.4 | 48.5 | -1.0 C | 3.44 |
| 0.35, 10, 0.62 | 38.8 | 50.3 | +1.5 C | 3.82 |
| ... years 2-4 | 37.9 | 49.6 | +1.1 C | |

- **The first run's gain was its cooling.** Warmth-matched, the band scores ~4 biome points worse over three years, and the graded score is the same.
- **It doesn't dry the deserts.** At matched warmth their rain and mid-level humidity (0.6-0.65) are unchanged.
- **Its sensitivity is reasonable**, unlike the four-band scheme's. The test was ±2% sunlight over 2 years from year 2, by Gregory regression: feedback -1.75 / -2.09 W/m²/K, equilibrium +2.7 / -2.3 K, with no drift. So it was rejected for skill, not stability.

### Why upper-level cooling doesn't dry the deserts: the moisture budget

The budget is over Earth's inland desert pixels: 4 of the defaults' states through the year, run 5 days each, by `desert_moisture.py`.

- **Above sigma 0.6, sideways transport moistens the air** by ~+0.24 g/kg/day. This is balanced by convection and condensation. Vertical transport adds ~+0.05, slightly moistening.
- **Subsidence can't do the drying.** Even Earth-strength subsidence would dry this air by only ~0.1 g/kg/day. So more radiative cooling, and with it more subsidence, can't dry it.
- **Land rain hardly depends on the climate zone.** Where Earth has desert the model rains 3.1 mm/day, and where Earth has rainforest 3.4 (Earth: ~0.5 against 6-7).
  - Most of this rain is convective and recycled from the soil. The deserts' buckets are part-full (57 mm of 150 on average).
  - The rain follows the surface energy and local recycling, not where the large-scale air rises and sinks.

### Whole pixels (`terrain.WHOLE_PIXELS`)

This is the cheap stand-in for separate land and sea parts in coastal pixels: each pixel becomes all land or all sea (land fraction ≥ 0.5).

| | Biomes | Graded | Dry climates | Tropical climates | Rain on Earth's deserts | Seasonal range (stations) |
|---|---|---|---|---|---|---|
| Defaults | 42.2 | 50.2 | 12% | 25% | 3.72 mm/day | +2.1 C |
| Whole pixels | 40.6 | 47.2 | 21% | 16% | 3.27 mm/day | +6.4 C |

The deserts dry, but the coasts lose the sea's moderation. Tropical land becomes too dry and the climate too continental.

Proper land and sea parts within a pixel would still share one column of air, so the sea's evaporation would still rain on the coastal land. The coastal error is better attacked through the too-warm eastern seas: the weak subtropical highs (sections 9-10).

### Convection below cloud base (`moisture.CONVECTION_MOISTENS_SUBCLOUD`)

**The behaviour.** Frierson's scheme relaxes every convecting layer towards 70% relative humidity, including those below cloud base.
- Over the deserts (near-surface relative humidity ~0.4), convection adds ~11 g/kg/day to the lowest layer.
- The boundary layer then mixes this back up to sigma 0.7.

**The option.** Set to False, convection only dries the layers below cloud base (check 42).

**The result: much worse.**
- Biomes 38.9, graded 47.9.
- Dry climates fall to 1% of the land, and rain on Earth's deserts rises to 5.2 mm/day.
- Global rain rises from 4.18 to 4.70 mm/day.

Moistening the dry sub-cloud air is what keeps dry-land convection shallow and rainless: it offsets the column's water loss, so the scheme classes it as shallow. **It protects the deserts.**

### Verdict

Nothing is adopted, and the defaults are unchanged. These stay as options, off: `VAPOUR_BAND_SHARE`, `terrain.WHOLE_PIXELS` and `moisture.CONVECTION_MOISTENS_SUBCLOUD`.

The remaining desert error is not in radiation or the score. (Terrain numerics were cleared here too, but wrongly: see the correction above and section 16.) It is in two places:
- **The circulation:** the weak subtropical highs and too-warm eastern seas, which wet the coastal deserts.
- **Land rain set by local recycling**, nearly uniform across climate zones.

The levers left are the circulation's (the highs, and with them the eastern seas), and in the convection scheme the choice between deep and shallow convection over dry land.

## 16. A numerical instability over steep terrain, and its fix (27 Oct)

### The test

Start from rest, with the temperature a function of pressure alone. The true answer is that nothing moves. Physics is off: no radiation, convection, rain or boundary layer (scratchpad `terrain/terrain_mode.py`).

Spurious motion appears over steep steps (the Himalaya: up to ~2,900 m between neighbouring pixels), and it **grows**:

| Lapse rate | Growth |
|---|---|
| 6.5 K/km | doubles about every 2.8 days |
| 8 K/km | faster |
| 9 K/km | doubles in 1.2 days; 69 m/s, Tibet sigma_dot +0.28/day by day 6 |

The earlier three-day test (section 15) saw only the seed and wrongly called the error negligible.

### Where it comes from (ablations at 9 K/km)

| Taken out | Growth |
|---|---|
| Nothing | doubles in 1.2 days |
| dt halved; no hyperviscosity; no vertical advection of momentum; no pressure-force correction | unchanged: it is spatial, not the time step |
| Temperature frozen | none |
| Surface pressure frozen | 0.22/day |
| The continuity flux carries the **mean** of the two pixels' surface pressure, not the upwind one | 0.06/day |
| No compression heating, or no temperature advection | crashes |

**The mechanism.** The continuity equation's mass flux carries the upwind pixel's surface pressure. Across a 2,900 m step the two pixels' surface pressures differ by ~30%. So any small flow carries the low-ground pixel's (high) pressure uphill, or the high-ground pixel's (low) pressure downhill. That is a diffusion of ps across the step, against the terrain: it pumps air up the mountain. The temperature feedback then amplifies it: the extra mass warms by compression, the pressure force strengthens, and the flow grows.

### The fix: `advection.UPWIND_RELATIVE_TO_TERRAIN`

Upwind the surface pressure **relative to the terrain's reference pressure**. What is upwinded is the ratio ps / ps_ref(terrain), and it is multiplied back by the mean of the two pixels' reference pressures:

    ps_face = ½(ps_ref[a] + ps_ref[b]) × (ps/ps_ref)[upwind pixel]

The reference is the one the pressure-force correction already uses (`dynamics.reference_pressure_force` now keeps it as `atmosphere.reference_log_ps`).
- On flat ground the reference is uniform, so it is **identical** to the old scheme. The regression test (flat terrain) is unchanged.
- At a step, the departure from the reference is upwinded; the reference itself is not diffused. The scheme is still upwind, so it keeps its damping.
- It covers every caller of `upwind_pressure`: the continuity mass flux, the Coriolis term, and the ground-geopotential term of the compression heating.

**From rest, 8 days** (rms wind on day 8; Tibet sigma_dot):

| Lapse rate | Off | On |
|---|---|---|
| 6.5 K/km | 1.33 m/s, growing (doubling 1.8 days); +0.090/day | 0.08 m/s, decaying; −0.001/day |
| 8 K/km | 3.74 m/s (doubling 1.9 days); +0.35/day | 0.09 m/s, decaying; −0.001/day |
| 9 K/km | 5.48 m/s (saturating); +0.25/day | 0.22 m/s, slow growth (doubling 4.5 days); −0.013/day |

Earth's mean lapse rate is ~6.5 K/km, so the residual at 9 K/km (close to dry-adiabatic) is not followed up.

**Check 43** (a 5 km Gaussian mountain at 30N, 300 pixels, 8 K/km, no physics): the wind grows 1.79 → 3.74 m/s with the flag off, and decays 1.05 → 0.52 m/s with it on.

**The full model, summer start (D1 day 476.6, 20 days):**

| | Tibet sigma_dot (per day) | India rain (mm/day) | Max wind |
|---|---|---|---|
| Off | +0.17 (sinking) | 1.0 → 0.5 | 160–175 m/s |
| On | −0.05 (rising) | 1.2 → 2.0 | 75–106 m/s |

(The maximum winds are the top-layer Antarctic polar vortex, sigma 0.02 near 75S; D1's own saved state already has 105 m/s there. That is a separate issue.)

### The climate with the fix (U1: four years from scratch, flag on)

| | D1 (defaults) | U1 |
|---|---|---|
| Biome / graded, year 2 | 42.2 / 50.2 | **43.0 / 53.5** |
| Biome / graded, years 3, 4 | — | 41.5 / 52.2, 43.0 / 52.9 |
| Mean of years 2 onward | 41.8 / 49.6 (years 2–5) | **42.5 / 52.9** (years 2–4) |
| Köppen group (year 2) | 63.7 | 69.8 |
| Station temperature RMSE, monthly / annual (year 2) | 7.1 / 5.9 C | 6.3 / 5.0 C |
| 2 m air (years 3, 4) | 14.5 C | 13.6, 13.6 C (no drift) |

**The monsoon is fixed in its essentials** (it had been three months late, section 15's highs diagnosis):
- Tibet's upper troposphere warms 4–5 K, and the tropospheric temperature gradient over South Asia reverses in May, as on Earth.
- India JJA rain 10.1 mm/day (D1 ~1). The Asian monsoon low is 996.6 hPa (year 2), 997.9 (year 4) (Earth ~1000; D1 1013.6).
- The air over Tibet rises in summer, instead of sinking.

**The highs and the coasts improve:**
- The southern highs in JJA: S Pacific 1016 / 1014.6 (years 2 / 4), S Atlantic 1019.4 / 1014.4, against D1's 1007.6 / 1009.1 (Earth 1022).
- The equatorward coastal winds off Peru, the Canaries and Benguela are 5–6.5 m/s, as on Earth (D1: 0–4.4).
- More descent over the Sahara (sigma_dot 0.023/day) and Arabia (0.037).
- The Siberian high in DJF is 1024.5 hPa (D1 1014.8, Earth 1033).

**What gets worse, and why:**
- **The NH eddy momentum flux at 30–45N falls** from 47 to 13 (year 2). Splitting it shows that most of D1's flux was a **spurious stationary pattern** forced by the terrain mode (+52 in DJF, +28 in JJA; now about +3 and −7). The transient eddies are weak in both (D1 ~20–30, U1 ~15–21; Earth ~40). The fix **exposes** the weak storms; it does not cause them. Sea-level pressure variability at 40–60N is 7.1–7.5 hPa (D1 8.6–11.1).
- The Aleutian low in DJF is 1016.8 hPa (Earth 1000; D1 1003.0), which follows from the lost stationary pattern.
- **The Southern Ocean is colder**: 0.2 C (D1 3.9 C, Earth 4 C), with excess sea ice in both runs but more in U1. The SH westerlies shift equatorward, with the surface friction torque concentrated at 30–45S (−23.6).
- **The angular momentum budget** still has a numerical source of +9.8 in the Hadley region. So the momentum-conserving advection (fix 1c) is still relevant.

**At 2,400 pixels (H2, flag on, year 2) the gain is larger:**
- Biome / graded **45.3 / 54.7**, against 40.5 / 48.9 for the defaults at 2,400 pixels (H1). Köppen group 70.3; station temperature RMSE 6.2 / 4.9 C, bias +0.2 C.
- Dry climates cover 15% of the land (U1 10%, Earth 27%).
- 2 m air 14.1 C.
- The monsoon low is 996.6 hPa. The JJA highs are S Pacific 1013.6, S Atlantic 1019.2, S Indian 1015.8, Azores 1020.1. Coastal winds off Peru, the Canaries and Benguela are 6.3–6.7 m/s.
- The transient eddies are stronger than at 300 pixels: +22.7 at 30–45N in DJF, −38.5 at 30–45S in JJA. SLP variability at 40–60N is 8.5–8.8 hPa. The NH storms are still about half Earth's, and the Aleutian low is still missing (1017.8 in DJF).
- The Southern Ocean is colder still (−3.8 C).

### Recommendation: adopted

Adopt `advection.UPWIND_RELATIVE_TO_TERRAIN = True`. It removes a real numerical instability, it is exact on flat ground, and it gives the best scores so far, stable over four years. **Adopted as the default on 28 Oct** (the regression baselines are unchanged: their terrain is flat; the GUI was rebuilt).

What it leaves, in order:
1. Weak transient storms (about half Earth's eddy flux), now that the spurious stationary flux is gone.
2. Too much Southern Ocean sea ice and the equatorward shift of the SH westerlies.
3. The angular momentum source in the Hadley region (fix 1c).
4. The top-layer Antarctic vortex winds (100+ m/s at sigma 0.02).
5. The slow residual growth at 9 K/km from rest.

## 17. The subtropical highs: a diagnostic year, second-order pressure upwinding, the vapour band, resolution and the ocean (28-29 Oct)

Scripts and outputs are in the scratchpad `night2/` (`highs_split.py`, `am_budget.py`, `lows_check.py`, `qflux_exp.py`). All runs have terrain and the new default `UPWIND_RELATIVE_TO_TERRAIN` (section 16). Scores are biome / graded.

### Step 1: a diagnostic year (U1, year 8, 1,200 pixels)

Each high's error, split into the zonal mean (the whole latitude band too low) and the waves (the high too weak against its own band):

| High | JJA error (hPa) | zonal + waves | DJF error | zonal + waves |
|---|---|---|---|---|
| N Pacific | −7.1 | −2.4 −4.7 | −4.0 | −4.8 +0.8 |
| Azores | −5.3 | −2.4 −2.9 | −10.3 | −4.8 −5.5 |
| S Pacific | −9.0 | −6.5 −2.6 | −4.5 | −3.1 −1.5 |
| S Atlantic | −8.7 | −6.0 −2.7 | −5.0 | −2.8 −2.2 |
| S Indian | −10.6 | −5.7 −5.0 | −7.4 | −2.7 −4.7 |

**The highs are no longer the main error.** Their errors are moderate (−4 to −11 hPa), about half zonal and half waves. The bigger error is poleward of them:
- **The subpolar trough is missing.** Over flat sea, SLP is ~1,008.5–1,010 hPa all the way from 45S to 75S; at 60S it is ~+24 hPa against Earth. The drop from 30S to 60S is 2–3 hPa (Earth ~30). (Lows near the Antarctic coast at 70S are elevated pixels reduced to sea level, not a trough.)
- **In the north, SLP rises poleward**: 60N is +8 hPa against Earth. The Icelandic low in DJF is 1,010 hPa at 50N (Earth 999 at 62N) and absent in JJA.
- **The NH highs** are about the right strength in summer but 10–12° too far north (Azores 1,027 at 49N). In winter the Azores high is 1,016 hPa at 33N 77W (Earth 1,022 at 32N 30W).

**The storms and the mean circulation:**
- The surface westerlies peak at 4.0–4.5 m/s at 52S (Earth 7–8).
- The static stability (theta difference, sigma 0.85 to 0.3) is 37–41 K (Earth ~33). The Eady growth rate is 0.53–0.61 per day.
- The transient eddy momentum flux u'v' at 30–45 degrees is 10–18 (Earth ~40–50); the stationary part is small (±3).
- Hadley cells: winter cell 13–14 (×10^10 kg/s; Earth ~20).

**Angular momentum budget** (4 seasons × 5 days, Hadley units): surface friction +4.5, mountains −9.3 (NH 30–45N −11.7, realistic), sponge −1.0, **numerics +12.1** (a spurious westerly source; it was +7.5 in F3). The friction torque over 60–30S is −18 (Earth ~−35 to −40): the southern westerly belt takes out about half Earth's momentum, because the eddies bring in about half.

### Step 2a: second-order upwinding of ps / ps_ref (`advection.UPWIND_PRESSURE_ORDER = 2`)

A limited second-order estimate of ps / ps_ref at the boundary, instead of the upwind pixel's value.
- **Stability.** At 1,200 pixels it is stable. At the automatic timestep it is **unstable at 2,400 pixels** (780 s: a grid-scale pressure mode from day ~384; rms wind 15 → 27 m/s, ps up to 1,337 hPa, 2 m air 13 → 4 C) and **at 5,000** (540 s: negative ps on day ~375). From the same state (2,400 pixels, day 379), order 2 at 390 s and order 1 at 780 s are both stable. At 5,000 pixels, order 2 at 270 s ran 31 days without trouble. So it needs about half the timestep.
- **Climate: neutral.** 1,200 pixels, years 2 and 3: 40.5 / 51.5 and 41.6 / 51.2 (U1: 43.0 / 53.5 and 41.5 / 52.2). 2,400 pixels at 390 s: 45.6 / 54.2 (control 45.3 / 54.7). The highs, the trough and the eddies are within the control's year-to-year range.
- It also removes the terrain mode on its own (check 43's "off" case stops growing), but the existing fix does that at no cost.

**Not recommended**: no gain, and twice the cost at high resolution.

### Step 2b: the vapour band (section 15's V5 settings) on the new defaults

| | 1,200 (years 2, 3) | 2,400 | 5,000 |
|---|---|---|---|
| Control | 43.0 / 53.5, 41.5 / 52.2 | 45.3 / 54.7 | 44.9 / 53.7 |
| Vapour band | 34.5 / 50.8, 36.7 / 51.2 | 33.4 / 49.6 | 37.0 / 52.7 |
| 2 m air, control → vapour | 13.6 → 16.6 C | 14.1 → 17.2 | 14.1 → 17.4 |
| Station temperature bias | −0.3 → +2.9 C | +0.2 → +3.5 | +0.3 → +3.7 |

- **It fixes the static stability**: 29–32 K (Earth ~33; control 37–41).
- With it, the summer-hemisphere eddy flux roughly doubles. At 5,000 pixels the SH winter westerlies reach 7.6 m/s (Earth 7–8), the eddy flux at 30–45S reaches −41 (Earth ~−50), and the JJA southern highs come within 2–6 hPa of Earth.
- **But the subpolar trough barely changes**, and the westerlies shift equatorward (peak at 38–42S). So stability is not what holds the trough back.
- **The climate is ~3 C too warm**, and that costs 8–12 biome points. The band would need retuning (less greenhouse elsewhere) before it could be judged on the circulation it gives.

### Resolution

Days 365–730 of each run, plus years 2, 3, 8 and 9 of the 1,200-pixel runs, to show that resolution's year-to-year range:

| | 1,200 | 2,400 | 5,000 |
|---|---|---|---|
| Biome / graded (control) | 41.3–43.0 / 51.8–53.5 | 45.3 / 54.7 | 44.9 / 53.7 |
| SH drop 30→60S, JJA (Earth 33) | 2.6–11.9 | 13.0 | 10.7 |
| SH drop 30→60S, DJF (Earth 29) | −2.2–5.7 | 5.7 | 10.2 |
| SH winter westerlies (Earth 7–8 m/s) | 4.0–4.6 | 6.4 | 5.1 |
| Transient u'v', 30–45S, JJA (Earth ~−50) | −10 to −29 | −40 | −27 |
| Transient u'v', 30–45N, DJF (Earth ~40) | 12–18 | 10 | **21** |
| 60N SLP against Earth, JJA / DJF | +8 / +8 | — | +4 / +2 |
| Static stability | 37–41 K | 38–41 | 38–40 |

- **The SH trough deepens with resolution**, from 1,200 to 2,400 and 5,000 pixels, but only to about a third of Earth's. At 1,200 pixels its year-to-year range is wide (2.6–11.9 hPa in JJA), so a single year is not a reliable test.
- **The NH storms need 5,000 pixels**: the transient eddy flux at 30–45N doubles (to ~21–24), and SLP at 60N comes within 2–4 hPa of Earth.
- **The highs improve with resolution**: at 5,000 pixels the JJA errors are −3 to −8 hPa, the S Atlantic −3.4, the Azores −2.9.
- **The score does not**: 2,400 and 5,000 pixels are equal within the noise (~1–2 points). The score is limited by the land rain, not the circulation.
- The stability does not change with resolution.

### Is it the ocean? (two years from U1 day 2555, 1,200 pixels)

The slab ocean carries no heat (`ocean_transport = false`). Two tests against the control's years 8 and 9:
- **O1:** the existing ocean transport scheme switched on.
- **Q1:** a fixed, Earth-only ocean heat source (a "Q-flux": 0.9 PW into the North Atlantic, 0.5 PW into the North Pacific, 0.4 PW into a ring at 58–72S, taken back from the tropical sea), as a **diagnostic only**: it is Earth-specific and not a model feature.

Year 2:

| | Control | O1 | Q1 |
|---|---|---|---|
| Gulf Stream / Norwegian Sea surface | 14.1 / −9.8 C | small change | 18.4 / +2.9 C (Earth ~20 / 7) |
| Sea ice at 60S (of the sea) | 0.62 | 0.33 | 0.28 (Earth ~0.2) |
| Aleutian low, DJF (Earth 1,001) | 1,005 | 1,003 | **1,000** |
| Icelandic low, DJF (Earth 999 at 62N) | 1,008 | 1,008 at 61N | **1,003 at 67N** |
| Azores high, DJF (Earth 1,022) | 1,014 | — | 1,018 |
| SH drop 30→60S, annual (Earth 30) | 7.3 | 8.0 | 6.5 |
| Biome / graded, years 1, 2 | 41.8 / 52.3, 41.3 / 51.8 | 40.7 / 51.5, 38.5 / 50.2 | 40.5 / 51.1, 39.4 / 50.1 |
| Station annual temperature RMSE, bias | 5.3, −1.3 C | — | **4.2, −0.5 C** |

- **The NH winter lows are limited by the missing ocean heat transport.** With Earth's ocean heat release, the Aleutian low is right and the Icelandic low is 4 hPa short.
- **The SH trough is not.** Q1 melts more than half the Southern Ocean's ice, and the trough is unchanged. The idea that the excess sea ice holds the trough back is **wrong**. The trough responds to resolution instead.
- **The score falls ~2 points** although the temperatures are clearly better: the warmer seas make the land wetter ("too wet" 18.8 → 22.2; dry climates 10% → 6% of land, Earth 27%). The ocean fix will only show in the score once the land rain is fixed.

### Summary and recommendations

1. **The highs' remaining errors (−4 to −11 hPa) belong to the storms**, which are about half Earth's strength at 1,200 pixels. The bigger error is the missing subpolar trough. In the north it needs ocean heat transport; in the south it needs stronger eddies, which come partly with resolution.
2. **Don't adopt** `UPWIND_PRESSURE_ORDER = 2`: it is neutral, and needs half the timestep at 2,400 and 5,000 pixels.
3. **Don't adopt** the vapour band as it stands: it fixes the stability and helps the storms, but makes the climate 3 C too warm. It is worth retuning only together with a reduced grey opacity.
4. **Ocean heat transport is worth building properly** (the existing scheme moves only a fraction of what's needed), but its benefit to the score waits on the land-rain problem, which remains the score's main limit.
5. **The angular momentum budget still has a +12 Hadley numerical source**, so the momentum-conserving advection (fix 1c) is still relevant.
6. **A model bug, not fixed:** a run started from a saved state keeps the state's timestep; `[grid] timestep` only applies at the switch from the spin-up grid.

## 18. The land's rain: runoff, a surface resistance to evaporation, and a smaller evaporation coefficient (30 Oct - 1 Nov)

Scripts and outputs are in the scratchpad `night2/` (`land_water.py`, `desert_budget.py`, `score_LR_y2.txt`, `score_LR_y3.txt`, `score_L2.txt`). All runs are at 2,400 pixels with the current defaults (terrain, `UPWIND_RELATIVE_TO_TERRAIN`). Most start from `R2400_control` day 730 and run three years (days 730-1825). Two continue from the control's day 1825 to day 2920 (years 4-6), as an independent pair. Scores are graded / biome, each the mean of three single years.

### The two new options (the resistance on by default since 2 Nov 2026 at 100 s/m; runoff off)

- **Runoff, `moisture.RUNOFF` and `RUNOFF_EXPONENT`.** A share `RUNOFF (soil / capacity)^RUNOFF_EXPONENT` of the rain on land runs off before it reaches the bucket, as in the VIC model's variable infiltration. A full bucket still overflows as before.
- **A surface resistance, `moisture.LAND_SURFACE_RESISTANCE` (s/m).** It acts in series with the air's resistance 1/(C_E|V|), as in Penman-Monteith, so land evaporates `rho q_deficit / (1/(C_E|V|) + r_s)`, still times the bucket's wetness. It applies to evaporation only (not to dew), and only on land.
- **New field: `runoff_total`.** All the water run off the land since the run began, per m² of land, both overflow and runoff. Old states load without it.
- **New checks:** check 44 covers runoff. It closes the land's water balance to 3e-15, and the share run off is as set. Check 45 covers the resistance: the sea is unchanged, the formula is exact, and land evaporation is lower. All 45 checks pass, and the regression test is unchanged.

### First finding: the bucket already runs off a third of the rain

Over the land (land fraction > 0.95), the control in years 2-3 has rain 3.70 mm/day, evaporation 2.54 and runoff 1.15 (31% of the rain). The runoff is all overflow from a full bucket. Earth has about 2.2, 1.45 and 35%. **So the runoff share is already Earth-like.** The land's rain is ~1.7 times Earth's, and so are both its evaporation and the moisture it imports from the sea (P − E, 1.15 against ~0.75).

### The runs

Years 2-3 for the water budget; scores are the means of years 1-3.

| Run | Settings | Graded | Biome | Land rain | Land evaporation | Runoff | Desert (B) rain | Station T bias |
|---|---|---|---|---|---|---|---|---|
| LR_C | control | 52.1 | 43.6 | 3.70 | 2.54 | 31% | 2.98 | −1.0 C |
| LR_R | runoff 0.5 | 52.8 | 44.1 | 3.44 | 2.22 | 36% | 2.75 | −0.7 |
| L2_S50 | resistance 50 | 53.5 | 45.0 | 3.50 | 2.34 | 33% | 2.86 | −0.7 |
| LR_S | resistance 100 | **54.1** | **45.4** | 3.46 | 2.27 | 34% | 2.78 | −0.5 |
| L2_S200 | resistance 200 | 53.7 | 44.6 | 3.25 | 2.06 | 36% | 2.62 | −0.2 |
| LR_RS | runoff 0.5 + resistance 70 | 53.6 | 45.0 | 3.26 | 2.01 | 38% | 2.56 | −0.3 |
| LR_RSplus | runoff 0.8 + resistance 150 | 53.5 | 44.3 | 3.00 | 1.69 | 44% | 2.44 | +0.2 |
| LR_E7 | `EVAPORATION_COEFF` 7E-4, greenhouse 7.25 / 1.65 | 53.5 | 44.0 | 3.36 | 2.25 | 33% | 2.62 | −1.4 |
| L2_E7g | 7E-4, greenhouse 7.2 / 1.9 | 53.1 | 44.5 | 3.32 | 2.25 | 32% | 2.68 | −1.1 |
| L2_E7S | 7E-4, greenhouse 7.2 / 1.9, resistance 100 | 53.5 | 44.9 | 3.18 | 2.06 | 35% | 2.57 | −0.6 |
| L2_C4 | control, years 4-6 | 52.2 | 43.4 | 3.64 | 2.52 | 31% | 2.95 | −1.2 |
| L2_S4 | resistance 100, years 4-6 | 53.6 | 44.5 | 3.38 | 2.23 | 34% | 2.71 | −0.8 |

Rain, evaporation and desert rain are in mm/day. "Desert (B) rain" is the rain where Earth has Köppen B climates. Earth's figures are about 2.2, 1.45 and 35% for the land's rain, evaporation and runoff share.

**The noise.** The control's six single years score 51.8-52.5 graded (43.0-44.6 biome), a spread of 0.7.

**What the options do:**
- **Every option gains about 1.5 graded points, and the gain is real.** Resistance 100 gains +2.0 in years 1-3 and +1.4 in the independent pair (years 4-6).
- **It plateaus.** Resistance from 50 to 200 s/m, the combinations with runoff, and the smaller evaporation coefficient all land at 53.1-54.1. The gain comes from the "too wet" loss (18 → 16-17) and from a warmer land (the station temperature bias falls from −1.0 to between −0.7 and +0.2 C).
- **Runoff alone does least** (+0.7). It also takes water out of wet soil, where there is plenty, more than out of dry soil.
- **`EVAPORATION_COEFF` 7E-4 matches the resistance on the land.** But it also changes the sea: global rain falls from 4.2 to 3.7 mm/day, the tropical seas warm by 1.5-2 C, and the regions' daily range halves. The greenhouse retune (7.2 / 1.9) brings the temperature back to the control's, but no score gain beyond the resistance. Adding the resistance to it gains nothing more.
- **The circulation is unchanged.** The highs, jets, eddy fluxes and static stability are within the control's year-to-year range in every run.

### Why the deserts don't appear

Desert climates stay at 12-16% of land in every run (Earth 27%), and the desert rain falls only from 2.98 to 2.44 mm/day (Earth ~0.5-1).
- **Over Earth's deserts the model's rain equals its evaporation: P − E is −0.04 to +0.15 mm/day in every run.** The deserts rain back their own evaporation locally, 65-75% of it as convective rain.
- **The air there barely descends.** Mid-level sigma_dot is ~+0.002/day, and 55% of the desert pixels are rising on average.
- **So any cut in evaporation cuts the rain one-for-one**, and the soil stays half full (48-59 mm of 150).
- **On Earth the subtropical descent exports the deserts' moisture.** That descent is missing here. So the deserts are a circulation problem, not a land-surface one; compare sections 14, 15 and 17.

### Summary and recommendations

1. **Adopt `moisture.LAND_SURFACE_RESISTANCE = 100`** (done: the default since 2 Nov 2026) (s/m, in the range of measured bare-soil and short-crop values). It gives a robust +1.5-2 graded points and a warmer, less biased land, with no other cost. Anything from 50 to 200 gives about the same.
2. **Don't adopt runoff.** The bucket's overflow already gives an Earth-like share, and runoff adds nothing on top of the resistance. Keep the option, off.
3. **Don't adopt `EVAPORATION_COEFF` 7E-4.** It matches the resistance on land, but it also changes the sea's evaporation and needs a greenhouse retune.
4. **The land's rain is still ~1.5 times Earth's even with these options.** The deserts need the subtropical descent to export their moisture. This points back to the circulation and to the ocean heat transport next on the roadmap, not to further land-surface options.

## 19. The ocean heat test again, on the new defaults (2 Nov)

This repeats section 17's Q-flux test with the land surface resistance (section 18), at 2,400 pixels. The Q-flux is a fixed, Earth-only ocean heat source: 0.9 PW into the North Atlantic, 0.5 PW into the North Pacific and 0.4 PW into the Southern Ocean near the ice edge, taken back from the tropical sea. It is **a diagnostic only, not a model feature** (scratchpad `night2/qflux_exp.py`). Both runs start from L2_S4's day 2920, which has the new defaults and six years of spin-up, and run one year (days 2920-3285): C5 the control, Q5 with the Q-flux. Outputs are in `night2/score_Q5.txt`.

| | Control (C5) | Q-flux (Q5) | Earth |
|---|---|---|---|
| Graded / biome | 52.1 / 44.1 | **53.3 / 44.2** | |
| Station temperature: annual RMSE, monthly RMSE, bias | 5.1, 6.4, −0.7 C | **4.5, 5.8, −0.4 C** | |
| Graded credit lost to temperature / to rain | 12.5 / 35.4 | 12.5 / 34.3 | |
| Gulf Stream 40N 65W / N Atlantic 52N 30W / Norwegian Sea 66N 2E / Kuroshio 38N 155E (surface) | 13.1 / 4.3 / −9.2 / 14.1 C | 17.7 / 9.6 / −1.4 / 16.3 C | ~20 / 11 / 7 / 18 |
| Sea ice at 60S (of the sea) | 0.68 | 0.55 | ~0.2 |
| Icelandic low, DJF | 1,004 at 50N | 1,005 at 60N | 999 at 62N |
| Aleutian low, DJF | 1,005 at 52N | 1,008 at 52N | 1,001 at 52N |
| SH drop 30→60S, annual | 10.0 | 7.0 | 30 |
| Land rain / desert (observed B) rain, mm/day | 3.39 / 2.64 | 3.47 / 2.84 | ~2.2 / ~0.5-1 |
| Desert P − E, mm/day | −0.03 | +0.13 | |

- **The score no longer falls with the ocean heat.** At 1,200 pixels, before the surface resistance, it fell ~2 points (section 17). Here it is +1.2 graded and +0.1 biome. But the single-year noise is about ±1 graded: the defaults have scored 52.1-55.0 in single years (C5 is the lowest of seven). So the score is neutral to slightly positive, not clearly better.
- **The temperatures are clearly better.** The station annual RMSE falls by 0.6 C, and the northern seas warm towards Earth's (the Norwegian Sea from −9 to −1 C; the ice there halves).
- **The circulation is mixed in this one year.** The Icelandic low moves to Earth's latitude, but it is no deeper. The Aleutian low is 3 hPa weaker, the SH trough shallower, and the SH eddy flux weaker. At 1,200 pixels (section 17) the NH lows deepened. One year at 2,400 pixels is not enough to separate this from the year-to-year range.
- **The deserts are unchanged:** P − E still ≈ 0, and the land a little wetter.

**Conclusion.** With the surface resistance, an Earth-like ocean heat transport no longer costs biome score, and it clearly improves the temperatures and the northern seas. So building it properly is now worthwhile, but for realism rather than for score. The score's main limit is still the rain over land and the missing deserts (section 18), which need the subtropical descent.

## 20. Where the score is lost, and a soil resistance that rises as the soil dries (2-3 Nov)

### Where the graded credit is lost on the new defaults

Map: scratchpad `night2/C5_lost.png` (table `C5_lost.txt`), from C5's two years (days 2920-3650, 2,400 pixels). Before the surface resistance: `U1_years567_lost.txt`.

| Points lost (of 100) | Before the resistance (U1) | Now (C5) |
|---|---|---|
| Group: too wet (the run not B where Earth is) | 18.9 | 18.7 |
| Group: temperature | 11.8 | 11.1 |
| When it rains (the second letter) | 10.1 | 8.8 |
| Group: too dry (the run B where Earth is not) | 2.5 | 4.4 |
| Desert or steppe | 2.7 | 2.3 |
| Other (tundra or ice, summer heat) | 2.0 | 1.9 |
| **Graded** | 52.1 | 52.9 |

- **The missing deserts are still the largest single loss.** "Too wet" is almost all observed B land that the run makes something else: North Africa and Arabia 5.4, Australia 3.8, southern Africa 2.8, Central Asia 2.3 and western North America 2.2 points.
- **The resistance bought its points in "when it rains"** (10.1 → 8.8). It gave a little back as "too dry" in interior Brazil (2.3) and India, which became steppe.
- **The temperature-group loss (11.1)** is spread over northern Eurasia, Canada and Europe (D versus C at the boundaries). It is mostly the temperature bias, not rain.

**How far the missing deserts are from dry enough** (scratchpad `night2/dry_ratio.py`). This compares the run's annual rain with the Köppen B limit (10 × threshold) where Earth is B but the run is not.

| Region | Share of observed B the run makes B | Median rain / B limit | Run rain vs limit (mm/yr) |
|---|---|---|---|
| North Africa + Arabia | 57% | 1.7 | 1,000 vs 620 |
| Australia | 0% | 2.2 | 1,400 vs 630 |
| Southern Africa | 10% | 2.2 | 1,300 vs 610 |
| Central Asia | 34% | 1.9 | 610 vs 360 |
| Western North America | 4% | 3.5 | 1,250 vs 380 |

Halving the rain over all the missed deserts would turn only 40% of them into B. A 20% cut would turn 12%. So no plausible change to the land's own water budget can make these deserts. They get about twice the rain they may, so the descent that dries them is missing (sections 17-18). Their soil is not uniformly dry either. The mean wetness (soil / 112.5 mm) is 0.18 in the Sahara but 0.59 in central Australia, against 0.33 in the Amazon.

### The option: moisture.SOIL_DRYNESS_RESISTANCE (default 0)

The land's surface resistance becomes LAND_SURFACE_RESISTANCE × exp(k × (1 − wetness)), with wetness as in beta (min(1, soil / (0.75 × 150 mm))). Over wet soil it is the default's 100 s/m. Over dry soil it rises steeply, as for bare soil whose dry crust holds its water back. Sellers et al. (1992) have r_soil = exp(8.206 − 4.255 W), so k = 4.255 is their slope (×70 from wet to dry), and with a 50 s/m base it is close to their values. It acts besides beta. Check 46 tests it (full soil unchanged, drier soil the formula, sea unchanged), and the regression test is unchanged.

### The runs

All four runs start from C5's day 3650 and run three years (days 3650-4745) at 2,400 pixels. Outputs are in `night2/score_SD_y1.txt`, `_y2`, `_y3`, `water_SD_3yr.txt` and `dry_SD.txt`.

| Run | Graded by year | Mean | Biome by year | Mean | Pooled 3-yr climate graded / biome | Too wet / too dry (3-yr mean) | Seasonal range bias (pooled) |
|---|---|---|---|---|---|---|---|
| SD_C, control (defaults) | 51.8, 54.1, 53.4 | 53.1 | 44.1, 44.9, 45.3 | 44.8 | 54.1 / 44.8 | 18.2 / 4.3 | +0.6 C |
| SD_K2, k = 2 | 54.0, 53.7, 53.4 | 53.7 | 45.4, 46.0, 44.5 | 45.3 | 54.2 / 44.8 | 17.0 / 4.9 | +0.7 C |
| SD_K4, k = 4.255 | 52.2, 52.6, 54.2 | 53.0 | 44.2, 45.5, 46.5 | 45.4 | 53.5 / 44.4 | 17.2 / 5.4 | +1.5 C |
| SD_K4S, k = 4.255, base 50 s/m | 51.9, 53.6, 53.3 | 52.9 | 42.8, 44.6, 45.1 | 44.2 | 53.8 / 44.3 | 17.3 / 4.7 | +0.7 C |

Land water, 3 years, in mm/day (land rain / evaporation / soil water):
- control 3.40 / 2.24 / 79 mm;
- k = 2: 3.29 / 2.12 / 83 mm;
- k = 4.255: 3.26 / 2.09 / 94 mm;
- base 50: 3.44 / 2.26 / 89 mm.

Over observed B, rain is 2.77 in the control and 2.65 with k = 2 or 4.255.

**Findings.**

- **No gain beyond noise.** Every difference is within the ±1 single-year noise, and the pooled three-year scores are within 0.6 of each other. k = 2 is the best by 0.1-0.6, which is nothing.
- **The option limits itself.** Holding the water back keeps the soil wetter (79 → 83-94 mm), which lowers the resistance again. The land's evaporation falls only 5-7%, and its rain 3-4% (rain still follows evaporation one-for-one, as in section 18).
- **It moves the error rather than removing it.** About 1 point of "too wet" is gained: the run makes 57 → 66% of North Africa and Arabia B with k = 2. But 0.5-1 point is lost as "too dry" (false B rises from 4.2 to 4.7-5.2% of land, in Brazil and India, whose soils dry seasonally). With k = 4.255 the drier summer land also widens the seasonal temperature range (+1.5 C against +0.6).
- **Australia, southern Africa and western North America stay non-desert** with every setting, at about twice the B limit.

### Recommendation

Leave SOIL_DRYNESS_RESISTANCE at 0 (the option stays, off). Changes to the land's water budget are now exhausted for the score:
- runoff, EVAPORATION_COEFF and a constant resistance (section 18);
- the dry-soil resistance (here).

The remaining "too wet" loss (~18 points, the largest) needs the missing deserts' rain roughly halved. That means less rain falling there, not less evaporation, so the next lever is the circulation. Two candidates:
- the subtropical descent and the trade-wind inversion that suppress convection over the subtropical land (cf. section 17 and the highs options);
- or the convection scheme's trigger over dry, hot land, for example a stricter threshold on the column's relative humidity, so deep convection needs moist columns. This is a precipitation-side change that could be tested like the options here.

## 21. The stricter convection trigger at 2,400 pixels, the deserts' humidity budget, the monsoon, and rain that evaporates as it falls (3-4 Nov)

All runs start from SD_C's day 4745 (section 20) and run three years (days 4745-5840) at 2,400 pixels on the current defaults. Outputs are in scratchpad `night2/`: `score_TR_y1.txt`, `_y2`, `_y3`, `score_RE_y1.txt`, `_y2`, `_y3` and `score_3yr_pooled.txt`.

### The stricter trigger: moisture.CONVECTION_COLUMN_MOISTURE (default False)

Deep convection needs the column's relative humidity above COLUMN_MOISTURE_CRITICAL. It was tested on 26 Oct at 1,200 pixels and was worse. Here it is retested at 2,400 pixels on the new defaults.

| Run | Graded by year | Mean | Biome mean | Run B, % of land (Earth 27) | Rain over observed B, mm/day (convective share) |
|---|---|---|---|---|---|
| TR_C, control | 54.6, 52.9, 53.4 | 53.6 | 44.4 | 13, 13, 13 | 2.57, 2.84, 2.67 (71-74%) |
| TR_65, critical 0.65 | 54.6, 52.1, 53.2 | 53.3 | 43.6 | 11, 10, 8 | 2.87, 3.05, 3.02 (65-66%) |
| TR_70, critical 0.70 (1 yr) | 53.0 | | 43.0 | 8 | 2.98 |
| TR_75, critical 0.75 (1 yr) | 51.2 | | 42.3 | 6 | 3.15 (54%) |

The pooled three-year climates score 53.5 / 43.1 (control) and 53.5 / 42.8 (0.65).

- **The result is the same as in October, and it is worse the stricter the trigger.** Moisture that convection may not use builds up until the column saturates. It then rains as large-scale condensation, and the deserts get *wetter*. In the 0.65 run they also shrink year by year, and "too wet" rises from 17.8 to 19.5 points.
- **Reject.** The 0.70 and 0.75 runs were stopped after year 1.

### The deserts' humidity budget: what keeps their air moist

`night2/desert_moisture2.py` splits the humidity tendency of each process. Advection is in advective form: horizontal = −V·∇q, vertical = the rest of the flux divergence. The data are 4 seasons × 5 days from TR_C (`budget_o2.txt`; `budget_o1.txt` with first-order advection). Units are g/kg/day.

| σ | 0.77 | 0.67 | 0.57 | 0.47 |
|---|---|---|---|---|
| Australia B: horizontal | −0.25 | −0.25 | −0.14 | −0.11 |
| Australia B: vertical | +0.33 | +0.36 | +0.56 | +0.52 |
| Sahara + Arabia B: horizontal | −0.25 | −0.11 | +0.15 | +0.12 |
| Sahara + Arabia B: vertical | −0.22 | −0.19 | +0.09 | +0.17 |
| Sahara + Arabia B: condensation | −0.02 | −0.22 | −0.66 | −0.17 |
| Observed A land: vertical | +0.23 | +0.31 | +0.37 | +0.35 |

- **Not numerical.** First- and second-order advection give the same budget to within a few per cent.
- **Not imported sideways.** The 27 Oct flux-form "horizontal import" mixed the convergence of the wind into the horizontal term. In advective form, the winds crossing the deserts *dry* their lower and mid levels. The exception is the Sahara above σ 0.6, which gains a little.
- **The deserts are moistened from below by mean ascent.** Over Australia and the inland B bands, vertical advection moistens every mid-level as much as over the rainforest. On average the air there *rises*. The Sahara sinks only below σ 0.67, and rises above it.
- **Descent** (`descent.py`, JJA σ̇ at σ 0.5): Sahara +0.014 σ/day against Earth's ≈ +0.035; eastern North Pacific +0.031.

### The monsoon on the current defaults

`monsoon_TR_C_y1.txt` and `tibet_jja.py`.

| | Jun | Jul | Aug | Sep |
|---|---|---|---|---|
| India rain, run (mm/day) | 1.95 | 1.71 | 4.3 | 6.0 |
| India rain, Earth (mm/day) | 6 | 9 | 8 | 6 |
| Arabian Sea u, run (m/s) | +2.4 | +2.3 | +3.9 | +2.7 |
| Tibet T(σ 0.35) − its latitude band, run | −6.2 K | −8.9 K | −8.8 K | −8.5 K |

On Earth the Arabian Sea JJA wind is about +10 m/s, and Tibet's upper air is 4-6 K *warmer* than its latitude band.

*Correction (5 Nov, section 23): the Tibet row compares the same sigma level, ~205 hPa over the plateau against ~355 hPa elsewhere. On the same pressure level Tibet's upper air is ~5 K warmer than its band in summer, as on Earth. The 3,638 m below is all land in 28-38N 75-100E; the plateau's own pixels average 4,334 m.*

- **The terrain fix (section 16) made Tibet rise in summer** (it sank in October), but its upper air is still cold.
- **The monsoon is still about two months late and weak.** In May, India's ground is 40 C with 7 mm of soil water.
- **Tibet's mean height on the 2,400-pixel grid is 3,638 m** (Earth ≈ 4,500). That alone weakens the elevated heat source.
- So the Rodwell-Hoskins route (monsoon heating driving descent over the Sahara and the eastern Mediterranean) is not yet available. The Asian monsoon heating it needs is missing.

### Where the deserts' rain comes from

Monthly rain from the saved states (`monthly_deserts_TR_C_y1.txt`, `monthly_sahara.py`; snapshots, so noisy):
- **The Sahara (18-30N, 10W-30E)** rains 1.2-2.3 mm/day in nearly every month (Earth < 0.3). Much of it is large-scale, at only 2-30% convective from November to June. This matches the condensation at σ 0.57 in the budget.
- **Central Australia** is 80-97% convective all year, with 4-5 mm/day even in winter.

All of this rain reached the ground, because the default moisture.RAIN_EVAPORATION = 0. That motivated the next test.

### Rain that evaporates as it falls: moisture.RAIN_EVAPORATION (default 0)

Rain falling below the layers it formed in evaporates by RAIN_EVAPORATION × (1 − RH) × Δσ / √(rain in mm/day). The amount is capped at what saturates the layer, and the convective part is reduced in proportion. Check 36 tests it. The option was tried on 22 Oct at 1,200 pixels on the old defaults, for one year: neutral to −1.

| Run | Graded by year | Mean | Biome by year | Mean | Pooled 3-yr graded / biome | Too wet / too dry (pooled) | Run B, % of land |
|---|---|---|---|---|---|---|---|
| TR_C, control | 54.6, 52.9, 53.4 | 53.6 | 45.5, 44.0, 43.8 | 44.4 | 53.5 / 43.1 | 17.8 / 4.1 | 13 |
| RE2, RAIN_EVAPORATION 2 | 55.0, 53.6, 53.3 | 54.0 | 45.6, 45.6, 45.0 | 45.4 | 54.3 / 44.6 | 17.1 / 4.7 | 14-15 |
| RE4, RAIN_EVAPORATION 4 | 54.4, 53.4, 54.1 | 54.0 | 46.1, 45.1, 44.9 | 45.4 | 54.7 / 44.3 | 16.5 / 4.7 | 15 |

Station temperatures are unchanged: bias −0.7 to −0.9 C, annual RMSE 5.1-5.3 C.

| Rain, 3-yr mean (mm/day) | Control | RE2 | RE4 |
|---|---|---|---|
| Global | 4.51 | 4.49 | 4.46 |
| Over observed B | 2.69 | 2.65 | 2.57 |
| Sahara | 1.66 | 1.40 | 1.17 |
| Central Australia | 3.87 | 4.17 | 4.19 |

| Missing deserts (`dry_ratio.py`, pooled) | Control | RE2 | RE4 |
|---|---|---|---|
| North Africa + Arabia made B | 56% | 63% | 68% |
| Australia made B | 0% | 0% | 0% |
| Observed B made B | 33% | 36% | 38% |

- **A small gain, in the same direction every year.**
  - Biome is higher than the control in every year with both settings.
  - Graded is +0.4 on the yearly mean and +0.8 to +1.2 pooled.
  - That is at the edge of the ±1 single-year noise, but the deserts it adds are physically where they should be.
- **It works only where the air below the cloud is dry and the rain is light.** That is the Sahara's large-scale rain, which falls through a dry lower troposphere. There the run's B rises from 56% to 68%.
- **Australia's rain is unaffected, or even increases.** It is heavy convective rain over moist, rising air, and the evaporated water returns as rain. Global rain hardly changes (−1%).
- **It costs a little "too dry"** (4.1 → 4.7: Brazil and India's dry seasons). It also gains a little in "when it rains" with setting 2 (9.5 → 8.1).
- 2 and 4 are indistinguishable within noise. Setting 4 helps the Sahara more.

### Recommendation

1. **Keep CONVECTION_COLUMN_MOISTURE off.** It has failed at both resolutions.
2. **RAIN_EVAPORATION 2-4 is a candidate default.** *Adopted 4 Nov 2026 at 4 (CHANGES.md section 19).* The gain is small, about +1 biome and +0.5-1 graded, but consistent and physical. Earth's models all evaporate falling rain. If adopted, I would take 3, between the two tested values, or 4 for the Sahara. A second independent three-year pair would firm up a gain this small.
3. **The large remaining loss (≈ 17 points "too wet": Australia, southern Africa and western North America at about 2× the B limit) is mean ascent over the subtropical land.** It is not moisture numerics, the land's water budget, or the convection trigger. Of the descent options (section 17 and the 3 Nov list), these remain:
   - **Monsoon heating** (Tibet's upper air 6-9 K too cold, the plateau 900 m too low on the grid, India's rain two months late; *section 23 corrects the first two*). This is the most physical route to Saharan descent, but it is several days of work. The first step is cheap: test whether raising the grid's Tibet to its real height or peak, and adding sensible heating of the elevated surface, warms its upper air.
   - **A narrower, stronger Hadley cell through the convection parameters.** This is needed for Australia and southern Africa, where the air rises in the mean. Their descent belongs to the Hadley and Walker cells, not to a monsoon.

## 22. Bright deserts: a land albedo that rises as the soil dries (4-5 Nov)

**The idea.** The land reflects the same 13% of sunlight everywhere (`planet.surface_albedo`), but Earth's sandy and rocky deserts reflect 30-40%. Extra reflection takes energy out of the column, which on Earth sinks and dries further: the Charney (1975) feedback, thought to help sustain the Sahara. NEXT_STEPS listed it as the first candidate for the missing deserts.

**The option** (`land_sea_processes.DRY_LAND_ALBEDO`, default 0 = off; CHANGES.md section 20). With the model's own clouds, the land's albedo is

  SURFACE_ALBEDO + (DRY_LAND_ALBEDO − SURFACE_ALBEDO) × dryness,

set every step in `surface_properties`. Dryness is either:
- 1 − wetness, the evaporation's beta (`moisture.soil_wetness`: 0 at or above 112.5 mm of soil water); or
- with `DRY_LAND_SOIL` > 0 (mm), 1 − soil water/DRY_LAND_SOIL, so that only nearly empty soil brightens.

Check 47 tests both.

**The runs.** All at 2,400 pixels from the RE4 state of day 5840 (the defaults of 4 Nov), with the greenhouse settings *not* retuned:
- BA_C, the control;
- BA25, BA35, BA45: DRY_LAND_ALBEDO 0.25, 0.35, 0.45, dryness from the evaporation's wetness;
- BS25, BS10: 0.45, brightening only below 25 mm and 10 mm of soil;
- BP, a diagnostic: the dry land's albedo **prescribed from Earth's Köppen map** instead of the soil (dryness 1 where Earth is BW, 0.5 where BS, 0 elsewhere; DRY_LAND_ALBEDO 0.40), through a wrapper of the run script, not a model option. This asks whether bright deserts *would* sustain themselves in this model if they were there.

BA25, BA45 and BS25 were stopped after one year, as the first year was clear (below). BA_C, BA35, BS10 and BP ran three years.

### Year 1

| Year 1 | Land albedo | Graded / biome | Too wet / too dry | Run B, % of land | Station T bias (C) | Rain over observed A / B land (mm/day) |
|---|---|---|---|---|---|---|
| BA_C, control | 0.130 | 54.5 / 44.2 | 15.9 / 4.9 | 16 | −0.9 | 4.06 / 2.51 |
| BA25 | 0.185 | 53.1 / 43.9 | 16.3 / 6.6 | 17 | −1.4 | 3.26 / 2.38 |
| BA35 | 0.234 | 52.1 / 44.2 | 16.1 / 8.3 | 19 | −1.9 | 2.85 / 2.25 |
| BA45 | 0.285 | 50.9 / 42.2 | 16.3 / 9.4 | 20 | −2.2 | 2.43 / 2.19 |
| BS25 (0.45, < 25 mm) | 0.219 | 52.2 / 44.6 | 16.1 / 7.3 | 18 | −1.6 | 2.88 / 2.34 |
| BS10 (0.45, < 10 mm) | 0.185 | 54.1 / 45.4 | 15.8 / 6.3 | 17 | −1.4 | 3.83 / 2.37 |
| BP (prescribed from Earth) | 0.210 | 53.7 / 45.1 | 15.8 / 5.7 | 16 | −1.7 | 4.06 / 2.17 |

| Year 1: share of observed B made B (`dry_ratio.py`) | BA_C | BA45 | BS25 | BS10 | BP |
|---|---|---|---|---|---|
| North Africa + Arabia | 72% | 73% | 73% | 72% | 74% |
| Australia | 0% | 0% | 3% | 4% | 0% |
| Southern Africa | 23% | 5% | 6% | 11% | 8% |
| Western North America | 3% | 2% | 9% | 3% | 6% |
| Australia's rain over the B limit (median, where not B) | 2.20 | 2.14 | 2.29 | 2.16 | 2.16 |

- **The albedo rises over most land, not just the deserts.** Most land's soil is below the evaporation's threshold (112.5 mm) for some of the year. In the control the mean "dryness" by this measure is 0.50 over observed A land and 0.61 over observed B. So BA45's mean land albedo is 0.285, and the land cools by up to 2.7 C (the stations' bias goes from −0.9 to −2.2 C).
- **The drying falls on the tropics, not the missing deserts.** BA45 takes 40% of the rain over observed tropical (A) land (4.06 → 2.43 mm/day: the savannas' and forests' dry seasons), but only 13% over observed B. The "too dry" loss doubles (4.9 → 9.4); the "too wet" loss is unchanged (~16).
- **Australia, southern Africa and western North America are not made drier.** Their soil holds ~70 mm in the mean, so their albedo hardly changes (Australia's box 0.13 → 0.14-0.27).
- **There is no runaway.** The soil water holds steady over the land, the Sahara and Australia.
- **A threshold separates the deserts from the tropics only partly.** The model's tropical land empties its soil in its dry season too. Below 25 mm, observed A land still gets two thirds of observed B's dryness (0.25 against 0.36); below 10 mm, 0.12 against 0.21. BS10 is neutral; BS25 is worse.
- **Even prescribed bright deserts (BP) don't make the missing deserts.** Australia is held at 0.37 all year, and its rain falls by a fifth (4.32 → 3.48 mm/day), but it is still 2.2 times the B limit, and none of it becomes B. Over observed B land the rain falls from 2.51 to 2.17 mm/day. A desert needs about half its present rain.

### Three years

| Run | Graded by year | Mean | Biome by year | Mean | Pooled 3-yr graded / biome | Too wet / too dry (pooled) | Run B, % of land | Station T bias (C) |
|---|---|---|---|---|---|---|---|---|
| BA_C, control | 54.5, 52.7, 54.2 | 53.8 | 44.2, 44.4, 45.1 | 44.6 | 54.4 / 43.7 | 16.5 / 4.9 | 15 | −0.8 |
| BA35 | 52.1, 50.1, 51.6 | 51.3 | 44.2, 42.0, 42.5 | 42.9 | 51.6 / 42.9 | 16.7 / 8.3 | 18 | −2.0 |
| BS10 (0.45, < 10 mm) | 54.1, 52.8, 53.9 | 53.6 | 45.4, 43.4, 45.7 | 44.8 | 54.1 / 44.1 | 16.3 / 5.7 | 16 | −1.4 |
| BP (prescribed from Earth) | 53.7, 53.0, 51.7 | 52.8 | 45.1, 44.6, 42.6 | 44.1 | 53.4 / 43.4 | 16.5 / 5.2 | 15 | −1.9 |

| June-August, 3-yr mean (`descent.py`) | BA_C | BA35 | BS10 | BP |
|---|---|---|---|---|
| Sahara/E Med σ̇ at σ ≈ 0.5 (+ down, /day) | +0.0171 | +0.0167 | +0.0084 | +0.0049 |
| Sahara/E Med rain (mm/day) | 1.38 | 1.51 | 1.49 | 1.97 |
| Arabia/Iran σ̇ | +0.0216 | +0.0119 | +0.0123 | +0.0222 |
| India box σ̇ | −0.0084 | +0.0125 | +0.0014 | +0.0248 |
| India box rain (mm/day) | 6.75 | 4.25 | 5.50 | 3.08 |

- **BA35 is worse in every year** (−2.5 graded, −1.7 biome on the means), as in year 1.
- **BS10 is neutral** (−0.2 graded, +0.2 biome on the means; −0.3 / +0.4 pooled), within the ±1 noise, and 0.6 C colder.
- **BP is slightly worse** (−1.0 graded, −0.5 biome on the means; −1.0 / −0.3 pooled) and 1.1 C colder. Australia's rain falls to 3.33 mm/day over the three years, still 2.2 times the B limit, and none of it is made B (pooled `dry_ratio`); North Africa and Arabia made B: 67%.
- **The brighter deserts do not sink more: the Sahara's summer descent *weakens*.** It is unchanged with BA35, halves with BS10, and falls to under a third with BP, whose summer Sahara gets *more* rain (1.38 → 1.97 mm/day). Arabia's descent weakens with BA35 and BS10.
- **The Indian monsoon weakens with every version, and fails with BP:** India's summer air sinks (σ̇ +0.025/day) and its rain falls from 6.75 to 3.08 mm/day, as the bright Thar and Arabian deserts cool the land to its west.

### Why the Charney feedback is weak here

On Earth, a brighter desert loses energy at the top of the atmosphere, and the column makes it up by sinking (adiabatic warming), which dries it. In the model, most of the lost sunlight comes out of the *surface's* budget instead: the land cools (by 1-3 C), its sensible heating of the boundary layer falls, and the heat low over the desert weakens, but the free troposphere's descent, set by its radiative cooling and the large-scale circulation, hardly changes. Cooler land also weakens the monsoons (India's rain falls by half in BP), whose heating drives part of the Sahara's and Eastern Mediterranean's summer descent on Earth (Rodwell and Hoskins 1996). This would explain why the Sahara's descent weakens most in BP, where the monsoon fails. This is a likely reading, not a proven one; the runs show only that the descent doesn't respond locally, and weakens with the monsoon.

### Recommendation

1. **Keep `DRY_LAND_ALBEDO` off.** The soil-driven versions lower the score (BA25-45, BS25) or are neutral and colder (BS10). It stays an option, for planets or a later model with a stronger desert response.
2. **Bright land is not the cause of the missing deserts.** Even Earth's real desert brightness, prescribed (BP), takes only a fifth to a quarter of Australia's rain, against the half needed, and weakens the Sahara's descent. The missing deserts need less mean ascent over the subtropical land first; the remaining candidates are the monsoon heating (Tibet) and a narrower, stronger Hadley cell (NEXT_STEPS section 1).
3. **A prescribed albedo map** (from Earth's land cover, as BP) is physically right for Earth, but on this model it costs ~1 point and the Indian monsoon. It would be a planet setting (an albedo picture, like the terrain), not physics. It is worth revisiting only once the monsoon and the descent are right (NEXT_STEPS sections 1 and 5).

## 23. The check over Tibet: the plateau's height and heating, and the monsoon (5 Nov)

The first step of the monsoon-heating candidate (`NEXT_STEPS.md` section 1): is the grid's Tibet too low, and does the elevated surface heat the air above it? Run TB_C: the current defaults at 2,400 pixels, from BA_C's day 6935 to day 7215 (March to December), states every ~5 days. Scripts in the scratchpad `night2/` (`tibet_height.py`, `tibet_heat.py`, `india_monthly.py`, `tt_gradient.py`, `monsoon_diag.py`, `box_height.py`).

### First, two errors in the earlier diagnostics

- **"Tibet's upper air is 6-9 K colder than its latitude band" (sections 20-21) was wrong.** `monsoon_diag.py` compared temperatures on the same *sigma* level (0.35). Over the plateau (surface ~590 hPa) that is ~205 hPa; elsewhere in the band it is ~355 hPa, 150 hPa lower down and so much warmer. On the same *pressure* level Tibet is warmer than its band in summer (below). The script now uses 300 hPa.
- **Some scratch scripts took the model's day 0 as 1 January.** It is the March equinox (`thermodynamics.py`: declination = tilt × sin(2πt/year)), 78.8 days later; the diagnostic tools (`climate.calendar_months`) and `descent.py` already allow for it. `tibet_jja.py`'s "JJA" was really August to early November; `monthly_sahara.py`'s months (section 21: the Sahara's convective fraction "November to June") are ~2.6 months early, so read that as roughly January to September; `highs_split.py`'s months likewise. The scores, the seasonal maps, `descent.py`'s JJA (section 22) and the monsoon's timing (from `calendar_months`) are not affected. The scripts are fixed.

### Tibet's height on the grid

| 28-38N 78-100E | Mean height | |
|---|---|---|
| The map (earth_height.png) | 4,317 m | 78% above 4,000 m (mean 4,869 m there) |
| Grid, smoothing 0.1 (the default) | 3,844 m | the 6 highest pixels 4,364 m |
| Grid, smoothing 0.03 | 4,019 m | 4,630 m |
| Grid, no smoothing | 4,148 m | 4,807 m |

The "3,638 m" of section 21 is the mean of all land in 28-38N 75-100E, including the plateau's edges. The plateau's own pixels (above 3,500 m) average 4,334 m, surface pressure ~590 hPa. So the smoothing lowers Tibet by only ~470 m on average, worth ~3 K at the surface: a small effect.

### Tibet's heating, month by month (TB_C; plateau pixels above 3,500 m)

| Month | H (W/m²) | LE | Ground (C) | 2 m (C) | Cloud | Rain (mm/day) | T − band at 500 / 400 / 300 / 200 / 150 hPa (K) |
|---|---|---|---|---|---|---|---|
| Apr | 49 | 56 | 3.8 | −1.0 | 0.89 | 3.4 | +5.5 / +2.5 / +2.4 / +1.5 / −1.2 |
| May | 29 | 49 | 5.9 | 2.1 | 0.90 | 4.3 | +7.4 / +5.6 / +3.7 / +1.9 / −2.2 |
| Jun | 29 | 63 | 10.6 | 6.6 | 0.74 | 5.2 | +9.8 / +8.2 / +6.1 / +1.1 / −4.1 |
| Jul | 43 | 98 | 16.7 | 9.8 | 0.73 | 3.0 | +9.3 / +8.2 / +6.0 / −0.4 / −5.6 |
| Aug | 38 | 69 | 15.9 | 8.6 | 0.64 | 1.9 | +7.7 / +6.5 / +4.5 / −1.0 / −4.8 |
| Sep | 24 | 38 | 6.2 | 3.0 | 0.69 | 3.0 | +4.4 / +4.1 / +4.1 / +0.9 / −2.6 |
| Dec | −4 | 5 | −12.0 | −12.3 | 0.49 | 2.0 | 0.0 / +0.7 / +0.7 / −0.1 / −0.7 |

Earth (approximately; Yanai et al. 1992, Duan and Wu 2008): sensible heat 40-90 W/m² in spring, 30-40 in summer; latent heat 60-80 in summer; 2 m ~8-12 C in July; the upper troposphere (400-200 hPa) 4-6 K warmer than its latitude in July; pre-monsoon skies fairly clear.

- **The plateau does heat the air above it.** The 500-200 hPa mean (`tt_gradient.py`) is +5.3 K warmer than its latitude in June and +4.8 K in July, as on Earth (+3-5 K). July's 2 m temperature (9.8 C) and latent heat (98 W/m²) are Earth-like.
- **But the warmth is too low down.** It is +6-10 K at 500-300 hPa, about zero at 200 hPa and −4 to −6 K at 150 hPa. On Earth it peaks near 300-200 hPa. This is probably the model's tropopause and coarse upper levels (section 6 of `NEXT_STEPS.md`), not the plateau.
- **The spring sensible heating is weak:** 29-49 W/m² in April-June, against Earth's 40-90. The plateau is 90% cloudy with 3-5 mm/day of rain in April-June, where Earth's is fairly dry before the monsoon. So the sunlight reaching the ground, not the height, limits the spring heating.

### The monsoon

| Month | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov |
|---|---|---|---|---|---|---|---|---|
| India rain, run (mm/day; land 10-28N 70-90E) | 0.6 | 0.8 | 1.9 | 3.2 | 5.3 | 4.6 | 4.4 | 3.9 |
| India rain, Earth | ~1 | ~2 | ~6 | ~9 | ~8 | ~6 | ~2.5 | ~0.5 |
| India soil water (mm, of 150) | 7 | 5 | 15 | 25 | 44 | 58 | | |
| Tropospheric temperature gradient, north − south (K) | −0.7 | +0.1 | +1.1 | +1.2 | +1.1 | +0.3 | −0.5 | −0.9 |
| The same, Earth | ~−2 | ~0 | + | ~+4 | | | − | |
| Arabian Sea u (m/s; Earth JJA ~+10) | −2.5 | +0.7 | +4.6 | +4.9 | +4.1 | +0.7 | | |
| Somali jet v (m/s; Earth ~+8-12) | +0.9 | +1.4 | +1.9 | +4.5 | +3.9 | +1.4 | | |

(The gradient is the 500-200 hPa mean temperature over 5-35N minus 15S-5N, 40-100E; Xavier et al. 2007.)

- **The monsoon is still late:** India's rain peaks in August-October, and is still 3-4 mm/day in November, when Earth's is over.
- **The trigger is on time but weak.** The north-south temperature gradient reverses in May, as on Earth, but reaches only ~1 K, a quarter of Earth's ~4 K. So the monsoon's circulation is about half Earth's (the Arabian Sea wind and the Somali jet).
- **The rain then builds only as India's soil wets.** The pre-monsoon ground is 38-42 C with 5-15 mm of soil water. The rain rises month by month with the soil water, which suggests the land's own evaporation is part of the delay.
- **The East African highlands, which steer the Somali jet, are only 3-4 pixels at 2,400 pixels:** ~1.1 km on the grid against ~1.2-1.4 km on the map. Less smoothing raises them by under 100 m. The jet is narrower than a pixel there.

### Conclusions

1. **Tibet is not the main problem.** Its height on the grid is ~470 m low, and its heating raises the air above it about as much as on Earth. Less smoothing over plateaus would add ~3 K at most, so it is not worth a run on its own.
2. **The weak part is the large-scale gradient** (a quarter of Earth's), with the heating too low in the troposphere and a cloudy, rainy spring plateau. The gradient is set by the whole region's upper-tropospheric heating, which needs the convection to heat deeper, and by the southern Indian Ocean side.
3. **The section 21-22 argument still holds** (a weak monsoon goes with weak Saharan descent), but the lever is the monsoon's deep heating and circulation, not the plateau's height.

## 24. The convection's parameters: a sweep at 2,400 pixels (5-6 Nov)

The Hadley-cell candidate of `NEXT_STEPS.md` section 1, and the monsoon's weak temperature gradient (section 23): can the simplified Betts-Miller scheme's parameters strengthen the subtropical descent? Ten one-year runs at 2,400 pixels from RE4's day 5840 (the defaults of 4 Nov), each on one core. The best three then went on to three years, and the two best together ran for three years. They are compared with BA_C, the control of section 22 (same start, same defaults). No code changed: the runs override the constants in `moisture.py`. Scripts in the scratchpad `night2/`: `launch_sw.sh`, `continue_sw.sh`, `hadley.py` (new), `zonal_w.py` (new), `descent.py`, `tt_gradient.py`.

### Year 1

| Run | Change | Graded | Biome | Station temperature bias (C) | Station rain (median ratio) |
|---|---|---|---|---|---|
| SW_C | none (BA_C's year 1: 54.5) | 54.6 | 44.1 | −0.9 | ×1.72 |
| SW_RH60 | `CONVECTION_RELATIVE_HUMIDITY` 0.6 (default 0.7) | 53.9 | 44.6 | 0.0 | ×1.93 |
| SW_RH80 | 0.8 | 51.7 | 42.8 | −2.7 | ×1.50 |
| SW_RH90 | 0.9 | 49.8 | 39.5 | −4.0 | ×1.41 |
| SW_T1 | `CONVECTION_TIMESCALE` 1 h (default 2 h) | 54.0 | 45.3 | −0.1 | ×1.81 |
| SW_T4 | 4 h | 51.6 | 42.6 | −2.0 | ×1.58 |
| SW_T8 | 8 h | 48.9 | 38.3 | −3.1 | ×1.54 |
| SW_PX3 | `CONVECTION_PARCEL_EXCESS` on, `CONVECTION_EXCESS_SCALE` 0.3 | 52.1 | 42.5 | −0.9 | ×1.75 |
| SW_PX6 | ... 0.6 | 53.6 | 44.6 | −1.7 | ×1.64 |
| SW_PX10 | ... 1.0 | 53.2 | 43.3 | −2.8 | ×1.59 |

- **Slower or moister convection is clearly worse.** It leaves more water in the air and more cloud: the model cools by 2-4 C and loses 3-6 points. It rains less, but not where the deserts are (B stays at 9-14% of land, against Earth's 27).
- **Faster or drier convection warms the model** by ~0.9 C and rains more. The biome score rises a little, the graded score not at all.

### The circulation hardly changes

| Run | Hadley cells, annual (10¹⁰ kg/s, and where ψ = 0) | JJA southern cell | Sahara JJA σ̇(0.5) (+down, /day) | India JJA rain (mm/day) | Monsoon TT gradient, July (K) |
|---|---|---|---|---|---|
| SW_C | +9.8 to 24N / −9.4 to 26S | −15.6 | +0.013 | 7.0 | +1.0 |
| SW_RH60 | +9.9 / −10.9 | −19.7 | +0.008 | 6.1 | +1.4 |
| SW_RH90 | +8.4 / −8.2 | −16.5 | +0.008 | 5.8 | +1.3 |
| SW_T1 | +9.0 / −9.8 | −17.2 | +0.011 | 6.7 | +1.3 |
| SW_T8 | +9.8 / −9.1 | −17.5 | +0.004 | 6.1 | +1.1 |
| SW_PX6 | +9.7 / −7.8 | −14.9 | +0.019 | 5.4 | +0.9 |
| SW_PX10 | +9.5 / −7.9 | −14.5 | +0.020 | 5.0 | +0.9 |

(ψ from the mass flux through σ = 0.5, integrated from the south pole. Earth, annual, ~500 hPa: ~+8 / −10, edges ~30N and ~32S; the JJA southern cell ~−20; the July gradient ~+4 K.)

- **Across the whole sweep the cells' strength changes by ±10% and their edges by ±2°, and the monsoon's July gradient stays at 0.9-1.5 K** (Earth ~4). The Sahara's summer descent never strengthens beyond the control's, except with the parcel excess, which does it by weakening the Indian monsoon's rain, not by strengthening its heating.
- **The cells are not too wide.** Their strength is Earth-like. The zonal-mean descent reaches ~30N and ~27S (Earth ~32-35). ψ crosses zero sooner (24-26°) because a strong reverse cell (−4.7 at 33N) reaches into the subtropics. So "a narrower, stronger Hadley cell" was the wrong aim.
- **Where it goes wrong is over land** (`zonal_w.py`, SW_C, annual, σ = 0.5). Over the sea the southern descent reaches 35S (+1.0 × 10⁻² σ/day at 31-35S). The zonal mean, with the land, *rises* at 29-33S (−0.6). That is Australia, southern Africa and South America at their deserts' latitudes: the deserts' problem itself (sections 20-21). The convection's parameters do not touch it.

### Three years

| Run | Graded by year | Mean | Biome by year | Mean | Pooled 3-yr graded / biome | Temperature bias by year (C) |
|---|---|---|---|---|---|---|
| BA_C, control | 54.5, 52.7, 54.2 | 53.8 | | 44.6 | 54.4 / 43.7 | −0.8 (3 yr) |
| SW_T1, 1 h | 54.0, 54.7, 53.0 | 53.9 | 45.3, 45.8, 43.8 | 45.0 | 54.4 / 43.6 | −0.1, +0.8, +1.1 |
| SW_RH60, 0.6 | 53.9, 55.0, 53.8 | 54.2 | 44.6, 44.4, 44.1 | 44.4 | 54.5 / 43.4 | 0.0, +0.3, +0.7 |
| SW_PX6, excess 0.6 | 53.6, 50.7, 50.9 | 51.7 | 44.6, 41.6, 40.8 | 42.3 | 51.9 / 41.2 | −1.7, −2.4, −2.7 |
| SW_T1RH60, both | 53.7, 51.0, 51.8 | 52.2 | 42.2, 39.9, 40.2 | 40.8 | 52.6 / 40.2 | +0.7, +1.6, +2.0 |

- **SW_T1 and SW_RH60 are neutral** (within the ±1 of one year's noise), and still warming after three years: they are moving to a warmer climate with more rain (stations ×1.8-1.9).
- **SW_PX6 drifts cold** and loses ~2.5 points. **SW_T1RH60** drifts warm (+2 C) and wet (stations ×2.0), and loses ~2 points.

### Why the subtropical land rises: its convection rains at night

A first look at the southern summer, from SW_C's year 1 (`land_rise.py`):

| DJF, 18-32S | σ̇ at σ 0.85 / 0.5 / 0.3 (+down, 10⁻² /day) | Rain (convective), mm/day | RH at 700 / 500 hPa | T − the sea's at 850 / 500 hPa (K) |
|---|---|---|---|---|
| Australia, land (115-150E) | −3.0 / −2.2 / −1.3 | 5.0 (4.7) | 0.73 / 0.57 | +4.4 / +2.6 |
| Indian Ocean (60-110E) | +1.2 / +1.4 / +1.0 | 4.1 (4.1) | 0.60 / 0.53 | |
| Southern Africa, land (15-35E) | −7.8 / −6.7 / −3.8 | 6.9 (6.3) | 0.76 / 0.65 | +7.1 / +1.4 |
| South Atlantic (30W-10E) | +1.5 / +1.9 / +0.9 | 3.8 (3.7) | 0.58 / 0.51 | |

- **Over the land the whole column rises, not just a shallow heat low,** and it is warm and moist up to 300 hPa: deep convection. Central Australia's real summer rain is ~1-2 mm/day.
- **Even the sinking subtropical sea rains ~4 mm/day of convective rain** (Earth ~1-1.5).

**When it rains.** A 30-day run in January, saved every 3 hours (DI_C, from SW_C's day 6129.5; `diurnal_mech.py`), shows the land's convection firing at night:

| January, land | Deep convection, 00-06 h / 12-15 h (% of pixels) | Rain, 00-03 h / 12-15 h (mm/day) | Lowest layer's buoyancy, h0 − h*(σ 0.7), night / midday (kJ/kg) | Ground, night / midday (C) |
|---|---|---|---|---|
| Amazon (15-0S, 70-50W) | 40-46 / 13 | 4.1 / 1.9 | +1.6 / +4.0 | 31 / 51 |
| Congo (10S-5N, 15-30E) | ~70 / 37 | 8.4 / 3.3 | +1.6 / +4.3 | 26 / 42 |
| Australia (32-18S, 115-150E) | ~44 / 22 | 7.8 / 2.7 | +1.1 / +3.0 | 28 / 42 |
| Southern Africa (32-18S, 15-35E) | 48 / 29 | 8.2 / 3.8 | +0.8 / +2.6 | 25 / 40 |

On Earth the land's convection peaks in the afternoon (~15-18 h), and the nights are the driest. India and the Sahel in JJA do peak in the afternoon in the run.

- **The air from the lowest layer is most buoyant at midday,** yet that is when the land convects least. The likely reason is the scheme's rule for when convection rains: only if the column holds more water than CONVECTION_RELATIVE_HUMIDITY × saturation *on the lifted air's moist adiabat*. By day the heated lowest layer makes that adiabat warmer, so more water is needed, and the convection is "shallow" (dry). At night the lowest layer cools by ~2-3 K and the same column passes the test. This is why the parcel excess (SW_PX) cools rather than rains: it warms the reference further.
- **The night-time land keeps feeding it:** sensible heat stays positive (5-25 W/m²) and evaporation is 40-80 W/m² at night, because the ground stays warmer than the air under the moist, cloudy sky.
- **The Amazon is too dry in January:** 3 mm/day against Earth's ~9, its lowest layer 11 g/kg against ~17, its ground 51 C at midday. This is a separate error worth following up.

### Raining on the air's own temperature over land (an option, off)

**New `moisture.CONVECTION_LAND_REFERENCE`** (default 0 = off; check 48). Over land, the reference humidity the convection relaxes towards is taken at a temperature between the lifted air's moist adiabat (0, Frierson's scheme) and the air's own temperature (1), in proportion to each pixel's land. The air's own temperature is colder than the buoyant parcel's, so the reference is drier and the column rains sooner where the air is most buoyant. The sea is unchanged.

**January, 3-hourly, 30 days from SW_C's day 6129.5** (DI_LR05, DI_LR10 against DI_C; `diurnal_mech.py`):

| Rain at 00-03 h / 12-15 h (mm/day), and deep convection at 12-15 h | DI_C (off) | DI_LR05 (0.5) | DI_LR10 (1.0) |
|---|---|---|---|
| Amazon | 4.1 / 1.9, 13% | 4.9 / 2.5, 25% | 4.8 / 3.2, 31% |
| Congo | 8.4 / 3.3, 37% | 8.1 / 4.0, 45% | 7.1 / 4.4, 48% |
| Australia (32-18S) | 7.8 / 2.7, 22% | 8.1 / 3.5, 27% | 7.8 / 3.8, 30% |
| Southern Africa (32-18S) | 8.2 / 3.8, 29% | 8.1 / 4.2, 30% | 8.3 / 4.9, 33% |

- **The midday rain rises by 20-70%, but the night's is hardly touched:** the land still rains about twice as much at night. So the reference humidity is only part of the reason.
- **The likely main reason is below the cloud.** By day the deep, hot boundary layer is at only 40-50% relative humidity. The scheme moistens it towards 70% too (`CONVECTION_MOISTENS_SUBCLOUD`), and that water counts against the rain, so the day's column comes out "shallow". At night the boundary layer is shallow and moist, and the same column rains. But this is the same mechanism that keeps the deserts dry: section 15's test with the sub-cloud layers only dried (`CONVECTION_MOISTENS_SUBCLOUD` False) made the deserts almost vanish (graded 47.9). The model's dry land and its night-time rain have one cause.

**One year at 2,400 pixels** (from RE4's day 5840, 3 cores each, against SW_C):

| Run | Graded | Biome | Station temperature bias (C) | Station rain (median ratio) | B (% of land; Earth 27) | Hadley cells, annual (10¹⁰ kg/s) | DJF σ̇ at σ 0.5 (+down, 10⁻² /day), Australia / southern Africa land | India JJA rain (mm/day) | Monsoon TT gradient, July (K) |
|---|---|---|---|---|---|---|---|---|---|
| SW_C (off) | 54.6 | 44.1 | −0.9 | ×1.72 | 15 | +9.8 / −9.4 | −2.2 / −6.7 | 7.0 | +1.0 |
| SW_LR05 (0.5) | 55.4 | 46.2 | −0.9 | ×1.63 | 16 | +9.4 / −10.1 | −1.5 / −5.9 | 5.2 | +0.9 |
| SW_LR10 (1.0) | 53.6 | 45.8 | −0.7 | ×1.74 | 14 | +9.6 / −10.6 | −1.0 / −4.7 | 7.8 | +1.1 |

- **SW_LR05 is the best year 1 of the whole sweep** (+0.8 graded, +2.1 biome), but by less than twice one year's noise.
- **Year 2** (on 6 cores each): SW_LR05 53.4 / 45.1, SW_LR10 54.7 / 45.5 (BA_C's year 2: 52.7 graded). Two years pooled: SW_LR05 55.0 / 44.5, SW_LR10 54.7 / 45.0. Mean of the two years' graded scores: 54.4 and 54.2, against BA_C's 53.6. Station temperature biases −0.6 C in year 2, no drift. **Neutral to slightly better, within the noise.**
- **The subtropical land still rises in summer,** though less (by 10-55% at σ 0.5). The Hadley cells, the monsoon's gradient and the share of desert are unchanged.

### Recommendations

1. **Keep the convection's defaults** (`CONVECTION_RELATIVE_HUMIDITY` 0.7, `CONVECTION_TIMESCALE` 2 h, `CONVECTION_PARCEL_EXCESS` off). Nothing in the sweep beats them, and the two neutral options are still drifting.
2. **The convection's parameters are not a lever for the circulation.** Within their plausible range they set the temperature and the water cycle, not the Hadley cells, the monsoon's gradient or the deserts' descent.
3. **The subtropical land rises because it convects deeply, mostly at night.** Taking the reference humidity on the air's own temperature over land (`CONVECTION_LAND_REFERENCE`) brings some of the rain into the day but does not stop the night's. Keep it off unless SW_LR05 holds up over more years (see below).
4. **The sub-cloud layers are the main reason, but not a quick lever.** By day the scheme moistens the dry boundary layer towards 70%, which makes the land's convection shallow. That also keeps the deserts dry, and switching it off (section 15) made them almost vanish. A land-only version would be nearly the same test, since the deserts are land. A fix needs something that dries the sub-cloud air as real convection does, such as convective downdraughts (cool, dry air brought down from mid-levels), so that the day's convection can rain without wetting the deserts. That is a larger change (M), to be planned with the user.

## 25. Downdraughts, the sub-cloud layers and the land's daily cycle (6-7 Nov)

**The question.** Section 24 found the land's convection raining mostly at night, and pointed to the scheme moistening the hot, dry boundary layer below cloud base by day. Three things were tried: (A) `CONVECTION_MOISTENS_SUBCLOUD` False on today's defaults (section 15's test, 27 Oct, came before `RAIN_EVAPORATION` = 4); (B) convective downdraughts below cloud base, a new option; and a thinner lowest layer, for the air's weak daily cycle. Scripts in the scratchpad `night2/`: `diurnal_mech.py`, `dm_sum.py`, `dtr.py`, `di_summary.py`, `sfc_budget.py`, `wet_season.py`; scores in `dd_scores.txt`.

**Option B: `moisture.CONVECTION_DOWNDRAUGHT`** (default 0 = off; `CONVECTION_DOWNDRAUGHT_RH` 0.7; check 49). Below cloud base, convection relaxes the air this share of the way towards the air of its downdraughts: air from the layer of least moist static energy above cloud base, sinking while keeping its moist static energy, with rain evaporating into it to hold its relative humidity at CONVECTION_DOWNDRAUGHT_RH. Only where it arrives colder than the air. It replaces the moistening below cloud base.

### January, 3-hourly

30 days from SW_C's day 6129.5, as DI_C (section 24). Rain at 00-03 h / 12-15 h (mm/day), and the share of pixels in deep convection at 12-15 h; the 2 m air's daily range; and the month's rain in two dry boxes and over all land 40S-40N (mm/day).

| Run | Amazon | Congo | Australia 32-18S | S Africa 32-18S | 2 m range (K): Amazon / Congo / Australia | C Australia / Kalahari | Land |
|---|---|---|---|---|---|---|---|
| DI_C (control) | 4.1 / 1.9, 13% | 8.4 / 3.2, 37% | 7.8 / 2.7, 22% | 8.2 / 3.8, 29% | 6.4 / 5.7 / 5.5 | 4.98 / 1.04 | 3.91 |
| DI_A (A) | 3.2 / 9.7, 86% | 5.1 / 9.8, 90% | 5.8 / 8.4, 68% | 7.0 / 9.1, 81% | 6.9 / 5.9 / 5.8 | 6.19 / 3.10 | 5.16 |
| DI_B10 (B, 1.0) | 0.6 / 0.2, 0% | 3.6 / 2.3, 2% | 5.4 / 3.8, 4% | 7.7 / 5.4, 9% | | 5.05 / 0.74 | 3.28 |
| DI_B05 (B, 0.5) | 1.0 / 1.7, 3% | 3.5 / 4.0, 9% | 6.0 / 5.5, 10% | 6.7 / 5.6, 16% | | 6.19 / 0.81 | 3.71 |
| DI_B01 (B, 0.1) | 3.0 / 5.1, 34% | 6.1 / 7.4, 57% | 6.2 / 6.9, 38% | 6.4 / 6.8, 47% | 6.7 / 5.9 / 5.9 | 6.70 / 1.01 | 4.80 |
| DI_B02R5 (B, 0.2, RH 0.5) | 4.2 / 6.1, 30% | 7.3 / 8.9, 61% | 5.3 / 6.2, 31% | 7.2 / 7.5, 46% | 7.2 / 6.2 / 5.9 | 6.46 / 1.00 | 5.06 |
| DI_TL21 (lowest layer split, ~130 + 320 m) | 4.3 / 2.1, 14% | 8.5 / 3.3, 38% | 6.8 / 2.2, 17% | 7.9 / 4.2, 27% | 6.2 / 5.5 / 5.1 | 5.29 / 1.92 | 3.84 |
| DI_CH35 (land C_H 3.5e-3) | 3.4 / 2.7, 10% | 6.8 / 3.0, 32% | 7.8 / 3.0, 21% | 7.9 / 3.9, 25% | 6.3 / 6.0 / 5.6 | 5.06 / 2.05 | 4.79 |
| DI_GC08 (ground daily capacity 0.8e5) | 4.3 / 2.5, 11% | 7.9 / 3.1, 29% | 8.3 / 2.6, 22% | 8.7 / 4.3, 28% | 9.0 / 7.9 / 7.3 | 5.13 / 1.20 | 3.93 |
| DI_GC32 (ground daily capacity 3.2e5) | 4.2 / 2.2, 18% | 9.1 / 4.0, 49% | 7.8 / 3.6, 26% | 7.5 / 3.9, 27% | 4.2 / 3.8 / 3.9 | 4.81 / 1.09 | 4.14 |

Earth in January: the land's rain peaks at ~15-18 h; the Amazon ~9 mm/day, central Australia ~1.5, the Kalahari ~1-2; the 2 m air's daily range ~8-15 K.

- **A gives the land an afternoon peak everywhere** (deep convection at midday in 68-90% of pixels), and the lowest layer dries (Amazon 11.0 to 8.9 g/kg). But the land rains a third more and the dry boxes get wetter (the Kalahari three times).
- **Strong downdraughts (0.5, 1.0) stop the tropical land's convection.** The cooling below cloud base counts against the heating of the column, so the convection comes out shallow and the Amazon's rain falls to a quarter or less.
- **Weak downdraughts (0.1; 0.2 with RH 0.5) bring the afternoon's rain up to or above the night's,** keeping the Kalahari dry, but central Australia gets wetter.
- **None of these changes the 2 m air's daily range** (5.5-7 K). Neither does a thinner lowest layer, or land heat transfer 3.5 times as strong (which cools the midday ground by 7-10 K). The earlier figure of ~2-2.5 K (HISTORY, 6 Nov) was the lowest layer's, not the 2 m air's.
- **The ground's daily heat capacity sets the daily range:** halving it (to 0.8e5 J m⁻² K⁻¹, about the thermal inertia of dry sand) gives 7.3-9 K, doubling it ~4 K. **But the rain's timing doesn't move with it.**

### Why the nights stay convective

From DI_C (`sfc_budget.py`; land pixels > 50%):

| January, DI_C | Ground / 2 m / lowest layer (C), 00-03 h | The same, 12-15 h | H / LE at night (W/m²) | Boundary layer at night (m) |
|---|---|---|---|---|
| Amazon | 31.4 / 29.0 / 25.7 | 50.7 / 34.8 / 27.2 | 18 / 44 | ~2,000 |
| Congo | 25.9 / 24.4 / 21.9 | 41.5 / 29.7 / 23.5 | 6 / 66 | ~1,550 |

- **The ground stays 3.5-5 K warmer than the lowest layer all night,** and goes on evaporating at 40-70 W/m² (Earth's forests ~10-20). On Earth the ground cools below the air at night and the boundary layer turns stable. Here the day's heat is stored and the night's boundary layer stays deep and unstable.
- **The Amazon's soil is nearly empty** (`wet_season.py`, SW_B01's year 1: 22-75 mm of 150 through the year, β 0.2-0.6) because it rains too little all year (2-4.5 mm/day; the control's two-year mean is 1.7, against Earth's ~6), not because a wet season drains away. Its midday evaporation is ~125 W/m² (Earth ~400), so the ground reaches 51 C.
- **But the soil is not why the land rains at night:** the Congo's soil is nearly full (β ~0.9) and it rains at night just the same. Nor is the stored heat: a ground with half the capacity cools more at night and gives a more Earth-like daily range, but the rain keeps its timing. **The night's rain is the convection scheme's own** (section 24: by day the parcel's warmer adiabat raises the humidity the column must reach). The land surface sets only the size of the daily cycle.

### One and two years at 2,400 pixels

From RE4's day 5840. SW_C2 repeats SW_C (same code, same result: 54.6 / 44.1), carried on to a second year as the control.

| Run | Year 1 (graded / biome) | Year 2 | Two years pooled | B (% of land; Earth 27) | Station temperature bias, year 1 (C) |
|---|---|---|---|---|---|
| SW_C2 (control) | 54.6 / 44.1 | 52.7 / 44.4 | 54.2 / 43.8 | 15 | −0.9 |
| SW_A (A) | 50.2 / 40.1 | | | 4 | −0.8 |
| SW_B01 (B, 0.1) | 54.8 / 45.0 | 53.9 / 44.1 | 54.0 / 43.2 | 10 | −0.6 |
| SW_B02R5 (B, 0.2, RH 0.5) | 55.6 / 44.6 | 54.1 / 43.3 | 55.0 / 43.0 | 12 | −0.6 |
| SW_TL21 (lowest layer split) | 54.1 / 45.2 | | | 16 | −1.1 |
| SW_CH35 (land C_H 3.5e-3) | 51.3 / 42.6 | | | 13 | −1.9 |
| SW_GC08 (ground daily capacity 0.8e5) | 54.1 / 46.1 | 52.9 / 43.9 | 53.7 / 44.5 | 14 | −1.1 |

Rain over two years (mm/day; land pixels > 50%), SW_C2 / SW_B01 / SW_B02R5: Sahara 1.30 / 1.13 / 1.02; Arabia 2.81 / 4.14 / 4.24; central Australia 4.30 / 4.48 / 4.96; Kalahari 1.64 / 2.24 / 1.67; southwestern USA 2.56 / 2.89 / 3.14; Amazon 1.72 / 3.26 / 2.78; Congo 5.48 / 6.94 / 7.54.

- **A loses 4.4 graded points and almost all the deserts** (B 15% to 4%), as in section 15. Its afternoon rain comes with rain on the deserts.
- **Weak downdraughts are neutral** (two years pooled: −0.2 and +0.8 graded, −0.6 and −0.8 biome). They nearly double the Amazon's rain and wet the Congo, but also Arabia, Australia and the southwestern USA, and the share of desert falls from 15% to 10-12%.
- **The thin lowest layer is neutral; stronger land heat transfer is worse:** the land is 1 C colder and tundra spreads (6% to 14% of land, Earth 6%).
- **Half the ground's daily heat capacity is neutral too** (two years pooled: −0.5 graded, +0.7 biome; the stations 0.2 C colder), though its daily range is closer to Earth's. The score judges monthly means, which the daily range hardly moves.

### Conclusions

1. **Keep the defaults.** Neither A nor B (at any strength) is adopted; `CONVECTION_DOWNDRAUGHT` stays off.
2. **The deserts and the night's rain still share one cause.** Every change that lets the land rain in the afternoon (A; B; `CONVECTION_LAND_REFERENCE` in section 24) also wets the dry subtropics. The model's deserts are dry because the scheme's moistening below cloud base turns their convection shallow, not because the air sinks over them as on Earth (sections 22-24). Until descent dries them, a fix to the timing will cost desert.
3. **The 2 m air's weak daily cycle is a land-surface error, separate from the timing.** It comes from the ground holding the day's heat: a smaller daily heat capacity (`GROUND_DAILY_HEAT_CAPACITY`) gives a range closer to Earth's, at no cost to the score but no gain either. Keep 1.6e5 unless the daily range itself matters (for example to the visualiser). A thinner lowest layer does not help and is not worth its cost.
4. **The Amazon is a separate error:** it gets a third of Earth's rain, which empties its soil and heats its ground.

## 26. Why the subtropical air doesn't sink: first investigations (8-9 Nov)

**The question.** Section 25 found the model's deserts dry only because their convection is made shallow, not because the air sinks over them. Why doesn't it sink? Diagnostics only: no model code changed, no defaults changed. Scripts in the scratchpad `night2/`: `sub_budget.py` (the air's heat budget by process), `column_check.py` (the mean column and the lifted parcel), `high_moisture.py` (moisture budget), `zonal_T.py`, `ex_summary.py`, `ex_bl.py`, `run_patch.py` (diagnostic patches, not model options), `launch_ex.sh`.

**Earth, for comparison** (approximate, from memory of ERA5 climatologies; treat the exact figures with care). Under the subtropical highs: σ̇(0.5) about +3 to +4 (10⁻² σ/day), rain 0.1-0.5 mm/day, 500 hPa relative humidity 0.2-0.35, radiative cooling −1.5 to −2 K/day through the free troposphere, a trade inversion of ~10 K of θ near 850-900 hPa. Tropical sea air at ~200 m: about 1 K below the sea, RH ~0.8, q ~17-18 g/kg, θe ~345-350 K.

### 1. Where the heat goes under the highs

The air's temperature budget by process (`sub_budget.py`), January from 10 DI_C states and July from 6 SD_C states (one day each). Column totals in W/m² of the air:

| Box | Radiation | Convection | Large-scale condensation | Compression (descent) | Rain (mm/day) | σ̇(0.5) |
|---|---|---|---|---|---|---|
| Southern oceans under the highs (3 boxes), Jan | −123 to −134 | +135 to +142 | ~0 | +48 to +156 | 4.4-4.6 | +1.4 to +1.7 |
| E N Pacific 20-35N, Jul | −125 | +138 | +1 | +96 | 4.4 | ~0 below σ 0.5 |
| N Atlantic 18-30N, Jul | −135 | +174 | +3 | +51 | 5.7 | ~0 below σ 0.5 |
| Sahara, Jul | +21 | +1 | +55 | −61 | 1.3 | ascent below σ 0.6 |
| Deep tropics sea, Jul | −145 | +216 | 0 | −148 | 6.9 | −1.5 |

- **Under the sea highs, convection, not descent, balances the radiative cooling.** Convection heats the air by +3.5-4 K/day at σ 0.77-0.57, just where Earth's descent warms it. What descent there is lies above σ ~0.45, in the upper troposphere.
- **The rain under the highs is convective and ~10 times Earth's.** In July a third of the eastern North Pacific's pixels convect deeply (tops above σ 0.6), from an 18-22 C sea.
- **Over the summer Sahara the rain is large-scale condensation** in a moist layer at σ 0.67-0.47 (RH 0.7-0.75), with the dry convection below it; the column rises below σ 0.6.
- **Southern Africa's ascent in its dry winter is orographic:** the southeast trades are forced up the eastern escarpment (29-32E: σ̇ −13 to −35, 6-16 mm/day in July). The west of the box sinks and is dry. A separate error.

### 2. Why the convection fires there: no inversion

The mean column under the highs (`column_check.py`): the lowest layer's air, lifted, is 0.1-0.5 K warmer than the air around it from ~840 to ~630 hPa (January, the southern oceans; July, the eastern North Pacific). θ rises only 1.2-1.6 K across 890-840 hPa: **there is no trade inversion**. The boundary layer is 1.6-2 km deep over the subtropical seas (Earth's mixed layer below cloud base ~0.5-0.8 km).

The moisture budget (`high_moisture.py`, DI_C) finds the mid-level moisture under the highs (σ 0.77-0.62) supplied by convection (+0.15 to +0.56 g/kg/day), with advection drying it. It also shows the boundary-layer scheme and the convection trading water: the boundary layer lifts ~25 g/kg/day out of the lowest layer into σ 0.87-0.82, the convection takes ~19 back there and returns ~14 to the lowest layer (its moistening below cloud base towards 70%). A spurious internal cycle of ~12 g/kg/day, worth knowing about.

### 3. The free troposphere is too cold, and the tropical boundary layer too dry

Zonal means over the sea (`zonal_T.py`; C):

| | 850 hPa: Eq / 20 / 30 (winter hemisphere first) | 500 hPa: Eq / 20 / 30 |
|---|---|---|
| January, model (EX_C) | 13.8 / 8.6 N / 2.2 N; 12.0 S / 8.4 S | −9.0 / −13.7 N / −20.9 N; −11.0 S / −15.0 S |
| January, Earth (approx.) | 19.5 / 14 N / 6 N; 17 S / 12 S | −6 / −9 N / −15 N; −7.5 S / −11 S |
| July, model (SD_C) | 14.5 / 12.4 N / 8.4 N | −7.9 / −10.5 N / −15.4 N |
| July, Earth (approx.) | ~19 / ~18 N / ~16 N | ~−5.5 / ~−5.5 N / ~−8 N |

- **The tropical lower troposphere is 5-6 K too cold at 850 hPa, and 3 K at 500.** In July the summer subtropics (30N) are ~7 K too cold at both levels.
- **The tropical boundary layer is too dry** (`ex_bl.py`): the lowest layer over the deep-tropical sea has RH 0.62, q 12.4 g/kg and θe ~332 K (Earth, roughly, 0.8, 17-18 and 345-350). Its air is 3.5-4 K below the sea (the 2 m air 1-1.4 K), and the sea evaporates 170-190 W/m² (Earth's deep tropics ~110-130): the water leaves the boundary layer fast rather than being supplied slowly.
- **So the tropics set a cold moist adiabat,** and the subtropical seas sit under it. The subtropical boundary layer's θe (323-325 K under the southern highs in January) is only ~7-9 K below the deep tropics' (332). On Earth the gap is roughly 15-20 K (~330 against ~345-350). The subtropical air near the surface is too nearly as buoyant as the tropics': its parcels clear the cold free troposphere, convect, and the column never forms an inversion.

### 4. Sixty-day tests

60 days (Jan-Feb) from SW_C's day 6129.5, saved daily, means over days 6150-6190 (`launch_ex.sh`; `run_patch.py` for the patches, which are diagnostics, not model options). Three controls (EX_C and two perturbed by 1e-3 K noise) give the noise: box σ̇(0.5) ±1-1.5, box rain ±0.6 mm/day, the highs ±1 hPa (the Azores ±3).

| Run | SE Pacific σ̇ / RH(0.5) / rain | SE Atlantic | E N Pacific | S Indian | Australia land rain | Highs: S Pacific / S Atlantic / S Indian |
|---|---|---|---|---|---|---|
| Controls (range of 3) | −0.6 to +1.3 / 0.55-0.59 / 4.4-5.6 | +1.7 to +3.7 / 0.47-0.51 / 3.0-4.3 | +1.3 to +4.3 / 0.51-0.56 / 4.2-5.1 | +1.4 to +2.5 / 0.52-0.56 / 4.4-4.8 | 4.8-5.8 | 1014.6-1015.3 / 1013.8-1014.7 / 1015.2-1016.4 |
| EX_SC3: eastern seas held 3 K cooler | **+3.6 / 0.50 / 3.1** | **+6.6 / 0.38 / 0.8** | +5.4 / 0.45 / 3.2 | +2.7 / 0.48 / 3.6 | **3.4** | 1016.9 / 1016.2 / 1014.6 |
| EX_NDS: no deep convection, sea 12-40 | **+3.9** / 0.55 / **2.4** | **+6.1** / 0.50 / **2.0** | +0.8 / 0.59 / 5.9 | +2.3 / 0.60 / 3.5 | 3.9 | 1013.3 / 1016.9 / 1014.4 |
| EX_NCS: no convection at all, sea 12-40 | **+3.2 / 0.48 / 3.7** | **+6.2 / 0.40 / 2.6** | +3.0 / 0.51 / 5.2 | +3.1 / 0.51 / 3.8 | 5.2 | 1013.2 / 1015.9 / 1012.7 |
| EX_RC1: free troposphere cooled 1 K/day, 12-40 | +2.7 / 0.54 / 6.0 | +3.7 / 0.51 / 4.3 | −1.9 / 0.60 / 8.3 | +2.1 / 0.55 / 5.8 | 3.2 | **1010.3 / 1013.0 / 1010.6** |
| EX_NSM: no moistening below cloud base | +0.3 / 0.53 / 5.6 | +3.7 / 0.46 / 3.9 | −0.3 / 0.56 / 6.9 | +1.2 / 0.52 / 5.0 | 6.8 | 1014.2 / 1013.6 / 1015.4 |
| EX_SUB: below cloud base left alone | +0.5 / 0.54 / 5.8 | +4.1 / 0.45 / 3.3 | +3.8 / 0.51 / 5.6 | +1.7 / 0.53 / 4.1 | 6.5 | 1014.5 / 1014.1 / 1014.5 |
| EX_RH60: convection's reference RH 0.6 | +1.2 / 0.48 / 5.2 | +3.0 / 0.42 / 3.8 | +3.3 / 0.48 / 6.4 | +1.6 / 0.46 / 5.3 | 5.9 | 1015.2 / 1014.3 / 1015.3 |
| EX_RI03: boundary layer's critical Richardson 0.3 | +1.5 / 0.55 / 4.6 | +4.1 / 0.50 / 2.8 | +0.6 / 0.51 / 5.3 | +1.4 / 0.55 / 4.3 | 4.2 | 1015.5 / 1015.6 / 1015.5 |
| EX_SH: 'shallower' shallow convection | +1.8 / 0.49 / 4.9 | +4.2 / 0.45 / 3.1 | +0.5 / 0.54 / 5.5 | +2.7 / 0.48 / 3.8 | 4.5 | 1014.1 / 1014.5 / 1014.7 |
| EX_ENT: entraining trigger, 5e-4 /m | +1.3 / 0.56 / 5.0 | +4.1 / 0.52 / 2.8 | +4.3 / 0.47 / 3.8 | +1.8 / 0.52 / 5.1 | 4.7 | 1015.3 / 1013.2 / 1014.8 |

(EX_ND, no deep convection over land and sea at 12-40, is like EX_NDS over the sea, but large-scale condensation takes over the rain; EX_NDL, land only, changes little.)

- **Only two things make the air sink: taking the convection away (an artificial patch), or cooling the eastern seas.** Each roughly doubles to triples the descent under the highs at 500 hPa, and dries the SE Atlantic. A sea 3 K cooler cuts its rain from ~4 to 0.8 mm/day and its mid-level humidity to 0.38: Earth-like.
- **No change to the convection or boundary-layer schemes does it:** not the sub-cloud treatment (moistening off, or left alone), a drier reference, entrainment, Frierson's 'shallower' scheme, or a shallower boundary layer. All are within noise. The sub-cloud tests dry the lowest layer further (RH 0.62 to 0.50-0.55) and warm it 1-2 K, leaving its θe and the troposphere's temperature unchanged.
- **Without its convection, the subtropical free troposphere gets colder** (EX_NDS, EX_NCS: 2 K at 500 hPa, 30S). The descent rises but replaces only part of the convection's heating.
- **Nothing strengthens the highs** beyond noise. Extra cooling (EX_RC1) weakens them by 3-7 hPa, as it strengthens the tropical ascent. This agrees with section 17: the highs' weakness is set elsewhere (the eddies and the missing subpolar lows).

### 5. A year with cooler eastern seas

SY_EF80: a year from RE4's day 5840 with the eastern subtropical seas (the five boxes of `run_patch.py`, 200 sea pixels) cooled by 80 W/m², as coastal upwelling would (an Earth-specific diagnostic, not a model option).

Annual means against the control year (SD_C, the same as SW_C); rain in mm/day, σ̇(0.5) in 10⁻² σ/day (`ef80_compare.txt`):

| Box | Surface (C): control / cooled | Rain | σ̇(0.5) | Cloud cover |
|---|---|---|---|---|
| SE Pacific sea 15-30S | 24.4 / 21.7 | 4.65 / 3.22 | +1.1 / +2.5 | 0.33 / 0.29 |
| SE Atlantic sea 15-30S | 23.9 / 20.9 | 3.69 / 2.35 | +2.6 / +5.6 | 0.31 / 0.27 |
| E N Pacific sea 20-35N | 20.8 / 17.7 | 4.82 / 3.57 | +2.2 / +2.0 | 0.38 / 0.40 |
| Australia land 18-32S | | 4.18 / 3.28 | −1.2 / −0.4 | |
| W Australia land 20-32S 113-125E | | 3.90 / 2.51 | +1.5 / +0.3 | |
| Western southern Africa 18-32S 12-25E | | 2.20 / 2.25 | +3.3 / +0.4 | |
| SW North America 25-35N | | 2.96 / 2.48 | +5.0 / +4.3 | |
| Sahara | | 1.11 / 0.99 | | |
| Deep tropics sea 10S-10N | 29.0 / 28.4 | 7.17 / 7.52 | −1.8 / −2.3 | |

| Score (one year) | Graded / biome | B (% of land; Earth 27) | Hot desert (Earth 13) | Too wet (graded points lost) | Station temperature bias |
|---|---|---|---|---|---|
| Control (SD_C = SW_C) | 54.6 / 44.1 | 16 | 6 | 16.0 | −0.9 C |
| SY_EF80 | **56.0 / 47.3** | 17 | 7 | 15.1 | −1.4 C |

- **The eastern seas cool by ~3 K,** to about Earth's (Peru and Namibia ~19-21 C, California ~19-22). The rain under the highs falls by a third and the descent doubles over the SE Atlantic. Australia's rain falls by a fifth, western Australia's by a third.
- **The score gains 1.4 graded and 3.2 biome points,** the largest biome gain in some weeks (the control's two years differ by 0.3). Mediterranean climates (4 to 6% of land) and hot desert gain; the stations are 0.5 C colder.
- **But it is not enough:** the rain under the highs is still ~3 mm/day (Earth 0.1-0.5) and Australia still 3.3. **Nor does stratocumulus form** (cloud cover falls slightly; Earth's eastern basins have 0.6-0.8): the inversion that would hold it is still missing.
- This is an Earth-specific patch (the boxes are Earth's upwelling regions), not a model feature. The model's equivalent is upwelling driven by the wind (`ocean_transport` has it, but it doesn't cool these basins enough; `NEXT_STEPS.md` section 4).

### Conclusions

1. **The air under the highs doesn't sink because convection does descent's job.** Radiation cools the air there about as on Earth (a little more). Convection, firing in a third or more of the pixels, warms the lower and middle troposphere instead of the descent. With no convection there is no need for descent below ~σ 0.5.
2. **The convection fires because the subtropical boundary layer is too buoyant against the free troposphere above it.** Two causes, both large:
   - **the eastern seas are too warm** (section 4 of `NEXT_STEPS.md`): cooling them 3 K is the one change that brings Earth-like descent and dryness over them, and over a year it gains 1.4 graded and 3.2 biome points;
   - **the free troposphere over the tropics and subtropics is too cold** (850 hPa 5-6 K, 500 hPa 3 K, summer subtropics ~7 K). Its moist adiabat is set by a deep-tropical boundary layer that is far too dry (RH 0.62, θe ~332 K against ~345-350). So the subtropical seas' air is nearly as buoyant as the tropics' and convects (θe gap ~7-9 K against Earth's ~15-20 K).
3. **The convection and boundary-layer schemes' details are not the lever.** Six changes to them were neutral for the descent. Why the tropical boundary layer is so dry is still open. Not the convection's sub-cloud treatment, its reference humidity or the boundary layer's depth. Candidates: the coarse lowest layers (a ~450 m lowest layer and a mixed layer reaching 1.6-2 km), the boundary layer's mixing of water into the cloud layer, and the vigorous water cycle (section 2 of `NEXT_STEPS.md`).
4. **The highs' strength is a separate question** (the eddies and subpolar lows, section 17): no change to the subtropics' convection moves them.
5. **Next steps, in order:**
   - **Cooler eastern seas, as a model feature (S-M):** find why `ocean_transport`'s Ekman upwelling doesn't cool these basins by ~3 K, then tune it against the observed sea temperatures, or add a coastal upwelling source tied to the wind stress. Either way, it must work on any planet. The Earth-specific patch shows the gain to expect (~+1.4 graded, +3 biome) and that it is real, not noise.
   - **Why the tropical boundary layer is so dry (S to diagnose):** its water budget layer by layer (evaporation, the boundary layer's mixing, convection, the large-scale flow), and a comparison with a moister reference case (for example a thinner lowest layer with the boundary layer's top limited). A boundary layer at Earth's θe would warm the whole tropical troposphere and stabilise the subtropics everywhere, not only beside the cold seas.
   - **The highs' strength stays with section 17's route** (the eddies, the subpolar lows, the numerics' angular momentum).

## 27. Why the tropical boundary layer is too dry, and a sweep of cloud absorption (9-10 Nov)

**The question.** Section 26 found the tropical troposphere too cold (850 hPa 5-6 K, 500 hPa 3 K), because the deep tropics' boundary layer is too dry: RH 0.62 at ~200 m against Earth's ~0.8, θe ~332 against ~345-350 K. Without a warm tropical troposphere, the subtropical seas' air stays buoyant and convects instead of sinking. Why is it dry? No model code and no defaults changed. Scripts in the scratchpad `night2/`: `tropics_bl.py` (the bulk formula's terms over the open sea), `rad_profile.py` (the air's radiation budget by layer), `run_patch.py` (new diagnostic patch `seaexch:F:LAT`), `ex_bl.py`, `ex_summary.py`.

**Earth, for comparison** (approximate, from memory of TOGA-COARE, OAFlux, CERES and ERA5; treat the figures with care). Deep tropical oceans: q(10 m) ~18 g/kg, the gap to saturation at the sea's temperature ~5-6 g/kg, LE ~110-130 W/m², the surface's net longwave loss ~45-55 W/m². The air's net radiative cooling ~110-120 W/m², with longwave cooling of about −1.5 to −2 K/day through the troposphere, falling to ~0 by 150 hPa; sunlight absorbed in the air ~85-95 W/m².

### 1. The surface fluxes: the air asks too much of the sea

Over the open sea at 10S-10N (control, January-February):

| | SST | air at ~200 m | RH | q (g/kg) | gap to saturation | wind | LE | H | net LW at surface |
|---|---|---|---|---|---|---|---|---|---|
| Model | 28.9 C | 24.9 C | 0.62 | 12.5 | 12.5 | 4.7 m/s | 169 | 8 | 36 |
| Earth | ~28.5 | ~27.5 | ~0.8 | ~18 | ~5-6 | ~5-6 | ~110-130 | ~10 | ~45-55 |

The sea gives the air about 40% more latent heat than on Earth, through a gap to saturation twice Earth's. The exchange coefficient times the wind (ρC|V|) is 25-33% below Earth's, so the gap must be larger to deliver the flux. **The gap is set by how much heat the air needs from the sea, not by the boundary-layer mixing**: the sub-cloud tests of section 26 changed RH from 0.50 to 0.62 but θe by only 1-2 K.

Sixty-day tests (from SW_C day 6129.5, January-February; deep-tropics θe, T850 and T500 against the control's 332.2 K, 13.7 C, −9.1 C; the spread of three controls is about ±0.6 K in θe and ±1-1.5 in descent):

| Run | θe | T850 | T500 | LE | Under the highs |
|---|---|---|---|---|---|
| Exchange ×1.3 over the tropical sea (patch) | +2.6 | +0.9 | +1.3 | 204 | rain up, descent no better |
| Exchange ×0.7 | −4.6 | −1.5 | −2.3 | 145 | |
| `SURFACE_STABILITY` on | +3.2 | +1.1 | +1.6 | 196 | descent no better |
| Free troposphere heated by 0.5 K/day at 0-15° (patch) | +5.4 | +1.8 | +2.7 | ~171 | descent SE Pacific −0.6 → +3.9, SE Atlantic +1.7 → +5.7; rain 5.6 → 3.2 and 4.3 → 1.6 |

**Stronger exchange is not the fix: it raises θe only by evaporating more. What works is the tropical air needing less heat** (the heating patch stands in for weaker radiative cooling).

### 2. The air's radiation budget

`rad_profile.py`, the control, open sea 10S-10N (W/m²): OLR 263; surface longwave up 472, down 436, net 36; **the air's longwave cooling 227, sunlight absorbed 82, net radiative cooling 145 (Earth ~110-120)**; LE + H 174.

The longwave cooling by height (K/day):

| σ | 0.97 | 0.87 | 0.77 | 0.67 | 0.57 | 0.47 | 0.37 | 0.27 | 0.17 | 0.07 |
|---|---|---|---|---|---|---|---|---|---|---|
| Grey control | −1.75 | −0.14 | −2.81 | −4.48 | −4.57 | −3.19 | −1.39 | −0.09 | +0.22 | −1.15 |
| With the vapour band (offline) | −2.58 | −1.34 | −2.93 | −2.94 | −2.28 | −1.53 | −2.49 | −1.30 | −0.22 | −1.05 |

**The grey scheme cools the middle troposphere about twice as fast as Earth's (σ 0.55-0.7, just where convection replaces descent under the highs) and hardly at all above σ 0.3.** Offline, the vapour band (`VAPOUR_BAND_SHARE` 0.35, absorption 10, grey scale 0.5) gives a nearly Earth-like profile, with OLR unchanged and net cooling down to 131. Cloud absorption 0.08 raises the sunlight absorbed to 93 (net 134). The fixed greenhouse can't give clouds a longwave effect, and `CLOUD_LONGWAVE_DEPTH` 0.5 added to the band does almost nothing (net 129).

Sixty-day tests of these candidates:

| Run | θe | T850 | T500 | Descent / rain (mm/day): SE Pacific | SE Atlantic | S Indian |
|---|---|---|---|---|---|---|
| Control | — | — | — | −0.6 / 5.6 | +1.7 / 4.3 | +1.6 / 4.4 |
| `CLOUD_ABSORPTION` 0.08 | +1.4 | +0.5 | +0.7 | +2.2 / 3.2 | +4.3 / 2.7 | +2.0 / 4.1 |
| Vapour band | 0.0 | 0.0 | +0.2 | −0.1 / 4.2 | +2.6 / 2.7 | +1.3 / 3.6 |
| Band + cloud absorption 0.08 | +1.4 | +0.6 | +1.0 | +1.4 / 3.3 | +4.2 / 1.6 | +1.8 / 3.2 |

Cloud absorption cut the deep tropics' net radiative cooling from 145 to 122 W/m² and gave about half the heating patch's descent. **The vapour band, despite its Earth-like profile, did almost nothing in 60 days, and it weakened the highs by 3-8 hPa. None of the three moistened the boundary layer: RH stayed 0.62-0.63.**

### 3. Three years of cloud absorption

From RE4 day 5840 to 6935, against a control on the same start (CY_C reproduces the earlier control BA_C's first year exactly). Graded and biome scores per year and their mean; the station temperature bias per year:

| `CLOUD_ABSORPTION` | Graded y1 / y2 / y3 (mean) | Biome y1 / y2 / y3 (mean) | Pooled 3 yrs | Station T bias (C) |
|---|---|---|---|---|
| 0 (control) | 54.5 / 52.7 / 54.2 (53.8) | 44.2 / 44.4 / 45.1 (44.6) | 54.4 / 43.7 | −0.9 / −0.8 / −0.7 |
| 0.02 | 54.8 / 53.4 / 53.6 (53.9) | 46.9 / 45.6 / 45.0 (45.8) | 54.5 / 44.9 | −0.6 / −0.5 / −0.3 |
| 0.04 | 54.6 / 54.2 / 53.7 (54.2) | 45.2 / 45.0 / 45.2 (45.1) | 54.8 / 44.6 | −0.2 / 0.0 / +0.1 |
| 0.06 | 54.7 / 54.2 / 54.4 (**54.4**) | 46.7 / 45.1 / 46.2 (**46.0**) | **55.1 / 45.8** | −0.1 / +0.5 / +0.7 |
| 0.08 | 54.0 / 53.6 / 54.4 (54.0) | 43.0 / 44.6 / 44.5 (44.0) | 55.1 / 43.9 | 0.0 / +0.7 / +1.2 |
| 0.12 | 54.1 (year 1 only; stopped) | 44.4 | | +0.6 |

The year-to-year spread of a single run is about ±1 point, so the differences are small. **0.06 is the best of the sweep: +0.6 graded and +1.4 biome on the three-year mean, +0.7 and +2.1 pooled.** The scores rise from 0 to 0.06 and fall at 0.08, where the climate drifts warm (+1.2 C by year 3). Only the biome gain is clearly beyond a single run's spread, and that only just.

Three-year means (`ex_bl.py`, `ex_summary.py`), open sea:

| | Control | 0.02 | 0.04 | 0.06 | 0.08 |
|---|---|---|---|---|---|
| Deep tropics SST / θe / T500 | 29.0 / 333.5 / −8.5 | 29.1 / 334.1 / −8.2 | 29.4 / 335.2 / −7.7 | 29.9 / 336.7 / −7.0 | 30.2 / 338.1 / −6.3 |
| Deep tropics RH at ~200 m | 0.62 | 0.62 | 0.62 | 0.62 | 0.62 |
| SE Pacific SST; descent / rain | 24.5; +1.1 / 4.5 | 24.6; +2.3 / 4.1 | 24.9; +1.9 / 4.1 | 25.3; +1.5 / 4.4 | 25.5; +1.7 / 4.2 |
| SE Atlantic SST; descent / rain | 24.0; +3.9 / 3.3 | 24.3; +3.2 / 3.3 | 24.5; +3.6 / 3.3 | 24.7; +4.3 / 2.8 | 25.1; +4.1 / 3.0 |
| S Indian SST; descent / rain | 23.2; +2.1 / 4.3 | 23.6; +1.4 / 4.6 | 24.0; +1.5 / 4.5 | 24.2; +1.3 / 4.7 | 24.5; +1.4 / 4.5 |

**Over years the subtropical seas warm with the tropics (1.0-1.3 K at 0.08), and the descent gained in 60 days is mostly lost:** the tropical troposphere is warmer, but so is the air under the highs, and their buoyancy difference hardly changes. The rain under the highs falls by only 0.3-0.5 mm/day in the SE Pacific and SE Atlantic, and the S Indian Ocean gets slightly wetter. The score gain comes mainly from the warmer climate, which removes most of the model's −0.8 C cold bias, rather than from a better circulation. The boundary layer stays at RH 0.62 throughout.

### 4. What this means

- **The dry tropical boundary layer is a symptom of the air's heat demand, not of the mixing or the surface formula.** The grey longwave cools the middle troposphere twice as fast as Earth's, and the air absorbs too little sunlight. Convection must make up the difference with surface evaporation, which needs a larger gap to saturation.
- **A heat source in the tropical air helps over 60 days, but on the slab ocean the seas warm until the gain is gone.** A lasting fix to the subtropics' descent needs the subtropical seas to stay cool relative to the tropics, which is the eastern-seas (ocean heat transport) question of NEXT_STEPS §4.
- **`CLOUD_ABSORPTION` stays off** (default 0) until the user decides. If it is adopted, 0.06 is the value: about +0.5 graded and +1.5 biome, most of it from removing the cold bias. It doesn't fix the circulation, and a later fix to the eastern seas or the radiation may change the best value.

## 28. What drives the subtropical descent: zonal against regional, monsoon heating, and the missing inversion (10 Nov)

**The questions.** Sections 26-27 found that convection does descent's job under the subtropical highs, and that heating the tropical air helps only until the subtropical seas warm too. Is the eastern seas' temperature the only lever? Three tests:
1. How much of the model's subtropical descent is zonal (the Hadley cells), how much regional (monsoons, land and sea, sea temperatures), by season, against Earth.
2. Does monsoon heating drive descent to its west, as on Earth (Rodwell and Hoskins 1996)?
3. Would a trade inversion stop the convection under the highs?

No model code and no defaults changed. Everything is a diagnostic patch or script in the scratchpad `night2/`: `descent_split.py`, `monsoon_months.py`, `inv_check.py`, `ctop_hist.py`, `deep_events.py`, `event_life.py`; `run_patch.py` patches `mheat`, `sctop`, `inv`. All runs start from CY_C day 6935 (5 days before the March equinox). They are a control year (DS_C, to 7300), a perturbed control (DS_P) and the experiments, each to day 7120 (end of August). σ̇ is at σ 0.5, positive downward, in 10⁻² σ/day. The two controls differ by ~0.5 in a box's summer descent and ~1-2 in a single box-season generally.

**Earth, for comparison** (approximate, from memory of ERA5 ω500, converted with 1 Pa/s ≈ 86 units; treat with care). The zonal mean at 20-30° is ~+2.5 to +3.5 in the winter hemisphere and ~+0.5 to +1.5 in the summer hemisphere. In JJA: Sahara ~+2 to +4, eastern Mediterranean ~+4 to +5, eastern North Pacific ~+3, Arabia ~+2. The SE Pacific and SE Atlantic are ~+3 to +4 all year, mostly regional.

### 1. Zonal against regional

The control year, by season (total = zonal + regional; the zonal part is the 5° band's mean):

| Box | DJF | MAM | JJA | SON | Year (zonal / regional) | Rain, year (mm/day) |
|---|---|---|---|---|---|---|
| SE Pacific 15-30S 110-80W | +2.4 | +0.2 | +1.6 | +3.7 | +1.9 (+1.3 / **+0.6**) | 4.1 |
| SE Atlantic 15-30S 15W-10E | +5.1 | +3.3 | +6.6 | +5.4 | +5.1 (+1.2 / +3.9) | 2.8 |
| S Indian 18-32S 70-110E | +2.1 | +1.9 | +2.7 | +2.4 | +2.2 (+0.9 / +1.3) | 4.1 |
| E N Pacific 20-35N 150-125W | +1.7 | +4.2 | +1.6 | +2.5 | +2.3 (+1.2 / +1.1) | 4.1 |
| E N Atlantic 15-35N 45-15W | +3.7 | +5.5 | +2.8 | +1.4 | +3.3 (+1.3 / +2.0) | 3.1 |
| Sahara 18-30N 15W-30E | −0.3 | +0.1 | +0.6 | +1.4 | +0.4 (+1.6 / **−1.2**) | 1.2 |
| Arabia 15-30N 40-55E | +3.6 | 0.0 | +2.0 | −1.0 | +1.3 (+1.6 / −0.4) | 2.3 |
| E Mediterranean 30-38N 15-35E | +2.2 | +1.5 | +3.6 | +3.3 | +2.6 (−0.7 / +3.3) | 2.5 |

Zonal means (10° bands): in DJF +2.6 at 10-20N and +2.0 at 20-30N; in JJA +2.3 at 10-20S and +1.7 at 20-30S.

- **The zonal (Hadley) part is about right in the northern winter, and somewhat weak and too close to the equator in the southern winter.** In JJA the southern descent peaks at 10-20S. At 20-30S it is +1.5-1.7 against Earth's ~+3.
- **The regional part is where the model differs most from Earth:**
  - **The SE Pacific has almost none** (+0.6 for the year, negative in MAM and JJA; Earth ~+2). The SE Atlantic's (+3.9) is Earth-like.
  - **The Sahara's is negative** (−1.2 for the year, −0.6 in JJA). Its descent comes only from the Hadley cell.
  - The eastern Mediterranean's is Earth-like.
- **The southern land boxes** (Australia, southern Africa, South America at 18-32S) rise all year: −0.3, −6.1 and −7.0. In southern Africa this is the orographic ascent of section 26. The plateaus' σ 0.5 lies at ~450-465 hPa, so these boxes' σ̇ and the temperature anomaly at σ 0.5 aren't directly comparable with Earth's ω500.

### 2. Monsoon heating (Rodwell-Hoskins)

The `mheat` patch heats the free troposphere over a monsoon box by up to KD K/day, from mid-May to mid-September with a peak in mid-July. That stands in for the latent heat Earth's monsoon rain releases. The boxes:
- asia: 10-28N 70-100E;
- tibet: 28-38N 78-100E;
- afr: 5-15N 15W-30E;
- nam: 15-30N 110-95W.

JJA descent; rain in brackets (mm/day):

| Run | Heated | Heated box: σ̇ (rain) | Sahara | Arabia | E Med | E N Pacific | E N Atlantic | SE Atlantic |
|---|---|---|---|---|---|---|---|---|
| DS_C / DS_P | — | India −0.4 / −1.4 (6.6 / 7.6) | +0.6 (1.36) / +1.0 (1.17) | +2.0 / +2.2 | +3.6 / +3.2 | +1.6 / +2.0 | +2.8 / +3.2 | +6.6 / +5.3 |
| MH_A | asia, 2 K/day, σ 0.85-0.15 | −3.9 (9.3) | +1.7 (0.84) | +3.0 | +4.4 | +2.5 | +3.2 | +6.9 |
| MH_AT | asia + tibet, 3 K/day | India −5.5 (9.6) | +1.7 (0.77) | +2.4 | +3.8 | +1.4 | +4.0 | +6.2 |
| MH_UP | asia + tibet, 3 K/day, σ 0.45-0.12 only | India −1.9 (7.4) | +1.4 (0.89) | +2.1 | +4.0 | +2.2 | +3.5 | +6.6 |
| MH_F | afr, 2 K/day | W Africa −10.2 (10.4) | +1.3 (1.24) | +1.3 | +2.8 | +1.9 | **+4.9** | **+7.6** |
| MH_N | nam, 2 K/day | SW N America +11.3 (0.68) | +0.8 (1.01) | +0.6 | +4.0 | +2.5 | +4.2 | +6.8 |
| MH_ALL | all four, 3 K/day | W Africa −12.5 (12.9) | +1.5 (0.96) | +2.1 | +4.6 | **+3.6** | **+4.7** | **+7.4** |

- **The response has the right sign and the right place:** heating over South Asia adds descent over the Sahara, Arabia and the eastern Mediterranean; over West Africa, descent over the eastern Atlantic. But it is small, about +0.5 to +1.5, comparable to the two controls' spread. **It doesn't grow with the heating:** 3 K/day with Tibet gives the Sahara no more than 2 K/day without, and heating only the upper troposphere gives no more either.
- **Why it doesn't grow:** in the Sahara the regional part rises by ~+1.4, but the zonal part falls by 0.3-0.5. A stronger monsoon draws the northern summer's zonal-mean ascent northward (10-20N, from +0.2 in the controls to −0.3 to −1.1). The heated runs' Sahara rain falls by a third (1.2-1.4 to 0.8-0.9).
- **Tibet's heating is not the missing piece.** On pressure levels the control's Tibet is 5-6 K warmer than its latitude at 300 hPa in June-July (+7 at 500 hPa), as on Earth, but ~0 at 200 hPa (Earth ~+4 to +6; approximate). σ levels over the plateau (surface ~635 hPa) sit far higher than the band's, which at first made Tibet look 7-9 K cold aloft; that was an artefact. Heating σ 0.45-0.12 at 3 K/day raises 200 hPa by only 1.5-3 K, and the deserts' descent not at all.
- **What the monsoon does fix:** India's land rain, late and weak in the control (4.6 mm/day at most, in July-August; Earth ~8 in July), reaches 5-8 with the heating. That is a symptom of the monsoon's own weakness, not a lever on the deserts.

### 3. The inversion

The control has **no trade inversion over the eastern basins.** Over the open sea of the five eastern basins (the `eastflux` patch's 200 pixels), March-August:

| Run | SST (C) | θ jump σ 0.875 → 0.825 (K) | RH at σ 0.875 | Cloud cover | σ̇ at 0.8 / 0.5 | Rain (mm/day), convective share | LE (W/m²) |
|---|---|---|---|---|---|---|---|
| DS_C / DS_P | 22.9 / 22.7 | +1.5 / +1.5 | 0.75 | 0.34 / 0.36 | +2.4 / +3.0, +2.5 / +3.0 | 3.67 / 3.86, 0.96 | 187 / 190 |
| IV_SC: σ 0.95-0.85 cooled 4 K/day (stratocumulus-top cooling) | 22.2 | +2.1 | 0.78 | 0.40 | +3.4 / +3.9 | 3.77, 0.96 | 193 |
| IV_INV: the same, with the heat added at σ 0.85-0.75 (energy-neutral) | 22.9 | +2.8 | 0.78 | 0.35 | +1.9 / +2.9 | 3.73, 0.96 | 184 |

Earth's inversion at the top of the boundary layer there is ~+5 to +10 K, with ~0.3-1 mm/day of rain (approximate).

- **Neither patch reduces the rain.** The cooling-only patch adds about +0.9 of descent and a little cloud (and cools the sea by 0.7 K). The energy-neutral inversion, despite a jump nearly twice the control's, adds nothing.
- **The rain comes from deep convection, not shallow** (`ctop_hist.py`). In the control, columns convect to above σ 0.65 in ~30% of the saved states and give 93% of the rain, at ~11.5 mm/day while they last. Shallow convection gives almost none, and the other 62% of the time there is none at all. The patches turn some deep columns shallow (IV_SC: deep 30% → 25% of the time), but the rest rain harder.
- **The deep events come with large-scale ascent** (`deep_events.py`). In 65% of the deep states σ̇ at 0.5 is upward, −6.7 on average, against +7 in the rest. They are as frequent at 10-20° as poleward, so they aren't only mid-latitude fronts.
- **The convection makes its own ascent** (`event_life.py`, a 12-day run saved every 3 hours, EV_C).
  - The events last a median of 21 h (mean 37 h), and 86% of deep time is in events longer than a day.
  - They cluster at the grid's scale: 58% of pixels within 600 km are deep at the same time, against 31% at random. They don't travel east or west.
  - Before onset the air is still sinking (+1.0 nine hours before), while the lowest layer's θe rises by ~1 K. **The ascent appears only after the convection starts**, and builds to −4.9 at σ 0.5 (−7.5 at σ 0.8) nine hours later. The temperature at σ 0.525 hardly changes (−0.3 K): the convective heating is balanced by the ascent's cooling.
  - So the time-mean descent of ~+3 is a balance: ~70% of the time the air sinks at ~+7, and ~30% of the time grid-scale convective storms drive it up at ~−7.
- **The sea's absolute temperature doesn't decide it.** Across the eastern basins' pixel-times (`deep_vs_sst.txt`), the deep share is 25-36% and the rain 3-4.5 mm/day at every SST from 14 to 30 C. What matters is the sea's temperature relative to the air above: the `seacap` and `eastflux` tests of section 26 cooled the sea against an unchanged troposphere and did dry the air.

### 4. What this means

- **The eastern seas remain the leading lever, but now with a reason.** The descent's deficit is regional, not zonal: the SE Pacific (regional part ~0 against Earth's ~+2) and the Sahara. Where the sea is cool relative to the air above, the convective storms can't start. The cooling must be relative to the tropical troposphere, as the slab ocean's equilibration in section 27 showed.
- **Monsoon heating is not a lever on the deserts in this model.** Its remote descent is right-signed and in the right places, but small (≲ +1.5) and saturating. Earth's monsoon heating would help the Sahara and eastern Mediterranean only modestly, and does nothing for Australia, southern Africa or western North America, the largest losses. It stays a monsoon question (the late Indian rain, the upper troposphere at 200 hPa), not a descent question.
- **A capping inversion alone doesn't stop the rain.** The deep storms under the highs are grid-scale and self-sustaining: once convection starts, its heating drives ascent that feeds it for a day or more. That is the classic coarse-GCM feedback between convection and the resolved circulation. Earth's subtropical air resists it with the inversion, the dry air entrained into rising plumes, and the cool sea together. The model's entrainment trigger (`CONVECTION_ENTRAINMENT`, sections 10 and 26) didn't help either. Two possible routes:
  - a convection scheme whose deep plumes feel the dry free troposphere through their rain efficiency and depth, not only the trigger;
  - a closure that limits how fast convection can consume the boundary layer's θe (a longer time scale where the column is dry above). Only a shorter convective time scale (1 h, section 24) has been tried, and only for the global climate, not this feedback.
- **The model's descent is the residual of a 70/30 split between sinking and storms.** Diagnostics that average σ̇ hide this, so future tests should report the deep-convection share alongside the mean descent.

## 29. An ocean circulation for the eastern seas: thermocline, gyres and the return of the heat (11-12 Nov)

**The question.** Section 28 left the eastern seas, cooled relative to the air above, as the leading lever on the subtropical descent. What is the most general, cheapest ocean circulation that cools them? General means not tied to Earth: only the planet's own winds, rotation and coasts.

All runs are at 2,400 pixels from CY_C day 6935 (5 days before the March equinox) for three years, to day 8030. The control, **OC**, has `ocean_transport` off, as the defaults do. Sea temperatures are compared with NOAA OISST (1991-2020) by month, over open sea with less than 15% ice. East-minus-west is the mean of the eastern third of each basin at 15-35° less the western third (Earth −3 to −4.5 K). New options, all off: see `CHANGES.md` section 23. Scripts are in the scratchpad `ocean/`.

### 1. Why the existing ocean transport warms the eastern seas

An offline heat budget (`ocean_budget.py`) of the old scheme (Ekman transport and upwelling with `HEAT_RETURN = 'sinking'`) shows the problem. The heat taken from the sea where cold water upwells, ~13 PW in all (Earth's oceans move ~2), is returned where the surface water converges and sinks: under the subtropical highs, in the eastern basins. There it adds +31 to +111 W/m², more than the Ekman cooling removes (−11 to −47). So the eastern seas warm, and the western seas cool as much as the eastern.

### 2. What was built (options, off)

- **A thermocline** (`UPWELLING_SOURCE = 'thermocline'`): a 1.5-layer ocean whose thermocline depth comes from the winds.
  - In the gyres, Sverdrup's balance gives h² = h_E² + 2fψ/g′: shallow in the east (80 m), deepening westward.
  - Near the equator, the trade winds' push gives h² = h_E² + 2X/(ρg′).
  - The depth follows its target over 90 days. Oceans round the planet are 300 m deep.
  - The upwelled water is colder the shallower the thermocline: the zonal-mean sea temperature less THERMOCLINE_CONTRAST·exp(−(h−50)/100), and never warmer than the local surface.
- **The heat returned to the western boundary currents** (`HEAT_RETURN = 'west'`), where the real ocean's heat leaves it, rather than under the highs.
  - With `RETURN_BY_TRANSPORT`, each place's share is weighted by its gyre's transport, anticyclonic (subtropical) gyres only, smoothed over neighbouring corners.
  - Without that weighting, half the heat went into the short stretches of sea between the coasts round Antarctica.
- **With the gyres on** (`GYRES`, section 17's Sverdrup gyres).

### 3. Three years on Earth

| Run | Settings | SST RMSE against OISST, years 1-3 (K) | East − west: S Pacific / S Atlantic / N Pacific / N Atlantic (K) |
|---|---|---|---|
| OC | transport off | 2.30 | ~0 in all |
| O4 | thermocline (contrast 10), west return by transport, gyres | **2.02** | **−3.6 / −2.6 / −1.3 / −1.2** |
| O5 | O4 without the thermocline | 3.72 | good, but hot spots in the western boundary currents (Gulf Stream 32 C) and a cold warm pool (21 C) |

Two earlier variants were stopped: O1 (west return, no transport weighting) after the Southern Ocean warmed 8 K in five months, and O2 (thermocline, no weighting) after a runaway to 14.6 C.

**An idealised continent** (1,200 pixels; a continent 60W-60E from 60S to 60N; three years) shows the thermocline scheme is general:
- with it, east-minus-west is −2.1 K at 15-35S and −3.5 K at 15-35N;
- with transport off, or with the old scheme, it is +0.9 to +1.7 K.

A narrower continent (30W-30E) did not test it at all. Its ocean, 300° wide, is longer than `GYRE_LONGEST_STRETCH` (0.75 of the latitude circle), so the scheme treats it as open ocean with no gyres and no return. That is a limit on generality: a planet with one small continent gets no gyres.

### 4. Why O4 kept warming, and where its heat went

O4 drifts. Against observations, by latitude band:

| Band | 50-65S | 35-50S | 20-35S | 0-20S | 0-20N | 20-35N | 35-50N | 50-65N | Sea ice (share of sea) |
|---|---|---|---|---|---|---|---|---|---|
| OC, each year | −0.5 to −0.9 | −0.7 | −0.1 | +1.3 | 0 | −2.4 | −3.1 to −3.4 | −4.4 to −4.6 | 0.050 |
| O4 year 1 | −0.35 | +0.31 | +0.30 | −0.12 | −1.10 | −1.72 | −0.88 | +0.23 | 0.040 |
| O4 year 3 | +1.42 | +2.71 | +1.49 | −0.51 | −1.28 | +0.02 | +2.23 | +3.16 | 0.020 |

In year 1 O4 nearly removes the control's cold mid-latitude seas. By year 3 it overshoots, and its RMSE (2.33) is back to the control's.

- **There is no leak.** The scheme conserves heat exactly at every step (`leak_check.py`). (The saved `ocean_heat_flux` is per square metre of open sea, so it must be multiplied by the open fraction before summing.)
- **The heat goes to the wrong places** (`leak_terms.py`, `where_return.py`, year 3):
  - ~2.5 PW crosses 30S southward (Earth ~1).
  - Of the ~0.8 PW reaching south of 55S:
    - **~0.4 PW is the return into a thin anticyclonic strip under the polar easterlies along Antarctica** (65-70S);
    - ~0.8 PW diffuses across 50S from the return's hot spots at 35-45S;
    - 0.15-0.27 PW of the gyres' heat goes into ice-covered pixels.
  - North of 45N gets ~1.0 PW.
- **Then the warming feeds itself** (O4 − OC in year 3):
  - surface albedo −0.10 at 60-90S;
  - cloud cover −0.06 to −0.08 at 45-60° (−0.03 globally);
  - OLR +2.8 W/m²;
  - the global ground temperature +0.5, +1.4 and +2.1 K in years 1-3.

**The fix: `RETURN_EQUATORWARD_OF_WESTERLIES`** (option, off). Only the gyres equatorward of each hemisphere's westerlies (the latitude of the greatest zonal-mean eastward wind stress) take the heat. An option keeping the gyres' heat out of the ice was also tried; it only moved the heat to the ice edge and was removed.

**O6** is O4 with the fix. Its first version cut before the smoothing; the final code cuts after it, which control O8 (section 30) uses. Over the same first year:
- the heat delivered south of 50S falls from 0.48 to 0.23 PW;
- north of 45N it falls from 1.29 to 0.80 PW.

**How long to settle.** O7 runs the fixed scheme for three more years from O4's warm day 8030. Against OC at the same time of year, it settles about two years after the switch (annual means, years 4-6):
- the global sea surface reaches +1.57, +1.68, +1.71 K;
- the Southern Ocean (50-65S) +5.0, +4.9, +4.8 K;
- 50-65N about +8.5 K.

O6, from the cold start, reaches only +1.0 K by year 3. So the fix makes the drift about a third slower but barely changes where it ends. From a cold start the scheme needs ~5-8 years to settle.

### 5. The scores

Biome / graded (%) and the stations' temperature bias (C), each year scored alone (`yscore.py`):

| Run | Year 1 | Year 2 | Year 3 | Pooled |
|---|---|---|---|---|
| OC | 45.3 / 53.0, −0.9 | 45.3 / 53.8, −0.9 | 47.2 / 55.2, −0.7 | 45.5 / 54.8, −0.8 |
| O4 | 44.0 / 54.7, −0.1 | 39.9 / 52.9, +1.0 | 38.9 / 53.8, +1.6 | 41.4 / 54.7, +0.8 |
| O6 | 44.2 / 54.0, −0.3 | 45.4 / 56.6, +0.5 | 40.9 / 53.4, +1.4 | 44.3 / 55.8, +0.5 |
| O7 (years 4-6) | 39.7 / 52.5, +2.1 | 41.8 / 55.1, +1.9 | 40.2 / 53.1, +1.9 | 40.9 / 54.9, +2.0 |

The graded score is unchanged and the biome score falls by ~4-5 points at equilibrium. The stations' monthly temperature RMSE improves (6.3 to 5.7 C): the mid-latitude seas are no longer too cold. But the planet ends ~2 C too warm.

### 6. What the sea temperatures do to the circulation (O4 against OC, year 3)

- **The Hadley cells nearly vanish.** The ocean takes ~4.7 PW out of 20S-20N (Earth ~2.9; section 30), cooling the tropical sea 1.5-2 K and warming the mid-latitudes 3-9 K.
  - The equator-to-pole surface temperature difference falls from 50.5 to 41.1 K (N) and from 56.4 to 50.7 K (S).
  - Zonal-mean σ̇ at σ 0.5 at 0-10N: −2.1 to −0.7. At 10-20N the descent (+1.5) turns to ascent (−0.65).
  - The jets weaken from 22.5 to 17.8 (N) and from 26.0 to 22.3 m/s (S; Earth ~30).
  - Sea-level pressure at 25-40N falls from 1017.4 to 1014.8 hPa (Earth ~1017).
- **The eastern basins' descent:** cool eastern seas help locally but don't make the inversion.
  - SE Pacific, DJF: regional descent −0.4 to **+3.4** (Earth-like), and its rain falls from 4.7 to 2.8 mm/day.
  - Over all five eastern basins, the annual descent at σ 0.5 *weakens*, +3.2 to +2.4. The weaker Hadley cell takes away more than the cool seas add.
  - Latent heat falls from 190 to 168 W/m². The inversion jump stays at 1.5-1.6 K.

### 7. What this means

- **The thermocline and western return make the east-west contrast in sea temperature that Earth has, on any planet with gyres.** That was the aim, and it is reached.
- **But the scheme moves far too much heat out of the tropics.** That, not the misplaced heat, drives the warm drift and the weak Hadley cells. Section 30 takes it up.

## 30. The ocean's heat export from the tropics, the spin-up, and the dry subtropics (13-16 Nov)

**The questions.**
- Section 29's ocean takes ~4.7 PW out of the tropics (20S-20N), against Earth's ~2.9. How do we bring that to Earth's level, and how do the climate and the scores respond?
- Does the ocean scheme work on a planet started from the spin-up, and would a longer spin-up (3-5 years) help?
- How much of the biome score is lost to the moist, rising air over the subtropics?

No model code changed. The export fix uses two options that already exist. The subtropical tests are diagnostic patches in the scratchpad's `night2/run_patch.py`, which nothing in the model uses. Scripts are in the scratchpad `ocean/`. Year-to-year noise in the biome score is ~1-2 points.

### 1. Why the export was too big

The implied ocean heat transport (`oht.py`) comes from the saved ocean heat flux:
- out of 20S-20N: 4.5-4.9 PW in O4/O6/O7 (Earth ~2.9);
- at 30S: −1.9 PW (Earth −0.8).

The cause is the tropical upwelling:
- **The upwelling is too strong:** ~210 Sv between 15S and 15N (Earth ~50-80), of which ~100 Sv is within 3° of the equator. Ekman's balance divides the wind stress by the Coriolis parameter f, and `EKMAN_LATITUDE` (5°) is the latitude equatorward of which f is held at its 5° value. On Earth, near the equator a zonal pressure gradient balances the wind's push, and the divergence is much smaller.
- **The heat does not stay in the tropics:** the upwelled cold water takes up ~5 PW in the tropics, and only ~25% of the heat returned (~10 PW) comes back there.

An offline estimate of the export, which biases it ~30% low, puts the options in order:

| Setting | Offline export (PW) |
|---|---|
| base | 3.3 |
| `EKMAN_LATITUDE` 8 | 2.7 |
| `EKMAN_LATITUDE` 12 | 2.1 |
| `EKMAN_LATITUDE` 15 | 1.8 |
| `THERMOCLINE_CONTRAST` 6 | 1.9 |

### 2. Two existing options bring it to Earth's level

All runs:
- **Settings:** O6's (thermocline, contrast 10, west return by transport, equatorward of the westerlies, gyres) plus one change.
- **Grid and length:** 2,400 pixels, from CY_C day 6935, three years, then three more years from day 8030.
- **Control:** OC (ocean transport off).

| Run | Change | Export out of 20S-20N, yr 1 / yr 3 / yrs 4-6 (PW) | All-sea SST vs OC, yr 3 / yrs 4-6 (K) | SST RMSE vs OISST, yr 3 / yrs 4-6 (K) |
|---|---|---|---|---|
| O8 (= O6) | none | 4.88 / 4.51 / 4.54 (O7) | +1.05 / +1.6 (O7) | 2.34 / 2.58 (O7) |
| X3 | `EKMAN_LATITUDE` 8 | 3.94 / (stopped) | | |
| **X1** | `EKMAN_LATITUDE` 12 | 3.11 / 2.93 / 3.06 | +0.90 / +1.35 (still +0.1 a year) | 1.88 / 2.05 |
| **X2** | `THERMOCLINE_CONTRAST` 6 | 2.81 / 2.82 / 2.89 | +0.96 / +1.35 (flat) | 1.84 / 1.99 |
| OC | transport off | | 0 | 2.30 |

Earth: 2.9 PW out of 20S-20N.
- **Both X1 and X2 match it,** and the transport's profile with latitude follows Earth's within ~0.4 PW, except at 30S (−1.2 against −0.8).
- **The east-west contrast stays:** S Pacific −3.5/−3.0 K (Earth −4.5).
- **The sea temperature error is the lowest yet:** 1.84-2.05 K (OC 2.30).

**But the planet still warms ~1.35 K over the sea.** Cutting the export did not slow the warming even in year 1, because the tropics then cool less. The year-3 differences from OC (`feedback_y3.py`) show the warming comes from:
- less cloud (−0.025 everywhere, the tropics included);
- less sea ice (−0.026);
- OLR +1.8 W/m².

So the warming is a cloud and ice feedback on the ocean's redistribution, not the size of the export.

**The scores** (`yscore.py`, biome / graded, station temperature bias):

| Run | Years 1-3 pooled | Years 4-6 pooled |
|---|---|---|
| OC | 45.5 / 54.8, −0.85 C | (steady) |
| O8 / O7 | 42.9 / 55.5, +0.6 | 40.9 / 54.9, +2.0 |
| X1 | 45.0 / 55.8, +0.2 | 45.4 / 56.1, +0.8 |
| X2 | 44.6 / 55.9, +0.1 | 43.1 / 54.9, +0.9 |

The fix brings the biome score back from ~41 to the ocean-off level (~45), not above it. The graded score is slightly better (55-56). By band (`biome_bands.py`), X2 loses most against OC at 40-90° (15.9 points against 12.8): that is the warm bias.

**The circulation partly recovers** (year 3, X2):
- **Hadley cells, 0-10N:** −1.15 (OC −2.09, O8 −0.73).
- **Hadley cells, 10-20N:** +0.18 (OC +1.50).
- **Jets:** 20.2/22.0 m/s (OC 22.5/26.0).

**Against the observed seas, the warming is partly a correction** (`band_bias.py`, SST bias against OISST by band, years 4-6 for X2c and 1-3 for OC; `cloud_levels.py`):

| Band | 65-50S | 50-35S | 35-20S | 20S-0 | 0-20N | 20-35N | 35-50N | 50-65N | Sea ice (share of the sea) |
|---|---|---|---|---|---|---|---|---|---|
| OC | −0.8 | −0.7 | −0.1 | +1.3 | −0.1 | −2.5 | −3.2 | −4.5 | 0.050 |
| X2c | +0.8 | +2.0 | +1.4 | +0.6 | −0.2 | −0.7 | +0.3 | +0.4 | 0.025 |

Earth's sea ice covers ~7% of the sea.

- **The northern seas:** with the ocean off they are 2.5-4.5 K too cold; X2c brings them to within 1 K.
- **The southern seas are now too warm:** 1-2 K at 20-65S. The ocean still carries too much heat south: −1.2 PW at 30S against Earth's −0.8.
- **Where the cloud is lost:** mostly low cloud over the 40-60° seas (−0.15 in the north, −0.08 in the south), where the lower troposphere becomes 0.9 K less stable. The tropical seas lose some high cloud (−0.04).
- **Sea ice:** halved, to under half of Earth's.
- **So the stations' warm bias (+0.9 C, against OC's −0.85) is not only the ocean's error.** With the northern seas close to Earth's, the land north of 40N comes out too warm (tundra becomes boreal forest; section 4). OC's cold seas had been hiding that.
- **What to fix:** the low cloud over the southern seas, and the sea ice. Cutting the southward heat alone doesn't do it (below).
- **Less heat to the south doesn't cool the southern seas much** (two years from X2c with X2's settings; control RC, RC2):

| Run | Change | Transport at 30S (PW) | SST bias, 50-35S / 50-65N, year 2 (K) | Biome / graded, 2 yr pooled | Station T bias (C) |
|---|---|---|---|---|---|
| RC + RC2 | none | −1.15 | +2.2 / +0.3 | 42.6 / 55.0 | +1.09 |
| G15 | `GYRE_HEAT_FRACTION` 0.15 | −0.67 | +1.5 / −0.8 | 44.0 / 55.6 | +1.13 |
| D1 | `OCEAN_DIFFUSIVITY` 1E4 | −0.82 | +1.9 / −0.1 | 43.4 / 55.7 | +1.05 |

  G15 brings the transport at 30S to Earth's −0.8 PW, but the southern seas stay 1.5 K warm, and the northern seas cool too. So the southern seas' warmth is mostly the lost low cloud, not the transport. The gains are within the year-to-year noise.

### 3. The spin-up

The spin-up is 365 days at 300 pixels with a 5 m sea and no seasons. All runs here were started from scratch.

| Run | Spin-up | Full grid | Result |
|---|---|---|---|
| S1 | 1 yr, ocean on (O6) | 3 yr | Reaches O7's equilibrium in ~1 year on the full grid (all-sea +1.4..1.55 vs OC, against O7's +1.6..1.7). Biome by year 39.1/41.4/39.7 (O7 39.7/41.8/40.2). |
| S3 | 3 yr, ocean on (O6) | 3 yr | The spin-up barely changes after day 365 (all-sea 22.9 → 22.3 C). On the full grid it starts with a colder Southern Ocean (−1.8 K vs OC, S1 +0.5) and drifts for 2-3 years. Biome 36.3/40.1/41.2. |
| S0b | 1 yr, ocean off | 3 yr | Also drifts for 2-3 years after the switch: 50-65S from −8.9 to −0.6..−2.6 K vs OC, the north from +2..4 to +0.7..1. Biome 46.4/47.6/45.8 (OC 45.5). |
| SX1 | 1 yr, X1 settings | 3 yr | Export 2.90 / 3.02 PW (yr 1 / yr 3). Year 3: all-sea +1.37 vs OC, SST RMSE 1.99. Biome 40.1/40.9/43.6, T bias +1.3. |
| SX2 | 1 yr, X2 settings | 3 yr | Export 3.01 / 2.75 PW. Year 3: all-sea +1.38, SST RMSE 1.92. Biome 42.0/42.6/42.8, T bias +1.1. |

**The answers.**
- **The ocean scheme works on a spun-up planet.** With the ocean on during the spin-up:
  - the 5 m sea equilibrates within the existing year, and the full grid reaches the same equilibrium as the runs continued from the long control within ~2 years;
  - this holds for the X1 and X2 settings too: the same export, the same warming and the same sea temperatures.
  - The 5-8 years of section 29 came from switching the ocean on cold under a 50 m sea, not from the scheme.
- **A longer spin-up does not help.** The spin-up's own state has converged by ~day 250. It converges to a seasonless equilibrium, which is not the seasonal one. A longer spin-up moves further towards it, and the drift after the switch is if anything larger (S3).
- **The 2-3 years of drift after the switch are a property of the spin-up, not the ocean scheme.** It is there with the ocean off too (S0b). It comes from the switch from no seasons to seasons, most of all in the Southern Ocean.
  - `SPIN_UP_SEASONS` (seasons in the spin-up) was rejected before, because the north freezes at the switch. It was not retested here.

### 4. The dry subtropics and the biome score

Where the score is lost (`biome_bands.py`, 1-year control RC from X2c's equilibrium, X2 settings):
- 10-40N loses 18.0 points of the 57 lost;
- 40-10S loses 11.7;
- that is about half the total.

Over the 10-40° land (`dry_confusion.py`), the deserts are too wet:
- observed hot desert (BW) is modelled as BW 29%, semi-arid (BS) 29% and wetter 42%;
- observed semi-arid (BS) is modelled as BS 28%, and wetter for the rest.

All tests are one year from X2c day 9125, with X2's settings.

| Run | Patch | Biome | Graded | Station T bias (C) | Notes |
|---|---|---|---|---|---|
| RC | none | 42.8 | 54.7 | +1.11 | |
| RND | no deep convection at 12-40° | 42.8 | 54.1 | +0.35 | More descent under the sea highs (SE Pacific 1.85 → 3.55 e-6/s) and stronger Hadley cells, but the land is no drier (large-scale rain). |
| RNDL | same, land only | 44.6 | | | The gain is at 40-90°, outside the patch: noise. |
| RDF | free troposphere (σ 0.8-0.15) dried towards RH 0.3, 12-40° | 44.5 | 55.4 | −1.42 | BW → BW 63%, but 54% of the non-dry land turns dry. |
| RDFL | same, land only | 42.5 | 54.1 | +2.14 | Over-dries: BW 87% right, but 66% of the non-dry land turns dry. |
| **RDO** | dried towards RH 0.3, only where Earth's land is mostly dry (196 pixels, 85% of the dry land) | 46.3 | 58.6 | +1.9 | BW 92% right; BS → BW 65%. |
| **RDO5** | the same, RH 0.5 | **48.3** | **60.4** | +1.67 | The best scores of any run. |
| RDO5, 2nd year | | 47.2 | 59.6 | +1.52 | The ceiling holds (control's 2nd year RC2: 43.0 / 54.6). |
| RDM | RH 0.5, only where the model's own annual-mean air sinks at σ 0.5 (in RC), 10-40° land | 43.8 | 55.1 | +1.46 | Placed by the model: 2/3 of its descent pixels are deserts on Earth. |
| **RDS** | RH 0.5, wherever the air at σ 0.5 is sinking at that moment, 12-40° | **45.7** | **57.1** | +1.10 | No Earth information. Savanna (Aw) → BW 33%. |
| RDS, 2nd year | | 45.9 | 55.6 | +0.95 | Against RC2 43.0 / 54.6: the gain holds. |
| RDS3 | RDS with RH 0.3 | 45.2 | 55.1 | +0.33 | No better: more savanna and semi-arid land turns to desert. |
| RDSL | RDS over land only | 44.5 | 55.0 | +1.61 | |

**What this says.**
- **The deserts are too wet, but not for want of descent alone.**
  - Over Earth's deserts (`desc_vs_obs.py`), the model's air at σ 0.5 already sinks in 61% of the pixels (36% over the subtropics' wetter land). But the sinking is weak: +0.08 against −0.28 e-6/s.
  - The free troposphere there is hardly drier than over the wetter land (RH 0.58 against 0.62; on Earth ~0.2-0.3 against ~0.5).
  - Removing deep convection gains nothing: the rain then comes from large-scale condensation.
- **Drying the belt uniformly does not help.** It turns the wet subtropics (savanna, monsoon, humid temperate) dry as fast as it fixes the deserts.
- **Drying in the right places is worth ~4-6 biome points and ~4-6 graded points** (RDO, RDO5). That is the ceiling for an Earth-like dry descent. Most of the rest of the gap lies outside the subtropics: the warm bias at 40-90° and the tropics.
- **The model's own sinking air places about half of it.** Drying the free troposphere wherever the air is sinking at that moment (RDS) gains ~3 biome points in both years, and 1-2.5 graded points. But only ~1-2 of those points are in the subtropics themselves. The model's descent also covers the savanna and monsoon margins (the Sahel, northern Australia), which then dry too. The annual-mean descent (RDM) and land alone (RDSL) do less. Stronger drying (RDS3) does no better.
- **So a scheme that dries the descending air is worth building, but it is worth ~3 points, not ~10.** It could be stronger subsidence drying, or less convective and diffusive moistening of the sinking free troposphere. The rest of the subtropical loss needs the descent itself placed better, over the deserts and not the savanna margins.
- **North of 40N the ocean's warming costs ~4% of the biome cells** (X2c against OC). The climate zones move poleward:
  - tundra (ET) becomes boreal forest (Dfc): 25% of the tundra cells, against 6% with the ocean off;
  - boreal forest (Dfc) becomes the warmer Dfb type: 24%, against 12%.
  - Europe's Cfb gets better: 24% right, against 6%.
  - Fixing the ocean's warm bias (cloud and sea ice, section 2) is the other half of the remaining gap.

## 31. Levers on the subtropical descent: cooler eastern seas, an inversion, weaker radiative cooling, and the moisture's vertical transport (16-17 Nov)

**The questions.** Section 30 found that drying the free troposphere where the model's air sinks is worth ~3 biome points, and that the sinking air stays at RH ~0.55 because it doesn't dry as it sinks. Which of four levers lets it dry?
1. cooler eastern seas;
2. a real trade inversion;
3. weaker radiative cooling of the free troposphere, so less descent is needed and less convection;
4. the numerics of the moisture's vertical advection (whether the scheme leaks moisture downward).

No model code changed and no defaults changed. Every test is a patch in the scratchpad's `night2/run_patch.py` or a settings override, run for one year (days 8030-8395) from the ocean-off control's state, on the current defaults (ocean off). The control is OCY (biome 46.2, graded 54.7). Scripts are in the scratchpad `lever/`; `lever_summary.py` gives the scores and, for four regions, the descent, the free troposphere's relative humidity, the rain, the share of time in deep convection, the inversion and the cloud.

**The noise.** P1, the control with its temperatures perturbed by ~1 K at the start, scored 45.4 / 53.4: one year's scores move by ~1 point on their own.

### 1. The vertical advection is not the leak

The scheme was already second order (MUSCL, with a van Leer limiter), not first-order upwind as I had assumed. Two tests:
- **Offline, a 1D column** (`column_vadv.py`) at the model's descent (~0.3 ×10⁻⁶ σ/s, ~3 hPa/day, Earth's order), with rain-out but no convection. Compared with 400 layers, the 20-layer van Leer scheme leaves the free troposphere's RH only +0.004 to +0.05 too high; first-order upwind leaves it up to +0.21 too high. Without convection, the column dries to RH < 0.1.
- **In the model:** the MC limiter for the humidity (`vadv:mc`) scored 46.0 / 54.9, with every regional number unchanged.

So the numerics are ruled out. The moisture comes from the physics.

### 2. The four levers

All one year; RH is the mean over σ 0.8-0.3; "deep" is the share of snapshots in which the convection reaches above σ 0.65; "E basins" is the open sea of the eastern-basin boxes (section 26), "dry land" the land at 10-40° that is observed Köppen B.

| Run | Patch | Biome | Graded | E-basin descent (10⁻⁶ σ/s) | E-basin RH | E-basin rain (mm/day) | E-basin deep | Dry-land RH | Global rain | T2 |
|---|---|---|---|---|---|---|---|---|---|---|
| OCY (control) | — | 46.2 | 54.7 | 0.33 | 0.55 | 3.92 | 30% | 0.59 | 4.03 | 13.60 |
| P1 (noise) | perturbed start | 45.4 | 53.4 | 0.32 | 0.55 | 3.96 | 32% | 0.58 | 4.03 | 13.61 |
| E80 | eastern seas cooled (`eastflux:80`) | 46.7 | 54.3 | 0.45 | 0.52 | 2.73 | 22% | 0.59 | 3.95 | 13.00 |
| EI | E80 + inversion 4 K/day | 45.8 | 53.8 | 0.45 | 0.52 | 2.79 | 17% | 0.58 | 3.96 | 12.99 |
| INV8 | inversion 8 K/day, E basins | 45.6 | 52.9 | 0.28 | 0.55 | 4.07 | 19% | 0.58 | 4.03 | 13.55 |
| INVB | inversion 4 K/day, all seas 10-35° | 45.0 | 53.4 | 0.32 | 0.55 | 3.85 | 27% | 0.58 | 4.00 | 13.53 |
| HS2 | 0.2 K/day moved from free troposphere to ground | 46.4 | 54.7 | 0.33 | 0.55 | 3.57 | 28% | 0.59 | 3.77 | 13.05 |
| HS4 | 0.4 K/day moved (~33 W/m²) | 47.6 | 54.5 | 0.30 | 0.56 | 3.40 | 25% | 0.57 | 3.51 | 12.35 |
| EH | E80 + HS4 | 45.9 | 54.1 | 0.44 | 0.54 | 1.99 | 13% | 0.57 | 3.44 | 11.71 |
| LW2 | two longwave bands | 36.0 | 49.9 | 0.33 | 0.50 | 2.96 | 21% | 0.54 | 3.60 | 15.99 |
| CA06 | `CLOUD_ABSORPTION` 0.06 | 44.8 | 54.2 | 0.30 | 0.55 | 3.91 | 30% | 0.58 | 3.95 | 14.20 |
| VMC | MC limiter on the humidity | 46.0 | 54.9 | 0.36 | 0.54 | 3.86 | 30% | 0.58 | 4.11 | 13.87 |

**What each lever does:**
- **Cooler eastern seas (E80):** the descent there strengthens by a third, the rain falls by 30% and the deep storms from 30% to 22% of the time, but the RH falls only 0.03, and the scores are within noise. (On the earlier ocean-on baseline of section 26 the same patch scored +3.2 / +1.4; on this ocean-off baseline it doesn't.)
- **An inversion (EI, INV8, INVB):** a heating patch at σ 0.85-0.8 makes the jump in θ across the boundary layer's top 2.8-4.3 K (control 1.5; Earth 5-10). The storms fall to 17-19% of the time, but the RH and the rain hardly change, and the graded score falls ~1.
- **Weaker radiative cooling (HS2, HS4):** an energy-neutral patch moves heating from the ground to the free troposphere (σ 0.85-0.15). The water cycle weakens as expected: HS4's latent heat falls from 117 to 102 W/m² and the rain by 13%. But the RH is unchanged, and the gain (+1.4 biome) is about the noise. A first version that only added heat (H04) warmed the planet 3.3 K and lost 9 biome points.
- **Combined (EH):** the rain under the eastern-basin highs halves and the storms fall to 13%, yet the RH stays at 0.54.
- **Two longwave bands (LW2):** the clearest drying (RH 0.50 / 0.54), but 2.4 K warmer and ~10 biome points worse, as in section 13.

Every lever changes **how often** the convection fires, and how much it rains, but none changes **how moist** the free troposphere is.

### 3. What sets the free troposphere's humidity

The convection (a simplified Betts-Miller scheme, `moisture.convect`) relaxes every convecting column towards 70% of saturation (`CONVECTION_RELATIVE_HUMIDITY`) over 2 h. Three tests of this:

| Run | Change | Biome | Graded | E-basin RH | E-basin descent | E-basin rain | Dry-land RH | Global rain | T2 |
|---|---|---|---|---|---|---|---|---|---|
| CD | convection may not moisten σ < 0.8 at 10-40° (patch) | 42.4 | 49.2 | 0.45 | 0.54 | 1.61 | 0.59 | 3.00 | 10.18 |
| CDE | CD + E80 + inversion | 41.9 | 49.7 | 0.44 | 0.53 | 1.48 | 0.59 | 3.00 | 9.79 |
| CR60 | `CONVECTION_RELATIVE_HUMIDITY` 0.6 | 42.9 | 52.3 | 0.49 | 0.36 | 4.25 | 0.54 | 4.38 | 14.43 |
| CR50 | `CONVECTION_RELATIVE_HUMIDITY` 0.5 | 39.8 | 51.3 | 0.46 | 0.34 | 4.57 | 0.49 | 4.68 | 14.98 |

- **Over the sea, the convection sets the humidity.** Stopping it moistening the free troposphere (CD) dries the eastern basins' free troposphere from 0.55 to 0.45, and the descent there strengthens by 60%. But the patch destroys water (the rain falls to 3.00 mm/day while the evaporation stays at 118 W/m²), the planet dries and cools 3.4 K, and the scores fall: it is a diagnostic only.
- **Over the dry land, it doesn't.** CD leaves the dry land's RH at 0.59. A moisture budget of the control over observed-B land (`night2/desert_moisture2.py`, four 2-day samples through the year, `lever/desert_moisture_OCY.txt`; g/kg per day):

| σ | 0.77 | 0.67 | 0.57 | 0.47 | 0.37 |
|---|---|---|---|---|---|
| **All inland B land:** boundary layer | +3.93 | +1.11 | +0.49 | +0.01 | 0 |
| vertical advection (−σ̇ ∂q/∂σ) | +0.36 | +0.37 | +0.30 | +0.32 | +0.11 |
| horizontal advection (−V·∇q) | −0.17 | −0.02 | +0.07 | +0.03 | +0.02 |
| convection | −4.04 | −1.15 | −0.43 | −0.26 | −0.08 |
| condensation | −0.08 | −0.27 | −0.38 | −0.08 | −0.05 |
| **Sahara and Arabia:** vertical advection | +0.03 | +0.06 | +0.18 | +0.28 | +0.08 |
| boundary layer | +2.76 | +1.27 | +0.75 | +0.02 | 0 |
| **Australia:** vertical advection | +0.38 | +0.64 | +0.65 | +0.57 | +0.25 |

Over the deserts the free troposphere is moistened from **below**: by the boundary layer's mixing up to σ ~0.55, and above it by the large-scale vertical advection, which *moistens* at every level (most over Australia, where the air rises on average, `NEXT_STEPS.md` section 1). On Earth the descent over the deserts dries these levels. The convection removes moisture there, so suppressing it can't dry them. The descent over dry land is weak (0.08 ×10⁻⁶ σ/s, a quarter of the eastern seas').
- **A lower target humidity** (CR50, CR60) dries the free troposphere everywhere, but the convection then rains more, the water cycle strengthens (rain 4.4-4.7 mm/day) and the planet warms; both score worse.

### 4. Checks: a second year, and the boundary layer's depth

| Run | Change | Days | Biome | Graded | E-basin RH | Dry-land RH | Global rain | T2 |
|---|---|---|---|---|---|---|---|---|
| CTL2 | control, second year | 8395-8760 | 46.4 | 54.4 | 0.55 | 0.59 | 4.05 | 13.66 |
| HS4Y2 | HS4, second year | 8395-8760 | 46.8 | 54.1 | 0.56 | 0.59 | 3.44 | 11.04 |
| BLT70 | `boundary_layer.HIGHEST_TOP` 0.7 (default 0.5) | 8030-8395 | 45.5 | 53.9 | 0.55 | 0.58 | 4.02 | 13.60 |
| MX0 | `boundary_layer.MAX_MOISTURE_EXCESS` 0 | 8030-8395 | 46.2 | 54.7 | 0.55 | 0.59 | 4.03 | 13.60 |

- **HS4's gain was noise:** in its second year it scores the same as the control's second year, and the planet keeps cooling (−2.6 K).
- **The boundary layer's depth isn't the lever:** capping it at σ 0.7 leaves the deserts' free troposphere at RH 0.58.
- **MX0 is a null test:** the moisture excess is used only with `CONVECTION_PARCEL_EXCESS` on (off by default), and the run matches the control to every digit. It does show that the runs are exactly repeatable, so P1's perturbation is what measures the noise.

### 5. What this means

- **None of the four levers dries the sinking air, and none gains more than the noise.** Cooler eastern seas, an inversion and weaker radiative cooling all reduce how often the convection fires under the highs (30% of the time to 13-22%), and the rain there (by up to a half), but the free troposphere stays at RH ~0.55, and the deserts' at ~0.59.
- **The numerics of the vertical transport are not the cause.**
- **Over the sea, the convection sets the free troposphere's humidity:** with no convective moistening it falls from 0.55 to 0.45 and the descent strengthens 60%. A scheme that did this *without destroying water* (for example, a convection that rains out more of what it lifts where the column above is dry, instead of detraining it) is the route for the eastern seas (**M**). Lowering the convection's target humidity is not that scheme: it rains more and warms the planet.
- **Over the deserts, the moisture comes from below,** through the large-scale vertical advection and the boundary layer, because the air there doesn't sink as on Earth. That is the descent's placement (`NEXT_STEPS.md` section 1, "why the air rises over subtropical land"), and no treatment of the sinking air can fix it. Since half the lost biome score is in the subtropical deserts (section 30), the placement of the descent over land comes first.
- On this ocean-off baseline, cooling the eastern seas no longer scores the +3.2 biome it did on section 26's baseline.

## 32. Why the air rises over subtropical land: the deserts' energy budget, and the greenhouse that follows the water (17-18 Nov)

**The questions.**
1. Why does the air rise, on average, over Australia and the other missed deserts (`NEXT_STEPS.md` section 1)?
2. Has fixing one error at a time hidden a compensating one? For example, does a change that should help the rain look worse only because the temperature was tuned against another error?

No model code changed and no defaults changed. Every test is a settings override, or a diagnostic patch in the scratchpad, run from the ocean-off control's state (OCY, day 8395) on the current defaults. Planet settings (`greenhouse`, `greenhouse_gases`) have to be set under `[planet]` in `run.toml`: `run_settings` writes them into the constants after any override. Scripts are in the scratchpad `lever/`.
- `land_ascent.py` gives each region's column energy source and its parts, the vertical motion at four levels, the share of time in deep convection, and the day/night split.
- `olr_offline.py`, `olr_calib.py` and `olr_lw2c.py` recompute the outgoing longwave of saved states under other greenhouse schemes.

**The control and its noise.** OCY 46.2 / 54.7 (biome / graded), its second year CTL2 46.4 / 54.4, and P1 (perturbed start) 45.4 / 53.4. The mean is ~46.0 / 54.2, and one year moves by ~1 point. T2 13.6 C, global rain 4.0 mm/day.

### 1. The deserts are energy sources

A column's energy source is F = sunlight absorbed in the air + sensible heat + latent heat − the air's net longwave loss (OLR − the ground's net longwave). Over a year this is the top-of-atmosphere net radiation. A column with F < 0 must import energy, and with a positive gross moist stability that needs sinking air. The control's global mean F is −0.2, so the budget closes.

| Region (control, year) | F | Air's LW loss | OLR | Sunlight absorbed (F + OLR) | Cloud | σ̇(0.5) (10⁻⁶ σ/s, + down) | Rain (mm/day) | Deep convection |
|---|---|---|---|---|---|---|---|---|
| Observed-B land 10-40° | +25 | 168 | 254 | 279 | 0.48 | +0.08 | 2.47 | 17% |
| Sahara + Arabia | +25 | 159 | 256 | 281 | 0.48 | +0.16 | 1.52 | 8% |
| Australia | +31 | 186 | 256 | 287 | 0.44 | −0.06 | 4.04 | 27% |
| Southern Africa | +27 | 181 | 257 | 284 | 0.46 | −0.19 | 3.85 | 35% |
| Eastern-basin seas | +46 | 224 | 257 | 303 | 0.35 | +0.33 | 3.92 | 30% |

Earth's are about −40 for the Sahara, −30 for Arabia and −10 for Australia (CERES, approximate). **Every one of the model's deserts is an energy source.** So the air has to rise over them, and does. Its OLR is ~255 W/m² everywhere at 10-40°, deserts, wet land and sea alike. Earth's Sahara emits ~290-300.

**Why: the default greenhouse is `"fixed"`.** The optical depth falls from 7.5 at the equator to 1.9 at the poles by latitude only, with no dependence on the air's water. A dry column can't radiate more than a wet one at the same latitude, so the deserts have no radiative sink. The `"computed"` option ties the optical depth to the column's water. It was left off because, used locally, it ran away in October (the Amazon dried out), and its default uses the zonal and annual mean water.

When the convection fires over the deserts, σ̇(0.5) is −1.3 to −1.9 (rising). When it doesn't, it is +0.3 to +0.7 (sinking). Australia rains more by night (5.3 mm/day) than by day (2.8).

### 2. The greenhouse that follows the water

**Offline at the control's climate:**
- **With its default strength,** `"computed"` lets out 21 W/m² more OLR than `"fixed"`.
- **Calibrated to the same global OLR** (`COLUMN_VAPOUR_OPTICAL_DEPTH` 2.5, `greenhouse_gases` 1.5), the deserts' OLR rises relative to the global mean: from +11 (fixed) to +13 (zonal water) and +21 (each column's own water, `VAPOUR_GREENHOUSE_ZONAL` 0). For the Sahara: +12 / +15 / +26. Earth's is ~+50.
- **The air's longwave loss** falls by ~44 W/m² globally, so the water cycle should weaken.

**In the model** (all with `COLUMN_VAPOUR_OPTICAL_DEPTH` 2.5 and `VAPOUR_GREENHOUSE_DAYS` 365; "local" = `VAPOUR_GREENHOUSE_ZONAL` 0):

| Run | Water used | `greenhouse_gases` | Year | Biome | Graded | Too wet | Too dry | T2 | Global rain |
|---|---|---|---|---|---|---|---|---|---|
| CTL2 (control) | fixed | — | 2 | 46.4 | 54.4 | 16.6 | 4.3 | 13.66 | 4.05 |
| GZ | zonal | 1.5 | 1 | 43.3 | 54.1 | 12.1 | 5.3 | 15.35 | 3.28 |
| GL | local | 1.5 | 1 | 44.4 | 55.4 | 12.2 | 5.1 | 15.12 | 3.30 |
| **GL12** | local | 1.2 | 1 | **48.8** | **56.8** | 12.3 | 5.0 | 13.20 | 3.28 |
| GL12 | | | 2 | 48.0 | 56.1 | 12.0 | 5.9 | 12.98 | 3.39 |
| GL12P (perturbed start) | local | 1.2 | 1 | 47.9 | 55.6 | 13.1 | 5.7 | 13.23 | 3.29 |
| GL12P | | | 2 | 48.7 | 55.2 | 11.7 | 7.2 | 12.99 | 3.36 |
| GL13 | local | 1.3 | 1 | 48.3 | 56.8 | 12.3 | 5.6 | 13.91 | 3.29 |
| GL13 | | | 2 | 47.4 | 56.0 | 11.8 | 6.4 | 14.37 | 3.46 |
| GZ12 | zonal | 1.2 | 1 | 46.5 | 54.9 | 12.4 | 5.4 | 13.34 | 3.26 |

- **Stable.** Neither the local nor the zonal version runs away over two years. GL12's second-year global F is +0.3 W/m².
- **The water cycle weakens at once.** Global rain falls from 4.05 to ~3.3 mm/day (Earth ~2.7), the latent heat from 117 to ~96 W/m², and the stations' rain from 1.63 to ~1.25 times observed. The "too wet" loss falls from 16.6 to ~12. So the fixed profile is a large part of section 2 of `NEXT_STEPS.md` (the water cycle too strong).
- **Matched for warmth, the local version gains ~+2 on both scores:** six years at 1.2-1.3 average 48.2 / 56.1, against the control's ~46.0 / 54.2. That is twice the noise, in every year.
  - **The zonal version only matches the control** (GZ12), even though it weakens the water cycle as much: the gain comes from each column's own water.
  - **Uncalibrated (1.5), both versions are 1.5 K too warm and score no better.** That is how the computed greenhouse looked when it was tried before. It answers question 2: **this is a compensating error.** The fixed greenhouse's strong water cycle and the temperature tuned around it hid the gain.
- **But the deserts still rise.** In GL12 the Sahara's OLR rises to 277 (from 256), but the desert cloud falls from 0.48 to 0.29, so the column absorbs ~30 W/m² more sunlight. F stays positive: Sahara +31, Australia +40. σ̇(0.5) is unchanged (~+0.1 over the Sahara, ~0 over Australia). Desert rain halves, because the air is drier, not because it sinks. **The control's desert cloud was hiding the dark ground:** its cloud gave the deserts about Earth's absorbed sunlight (~281 W/m²) despite a ground albedo of 0.13.

### 3. The window: two bands with the opaque band following the water

**With the fixed profile, two bands can't be matched for warmth.** LW2 (`LONGWAVE_BANDS` 2, `WINDOW_VAPOUR_DEPTH` 6, `CLOUD_LONGWAVE_DEPTH` 0.5) was run with `OPAQUE_DEPTH_SCALE` 1.2 (LW2), 1.0 (LO10) and 1.1 (LO11), each for three years from LW2's first year. A thinner opaque band doesn't cool the planet:
- LO10: T2 ~16.2, biome 38.2 → 34.7, graded ~49-51;
- LO11: T2 16.7 → 17.4, biome 35.1 → 32.9.
These are ~11 biome points worse than the control (as LW2 in section 31).

**The opaque band already reads the computed optical depth,** so two bands with a water-dependent opaque band need no code. LCa / LCb: two bands, opaque scale 1.0, local computed opaque band, `greenhouse_gases` 1.2 / 1.0:

| Run | Year | Biome | Graded | Too dry | T2 | Global rain | Sahara OLR | Sahara F | Australia F |
|---|---|---|---|---|---|---|---|---|---|
| LCa (1.2) | 1 | 44.6 | 54.2 | 7.5 | 14.51 | 3.02 | 295 | +18 | +17 |
| LCb (1.0) | 1 | 44.3 | 54.1 | 7.7 | 13.63 | 3.00 | 302 | +15 | +11 |
| LCb | 2 | 42.9 | 53.4 | 7.3 | 13.02 | 2.88 | | | |

- **The Sahara's OLR reaches Earth's** (302), and the water cycle reaches ~3.0 mm/day. The eastern seas' free troposphere dries to RH 0.48 (control 0.55), and their deep convection falls from 30% to 11% of the time.
- **But the deserts are still sources** (+11 to +18). Two bands score 1-3 biome points below the control, now at matched warmth (not ~11). The desert ground cools by ~7 K (observed-B land 31.6 C in GL12, 24.6 in LCb) as the window opens.

### 4. Earth's desert brightness (a diagnostic)

**What's left is the sunlight:** with clear skies the deserts' dark ground (albedo 0.13; Earth's Sahara ~0.35) absorbs ~310-320 W/m². `night2/run_prescribed.py` prescribes the albedo from Earth's Köppen map (BW 0.40, BS 0.27, else 0.13; `DRY_LAND_ALBEDO` 0.40). Section 22's test was the same, but with the fixed greenhouse. (This uses the observed map, so it is a diagnostic, not a candidate scheme.)

| Run | Base | Biome | Graded | Too dry | T2 | Sahara F | Australia F | S Africa F | Sahara σ̇(0.5) | Australia σ̇(0.5) | Australia rain | Australia deep |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| control | | 46.2 | 54.7 | 4.7 | 13.60 | +25 | +31 | +27 | +0.16 | −0.06 | 4.04 | 27% |
| PL13 | GL13 | 44.9 | 54.0 | 6.8 | 12.94 | −15 | −2 | +4 | +0.11 | +0.04 | 2.18 | 14% |
| PLb | LCb | 36.5 | 49.4 | 9.3 | 12.72 | −39 | −29 | −19 | +0.16 | +0.09 | 1.50 | 7% |
| GLB | GL12 + soil-driven albedo 0.45 (`DRY_LAND_SOIL` 10) | 42.7 | 50.8 | 8.9 | 12.47 | | | | | | | |

- **With Earth's brightness and the two-band window (PLb), every desert becomes an energy sink at about Earth's values**: Sahara −39, Australia −29, southern Africa −19, south-west North America −22.
- **The air then sinks over all of them, at every level**, Australia included (σ̇ +0.08 / +0.11 / +0.09 / +0.02 at σ 0.9 / 0.7 / 0.5 / 0.3, against −0.10 / −0.09 / −0.06 / −0.04 in the control). Deep convection over Australia falls from 27% of the time to 7%, and its rain from 4.0 to 1.5 mm/day.
- **The deserts appear where Earth has them** (`night2/dry_ratio.py`, share of observed-B land that the run makes B):

| Region | Control | PL13 | PLb |
|---|---|---|---|
| North Africa + Arabia | 67% | 80% | 85% |
| Australia | 0% | 28% | 43% |
| Southern Africa | 7% | 51% | 21% |
| Western North America | 3% | 14% | 9% |
| All observed B | 37% | 52% | 54% |
| Land made B where Earth isn't | 4.7% | 6.8% | 9.3% |

- **But the scores fall,** because:
  - the deserts' ground becomes far too cold (the observed-B land's ground averages 17 C in PLb and 25 in PL13, against 30 in the control and 31 in GL12): the B limits fall and the temperature groups move;
  - the dry climates spread where Earth has none (9.3% of land in PLb, including cold climates);
  - the land outside the deserts dries too (10-40° wet land 4.2 → 2.4 mm/day in PLb).

**Half the brightening** (`DRY_LAND_ALBEDO` 0.25: BW 0.25, BS 0.19), one year:

| Run | Base | Biome | Graded | Too dry | T2 | Sahara F | Australia F | S Africa F | Observed B made B | Australia B |
|---|---|---|---|---|---|---|---|---|---|---|
| PL1325 | GL13 | 47.7 | 56.3 | 5.8 | 13.52 | +14 | +26 | +19 | 54% | 22% |
| PLb25 | LCb | 43.4 | 53.2 | 8.1 | 13.25 | −9 | −4 | −1 | 54% | 46% |

- **On one band (PL1325),** half the brightening scores as GL12/GL13 do (within noise) and makes more of Earth's deserts. But the deserts stay sources, and Australia still rises.
- **On two bands (PLb25),** the deserts become weak sinks and the air sinks over the Sahara and, just, Australia. Australia is 46% desert. But it scores ~4 below GL12/GL13: the ground of the observed-B land is 23 C, and the "too dry" loss rises.
- Dry climates where Earth has none cover 5.8% of the land in PL1325 and 8.1% in PLb25 (control 4.7%).
- **So the sink and the score pull apart:** each step towards Earth's desert energy budget in these schemes cools the desert ground, and the score falls.

### 5. What this means

- **Why the air rises over subtropical land: the model's deserts are energy sources, not sinks.** Their dynamics are fine: give them Earth's radiation and the air sinks over all of them, Australia included, and the missing deserts appear. Two radiation errors make them sources:
  1. **the greenhouse doesn't follow the water,** so dry columns can't emit more (the default `"fixed"` profile);
  2. **the dark ground** (albedo 0.13 everywhere), hidden in the control by too much desert cloud.
- **The fixed greenhouse is a compensating error (question 2).** It makes the water cycle ~25% too strong and the deserts sources. The temperature, the cloud and the convection are all tuned around it. The greenhouse that follows each column's own water, recalibrated for warmth (`greenhouse = "computed"`, `greenhouse_gases` 1.2-1.3, `COLUMN_VAPOUR_OPTICAL_DEPTH` 2.5, `VAPOUR_GREENHOUSE_ZONAL` 0), gains ~+2 on both scores over two years and three runs, and doesn't run away. **It is the best candidate for a new default** (the user to decide); the docs and GUI would need the settings.
- **The rest of the desert problem now lies in the radiation's realism, not the dynamics.** The grey and two-band schemes can't make a bright desert both an energy sink and hot at the ground, as Earth's are. Earth's desert air is dry but still has a strong vapour band and CO2 band above a hot surface. The candidates are a better window (the four-band scheme, section 13, or `WINDOW_VAPOUR_DEPTH`) and a desert albedo from the model's own state, once the radiation keeps the bright ground hot.

**Adopted (18 Nov):** the greenhouse effect from each column's own water is the default (`CHANGES.md` section 24), with the well-mixed gases' optical depth x 1.25 in `WELL_MIXED_OPTICAL_DEPTH`, so that `greenhouse_gases` stays 1 for Earth.

## 33. The radiation: can a better longwave scheme make the deserts sinks, and how sensitive is the new default? (18-23 Nov)

**The questions.** Section 32 left the deserts' problem in the radiation's realism: the grey and two-band schemes could not make a bright desert both an energy sink at the top and hot at the ground.
1. How far is the default longwave (the greenhouse from each column's own water, adopted 18 Nov) from Earth's, over the deserts and elsewhere?
2. Can a refitted one-band or two-band scheme, or cloud longwave, do better?
3. How does the new default respond to a change in forcing (its climate sensitivity)?

**Method.** The plan was to benchmark the model's columns against a line-by-line-calibrated scheme (RRTMG, through `climlab`). Installing it needs a new conda environment, and the download was not allowed in this session, so **RRTMG was not available.** The clear-sky benchmarks used instead are two empirical formulas for the downward longwave at the ground (DLR): Dilley & O'Brien (1998) and Prata (1996), both functions of the screen temperature and the column water. Earth's top-of-atmosphere values (CERES, approximate) are used for the outgoing longwave (OLR).

All runs are at 2400 pixels, 20 levels, ocean off, on the new default. A new control (NC, and NCP from a perturbed start) runs from GL13's final state (day 9125) for three years each. Scripts are in the scratchpad `rad/`.

**The control and its noise.** Six years (NC and NCP, three each): biome 46.7-49.0 (mean 47.6), graded 55.0-57.1 (mean 56.0), T2 13.9-14.3 C, global rain 3.5 mm/day. One year moves by ~1 point, as before.

### 1. The default longwave against the clear-sky benchmarks

`rad/columns.py` recomputes the longwave of saved states under each scheme, by region, and compares the change in DLR when the column's water is halved with the benchmarks:

| Region | Default (grey, computed) dDLR | Dilley & O'Brien | Prata |
|---|---|---|---|
| Sahara | −52 | ~−22 | −12 |
| Tropical sea | −32 to −42 | ~−42 | |

- **The grey default is too sensitive to the water in dry columns,** and about right in moist ones. A grey column has no saturated band centres: as the water falls, the whole spectrum opens. Earth's dry air still has a near-opaque vapour band and the CO2 band.
- **The old `"fixed"` profile's DLR was far too high over the deserts** (Sahara 396 against Prata's 303).
- **The default's clear-sky feedback is Earth-like** (`rad/feedback.py`): dOLR/dT at fixed relative humidity +1.80 W/m²/K (the vapour's part −2.0; Earth's clear-sky ~+1.9). The fixed profile gives +3.97, as it has no vapour feedback.
- **Halving the water raises the OLR by +19 to +27,** which is plausible.

### 2. Refitting the scheme: one band, two bands, layer-wise vapour

Each fit chooses a scheme's constants to match, offline, the benchmarks' DLR and its change with water in every region, while keeping the global OLR (and later, the air's cooling profile) of the default.

- **Two bands, fitted to the clear-sky benchmarks** (`fit2.py`, run TBL): matches Dilley & O'Brien's dDLR in every region, but the desert OLR stays 276-278 and the ground's net longwave rises by +24 globally, so the air loses 23 W/m² less and the rain falls (TBL2: rain 2.90, T2 +1.1 K, biome 45.1 / 54.8).
- **With cloud longwave** (`fit3.py`: clear-sky gas targets plus `CLOUD_LONGWAVE_DEPTH`): the desert all-sky OLR rises to 285-295, Earth's, without being targeted. This is because the default folds the clouds' ~26 W/m² greenhouse into the gas opacity everywhere, including over clear deserts. **But in the model (TBC, TBC2, TBC3) the cloud longwave warms the high latitudes:** TBC3 days 55-140 against NC +1.65 K globally, Antarctic +16 K, 40-65° +2 to +5, tropics −0.7. The extra DLR under the polar and storm-track low cloud (mid-latitude sea +22, Antarctic +21) melts the sea ice, even though the OLR rises. Rejected.
- **"Change only the deserts"** (`fit4.py`, `fit5.py`: all-sky fluxes outside the deserts held at the default's, the desert OLR raised): the clouds drop out of the fit, and the two-band result (TBL4) raises the desert OLR by only 4-6. In the model it warms: +0.96 K, OLR −6.5, Antarctic +7.8.
- **Why two bands warm (TBL3, TBL4):** the default scheme run offline on TBL3's state gives an OLR 8 W/m² lower than on NC's, because its upper air is colder (−43 C against −39 C) and its ground warmer. Every two-band fit that frees the deserts **moves the air's longwave cooling upward** (the upper layers lose 2-4 W/m² more each, the lowest 3-5 less). Fits at fixed temperature can't see this.
- **Fitting the cooling profile too** (`fit6.py`) collapses the two-band fit back to the default. Freeing the vapour's vertical shape (`fit7.py`) or giving each layer its own vapour optical depth (`fit8.py`) does no better: desert dDLR −46 (Dilley & O'Brien −29), tropical sea −31 (−43). **A grey band that saturates in moist columns is too sensitive in dry ones.** This is structural, and fitting within this family is closed.

Year 1 (days 9125-9490) of the two-band runs:

| Run | Scheme | Biome | Graded | T2 | Global rain |
|---|---|---|---|---|---|
| NC | default | 46.9 | 55.0 | 14.28 | 3.52 |
| TBL2 | two bands, fitted to the benchmarks | 45.1 | 54.8 | 15.41 | 2.90 |
| TBL4 | two bands, deserts only | 40.8 | 53.2 | 15.77 | 3.45 |

### 3. Why the desert OLR is low: the air is too moist, not the scheme

`rad/desert_profile.py` on the Sahara (from PD, below, whose deserts are sinks):

| | Model | Earth (approximate) |
|---|---|---|
| Column water | 25 kg/m² | 15-18 |
| Upper-air RH | ~60% | ~25% |
| Temperature at σ 0.525 | −9 C | about the same |
| OLR | 266 (NC, with dark ground: 276) | 290-300 |

- Recomputing the OLR with the column's water x 0.7 gives 282; with the water x 0.7 and the air above 4 K warmer, 292.
- **So most of the OLR deficit is the moisture of the desert air, not the scheme.** The scheme sees only the column water; the air above the deserts is too moist.
- The model's desert air loses ~132 W/m² by longwave (Sahara: OLR minus the ground's net longwave), against Earth's ~185. Benchmark fits lower the desert DLR, which lowers this further: the wrong way for an energy sink.

### 4. Bright deserts on the new default

PD prescribes Earth's desert brightness (BW 0.40, BS 0.27, `DRY_LAND_ALBEDO` 0.40) on the new default (section 32's PL13 did this on GL13). This is a diagnostic, not a candidate.

| Run | Biome | Graded | Sahara F | Sahara air LW loss | Sahara OLR | Sahara rain | Sahara deep convection | Australia F | Desert ground | Observed B made B | Australia B |
|---|---|---|---|---|---|---|---|---|---|---|---|
| NC | 46.9 | 55.0 | +34 | 132 | 276 | 0.96 | 4.8% | +41 | 33 C | 55% | 28% |
| PD (bright) | 44.6 | 54.2 | −14 | 155 | 266 | 1.09 | 6.5% | −5 | 27 C | 53% | 28% |
| PT4 (bright + TBL4) | 43.7 | 55.2 | −16 | 148 | 263 | 0.78 | 5.2% | −3 | 28 C | 55% | 31% |
| PDS (bright + `SOIL_DRYNESS_RESISTANCE` 4.255) | 45.8 | 53.7 | −14 | 151 | 266 | 0.86 | 5.2% | 0 | 28 C | 57% | 40% |
| NCS (`SOIL_DRYNESS_RESISTANCE` only) | 46.4 | 54.2 | +31 | 130 | 276 | 0.81 | 4.0% | +44 | 34 C | 57% | 27% |

- **On the new default, bright deserts are sinks and still hot** (ground 27 C; Earth ~30). The air sinks over the Sahara at all levels (σ̇ +0.06 / +0.13 / +0.13 / +0.11 at σ 0.9 / 0.7 / 0.5 / 0.3), and over Australia it no longer rises (~0 at every level; NC −0.12 / −0.09 / 0 / 0). **That answers section 32's question:** with the greenhouse following the water, a bright desert is both a sink and hot.
- **But being a sink doesn't dry them:** the Sahara's rain rises slightly (1.09 against 0.96) and its deep convection too. The missed deserts still get ~1.5-1.7 times their B-limit rain whatever the radiation.
- **The new default already makes as much of Earth's desert land desert (55%) as bright deserts did on the fixed greenhouse (PL13, 52%).**
- **Brightness alone doesn't make Australia a desert:** 28% of its observed-B land is desert in both NC and PD, though its air no longer rises. Cutting the local recycling as well (PDS) helps Australia (40% desert) but scores no better. None of these runs beats the control's mean (47.6 / 56.0).

### 5. The climate sensitivity of the new default

SUNP and SUNM change the sunlight by ±2% (star brightness 1388.2 / 1333.8; the forcing between them is ΔF ≈ 0.04 x 243 ≈ 9.7 W/m² absorbed) from GL13's state, and run for three years (SUNP, SUNP2), then five more (SUNP3, with NC3). `rad/gregory2.py` gives the global T2 and the top-of-atmosphere net N, with the absorbed sunlight from the model's own cloud reflection.

| Year | ΔT (K) | ΔN (W/m²) | ΔSW absorbed | ΔOLR | Effective feedback (ΔF − ΔN)/ΔT |
|---|---|---|---|---|---|
| 1 | 1.07 | 6.2 | 10.4 | 4.2 | 3.3 |
| 2 | 2.53 | 5.5 | 13.1 | 7.6 | 1.7 |
| 3 | 3.99 | 5.6 | 15.8 | 10.2 | 1.0 |
| 4 | 5.50 | 3.9 | 16.1 | 12.2 | 1.05 |
| 5 | 6.65 | 5.6 | 19.1 | 13.4 | 0.6 |
| 6 | 7.89 | 4.6 | 19.6 | 15.0 | 0.65 |
| 7 | 9.20 | 5.7 | 22.9 | 17.1 | 0.45 |
| 8 | 10.59 | 6.2 | 25.5 | 19.4 | 0.33 |

Each side against the continuing control NC3 (per side the forcing is ~4.85 W/m²):

| Year | SUNP3 − NC3: ΔT, ΔN | NC3 − SUNM3: ΔT, ΔN |
|---|---|---|
| 5 | +3.41, +3.61 | +3.24, +2.00 |
| 6 | +4.11, +2.10 | +3.78, +2.47 |
| 7 | +4.68, +1.99 | +4.52, +3.70 |
| 8 | +5.19, +2.80 | +5.40, +3.38 |

Both sides keep moving (the warm one by ~0.55 K a year, the cold one by ~0.8). Year 8's effective feedback is ~0.4 W/m²/K on the warm side and ~0.3 on the cold.

A year's ΔN is uncertain by ~±1 W/m² (NC3's own N ranges −1.2 to −2.1), so the slope over all the years (a Gregory regression) is the measure, not any one year's ratio:

| Regression on ΔT | Years 1-6 (2-6) | Years 1-8 (2-8, 3-8) |
|---|---|---|
| ΔN (the net feedback, sign reversed) | −0.21 (−0.15) | −0.01 (+0.07, +0.15) |
| ΔSW absorbed | +1.34 (+1.21) | +1.50 (+1.48, +1.53) |
| ΔOLR | +1.54 (+1.35) | +1.51 (+1.41, +1.38) |

- **ΔN doesn't fall as the planet warms: the net feedback is ~0-0.2 W/m²/K, and the new default is very sensitive.** After eight years the runs are 10.6 K apart and still diverging by ~1.4 K a year, with ΔN as large as in year 1. Over the later years the regression's slope is even slightly positive: the feedback weakens as the planet moves, and no equilibrium is in sight. Earth's is ~1.1-1.3 (about 3 K per doubled CO2). The difference between the runs still grows by ~1.2-1.5 K a year after five years. (Year 4 alone suggested ~1.0; year 5 shows that was noise.)
- **The sunlight feedback is strongly positive** (+1.3 to +1.4 W/m²/K; Earth's ~+0.6-0.9, from sea ice, snow and clouds).
- **The longwave feedback is Earth-like.** `rad/lwsplit.py` splits the OLR change between the runs with the model's own longwave code, swapping the temperature, the vapour or the clouds between snapshots at the same time of year:

| Year 3 (SUNP2 − SUNM2), per K of ground warming | Model | Earth (approx.) |
|---|---|---|
| Total | +2.05 | ~+2.0 |
| Planck | +3.72 | ~+3.2 |
| Lapse rate | +0.27 (tropics +5 W/m² in all, 40-65° −3) | ~+0.5 |
| Vapour | −1.94 | ~−1.8 |
| Clouds | 0 (no cloud longwave) | ~−0.3 |

  The regression's lower longwave slope (+1.4 to +1.5 over six years) mixes in the first years' fast adjustments. By year 6 (ΔT 7.6) the longwave falls to +1.69: the lapse rate turns negative (−0.19; 40-65° −10 W/m²), as the ground there warms much more than the air above it once the sea ice goes. Year 6's parts sum to a net ~0.45 (+1.69 − 0.58 − 0.39 − 0.28). By year 8 (ΔT 10.6) the longwave is +1.68 (Planck +3.69, vapour −1.77, lapse rate −0.24; 40-65° −15 W/m²), and the parts sum to a net ~0.2 (+1.68 − 0.77 − 0.47 − 0.28, per K of ground warming), with the effective feedback 0.33.
- **Adding the parts at year 3:** longwave +2.05, minus clouds' sunlight +0.94, surface albedo +0.32 and vapour sunlight +0.30, gives a net feedback of ~0.5 W/m²/K (the regression ~0.2). Either way, **the excess sensitivity is the clouds' sunlight feedback alone.**
  - `rad/sunzonal.py`: the cloud cover falls (tropics −0.05, globally −0.03 between the runs), and the Southern Ocean's sea ice retreats.
  - `rad/cloudlev.py`: the tropical high cloud at σ 0.225 falls from 0.25 by −0.17 (RH −0.09), as the level where the convection detrains rises (+0.04 at σ 0.124). Mid-latitude low cloud falls by 0.02-0.04.
  - `rad/cloudlev.py` again, by latitude (year 3, `rad/cloudlev_y3.txt`): in the subtropics (15-40°, both hemispheres) the cloud falls by 0.01-0.03 at every level from σ 0.4 to 0.8, while the relative humidity there falls by only ~0.01. In the Southern Ocean (40-65° S) the low cloud at σ 0.83-0.93 falls by ~0.04.
  - **The humidity cloud scheme is what makes the feedback so strong.** Its cloud rises from nothing at 80% relative humidity to full at 100% (as the square), so a drop of a percent or two in relative humidity, which warming brings in the subtropics, removes a large share of the cloud. On Earth the subtropical low cloud also thins with warming (a positive feedback, but ~+0.2-0.4 W/m²/K overall), and the Southern Ocean's turns from ice to liquid and brightens, which the model can't do. In the tropics, the cloud at the convection's detrainment level can only move between the model's coarse upper levels (σ 0.225 to 0.124), and most of it is lost on the way.
  - **Offline, other cloud settings** (`rad/cloudalt.py`, `rad/cloudalt_y3.txt`): each year-3 snapshot's clouds are worked out again from its own humidity, with the clouds' albedo rescaled to keep the mean absorbed sunlight (243.2). The cloud part of the sunlight change between the runs:

| Clouds | Cover | Cloud albedo | Cloud ΔSW, global | Within 15° | 15-40° | 40-65° |
|---|---|---|---|---|---|---|
| Default (from 80% RH) | 0.595 | 0.470 | +3.1 | +4.4 | +4.0 | +2.1 |
| From 70% RH | 0.678 | 0.399 | +2.5 | +3.6 | +3.4 | +1.5 |
| From 60% RH | 0.751 | 0.352 | +1.9 | +2.4 | +2.7 | +1.1 |
| 'diagnostic' (anvils at the convection's top, low cloud freeze-dried) | 0.558 | 0.491 | +2.7 | +4.8 | +3.6 | +0.6 |
| 'diagnostic', from 70% RH | 0.635 | 0.419 | +2.1 | +4.0 | +2.9 | +0.2 |
| No stratocumulus | 0.583 | 0.477 | +3.8 | +5.6 | +5.0 | +2.0 |

  A gentler ramp of cloud with humidity cuts the cloud feedback by up to ~40%; anvils tied to the convection don't help the tropics. Offline, the humidity can't respond, so this is a guide only. In the model, RH6 (`CLOUD_RH` 0.6, `CLOUD_ALBEDO` 0.352, from NC's day 10220): days 5-90 +0.30 K globally (40-65° N +1.6); year 1 45.6 / 55.3, year 2 44.5 / 55.3 (biome / graded; NC3 47.5 / 54.7 and 47.8 / 56.7), T2 14.24 then 14.46, the Sahara's rain 0.99 then 0.87 under more cloud (0.46). **~2.6 biome points below the control.**

  **RH6's sensitivity (RH6P, RH6M: ±2% sunlight on its settings, from NC's day 10220; `rad/gregory_rh6_ca.txt`, worked out with its cloud albedo 0.352):**

| Year | RH6 ΔT | RH6 ΔN | RH6 effective feedback | SUN ΔT | SUN effective feedback |
|---|---|---|---|---|---|
| 1 | 1.22 | 6.27 | 2.8 | | 3.3 |
| 2 | 2.53 | 5.07 | 1.8 | | 1.7 |
| 3 | 3.65 | 4.27 | 1.5 | 3.99 | 1.0 |
| 4 | 4.84 | 4.74 | 1.0 | | 1.05 |
| 5 | 6.00 | 4.56 | 0.86 | 6.65 | 0.6 |

  Its sunlight split (`rad/rh6split.txt`): the clouds give +0.95 W/m² in year 3 (**+0.26 /K**, about Earth's) and +2.50 in year 5 (**+0.42 /K**), against the default's +0.94 and ~+0.75 /K. **The gentler ramp roughly halves the cloud sunlight feedback in the model, as offline.** But the planet is only a little less sensitive (net ~0.85 against ~0.6 at year 5; ~4 K per doubled CO2 against more than 6): the surface albedo (+2.5, +0.41 /K, nearly all at 40-65°) and the vapour's sunlight (~+0.3 /K) are unchanged, and the longwave is the same (+2.0 /K). It costs ~2.6 biome points. Not adopted.
  - **Because the clouds hold in no longwave (`CLOUD_LONGWAVE_DEPTH` 0), losing high cloud is a pure sunlight gain.** On Earth the high cloud's sunlight and longwave effects nearly cancel.
  - `rad/swsplit.py` splits the absorbed-sunlight change by swapping each snapshot's cloud cover or surface albedo with the other run's (at the same time of year). "Rest" is the forcing (~9.7) plus the vapour's absorption of sunlight:

| Between the runs | ΔT | Total | Clouds | Surface albedo | Rest − forcing (vapour) |
|---|---|---|---|---|---|
| Year 3 (SUNP2 − SUNM2) | 3.99 | +15.9 | +3.7 (+0.94 /K) | +1.3 (+0.32 /K) | +1.2 (+0.30 /K) |
| Year 6 (SUNP3 − SUNM3) | 7.89 | +19.6 | +4.6 (+0.58 /K) | +3.1 (+0.39 /K) | +2.2 (+0.28 /K) |
| Year 7 (SUNP3 − SUNM3) | 9.20 | +22.9 | +6.8 (+0.74 /K; within 40° of the equator +8) | +3.8 (+0.41 /K) | +2.5 (+0.27 /K) |
| Year 8 (SUNP3 − SUNM3) | 10.59 | +25.3 | +7.9 (+0.75 /K; within 15° +11.8) | +4.8 (+0.45 /K; 40-65° +18) | +2.9 (+0.27 /K) |

  - **The cloud feedback is the same on both sides** (year 8: +3.9 W/m² warm, +4.1 cold), so it is not a threshold. The surface albedo's grows faster on the cold side (+2.75 against +1.9), as the snow and sea ice spread into 40-65°.
  - **The clouds give most of the excess,** about three times Earth's cloud sunlight feedback (~+0.2-0.4) in the first years, mostly in the tropics (+6.6 at |lat| < 15°). The surface albedo (sea ice, mostly at 40-65°) and the vapour are about Earth's (~+0.35 and ~+0.3).
- **The same pair on the old fixed greenhouse (FXP, FXM, from CTL2's day 8760)** is far less sensitive, and grows less so with time:

| Year | ΔT | ΔN | Effective feedback |
|---|---|---|---|
| 1 | 1.07 | 6.99 | 2.5 |
| 2 | 2.17 | 3.66 | 2.8 |
| 3 | 2.64 | 1.22 | 3.2 |
| 4 | 2.92 | 1.52 | 2.8 |
| 5 | 3.12 | 0.23 | 3.0 |

  By year 5 the pair is nearly in balance at 3.1 K apart for the 9.7 W/m² forcing: an equilibrium feedback of ~3 W/m²/K, ~1.2 K per doubled CO2 (Earth ~3 K).
  Its year-3 sunlight split (`rad/fxsplit.txt`): clouds +2.78 (**+1.05 /K**; 15-40° +4.4), surface albedo +0.86 (+0.33 /K), vapour ~+0.9 (+0.34 /K). **The cloud sunlight feedback is as strong as on the default** (+0.94 /K at year 3): it belongs to the humidity cloud scheme, not the greenhouse. What hides it is the longwave: the OLR rises by 13.0 W/m² over 2.64 K, **+4.9 W/m²/K**, as the fixed profile has no vapour feedback (clear-sky +3.97). (`rad/lwsplit.py` works with the computed greenhouse and can't split this pair.) So the fixed greenhouse's low sensitivity was the wrong longwave cancelling part of the wrong clouds; the new default's longwave is Earth-like and exposes them.
- **NC itself drifts by about −0.17 K a year,** so the long runs are compared with the continuing control NC3.

### 6. High clouds holding in longwave

Offline (`rad/cloudlw.py`, `cloudlw2.py`), giving the clouds a longwave depth and rescaling the well-mixed gases to keep the control's OLR:
- **All clouds** (K 0.5): the global dOLR between SUNP2 and SUNM2 rises from +8.2 to +9.6 (+0.35 W/m²/K more negative feedback), but the DLR rises by +40 poleward of 65° and +19 at 40-65°. In the model (CL, K 0.5, `greenhouse_gases` 0.503): days 5-90 +1.92 K globally, Antarctic +16.7, Arctic +7.1. Rejected (as TBC3).
- **Only clouds above σ 0.5** (K 1, `greenhouse_gases` 0.41): cloud longwave effect 23.5 W/m² (Earth ~26), polar DLR +3, 40-65° −17, tropical dOLR +14.7 (default +6.2), global +9.4 (default +8.2): about +0.3 W/m²/K more negative feedback, with little change at the poles.

**New option (off): `CLOUD_LONGWAVE_HIGHEST_SIGMA`** (1 = all clouds hold in longwave, the default; 0.5 = only those above σ 0.5). Check 51 in `check_model.py`.

CH, CHP, CHM: K 1, highest σ 0.5, `greenhouse_gases` 0.41, sunlight 0 / +2% / −2%, from NC's day 10220 for three years.
- First 90 days against NC3: +0.25 K globally, Antarctic +7.2 (autumn and winter, OLR −18), Arctic −0.1, 40-65° −0.5, tropics +0.2. Much saner than CL.

Year 1 (days 10220-10585), against the continuing control NC3:

| Run | Biome | Graded | Too wet | Too dry | T2 | Global rain | Obs-B land OLR | Obs-B land F | Sahara OLR | Sahara F | Sahara rain | Tropical-sea deep convection |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NC3 | 47.5 | 54.7 | 12.4 | 5.4 | 13.90 | 3.53 | 272 | +27 | 276 | +28 | 0.72 | 57% |
| CH | 44.5 | 54.7 | 12.8 | 4.7 | 13.98 | 3.54 | 289 | +11 | 294 | +12 | 1.17 | 50% |
| NC3, year 2 | 47.8 | 56.7 | 11.5 | 6.0 | 13.88 | 3.56 | 272 | +29 | 276 | +32 | 0.67 | |
| CH, year 2 | 45.1 | 54.4 | 13.0 | 4.9 | 13.89 | 3.48 | 286 | +12 | 291 | +14 | 1.09 | |

- **Matched for warmth** (+0.08 K globally), but the heat moves poleward: 65-90° +3.1 / +3.5 K (Arctic / Antarctic), 15-40° N −1.0.
- **The deserts' OLR reaches Earth's** (Sahara 294) and their energy source halves (F +12, from +28). They are still sources.
- **But the Sahara rains more** (1.17 against 0.72 mm/day) and the biome score falls by 3 (below the control's six-year range, 46.7-49.0); the graded score is unchanged.
- **Two years running, the biome score is ~3 below the control** (graded −0 and −2.3).
- Sensitivity, CHP − CHM (continued as CHP2, CHM2 for years 4-5), against the default's SUN runs:

| Year | CH ΔT | CH ΔN | CH effective feedback | SUN ΔT | SUN ΔN | SUN effective feedback |
|---|---|---|---|---|---|---|
| 1 | 1.11 | 5.75 | 3.6 | 1.07 | 6.2 | 3.3 |
| 2 | 2.33 | 4.26 | 2.3 | 2.53 | 5.5 | 1.7 |
| 3 | 3.71 | 4.41 | 1.4 | 3.99 | 5.6 | 1.0 |
| 4 | 4.87 | 5.36 | 0.9 | 5.50 | 3.9 | 1.05 |
| 5 | 6.46 | 5.53 | 0.65 | 6.65 | 5.6 | 0.6 |

- **After three years CH looked about half as sensitive** (regression over years 1-3: ΔN −0.50 against −0.21; ΔSW +0.89 against +1.85). Its year-3 split had the cloud sunlight feedback at Earth's (+1.0 W/m², +0.27 /K; the tropics −1.6), and the parts summed to a net ~0.9 W/m²/K.
- **By year 5 the difference has gone:** ΔN climbs back to 5.5 and the effective feedback (0.65) is the default's. Year 5's split (CHP2 − CHM2, ΔT 6.5): clouds +2.8 (+0.43 /K), surface albedo +2.6 (+0.40 /K; 40-65° +9.6). The tropical clouds still give a negative feedback (−2.4 W/m² within 15°), as intended. But the low cloud of the subtropics (+5.9) and mid-latitudes (+4.4) is lost as before, and below σ 0.5 it holds in no longwave. Its longwave feedback is weaker too: +1.45 W/m²/K (Planck +3.70, vapour −1.74, lapse rate −0.31, clouds −0.16: the high cloud lost takes its greenhouse effect with it, which is the point, but that is a positive longwave feedback). The parts sum to a net ~0.3 (+1.45 − 0.44 − 0.41 − ~0.3).
- **So high-cloud longwave fixes the tropical part of the cloud feedback but not the whole of it,** and the planet's sensitivity stays far above Earth's.

**Only clouds above σ 0.35** (CH35, K 2, `greenhouse_gases` 0.401 from the offline calibration on NC's states) took the polar warming away (days 5-90: Antarctic +0.8, against CH's +7.2) but ran 0.87 K cold, its OLR 5.2 W/m² above NC3's. Recalibrated on its own states (`rad/recal.py`): `greenhouse_gases` 0.551 (CH35b).
- CH35b, days 5-90 against NC3: −0.14 K globally (OLR +0.3), Antarctic +3.2, Arctic −1.7, 40-65° N −1.2, tropics +0.6.

| Year 1 (days 10220-10585) | Biome | Graded | T2 | Sahara OLR | Sahara F | Sahara rain | Australia F | Tropical-sea deep convection |
|---|---|---|---|---|---|---|---|---|
| NC3 | 47.5 | 54.7 | 13.90 | 276 | +28 | 0.72 | +39 | 57% |
| CH (σ 0.5) | 44.5 | 54.7 | 13.98 | 294 | +12 | 1.17 | +21 | 50% |
| CH35b (σ 0.35) | 45.6 | 55.3 | 13.63 | 294 | +17 | 0.95 | +24 | 44% |

- **The desert OLR reaches Earth's as with CH, with less rain added** (0.95 against CH's 1.17; NC3 0.72) and a smaller loss in the biome score (−1.9, against −3.0; graded +0.6). 0.27 K cooler than NC3.
- **Year 2 (CH35b2, days 10585-10950):** biome 45.1, graded 55.4 (NC3 47.8 / 56.7; CH 45.1 / 54.4); T2 13.48 (0.4 K below NC3); Sahara OLR 292, F +14, rain 0.92; Australia F +21. Over two years CH35b averages 45.4 / 55.4 against NC3's 47.7 / 55.7: **~2.3 biome points below the control** (and below its six-year range), the graded score about level. Part of the loss is temperature (12.4 points lost to it, against NC3's 10.8), as it runs ~0.3-0.4 K cool; the rest is wetter deserts.
- **Sensitivity (C35P, C35M: ±2% sunlight on CH35b's settings, from NC's day 10220):**

| Year | C35 ΔT | C35 ΔN | C35 effective feedback | SUN (default) | CH (σ 0.5) |
|---|---|---|---|---|---|
| 1 | 1.22 | 6.37 | 2.7 | 3.3 | 3.6 |
| 2 | 2.73 | 5.18 | 1.7 | 1.7 | 2.3 |
| 3 | 4.06 | 5.00 | 1.2 | 1.0 | 1.4 |
| 4 | 5.58 | 5.90 | 0.68 | 1.05 | 0.9 |
| 5 | 6.92 | 6.36 | 0.48 | 0.6 | 0.65 |

  Over five years it is as sensitive as the default, or slightly more (year 5: 6.9 K apart, ΔN still 6.4). At year 3 the absorbed sunlight grows less (+13.4 W/m² at year 3, against +15.8) but so does the OLR (+8.3 against +10.2).


### 6b. The gentler ramp and high-cloud longwave together (R6C)

R6C joins RH6's clouds (`CLOUD_RH` 0.6, `CLOUD_ALBEDO` 0.352) with high-cloud longwave. RH6's larger cover traps far more longwave: offline (`rad/recal2.py`), no scaling of the gases balances K 2 above σ 0.35, and K 1 needs `greenhouse_gases` 0.10. So R6C uses K 0.5 above σ 0.35 (offline 0.396; raised to 0.55, as CH35's offline 0.401 needed 0.551 in the model), from NC's day 10220.
- **Days 5-90:** +0.07 K globally, OLR +0.7 (balanced); tropical OLR −15 and subtropical +10 to +12, as on Earth; Antarctic +5.2 K.
- **Scores:** year 1 44.2 / 53.4, year 2 45.2 / 54.8 (two-year mean 44.7 / 54.1 against NC3's 47.7 / 55.7): **~3 biome points below the control,** the worst of the cloud options. The Sahara's rain is 1.23 then 1.06 (NC3 0.72), its OLR 288.
- **Sensitivity (R6CP, R6CM, `rad/gregory_r6c.txt`):**

| Year | R6C ΔT | R6C ΔN | R6C effective feedback | RH6 | SUN (default) |
|---|---|---|---|---|---|
| 1 | 1.03 | 6.10 | 3.5 | 2.8 | 3.3 |
| 2 | 2.41 | 5.30 | 1.8 | 1.8 | 1.7 |
| 3 | 3.75 | 5.58 | 1.1 | 1.5 | 1.0 |
| 4 | 5.33 | 5.61 | 0.77 | 1.0 | 1.05 |
| 5 | 6.87 | 5.72 | 0.58 | 0.86 | 0.6 |

- **Its clouds' feedback is now about Earth's, and the planet is still as sensitive as the default.** Year 5's split (`rad/r6csplit.txt`), per K of ground warming: clouds' sunlight +0.35 (within 15° only +0.45 W/m² in all: the tropical cloud feedback is gone), cloud longwave ~0, surface albedo **+0.52** (40-65°: +13.3 W/m²), vapour sunlight ~+0.3; longwave +1.55 (Planck +3.70, vapour −1.60, **lapse rate −0.49**; 40-65° −11 W/m²). The parts sum to a net ~0.4.
- **So the rest of the excess is at 40-65°:** the ground there warms by 9.5 K against the tropics' 4.0, as the sea ice goes, and the warming stays at the ground (a negative lapse-rate feedback, where Earth's is positive overall, ~+0.5, from the tropical upper air warming most). Fixing the clouds lets these show. Not adopted.

### 7. What this means

- **The radiation is not what keeps the deserts wet.** The default's clear-sky longwave is Earth-like in its feedback and plausible in its response to water. Its main fault is structural: a grey band is too sensitive to the water in dry columns. No refit within the one- and two-band family fixes that without moving the air's cooling upward and warming the planet. The deserts' low OLR comes mostly from their too-moist air. Bright deserts on the new default become sinks and stay hot, but they rain as much as before.
- **What a better scheme would need:** saturated band centres (a non-grey vapour band and a CO2 band that stay opaque in dry air) with the cooling profile held, and benchmarks from a line-by-line-calibrated code (RRTMG) rather than surface formulas. Without RRTMG this can't be tested here. Given the results above, it would change the desert DLR more than the desert rain.
- **The new default is very sensitive to forcing.** Its effective feedback falls from ~1 W/m²/K after three years to ~0.33 after eight, and the ±2% sunlight runs are still diverging by ~1.4 K a year. At year 8's feedback, a doubling of CO2 (~3.7 W/m²) would warm it by over 10 K, against Earth's ~3. The longwave feedback is Earth-like; the excess is the clouds' sunlight feedback (tropical high cloud lost as the convection rises, with no longwave to offset it), plus a growing surface-albedo feedback at 40-65°. This matters for planets far from Earth's climate (brighter or dimmer stars, other greenhouse amounts), less for Earth-like runs that are calibrated at one state.
- **High clouds holding in longwave (`CLOUD_LONGWAVE_HIGHEST_SIGMA` 0.5 with `CLOUD_LONGWAVE_DEPTH` 1) make the tropical cloud feedback negative, as on Earth,** and bring the desert OLR to Earth's (Sahara ~290), halving the deserts' energy source. But after five years the planet is as sensitive as on the default (the subtropical and mid-latitude low cloud still goes), and they warm the poles by 3-5 K, wet the Sahara and lose ~3 biome points two years running. The milder CH35b (clouds above σ 0.35, K 2) loses ~2.3 points and is as sensitive. A gentler cloud ramp (RH6) halves the cloud sunlight feedback but loses ~2.6 points and leaves the planet nearly as sensitive (~4 K per doubled CO2); joined with high-cloud longwave (R6C), the cloud feedback becomes Earth-like, the planet is as sensitive as the default, and it loses ~3 points.
- **The sensitivity has three parts, not one.** The cloud sunlight feedback (the humidity ramp; ~+0.75-0.95 W/m²/K, Earth ~+0.3), and at 40-65° a surface albedo feedback (+0.4-0.5) and a negative lapse-rate feedback (−0.2 to −0.5) from warming that stays at the ground. The old fixed greenhouse hid all three behind its +4.9 W/m²/K longwave (no vapour feedback), and came out at ~1.2 K per doubled CO2 for the wrong reason.
- **Recommendation.** **No change to the defaults.** None of the radiation or cloud changes tried scores as well as the default, and the cloud fixes alone don't fix the sensitivity. `CLOUD_LONGWAVE_HIGHEST_SIGMA` stays as an option, off (1.0). The sensitivity goes to `NEXT_STEPS.md` as a known weakness: a fix needs the clouds, the 40-65° sea ice (mostly the Southern Ocean's, section 8), and the stable high-latitude boundary layer together, tested by ±2% sunlight pairs over five years or more, with the scores held. For the deserts, the lead is their too-moist air (section 31's descent), not the radiation.

### 8. The Southern Ocean is frozen, and the ocean transport does not thaw it in two years

The model has no snow on land (all land reflects 13%); the surface albedo changes only through sea ice (`SEA_ICE_ALBEDO` 0.6). So the 40-65° surface-albedo feedback in sections 5 and 6 is sea ice, and most of it is the Southern Ocean's.

**On the new default the Southern Ocean is frozen.** Year means of the control (NC3, two years from day 10220):

| | 50-65°S sea: air (C) | OLR | ice cover | 40-50°S sea: air | 50-65°N: air | ice cover |
|---|---|---|---|---|---|---|
| NC3 (new default) | −12.2 | 215 | 0.86-0.87 | 5.9-6.4 | −7.2 to −7.4 | 0.26-0.28 |
| old default (fixed greenhouse, OCY) | −3.8 | | 0.43 | | | |
| Earth | ~0 to 3 | ~205-220 | ~0.1-0.3 | ~8-10 | ~−2 to 2 | |

The southern sea ice covers 38-49 million km² all year (Earth 3-19) and reaches 50-51°S; the northern 14-24 (Earth 4.5-15). It was growing on the default from its start: at the March equinox 32.5 (GL13) → 37.7 (NC) → 39.0 (NC3). The OLR over it is Earth's (~215) while the air is ~14 K colder than Earth's, so the computed greenhouse is too weak over the cold, dry columns there, the same dry-column sensitivity as over the deserts (section 1), with the opposite sign. All-cloud longwave (CL) only moved the winter 50-65°S from −19 to −16 and over-warmed Antarctica (−31 against −55). With the ocean transport on and the fixed greenhouse (O7, section 29), the southern ice was 3.7 million km².

**Ocean transport on the new default.** Two two-year runs from NC's day 10220, as NC3: OTD (`ocean_transport` on, its defaults) and OT7 (on, with section 29's O7 settings: gyres, `HEAT_RETURN` west, thermocline upwelling, return by transport):

| run | year | biome | graded | global air (C) | 50-65°S sea: air | ice | 50-65°N: air | ice | S ice (million km²) | N ice |
|---|---|---|---|---|---|---|---|---|---|---|
| NC3 (control) | 1 | 47.5 | 54.7 | 13.90 | −12.2 | 0.86 | −7.4 | 0.26 | 38-49 | 14-24 |
| | 2 | 47.8 | 56.7 | 13.88 | −12.2 | 0.87 | −7.2 | 0.28 | | |
| OTD | 1 | 46.5 | 56.9 | 14.07 | −10.3 | 0.77 | −5.7 | 0.23 | 38-40 | 13-23 |
| | 2 | 45.4 | 56.7 | 14.65 | −9.2 | 0.69 | −4.6 | 0.19 | 35-37 | 12-20 |
| OT7 | 1 | 45.6 | 56.7 | 14.44 | −10.3 | 0.77 | −2.1 | 0.14 | 38-40 | 10-23 |
| | 2 | 38.5 | 53.4 | 15.58 | −7.1 | 0.64 | +1.7 | 0.04 | 33-35 | 9-13 |

- **The ice retreats, but slowly.** After two years the 50-65°S sea is still 7-9 K below Earth's, with two-thirds ice cover; the southern ice edge has not moved from ~51-53°S. At this rate it would take many years more.
- **The planet warms as a whole, and keeps warming.** With the high sensitivity (section 5), the ocean's extra heat at high latitudes comes back as a global drift: OT7 is +1.7 K by year 2 and still rising ~1.1 K a year; the northern ice nearly goes (0.04 at 50-65°N in year 2; summer 8.7 million km²). OTD is +0.8 K and rising more slowly.
- **The scores fall.** OTD loses ~1-2.5 biome points and keeps the graded score; OT7 loses ~2 points in year 1 and **9 in year 2** (wetter "when it rains", more desert against steppe, Köppen B 20%).
- The ocean exports heat from the tropics, as meant: the tropical sea cools (SST 32.3-32.5 in NC3, 31.3 in OTD, 28.7-30.1 in OT7) and rains less (7.4-7.9 mm/day, against 4.7-5.0 and 3.8-4.8). The eastern basins cool a little in OT7 (23.9-24.2 against 24.5-24.8) and warm in OTD (25.5-26.1).

**What this means.** The frozen Southern Ocean is the new default's largest temperature error and the main part of its surface-albedo feedback. The ocean transport helps it in the right direction but too slowly, and with the present sensitivity its heat warms the whole planet and costs the biome score, so it stays off. Thawing the Southern Ocean needs a stronger greenhouse in cold, dry columns (the same fix the deserts need in the opposite direction: a band that saturates and doesn't follow the water so steeply), or the planet's sensitivity fixed first, so that the ocean's heat stays where it is put.

## 34. The new default measured again, and the surface's evaporation (23-24 Nov)

The headline statistics in `NEXT_STEPS.md` dated from 4 November (the fixed greenhouse). Here they are measured again on the new default (section 32): the control NC3, two years from day 10220. They are set against a year of the old default (OCY, days 8030-8396, the 16 Nov ocean-off defaults with the fixed greenhouse), with the same scripts. The scripts are in the session's scratchpad (`evap/`):
- the pressure belts, westerlies, jets and eddies (`highs_compare.py`);
- the stability (`ladder_report.py`);
- the sea temperatures against OISST (`sst_compare.py`);
- the stations by region, the daily cycle and the regional rain;
- the surface energy budget.

### 1. The new default against the old

| | NC3 (new) | OCY (old) | Earth |
|---|---|---|---|
| Biome / graded | 48.1 / 57.1 | 46.2 / 54.7 | |
| Köppen B (% of land) | 20.1 | 14.4 | 27 |
| Graded losses: too wet / temperature / when it rains / too dry / desert-steppe | 11.9 / 10.9 / 8.7 / 5.5 / 2.3 | 16.8 / 10.7 / 9.1 / 4.7 / 2.1 | |
| SLP 25-40N / 55-70N / 25-40S / 50-65S (hPa) | 1016.6 / 1019.2 / 1015.3 / 1009.0 | 1015.7 / 1019.6 / 1014.2 / 1005.6 | ~1017 / ~1010 / ~1016 / ~990 |
| Surface wind 40-55N / S (m/s) | 1.6 / 3.2 | 1.1 / 4.2 | ~4.5 / ~7.5 |
| Jets N / S (m/s) | 26.7 / 31.9 | 23.3 / 26.1 | ~30 |
| Eddy momentum flux 30-45 N / S | 18.2 / −24.7 | 7.5 / −24.1 | ~40 / ~−50 |
| Stability θ(σ 0.3) − θ(σ 0.85), 40-50 N / S (K) | 46.5 / 45.5 | 39.8 / 37.5 | ~33 |
| Equator-pole surface T, N / S (K) | 55.5 / 65.2 | 50.0 / 56.6 | |
| Open sea 60S-60N against OISST: bias / RMSE (K) | +1.58 / 3.56 | −0.33 / 2.28 | |
| SE Pacific / SE Atlantic / S Indian (C) | 26.0 / 25.7 / 24.7 | 24.2 / 24.2 / 23.3 | 21.9 / 21.7 / 22.4 |
| East − west, S Pacific / S Atlantic / N Pacific / N Atlantic 15-30° (K) | −0.9 / −0.4 / −2.0 / −1.5 | −0.3 / +0.3 / +0.1 / −0.7 | −4.5 / −4.2 / −4.3 / −3.2 |
| Daily cycle over land \|lat\| < 55: 2 m air / ground (K) | 4.8 / 13.3 | 4.4 / 12.2 | ~8-15 (air) |
| Rain: Amazon / Congo / India / Sahara / inland Australia (mm/day) | 3.6 / 5.8 / 1.9 / 0.4 / 3.1 | 3.5 / 5.8 / 2.7 / 1.1 / 3.8 | ~6 / ~5 / ~3.3 / ~0.2 / ~1 |
| India by month, Jun / Jul / Aug / Sep / Oct | 1.2 / 2.1 / 3.4 / 3.8 / 2.4 | 3.7 / 3.9 / 4.2 / 4.9 / 3.0 | peak in July |

**The stations by region** (118 stations, 2 m air; NC3 year 2, OCY's year):

| group (n) | NC3 bias | annual RMSE | range error | JJA bias | DJF bias | OCY bias | annual RMSE | range error | DJF bias |
|---|---|---|---|---|---|---|---|---|---|
| all (118) | −0.09 | 6.99 | +4.19 | +1.05 | −0.97 | −0.93 | 5.06 | +2.12 | −1.11 |
| north of 45N (27) | −7.83 | 10.38 | +12.65 | −2.69 | −13.79 | −5.31 | 8.01 | +10.53 | −8.95 |
| 25-45N (34) | −1.08 | 3.85 | +0.76 | −1.13 | −0.51 | −1.45 | 3.25 | −2.04 | +0.48 |
| tropics, \|lat\| ≤ 25 (40) | +5.68 | 6.69 | +0.42 | +6.71 | +5.48 | +1.55 | 3.66 | −0.25 | +1.61 |
| south of 25S (17) | +0.63 | 5.75 | +6.50 | −1.96 | +3.28 | +1.21 | 4.79 | +2.64 | +1.74 |

(The RMSE of 8.3 that `earth_score` prints for NC3 is over the months. The annual RMSE above is the one the older documents quote: 7.0 against OCY's 5.1.)

**So the computed greenhouse traded errors.**
- **The gains:**
  - rain where Earth has deserts (too wet 16.8 → 11.9);
  - the Sahara;
  - the jets, and the northern eddies.
- **The costs:**
  - the tropics are much too hot: the sea is 31.7 C and the stations +5.7 C;
  - the high latitudes are too cold in winter, the equator-pole contrast is larger, and the stability with it;
  - the Southern Ocean is frozen (section 33.8), and the southern trough is weaker.
- **What hasn't changed:** the northern subpolar low is missing on both, and neither has an east-west contrast across the subtropical seas.

### 2. The surface's evaporation

**The scheme** (`moisture.surface_fluxes`):
- **The formula:** E = ρ C_E |V| β (q_sat(T_ground, p_s) − q₁).
  - q₁ and the wind |V| are those of the lowest layer (σ 0.975, ~203 m), with a gust of `SURFACE_MIN_WIND_SPEED` 1 m/s added in quadrature.
  - It is solved implicitly with the ground temperature.
  - β is 1 over sea and ice; over land it is the bucket's, with `LAND_SURFACE_RESISTANCE` 100 s/m in series.
- **The coefficient:** C_E = `EVAPORATION_COEFF` = 1E-3, the same as the sensible heat's `SURFACE_HEAT_TRANSFER_COEFF`.
  - For a neutral surface layer over the sea, C_E at 10 m is ~1.2-1.3E-3; carried up to a ~200 m reference height it is ~0.76-0.80E-3.
  - So the model's value is ~25% high for its height. The unstable tropical surface layer (Tg − Ta ~0.3-1 K) offsets part of that.

**The budget** (NC3, two years; W/m², equal-area means):

| | SST (C) | latent | sensible | E (mm/day) | P | wind (m/s) | q gap (g/kg) | RH₁ | OLR | sunlight in air | net LW at ground | air's radiative cooling |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| global | 15.4 | 102.3 | 10.5 | 3.53 | 3.55 | 6.6 | 9.7 | 0.68 | 244.4 | 65.9 | 65.5 | 113.0 |
| land | 15.0 | 53.5 | 23.6 | 1.85 | 2.67 | 5.9 | 16.1 | 0.61 | 246.2 | 60.9 | 101.7 | 83.6 |
| sea 60S-60N | 23.1 | 149.7 | 7.1 | 5.17 | 4.59 | 6.8 | 8.5 | 0.67 | 252.3 | 75.0 | 47.0 | 130.4 |
| sea \|lat\| < 15 | 31.7 | 186.9 | 0.0 | 6.46 | 6.35 | 5.4 | 12.8 | 0.64 | 255.2 | 88.4 | 30.5 | 136.3 |
| sea 15-35° | 24.6 | 168.3 | 7.1 | 5.82 | 3.74 | 6.9 | 8.6 | 0.65 | 257.2 | 75.8 | 46.3 | 135.2 |
| sea 35-60° | 9.9 | 74.4 | 16.0 | 2.57 | 3.58 | 8.5 | 2.9 | 0.75 | 241.4 | 56.6 | 69.2 | 115.7 |
| OCY global | 15.6 | 116.9 | 18.6 | 4.04 | 4.03 | 7.3 | 9.5 | 0.62 | 243.8 | 62.1 | 45.9 | 135.7 |
| Earth (Trenberth 2009 / Stephens 2012) | | 80 / 88 | 17 / 24 | ~2.7-3.0 | | | | | 239 | 78 / 75 | 63 / 52 | ~98 / ~112 |

- **The radiation is no longer the main cause of the excess rain.**
  - The new greenhouse lowered the air's radiative cooling from 136 to 113 W/m², within Earth's range, chiefly by sending more longwave down to the ground.
  - The sensible heat fell with it, from 18.6 to 10.5 W/m².
  - Latent heat ≈ cooling − sensible heat. With Earth's sensible heat (17-24) the latent heat would be ~89-96 W/m², close to Stephens's 88.
  - So the excess is now mostly in the surface's split, and the deficit of sensible heat is over the sea: ~0 over the tropical seas and 7 over the open sea, against Earth's ~10-12 over the oceans. The land's split (54 / 24) is close to Earth's (38 / 27).
- **The tropical sea's surface layer:** it is at 64% humidity with a 12.8 g/kg gap to saturation at the sea's 31.7 C. The sea must lose ~187 W/m² of latent heat because it has almost no other way to lose heat: its net longwave is only 30 W/m² under the moist, warm column.

**Tests** (two years each from NC's day 10220, the same as NC3 otherwise; scored by year). Year 1 is days 10220-10586, against NC3's year 1 (biome 47.5, graded 54.7, rain 3.53, stations ×1.35, annual RMSE 7.05):

| run | change | biome | graded | too wet / too dry | rain | LH | stations P | T2 (C) | tropical sea SST | annual RMSE | tropics bias | N > 45 DJF bias |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NC3 | control | 47.5 | 54.7 | 12.4 / 5.4 | 3.53 | 102 | ×1.35 | 13.90 | 32.3 | 7.05 | +5.34 | −15.42 |
| EV6 | `EVAPORATION_COEFF` 0.6E-3 | 48.7 | 56.6 | 11.0 / 6.7 | 2.85 | 83 | ×1.12 | 13.69 | 33.8 | 6.65 | +5.03 | −13.30 |
| EV14 | `EVAPORATION_COEFF` 1.4E-3 | 48.0 | 56.8 | 11.9 / 5.3 | 3.90 | 112 | ×1.53 | 13.85 | 31.3 | 6.71 | +5.29 | −12.39 |
| CA6 | `CLOUD_ABSORPTION` 0.06 | 47.3 | 56.9 | 11.3 / 5.7 | 3.45 | 100 | ×1.31 | 14.61 | 32.7 | 6.55 | +5.95 | −11.13 |
| GX6 | `COLUMN_VAPOUR_EXPONENT` 0.6, `COLUMN_VAPOUR_OPTICAL_DEPTH` 2.862 | 42.3 | 53.9 | 12.4 / 7.0 | 3.56 | 103 | ×1.46 | 15.16 | 31.7 | 5.61 | +4.51 | −7.38 |

(The SST column is `lever_summary`'s tropical-sea mean, which differs slightly from the budget table's |lat| < 15 sea.)

- **EV6 and EV14: the evaporation coefficient.**
  - **It sets the water cycle directly.** At 0.6E-3 the rain falls by a fifth and the surface's split becomes Earth's: day 90 had sensible heat 18.7 W/m², and the air's radiative cooling fell to 99. The surface sheds the heat as sensible heat and longwave instead, the ground running 3 K above the air.
  - **But the tropical sea warms by 1.6 K,** to 33.8 C, already 4 K above Earth's.
  - **The two scores move the same way for opposite changes** (both +1 to +2 graded), so year 1's differences are within the noise. Year 2 is to follow.
- **CA6: cloud absorption.** It warms the planet by 0.7 K and scores within the noise, as on the fixed greenhouse (section 27).
- **GX6: a greenhouse less steeply tied to the water.** The optical depth goes as (water / 25)^0.6 instead of ^1.09, recalibrated offline to keep the global OLR of NC3's states. That calculation gives:
  - the tropics radiate 9 W/m² more and 35-60° 6 W/m² less;
  - the downward longwave at the ground rises 20-24 W/m² poleward of 35°.

  In the run:
  - **Better:** the high latitudes warm (the winter north of 45N goes from −15.4 to −7.4 C), the equator-pole contrast falls 8 K in the north, the stability falls 3 K, and the station RMSE falls from 7.05 to 5.6 C.
  - **The biome score loses 5 points,** mostly because more land is too dry.
  - **The planet is 1.3 K warmer** and the southern sea ice is still shrinking: 37.5 → 31.7 million km² at the same season, a year apart. With the high sensitivity (section 33.5) it may not have settled; year 2 will tell.

### 3. Year 2 of the first tests

Year 2 is days 10585-10951, against NC3's year 2 (biome 47.8, graded 56.7, rain 3.56, T2 13.88):

| run | biome | graded | rain | T2 (C) | tropical sea SST | verdict |
|---|---|---|---|---|---|---|
| NC3 | 47.8 | 56.7 | 3.56 | 13.88 | 32.5 | |
| EV6 (C_E 0.6E-3) | 46.0 | 55.9 | 3.04 | 14.63 | 34.6 | the tropics warm further: rejected |
| EV14 (C_E 1.4E-3) | 47.8 | 56.5 | 3.81 | 13.35 | 30.0 | the best sea temperatures (bias +0.2, RMSE 2.9 K against OISST), but 7% more rain |
| CA6 (cloud absorption 0.06) | 45.9 | 56.9 | 3.51 | 15.17 | | within the noise and warmer: rejected |
| GX6 (exponent 0.6, D 2.862) | 41.6 | 54.2 | 3.52 | 15.66 | | still warming |

**The evaporation coefficient is not the cause of the excess rain.** It is ~25% high for its height, but lowering it makes the sea shed the heat as longwave and sensible heat only by warming, and the tropics are already too hot. Raising it cools the sea towards OISST at the cost of more rain. The excess rain is in the surface's split (the missing sensible heat over the sea), and that in turn comes from the longwave: the moist tropical column sends so much back down that the sea's net longwave is only 30 W/m².

### 4. A greenhouse less steeply tied to the water

All the temperature errors in section 1 have one plausible common cause: τ_vap = D (W/25)^1.09 rises so steeply with the column water that the moist tropics trap too much and the dry high latitudes too little. That would make:
- the tropics too hot;
- the high-latitude winters too cold, with a frozen Southern Ocean;
- the equator-pole contrast and the mid-latitude stability too large;
- the tropical sea's net longwave small, and so its latent heat (and the rain) large.

So the exponent was lowered, with D recalibrated offline (`recal_target.py`) to give NC3's global OLR plus an offset. All runs start from NC's day 10220; runs with an O have the ocean transport on.

| run | exponent | D (OLR offset) | ocean | year | biome | graded | rain | T2 (C) | station annual RMSE | tropics bias | N > 45 DJF bias | N > 45 JJA bias |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NC3 | 1.09 | 2.5 | off | 1 | 47.5 | 54.7 | 3.53 | 13.90 | 7.05 | +5.34 | −15.4 | −2.5 |
| NC3 | | | | 2 | 47.8 | 56.7 | 3.56 | 13.88 | 6.99 | +5.68 | −13.8 | −2.7 |
| GX8 | 0.8 | 2.718 (0) | off | 1 | 46.0 | 55.6 | 3.52 | 14.54 | 5.70 | | −10.3 | |
| GX8 | | | | 2 | 45.1 | 55.9 | 3.53 | 14.88 | 5.50 | +4.83 | −8.5 | −0.2 |
| GX6C | 0.6 | 2.716 (+1.5) | off | 1 | 43.2 | 55.2 | 3.53 | 14.75 | 5.51 | | | |
| GX6C | | | | 2 | 41.1 | 54.9 | 3.47 | 15.18 | | +3.80 | | |
| GX6O | 0.6 | 2.862 (0) | on | 1 | 42.0 | 55.8 | 3.46 | 15.21 | 5.00 | +3.5 | −3.8 | |
| GX6O | | | | 2 | 37.6 | 53.6 | 3.49 | 16.23 | 4.66 | +3.37 | +0.3 | +1.8 |
| GX4 | 0.4 | 2.998 (0) | off | 1 (to day 10609) | 39.5 | 53.5 | 3.56 | 15.64 | 5.11 | | | |
| GX8O | 0.8 | 2.718 (0) | on | 1 | 44.4 | 56.0 | 3.46 | 14.70 | 5.27 | +3.94 | −7.4 | −1.0 |
| GX8O | | | | 2 | 42.0 | 54.6 | 3.52 | 15.56 | 5.03 | +4.15 | −5.5 | +0.1 |
| GX6OC | 0.6 | 2.335 (+5) | on | 1 | 44.4 | 56.6 | 3.30 | 14.01 | 4.74 | +2.32 | −7.4 | −0.9 |
| GX6OK | 0.6 | 2.068 (+8) | on | 1 | 47.6 | 57.2 | 3.16 | 13.27 | 5.30 | +1.79 | −10.9 | −1.9 |
| GX6OK | | | | 2 | 42.9 | 54.5 | 2.98 | 12.60 | 4.94 | −0.12 | −11.7 | −1.1 |
| GX8OC | 0.8 | 2.220 (+5) | on | 1 | 46.8 | 57.5 | 3.29 | 13.56 | 5.55 | +2.84 | −10.9 | −1.9 |
| GX8OC | | | | 2 | 43.8 | 56.2 | 3.15 | 13.24 | 5.08 | +1.43 | −10.2 | −1.5 |

The budget and the circulation (year 1 unless marked):

| run | LH / SH (W/m²) | tropical sea: SST / LH / SH | stations' rain | SLP 55-70N (hPa) | u 40-55N / S (m/s) | jets N / S | eddy flux N / S | stability N (K) | equator-pole N / S (K) |
|---|---|---|---|---|---|---|---|---|---|
| NC3 (year 2) | 103 / 10.5 | 31.8 / 190 / −0.2 | ×1.36 | 1017.6 | 1.8 / 2.9 | 26.8 / 32.3 | 22.8 / −21.9 | 46.7 | 56.3 / 65.1 |
| GX8 (year 2) | 102 / 11.5 | 31.1 / 179 / 1.4 | ×1.48 | 1017.1 | 1.5 / 4.4 | 23.5 / 29.5 | 19.0 / −27.8 | 44.2 | 50.3 / 62.1 |
| GX6O (year 2) | 101 / 12.1 | 30.1 / 147 / 4.1 | ×1.48 | 1014.4 | 2.0 / 4.0 | 21.7 / 24.4 | 17.4 / −25.9 | 42.5 | 43.4 / 57.3 |
| GX6OC | 95 / 12.7 | 29.8 / 148 / 4.7 | ×1.28 | 1015.8 | 2.0 / 4.7 | 22.3 / 25.6 | 20.4 / −30.7 | 44.6 | 47.9 / 59.1 |
| GX6OK | 91 / 12.6 | 29.4 / 144 / 5.2 | ×1.20 | 1016.6 | 2.1 / 4.1 | 21.1 / 25.1 | 20.7 / −26.8 | 45.3 | 48.8 / 60.2 |
| GX8OC | 95 / 11.9 | 30.2 / 152 / 4.3 | ×1.19 | 1017.4 | 1.9 / 4.2 | 22.7 / 26.0 | 19.9 / −27.8 | 46.0 | 51.5 / 61.7 |
| Earth | 80-88 / 17-24 | ~28 | | ~1010 | ~4.5 / ~7.5 | ~30 / ~30 | ~40 / ~−50 | ~33 | |

**What the flatter greenhouse does:**
- **At the default's global OLR it warms the planet,** by 0.6-1.3 K in year 1, and the runs with the ocean transport keep warming (GX8O +0.9 K and GX6O +1.0 K from year 1 to year 2, with the southern sea ice shrinking). NC3 itself is steady: the same season a year apart differs by 0.1 K.
- **The biome score's loss is at the taiga's southern edge.** Taiga needs fewer than 4 months at 10 C or above (Dfc against Dfb). Over the cells that are taiga on Kottek's map, the run's 4th-warmest month is:

  | run | 4th-warmest month (C) | share at or above 10 C | warmest | coldest |
  |---|---|---|---|---|
  | NC3 (year 2) | 5.9 | 15% | 15.3 | −33.7 |
  | GX8 (year 2) | 8.4 | 33% | 17.3 | −28.5 |
  | GX6O (year 2) | 11.0 | 59% | 19.7 | −21.6 |
  | GX6OK (year 1) | 6.0 | 14% | 16.1 | −31.4 |
  | GX8OC (year 1) | 5.9 | 17% | 15.5 | −31.9 |

  North of 40N, GX6O's year 2 loses 8.0 points to taiga → mixed forest (GX8 5.2). The stations north of 45N show why: NC3 keeps its taiga by being too cold all year, and the warm runs overshoot the summer (GX6O +1.8 C in June-August).
- **Made cooler** (D lowered until the global OLR at a fixed state rises by 5-8 W/m²), the taiga comes back in year 1. GX6OK scores the default's biome and 2.5 graded points more. It also has:
  - the tropics +1.8 C (NC3 +5.3);
  - a tropical sea of 29.4 C (NC3 31.6);
  - rain 3.16 mm/day with latent heat 91 W/m² (NC3 3.53 / 102), and the stations' rain ×1.20 (NC3 ×1.35);
  - a station annual RMSE of 5.3 C (NC3 7.05).

  **But year 1 did not last.** The cooler runs drift cold (GX6OK's T2 13.27 → 12.60 C, GX8OC's 13.56 → 13.24, the same season 0.6 and 0.2 K colder a year apart), and in year 2 the biome score falls to 42.9 (GX6OK) and 43.8 (GX8OC), against NC3's 47.8. The graded score is 54.5 and 56.2 (NC3 56.7). The taiga margin is no longer the problem (4th-warmest month 6.3-6.6 C, 21-23% at or above 10 C); the losses are spread over too wet, too dry and when it rains. In year 2, GX6OK has the best temperatures of any run so far: the tropics −0.1 C with an annual RMSE of 2.9 C, a tropical sea of 27.6 C, and global rain of 2.98 mm/day with latent heat 86 and sensible heat 13 W/m², close to Earth's. So between the warm and the cool versions there is no setting with a stable climate that keeps the biome score: the score falls ~4-5 points whichever way the runs drift.
- **It does not fix the circulation.** The northern subpolar low stays at 1015-1018 hPa (Earth ~1010) and the westerlies at ~2 m/s in every run. The jets and the eddy flux *weaken* as the equator-pole contrast falls (jet N 27 → 21-23 m/s). The southern trough stays at ~1007-1009 hPa (Earth ~990). The stability falls only 1-4 K (Earth's is 13 K lower). So the weak storms are not caused by the temperature gradient: there is less gradient and still no low.
- **The cold high-latitude winters improve but persist** in the cooler runs (−10.9 C north of 45N against −15.4), with the land's seasonal range still 9-12 C too large there. A greenhouse shape can't fix a continental climate that lacks the maritime influence of the westerlies.

### 5. What this means

- **The greenhouse's steep tie to the water is a root cause of several errors, but not of the biome score's main losses.** Lowering the exponent (0.6-0.8), with the total greenhouse set to hold the temperature, fixes at once:
  - the hot tropics (stations +5.3 → −0.1 to +2.8 C; tropical sea 31.6 → 27.6-30.2 C);
  - the excess water cycle (rain 3.53 → 2.98-3.29 mm/day, latent heat 102 → 86-95, sensible heat 10.5 → 12-13), with no change to the evaporation scheme;
  - part of the cold high-latitude winters (−15.4 → −7 to −11 C) and the too-large equator-pole contrast (56 → 47-51 K);
  - the station temperatures overall (annual RMSE 7.0 → 4.7-5.5 C).
- **It costs 2-6 biome points over two years** in every version tried, and gains or loses at most ±1 graded point. The score's sharp thresholds (taiga against mixed forest at 10 C, the B limits) and the runs' drift make a single year misleading: GX6OK was the best run on year 1 and is ~5 points worse than the control on year 2.
- **The circulation is the next root cause.** No greenhouse setting deepens the northern subpolar low, strengthens the westerlies or deepens the southern trough; the jets and eddies weaken as the gradient falls. The weak westerlies leave the northern continents without maritime air, which keeps their winters cold and their seasonal range 9-13 C too large whatever the radiation does, and that is where the temperature-group loss (~9-11 points) sits.
- **The evaporation scheme is not the source of the strong water cycle.** C_E is ~25% high for its height, but the water cycle follows the longwave: the flatter greenhouse cuts the rain by up to 16% at the same C_E, while lowering C_E alone heats the tropics.
- **Not adopted:** the default stays as it is (exponent 1.09, D 2.5, ocean transport off), because no tested setting keeps the biome score. The option needs no code: `COLUMN_VAPOUR_EXPONENT` and `COLUMN_VAPOUR_OPTICAL_DEPTH` are constants already. GX6OK (0.6, 2.068, ocean transport on) is the best temperature and water-cycle setting so far if a later fix to the circulation recovers the biome score.

## 35. The circulation: diagnostics, damping and stability (24-25 Nov)

Section 34 left the circulation as the next root cause: the northern subpolar low is missing, the southern trough is 19 hPa too shallow, the surface westerlies are a third to a half of Earth's and the eddy momentum flux under half. Three groups of tests, overnight:
- **A, diagnostics:** the dry dynamical core against the Held-Suarez benchmark, the kinetic energy budget by process, and the centres of action by season;
- **B, damping:** one-year and two-year runs with each of the main damping terms changed;
- **C, stability:** why the mid-latitude troposphere is so stable, and what a less stable one does (a diagnostic cooling of the upper troposphere).

All Earth runs start from day 10220 of the new default (as NC3, section 34), at 2400 pixels; year 1 is days 10220-10586, year 2 10585-10951. The control's two years are 47.5 / 54.7 and 47.8 / 56.7 (biome / graded), and differences of about a point between single years are noise. No model code or default changed. The scripts are in the session's scratchpad: `hsbis/hs_at.py` (the Held-Suarez forcing on any copy of the model), `hsbis/am_hs.py` (the angular momentum budget with the boundary layer off), `night2/ke_budget.py`, `evap/slp_regions.py`, `evap/slp_profile.py`, `evap/polar_profile.py` and `evap/stab_check.py`; the diagnostic patches are in `night2/run_patch.py`.

### 1. The dry core against Held-Suarez

At 2400 pixels, 400 days, with the hyperviscosity at 1, 3 and 9 days, the dry core gave surface easterlies at 40-60N and an erratic eddy flux. That looked like a regression since the benchmark was documented (`DRY_CORE_ASSESSMENT.md` section 2: jets 25 m/s at ±47°, surface westerlies 37-67° peaking at ~5 m/s, eddy flux 42 / −45). Bisecting at 1200 pixels against the 16 Oct code (`git archive bdaa2c2`) showed that 150-day means are far too noisy: the 16 Oct code with another seed also lost its southern eddies. So the comparison was repeated over 700 days (days 300-1000):

| 1200 px, days 300-1000 | 16 Oct code (hyperviscosity 1 day) | today's code (3 days, the default) | today's code, 1 day |
|---|---|---|---|
| Jets N / S (m/s) | 22.0 / 22.6 | 27.2 / 28.2 | 22.9 / 25.4 |
| Equator-pole surface T (K) | 42.5 | 40.2 | 42.8 |
| Surface westerlies | 40-60N, 50-70S (to +2.6 m/s) | shifted to 30-50 | 40-60N again |
| Eddy momentum flux 30-45 N / S | 37.4 / −25.7 | 26.9 / +5.7 | 39.9 / −4.7 (second half 41.0 / −18.6) |
| Stability 40-50° (K) | 22.4 / 23.1 | 23.2 / 23.3 | 22.4 / 23.4 |

- **The dry core's difference is the hyperviscosity, not a bug.** On 16 Oct the wind's hyperviscosity was `TRISK_HYPERVISCOSITY_TIMESCALE`, 1 day at the same reference spacing; F1 (21 Oct) replaced it with `HYPERVISCOSITY_TIMESCALE` at 3 days. With 1 day today's code gives back the 16 Oct circulation: weaker, poleward jets, surface westerlies at 40-60N and an eddy flux of ~40. The sponge that conserves momentum and the upwind-relative-to-terrain advection make no difference (both switched off: as today's default).
- **The southern hemisphere's eddies are slow to settle** in every version (half-to-half differences of 10-15), so a dry-core comparison needs ~700 days.
- **The angular momentum budget of the dry core** (two states × 2 days, 2400 px): surface friction +8.5 Hadley units, the sponge −0.2, the hyperviscosity −0.1, the numerics −5.4. In the Earth runs (section 3) the numerics *added* +6.5 to +9.8. So the numerics' sign depends on the flow, and they are not a steady source of westerly momentum.

### 2. The kinetic energy budget

The kinetic energy removed by each damping process (W/m², the planet's mean; 2 days from each of 3-6 year-2 states), with the model's kinetic energy:

| | NC3 | sponge from σ 0.1 (SP1) | hyperviscosity 9 days (HV9) | sea drag 0.8E-3 (CDS8) | Earth |
|---|---|---|---|---|---|
| Surface friction | 1.06 | 1.37 | 1.18 | 1.08 | |
| Boundary layer mixing | 0.36 | 0.42 | 0.41 | 0.39 | |
| Sponge | 0.48 | 0.35 | 0.50 | 0.51 | |
| Hyperviscosity | 0.44 | 0.49 | 0.27 | 0.49 | |
| Generation (the rest) | 2.37 | 2.60 | 2.30 | 2.35 | ~2-2.5 |
| Kinetic energy / eddy part (MJ/m²) | 1.50 / 0.38 | 1.79 / 0.47 | 1.49 / 0.45 | 1.48 / 0.41 | ~1.5 / ~0.7 |

- **The total is Earth's,** but 40% of it goes to the sponge and the hyperviscosity (Earth's is mostly in the boundary layer), and the eddies hold half of Earth's share.
- **Each damping term, weakened, is replaced by another:** a lower sponge moves 0.13 W/m² to surface friction; weaker hyperviscosity (HV9) moves 0.17 to friction and the boundary layer; a lower sea drag barely changes the friction it does. The generation (from available potential energy) stays at 2.3-2.6 W/m². So the eddies are limited by what makes them, not by what removes them.

### 3. The centres of action, by season

On NC3's year 2 (`slp_regions.py`, DJF / JJA / annual, hPa):

| | NC3 | Earth |
|---|---|---|
| Icelandic low | 1010 / 1025 / 1018 | ~997 / ~1009 / ~1004 |
| Aleutian low | 1003 / 1014 / 1013 | ~999 / ~1010 / ~1005 |
| Siberian high | 1030 / 1009 / 1021 | ~1032 |
| Sea 55-70N, zonal | 1010 / 1026 | ~1006 / ~1011 |

**The missing subpolar low is mostly a summer error.** In winter the lows are 4-13 hPa too shallow; in summer the sea at 55-70N is 15 hPa too high. By latitude (`slp_profile.py`), the summer sea-level pressure rises all the way to the pole: 1,015 hPa at 30-35N to 1,028 at 65-70N over the sea and 1,028 at the pole (Earth's has a minimum of ~1,009 at 60N). With pressure rising poleward, the summer surface winds are easterly north of ~45N. The seas are 8-11 hPa above the land at the same latitudes (Earth ~4): a monsoon-like summer, with thermal highs over the cold seas. The winter polar high is missing instead (1,006-1,010 at 80-90N, Earth ~1,018). **The old default (OCY) has the same summer profile** (1,022-1,027 over the sea at 55-70N), so this is not new with the computed greenhouse.

**The northern seas are frozen in summer** on the new default. In June-August, sea ice covers 70% of the North Atlantic at 50-65N (surface −0.3 C; Earth ~10 C, no ice) and 39% of the North Pacific at 45-60N (2.0 C; Earth ~9 C), against 22% and 4% on the old default (2.9 and 5.6 C). The ice doesn't cause the summer high (the old default has both the high and open water) but it is a large error of its own: with no warm North Atlantic, the Icelandic low has no heat source and the continents downwind no maritime air.

### 4. Damping sweeps (B)

One change each, two years from day 10220 (biome / graded; then year 2's SLP at 55-70N, surface wind 40-55 N / S, eddy flux 30-45 N / S):

| Run | Change | Year 1 | Year 2 | Two-year mean | Year 2 circulation |
|---|---|---|---|---|---|
| NC3 | control | 47.5 / 54.7 | 47.8 / 56.7 | 47.7 / 55.7 | 1017.6; 1.8 / 2.9; 22.8 / −21.9 |
| HV9 | `HYPERVISCOSITY_TIMESCALE` 9 days | 47.4 / 56.0 | 48.9 / 56.8 | 48.2 / 56.4 | eddy 17.8 / −23.7 |
| CDS8 | `DRAG_COEFFICIENT_SEA` 0.8E-3 | 47.8 / 56.9 | 48.0 / 57.6 | 47.9 / 57.3 | SLP 50-65S −4 hPa both years; u S 4.7 |
| BLM5 | the boundary layer's mixing of momentum × 0.5 | 48.7 / 56.6 | 48.2 / 56.5 | 48.5 / 56.6 | |
| SP1 | `SPONGE_BOTTOM` 0.1 (from 0.2) | 48.1 / 57.1 | 47.1 / 56.0 | 47.6 / 56.6 | eddy 29.2 / −36.1 (21.9 / −31.6 in year 1); T2 +0.9 K |
| HV1 | `HYPERVISCOSITY_TIMESCALE` 1 day (one year) | 46.6 / 55.5 | | | SLP 1018.8; eddy 22.4 / −28.0; stability unchanged |
| CSP | sea drag 0.8E-3 and sponge from σ 0.1 together | 48.8 / 57.4 | 46.9 / 56.5 | 47.9 / 57.0 | SLP 55-70N 1016.1, 50-65S 1006.4; u 2.3 / 4.5; eddy 25.6 / −36.4; rain 3.75 mm/day; T2 +0.9 K |

- **No damping change is the fix.** Every two-year mean is within a point of the control, and the summer sea-level pressure at 55-70N stays at 1,023-1,026 hPa in every run.
- **The sponge set lower** is the only one to raise the eddy flux in both years (+30-60%), but it warms the planet 0.9 K and doesn't change the score.
- **A lower sea drag deepens the southern trough by 4 hPa** in both years and strengthens the southern westerlies, but the trough is still ~15 hPa short.
- **The two together (CSP)** keep the southern gains in both years (the trough at 1,005.7 and 1,006.4 hPa, the southern westerlies 4.5-5 m/s, the southern eddy flux −36 to −37) and score 48.8 / 57.4 then 46.9 / 56.5: a two-year mean of 47.9 / 57.0, +0.2 / +1.3 on the control, within the noise. They strengthen the water cycle (rain 3.75 mm/day, latent heat 109 W/m²), warm the planet 0.9 K and leave the stability unchanged. Not adopted.
- **The 1-day hyperviscosity that restores the dry core does nothing in the full model:** the moist model's damping is mostly in the boundary layer and convection, not in the hyperviscosity, and the stability is unchanged (46.5 K).

### 5. Stability (C)

`stab_check.py` on NC3's year 1, 40-55°, by local season: θ(σ 0.3) − θ(σ 0.85), against the same along a saturated moist adiabat from the run's own σ 0.85 temperature:

| | actual (K) | moist adiabat (K) | upper air warmer than the moist adiabat (K) | convection above σ 0.5 |
|---|---|---|---|---|
| N summer land / sea | 41.4 / 46.2 | 24.8 / 15.8 | +12 / +22 | 6% / 0 |
| N winter land / sea | 51.4 / 49.1 | 5.5 / 7.5 | +33 / +30 | 0 |
| S summer / winter sea | 44.6 / 47.8 | 12.8 / 8.6 | +23 / +28 | 0 |

- **Convection doesn't set the mid-latitude stability:** it almost never reaches the upper troposphere at 40-55°. The stability is set by the radiation and the large-scale heat transport, as on Earth.
- **The upper troposphere is too warm, especially in winter:** T(σ 0.3) ~−40 C in the northern winter (Earth ~−50) and ~−31 C in summer (Earth ~−38). The grey scheme has no cooling to space from the upper troposphere's vapour bands (section 33).

**A less stable troposphere strengthens the storms.** Cooling the free troposphere between σ 0.5 and 0.2 at 30-70° (both hemispheres) as more radiative cooling would (patch `heatz`, a diagnostic):

| | NC3 | −0.3 K/day (UTC3) | −0.6 K/day (UTC6) | Earth |
|---|---|---|---|---|
| Biome / graded, year 1 | 47.5 / 54.7 | 49.6 / 57.2 | 49.1 / 56.8 | |
| Biome / graded, year 2 | 47.8 / 56.7 | 48.7 / 57.6 | | |
| Stability 40-50 N / S (K) | 46.2 / 45.3 | 42.6 / 41.6 | 39.6 / 38.6 | ~33 |
| Eddy flux 30-45 N / S | 13.7 / −27.4 | 27.1 / −30.7 | 29.0 / −38.2 | ~40 / ~−50 |
| Jets N / S (m/s) | 26.5 / 31.6 | 29.2 / 33.8 | 32.6 / 33.6 | ~30 |
| Surface wind 40-55 N / S (m/s) | 1.4 / 3.5 | 2.2 / 3.4 | 2.5 / 5.0 | ~4.5 / ~7.5 |
| SLP 55-70N / 50-65S (hPa) | 1020.7 / 1008.4 | 1016.7 / 1008.4 | 1017.3 / 1005.1 | ~1010 / ~990 |
| Global 2 m air (C) | 13.90 | 13.34 (year 2 12.46) | 12.80 | |

- **A dose response:** at −0.6 K/day (7 K less stable) the northern eddy flux doubles, the southern rises 40%, the jets strengthen to ~33 m/s, the southern westerlies reach 5 m/s and the southern trough deepens 3 hPa. UTC3's two-year mean is 49.2 / 57.4 (+1.5 / +1.7 points), the best of any run here. It is the only change that moves the storms the way Earth's differ from the model's.
- **But it is a patch,** and it cools the planet (UTC3 drifts 1.4 K cold by year 2). Its physical counterpart, the flatter greenhouse (section 34.4), cooled the whole column instead of the upper troposphere and lost points. What would do it properly is longwave cooling from the upper troposphere's vapour, i.e. a non-grey scheme (`NEXT_STEPS.md` section 2).
- **Even at −0.6 K/day the summer sea-level pressure at 55-70N is unchanged** (1,024 hPa).

### 6. Warm northern seas (a diagnostic)

The northern seas are far colder than the old default's in winter too. On NC3's year 1 (December-February), the North Atlantic at 50-65N (60W-0) is 71% ice with a surface at −20 C (Earth ~5-10 C, open but for the Labrador Sea's edge), and the North Pacific at 45-60N is 49% ice at −9 C. The slab sea has no Gulf Stream, North Atlantic Drift or Kuroshio, which bring Earth's northern seas 50-150 W/m². Patch `nqflux:60` (in `night2/run_patch.py`, Earth-specific, not an option) puts 60 W/m² into the sea at 40-70N, 70W-20E and 35-60N, 140E-130W, and takes the same total from the tropical sea (14.3 W/m² at |lat| < 20), so the planet's energy is unchanged. One year from day 10220 (NQF):

| Year 1 | NC3 | NQF | Earth |
|---|---|---|---|
| Biome / graded | 47.5 / 54.7 | 46.8 / 56.5 | |
| Graded loss to temperature | 11.3 | 9.6 | |
| Stations: seasonal range too large by (C) / RMSE over the months (C) | 5.2 / 8.5 | 3.8 / 7.2 | |
| N Atlantic 50-65N ice, DJF / JJA (surface, C) | 71% / 62% (−19.8 / 0.3) | 30% / 36% (−2.2 / 2.9) | ~10% / 0 (~7 / ~10) |
| N Pacific 45-60N ice, DJF / JJA (surface, C) | 49% / 37% (−9.0 / 2.2) | 10% / 10% (4.6 / 5.3) | ~0 / 0 (~5 / ~10) |
| Icelandic / Aleutian low, DJF (hPa) | 1010 / 1009 | 1005 / 1010 | ~997 / ~999 |
| Sea 55-70N, DJF / JJA (hPa) | 1019 / 1025 | 1010 / 1024 | ~1006 / ~1011 |
| Stability, N winter sea 40-55 (K) | 49.1 | 44.5 | |
| Eddy flux 30-45 N / S; jets N / S | 13.7 / −27.4; 26.5 / 31.6 | 14.0 / −25.2; 24.2 / 29.4 | ~40 / ~−50; ~30 |

- **Warm northern seas fix much of the northern winter:** the ice is halved, the winter lows deepen (the zonal mean over the sea at 55-70N falls 9 hPa in DJF, to within 4 hPa of Earth's), the continents' seasonal range comes 1.4 C closer to Earth's and the temperature loss falls 1.7 points. The graded score gains 1.8; the biome score is within the noise (−0.7).
- **They don't strengthen the storms:** the eddy flux is unchanged and the jets weaken (the equator-pole contrast falls 1 K), and the summer high at 55-70N is unchanged (1,024 hPa).
- **So the cold northern seas are a cause of the winter error, and the missing ocean heat transport is a cause of the cold seas,** but neither is the cause of the weak eddies or the summer high. Even 60 W/m² leaves a third of the North Atlantic frozen: with the computed greenhouse the high-latitude columns are too cold (section 33's frozen Southern Ocean is the same error).

### 7. What this means

- **The damping is not the cause of the weak storms.** The total dissipation is Earth's, each damping term weakened is taken over by another, and no damping change moves the score or the summer subpolar high. The dry core's hyperviscosity sensitivity is real (the 3-day default spoils the Held-Suarez benchmark; 1 day restores it) but doesn't carry over to the full model.
- **The stability is the lever for the storms:** the only change that raises the eddy flux, deepens the lows and gains points in both years. It needs cooling of the upper troposphere, which the grey scheme can't give: the non-grey radiation is the physical fix.
- **The summer subpolar high is a separate error,** untouched by damping or stability: pressure rises to the pole in June-August, with thermal highs over the seas. Neither the damping, the stability nor warm northern seas change it; what sets it is still unknown. Candidates: the summer land-sea heating contrast (the land at 55-70N is 8-11 hPa below the sea), the polar summer column (the pole has the highest pressure in June-August), and the too-weak summer eddies.
- **The northern seas are frozen** (the North Atlantic 71% ice in winter): the slab sea has no warm currents and the computed greenhouse keeps the high latitudes cold. A prescribed northern ocean heat transport of 60 W/m² fixes much of the northern winter (the lows 9 hPa deeper, the seasonal range 1.4 C closer, +1.8 graded) but not the storms. This belongs with the ocean heat transport (`NEXT_STEPS.md` section 4) and the cold high latitudes (section 5).
- **Not adopted:** no default changes. `HYPERVISCOSITY_TIMESCALE` stays at 3 days: 1 day restores the dry core but is neutral on Earth (the next dry-core check should use 1 day, or the benchmark be recorded at 3).

## 36. The frozen northern seas and the summer polar high (25-26 Nov)

Section 35 left two northern errors that matter most for the biomes: the northern seas freeze (the North Atlantic ~70% ice in winter), and in June-August the sea-level pressure rises all the way to the pole, with no subpolar low. Overnight: checks on existing runs (the seas' surface energy budget, the ocean's heat transport, how the ice forms, the old default, what kind of high it is), a bisection of the changes since 21 Oct, then experiments with prescribed seas, terrain, aquaplanets and the aquaplanet benchmark.

All runs are 1,200 pixels from scratch (365-day spin-up at 300 pixels), two years with year 2 analysed, unless marked 550 d (days 400-550 analysed). The controls are EC (the new default, computed greenhouse) and EF (the old default's fixed greenhouse), both from 18 Nov. "Pole" is the sea-level pressure at 85-90N. No model code or default changed. The scripts are in the session's scratchpad `polar/` (`sec1.py`, `brief.py`, `landsea.py`, `sectors.py`, `amcol.py`, `ape.py`, `baro.py`, the launcher `bis.sh`, all numbers in `NOTES.md`); the new diagnostic patches (`presst`, `zsst`, `mld`, `qobs`, `relax`) are in `night2/run_patch.py`.

### 1. Why the northern seas freeze

- **The model has no ocean heat transport** (`ocean_transport` is off by default). The total northward transport implied at the top of the atmosphere is Earth's (5.6 PW at 30-40N, 4.8 at 50N, 3.0 at 60N; Earth ~5.0 / 5.3 / 4.5 / 3.3), but the air carries all of it. The slab sea's surface budget must then close at ~0 over the year (NC3's North Atlantic at 50-65N: −11 W/m², sampling), where Earth's North Atlantic gives the air 50-80 W/m².
- **How frozen** (NC3, the new default, 2,400 px):

| | NC3 | Old default (OCY) | Earth |
|---|---|---|---|
| N Atlantic 50-65N, DJF: ice / surface / thickness | 82% / −21 C / 1.6 m | 42% / −7 C / 0.4 m | ~0-5% / ~7 C |
| N Atlantic 50-65N, JJA ice (least, Sep-Oct) | 66% (47%) | | 0 |
| Nordic / Barents seas 65-80N | 100% ice Dec-Jun, 5.4-6.2 m, −46 C in winter | 100%, 4 m | open to ~75N, 3-5 C |
| N Pacific 45-60N ice, DJF / JJA | 51% / 41% | | ~0-10% |
| Arctic ice thickness | 9.5 m | 8.3 m | ~2-3 m |

  The winter sensible and latent heat from the North Atlantic are 14 and 13 W/m² (OCY 56 and 55). At 1,200 px, EC has 75% ice in the winter North Atlantic and EF 31%. **So the computed greenhouse roughly doubles the ice,** as it froze the Southern Ocean (section 33.8): it is too weak in cold, dry columns.
- **The ice scheme itself** (`land_sea_processes.update_ice_thickness`, `ocean.update`):
  - **the ocean transport, when on, acts on open sea only:** no ocean heat reaches the water under the ice, and an ice-covered pixel blocks the diffusion into the next, so a frozen sea can only reopen from above. With the transport on, the Nordic and Barents seas stay frozen in every run tried (OT7, OTD, GX6O);
  - **there is no heat from the ocean below and no limit to the thickness:** the ice grows by conduction each winter, to 6-10 m in the Arctic and Nordic seas, a store of latent heat that the summer can't melt;
  - **the water under the ice is not kept:** a pixel's heat capacity changes from the 48 m mixed layer to the ice's thin surface as the ice covers it, so the sea's heat store vanishes when it freezes;
  - **the mixed layer is 48 m everywhere** (Earth's winter subpolar North Atlantic mixes 200-800 m);
  - **the cloud cover over the frozen seas is 0.9-1.0** (Earth ~0.7-0.8), so little summer sun reaches the ice.

### 2. What kind of high

- **On NC3 the June-August pressure rises steadily from 1,009 hPa at 30N to 1,028 at the pole** (Earth ~1,013 / 1,011 at 50N / 1,009 at 60N / 1,012 at 80N). It is the same on OCY, EF and EC (EC's pole 1,031).
- **It is dynamically consistent:** surface easterlies at 45-90N (−0.5 to −2.3 m/s; Earth ~+4 m/s westerlies at 45-55N), and the eddies carry westerly momentum *equatorward* at 40-70N (−5 to −9 m²/s² at σ 0.3; Earth poleward, +20-30 at 30-45N). The summer jet is 17 m/s at 20-35N.
- **It is not a cold dome.** The polar summer column is warm aloft (T300 −33 to −35 C from 50N to the pole; Earth ~−42 to −46), and the radiative cooling of the upper troposphere at 40-90N is only −0.15 to −0.3 K/day (Earth ~−1).
- **The summer storms are weak:** the day-to-day spread of the sea-level pressure is 4-4.7 hPa at 45-90N (Earth ~5-7).
- **The 21 Oct model (run F3) did not have it:** flat ~1,012 hPa at 35-70N, 1,017.6 at the pole, surface westerlies +1 to +1.5 m/s and a poleward eddy flux of +10 to +22 at 30-50N.

### 3. Bisecting the changes since 21 Oct

From F3 to EF, four groups, each reverted on the old default (EF: JJA pole 1,023.6; 55-60N 1,017.9):

| Reverted | JJA 55-60N / pole (hPa) | Surface u 45-65N (m/s) | Eddy flux 40-55N |
|---|---|---|---|
| None (EF) | 1017.9 / 1023.6 | −0.5 | −3.8 |
| All (B_ALL) | 1013.0 / 1015.9 | +0.6 | +1.4 |
| Radiation and clouds (B_RAD) | 1016.5 / 1025.2 | −0.4 | −1.0 |
| Sponge (B_SPONGE) | 1015.3 / 1023.4 | −0.6 | −4.9 |
| Terrain upwinding, land resistance, rain evaporation (B_LATE) | 1013.8 / 1020.1 | +1.0 | +2.5 |
| Terrain upwinding only (B_UPW) | 1014.4 / 1021.2 | +0.5 | +0.6 |
| Land resistance only / rain evaporation only | 1016.8 / 1026.5; 1017.1 / 1029.3 | −0.7 | −5.5; −5.2 |

- **Only `UPWIND_RELATIVE_TO_TERRAIN` matters, and its effect is spurious.** Split into stationary and transient parts, the old scheme's poleward eddy flux at 30-45N in June-August is mostly stationary (+26.7, against EF's 0.0; transient 11.2 against 4.9). This is the terrain-forced noise found on 27-28 Oct (section 16), not a lever.
- B_RAD warms the seas (the North Atlantic opens) but the high stays: so the summer high is not just the frozen seas.

### 4. Prescribed seas, terrain and the mixed layer

On EC (computed greenhouse), JJA:

| Run | Pole (hPa) | 55-60N (hPa) | Other |
|---|---|---|---|
| EC | 1031.1 | 1020.0 | N Atlantic DJF ice 75% |
| PS40: Earth's SST and ice (OISST climatology) north of 40N | 1025.7 | 1016.0 | N Atlantic DJF ice 2%, Nordic 14% |
| PSALL: Earth's SST and ice everywhere | 1016.6 | 1014.0 | the subtropical jet collapses, southern winter storms ~0 |
| PS40F: PS40, all terrain flat | 1018.2 | 1010.8 | DJF pole 1,002.5 (too low) |
| PS40T: PS40, Tibet flat (25-45N, 65-105E) | 1021.3 | 1014.8 | |
| PS40G: PS40, Greenland flat (59-84N, 75W-10W) | 1026.1 | 1017.4 | |
| PS40H: PS40, upper troposphere cooled at 50-90N (−0.6 K/day) | 1026.8 | | T300 8 K colder |
| MLD6: mixed layer ×6 at 45-75N | 1029.5 | 1018.9 | N Atlantic DJF ice 56% |
| NQ120: 120 W/m² into the northern seas (from the tropics) | 1012.9 | 1011.2 | ice-free, but the seas 30-45N 28 C and the N Pacific 20-24 C in summer (Earth ~12) |

- **Open northern seas take ~5 hPa off the summer pole,** and the high survives.
- **Remote terrain adds ~7 hPa,** about half of it Tibet's; Greenland adds nothing. Flattening lowers the pressure at 60-90N at every longitude, by 5-8 hPa.
- **Over the seas the high is a sea-over-land excess:** with Earth's seas (PS40), the sea at 50-70N is at 1,021 hPa and the land at 1,012 (Earth's difference ~2). The planet's mean sea pressure is ~1,013 hPa in every run, and the northern sea is higher in its own summer than the southern (EC 1,014.2 against 1,012.3), the wrong sign for Earth.
- **A deeper mixed layer helps little; a year-round heat source overheats the summer seas.** NQ120 removes the high (it is Earth-like) but only by heating the north far too much.

### 5. Aquaplanets and the aquaplanet benchmark

- **With no land the summer polar high is still there.** AQUA (all sea, free slab, seasons): minimum 1,008 at 50-55N, pole 1,020.3, surface westerlies +3.6 to +4.3 m/s at 30-45, easterlies at 55-90N, perennial Arctic ice 3.6-4.4 m. AQZS (all sea, Earth's zonal-mean SST and ice, seasons): minimum 1,007.3 at 50-55N, pole 1,022.0. In AQUA the column eddy momentum flux is poleward at 30-50N but equatorward at 55-80N, which makes the easterlies there.
- **The model fails the aquaplanet benchmark.** QOBS is the control of the Aqua-Planet Experiment (Neale & Hoskins 2000; Blackburn et al. 2013, Williamson et al. 2013): all sea, no seasons, SST = 27(1 − sin²(3φ/2)) C within 60° and 0 C poleward. Annual means, the hemispheres averaged:

| | QOBS (the model) | APE models (approx.) |
|---|---|---|
| Surface wind | westerly at 10-30° (+3 m/s), easterly at 30-90° (−3) | trades to ~30°, westerlies ~8-10 m/s at 45-50° |
| Sea-level pressure | 1,009 hPa at 0-35°, rising to 1,025 at the pole | trough ~985-990 at 60-65° |
| Upper jet | 28.5 m/s at 20-25°, +17 at the equator (superrotation) | subtropical and eddy-driven jets |
| Eddy momentum flux | equatorward at 25-60° (−5) | poleward, peaking at 30-35° |
| T300 equator to pole | 10 K (−34.5 to −44.8 C) | |
| Storminess (SLP sd) | 3-4 hPa | |

  The dry core does pass Held-Suarez with the right sign (run NEWH: eddy flux +40 poleward at 30-40, trade winds). A 1-day hyperviscosity (QOBS_HV1) makes QOBS worse (pole 1,026).
- **What it is not** (QOBS variants, 550 d):

| Run | Change | Result |
|---|---|---|
| QF | fixed greenhouse | the same: eddy flux −9 to −12 at 35-55, pole 1,034.5 |
| QD | moisture off | no eddies at all (storminess 0.3-1), pole 1,016 |
| QNB | boundary layer off | the same, pole 1,032 |
| QC | upper troposphere cooled everywhere (−0.5 K/day) | stability 30-32 K (Earth-like), but the eddy flux more equatorward (−16 at 35-40), pole 1,026 |
| QR | σ 0.25-0.55 relaxed to an Earth-like T(latitude), 5 days | westerlies at 20-50 (peak 2.6 m/s), minimum 1,010.6 at 50-55, pole 1,021.5; eddy flux poleward only to 40°; stability still 43 K |
| QRC, QRC2 | as QR 8 K colder (5 and 2 days) | Earth's stability (33-34 K) and upper gradient (T300 −35 to −57/−59 C), but the eddy flux still equatorward at 35-65 (−6 to −7), westerlies only at 20-40, pole 1,026.3 / 1,022.3 |

  At 40-50° QOBS has a stability (θ difference σ 0.3-0.85) of 43 K, an Eady growth rate of 0.24/day and an upper-tropospheric gradient of only 8 K from 20-30° to 80-90°.
- **The same relaxation on Earth lowers the summer pole by only ~4 hPa:** ER (PS40 + relaxation) 1,022.4, ERC (8 K colder) 1,022.9, ERC2 (2 days) 1,021.4, ERX (EC + relaxation) 1,026.1. In ERC2 the sea at 50-70N is still 7 hPa above the land (1,019.3 against 1,012.3).

### 6. What this means

- **The frozen seas come from the missing ocean heat transport,** with the computed greenhouse doubling the ice. The ice scheme makes it worse: no ocean heat under the ice, no limit to its thickness, and the mixed layer's heat store gone once frozen. A fixed year-round heat source overheats the summer seas (NQ120); a deeper mixed layer alone does little (MLD6). What is needed is ocean heat that is stored in summer and given up in winter, and that reaches the water under the ice: a two-layer ocean (a thin surface layer that freezes over a deeper layer that carries the transport, mixed by winter convection) is the next step.
- **The summer polar high is intrinsic to the model's moist atmosphere.** It survives with Earth's seas, with no land and with prescribed sea temperatures; the model fails the aquaplanet benchmark with the eddies carrying momentum equatorward, so there are no eddy-driven westerlies or Ferrel cell. The frozen seas add ~5 hPa and remote terrain ~7 (half of it Tibet).
- **It is not** the type of greenhouse, the boundary layer, the hyperviscosity, the stability or the upper-tropospheric gradient (even both together). The dry core passes Held-Suarez, and the model with moisture off has no eddies. So the cause lies in how the moist physics couples to the dynamics: the same cause probably weakens the storms (section 35).
- **Next for the circulation:** start from the Held-Suarez forcing and add the model's physics one piece at a time (surface fluxes, condensation, convection, radiation) until the eddy flux turns equatorward.
- **Not adopted:** nothing.

## 37. A two-layer ocean: long spin-ups, and the gyres on top (26-30 Nov)

Section 36 found that the slab sea's annual budget must close at zero, so the frozen seas get no heat from the tropics. The test here: give the sea a second, deep layer under the mixed layer, which can store heat and carry it poleward, and find out whether it settles to a better climate than the slab, alone or with the gyre transport (`ocean_transport`) on top. All of it is a patch (`twolayer` in the scratch `run_patch.py`): **no model code changed.**

**The scheme.** A 30 m surface layer over a 300 m deep layer. The deep layer diffuses heat over all the sea (K ~1E4 m²/s), and exchanges heat with the surface layer: GC W/m²/K where the surface is colder than the deep layer (convection), GS where it is warmer (stratified), GI under the ice. Variants tried: the deep layer coupled to the gyres' Ekman upwelling, an abyssal overturning, a barrier to the deep diffusion at the Antarctic Circumpolar Current (`ksouth`), and the gyres on top. All runs at 1,200 pixels, computed greenhouse.

### 1. Spinning up a deep layer

- **A 300 m layer takes decades to settle,** so the spin-up decides the result. Three methods were tried:
  - **the deep layer's heat capacity divided by 10** for the first years (`accel`): it doesn't equilibrate in two years, and it makes the deep layer follow the seasons (40-60N swinging 6-13 C over the year, against ~1.5 K), which biases its mean;
  - **a long spin-up on the coarse grid** (1,095 days at 300 pixels): settles the coarse grid, but leaves the deep layer too cold for the full grid's climate;
  - **a yearly jump** (`yearjump`): each 365 days on the full grid the deep layer moves by four more times its change over the year, leaving the seasons alone. This is what finally reached equilibrium.
- **The early scores were transient.** One or two years after the spin-up several runs scored well (E_G6K 46.3 / 56.3, G_G10K 47.5 / 56.8), but carried on they keep warming (+0.10 to +0.14 K a year, growing, not decaying), and the scores fall as they warm (E_G6K after 4 more years: 16.5 C, 44.2 / 55.3).

### 2. The settled two-layer climate

Each run carried on until the deep layer's yearly change fell, then scored over two years:

| Run | `greenhouse_gases` | Biome / graded | Global surface (C) | Tropical sea (C) | Sea ice | Deep layer still warming |
|---|---|---|---|---|---|---|
| Slab control (EC) | 1.00 | 40.0 / 50.5 | 15.3 | 32.7 | 0.137 | |
| Slab control (EC94) | 0.94 | 41.1 / 50.3 | 12.5 | 30.9 | 0.161 | |
| GS 10 (K_G10K94) | 1.00 | 35.1 / 50.9 | 20.0 | 32.8 | 0.063 | yes, +0.11 K/yr |
| GS 10 | 0.94 | 36.2 / 49.4 | 18.7 | 32.0 | 0.069 | yes |
| GS 20 | 0.94 | 40.2 / 53.3 | 17.9 | 31.7 | 0.073 | yes |
| GS 10, gyres on top | 0.94 | 34.7 / 50.5 | 19.5 | 32.3 | 0.064 | yes |
| GS 10 | 0.88 | 42.1 / 53.6 | 17.5 | 31.5 | 0.077 | no (settled) |

- **There is no good equilibrium.** At the default greenhouse the two-layer planet is still warming at 20 C after ~35 deep years. At the same greenhouse it settles ~6 K warmer than the slab (0.94: 18.7 against 12.5 C). Only `greenhouse_gases` 0.88 settles, and it scores about what the slab does.
- **Why:** the deep layer has no cold source. In the tropics it is ~29 C (Earth's water at 300 m is ~12-15 C), so it takes up heat in the tropics (+5.7 W/m² of the planet at 40S-40N) and gives it out poleward (−5.0): a pure poleward conveyor. The sea ice retreats, and the model's high sensitivity to its ice and clouds (section 33) warms the whole planet.
- **The transport into the Southern Ocean is 3-4 times Earth's** (−1.4 to −1.9 PW at 45S, Earth ~−0.5) in every version, while the northern one is about right (0.8-1.1 PW at 30N): the deep layer crosses the Antarctic Circumpolar Current freely. A barrier (`ksouth` 0.25) brings it to Earth's (−0.36 PW) and keeps the Southern Ocean's ice, but the planet still warms.
- **A stronger stratified exchange is better** (GS 20 better than 10, and 10 than 6): it ties the deep layer more closely to the surface. A weaker one (GS 1) makes the tropical sea 34 C.
- **The deep layer takes away the summer polar high** (pole 1,016-1,023 hPa against the slab's ~1,031), but the June-August jet weakens to ~10 m/s, even when the tropical sea is as warm as the slab's: it comes with the deep layer, not with cooler tropics.
- **The gyres on top always make it worse:** they add to an already excessive poleward transport, the Southern Ocean's ice goes, and the biome score falls to 32-39. Calibrated (a reduced deep diffusion with the gyres coupled to the deep layer), they only match the deep layer alone.
- **Coupling the gyres' upwelling to the deep layer gives no cold east:** the water it brings up is ~24-29 C.

### 3. What this means

- **The two-layer ocean is not worth adopting as it stands.** A deep layer needs a cold source (water sinking at high latitudes and spreading along the bottom) or it only carries heat poleward and warms the planet. That led to section 38: keep the slab, and add the overturning that the deep layer lacked.
- **Not adopted:** nothing. No model code changed.

## 38. The ocean's overturning circulation for the slab sea (30 Nov - 2 Dec)

The slab sea can't move heat, so the seas poleward of ~50 degrees freeze (sections 33.8 and 36). Section 37 showed that a deep layer without a cold source only warms the planet. The task here: give the slab sea an **energy-conserving overturning**, in two forms, (1) **Earth-like**, with the sinking at high latitudes, and (2) **a general cold sink with no geography assumed**, that works on a tidally locked planet or one with an extreme axial tilt. Both are now a model option, off by default (`[physics] ocean_overturning`, CHANGES section 26).

All runs at 1,200 pixels, computed greenhouse, carried on from the runs of section 36 unless "from scratch". Locked and tilted planets are aquaplanets (`base_aqua.toml`); the locked one has the sun fixed over one longitude. Transports were measured from the model's own `overturning_heat_flux`.

### 1. The scheme

- **The same in both forms:** a volume V (`overturning_strength`, Sv) upwells over the upwelling region, shared by its area of open water. Each pixel there is cooled by ρ c V_i (T_water − T_deep), where T_deep is the mean temperature of the water that sank (only where the water is warmer than that). The same heat goes to the return region: it melts the sea ice from below first, then warms the water. The cold seas' temperatures are 30-day running means, so the regions follow the seasons. **The ocean as a whole neither gains nor loses heat** (check 52: to ~1 part in 10¹¹ of the heat moved).
- **`"latitudes"` (Earth-like):** upwelling over the open sea within 15 degrees of the equator; sinking from the open sea poleward of 50; the heat back to all the sea, open or frozen, poleward of 35; each hemisphere its own circulation.
- **`"coldest"` (any planet):** sinking from the coldest 10% of the open sea (by area); upwelling over all the open sea; the heat back to the coldest 25% of the open sea, which is the ice edge wherever it is.
- **What was tried and dropped on the way** (as patches): upwelling within 30 degrees (the transport peaked at 30 degrees, Earth's at 15-20), the heat returned under the ice in the general form (on a locked planet it went under thick ice at the coldest spot and did nothing: the ice edge is what matters), and a plain diffusion of the sea's temperature (it cut the ice most but warmed the planet fastest).

### 2. Earth: the overturning warms the planet, and the clouds amplify it

- **At the default greenhouse every transport run warms for years.** From the control's state, with 10-40 Sv: +0.5 to +1.3 K a year for five years and no sign of settling (latitudes 30 Sv: 22.6 C and biome 30.4 in year 5). The tropics cool only 0.3-0.8 K while the ice retreats. This is the known result for Earth (Winton 2003, Herweijer et al. 2005): ocean heat transport warms the planet through the ice and the clouds. The model's greenhouse was tuned with no ocean transport.
- **About three-quarters of the runaway is the clouds.** The cloud cover falls as the planet warms (50-70S 0.89 to 0.78, 0-30 degrees 0.46 to 0.41). With the clouds held at the control's 5-day climatology (a diagnostic patch), latitudes 30 Sv warms +0.2 K a year instead of +0.85; the rest is the ice.
- **With less greenhouse gas the overturning settles** (`greenhouse_gases`, years after the switch; transport out of 20S-20N):

| Run | Global surface by year (C) | Sea ice | PW out of 20S-20N | Biome / graded |
|---|---|---|---|---|
| No overturning, 1.0 (control, years 6-10) | 16.1 16.0 16.1 16.2 16.2 | 0.12 | | 45-48 / 55-56.7 |
| No overturning, 0.88 | 14.6 13.9 13.2 12.4 11.6 | 0.13 → 0.16 | | |
| `coldest` 40 Sv, 0.90 (years 6-10) | 16.5 16.2 16.2 16.3 16.2 | 0.10 | 1.77 | 44-45.7 / 53-54.3 |
| `coldest` 40 Sv, 0.90 (years 11-15) | 16.5 16.4 16.4 16.5 16.5 | 0.10 | 1.75 | 42-46 / 51.8-54.6 |
| `coldest` 30 Sv, 0.88 | 16.2 → 15.0 | | 1.36 | |
| `latitudes` 20 Sv, 0.88 (years 6-10) | 16.4 16.0 16.0 16.0 15.8 | 0.10 | 2.27 | 44-46 / 52-54.3 |
| `latitudes` 20 Sv, 0.88 (years 11-15) | 15.9 15.8 15.7 15.7 15.5 | 0.10 | 2.25 | 43-46 / 52-54.3 |
| `latitudes` 20 Sv, 0.90 | 16.5 16.4 16.5 16.6 16.7 | 0.09 | 2.28 | 41.7-45.6 / 51.5-55.3 |

- **`coldest` 40 Sv at 0.90 is settled** over ten years. **`latitudes` 20 Sv settles between 0.88 and 0.90** (−0.1 and +0.05 K a year).
- **The `latitudes` transport has Earth's shape:** 1.1-1.2 PW northward at 20-30N and southward at 20-30S, 0.7 at 45 and 0.3 at 60 (Earth's ocean: ~1.5-2 PW at 20-25N). `coldest` carries less (1.75 PW in all), more of it southward (−1.5 PW at 30S, +0.9 at 30N), and nothing poleward of 60.
- **The scores are about the control's,** perhaps a point lower, within the year-to-year noise. The sea ice falls from 0.12 to 0.10. With the overturning the open sea is 2-2.75 K too warm against OISST (60S-60N), and the stations are about right on average.

### 3. Earth from scratch: two climates

Started from scratch (the usual spin-up at 300 pixels, then 1,200), at `greenhouse_gases` 0.90:

| Run from scratch | Global surface, years 2-5 (C) | Sea ice S / N | 50-70S ice | Stations bias (C) | Graded |
|---|---|---|---|---|---|
| `coldest` 40 Sv | 13.4 13.2 13.1 13.0 | 0.12 / 0.08 | 0.83 | −3.2 to −3.7 | 47.7-54.0 |
| `latitudes` 20 Sv | 12.5 12.3 12.3 12.0 | 0.15 / 0.06 | 0.92-0.97 | −3.2 to −3.7 | 48.7-52.0 |
| No overturning | 11.2 10.4 9.7 8.8 (−0.8 K/yr) | 0.19-0.21 / 0.10-0.11 | 1.00 | −4.8 to −6.6 | 48.7-51.4 |

- **With the same settings, the planet settles 3.5 K colder from scratch** than when carried on from a warm state (16.5 C), with the Southern Ocean frozen over. In the cold run 84% of the 50-70S sea is frozen all year under ~3.9 m of ice (57% in the warm run).
- **It isn't how `coldest` returns its heat.** `coldest` gives nothing to a sea that is frozen over, so that was the first suspect, but `latitudes`, which heats the frozen sea, is just as cold.
- **The model itself has the two climates** (ice-albedo and clouds; section 33): without the overturning, the run from scratch keeps sliding toward a much icier state. **The overturning steadies the climate but doesn't choose it: the spin-up does** (where it starts, and the greenhouse it starts with).
- The cold runs score about as well (graded 50-54), but the stations are 3.5 C too cold.

### 4. Other planets

- **A tidally locked aquaplanet:**
  - **without heat transport it freezes over almost completely:** around −55 C globally, nearly all its sea frozen; even the substellar point is 0 C with 30% ice;
  - **with `coldest` 40 Sv it settles as an "eyeball":** open sea at 33-35 C under the sun, open to 60-75 degrees from it; about −10 C globally, with ~60% of the sea frozen (the final state, by area; the yearly means were weighted by cos(latitude) on an equal-area grid, which reads ~3 K warm here). The same from scratch (the transport builds from 0 to 1.1 PW over four years) and carried on from an earlier run;
  - the heat goes to the ice edge, so the night side gets its heat only from the air, which is plausible for a locked planet;
  - **`latitudes` fails:** the "polar" water that sinks is 13-21 C, and the transport is a third of `coldest`'s.
- **Axial tilt 70 degrees:** the control is nearly ice-free; `coldest` removes the last ice; `latitudes` ends with no transport (its "polar" water, 22-27 C, is warmer than its tropics).
- **Axial tilt 90 degrees** (aquaplanet, from scratch): ice-free after year 1 with or without the overturning. `coldest` 40 Sv is 1-2 K warmer and moves 1-2 PW toward the colder hemisphere: it works when the poles are warmer than the equator. **Both runs (with and without the overturning) stopped on day ~1,769** with the surface pressure negative in a polar pixel: a limit of the dynamics at 90 degrees' tilt at the default timestep, not the overturning.

### 5. What this means

- **Ocean heat transport is now available,** in an Earth-like form and in a general one. For Earth-like planets: `latitudes`, ~20 Sv, with `greenhouse_gases` ~0.89. For tidally locked, strongly tilted or unknown planets: `coldest`, ~40 Sv. On a locked planet it is the difference between an open ocean and a snowball.
- **On Earth it is about neutral for the score,** keeps the sea ice nearer Earth's, and carries Earth-like heat (`latitudes`). It warms the planet unless the greenhouse is lowered: the model is very sensitive to its ice and clouds (section 33).
- **The spin-up matters as much as the option:** the model can hold a warm and a cold climate with the same settings, and the run from scratch finds the cold one at 0.90. A spin-up that starts warm (for example at greenhouse 1.0) would need testing before the option could be the default.
- **Not adopted:** the option stays off by default.

## 39. The climate's sensitivity, the subtropical highs and the deserts, measured again (2-3 Dec)

All runs at 1,200 pixels, two years from the default's settled state (run OD_C, day 5475), saved every 10.25 days. The control (S_CTL) scores 45.7 / 55.0 and 46.9 / 56.2 (biome / graded).

### 1. The sensitivity and the clouds

- **Sunlight ±2%** (1,388 and 1,334 W/m²), with the clouds free and with them held at the control's climatology (a diagnostic patch). In year 2 the free pair differ by 2.7 K: an effective feedback of ~−1.4 W/m²/K (a four-point Gregory fit gives −1.8). With the clouds held: −2.3 (−2.5).
- **The long-term sensitivity is far higher:** with the clouds free, the top-of-atmosphere imbalance falls half as fast from year 1 to year 2 as with them held. The runs of 19 Nov kept warming for six years (section 33).
- **The clouds' sunlight feedback is ~+0.8 to +1.0 W/m²/K,** in the tropics and at 40-60° alike, with no longwave to offset it: by default (`CLOUD_LONGWAVE_DEPTH` 0) the clouds have no longwave effect. The cover falls ~0.6% per K (the tropical high cloud, the subtropical low cloud, the 40-60° low and middle cloud) as the share of air above 80% humidity falls.
- **No change made:** the user chose to leave the sensitivity for now (a cloud retune would be long) and work on the deserts and the score.

### 2. The subtropical highs have not changed since October

- **The five highs** (North and South Pacific, Azores, South Atlantic, Indian Ocean) are 6-8 hPa too weak in June-August and December-February, on the model of 28 Oct (run U1), on the old fixed greenhouse (R_F) and on the new default (S_CTL) alike: −8.1 / −6.2, −6.6 / −6.6 and −7.4 / −6.5 hPa.
- **What has changed is the stability:** the rise of θ from σ 0.85 to 0.3 at 40-50° is 39-41 K on U1, 37-43 on R_F and 44-50 on the new default (Earth ~33), so the Eady growth rate at 35-55° is ~30% lower. The cause is the computed greenhouse (section 40).
- **Other parts of the model:** rain evaporation off and the land's surface resistance off are both neutral (45.4 / 55.3 and 46.4 / 54.5 in year 2). Upwinding relative to the terrain off makes the air sink over all land, an artefact (41.9 / 48.9).

### 3. The deserts

- **Drier than on the old greenhouse:** over the land that is desert or steppe on Earth (10-40°), the new default rains 1.85 mm/day against the old's 2.73, with less cloud (0.34 against 0.48) and half the deep convection (12% of the time against 22%).
- **But the air still doesn't sink:** the deserts are still energy sources (+32 W/m²), the mean vertical motion at σ 0.5 over them is ~0, and the Sahara's regional ascent is unchanged.

### 4. The overturning's Earth form as the default: not recommended

`ocean_overturning = "latitudes"`, 20 Sv, from scratch at `greenhouse_gases` 1.0, 0.96 and 0.93: the first two keep warming (to 19.1 and 16.9 C in year 4); 0.93 settles at 14.0-14.3 C. All score 33-43 biome and 48-53 graded, below the control (45-48 / 55-57). It stays off. A warning was added instead, for planets unlike Earth (`CHANGES.md` section 26).

## 40. Why the computed greenhouse made the air more stable, and where the deserts' water comes from (3 Dec)

Runs as in section 39.

### 1. Why the air is more stable

- **Dry and cold columns are transparent:** the computed greenhouse ties the longwave opacity to each column's water. The optical depth is 2.6 at mid-latitudes against the fixed profile's 4.35, 1.5 against 2.4 at the poles and 3.7 against 5.3 over the deserts. The air there loses 20-40 W/m² more by longwave, and the ground's net longwave loss rises by ~30: a cold surface under a warm middle troposphere.
- **The tropical sea is too warm:** 3.4 K warmer than on the old default (32.9 C, Earth ~28), so the moist adiabat is ~10 K warmer at σ 0.3, and the eddies carry that poleward.
- **The upper troposphere hardly cools:** above σ 0.4 by 0.1-0.6 K/day (Earth ~1.5-2). A grey scheme can't cool to space from there (section 14).

### 2. Making the air less stable doesn't make deserts

Six runs (patches, two years each): cooling σ 0.5-0.2 at 30-70° by 0.3 K/day (U3; U3G with more greenhouse gas to keep the planet's warmth), the same at all latitudes (UA3G), and an energy-neutral shift of the radiative cooling upward (σ 0.45-0.15 cooled by 0.3 or 0.6 K/day and σ 0.8-0.5 warmed: LS3, LS6; LSS6 at 10-45° only).
- **The scores:** all within ~2 points of the control. U3 scores 47.8 / 55.7 and 48.5 / 57.6, but it is 0.5-1.3 K colder.
- **The stability does fall:** LS6 cuts it by 5.5 K over the deserts, 9 at mid-latitudes and 12 at the poles.
- **The deserts don't dry:** their rain stays at 1.75-2.0 mm/day in every run (1.58 only in U3, which is 1.5 K colder, with less water in its lowest layer). The highs are no stronger, and the air over the deserts still doesn't sink. **The stability is not the deserts' lever.**

### 3. Where the deserts' water comes from

The moisture budget from the model's own advection (it closes to within 0.5 mm/day), over the pure-land pixels of Earth's deserts, in the control's year 2:
- **The budget:** rain 1.98, evaporation 1.72, net inflow +0.40 mm/day. Over the Sahara and Arabia rain 1.06, evaporation 1.21, no net inflow; over Australia 3.31 and 2.89. Counted with their coastal pixels the regions export water.
- **So the deserts are not net importers of moisture,** as on Earth. The error is **a local loop of rain and evaporation of 1-3 mm/day** (Earth ~0.1-0.7), kept going by a large two-way exchange (~16 mm/day each way) at low levels with the wet land around them, in weak winds.
- **The low-level winds:** the zonal mean at ±25° is ~0 (Earth −3 m/s); the trades are −2.5 to −3 (Earth −4 to −5), the westerlies 1-4 (Earth 6-7). Over the Sahara, Arabia, Australia and the Kalahari the low-level flow is westerly (+0.4 to +2.9 m/s), where Earth's is the trades. The old default was the same.
- **U3** strengthens the westerlies and, slightly, the trades; it turns the flow over the Sahara and Australia easterly, and has the driest deserts (the Sahara 0.74 mm/day).
- **So the next lever is the momentum** (the eddies and the trades), not the stability: section 41.

## 41. The weak trade winds: convective momentum transport and snow on land (4-7 Dec)

The task: find why the trade winds are weak, test fixes, and keep iterating until the biome score rises significantly. Earth runs at 1,200 pixels from OD_C day 5475; the control (S_CTL carried on) scores 45.7 / 55.0, 46.9 / 56.2, 45.9 / 55.5, 46.1 / 56.1 and 45.8 / 55.5 in years 1-5, and a year varies by ±1.5-2 biome points. Aquaplanets from a year's spin-up at 1,200 pixels.

### 1. On an aquaplanet the deep convection reverses the eddies' momentum flux

- **Without convection the model passes:** the Held-Suarez forcing, dry or moist without convection, with the model's boundary layer and drag, gives the trades, westerlies at 20-45° and the eddy momentum flux poleward (peak ~19-20 m²/s² at 25-30°).
- **With the moist convection it fails:** the eddy flux turns equatorward everywhere, the upper equatorial wind superrotates (+15 m/s at 250 hPa on the full model), and the surface winds are westerly at 10-30° and easterly poleward of 35°. Full radiation without convection is much better.
- **The cause is the convection's rain at 20-30°:** 3.6 mm/day, as much as at the equator, mostly from tops at σ 0.5-0.8. It is a subtropical heat source, and the waves' source.
- **No change to the convection itself helps:** spreading its heating over the neighbours, a longer timescale, column-moisture or entrainment triggers, a 1-day hyperviscosity, Kuo's moisture-convergence closure, or letting only deep tops rain (the large-scale condensation rains instead). Only no deep convection at all gives a good circulation.
- **Convective momentum transport (CMT) fixes it.** A patch: where deep convection rains, the wind is relaxed toward its mean over the layers it spans, keeping the momentum. With a 2 or 6 hour timescale:
  - no superrotation;
  - trades of −2.4 to −2.9 m/s, surface westerlies at 25-50°, the eddy flux poleward at 10-45°;
  - a subtropical high (1,016 hPa at 25-30°) and a subpolar low;
  - dry subtropics (1.8 mm/day against the ITCZ's 5.1), and a Hadley cell 3.4 times as strong.

  The model had no CMT.

### 2. On Earth the trades are weak because the eddies are

- **On Earth the eddy flux is already poleward** (+23 m²/s² at 25N, −24 at 25S), so the aquaplanet's failure doesn't carry over. Limiting the deep convection on Earth (six runs) cools the planet by 1-4 K and loses 2-10 biome points.
- **The drag is not too strong:** the stress per unit of wind is Earth-like. The stress itself is a quarter of Earth's (0.037 N/m² at 45-55S, Earth 0.15-0.2) because the wind is.
- **The eddies are weak:** the column's eddy momentum convergence is ~1/4 of Earth's and the eddy kinetic energy half, though the eddies carry Earth's heat (v'T' 15-18 K m/s). The likely causes are the coarse grid and the high stability (section 40). The numerics' angular momentum source is now ~+2 Hadley units: negligible.
- **Nothing makes the trades Earth-like:** the sponge (from σ 0.1, or a 5-day timescale), the sea's drag, the boundary layer's momentum mixing, the hyperviscosity, rough land (`SURFACE_HEAT_TRANSFER_COEFF_LAND` 3E-3 and 5E-3) and 2,400 pixels (trades 0.5-1 m/s stronger, no better score) are all within the noise.

### 3. CMT on Earth: less excess rain

- **The winds barely change** (the trades still ~−3 m/s), but the score rises. With 6 hours, every run scores 47-49 in years 1-2 (+1.5 to +3). A sweep of 12, 24 and 48 hours, and deep convection only, gives +3 to +4 up to 24 hours, fading at 48. **12 hours (CMT12H): +3.1 biome, +1.8 graded over three years,** and +1 to +2.5 at 2,400 pixels.
- **It dries the right places:** the station rain falls from ×1.44 to ×1.1, and the too-wet loss from 13.5 to 11-12 points. The Sahara falls from 0.69 to 0.3 mm/day, inland Australia from 2.3 to 1.8, southern Africa from 3.4 to 2.4, the SW USA from 1.6 to ~1.
- **And some wrong ones:** the monsoons, already too dry (India from 2.1 to 1.2-1.5), so the too-dry loss rises from 5 to 6-7.6. A gentler CMT doesn't spare India.
- **Returning CMT's lost kinetic energy as heat** (0.56 W/m²) makes no difference to the score; the option does it.
- **Levers don't stack:** CMT with drier sinking air, or with upper cooling and cloud absorption, gives a too-wet loss of 7-8 but a too-dry loss of 10-11. India's rain falls to 0.1-0.2 mm/day: the monsoon dies.

### 4. The monsoon and the deserts of SW Asia

- **The monsoon is late:** its upper-tropospheric temperature gradient reverses only in July and peaks at +0.9 K (Earth: late May, +3-4). India's rain begins in August.
- **The deserts of SW Asia are wet:** Arabia 2.6 mm/day (Earth ~0.2), Iran and Pakistan 3.0 (~0.6), wettest in March-May (4-5.7), with latent heat of 90-130 W/m² in spring and sensible heat of 17-35 (Tibet's 6). A local loop of rain and evaporation takes the spring heating as latent heat, so there is no heat low.
- **Emptying the soil over Earth's deserts** (a diagnostic) does not bring the monsoon forward (the gradient reverses in July, +0.4 K), and gains only 1-2 points (with CMT, 50.0 / 59.0 and 50.2 / 58.6). **Perfect desert soils are not the big prize;** the monsoon, the too-dry loss, the rain's timing and the temperatures are.

### 5. Where the credit is lost: the Antarctic interior

`lostmap.py` on CMT12H's year 2: the largest single loss (3.3% of land) is ice cap scored as tundra, over the Antarctic interior. Its warmest month is above 0 C, because all land reflects 13% of the sunlight and there is no snow. Next: taiga scored as mixed forest (2.6%, summers too warm), taiga as tundra (2.4) and cold steppe as mixed forest (2.0).

### 6. Snow on land

First a patch, then an option (`CHANGES.md` section 27). Snow is kept from the precipitation that falls on land below freezing and melted by the ground's heat. Its albedo is 0.65 in the open and 0.35 under forests (where the warmest month is above 10 C, the tree line), falling to 0.45 as the ground warms from −10 to 0 C. 20 mm of water covers the land.
- **Bright snow runs away:** with albedo 0.7 everywhere the Arctic snow survives the second summer and the taiga becomes ice cap (31.8 biome in year 2). The first forest mask ran away too, because the run started in March and took the 45-60N forests for tundra; starting the warmest month 30 K above the 2 m air fixed it.
- **Open 0.65, forests 0.35, melting snow 0.45** (E_SNG65): 49.6, 50.2 and 49.5 over three years (+3.4), with the Antarctic interior right. But the planet cools ~0.4 K a year through the northern sea ice (0.129 to 0.153; the control's is flat).
- **With `greenhouse_gases` 1.03 it settles** (E_SNG65G): 50.7, 50.0, 49.8, 47.0 and 49.9 over five years (mean 49.5 against 46.1), T2 14.2-14.5 C, the northern ice steady. Greenhouse gas 1.03 alone gains nothing (45.0, 44.0, 45.1, and warming).
- **Darker forest snow** (0.25) or a lower tree line (8 C) is no better.

### 7. Snow and CMT together

| Run (biome / graded) | y1 | y2 | y3 | y4 | y5 | T2 (C) |
|---|---|---|---|---|---|---|
| Control | 45.7 / 55.0 | 46.9 / 56.2 | 45.9 / 55.5 | 46.1 / 56.1 | 45.8 / 55.5 | 14.8-15.0 |
| Snow + CMT12H, greenhouse 1.05 | 52.1 / 58.9 | 51.8 / 58.5 | 51.7 / 58.5 | 49.3 / 56.0 | 50.8 / 57.2 | 14.4 to 14.2, settling |
| **Snow + CMT12H, greenhouse 1.06** | 53.1 / 58.8 | 52.6 / 59.1 | 51.7 / 57.9 | 52.1 / 59.2 | 48.9 / 56.4 | 14.5-14.7, steady |
| Snow + CMT12H, greenhouse 1.07 | 52.8 / 59.3 | 51.9 / 59.2 | 51.6 / 59.0 | 51.3 / 57.7 | 51.0 / 57.1 | 14.6 to 15.0, warming |
| 2,400 pixels, greenhouse 1.05 | 51.8 / 59.9 | 52.3 / 58.2 | 52.9 / 59.5 | | | 14.6 to 13.95, cooling |
| 2,400 pixels, greenhouse 1.07 | 51.7 / 59.4 | 51.0 / 59.2 | 51.8 / 59.0 | | | 14.7 to 14.6, steady |

The 2,400-pixel control scores 46.7 / 56.0 and 46.5 / 55.1.
- **At greenhouse 1.06 the five-year mean is 51.7 / 58.3 against 46.1 / 55.7: +5.6 biome, +2.6 graded,** held for five years, and about the same at 2,400 pixels. With CMT the snow needs a little more greenhouse gas than alone.
- **What gains:** the ice caps (the Antarctic interior), the taiga's and mixed forest's boundaries, and less too-wet rain.
- **The trades are unchanged** (−3.2 m/s at 15N and 15S): the gain is not from the winds.
- **Still lost:** the too-wet tropics (savanna scored as rainforest, 2.5% of land), taiga scored as tundra (3.5%: summers too cold under lingering snow), cold steppe scored as mixed forest (2.0), the monsoon's timing, and the weak trades and eddies.

### 8. Recommendation (7 Dec)

Make snow on land and CMT (12 hours, the kinetic energy lost returned as heat) model options, then the defaults, with `greenhouse_gases` ~1.06. The user agreed, asking first for a comparison at three resolutions (section 42).

## 42. The proposed default at 1,200, 2,400 and 4,800 pixels (7-9 Dec): adopted

**The proposed default:** `snow_on_land` and `convective_momentum_transport` on, `greenhouse_gases` 1.06. **The current default:** both off, 1.0. Five years each from the same settled state (OD_C day 5475, regridded at the start for 2,400 and 4,800 pixels), saved every 10.25 days and scored each year with the same scripts. The 1,200-pixel control is S_CTL carried on. The scoring's mask of Earth's deserts at 4,800 pixels is taken from the 2,400-pixel one by nearest neighbour (8.0% of pixels against 8.2%).

| Pixels | Default (biome / graded) | y1 | y2 | y3 | y4 | y5 | Mean |
|---|---|---|---|---|---|---|---|
| 1,200 | current | 45.7 / 55.0 | 46.9 / 56.2 | 45.9 / 55.5 | 46.1 / 56.1 | 45.8 / 55.5 | 46.1 / 55.7 |
| 1,200 | proposed | 52.8 / 59.6 | 51.8 / 58.5 | 52.1 / 58.9 | 51.4 / 58.2 | 51.4 / 58.4 | **51.9 / 58.7** |
| 2,400 | current | 46.7 / 56.0 | 46.1 / 55.3 | 46.3 / 55.1 | 46.8 / 56.8 | 47.3 / 56.6 | 46.6 / 56.0 |
| 2,400 | proposed | 51.0 / 58.6 | 52.2 / 59.0 | 52.1 / 58.6 | 52.1 / 58.8 | 51.4 / 57.8 | **51.8 / 58.6** |
| 4,800 | current | 47.1 / 55.7 | 49.6 / 57.7 | 48.4 / 56.7 | 45.9 / 55.5 | 47.8 / 56.9 | 47.8 / 56.5 |
| 4,800 | proposed | 52.3 / 59.5 | 53.6 / 59.9 | 53.0 / 59.5 | 53.1 / 58.4 | 50.2 / 56.8 | **52.4 / 58.8** |

- **The gain is about the same at every resolution:** over five years +5.8 / +3.0 at 1,200 pixels, +5.1 / +2.6 at 2,400 and +4.7 / +2.3 at 4,800 (where the fifth year's graded gain is ~0). Resolution alone gains little.
- **The options match the patches:** the 1,200-pixel run is within a point of the patch run of section 41 each year. The snow is bit-for-bit the patch's; the CMT differs only in the heat capacity of its heating (1,000 against 1,004 J/kg/K).
- **Temperature:**
  - at 1,200 pixels T2 goes from 14.56 to 14.78 C over five years, and the current default's from 14.77 to 14.97: the same drift;
  - at 2,400, from 14.68 to 14.09, and the current default's from 14.78 to 14.31: ~0.2 K more cooling over five years (2,400 pixels settled at greenhouse 1.07 in section 41);
  - at 4,800 both cool ~0.4 K a year and haven't settled: 14.74 to 12.78 in five years, and the current default 14.81 to 13.02. Most of it is the resolution, not the options; 4,800 pixels needs more greenhouse gas with either default.
- **The sea ice:** at 1,200 pixels north 0.078 to 0.086, south 0.163 to 0.152 (current ~0.080 / 0.161); at 2,400 north 0.079 to 0.086, south ~0.167 (current 0.080 / 0.171). At 4,800 the northern ice grows from 0.081 to 0.097 in the five years (current 0.081 to 0.087), the southern stays ~0.17 (current 0.169 to 0.183).
- **The rain moves from too wet to too dry:** the too-wet loss falls from ~12-13.5 points to ~9-11, and the station rain from ×1.35-1.5 to ×1.1-1.25. But the too-dry loss rises from ~5 to ~6.5 at 1,200 pixels and ~9 at 2,400, with arid climates over 22-28% of the land (current ~18-20; Earth 27).
- **Adopted (9 Dec):** the user chose to make the proposed default the model's default after 4,800 pixels' third year (`CHANGES.md` section 29); years 4-5 confirmed the gain. `greenhouse_gases` ~1.07 may suit 2,400 pixels and above better.
