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
