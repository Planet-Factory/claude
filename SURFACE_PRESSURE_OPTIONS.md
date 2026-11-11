# The subtropical highs and the surface pressure: what is wrong, and the options

20 October 2026. Earth at 1,200 pixels, one year after a year's spin-up unless said; the measures
from each run's zonal means (`scratchpad highs_compare.py`), Earth's from reanalysis climatology
(annual means, approximate).

## 1. What is wrong

| | Sea-level pressure 25-40 N / S | 55-70 N / 50-65 S | Surface wind 40-55 N / S | Jet N / S | Weather systems' momentum N / S | Pressure swings |
|---|---|---|---|---|---|---|
| **Earth** | ~1017 / ~1016 hPa | ~1010 / **~990** | **~+4.5 / ~+7.5** m/s | ~30 / ~30 | ~+40 / ~-50 m^2/s^2 | ~8 hPa |
| The model (last night's best) | 1016 / 1008 | **1022 / 1016** | **+0.5 / -3.1** | 26 / **9** | +36 / **-8** | 6.6 |

The subtropical highs are not just weak: poleward of them the pressure **rises** instead of
falling into the subpolar lows (Iceland, the Aleutians, the Southern Ocean's ~990 hPa trough), so
the mid-latitude **surface westerlies are missing** (in the south, easterly). The highs and the
westerlies are one balance: weather systems carry westerly momentum poleward and down, the surface
drag takes it out at 40-60 degrees, and the pressure pattern (low poleward, high equatorward)
balances those westerlies. Also: the southern jet and its weather systems are far too weak, and
the highs have no east-west shape (each ocean basin level at ~1008-1013 hPa; Earth's highs sit in
the east at 1020-1025).

## 2. What the experiments found

| Run | Pressure 25-40 N / S | 55-70 N / 50-65 S | Wind 40-55 N / S | Jet N / S | Eddies N / S | Swings | Biome |
|---|---|---|---|---|---|---|---|
| Control (new surface physics) | 1014.4 / 1008.6 | 1020.7 / 1017.8 | +0.2 / -3.3 | 25.7 / 11.0 | 35 / -7.5 | 6.3 | 38.4% |
| Ocean planet (no land) | 1016.9 / 1010.7 | 1013.7 / 1014.8 | +2.4 / -1.1 | 29.9 / 14.9 | 16 / -5.4 | 4.8 | |
| Linear drag (Held-Suarez) | 1016.2 / 1009.7 | 1017.2 / 1019.4 | **+2.0** / -4.4 | 24.3 / 11.0 | **49** / -11.7 | **10.2** | 39.4% |
| Quadratic drag | 1013.7 / 1008.6 | 1023.2 / 1016.2 | +0.1 / -2.6 | 26.9 / 11.7 | 33 / -8.4 | 5.4 | 39.6% |
| Hyperviscosity 3 days (from 1) | 1014.8 / 1009.0 | 1019.6 / 1016.3 | +0.9 / -3.2 | 27.4 / 11.4 | 40 / -5.8 | 7.8 | **42.9%** |
| 2,400 pixels (150 days) | no clear change from the same days at 1,200 | | | | | | |
| Boundary layer (year 1 / 2) | ~ / ~ | 1020.2 / 1015.6 | +1.7 / -1.8 | 27.0 / 9.8 | 38 / -10.9 | 6.9 | **43.0 / 39.8%** (control 40.4 / 39.3) |
| **Spin-up without seasons** | 1011.6 / **1013.1** | 1017.6 / 1017.6 | +0.6 / -2.2 | 23.9 / **30.5** | 34 / **-17** | **9.0** | 36.3% |
| Spin-up with the deep sea | 1012.6 / 1011.0 | 1020.3 / 1018.1 | -0.1 / -2.8 | 22.1 / 22.9 | 37 / -8.7 | 8.2 | 37.6% |

**Finding 1: a spin-up artefact made the southern hemisphere too warm.** Even the ocean planet,
with forcing the same in both hemispheres over a year, came out lopsided (its southern seas at 50
degrees ~16 C warmer than the northern), while with no tilt it is symmetric to ~1 C, so the
dynamics are not at fault. The spin-up's sea is only 5 m deep, so through its year the seas at
45-75 degrees swing from ~+30 to ~-45 C; the switch to the full grid and the 50 m sea comes at the
northern spring equinox, when the north has just ended its winter (frozen, -24 C) and the south its
summer (+20 C, ice-free), and the ice's albedo holds that for years (two years later the northern
seas there still fall to ~-16 C each winter, the southern barely freeze). A south too warm near
the pole has too little contrast with the equator: a weak jet, weak weather systems, high pressure
over the Southern Ocean; a north too cold, high pressure over the Arctic. **Spinning up without
seasons restores the southern jet to Earth's (30 m/s), doubles its weather systems, raises its
subtropical high by 4.5 hPa** and makes the weather's pressure swings Earth's. Every Earth run made
before this (including last night's comparisons) had the artefact.

**Finding 2: the surface westerlies are missing in every run**, whatever the drag, resolution,
damping or spin-up, and on an ocean planet: the momentum the jets and weather systems carry does
not reach the ground. The drag scheme matters (linear drag over all surfaces gives the strongest
weather systems, Earth-like pressure swings and the most westerly surface wind; the bulk formula
damps both), the boundary layer helps a little (~1-2 m/s), but none comes near Earth's +5 to +8.

**Finding 3: weaker hyperviscosity improves the biomes** (+4.5 points), with slightly stronger
weather systems: the 1-day damping of the grid's smallest scales also damps weather systems.

## 3. The options

Ranked by what they would do for the surface pressure (and so the deserts and the biomes) against
their cost.

### A. Fix the spin-up (small: done as an option, `SPIN_UP_SEASONS = False`)
Spin up without seasons, so both hemispheres start from the same, yearly-mean climate. Tested: it
fixes the southern jet and weather systems, and the southern subtropical high. Its biome score was
~2 points lower in the one year tested (within the noise; the temperature-driven classes shift as
the south cools). **Recommended as the default**, possibly with a second year before scoring;
alternatively the spin-up's sea a little deeper (25 m) with seasons. It applies to every planet.

### B. Find where the westerly momentum is lost (medium; the most important open question)
The surface westerlies are missing even on an ocean planet, with jets and weather systems of about
Earth's strength aloft in the north. Next diagnostics, cheap and at 300-1,200 pixels:
1. the momentum budget at 40-60 degrees, layer by layer: what the weather systems converge there,
   what the mean circulation (the Ferrel cell) brings down, and what the drag, the sponge (`sponge =
   "waves"` damps the zonal mean at a tenth of the rate) and the hyperviscosity take out;
2. the Held-Suarez test again with the current code (it had westerlies at 35-65 degrees), then with
   each piece of the full physics added (the radiation; water; the surface drag) until they go;
3. the pressure force over the model's sloping layers (`PRESSURE_FORCE_CORRECTION`), and the
   conversion of sea-level pressure (does the model's sea-level pressure show what its winds do?).
This should find a specific cause (my guess: the drag's depth and form, or a damping of the zonal
mean that is too strong), whose fix would bring both the westerlies and the subpolar lows.

### C. The boundary layer (done as an option, `[physics] boundary_layer`)
Mixes momentum down from the jets and the drag only at the ground. A small but consistent gain
(surface westerlies +1 to +2 m/s, the Southern Ocean's pressure ~2 hPa lower, biomes +1.5 points).
With stability-dependent exchange (the ground's heat carried up by day) it should also help the
daily cycle (being tested). **Recommended to adopt after B**, as B may change what it needs.

### D. Drag and damping (small: settings)
Linear drag gave the strongest weather systems and Earth-like pressure swings; the 3-day
hyperviscosity the best biomes. Both are quick to adopt, but both tune around fault B rather than
fix it: worth choosing once B is understood.

### E. Ocean heat transport (large; for the highs' east-west shape and the deserts)
The sea is a still slab: no currents, no upwelling, so no cold eastern oceans, which is what fixes
the highs in the east of each basin (and the Atacama, Namib, western Australian and Saharan coastal
deserts). Options:
- a "Q-flux": Earth's ocean heat transport prescribed (accurate for Earth, useless for fictional worlds);
- **a diffusive ocean heat transport** with a coefficient for the planet (simple, general);
- **wind-driven (Ekman) transport and upwelling** from the model's own surface winds (general and
  physical: it makes cold water along eastern coasts wherever the winds blow along them, on any
  planet). Needs the surface winds right first (B).

### F. Drier sinking air and low cloud (medium; after B and E)
The subtropical free troposphere is still at 50-60% relative humidity (Earth 20-40%); drier air
cools to space faster, which drives the sinking under the highs. And low cloud (stratocumulus)
over cool sinking air strengthens the eastern highs (needs E's cold water). Linked to the
convection trigger and the cloud scheme (RADIATION_ASSESSMENT.md, section 5).

### Suggested order
**A now** (it is a fix, not a tuning); **B next** (diagnostics: a day's work, and the likeliest
route to the westerlies and subpolar lows); then C and D adopted together with B's fix; then E
(Ekman transport and upwelling), the larger job that places the highs and the coastal deserts on any
planet; F after that.

### Combined candidates
The two combinations planned here (C1 with the boundary layer, C2 with linear drag) are superseded
by F1-F3 in section 4, which add the sea ice and ocean work.

## 4. Reassessment after steps A to E (21 Oct)

All runs are Earth with the current defaults (two-layer ground, 2 m temperature, shortwave absorption by
water vapour, "fixed" greenhouse), spun up for a year without seasons (A), then scored over their
second year (days 365-730). With one year each, biome scores differ by about 1-2 points from noise alone.

| Run | SLP 25-40N | 55-70N | 25-40S | 50-65S | Surface u 40-55N | 40-55S | Jet N / S | Eddy flux N / S | SLP sd | Biomes |
|---|---|---|---|---|---|---|---|---|---|---|
| Earth | ~1017 | ~1010 | ~1016 | ~990 | ~+4.5 | ~+7.5 | ~30 / ~30 | ~40 / ~-50 | ~8 | |
| E0 defaults (A only) | 1012.1 | 1018.3 | 1011.7 | 1018.0 | +0.5 | -2.6 | 22.3 / 29.7 | 40 / -15 | 8.8 | 34.7% |
| E1 + ocean transport | 1011.3 | 1015.8 | 1012.2 | 1018.1 | +0.8 | -2.4 | 19.9 / 24.4 | 36 / -11 | 7.9 | 33.3% |
| E2 + sea-ice thermodynamics | 1012.2 | 1020.4 | 1012.4 | 1015.7 | +0.3 | -1.7 | 24.1 / 28.7 | 39 / -16 | 9.3 | 35.8% |
| E3 + both | 1011.0 | 1015.3 | 1012.0 | 1019.9 | +0.7 | -3.2 | 19.1 / 23.3 | 35 / -13 | 8.2 | 33.4% |
| F1 sea ice + ocean + 3-day hyperviscosity + boundary layer + land C_D 2.5E-3 | 1011.6 | 1014.5 | 1013.0 | 1014.6 | +2.4 | -0.2 | 21.0 / 22.6 | 33 / -19 | 9.6 | 31.0% |
| F2 sea ice + ocean + 3-day hyperviscosity + linear drag | 1011.5 | 1011.4 | 1014.8 | 1017.4 | +2.9 | -2.1 | 17.1 / 21.4 | 38 / -32 | 13.9 | 28.7% |
| **F3 = F1 without ocean transport** | 1013.1 | 1014.8 | 1012.9 | 1015.0 | **+2.7** | -0.1 | **23.6 / 29.1** | **47** / -17 | 9.5 | **36.0%** |

Southern Ocean surface (annual mean over the sea; ground temperature, the ice's surface where frozen / ice cover):

| Run | 70-75S | 65-70S | 60-65S | 55-60S | 50-55S |
|---|---|---|---|---|---|
| E0 | -22 C / 0.51 | -13 / 0.54 | -5 / 0.35 | +3 / 0.08 | +9 / 0.00 |
| E2 | -23 / 0.81 | -14 / 0.94 | -6 / 0.65 | +3 / 0.21 | +9 / 0.00 |
| F3 | -17 / 0.79 | -9 / 0.84 | -3 / 0.60 | +4 / 0.11 | +10 / 0.01 |
| F1 (with ocean) | -12 / 0.70 | -2 / 0.47 | +5 / 0.10 | +10 / 0.00 | +14 / 0.00 |

### What each step did
- **A, spin-up without seasons (now the default).** This fixes the spin-up fault: the equinox start no
  longer locks one hemisphere cold through sea ice. The southern jet is back to ~30 m/s. Every run with
  A scores 2-5 biome points below last week's runs; the lopsided spin-up had probably flattered some
  northern climates.
- **B, where the westerlies are lost.** We went up a ladder of simpler planets:
  - The dynamics are sound. With the Held-Suarez test forcing the model makes Earth-like westerlies.
  - The dry model's own forcing kills the eddies.
  - A moist aquaplanet with no seasons is symmetric, with westerlies at Held-Suarez strength.
  - Adding seasons made the aquaplanet lopsided through sea-ice bistability. Sea-ice thermodynamics
    mostly fixed that.
  - On Earth, two faults remain:
    - The northern surface westerlies are weakened by drag over land (fixed by C + D below).
    - The southern storm track sits too far poleward and too weak. Its eddy momentum flux is -15 to
      -20 against Earth's ~-50, and there is no 50-65 S low.
- **C, the boundary layer.** It gives the largest single gain in the surface winds. The northern
  surface westerlies rise from +0.5 to +2.7 m/s (Earth +4.5) and the trade winds strengthen. Biomes
  are unchanged or slightly better (F3 vs E2).
- **D, drag and damping.**
  - The 3-day hyperviscosity with land C_D 2.5E-3 suits the boundary layer.
  - Linear drag (F2) makes strong surface westerlies, but at 60-75 S, too far poleward. It also gives
    the biggest pressure swings (SLP sd 13.9 against Earth's ~8) and the worst biomes (28.7%).
    Not recommended.
- **E, ocean heat transport.**
  - It works as heat transport. It warms the Southern Ocean by 7-8 C and roughly halves the ice there
    (F1 against F3).
  - Every run with it scores worse on biomes (-1.4, -2.4 and -5.0 points) and has weaker jets,
    because it flattens the equator-to-pole contrast.
  - Even with the Southern Ocean warm and mostly ice-free (F1), the 50-65 S low does not form
    (1014.6 hPa against Earth's 990). So too much ice is not the main cause of the southern fault,
    as section 2 had suspected.
  - It probably needs its strength tuned down (diffusivity 2E4 is high once Ekman transport is on).
    Keep it as an option, off by default.
- **Sea-ice thermodynamics** (with E). The ice now forms and melts with latent heat. It warms the ice
  surface by 4-6 C (F3 against E2) but does not shrink the ice: southern ice is wider than with the
  old switch (0.84 against 0.54 at 65-70 S). It fixes the aquaplanet's lopsidedness. On Earth it is
  neutral to slightly positive.

### Defaults (adopted 21 Oct)
Tested against the 1-day hyperviscosity (H1, the same as F3 otherwise): 3 days gives stronger weather
systems and better pressures (SLP 55-70 N 1014.8 against 1017.6, 50-65 S 1015.0 against 1017.8;
surface westerlies 40-55 N +2.7 against +2.0; northern eddy flux 47 against 37) for the same biomes
(36.0% against 36.3%), so it is kept, despite the larger easterly drift from the numerics (check 12).
- `SPIN_UP_SEASONS = False` (A). Already the default.
- `[physics] boundary_layer = true`, with `HYPERVISCOSITY_TIMESCALE` = 3 days and
  `DRAG_COEFFICIENT_LAND = 2.5E-3`.
- `[physics] sea_ice_thermodynamics = true`.
- `[physics] ocean_transport = false` (an option; see E).
- Linear drag: not adopted.

This is F3: the best biome score of all runs (36.0%, within noise of E2), the strongest and most
Earth-like jets, northern surface westerlies at 60% of Earth's, and an Earth-like pressure variability.

### What is still wrong, and next
- **The southern westerlies and the subpolar low.** Surface winds at 40-55 S are ~0 m/s (Earth +7.5).
  SLP at 50-65 S is ~1015 hPa (Earth 990). The southern eddy momentum flux is a third of Earth's. The
  aquaplanet does not have this fault, and warming the Southern Ocean (F1) does not fix it. So the
  likeliest cause is Antarctica:
  - its cold, high ice sheet, with a spurious sea-level-pressure high reduced from its surface;
  - and/or its drainage winds filling the circumpolar trough.
  - **Tested (21 Oct), with F3's settings:**

    | Run | SLP 50-65S | Surface u 40-55S | Eddy flux S | Stability 40-50S | SLP sd | Biomes |
    |---|---|---|---|---|---|---|
    | F3, Antarctica as it is | 1015.0 | -0.1 | -18 | 47.0 K | 9.5 | 36.0% |
    | G1, Antarctica flattened to sea level (still land) | 1010.2 | +2.5 | -12 | 43.2 K | 6.8 | 35.5% |
    | G2, Antarctica replaced by sea | 1011.3 | +1.7 | -6 | 42.9 K | 6.6 | (not comparable: different land) |

    The ice sheet's height accounts for about 5 of the 25 hPa error, and for some of the missing
    westerlies. Even without it, the westerlies peak at 30-50 S (Earth: ~50 S), the subpolar low is
    20 hPa too shallow, and the southern eddies stay weak. So Antarctica is a contributor, not the
    main cause. (A low-latitude ice sheet would only matter on worlds that have one.)
  - The lead that remains: the southern mid-latitudes are very stable (potential temperature at
    0.3 sigma 47 K above that at 0.85, against 41 K in the north), which slows the growth of
    weather systems. Too stable a troposphere points to the radiation (grey, no window) and the
    moisture (too moist aloft) rather than the dynamics: these are next.
- **The subtropical highs** are 4-5 hPa too weak in both hemispheres in every run. This needs the
  drier sinking air and low cloud of option F, and the cold eastern oceans of E once the winds are right.

### Resolution (21 Oct)
F3 carried on from its day 730 at 2400 pixels for a year (days 730-1095), against F3's own second year
at 1200 pixels. The score maps the model onto the observed map's grid, so it is comparable across
resolutions.

| Run | SLP 25-40N | 55-70N | 25-40S | 50-65S | Surface u 40-55N | 40-55S | Jet N / S | Biomes |
|---|---|---|---|---|---|---|---|---|
| F3, 1200 pixels | 1013.1 | 1014.8 | 1012.9 | 1015.0 | +2.7 | -0.1 | 23.6 / 29.1 | 36.0% |
| 2400 pixels | 1013.9 | 1015.6 | 1011.7 | 1014.3 | +2.1 | -0.4 | 23.5 / 26.5 | **41.5%** (40.6% without its first month) |

(Revised 22 Oct: with the new defaults of DYNAMICS_ASSESSMENT.md, twice the pixels adds under a point, as the two fix much the same errors.) Twice the pixels gives +4.5 to +5.5 biome points, well beyond the year-to-year noise (1-2), while the
large-scale circulation hardly changes. So the gain comes from placing regional climates (coasts,
mountains, rain shadows) more finely, not from fixing the circulation's faults. Caveat: it is a
different model year (the third); a 1200-pixel third year would make the comparison exact.

## 5. Next: see DYNAMICS_ASSESSMENT.md (22 Oct)
The fixes listed under section 4's 'still wrong' (1a, 1b, 2a, 2b, 2c, 3a) were implemented and tested; the results, the new defaults and the angular momentum budget are in DYNAMICS_ASSESSMENT.md.
