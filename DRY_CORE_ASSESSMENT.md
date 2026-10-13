# CLAuDE's dry dynamical core: how good is it, and what to fix before mountains and moisture

*9 October 2026. Based on about 40 test runs over two days, the longest 3,000 simulated days, with the new 'TRiSK' wind scheme (now the default).*

> **Update, 10 October 2026:** weaknesses 5.1 and 5.2 are now addressed. The radiation is calibrated against Earth's energy budget (global-mean surface air temperature 288 K), with sunlight, albedo and greenhouse strength as planet settings, and the default grid is 1200 pixels with a 90-day spin-up on 300 pixels. Energy conservation (5.3) has been diagnosed, with proposed fixes, in `NEXT_STEPS.md` 1.7.

## Summary

**The dry dynamics are now sound.** At 1,200 pixels, with the standard Held and Suarez (1994) test forcing, the model produces the right general circulation:
- eddy-driven jets near 45°;
- westerly surface winds in mid-latitudes and trade winds in the tropics;
- weather systems carrying momentum polewards at roughly the right rate;
- no spurious features.

The grid-level properties that the scheme is built on hold exactly. It conserves mass exactly and angular momentum closely, and it has been stable in every run, including seasons and grids with a refined region.

**Three things should be addressed before adding mountains and moisture:**
1. **The model's own radiation makes the atmosphere too cold and too stable (most important).** With it, weather systems are weak and the mid-latitude surface westerlies are missing (except with seasons on).
2. **150 pixels, the default, is too coarse for a realistic circulation.** It's fine for learning the mechanics, but 1,200 pixels is the practical minimum for realistic results.
3. **The temperature equation doesn't conserve energy exactly.** This matters for teaching energy budgets more than for the climate.

Separately, mountains bring a known challenge for this vertical coordinate: errors in the pressure force over steep slopes. Moisture brings a requirement for positive-definite transport. Neither is a weakness yet, but both need planning (see the end of this document).

---

## 1. What was tested

| Test | What it checks | Result |
|---|---|---|
| Grid identities | Areas add up; curl of a gradient is zero; the Coriolis weights do no work; a balanced flow is exactly balanced on the grid | All exact to rounding error (1e-15 to 1e-27) |
| `check_model.py` (12 checks) | Hydrostatic balance, energy budget of the radiation, an atmosphere at rest stays at rest, convection, mass conservation, advection, save/load, changing resolution, balanced rotation, angular momentum | All pass, for both wind schemes |
| Balanced rotating atmosphere (Williamson et al. 1992, test 2) | A steady, balanced flow should stay steady | After 10 days, rms drift of 1.2 m/s at 150 pixels and 0.65 m/s at 600 (a 20 m/s flow). That's half the old scheme's drift, and it shrinks with resolution |
| Angular momentum in a balanced climate | Momentum created by the numerics | About 0.005–0.03 m/s per day at 150 pixels (the old scheme: about 0.1). To balance it, the surface winds need be only about 0.1–0.2 m/s more easterly |
| **Held and Suarez (1994) benchmark** | The standard test of a dry dynamical core: prescribed heating and friction, compared with published results | Good at 1,200 pixels (section 2) |
| Long runs with the model's own physics | Stability and climate over 400–3,000 days at 150, 600, 1,200 and a refined grid, with and without seasons | No blow-ups. Climate in section 3 |
| Regression test | Results unchanged by later edits | Baselines for both schemes |

## 2. The Held–Suarez benchmark

Held and Suarez's prescribed heating and friction are used by every dry dynamical core, so their results are a direct check. Each CLAuDE figure below is the average of days 300–1000 of a run. Held and Suarez ran at higher resolution (spectral T63, about 200 km) than the 1,200-pixel grid (about 650 km), so somewhat weaker eddies and jets are expected.

| | Held & Suarez (1994), approx. | CLAuDE, 1,200 pixels, TRiSK | CLAuDE, old scheme | CLAuDE, TRiSK before this week's hyperviscosity fix |
|---|---|---|---|---|
| Jets | ~30 m/s near 45°, ~250 hPa | **25 m/s at ±47°, σ≈0.22** | 27–30 m/s at 30°, hemispheres differ | 30 m/s at 17° |
| Surface westerlies | ~35–60°, peak ~8 m/s | **37–67°, peak ~5 m/s** | strong in the north only | weak, ~1 m/s |
| Trade winds | ~−5 to −8 m/s | **about −6 m/s** | −4 to −6 | −4 |
| Wind over the equator at 250 hPa | weak | **1.5 m/s** | 14 m/s | 22 m/s (spurious "superrotation") |
| Eddy momentum flux (peak) | tens of m²/s² near 30–40° | **42 / −45 m²/s²** | 40 / −22 (lopsided) | 19 / −20 |

The key change this week was weakening the hyperviscosity tenfold for the new scheme. The old scheme needed strong damping to stay stable; TRiSK doesn't, and the strong damping was smothering the weather systems.

**Resolution.** The result converges towards Held and Suarez's as the grid gets finer:

| | 600 pixels | 1,200 pixels | 2,400 pixels |
|---|---|---|---|
| Jets | 25 m/s at ±22° | 25 m/s at ±47° | **27–28 m/s at ±47°** |
| Surface westerlies | 37–52°, ~1 m/s | 37–67°, ~5 m/s | **37–67°, up to 6.6 m/s** |
| Trade winds | −5 m/s | −6 m/s | **−7.6 m/s** |
| Wind over the equator, 250 hPa | 17 m/s (superrotation) | 1.5 m/s | **−1.8 m/s** |
| Eddy momentum flux / eddy kinetic energy (peak) | 16–19 / 65 m²/s² | 42–45 / 103 | **54–57 / 181** |

At 2,400 pixels (about 460 km) the model is close to Held and Suarez's published climate. At 1,200 pixels it's good, and at 600 pixels borderline. With the old, stronger hyperviscosity, 2,400 pixels was clearly worse (eddy kinetic energy 62, and 11 m/s over the equator), which confirms the retuning.

## 3. With the model's own physics

At 1,200 pixels, with no seasons, the model's grey radiation and dry convection give:
- an atmosphere with a mean temperature of about **222 K** (Held–Suarez: about 242 K; Earth's troposphere: about 250 K);
- static stability about 30% higher;
- weather systems carrying only about a tenth of the momentum they carry in the Held–Suarez test;
- so jets of only about 20 m/s, and no mid-latitude surface westerlies.

With seasons on (axial tilt 23.5°), surface westerlies do appear at 17–52° in both hemispheres, and the circulation looks much more Earth-like.

Because the same dynamics give the right answer under the Held–Suarez forcing, the difference lies in the forcing, not the dynamics.

## 4. Strengths
- **Built on exact grid properties:** mass is conserved exactly; the Coriolis force does no work; there's no spurious vorticity from pressure gradients; a resting atmosphere stays exactly at rest.
- **Angular momentum is conserved closely.** The Coriolis and pressure forces are near-exact, and the hyperviscosity leaves the atmosphere's overall rotation alone.
- **Robust:** stable in every run, including 3,000 days, seasons and refined grids. The automatic timestep has been reliable.
- **Readable:** every term is a difference between two neighbouring pixels or corners, with no stencils. The curvature terms are built into the vector-invariant form instead of being added separately.
- **Faster:** 35–50% faster than the old scheme up to 1,200 pixels (10 ms per step at 150 pixels, 117 ms at 1,200), about the same at 2,400.

## 5. Weaknesses, and what to do before mountains and moisture

In order of priority.

### 5.1 Calibrate the radiation (do first; about a week)
The atmosphere is about 20–25 K too cold and too stable (section 3). Moisture depends strongly on temperature: saturation vapour pressure roughly doubles every 10 K. So adding water vapour to a 222 K atmosphere would give far too little of it.

Steps:
- check the global energy budget (absorbed sunlight against outgoing longwave radiation) against Earth's;
- review the optical depth profile and the albedo;
- review the default star brightness (1000 W/m², where Earth's is 1361 W/m²);
- target a mean tropospheric temperature of about 250 K and a realistic equator-to-pole contrast.

The Held–Suarez test then serves as the reference for what the dynamics can do.

### 5.2 Resolution guidance (a day or two)
At 150 pixels, every test gives easterly surface winds at all latitudes and an equatorial jet aloft: the jets are near the grid scale, and the hyperviscosity damps them within hours. With the Held–Suarez forcing, 600 pixels is borderline (weak surface westerlies, and a spurious 17 m/s over the equator), 1,200 pixels is good, and 2,400 pixels is close to the published climate (section 2).

Options:
- raise the default, or warn in the GUI;
- keep 150 pixels for quick tests and for teaching the mechanics;
- use the spin-up option (start at 150, switch to 1,200) to save time.

### 5.3 Energy conservation (about a week)
With friction, smoothing and radiation off, total energy still drifts by several times the kinetic energy generated. The temperature equation (advection and compression) isn't written in a form that conserves energy. The effect on the climate is small (about 0.1% of the heat content), but for a teaching model energy budgets should close.

### 5.4 Accuracy of the TRiSK reconstruction (low priority)
On these grids, which aren't exactly "centroidal", the wind rebuilt along each boundary is only about 1–3% accurate, and the kinetic-energy gradient has a small error that doesn't shrink with resolution. The second is harmless: it acts like a tiny pressure error and creates no vorticity or angular momentum. The first is the source of the remaining angular-momentum error. Better reconstructions exist (e.g. Peixoto 2016) if this ever matters. Very short boundaries are handled by merging them out of the dynamics.

### 5.5 Tuning to keep an eye on
- **Hyperviscosity:** tuned at 1,200 pixels (a 1-day timescale), and confirmed at 2,400 pixels, where the climate is even closer to Held and Suarez's. At 600 pixels and below, the jets are too close to the grid scale for any setting to do well.
- **Model top:** with the model's own radiation the jets peak at the model lid, because there's no stratosphere to reverse the temperature gradient. That's a feature of the radiation (5.1), not the dynamics, but worth knowing when looking at plots.

### 5.6 Before adding mountains
- **Pressure-force errors over slopes:** in σ coordinates (pressure as a fraction of surface pressure), the horizontal pressure force over sloping ground is the difference of two large terms. Over steep mountains their errors create spurious winds. Test first with a resting atmosphere over an isolated mountain, which must stay at rest; check 3 can be extended to do this.
- **Possible fixes:** smoothing the terrain to the grid's resolution, and, if needed, a hybrid vertical coordinate (σ near the ground, pressure aloft).
- **Already in place:** the vector-invariant form takes surface geopotential directly, and the grid's exactness (curl∘grad = 0) means the pressure force itself creates no vorticity.

### 5.7 Before adding moisture
- **Positivity:** water vapour must never go negative. The second-order limited advection keeps a moving blob within about 0.1% of its range (check 7's lowest value is −0.001 of the peak), so it needs a small "fixer" or a strictly positive limiter.
- **Already in place:** mass is conserved exactly, and tracers already use the same mass fluxes as the continuity equation.
- **Sequencing:** moist convection and condensation will add heating that depends strongly on the temperatures in 5.1, which is another reason to calibrate the radiation first.

### 5.8 Tidy-up
The old 'rbf' wind scheme is still in the code for comparison. Once the new one has been reviewed, removing it would simplify `dynamics.py`, `gradient_operators.py` (hyperviscosity and wind stencils) and the checks.

---

**Files:** the new scheme is in `model/trisk.py` and `model/dynamics.py` (`update_winds_trisk`). What was found and changed is in `NEXT_STEPS.md` 1.4–1.7 and `CHANGES.md`; the tests are in `model/check_model.py`. The test runs and harnesses are in my scratchpad and can be added to the repository if wanted.
