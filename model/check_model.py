"""Checks of the model's physics against exact answers. Run after changing the physics:

    python check_model.py

Each line ends PASS or FAIL; the exit code is 1 if anything failed."""
import io, contextlib, sys
import numpy as np
import grid, simulation, thermodynamics, dynamics, convection
from claude_constants import DT, SPEC_GAS_CONST as Rd, SPEC_HC_DRY_AIR as cp, STEFAN_BOLTZMANN as SB
kappa = Rd/cp
failures = []
def ok(passed):
    if not passed:
        failures.append(1)
    return "PASS" if passed else "FAIL"
def build(N=150, K=20):
    with contextlib.redirect_stdout(io.StringIO()):
        return grid.build_atmosphere(N, n_levels=K)

# 1. hydrostatic balance: isothermal, Phi_k = R T ln(1/sigma_k) exactly
for K in (10, 20, 40):
    atm = build(50, K); atm.pixel_fields.air_temp[:] = 250.0; dynamics.update_geopotential(atm)
    err = np.abs(atm.pixel_fields.geopotential - Rd*250*np.log(1/atm.levels)).max()
    print(f"1. hydrostatic, isothermal, K={K}: max error {err:.1e} m2/s2  {ok(err < 1e-6)}")

# 2. energy budget of update_temp: change in air + ground heat = absorbed sunlight - outgoing LW (per pixel)
atm = build(); f = atm.pixel_fields; L = atm.levels; th = atm.layer_thickness
rng = np.random.default_rng(0)
f.air_temp[:] = 288*np.maximum(L, .2)**0.19 + rng.normal(0, 3, f.air_temp.shape)
f.ground_temp[:] = 300 + rng.normal(0, 10, len(atm.pixels)); f.surface_wind_speed[:] = rng.uniform(0, 10, len(atm.pixels))
T0, Tg0 = f.air_temp.copy(), f.ground_temp.copy(); ps = np.exp(f.surface_pressure)
tr = np.exp(-(atm.optical_depth[:-1]-atm.optical_depth[1:]))
up = SB*Tg0**4
for k in range(atm.n_levels): up = up*tr[k] + SB*T0[:, k]**4*(1-tr[k])
thermodynamics.update_temp(atm, sun_lon=0.7)
air_gain = (cp*ps[:, None]/9.81*th*(f.air_temp - T0)).sum(1)/DT
ground_gain = (f.ground_temp - Tg0)*f.ground_heat_capacity/DT
expected = (1-f.albedo)*f.solar_heating - up
err = np.abs(air_gain + ground_gain - expected).max()/np.abs(expected).max()
print(f"2. energy budget of radiation + sensible heat, all {len(atm.pixels)} pixels: max relative error {err:.1e}  {ok(err < 1e-9)}")

# 3. a resting atmosphere (no radiation, only compression heating) stays at rest
atm = build(); f = atm.pixel_fields
f.air_temp[:] = np.maximum(288*atm.levels**(Rd*0.0065/9.81), 210.0); dynamics.update_geopotential(atm)
_update_temp = thermodynamics.update_temp
thermodynamics.update_temp = lambda self, sun_lon: self.pixel_fields.air_temp.__iadd__(
    Rd*self.pixel_fields.air_temp*(self.pixel_fields.dlogps_dt[:, None] + self.pixel_fields.v_grad_logps)/cp*DT)
try:
    with contextlib.redirect_stdout(io.StringIO()):
        s = (0.0, 0.0)
        for _ in range(100): s = simulation.run(s[0], s[1], atm, None)[:2]
finally:
    thermodynamics.update_temp = _update_temp
V = np.hypot(atm.boundary_fields.wind_u, atm.boundary_fields.wind_v)
print(f"3. resting atmosphere, 100 steps: max wind {V.max():.1e} m/s  {ok(V.max() < 1e-6)}")

# 4. convective adjustment: same as the original column-by-column algorithm, conserves heat, leaves stable columns alone
def mix_column(T, levels, thickness):
    ex = levels**kappa; w = thickness*ex; th_ = T/ex; groups = []
    for k in range(len(th_)):
        groups.append([w[k]*th_[k], w[k], 1])
        while len(groups) > 1 and groups[-2][0]*groups[-1][1] > groups[-1][0]*groups[-2][1]:
            up_ = groups.pop(); groups[-1] = [groups[-1][0]+up_[0], groups[-1][1]+up_[1], groups[-1][2]+up_[2]]
    out = []
    for a, b, n in groups: out += [a/b]*n
    return np.array(out)*ex
for K in (5, 20, 80):
    atm = build(150, K); f = atm.pixel_fields; L = atm.levels
    base = 300*L**kappa*(1 + 0.05*(1 - L))                      # stable profile
    f.air_temp[:] = base + rng.normal(0, 4, f.air_temp.shape)*(rng.random((len(atm.pixels), 1)) < 0.7)   # 70% of columns made unstable
    before = f.air_temp.copy(); stable = ~np.any(np.diff(before/L**kappa, axis=1) < 0, axis=1)
    convection.convective_adjustment(atm)
    ref = np.array([mix_column(t, L, atm.layer_thickness) for t in before])
    diff = np.abs(f.air_temp - ref).max()
    heat = np.abs(((f.air_temp - before)*atm.layer_thickness).sum(1)).max()/np.abs((before*atm.layer_thickness).sum(1)).min()
    print(f"4. convective adjustment, K={K}, {np.sum(~stable)} unstable columns: difference from column-by-column {diff:.1e} K, "
          f"heat change {heat:.1e}  {ok(diff < 1e-9 and heat < 1e-12 and np.array_equal(f.air_temp[stable], before[stable]))}")

# 5. mass conservation over a short run with all the physics on
atm = build()
area = atm.pixel_area
mass0 = np.sum(np.exp(atm.pixel_fields.surface_pressure)*area)
with contextlib.redirect_stdout(io.StringIO()):
    s = (0.0, 0.0)
    for _ in range(200): s = simulation.run(s[0], s[1], atm, None)[:2]
drift = abs(np.sum(np.exp(atm.pixel_fields.surface_pressure)*area)/mass0 - 1)
print(f"5. total mass after 200 steps of the full model: relative change {drift:.1e}  {ok(drift < 1e-12)}")

# 6. Pixel / Boundary attributes are linked to the shared arrays
atm = build(); p = atm.pixels[7]; b = atm.boundaries[11]
p.air_temp[3] = 111.0; p.ground_temp = 222.0; b.wind_u = np.full(atm.n_levels, 3.0)
linked = atm.pixel_fields.air_temp[7, 3] == 111.0 and atm.pixel_fields.ground_temp[7] == 222.0 and np.all(atm.boundary_fields.wind_u[11] == 3.0)
atm.pixel_fields.air_temp[7, 4] = 333.0
linked = linked and p.air_temp[4] == 333.0
print(f"6. pixel.air_temp / ground_temp / boundary.wind_u read and write the shared arrays  {ok(linked)}")

print("all checks passed" if not failures else f"{len(failures)} check(s) FAILED")
sys.exit(1 if failures else 0)
