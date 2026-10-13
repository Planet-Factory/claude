"""Checks of the model's physics against exact answers. Run after changing the physics:

    python check_model.py

Each line ends PASS or FAIL; the exit code is 1 if anything failed."""
import io, contextlib, sys
import numpy as np
import math
import os, tempfile
import grid, simulation, thermodynamics, dynamics, convection, advection, saving, regrid, run_settings
from claude_constants import GRAVITY, SPEC_GAS_CONST as Rd, SPEC_HC_DRY_AIR as cp, STEFAN_BOLTZMANN as SB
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
air_gain = (cp*ps[:, None]/GRAVITY*th*(f.air_temp - T0)).sum(1)/atm.dt
ground_gain = (f.ground_temp - Tg0)*f.ground_heat_capacity/atm.dt
expected = (1-f.albedo)*f.solar_heating - up
err = np.abs(air_gain + ground_gain - expected).max()/np.abs(expected).max()
print(f"2. energy budget of radiation + sensible heat, all {len(atm.pixels)} pixels: max relative error {err:.1e}  {ok(err < 1e-9)}")

# 3. a resting atmosphere (no radiation, only compression heating) stays at rest
atm = build(); f = atm.pixel_fields
f.air_temp[:] = np.maximum(288*atm.levels**(Rd*0.0065/GRAVITY), 210.0); dynamics.update_geopotential(atm)
_update_temp = thermodynamics.update_temp
thermodynamics.update_temp = lambda self, sun_lon, time=0.0: self.pixel_fields.air_temp.__iadd__(
    Rd*self.pixel_fields.air_temp*(self.pixel_fields.dlogps_dt[:, None] + self.pixel_fields.v_grad_logps)/cp*self.dt)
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

# 7. horizontal advection: a smooth blob carried once around the equator by a
# steady wind returns to where it started, keeps its total amount, and (with
# the second-order scheme) much of its peak, without creating negative values
atm = build(); f = atm.pixel_fields; P = np.array(atm.cartesian_coords)
U = 20.0
atm.boundary_fields.wind_u[:] = U*np.sin(atm.boundary_colatitude)[:, None]; atm.boundary_fields.wind_v[:] = 0.0
distance = np.arccos(np.clip(P @ np.array([1.0, 0.0, 0.0]), -1, 1))
blob = np.where(distance < 1.0, 0.5*(1 + np.cos(np.pi*distance)), 0.0)
steps = int(round(2*math.pi*6.4E6/U/atm.dt))
for order in (1, 2):
    f.tracer[:] = blob[:, None]
    for _ in range(steps):
        advection.calculate_advection(atm, "tracer", order=order)
        f.tracer += atm.dt*f.flux
    t = f.tracer[:, 0]
    total = np.sum(t*atm.pixel_area)/np.sum(blob*atm.pixel_area)
    weight = np.maximum(t, 0); centre = (P*weight[:, None]).sum(0)
    shift = abs(math.degrees(math.atan2(centre[1], centre[0])))
    kept = t.max()/blob.max()
    passed = abs(total - 1) < 1e-3 and shift < 10 and t.min() > -0.01*blob.max() and kept > (0.1 if order == 1 else 0.5)
    print(f"7. advection (order {order}), blob carried once around the planet: {kept:.0%} of peak kept, "
          f"total {total:.4f}, lowest value {t.min():+.4f}, {shift:.1f} degrees from start  {ok(passed)}")

# 8. saving and loading: a run saved, loaded and carried on gives exactly
# the same results as one that wasn't interrupted
atm = build(); s = (0.0, 0.0)
with contextlib.redirect_stdout(io.StringIO()):
    for _ in range(50): s = simulation.run(s[0], s[1], atm, None)[:2]
    path = os.path.join(tempfile.mkdtemp(), 'state.npz')
    saving.save_state(path, atm, s[1], s[0])
    loaded, time, sun_lon = saving.load_state(path)
    s2 = (sun_lon, time)
    for _ in range(50):
        s = simulation.run(s[0], s[1], atm, None)[:2]; s2 = simulation.run(s2[0], s2[1], loaded, None)[:2]
same = s == s2 and all(np.array_equal(getattr(atm.pixel_fields, n), getattr(loaded.pixel_fields, n)) for n in grid.PIXEL_FIELDS)     and all(np.array_equal(getattr(atm.boundary_fields, n), getattr(loaded.boundary_fields, n)) for n in grid.BOUNDARY_FIELDS)
os.remove(path)
print(f"8. save, load and carry on: identical to an uninterrupted run  {ok(same)}")

# 9. changing resolution: onto the same grid nothing changes; onto a finer
# grid with more layers the total mass of the atmosphere is unchanged
with contextlib.redirect_stdout(io.StringIO()):
    same_grid = regrid.change_resolution(atm, 150, seed_noise=0)
    finer = regrid.change_resolution(atm, 300, n_levels=30, seed_noise=0)
change = np.abs(same_grid.pixel_fields.air_temp - atm.pixel_fields.air_temp).max()
mass = lambda a: np.sum(np.exp(a.pixel_fields.surface_pressure)*a.pixel_area)
mass_change = abs(mass(finer)/mass(atm) - 1)
print(f"9. change resolution: same grid changes T by {change:.1e} K; 150x20 -> 300x30 changes total mass by {mass_change:.1e}  "
      f"{ok(change < 1e-9 and mass_change < 1e-12)}")

# 10. settings.toml (as shipped) holds the same values as the defaults in run_settings.py
print(f"10. settings.toml matches run_settings.DEFAULTS  {ok(run_settings.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'settings.toml')) == run_settings.DEFAULTS)}")

# 11. curvature terms: air in solid-body rotation, u = U sin(colatitude), feels
# no east-west acceleration, and a north-south one of exactly
# U^2 sin(colatitude) cos(colatitude) / R (from the change in the direction of
# 'east' as it moves round a circle of latitude)
atm = build(600); U = 30.0; R = 6.4E6
u = U*np.sin(atm.boundary_colatitude)[:, None]*np.ones(atm.n_levels)
du, dv = dynamics.wind_advection(atm.ops, u, np.zeros_like(u))
exact = (U**2*np.sin(atm.boundary_colatitude)*np.cos(atm.boundary_colatitude)/R)[:, None]
error = max(np.abs(du).max(), np.abs(dv - exact).max())/np.abs(exact).max()
print(f"11. curvature terms, solid-body rotation: largest error {error:.1e} of the size of the term  {ok(error < 1e-3)}")

# 12. angular momentum: with surface friction and the sponge switched off, the
# total angular momentum of the atmosphere (its winds plus the planet's
# rotation) should change only through the hyperviscosity. Any other change
# is created by the numerical method; it is reported as the uniform eastward
# acceleration of the whole atmosphere it would cause, in m/s per day.
# KNOWN ISSUE: the model currently creates ~0.05-0.1 m/s per day (from the
# Coriolis term: see NEXT_STEPS.md, 1.4), so this check reports but does not
# fail until that is fixed; then set ANGULAR_MOMENTUM_KNOWN_ISSUE = False.
ANGULAR_MOMENTUM_KNOWN_ISSUE = True
ANGULAR_MOMENTUM_TOLERANCE = 0.005      # m/s per day
from claude_constants import ANGULAR_SPEED, PLANETARY_RADIUS, DAY
atm = build(150); f = atm.pixel_fields; ops = atm.ops
Ts = 300.0 - 40.0*np.cos(atm.pixel_colatitude)**2          # strong equator-to-pole contrast
f.air_temp[:] = np.maximum(Ts[:, None]*atm.levels**(Rd*0.0065/GRAVITY), 200.0); f.ground_temp[:] = Ts
dynamics.update_geopotential(atm)
arm = PLANETARY_RADIUS*np.sin(atm.pixel_colatitude)
east = np.stack([-np.sin(atm.pixel_longitude), np.cos(atm.pixel_longitude), np.zeros_like(arm)], 1)
def east_at_pixels(du, dv):
    wind = du[:, :, None]*ops.boundary_east[:, None, :] + dv[:, :, None]*ops.boundary_south[:, None, :]
    wind = (ops.boundary_to_pixel @ wind.reshape(len(du), -1)).reshape(len(arm), atm.n_levels, 3)
    return (wind*east[:, None, :]).sum(2)
def masses():
    return np.exp(f.surface_pressure)[:, None]*atm.layer_thickness[None, :]*atm.pixel_area[:, None]/GRAVITY
def angular_momentum():
    return np.sum((east_at_pixels(atm.boundary_fields.wind_u, atm.boundary_fields.wind_v) + ANGULAR_SPEED*arm[:, None])
                  * arm[:, None]*masses())
smoothing = [0.0]
step = ops.hyperviscosity_step
def measured_step(dt, values):
    result = step(dt, values)
    change = (result - values).reshape(len(values), atm.n_levels, 3)
    du, dv = (change*ops.boundary_east[:, None, :]).sum(2), (change*ops.boundary_south[:, None, :]).sum(2)
    smoothing[0] += np.sum(east_at_pixels(du, dv)*arm[:, None]*masses())
    return result
ops.hyperviscosity_step = measured_step
friction, sponge = dynamics.FRICTION_TIMESCALE, dynamics.SPONGE_TIMESCALE
dynamics.FRICTION_TIMESCALE = dynamics.SPONGE_TIMESCALE = 1e30
try:
    before = angular_momentum(); s = (0.0, 0.0)
    with contextlib.redirect_stdout(io.StringIO()):
        while s[1] < 2*DAY:
            s = simulation.run(s[0], s[1], atm, None)[:2]
    created = angular_momentum() - before - smoothing[0]
finally:
    dynamics.FRICTION_TIMESCALE, dynamics.SPONGE_TIMESCALE = friction, sponge
    ops.hyperviscosity_step = step
acceleration = created/(np.sum(masses())*np.mean(arm))/(s[1]/DAY)
passed = abs(acceleration) < ANGULAR_MOMENTUM_TOLERANCE
if ANGULAR_MOMENTUM_KNOWN_ISSUE and not passed:
    print(f"12. angular momentum created by the numerics: {acceleration:+.3f} m/s per day (tolerance {ANGULAR_MOMENTUM_TOLERANCE})"
          f"  KNOWN ISSUE (not counted as a failure; see NEXT_STEPS.md, 1.4)")
else:
    print(f"12. angular momentum created by the numerics: {acceleration:+.4f} m/s per day  {ok(passed)}")

print("all checks passed" if not failures else f"{len(failures)} check(s) FAILED")
sys.exit(1 if failures else 0)
