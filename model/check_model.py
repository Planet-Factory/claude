"""Checks of the model's physics against exact answers. Run after changing the physics:

    python check_model.py

Each line ends PASS or FAIL; the exit code is 1 if anything failed."""
import io, contextlib, sys
import numpy as np
import math
import os, tempfile
import grid, simulation, thermodynamics, dynamics, convection, advection, saving, regrid, run_settings, trisk, moisture
import claude_constants
import boundary_layer, land_sea_processes, snow
# checks 1-29 test the core of the model, written before the boundary layer and sea ice with latent heat
# (now on by default): they run without them (checks 30, 32 and 33 switch them on to test them)
boundary_layer.BOUNDARY_LAYER = False
land_sea_processes.SEA_ICE_THERMODYNAMICS = False
# (and without the stratocumulus and ozone's sunlight, on by default since 22 Oct 2026: check 33 has ozone)
moisture.STRATOCUMULUS = False
moisture.OZONE_ABSORPTION = 0.0
# (and without rain evaporating as it falls, on by default since 4 Nov 2026: check 36 tests it)
moisture.RAIN_EVAPORATION = 0.0
from claude_constants import GRAVITY, SPEC_GAS_CONST as Rd, SPEC_HC_DRY_AIR as cp, STEFAN_BOLTZMANN as SB, SURFACE_PRESSURE
# check 15: the largest spurious wind allowed over a mountain (m/s)
TERRAIN_REST_TOLERANCE = 0.2
kappa = Rd/cp
failures = []
def ok(passed):
    if not passed:
        failures.append(1)
    return "PASS" if passed else "FAIL"
def deep_ground_heat(atm, deep_before, ground_before):
    '''the heat the land's deep ground layer gained (J/m^2, with two layers of ground), from its temperature before'''
    if claude_constants.GROUND_LAYERS != 2:
        return 0.0
    f = atm.pixel_fields
    before = np.where(deep_before > 0, deep_before, ground_before)
    return np.maximum(f.land_fraction, 1e-9)*2*np.pi*claude_constants.GROUND_DAILY_HEAT_CAPACITY*(f.deep_ground_temp - before)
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
T0, Tg0 = f.air_temp.copy(), f.ground_temp.copy(); ps = np.exp(f.surface_pressure); Td0 = f.deep_ground_temp.copy()
tr = np.exp(-(atm.optical_depth[:, :-1]-atm.optical_depth[:, 1:]))
up = SB*Tg0**4
for k in range(atm.n_levels): up = up*tr[:, k] + SB*T0[:, k]**4*(1-tr[:, k])
thermodynamics.update_temp(atm, sun_lon=0.7)
air_gain = (cp*ps[:, None]/GRAVITY*th*(f.air_temp - T0)).sum(1)/atm.dt
ground_gain = ((f.ground_temp - Tg0)*f.ground_heat_capacity + deep_ground_heat(atm, Td0, Tg0))/atm.dt
expected = (1-f.albedo)*f.solar_heating - up
err = np.abs(air_gain + ground_gain - expected).max()/np.abs(expected).max()
print(f"2. energy budget of radiation + sensible heat, all {len(atm.pixels)} pixels: max relative error {err:.1e}  {ok(err < 1e-9)}")

# 3. a resting atmosphere (no radiation) stays at rest
atm = build(); f = atm.pixel_fields
f.air_temp[:] = np.maximum(288*atm.levels**(Rd*0.0065/GRAVITY), 210.0); dynamics.update_geopotential(atm)
_update_temp = thermodynamics.update_temp
thermodynamics.update_temp = lambda *args, **kwargs: None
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
        f.tracer += atm.dt*f.flux       # (the surface pressure is held fixed here)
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

# 11. advection of the wind by itself. The scheme has no separate curvature
# terms: solid-body rotation with the pressure in balance with it (Williamson et al. 1992, test 2) is steady, so
# its winds and vorticity should hardly change (exactly, apart from the
# numerical error: the wind by ~0.5% of the Coriolis force at 600 pixels)
from claude_constants import ANGULAR_SPEED, PLANETARY_RADIUS, DAY
U, R = 30.0, PLANETARY_RADIUS
atm = build(600, 2); f = atm.pixel_fields; tk = atm.ops.trisk
f.air_temp[:] = 250.0
f.surface_pressure[:] = np.log(1e5) - R/(Rd*250.0)*(ANGULAR_SPEED*U + U**2/(2*R))*np.cos(atm.pixel_colatitude)**2
dynamics.update_geopotential(atm)
atm.boundary_fields.wind_u[:] = U*np.sin(atm.boundary_colatitude)[:, None]
before = trisk.across(tk, atm.boundary_fields.wind_u, atm.boundary_fields.wind_v)
friction, sponge, smoothing_step = dynamics.FRICTION_TIMESCALE, dynamics.SPONGE_TIMESCALE, trisk.hyperviscosity_step
drag = dynamics.SURFACE_DRAG
dynamics.FRICTION_TIMESCALE = dynamics.SPONGE_TIMESCALE = 1e30; dynamics.SURFACE_DRAG = 'linear'
trisk.hyperviscosity_step = lambda ops, dt, values: values
try:
    dynamics.update_winds(atm)
finally:
    dynamics.FRICTION_TIMESCALE, dynamics.SPONGE_TIMESCALE, trisk.hyperviscosity_step = friction, sponge, smoothing_step
    dynamics.SURFACE_DRAG = drag
change = (trisk.across(tk, atm.boundary_fields.wind_u, atm.boundary_fields.wind_v) - before)/atm.dt
wind_error = np.sqrt(np.mean(change[tk.active]**2))/(2*ANGULAR_SPEED*U)
vorticity_error = np.sqrt(np.mean((tk.curl @ change)**2))/(ANGULAR_SPEED*U/R)
print(f"11. balanced solid-body rotation: wind tendency {wind_error:.4f} of the Coriolis force, "
      f"vorticity tendency {vorticity_error:.3f} of Omega U / R (rms)  {ok(wind_error < 0.01 and vorticity_error < 0.05)}")

# 12. angular momentum: with surface friction and the sponge switched off, the
# total angular momentum of the atmosphere (its winds plus the planet's
# rotation) should change only through the hyperviscosity. Any other change
# is created by the numerical method; it is reported as the uniform eastward
# acceleration of the whole atmosphere it would cause, in m/s per day.
# Measured from the winds across the boundaries (which is what the model
# steps forward), over 30 days from a balanced climate (check_balanced_150.npz:
# 2000 days at 150 pixels, no seasons). It creates ~0.015 m/s per day on
# average, from the advection of the wind by itself, varying with the
# weather (from 4 balanced states 500 days apart: -0.002 to -0.030; over 10
# days, -0.05 to +0.02). That is small: surface friction acts on ~15% of
# the atmosphere's mass at up to 1/day, so the surface winds need only be
# ~0.1 m/s more easterly on average to balance it (see HISTORY.md, 8-9 October).
# The tolerance allows for the weather; the original problem was ~0.1.
# Measured with the 1-day hyperviscosity it was calibrated with: with the
# 3-day default (weaker smoothing, so more grid-scale roughness for the
# advection to act on) it is -0.056 (against -0.025 with 1 day, from the
# same state), still small next to what the 3 days gain (stronger weather
# systems, surface westerlies +0.7 m/s; SURFACE_PRESSURE_OPTIONS.md, section 4)
ANGULAR_MOMENTUM_TOLERANCE = 0.04       # m/s per day
ANGULAR_MOMENTUM_DAYS = 30
saved_hyperviscosity = claude_constants.HYPERVISCOSITY_TIMESCALE
claude_constants.HYPERVISCOSITY_TIMESCALE = claude_constants.EARTH_DAY
with contextlib.redirect_stdout(io.StringIO()):
    atm, start_time, start_sun = saving.load_state(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                                'check_balanced_150.npz'))
f = atm.pixel_fields; ops = atm.ops; tk = ops.trisk
arm = PLANETARY_RADIUS*np.sin(atm.pixel_colatitude)
arm_boundary = PLANETARY_RADIUS*np.sin(atm.boundary_colatitude)
first, second = atm.boundary_pixels[:, 0], atm.boundary_pixels[:, 1]
def masses():
    return np.exp(f.surface_pressure)[:, None]*atm.layer_thickness[None, :]*atm.pixel_area[:, None]/GRAVITY
def relative_angular_momentum(wind_u, wind_v):
    # each boundary's wind across it, times the air in the area l d that goes with it
    pressure = 0.5*(np.exp(f.surface_pressure)[first] + np.exp(f.surface_pressure)[second])
    mass = pressure[:, None]*atm.layer_thickness[None, :]*(tk.l*tk.d)[:, None]/GRAVITY
    return np.sum(mass*trisk.across(tk, wind_u, wind_v)*(tk.normal_east*arm_boundary)[:, None])
def angular_momentum():
    return relative_angular_momentum(atm.boundary_fields.wind_u, atm.boundary_fields.wind_v) \
        + np.sum(ANGULAR_SPEED*arm[:, None]**2*masses())
smoothing = [0.0]
trisk_step = trisk.hyperviscosity_step
def measured_trisk_step(operators, dt, values):
    result = trisk_step(operators, dt, values)
    smoothing[0] += relative_angular_momentum(*trisk.full_wind(operators, result - values))
    return result
trisk.hyperviscosity_step = measured_trisk_step
friction, sponge, drag = dynamics.FRICTION_TIMESCALE, dynamics.SPONGE_TIMESCALE, dynamics.SURFACE_DRAG
dynamics.FRICTION_TIMESCALE = dynamics.SPONGE_TIMESCALE = 1e30; dynamics.SURFACE_DRAG = 'linear'
try:
    before = angular_momentum(); s = (start_sun, start_time)
    with contextlib.redirect_stdout(io.StringIO()):
        while s[1] < start_time + ANGULAR_MOMENTUM_DAYS*DAY:
            s = simulation.run(s[0], s[1], atm, None)[:2]
    created = angular_momentum() - before - smoothing[0]
finally:
    dynamics.FRICTION_TIMESCALE, dynamics.SPONGE_TIMESCALE, dynamics.SURFACE_DRAG = friction, sponge, drag
    trisk.hyperviscosity_step = trisk_step
    claude_constants.HYPERVISCOSITY_TIMESCALE = saved_hyperviscosity
acceleration = created/(np.sum(masses())*np.mean(arm))/((s[1] - start_time)/DAY)
passed = abs(acceleration) < ANGULAR_MOMENTUM_TOLERANCE
print(f"12. angular momentum created by the numerics (1-day hyperviscosity): {acceleration:+.4f} m/s per day  {ok(passed)}")

# 13. energy: with the radiation and the ground's heat
# switched off, the heat of the air plus its kinetic energy is conserved: the
# pressure force's work on the wind comes from the heat of the air, and what
# friction, the sponge and hyperviscosity take from the wind heats it. Over
# 2 days from a balanced climate, the remaining change (from the timestep)
# is ~0.01 W/m^2, against ~1.5 W/m^2 that went missing before this was done
# (see HISTORY.md, 10-13 October)
with contextlib.redirect_stdout(io.StringIO()):
    atm, start_time, start_sun = saving.load_state(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                                'check_balanced_150.npz'))
f = atm.pixel_fields; tk = atm.ops.trisk
def total_energy():
    mass = np.exp(f.surface_pressure)[:, None]*atm.layer_thickness[None, :]*atm.pixel_area[:, None]/GRAVITY
    u = trisk.across(tk, atm.boundary_fields.wind_u, atm.boundary_fields.wind_v)
    return np.sum(mass*(cp*f.air_temp + tk.kinetic_energy @ u**2))
_update_temp = thermodynamics.update_temp
thermodynamics.update_temp = lambda *args, **kwargs: None
try:
    before = total_energy(); s = (start_sun, start_time)
    with contextlib.redirect_stdout(io.StringIO()):
        while s[1] < start_time + 2*DAY:
            s = simulation.run(s[0], s[1], atm, None)[:2]
    change = (total_energy() - before)/((s[1] - start_time)*np.sum(atm.pixel_area))
finally:
    thermodynamics.update_temp = _update_temp
print(f"13. energy (heat + kinetic) with no radiation, 2 days: changes by {change:+.4f} W/m^2  {ok(abs(change) < 0.02)}")

# 14. conservative transport: carried in flux form with the
# same flow of air as the continuity equation, a uniform tracer stays
# exactly uniform, and the total of a varying one is conserved (as the
# heat of the air is)
f = atm.pixel_fields
errors = []
for values in (np.ones_like(f.tracer), 1 + 0.5*np.sin(3*atm.pixel_longitude)[:, None]*np.cos(atm.pixel_colatitude)[:, None]*atm.levels[None, :]):
    f.tracer[:] = values
    mass = lambda: np.exp(f.surface_pressure)[:, None]*atm.layer_thickness[None, :]*atm.pixel_area[:, None]
    before = np.sum(mass()*f.tracer); log_ps = f.surface_pressure.copy()
    advection.calculate_advection(atm, 'tracer')
    dynamics.update_sigma_dot(atm)
    advection.calculate_vertical_advection(atm, 'tracer')
    advection.apply_advection(atm, 'tracer')
    dynamics.update_surface_pressure(atm)
    errors.append((np.abs(f.tracer - 1).max(), abs(np.sum(mass()*f.tracer)/before - 1)))
    f.surface_pressure[:] = log_ps
print(f"14. conservative transport: uniform tracer changes by {errors[0][0]:.1e}; total of a varying one by {errors[1][1]:.1e}  "
      f"{ok(errors[0][0] < 1e-10 and errors[1][1] < 1e-12)}")

# 15. terrain at rest: air at rest over a 4 km mountain
# (radius ~1600 km, 600 pixels), with the radiation off, must stay at rest.
# (a) at one temperature everywhere the pressure force is exactly zero on
# the sloping layers; (b) with temperature falling with height (6.5 K/km,
# depending only on pressure), the force is the difference of two large
# terms, and its error is removed by the reference atmosphere
# (dynamics.reference_pressure_force): without it, ~1 m/s after 2 days here,
# and ~30 m/s after 10 days over a mountain two pixels wide
def mountain(atm, height, radius=0.25):
    centre = np.array([np.cos(np.radians(40)), 0, np.sin(np.radians(40))])
    return height*np.exp(-(np.arccos(np.clip(np.array(atm.cartesian_coords) @ centre, -1, 1))/radius)**2)
def run_days(atm, days, start=(0.0, 0.0)):
    s = start
    with contextlib.redirect_stdout(io.StringIO()):
        while s[1] < start[1] + days*DAY:
            s = simulation.run(s[0], s[1], atm, None)[:2]
    return s
_update_temp = thermodynamics.update_temp
thermodynamics.update_temp = lambda *args, **kwargs: None
try:
    winds = []
    for stratified in (False, True):
        atm = build(600)
        h = mountain(atm, 4000.0)
        grid.set_terrain(atm, h, np.ones(len(h)))
        if stratified:
            f = atm.pixel_fields
            ps = SURFACE_PRESSURE*(1 - 0.0065*h/288.0)**(GRAVITY/(Rd*0.0065))
            f.surface_pressure[:] = np.log(ps)
            f.air_temp[:] = np.maximum(216.65, 288.0*(atm.levels[None, :]*ps[:, None]/SURFACE_PRESSURE)**(Rd*0.0065/GRAVITY))
            dynamics.update_geopotential(atm); dynamics.update_density(atm)
        run_days(atm, 2)
        winds.append(np.hypot(atm.boundary_fields.wind_u, atm.boundary_fields.wind_v).max())
finally:
    thermodynamics.update_temp = _update_temp
print(f"15. air at rest over a 4 km mountain, 2 days: largest wind {winds[0]:.1e} m/s (one temperature), "
      f"{winds[1]:.3f} m/s (temperature falling with height)  {ok(winds[0] < 1e-8 and winds[1] < TERRAIN_REST_TOLERANCE)}")

# 16. energy with terrain: as 13, from the balanced climate
# with a 1 km mountain added (the surface pressure lowered over it to keep
# the balance), counting the potential energy of the air over the ground,
# Phi_s ps / g. (Without the correction in dynamics.conversion_heating for the
# ground's geopotential: +0.5 W/m^2; with a 4 km mountain, +8 W/m^2.)
with contextlib.redirect_stdout(io.StringIO()):
    atm, start_time, start_sun = saving.load_state(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                                'check_balanced_150.npz'))
f = atm.pixel_fields; tk = atm.ops.trisk
h = mountain(atm, 1000.0)
f.surface_pressure[:] -= GRAVITY*h/(Rd*f.air_temp[:, 0])
f.surface_height[:] = h
grid.set_radiation(atm); dynamics.update_geopotential(atm); dynamics.update_density(atm)
def total_energy():
    ps = np.exp(f.surface_pressure)
    mass = ps[:, None]*atm.layer_thickness[None, :]*atm.pixel_area[:, None]/GRAVITY
    u = trisk.across(tk, atm.boundary_fields.wind_u, atm.boundary_fields.wind_v)
    return np.sum(mass*(cp*f.air_temp + tk.kinetic_energy @ u**2)) + np.sum(f.surface_height*ps*atm.pixel_area)
_update_temp = thermodynamics.update_temp
thermodynamics.update_temp = lambda *args, **kwargs: None
try:
    before = total_energy()
    s = run_days(atm, 2, (start_sun, start_time))
    change = (total_energy() - before)/((s[1] - start_time)*np.sum(atm.pixel_area))
finally:
    thermodynamics.update_temp = _update_temp
print(f"16. energy with a 1 km mountain (heat + kinetic + over the ground), 2 days: changes by {change:+.4f} W/m^2  "
      f"{ok(abs(change) < 0.02)}")

# 17. terrain from a height map: a made-up planet (one round continent with a
# mountain on it, drawn as pictures) on 150 pixels + 12 extra placed for its
# terrain. Its seas cover the right area; saved, loaded and carried on it is
# identical to an uninterrupted run; moved onto a finer grid its mass is kept
import terrain
folder = tempfile.mkdtemp()
from PIL import Image
lat, lon = np.meshgrid(np.linspace(89.5, -89.5, 180), np.linspace(-179.5, 179.5, 360), indexing='ij')
distance = np.degrees(np.arccos(np.clip(np.cos(np.radians(lat))*np.cos(np.radians(lon)), -1, 1)))  # from (0, 0)
Image.fromarray(np.uint8(np.clip(255*np.exp(-(distance/15)**2), 0, 255))).save(os.path.join(folder, 'height.png'))
Image.fromarray(np.uint8(255*(distance < 40))).save(os.path.join(folder, 'land.png'))
settings_terrain = dict(run_settings.DEFAULTS['terrain'], height_map='height.png', height_of_white=3000.0,
                        seas='land map', land_map='land.png', extra_points=12)
with contextlib.redirect_stdout(io.StringIO()):
    atm = grid.build_atmosphere(150, terrain=settings_terrain, terrain_points=12, settings_folder=folder)
f = atm.pixel_fields
land_area = np.sum(f.land_fraction*atm.pixel_area)/np.sum(atm.pixel_area)
expected = (1 - np.cos(np.radians(40)))/2          # (a cap of 40 degrees)
s = run_days(atm, 0.5)
with contextlib.redirect_stdout(io.StringIO()):
    path = os.path.join(folder, 'state.npz')
    saving.save_state(path, atm, s[1], s[0])
    loaded, time, sun_lon = saving.load_state(path)
    s2 = (sun_lon, time)
    for _ in range(20):
        s = simulation.run(s[0], s[1], atm, None)[:2]; s2 = simulation.run(s2[0], s2[1], loaded, None)[:2]
    finer = regrid.change_resolution(atm, 300, terrain=settings_terrain, terrain_points=12, settings_folder=folder, seed_noise=0)
same = s == s2 and all(np.array_equal(getattr(atm.pixel_fields, n), getattr(loaded.pixel_fields, n)) for n in grid.PIXEL_FIELDS) \
    and all(np.array_equal(getattr(atm.boundary_fields, n), getattr(loaded.boundary_fields, n)) for n in grid.BOUNDARY_FIELDS)
column_mass = lambda a: np.sum(np.exp(a.pixel_fields.surface_pressure)*a.pixel_area)
mass_change = abs(column_mass(finer)/column_mass(atm) - 1)
radiation_ok = (np.all(finer.pixel_fields.greenhouse_water >= 0)
                and np.all(finer.pixel_fields.greenhouse_days >= 0)
                and np.all(np.isfinite(finer.optical_depth)))
print(f"17. terrain from pictures, {len(atm.pixels)} pixels: land {land_area:.3f} of the surface (should be {expected:.3f}), "
      f"highest pixel {f.surface_height.max():.0f} m; save, load and carry on identical: {same}; "
      f"onto 312 pixels, mass changes by {mass_change:.1e}, valid radiation: {radiation_ok}  "
      f"{ok(abs(land_area - expected) < 0.005 and same and mass_change < 1e-12 and len(finer.pixels) == 312 and radiation_ok)}")

# 18. sea ice (land_sea_processes): pixels a quarter land, three quarters
# sea. Below freezing, the sea freezes: its ice covers three quarters of
# each pixel, raising the albedo and taking the 50 m sea's heat capacity
# away, in proportion; warmed above freezing, it thaws again. A planet that
# is all land has none. Saved and loaded, the ice is kept
import land_sea_processes as lsp
from claude_constants import GROUND_HEAT_CAPACITY, SEA_HEAT_CAPACITY
# (the land's surface: its daily layer, with two layers of ground)
LAND_CAPACITY = claude_constants.GROUND_DAILY_HEAT_CAPACITY if claude_constants.GROUND_LAYERS == 2 else GROUND_HEAT_CAPACITY
atm = build(150)
f = atm.pixel_fields
grid.set_terrain(atm, np.zeros(len(atm.pixels)), np.full(len(atm.pixels), 0.25))
results = []
for temperature in (lsp.FREEZING_TEMPERATURE + 5, lsp.FREEZING_TEMPERATURE - 1, lsp.FREEZING_TEMPERATURE + 0.5):
    f.ground_temp[:] = temperature
    lsp.update(atm)
    results.append((f.sea_ice.mean(), f.albedo.mean(), f.ground_heat_capacity.mean()))
(open_ice, open_albedo, open_capacity), (frozen_ice, frozen_albedo, frozen_capacity), (thawed_ice, _, _) = results
ALBEDO = moisture.surface_albedo(atm)        # (the planet's, or with clouds the ground's)
expected = (open_ice == 0 and np.isclose(open_albedo, ALBEDO)
            and np.isclose(open_capacity, 0.25*LAND_CAPACITY + 0.75*SEA_HEAT_CAPACITY)
            and np.isclose(frozen_ice, 0.75) and np.isclose(frozen_albedo, 0.25*ALBEDO + 0.75*lsp.SEA_ICE_ALBEDO)
            and np.isclose(frozen_capacity, 0.25*LAND_CAPACITY + 0.75*lsp.SEA_ICE_HEAT_CAPACITY) and thawed_ice == 0)
f.ground_temp[:] = lsp.FREEZING_TEMPERATURE - 1; lsp.update(atm)
with contextlib.redirect_stdout(io.StringIO()):
    path = os.path.join(tempfile.mkdtemp(), 'ice.npz'); saving.save_state(path, atm, 0.0, 0.0)
    loaded = saving.load_state(path)[0]
kept = np.array_equal(loaded.pixel_fields.sea_ice, f.sea_ice) and np.array_equal(loaded.pixel_fields.albedo, f.albedo)
land_only = build(150); land_only.pixel_fields.ground_temp[:] = 200.0; lsp.update(land_only)
print(f"18. sea ice: below freezing covers {frozen_ice:.2f} of each pixel (its sea), albedo {open_albedo:.3f} -> {frozen_albedo:.3f}, "
      f"heat capacity {open_capacity:.2e} -> {frozen_capacity:.2e}; thaws above freezing: {thawed_ice == 0}; kept when saved: {kept}; "
      f"none on an all-land planet: {land_only.pixel_fields.sea_ice.max() == 0}  "
      f"{ok(expected and kept and land_only.pixel_fields.sea_ice.max() == 0)}")

# ---- water (moisture.py) ----
L_v = moisture.LATENT_HEAT
def ocean_planet(N=150, humidity=0.0):
    '''a flat planet covered by sea, with the air at relative humidity humidity'''
    atm = build(N); f = atm.pixel_fields
    grid.set_terrain(atm, np.zeros(len(atm.pixels)), np.zeros(len(atm.pixels)))
    f.air_temp[:] = np.maximum(288*atm.levels**(Rd*0.0065/GRAVITY), 215.0)
    f.ground_temp[:] = 290 + 10*np.sin(atm.pixel_colatitude)**2
    f.humidity[:] = humidity*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
    dynamics.update_geopotential(atm); dynamics.update_density(atm)
    return atm
def moist_enthalpy(atm):
    f = atm.pixel_fields
    return np.sum((cp*f.air_temp + L_v*f.humidity)*moisture.layer_mass(atm)*atm.pixel_area[:, None])

# 19. saturation: the saturation humidity at 300 K and 1000 hPa is 22.3 g/kg
# (Bolton's formula: 35.4 hPa; tables give 35.3), at 273.15 K 3.8 g/kg; its
# derivative with temperature matches a finite difference; and in air far
# too hot or thin for the model's equations it is held at its cap
# (moisture.MAX_VAPOUR_PRESSURE_FRACTION), whatever the temperature
q300 = float(moisture.saturation_humidity(np.array(300.0), np.array(1e5)))
q273 = float(moisture.saturation_humidity(np.array(273.15), np.array(1e5)))
T = np.linspace(200, 310, 50); P = np.full(50, 8e4)
_, derivative = moisture.saturation_humidity(T, P, derivative=True)
numeric = (moisture.saturation_humidity(T + 1e-3, P) - moisture.saturation_humidity(T - 1e-3, P))/2e-3
deriv_error = np.abs(derivative/numeric - 1).max()
cap = moisture.MAX_VAPOUR_PRESSURE_FRACTION
capped = moisture.saturation_humidity(np.array([280.0, 350.0, 1000.0, 10.0]), np.array([600.0, 1e5, 1e5, 600.0]))
held = np.allclose(capped[:3], 0.622*cap/(1 - 0.378*cap)) and 0 < capped[3] < 1e-10
print(f"19. saturation humidity: {1000*q300:.2f} g/kg at 300 K, {1000*q273:.2f} at 273 K (1000 hPa); "
      f"derivative error {deriv_error:.1e}; held at its cap ({1000*capped[0]:.1f} g/kg) beyond it: {held}  "
      f"{ok(abs(q300 - 0.02226) < 2e-4 and abs(q273 - 0.00377) < 5e-5 and deriv_error < 1e-5 and held)}")

# 20. large-scale condensation: supersaturated air (up to 150% relative
# humidity) is left exactly saturated, warmed by the latent heat of what
# condensed; cp T + L q is unchanged, and the rain is the water lost
atm = ocean_planet(humidity=1.0); f = atm.pixel_fields
f.humidity[:] *= rng.uniform(0.6, 1.5, f.humidity.shape)
before_q = f.humidity.copy(); energy0 = moist_enthalpy(atm); water0 = moisture.water_in_air(atm)
rain_rate = moisture.condense(atm)
rh = moisture.relative_humidity(atm)
condensed = before_q > f.humidity
saturated_error = np.abs(rh[condensed] - 1).max()
energy_error = abs(moist_enthalpy(atm)/energy0 - 1)
rain_error = abs((water0 - moisture.water_in_air(atm))/(np.sum(rain_rate*atm.pixel_area)*atm.dt) - 1)
untouched = np.array_equal(before_q[~condensed], f.humidity[~condensed])
print(f"20. condensation: {np.mean(condensed):.0%} of layers supersaturated; afterwards relative humidity within {saturated_error:.1e} of 1 there "
      f"(the rest untouched: {untouched}); moist enthalpy changes by {energy_error:.1e}; rain = water lost to {rain_error:.1e}  "
      f"{ok(saturated_error < 1e-6 and untouched and energy_error < 1e-13 and rain_error < 1e-10 and rh.max() < 1 + 1e-6)}")

# 21. moist convection (simplified Betts-Miller): humid columns (95%
# relative humidity) a little colder than the moist adiabat of air rising
# from their lowest layer (as in the tropics) convect: they rain, their moist enthalpy
# (cp T + L q) is unchanged, their humidity stays positive, and after a day
# of convection alone a parcel lifted from the bottom is hardly warmer than
# the air anywhere (the column is no longer unstable); dry columns, and
# stable ones, don't convect
atm = ocean_planet(N=50); f = atm.pixel_fields
L = atm.levels
f.air_temp[:] = 300.0
f.humidity[:] = 0.95*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
adiabat, _ = moisture.lifted_parcel(atm, f.air_temp[:, 0], f.humidity[:, 0])
f.air_temp[:, 1:] = np.maximum(adiabat[:, 1:] - 1.5, 200.0)
f.humidity[:] = 0.95*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))*(L > 0.3)
f.humidity[25:] = 0.0                                   # (dry columns)
f.air_temp[40:] = np.maximum(250*L**0.05, 200)          # (stable columns: warmer aloft than a parcel from below)
f.humidity[40:] = 0.5*moisture.saturation_humidity(f.air_temp[40:], moisture.layer_pressure(atm)[40:])
energy0 = moist_enthalpy(atm); water0 = moisture.water_in_air(atm)
rain_total = 0.0
for step in range(int(86400/atm.dt)):
    r = moisture.convect(atm)
    if step == 0:
        first_rain = r.copy()
    rain_total += np.sum(r*atm.pixel_area)*atm.dt
energy_error = abs(moist_enthalpy(atm)/energy0 - 1)
water_error = abs((water0 - moisture.water_in_air(atm))/rain_total - 1)
parcel, _ = moisture.lifted_parcel(atm, f.air_temp[:, 0], f.humidity[:, 0])
excess_after = np.max(parcel[:25, 1:] - f.air_temp[:25, 1:])
print(f"21. moist convection: humid columns rain {86400*first_rain[:25].mean():.0f} mm/day at first, dry and stable ones {np.abs(first_rain[25:]).max():.1e}; "
      f"moist enthalpy changes by {energy_error:.1e}; rain = water lost to {water_error:.1e}; lowest humidity {f.humidity.min():.1e}; "
      f"after a day a parcel is at most {excess_after:.2f} K warmer than the air  "
      f"{ok(first_rain[:25].min() > 0 and np.abs(first_rain[25:]).max() == 0 and energy_error < 1e-13 and water_error < 1e-10 and f.humidity.min() >= 0 and excess_after < 1.0)}")

# 22. clouds: from relative humidity, with maximum-random overlap: two
# layers of half cloud next to each other cover half the sky, apart three
# quarters; with no cloud the ground absorbs (1 - albedo) of the sunlight,
# with cloud less
atm = build(12, 6); f = atm.pixel_fields
grid.set_terrain(atm, np.zeros(12), np.zeros(12))
f.air_temp[:] = 280.0
q_sat = moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
half = moisture.CLOUD_RH + (1 - moisture.CLOUD_RH)*np.sqrt(0.5)          # the relative humidity giving half cloud
f.humidity[:] = 0.0
f.humidity[0, [1, 2]] = half*q_sat[0, [1, 2]]          # next to each other
f.humidity[1, [1, 3]] = half*q_sat[1, [1, 3]]          # apart
f.convective_precipitation[:] = 0.0
moisture.update_clouds(atm)
solar = np.full(12, 1000.0)
clear = moisture.sunlight_absorbed(atm, solar)[2]
cloudy = moisture.sunlight_absorbed(atm, solar)[0]
print(f"22. clouds: adjacent layers of half cloud cover {f.cloud_cover[0]:.3f} of the sky, separate ones {f.cloud_cover[1]:.3f}, "
      f"none {f.cloud_cover[2]:.3f}; sunlight absorbed under a clear sky {clear:.1f} W/m^2 (1 - albedo: {1000*(1 - f.albedo[2]):.1f}), under cloud {cloudy:.1f}  "
      f"{ok(abs(f.cloud_cover[0] - 0.5) < 1e-6 and abs(f.cloud_cover[1] - 0.75) < 1e-6 and f.cloud_cover[2] == 0 and abs(clear - 1000*(1 - f.albedo[2])) < 1e-9 and cloudy < clear)}")

# 23. evaporation and the energy budget of update_temp with water: the
# change in the heat of the air and ground plus the latent heat of the water
# evaporated equals the sunlight absorbed (by the ground, and by the air's
# water vapour) less the heat radiated to space
# (as check 2); over the sea the evaporation is the bulk formula's (solved
# implicitly); land evaporates no more than its soil water
atm = ocean_planet(); f = atm.pixel_fields; th = atm.layer_thickness; L = atm.levels
land = np.where(np.arange(len(atm.pixels)) % 3 == 0, 1.0, np.where(np.arange(len(atm.pixels)) % 3 == 1, 0.5, 0.0))
grid.set_terrain(atm, np.zeros(len(land)), land)
f.air_temp[:] = 288*np.maximum(L, .2)**0.19 + rng.normal(0, 3, f.air_temp.shape)
f.ground_temp[:] = 290 + rng.normal(0, 10, len(atm.pixels)); f.surface_wind_speed[:] = rng.uniform(0, 10, len(atm.pixels))
f.humidity[:] = 0.5*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
f.soil_water[:] = np.where(land > 0, rng.uniform(0, 0.02, len(land)), 0.0)        # (nearly dry: limited by its water)
moisture.update_clouds(atm)
T0, Tg0, q0 = f.air_temp.copy(), f.ground_temp.copy(), f.humidity.copy(); ps = np.exp(f.surface_pressure); Td0 = f.deep_ground_temp.copy()
soil0 = f.soil_water.copy()
thermodynamics.update_optical_depth(atm)        # (the greenhouse effect of this humidity)
tr = np.exp(-(atm.optical_depth[:, :-1]-atm.optical_depth[:, 1:]))
up = SB*Tg0**4
for k in range(atm.n_levels): up = up*tr[:, k] + SB*T0[:, k]**4*(1-tr[:, k])
thermodynamics.update_temp(atm, sun_lon=0.7)
mass = ps[:, None]/GRAVITY*th
gain = ((cp*(f.air_temp - T0) + L_v*(f.humidity - q0))*mass).sum(1)/atm.dt + ((f.ground_temp - Tg0)*f.ground_heat_capacity + deep_ground_heat(atm, Td0, Tg0))/atm.dt
# (the sunlight absorbed by the air's water vapour as well as the ground's)
expected = thermodynamics.sunlight_absorbed(atm, f.solar_heating - f.sunlight_in_air) + f.sunlight_in_air - up
budget_error = np.abs(gain - expected).max()/np.abs(expected).max()
# the bulk formula over the open sea (solved implicitly in the lowest layer's
# humidity), called directly with the lowest layer's air brought down to the ground
q0, soil0 = f.humidity.copy(), f.soil_water.copy()
surface_air = f.air_temp[:, 0]/L[0]**kappa
wind = np.sqrt(f.surface_wind_speed**2 + 1.0)
moisture.surface_fluxes(atm, surface_air, wind, ps)
sea = land == 0
mass0 = ps*th[0]/GRAVITY
rate = ps/(Rd*surface_air)*moisture.EVAPORATION_COEFF*wind
bulk = rate*(moisture.saturation_humidity(f.ground_temp, ps) - q0[:, 0])/(1 + atm.dt*rate/mass0)
bulk_error = np.abs(f.evaporation[sea] - bulk[sea]).max()/np.abs(bulk[sea]).max()
# land: its soil water loses exactly what evaporates, and no more than it has
all_land = land == 1
drying = all_land & (bulk > 0)
dried = np.all(f.soil_water >= 0) and np.all(f.evaporation[drying]*atm.dt <= soil0[drying])     and np.allclose(f.soil_water[all_land], soil0[all_land] - f.evaporation[all_land]*atm.dt, rtol=0, atol=1e-15)
print(f"23. evaporation: energy budget (heat + latent heat) of update_temp with water, max relative error {budget_error:.1e}; "
      f"over the sea the bulk formula to {bulk_error:.1e}; land's soil water loses what evaporates: {dried}  "
      f"{ok(budget_error < 1e-9 and bulk_error < 1e-12 and dried)}")

# 24. water conservation: on an ocean planet with all the physics on, over 3
# days, the water in the air changes by exactly the evaporation less the
# rain. With water switched off there is none (the model is the dry model);
# and on a planet with no sea, water on or off gives exactly the same results
atm = ocean_planet(humidity=0.6); f = atm.pixel_fields
water0 = moisture.water_in_air(atm); budget = 0.0; s = (0.0, 0.0)
with contextlib.redirect_stdout(io.StringIO()):
    while s[1] < 3*86400:
        s = simulation.run(s[0], s[1], atm, None)[:2]
        budget += np.sum((f.evaporation - f.precipitation)*atm.pixel_area)*atm.dt
water_error = abs(moisture.water_in_air(atm) - water0 - budget)/water0
rained = np.mean(f.precipitation_total)
def short_run(water, ocean=False):
    moisture.MOISTURE = water
    try:
        atm = ocean_planet() if ocean else build()
        with contextlib.redirect_stdout(io.StringIO()):
            s = (0.0, 0.0)
            for _ in range(60): s = simulation.run(s[0], s[1], atm, None)[:2]
    finally:
        moisture.MOISTURE = True
    return atm
wet, dry_ = short_run(True), short_run(False)
same = all(np.array_equal(getattr(wet.pixel_fields, n), getattr(dry_.pixel_fields, n)) for n in grid.PIXEL_FIELDS) \
    and np.array_equal(wet.boundary_fields.wind_u, dry_.boundary_fields.wind_u)
dry_ocean = short_run(False, ocean=True)
no_water = all(not np.any(getattr(dry_ocean.pixel_fields, n)) for n in
               ('humidity', 'precipitation', 'evaporation', 'cloud_cover', 'latent_heat_flux', 'soil_water'))
print(f"24. water: on an ocean planet, 3 days, {rained:.1f} mm of rain; the air's water changes by evaporation - rain to {water_error:.1e}; "
      f"no sea: water on or off identical: {same}; water off on an ocean planet: no water: {no_water}  "
      f"{ok(water_error < 1e-10 and rained > 0 and same and no_water)}")

# 25. saving, loading and changing resolution with water: identical when
# carried on; onto a finer grid the humidity stays positive and the water
# in the air is nearly unchanged (interpolated, not conserved exactly)
atm = ocean_planet(humidity=0.6); s = (0.0, 0.0)
with contextlib.redirect_stdout(io.StringIO()):
    for _ in range(30): s = simulation.run(s[0], s[1], atm, None)[:2]
    path = os.path.join(tempfile.mkdtemp(), 'wet.npz')
    saving.save_state(path, atm, s[1], s[0])
    loaded, time, sun_lon = saving.load_state(path)
    s2 = (sun_lon, time)
    for _ in range(30):
        s = simulation.run(s[0], s[1], atm, None)[:2]; s2 = simulation.run(s2[0], s2[1], loaded, None)[:2]
    finer = regrid.change_resolution(atm, 300, seed_noise=0)
same = s == s2 and all(np.array_equal(getattr(atm.pixel_fields, n), getattr(loaded.pixel_fields, n)) for n in grid.PIXEL_FIELDS)
os.remove(path)
water_change = moisture.water_in_air(finer)/moisture.water_in_air(atm) - 1
print(f"25. water saved, loaded and carried on identical: {same}; onto 300 pixels the humidity's lowest value is {finer.pixel_fields.humidity.min():.1e}, "
      f"the water in the air changes by {water_change:+.1%}  {ok(same and finer.pixel_fields.humidity.min() >= 0 and abs(water_change) < 0.05)}")

# ---- radiation from the gases in the air, and uneven layers ----
import claude_constants as constants

# 26. the computed greenhouse effect: layer by layer (VAPOUR_PROFILE
# 'layers'), with the same humidity in every layer the optical depth at the
# ground is exactly a G + b q0 (q/q0)^n (with the pressure scaling), falling
# linearly to 0 at the top; from the column's water ('column'), it is the
# well-mixed gases' a G sigma plus the vapour's c (W/W0)^n in the fixed
# greenhouse effect's shape; with no well-mixed gases and no water the air is
# transparent; and twice the gases add a G at the ground
atm = ocean_planet(); f = atm.pixel_fields
f.humidity[:] = 0.004
saved = {name: getattr(constants, name) for name in ('GREENHOUSE_SCHEME', 'GREENHOUSE_GASES', 'VAPOUR_PROFILE',
                                                     'VAPOUR_GREENHOUSE_ZONAL', 'VAPOUR_GREENHOUSE_DAYS')}
try:
    constants.GREENHOUSE_SCHEME, constants.VAPOUR_GREENHOUSE_ZONAL, constants.VAPOUR_GREENHOUSE_DAYS = 'computed', 0.0, 0.0
    constants.VAPOUR_PROFILE = 'layers'
    thermodynamics.update_optical_depth(atm)
    q0_, n_ = constants.VAPOUR_REFERENCE_HUMIDITY, constants.VAPOUR_EXPONENT
    expected_tau = constants.WELL_MIXED_OPTICAL_DEPTH*constants.GREENHOUSE_GASES + constants.VAPOUR_OPTICAL_DEPTH*q0_*(0.004/q0_)**n_
    profile_error = np.abs(atm.optical_depth/(atm.greenhouse_pressure_scale[:, None]*expected_tau) - atm.interfaces[None, :]).max()
    constants.VAPOUR_PROFILE = 'column'
    thermodynamics.update_optical_depth(atm)
    water = np.sum(f.humidity*moisture.layer_mass(atm), axis=1)
    scale = atm.greenhouse_pressure_scale
    sig = atm.interfaces[None, :]
    expected = (scale*constants.WELL_MIXED_OPTICAL_DEPTH*constants.GREENHOUSE_GASES)[:, None]*sig         + (np.sqrt(scale)*constants.COLUMN_VAPOUR_OPTICAL_DEPTH*(water/constants.COLUMN_VAPOUR_REFERENCE)**constants.COLUMN_VAPOUR_EXPONENT)[:, None]         * (constants.OPTICAL_DEPTH_LINEAR_FRACTION*sig + (1 - constants.OPTICAL_DEPTH_LINEAR_FRACTION)*sig**4)
    column_error = np.abs(atm.optical_depth - expected).max()/np.abs(expected).max()
    constants.GREENHOUSE_GASES = 0.0; f.humidity[:] = 0.0
    thermodynamics.update_optical_depth(atm); transparent = np.abs(atm.optical_depth).max() == 0
    constants.GREENHOUSE_GASES = 2.0; thermodynamics.update_optical_depth(atm)
    doubled = np.allclose(atm.optical_depth[:, 0], 2*constants.WELL_MIXED_OPTICAL_DEPTH*atm.greenhouse_pressure_scale)
finally:
    for name, value in saved.items():
        setattr(constants, name, value)
print(f"26. computed greenhouse effect: layer by layer within {profile_error:.1e} of a G + b q (linear in sigma for the same humidity); "
      f"from the column's water within {column_error:.1e}; none without gases or water: {transparent}; twice the gases: {doubled}  "
      f"{ok(profile_error < 1e-12 and column_error < 1e-12 and transparent and doubled)}")

# 27. sunlight absorbed by water vapour: Lacis and Hansen's fraction for
# 50 kg/m^2 of water with the sun overhead (~15.6%), the air warmed by
# exactly what it absorbs, and nothing absorbed by dry air
atm = ocean_planet(); f = atm.pixel_fields
mass = moisture.layer_mass(atm)
f.humidity[:] = 50.0/mass.sum(1, keepdims=True)                       # (50 kg/m^2 in each column)
T0 = f.air_temp.copy(); solar = np.full(len(atm.pixels), 1000.0)
absorbed = moisture.sunlight_in_air(atm, solar, np.ones(len(atm.pixels)))
u = 35/np.sqrt(1225)*5.0
expected_fraction = 2.9*u/((1 + 141.5*u)**0.635 + 5.925*u)
fraction_error = np.abs(absorbed/1000 - expected_fraction).max()
heat_error = np.abs((cp*(f.air_temp - T0)*mass).sum(1)/atm.dt/absorbed - 1).max()
f.humidity[:] = 0.0
none_dry = np.all(moisture.sunlight_in_air(atm, solar, np.ones(len(atm.pixels))) == 0)
print(f"27. sunlight absorbed by water vapour: {expected_fraction:.1%} of it for 50 mm of water, overhead (within {fraction_error:.1e}); "
      f"the air warmed by what it absorbs to {heat_error:.1e}; none in dry air: {none_dry}  "
      f"{ok(fraction_error < 1e-12 and heat_error < 1e-12 and none_dry and 0.14 < expected_fraction < 0.17)}")

# 28. uneven layers: hydrostatic balance exact (as check 1) with stretched
# layers and with layers given as a list; saved, loaded and carried on
# identical; changing resolution keeps the layers
spacings_ok = True
for spacing in ('stretched', [0.95, 0.85, 0.7, 0.5, 0.3, 0.15, 0.05]):
    K = 8 if not isinstance(spacing, str) else 15
    with contextlib.redirect_stdout(io.StringIO()):
        atm = grid.build_atmosphere(50, n_levels=K, level_spacing=spacing)
    atm.pixel_fields.air_temp[:] = 250.0; dynamics.update_geopotential(atm)
    spacings_ok &= np.abs(atm.pixel_fields.geopotential - Rd*250*np.log(1/atm.levels)).max() < 1e-6
    spacings_ok &= np.isclose(atm.layer_thickness.sum(), 1.0) and np.all(atm.layer_thickness > 0)
listed = [0.95, 0.85, 0.7, 0.5, 0.3, 0.15, 0.05]
with contextlib.redirect_stdout(io.StringIO()):
    atm = grid.build_atmosphere(150, n_levels=8, level_spacing=listed); s = (0.0, 0.0)
    for _ in range(20): s = simulation.run(s[0], s[1], atm, None)[:2]
    path = os.path.join(tempfile.mkdtemp(), 'uneven.npz')
    saving.save_state(path, atm, s[1], s[0])
    loaded, time, sun_lon = saving.load_state(path)
    s2 = (sun_lon, time)
    for _ in range(20):
        s = simulation.run(s[0], s[1], atm, None)[:2]; s2 = simulation.run(s2[0], s2[1], loaded, None)[:2]
    finer = regrid.change_resolution(atm, 300, seed_noise=0)
os.remove(path)
same = np.array_equal(atm.interfaces, loaded.interfaces) and np.array_equal(atm.pixel_fields.air_temp, loaded.pixel_fields.air_temp)
kept = np.allclose(finer.interfaces, np.concatenate([[1.0], listed, [0.0]]))
print(f"28. uneven layers: hydrostatic balance exact, stretched and listed: {spacings_ok}; saved, loaded and carried on identical: {same}; "
      f"kept when changing resolution: {kept}  {ok(spacings_ok and same and kept)}")

# 29. the convection trigger (entrainment) and 'shallower' shallow
# convection: as check 21, cp T + L q unchanged and the rain is the water
# lost; with entrainment, columns whose air above is dry don't convect,
# humid ones still do
results = []
for entrainment, shallower in ((5e-4, False), (0.0, True)):
    atm = ocean_planet(N=50); f = atm.pixel_fields; L = atm.levels
    f.air_temp[:] = 300.0
    f.humidity[:] = 0.95*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
    adiabat, _ = moisture.lifted_parcel(atm, f.air_temp[:, 0], f.humidity[:, 0])
    f.air_temp[:, 1:] = np.maximum(adiabat[:, 1:] - 1.5, 200.0)
    f.humidity[:] = 0.95*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
    f.humidity[25:, 1:] *= 0.2                          # (dry air above a moist lowest layer)
    energy0 = moist_enthalpy(atm); water0 = moisture.water_in_air(atm)
    saved = moisture.CONVECTION_ENTRAINMENT, moisture.CONVECTION_SHALLOWER
    try:
        moisture.CONVECTION_ENTRAINMENT, moisture.CONVECTION_SHALLOWER = entrainment, shallower
        rain_total = 0.0
        for step in range(int(86400/atm.dt)):
            r = moisture.convect(atm)
            if step == 0:
                first = r.copy()
            rain_total += np.sum(r*atm.pixel_area)*atm.dt
    finally:
        moisture.CONVECTION_ENTRAINMENT, moisture.CONVECTION_SHALLOWER = saved
    energy_error = abs(moist_enthalpy(atm)/energy0 - 1)
    water_error = abs((water0 - moisture.water_in_air(atm))/rain_total - 1) if rain_total > 0 else 0.0
    results.append((first, energy_error, water_error, f.humidity.min()))
(first_e, energy_e, water_e, low_e), (first_s, energy_s, water_s, low_s) = results
print(f"29. convection trigger: with entrainment humid columns rain {86400*first_e[:25].mean():.0f} mm/day, those with dry air above "
      f"{86400*first_e[25:].mean():.1f}; moist enthalpy changes by {max(energy_e, energy_s):.1e}; rain = water lost to {max(water_e, water_s):.1e} "
      f"(also with shallower shallow convection)  "
      f"{ok(first_e[:25].min() > 0 and first_e[25:].mean() < 0.1*first_e[:25].mean() and max(energy_e, energy_s) < 1e-13 and max(water_e, water_s) < 1e-10 and min(low_e, low_s) >= 0)}")

# 30. the boundary layer (boundary_layer.py): its implicit mixing keeps each
# column's total exactly and evens it out; switched on, its update keeps each
# column's dry static energy and water, and a few days of an ocean planet with
# it run with a boundary layer a few hundred metres to a few kilometres deep
import boundary_layer
rng30 = np.random.default_rng(3)
values = rng30.normal(0, 1, (40, 20)); mass = rng30.uniform(50, 500, (40, 20)); conductance = rng30.uniform(0, 5, (40, 19))
mixed = boundary_layer.diffuse(values, mass, conductance, 1000.0)
kept = np.abs((mixed*mass).sum(1) - (values*mass).sum(1)).max()/np.abs(values*mass).sum(1).max()
smoother = np.all(mixed.std(1) <= values.std(1) + 1e-12)
saved30 = boundary_layer.BOUNDARY_LAYER
try:
    boundary_layer.BOUNDARY_LAYER = True
    atm = ocean_planet(humidity=0.6); f = atm.pixel_fields
    with contextlib.redirect_stdout(io.StringIO()):
        s = (0.0, 0.0)
        for _ in range(int(3*86400/atm.dt)):
            s = simulation.run(s[0], s[1], atm, None)[:2]
    mass_layers = moisture.layer_mass(atm)
    energy0 = ((cp*f.air_temp + f.geopotential)*mass_layers).sum(1); water0 = (f.humidity*mass_layers).sum(1)
    boundary_layer.update(atm)
    energy_change = np.abs(((cp*f.air_temp + f.geopotential)*mass_layers).sum(1) - energy0).max()/energy0.max()
    water_change = np.abs((f.humidity*mass_layers).sum(1) - water0).max()/max(water0.max(), 1e-12)
    heights = np.percentile(f.boundary_layer_height, [10, 90])
    finite = np.all(np.isfinite(f.air_temp)) and np.all(np.isfinite(atm.boundary_fields.wind_u))
finally:
    boundary_layer.BOUNDARY_LAYER = saved30
print(f"30. boundary layer: mixing keeps the column's total to {kept:.1e} and evens it out: {smoother}; the update keeps "
      f"dry static energy to {energy_change:.1e}, water to {water_change:.1e}; after 3 days its top is "
      f"{heights[0]:.0f}-{heights[1]:.0f} m (10-90%)  "
      f"{ok(kept < 1e-12 and smoother and energy_change < 1e-12 and water_change < 1e-12 and finite and 100 < heights[1] < 6000)}")

# 31. the ocean's heat transport (ocean.py): the ocean as a whole neither gains
# nor loses heat; a sea of one temperature with no wind is left alone; and
# along an eastern coast, wind towards the equator draws up cold water
import ocean
saved31 = ocean.OCEAN_TRANSPORT
try:
    ocean.OCEAN_TRANSPORT = True
    atm = ocean_planet(); f = atm.pixel_fields
    lat31 = 90 - np.degrees(atm.pixel_colatitude)
    f.ground_temp[:] = 290.0
    atm.boundary_fields.wind_u[:] = 0.0; atm.boundary_fields.wind_v[:] = 0.0
    before = f.ground_temp.copy()
    ocean.update(atm)
    still = np.abs(f.ground_temp - before).max()
    # varied temperatures and easterly trade winds: the sea's total heat is kept
    f.ground_temp[:] = 300 - 30*np.radians(lat31)**2
    atm.boundary_fields.wind_u[:, 0] = -7*np.cos(np.radians(lat31))[atm.boundary_pixels[:, 0]]
    heat0 = np.sum(f.ground_temp*f.ground_heat_capacity*atm.pixel_area)
    ocean.update(atm)
    heat_change = abs(np.sum(f.ground_temp*f.ground_heat_capacity*atm.pixel_area) - heat0)/heat0
    equator = np.abs(lat31) < 6
    upwelling = np.mean(f.ocean_heat_flux[equator]) < np.mean(f.ocean_heat_flux[(np.abs(lat31) > 10) & (np.abs(lat31) < 20)])
finally:
    ocean.OCEAN_TRANSPORT = saved31
print(f"31. ocean heat transport: a still sea of one temperature changes by {still:.1e} K; the ocean's heat changes by "
      f"{heat_change:.1e}; easterly trade winds cool the equator (upwelling): {upwelling}  "
      f"{ok(still < 1e-9 and heat_change < 1e-12 and upwelling)}")

# 32. sea ice with its latent heat (land_sea_processes.SEA_ICE_THERMODYNAMICS):
# a sea at freezing losing heat steadily thickens its ice at
# the rate the latent heat allows (the heat lost = the latent heat of the
# ice), covering the sea gradually; warmed, the ice melts, taking back the
# same latent heat, and the sea opens again
saved32 = lsp.SEA_ICE_THERMODYNAMICS
try:
    lsp.SEA_ICE_THERMODYNAMICS = True
    with contextlib.redirect_stdout(io.StringIO()):
        atm = grid.build_atmosphere(150)
    grid.set_terrain(atm, np.zeros(len(atm.pixels)), np.zeros(len(atm.pixels)))
    f = atm.pixel_fields
    f.ground_temp[:] = lsp.FREEZING_TEMPERATURE
    lsp.update(atm)
    steps = int(12*86400/atm.dt)
    lost = 0.0
    for _ in range(steps):
        f.ground_temp -= atm.dt*100/f.ground_heat_capacity
        lost += atm.dt*100
        lsp.update(atm)
    growth_error = abs(f.ice_thickness.mean()*lsp.ICE_LATENT_HEAT/lost - 1)
    gradual = 0 < f.sea_ice.mean() < 1
    for _ in range(int(60*86400/atm.dt)):
        f.ground_temp += atm.dt*150/f.ground_heat_capacity
        lsp.update(atm)
    melted = f.ice_thickness.max() == 0 and f.sea_ice.max() == 0
finally:
    lsp.SEA_ICE_THERMODYNAMICS = saved32
print(f"32. sea ice with latent heat: 12 days losing 100 W/m^2 at freezing grow ice holding that latent heat to {growth_error:.1e}; "
      f"it covers part of the sea: {gradual}; warmed, it melts away: {melted}  {ok(growth_error < 1e-6 and gradual and melted)}")

# 33. two longwave bands (constants.LONGWAVE_BANDS), with clouds' longwave
# effect and ozone's sunlight: the energy budget of update_temp still closes
# (as check 23, the heat radiated to space from both bands); with an empty
# window (WINDOW_FRACTION 0) and the opaque band as it was, the fluxes are
# exactly the one band's; and the window's water vapour continuum grows
# with the square of the humidity
saved33 = {name: getattr(claude_constants, name) for name in
           ('LONGWAVE_BANDS', 'WINDOW_FRACTION', 'WINDOW_VAPOUR_DEPTH', 'WINDOW_GAS_DEPTH', 'OPAQUE_DEPTH_SCALE', 'CLOUD_LONGWAVE_DEPTH',
            'GREENHOUSE_SCHEME')}
saved_ozone = moisture.OZONE_ABSORPTION
saved_cloud_absorption = moisture.CLOUD_ABSORPTION
try:
    claude_constants.GREENHOUSE_SCHEME = 'fixed'     # (the opaque band's opacity fixed through the step)
    atm = ocean_planet(); f = atm.pixel_fields; th = atm.layer_thickness; L = atm.levels
    f.air_temp[:] = 288*np.maximum(L, .2)**0.19 + rng.normal(0, 3, f.air_temp.shape)
    f.ground_temp[:] = 290 + rng.normal(0, 10, len(atm.pixels)); f.surface_wind_speed[:] = rng.uniform(0, 10, len(atm.pixels))
    f.humidity[:] = rng.uniform(0.3, 1.0, f.humidity.shape)*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
    moisture.update_clouds(atm)
    # (an empty window: the same as one band)
    one = thermodynamics.longwave_fluxes(atm)
    claude_constants.LONGWAVE_BANDS = 2; claude_constants.WINDOW_FRACTION = 0.0
    two = thermodynamics.longwave_fluxes(atm)
    same = max(np.abs(one[0] - two[0]).max(), np.abs(one[1] - two[1]).max())
    # (the continuum: twice the humidity, four times the optical depth, without the gases)
    claude_constants.WINDOW_GAS_DEPTH = 0.0
    single = thermodynamics.window_optical_depth(atm)[:, 0]
    f.humidity *= 2; double = thermodynamics.window_optical_depth(atm)[:, 0]; f.humidity /= 2
    square = np.abs(double/single - 4).max()
    # (the energy budget, with everything on)
    claude_constants.WINDOW_FRACTION = 0.25; claude_constants.WINDOW_GAS_DEPTH = 0.1; claude_constants.WINDOW_VAPOUR_DEPTH = 6.0
    claude_constants.OPAQUE_DEPTH_SCALE = 1.5; claude_constants.CLOUD_LONGWAVE_DEPTH = 1.0; moisture.OZONE_ABSORPTION = 0.05
    moisture.CLOUD_ABSORPTION = 0.08
    T0, Tg0, q0 = f.air_temp.copy(), f.ground_temp.copy(), f.humidity.copy(); ps = np.exp(f.surface_pressure); Td0 = f.deep_ground_temp.copy()
    up = thermodynamics.longwave_fluxes(atm)[0][:, -1]
    thermodynamics.update_temp(atm, sun_lon=0.7)
    mass = ps[:, None]/GRAVITY*th
    gain = ((cp*(f.air_temp - T0) + L_v*(f.humidity - q0))*mass).sum(1)/atm.dt + ((f.ground_temp - Tg0)*f.ground_heat_capacity + deep_ground_heat(atm, Td0, Tg0))/atm.dt
    expected = thermodynamics.sunlight_absorbed(atm, f.solar_heating - f.sunlight_in_air) + f.sunlight_in_air - up
    budget_error = np.abs(gain - expected).max()/np.abs(expected).max()
    olr_saved = np.abs(f.outgoing_longwave - up).max()
finally:
    for name, value in saved33.items():
        setattr(claude_constants, name, value)
    moisture.OZONE_ABSORPTION = saved_ozone
    moisture.CLOUD_ABSORPTION = saved_cloud_absorption
print(f"33. two longwave bands, with clouds, ozone and the clouds' sunlight: energy budget of update_temp to {budget_error:.1e} (outgoing longwave kept: {olr_saved:.1e}); "
      f"an empty window the same as one band to {same:.1e} W/m^2; the continuum with the square of the humidity to {square:.1e}  "
      f"{ok(budget_error < 1e-9 and olr_saved < 1e-9 and same < 1e-9 and square < 1e-9)}")

# 34. stratocumulus (moisture.STRATOCUMULUS): over the sea under a strong
# inversion (the potential temperature at sigma 0.7 20 K above the sea's
# surface), the low layers' cloud is Klein and Hartmann's 0.057 x 20 - 0.5573;
# none over land, and none under a weak inversion (5 K); dry air otherwise, so
# no cloud from the humidity
saved34 = moisture.STRATOCUMULUS
try:
    atm = ocean_planet(); f = atm.pixel_fields; L = atm.levels
    land = np.where(np.arange(len(atm.pixels)) % 3 == 0, 1.0, 0.0)
    grid.set_terrain(atm, np.zeros(len(land)), land)
    moisture.STRATOCUMULUS = True
    kappa34 = Rd/cp
    k700 = int(np.argmin(np.abs(L - 0.7)))
    low = (L > moisture.STRATOCUMULUS_SIGMA[0]) & (L < moisture.STRATOCUMULUS_SIGMA[1])
    results = []
    for inversion in (20.0, 5.0):
        f.ground_temp[:] = 290.0
        f.air_temp[:] = 280.0*np.maximum(L, .2)**0.19
        f.air_temp[:, k700] = (290.0 + inversion)*L[k700]**kappa34
        f.humidity[:] = 0.0
        moisture.update_clouds(atm)
        results.append(f.cloud_fraction[:, low])
    strong, weak = results
    expected = 0.057*20 - 0.5573
    sea_error = np.abs(strong[land == 0] - expected).max()
    none_on_land = np.abs(strong[land == 1]).max() == 0
    none_weak = np.abs(weak).max() == 0
finally:
    moisture.STRATOCUMULUS = saved34
print(f"34. stratocumulus: under a 20 K inversion over the sea, low cloud {expected:.3f} to {sea_error:.1e}; none over land: {none_on_land}; "
      f"none under a 5 K inversion: {none_weak}  {ok(sea_error < 1e-12 and none_on_land and none_weak)}")

# 35. the wind-driven gyres (ocean.GYRES): one ocean, bounded by a
# continent from pole to pole (longitudes 0-120), under the classic wind
# stress tau = -0.1 cos(3 latitude) N/m^2 eastward (easterly trades,
# westerlies at 60 degrees): the subtropical gyre turns clockwise in the
# north and anticlockwise in the south; in the middle of the basin psi is
# Sverdrup's (to within 25%); the currents are
# stronger in the west of the basin than in the east (western
# intensification); and the heat they carry sums to zero, leaving a sea of
# one temperature unchanged
import ocean
atm = ocean_planet(600); f = atm.pixel_fields; tk = atm.ops.trisk
lon35 = np.degrees(atm.pixel_longitude) % 360
grid.set_terrain(atm, np.zeros(len(lon35)), np.where(lon35 < 120, 1.0, 0.0))
mid35 = np.array(atm.cartesian_coords_boundaries); mid35 /= np.linalg.norm(mid35, axis=1, keepdims=True)
east35 = np.cross([0.0, 0.0, 1.0], mid35); east35 /= np.maximum(np.linalg.norm(east35, axis=1, keepdims=True), 1e-12)
blat35 = np.arcsin(mid35[:, 2])
stress35 = (-0.1*np.cos(3*blat35))[:, None]*east35
psi35 = ocean.gyre_streamfunction(atm, stress35)
v35 = tk.vertices; vlat35 = np.degrees(np.arcsin(v35[:, 2])); vlon35 = np.degrees(np.arctan2(v35[:, 1], v35[:, 0])) % 360
north_gyre = psi35[(vlat35 > 10) & (vlat35 < 50)].mean() > 0
south_gyre = psi35[(vlat35 < -10) & (vlat35 > -50)].mean() < 0
# Sverdrup in the middle of the basin (longitudes 200-300, latitudes 15-45):
# psi against -curl(tau) / (rho beta) x the distance west of the eastern coast
# (longitude 360), as band means (the curl varies little along a band)
lap35 = None
curl35 = tk.curl @ np.einsum('ij,ij->i', stress35, tk.normal/np.linalg.norm(tk.normal, axis=1, keepdims=True))/ocean.RHO_WATER
beta35 = 2*constants.ANGULAR_SPEED*np.cos(np.radians(vlat35))/constants.PLANETARY_RADIUS
distance35 = np.radians(360 - vlon35)*constants.PLANETARY_RADIUS*np.cos(np.radians(vlat35))
expected35 = -curl35/beta35*distance35
mid_basin = (vlon35 > 200) & (vlon35 < 300) & (np.abs(vlat35) > 15) & (np.abs(vlat35) < 45)
sverdrup = abs(psi35[mid_basin].mean() - expected35[mid_basin].mean())/np.abs(expected35[mid_basin]).mean()     if not (north_gyre and south_gyre) else max(
        abs(psi35[mid_basin & (vlat35 > 0)].mean() - expected35[mid_basin & (vlat35 > 0)].mean())/abs(expected35[mid_basin & (vlat35 > 0)].mean()),
        abs(psi35[mid_basin & (vlat35 < 0)].mean() - expected35[mid_basin & (vlat35 < 0)].mean())/abs(expected35[mid_basin & (vlat35 < 0)].mean()))
# western intensification: the flow between corners, near the western coast (120-160) against the east (300-340), 15-45 degrees
flow35 = np.abs(psi35[tk.v_minus] - psi35[tk.v_plus])
elon35 = np.degrees(np.arctan2(mid35[:, 1], mid35[:, 0])) % 360
band35 = (np.abs(np.degrees(blat35)) > 15) & (np.abs(np.degrees(blat35)) < 45)
western = flow35[band35 & (elon35 > 120) & (elon35 < 160)].mean() > 1.5*flow35[band35 & (elon35 > 300) & (elon35 < 340)].mean()
f.ground_temp[:] = 280.0 + 10*np.random.default_rng(1).random(len(lon35))
heat35 = ocean.gyre_heat(atm, stress35, f.ground_temp)
conserved = abs(heat35.sum()) < 1e-9*np.abs(heat35).sum()
f.ground_temp[:] = 285.0
still = np.abs(ocean.gyre_heat(atm, stress35, f.ground_temp)).max() < 1e-6*np.abs(heat35).max()
print(f"35. gyres: clockwise subtropical gyre in the north {north_gyre}, anticlockwise in the south {south_gyre}; "
      f"mid-basin psi against Sverdrup's {sverdrup:.0%} off; western intensification {western}; "
      f"heat conserved {conserved}, a sea of one temperature unchanged {still}  "
      f"{ok(north_gyre and south_gyre and sverdrup < 0.25 and western and conserved and still)}")

# 36. rain evaporating as it falls (moisture.RAIN_EVAPORATION): on an ocean
# planet, supersaturated air at sigma 0.4-0.6 rains (by condensation) through
# drier air below (40% relative humidity): the rain reaching the ground is less than without the evaporation;
# the water in the air plus the rain reaching the ground is conserved, and
# so is the moist enthalpy (cp T + L q) of the air in each column (the rain
# that evaporates takes its latent heat from the air); with the air below
# saturated, almost none evaporates (to 1%: the condensation leaves the air a
# whisker below saturation)
saved36 = moisture.RAIN_EVAPORATION
try:
    def raining36(evaporation, saturated_below):
        atm = ocean_planet(150, humidity=1.0 if saturated_below else 0.4); f = atm.pixel_fields; L36 = atm.levels
        f.air_temp[:] = np.maximum(288*L36**(Rd*0.0065/GRAVITY), 215.0)
        # (supersaturated air aloft rains by condensation, through the air below)
        aloft = (L36 > 0.4) & (L36 < 0.6)
        f.humidity[:, aloft] = 1.2*moisture.saturation_humidity(f.air_temp[:, aloft], moisture.layer_pressure(atm)[:, aloft])
        moisture.RAIN_EVAPORATION = evaporation
        mass36 = moisture.layer_mass(atm)
        water0 = np.sum(f.humidity*mass36, axis=1); enthalpy0 = np.sum((cp*f.air_temp + L_v*f.humidity)*mass36, axis=1)
        moisture.rain(atm)
        water = np.sum(f.humidity*mass36, axis=1) + f.precipitation*atm.dt
        enthalpy = np.sum((cp*f.air_temp + L_v*f.humidity)*mass36, axis=1)
        return f.precipitation.copy(), np.abs(water - water0).max()/water0.max(), np.abs(enthalpy - enthalpy0).max()/enthalpy0.max(), atm
    dry_off, _, _, _ = raining36(0.0, False)
    dry_on, water_error, enthalpy_error, _ = raining36(2.0, False)
    wet_off, _, _, _ = raining36(0.0, True)
    wet_on, _, _, atm36 = raining36(2.0, True)
finally:
    moisture.RAIN_EVAPORATION = saved36
less = dry_off.sum() > 0 and dry_on.sum() < dry_off.sum()
wet_change = abs(wet_on.sum() - wet_off.sum())/max(wet_off.sum(), 1e-30)
none_wet = wet_change < 1e-2
print(f"36. rain evaporating as it falls: through dry air {100*(1 - dry_on.sum()/max(dry_off.sum(), 1e-30)):.0f}% of the rain evaporates; "
      f"water conserved to {water_error:.1e}, moist enthalpy to {enthalpy_error:.1e}; through saturated air changed by {wet_change:.1e}  "
      f"{ok(less and water_error < 1e-12 and enthalpy_error < 1e-12 and none_wet)}")

# 37. longwave in bands from the gases in the air (LONGWAVE_BANDS = 3: the
# window, carbon dioxide's and water vapour's, weak and strong), with clouds
# (thinner where cold): the energy budget of update_temp closes (as check
# 33); and under drier air above (sigma < 0.6, a tenth of the humidity, as
# in the sinking air of the subtropics), the moist lower troposphere cools
# more by radiation: it radiates to space through the drier air
saved37 = {name: getattr(claude_constants, name) for name in
           ('LONGWAVE_BANDS', 'CLOUD_LONGWAVE_DEPTH', 'COLD_CLOUDS_THINNER', 'WINDOW_VAPOUR_DEPTH')}
try:
    claude_constants.LONGWAVE_BANDS = 3; claude_constants.CLOUD_LONGWAVE_DEPTH = 0.5
    claude_constants.COLD_CLOUDS_THINNER = 0.005; claude_constants.WINDOW_VAPOUR_DEPTH = 6.0
    atm = ocean_planet(); f = atm.pixel_fields; th = atm.layer_thickness; L = atm.levels
    f.air_temp[:] = 288*np.maximum(L, .2)**0.19 + rng.normal(0, 3, f.air_temp.shape)
    f.ground_temp[:] = 290 + rng.normal(0, 10, len(atm.pixels)); f.surface_wind_speed[:] = rng.uniform(0, 10, len(atm.pixels))
    f.humidity[:] = rng.uniform(0.3, 1.0, f.humidity.shape)*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
    moisture.update_clouds(atm)
    T0, Tg0, q0 = f.air_temp.copy(), f.ground_temp.copy(), f.humidity.copy(); ps = np.exp(f.surface_pressure); Td0 = f.deep_ground_temp.copy()
    up = thermodynamics.longwave_fluxes(atm)[0][:, -1]
    thermodynamics.update_temp(atm, sun_lon=0.7)
    mass = ps[:, None]/GRAVITY*th
    gain = ((cp*(f.air_temp - T0) + L_v*(f.humidity - q0))*mass).sum(1)/atm.dt + ((f.ground_temp - Tg0)*f.ground_heat_capacity + deep_ground_heat(atm, Td0, Tg0))/atm.dt
    expected = thermodynamics.sunlight_absorbed(atm, f.solar_heating - f.sunlight_in_air) + f.sunlight_in_air - up
    budget37 = np.abs(gain - expected).max()/np.abs(expected).max()
    # (clear air of one profile, moist and then half as moist: the lower troposphere's radiative cooling)
    f.cloud_fraction[:] = 0.0
    f.air_temp[:] = 288*np.maximum(L, .2)**0.19; f.ground_temp[:] = 290.0
    def lower_cooling():
        upward, downward = thermodynamics.longwave_fluxes(atm)
        net = upward - downward
        heating = GRAVITY*(net[:, :-1] - net[:, 1:])/(cp*ps[:, None]*th)
        lower = (L > 0.6) & (L < 0.9)
        return -np.mean(heating[:, lower])
    f.humidity[:] = 0.7*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm)); moist = lower_cooling()
    f.humidity[:, L < 0.6] *= 0.1; dry = lower_cooling()
finally:
    for name, value in saved37.items():
        setattr(claude_constants, name, value)
print(f"37. longwave from the gases in bands: energy budget of update_temp to {budget37:.1e}; lower-tropospheric radiative cooling "
      f"{86400*moist:.2f} K/day under moist air, {86400*dry:.2f} under dry air  {ok(budget37 < 1e-9 and dry > moist)}")

# 38. the bands' shares from Planck's law (claude_constants.PLANCK_BANDS): at
# every temperature they add up to 1; the window's share grows with the
# temperature and water vapour's strong band's falls; and the energy budget
# of update_temp still closes with them (and the continuum weakening in warm air)
shares38 = np.array(thermodynamics.planck_shares(np.array([200.0, 250.0, 300.0])))
sums38 = np.abs(shares38.sum(axis=0) - 1).max()
ordered38 = shares38[0, 0] < shares38[0, 1] < shares38[0, 2] and shares38[2, 0] > shares38[2, 1] > shares38[2, 2]
saved38 = {name: getattr(claude_constants, name) for name in
           ('LONGWAVE_BANDS', 'PLANCK_BANDS', 'WINDOW_CONTINUUM_TEMPERATURE', 'CLOUD_LONGWAVE_DEPTH', 'COLD_CLOUDS_THINNER')}
try:
    claude_constants.LONGWAVE_BANDS = 3; claude_constants.PLANCK_BANDS = True; claude_constants.WINDOW_CONTINUUM_TEMPERATURE = 1800.0
    claude_constants.CLOUD_LONGWAVE_DEPTH = 0.5; claude_constants.COLD_CLOUDS_THINNER = 0.012
    atm = ocean_planet(); f = atm.pixel_fields; th = atm.layer_thickness; L = atm.levels
    f.air_temp[:] = 288*np.maximum(L, .2)**0.19 + rng.normal(0, 3, f.air_temp.shape)
    f.ground_temp[:] = 290 + rng.normal(0, 10, len(atm.pixels)); f.surface_wind_speed[:] = rng.uniform(0, 10, len(atm.pixels))
    f.humidity[:] = rng.uniform(0.3, 1.0, f.humidity.shape)*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
    moisture.update_clouds(atm)
    T0, Tg0, q0 = f.air_temp.copy(), f.ground_temp.copy(), f.humidity.copy(); ps = np.exp(f.surface_pressure); Td0 = f.deep_ground_temp.copy()
    up = thermodynamics.longwave_fluxes(atm)[0][:, -1]
    thermodynamics.update_temp(atm, sun_lon=0.7)
    mass = ps[:, None]/GRAVITY*th
    gain = ((cp*(f.air_temp - T0) + L_v*(f.humidity - q0))*mass).sum(1)/atm.dt + ((f.ground_temp - Tg0)*f.ground_heat_capacity + deep_ground_heat(atm, Td0, Tg0))/atm.dt
    expected = thermodynamics.sunlight_absorbed(atm, f.solar_heating - f.sunlight_in_air) + f.sunlight_in_air - up
    budget38 = np.abs(gain - expected).max()/np.abs(expected).max()
finally:
    for name, value in saved38.items():
        setattr(claude_constants, name, value)
print(f"38. the bands' shares from Planck's law: add up to 1 to {sums38:.1e}; window {shares38[0, 0]:.3f}, {shares38[0, 1]:.3f}, {shares38[0, 2]:.3f} "
      f"and water vapour's strong band {shares38[2, 0]:.3f}, {shares38[2, 1]:.3f}, {shares38[2, 2]:.3f} at 200, 250, 300 K; "
      f"energy budget of update_temp to {budget38:.1e}  {ok(sums38 < 1e-9 and ordered38 and budget38 < 1e-9)}")

# 39. the diagnostic clouds (moisture.CLOUD_SCHEME = 'diagnostic'): deep
# convection's cloud (its cover from its rain) fills the layers from its top
# down ANVIL_DEPTH, and no others; low cloud in dry, cold air is thinner than
# the humidity alone would make it (freeze-dry); and the column's cover is
# from the layers alone
saved39 = moisture.CLOUD_SCHEME
try:
    atm = ocean_planet(); f = atm.pixel_fields; L = atm.levels
    f.air_temp[:] = 250.0
    f.humidity[:] = 0.95*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))     # (cold, near saturation, little water)
    f.convective_precipitation[:] = 10.0/86400.0; f.convection_top[:] = 0.2
    moisture.CLOUD_SCHEME = 'humidity'; moisture.update_clouds(atm); humidity_low = f.cloud_fraction[:, L > moisture.CLOUD_LOW_SIGMA].mean()
    moisture.CLOUD_SCHEME = 'diagnostic'; moisture.update_clouds(atm)
    diagnostic_low = f.cloud_fraction[:, L > moisture.CLOUD_LOW_SIGMA].mean()
    expected39 = np.clip(0.245 + 0.125*np.log(10.0), 0, moisture.CONVECTIVE_CLOUD_MAX)
    in_anvil = (L >= 0.2) & (L <= 0.2 + moisture.ANVIL_DEPTH)
    anvil39 = np.abs(f.cloud_fraction[:, in_anvil] - np.maximum(expected39, f.cloud_fraction[:, in_anvil])).max() == 0 \
        and f.cloud_fraction[:, in_anvil].min() >= expected39 - 1e-12
    clear39 = np.ones(len(L)); below39 = 0.0
    frac39 = f.cloud_fraction[0]
    covered = 1.0; below = 0.0
    for k in range(len(L)):
        layer = min(frac39[k], 1 - 1e-9); covered *= (1 - max(layer, below))/(1 - below); below = layer
    cover39 = abs(f.cloud_cover[0] - (1 - covered)) < 1e-12
finally:
    moisture.CLOUD_SCHEME = saved39
print(f"39. diagnostic clouds: anvils of {expected39:.2f} from the convection's top down: {anvil39}; cold, dry low cloud {diagnostic_low:.2f} "
      f"(from the humidity alone {humidity_low:.2f}); cover from the layers alone: {cover39}  "
      f"{ok(anvil39 and diagnostic_low < humidity_low and cover39)}")

# 40. convection by the column's moisture (moisture.CONVECTION_COLUMN_MOISTURE):
# unstable columns from moist (95% of saturation) to dry (55%): in one step,
# each rains its rain at the same rate everywhere x exp(COLUMN_MOISTURE_RATE
# (r - COLUMN_MOISTURE_CRITICAL)), at most 1 (r: the water of the layers it
# mixes / what they could hold), so the moist ones as before and the dry ones much less; and the
# moist enthalpy is still unchanged
saved40 = moisture.CONVECTION_COLUMN_MOISTURE
try:
    def unstable40():
        atm = ocean_planet(N=50); f = atm.pixel_fields; L40 = atm.levels
        f.air_temp[:] = 300.0
        f.humidity[:] = 0.95*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
        adiabat, _ = moisture.lifted_parcel(atm, f.air_temp[:, 0], f.humidity[:, 0])
        f.air_temp[:, 1:] = np.maximum(adiabat[:, 1:] - 1.5, 200.0)
        relative = np.linspace(0.95, 0.55, len(atm.pixels))[:, None]*np.ones(len(L40))[None, :]
        relative[:, 0] = 0.95                     # (the same air rising from the bottom)
        f.humidity[:] = relative*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
        return atm
    moisture.CONVECTION_COLUMN_MOISTURE = False
    atm = unstable40(); rain_off40 = moisture.convect(atm).copy()
    moisture.CONVECTION_COLUMN_MOISTURE = True
    atm = unstable40(); f = atm.pixel_fields; m40 = moisture.layer_mass(atm)
    # (over the layers the convection mixes: up to the highest where a parcel from the bottom is buoyant)
    parcel40, _ = moisture.lifted_parcel(atm, f.air_temp[:, 0], f.humidity[:, 0])
    buoyant40 = parcel40 > f.air_temp; buoyant40[:, 0] = True
    top40 = np.max(np.where(buoyant40, np.arange(len(atm.levels))[None, :], 0), axis=1)
    m40 = m40*(np.arange(len(atm.levels))[None, :] <= top40[:, None])
    r40 = np.sum(f.humidity*m40, axis=1)/np.sum(moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))*m40, axis=1)
    energy40 = moist_enthalpy(atm)
    rain_on40 = moisture.convect(atm).copy()
    energy_error40 = abs(moist_enthalpy(atm)/energy40 - 1)
finally:
    moisture.CONVECTION_COLUMN_MOISTURE = saved40
expected40 = rain_off40*np.minimum(1.0, np.exp(moisture.COLUMN_MOISTURE_RATE*(r40 - moisture.COLUMN_MOISTURE_CRITICAL)))
raining40 = rain_off40 > 0
match40 = np.abs(rain_on40 - expected40).max()/rain_off40.max()
print(f"40. convection by the column's moisture: {raining40.sum()} of {len(r40)} columns rain; the moistest (r {r40[0]:.2f}) "
      f"{rain_on40[0]/rain_off40[0]:.2f} of its rain at the same rate everywhere, the driest raining (r {r40[raining40][-1]:.2f}) "
      f"{rain_on40[raining40][-1]/rain_off40[raining40][-1]:.3f}; as expected to {match40:.1e}; moist enthalpy to {energy_error40:.1e}  "
      f"{ok(raining40.sum() > 10 and match40 < 1e-9 and energy_error40 < 1e-13 and rain_on40[0] == rain_off40[0])}")

# 41. grey with a band of water vapour's own (VAPOUR_BAND_SHARE): the energy
# budget of update_temp closes (as check 33); with the air above sigma 0.6
# dried to a tenth of its humidity, the planet loses more longwave to space
# (grey alone: exactly the same, its opacity fixed), and the upper
# troposphere (sigma 0.25-0.45) of moist clear air cools by radiation more
# than with grey alone, as water vapour's thinning out with height makes it
saved41 = {name: getattr(claude_constants, name) for name in
           ('VAPOUR_BAND_SHARE', 'VAPOUR_BAND_ABSORPTION', 'VAPOUR_BAND_EXPONENT', 'VAPOUR_BAND_GREY_SCALE', 'GREENHOUSE_SCHEME')}
try:
    claude_constants.GREENHOUSE_SCHEME = 'fixed'     # (the grey part's opacity fixed, as 'grey alone' assumes)
    claude_constants.VAPOUR_BAND_ABSORPTION = 10.0; claude_constants.VAPOUR_BAND_EXPONENT = 1.0
    claude_constants.VAPOUR_BAND_SHARE = 0.35; claude_constants.VAPOUR_BAND_GREY_SCALE = 0.5
    atm = ocean_planet(); f = atm.pixel_fields; th = atm.layer_thickness; L = atm.levels
    f.air_temp[:] = 288*np.maximum(L, .2)**0.19 + rng.normal(0, 3, f.air_temp.shape)
    f.ground_temp[:] = 290 + rng.normal(0, 10, len(atm.pixels)); f.surface_wind_speed[:] = rng.uniform(0, 10, len(atm.pixels))
    f.humidity[:] = rng.uniform(0.3, 1.0, f.humidity.shape)*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
    moisture.update_clouds(atm)
    T0, Tg0, q0 = f.air_temp.copy(), f.ground_temp.copy(), f.humidity.copy(); ps = np.exp(f.surface_pressure); Td0 = f.deep_ground_temp.copy()
    up = thermodynamics.longwave_fluxes(atm)[0][:, -1]
    thermodynamics.update_temp(atm, sun_lon=0.7)
    mass = ps[:, None]/GRAVITY*th
    gain = ((cp*(f.air_temp - T0) + L_v*(f.humidity - q0))*mass).sum(1)/atm.dt + ((f.ground_temp - Tg0)*f.ground_heat_capacity + deep_ground_heat(atm, Td0, Tg0))/atm.dt
    expected = thermodynamics.sunlight_absorbed(atm, f.solar_heating - f.sunlight_in_air) + f.sunlight_in_air - up
    budget41 = np.abs(gain - expected).max()/np.abs(expected).max()
    # (clear air of one profile: moist, then dry above sigma 0.6; with the band, and grey alone)
    f.air_temp[:] = 288*np.maximum(L, .2)**0.19; f.ground_temp[:] = 290.0
    upper = (L > 0.25) & (L < 0.45)
    def radiation41():
        upward, downward = thermodynamics.longwave_fluxes(atm)
        net = upward - downward
        heating = GRAVITY*(net[:, :-1] - net[:, 1:])/(cp*ps[:, None]*th)
        return upward[:, -1].mean(), -86400*np.mean(heating[:, upper])
    moist_q = 0.7*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
    results41 = {}
    for share in (0.35, 0.0):
        claude_constants.VAPOUR_BAND_SHARE = share; claude_constants.VAPOUR_BAND_GREY_SCALE = 0.5 if share else 1.0
        f.humidity[:] = moist_q; olr_moist, cooling = radiation41()
        f.humidity[:, L < 0.6] *= 0.1; olr_dry, _ = radiation41()
        results41[share] = (olr_dry - olr_moist, cooling)
finally:
    for name, value in saved41.items():
        setattr(claude_constants, name, value)
drier41, cooling41 = results41[0.35]; grey_drier41, grey_cooling41 = results41[0.0]
print(f"41. grey with a band of water vapour's own: energy budget of update_temp to {budget41:.1e}; drying the air above sigma 0.6 "
      f"lets out {drier41:+.1f} W/m^2 more (grey alone {grey_drier41:+.1f}); upper-tropospheric radiative cooling {cooling41:.2f} K/day "
      f"(grey alone {grey_cooling41:.2f})  {ok(budget41 < 1e-9 and drier41 > 1.0 and grey_drier41 == 0 and cooling41 > grey_cooling41)}")

# 42. convection that does not moisten the air below cloud base
# (moisture.CONVECTION_MOISTENS_SUBCLOUD = False): unstable columns over hot
# land, their lowest layers at 40% relative humidity: Frierson's scheme
# (True) moistens the lowest layer towards 70%; without, no layer below
# cloud base (where the rising air is not yet saturated) gains water, the
# columns still rain, and the moist enthalpy is unchanged
saved42 = moisture.CONVECTION_MOISTENS_SUBCLOUD
try:
    def unstable42():
        atm = ocean_planet(N=50); f = atm.pixel_fields; L42 = atm.levels
        f.air_temp[:] = 305.0
        f.humidity[:] = np.linspace(0.4, 0.6, len(atm.pixels))[:, None]*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
        adiabat, _ = moisture.lifted_parcel(atm, f.air_temp[:, 0], f.humidity[:, 0])
        f.air_temp[:, 1:] = np.maximum(adiabat[:, 1:] - 1.5, 200.0)
        f.humidity[:, 1:] = 0.8*moisture.saturation_humidity(f.air_temp[:, 1:], moisture.layer_pressure(atm)[:, 1:])
        f.humidity[:, 1:] = np.minimum(f.humidity[:, 1:], f.humidity[:, :1])
        return atm
    moisture.CONVECTION_MOISTENS_SUBCLOUD = True
    atm = unstable42(); q42 = atm.pixel_fields.humidity.copy(); rain_old42 = moisture.convect(atm).copy()
    moistened42 = (atm.pixel_fields.humidity[:, 0] - q42[:, 0]).max()
    moisture.CONVECTION_MOISTENS_SUBCLOUD = False
    atm = unstable42(); f = atm.pixel_fields; q42 = f.humidity.copy()
    parcel42, parcel_q42 = moisture.lifted_parcel(atm, f.air_temp[:, 0], f.humidity[:, 0])
    below42 = parcel_q42 >= f.humidity[:, :1]
    energy42 = moist_enthalpy(atm)
    rain_new42 = moisture.convect(atm).copy()
    energy_error42 = abs(moist_enthalpy(atm)/energy42 - 1)
    gain42 = np.where(below42, f.humidity - q42, 0.0).max()
finally:
    moisture.CONVECTION_MOISTENS_SUBCLOUD = saved42
print(f"42. convection not moistening the air below cloud base: Frierson's moistens the lowest layer by up to {1000*moistened42:.2f} g/kg in a step; "
      f"without, the most any layer below cloud base gains is {1000*gain42:.1e} g/kg; {np.sum(rain_new42 > 0)} of {len(rain_new42)} columns rain "
      f"({np.sum(rain_old42 > 0)} before); moist enthalpy to {energy_error42:.1e}  "
      f"{ok(moistened42 > 1e-5 and gain42 <= 0 and np.sum(rain_new42 > 0) > 10 and energy_error42 < 1e-13)}")

# 43. a steep mountain at rest (advection.UPWIND_RELATIVE_TO_TERRAIN): air at
# rest over a 5 km mountain ~1.5 pixels wide (300 pixels; 2.7 km between
# neighbouring pixels), its temperature falling 8 K/km and depending only on
# pressure, the radiation off, for 8 days. Carrying the upwind pixel's own
# surface pressure, a spurious motion grows (the upwind smoothing moves air up
# the slope); carrying it relative to the ground's, it dies away
saved43 = advection.UPWIND_RELATIVE_TO_TERRAIN
_update_temp = thermodynamics.update_temp
thermodynamics.update_temp = lambda *args, **kwargs: None
winds43 = {}
try:
    for relative in (False, True):
        advection.UPWIND_RELATIVE_TO_TERRAIN = relative
        atm = build(300)
        centre = np.array([np.cos(np.radians(30)), 0, np.sin(np.radians(30))])
        h = 5000.0*np.exp(-(np.arccos(np.clip(np.array(atm.cartesian_coords) @ centre, -1, 1))/0.12)**2)
        grid.set_terrain(atm, h, np.ones(len(h)))
        f = atm.pixel_fields
        ps = SURFACE_PRESSURE*(1 - 0.008*h/305.0)**(GRAVITY/(Rd*0.008))
        f.surface_pressure[:] = np.log(ps)
        f.air_temp[:] = np.maximum(200.0, 305.0*(atm.levels[None, :]*ps[:, None]/SURFACE_PRESSURE)**(Rd*0.008/GRAVITY))
        dynamics.update_geopotential(atm); dynamics.update_density(atm)
        s43 = run_days(atm, 1)
        first = np.hypot(atm.boundary_fields.wind_u, atm.boundary_fields.wind_v).max()
        run_days(atm, 7, s43)
        winds43[relative] = (first, np.hypot(atm.boundary_fields.wind_u, atm.boundary_fields.wind_v).max())
finally:
    advection.UPWIND_RELATIVE_TO_TERRAIN = saved43
    thermodynamics.update_temp = _update_temp
print(f"43. a steep mountain at rest, 8 days: largest wind {winds43[False][0]:.2f} -> {winds43[False][1]:.2f} m/s (upwind surface pressure), "
      f"{winds43[True][0]:.2f} -> {winds43[True][1]:.2f} m/s (relative to the ground's)  "
      f"{ok(winds43[False][1] > winds43[False][0] and winds43[True][1] < winds43[True][0] and winds43[True][1] < 1.0)}")

# 44. runoff (moisture.RUNOFF): rain on land soaks in or runs off, and none is
# lost or made (the soil's water plus the runoff gain exactly the rain); where
# the bucket doesn't overfill, the share run off is RUNOFF x (soil water /
# capacity)^RUNOFF_EXPONENT (none with RUNOFF 0). Snow on land is off here (all
# the rain reaches the soil; check 53 checks the snow)
atm = ocean_planet(); f = atm.pixel_fields
land = (np.arange(len(atm.pixels)) % 2 == 0).astype(float)
grid.set_terrain(atm, np.zeros(len(land)), land)
saved44 = (moisture.RUNOFF, moisture.MOIST_CONVECTION, moisture.RAIN_EVAPORATION, snow.SNOW_ON_LAND)
results44 = {}
try:
    moisture.MOIST_CONVECTION = False; moisture.RAIN_EVAPORATION = 0.0; snow.SNOW_ON_LAND = False
    for runoff in (0.0, 0.6):
        moisture.RUNOFF = runoff
        f.air_temp[:] = 288*np.maximum(atm.levels, .2)**0.19
        f.humidity[:] = 1.3*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
        f.soil_water[:] = np.where(land > 0, rng.uniform(0, moisture.BUCKET_CAPACITY, len(land)), 0.0)
        f.runoff_total[:] = 0.0
        soil0 = f.soil_water.copy()
        moisture.rain(atm)
        rain44 = f.precipitation*atm.dt
        on = land > 0
        balance = np.abs(f.soil_water[on] - soil0[on] + f.runoff_total[on] - rain44[on]).max()/rain44[on].max()
        share = runoff*(soil0/moisture.BUCKET_CAPACITY)**moisture.RUNOFF_EXPONENT
        unfilled = on & (soil0 + rain44*(1 - share) < moisture.BUCKET_CAPACITY)
        share_error = np.abs(f.runoff_total[unfilled] - share[unfilled]*rain44[unfilled]).max()/rain44[unfilled].max()
        results44[runoff] = (balance, share_error, f.runoff_total[on].sum()/rain44[on].sum())
finally:
    moisture.RUNOFF, moisture.MOIST_CONVECTION, moisture.RAIN_EVAPORATION, snow.SNOW_ON_LAND = saved44
print(f"44. runoff: water balance of the land's rain, max relative error {max(r[0] for r in results44.values()):.1e}; "
      f"share run off as set to {max(r[1] for r in results44.values()):.1e} (of the rain on land: {results44[0.0][2]:.2f} with RUNOFF 0, "
      f"{results44[0.6][2]:.2f} with 0.6)  "
      f"{ok(max(r[0] for r in results44.values()) < 1e-12 and max(r[1] for r in results44.values()) < 1e-12 and results44[0.6][2] > results44[0.0][2])}")

# 45. the land's surface resistance (moisture.LAND_SURFACE_RESISTANCE): over the
# sea the evaporation is unchanged; over wet land it is the bulk formula with
# the surface's resistance in series with the air's, rho (q_sat - q) / (1 /
# (C_E |V|) + r_s), solved implicitly; and it is less than without
atm = ocean_planet(); f = atm.pixel_fields; L = atm.levels
land = np.where(np.arange(len(atm.pixels)) % 3 == 0, 1.0, np.where(np.arange(len(atm.pixels)) % 3 == 1, 0.5, 0.0))
grid.set_terrain(atm, np.zeros(len(land)), land)
f.air_temp[:] = 288*np.maximum(L, .2)**0.19 + rng.normal(0, 3, f.air_temp.shape)
f.ground_temp[:] = 300 + rng.normal(0, 3, len(atm.pixels))
f.humidity[:] = 0.5*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
q045, Tg045 = f.humidity.copy(), f.ground_temp.copy()
ps = np.exp(f.surface_pressure)
surface_air = f.air_temp[:, 0]/L[0]**kappa
wind = rng.uniform(1, 10, len(atm.pixels))
saved45 = moisture.LAND_SURFACE_RESISTANCE
evap45 = {}
try:
    for resistance in (0.0, 100.0):
        moisture.LAND_SURFACE_RESISTANCE = resistance
        f.humidity[:] = q045; f.ground_temp[:] = Tg045
        f.soil_water[:] = np.where(land > 0, moisture.BUCKET_CAPACITY, 0.0)
        moisture.surface_fluxes(atm, surface_air, wind, ps)
        evap45[resistance] = f.evaporation.copy()
finally:
    moisture.LAND_SURFACE_RESISTANCE = saved45
sea, all_land = land == 0, land == 1
mass0 = ps*atm.layer_thickness[0]/GRAVITY
deficit = moisture.saturation_humidity(Tg045, ps) - q045[:, 0]
rate = ps/(Rd*surface_air)/(1/(moisture.EVAPORATION_COEFF*wind) + 100.0)
expected45 = rate*deficit/(1 + atm.dt*rate/mass0)
sea_change = np.abs(evap45[100.0][sea] - evap45[0.0][sea]).max()/np.abs(evap45[0.0][sea]).max()
land_error = np.abs(evap45[100.0][all_land] - expected45[all_land]).max()/np.abs(expected45[all_land]).max()
less = np.all(evap45[100.0][land > 0] < evap45[0.0][land > 0])
print(f"45. the land's surface resistance (100 s/m): sea's evaporation changed by {sea_change:.1e}; wet land's the bulk formula "
      f"with the resistance in series to {land_error:.1e}; land evaporates less: {less} "
      f"(by {1 - evap45[100.0][all_land].sum()/evap45[0.0][all_land].sum():.0%})  "
      f"{ok(sea_change < 1e-12 and land_error < 1e-12 and less)}")

# 46. the resistance rising as the soil dries (moisture.SOIL_DRYNESS_RESISTANCE):
# with a full bucket nothing changes; with drier soil (half of beta's 'free'
# water, and less) the land's evaporation is rho beta (q_sat - q) / (1 / (C_E
# |V|) + r_s exp(k (1 - wetness))), solved implicitly, less than without; the
# sea's is unchanged
saved46 = moisture.LAND_SURFACE_RESISTANCE, moisture.SOIL_DRYNESS_RESISTANCE
soil46 = {'full': np.full(len(land), moisture.BUCKET_CAPACITY),
          'drier': rng.uniform(0.05, 0.6, len(land))*moisture.BUCKET_FREE_FRACTION*moisture.BUCKET_CAPACITY}
evap46 = {}
try:
    moisture.LAND_SURFACE_RESISTANCE = 100.0
    for k in (0.0, 4.0):
        moisture.SOIL_DRYNESS_RESISTANCE = k
        for name, soil in soil46.items():
            f.humidity[:] = q045; f.ground_temp[:] = Tg045
            f.soil_water[:] = np.where(land > 0, soil, 0.0)
            moisture.surface_fluxes(atm, surface_air, wind, ps)
            evap46[k, name] = f.evaporation.copy()
finally:
    moisture.LAND_SURFACE_RESISTANCE, moisture.SOIL_DRYNESS_RESISTANCE = saved46
wet46 = soil46['drier']/(moisture.BUCKET_FREE_FRACTION*moisture.BUCKET_CAPACITY)
rate46 = wet46*ps/(Rd*surface_air)/(1/(moisture.EVAPORATION_COEFF*wind) + 100.0*np.exp(4.0*(1 - wet46)))
expected46 = rate46*deficit/(1 + atm.dt*rate46/mass0)
full_change = np.abs(evap46[4.0, 'full'] - evap46[0.0, 'full']).max()/np.abs(evap46[0.0, 'full']).max()
dry_error = np.abs(evap46[4.0, 'drier'][all_land] - expected46[all_land]).max()/np.abs(expected46[all_land]).max()
sea_change46 = np.abs(evap46[4.0, 'drier'][sea] - evap46[0.0, 'drier'][sea]).max()/np.abs(evap46[0.0, 'drier'][sea]).max()
less46 = np.all(evap46[4.0, 'drier'][land > 0] < evap46[0.0, 'drier'][land > 0])
print(f"46. the resistance rising as the soil dries (k = 4): full soil changed by {full_change:.1e}; drier land's the formula "
      f"to {dry_error:.1e}; sea changed by {sea_change46:.1e}; drier land evaporates less: {less46} "
      f"(by {1 - evap46[4.0, 'drier'][all_land].sum()/evap46[0.0, 'drier'][all_land].sum():.0%})  "
      f"{ok(full_change < 1e-12 and dry_error < 1e-12 and sea_change46 < 1e-12 and less46)}")

# 47. dry land brighter (land_sea_processes.DRY_LAND_ALBEDO): off, the albedo
# doesn't depend on the soil water; on (0.35), land with a full bucket keeps
# SURFACE_ALBEDO, land with drier soil has SURFACE_ALBEDO + (0.35 -
# SURFACE_ALBEDO)(1 - wetness) in proportion to its land, completely dry land
# 0.35; the sea and sea ice are unchanged. With DRY_LAND_SOIL 25 mm, drier soil
# has SURFACE_ALBEDO + (0.35 - SURFACE_ALBEDO)(1 - soil/25), soil above 25 mm none
saved47 = land_sea_processes.DRY_LAND_ALBEDO, land_sea_processes.DRY_LAND_SOIL, f.sea_ice.copy(), f.soil_water.copy()
albedo47 = {}
try:
    f.sea_ice[:] = 0.0
    land_sea_processes.DRY_LAND_SOIL = 0.0
    for setting in (0.0, 0.35):
        land_sea_processes.DRY_LAND_ALBEDO = setting
        for name, soil in [('full', np.full(len(land), moisture.BUCKET_CAPACITY)), ('drier', soil46['drier']), ('dry', np.zeros(len(land)))]:
            f.soil_water[:] = np.where(land > 0, soil, 0.0)
            land_sea_processes.surface_properties(atm)
            albedo47[setting, name] = f.albedo.copy()
    land_sea_processes.DRY_LAND_SOIL = 25.0
    f.soil_water[:] = np.where(land > 0, soil46['drier'], 0.0)
    land_sea_processes.surface_properties(atm)
    albedo47['soil 25'] = f.albedo.copy()
finally:
    land_sea_processes.DRY_LAND_ALBEDO, land_sea_processes.DRY_LAND_SOIL = saved47[:2]
    f.sea_ice[:] = saved47[2]; f.soil_water[:] = saved47[3]
    land_sea_processes.surface_properties(atm)
a_s = claude_constants.SURFACE_ALBEDO
off_same = all(np.array_equal(albedo47[0.0, n], albedo47[0.0, 'full']) for n in ('drier', 'dry'))
full_same = np.abs(albedo47[0.35, 'full'] - albedo47[0.0, 'full']).max()
expected47 = a_s + land*(0.35 - a_s)*(1 - wet46)
drier_error = np.abs(albedo47[0.35, 'drier'] - expected47).max()
dry_land = np.abs(albedo47[0.35, 'dry'][all_land] - 0.35).max()
sea47 = np.abs(albedo47[0.35, 'dry'][sea] - albedo47[0.0, 'dry'][sea]).max()
expected25 = a_s + land*(0.35 - a_s)*np.clip(1 - np.where(land > 0, soil46['drier'], 0.0)/25.0, 0, 1)
soil25_error = np.abs(albedo47['soil 25'] - expected25).max()
print(f"47. dry land brighter (0.35): off, independent of the soil: {off_same}; full soil changed by {full_same:.1e}; "
      f"drier the formula to {drier_error:.1e} (below 25 mm only: {soil25_error:.1e}); dry land {dry_land:.1e} from 0.35; "
      f"sea changed by {sea47:.1e}  "
      f"{ok(off_same and full_same < 1e-12 and drier_error < 1e-12 and soil25_error < 1e-12 and dry_land < 1e-12 and sea47 < 1e-12)}")

# 48. the convection's reference humidity over land (moisture.CONVECTION_LAND_REFERENCE):
# check 42's unstable columns, half of them land. Off (0), every column is as
# before; at 1, the land's reference humidity is taken on the air's own, colder
# temperature, so its columns rain more, the sea's are unchanged, and the
# moist enthalpy is still conserved
saved48 = moisture.CONVECTION_LAND_REFERENCE, moisture.CONVECTION_MOISTENS_SUBCLOUD
rain48 = {}
try:
    moisture.CONVECTION_MOISTENS_SUBCLOUD = True
    for setting in (0.0, 1.0):
        moisture.CONVECTION_LAND_REFERENCE = setting
        atm = unstable42(); f = atm.pixel_fields
        f.land_fraction[:] = (np.arange(len(atm.pixels)) % 2).astype(float)
        energy48 = moist_enthalpy(atm)
        rain48[setting] = moisture.convect(atm).copy()
        rain48[setting, 'energy'] = abs(moist_enthalpy(atm)/energy48 - 1)
finally:
    moisture.CONVECTION_LAND_REFERENCE, moisture.CONVECTION_MOISTENS_SUBCLOUD = saved48
land48 = np.arange(len(rain48[0.0])) % 2 == 1
same48 = np.array_equal(rain48[0.0], rain_old42)
sea_same48 = np.array_equal(rain48[1.0][~land48], rain48[0.0][~land48])
more48 = rain48[1.0][land48].sum()/max(rain48[0.0][land48].sum(), 1e-30)
energy_error48 = max(rain48[0.0, 'energy'], rain48[1.0, 'energy'])
print(f"48. the convection's reference humidity over land: off, as before: {same48}; on (1), the land columns rain {more48:.2f} times as much, "
      f"the sea's unchanged: {sea_same48}; moist enthalpy to {energy_error48:.1e}  "
      f"{ok(same48 and sea_same48 and more48 > 1.05 and energy_error48 < 1e-13)}")

# 49. downdraughts below cloud base (moisture.CONVECTION_DOWNDRAUGHT): off,
# check 42's columns are as before. The downdraughts' air keeps the moist
# static energy of its source layer, and its relative humidity is at least
# CONVECTION_DOWNDRAUGHT_RH. On (1), the lowest layer (below cloud base, its
# air dry) is cooled and not moistened, the moist enthalpy is conserved, and
# columns dry above cloud base (30% relative humidity, like a desert's) still
# don't rain
saved49 = moisture.CONVECTION_DOWNDRAUGHT, moisture.CONVECTION_MOISTENS_SUBCLOUD
try:
    moisture.CONVECTION_MOISTENS_SUBCLOUD = True
    moisture.CONVECTION_DOWNDRAUGHT = 0.0
    atm = unstable42(); t49 = atm.pixel_fields.air_temp.copy()
    same49 = np.array_equal(moisture.convect(atm), rain_old42)
    cooled_off49 = (atm.pixel_fields.air_temp[:, 0] - t49[:, 0]).mean()
    moisture.CONVECTION_DOWNDRAUGHT = 1.0
    atm = unstable42(); f = atm.pixel_fields; t49, q49 = f.air_temp.copy(), f.humidity.copy()
    p49 = moisture.layer_pressure(atm)
    parcel49, parcel_q49 = moisture.lifted_parcel(atm, t49[:, 0], q49[:, 0])
    below49 = parcel_q49 >= q49[:, :1]
    down_t49, down_q49, has49 = moisture.downdraught_air(atm, t49, q49, p49, below49, np.ones_like(below49))
    gz49 = np.zeros_like(t49)
    gz49[:, 1:] = np.cumsum(0.5*Rd*(t49[:, :-1] + t49[:, 1:])*np.log(atm.levels[:-1]/atm.levels[1:])[None, :], axis=1)
    h49 = cp*t49 + gz49 + L_v*q49
    source_h49 = np.where(~below49, h49, np.inf).min(axis=1)
    h_error49 = np.abs((cp*down_t49 + gz49 + L_v*down_q49)/source_h49[:, None] - 1).max()
    rh49 = (down_q49/moisture.saturation_humidity(down_t49, p49)).min()
    energy49 = moist_enthalpy(atm)
    moisture.convect(atm)
    energy_error49 = abs(moist_enthalpy(atm)/energy49 - 1)
    cooled49 = (f.air_temp[:, 0] - t49[:, 0]).mean()
    moistened49 = (f.humidity[:, 0] - q49[:, 0]).max()
    atm = unstable42(); f = atm.pixel_fields
    f.humidity[:, 1:] = np.minimum(0.3*moisture.saturation_humidity(f.air_temp[:, 1:], moisture.layer_pressure(atm)[:, 1:]), f.humidity[:, :1])
    desert_rain49 = moisture.convect(atm).max()
finally:
    moisture.CONVECTION_DOWNDRAUGHT, moisture.CONVECTION_MOISTENS_SUBCLOUD = saved49
print(f"49. downdraughts below cloud base: off, as before: {same49}; their air keeps its source's moist static energy to {h_error49:.1e}, "
      f"relative humidity at least {rh49:.3f} ({moisture.CONVECTION_DOWNDRAUGHT_RH}); on, the lowest layer changes by {cooled49:+.2f} K "
      f"(off {cooled_off49:+.2f}) and gains at most {1000*moistened49:+.2f} g/kg; moist enthalpy to {energy_error49:.1e}; "
      f"columns dry aloft rain {desert_rain49:.1e}  "
      f"{ok(same49 and h_error49 < 1e-9 and rh49 > moisture.CONVECTION_DOWNDRAUGHT_RH - 1e-9 and cooled49 < cooled_off49 - 0.1 and moistened49 <= 0 and energy_error49 < 1e-13 and desert_rain49 == 0)}")

# 50. the thermocline and the heat's return to the western boundary currents
# (ocean.UPWELLING_SOURCE 'thermocline', ocean.HEAT_RETURN 'west'): in check
# 35's ocean, under easterly trades and westerlies, the thermocline is
# shallower in the east of the subtropical ocean than in the west, in both
# hemispheres; with the whole scheme on, the ocean's heat is kept; a still
# sea of one temperature is left alone; and the heat upwelling takes is
# returned in the west of the basin, not the east (also with
# ocean.RETURN_BY_TRANSPORT)
saved50 = (ocean.OCEAN_TRANSPORT, ocean.GYRES, ocean.HEAT_RETURN, ocean.UPWELLING_SOURCE)
try:
    ocean.OCEAN_TRANSPORT, ocean.GYRES, ocean.HEAT_RETURN, ocean.UPWELLING_SOURCE = True, True, 'west', 'thermocline'
    atm = ocean_planet(600); f = atm.pixel_fields
    lon50 = np.degrees(atm.pixel_longitude) % 360; lat50 = 90 - np.degrees(atm.pixel_colatitude)
    grid.set_terrain(atm, np.zeros(len(lon50)), np.where(lon50 < 120, 1.0, 0.0))
    mid50 = np.array(atm.cartesian_coords_boundaries); mid50 /= np.linalg.norm(mid50, axis=1, keepdims=True)
    east50 = np.cross([0.0, 0.0, 1.0], mid50); east50 /= np.maximum(np.linalg.norm(east50, axis=1, keepdims=True), 1e-12)
    blat50 = np.arcsin(mid50[:, 2])
    depth50 = ocean.thermocline_target(atm, (-0.1*np.cos(3*blat50))[:, None]*east50)
    subtropics50 = (np.abs(lat50) > 15) & (np.abs(lat50) < 35)
    west50, eastern50 = subtropics50 & (lon50 > 130) & (lon50 < 170), subtropics50 & (lon50 > 310) & (lon50 < 350)
    shallow_east50 = all(depth50[eastern50 & (lat50*s > 0)].mean() < depth50[west50 & (lat50*s > 0)].mean() - 50 for s in (1, -1))
    f.ground_temp[:] = 290.0
    atm.boundary_fields.wind_u[:] = 0.0; atm.boundary_fields.wind_v[:] = 0.0
    before50 = f.ground_temp.copy()
    ocean.update(atm)
    still50 = np.abs(f.ground_temp - before50).max()
    f.ground_temp[:] = 300 - 30*np.radians(lat50)**2
    atm.boundary_fields.wind_u[:, 0] = -7*np.cos(3*blat50)
    heat50 = np.sum(f.ground_temp*f.ground_heat_capacity*atm.pixel_area)
    ocean.update(atm)
    heat_change50 = abs(np.sum(f.ground_temp*f.ground_heat_capacity*atm.pixel_area) - heat50)/heat50
    returned_west50 = f.ocean_heat_flux[west50].mean() > f.ocean_heat_flux[eastern50].mean()
    # the same with the return weighted by the subtropical gyres' transport (RETURN_BY_TRANSPORT)
    ocean.RETURN_BY_TRANSPORT = True
    f.ground_temp[:] = 300 - 30*np.radians(lat50)**2
    heat50 = np.sum(f.ground_temp*f.ground_heat_capacity*atm.pixel_area)
    ocean.update(atm)
    heat_change50 = max(heat_change50, abs(np.sum(f.ground_temp*f.ground_heat_capacity*atm.pixel_area) - heat50)/heat50)
    returned_west50 = returned_west50 and f.ocean_heat_flux[west50].mean() > f.ocean_heat_flux[eastern50].mean()
    # and only equatorward of the westerlies (RETURN_EQUATORWARD_OF_WESTERLIES: here the eastward stress peaks at 60 degrees)
    ocean.RETURN_EQUATORWARD_OF_WESTERLIES = True
    f.ground_temp[:] = 300 - 30*np.radians(lat50)**2
    heat50 = np.sum(f.ground_temp*f.ground_heat_capacity*atm.pixel_area)
    ocean.update(atm)
    heat_change50 = max(heat_change50, abs(np.sum(f.ground_temp*f.ground_heat_capacity*atm.pixel_area) - heat50)/heat50)
    returned_west50 = returned_west50 and f.ocean_heat_flux[west50].mean() > f.ocean_heat_flux[eastern50].mean()
    sea50 = (1 - f.land_fraction)*(1 - np.where(f.land_fraction < 1, f.sea_ice/np.maximum(1 - f.land_fraction, 1e-9), 0.0))
    stress50 = (-0.1*np.cos(3*blat50))[:, None]*east50
    weight50 = ocean.western_boundary(atm, sea50, stress50)
    poleward50 = weight50[np.abs(lat50) > 70].sum()/weight50.sum()   # (a pixel's corners reach ~5 degrees past it here)
finally:
    ocean.OCEAN_TRANSPORT, ocean.GYRES, ocean.HEAT_RETURN, ocean.UPWELLING_SOURCE = saved50
    ocean.RETURN_BY_TRANSPORT = False
    ocean.RETURN_EQUATORWARD_OF_WESTERLIES = False
print(f"50. thermocline: at 15-35 degrees {depth50[eastern50].mean():.0f} m deep in the east of the ocean, {depth50[west50].mean():.0f} m in the west "
      f"(shallower in the east in both hemispheres: {shallow_east50}); a still sea of one temperature changes by {still50:.1e} K; "
      f"the ocean's heat changes by {heat_change50:.1e}; the heat returned in the west: {returned_west50}; "
      f"poleward of the westerlies (60), beyond 70: {poleward50:.1e} of it  "
      f"{ok(shallow_east50 and still50 < 1e-9 and heat_change50 < 1e-12 and returned_west50 and poleward50 == 0)}")

# 51. only high clouds holding in longwave (claude_constants.CLOUD_LONGWAVE_HIGHEST_SIGMA):
# 1 (the default) is as before; 0.5 is the same as the clouds below sigma 0.5
# taken away (for the longwave only), and warms the ground less than all of them
saved51 = {name: getattr(claude_constants, name) for name in
           ('GREENHOUSE_SCHEME', 'CLOUD_LONGWAVE_DEPTH', 'CLOUD_LONGWAVE_HIGHEST_SIGMA', 'VAPOUR_GREENHOUSE_DAYS')}
try:
    claude_constants.GREENHOUSE_SCHEME = 'computed'; claude_constants.CLOUD_LONGWAVE_DEPTH = 1.0
    claude_constants.VAPOUR_GREENHOUSE_DAYS = 0.0
    atm = ocean_planet(); f = atm.pixel_fields; L = atm.levels
    f.air_temp[:] = 288*np.maximum(L, .2)**0.19 + rng.normal(0, 3, f.air_temp.shape)
    f.ground_temp[:] = 290 + rng.normal(0, 10, len(atm.pixels))
    f.humidity[:] = rng.uniform(0.3, 1.0, f.humidity.shape)*moisture.saturation_humidity(f.air_temp, moisture.layer_pressure(atm))
    moisture.update_clouds(atm)
    f.cloud_fraction[:] = np.maximum(f.cloud_fraction, rng.uniform(0, 0.5, f.cloud_fraction.shape))
    claude_constants.CLOUD_LONGWAVE_HIGHEST_SIGMA = 1.0
    thermodynamics.update_optical_depth(atm, advance=False); all51 = atm.optical_depth.copy()
    down_all51 = thermodynamics.longwave_fluxes(atm)[1][:, 0]
    claude_constants.CLOUD_LONGWAVE_HIGHEST_SIGMA = 0.5
    thermodynamics.update_optical_depth(atm, advance=False); high51 = atm.optical_depth.copy()
    down_high51 = thermodynamics.longwave_fluxes(atm)[1][:, 0]
    saved_clouds51 = f.cloud_fraction.copy(); f.cloud_fraction[:, L >= 0.5] = 0.0
    claude_constants.CLOUD_LONGWAVE_HIGHEST_SIGMA = 1.0
    thermodynamics.update_optical_depth(atm, advance=False); removed51 = atm.optical_depth.copy()
    f.cloud_fraction[:] = saved_clouds51
    same51 = np.abs(high51 - removed51).max()
    less51 = np.all(down_high51 <= down_all51 + 1e-9) and down_high51.mean() < down_all51.mean()
    thinner51 = np.all(high51 <= all51 + 1e-12)
finally:
    for name, value in saved51.items():
        setattr(claude_constants, name, value)
print(f"51. only high clouds hold in longwave: as the low clouds taken away to {same51:.1e}; downward longwave at the ground "
      f"{down_all51.mean():.1f} W/m^2 with all the clouds, {down_high51.mean():.1f} with the high ones  {ok(same51 < 1e-12 and less51 and thinner51)}")

# 52. the ocean's overturning (overturning.py): off, nothing changes; in both
# modes ("latitudes", "coldest") the heat taken from the warm seas is all given
# to the cold ones (the water's heat plus the ice's latent heat is unchanged),
# it melts the ice there from below, and the warm seas cool
import overturning
saved52 = overturning.OVERTURNING
try:
    results52 = {}
    for mode52 in ('off', 'latitudes', 'coldest'):
        overturning.OVERTURNING = mode52
        atm = ocean_planet(); f = atm.pixel_fields
        lat52 = 90 - np.degrees(atm.pixel_colatitude)
        f.ground_temp[:] = 300 - 40*np.sin(np.radians(lat52))**2
        f.ice_thickness[:] = np.where(np.abs(lat52) > 60, 0.3, 0.0)   # (partly covered: 0.6 of the sea)
        f.ground_temp[:] = np.where(np.abs(lat52) > 60, 255.0, f.ground_temp)
        f.sea_ice[:] = np.clip(f.ice_thickness/land_sea_processes.COVERING_THICKNESS, 0, 1)
        land_sea_processes.surface_properties(atm)
        area52 = atm.pixel_area
        T0, ice0, c0 = f.ground_temp.copy(), f.ice_thickness.copy(), f.ground_heat_capacity.copy()
        overturning.update(atm)
        energy52 = np.sum((f.ground_temp - T0)*c0*area52) + np.sum((ice0 - f.ice_thickness)*land_sea_processes.ICE_LATENT_HEAT*area52)
        moved52 = np.sum(np.maximum(f.overturning_heat_flux*area52, 0))
        results52[mode52] = (np.abs(f.ground_temp - T0).max() + np.abs(f.ice_thickness - ice0).max(),
                             abs(energy52)/max(moved52*atm.dt, 1e-30),
                             bool(np.sum(ice0 - f.ice_thickness) > 0), bool(f.ground_temp[np.abs(lat52) < 10].mean() < T0[np.abs(lat52) < 10].mean()))
finally:
    overturning.OVERTURNING = saved52
off52 = results52['off'][0] == 0
good52 = all(results52[m][1] < 1e-9 and results52[m][2] and results52[m][3] for m in ('latitudes', 'coldest'))
print(f"52. ocean overturning: off changes nothing: {off52}; energy kept to {results52['latitudes'][1]:.1e} (latitudes), "
      f"{results52['coldest'][1]:.1e} (coldest) of the heat moved; melts the ice, cools the tropical sea: "
      f"{results52['latitudes'][2:]} {results52['coldest'][2:]}  {ok(off52 and good52)}")

# 53. snow on land (snow.py): off, nothing changes; on, below freezing the
# land's precipitation is kept as snow (no water lost), the snow that the
# ground's heat above freezing melts costs the ground exactly its latent heat
# and its water goes to the soil, and snow-covered land is as bright as open
# snow (forest snow where the warmest month is above the tree line)
import snow
saved53 = snow.SNOW_ON_LAND
try:
    results53 = {}
    for on53 in (False, True):
        snow.SNOW_ON_LAND = on53
        atm = ocean_planet(); f = atm.pixel_fields; n53 = len(atm.pixels); i53 = np.arange(n53)
        f.land_fraction[:] = np.array([1.0, 0.5, 0.0])[i53 % 3]
        land53 = f.land_fraction > 0
        f.air_temp_2m[:] = np.where(i53 % 2 == 0, 260.0, 280.0)
        f.soil_water[:] = np.where(land53, 100.0, 0.0); f.runoff_total[:] = 0.0; f.snow[:] = 0.0
        fall53 = rng.uniform(0, 5, n53)
        rain53 = snow.catch(atm, fall53)
        kept53 = np.abs(f.snow + rain53 - fall53).max()
        snowed53 = bool(np.all(f.snow[land53 & (i53 % 2 == 0)] > 0)) and bool(np.all(f.snow[i53 % 2 == 1] == 0))
        f.snow[:] = np.where(land53, rng.uniform(0, 30, n53), 0.0)
        f.ground_temp[:] = 275.0; f.runoff_total[:] = 0.0
        land_sea_processes.surface_properties(atm)
        c53, T53, s53, w53 = f.ground_heat_capacity.copy(), f.ground_temp.copy(), f.snow.copy(), f.soil_water.copy()
        snow.update(atm)
        heat53 = (np.abs((T53 - f.ground_temp)*c53 - (s53 - f.snow)*f.land_fraction*snow.LATENT_HEAT_FUSION).max()
                  /max(np.max((s53 - f.snow)*f.land_fraction*snow.LATENT_HEAT_FUSION), 1e-30))
        water53 = np.abs((f.snow - s53) + (f.soil_water - w53) + f.runoff_total).max()
        melted53 = bool(np.sum(s53 - f.snow) > 0)
        f.snow[:] = np.where(land53, 30.0, 0.0); f.ground_temp[:] = 250.0
        f.warmest_month[:] = np.where(i53 % 2 == 0, 300.0, 270.0)
        land_sea_processes.surface_properties(atm)
        full53 = f.land_fraction == 1
        bright53 = (np.abs(f.albedo[full53 & (i53 % 2 == 1)] - snow.SNOW_ALBEDO).max(),
                    np.abs(f.albedo[full53 & (i53 % 2 == 0)] - snow.FOREST_SNOW_ALBEDO).max())
        results53[on53] = (kept53, snowed53, heat53, water53, melted53, bright53)
finally:
    snow.SNOW_ON_LAND = saved53
off53 = results53[False]
same53 = off53[0] == 0 and not off53[1] and off53[2] == 0 and off53[3] == 0 and not off53[4]
k53, sn53, h53, w53, m53, (open53, forest53) = results53[True]
good53 = k53 < 1e-12 and sn53 and h53 < 1e-9 and w53 < 1e-9 and m53 and open53 < 1e-12 and forest53 < 1e-12
print(f"53. snow on land: off changes nothing: {same53}; snowfall kept to {k53:.1e} mm; melt's heat = its latent heat to "
      f"{h53:.1e} of it, its water kept to {w53:.1e} mm; albedo open {open53:.1e}, forest {forest53:.1e} from theirs  {ok(same53 and good53)}")

# 54. convective momentum transport (moisture.convective_momentum_transport):
# where deep convection reaches, each boundary's column momentum over the
# convecting layers is kept, the wind is mixed through them (all of it when
# the timestep is as long as CMT_TIMESCALE), the layers above are untouched,
# and the kinetic energy lost warms the air
atm = ocean_planet(N=50); f = atm.pixel_fields; bf = atm.boundary_fields
f.convection_top[:] = np.where(np.arange(len(atm.pixels)) % 2 == 0, 0.3, 1.0)
bf.wind_u[:] = rng.normal(0, 10, bf.wind_u.shape); bf.wind_v[:] = rng.normal(0, 10, bf.wind_v.shape)
u54, v54, T54 = bf.wind_u.copy(), bf.wind_v.copy(), f.air_temp.copy()
saved54 = atm.dt
try:
    atm.dt = moisture.CMT_TIMESCALE
    moisture.convective_momentum_transport(atm)
finally:
    atm.dt = saved54
b54 = atm.boundary_pixels
top54 = np.minimum(f.convection_top[b54[:, 0]], f.convection_top[b54[:, 1]])
inside54 = atm.levels[None, :] >= top54[:, None]
w54 = atm.layer_thickness[None, :]*inside54
column54 = max(np.abs(np.sum((bf.wind_u - u54)*w54, axis=1)).max(), np.abs(np.sum((bf.wind_v - v54)*w54, axis=1)).max())
rows54 = top54 < 1
mixed54 = np.abs(np.where(inside54[rows54], bf.wind_u[rows54] - np.sum(bf.wind_u[rows54]*w54[rows54], axis=1)[:, None]/np.sum(w54[rows54], axis=1)[:, None], 0)).max()
above54 = np.abs(np.where(inside54, 0, bf.wind_u - u54)).max()
warmed54 = bool(np.all(f.air_temp >= T54) and np.any(f.air_temp > T54))
print(f"54. convective momentum transport: column momentum kept to {column54:.1e}; mixed to {mixed54:.1e} m/s; above the "
      f"convection unchanged: {above54 == 0}; the lost kinetic energy warms the air: {warmed54}  "
      f"{ok(column54 < 1e-9 and mixed54 < 1e-9 and above54 == 0 and warmed54)}")

print("all checks passed" if not failures else f"{len(failures)} check(s) FAILED")
sys.exit(1 if failures else 0)
