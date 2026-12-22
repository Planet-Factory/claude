'''Regression test: runs the model for 10 days, at 150 pixels from rest, and
compares the result with a saved earlier result. Two runs: 'dry', a flat
planet that is all land, with water switched off (regression_baseline.npz);
and 'moist', a planet covered by sea, with water and all its processes
(regression_baseline_moist.npz).

    python regression_test.py               compare both (exit code 1 if different)
    python regression_test.py --run moist   only one of them
    python regression_test.py --update      save new baselines

check_model.py checks the physics against exact answers; this checks that
nothing has changed the model's results at all. Any change to the physics
will make it fail: if the change was intended, run with --update and commit
the new baseline along with the change, saying why the results changed.

At this resolution, tiny rounding differences stay tiny: a difference of
1e-14 grew to only ~3e-11 over 30 days, and different versions of Python,
numpy and scipy changed the results by ~1e-8. So results that differ by
more than TOLERANCE are a real change.'''
import argparse
import contextlib
import io
import os
import sys

import numpy as np

import grid
import moisture
import saving
import simulation

HERE = os.path.dirname(os.path.abspath(__file__))
# the baseline for each run
BASELINES = {'dry': os.path.join(HERE, 'regression_baseline.npz'),
             'moist': os.path.join(HERE, 'regression_baseline_moist.npz')}
DAYS = 10
TOLERANCE = 1e-5    # in K, m/s and ln(Pa)
COMPARED = ['pixel/air_temp', 'pixel/ground_temp', 'pixel/surface_pressure', 'boundary/wind_u', 'boundary/wind_v']
# (and for the moist run, in kg/kg and mm)
COMPARED_MOIST = ['pixel/humidity', 'pixel/precipitation_total', 'pixel/cloud_cover']
TOLERANCES = {'humidity': 1e-8, 'precipitation_total': 1e-4}


def run(kind):
    moisture.MOISTURE = kind == 'moist'
    with contextlib.redirect_stdout(io.StringIO()):
        atmosphere = grid.build_atmosphere(150)
        if kind == 'moist':
            # all sea
            grid.set_terrain(atmosphere, np.zeros(len(atmosphere.pixels)), np.zeros(len(atmosphere.pixels)))
    sun_lon, time = 0.0, 0.0
    while time < DAYS * 86400:
        sun_lon, time, _ = simulation.run(sun_lon, time, atmosphere, None)
    return atmosphere, time, sun_lon


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--update', action='store_true', help='save new baselines')
    parser.add_argument('--run', choices=list(BASELINES), help='only this run (default: both)')
    args = parser.parse_args()

    failed = False
    for kind in [args.run] if args.run else list(BASELINES):
        baseline_path = BASELINES[kind]
        atmosphere, time, sun_lon = run(kind)
        if args.update:
            saving.save_state(baseline_path, atmosphere, time, sun_lon)
            print(f'saved a new baseline: {baseline_path}')
            continue
        print(f'{kind}:')
        with np.load(baseline_path) as baseline:
            for name in COMPARED + (COMPARED_MOIST if kind == 'moist' else []):
                part, variable = name.split('/')
                result = getattr(atmosphere.pixel_fields if part == 'pixel' else atmosphere.boundary_fields, variable)
                difference = np.abs(result - baseline[name]).max()
                tolerance = TOLERANCES.get(variable, TOLERANCE)
                print(f'  {name:28s} largest difference from baseline {difference:.1e}')
                failed = failed or not difference <= tolerance
    if not args.update:
        print('FAIL: the results have changed' if failed else 'PASS: the results are unchanged')
    sys.exit(1 if failed else 0)
