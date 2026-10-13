'''Regression test: runs the model for 10 days, at 150 pixels from rest, and
compares the result with a saved earlier result (regression_baseline.npz).

    python regression_test.py               compare (exit code 1 if different)
    python regression_test.py --update      save a new baseline
    python regression_test.py --scheme rbf  the same for the other momentum
                                            scheme (see dynamics.MOMENTUM_SCHEME),
                                            with its own baseline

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

import dynamics
import grid
import saving
import simulation

HERE = os.path.dirname(os.path.abspath(__file__))
# the baseline for each momentum scheme
BASELINES = {'trisk': os.path.join(HERE, 'regression_baseline.npz'),
             'rbf': os.path.join(HERE, 'regression_baseline_rbf.npz')}
DAYS = 10
TOLERANCE = 1e-5    # in K, m/s and ln(Pa)
COMPARED = ['pixel/air_temp', 'pixel/ground_temp', 'pixel/surface_pressure', 'boundary/wind_u', 'boundary/wind_v']


def run():
    with contextlib.redirect_stdout(io.StringIO()):
        atmosphere = grid.build_atmosphere(150)
    sun_lon, time = 0.0, 0.0
    while time < DAYS * 86400:
        sun_lon, time, _ = simulation.run(sun_lon, time, atmosphere, None)
    return atmosphere, time, sun_lon


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--update', action='store_true', help='save a new baseline')
    parser.add_argument('--scheme', choices=list(BASELINES), default='trisk', help='momentum scheme (default trisk)')
    args = parser.parse_args()
    dynamics.MOMENTUM_SCHEME = args.scheme
    BASELINE = BASELINES[args.scheme]

    atmosphere, time, sun_lon = run()
    if args.update:
        saving.save_state(BASELINE, atmosphere, time, sun_lon)
        print(f'saved a new baseline: {BASELINE}')
        sys.exit(0)

    failed = False
    with np.load(BASELINE) as baseline:
        for name in COMPARED:
            kind, variable = name.split('/')
            result = getattr(atmosphere.pixel_fields if kind == 'pixel' else atmosphere.boundary_fields, variable)
            difference = np.abs(result - baseline[name]).max()
            print(f'{name:24s} largest difference from baseline {difference:.1e}')
            failed = failed or not difference <= TOLERANCE
    print('FAIL: the results have changed' if failed else 'PASS: the results are unchanged')
    sys.exit(1 if failed else 0)
