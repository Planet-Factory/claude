'''Runs the model with a live zonal-mean plot: temperature (filled
contours), the east-west wind (white contours, solid westerly, dashed
easterly) and the overturning circulation (black arrows).

    python run_zonal.py --points 1200 --levels 20 --days 120

Closing the plot window stops the run.'''
import argparse
import contextlib
import io
import math
import time

from scipy.spatial import cKDTree

import claude_constants
from fibonacci_spiral import fibonacci

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument('--points', type=int, default=1200, help='number of pixels (default 1200)')
parser.add_argument('--levels', type=int, default=20, help='number of layers in the vertical (default 20)')
parser.add_argument('--days', type=float, default=120, help='length of the run in model days (default 120)')
parser.add_argument('--plot-every', type=int, default=12, help='redraw the plot every this many timesteps (default 12)')
parser.add_argument('--dt', type=float, default=None,
                    help='timestep in seconds (default: the model default, reduced if needed for stability)')
args = parser.parse_args()

# the timestep must be chosen before the model modules are imported, as
# they read it from claude_constants when imported. The stable limit is
# about 2 s per km of the closest distance between pixel centres.
points = [(math.sin(colat) * math.cos(lon), math.sin(colat) * math.sin(lon), math.cos(colat))
          for lon, colat in fibonacci(args.points)]
closest_km = cKDTree(points).query(points, 2)[0][:, 1].min() * claude_constants.PLANETARY_RADIUS / 1000
if args.dt is None:
    # (a whole number of minutes, at most the default)
    args.dt = min(claude_constants.DT, 60 * math.floor(2.0 * closest_km / 60))
claude_constants.DT = args.dt

import matplotlib.pyplot as plt
import grid
import simulation
from claude_constants import DAY
from claude_plotting import plotting_init, zonal_visualisation

atmosphere = grid.build_atmosphere(args.points, n_levels=args.levels)
print(f'running {args.days:g} days with DT = {args.dt:.0f} s')
fig = plotting_init('CLAuDE')
fig.set_size_inches((10, 6))

sun_lon, t, step, start = 0.0, 0.0, 0, time.time()
while t < args.days * DAY:
    with contextlib.redirect_stdout(io.StringIO()):     # (run() prints the pressure range every step)
        sun_lon, t, _ = simulation.run(sun_lon, t, atmosphere, None)
    step += 1
    if step % args.plot_every == 0:
        atmosphere.fetch_temps()
        zonal_visualisation(fig, atmosphere, t)
    if step % int(10 * DAY / args.dt) == 0:
        print(f'day {t / DAY:.0f}: {(time.time() - start) / 60:.1f} minutes')
    if not plt.fignum_exists(fig.number):      # window closed: stop
        break
print(f'finished {t / DAY:.1f} days in {(time.time() - start) / 60:.1f} minutes')
plt.ioff()
plt.show()      # keep the final plot open
