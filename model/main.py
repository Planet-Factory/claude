'''Runs CLAuDE, as set up in a settings file (see settings.toml):

    python main.py                    reads settings.toml (next to this file)
    python main.py my_run.toml        reads another settings file
    python main.py --gui              shows the settings in a window, to check
                                      or change them, then runs in the window

The model state is saved regularly (see [output] in the settings), and a
saved state can be carried on from later (run.start_from).'''
import argparse
import math
import os
import time

import run_settings

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument('settings', nargs='?', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), 'settings.toml'),
                    help='settings file (default: settings.toml)')
parser.add_argument('--gui', dest='use_gui', action='store_true', help='use the graphical interface')
args = parser.parse_args()

settings = run_settings.load(args.settings)
# the planet's constants (read by the model whenever it uses them)
run_settings.apply_planet(settings)

if args.use_gui:
    from gui import gui
    gui(settings, args.settings)
else:
    import matplotlib.pyplot as plt
    from claude_plotting import plotting_init
    from model_run import ModelRun

    run = ModelRun(settings, settings_folder=os.path.dirname(os.path.abspath(args.settings)))
    output = settings['output']
    figure = plotting_init('CLAuDE') if output['plot'] != 'none' else None
    if figure is not None:
        figure.set_size_inches((10, 6))
    next_report = math.floor(run.day)
    last_plot = time.perf_counter()

    while not run.finished:
        run.step()
        # redraw by real time (drawing is slow), not every so many steps
        if figure is not None and time.perf_counter() - last_plot >= output['plot_every_seconds']:
            run.plot(figure)
            last_plot = time.perf_counter()
            if not plt.fignum_exists(figure.number):        # window closed: stop
                print(f'Plot window closed: stopping at day {run.day:.1f}')
                break
        if run.day >= next_report:
            print(f'day {run.day:.1f}')
            next_report = math.floor(run.day) + 1

    if run.finished:
        print(f'Finished {run.day:.1f} days')
    if output['save_every_days'] > 0 and run.last_saved != run.time:
        run.save()      # the final state
    if figure is not None and plt.fignum_exists(figure.number):
        plt.ioff()
        plt.show()      # keep the final plot open
