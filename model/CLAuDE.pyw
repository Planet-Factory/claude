#!/usr/bin/env python3
'''Double-click to open the CLAuDE graphical interface (with no console
window). The same as python main.py --gui.

It reads settings.toml from the folder it is in (or, if there isn't one, the
default settings), and saves output there. Needs Python 3.11 or later with the
packages in pyproject.toml - or use the stand-alone program built by
build_app.py, which needs nothing installed.'''
import os
import sys
import traceback


def show_error(message):
    import tkinter as tk
    from tkinter import messagebox
    root = tk.Tk()
    root.withdraw()
    messagebox.showerror('CLAuDE', message)
    root.destroy()


def self_test(folder):
    '''CLAuDE_model.exe --self-test: checks that the model works (e.g. that the
    stand-alone program includes everything it needs), writing the result to
    self_test.txt'''
    lines = []
    try:
        import io, contextlib, tempfile
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        import grid, simulation, saving, regrid
        from claude_plotting import plotting, zonal_visualisation
        from globe_plot import GlobeView
        with contextlib.redirect_stdout(io.StringIO()):
            atmosphere = grid.build_atmosphere(150)
            sun_lon, time = 0.0, 0.0
            for _ in range(20):
                sun_lon, time, _ = simulation.run(sun_lon, time, atmosphere, None)
            atmosphere = regrid.change_resolution(atmosphere, 200)
            path = os.path.join(tempfile.mkdtemp(), 'state.npz')
            saving.save_state(path, atmosphere, time, sun_lon)
            atmosphere, time, sun_lon = saving.load_state(path)
            figure = plt.figure()
            zonal_visualisation(figure, atmosphere, time)
            plotting(figure, atmosphere, time, atmosphere.n_levels // 2)
            figure.clf()
            GlobeView(figure).update(atmosphere, time, 'temperature', atmosphere.n_levels // 2)
        lines.append(f'OK: built a grid, ran 20 timesteps, changed resolution, saved, loaded and plotted '
                     f'(air temperatures {atmosphere.pixel_fields.air_temp.min():.0f}-{atmosphere.pixel_fields.air_temp.max():.0f} K)')
        # terrain from the bundled Earth maps (as examples/earth.toml), with
        # extra pixels for it, and the GUI's Terrain tab
        import run_settings, terrain_gui  # noqa: F401
        earth = dict(run_settings.DEFAULTS['terrain'], height_map='maps/earth_height.png', height_of_black=0.0,
                     height_of_white=6890.0, seas='land map', land_map='maps/earth_land.png')
        with contextlib.redirect_stdout(io.StringIO()):
            atmosphere = grid.build_atmosphere(150, terrain=earth, terrain_points=20, settings_folder=folder)
            sun_lon, time = 0.0, 0.0
            for _ in range(10):
                sun_lon, time, _ = simulation.run(sun_lon, time, atmosphere, None)
        fields = atmosphere.pixel_fields
        lines.append(f'OK: terrain from the Earth maps on {len(atmosphere.pixels)} pixels: highest pixel '
                     f'{fields.surface_height.max():.0f} m, land {(fields.land_fraction*atmosphere.pixel_area).sum()/atmosphere.pixel_area.sum():.0%}; '
                     f'ran 10 timesteps, with water (vapour up to {1000*fields.humidity.max():.2f} g/kg)')
    except Exception:
        lines.append('FAILED:\n' + traceback.format_exc())
    with open(os.path.join(folder, 'self_test.txt'), 'w') as file:
        file.write('\n'.join(lines) + '\n')


def main():
    # the folder this program is in (for the stand-alone program, the folder
    # holding CLAuDE_model.exe); settings are read from, and output saved to, here
    if getattr(sys, 'frozen', False):
        folder = os.path.dirname(sys.executable)
    else:
        folder = os.path.dirname(os.path.abspath(__file__))
    os.chdir(folder)

    try:
        import run_settings
    except ImportError as error:
        show_error(f'CLAuDE could not start: {error}.\n\n'
                   'It needs Python 3.11 or later with numpy, scipy and matplotlib '
                   '(run uv sync from the repository root).')
        return

    if '--self-test' in sys.argv:
        self_test(folder)
        return

    path = os.path.join(folder, 'settings.toml')
    settings = run_settings.load(path if os.path.exists(path) else None)
    # the planet's constants (read by the model whenever it uses them)
    run_settings.apply_planet(settings)
    from gui import gui
    gui(settings, path)


if __name__ == '__main__':
    try:
        main()
    except Exception:
        show_error('CLAuDE stopped with an error:\n\n' + traceback.format_exc(limit=5))
