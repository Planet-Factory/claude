'''A whole model run, as set up in a settings file (see settings.toml):

    run = ModelRun(settings)
    while not run.finished:
        run.step()

ModelRun builds the grid (or loads a saved state), steps the model forward,
switches from the spin-up grid to the full grid when the spin-up is over,
and saves the state (and pictures of the plot) at regular intervals. It is
used by main.py, and by the GUI (gui.py).'''
import os
import time as timer

import matplotlib.pyplot as plt
import numpy as np

import claude_constants as constants
import grid
import regrid
import run_settings
import saving
import simulation
from claude_plotting import plotting, zonal_visualisation
from globe_plot import GlobeView


class ModelRun:

    def __init__(self, settings, log=print, settings_folder=None):
        self.settings = settings
        self.log = log
        # (the terrain's pictures are looked for here, if their paths are relative)
        self.settings_folder = settings_folder
        self.terrain = run_settings.terrain_or_none(settings)
        self.terrain_points = int(settings['terrain']['extra_points']) \
            if self.terrain is not None and self.terrain['seas'] != 'everywhere' else 0
        run_settings.apply_physics(settings)
        run_settings.apply_grid(settings)
        self.end_time = settings['run']['days'] * constants.DAY
        self.switch_time = settings['spin_up']['days'] * constants.DAY
        self.save_interval = settings['output']['save_every_days'] * constants.DAY
        self.steps = 0
        self.started = timer.time()
        self.last_saved = None      # model time of the last save

        if settings['run']['start_from']:
            path = settings['run']['start_from']
            self.atmosphere, self.time, self.sun_lon = saving.load_state(path)
            self.log(f'Carrying on from {path}, at day {self.time / constants.DAY:.1f}')
            # if the saved state isn't on the grid set in [grid], move onto it
            # at the end of the spin-up, or straight away if that has passed
            if self.on_full_grid():
                self.switch_time = None
            elif self.time >= self.switch_time:
                self.switch_to_full_grid()
        else:
            spin_up = settings['spin_up']['days'] > 0
            source = settings['spin_up'] if spin_up else settings['grid']
            if spin_up:
                self.log(f'Spinning up for {settings["spin_up"]["days"]:g} days on a grid of '
                         f'{source["points"]} points and {source["levels"]} layers')
            # (with terrain: sampled on the spin-up grid too, but extra
            # pixels for it only on the full grid)
            self.atmosphere = grid.build_atmosphere(int(source['points']), n_levels=int(source['levels']),
                                                    dt=self.timestep(), terrain=self.terrain,
                                                    terrain_points=0 if spin_up else self.terrain_points,
                                                    settings_folder=self.settings_folder)
            self.time, self.sun_lon = 0.0, 0.0
            if not spin_up:
                self.switch_time = None
            elif self.terrain is not None:
                # a shallower sea while spinning up (see SPIN_UP_SEA_FRACTION)
                import land_sea_processes
                self.atmosphere.sea_depth_fraction = constants.SPIN_UP_SEA_FRACTION
                land_sea_processes.surface_properties(self.atmosphere)

        # the next time the state is saved
        self.next_save = None
        if self.save_interval > 0:
            self.next_save = (self.time // self.save_interval + 1) * self.save_interval

    @property
    def finished(self):
        return self.time >= self.end_time - 1e-6

    @property
    def day(self):
        return self.time / constants.DAY

    def timestep(self):
        timestep = self.settings['grid']['timestep']
        return None if timestep == 'auto' else float(timestep)

    def on_full_grid(self):
        recipe = self.atmosphere.recipe
        return recipe['n_points'] == int(self.settings['grid']['points']) and \
            recipe['n_levels'] == int(self.settings['grid']['levels']) and \
            np.allclose(self.atmosphere.interfaces, grid.level_interfaces(int(self.settings['grid']['levels']),
                                                                         grid.LEVEL_SPACING)) and \
            recipe.get('terrain_points', 0) == self.terrain_points

    def step(self):
        '''one timestep, then switch grid / save the state if it is time to'''
        self.sun_lon, self.time, timings = simulation.run(
            self.sun_lon, self.time, self.atmosphere, None, collect_lists=False)
        self.steps += 1
        if self.switch_time is not None and self.time >= self.switch_time - 1e-6:
            self.switch_to_full_grid()
        if self.next_save is not None and self.time >= self.next_save - 1e-6:
            self.save()
            self.next_save += self.save_interval
        return timings

    def switch_to_full_grid(self):
        full = self.settings['grid']
        extra = f' (+ {self.terrain_points} for the terrain)' if self.terrain_points else ''
        self.log(f'Day {self.day:.1f}: moving onto the full grid (set in [grid]): {full["points"]} points{extra} '
                 f'and {full["levels"]} layers')
        self.atmosphere = regrid.change_resolution(self.atmosphere, int(full['points']), n_levels=int(full['levels']),
                                                   seed_noise=float(self.settings['spin_up']['seed_noise']),
                                                   terrain=self.terrain, terrain_points=self.terrain_points,
                                                   settings_folder=self.settings_folder)
        if self.timestep() is not None:
            self.atmosphere.dt = self.timestep()
        self.switch_time = None

    def save(self, path=None):
        '''save the state (by default in the output folder, named by the day)'''
        output = self.settings['output']
        if path is None:
            os.makedirs(output['folder'], exist_ok=True)
            path = os.path.join(output['folder'], f'state_day{self.day:06.1f}.npz')
        saving.save_state(path, self.atmosphere, self.time, self.sun_lon)
        self.last_saved = self.time
        self.log(f'Day {self.day:.1f}: saved {path}  ({(timer.time() - self.started) / 60:.1f} minutes so far)')
        if output['save_plots'] and output['plot'] != 'none' and plt.get_fignums():
            plt.savefig(path.replace('.npz', '.png'), dpi=100)
        return path

    def outline(self):
        '''the outline of the terrain to draw on maps (terrain.outline: from
        the pictures; or, without them, from the model's own pixels), or None
        for a flat planet with no seas. Worked out once'''
        if not hasattr(self, '_outline'):
            self._outline = None
            fields = self.atmosphere.pixel_fields
            if self.terrain is not None and self.terrain['height_map'] and self.terrain['seas'] != 'everywhere':
                import terrain
                try:
                    self._outline = terrain.outline(self.terrain, self.settings_folder)
                except (OSError, ValueError):
                    self._outline = None
            if self._outline is None and (fields.surface_height.any() or fields.land_fraction.min() < 1):
                from claude_plotting import outline_from_atmosphere
                self._outline = outline_from_atmosphere(self.atmosphere)
        return self._outline

    def plot(self, fig):
        '''draw the plot chosen in the settings'''
        kind = self.settings['output']['plot']
        if kind == 'zonal':
            self.atmosphere.fetch_temps()
            zonal_visualisation(fig, self.atmosphere, self.time)
        elif kind == 'map':
            # geopotential and winds in the middle layer
            plt.figure(fig.number)
            plotting(fig, self.atmosphere, self.time, plot_index=self.atmosphere.n_levels // 2, outline=self.outline())
        elif kind == 'globe':
            # geopotential and winds in the middle layer, on a globe that can be
            # turned with the mouse (kept between redraws, given new values)
            if getattr(self, 'globe', None) is None or self.globe.fig is not fig:
                fig.clf()
                self.globe = GlobeView(fig)
                self.globe.set_outline(self.outline())
            if not self.globe.dragging:
                self.globe.update(self.atmosphere, self.time, 'geopotential height', self.atmosphere.n_levels // 2)
            plt.pause(0.01)
