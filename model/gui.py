'''A graphical interface for CLAuDE: python main.py --gui

The first window shows the run settings (from the settings file), which can
be changed before starting, or saved as a new settings file. The second runs
the model, with a live plot, and buttons to run, pause, step, and save the
model state.'''
import copy
import os
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

import run_settings
from grid import BOUNDARY_FIELDS, PIXEL_FIELDS
import simulation
from claude_constants import DAY
from claude_plotting import (advection_diagnostic_plotting, plot_voxel, plotting_init, pixel_boundaries_viz,
                             visualise_pixels, zonal_visualisation, plotting)
from model_run import ModelRun

# the settings shown in the settings window: (section, name, label, kind)
# where kind is 'int', 'float', 'text', 'file', 'bool' or a list of choices
FORM = [
    ('grid', 'points', 'Number of pixels', 'int'),
    ('grid', 'levels', 'Number of layers', 'int'),
    ('grid', 'timestep', 'Timestep (seconds, or "auto")', 'text'),
    ('run', 'days', 'Length of run (days, including spin-up)', 'float'),
    ('run', 'start_from', 'Carry on from a saved state (blank: start afresh)', 'file'),
    ('spin_up', 'days', 'Spin-up: days on a cheaper grid first (0: none)', 'float'),
    ('spin_up', 'points', 'Spin-up: number of pixels', 'int'),
    ('spin_up', 'levels', 'Spin-up: number of layers', 'int'),
    ('spin_up', 'seed_noise', 'Spin-up: noise added when switching (K)', 'float'),
    ('output', 'folder', 'Folder for saved states', 'text'),
    ('output', 'save_every_days', 'Save the state every ... days (0: never)', 'float'),
    ('output', 'save_plots', 'Save a picture of the plot with each state', 'bool'),
    ('output', 'plot', 'Plot', list(run_settings.PLOT_TYPES)),
    ('output', 'plot_every_steps', 'Redraw the plot every ... timesteps', 'int'),
    ('physics', 'advect_temperature', 'Winds carry heat sideways', 'bool'),
    ('physics', 'horizontal_advection_order', 'Advection scheme order (1 or 2)', [1, 2]),
    ('physics', 'convective_adjustment', 'Convective adjustment', 'bool'),
]


def center_window(window, width, height):
    x = (window.winfo_screenwidth() // 2) - (width // 2)
    y = (window.winfo_screenheight() // 2) - (height // 2)
    window.geometry(f'{width}x{height}+{x}+{y}')


class SettingsWindow(tk.Frame):
    '''the run settings, to check or change before starting'''

    def __init__(self, master, settings, settings_path):
        super().__init__(master)
        self.master = master
        self.settings = copy.deepcopy(settings)
        self.master.title('CLAuDE: run settings')
        center_window(self.master, 640, 640)

        tk.Label(self, text=f'Settings from {os.path.basename(settings_path)}', font=('', 11, 'bold')).grid(
            row=0, column=0, columnspan=3, pady=(10, 5))
        self.variables = {}
        for row, (section, name, label, kind) in enumerate(FORM, start=1):
            tk.Label(self, text=label, anchor='w').grid(row=row, column=0, sticky='w', padx=10, pady=2)
            value = self.settings[section][name]
            if kind == 'bool':
                variable = tk.BooleanVar(value=bool(value))
                tk.Checkbutton(self, variable=variable).grid(row=row, column=1, sticky='w')
            elif isinstance(kind, list):
                variable = tk.StringVar(value=str(value))
                ttk.Combobox(self, textvariable=variable, values=[str(v) for v in kind], width=12,
                             state='readonly').grid(row=row, column=1, sticky='w')
            else:
                variable = tk.StringVar(value=str(value))
                tk.Entry(self, textvariable=variable, width=30 if kind == 'file' else 14).grid(row=row, column=1, sticky='w')
                if kind == 'file':
                    tk.Button(self, text='Browse...', command=lambda v=variable: self.browse(v)).grid(row=row, column=2)
            self.variables[(section, name)] = (variable, kind)

        planet = self.settings['planet']
        tk.Label(self, justify='left', fg='grey30', text=(
            f'Planet: radius {planet["radius"]:g} m, day {planet["day_length"]:g} hours, gravity {planet["gravity"]:g} m/s2, '
            f'sunlight {planet["star_brightness"]:g} W/m2\n(the planet can only be changed in the settings file)')
        ).grid(row=len(FORM) + 1, column=0, columnspan=3, padx=10, pady=8, sticky='w')

        buttons = tk.Frame(self)
        buttons.grid(row=len(FORM) + 2, column=0, columnspan=3, pady=10)
        tk.Button(buttons, text='Start run', command=self.start).pack(side=tk.LEFT, padx=10)
        tk.Button(buttons, text='Save these settings as...', command=self.save_as).pack(side=tk.LEFT, padx=10)
        self.pack(fill=tk.BOTH, expand=1)

    def browse(self, variable):
        path = filedialog.askopenfilename(filetypes=[('Saved model states', '*.npz'), ('All files', '*.*')])
        if path:
            variable.set(path)

    def read_form(self):
        '''the settings as entered (or None, after explaining any problem)'''
        settings = copy.deepcopy(self.settings)
        try:
            for (section, name), (variable, kind) in self.variables.items():
                value = variable.get()
                if kind == 'int' or kind == [1, 2]:
                    value = int(value)
                elif kind == 'float':
                    value = float(value)
                elif name == 'timestep' and value.strip() != 'auto':
                    value = float(value)
                settings[section][name] = value
            run_settings.check(settings, 'settings')
        except ValueError as error:
            messagebox.showerror('CLAuDE', f'Please check the settings:\n{error}')
            return None
        return settings

    def save_as(self):
        settings = self.read_form()
        if settings is None:
            return
        path = filedialog.asksaveasfilename(defaultextension='.toml', filetypes=[('Settings files', '*.toml')])
        if path:
            run_settings.save(settings, path)

    def start(self):
        settings = self.read_form()
        if settings is None:
            return
        self.destroy()
        SimulationWindow(self.master, settings)


class SimulationWindow(tk.Frame):
    '''runs the model, with a live plot'''

    def __init__(self, master, settings):
        super().__init__(master)
        self.master = master
        self.master.title('CLAuDE: run')
        center_window(self.master, 1000, 950)
        self.settings = settings
        self.running = False
        self.previous = None

        self.run = ModelRun(settings, log=self.log)

        self.setup_control_frame()
        self.draw_figure_on_canvas()
        self.setup_pixel_info_frame()
        self.pack()
        self.show_status()

    @property
    def atmosphere(self):
        return self.run.atmosphere

    def log(self, message):
        print(message)
        if hasattr(self, 'message'):
            self.message.set(message)

    def setup_control_frame(self):
        controls = tk.Frame(self.master)
        controls.pack(fill=tk.X)
        self.status = tk.StringVar()
        tk.Label(controls, textvariable=self.status, font=('', 10, 'bold')).grid(row=0, column=0, columnspan=5, pady=(8, 0))
        self.message = tk.StringVar()
        tk.Label(controls, textvariable=self.message, fg='grey30').grid(row=1, column=0, columnspan=5)
        for column, (text, command) in enumerate([('Run', self.start), ('Pause', self.pause),
                                                  ('Step forwards', self.step_forwards),
                                                  ('Step backwards (once only)', self.step_backwards),
                                                  ('Save state', self.save_state)]):
            tk.Button(controls, text=text, command=command).grid(row=2, column=column, padx=8, pady=8)
        self.timings = tk.StringVar(value='Calculation timings will appear here...')
        tk.Label(controls, textvariable=self.timings, justify='left').grid(row=3, column=0, columnspan=5)

    def setup_pixel_info_frame(self):
        frame = tk.Frame(self.master)
        frame.pack(fill=tk.X)
        tk.Label(frame, text='Select pixel:').grid(row=0, column=0, padx=10, pady=5)
        self.pixel_selection = tk.StringVar(value='0')
        self.pixel_selector = ttk.Combobox(frame, textvariable=self.pixel_selection, width=8)
        self.pixel_selector.grid(row=0, column=1, padx=10, pady=5)
        tk.Button(frame, text='Inspect pixel', command=lambda: PixelInfoWindow(
            self.master, self.atmosphere, self.pixel_selection)).grid(row=0, column=2, padx=10, pady=5)
        self.update_pixel_list()

    def update_pixel_list(self):
        self.pixel_selector['values'] = [pixel.name for pixel in self.atmosphere.pixels]

    def draw_figure_on_canvas(self):
        self.fig = plotting_init('main_sim')
        frame = tk.Frame(self.master)
        frame.pack(fill=tk.BOTH, expand=1)
        selector = tk.Frame(frame)
        selector.pack()
        tk.Label(selector, text='Plot:').pack(side=tk.LEFT)
        self.plot_types = ['zonal', 'map', 'pixels', 'boundaries', 'advection']
        self.plot_selection = tk.StringVar(value=self.settings['output']['plot']
                                           if self.settings['output']['plot'] != 'none' else 'zonal')
        ttk.Combobox(selector, textvariable=self.plot_selection, values=self.plot_types, state='readonly',
                     width=12).pack(side=tk.LEFT, padx=5)
        tk.Button(selector, text='Redraw', command=self.plot).pack(side=tk.LEFT, padx=5)
        self.canvas = FigureCanvasTkAgg(self.fig, master=frame)
        self.canvas.get_tk_widget().pack()
        self.canvas.draw()
        NavigationToolbar2Tk(self.canvas, frame).update()

    def plot(self):
        kind = self.plot_selection.get()
        # start each plot on a clean figure (some plots use 3D axes, others 2D)
        plt.figure(self.fig.number)
        self.fig.clf()
        if kind == 'zonal':
            self.atmosphere.fetch_temps()
            zonal_visualisation(self.fig, self.atmosphere, self.run.time)
        elif kind == 'map':
            plotting(self.fig, self.atmosphere, self.run.time, plot_index=self.atmosphere.n_levels // 2)
        elif kind == 'boundaries':
            pixel_boundaries_viz(self.atmosphere.pixels[int(self.pixel_selection.get())])
        elif kind == 'pixels':
            visualise_pixels(self.atmosphere, self.fig)
        elif kind == 'advection':
            advection_diagnostic_plotting(self.fig, self.atmosphere, int(self.pixel_selection.get()))
        self.canvas.draw_idle()

    def show_status(self):
        recipe = self.atmosphere.recipe
        stage = ''
        if self.run.switch_time is not None:
            stage = f'  (spinning up until day {self.run.switch_time / DAY:.1f})'
        self.status.set(f'Day {self.run.day:.2f} of {self.settings["run"]["days"]:g}   |   '
                        f'{len(self.atmosphere.pixels)} pixels, {recipe["n_levels"]} layers, '
                        f'timestep {self.atmosphere.dt:.0f} s{stage}')

    def one_step(self):
        n_pixels = len(self.atmosphere.pixels)
        timings = self.run.step()
        if len(self.atmosphere.pixels) != n_pixels:      # the grid has just changed
            self.update_pixel_list()
        self.show_status()
        self.show_timings(timings)

    def start(self):
        if not self.running:
            self.running = True
            self.keep_running()

    def keep_running(self):
        # one step at a time, through the window's event loop, so that the
        # window stays responsive (e.g. to the Pause button)
        if not self.running:
            return
        if self.run.finished:
            self.running = False
            self.log(f'Finished: day {self.run.day:.1f}')
            self.plot()
            return
        self.one_step()
        if self.run.steps % int(self.settings['output']['plot_every_steps']) == 0:
            self.plot()
        self.master.after(1, self.keep_running)

    def pause(self):
        self.running = False

    def step_forwards(self):
        # remember the state before the step: the model's variables (all
        # held in the Fields arrays), the time, and which grid it was on
        run, atmosphere = self.run, self.run.atmosphere
        fields = {(kind, name): getattr(getattr(atmosphere, kind), name).copy()
                  for kind, names in (('pixel_fields', PIXEL_FIELDS), ('boundary_fields', BOUNDARY_FIELDS))
                  for name in names}
        self.previous = (atmosphere, fields, run.time, run.sun_lon, run.switch_time, run.next_save, run.steps)
        self.one_step()
        self.plot()

    def step_backwards(self):
        if self.previous is None:
            self.log('Nothing to step back to (step forwards first)')
            return
        atmosphere, fields, *rest = self.previous
        for (kind, name), values in fields.items():
            getattr(getattr(atmosphere, kind), name)[:] = values
        self.run.atmosphere = atmosphere
        self.run.time, self.run.sun_lon, self.run.switch_time, self.run.next_save, self.run.steps = rest
        self.previous = None
        self.update_pixel_list()
        self.show_status()
        self.plot()

    def save_state(self):
        path = filedialog.asksaveasfilename(defaultextension='.npz', initialfile=f'state_day{self.run.day:06.1f}.npz',
                                            filetypes=[('Saved model states', '*.npz')])
        if path:
            self.run.save(path)

    def show_timings(self, timings):
        self.timings.set(
            f'Pixel updates: {timings[simulation.TIMING_ALL_PIXEL_UPDATES]:.3g} s   '
            f'(temperature {timings[simulation.TIMING_PIXEL_TEMP_UPDATES]:.3g} s, '
            f'geopotential {timings[simulation.TIMING_PIXEL_GEOPOTENTIAL_UPDATES]:.3g} s, '
            f'density {timings[simulation.TIMING_PIXEL_DENSITY_UPDATES]:.3g} s)')


class PixelInfoWindow(tk.Frame):
    def __init__(self, master, atmosphere, pixel_var):
        super().__init__()
        self.master = tk.Toplevel(master)
        self.atmosphere = atmosphere
        self.pixel_name = pixel_var.get()
        self.master.title(f'CLAuDE: Pixel Inspection for pixel {self.pixel_name}')
        center_window(self.master, 1000, 1000)
        self.fig = plotting_init('pixel_info')
        frame = tk.Frame(self.master)
        frame.pack(fill=tk.BOTH, expand=1)
        canvas = FigureCanvasTkAgg(self.fig, master=frame)
        canvas.get_tk_widget().pack()
        canvas.draw()
        NavigationToolbar2Tk(canvas, frame).update()
        plot_voxel(self.fig, self.atmosphere, int(self.pixel_name))


def gui(settings=None, settings_path='settings.toml'):
    global root
    if settings is None:
        settings = run_settings.load()
    root = tk.Tk()
    menu = tk.Menu(root)
    menu.add_command(label='Exit', command=kill_all)
    root.config(menu=menu)
    SettingsWindow(root, settings, settings_path)
    root.mainloop()


def kill_all():
    for widget in root.winfo_children():
        widget.destroy()
    root.destroy()
