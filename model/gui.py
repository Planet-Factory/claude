'''A graphical interface for CLAuDE: python main.py --gui

The first window shows the run settings (from the settings file), which can
be changed before starting, or saved as a new settings file. The second runs
the model, with a live plot, and buttons to run, pause, step, and save the
model state.'''
import copy
import os
import time
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import warnings

import matplotlib
# the plots are shown inside the GUI's own window (FigureCanvasTkAgg below),
# so pyplot draws off-screen; otherwise each plot would also open a window
# of its own
matplotlib.use('Agg')
warnings.filterwarnings('ignore', message='.*(non-interactive|non-GUI backend).*')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

import run_settings
from grid import BOUNDARY_FIELDS, PIXEL_FIELDS
import simulation
import claude_constants as constants
from claude_plotting import MAP_VARIABLES, layer_description, plot_voxel, plotting_init, zonal_visualisation, plotting
from globe_plot import GlobeView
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
    ('output', 'plot_every_seconds', 'Redraw the plot at most every ... seconds', 'float'),
    ('physics', 'advect_temperature', 'Winds carry heat sideways', 'bool'),
    ('physics', 'horizontal_advection_order', 'Advection scheme order (1 or 2)', [1, 2]),
    ('physics', 'convective_adjustment', 'Convective adjustment', 'bool'),
    ('physics', 'momentum_scheme', 'Wind scheme', list(run_settings.MOMENTUM_SCHEMES)),
    ('physics', 'sponge', 'Sponge near the lid damps', list(run_settings.SPONGE_TYPES)),
]

# the planet's settings, in the second tab: (name, label, explanation)
PLANET_FORM = [
    ('radius', 'Radius (m)', 'Earth: 6.4e6'),
    ('day_length', 'Length of day (hours)', 'sunrise to sunrise. Earth: 24'),
    ('year_length', 'Length of year (days)', "in this planet's days. Earth: 365.25"),
    ('axial_tilt', 'Axial tilt (degrees)', 'gives the seasons; 0: none. Earth: 23.5'),
    ('gravity', 'Gravity (m/s2)', 'Earth: 9.81'),
    ('star_brightness', 'Sunlight (W/m2)', 'arriving where the sun is overhead, before reflection. Earth: 1361'),
    ('albedo', 'Albedo (0-1)', 'fraction of sunlight reflected back to space. Earth: 0.3'),
    ('greenhouse_equator', 'Greenhouse effect at the equator', 'how opaque the air is to heat radiation. Earth: 6'),
    ('greenhouse_poles', 'Greenhouse effect at the poles', 'Earth: 1.5'),
    ('surface_pressure', 'Surface pressure (hPa)', 'how much air the planet has. Earth: 1013'),
]


# the window icon (a globe), next to this file (and bundled with the stand-alone program)
ICON = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'claude_icon.ico')


def set_icon(window):
    if os.path.exists(ICON):
        try:
            window.iconbitmap(ICON)
        except tk.TclError:
            pass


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
        self.settings_path = settings_path
        self.master.title('CLAuDE: run settings')
        center_window(self.master, 680, 680)

        tk.Label(self, text=f'Settings from {os.path.basename(settings_path)}', font=('', 11, 'bold')).pack(pady=(10, 5))
        # two tabs: the run, and the planet
        tabs = ttk.Notebook(self)
        tabs.pack(fill=tk.BOTH, expand=1, padx=10)
        run_tab, planet_tab = tk.Frame(tabs), tk.Frame(tabs)
        tabs.add(run_tab, text='  Run  ')
        tabs.add(planet_tab, text='  Planet  ')

        self.variables = {}
        for row, (section, name, label, kind) in enumerate(FORM):
            tk.Label(run_tab, text=label, anchor='w').grid(row=row, column=0, sticky='w', padx=10, pady=2)
            value = self.settings[section][name]
            if kind == 'bool':
                variable = tk.BooleanVar(value=bool(value))
                tk.Checkbutton(run_tab, variable=variable).grid(row=row, column=1, sticky='w')
            elif isinstance(kind, list):
                variable = tk.StringVar(value=str(value))
                ttk.Combobox(run_tab, textvariable=variable, values=[str(v) for v in kind], width=12,
                             state='readonly').grid(row=row, column=1, sticky='w')
            else:
                variable = tk.StringVar(value=str(value))
                tk.Entry(run_tab, textvariable=variable, width=30 if kind == 'file' else 14).grid(row=row, column=1, sticky='w')
                if kind == 'file':
                    tk.Button(run_tab, text='Browse...', command=lambda v=variable: self.browse(v)).grid(row=row, column=2)
            self.variables[(section, name)] = (variable, kind)

        tk.Label(planet_tab, text='The planet the model simulates (Earth is the default)', fg='grey30').grid(
            row=0, column=0, columnspan=3, sticky='w', padx=10, pady=(10, 6))
        for row, (name, label, explanation) in enumerate(PLANET_FORM, start=1):
            tk.Label(planet_tab, text=label, anchor='w').grid(row=row, column=0, sticky='w', padx=10, pady=4)
            variable = tk.StringVar(value=f"{self.settings['planet'][name]:g}")
            tk.Entry(planet_tab, textvariable=variable, width=14).grid(row=row, column=1, sticky='w')
            tk.Label(planet_tab, text=explanation, fg='grey40', anchor='w').grid(row=row, column=2, sticky='w', padx=10)
            self.variables[('planet', name)] = (variable, 'float')
        tk.Button(planet_tab, text='Reset to Earth', command=self.reset_planet).grid(
            row=len(PLANET_FORM) + 1, column=0, sticky='w', padx=10, pady=12)

        buttons = tk.Frame(self)
        buttons.pack(pady=10)
        tk.Button(buttons, text='Start run', command=self.start).pack(side=tk.LEFT, padx=10)
        tk.Button(buttons, text='Save these settings as...', command=self.save_as).pack(side=tk.LEFT, padx=10)
        self.pack(fill=tk.BOTH, expand=1)

    def reset_planet(self):
        for name, value in run_settings.DEFAULTS['planet'].items():
            self.variables[('planet', name)][0].set(f'{value:g}')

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
        # the planet's constants are read by the model whenever it uses them,
        # so a different planet takes effect straight away
        run_settings.apply_planet(settings)
        self.destroy()
        SimulationWindow(self.master, settings, self.settings_path)


class SimulationWindow(tk.Frame):
    '''runs the model, with a live plot'''

    def __init__(self, master, settings, settings_path='settings.toml'):
        super().__init__(master)
        self.master = master
        self.settings_path = settings_path
        self.master.title('CLAuDE: run')
        # most of the screen, so the plot can be as large as possible
        center_window(self.master, min(1700, int(0.9*self.master.winfo_screenwidth())),
                      int(0.88*self.master.winfo_screenheight()))
        self.settings = settings
        self.running = False
        self.previous = None

        self.run = ModelRun(settings, log=self.log)

        self.setup_control_frame()
        # (the pixel row goes at the bottom, before the plot takes the rest of the window)
        self.setup_pixel_info_frame()
        self.draw_figure_on_canvas()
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
        tk.Label(controls, textvariable=self.status, font=('', 10, 'bold')).grid(row=0, column=0, columnspan=6, pady=(8, 0))
        self.message = tk.StringVar()
        tk.Label(controls, textvariable=self.message, fg='grey30').grid(row=1, column=0, columnspan=6)
        for column, (text, command) in enumerate([('Run', self.start), ('Pause', self.pause),
                                                  ('Step forwards', self.step_forwards),
                                                  ('Step backwards (once only)', self.step_backwards),
                                                  ('Save state', self.save_state),
                                                  ('Back to settings', self.back_to_settings)]):
            tk.Button(controls, text=text, command=command).grid(row=2, column=column, padx=8, pady=8)
        self.timings = tk.StringVar(value='Calculation timings will appear here...')
        tk.Label(controls, textvariable=self.timings, justify='left').grid(row=3, column=0, columnspan=6)

    def setup_pixel_info_frame(self):
        frame = tk.Frame(self.master)
        frame.pack(side=tk.BOTTOM, fill=tk.X)
        tk.Label(frame, text='Select pixel:').grid(row=0, column=0, padx=10, pady=5)
        self.pixel_selection = tk.StringVar(value='0')
        self.pixel_selector = ttk.Combobox(frame, textvariable=self.pixel_selection, width=8)
        self.pixel_selector.grid(row=0, column=1, padx=10, pady=5)
        tk.Button(frame, text='Inspect pixel', command=lambda: PixelInfoWindow(
            self.master, self.atmosphere, self.pixel_selection)).grid(row=0, column=2, padx=10, pady=5)
        self.update_pixel_list()

    def update_pixel_list(self):
        self.pixel_selector['values'] = [pixel.name for pixel in self.atmosphere.pixels]
        # (the layers too: the number of layers can change after a spin-up)
        if hasattr(self, 'layer_selector'):
            self.update_layer_list()

    def update_layer_list(self):
        self.layer_names = [layer_description(self.atmosphere, k) for k in range(self.atmosphere.n_levels)]
        self.layer_selector['values'] = self.layer_names
        if self.layer_selection.get() not in self.layer_names:
            self.layer_selection.set(self.layer_names[self.atmosphere.n_levels // 2])

    def draw_figure_on_canvas(self):
        self.fig = plotting_init('main_sim')
        frame = tk.Frame(self.master)
        frame.pack(fill=tk.BOTH, expand=1)
        selector = tk.Frame(frame)
        selector.pack()
        # what to plot: 'none' is fastest (nothing is drawn while running);
        # for the map and the globe, which variable and which layer
        self.plot_types = ['none', 'zonal', 'map', 'globe']
        self.plot_selection = tk.StringVar(value=self.settings['output']['plot'])
        self.variable_selection = tk.StringVar(value='geopotential height')
        self.layer_selection = tk.StringVar()
        tk.Label(selector, text='Plot:').pack(side=tk.LEFT)
        plot_selector = ttk.Combobox(selector, textvariable=self.plot_selection, values=self.plot_types,
                                     state='readonly', width=8)
        plot_selector.pack(side=tk.LEFT, padx=(5, 15))
        tk.Label(selector, text='Map of:').pack(side=tk.LEFT)
        self.variable_selector = ttk.Combobox(selector, textvariable=self.variable_selection,
                                              values=list(MAP_VARIABLES), state='readonly', width=20)
        self.variable_selector.pack(side=tk.LEFT, padx=(5, 15))
        tk.Label(selector, text='in').pack(side=tk.LEFT)
        self.layer_selector = ttk.Combobox(selector, textvariable=self.layer_selection, state='readonly', width=32)
        self.layer_selector.pack(side=tk.LEFT, padx=5)
        self.update_layer_list()
        self.last_plot = 0.0         # when the plot was last drawn (time.perf_counter())
        self.layout = None           # (what was drawn, its axes' positions): see plot()
        self.globe = None            # the GlobeView, while the globe is shown
        tk.Button(selector, text='Redraw', command=self.plot).pack(side=tk.LEFT, padx=15)
        for combobox in (plot_selector, self.variable_selector, self.layer_selector):
            combobox.bind('<<ComboboxSelected>>', lambda event: self.plot())

        self.canvas = FigureCanvasTkAgg(self.fig, master=frame)
        NavigationToolbar2Tk(self.canvas, frame).update()
        # (the plot fills the rest of the window, and grows with it)
        self.canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=1)
        self.plot()

    def plot(self):
        kind = self.plot_selection.get()
        is_map = kind in ('map', 'globe')
        self.variable_selector.configure(state='readonly' if is_map else 'disabled')
        self.layer_selector.configure(state='readonly' if is_map and self.variable_selection.get() != 'surface pressure'
                                      else 'disabled')
        variable = self.variable_selection.get()
        layer = self.layer_names.index(self.layer_selection.get())
        # the globe keeps its plot objects, and just gives them new values
        # (much quicker than drawing it again from scratch)
        if kind == 'globe' and self.globe is not None:
            if self.globe.dragging:     # (shown when the mouse is let go)
                return
            self.globe.update(self.atmosphere, self.run.time, variable, layer)
            self.canvas.draw_idle()
            self.last_plot = time.perf_counter()
            return
        # other plots start on a clean figure
        if self.globe is not None:
            self.globe.disconnect()
            self.globe = None
        plt.figure(self.fig.number)
        self.fig.clf()
        if kind == 'globe':
            self.globe = GlobeView(self.fig)
            self.globe.update(self.atmosphere, self.run.time, variable, layer)
        elif kind == 'zonal':
            self.atmosphere.fetch_temps()
            zonal_visualisation(self.fig, self.atmosphere, self.run.time)
        elif is_map:
            plotting(self.fig, self.atmosphere, self.run.time, variable=variable, plot_index=layer)
        else:
            self.fig.text(0.5, 0.5, 'Plotting is switched off (fastest).\nChoose "zonal", "map" or "globe" above to see the model.',
                          ha='center', va='center', fontsize=12, color='grey')
        if kind not in ('none', 'globe'):      # (the globe arranges itself)
            self.fit_layout(kind)
        self.canvas.draw_idle()
        self.last_plot = time.perf_counter()

    def fit_layout(self, kind):
        '''arrange the plot to fill the figure. Working this out (tight_layout)
        is slow, so it is done once, and the same positions reused while the
        same kind of plot is redrawn at the same size'''
        what = (kind, self.variable_selection.get() if kind != 'zonal' else None,
                tuple(self.fig.get_size_inches()))
        axes = self.fig.get_axes()
        if self.layout is not None and self.layout[0] == what and len(self.layout[1]) == len(axes):
            for ax, position in zip(axes, self.layout[1]):
                ax.set_position(position)
        else:
            self.fig.tight_layout()
            self.layout = (what, [ax.get_position() for ax in axes])

    def show_status(self):
        recipe = self.atmosphere.recipe
        stage = ''
        if self.run.switch_time is not None:
            stage = f'  (spinning up until day {self.run.switch_time / constants.DAY:.1f})'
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
        # redraw by real time, not every so many steps: drawing takes ~0.2 s,
        # which on a small grid is as long as ~10 steps
        if self.plot_selection.get() != 'none' and \
                time.perf_counter() - self.last_plot >= self.settings['output']['plot_every_seconds']:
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

    def back_to_settings(self):
        '''stop this run (offering to save it first) and go back to the
        settings window, filled in with this run's settings'''
        self.running = False
        if self.run.steps > 0 and self.run.last_saved != self.run.time:
            answer = messagebox.askyesnocancel(
                'CLAuDE', f'Save the state of this run (day {self.run.day:.1f}) before leaving it?\n'
                          '(A saved state can be carried on from later.)')
            if answer is None:          # cancel: stay on this run
                return
            if answer:
                self.save_state()
        plt.close(self.fig)
        for widget in self.master.winfo_children():
            if not isinstance(widget, tk.Menu):
                widget.destroy()
        SettingsWindow(self.master, self.settings, self.settings_path)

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
        set_icon(self.master)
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
        canvas.draw()


def gui(settings=None, settings_path='settings.toml'):
    global root
    if settings is None:
        settings = run_settings.load()
    root = tk.Tk()
    set_icon(root)
    menu = tk.Menu(root)
    menu.add_command(label='Exit', command=kill_all)
    root.config(menu=menu)
    SettingsWindow(root, settings, settings_path)
    root.mainloop()


def kill_all():
    for widget in root.winfo_children():
        widget.destroy()
    root.destroy()
