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

import numpy as np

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
from claude_plotting import MAP_VARIABLES, OVERLAYS, SURFACE_VARIABLES, layer_description, plotting_init, zonal_visualisation, plotting
from globe_plot import GlobeView
from model_run import ModelRun
from terrain_gui import TerrainTab



# the settings shown in the settings window: (section, name, label, kind)
# where kind is 'int', 'float', 'text', 'file', 'bool' or a list of choices
FORM = [
    ('grid', 'points', 'Number of pixels', 'int'),
    ('grid', 'levels', 'Number of layers', 'int'),
    ('grid', 'level_spacing', 'Spacing of the layers ("even", "stretched" or a list)', 'spacing'),
    ('grid', 'timestep', 'Timestep (seconds, or "auto")', 'text'),
    ('run', 'days', 'Length of run (days, including spin-up)', 'float'),
    ('run', 'start_from', 'Carry on from a saved state (blank: start afresh)', 'file'),
    ('run', 'cores', 'Most processor cores to use (or "auto")', 'text'),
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
    ('physics', 'sponge', 'Sponge near the lid damps', list(run_settings.SPONGE_TYPES)),
    ('physics', 'surface_drag', 'Friction of the ground on the wind', list(run_settings.DRAG_TYPES)),
    ('physics', 'moisture', 'Water (off: a dry run, faster)', 'bool'),
    ('physics', 'evaporation', '    Evaporation (from the sea and wet ground)', 'bool'),
    ('physics', 'condensation', '    Condensation and rain', 'bool'),
    ('physics', 'moist_convection', '    Moist convection (thunderstorms)', 'bool'),
    ('physics', 'clouds', '    Clouds (reflect sunlight)', 'bool'),
    ('physics', 'vapour_absorbs_sunlight', '    Water vapour absorbs sunlight', 'bool'),
    ('physics', 'convective_momentum_transport', '    Thunderstorms mix the wind (momentum transport)', 'bool'),
    ('physics', 'snow_on_land', '    Snow on land (brightens it; melts in spring)', 'bool'),
    ('physics', 'boundary_layer', 'Boundary layer (mixing near the ground)', 'bool'),
    ('physics', 'ocean_transport', 'Ocean heat transport (currents, upwelling)', 'bool'),
    ('physics', 'sea_ice_thermodynamics', 'Sea ice with latent heat (forms and melts gradually)', 'bool'),
    ('physics', 'ocean_overturning', 'Ocean overturning (warm seas to cold; latitudes: Earth-like)', list(run_settings.OVERTURNING_TYPES)),
    ('physics', 'overturning_strength', '    Overturning strength (Sv)', 'float'),
]

# the water processes: only used with water on (greyed out without it)
WATER_PROCESSES = ('evaporation', 'condensation', 'moist_convection', 'clouds', 'vapour_absorbs_sunlight',
                   'convective_momentum_transport', 'snow_on_land')

# the planet's settings, in the second tab: (name, label, explanation)
PLANET_FORM = [
    ('radius', 'Radius (m)', 'Earth: 6.4e6'),
    ('day_length', 'Length of day (hours)', 'sunrise to sunrise. Earth: 24'),
    ('year_length', 'Length of year (days)', "in this planet's days. Earth: 365.25"),
    ('axial_tilt', 'Axial tilt (degrees)', 'gives the seasons; 0: none. Earth: 23.5'),
    ('gravity', 'Gravity (m/s2)', 'Earth: 9.81'),
    ('star_brightness', 'Sunlight (W/m2)', 'arriving where the sun is overhead, before reflection. Earth: 1361'),
    ('albedo', 'Albedo, without clouds (0-1)', 'sunlight reflected to space, clouds included. Earth: 0.3'),
    ('surface_albedo', 'Albedo of the ground, with clouds (0-1)', 'ground and sea, under a clear sky. Earth: 0.13'),
    ('greenhouse', 'Greenhouse effect', 'computed (the default): from the gases and water vapour in each column of air; fixed: set below',
     list(run_settings.GREENHOUSE_TYPES)),
    ('greenhouse_gases', 'Greenhouse gases (x Earth)', "computed: CO2, methane etc., as a multiple of Earth's. Earth: 1.06 (the model's calibration)"),
    ('greenhouse_equator', 'Fixed greenhouse, equator', 'fixed: opacity to heat radiation. Earth: 7.5 (a dry planet: 6)'),
    ('greenhouse_poles', 'Fixed greenhouse, poles', 'fixed: Earth: 1.9 (a dry planet: 1.5)'),
    ('surface_pressure', 'Sea-level pressure (hPa)', 'how much air the planet has (less over mountains). Earth: 1013'),
]


# the window icon (a globe), next to this file (and bundled with the stand-alone program)
ICON = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'claude_icon.ico')


def capitalised(text):
    '''text with its first letter a capital (e.g. 'sea-level pressure' ->
    'Sea-level pressure'), for lists shown to the user'''
    return text[:1].upper() + text[1:]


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


class ScrolledTab(tk.Frame):
    '''a tab that scrolls when the window is too small for it. The widgets go
    in self.inside; call finish() once they are all there'''

    def __init__(self, master):
        super().__init__(master)
        self.canvas = tk.Canvas(self, highlightthickness=0, borderwidth=0)
        self.bars = [ttk.Scrollbar(self, orient='vertical', command=self.canvas.yview),
                     ttk.Scrollbar(self, orient='horizontal', command=self.canvas.xview)]
        self.canvas.configure(yscrollcommand=self.bars[0].set, xscrollcommand=self.bars[1].set)
        self.canvas.grid(row=0, column=0, sticky='nsew')
        self.bars[0].grid(row=0, column=1, sticky='ns')
        self.bars[1].grid(row=1, column=0, sticky='ew')
        self.rowconfigure(0, weight=1)
        self.columnconfigure(0, weight=1)
        self.inside = tk.Frame(self.canvas)
        self.canvas.create_window(0, 0, anchor='nw', window=self.inside)

    def finish(self):
        '''ask for the room the widgets need, and make the mouse wheel and the
        Tab key scroll'''
        self.inside.update_idletasks()
        width, height = self.inside.winfo_reqwidth(), self.inside.winfo_reqheight()
        self.canvas.configure(width=width, height=height, scrollregion=(0, 0, width, height))
        self.bind_scrolling(self.canvas)

    def bind_scrolling(self, widget):
        # (bound to each widget, and ending there, so that the wheel over a
        # drop-down list scrolls the tab rather than changing the setting)
        widget.bind('<MouseWheel>', lambda event: self.scroll(-1 if event.delta > 0 else 1))
        if widget.tk.call('tk', 'windowingsystem') == 'x11':
            widget.bind('<Button-4>', lambda event: self.scroll(-1))
            widget.bind('<Button-5>', lambda event: self.scroll(1))
        if tk.TkVersion >= 9:
            # (trackpads have an event of their own from Tk 9)
            widget.bind('<TouchpadScroll>', self.scroll_trackpad)
        # (only when the Tab key moves to the widget: <FocusIn> also comes from
        # clicks, and on returning to the window, when the tab should stay put)
        widget.bind('<<TraverseIn>>', self.show_widget, add='+')
        for child in widget.winfo_children():
            self.bind_scrolling(child)

    def scroll(self, direction):
        if self.canvas.yview() != (0.0, 1.0):
            self.canvas.yview_scroll(direction, 'units')
        return 'break'

    def scroll_trackpad(self, event):
        # (the event packs two signed 16-bit distances in pixels: x, then y)
        across, down = [((part & 0xffff) ^ 0x8000) - 0x8000 for part in (event.delta >> 16, event.delta)]
        self.canvas.xview_moveto((self.canvas.canvasx(0) - across)/self.inside.winfo_reqwidth())
        self.canvas.yview_moveto((self.canvas.canvasy(0) - down)/self.inside.winfo_reqheight())
        return 'break'

    def show_widget(self, event):
        '''scroll just far enough to show the widget that has the keyboard'''
        top = event.widget.winfo_rooty() - self.inside.winfo_rooty()
        bottom = top + event.widget.winfo_height()
        first = self.canvas.canvasy(0)
        shown, height = self.canvas.winfo_height(), self.inside.winfo_reqheight()
        if top < first:
            self.canvas.yview_moveto(top/height)
        elif bottom > first + shown:
            self.canvas.yview_moveto((bottom - shown)/height)


class SettingsWindow(tk.Frame):
    '''the run settings, to check or change before starting'''

    def __init__(self, master, settings, settings_path):
        super().__init__(master)
        self.master = master
        self.settings = copy.deepcopy(settings)
        self.settings_path = settings_path
        # (pictures for the terrain are looked for next to the settings file)
        self.settings_folder = os.path.dirname(os.path.abspath(settings_path))
        self.master.title('CLAuDE: run settings')

        tk.Label(self, text=f'Settings from {os.path.basename(settings_path)}', font=('', 11, 'bold')).pack(pady=(10, 5))
        # (packed before the tabs, so that they are never the part cut off)
        buttons = tk.Frame(self)
        buttons.pack(side=tk.BOTTOM, pady=10)
        tk.Button(buttons, text='Start run', command=self.start).pack(side=tk.LEFT, padx=10)
        tk.Button(buttons, text='Save these settings as...', command=self.save_as).pack(side=tk.LEFT, padx=10)
        # three tabs: the run, the planet, and its terrain
        tabs = ttk.Notebook(self)
        tabs.pack(fill=tk.BOTH, expand=1, padx=10)
        scrolled = [ScrolledTab(tabs) for _ in range(3)]
        for tab, name in zip(scrolled, ('Run', 'Planet', 'Terrain')):
            tabs.add(tab, text=f'  {name}  ')
        run_tab, planet_tab, terrain_tab = [tab.inside for tab in scrolled]

        self.variables = {}
        self.water_buttons = []
        for row, (section, name, label, kind) in enumerate(FORM):
            tk.Label(run_tab, text=label, anchor='w').grid(row=row, column=0, sticky='w', padx=10, pady=2)
            value = self.settings[section][name]
            if kind == 'bool':
                variable = tk.BooleanVar(value=bool(value))
                button = tk.Checkbutton(run_tab, variable=variable)
                button.grid(row=row, column=1, sticky='w')
                if name in WATER_PROCESSES:
                    self.water_buttons.append(button)
            elif isinstance(kind, list):
                variable = tk.StringVar(value=str(value))
                ttk.Combobox(run_tab, textvariable=variable, values=[str(v) for v in kind], width=12,
                             state='readonly').grid(row=row, column=1, sticky='w')
            else:
                variable = tk.StringVar(value=str(value) if isinstance(value, str) else ', '.join(f'{v:g}' for v in value)
                                        if kind == 'spacing' else str(value))
                tk.Entry(run_tab, textvariable=variable, width=30 if kind in ('file', 'spacing') else 14).grid(
                    row=row, column=1, sticky='w')
                if kind == 'file':
                    tk.Button(run_tab, text='Browse...', command=lambda v=variable: self.browse(v)).grid(row=row, column=2)
            self.variables[(section, name)] = (variable, kind)

        water = self.variables[('physics', 'moisture')][0]
        water.trace_add('write', lambda *args: self.grey_water_processes())
        self.grey_water_processes()

        tk.Label(planet_tab, text='The planet the model simulates (Earth is the default)', fg='grey30').grid(
            row=0, column=0, columnspan=3, sticky='w', padx=10, pady=(10, 6))
        for row, (name, label, explanation, *choices) in enumerate(PLANET_FORM, start=1):
            tk.Label(planet_tab, text=label, anchor='w').grid(row=row, column=0, sticky='w', padx=10, pady=4)
            if choices:
                variable = tk.StringVar(value=str(self.settings['planet'][name]))
                ttk.Combobox(planet_tab, textvariable=variable, values=choices[0], width=12,
                             state='readonly').grid(row=row, column=1, sticky='w')
                self.variables[('planet', name)] = (variable, choices[0])
            else:
                variable = tk.StringVar(value=f"{self.settings['planet'][name]:g}")
                tk.Entry(planet_tab, textvariable=variable, width=14).grid(row=row, column=1, sticky='w')
                self.variables[('planet', name)] = (variable, 'float')
            tk.Label(planet_tab, text=explanation, fg='grey40', anchor='w').grid(row=row, column=2, sticky='w', padx=10)
        tk.Button(planet_tab, text='Reset to Earth', command=self.reset_planet).grid(
            row=len(PLANET_FORM) + 1, column=0, sticky='w', padx=10, pady=12)

        # the terrain: height map, seas, and how it is fitted to the pixels (see terrain_gui.py)
        self.terrain_tab = TerrainTab(terrain_tab, self.settings, self.settings_folder, self.read_form)
        self.variables.update(self.terrain_tab.variables)

        for tab in scrolled:
            tab.finish()
        self.pack(fill=tk.BOTH, expand=1)
        # as large as the settings need, if the screen has room (the tabs scroll if not)
        self.update_idletasks()
        center_window(self.master, min(self.winfo_reqwidth(), int(0.9*self.master.winfo_screenwidth())),
                      min(self.winfo_reqheight(), int(0.88*self.master.winfo_screenheight())))

    def grey_water_processes(self):
        state = 'normal' if self.variables[('physics', 'moisture')][0].get() else 'disabled'
        for button in self.water_buttons:
            button.configure(state=state)

    def reset_planet(self):
        for name, value in run_settings.DEFAULTS['planet'].items():
            self.variables[('planet', name)][0].set(value if isinstance(value, str) else f'{value:g}')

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
                elif kind == 'spacing':
                    # ("even", "stretched", or the sigma of the interfaces, separated by commas)
                    text = value.strip().strip('[]')
                    value = text if text in ('even', 'stretched') else [float(v) for v in text.split(',') if v.strip()]
                elif name == 'cores':
                    value = 'auto' if value.strip() == 'auto' else int(value)
                settings[section][name] = value
            run_settings.check(settings, 'settings', self.settings_folder)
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
        if not self.extra_points_fit(settings):
            return
        # the planet's constants are read by the model whenever it uses them,
        # so a different planet takes effect straight away
        run_settings.apply_planet(settings)
        self.destroy()
        try:
            SimulationWindow(self.master, settings, self.settings_path)
        except Exception as error:
            # (e.g. a saved state that can't be carried on): say why, and go
            # back to the settings, rather than leave an empty window
            for widget in self.master.winfo_children():
                if not isinstance(widget, tk.Menu):
                    widget.destroy()
            messagebox.showerror('CLAuDE', f'The run could not be started:\n{error}')
            SettingsWindow(self.master, settings, self.settings_path)

    def extra_points_fit(self, settings):
        '''whether there is room for the extra pixels asked for the terrain
        (the smallest pixel allowed limits them); if not, say how many fit'''
        terrain = run_settings.terrain_or_none(settings)
        if terrain is None or int(terrain['extra_points']) <= 0 or terrain['seas'] == 'everywhere':
            return True
        import terrain as terrain_module
        n_base = int(settings['grid']['points'])
        self.master.config(cursor='watch')
        self.master.update()
        try:
            most = terrain_module.most_extra_points(terrain, n_base, settings_folder=self.settings_folder)
        finally:
            self.master.config(cursor='')
        if int(terrain['extra_points']) <= most:
            return True
        messagebox.showerror('CLAuDE', f'There is room for at most about {most} extra pixels for the terrain on '
                                       f'{n_base} pixels, with the smallest pixel allowed '
                                       f'{float(terrain["smallest_pixel"]):g} of the others\' size (Terrain tab). '
                                       'Use fewer extra pixels, or allow smaller ones.')
        return False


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

        self.run = ModelRun(settings, log=self.log,
                            settings_folder=os.path.dirname(os.path.abspath(settings_path)))

        self.setup_control_frame()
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

    def update_layer_list(self):
        # (capitalised for the list: 'Layer 10 (sigma 0.52, ...)')
        self.layer_names = [capitalised(layer_description(self.atmosphere, k)) for k in range(self.atmosphere.n_levels)]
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
        # (the kinds of plot, capitalised for the list: see selected_plot)
        self.plot_types = {capitalised(kind): kind for kind in ('none', 'zonal', 'map', 'globe')}
        self.plot_selection = tk.StringVar(value=capitalised(self.settings['output']['plot']))
        # (the map variables, capitalised for the list: see selected_variable)
        self.variable_names = {capitalised(name): name for name in MAP_VARIABLES}
        self.variable_selection = tk.StringVar(value=capitalised('geopotential height'))
        self.layer_selection = tk.StringVar()
        tk.Label(selector, text='Plot:').pack(side=tk.LEFT)
        plot_selector = ttk.Combobox(selector, textvariable=self.plot_selection, values=list(self.plot_types),
                                     state='readonly', width=8)
        plot_selector.pack(side=tk.LEFT, padx=(5, 15))
        tk.Label(selector, text='Map of:').pack(side=tk.LEFT)
        self.variable_selector = ttk.Combobox(selector, textvariable=self.variable_selection,
                                              values=list(self.variable_names), state='readonly', width=20)
        self.variable_selector.pack(side=tk.LEFT, padx=(5, 15))
        tk.Label(selector, text='in').pack(side=tk.LEFT)
        self.layer_selector = ttk.Combobox(selector, textvariable=self.layer_selection, state='readonly', width=32)
        self.layer_selector.pack(side=tk.LEFT, padx=5)
        self.update_layer_list()
        self.last_plot = 0.0         # when the plot was last drawn (time.perf_counter())
        self.layout = None           # (what was drawn, its axes' positions): see plot()
        self.globe = None            # the GlobeView, while the globe is shown
        # the outline of the terrain (coastlines, or contours of the ground) on the map and globe
        has_outline = bool(self.run.outline())
        self.show_outline = tk.BooleanVar(value=has_outline)
        tk.Checkbutton(selector, text='Coastlines', variable=self.show_outline, command=self.plot,
                       state='normal' if has_outline else 'disabled').pack(side=tk.LEFT, padx=(15, 0))
        # the pixel centres, as red dots on the map and globe
        self.show_pixels = tk.BooleanVar(value=False)
        tk.Checkbutton(selector, text='Pixel centres', variable=self.show_pixels,
                       command=self.plot).pack(side=tk.LEFT, padx=(5, 0))
        # clouds, and where rain is falling, over the map and globe (with water)
        self.overlays = {name: tk.BooleanVar(value=False) for name in OVERLAYS}
        for name, text in (('clouds', 'Clouds'), ('rain', 'Rain falling')):
            tk.Checkbutton(selector, text=text, variable=self.overlays[name], command=self.plot).pack(side=tk.LEFT, padx=(5, 0))
        # turn the globe to look straight down on either pole
        self.pole_buttons = [tk.Button(selector, text=text, command=lambda latitude=latitude: self.view_pole(latitude))
                             for text, latitude in (('North pole', 90.0), ('South pole', -90.0))]
        for button in self.pole_buttons:
            button.pack(side=tk.LEFT, padx=(10, 0))
        tk.Button(selector, text='Redraw', command=self.plot).pack(side=tk.LEFT, padx=15)
        for combobox in (plot_selector, self.variable_selector, self.layer_selector):
            combobox.bind('<<ComboboxSelected>>', lambda event: self.plot())

        self.canvas = FigureCanvasTkAgg(self.fig, master=frame)
        NavigationToolbar2Tk(self.canvas, frame).update()
        # (the plot fills the rest of the window, and grows with it)
        self.canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=1)
        self.plot()

    def selected_variable(self):
        '''the map variable chosen (its name in MAP_VARIABLES)'''
        return self.variable_names[self.variable_selection.get()]

    def selected_plot(self):
        '''the kind of plot chosen ('none', 'zonal', 'map' or 'globe')'''
        return self.plot_types[self.plot_selection.get()]

    def pixel_centres(self):
        '''the pixel centres, (longitude, latitude) in degrees, if they are switched on'''
        if not self.show_pixels.get():
            return None
        return np.degrees(np.stack([self.atmosphere.pixel_longitude, np.pi/2 - self.atmosphere.pixel_colatitude], axis=1))

    def overlays_shown(self):
        '''the overlays switched on (see claude_plotting.OVERLAYS)'''
        return tuple(name for name, shown in self.overlays.items() if shown.get())

    def view_pole(self, latitude):
        '''look straight down on the north (latitude 90) or south (-90) pole:
        longitude 0 at the bottom of the north pole's view, at the top of the south's'''
        if self.globe is not None:
            self.globe.set_view(0.0, latitude)
            self.canvas.draw_idle()

    def outline(self):
        '''the outline of the terrain, if it is switched on'''
        return self.run.outline() if self.show_outline.get() else None

    def plot(self):
        kind = self.selected_plot()
        for button in self.pole_buttons:
            button.configure(state='normal' if kind == 'globe' else 'disabled')
        is_map = kind in ('map', 'globe')
        self.variable_selector.configure(state='readonly' if is_map else 'disabled')
        self.layer_selector.configure(state='readonly' if is_map and self.selected_variable() not in SURFACE_VARIABLES
                                      else 'disabled')
        variable = self.selected_variable()
        layer = self.layer_names.index(self.layer_selection.get())
        # the globe keeps its plot objects, and just gives them new values
        # (much quicker than drawing it again from scratch)
        if kind == 'globe' and self.globe is not None:
            if self.globe.dragging:     # (shown when the mouse is let go)
                return
            self.globe.set_outline(self.outline())
            self.globe.set_points(self.pixel_centres())
            self.globe.update(self.atmosphere, self.run.time, variable, layer, self.overlays_shown())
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
            self.globe.set_outline(self.outline())
            self.globe.set_points(self.pixel_centres())
            self.globe.update(self.atmosphere, self.run.time, variable, layer, self.overlays_shown())
        elif kind == 'zonal':
            self.atmosphere.fetch_temps()
            zonal_visualisation(self.fig, self.atmosphere, self.run.time)
        elif is_map:
            plotting(self.fig, self.atmosphere, self.run.time, variable=variable, plot_index=layer,
                     overlays=self.overlays_shown(),
                     outline=self.outline(), points=self.pixel_centres())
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
        what = (kind, self.selected_variable() if kind != 'zonal' else None,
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
            # (the number of layers can change after a spin-up)
            self.update_layer_list()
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
        if self.selected_plot() != 'none' and \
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
        self.update_layer_list()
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


def gui(settings=None, settings_path='settings.toml'):
    global root
    if settings is None:
        settings = run_settings.load()
    root = tk.Tk()
    set_icon(root)
    # any error in the window is shown in a message (the stand-alone program
    # has no console to print it to), rather than going unseen
    root.report_callback_exception = show_error_message
    menu = tk.Menu(root)
    menu.add_command(label='Exit', command=kill_all)
    root.config(menu=menu)
    SettingsWindow(root, settings, settings_path)
    root.mainloop()


def show_error_message(kind, error, trace):
    import traceback
    details = ''.join(traceback.format_exception(kind, error, trace)[-3:])
    print(details)
    messagebox.showerror('CLAuDE', f'Something went wrong:\n{error}\n\n(details: {details[-600:]})')


def kill_all():
    for widget in root.winfo_children():
        widget.destroy()
    root.destroy()
