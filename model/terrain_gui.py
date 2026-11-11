'''The Terrain tab of the settings window (gui.py): the height map, the seas,
and how the terrain is fitted to the model's pixels, with explanations of
what is needed and what is done with it, and a preview of the result.'''
import os
import threading
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import numpy as np

import claude_constants as constants
import terrain

PICTURES = [('Pictures', '*.png *.jpg *.jpeg *.tif *.tiff *.bmp *.gif'), ('All files', '*.*')]

# the bundled Earth maps (see examples/earth.toml)
EARTH = {'height_map': 'maps/earth_height.png', 'height_of_black': 0.0, 'height_of_white': 6890.0,
         'seas': 'land map', 'land_map': 'maps/earth_land.png'}

SEA_LABELS = {'none': 'No seas: all land',
              'below sea level': 'Sea wherever the height map is below sea level (0 m)',
              'land map': 'Sea from a land map: a second picture, white for land, black for sea',
              'everywhere': 'Sea everywhere: an ocean planet (no height map needed)'}

WHAT_IS_NEEDED = (
    'A height map: a greyscale picture of the whole planet, brighter where the ground is higher, '
    'in latitude-longitude layout: twice as wide as tall, the north pole along the top, 180 degrees '
    'at the left and right edges, longitude 0 down the middle. PNG, JPEG, TIFF...; colour is turned '
    'to grey. Leave it empty for a flat planet with no seas.')

HOW_IT_IS_USED = (
    "How it is used: the picture is stretched to exactly 2:1 if it isn't, and its grey turned into "
    "height between the heights of black and white. Each of the model's pixels gets the map's average "
    'height over its area, and its fraction of land (so coasts are gradual); then features about 2 '
    'pixels across are smoothed away, so narrow ranges come out lower than on the map while broad '
    'plateaus keep their height. Air over high ground starts at lower pressure. Seas (50 m of water) '
    'warm and cool far more slowly than land, have less friction, and freeze below 271 K.')


class TerrainTab:
    '''the widgets of the Terrain tab, in frame. variables: {(section, name):
    (tk variable, kind)}, as in gui.SettingsWindow. read_settings: a function
    giving the settings as entered (or None), for the preview'''

    def __init__(self, frame, settings, settings_folder, read_settings):
        self.frame = frame
        self.settings_folder = settings_folder
        self.read_settings = read_settings
        values = settings['terrain']
        self.variables = {}
        wrap = 620

        def label(text, row, **options):
            tk.Label(frame, text=text, justify='left', anchor='w', wraplength=wrap, **options).grid(
                row=row, column=0, columnspan=4, sticky='w', padx=10, pady=(6, 2))

        def entry(name, kind, row, text, explanation='', width=14):
            tk.Label(frame, text=text, anchor='w').grid(row=row, column=0, sticky='w', padx=(24, 6), pady=2)
            value = values[name]
            variable = tk.StringVar(value=f'{value:g}' if isinstance(value, (int, float)) else str(value))
            widget = tk.Entry(frame, textvariable=variable, width=width)
            widget.grid(row=row, column=1, sticky='w')
            if explanation:
                tk.Label(frame, text=explanation, fg='grey40', anchor='w').grid(row=row, column=2, columnspan=2,
                                                                               sticky='w', padx=8)
            self.variables[('terrain', name)] = (variable, kind)
            return variable, widget

        row = 0
        label(WHAT_IS_NEEDED, row, fg='grey25')
        row += 1
        buttons = tk.Frame(frame)
        buttons.grid(row=row, column=0, columnspan=4, sticky='w', padx=10, pady=(2, 6))
        tk.Button(buttons, text='Use Earth', command=self.use_earth).pack(side=tk.LEFT, padx=(14, 10))
        tk.Button(buttons, text='Flat planet (no terrain)', command=lambda: self.height_map.set('')).pack(side=tk.LEFT, padx=10)
        tk.Button(buttons, text='Preview...', command=self.preview).pack(side=tk.LEFT, padx=10)
        tk.Label(buttons, text='(the terrain on the pixels set in the Run tab)', fg='grey40').pack(side=tk.LEFT)
        row += 1
        tk.Label(frame, text='Height map', anchor='w').grid(row=row, column=0, sticky='w', padx=(24, 6), pady=2)
        self.height_map = tk.StringVar(value=values['height_map'])
        tk.Entry(frame, textvariable=self.height_map, width=44).grid(row=row, column=1, columnspan=2, sticky='w')
        tk.Button(frame, text='Browse...', command=lambda: self.browse(self.height_map)).grid(row=row, column=3, padx=6)
        self.variables[('terrain', 'height_map')] = (self.height_map, 'text')
        row += 1
        entry('height_of_black', 'float', row, 'Height of black (m)', 'metres above sea level')
        row += 1
        entry('height_of_white', 'float', row, 'Height of white (m)', 'grey between: in proportion')

        row += 1
        label('Seas', row, font=('', 9, 'bold'))
        self.seas = tk.StringVar(value=values['seas'])
        self.variables[('terrain', 'seas')] = (self.seas, 'text')
        for choice in terrain.SEA_CHOICES:
            row += 1
            tk.Radiobutton(frame, text=SEA_LABELS[choice], variable=self.seas, value=choice,
                           command=self.update_land_map).grid(row=row, column=0, columnspan=4, sticky='w', padx=20)
        row += 1
        tk.Label(frame, text='(For "below sea level", the sea should be at or below 0 m: e.g. black. Compressed pictures '
                 '(JPEG) can scatter specks of land over it; a PNG or a land map is safer.)', fg='grey40', justify='left',
                 anchor='w', wraplength=wrap).grid(row=row, column=0, columnspan=4, sticky='w', padx=24)
        row += 1
        tk.Label(frame, text='Land map', anchor='w').grid(row=row, column=0, sticky='w', padx=(24, 6), pady=2)
        self.land_map = tk.StringVar(value=values['land_map'])
        self.land_entry = tk.Entry(frame, textvariable=self.land_map, width=44)
        self.land_entry.grid(row=row, column=1, columnspan=2, sticky='w')
        self.land_button = tk.Button(frame, text='Browse...', command=lambda: self.browse(self.land_map))
        self.land_button.grid(row=row, column=3, padx=6)
        self.variables[('terrain', 'land_map')] = (self.land_map, 'text')
        self.update_land_map()

        row += 1
        label("Fitting it to the model's pixels", row, font=('', 9, 'bold'))
        row += 1
        entry('smoothing', 'float', row, 'Smoothing', '0: none; 0.1 (usual) keeps broad plateaus')
        row += 1
        entry('extra_points', 'int', row, 'Extra pixels for the terrain', 'placed where the ground is steepest; 0: none')
        row += 1
        entry('smallest_pixel', 'float', row, 'Smallest pixel allowed', 'fraction of the others\' size (0-1)')
        row += 1
        label('Extra pixels show mountains better, but the smallest pixels set the timestep, so the whole '
              'run is slower (Preview shows by how much). Used on the full grid, not the spin-up.', row, fg='grey40')
        row += 1
        label(HOW_IT_IS_USED, row, fg='grey25')

    def update_land_map(self):
        state = 'normal' if self.seas.get() == 'land map' else 'disabled'
        self.land_entry.configure(state=state)
        self.land_button.configure(state=state)

    def browse(self, variable):
        path = filedialog.askopenfilename(filetypes=PICTURES)
        if path:
            variable.set(path)

    def use_earth(self):
        for name, value in EARTH.items():
            variable, kind = self.variables[('terrain', name)]
            variable.set(f'{value:g}' if kind == 'float' else value)
        self.update_land_map()

    def preview(self):
        settings = self.read_settings()
        if settings is None:
            return
        if settings['terrain']['seas'] == 'everywhere':
            messagebox.showinfo('CLAuDE', 'The planet is an ocean: sea everywhere, with no land.')
            return
        if not settings['terrain']['height_map']:
            messagebox.showinfo('CLAuDE', 'There is no height map: the planet is flat, with no seas.')
            return
        TerrainPreview(self.frame.winfo_toplevel(), settings, self.settings_folder)


class TerrainPreview:
    '''a window showing the terrain as the model will have it, on the full
    grid ([grid] points, plus the extra pixels), worked out in the background'''

    def __init__(self, master, settings, settings_folder):
        self.window = tk.Toplevel(master)
        self.window.title('CLAuDE: terrain preview')
        self.window.geometry('1000x860')
        self.settings, self.settings_folder = settings, settings_folder
        n_base, n_extra = int(settings['grid']['points']), int(settings['terrain']['extra_points'])
        self.status = tk.StringVar(value=f'Working out the terrain on {n_base} pixels'
                                         + (f' + {n_extra} extra' if n_extra else '') + '...')
        tk.Label(self.window, textvariable=self.status, justify='left', anchor='w', wraplength=960).pack(
            fill=tk.X, padx=10, pady=8)
        self.result = None
        threading.Thread(target=self.work, daemon=True).start()
        self.window.after(200, self.check)

    def work(self):
        try:
            t = self.settings['terrain']
            n_base, n_extra = int(self.settings['grid']['points']), int(t['extra_points'])
            points = terrain.place_pixels(t, n_base, n_extra, settings_folder=self.settings_folder)
            height, land, notes = terrain.sample_terrain(t, points, self.settings_folder)
            radius = constants.PLANETARY_RADIUS
            grid_description = terrain.describe_grid(points, radius)
            base_description = terrain.describe_grid(np.array(terrain.fibonacci(n_base)), radius) if n_extra else None
            planet_map, _ = terrain.map_for(t, len(points), self.settings_folder)
            self.result = (points, height, land, notes, grid_description, base_description, planet_map)
        except Exception as error:      # (shown in the window)
            self.result = error

    def check(self):
        if not self.window.winfo_exists():
            return
        if self.result is None:
            self.window.after(200, self.check)
            return
        if isinstance(self.result, Exception):
            self.status.set(f'Could not make the terrain: {self.result}')
            return
        self.show(*self.result)

    def show(self, points, height, land, notes, grid_description, base_description, planet_map):
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        n_base, n_extra = int(self.settings['grid']['points']), int(self.settings['terrain']['extra_points'])
        smallest, largest, closest, max_timestep = grid_description
        timestep = min(constants.DT, 60*max(1, int(max_timestep//60)))
        owner = planet_map.owners(terrain.unit_vectors(points))
        area = np.bincount(owner, planet_map.area, len(points))
        mean_height = np.sum(height*area)/np.sum(area)
        land_share = np.sum(land*area)/np.sum(area)
        rows, columns = planet_map.shape
        lines = ['Read ' + '; '.join(notes) + '.',
                 f'On {n_base} pixels' + (f' + {n_extra} extra' if n_extra else '') +
                 f': highest pixel {height.max():.0f} m (the map\'s highest point: {planet_map.height.max():.0f} m); '
                 f'average height {mean_height:.0f} m; land {land_share:.0%} of the surface.',
                 f'Pixels {smallest:.0f}-{largest:.0f} km across; timestep {timestep/60:.0f} minutes.']
        if base_description is not None:
            base_timestep = min(constants.DT, 60*max(1, int(base_description[3]//60)))
            cost = (len(points)/timestep)/(n_base/base_timestep)
            lines.append(f'Without the extra pixels: {base_description[0]:.0f}-{base_description[1]:.0f} km, timestep '
                         f'{base_timestep/60:.0f} minutes. With them the run takes about {cost:.1f} times as long.')
        self.status.set('\n'.join(lines))

        figure = Figure(figsize=(10, 7.4), constrained_layout=True)
        extent = (-180, 180, -90, 90)
        sea_colour = '#2a5c8a'
        top = max(1.0, float(planet_map.height.max()))
        bottom = min(0.0, float(planet_map.height.min()))
        # (the land part of matplotlib's 'terrain' colours: its blues would look like sea)
        from matplotlib import colormaps
        from matplotlib.colors import ListedColormap
        colours = ListedColormap(colormaps['terrain'](np.linspace(0.25, 1.0, 256)))
        on_map = planet_map.height.reshape(rows, columns)
        is_land = planet_map.land.reshape(rows, columns) > 0
        axes = figure.add_subplot(2, 1, 1)
        axes.set_facecolor(sea_colour)
        image = axes.imshow(np.where(is_land, on_map, np.nan), extent=extent, cmap=colours, vmin=bottom, vmax=top,
                            interpolation='nearest')
        axes.set_title('The map, as read (sea in blue)')
        figure.colorbar(image, ax=axes, label='Height (m)', shrink=0.9)
        axes = figure.add_subplot(2, 1, 2)
        axes.set_facecolor(sea_colour)
        cell = owner.reshape(rows, columns)
        image = axes.imshow(np.where(land[cell] > 0, height[cell], np.nan), extent=extent, cmap=colours,
                            vmin=bottom, vmax=top, interpolation='nearest')
        if 0 < land_share < 1:
            axes.contour(np.linspace(-180, 180, columns), np.linspace(90, -90, rows), is_land.astype(float), [0.5],
                         colors='k', linewidths=0.3)
        axes.set_title(f"On the model's pixels: each pixel's height (pixels with any land; coasts of the map in black)")
        figure.colorbar(image, ax=axes, label='Height (m)', shrink=0.9)
        for axes in figure.axes[::2]:
            axes.set_xticks(range(-180, 181, 60))
            axes.set_yticks(range(-90, 91, 30))
        canvas = FigureCanvasTkAgg(figure, master=self.window)
        canvas.get_tk_widget().pack(fill=tk.BOTH, expand=1)
        canvas.draw()
