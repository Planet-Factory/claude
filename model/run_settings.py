'''Reading run settings from a settings file (see settings.toml).

    settings = run_settings.load('my_run.toml')
    settings['grid']['points']        # e.g. 1200

Anything not in the file takes its value from DEFAULTS below. A setting
that isn't one of these (e.g. a misspelt name) is an error, rather than
being silently ignored.

The planet's settings change constants in claude_constants.py
(apply_planet), which the model reads (as constants.GRAVITY etc.) each time
it uses them, so they take effect straight away, even part-way through a
session (e.g. a second run on a different planet in the GUI).'''
import copy
import math
import os
import tomllib

import claude_constants

DEFAULTS = {
    'grid': {'points': 1200, 'levels': 20, 'level_spacing': 'even', 'timestep': 'auto'},
    'run': {'days': 120.0, 'start_from': '', 'cores': 'auto'},
    'spin_up': {'days': 90.0, 'points': 300, 'levels': 20, 'seed_noise': 0.1},
    'output': {'folder': 'output', 'save_every_days': 10.0, 'save_plots': True,
               'plot': 'zonal', 'plot_every_seconds': 2.0},
    'physics': {'advect_temperature': True, 'horizontal_advection_order': 2,
                'convective_adjustment': True, 'sponge': 'waves',
                'surface_drag': 'auto', 'moisture': True, 'evaporation': True, 'condensation': True,
                'moist_convection': True, 'clouds': True, 'vapour_absorbs_sunlight': True,
                'boundary_layer': True, 'ocean_transport': False, 'sea_ice_thermodynamics': True,
                'ocean_overturning': 'off', 'overturning_strength': 20.0,
                'snow_on_land': True, 'convective_momentum_transport': True},
    'planet': {'radius': 6.4e6, 'day_length': 24.0, 'spin': 'prograde', 'year_length': 365.25, 'axial_tilt': 23.5,
               'gravity': 9.81, 'star_brightness': 1361.0, 'albedo': 0.3, 'surface_albedo': 0.13,
               'greenhouse': 'computed', 'greenhouse_gases': 1.06,
               'greenhouse_equator': 7.5, 'greenhouse_poles': 1.9, 'surface_pressure': 1013.0},
    'experiments': {'longwave': 'grey', 'cloud_depth': 0., 'cloud_scheme': 'humidity',
                    'entrainment_per_km': 0., 'surface_stability': False,
                    'dry_land_albedo': 0., 'gyres': False, 'upwelling': 'contrast'},
    'terrain': {'height_map': '', 'height_of_black': 0.0, 'height_of_white': 5000.0, 'seas': 'none',
                'land_map': '', 'extra_points': 0, 'smallest_pixel': 0.67, 'smoothing': 0.1},
}

PLOT_TYPES = ('zonal', 'map', 'globe', 'none')
SEA_CHOICES = ('none', 'below sea level', 'land map', 'everywhere')       # (as in terrain.py)
SPONGE_TYPES = ('all', 'waves')
GREENHOUSE_TYPES = ('computed', 'fixed')
SPIN_TYPES = ('prograde', 'retrograde')
DRAG_TYPES = ('auto', 'linear', 'mixed', 'quadratic')
OVERTURNING_TYPES = ('off', 'latitudes', 'coldest')

# settings that are no longer used: skipped (with no error) in older files
RETIRED = {('output', 'plot_every_steps'),    # now plot_every_seconds
           ('physics', 'momentum_scheme')}    # only 'trisk' now


def load(path=None):
    '''the settings in the file at path (or the defaults, if path is None),
    as a dictionary of sections, each a dictionary of settings'''
    settings = copy.deepcopy(DEFAULTS)
    if path is None:
        return settings
    with open(path, 'rb') as file:
        from_file = tomllib.load(file)
    for section, values in from_file.items():
        if section not in settings:
            raise ValueError(f'{path}: unknown section [{section}]; the sections are '
                             + ', '.join(f'[{name}]' for name in DEFAULTS))
        for name, value in values.items():
            if (section, name) in RETIRED:
                continue
            if name not in settings[section]:
                raise ValueError(f'{path}: unknown setting "{name}" in [{section}]; the settings there are '
                                 + ', '.join(DEFAULTS[section]))
            settings[section][name] = value
    # (a file written before the greenhouse effect was computed from the gases
    # in the air, which sets the old fixed greenhouse effect, keeps it)
    planet = from_file.get('planet', {})
    if 'greenhouse' not in planet and ('greenhouse_equator' in planet or 'greenhouse_poles' in planet):
        settings['planet']['greenhouse'] = 'fixed'
    check(settings, path, os.path.dirname(os.path.abspath(path)))
    return settings


def check(settings, path='settings', settings_folder=None):
    '''raise an error explaining any setting that can't be used (pictures for
    the terrain are looked for next to the settings file, settings_folder)'''
    def fail(message):
        raise ValueError(f'{path}: {message}')
    grid, spin_up, output = settings['grid'], settings['spin_up'], settings['output']
    for section in (grid, spin_up):
        if int(section['points']) < 12 or int(section['levels']) < 2:
            fail('a grid needs at least 12 points and 2 levels')
    import grid as grid_module
    try:
        grid_module.check_spacing(grid['level_spacing'])
    except ValueError as error:
        fail(str(error))
    if not isinstance(grid['level_spacing'], str) and len(grid['level_spacing']) != int(grid['levels']) - 1:
        fail(f'grid.level_spacing, as a list, must have one value fewer than grid.levels ({int(grid["levels"]) - 1})')
    if grid['timestep'] != 'auto' and not (isinstance(grid['timestep'], (int, float)) and grid['timestep'] > 0):
        fail('grid.timestep must be "auto" or a number of seconds')
    if spin_up['days'] < 0 or settings['run']['days'] <= 0:
        fail('run.days must be more than 0, and spin_up.days at least 0')
    if spin_up['days'] >= settings['run']['days']:
        fail(f'the spin-up ({spin_up["days"]} days) must be shorter than the whole run ({settings["run"]["days"]} days)')
    cores = settings['run']['cores']
    if cores != 'auto' and not (isinstance(cores, int) and cores >= 1):
        fail('run.cores must be "auto" or a whole number, at least 1')
    if not output['plot_every_seconds'] >= 0:
        fail('output.plot_every_seconds cannot be negative')
    if output['plot'] not in PLOT_TYPES:
        fail(f'output.plot must be one of {", ".join(PLOT_TYPES)}')
    planet = settings['planet']
    for name in ('radius', 'day_length', 'gravity'):
        if not planet[name] > 0:
            fail(f'planet.{name} must be more than 0')
    if planet['spin'] not in SPIN_TYPES:
        fail(f'planet.spin must be one of {", ".join(SPIN_TYPES)}')
    if planet['star_brightness'] < 0:
        fail('planet.star_brightness cannot be negative')
    if not 0 <= planet['albedo'] <= 1:
        fail('planet.albedo must be between 0 and 1')
    if not 0 <= planet['surface_albedo'] <= 1:
        fail('planet.surface_albedo must be between 0 and 1')
    if not planet['surface_pressure'] > 0:
        fail('planet.surface_pressure must be more than 0')
    if planet['greenhouse'] not in GREENHOUSE_TYPES:
        fail(f'planet.greenhouse must be one of {", ".join(GREENHOUSE_TYPES)}')
    if not planet['greenhouse_gases'] >= 0:
        fail('planet.greenhouse_gases cannot be negative')
    if planet['greenhouse_equator'] < 0 or planet['greenhouse_poles'] < 0:
        fail('planet.greenhouse_equator and greenhouse_poles cannot be negative')
    if not 0 <= settings['planet']['axial_tilt'] <= 90:
        fail('planet.axial_tilt must be between 0 and 90 degrees')
    if settings['planet']['year_length'] <= 0:
        fail('planet.year_length must be more than 0 days')
    if settings['physics']['horizontal_advection_order'] not in (1, 2):
        fail('physics.horizontal_advection_order must be 1 or 2')
    if settings['physics']['sponge'] not in SPONGE_TYPES:
        fail(f'physics.sponge must be one of {", ".join(SPONGE_TYPES)}')
    if settings['physics']['surface_drag'] not in DRAG_TYPES:
        fail(f'physics.surface_drag must be one of {", ".join(DRAG_TYPES)}')
    if settings['physics']['ocean_overturning'] not in OVERTURNING_TYPES:
        fail(f'physics.ocean_overturning must be one of {", ".join(OVERTURNING_TYPES)}')
    if not settings['physics']['overturning_strength'] >= 0:
        fail('physics.overturning_strength cannot be negative')
    options = settings['experiments']
    for name, choices in [('longwave', ('grey', 'window', 'bands', 'planck')),
                          ('cloud_scheme', ('humidity', 'diagnostic')),
                          ('upwelling', ('contrast', 'deep', 'thermocline'))]:
        if options[name] not in choices:
            fail(f'experiments.{name} must be one of {", ".join(choices)}')
    for name in ('surface_stability', 'gyres'):
        if not isinstance(options[name], bool):
            fail(f'experiments.{name} must be true or false')
    for name in ('cloud_depth', 'entrainment_per_km', 'dry_land_albedo'):
        value = options[name]
        if type(value) not in (float, int) or not math.isfinite(value) or value < 0:
            fail(f'experiments.{name} must be a finite nonnegative number')
    if options['dry_land_albedo'] > 1:
        fail('experiments.dry_land_albedo cannot exceed 1')
    if options['longwave'] in ('bands', 'planck') and planet['greenhouse'] != 'computed':
        fail('The gas bands require planet.greenhouse = "computed"')
    if (options['gyres'] or options['upwelling'] != 'contrast') and not settings['physics']['ocean_transport']:
        fail('Gyres and alternative upwelling require physics.ocean_transport = true')
    check_terrain(settings, fail, settings_folder)


def check_terrain(settings, fail, settings_folder=None):
    terrain = settings['terrain']
    if terrain['seas'] not in SEA_CHOICES:
        fail('terrain.seas must be one of ' + ', '.join(f'"{choice}"' for choice in SEA_CHOICES))
    if not terrain['height_map']:
        return
    import terrain as terrain_module
    found = terrain_module.resolve(terrain['height_map'], settings_folder)
    if not os.path.isfile(found):
        fail(f'terrain.height_map: the picture "{terrain["height_map"]}" was not found')
    if not float(terrain['height_of_white']) > float(terrain['height_of_black']):
        fail('terrain.height_of_white must be more than terrain.height_of_black (white is the highest ground)')
    if terrain['seas'] == 'land map':
        if not terrain['land_map']:
            fail('terrain.seas is "land map", so terrain.land_map must be a picture (white land, black sea)')
        if not os.path.isfile(terrain_module.resolve(terrain['land_map'], settings_folder)):
            fail(f'terrain.land_map: the picture "{terrain["land_map"]}" was not found')
    if int(terrain['extra_points']) < 0:
        fail('terrain.extra_points cannot be negative')
    if not 0 < float(terrain['smallest_pixel']) <= 1:
        fail('terrain.smallest_pixel must be more than 0 and at most 1 (a fraction of the size of the evenly spaced pixels)')
    if float(terrain['smoothing']) < 0:
        fail('terrain.smoothing cannot be negative')


def terrain_or_none(settings):
    '''the [terrain] settings, or None for a flat planet with no seas (no
    height map, and seas not "everywhere")'''
    terrain = settings['terrain']
    return terrain if terrain['height_map'] or terrain['seas'] == 'everywhere' else None


def save(settings, path):
    '''write settings to a settings file (without the explanations in settings.toml)'''
    def as_toml(value):
        if isinstance(value, bool):
            return 'true' if value else 'false'
        if isinstance(value, str):
            return '"' + value.replace('\\', '\\\\').replace('"', '\\"') + '"'
        return repr(value)
    with open(path, 'w', encoding='utf-8') as file:
        file.write('# CLAuDE run settings (see settings.toml for what each one does)\n')
        for section, values in settings.items():
            file.write(f'\n[{section}]\n')
            for name, value in values.items():
                file.write(f'{name} = {as_toml(value)}\n')


def apply_planet(settings):
    '''set the planet's constants in claude_constants. They take effect
    straight away, but values fixed when a grid is built (e.g. the Coriolis
    parameter at each boundary) need a new grid (build_atmosphere)'''
    planet = settings['planet']
    claude_constants.PLANETARY_RADIUS = float(planet['radius'])
    claude_constants.DAY = float(planet['day_length']) * 3600
    # (negative for a planet spinning the other way: westward, the sun rising in the west)
    spin = -1 if planet['spin'] == 'retrograde' else 1
    claude_constants.ANGULAR_SPEED = spin * 2 * math.pi / claude_constants.DAY
    claude_constants.YEAR = claude_constants.DAY * float(planet['year_length'])
    claude_constants.AXIAL_TILT = float(planet['axial_tilt'])
    claude_constants.GRAVITY = float(planet['gravity'])
    claude_constants.LUMINOSITY = float(planet['star_brightness'])
    claude_constants.ALBEDO = float(planet['albedo'])
    claude_constants.SURFACE_ALBEDO = float(planet['surface_albedo'])
    claude_constants.GREENHOUSE_SCHEME = planet['greenhouse']
    claude_constants.GREENHOUSE_GASES = float(planet['greenhouse_gases'])
    claude_constants.OPTICAL_DEPTH_EQUATOR = float(planet['greenhouse_equator'])
    claude_constants.OPTICAL_DEPTH_POLE = float(planet['greenhouse_poles'])
    claude_constants.SURFACE_PRESSURE = float(planet['surface_pressure'])*100


def apply_grid(settings):
    '''set how the layers are spaced (grid.LEVEL_SPACING), for grids made from now on'''
    import grid
    grid.LEVEL_SPACING = settings['grid']['level_spacing']


def apply_physics(settings):
    '''set the physics switches in simulation.py, dynamics.py and moisture.py, and the
    number of processor cores to use (parallel.py) (these can be changed at
    any time)'''
    import dynamics
    import moisture
    import parallel
    import simulation
    parallel.set_max_cores(settings['run']['cores'])
    physics = settings['physics']
    simulation.ADVECT_TEMPERATURE = bool(physics['advect_temperature'])
    simulation.HORIZONTAL_ADVECTION_ORDER = int(physics['horizontal_advection_order'])
    simulation.CONVECTIVE_ADJUSTMENT = bool(physics['convective_adjustment'])
    dynamics.SPONGE_WAVES_ONLY = physics['sponge'] == 'waves'
    moisture.MOISTURE = bool(physics['moisture'])
    moisture.EVAPORATION = bool(physics['evaporation'])
    moisture.CONDENSATION = bool(physics['condensation'])
    moisture.MOIST_CONVECTION = bool(physics['moist_convection'])
    moisture.CLOUDS = bool(physics['clouds'])
    moisture.VAPOUR_ABSORBS_SUNLIGHT = bool(physics['vapour_absorbs_sunlight'])
    moisture.CONVECTIVE_MOMENTUM_TRANSPORT = bool(physics['convective_momentum_transport'])
    import snow
    snow.SNOW_ON_LAND = bool(physics['snow_on_land'])
    import boundary_layer
    boundary_layer.BOUNDARY_LAYER = bool(physics['boundary_layer'])
    import ocean
    ocean.OCEAN_TRANSPORT = bool(physics['ocean_transport'])
    import overturning
    overturning.OVERTURNING = physics['ocean_overturning']
    overturning.OVERTURNING_STRENGTH = float(physics['overturning_strength'])
    import land_sea_processes
    land_sea_processes.SEA_ICE_THERMODYNAMICS = bool(physics['sea_ice_thermodynamics'])
    drag = physics['surface_drag']
    if drag == 'auto':
        # (the bulk formula over land with terrain: see dynamics.SURFACE_DRAG)
        drag = 'mixed' if terrain_or_none(settings) is not None else 'linear'
    dynamics.SURFACE_DRAG = drag

    # Apply defaults too, so options do not leak into the next GUI run.
    options = settings['experiments']
    scheme = options['longwave']
    claude_constants.LONGWAVE_BANDS = {'grey': 1, 'window': 2, 'bands': 3, 'planck': 3}[scheme]
    claude_constants.PLANCK_BANDS = scheme == 'planck'
    claude_constants.CLOUD_LONGWAVE_DEPTH = float(options['cloud_depth'])
    claude_constants.SURFACE_STABILITY = options['surface_stability']
    moisture.CLOUD_SCHEME = options['cloud_scheme']
    moisture.CONVECTION_ENTRAINMENT = options['entrainment_per_km'] / 1000
    land_sea_processes.DRY_LAND_ALBEDO = float(options['dry_land_albedo'])
    ocean.GYRES = options['gyres']
    ocean.UPWELLING_SOURCE = options['upwelling']
