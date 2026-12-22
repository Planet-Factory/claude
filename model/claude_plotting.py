from collections import defaultdict
import matplotlib.pyplot as plt
from matplotlib import cm
import numpy as np
from scipy import sparse
from scipy.spatial import ConvexHull, SphericalVoronoi, geometric_slerp

from claude_constants import SPEC_GAS_CONST
import claude_constants as constants
from common_functions import polar_to_cartesian
import dynamics
from grid import Atmosphere, Boundary, Pixel

def unit_vectors_on(lon, lat):
    '''3D unit vectors of points at longitudes and latitudes (radians)'''
    return np.stack([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)], axis=-1)


def triangle_interpolation(points, targets):
    '''a sparse matrix that interpolates values at points (3D unit vectors,
    e.g. pixel centres) linearly onto targets, within the triangles that join
    neighbouring points. Calculated once for each grid (see plotting()), so
    that drawing a map each time is just a matrix multiplication.'''
    hull = ConvexHull(points)
    triangles = hull.simplices
    normals, offsets = hull.equations[:, :3], -hull.equations[:, 3]
    rows, columns, weights = [], [], []
    for first in range(0, len(targets), 2000):
        chunk = targets[first:first + 2000]
        # the triangle a direction passes through is the face of the hull the
        # ray from the centre meets first
        facing = chunk @ normals.T / offsets
        face = np.argmax(facing, axis=1)
        corners = points[triangles[face]]                  # (targets, 3 corners, 3)
        # barycentric weights: solve corners^T w = target (then normalise)
        w = np.linalg.solve(np.transpose(corners, (0, 2, 1)), chunk[:, :, None])[:, :, 0]
        w /= w.sum(axis=1, keepdims=True)
        rows.append(np.repeat(np.arange(first, first + len(chunk)), 3))
        columns.append(triangles[face].ravel())
        weights.append(w.ravel())
    return sparse.csr_matrix((np.concatenate(weights), (np.concatenate(rows), np.concatenate(columns))),
                             shape=(len(targets), len(points)))


# the variables plotting() can show: name -> (label for the colour bar, colour map)
MAP_VARIABLES = {
    'temperature': ('Temperature (K)', 'viridis'),
    'surface temperature': ('Temperature of the ground or sea surface (K)', 'viridis'),
    'geopotential height': ('Height of layer (m)', 'viridis'),
    'vertical wind': ('Vertical wind (cm/s, upward positive)', 'RdBu_r'),
    'surface pressure': ('Surface pressure (hPa)', 'viridis'),
    'sea-level pressure': ('Pressure brought down to sea level (hPa)', 'viridis'),
    'ground height': ('Height of the ground (m)', 'terrain'),
    'land fraction': ('Fraction of land (0: sea, 1: land)', 'BrBG_r'),
    'sea ice': ('Fraction covered by sea ice', 'Blues_r'),
    # water (see moisture.py)
    'humidity': ('Water vapour (g per kg of air)', 'YlGnBu'),
    'relative humidity': ('Relative humidity (%)', 'YlGnBu'),
    'cloud': ('Fraction of the layer that is cloud', 'gray'),
    'cloud cover': ('Fraction of the sky covered by cloud', 'gray'),
    'precipitable water': ('Water vapour in the column: precipitable water (mm, i.e. kg/m2)', 'YlGnBu'),
    'precipitation': ('Precipitation falling now (mm/day)', 'Blues'),
    'evaporation': ('Evaporation (mm/day)', 'Blues'),
    'soil water': ('Water in the ground (mm)', 'YlGnBu'),
}


# map variables that are the same in every layer: shown with the winds in the lowest layer
SURFACE_VARIABLES = ('surface temperature', 'surface pressure', 'sea-level pressure', 'ground height', 'land fraction', 'sea ice',
                     'cloud cover', 'precipitable water', 'precipitation', 'evaporation', 'soil water')

# drawn over any map or globe (see overlay_picture): the clouds, as white
# veils as thick as the cloud cover, and where rain (or snow) is falling now,
# in the colours of a weather radar (green, then yellow, then red as it gets heavier)
OVERLAYS = ('clouds', 'rain')
# rain lighter than this (mm/day) isn't shown; RAIN_HEAVY and more is red
RAIN_LIGHTEST = 1.0
RAIN_HEAVY = 50.0
# the radar's colours, from the lightest rain shown to RAIN_HEAVY
RAIN_COLOURS = np.array([[0.2, 0.8, 0.3], [0.1, 0.6, 0.1], [1.0, 0.85, 0.1], [1.0, 0.45, 0.0], [0.85, 0.0, 0.1]])


# size of the map's wind arrows, relative to matplotlib's automatic size
ARROW_SIZE = 0.8


def map_values(atmosphere, variable, layer):
    '''the values of a map variable (see MAP_VARIABLES) at every pixel, in layer'''
    fields = atmosphere.pixel_fields
    if variable == 'temperature':
        return fields.air_temp[:, layer]
    if variable == 'surface temperature':
        return fields.ground_temp.copy()
    if variable == 'geopotential height':
        return fields.geopotential[:, layer] / constants.GRAVITY
    if variable == 'vertical wind':
        # the model's own vertical motion, sigma_dot (on the layer interfaces,
        # averaged to the middle of the layer), as an upward speed:
        # w = -R T sigma_dot / (g sigma)
        sigma_dot = 0.5 * (fields.sigma_dot[:, layer] + fields.sigma_dot[:, layer + 1])
        return -100 * SPEC_GAS_CONST * fields.air_temp[:, layer] * sigma_dot / (constants.GRAVITY * atmosphere.levels[layer])
    if variable == 'surface pressure':
        return np.exp(fields.surface_pressure) / 100
    if variable == 'sea-level pressure':
        # (as on a weather map: without the drop in pressure over high ground)
        from regrid import sea_level_log_pressure
        return np.exp(sea_level_log_pressure(fields)) / 100
    if variable == 'ground height':
        return fields.surface_height.copy()
    if variable == 'land fraction':
        return fields.land_fraction.copy()
    if variable == 'sea ice':
        return fields.sea_ice.copy()
    if variable == 'humidity':
        return 1000*fields.humidity[:, layer]
    if variable == 'relative humidity':
        import moisture
        return 100*moisture.relative_humidity(atmosphere)[:, layer]
    if variable == 'cloud':
        return fields.cloud_fraction[:, layer].copy()
    if variable == 'cloud cover':
        return fields.cloud_cover.copy()
    if variable == 'precipitable water':
        import moisture
        return np.sum(fields.humidity*moisture.layer_mass(atmosphere), axis=1)
    if variable == 'precipitation':
        return 86400*fields.precipitation
    if variable == 'evaporation':
        return 86400*fields.evaporation
    if variable == 'soil water':
        return fields.soil_water.copy()
    raise ValueError('unknown map variable: ' + variable)


def overlay_values(atmosphere, overlays):
    '''the values the overlays shown are drawn from, at every pixel:
    {'clouds': cloud cover (0-1), 'rain': precipitation now (mm/day)}'''
    fields = atmosphere.pixel_fields
    values = {}
    if 'clouds' in overlays:
        values['clouds'] = fields.cloud_cover.copy()
    if 'rain' in overlays:
        values['rain'] = 86400*fields.precipitation
    return values


def overlay_picture(values):
    '''an RGBA picture (values' shape + (4,)) of the overlays, from
    overlay_values interpolated onto a picture's points: white clouds, as
    opaque as 0.8 x the cloud cover, and over them, where it is raining,
    the colours of a weather radar (RAIN_COLOURS), heavier and more opaque
    on a log scale from RAIN_LIGHTEST to RAIN_HEAVY mm/day. Transparent where
    there is neither'''
    shape = next(iter(values.values())).shape
    picture = np.zeros(shape + (4,))
    if 'clouds' in values:
        alpha = 0.8*np.clip(values['clouds'], 0, 1)
        picture[..., :3] = 1.0
        picture[..., 3] = alpha
    if 'rain' in values:
        rain = np.nan_to_num(values['rain'])
        strength = np.clip(np.log(np.maximum(rain, 1e-9)/RAIN_LIGHTEST)/np.log(RAIN_HEAVY/RAIN_LIGHTEST), 0, 1)
        alpha = np.where(rain >= RAIN_LIGHTEST, 0.3 + 0.6*strength, 0.0)
        position = strength*(len(RAIN_COLOURS) - 1)
        below_colour = np.minimum(position.astype(int), len(RAIN_COLOURS) - 2)
        part = (position - below_colour)[..., None]
        colour = RAIN_COLOURS[below_colour]*(1 - part) + RAIN_COLOURS[below_colour + 1]*part
        # (the rain 'over' the clouds)
        below = picture[..., 3:]
        total = alpha[..., None] + below*(1 - alpha[..., None])
        picture[..., :3] = np.where(total > 0, (colour*alpha[..., None] + picture[..., :3]*below*(1 - alpha[..., None]))
                                    / np.maximum(total, 1e-9), 0.0)
        picture[..., 3] = total[..., 0]
    return picture


def mean_surface_pressure(atmosphere):
    '''the mean surface pressure over the planet (hPa)'''
    pressure = np.exp(atmosphere.pixel_fields.surface_pressure)
    return np.sum(pressure*atmosphere.pixel_area)/np.sum(atmosphere.pixel_area)/100


def layer_description(atmosphere, layer):
    '''e.g. 'layer 10 (sigma 0.47, ~477 hPa, ~5.5 km)', counting from 1 at the
    ground; the pressure for the mean surface pressure'''
    height = np.mean(atmosphere.pixel_fields.geopotential[:, layer]) / constants.GRAVITY / 1000
    pressure = atmosphere.levels[layer]*mean_surface_pressure(atmosphere)
    return f'layer {layer + 1} (sigma {atmosphere.levels[layer]:.2f}, ~{pressure:.3g} hPa, ~{height:.1f} km)'


def outline_from_atmosphere(atmosphere):
    '''an outline of the terrain from the model's own pixels (for a run
    without its pictures, e.g. carried on from a saved state): where the land
    fraction crosses one half, or (no seas) contours of the height of the
    ground, interpolated onto a 1-degree map. As terrain.outline'''
    from terrain import contour_lines
    fields = atmosphere.pixel_fields
    lon, lat = np.meshgrid(np.radians(np.arange(-179.5, 180, 1.0)), np.radians(np.arange(89.5, -90, -1.0)))
    to_map = triangle_interpolation(np.array(atmosphere.cartesian_coords), unit_vectors_on(lon, lat).reshape(-1, 3))
    if fields.land_fraction.min() < 0.5 < fields.land_fraction.max():
        return contour_lines((to_map @ fields.land_fraction).reshape(lon.shape), 0.5)
    height = (to_map @ fields.surface_height).reshape(lon.shape)
    low, high = height.min(), height.max()
    if high <= low:
        return []
    return [line for fraction in (0.25, 0.5, 0.75) for line in contour_lines(height, low + fraction*(high - low))]


def joined(lines):
    '''lines (arrays of points) joined into one array, separated by NaNs, to
    draw as a single line (much quicker than one line each)'''
    if not lines:
        return np.empty((0, lines[0].shape[1] if lines else 2))
    gap = np.full((1, lines[0].shape[1]), np.nan)
    return np.concatenate([part for line in lines for part in (line, gap)])


def plotting(fig, atmosphere, time, plot_index, variable='geopotential height', outline=None, points=None, overlays=()):
    '''a map of one variable (see MAP_VARIABLES) in one layer (plot_index,
    from 0 at the ground) as filled contours, with the wind in that layer
    as arrows (surface pressure: with the wind in the lowest layer), and
    outline (terrain.outline: coastlines, or contours of the ground), and
    points ((longitude, latitude) in degrees, e.g. the pixel centres, as red
    dots), if given, and overlays (see OVERLAYS: 'clouds', 'rain') drawn over
    the colours. Use this
    within the simulation run() loop. The middle layer (sigma ~0.5, ~5 km up)
    with geopotential height is the usual weather map, like one at 500 hPa:
    winds blow along the contours, anticlockwise round lows in the northern
    hemisphere.'''
    plt.figure(fig.number)
    fig.clf()
    if variable in SURFACE_VARIABLES:
        plot_index = 0

    # a regular latitude-longitude grid, every 2 degrees, for the contours,
    # and every 8 degrees for the wind arrows (close enough to show the
    # circulation round individual weather systems on a full-window plot)
    longitudes = np.radians(np.arange(-180, 181, 2.0))
    latitudes = np.radians(np.arange(-90, 91, 2.0))
    arrow_lon, arrow_lat = np.meshgrid(np.radians(np.arange(-180, 180, 8.0)), np.radians(np.arange(-80, 81, 8.0)))
    # (the interpolation onto these grids is worked out once per atmosphere)
    if getattr(atmosphere, 'map_interpolation', None) is None:
        lon_grid, lat_grid = np.meshgrid(longitudes, latitudes)
        atmosphere.map_interpolation = (
            triangle_interpolation(np.array(atmosphere.cartesian_coords), unit_vectors_on(lon_grid, lat_grid).reshape(-1, 3)),
            triangle_interpolation(np.array(atmosphere.cartesian_coords_boundaries),
                                   unit_vectors_on(arrow_lon, arrow_lat).reshape(-1, 3)))
    to_map, to_arrows = atmosphere.map_interpolation

    label, colours = MAP_VARIABLES[variable]
    values = (to_map @ map_values(atmosphere, variable, plot_index)).reshape(len(latitudes), len(longitudes))
    if colours == 'RdBu_r':
        # centred on zero, so rising (red) and sinking (blue) air stand out
        largest = max(np.abs(values).max(), 1e-6)
        levels = np.linspace(-largest, largest, 21)
    else:
        levels = 20
    plt.contourf(np.degrees(longitudes), np.degrees(latitudes), values, levels=levels, cmap=colours)
    colour_bar = plt.colorbar()
    colour_bar.set_label(label, rotation=270, labelpad=15)
    if overlays:
        shown = {name: (to_map @ values_).reshape(len(latitudes), len(longitudes))
                 for name, values_ in overlay_values(atmosphere, overlays).items()}
        if shown:
            plt.imshow(overlay_picture(shown), extent=(-181, 181, -91, 91), origin='lower', interpolation='bilinear',
                       aspect='auto', zorder=1.5)

    # winds, interpolated as 3D vectors, then turned into east and north components
    ops = atmosphere.ops
    wind = (atmosphere.boundary_fields.wind_u[:, plot_index, None]*ops.boundary_east
            + atmosphere.boundary_fields.wind_v[:, plot_index, None]*ops.boundary_south)
    wind = (to_arrows @ wind).reshape(arrow_lon.shape + (3,))
    east = np.stack([-np.sin(arrow_lon), np.cos(arrow_lon), np.zeros_like(arrow_lon)], axis=-1)
    north = np.stack([-np.sin(arrow_lat)*np.cos(arrow_lon), -np.sin(arrow_lat)*np.sin(arrow_lon), np.cos(arrow_lat)], axis=-1)
    arrows = plt.quiver(np.degrees(arrow_lon), np.degrees(arrow_lat), (wind*east).sum(-1), (wind*north).sum(-1))
    # arrows 20% smaller (length and width) than matplotlib's automatic size,
    # which looked crowded at this spacing
    arrows._init()
    arrows.scale /= ARROW_SIZE
    arrows.width *= ARROW_SIZE
    if outline:
        line = joined(outline)
        plt.plot(line[:, 0], line[:, 1], color='black', linewidth=0.6, alpha=0.8)
    if points is not None:
        plt.plot(points[:, 0], points[:, 1], linestyle='none', marker='.', markersize=2, color='red')

    plt.xlim(-180, 180)
    plt.ylim(-90, 90)
    plt.xlabel('Longitude (degrees)')
    plt.ylabel('Latitude (degrees)')
    where = 'winds in the lowest layer' if variable in SURFACE_VARIABLES else layer_description(atmosphere, plot_index)
    plt.title(f'{variable.capitalize()}, {where}.  TIME: {time / constants.DAY:.2f} days')
    plt.pause(0.01)


def polar_diagnostic_plotting(atmosphere):
    ''' call this before the simulation starts, i.e. in main.py'''

    polar_points = []
    polar_points_loc = []
    for pixel in atmosphere.pixels:
        if pixel.is_polar:
            if pixel.latitude < np.pi/2:
                polar_points.append(pixel)
                polar_points_loc.append((pixel.latitude, pixel.longitude))

    # plot a sphere for the underlying planet
    t_vals = np.linspace(0, 1, 2000)
    fig = plt.figure(num="CLAuDE")
    ax = fig.add_subplot(111, projection='3d')
    # plot the unit sphere for reference (optional)
    u = np.linspace(0, 2 * np.pi, 100)
    v = np.linspace(0, np.pi, 100)
    x = np.outer(np.cos(u), np.sin(v))
    y = np.outer(np.sin(u), np.sin(v))
    z = np.outer(np.ones(np.size(u)), np.cos(v))
    ax.plot_surface(x, y, z, color='y', alpha=0.15)

    # convert points stored in spherical polars to cartesians for plotting
    points_carte = [
        polar_to_cartesian(point) for point in polar_points_loc
    ]

    boundary_carte = []
    polar_boundary_carte = []
    for pixel in polar_points:
        for boundary in pixel.boundaries:
            loc = polar_to_cartesian((boundary.latitude, boundary.longitude))
            boundary_carte.append(loc)
            if boundary.is_polar:
                polar_boundary_carte.append(loc)

    # plot generator points
    for point in points_carte:
        ax.scatter(point[0], point[1], point[2], c='blue')
    for boundary in boundary_carte:
        ax.scatter(boundary[0], boundary[1], boundary[2], c='red')
    for boundary in polar_boundary_carte:
        ax.scatter(boundary[0], boundary[1], boundary[2], c='green')

    # plot pole
    ax.scatter(0, 0, 1, c='black', alpha=0.5)

    # set plotting display, inital angle, title
    ax.azim = 10
    ax.elev = 40
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zticks([])
    fig.set_size_inches(8, 8)
    plt.suptitle(
        'blue = polar pixel locations, red = boundary midpoints, green = polar boundary'
    )
    plt.show()


def advection_diagnostic_plotting(fig, atmosphere, pixel_number):
    ''' use this within the simulation run() loop'''

    index = -1

    plt.figure(fig.number)
    plt.cla()

    chosen_pixel = atmosphere.pixels[pixel_number]
    plt.scatter(chosen_pixel.longitude, chosen_pixel.latitude, color='red')
    plt.text(chosen_pixel.longitude+0.01, chosen_pixel.latitude+0.01, 'total flux: '+str(round(chosen_pixel.flux[index], 2)))

    for boundary in chosen_pixel.boundaries:

        lon_diff = boundary.longitude - chosen_pixel.longitude
        lat_diff = boundary.latitude - chosen_pixel.latitude

        # check if boundary goes over longitude (circular)
        # boundary and move boundary to effective location
        if lon_diff < - 1.5*np.pi:
            lon_diff += 2*np.pi
        elif lon_diff > 1.5*np.pi:
            lon_diff -= 2*np.pi

        # check if boundary goes over the pole and
        # move boundary to effective location
        if boundary.is_polar:
            lon_diff -= np.pi
            if boundary.latitude < 0.5*np.pi:
                lat_diff += 2*boundary.latitude
            elif boundary.latitude > 0.5*np.pi:
                lat_diff += 2*(np.pi - boundary.latitude)

        pad = -0.06

        if boundary.relative_pos[0][0] == chosen_pixel.name:
            rp = boundary.relative_pos[0][1:]
        elif boundary.relative_pos[1][0] == chosen_pixel.name:
            rp = boundary.relative_pos[1][1:]

        plt.scatter(boundary.longitude, boundary.latitude, color='blue')

        plt.quiver(boundary.longitude, boundary.latitude,
                   boundary.wind_u[index], boundary.wind_v[index])

        u = boundary.wind_u[index]
        v = boundary.wind_v[index]

        contribution = np.dot([u, v], rp)/boundary.length

        plt.text(boundary.longitude+0.01+pad, boundary.latitude + 0.07, 'u: ('+str(round(u, 3))+','+str(round(v, 3))+')')

        plt.text(boundary.longitude+0.01+pad, boundary.latitude + 0.05, 'contribution: '+str(round(contribution, 3)))

        if contribution > 0:
            plt.text(boundary.longitude+0.01+pad,
                     boundary.latitude+0.03, 'flow: out')
        else:
            plt.text(boundary.longitude+0.01+pad, boundary.latitude+0.03, 'flow: in')

    plt.gca().axis('equal')
    plt.xlabel('Longitude')
    plt.ylabel('Latitude')
    plt.pause(0.01)


def plotting_init(plot_num: str):
    fig = plt.figure(num=plot_num)
    fig.set_size_inches((7, 5))

    plt.ion()
    # plt.show()
    plt.pause(0.01)

    return fig


def visualise_pixels(atmosphere, fig=None):
    '''display the pixels created in the atmosphere object, the centre points,
    boundaries, and voronoi vertices
    NB this looks DREADFUL with more than ~50 points, use cautiously

    call before the simulation loop starts'''
    plt.cla()

    # height (unit sphere) above which points are plotted
    thresh = 0.35

    # convert points stored in spherical polars to cartesians for plotting
    points_carte = [
        polar_to_cartesian(point) for point in atmosphere.pixel_locations
    ]
    sv = SphericalVoronoi(points_carte, radius=1.0, threshold=1e-6)
    sv.sort_vertices_of_regions()

    # plot a sphere for the underlying planet
    t_vals = np.linspace(0, 1, 2000)
    if fig is None:
        fig = plt.figure(num="CLAuDE")
    ax = fig.add_subplot(111, projection='3d')
    # plot the unit sphere for reference (optional)
    u = np.linspace(0, 2 * np.pi, 100)
    v = np.linspace(0, np.pi, 100)
    x = np.outer(np.cos(u), np.sin(v))
    y = np.outer(np.sin(u), np.sin(v))
    z = np.outer(np.ones(np.size(u)), np.cos(v))
    ax.plot_surface(x, y, z, color='y', alpha=0.15)

    # plot generator points
    for point in points_carte:
        if point[2] > thresh:
            ax.scatter(point[0], point[1], point[2], c='b')

    # plot Voronoi vertices (indices 0,1,2 are x,y,z coords respectively)
    # ax.scatter(sv.vertices[:, 0], sv.vertices[:, 1], sv.vertices[:, 2], c='g')

    # draw the boundaries around each pixel
    for region in sv.regions:
        n = len(region)  # number of boundaries to that region
        for j in range(n):

            start = sv.vertices[region][j]
            end = sv.vertices[region][(j + 1) % n]

            if start[2] > thresh or end[2] > thresh:
                result = geometric_slerp(start, end, t_vals)
                ax.plot(result[..., 0],
                        result[..., 1],
                        result[..., 2],
                        c='k')

    # plot the midpoint of each boundary
    for boundary in atmosphere.boundaries:
        x, y, z = polar_to_cartesian((boundary.latitude, boundary.longitude))
        if z > thresh:
            ax.scatter(x, y, z, c='k')

    ax.scatter(0, 0, 1, c='red')
    # set plotting display, inital angle, title
    ax.azim = 10
    ax.elev = 40
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zticks([])
    fig.set_size_inches(8, 8)
    plt.suptitle(
        'blue = data locations, black = boundary locations'
        # 'blue = pixel locations, green = voronoi vertices, black = midpoints'
    )

    plt.show()


def zonal_visualisation(fig, atmosphere: Atmosphere, time):
    '''Creates a Basic 'Zonal' Slice of the Atmosphere.
        Takes a slice of every longitude and converts the 3D Lat/Lon/Pressure into 2D Lat/Avg. Pressure
    '''
    ### Currently Binning the stuff is not perfect, and I think might be negatively influencing the output

    #Default dict allows us to just create new dictionary elements and it'll immediately create an empty List
    buckets: defaultdict[list[Boundary]] = defaultdict(list)

    # Put the boundaries into bins of equal width in latitude, from pole to
    # pole (more, narrower bins at higher resolution: ~10 boundaries in each
    # polar bin)
    num_boundaries = len(atmosphere.boundaries)
    num_bins = dynamics.zonal_bin_count(num_boundaries)
    for boundary in atmosphere.boundaries:
        bin_index = min(int(boundary.latitude / np.pi * num_bins), num_bins - 1)
        buckets[bin_index].append(boundary)
    buckets = dict(sorted(buckets.items()))

    ### End Bucketing

    ### We now take the buckets and convert them into only the data we desire per bucket
    results = []
    for index in buckets:
        boundaries = buckets[index]
        referenced_pixels = np.ravel([list(boundary.bordering_pixels) for boundary in boundaries])
        gnd_temp = np.mean([pixel.ground_temp for pixel in referenced_pixels])

        # Takes the property from every pixel and then takes the mean of that list, over every Pressure Level
        # This is probably not the best way to reshape them

        air_temps_gross = [pixel.air_temp for pixel in referenced_pixels]
        # air_temps_gross = [pixel.air_temp for pixel in referenced_pixels]
        air_temps = []
        for i in range(len(air_temps_gross[0])):
            air_temps.append(np.mean([air_temp[i] for air_temp in air_temps_gross]))

        wind_gross = [boundary.wind_u for boundary in boundaries]
        wind_us = []
        for i in range(len(wind_gross[0])):
            wind_us.append(np.mean([wind[i] for wind in wind_gross]))

        wind_gross = [boundary.wind_v for boundary in boundaries]
        wind_vs = []
        for i in range(len(wind_gross[0])):
            wind_vs.append(np.mean([wind[i] for wind in wind_gross]))

        # (boundary.latitude is colatitude in radians: convert to latitude in degrees)
        lats = [90 - np.degrees(boundary.latitude) for boundary in boundaries]
        lat_mid = np.mean(lats)

        results.append([np.full(len(air_temps), lat_mid), atmosphere.levels, air_temps, wind_us, wind_vs])
    # The transposition converts it from slices of longitudes to slices of the data inside each longitude,
    # This means drawing it can be done with list indexing, rather than decomposing them
    # This step could be redone with variables of lists instead of the variable 'results'
    transposed = np.transpose(np.array(results), (1, 0, 2))
    # End Reformatting

    # Finally, draw the data

    # fig = plt.figure(num="Zonal")
    fig.clf()
    plt.xlabel("Latitude (degrees)")
    plt.ylabel("Sigma")

    contour = plt.contourf(transposed[0], transposed[1], transposed[2], levels=20)
    cbar = plt.colorbar(pad=0.12)        # (room for the pressure axis)
    cbar.set_label('Temperature (K)', rotation=270, labelpad=15)

    # zonal mean wind: solid lines westerly (u > 0), dashed easterly, every
    # 1, 2 or 5 m/s depending on how strong the winds are
    strongest = np.abs(transposed[3]).max()
    spacing = 1 if strongest < 8 else 2 if strongest < 20 else 5
    max_wind = max(spacing, np.ceil(strongest / spacing) * spacing)
    wind_levels = [level for level in np.arange(-max_wind, max_wind + spacing, spacing) if level != 0]
    wind_contours = plt.contour(transposed[0], transposed[1], transposed[3], colors='white',
                                levels=wind_levels, linewidths=1)
    plt.clabel(wind_contours, fmt='%d', fontsize=8)

    plt.xlim(left=-90, right=90)
    plt.ylim(bottom=max(atmosphere.levels), top=min(atmosphere.levels))
    # pressure on the right-hand side (for the mean surface pressure)
    surface = mean_surface_pressure(atmosphere)
    pressure_axis = plt.gca().secondary_yaxis('right', functions=(lambda sigma: sigma*surface,
                                                                  lambda pressure: pressure/surface))
    pressure_axis.set_ylabel('Pressure (hPa)')

    # arrows: the overturning circulation (Hadley, Ferrel and polar cells),
    # i.e. the zonal-mean flow along lines of constant mass streamfunction
    # (see dynamics.update_overturning). Each arrow points the way air moves
    # across the plot, so latitude and sigma are both converted to fractions
    # of the axes per day; the longest arrow is 6% of the plot.
    dynamics.update_overturning(atmosphere)
    overturning = atmosphere.overturning
    sigma_span = max(atmosphere.levels) - min(atmosphere.levels)
    lat_per_day = np.degrees(overturning['v_north'] / constants.PLANETARY_RADIUS) * constants.DAY / 180
    sigma_per_day = overturning['sigma_dot'] * constants.DAY / sigma_span
    # (no arrows poleward of 80 degrees: there the vertical motion is
    # calculated by dividing by cos(latitude), which magnifies any error)
    polar = np.abs(overturning['latitude']) > 80
    lat_per_day[polar] = 0.0
    sigma_per_day[polar] = 0.0
    longest = np.hypot(lat_per_day, sigma_per_day).max()
    if longest > 0:
        stride = max(1, atmosphere.n_levels // 20)     # at most ~20 rows of arrows
        lat_grid, sigma_grid = np.meshgrid(overturning['latitude'], atmosphere.levels, indexing='ij')
        scale = 0.06 / longest
        plt.quiver(lat_grid[:, ::stride], sigma_grid[:, ::stride],
                   (lat_per_day * scale * 180)[:, ::stride], (sigma_per_day * scale * sigma_span)[:, ::stride],
                   angles='xy', scale_units='xy', scale=1, color='black', width=0.002)
    plt.title('TIME: ' + str(round(time / constants.DAY, 2)).zfill(2) + " days")

    plt.pause(0.01)


def pixel_boundaries_viz(pixel):
    plt.cla()

    plt.scatter(0, 0, color='red')

    for boundary in pixel.boundaries:
        if boundary.relative_pos[0][0] == pixel.name:
            rp = boundary.relative_pos[0][1:]
        else:
            rp = boundary.relative_pos[1][1:]

        rp[0] /= boundary.length
        rp[1] /= boundary.length

        perp = [rp[1], -rp[0]]

        plt.axline((rp[0]-rp[1], rp[1]+rp[0]), (rp[0]+rp[1], rp[1]-rp[0]), alpha=0.5)
        plt.scatter(rp[0], rp[1], color='black')

    plt.title('pixel '+str(pixel.name)+', (lat,lon) = ('+str(round(pixel.latitude, 2))+', '+str(round(pixel.longitude, 2))+')')
    plt.xlim(-1.5, 1.5)
    plt.ylim(-1.5, 1.5)
    plt.show()

def plot_voxel(fig, atmosphere: Atmosphere, pixel_num: int):
    fig.clf()
    ax = fig.add_subplot(111, projection='3d')
    
    # Get the pixel of interest
    pixel = atmosphere.pixels[pixel_num]

    attr = "air_temp"

    px = [[0 for _ in range(atmosphere.n_levels)]]
    py = [[0 for _ in range(atmosphere.n_levels)]]
    pz = [[p for p in atmosphere.levels]]
    attrs = [pixel.__getattribute__(attr)[::-1]]

    for boundary in pixel.boundaries:
        if boundary.relative_pos[0][0] == pixel.name:
            rel_pixel_pos = boundary.relative_pos[0][1:]
        else:
            rel_pixel_pos = boundary.relative_pos[1][1:]

        for neighbour in boundary.bordering_pixels:
            if neighbour.name == pixel.name:
                continue
            else:
                # This is now the pixel on the other side of the boundary
                # From here we can extract values
                attrs_tmp = neighbour.__getattribute__(attr)
                attrs.append(attrs_tmp[::-1])

        rel_pixel_pos[0] /= boundary.length
        rel_pixel_pos[1] /= boundary.length

        px.append([rel_pixel_pos[0] for _ in range(atmosphere.n_levels)])
        py.append([rel_pixel_pos[1] for _ in range(atmosphere.n_levels)])
        pz.append([p for p in atmosphere.levels])

    sc = ax.scatter(px, py, pz, c=attrs, cmap='coolwarm', marker='o')
    
    # Add a color bar to show the temperature scale
    cbar = plt.colorbar(sc, ax=ax, pad=0.1)
    cbar.set_label('Air Temp (k)')

    plt.title('pixel '+str(pixel.name)+', (lat,lon) = ('+str(round(pixel.latitude, 2))+', '+str(round(pixel.longitude, 2))+')')
    plt.xlim(-1.5, 1.5)
    plt.ylim(-1.5, 1.5)
    plt.show()

def plot_pixel_and_neighbour_heating(fig, atmosphere: Atmosphere, pixel_num: int):
    """
    Plot a 3D grid of pixels with a property (e.g., temperature) represented by color.

    Parameters:
    - positions: Nx3 array of positions of the pixels in 3D space (x, y, z coordinates).
    - properties: N array representing the property of each pixel (e.g., temperature).
    - magnitude_property: N array representing the magnitude of the property to visualize with color or size.
    """
    # Create a 3D plot
    fig.clf()
    ax = fig.add_subplot(111, projection='3d')
    
    # Get the pixel of interest
    pixel = atmosphere.pixels[pixel_num]
    
    xs = [pixel.x]
    ys = [pixel.y]
    zs = [pixel.z]
    heatings = [pixel.solar_heating]
    
    sc = ax.scatter(xs, ys, zs, s=50, marker='x')
    
    for boundary in pixel.boundaries:
        for p in boundary.bordering_pixels:
            xs.append(p.x)
            ys.append(p.y)
            zs.append(p.z)
            heatings.append(p.solar_heating)

    xs = np.array(xs)
    ys = np.array(ys)
    zs = np.array(zs)
    heatings = np.array(heatings)
    
    # Normalize the magnitude_property for color mapping
    norm = plt.Normalize(heatings.min(), heatings.max())
    colors = cm.jet(norm(heatings))  # Use colormap to represent magnitude
    
    # Plot each point in 3D space with color indicating the magnitude of the property
    sc = ax.scatter(xs, ys, zs, c=heatings, cmap='coolwarm', s=100, marker='o')
    
    # Add a color bar to show the temperature scale
    cbar = plt.colorbar(sc, ax=ax, pad=0.1)
    cbar.set_label('Magnitude of Heating')
    
    # Label axes
    ax.set_xlabel('X Axis')
    ax.set_ylabel('Y Axis')
    ax.set_zlabel('Z Axis')
    
    ax.set_title('3D Pixel Grid with Normalized Heating Magnitude')
