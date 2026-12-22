'''The planet's terrain (the height of the ground, and where there is sea),
from pictures supplied by the user: see [terrain] in settings.toml.

What is needed:
  - a height map: a greyscale picture of the whole planet, brighter where the
    ground is higher, in the usual latitude-longitude layout ('equirectangular'):
    twice as wide as it is tall, the top edge the north pole, the bottom
    edge the south pole, the left and right edges 180 degrees west/east, and
    longitude 0 down the middle. Any common picture format (PNG, JPEG, TIFF,
    ...); colour pictures are turned to grey first. 16-bit greyscale PNGs
    and TIFFs are used at their full precision;
  - the heights of black and of white (metres above sea level): grey is
    turned into height in proportion between them;
  - where the seas are, if any: none; everywhere below sea level (height 0);
    or from a second picture, the land map, white for land and black for sea
    (same layout); or everywhere (an ocean planet, which needs no height map:
    see grid.build_atmosphere).

How it is used (see sample_terrain):
  1. each picture is resized to exactly twice as wide as tall (stretching
     it if it wasn't), averaging over the picture's own pixels;
  2. its grey is turned into height (and sea, where the seas are, is at
     height 0: its surface);
  3. each of the model's pixels gets the average height of the map over the
     area it covers, and its land fraction (the fraction of that area that
     is land), so coastlines are gradual rather than sudden;
  4. features too small for the model's pixels to represent (about two
     pixels across) are smoothed away (SMOOTHING): narrow mountain ranges are
     lowered, broad plateaus kept;
  5. optionally, extra pixels are placed where the terrain is steepest
     (place_pixels), where the evenly spaced ones represent it worst.

The model then uses the height of the ground in the hydrostatic equation (the
air over a mountain starts at a lower pressure), and the land fraction for
the heat capacity of the surface and its friction (see grid.set_terrain).
'''
import os

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.spatial import SphericalVoronoi, cKDTree

from fibonacci_spiral import fibonacci

# how the seas are found ('[terrain] seas')
SEA_CHOICES = ('none', 'below sea level', 'land map', 'everywhere')

# the strength of the smoothing of the terrain on the model's grid (see
# smooth): the strongest that kept Earth's broad plateaus (Tibet, Antarctica,
# the Rockies) within 5% of their heights on the map at 5000 pixels, while
# taking ~25% off the steepest steps between neighbouring pixels
SMOOTHING = 0.1

# the map is worked with at this size (pixels across; half as many down),
# or twice it for grids of more than 20,000 pixels: ~100 map pixels to each
# model pixel or more
MAP_WIDTH = 2048

# each pixel all land or all sea (True: land if at least half of it is), or
# (False) the fraction of it that is land. A pixel of part land, part sea
# has one ground temperature, and its sea evaporates into the air above its
# land: along Earth's desert coasts (the Atacama, Namibia, Sonora, Arabia),
# whose seas are warm in the model, they rained 5-15 mm/day
# (DYNAMICS_ASSESSMENT.md, section 15)
WHOLE_PIXELS = False


def resolve(path, settings_folder=None):
    '''a picture's path: as given, or relative to the settings file's folder,
    or to this folder (where the bundled maps are)'''
    if not path or os.path.isabs(path):
        return path
    for folder in (settings_folder, os.getcwd(), os.path.dirname(os.path.abspath(__file__))):
        if folder and os.path.exists(os.path.join(folder, path)):
            return os.path.join(folder, path)
    return path


def read_picture(path, width):
    '''a picture as grey from 0 (black) to 1 (white), resized to width x
    width/2 by averaging, and a description of it (its size, and whether it
    had to be stretched)'''
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None       # (large maps are fine)
    with Image.open(path) as picture:
        size, mode = picture.size, picture.mode
        if mode in ('I;16', 'I;16B', 'I;16L', 'I', 'F'):
            # 16-bit (or more) greyscale: keep its precision
            values = np.asarray(picture, dtype=np.float64)
            top = 65535.0 if mode.startswith('I;16') or values.max() > 255 else 255.0
            grey = Image.fromarray((values/top).astype(np.float32), mode='F')
        else:
            grey = picture.convert('L')
        grey = grey.resize((width, width//2), Image.BOX)
    values = np.asarray(grey, dtype=np.float64)
    if mode not in ('I;16', 'I;16B', 'I;16L', 'I', 'F'):
        values = values/255.0
    note = f'{os.path.basename(path)}: {size[0]} x {size[1]}'
    if abs(size[0]/size[1] - 2) > 0.02:
        note += f' (not twice as wide as tall: stretched to fit; is it a latitude-longitude map?)'
    return values, note


_cache = {}


def read_terrain(terrain, width=MAP_WIDTH, settings_folder=None):
    '''the height (m) and land (1) or sea (0) of each cell of a width x
    width/2 latitude-longitude map, from the [terrain] settings, and notes on
    how the pictures were read'''
    height_path = resolve(terrain['height_map'], settings_folder)
    land_path = resolve(terrain['land_map'], settings_folder) if terrain['seas'] == 'land map' else ''
    key = (height_path, os.path.getmtime(height_path), land_path,
           os.path.getmtime(land_path) if land_path else 0, float(terrain['height_of_black']),
           float(terrain['height_of_white']), terrain['seas'], width)
    if key not in _cache:
        grey, note = read_picture(height_path, width)
        notes = [note]
        black, white = float(terrain['height_of_black']), float(terrain['height_of_white'])
        height = black + (white - black)*grey
        if terrain['seas'] == 'land map':
            land_grey, note = read_picture(land_path, width)
            notes.append(note)
            land = (land_grey >= 0.5).astype(float)
        elif terrain['seas'] == 'below sea level':
            # land: more than half a grey level above sea level (so a sea drawn
            # at the grey of sea level is sea), less any specks of land or sea
            # a single map pixel across (e.g. from a compressed picture's noise)
            from scipy.ndimage import median_filter
            half_grey = 0.5*(white - black)/255
            land = median_filter((height > half_grey).astype(float), size=3, mode='wrap')
        elif terrain['seas'] == 'everywhere':
            land = np.zeros_like(height)
        else:
            land = np.ones_like(height)
        # the sea's surface is at sea level
        height = np.where(land > 0, height, 0.0)
        _cache.clear()
        _cache[key] = (height, land, notes)
    return _cache[key]


class Map:
    '''the cells of a latitude-longitude map, as unit vectors and areas'''

    def __init__(self, height, land):
        rows, columns = self.shape = height.shape
        latitude = np.radians(90 - (np.arange(rows) + 0.5)*180/rows)
        longitude = np.radians(-180 + (np.arange(columns) + 0.5)*360/columns)
        lon, lat = np.meshgrid(longitude, latitude)
        self.xyz = np.stack([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)], -1).reshape(-1, 3)
        self.area = np.cos(lat).ravel()
        self.area *= 4*np.pi/self.area.sum()           # (steradians)
        self.height = height.ravel()
        self.land = land.ravel()

    def owners(self, xyz):
        '''for each map cell, the pixel it is in (the nearest pixel centre)'''
        return cKDTree(xyz).query(self.xyz, workers=-1)[1]

    def pixel_means(self, owner, n, values):
        area = np.bincount(owner, self.area, n)
        return np.bincount(owner, self.area*values, n)/np.maximum(area, 1e-300), area


def unit_vectors(points):
    '''(longitude, colatitude) pairs -> unit vectors'''
    p = np.asarray(points, dtype=float).reshape(-1, 2)
    return np.stack([np.sin(p[:, 1])*np.cos(p[:, 0]), np.sin(p[:, 1])*np.sin(p[:, 0]), np.cos(p[:, 1])], -1)


def map_for(terrain, n_pixels, settings_folder=None):
    width = MAP_WIDTH if n_pixels <= 20000 else 2*MAP_WIDTH
    height, land, notes = read_terrain(terrain, width, settings_folder)
    return Map(height, land), notes


def laplacian(xyz):
    '''the Laplacian on the pixels' Voronoi cells (sum over neighbours of
    l/d (h_neighbour - h), / area), times each pixel's area (so it is
    dimensionless, in units of its own size), and the cells' areas'''
    voronoi = SphericalVoronoi(xyz, radius=1.0, threshold=1e-6)
    voronoi.sort_vertices_of_regions()
    area = voronoi.calculate_areas()
    owners = {}
    for i, region in enumerate(voronoi.regions):
        for a, b in zip(region, np.roll(region, -1)):
            owners.setdefault((min(a, b), max(a, b)), []).append(i)
    rows, columns, weights = [], [], []
    for (a, b), pair in owners.items():
        if len(pair) != 2:
            continue
        i, j = pair
        length = np.arccos(np.clip(voronoi.vertices[a] @ voronoi.vertices[b], -1, 1))
        distance = np.arccos(np.clip(xyz[i] @ xyz[j], -1, 1))
        rows += [i, j]
        columns += [j, i]
        weights += [length/distance]*2
    n = len(xyz)
    coupling = sparse.csr_matrix((weights, (rows, columns)), shape=(n, n))
    operator = coupling - sparse.diags(np.asarray(coupling.sum(axis=1)).ravel())
    return operator, area           # (operator @ h is area x Laplacian)


def smooth(height, land_fraction, xyz, strength=SMOOTHING):
    '''remove features too small for the grid: solve (1 + strength L^2) h = h0,
    with L the Laplacian in units of each pixel's own size, which damps a
    feature n pixels across by ~1/(1 + strength (2 pi/n)^4): those of two
    pixels by ~90% (with strength 0.1), of ten pixels by ~1%. It keeps the
    average height, and neither raises the sea nor creates new lows'''
    if strength <= 0 or np.ptp(height) == 0:
        return height.copy()
    operator, area = laplacian(xyz)
    L = operator.tocsr()        # (already area x Laplacian: dimensionless)
    smoothed = splu((sparse.identity(len(height)) + strength*(L @ L)).tocsc()).solve(height)
    smoothed = np.maximum(smoothed, height.min())
    smoothed[land_fraction == 0] = 0.0
    return smoothed


def sample_terrain(terrain, points, settings_folder=None, strength=None):
    '''the height of the ground (m) and land fraction of each pixel, at
    points (longitude, colatitude), from the [terrain] settings. Returns
    (height, land_fraction, notes)'''
    xyz = unit_vectors(points)
    planet_map, notes = map_for(terrain, len(xyz), settings_folder)
    owner = planet_map.owners(xyz)
    height, _ = planet_map.pixel_means(owner, len(xyz), planet_map.height)
    land_fraction, _ = planet_map.pixel_means(owner, len(xyz), planet_map.land)
    if WHOLE_PIXELS:
        # (see WHOLE_PIXELS)
        land_fraction = (land_fraction >= 0.5).astype(float)
    strength = float(terrain['smoothing']) if strength is None else strength
    height = smooth(height, land_fraction, xyz, strength)
    return height, land_fraction, notes


def place_pixels(terrain, n_base, n_extra, smallest_pixel=None, settings_folder=None, passes=40, seed=0):
    '''pixel centres, (longitude, colatitude), for n_base evenly spaced
    pixels plus n_extra where the terrain is represented worst.

    Each pixel holds the average height of the ground in it, so the error in
    representing the terrain is the spread of height within each pixel: on
    ground sloping with gradient g, ~ g^2 A / (4 pi) for a pixel of area A.
    Summed over the planet that is ~ the integral of g^2 / rho, with rho = 1/A
    the density of pixels, which for a given number of pixels is smallest
    with rho in proportion to |g|. With the evenly spaced pixels as the
    least density, and the smallest pixel allowed (smallest_pixel, a
    fraction of the evenly spaced pixels' size; it sets the timestep) as the
    greatest, the best density is

        rho = clip(lambda |g|, rho_base, rho_base / smallest_pixel^2)

    with lambda set so that there are n_base + n_extra pixels. |g| is measured
    from the map at the size of the smallest pixels, and the density is
    smoothed so that the pixel size changes gradually (neighbouring pixels
    differ in size by up to ~1.3 times). The pixels are put at that density
    by Lloyd's algorithm: each moves to the centre of mass of its cell,
    weighted by rho^2, starting from the evenly spaced spiral plus the extra
    pixels scattered where the extra density is to go.

    On Earth (10,000 + 2,000 pixels) this represents the terrain as well as
    20,000 evenly spaced pixels; but the timestep is set by the smallest
    pixels, so the run is only ~15% quicker than with 20,000.'''
    if smallest_pixel is None:
        smallest_pixel = float(terrain['smallest_pixel'])
    base = np.array(fibonacci(n_base))
    if n_extra <= 0:
        return base
    planet_map, density, area, owner, rho_base = pixel_density(terrain, n_base, n_base + n_extra, smallest_pixel,
                                                               settings_folder)
    if np.sum(density(1e300)*area) < n_base + n_extra:
        raise ValueError(f'at most about {most_extra_points(terrain, n_base, smallest_pixel, settings_folder)} extra '
                         f'pixels can be placed on {n_base} pixels with the smallest pixel {smallest_pixel:g} of the '
                         'size of the others (the extra pixels can make the pixels smaller only down to that): allow '
                         'smaller pixels, or use fewer extra pixels')
    low, high = 1e-30, 1e30
    for _ in range(200):
        middle = np.sqrt(low*high)
        if np.sum(density(middle)*area) < n_base + n_extra:
            low = middle
        else:
            high = middle
    rho = density(high)[owner]
    return lloyd_pixels(planet_map, base, n_extra, rho, rho_base, passes, seed)


def pixel_density(terrain, n_base, n_total, smallest_pixel, settings_folder=None):
    '''for place_pixels: the map (at the size for n_total pixels), the
    density of pixels as a function of lambda (on a helper grid), the helper
    grid's cells' areas, which helper cell each map cell is in, and the
    evenly spaced pixels' density'''
    planet_map, _ = map_for(terrain, n_total, settings_folder)
    refinement = 1/smallest_pixel
    rho_base = n_base/(4*np.pi)
    rho_max = rho_base*refinement**2
    # |g| at the size of the smallest pixels, from the spread of height in
    # the cells of a helper grid of that size (variance ~ g^2 A / 4 pi)
    n_helper = int(np.ceil(rho_max*4*np.pi))
    helper = unit_vectors(fibonacci(n_helper))
    owner = planet_map.owners(helper)
    mean, area = planet_map.pixel_means(owner, n_helper, planet_map.height)
    mean_square, _ = planet_map.pixel_means(owner, n_helper, planet_map.height**2)
    gradient = np.sqrt(4*np.pi*np.clip(mean_square - mean**2, 0, None)/np.maximum(area, 1e-300))
    _, neighbours = cKDTree(helper).query(helper, 7)
    # (spreads a change of density over ~2 evenly spaced pixels)
    gradation_passes = int(round(4*refinement**2))

    def density(lam):
        log_rho = np.log(np.clip(lam*gradient, rho_base, rho_max))
        for _ in range(gradation_passes):
            log_rho = log_rho[neighbours].mean(axis=1)
        return np.exp(log_rho)

    return planet_map, density, area, owner, rho_base


def most_extra_points(terrain, n_base, smallest_pixel=None, settings_folder=None):
    '''the most extra pixels place_pixels can place on n_base evenly spaced
    ones: where the terrain is steep enough, the pixels can be made smaller
    only down to smallest_pixel times the others' size, so there is room for
    only so many'''
    if smallest_pixel is None:
        smallest_pixel = float(terrain['smallest_pixel'])
    _, density, area, _, _ = pixel_density(terrain, n_base, n_base, smallest_pixel, settings_folder)
    return max(0, int(np.sum(density(1e300)*area)) - n_base)


def lloyd_pixels(planet_map, base, n_extra, rho, rho_base, passes=40, seed=0):
    '''for place_pixels: n_extra pixels added to the evenly spaced ones
    (base), all moved to the density rho (on the map's cells) by Lloyd's
    algorithm'''
    # start: the spiral, plus the extra pixels scattered over the extra density
    rng = np.random.default_rng(seed)
    extra = (rho - rho_base)*planet_map.area
    cumulative = np.cumsum(extra)/np.sum(extra)
    picks = np.minimum(np.searchsorted(cumulative, (np.arange(n_extra) + rng.random())/n_extra), len(extra) - 1)
    xyz = np.vstack([unit_vectors(base), planet_map.xyz[picks] + 1e-3*rng.standard_normal((n_extra, 3))])
    xyz /= np.linalg.norm(xyz, axis=1, keepdims=True)
    # Lloyd's algorithm on the map's cells
    weight = planet_map.area*rho**2
    n = len(xyz)
    for _ in range(passes):
        cell = planet_map.owners(xyz)
        total = np.bincount(cell, weight, n)
        centre = np.stack([np.bincount(cell, weight*planet_map.xyz[:, i], n) for i in range(3)], -1)
        moved = np.where(total[:, None] > 0, centre, xyz)
        xyz = moved/np.linalg.norm(moved, axis=1, keepdims=True)
    return np.stack([np.arctan2(xyz[:, 1], xyz[:, 0]), np.arccos(np.clip(xyz[:, 2], -1, 1))], -1)


# the outline is traced on the map at this size (pixels across): ~40 km
OUTLINE_WIDTH = 1024


# loops in the outline smaller than this across (map pixels) are left out:
# specks of noise, or islands too small to matter at the model's resolution
SMALLEST_OUTLINE = 3


def contour_lines(values, level):
    '''the lines (each an array of (longitude, latitude), degrees) where a
    latitude-longitude map (top row at the north) crosses level, less any
    closed loops less than SMALLEST_OUTLINE map pixels across'''
    import contourpy
    rows, columns = values.shape
    longitude = -180 + (np.arange(columns) + 0.5)*360/columns
    latitude = 90 - (np.arange(rows) + 0.5)*180/rows
    lines = contourpy.contour_generator(longitude, latitude, values).lines(level)
    cell = 360/columns
    def small_loop(line):
        closed = np.allclose(line[0], line[-1])
        return closed and np.ptp(line[:, 0]) < SMALLEST_OUTLINE*cell and np.ptp(line[:, 1]) < SMALLEST_OUTLINE*cell
    return [line for line in lines if len(line) > 2 and not small_loop(line)]


def outline(terrain, settings_folder=None):
    '''an outline of the terrain to draw on maps: the coastlines (where the
    land map, or the height map at sea level, changes between land and sea),
    traced on the pictures themselves, so sharper than the model's pixels;
    or, for a planet with no seas, contours of the height of the ground at
    a quarter, half and three quarters of the way up to its highest point.
    A list of lines, each an array of (longitude, latitude) in degrees'''
    height, land, _ = read_terrain(terrain, OUTLINE_WIDTH, settings_folder)
    if 0 < land.mean() < 1:
        return contour_lines(land, 0.5)
    low, high = height.min(), height.max()
    if high <= low:
        return []
    lines = []
    for fraction in (0.25, 0.5, 0.75):
        lines += contour_lines(height, low + fraction*(high - low))
    return lines


def describe_grid(points, radius):
    '''the smallest and largest pixel sizes (km, as the width of a circle of
    the same area), the closest pixel centres (km) and the timestep that
    allows (seconds; see grid.build_atmosphere)'''
    xyz = unit_vectors(points)
    area = SphericalVoronoi(xyz, radius=1.0, threshold=1e-6).calculate_areas()
    size = 2*radius*np.sqrt(area/np.pi)/1000
    closest = np.min(cKDTree(xyz).query(xyz, 2)[0][:, 1])*radius/1000
    return size.min(), size.max(), closest, 2.0*closest
