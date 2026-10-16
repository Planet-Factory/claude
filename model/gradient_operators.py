'''Precomputed operators for horizontal gradients and interpolation.

The pixels and boundaries never move, and every gradient or interpolation
used by the model is linear in the field it acts on. So each one can be
written as a fixed matrix that is calculated once, when the atmosphere is
built, and then applied to a whole field (all points, all levels) with a
single matrix multiplication each timestep.

Gradients are returned as two components, matching the wind components:
    *_dlon : (1 / (R sin(colat))) d/dlon   i.e. eastward
    *_dlat : (1 / R) d/dcolat              i.e. southward (as wind_v)

Methods:
    'rbffd'         local RBF-FD: weights from a stencil of nearby points,
                    using r^3 radial basis functions plus polynomials.
                    Sparse, and becomes more accurate as resolution increases.
                    (Default)
    'global_cubic'  global RBF interpolation, cubic kernel plus quadratic
                    polynomials. Most accurate at low resolution, but the
                    matrices are dense, so it is impractical for large grids.
    'global_linear' the original CLAuDE scheme: global linear RBF with a
                    +-0.01 radian finite difference. Kept for comparison.

The RBF-FD stencils are built from the grid itself: a point's stencil is its
immediate neighbours (pixels/boundaries next to it), then their neighbours,
and so on, until it holds at least min_stencil points. Unlike simply taking
the nearest points, these 'rings' surround the point on all sides even where
the resolution changes (where the nearest points all lie on the finer side,
which made the model unstable).

This file also builds the hyperviscosity operator (see hyperviscosity()).
'''
import math

import numpy as np
from scipy import sparse
from scipy.interpolate import RBFInterpolator
from scipy.sparse.linalg import eigsh, splu
from scipy.spatial import cKDTree

from claude_constants import (HYPERVISCOSITY_TIMESCALE, HYPERVISCOSITY_REFERENCE_SPACING)
import claude_constants as constants
import parallel


def local_axes(colat, lon):
    '''unit vectors pointing east and south (increasing colatitude)'''
    east = np.stack([-np.sin(lon), np.cos(lon), np.zeros_like(lon)], axis=1)
    south = np.stack([np.cos(colat)*np.cos(lon), np.cos(colat)*np.sin(lon),
                      -np.sin(colat)], axis=1)
    return east, south


def local_coordinates(neighbours, target, east, south):
    '''positions of neighbouring points (unit vectors) on a flat map centred
    on the target point: the azimuthal equidistant projection, where each
    point keeps its true great-circle distance and direction from the
    target. (A simple projection onto the tangent plane folds back on itself
    for points more than 90 degrees away, which large stencils on coarse
    grids reach, giving very inaccurate gradients.)'''
    angle = np.arccos(np.clip(neighbours @ target, -1, 1))
    tangent = neighbours - (neighbours @ target)[:, None] * target
    length = np.linalg.norm(tangent, axis=1)
    length[length == 0] = 1.0        # the target itself, at distance 0
    x = angle * (tangent @ east) / length
    y = angle * (tangent @ south) / length
    return x, y


def offsets(points, centres, east, south):
    '''position of each point relative to its own centre (one centre per
    point, all unit vectors) on the same flat map as local_coordinates,
    as (x east, y south) in radians'''
    cos_angle = np.clip(np.sum(points*centres, axis=1), -1, 1)
    tangent = points - cos_angle[:, None]*centres
    length = np.linalg.norm(tangent, axis=1)
    length[length == 0] = 1.0
    angle = np.arccos(cos_angle)
    return angle*np.sum(tangent*east, axis=1)/length, angle*np.sum(tangent*south, axis=1)/length


def unit_vectors(colat, lon):
    return np.stack([np.sin(colat)*np.cos(lon), np.sin(colat)*np.sin(lon),
                     np.cos(colat)], axis=1)


class Operators:
    '''matrices mapping values at source points onto target points'''

    def __init__(self):
        # pixel values -> boundaries (e.g. air temperature for the RT grad(ln ps) term)
        self.pixel_to_boundary = None
        # gradient at boundaries of pixel values (e.g. geopotential, ln ps)
        self.pixel_to_boundary_dlon = None
        self.pixel_to_boundary_dlat = None
        # gradient at boundaries of boundary values (wind components)
        self.boundary_to_boundary_dlon = None
        self.boundary_to_boundary_dlat = None
        # gradient at pixels of pixel values (e.g. ln ps)
        self.pixel_to_pixel_dlon = None
        self.pixel_to_pixel_dlat = None
        # boundary values -> pixels (wind components)
        self.boundary_to_pixel = None
        # unit vectors (east, south) at each boundary, as (n, 3) arrays
        self.boundary_east = None
        self.boundary_south = None
        # typical distance between pixels at each boundary (metres)
        self.boundary_spacing = None
        # position of each boundary's midpoint relative to the centre of the
        # pixel on each side (in the same order as atmosphere.boundary_pixels),
        # in that pixel's east and south directions: shape (boundaries, 2
        # sides, 2) (metres). Used to estimate values at the boundaries from
        # each pixel's value and gradient (see advection.boundary_values)
        self.boundary_offset = None
        # hyperviscosity operator H (see hyperviscosity()), and the matrix
        # (I + DT H) of the implicit step, for the timestep last used
        self.hyperviscosity_operator = None
        self._hyperviscosity_step = (None, None, None)

    def hyperviscosity_step(self, dt, values):
        '''the implicit hyperviscosity step: solve (I + dt H) x = values for x,
        for every column of values at once (e.g. every layer of every wind
        component). On small grids this uses a direct (LU) solve, factorised
        once; on large grids (over LARGE_GRID boundaries) conjugate gradients,
        which is faster there because (I + dt H) is well conditioned. Both
        give the same answer, to ~1E-10 of the values.'''
        if self._hyperviscosity_step[0] != dt:
            n = self.hyperviscosity_operator.shape[0]
            step = (sparse.identity(n) + dt*self.hyperviscosity_operator).tocsr()
            lu = splu(step.tocsc()) if n <= LARGE_GRID else None
            self._hyperviscosity_step = (dt, step, lu)
        _, step, lu = self._hyperviscosity_step
        if lu is not None:
            # (each column separately: shared between the processor cores, see parallel.py)
            return parallel.by_layer(lu.solve, values)
        return conjugate_gradient(step, values)

    def __getstate__(self):
        # (the LU factorisation cannot be saved with pickle; it is recreated when needed)
        state = self.__dict__.copy()
        state['_hyperviscosity_step'] = (None, None, None)
        return state


# the largest self-weight x spacing of the wind gradient stencils on uniform
# grids (0.71-0.76 from 30 to 4800 pixels); boundaries above it get more
# hyperviscosity (see hyperviscosity())
SELF_WEIGHT_REFERENCE = 0.8

# number of boundaries above which the hyperviscosity step uses conjugate
# gradients rather than a direct solve (about 1000 pixels)
LARGE_GRID = 3000


def conjugate_gradient(matrix, values, tolerance=1e-10, max_iterations=500):
    '''solve matrix x = values for a symmetric positive definite matrix, for
    every column of values at once, by conjugate gradients (with the matrix
    diagonal as preconditioner), starting from x = values'''
    diagonal = matrix.diagonal()[:, None]
    x = values.copy()
    residual = values - matrix @ x
    z = residual / diagonal
    direction = z.copy()
    rz = (residual*z).sum(axis=0)
    target = tolerance * np.sqrt((values*values).sum(axis=0))
    for _ in range(max_iterations):
        if np.all(np.sqrt((residual*residual).sum(axis=0)) <= target):
            break
        matrix_direction = matrix @ direction
        step = rz / (direction*matrix_direction).sum(axis=0)
        x += direction*step
        residual -= matrix_direction*step
        z = residual / diagonal
        rz_new = (residual*z).sum(axis=0)
        direction = z + direction*(rz_new/rz)
        rz = rz_new
    return x


def neighbour_lists(atmosphere):
    '''which pixels/boundaries are next to which, from the grid itself'''
    pixel_neighbours = [set() for _ in atmosphere.pixels]
    pixel_boundaries = [[] for _ in atmosphere.pixels]
    boundary_pixels = []
    for j, boundary in enumerate(atmosphere.boundaries):
        # (sorted: a set's order can change from run to run, which would change
        # the stencils' order and so the rounding of their weights)
        p, q = sorted(pixel.name for pixel in boundary.bordering_pixels)
        pixel_neighbours[p].add(q)
        pixel_neighbours[q].add(p)
        pixel_boundaries[p].append(j)
        pixel_boundaries[q].append(j)
        boundary_pixels.append((p, q))

    # boundaries are neighbours if they share a pixel
    boundary_neighbours = [set() for _ in atmosphere.boundaries]
    for boundaries in pixel_boundaries:
        for j in boundaries:
            boundary_neighbours[j].update(b for b in boundaries if b != j)

    return pixel_neighbours, boundary_neighbours, pixel_boundaries, boundary_pixels


def ring_stencil(seeds, neighbours, min_points):
    '''the seed points, then complete rings of their neighbours, then of
    those neighbours' neighbours..., until there are at least min_points'''
    stencil = list(dict.fromkeys(seeds))
    seen = set(stencil)
    ring = list(stencil)
    while len(stencil) < min_points:
        next_ring = []
        for point in ring:
            for neighbour in neighbours[point]:
                if neighbour not in seen:
                    seen.add(neighbour)
                    next_ring.append(neighbour)
        if not next_ring:
            break
        stencil += next_ring
        ring = next_ring
    return stencil


def rbffd_weights(nodes, targets, east, south, stencils, poly_degree):
    '''interpolation and gradient weights for each target point, from the
    nodes in its stencil (local RBF-FD, Flyer & Fornberg style)'''

    n_poly = (poly_degree+1)*(poly_degree+2)//2
    powers = [(i, d-i) for d in range(poly_degree+1) for i in range(d, -1, -1)]

    rows, columns, values, d_east, d_south = [], [], [], [], []
    for i, target in enumerate(targets):
        stencil = np.array(stencils[i])
        n = len(stencil)

        # coordinates of the stencil on a flat map centred on the target
        # (distances and directions from the target are exact, so first
        # derivatives at the target point itself are too)
        x, y = local_coordinates(nodes[stencil], target, east[i], south[i])

        r = np.hypot(x[:, None] - x[None, :], y[:, None] - y[None, :])
        poly = np.stack([x**a * y**b for a, b in powers], axis=1)
        system = np.block([[r**3, poly],
                           [poly.T, np.zeros((n_poly, n_poly))]])

        # what each basis function does at the target under each operator
        # (value, d/dx, d/dy), for the r^3 functions then the polynomials
        r0 = np.hypot(x, y)
        rhs = np.zeros((n + n_poly, 3))
        rhs[:n, 0] = r0**3
        rhs[:n, 1] = -3*r0*x
        rhs[:n, 2] = -3*r0*y
        rhs[n + powers.index((0, 0)), 0] = 1
        rhs[n + powers.index((1, 0)), 1] = 1
        rhs[n + powers.index((0, 1)), 2] = 1

        weights = np.linalg.solve(system, rhs)[:n]
        rows += [i]*n
        columns += list(stencil)
        values += list(weights[:, 0])
        d_east += list(weights[:, 1])
        d_south += list(weights[:, 2])

    shape = (len(targets), len(nodes))
    as_matrix = lambda w: sparse.csr_matrix((w, (rows, columns)), shape=shape)
    return (as_matrix(values),
            as_matrix(d_east)/constants.PLANETARY_RADIUS,
            as_matrix(d_south)/constants.PLANETARY_RADIUS)


def global_rbf_weights(nodes, targets, colat, lon, kernel, degree, step):
    '''interpolation and gradient weights from a global RBF interpolant,
    with gradients by centred differences of +-step radians in lon and colat'''

    # interpolating the identity matrix gives the weights of every node
    interp = RBFInterpolator(nodes, np.eye(len(nodes)), kernel=kernel, degree=degree)

    values = interp(targets)
    d_east = (interp(unit_vectors(colat, lon+step)) - interp(unit_vectors(colat, lon-step))) \
        / (2*step*constants.PLANETARY_RADIUS*np.sin(colat))[:, None]
    d_south = (interp(unit_vectors(colat+step, lon)) - interp(unit_vectors(colat-step, lon))) \
        / (2*step*constants.PLANETARY_RADIUS)
    return values, d_east, d_south


def graph_laplacian(nodes, spacing, n_neighbours=8):
    '''a simple Laplacian-like operator: each point is linked to its nearest
    neighbours, made symmetric. It is less accurate than an RBF-FD
    Laplacian, but is guaranteed to be negative semi-definite (it can only
    smooth), on any grid.

    The link between points i and j has weight 1/(spacing_i * spacing_j),
    where spacing is the typical distance between points around each one,
    rather than 1/distance^2. On a uniform grid these are much the same,
    but where the resolution changes, the short links from a large cell to
    its small neighbours would otherwise have very large weights, and damp
    the winds there far more than intended (about 10x, measured on refined
    grids; now within about 2x)'''
    _, nearest = cKDTree(nodes).query(nodes, n_neighbours + 1)
    rows = np.repeat(np.arange(len(nodes)), n_neighbours)
    columns = nearest[:, 1:].ravel()
    weights = 1.0 / (spacing[rows] * spacing[columns])
    links = sparse.csr_matrix((weights, (rows, columns)), shape=(len(nodes),)*2)
    links = links.maximum(links.T)
    return links - sparse.diags(np.asarray(links.sum(axis=1)).ravel())


def hyperviscosity(atmosphere, ops):
    '''the hyperviscosity operator H = L G L (a del^4 diffusion), where L is
    a graph Laplacian over the boundaries and G a diagonal matrix of
    coefficients. H is symmetric and positive semi-definite, so the implicit
    step (I + DT H)^-1 damps every pattern and amplifies none, for any
    timestep and however much the resolution varies.

    The coefficients vary with the local spacing h so that the finest scale
    is damped at a rate proportional to 1/h: on HYPERVISCOSITY_TIMESCALE where
    pixels are HYPERVISCOSITY_REFERENCE_SPACING apart. (The spurious growth
    hyperviscosity must outpace scales as wind speed / spacing.)

    More precisely, that spurious growth comes from the weight each wind
    gradient stencil gives to the point itself (its 'self-weight'): the
    momentum advection term then contains a u^2 part, which makes a spike
    grow at a rate ~ wind speed x self-weight. On uniform grids the
    self-weight x spacing is at most ~0.76, and the timescale above was
    calibrated for that. Where the resolution changes, stencils are lopsided
    and it reaches 10-20, so the coefficient there is increased in
    proportion (by self-weight x spacing / SELF_WEIGHT_REFERENCE, where that
    is more than 1). Without this, grids with a refined region blew up
    days to months after weather systems formed in them.'''

    spacing = ops.boundary_spacing
    laplacian = graph_laplacian(np.array(atmosphere.cartesian_coords_boundaries), spacing)
    # damping rate of the finest scale on the grid, per unit coefficient
    # (with a fixed starting vector, so that the same grid always gives exactly
    # the same operator)
    start = np.random.default_rng(0).random(laplacian.shape[0])
    finest_rate = eigsh((laplacian @ laplacian).tocsc(), k=1, which='LA', v0=start,
                        return_eigenvectors=False)[0]
    coefficient = (spacing/spacing.min())**4 * (HYPERVISCOSITY_REFERENCE_SPACING/spacing) \
        / (HYPERVISCOSITY_TIMESCALE * finest_rate)
    self_weight = np.hypot(np.asarray(ops.boundary_to_boundary_dlon.diagonal()),
                           np.asarray(ops.boundary_to_boundary_dlat.diagonal())) * spacing
    coefficient *= np.maximum(1.0, self_weight / SELF_WEIGHT_REFERENCE)
    return (laplacian @ sparse.diags(coefficient) @ laplacian).tocsc()


def build_operators(atmosphere, method='rbffd', min_stencil=25, poly_degree=3):

    pixels = np.array(atmosphere.cartesian_coords)
    boundaries = np.array(atmosphere.cartesian_coords_boundaries)
    pixel_colat = np.array([p.latitude for p in atmosphere.pixels])
    pixel_lon = np.array([p.longitude for p in atmosphere.pixels])
    boundary_colat = np.array([b.latitude for b in atmosphere.boundaries])
    boundary_lon = np.array([b.longitude for b in atmosphere.boundaries])

    if method == 'rbffd':
        pixel_axes = local_axes(pixel_colat, pixel_lon)
        boundary_axes = local_axes(boundary_colat, boundary_lon)
        pixel_neighbours, boundary_neighbours, pixel_boundaries, boundary_pixels = \
            neighbour_lists(atmosphere)
        # stencils for each operator: (target -> starting points, neighbour lists)
        stencils = {
            'pixel_to_boundary': [ring_stencil(boundary_pixels[j], pixel_neighbours, min_stencil)
                                  for j in range(len(boundaries))],
            'boundary_to_boundary': [ring_stencil([j], boundary_neighbours, min_stencil)
                                     for j in range(len(boundaries))],
            'pixel_to_pixel': [ring_stencil([i], pixel_neighbours, min_stencil)
                               for i in range(len(pixels))],
            'boundary_to_pixel': [ring_stencil(pixel_boundaries[i], boundary_neighbours, min_stencil)
                                  for i in range(len(pixels))]}

        def weights(name, nodes, targets, axes, colat, lon):
            return rbffd_weights(nodes, targets, *axes, stencils[name], poly_degree)
    elif method in ('global_cubic', 'global_linear'):
        kernel, degree, step = {'global_cubic': ('cubic', 2, 1e-4),
                                'global_linear': ('linear', 0, 0.01)}[method]
        pixel_axes = boundary_axes = None

        def weights(name, nodes, targets, axes, colat, lon):
            return global_rbf_weights(nodes, targets, colat, lon, kernel, degree, step)
    else:
        raise ValueError('unknown gradient method: ' + method)

    ops = Operators()
    ops.pixel_to_boundary, ops.pixel_to_boundary_dlon, ops.pixel_to_boundary_dlat = \
        weights('pixel_to_boundary', pixels, boundaries, boundary_axes, boundary_colat, boundary_lon)
    _, ops.boundary_to_boundary_dlon, ops.boundary_to_boundary_dlat = \
        weights('boundary_to_boundary', boundaries, boundaries, boundary_axes, boundary_colat, boundary_lon)
    _, ops.pixel_to_pixel_dlon, ops.pixel_to_pixel_dlat = \
        weights('pixel_to_pixel', pixels, pixels, pixel_axes, pixel_colat, pixel_lon)
    ops.boundary_to_pixel, _, _ = \
        weights('boundary_to_pixel', boundaries, pixels, pixel_axes, pixel_colat, pixel_lon)

    ops.boundary_east, ops.boundary_south = local_axes(boundary_colat, boundary_lon)

    pixel_east, pixel_south = local_axes(pixel_colat, pixel_lon)
    ops.boundary_offset = np.zeros((len(boundaries), 2, 2))
    for side in (0, 1):
        i = atmosphere.boundary_pixels[:, side]
        ops.boundary_offset[:, side] = constants.PLANETARY_RADIUS * np.stack(
            offsets(boundaries, pixels[i], pixel_east[i], pixel_south[i]), axis=1)

    # local pixel spacing at each boundary: square root of the mean area of
    # the two pixels either side
    ops.boundary_spacing = np.array([
        math.sqrt(np.mean([p.area for p in b.bordering_pixels])) for b in atmosphere.boundaries])

    ops.hyperviscosity_operator = hyperviscosity(atmosphere, ops)

    # the operators for the TRiSK arrangement of the winds (see trisk.py)
    from trisk import build_trisk
    ops.trisk = build_trisk(atmosphere, ops.boundary_spacing, ops.boundary_east, ops.boundary_south)

    return ops
