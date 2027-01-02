'''The geometry and operators for the 'TRiSK' arrangement of the winds
(Thuburn, Ringler, Skamarock and Klemp, 2009; Ringler, Thuburn, Klemp and
Skamarock, 2010), as used in the MPAS model on the same kind of Voronoi grid.

The grid has three kinds of place:
- pixels (cells), each the region of the planet nearest its centre;
- boundaries (edges) between two pixels. The wind across each boundary,
  u_e, is what the model steps forward: it is the wind that carries air
  from one pixel to the next;
- corners (vertices), where three pixels meet. Each corner is the centre
  of the triangle joining those three pixel centres (its 'dual cell').

For each boundary e (all lengths in metres, areas in square metres):
- n_e: its normal, pointing from its first pixel to its second
  (atmosphere.boundary_pixels);
- t_e = r x n_e: its tangent, n_e turned 90 degrees anticlockwise (seen from
  above), so that r, n_e, t_e are like up, east, north;
- d_e: the distance between the two pixel centres;
- l_e: its length, between its two corners: v_plus, at the +t_e end, and
  v_minus, at the -t_e end.
Each pixel i has area A_i and each corner v area A_v (its triangle). The
'kite' R_iv is the part of pixel i that is in corner v's triangle: these
add up to the pixel areas (over the corners of a pixel) and to the
triangle areas (over the pixels of a corner).

The operators, as sparse matrices (all exact on any grid, with no stencils):
- divergence at pixels: D_i = (1/A_i) sum over boundaries of +-l_e u_e
  (+ where n_e points out of pixel i)
- gradient across boundaries: (phi_second - phi_first) / d_e
- curl (relative vorticity) at corners, by Stokes' theorem: the
  circulation round the corner's triangle, divided by its area:
  zeta_v = (1/A_v) sum over its boundaries of +-d_e u_e
- the gradient along a boundary of a corner value: (psi_plus - psi_minus) / l_e
- the wind along each boundary, u_perp_e, rebuilt from the winds across the
  boundaries of the two pixels either side (the TRiSK weights). The
  weights are chosen so that the Coriolis force, which is built from it,
  does no work, and so that a wind in balance with the pressure
  (geostrophic) stays balanced.'''
import math

import numpy as np
from scipy import sparse
from scipy.spatial import SphericalVoronoi

import claude_constants as constants
import parallel


def signed_area(a, b, c):
    '''the area of the spherical triangle a, b, c (unit vectors; rows of
    arrays), positive if a -> b -> c goes anticlockwise seen from above'''
    triple = np.einsum('ij,ij->i', a, np.cross(b, c))
    return 2*np.arctan2(triple, 1 + np.einsum('ij,ij->i', a, b) + np.einsum('ij,ij->i', b, c)
                        + np.einsum('ij,ij->i', c, a))


def arc(a, b):
    '''great-circle distance between unit vectors a and b (rows), on a unit sphere'''
    return np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), np.einsum('ij,ij->i', a, b))


# boundaries shorter than this fraction of the distance between their pixel
# centres are removed from the dynamics, and their corners merged (see build_trisk)
MERGE_BOUNDARIES = 0.01
# the hyperviscosity leaves solid-body rotation, and so the atmosphere's
# angular momentum, alone (see build_hyperviscosity)
HYPERVISCOSITY_KEEPS_ROTATION = True


class TriskOperators:
    def __getstate__(self):
        # (the LU factorisation cannot be saved with pickle; it is recreated when needed)
        state = self.__dict__.copy()
        state['_hyperviscosity_step'] = (None, None)
        return state


def build_trisk(atmosphere, spacing, boundary_east, boundary_south):
    '''the TRiSK operators for the atmosphere's grid. spacing: the typical
    pixel spacing at each boundary (for the hyperviscosity); boundary_east,
    boundary_south: the unit vectors that wind_u and wind_v are along'''
    radius = constants.PLANETARY_RADIUS
    centres = np.array(atmosphere.cartesian_coords)
    centres /= np.linalg.norm(centres, axis=1, keepdims=True)
    midpoints = np.array(atmosphere.cartesian_coords_boundaries)
    midpoints /= np.linalg.norm(midpoints, axis=1, keepdims=True)
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
    n_cells, n_edges = len(centres), len(first)
    edge_of_pair = {(min(i, j), max(i, j)): e for e, (i, j) in enumerate(zip(first, second))}

    voronoi = SphericalVoronoi(centres, radius=1.0, threshold=1e-6)
    voronoi.sort_vertices_of_regions()
    corners = voronoi.vertices / np.linalg.norm(voronoi.vertices, axis=1, keepdims=True)
    n_vertices = len(corners)

    # each pixel's corners, and the boundary between each corner and the
    # next, going anticlockwise round it (seen from above)
    cell_vertices, cell_edges = [], []
    for i, region in enumerate(voronoi.regions):
        region = list(region)
        # (make the order anticlockwise if it isn't)
        if np.dot(np.cross(corners[region[0]] - centres[i], corners[region[1]] - centres[i]), centres[i]) < 0:
            region.reverse()
        cell_vertices.append(region)
        cell_edges.append([(region[j], region[(j + 1) % len(region)]) for j in range(len(region))])

    # find the pixel on the other side of each (corner, corner) pair: the
    # pair belongs to exactly two pixels
    owners = {}
    for i, edges in enumerate(cell_edges):
        for a, b in edges:
            owners.setdefault((min(a, b), max(a, b)), []).append(i)
    edge_corners = np.zeros((n_edges, 2), dtype=int)        # (v_minus, v_plus) of each boundary
    for i, edges in enumerate(cell_edges):
        for j, (a, b) in enumerate(edges):
            pair = owners[(min(a, b), max(a, b))]
            other = pair[0] if pair[1] == i else pair[1]
            e = edge_of_pair[(min(i, other), max(i, other))]
            edges[j] = e
            edge_corners[e] = (a, b)

    # normals and tangents (3D unit vectors at each boundary's midpoint)
    normal = centres[second] - centres[first]
    normal -= np.einsum('ij,ij->i', normal, midpoints)[:, None]*midpoints
    normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    tangent = np.cross(midpoints, normal)
    # order each boundary's corners as (v_minus, v_plus)
    flip = np.einsum('ij,ij->i', corners[edge_corners[:, 1]] - corners[edge_corners[:, 0]], tangent) < 0
    edge_corners[flip] = edge_corners[flip][:, ::-1]
    v_minus, v_plus = edge_corners[:, 0], edge_corners[:, 1]

    d = arc(centres[first], centres[second]) * radius
    l = arc(corners[v_minus], corners[v_plus]) * radius

    # kites: the part of pixel i in corner v's triangle, as two spherical
    # triangles (pixel centre, boundary midpoint, corner) either side of the corner
    kite = {}
    for i in range(n_cells):
        verts, edges = cell_vertices[i], cell_edges[i]
        n = len(verts)
        # corner verts[j] lies between boundaries edges[j-1] and edges[j]
        before = np.array([midpoints[edges[j - 1]] for j in range(n)])
        after = np.array([midpoints[edges[j]] for j in range(n)])
        at = corners[verts]
        centre = np.repeat(centres[i:i + 1], n, axis=0)
        areas = (signed_area(centre, before, at) + signed_area(centre, at, after)) * radius**2
        for v, area in zip(verts, areas):
            kite[(i, v)] = area
    # Very short boundaries: on these grids some boundaries are far shorter
    # than the distance between their pixel centres (down to ~1/1000 of it),
    # where four pixels nearly meet at a point. The wind across such a
    # boundary moves almost no air, so nothing (no pressure force) holds it
    # back, while the Coriolis force from its neighbours still drives it: it
    # drifts to large, meaningless values. So these boundaries are removed
    # from the dynamics, and their two corners merged into one, where four
    # (or more) pixels meet: no air crosses them (they are a tiny part of the
    # perimeter of each pixel), and the merged corner's vorticity is the
    # circulation round both of its triangles together.
    active = l >= MERGE_BOUNDARIES*d
    group = np.arange(n_vertices)              # union-find: corners merged together

    def root(v):
        while group[v] != v:
            group[v] = group[group[v]]
            v = group[v]
        return v
    for e in np.flatnonzero(~active):
        group[root(v_minus[e])] = root(v_plus[e])
    roots = np.array([root(v) for v in range(n_vertices)])
    _, merged = np.unique(roots, return_inverse=True)       # each old corner -> its merged corner
    n_vertices = merged.max() + 1
    v_minus, v_plus = merged[v_minus], merged[v_plus]
    if np.any(v_minus[active] == v_plus[active]):
        raise RuntimeError('merging short boundaries joined both ends of a boundary')
    # merged corners: their kites add up; position: the mean of the corners merged
    merged_kite = {}
    for (i, v), area in kite.items():
        merged_kite[(i, merged[v])] = merged_kite.get((i, merged[v]), 0.0) + area
    kite = merged_kite
    old_corners = corners
    corners = np.zeros((n_vertices, 3))
    np.add.at(corners, merged, old_corners)
    corners /= np.linalg.norm(corners, axis=1, keepdims=True)
    # each pixel's corners and boundaries, anticlockwise, without the removed boundaries
    for i in range(n_cells):
        verts, edges = cell_vertices[i], cell_edges[i]
        kept = [j for j in range(len(edges)) if active[edges[j]]]
        # (the corner after boundary edges[j] is verts[j + 1]; the corner
        # before the next kept boundary is the same merged corner)
        cell_edges[i] = [edges[j] for j in kept]
        cell_vertices[i] = [merged[verts[(kept[k - 1] + 1) % len(verts)]] for k in range(len(kept))]

    cell_area = np.zeros(n_cells)
    vertex_area = np.zeros(n_vertices)
    for (i, v), area in kite.items():
        cell_area[i] += area
        vertex_area[v] += area

    ops = TriskOperators()
    ops.normal, ops.tangent = normal, tangent
    ops.d, ops.l = d, l
    ops.active = active
    ops.v_minus, ops.v_plus = v_minus, v_plus
    ops.cell_area, ops.vertex_area = cell_area, vertex_area
    ops.vertices = corners
    ops.vertex_f = 2*constants.ANGULAR_SPEED*corners[:, 2]
    ops.cell_vertices, ops.cell_edges = cell_vertices, cell_edges
    ops.kite = kite

    # (only the active boundaries appear in the operators: the rows and
    # columns for removed ones are empty)
    edges = np.flatnonzero(active)
    f1, f2, lv, dv, vp, vm = first[edges], second[edges], l[edges], d[edges], v_plus[edges], v_minus[edges]
    # divergence: + l_e u_e out of the first pixel, - out of the second
    ops.divergence = sparse.csr_matrix(
        (np.concatenate([lv/cell_area[f1], -lv/cell_area[f2]]),
         (np.concatenate([f1, f2]), np.concatenate([edges, edges]))), shape=(n_cells, n_edges))
    # gradient across boundaries, along n_e
    ops.gradient = sparse.csr_matrix(
        (np.concatenate([-1/dv, 1/dv]), (np.concatenate([edges, edges]), np.concatenate([f1, f2]))),
        shape=(n_edges, n_cells))
    # curl: anticlockwise round corner v, boundary e is crossed along +n_e at
    # v_plus and along -n_e at v_minus
    ops.curl = sparse.csr_matrix(
        (np.concatenate([dv/vertex_area[vp], -dv/vertex_area[vm]]),
         (np.concatenate([vp, vm]), np.concatenate([edges, edges]))), shape=(n_vertices, n_edges))
    # gradient of corner values along each boundary, along t_e
    ops.tangent_gradient = sparse.csr_matrix(
        (np.concatenate([1/lv, -1/lv]), (np.concatenate([edges, edges]), np.concatenate([vp, vm]))),
        shape=(n_edges, n_vertices))
    # corner values -> boundaries (mean of its two corners)
    ops.vertex_to_edge = sparse.csr_matrix(
        (np.full(2*len(edges), 0.5), (np.concatenate([edges, edges]), np.concatenate([vp, vm]))),
        shape=(n_edges, n_vertices))
    # pixel values -> corners, weighted by the kites
    rows, columns, weights = [], [], []
    for (i, v), area in kite.items():
        rows.append(v); columns.append(i); weights.append(area/vertex_area[v])
    ops.cell_to_vertex = sparse.csr_matrix((weights, (rows, columns)), shape=(n_vertices, n_cells))
    # corner values -> pixels, weighted by the kites
    rows, columns, weights = [], [], []
    for (i, v), area in kite.items():
        rows.append(i); columns.append(v); weights.append(area/cell_area[i])
    ops.vertex_to_cell = sparse.csr_matrix((weights, (rows, columns)), shape=(n_cells, n_vertices))
    # kinetic energy at pixels from the squared winds across its boundaries:
    # K_i = (1/A_i) sum of (l_e d_e / 4) u_e^2
    ops.kinetic_energy = sparse.csr_matrix(
        (np.concatenate([lv*dv/4/cell_area[f1], lv*dv/4/cell_area[f2]]),
         (np.concatenate([f1, f2]), np.concatenate([edges, edges]))), shape=(n_cells, n_edges))

    # the TRiSK weights: u_perp_e = sum over e' of W[e, e'] u_e'. For each
    # pixel either side of e, go anticlockwise round its other boundaries e',
    # adding up the fraction of the pixel's area passed (the kites of the
    # corners passed); then
    #     W[e, e'] = sign * outward(e', i) * (1/2 - fraction) * l_e' / d_e
    # where outward(e', i) is +1 if n_e' points out of pixel i, and sign is
    # +1 for e's first pixel and -1 for its second.
    rows, columns, weights = [], [], []
    for e in edges:
        for i, sign in ((first[e], 1.0), (second[e], -1.0)):
            edges_i, verts_i = cell_edges[i], cell_vertices[i]
            n = len(edges_i)
            k = edges_i.index(e)
            fraction = 0.0
            for j in range(1, n):
                e2 = edges_i[(k + j) % n]
                fraction += kite[(i, verts_i[(k + j) % n])] / cell_area[i]
                outward = 1.0 if first[e2] == i else -1.0
                rows.append(e); columns.append(e2)
                weights.append(sign*outward*(0.5 - fraction)*l[e2]/d[e])
    ops.perp = sparse.csr_matrix((weights, (rows, columns)), shape=(n_edges, n_edges))

    # the full wind at each removed boundary (for plots etc.): the mean of
    # the full winds at the other boundaries of its two pixels
    rows, columns = [], []
    for e in np.flatnonzero(~active):
        neighbours = sorted(set(cell_edges[first[e]]) | set(cell_edges[second[e]]))
        rows += [e]*len(neighbours)
        columns += neighbours
    counts = np.bincount(rows, minlength=n_edges)
    ops.fill_removed = sparse.csr_matrix(
        (1.0/counts[rows], (rows, columns)), shape=(n_edges, n_edges))

    # the normal and tangent in terms of the (east, south) directions of wind_u and wind_v
    ops.normal_east = np.einsum('ij,ij->i', normal, boundary_east)
    ops.normal_south = np.einsum('ij,ij->i', normal, boundary_south)
    ops.tangent_east = np.einsum('ij,ij->i', tangent, boundary_east)
    ops.tangent_south = np.einsum('ij,ij->i', tangent, boundary_south)

    build_hyperviscosity(ops, spacing)
    return ops


def vector_laplacian(ops):
    '''the Laplacian of the wind across each boundary, from its divergence
    D (at pixels) and vorticity zeta (at corners):
        del^2 u = grad D + k x grad zeta
    whose component across boundary e is
        (D_second - D_first) / d_e - (zeta_plus - zeta_minus) / l_e
    It is symmetric (in the inner product weighted by l_e d_e, the area that
    goes with each boundary) and can only smooth.'''
    return (ops.gradient @ ops.divergence - ops.tangent_gradient @ ops.curl).tocsr()


def build_hyperviscosity(ops, spacing):
    '''hyperviscosity for the TRiSK winds: H = L G L, a del^4 diffusion,
    with L the vector Laplacian and G a diagonal matrix of coefficients,
    scaled so that
    the finest scale is damped on HYPERVISCOSITY_TIMESCALE where pixels are
    HYPERVISCOSITY_REFERENCE_SPACING apart, and in proportion to 1/spacing.

    The implicit step (I + dt H) u_new = u is solved in the symmetric form
    S = M^1/2 H M^-1/2 (M = diag(l_e d_e)), which is symmetric and positive
    semi-definite, so it damps every pattern and amplifies none.

    On a sphere, the vector Laplacian of a solid-body rotation of the whole
    atmosphere (u = U cos(latitude)) is not zero but -2u/R^2, so del^4 would
    slowly damp it, and that rotation carries all of the atmosphere's net
    angular momentum: at 150 pixels this took ~0.05 m/s per day out of a
    balanced climate, which the surface winds had to put back by being
    easterly everywhere. So (if HYPERVISCOSITY_KEEPS_ROTATION), as in
    spectral models, L is replaced by L + 2/R^2, which leaves solid-body
    rotation alone (and so all the angular momentum), and still damps
    everything else.'''
    from scipy.sparse.linalg import eigsh
    # (removed boundaries: weight 1; their rows and columns of the Laplacian are empty)
    weight = np.where(ops.active, np.sqrt(ops.l*ops.d), 1.0)
    laplacian = sparse.diags(weight) @ vector_laplacian(ops) @ sparse.diags(1/weight)
    laplacian = (0.5*(laplacian + laplacian.T)).tocsr()        # (symmetric to rounding error)
    if HYPERVISCOSITY_KEEPS_ROTATION:
        laplacian = (laplacian + sparse.diags(2/constants.PLANETARY_RADIUS**2*ops.active)).tocsr()
    # the damping rate of the finest scale, per unit coefficient, from the
    # divergent part of the Laplacian (grad D) alone. (The rotational part has
    # larger rates at the shortest boundaries; scaling by those would leave
    # ordinary grid-scale noise too weakly damped. Those patterns are simply
    # damped faster, which the implicit step allows.)
    divergent = sparse.diags(weight) @ ops.gradient @ ops.divergence @ sparse.diags(1/weight)
    divergent = (0.5*(divergent + divergent.T)).tocsc()
    start = np.random.default_rng(0).random(laplacian.shape[0])
    finest_rate = eigsh((divergent @ divergent).tocsc(), k=1, which='LA', v0=start,
                        return_eigenvectors=False)[0]
    coefficient = (spacing/spacing.min())**4 * (constants.HYPERVISCOSITY_REFERENCE_SPACING/spacing) \
        / (constants.HYPERVISCOSITY_TIMESCALE * finest_rate)
    ops.hyperviscosity_weight = weight
    ops.hyperviscosity_operator = (laplacian @ sparse.diags(coefficient) @ laplacian).tocsc()
    ops._hyperviscosity_step = (None, None)


def hyperviscosity_step(ops, dt, values):
    '''solve (I + dt H) x = values for x, for every column of values (layers),
    with a direct (LU) solve, factorised once. (Conjugate gradients, as used
    for the other scheme on large grids, converge very slowly here: the
    very short boundaries make the damping rates range over a factor of
    ~10^5)'''
    from scipy.sparse.linalg import splu
    if ops._hyperviscosity_step[0] != dt:
        n = ops.hyperviscosity_operator.shape[0]
        step = (sparse.identity(n) + dt*ops.hyperviscosity_operator).tocsc()
        # (symmetric and positive definite, so SuperLU's 'symmetric mode': a
        # symmetric ordering, with the pivots always from the diagonal (threshold
        # 0; its default, 1, swaps some rows, which adds entries to the factors).
        # https://portal.nersc.gov/project/sparse/superlu/faq.html#sym-problem)
        ops._hyperviscosity_step = (dt, splu(step, permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.0,
                                             options={'SymmetricMode': True}))
    _, lu = ops._hyperviscosity_step
    weight = ops.hyperviscosity_weight[:, None]
    # (each layer separately: shared between the processor cores, see parallel.py)
    return parallel.by_layer(lu.solve, values*weight)/weight


def full_wind(ops, u):
    '''the full wind (east and south components, as wind_u and wind_v) at
    each boundary, from the winds across the boundaries u: across each
    boundary, plus along it (rebuilt with the TRiSK weights); at removed
    boundaries, the mean of the neighbouring ones (for plots etc.: no air
    crosses removed boundaries, see advection.calculate_advection)'''
    along = ops.perp @ u
    east = u*ops.normal_east[:, None] + along*ops.tangent_east[:, None]
    south = u*ops.normal_south[:, None] + along*ops.tangent_south[:, None]
    removed = ~ops.active
    if removed.any():
        east[removed] = (ops.fill_removed @ east)[removed]
        south[removed] = (ops.fill_removed @ south)[removed]
    return east, south


def across(ops, wind_u, wind_v):
    '''the wind across each boundary, from the full wind (zero at removed boundaries)'''
    return (wind_u*ops.normal_east[:, None] + wind_v*ops.normal_south[:, None])*ops.active[:, None]
