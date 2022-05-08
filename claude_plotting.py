import matplotlib.pyplot as plt
from construct_atmosphere import polar_to_cartesian, cartesian_to_polar
from scipy.spatial import SphericalVoronoi, geometric_slerp
import numpy as np


def plotting():
    pass


def visualise_pixels(atmosphere):
    '''display the pixels created in the atmosphere object, the centre points,
    boundaries, and voronoi vertices
    NB this looks DREADFUL with more than ~50 points, use cautiously'''

    # convert points stored in spherical polars to cartesians for plotting
    points_carte = [
        polar_to_cartesian(point) for point in atmosphere.pixel_locations
    ]
    sv = SphericalVoronoi(points_carte, radius=1.0, threshold=1e-6)
    sv.sort_vertices_of_regions()

    # plot a sphere for the underlying planet
    t_vals = np.linspace(0, 1, 2000)
    fig = plt.figure()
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
        ax.scatter(point[0], point[1], point[2], c='b')

    # plot Voronoi vertices (indices 0,1,2 are x,y,z coords respectively)
    ax.scatter(sv.vertices[:, 0], sv.vertices[:, 1], sv.vertices[:, 2], c='g')

    # draw the boundaries around each pixel
    for region in sv.regions:
        n = len(region)  # number of boundaries to that region
        for j in range(n):

            start = sv.vertices[region][j]
            end = sv.vertices[region][(j + 1) % n]
            result = geometric_slerp(start, end, t_vals)
            ax.plot(result[..., 0],
                    result[..., 1],
                    result[..., 2],
                    c=f'k')

    # plot the midpoint of each boundary
    for boundary in atmosphere.boundaries:
        x, y, z = polar_to_cartesian((boundary.latitude, boundary.longitude))
        ax.scatter(x, y, z, c='k')

    # set plotting display, inital angle, title
    ax.azim = 10
    ax.elev = 40
    _ = ax.set_xticks([])
    _ = ax.set_yticks([])
    _ = ax.set_zticks([])
    fig.set_size_inches(8, 8)
    plt.suptitle(
        'blue = pixel locations, green = voronoi vertices, black = midpoints'
        )

    plt.show()
