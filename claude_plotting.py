import matplotlib.pyplot as plt
from common_functions import polar_to_cartesian, cartesian_to_polar
from scipy.spatial import SphericalVoronoi, geometric_slerp
from scipy.interpolate import griddata
import numpy as np
from claude_constants import *


# how many points to plot pole-to-pole,
# plot twice this many across all longitudes
resolution = 45

grid_longitudes = np.linspace(0, 2*np.pi, 2*resolution)
grid_latitudes = np.linspace(0, np.pi, resolution)

GRID_LATS, GRID_LONS = np.meshgrid(grid_latitudes, grid_longitudes)

cartesian_grid = []
for i in range(len(grid_latitudes)):
    for j in range(len(grid_longitudes)):
        cartesian_grid.append((grid_latitudes[i], grid_longitudes[j]))

test_list = polar_to_cartesian(cartesian_grid)


def plotting(fig, atmosphere, time):

    plt.cla()

    regridded_u = griddata(
        atmosphere.boundary_locations, atmosphere.winds[0],
        (GRID_LATS, GRID_LONS),
        method='linear',
        fill_value=0.0
        )
    regridded_u = np.transpose(regridded_u)

    regridded_v = griddata(
        atmosphere.boundary_locations, atmosphere.winds[1],
        (GRID_LATS, GRID_LONS),
        method='linear',
        fill_value=0.0
        )
    regridded_v = np.transpose(regridded_v)

    plt.contourf(grid_longitudes, grid_latitudes,
                 atmosphere.temperature_interp(test_list).reshape(len(grid_latitudes), len(grid_longitudes))
                 )
    # plt.contourf(grid_longitudes, grid_latitudes,
    #              atmosphere.flux_interp(test_list).reshape(len(grid_latitudes), len(grid_longitudes))
    #              )
    plt.quiver(grid_longitudes, grid_latitudes,
               regridded_u, regridded_v,
               )

    # (very expensive) option to display where boundary/velocity points and resample points are located
    # (for loop is obviously to blame)
    # for boundary in atmosphere.boundaries:
    #     plt.scatter(boundary.longitude, boundary.latitude, s=0.1, color='black')
    # plt.scatter(GRID_LONS, GRID_LATS, s=0.2, color='green')

    fig.canvas.set_window_title('CLAuDE')
    plt.xlabel('Longitude')
    plt.ylabel('Latitude')
    plt.title('TIME: ' + str(round(time / DAY, 2)).zfill(2) + " days")

    plt.pause(0.01)


def plotting_init(atmosphere):

    fig = plt.figure()
    fig.canvas.set_window_title('CLAuDE')
    fig.set_size_inches((7, 5))

    plt.ion()
    plt.show()
    plt.pause(0.01)

    return fig


def visualise_pixels(atmosphere):
    '''display the pixels created in the atmosphere object, the centre points,
    boundaries, and voronoi vertices
    NB this looks DREADFUL with more than ~50 points, use cautiously'''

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
                        c=f'k')

    # plot the midpoint of each boundary
    for boundary in atmosphere.boundaries:
        x, y, z = polar_to_cartesian((boundary.latitude, boundary.longitude+np.pi))
        if z > thresh:
            ax.scatter(x, y, z, c='k')

    # set plotting display, inital angle, title
    ax.azim = 10
    ax.elev = 40
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zticks([])
    fig.set_size_inches(8, 8)
    plt.suptitle(
        'blue = data locations, black = boundary midpoints'
        # 'blue = pixel locations, green = voronoi vertices, black = midpoints'
        )

    plt.show()
