from collections import defaultdict
import matplotlib.pyplot as plt
from matplotlib import cm
import numpy as np
from scipy.interpolate import griddata
from scipy.spatial import SphericalVoronoi, geometric_slerp

from claude_constants import DAY
from common_functions import polar_to_cartesian
from construct_atmosphere import Atmosphere, Boundary, Pixel

# how many points to plot pole-to-pole,
# plot twice this many across all longitudes
resolution = 45

grid_longitudes = np.linspace(-np.pi, np.pi, 2*resolution)
grid_latitudes = np.linspace(0, np.pi, resolution)

GRID_LATS, GRID_LONS = np.meshgrid(grid_latitudes, grid_longitudes)

cartesian_grid = []
for i in range(len(grid_latitudes)):
    for j in range(len(grid_longitudes)):
        cartesian_grid.append((grid_latitudes[i], grid_longitudes[j]))

test_list = polar_to_cartesian(cartesian_grid)


def plotting(fig, atmosphere, time, plot_index):
    ''' use this within the simulation run() loop'''
    plt.figure(num="CLAuDE")
    plt.cla()

    regridded_u = griddata(
        atmosphere.boundary_locations, atmosphere.winds[0][plot_index],
        (GRID_LATS, GRID_LONS),
        method='linear',
        fill_value=0.0
    )
    regridded_u = np.transpose(regridded_u)

    regridded_v = griddata(
        atmosphere.boundary_locations, atmosphere.winds[1][plot_index],
        (GRID_LATS, GRID_LONS),
        method='linear',
        fill_value=0.0
    )
    regridded_v = np.transpose(regridded_v)

    # plt.contourf(grid_longitudes, grid_latitudes,
    #              atmosphere.temperature_interp[plot_index](test_list).reshape(
    #                  len(grid_latitudes), len(grid_longitudes))
    #              )

    plt.contourf(grid_longitudes, grid_latitudes,
                 atmosphere.geopotential_interp[plot_index](test_list).reshape(
                     len(grid_latitudes), len(grid_longitudes))
                 )

    # plt.contourf(grid_longitudes, grid_latitudes,
    #              atmosphere.gt_interp(test_list).reshape(
    #                  len(grid_latitudes), len(grid_longitudes))
    #              )

    # plt.contourf(grid_longitudes, grid_latitudes,
    #              atmosphere.omega_interp[plot_index](test_list).reshape(
    #                  len(grid_latitudes), len(grid_longitudes))
    #              )

    # plt.contourf(grid_longitudes, grid_latitudes,
    #              atmosphere.flux_interp[plot_index](test_list).reshape(
    #                  len(grid_latitudes), len(grid_longitudes))
    #              )

    # plt.contourf(grid_longitudes, grid_latitudes,
    #              atmosphere.sp_interp(test_list).reshape(
    #                  len(grid_latitudes), len(grid_longitudes))
    #              )

    plt.quiver(grid_longitudes, grid_latitudes,
               regridded_u, regridded_v,
               )

    # option to display pixels and boundaries that go over the pole
    # for pixel in atmosphere.pixels:
    #     if pixel.is_polar:
    #         plt.scatter(pixel.longitude, pixel.latitude, color='red')
    #         for boundary in pixel.boundaries:
    #             if boundary.is_polar:
    #                 plt.scatter(boundary.longitude,
    #                             boundary.latitude, color='green')
    #             else:
    #                 plt.scatter(boundary.longitude,
    #                             boundary.latitude, color='green', s=0.25)
    #     if not pixel.is_polar:
    #         plt.scatter(
    #             pixel.longitude, pixel.latitude,
    #             color='black', s=0.2
    #         )
    ###

    # option to display where boundary/velocity points
    # and resample points are located
    # plt.scatter(atmosphere.boundary_longitudes,
    #             atmosphere.boundary_latitudes, s=0.1, color='black')
    # plt.scatter(atmosphere.longitudes,
    #             atmosphere.latitudes, s=0.8, color='blue')
    # plt.scatter(GRID_LONS, GRID_LATS, s=0.2, color='green')
    ###

    plt.xlabel('Longitude')
    plt.ylabel('Latitude')
    plt.title('TIME: ' + str(round(time / DAY, 2)).zfill(2) + " days")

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

    plt.figure(num="CLAuDE")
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


def visualise_pixels(atmosphere):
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

    # Sort the boundaries by their longitude, this helps in the binning
    sorted_boundaries = sorted(atmosphere.boundaries, key= lambda boundary: boundary.latitude)

    #Default dict allows us to just create new dictionary elements and it'll immediately create an empty List
    buckets: defaultdict[list[Boundary]] = defaultdict(list)

    # This just takes (total / num_bins) boundaries and puts them in each bin
    num_bins = 20.0
    num_boundaries = len(atmosphere.boundaries)
    number_per_bin = int(num_boundaries / num_bins)
    number_currently_in_bin = 0
    current_bin_index = 0
    for boundary in sorted_boundaries:
        buckets[current_bin_index].append(boundary)
        number_currently_in_bin += 1
        if number_currently_in_bin > number_per_bin:
            number_currently_in_bin = 0
            current_bin_index += 1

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

        wind_gross = [pixel.wind_w for pixel in referenced_pixels]
        wind_ws = []
        for i in range(len(wind_gross[0])):
            wind_ws.append(np.mean([wind[i] for wind in wind_gross]))

        lats = [boundary.latitude for boundary in boundaries]
        lat_mid = np.mean(lats)

        results.append([np.full(len(air_temps), lat_mid), atmosphere.levels, air_temps, wind_us, wind_vs, wind_ws])
    # The transposition converts it from slices of longitudes to slices of the data inside each longitude,
    # This means drawing it can be done with list indexing, rather than decomposing them
    # This step could be redone with variables of lists instead of the variable 'results'
    transposed = np.transpose(np.array(results), (1, 0, 2))
    # End Reformatting

    # Finally, draw the data

    # fig = plt.figure(num="Zonal")
    fig.clf()
    plt.xlabel("Latitude")
    plt.ylabel("Sigma")

    contour = plt.contourf(transposed[0], transposed[1], transposed[2])
    cbar = plt.colorbar()
    cbar.set_label('Temperature (K)', rotation=270, labelpad=15)
    plt.contour(transposed[0], transposed[1], transposed[3], colors='white', levels=np.arange(-15, 15, 1), extend='both')
    plt.quiver(transposed[0], transposed[1], transposed[4], transposed[5], color='blue')

    plt.xlim(left=0, right=np.pi)
    plt.ylim(bottom=max(atmosphere.levels), top=min(atmosphere.levels))
    plt.title('TIME: ' + str(round(time / DAY, 2)).zfill(2) + " days")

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
    attrs = [pixel.__getattribute__(attr)]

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
                attrs.append(attrs_tmp)
                print(attrs_tmp)

        rel_pixel_pos[0] /= boundary.length
        rel_pixel_pos[1] /= boundary.length

        px.append([rel_pixel_pos[0] for _ in range(atmosphere.n_levels)])
        py.append([rel_pixel_pos[1] for _ in range(atmosphere.n_levels)])
        pz.append([p for p in atmosphere.levels])

    # temps = np.array(temps)
    # Normalize the magnitude_property for color mapping
    # norm = plt.Normalize(temps.min(), temps.max())
    # colors = cm.jet(norm(temps))  # Use colormap to represent magnitude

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
