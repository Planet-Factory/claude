import math

import numpy as np
from numpy._typing import NDArray
from scipy.interpolate import RBFInterpolator
from scipy.spatial import SphericalVoronoi, geometric_slerp

from claude_constants import (ANGULAR_SPEED, DT, LUMINOSITY, PLANETARY_RADIUS,
                              SPEC_GAS_CONST, SPEC_HC_DRY_AIR,
                              STEFAN_BOLTZMANN)
from common_functions import cartesian_to_polar, polar_to_cartesian
from fibonacci_spiral import fibonacci


class Boundary:

    def __init__(self, lat: float, lon: float, length: float, levels: int):
        # length of this boundary (metres)
        self.length = length
        # latitude of the boundary centre (radians)
        self.latitude = lat
        # longitude of the boundary centre (radians)
        self.longitude = lon
        self.f = 2 * ANGULAR_SPEED * math.cos(self.latitude)

        self.x, self.y, self.z = polar_to_cartesian(
            [self.latitude, self.longitude])
        self._coords = [self.x, self.y, self.z]
        self.coords = np.reshape(self._coords, (-1, 3))

        self._lat_plus_coords = [polar_to_cartesian(
            [self.latitude+0.01, self.longitude])]
        self.lat_plus_coords = np.reshape(self._lat_plus_coords, (-1, 3))

        self._lat_minus_coords = [polar_to_cartesian(
            [self.latitude-0.01, self.longitude])]
        self.lat_minus_coords = np.reshape(self._lat_minus_coords, (-1, 3))

        self._lon_plus_coords = [polar_to_cartesian(
            [self.latitude, self.longitude+0.01])]
        self.lon_plus_coords = np.reshape(self._lon_plus_coords, (-1, 3))

        self._lon_minus_coords = [polar_to_cartesian(
            [self.latitude, self.longitude-0.01])]
        self.lon_minus_coords = np.reshape(self._lon_minus_coords, (-1, 3))

        # east-west velocity at boundary centre (ms^-1)
        self.wind_u = np.zeros(levels)
        # north-south velocity at boundary centre (ms^-1)
        self.wind_v = np.zeros(levels)

        # list of pixels that share this boundary
        self.bordering_pixels: set[Pixel] = set()
        # does Boundary go over the pole from a pixel?
        self.is_polar = False
        # store relative position relative to bordering pixels
        self.relative_pos = [[-1.0, 0.0, 0.0], [-2.0, 0.0, 0.0]]

        # identify Boundary for debugging
        self.name = 0
        self.calculated = False

    def add_pixel(self, pixel):
        # associate pixel with boundary
        # s.t. every boundary has two associated pixels (either side)
        self.bordering_pixels.add(pixel)

    def dT_dlat(self, atmosphere):

        res = 0.01

        output = np.zeros(atmosphere.n_levels)

        for k in range(atmosphere.n_levels):
            output[k] = (
                atmosphere.temperature_interp[k](self.lat_plus_coords)[0]
                - atmosphere.temperature_interp[k](self.lat_minus_coords)[0]
            )/(2*res*PLANETARY_RADIUS)

        return output

    def dT_dlon(self, atmosphere):

        res = 0.01

        output = np.zeros(atmosphere.n_levels)

        for k in range(atmosphere.n_levels):
            output[k] = (
                atmosphere.temperature_interp[k](self.lon_plus_coords)[0]
                - atmosphere.temperature_interp[k](self.lon_minus_coords)[0]
            )/(2*res*PLANETARY_RADIUS*math.sin(self.latitude))

        return output

    def dgeopotential_dlat(self, atmosphere):

        res = 0.01

        output = np.zeros(atmosphere.n_levels)

        for k in range(atmosphere.n_levels):
            output[k] = (
                atmosphere.geopotential_interp[k](self.lat_plus_coords)[0]
                - atmosphere.geopotential_interp[k](self.lat_minus_coords)[0]
            )/(2*res*PLANETARY_RADIUS)

        return output

    def dgeopotential_dlon(self, atmosphere):

        res = 0.01

        output = np.zeros(atmosphere.n_levels)

        for k in range(atmosphere.n_levels):
            output[k] = (
                atmosphere.geopotential_interp[k](self.lon_plus_coords)[0]
                - atmosphere.geopotential_interp[k](self.lon_minus_coords)[0]
            )/(2*res*PLANETARY_RADIUS*math.sin(self.latitude))

        return output

    def update_wind(self, atmosphere):
        if not self.calculated:
            self.wind_u += DT * (- self.f * self.wind_v - self.dgeopotential_dlon(atmosphere) - self.wind_u*1E-5)
            self.wind_v += DT * (+ self.f * self.wind_u - self.dgeopotential_dlat(atmosphere) - self.wind_v*1E-5)
            self.calculated = True


class Pixel:

    def __init__(self, lat: float, lon: float,
                 init_temps: NDArray, levels: NDArray
                 ):

        # latitude of pixel centre (radians)
        self.latitude = lat
        # longitude of pixel centre (radians)
        self.longitude = lon
        # list of boundaries to this pixel
        self.boundaries: list[Boundary] = []
        # area of the pixel (square metres)
        self.area = 0.0

        self.x, self.y, self.z = polar_to_cartesian(
            [self.latitude, self.longitude])

        # average temperature of air above pixel
        # self.air_temp = init_temps
        self.air_temp = [x + 20*math.sin(self.latitude) for x in init_temps]
        # average temperature of pixel (Kelvin)
        self.ground_temp = 250 + 20 * math.sin(self.latitude)
        # up-down velocity in pixel centre (ms^-1)
        self.wind_w = np.zeros_like(levels)

        levels = np.array(levels)

        self.geopotential = np.zeros_like(levels)
        self.potential_temp = np.zeros_like(levels)

        fl = 0.0
        self.optical_depth = \
            (6.0 - 4.5 * math.cos(self.latitude)**2) \
            * (
                (fl * (levels / levels[0]))
                + (1-fl) * (levels / levels[0])**4
            )

        # NB see update_temp() for paper reference for the form of this
        # basically the linear term fl is to improve representation of the
        # stratosphere, which may become unnecessary with the addition of SW
        # heating above a certain level

        # upwelling long wavelength radiation (W)
        self.upward_radiation = np.zeros(len(levels))
        # downwelling long wavelength radiation (W)
        self.downward_radiation = np.zeros(len(levels))
        # heating effect of long wavelength radiation (K / s)
        self.heating = np.zeros(len(levels))

        # unit heat capacity of material (Joules per kilo per Kelvin)
        self.ground_heat_capacity = 1E5
        # unit heat capacity of material (Joules per kilo per Kelvin)
        self.air_heat_capacity = 1E4
        # how reflective the ground in this pixel is (0-1)
        self.albedo = 0.3

        # magnitude of thermal flux into pixel (Kelvin per second)
        self.flux = np.zeros(len(levels))
        # value of abstract tracer in pixel
        self.tracer = np.zeros(len(levels))

        self.vertical_flux = np.zeros_like(self.flux)

        # does the pixel contain a pole of the planet?
        self.is_polar = False

        # identify the pixel for debugging
        self.name = 0

    def __str__(self):
        return "Pixel " + str(self.name)

    def update_temp(self, pressure_levels, sun_lon: float):

        # NB the grey radiation model here is based on Frierson, Held, and
        # Zurita-Gotor, J. of the Atmos. Sci. (2006), with some modifications
        # https://www.gfdl.noaa.gov/bibliography/related_files/dmwf0601.pdf

        nlevels = len(pressure_levels)

        # calculate LW upward radiation starting with thermal radiation from
        # the surface, then add contibutions from successive layers
        self.upward_radiation[0] = STEFAN_BOLTZMANN*(self.ground_temp**4)
        for k in np.arange(1, nlevels):
            self.upward_radiation[k] = (
                self.upward_radiation[k-1] +
                (self.optical_depth[k]-self.optical_depth[k-1])
                * (STEFAN_BOLTZMANN*(self.air_temp[k-1]**4))
            ) / (1 + self.optical_depth[k-1] - self.optical_depth[k])

        # calculate LW downward radiation, starting with thermal radiation
        # from top layer, then add contributions from successive layers,
        # working down through the atmosphere
        # NB downward radiation is defined as 0 at top-of-atmosphere
        # (incoming radiation is shortwave)
        for k in np.arange(0, nlevels-1)[::-1]:
            self.downward_radiation[k] = (
                self.downward_radiation[k+1]
                - (self.optical_depth[k+1] - self.optical_depth[k])
                * STEFAN_BOLTZMANN*(self.air_temp[k]**4)
            ) / (1 + self.optical_depth[k] - self.optical_depth[k+1])

        # take vertical gradient of the net LW flux
        z_gradient = np.gradient(
            self.upward_radiation - self.downward_radiation, pressure_levels)

        # insolation
        solar = LUMINOSITY * max(0, math.sin(self.latitude)) * \
            max(0, math.sin(self.longitude - sun_lon))

        # calculate heating effect of net flux (I'm sure there's a way to do
        # this without a for loop, I'm just a big dumb)
        for k in np.arange(nlevels):
            self.heating[k] = SPEC_GAS_CONST * self.air_temp[k] * \
                z_gradient[k] / (SPEC_HC_DRY_AIR * pressure_levels[k])

            # approximate SW heating of ozone
            # if pressure_levels[k] < 400*100:
            #   heating[k] += solar/(10.0*DAY*pressure_levels[k])
            #   need to double check magnitude here

        # apply heating to air and to the ground
        self.air_temp += self.heating * DT
        self.ground_temp += DT * (
            (1-self.albedo)*solar +
            self.downward_radiation[0] - self.upward_radiation[0]
        ) / self.ground_heat_capacity

        # reset the arrays for the next timestep
        self.upward_radiation *= 0
        self.downward_radiation *= 0
        self.heating *= 0

    def update_geopotential(self, pressure_levels):
        self.geopotential *= 0
        for k in np.arange(1, len(pressure_levels)):
            self.geopotential[k] = (
                self.geopotential[k-1] -
                (pressure_levels[k]-pressure_levels[k-1])
                * (SPEC_GAS_CONST*self.air_temp[k-1])
            ) / pressure_levels[k-1]

    def update_potential_temp(self, pressure_levels):
        self.potential_temp = self.air_temp*(pressure_levels[0]/pressure_levels[:])**0.286

    def add_boundary(self, boundary_point):
        self.boundaries.append(boundary_point)

    def calculate_advection(self, attr_name):

        self.flux *= 0

        # get value of advected property (e.g. tracer, air_temp)
        # in this pixel
        own_property = getattr(self, attr_name)

        for boundary in self.boundaries:

            # get value of advected property in pixel on the other
            # side of this boundary
            neighbour_property = getattr(
                boundary.bordering_pixels.difference([self]).pop(),
                attr_name)

            if boundary.relative_pos[0][0] == self.name:
                rp = boundary.relative_pos[0][1:]
            else:
                rp = boundary.relative_pos[1][1:]

            for k in range(len(self.flux)):
                # dot product of velocity vector and normalised relative
                # position vector of the boundary
                # positive if out of pixel, negative if into pixel
                contribution = np.dot(
                    [boundary.wind_u[k], boundary.wind_v[k]], rp
                )

                # to represent u and v being "flipped" when going over the pole
                if boundary.is_polar and self.is_polar:
                    contribution *= -1

                # add contribution of this boundary to total flux into
                # or out of pixel

                if contribution > 0:
                    self.flux[k] -= contribution*own_property[k]
                else:
                    self.flux[k] -= contribution*neighbour_property[k]

        # scale total influx or outflux by pixel area
        self.flux /= self.area

    def calculate_w(self, pressure_levels):

        # the divergence in the 2D velocity field, per sq m
        div = np.zeros_like(pressure_levels)

        for boundary in self.boundaries:

            if boundary.relative_pos[0][0] == self.name:
                rp = boundary.relative_pos[0][1:]
            else:
                rp = boundary.relative_pos[1][1:]

            for k in range(len(self.flux)):
                contribution = np.dot(
                    [boundary.wind_u[k], boundary.wind_v[k]], rp
                )

                # to represent u and v being "flipped" when going over the pole
                if boundary.is_polar and self.is_polar:
                    contribution *= -1

                div -= contribution

        div /= self.area

        # remember omega is defined at top of voxel
        for k in range(len(pressure_levels)-1):
            self.wind_w[k] = np.trapz(div[:k], pressure_levels[:k])

    def calculate_vertical_flux(self, pressure_levels):

        theta_deriv = np.gradient(self.potential_temp, pressure_levels)

        self.vertical_flux = -self.wind_w * self.air_temp * theta_deriv / self.potential_temp


class Atmosphere:

    def __init__(self):

        # list of pixels (horizontal grid points) in the atmosphere
        self.pixels: list[Pixel] = []

        # list of locations of those pixels (latitude, longitude)
        self.pixel_locations = []
        self.latitudes = []
        self.longitudes = []
        self.cartesian_coords = []

        self.pressure_levels: list[float] = [
            1000, 950, 900, 800, 700, 500, 250, 100, 50, 10, 1
        ]
        self.pressure_levels = [i * 100. for i in self.pressure_levels]
        self.n_levels = len(self.pressure_levels)

        # list of boundaries between pixels (contain velocity data) (ms^-1)
        self.boundaries: list[Boundary] = []
        # list of locations of those boundaries (latitude, longitude)
        self.boundary_locations = []
        self.boundary_latitudes = []
        self.boundary_longitudes = []

        # list of temperatures in pixels (K)
        self.ground_temperature = []
        # list of temperatures above pixels (K)
        self.air_temperature: list = [[] for x in range(self.n_levels)]
        # list of geopotentials above pixels (K)
        self.geopotential: list = [[] for x in range(self.n_levels)]

        # list of east-west winds (u) at boundary locations (ms^-1)
        self.wind_u: list = [[] for x in range(self.n_levels)]
        # list of north-south winds (v) at boundary locations (ms^-1)
        self.wind_v: list = [[] for x in range(self.n_levels)]
        # list of down-up winds (w) within pixels (ms^-1)
        self.wind_w: list = [[] for x in range(self.n_levels)]

        # thermal flux within pixels (Kelvin per second)
        self.flux: list = [[] for x in range(self.n_levels)]
        # concentration of abstract tracer within pixels
        self.tracer: list = [[] for x in range(self.n_levels)]

        self.temperature_interp = [None] * self.n_levels
        self.geopotential_interp = [None] * self.n_levels
        self.tracer_interp = [None] * self.n_levels
        self.flux_interp = [None] * self.n_levels

        self.winds = [self.wind_u, self.wind_v, self.wind_w]

    def add_pixel(self, pixel, name):
        pixel.name = name
        self.pixels.append(pixel)
        self.pixel_locations.append((pixel.latitude, pixel.longitude))
        self.latitudes.append(pixel.latitude)
        self.longitudes.append(pixel.longitude)

    def add_boundary(self, boundary_point, name):
        self.boundaries.append(boundary_point)
        self.boundary_locations.append(
            (boundary_point.latitude, boundary_point.longitude))
        self.boundary_latitudes.append(boundary_point.latitude)
        self.boundary_longitudes.append(boundary_point.longitude)
        self.boundaries[-1].name = name

    def fetch_temps(self):
        self.ground_temp = [pixel.ground_temp for pixel in self.pixels]
        for k in range(self.n_levels):
            self.air_temperature[k] = [pixel.air_temp[k]
                                       for pixel in self.pixels]
            self.temperature_interp[k] = RBFInterpolator(
                y=self.cartesian_coords,
                d=self.air_temperature[k],
                kernel='linear'
            )

    def fetch_geopotential(self):
        for k in range(self.n_levels):
            self.geopotential[k] = [pixel.geopotential[k]
                                       for pixel in self.pixels]
            self.geopotential_interp[k] = RBFInterpolator(
                y=self.cartesian_coords,
                d=self.geopotential[k],
                kernel='linear'
            )

    def fetch_tracer(self):
        for k in range(self.n_levels):
            self.tracer[k] = [pixel.tracer[k] for pixel in self.pixels]
            self.tracer_interp[k] = RBFInterpolator(
                y=self.cartesian_coords,
                d=self.tracer[k],
                kernel='linear'
            )

    def fetch_winds(self):
        for k in range(self.n_levels):
            self.wind_u[k] = [boundary.wind_u[k]
                              for boundary in self.boundaries]
            self.wind_v[k] = [boundary.wind_v[k]
                              for boundary in self.boundaries]
            self.wind_w[k] = [pixel.wind_w[k] for pixel in self.pixels]

        self.winds = [self.wind_u, self.wind_v, self.wind_w]

        for boundary in self.boundaries:
            boundary.calculated = False

    def fetch_flux(self):
        for k in range(self.n_levels):
            self.flux[k] = [pixel.flux[k] for pixel in self.pixels]
            self.flux_interp[k] = RBFInterpolator(
                y=self.cartesian_coords, d=self.flux[k], kernel='linear')

        for pixel in self.pixels:
            pixel.air_temp += pixel.flux


def build_atmosphere(n_points: int) -> Atmosphere:

    atmosphere = Atmosphere()

    # read temperature in from standard atmosphere,
    # initialise air temperatures by interpolation

    f = open("standard_atmosphere.txt", "r")
    standard_temp = []
    standard_pressure = []
    for x in f:
        h, t, r, p = x.split()
        standard_temp.append(float(t))
        standard_pressure.append(float(p))
    f.close()

    # this is the initial temperature profile
    temp_profile = np.interp(
        x=atmosphere.pressure_levels[::-1],
        xp=standard_pressure[::-1],
        fp=standard_temp[::-1]
    )[::-1]

    # construct fibonacci sphere of points, record lats and lons for plotting
    points_list = fibonacci(n_points)
    longitudes = []
    latitudes = []
    for point in points_list:
        longitudes.append(point[1])
        latitudes.append(point[0])

    # add each fibonacci point to the atmosphere object
    i = 0
    for point in points_list:
        atmosphere.add_pixel(Pixel(point[1], point[0], np.copy(
            temp_profile), np.array(atmosphere.pressure_levels)), i)
        i += 1

    # create voronoi pattern around pixel points to calculate boundaries
    sv = SphericalVoronoi(
        [polar_to_cartesian(point) for point in atmosphere.pixel_locations],
        radius=1.0, threshold=1e-6
    )
    sv.sort_vertices_of_regions()
    pixel_areas = sv.calculate_areas() * PLANETARY_RADIUS ** 2

    # loop through each pixel
    ii = 0
    for i, region in enumerate(sv.regions):

        atmosphere.pixels[i].area = pixel_areas[i]
        atmosphere.cartesian_coords.append([
            atmosphere.pixels[i].x,
            atmosphere.pixels[i].y,
            atmosphere.pixels[i].z
        ])

        n = len(region)  # number of boundaries to that region
        for j in range(n):

            # for each Voronoi vertex,
            # connect to the next vertex to create a boundary,
            # calculate the centre of this boundary and its length
            boundary_lat, boundary_lon = cartesian_to_polar(
                geometric_slerp(
                    sv.vertices[region][j],
                    sv.vertices[region][(j + 1) % n],
                    0.5
                )
            )[1:]

            boundary_length = math.acos(
                np.dot(
                    sv.vertices[region][j], sv.vertices[region][(j + 1) % n]
                )
            ) * PLANETARY_RADIUS

            # create boundary object
            boundary_point = Boundary(
                lat=boundary_lat, lon=boundary_lon, length=boundary_length,
                levels=atmosphere.n_levels
            )

            # Check if the boundary is already represented in the atmosphere
            # object - if the pixel IS new it is added to the atmosphere and a
            # pixel associated. If the pixel is NOT new, the current pixel is
            # associated with the boundary. Note the tiny variation in location
            # (<0.001 radians) permitted, when a == statement was used, points
            # were not recognised.

            new_boundary = True
            for existing_boundary in atmosphere.boundaries:
                lat_tolerance = abs(
                    existing_boundary.latitude - boundary_point.latitude
                )
                if lat_tolerance < 0.001:
                    lon_tolerance = abs(
                        existing_boundary.longitude - boundary_point.longitude
                    )
                    if lon_tolerance < 0.001:
                        existing_boundary.add_pixel(atmosphere.pixels[i])
                        new_boundary = False
            if new_boundary:
                atmosphere.add_boundary(boundary_point, ii)
                atmosphere.boundaries[-1].add_pixel(atmosphere.pixels[i])
                ii += 1

    # for each boundary, add it to whichever pixels it borders
    for boundary in atmosphere.boundaries:
        for pixel in boundary.bordering_pixels:
            pixel.add_boundary(boundary)

    # now find out which pixels contain the poles
    for pixel in atmosphere.pixels:

        # firstly calculate distance from boundary centre
        # to pixel centre

        # if a boundary is anomalously far away, it is possible
        # that has been moved pi radians in longitude by being
        # on the other side of a pole

        avg_sep_sq = []

        for boundary in pixel.boundaries:

            dlat = boundary.latitude - pixel.latitude
            dlon = boundary.longitude - pixel.longitude

            # if boundary is almost on the other side of the planet
            # this means it's over the longitude boundary and so
            # can be corrected to remove false positives

            if dlon > 1.5*math.pi:
                dlon -= 2*math.pi
            elif dlon < -1.5*math.pi:
                dlon += 2*math.pi

            avg_sep_sq.append(dlat**2 + dlon**2)

        # run through all boundaries at least oncee
        # if necessary make repeated runs to make
        # sure no polar boundaries are missed

        num_changes = 0
        first_time = True

        while num_changes > 0 or first_time:
            num_changes = 0
            first_time = False
            for i in range(len(pixel.boundaries)):

                mean = np.mean(avg_sep_sq)
                boundary = pixel.boundaries[i]

                # if boundary is anomalously far away
                if avg_sep_sq[i] > mean:

                    # move boundary along by pi radians
                    boundary.longitude += math.pi
                    if boundary.longitude > math.pi:
                        boundary.longitude -= 2*math.pi

                    # see if new location is closer to pixel
                    new_test = (boundary.longitude - pixel.longitude)**2 \
                        + (boundary.latitude - pixel.latitude)**2
                    if new_test < avg_sep_sq[i]:

                        # this boundary goes over the pole, so
                        # this pixel contains the pole

                        # update list of distances
                        avg_sep_sq[i] = new_test

                        # update pixel and boundary information
                        pixel.is_polar = True
                        boundary.is_polar = True

                        # note that we have confirmed one boundary is polar
                        num_changes += 1

                    # reset boundary position
                    boundary.longitude -= math.pi
                    if boundary.longitude < -math.pi:
                        boundary.longitude += 2*math.pi

        for boundary in pixel.boundaries:

            lon_diff: float = boundary.longitude - pixel.longitude
            lat_diff: float = boundary.latitude - pixel.latitude

            # check if boundary goes over longitude (circular)
            # boundary and move boundary to effective location
            if lon_diff < - 1.75*math.pi:
                lon_diff += 2*math.pi
            elif lon_diff > 1.75*math.pi:
                lon_diff -= 2*math.pi

            # check if boundary goes over the pole and
            # move boundary to effective location
            if boundary.is_polar:
                lon_diff -= math.pi
                if boundary.latitude < 0.5*math.pi:
                    lat_diff += 2*boundary.latitude
                elif boundary.latitude > 0.5*math.pi:
                    lat_diff += 2*(math.pi - boundary.latitude)

            sep_mag = math.sqrt(lon_diff**2 + lat_diff**2)
            sep_mag /= boundary.length

            if boundary.relative_pos[0][0] == -1:
                boundary.relative_pos[0][0] = pixel.name
                boundary.relative_pos[0][1] = lon_diff / sep_mag
                boundary.relative_pos[0][2] = lat_diff / sep_mag
            else:
                boundary.relative_pos[1][0] = pixel.name
                boundary.relative_pos[1][1] = lon_diff / sep_mag
                boundary.relative_pos[1][2] = lat_diff / sep_mag

    print('Atmosphere constructed, ' + str(len(atmosphere.pixels))+' points, '
          + str(len(atmosphere.boundaries)) + ' boundaries')

    return atmosphere
