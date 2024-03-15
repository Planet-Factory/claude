import math

import numpy as np
from numpy._typing import NDArray
from scipy.interpolate import RBFInterpolator
from scipy.spatial import SphericalVoronoi, geometric_slerp

from claude_constants import (ANGULAR_SPEED, DT, LUMINOSITY, PLANETARY_RADIUS,
                              SPEC_GAS_CONST, SPEC_HC_DRY_AIR,
                              STEFAN_BOLTZMANN, DAY)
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

            flag = False

            for pix in self.bordering_pixels:
                if pix.surface_pressure < atmosphere.pressure_levels[k]:
                    if not flag:
                        output[k] *= -1
                        flag = True

        return output

    def dgeopotential_dlon(self, atmosphere):

        res = 0.01

        output = np.zeros(atmosphere.n_levels)

        for k in range(atmosphere.n_levels):
            output[k] = (
                atmosphere.geopotential_interp[k](self.lon_plus_coords)[0]
                - atmosphere.geopotential_interp[k](self.lon_minus_coords)[0]
            )/(2*res*PLANETARY_RADIUS*math.sin(self.latitude))

            flag = False

            for pix in self.bordering_pixels:
                if pix.surface_pressure < atmosphere.pressure_levels[k]:
                    if not flag:
                        output[k] *= -1
                        flag = True
        return output

    def du_dlat(self, atmosphere):

        res = 0.01

        output = np.zeros(atmosphere.n_levels)

        for k in range(atmosphere.n_levels):
            output[k] = (
                atmosphere.u_interp[k](self.lat_plus_coords)[0]
                - atmosphere.u_interp[k](self.lat_minus_coords)[0]
            )/(2*res*PLANETARY_RADIUS)

        return output

    def du_dlon(self, atmosphere):

        res = 0.01

        output = np.zeros(atmosphere.n_levels)

        for k in range(atmosphere.n_levels):
            output[k] = (
                atmosphere.u_interp[k](self.lon_plus_coords)[0]
                - atmosphere.u_interp[k](self.lon_minus_coords)[0]
            )/(2*res*PLANETARY_RADIUS*math.sin(self.latitude))

        return output

    def dv_dlat(self, atmosphere):

        res = 0.01

        output = np.zeros(atmosphere.n_levels)

        for k in range(atmosphere.n_levels):
            output[k] = (
                atmosphere.v_interp[k](self.lat_plus_coords)[0]
                - atmosphere.v_interp[k](self.lat_minus_coords)[0]
            )/(2*res*PLANETARY_RADIUS)

        return output

    def dv_dlon(self, atmosphere):

        res = 0.01

        output = np.zeros(atmosphere.n_levels)

        for k in range(atmosphere.n_levels):
            output[k] = (
                atmosphere.v_interp[k](self.lon_plus_coords)[0]
                - atmosphere.v_interp[k](self.lon_minus_coords)[0]
            )/(2*res*PLANETARY_RADIUS*math.sin(self.latitude))

        return output

    def update_wind(self, atmosphere):

        # if not self.calculated:
        #     self.wind_u += DT * (- self.f * self.wind_v -
        #                          self.dT_dlon(atmosphere) - self.wind_u*1E-5)
        #     self.wind_v += DT * (+ self.f * self.wind_u -
        #                          self.dT_dlat(atmosphere) - self.wind_v*1E-5)
        #     self.calculated = True

        if not self.calculated:

            self.wind_u *= 0.99
            self.wind_v *= 0.99

            self.wind_u += DT * (- self.wind_u*self.du_dlon(atmosphere) - self.wind_v*self.du_dlat(atmosphere) 
                - self.f * self.wind_v 
                # + self.wind_u*self.wind_v*math.tan(self.latitude-math.pi/2)/PLANETARY_RADIUS 
                - self.dgeopotential_dlon(atmosphere))
            self.wind_v += DT * (- self.wind_u*self.dv_dlon(atmosphere) - self.wind_v*self.dv_dlat(atmosphere) 
                + self.f * self.wind_u 
                # - self.wind_u**2*math.tan(self.latitude-math.pi/2)/PLANETARY_RADIUS 
                - self.dgeopotential_dlat(atmosphere))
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

        # average surface pressure in pixel (Pascals)
        self.surface_pressure = 101300
        # average temperature of air above pixel (Kelvin)
        # self.air_temp = [x+20*math.sin(self.latitude) for x in init_temps]
        self.air_temp = init_temps
        # average temperature of pixel (Kelvin)
        # self.ground_temp = 270 + 20 * math.sin(self.latitude)
        self.ground_temp = 270
        # up-down velocity in pixel centre (ms^-1)
        self.wind_w = [0.0] * len(levels)
        # pressure velocity (Pa s^-1)
        self.omega = np.zeros_like(self.wind_w)
        self.solar_heating = 0

        # value of the horizontal wind divergence
        self.horiz_div = np.zeros_like(self.omega)

        self.density = np.zeros_like(self.omega)
        self.total_mass_flux = 0

        levels = np.array(levels)

        self.geopotential = np.zeros_like(levels)
        self.potential_temp = np.zeros_like(levels)
        self.div = np.zeros_like(levels)

        fl = 0.0
        # self.optical_depth = \
        #     (6.0 - 4.5 * math.cos(self.latitude)**2) \
        #     * (
        #         (fl * (levels / levels[0]))
        #         + (1-fl) * (levels / levels[0])**4
        #     )

        # version without latitudinal dependence
        self.optical_depth = 4.0 * ((fl * (levels / levels[0])) + (1-fl) * (levels / levels[0])**4)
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
                * (STEFAN_BOLTZMANN*(self.air_temp[k]**4))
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
        self.solar_heating = solar

        # calculate heating effect of net flux (I'm sure there's a way to do
        # this without a for loop, I'm just a big dumb)
        for k in np.arange(nlevels):
            self.heating[k] = SPEC_GAS_CONST * self.air_temp[k] * \
                z_gradient[k] / (SPEC_HC_DRY_AIR * pressure_levels[k])

            # approximate SW heating of ozone
            # if pressure_levels[k] < 400*100:
                # self.heating[k] += solar/(100.0*DAY*pressure_levels[k])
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

    def update_potential_temp(self, pressure_levels):
        self.potential_temp = self.air_temp*((pressure_levels[0]/pressure_levels[:])**0.286)

    def update_geopotential(self, pressure_levels):
        # reset the geopotential field
        self.geopotential *= 0

        # find which pressure levels the surface pressure sits between
        pressure_below_surface = list(filter(lambda i: i > self.surface_pressure, pressure_levels))[-1]
        pressure_above_surface = list(filter(lambda i: i < self.surface_pressure, pressure_levels))[0]

        self.index_below = np.where(pressure_levels == pressure_below_surface)[0]
        self.index_above = np.where(pressure_levels == pressure_above_surface)[0]

        # for levels above surface
        k = self.index_above
        self.geopotential[k] = -(pressure_levels[k] - self.surface_pressure)*(SPEC_GAS_CONST*self.air_temp[k-1])/self.surface_pressure

        for k in np.arange(self.index_above+1, len(pressure_levels)):
            self.geopotential[k] = self.geopotential[k-1] - (pressure_levels[k]-pressure_levels[k-1])*(SPEC_GAS_CONST*self.air_temp[k-1])/pressure_levels[k-1]

        # for levels below the surface
        k = self.index_below
        self.geopotential[k] = (self.surface_pressure - pressure_levels[k])*(SPEC_GAS_CONST*self.air_temp[k])/self.surface_pressure

        for k in np.arange(0, self.index_below)[::-1]:
            self.geopotential[k] = self.geopotential[k+1] - (pressure_levels[k]-pressure_levels[k+1])*(SPEC_GAS_CONST*self.air_temp[k])/pressure_levels[k]

    def update_density(self, pressure_levels):
        self.density = pressure_levels/(287*self.air_temp)

    def update_surface_pressure(self, pressure_levels):
        # for k in np.arange(0, len(pressure_levels)-1)[::-1]:
        #     self.omega[k] = self.omega[k+1] - (pressure_levels[k+1] - pressure_levels[k])*self.horiz_div[k]

        # omega_gradient = (self.omega[self.index_above] - self.omega[self.index_below])/(pressure_levels[self.index_above] - pressure_levels[self.index_below])
        # omega_surface = self.omega[self.index_above] + omega_gradient*(pressure_levels[self.index_above] - self.surface_pressure)
        # self.surface_pressure += DT*omega_surface

        self.surface_pressure += DT*self.total_mass_flux

    def update_omega(self, pressure_levels):
        for k in np.arange(0, len(pressure_levels)-1)[::-1]:
            self.omega[k] = self.omega[k+1] - (pressure_levels[k+1] - pressure_levels[k])*self.horiz_div[k]
            if pressure_levels[k] > self.surface_pressure:
                self.omega[k] = 0     

    def add_boundary(self, boundary_point):
        self.boundaries.append(boundary_point)

    def calculate_advection(self, attr_name, pressure_levels):

        # get value of advected property (e.g. tracer, air_temp)
        # in this pixel
        own_property = getattr(self, attr_name)
        # self.flux = np.zeros(len(own_property))
        self.flux *= 0
        self.total_mass_flux *= 0
        self.horiz_div = np.zeros(len(own_property))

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

                self.horiz_div[k] -= contribution

                if pressure_levels[k] < self.surface_pressure:
                    if contribution > 0:
                        self.total_mass_flux -= contribution*self.density[k]*(self.geopotential[k]-self.geopotential[k-1])
                    else:
                        neighbour_density = getattr(boundary.bordering_pixels.difference([self]).pop(), "density")
                        self.total_mass_flux -= contribution*neighbour_density[k]*(self.geopotential[k]-self.geopotential[k-1])

        # scale total influx or outflux by pixel area
        self.flux /= self.area
        self.horiz_div /= self.area
        self.total_mass_flux /= self.area

    def calculate_vertical_advection(self, pressure_levels):

        for k in np.arange(0, len(self.flux)-1):
            self.flux[k] -= self.omega[k]*((self.air_temp[k+1]-self.air_temp[k])/(pressure_levels[k+1]-pressure_levels[k]))           


class Atmosphere:

    def __init__(self):

        # list of pixels (horizontal grid points) in the atmosphere
        self.pixels: list[Pixel] = []

        # list of locations of those pixels (latitude, longitude)
        self.pixel_locations = []
        self.latitudes = []
        self.longitudes = []
        self.cartesian_coords = []
        self.cartesian_coords_boundaries = []

        self.pressure_levels: list[float] = [
            1100, 1075, 1050, 1025, 1000, 950, 900, 850, 800, 700, 500, 250, 100, 50, 10, 1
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

        # list of geopotential above pixels (m^2 s^-2)
        self.geopotential: list = [[] for x in range(self.n_levels)]

        # list of east-west winds (u) at boundary locations (ms^-1)
        self.wind_u: list = [[] for x in range(self.n_levels)]
        # list of north-south winds (v) at boundary locations (ms^-1)
        self.wind_v: list = [[] for x in range(self.n_levels)]
        # list of down-up winds (w) within pixels (ms^-1)
        self.wind_w: list = [[] for x in range(self.n_levels)]

        # thermal flux within pixels (Kelvin per second)
        self.flux: list = [[] for x in range(self.n_levels)]
        self.div: list = [[] for x in range(self.n_levels)]
        self.omega: list = [[] for x in range(self.n_levels)]
        # concentration of abstract tracer within pixels
        self.tracer: list = [[] for x in range(self.n_levels)]

        self.temperature_interp = [None] * self.n_levels
        self.geopotential_interp = [None] * self.n_levels
        self.tracer_interp = [None] * self.n_levels
        self.flux_interp = [None] * self.n_levels
        self.div_interp = [None] * self.n_levels
        self.omega_interp = [None] * self.n_levels
        self.u_interp = [None] * self.n_levels
        self.v_interp = [None] * self.n_levels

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
        self.ground_temperature = [pixel.ground_temp for pixel in self.pixels]
        for k in range(self.n_levels):
            self.air_temperature[k] = [pixel.air_temp[k]
                                       for pixel in self.pixels]
            self.temperature_interp[k] = RBFInterpolator(
                y=self.cartesian_coords,
                d=self.air_temperature[k],
                kernel='linear'
            )

    def fetch_solar(self):
        self.solar_heating = [pixel.solar_heating for pixel in self.pixels]
        self.solar_heating_interp = RBFInterpolator(
            y=self.cartesian_coords,
            d=self.solar_heating,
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

    def fetch_u(self):
        for k in range(self.n_levels):
            self.wind_u[k] = [boundary.wind_u[k]
                                       for boundary in self.boundaries]
            self.u_interp[k] = RBFInterpolator(
                y=self.cartesian_coords_boundaries,
                d=self.wind_u[k],
                kernel='linear'
            )

    def fetch_v(self):
        for k in range(self.n_levels):
            self.wind_v[k] = [boundary.wind_v[k]
                                       for boundary in self.boundaries]
            self.v_interp[k] = RBFInterpolator(
                y=self.cartesian_coords_boundaries,
                d=self.wind_v[k],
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
        # for k in range(self.n_levels):
        #     self.wind_u[k] = [boundary.wind_u[k]
        #                       for boundary in self.boundaries]
        #     self.wind_v[k] = [boundary.wind_v[k]
        #                       for boundary in self.boundaries]
        #     self.wind_w[k] = [pixel.wind_w[k] for pixel in self.pixels]

        self.winds = [self.wind_u, self.wind_v, self.wind_w]

        for boundary in self.boundaries:
            boundary.calculated = False

    def fetch_flux(self):
        for k in range(self.n_levels):
            self.flux[k] = [pixel.flux[k] for pixel in self.pixels]
            self.flux_interp[k] = RBFInterpolator(
                y=self.cartesian_coords, d=self.flux[k], kernel='linear')

        for pixel in self.pixels:
            # if pixel.flux[-1] > 0.03: print(pixel.name)
            pixel.air_temp += DT*pixel.flux  # tracer

    def fetch_div(self):
        for k in range(self.n_levels):
            self.div[k] = [pixel.horiz_div[k] for pixel in self.pixels]
            self.div_interp[k] = RBFInterpolator(
                y=self.cartesian_coords, d=self.div[k], kernel='linear')

    def fetch_omega(self):
        for k in range(self.n_levels):
            self.omega[k] = [pixel.omega[k] for pixel in self.pixels]
            self.omega_interp[k] = RBFInterpolator(
                y=self.cartesian_coords, d=self.omega[k], kernel='linear')

    def fetch_surface_pressure(self):
        pressures = [pixel.surface_pressure/100 for pixel in self.pixels]
        print(round(np.min(pressures), 2), round(np.max(pressures), 2))
        self.sp_interp = RBFInterpolator(y=self.cartesian_coords, d=pressures, kernel='linear')

    def fetch_surface_temp(self):
        temps = [pixel.ground_temp/100 for pixel in self.pixels]
        self.gt_interp = RBFInterpolator(y=self.cartesian_coords, d=temps, kernel='linear')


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

    # resample the US standard atmosphere to initialise temperatures
    # not all pressure levels are guaranteed to be in the limits of the data
    # so we first sample the levels we know will be within the data

    pressure_sample = []
    for x in atmosphere.pressure_levels:
        if x < 101300:
            pressure_sample.append(x)

    # this is the initial temperature profile for levels
    temp_profile = np.interp(
        x=pressure_sample[::-1],
        xp=standard_pressure[::-1],
        fp=standard_temp[::-1]
    )[::-1]

    # now we extrapolate temperatures at higher pressures by defining a lower
    # atmosphere lapse rate
    temp_gradient = (temp_profile[1]-temp_profile[0]) / (pressure_sample[1]-pressure_sample[0])
    missing_levels = list(set(atmosphere.pressure_levels) - set(pressure_sample))
    bottom_temp = temp_profile[0]

    # and add extrapolate temperatures to the start of our temperature profile
    for level in missing_levels[::-1]:
        new_temp = bottom_temp + temp_gradient*(level - pressure_sample[0])
        temp_profile = np.insert(temp_profile, 0, new_temp)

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

            vertex1 = region[j]
            vertex2 = region[(j+1) % n]

            matching = []
            for k in range(len(sv.regions)):
                if vertex1 in sv.regions[k]:
                    if vertex2 in sv.regions[k]:
                        matching.append(k)

            matching.remove(i)

            # points_list[i] is the current pixel
            # points_list[matching[0]] is the pixel over the boundary



            ### METHOD 1 - USE GEOMETRIC_SLERP

            pixel1_loc_cart = polar_to_cartesian(points_list[i][::-1])
            pixel2_loc_cart = polar_to_cartesian(points_list[matching[0]][::-1])

            lat_b, lon_b = cartesian_to_polar(
                geometric_slerp(
                    pixel1_loc_cart,
                    pixel2_loc_cart,
                    0.5
                )
            )[1:]

            ### METHOD 2 - LAT/LON DIFFERENCE

            # if abs(points_list[i][0] - points_list[matching[0]][0]) > np.pi:
            #     x = (points_list[i][0] + points_list[matching[0]][0] + 2*np.pi) % 2*np.pi
            #     lon_b = x - np.pi
            # else:
            #     lon_b = (points_list[i][0] + points_list[matching[0]][0]) / 2
            #     lat_b = (points_list[i][1] + points_list[matching[0]][1]) / 2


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

            ### REPLACE VERSION CALCULATED AT MIDPOINTS
            boundary_lat = lat_b
            boundary_lon = lon_b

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

        x,y,z = polar_to_cartesian([boundary.longitude, boundary.latitude])
        atmosphere.cartesian_coords_boundaries.append([x, y, z])

        for pixel in boundary.bordering_pixels:
            pixel.add_boundary(boundary)

    # now find out which pixels contain the poles
    # and calculate the relative position vectors for advection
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

            other_pixel = boundary.bordering_pixels.difference([pixel]).pop()

            lon_diff: float = other_pixel.longitude - pixel.longitude
            lat_diff: float = other_pixel.latitude - pixel.latitude

            # check if boundary goes over longitude (circular)
            # boundary and move boundary to effective location
            if lon_diff < - 1.5*math.pi:
                lon_diff += 2*math.pi
            elif lon_diff > 1.5*math.pi:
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
