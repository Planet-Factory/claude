'''Advection: the carrying of a property (e.g. air temperature, or a tracer)
by the wind, horizontally between pixels and vertically between layers.
Also calculates the flow of air (divergence and mass divergence) through
each pixel's boundaries, used by the continuity equation in dynamics.py.'''
import numpy as np

from claude_constants import DT, SPEC_GAS_CONST, SPEC_HC_DRY_AIR


def vertical_advection(field, sigma_dot, interfaces):
    '''tendency -sigma_dot * d(field)/dsigma on the Lorenz grid.
    field has one value per layer (last axis), from the ground (index 0)
    upward; sigma_dot is on the interfaces (one more value, from sigma = 1
    to sigma = 0, and zero at both). Works for one column or for many (one
    row per pixel or boundary).

    Air crossing an interface brings the value of the layer it came from,
    reconstructed at the interface using that layer's slope (a 'MUSCL'
    scheme). The slope is limited (van Leer limiter) so that it never
    creates new maxima or minima, e.g. unstable layers in potential
    temperature; where the profile is smooth it is second-order accurate,
    which is far less diffusive than simply using the layer's value.'''

    thickness = interfaces[:-1] - interfaces[1:]

    # limited slope (change per layer) within each layer; zero in the top
    # and bottom layers and wherever the layer is a maximum or minimum
    difference = field[..., 1:] - field[..., :-1]
    above, below = difference[..., 1:], difference[..., :-1]
    slope = np.zeros_like(field)
    with np.errstate(divide='ignore', invalid='ignore'):
        slope[..., 1:-1] = np.where(above*below > 0, 2*above*below/(above + below), 0.0)

    # value at each interior interface (between layer k below and k+1 above),
    # reconstructed from whichever layer the air is coming from
    sd = sigma_dot[..., 1:-1]
    from_below = field[..., :-1] + 0.5*slope[..., :-1]
    from_above = field[..., 1:] - 0.5*slope[..., 1:]
    interface_value = np.where(sd < 0, from_below, from_above)

    # each layer changes by sigma_dot * (interface value - layer value) at its
    # top interface, minus the same at its bottom interface, over its thickness
    tendency = np.zeros_like(field)
    tendency[..., :-1] += sd*(interface_value - field[..., :-1]) / thickness[:-1]
    tendency[..., 1:] -= sd*(interface_value - field[..., 1:]) / thickness[1:]
    return tendency


def calculate_advection(atmosphere, attr_name, advect=True):
    '''the flow of air through every boundary, giving each pixel's
    horizontal divergence and mass divergence in each layer, and (if
    advect) the advective tendency -v.grad(property) of a property such
    as air_temp or tracer, stored in flux'''
    fields = atmosphere.pixel_fields
    prop = getattr(fields, attr_name)
    pressure = np.exp(fields.surface_pressure)
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]

    # flow out of the first pixel into the second through each boundary
    # (wind . direction, scaled by the boundary length), in every layer;
    # the flow out of the second pixel is minus this. (The direction is
    # expressed in each boundary's local east/south frame, so no special
    # treatment is needed near the poles)
    outflow = atmosphere.boundary_fields.wind_u*atmosphere.boundary_direction[:, 0:1] + \
        atmosphere.boundary_fields.wind_v*atmosphere.boundary_direction[:, 1:2]
    towards_second = outflow > 0
    towards_first = outflow < 0

    # flux is the advective tendency -v.grad(property), upwind:
    # only air flowing in changes the value in a pixel, by bringing the
    # neighbour's value. (The flux form, -div(v q), is not used: it
    # includes -q div(v), which is not a tendency of q itself and made
    # the model blow up.)
    fields.flux[:] = 0.0
    if advect:
        difference = prop[second] - prop[first]
        np.add.at(fields.flux, first, np.where(towards_first, -outflow*difference, 0.0))
        np.add.at(fields.flux, second, np.where(towards_second, -outflow*difference, 0.0))

    # outflow is positive divergence
    fields.horiz_div[:] = 0.0
    np.add.at(fields.horiz_div, first, outflow)
    np.add.at(fields.horiz_div, second, -outflow)

    # mass flux carries the surface pressure of the upwind pixel; the
    # same value is used on both sides, so mass is conserved
    upwind_pressure = np.where(towards_first, pressure[second][:, None], pressure[first][:, None])
    fields.mass_div[:] = 0.0
    np.add.at(fields.mass_div, first, outflow*upwind_pressure)
    np.add.at(fields.mass_div, second, -outflow*upwind_pressure)

    # scale total influx or outflux by pixel area
    fields.flux /= atmosphere.pixel_area[:, None]
    fields.horiz_div /= atmosphere.pixel_area[:, None]
    fields.mass_div /= (atmosphere.pixel_area*pressure)[:, None]


def calculate_vertical_advection(atmosphere, attr_name):
    '''add -sigma_dot d(property)/dsigma to the advective tendency in flux
    (call after calculate_advection and dynamics.update_sigma_dot).
    Air temperature is advected as potential temperature, which is
    conserved by rising/sinking air, so this also includes the cooling
    of rising air and warming of sinking air (sigma_dot/sigma in omega/p)'''
    fields = atmosphere.pixel_fields
    if attr_name == 'air_temp':
        exner = atmosphere.levels**(SPEC_GAS_CONST/SPEC_HC_DRY_AIR)
        fields.flux += exner * vertical_advection(fields.air_temp/exner, fields.sigma_dot, atmosphere.interfaces)
    else:
        fields.flux += vertical_advection(getattr(fields, attr_name), fields.sigma_dot, atmosphere.interfaces)


def apply_advection(atmosphere, attr_name):
    # step the advected property forward using the tendency in flux
    getattr(atmosphere.pixel_fields, attr_name)[:] += DT * atmosphere.pixel_fields.flux
