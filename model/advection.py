'''Advection: the carrying of a property (e.g. air temperature, or a tracer)
by the wind, horizontally between pixels and vertically between layers.
Also calculates the flow of air (divergence and mass divergence) through
each pixel's boundaries, used by the continuity equation in dynamics.py.'''
import numpy as np

from claude_constants import SPEC_GAS_CONST, SPEC_HC_DRY_AIR

def boundary_pressure(atmosphere, pressure):
    '''the mean of a pixel value (e.g. the surface pressure; one row per
    pixel) over the two pixels of each boundary: the weights of the kinetic
    energy at each boundary in the 'trisk' scheme, also used for the flow of
    air in its Coriolis term (see dynamics.update_winds_trisk)'''
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
    return 0.5*(pressure[first] + pressure[second])


def upwind_pressure(atmosphere, pressure, outflow):
    '''the surface pressure of the pixel the air comes from, for air flowing
    out of the first pixel at rate outflow (rows: boundaries): carried by the
    flow of air across each boundary in the continuity equation. The same
    value is used on both sides, so mass is conserved. (The mean of the two
    pixels made the 'trisk' scheme unstable in very strong winds, ~100 m/s:
    the upwind value damps that.)'''
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
    return np.where(outflow < 0, pressure[second][:, None], pressure[first][:, None])


def vertical_advection(field, sigma_dot, interfaces, return_interface_values=False):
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
    which is far less diffusive than simply using the layer's value.
    (With return_interface_values, returns the value carried through each
    interior interface instead.)'''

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
    if return_interface_values:
        return interface_value

    # each layer changes by sigma_dot * (interface value - layer value) at its
    # top interface, minus the same at its bottom interface, over its thickness
    tendency = np.zeros_like(field)
    tendency[..., :-1] += sd*(interface_value - field[..., :-1]) / thickness[:-1]
    tendency[..., 1:] -= sd*(interface_value - field[..., 1:]) / thickness[1:]
    return tendency


def boundary_values(atmosphere, prop):
    '''estimates of a property at each boundary, from the pixel on each side:
    the pixel's value plus its gradient times the distance from the pixel
    centre to the boundary (i.e. treating the property as varying linearly
    across each pixel, rather than being constant). Each estimate is limited
    to lie between the values in the two pixels, so that near sharp changes
    it cannot overshoot and create new maxima or minima. Returns the
    estimates from the first and second pixel of each boundary.'''
    ops = atmosphere.ops
    gradient_east = ops.pixel_to_pixel_dlon @ prop
    gradient_south = ops.pixel_to_pixel_dlat @ prop
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
    lowest = np.minimum(prop[first], prop[second])
    highest = np.maximum(prop[first], prop[second])
    estimates = []
    for side, pixel in enumerate((first, second)):
        offset = ops.boundary_offset[:, side]
        estimate = prop[pixel] + gradient_east[pixel]*offset[:, 0:1] + gradient_south[pixel]*offset[:, 1:2]
        estimates.append(np.clip(estimate, lowest, highest))
    return estimates


def calculate_advection(atmosphere, attr_name, advect=True, order=2, conservative=False):
    '''the flow of air through every boundary, giving each pixel's
    horizontal divergence and mass divergence in each layer, and (if
    advect) the horizontal part of the advective tendency of a property
    such as air_temp or tracer, stored in flux.

    order sets the value of the property carried across each boundary by
    the air, which comes from the upwind pixel (the one the air is coming
    from):
      1: that pixel's value (first-order upwind). Very robust, but it
         smears features out, as if there were extra diffusion.
      2: that pixel's value extrapolated to the boundary using its
         gradient, and limited (see boundary_values). Carrying a smooth
         blob once around the planet at 150 pixels (check_model.py, check
         7), 70% of its peak survives, against 16% with order 1.

    conservative (used with the 'trisk' scheme): the property is carried in
    'flux form', each boundary carrying (flow of air) x (value carried)
    out of one pixel and into the other, so that its total (e.g. the heat of
    the air) is conserved exactly, and with the same flow of air as the
    continuity equation,
    so that a uniform value stays uniform. Its vertical part and the change
    of each pixel's mass follow in calculate_vertical_advection.
    Otherwise (the 'rbf' scheme) it is carried in 'advective form',
    -v.grad(q), which does not conserve it. Either way the flow of air
    carries the surface pressure of the upwind pixel (see upwind_pressure).'''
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
    # (with the TRiSK scheme, no air crosses the very short boundaries it
    # leaves out: see trisk.build_trisk)
    closed = getattr(atmosphere, 'closed_boundaries', None)
    if closed is not None:
        outflow[closed] = 0.0
    towards_second = outflow > 0

    # the flow of air (mass) across each boundary, carrying the surface
    # pressure of the upwind pixel (see upwind_pressure); the same value is
    # used on both sides, so mass is conserved
    mass_flow = outflow*upwind_pressure(atmosphere, pressure, outflow)

    fields.flux[:] = 0.0
    if advect:
        if order == 2:
            from_first, from_second = boundary_values(atmosphere, prop)
        else:
            from_first, from_second = prop[first], prop[second]
        carried = np.where(towards_second, from_first, from_second)
        if conservative:
            # flux form: (flow of air) x (value carried) leaves one pixel and
            # enters the other; here per unit surface pressure of the pixel
            # (the change of each pixel's mass is allowed for in
            # calculate_vertical_advection)
            np.add.at(fields.flux, first, -mass_flow*carried)
            np.add.at(fields.flux, second, mass_flow*carried)
        else:
            # advective form, -v.grad(q): for each pixel, minus the sum over
            # its boundaries of (flow out through the boundary) * (q carried
            # across it - q in the pixel), over the pixel's area. With order 1,
            # only air flowing in changes the value in a pixel, by bringing
            # the neighbour's value.
            np.add.at(fields.flux, first, -outflow*(carried - prop[first]))
            np.add.at(fields.flux, second, outflow*(carried - prop[second]))

    # outflow is positive divergence
    fields.horiz_div[:] = 0.0
    np.add.at(fields.horiz_div, first, outflow)
    np.add.at(fields.horiz_div, second, -outflow)

    fields.mass_div[:] = 0.0
    np.add.at(fields.mass_div, first, mass_flow)
    np.add.at(fields.mass_div, second, -mass_flow)

    # scale total influx or outflux by pixel area
    fields.horiz_div /= atmosphere.pixel_area[:, None]
    fields.mass_div /= (atmosphere.pixel_area*pressure)[:, None]
    if conservative:
        fields.flux /= (atmosphere.pixel_area*pressure)[:, None]
        if not advect:
            # (not carried sideways: the value carried is each pixel's own)
            fields.flux[:] = -prop*fields.mass_div
    else:
        fields.flux /= atmosphere.pixel_area[:, None]


def calculate_vertical_advection(atmosphere, attr_name, conservative=False):
    '''add the vertical part of the advective tendency to flux (call after
    calculate_advection and dynamics.update_sigma_dot).

    conservative (with the 'trisk' scheme): in flux form, like the
    horizontal part, with the value carried through each interface
    reconstructed as in vertical_advection; then, from the change of each
    pixel's mass (as the continuity equation will make it), flux becomes the
    rate of change of the property itself. For air_temp, the heating
    calculated with the winds (fields.dynamics_heating: compression
    heating, and the heat from friction, the sponge and hyperviscosity; see
    dynamics.update_winds_trisk) is included. Heat (cp T x mass) is then
    conserved exactly by the transport, and a uniform value stays uniform.

    Otherwise (the 'rbf' scheme): -sigma_dot d(property)/dsigma. Air
    temperature is advected as potential temperature, which is conserved by
    rising/sinking air, so this also includes the cooling of rising air and
    warming of sinking air (sigma_dot/sigma in omega/p).'''
    fields = atmosphere.pixel_fields
    prop = getattr(fields, attr_name)
    if not conservative:
        if attr_name == 'air_temp':
            exner = atmosphere.levels**(SPEC_GAS_CONST/SPEC_HC_DRY_AIR)
            fields.flux += exner * vertical_advection(fields.air_temp/exner, fields.sigma_dot, atmosphere.interfaces)
        else:
            fields.flux += vertical_advection(prop, fields.sigma_dot, atmosphere.interfaces)
        return
    # the flow of air down through each interior interface, per unit surface
    # pressure (sigma_dot), times the value it carries; into the layer below,
    # out of the layer above
    carried = vertical_advection(prop, fields.sigma_dot, atmosphere.interfaces, return_interface_values=True)
    down = fields.sigma_dot[:, 1:-1]*carried
    thickness = atmosphere.layer_thickness
    fields.flux[:, :-1] += down/thickness[:-1]
    fields.flux[:, 1:] -= down/thickness[1:]
    # flux now holds d(ps q)/dt / ps; with ps changing at the rate
    # d(ln ps)/dt (the same for every layer), and stepped forward as the
    # continuity equation does (ps_new = ps (1 + dt d(ln ps)/dt)), the change
    # of q itself is (d(ps q)/dt / ps - q d(ln ps)/dt) / (1 + dt d(ln ps)/dt)
    growth = fields.dlogps_dt[:, None]
    fields.flux -= prop*growth
    if attr_name == 'air_temp':
        fields.flux += fields.dynamics_heating
    fields.flux /= 1 + atmosphere.dt*growth


def apply_advection(atmosphere, attr_name):
    # step the advected property forward using the tendency in flux
    getattr(atmosphere.pixel_fields, attr_name)[:] += atmosphere.dt * atmosphere.pixel_fields.flux
