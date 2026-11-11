'''Advection: the carrying of a property (e.g. air temperature, or a tracer)
by the wind, horizontally between pixels and vertically between layers.
Also calculates the flow of air (divergence and mass divergence) through
each pixel's boundaries, used by the continuity equation in dynamics.py.'''
import numpy as np
from scipy import sparse

# the flow of air between two pixels carries the surface pressure of the one
# it comes from (see upwind_pressure), which smooths the surface pressure the
# way an upwind scheme does. Between pixels whose ground differs by
# kilometres, their surface pressures differ by tens of percent, balanced by
# the ground; smoothing that moves air uphill, and over the steepest slopes
# (the Himalaya, ~3 km between neighbouring pixels at 1200 pixels) a mode
# grows from it, doubling every 1-2 days even in air at rest (see
# DYNAMICS_ASSESSMENT.md, section 16). True: carry the upwind pixel's surface
# pressure relative to the ground's own (reference_surface_pressure), times
# the mean of the two pixels' reference: the same on flat ground, but only
# departures from what the ground sets are smoothed. On by default since 28 Oct
# 2026: the climate improves (section 16); False gives the old scheme
UPWIND_RELATIVE_TO_TERRAIN = True
# 1: the upwind pixel's own value of that surface pressure (or ratio to the
# ground's); 2: its value extrapolated to the boundary with its gradient,
# limited to lie between the two pixels' values (as boundary_values does for
# the temperature): the same damping of the strongest winds' noise, but less
# smoothing of the surface pressure, i.e. of weather systems
UPWIND_PRESSURE_ORDER = 1


def boundary_pressure(atmosphere, pressure):
    '''the mean of a pixel value (e.g. the surface pressure; one row per
    pixel) over the two pixels of each boundary: the weights of the kinetic
    energy at each boundary, also used for the flow of
    air in the Coriolis term (see dynamics.update_winds)'''
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
    return 0.5*(pressure[first] + pressure[second])


def upwind_pressure(atmosphere, pressure, outflow):
    '''the surface pressure of the pixel the air comes from, for air flowing
    out of the first pixel at rate outflow (rows: boundaries): carried by the
    flow of air across each boundary in the continuity equation. The same
    value is used on both sides, so mass is conserved. (The mean of the two
    pixels made the model unstable in very strong winds, ~100 m/s:
    the upwind value damps that.)'''
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
    if UPWIND_RELATIVE_TO_TERRAIN:
        # (upwind in the surface pressure relative to the ground's own; see UPWIND_RELATIVE_TO_TERRAIN)
        # (the reference atmosphere of the pressure force's correction, at the
        # planet's present mean temperatures, if it has been worked out this
        # step; otherwise air at rest at the starting temperature)
        reference = getattr(atmosphere, 'reference_log_ps', None)
        if reference is not None and len(reference) == len(pressure):
            reference = np.exp(reference)
        else:
            from grid import reference_surface_pressure
            reference = reference_surface_pressure(atmosphere.pixel_fields.surface_height)
        ratio = pressure/reference
        return 0.5*(reference[first] + reference[second])[:, None] * _upwind(atmosphere, ratio, outflow)
    return _upwind(atmosphere, pressure, outflow)


def _upwind(atmosphere, value, outflow):
    '''the value (one per pixel) carried by air flowing out of each
    boundary's first pixel at rate outflow: the upwind pixel's own value, or
    (UPWIND_PRESSURE_ORDER 2) its limited estimate at the boundary'''
    if UPWIND_PRESSURE_ORDER == 2:
        from_first, from_second = boundary_values(atmosphere, value[:, None])
        return np.where(outflow < 0, from_second, from_first)
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
    return np.where(outflow < 0, value[second][:, None], value[first][:, None])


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


def outflow_sums(atmosphere):
    '''a sparse matrix (pixels x boundaries) that adds up what flows out of
    each pixel through its boundaries: S @ flow, for flow out of each
    boundary's first pixel into its second (one row per boundary), is the
    total flow out of each pixel. (The same as adding each boundary's flow to
    its first pixel and taking it from its second, with np.add.at, but
    several times faster.) Made once for each grid'''
    if getattr(atmosphere, 'outflow_matrix', None) is None:
        first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
        n = len(first)
        atmosphere.outflow_matrix = sparse.csr_matrix(
            (np.concatenate([np.ones(n), -np.ones(n)]), (np.concatenate([first, second]), np.tile(np.arange(n), 2))),
            shape=(len(atmosphere.pixels), n))
    return atmosphere.outflow_matrix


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


def calculate_advection(atmosphere, attr_name, advect=True, order=2):
    '''the flow of air through every boundary, giving each pixel's
    horizontal divergence and mass divergence in each layer (for the
    continuity equation), and the horizontal part of the transport of a
    property such as air_temp or tracer (see horizontal_transport), stored
    in flux. (Other properties, e.g. water vapour, can then be carried by the
    same flow of air with horizontal_transport.)

    The flow of air carries the surface pressure of the upwind pixel (see
    upwind_pressure).'''
    fields = atmosphere.pixel_fields
    pressure = np.exp(fields.surface_pressure)

    # flow out of the first pixel into the second through each boundary
    # (wind . direction, scaled by the boundary length), in every layer;
    # the flow out of the second pixel is minus this. (The direction is
    # expressed in each boundary's local east/south frame, so no special
    # treatment is needed near the poles)
    outflow = atmosphere.boundary_fields.wind_u*atmosphere.boundary_direction[:, 0:1] + \
        atmosphere.boundary_fields.wind_v*atmosphere.boundary_direction[:, 1:2]
    # (no air crosses the very short boundaries the TRiSK scheme leaves out:
    # see trisk.build_trisk)
    closed = getattr(atmosphere, 'closed_boundaries', None)
    if closed is not None:
        outflow[closed] = 0.0
    atmosphere.outflow = outflow

    # the flow of air (mass) across each boundary, carrying the surface
    # pressure of the upwind pixel (see upwind_pressure); the same value is
    # used on both sides, so mass is conserved
    atmosphere.mass_flow = outflow*upwind_pressure(atmosphere, pressure, outflow)

    # outflow is positive divergence
    sums = outflow_sums(atmosphere)
    fields.horiz_div[:] = sums @ outflow
    fields.mass_div[:] = sums @ atmosphere.mass_flow

    # scale total influx or outflux by pixel area
    fields.horiz_div /= atmosphere.pixel_area[:, None]
    fields.mass_div /= (atmosphere.pixel_area*pressure)[:, None]

    fields.flux[:] = horizontal_transport(atmosphere, getattr(fields, attr_name), advect, order)


def horizontal_transport(atmosphere, prop, advect=True, order=2):
    '''the horizontal part of the transport of a property (one row per
    pixel, one column per layer) by the flow of air found by
    calculate_advection, in 'flux form': each boundary carries (flow of air)
    x (value carried) out of one pixel and into the other, so that the
    property's total (e.g. the heat of the air, or its water) is conserved
    exactly, and with the same flow of air as the continuity equation, so
    that a uniform value stays uniform. Returns d(ps q)/dt / ps, per unit
    surface pressure of each pixel: its vertical part and the change of each
    pixel's mass follow in vertical_transport.

    order sets the value of the property carried across each boundary by
    the air, which comes from the upwind pixel (the one the air is coming
    from):
      1: that pixel's value (first-order upwind). Very robust, but it
         smears features out, as if there were extra diffusion.
      2: that pixel's value extrapolated to the boundary using its
         gradient, and limited (see boundary_values). Carrying a smooth
         blob once around the planet at 150 pixels (check_model.py, check
         7), 70% of its peak survives, against 16% with order 1.
    With advect False, nothing is carried sideways: the value carried is
    each pixel's own.'''
    fields = atmosphere.pixel_fields
    if not advect:
        return -prop*fields.mass_div
    pressure = np.exp(fields.surface_pressure)
    first, second = atmosphere.boundary_pixels[:, 0], atmosphere.boundary_pixels[:, 1]
    if order == 2:
        from_first, from_second = boundary_values(atmosphere, prop)
    else:
        from_first, from_second = prop[first], prop[second]
    carried = np.where(atmosphere.outflow > 0, from_first, from_second)
    flux = -(outflow_sums(atmosphere) @ (atmosphere.mass_flow*carried))
    flux /= (atmosphere.pixel_area*pressure)[:, None]
    return flux


def calculate_vertical_advection(atmosphere, attr_name):
    '''add the vertical part of the transport to flux, and turn it into the
    rate of change of the property (call after calculate_advection and
    dynamics.update_sigma_dot; see vertical_transport). For air_temp, the
    heating calculated with the winds (fields.dynamics_heating: compression
    heating, and the heat from friction, the sponge and hyperviscosity; see
    dynamics.update_winds) is included. Heat (cp T x mass) is then
    conserved exactly by the transport, and a uniform value stays uniform.'''
    fields = atmosphere.pixel_fields
    heating = fields.dynamics_heating if attr_name == 'air_temp' else None
    vertical_transport(atmosphere, getattr(fields, attr_name), fields.flux, heating)


def vertical_transport(atmosphere, prop, flux, heating=None):
    '''add the vertical part of the transport of a property to flux (from
    horizontal_transport), in flux form like the horizontal part, with the
    value carried through each interface reconstructed as in
    vertical_advection; then, from the change of each pixel's mass (as the
    continuity equation will make it), turn flux into the rate of change of
    the property itself (with heating, a rate of change of the property
    itself, added).'''
    fields = atmosphere.pixel_fields
    # the flow of air down through each interior interface, per unit surface
    # pressure (sigma_dot), times the value it carries; into the layer below,
    # out of the layer above
    carried = vertical_advection(prop, fields.sigma_dot, atmosphere.interfaces, return_interface_values=True)
    down = fields.sigma_dot[:, 1:-1]*carried
    thickness = atmosphere.layer_thickness
    flux[:, :-1] += down/thickness[:-1]
    flux[:, 1:] -= down/thickness[1:]
    # flux now holds d(ps q)/dt / ps; with ps changing at the rate
    # d(ln ps)/dt (the same for every layer), and stepped forward as the
    # continuity equation does (ps_new = ps (1 + dt d(ln ps)/dt)), the change
    # of q itself is (d(ps q)/dt / ps - q d(ln ps)/dt) / (1 + dt d(ln ps)/dt)
    growth = fields.dlogps_dt[:, None]
    flux -= prop*growth
    if heating is not None:
        flux += heating
    flux /= 1 + atmosphere.dt*growth


def apply_advection(atmosphere, attr_name):
    # step the advected property forward using the tendency in flux
    getattr(atmosphere.pixel_fields, attr_name)[:] += atmosphere.dt * atmosphere.pixel_fields.flux
