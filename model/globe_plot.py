'''A view of the planet as a globe: one of the map variables (see
claude_plotting.MAP_VARIABLES) in one layer, coloured, with the winds as
arrows. Click and drag the globe to turn it.

Drawing it is kept cheap by doing all the geometry in advance:
- once for each grid: the model's values are interpolated onto a regular
  1-degree latitude-longitude 'texture' (a sparse matrix, as for the map plot),
  and the winds onto ~600 evenly spread arrow positions;
- once each time the globe is turned: which point of the texture each
  screen pixel of the picture shows (simple trigonometry: there is nothing
  to search for, and the far side is never drawn, so nothing to sort);
- each redraw: one matrix multiplication and one look-up give the picture,
  and the same plot objects are given the new values (they are not rebuilt).

    globe = GlobeView(fig)
    globe.update(atmosphere, time, 'temperature', layer)    # each redraw
'''
import numpy as np
from matplotlib import colormaps
from matplotlib.colors import Normalize
from matplotlib.patches import Circle

import claude_constants as constants
from claude_plotting import (MAP_VARIABLES, SURFACE_VARIABLES, joined, layer_description, map_values,
                             overlay_picture, overlay_values, triangle_interpolation, unit_vectors_on)

# width and height of the picture of the globe, in screen pixels, and
# (coarser, to keep up with the mouse) while it is being dragged
IMAGE_SIZE = 400
DRAG_IMAGE_SIZE = 200
# spacing of the texture the values are interpolated onto (degrees)
TEXTURE_SPACING = 1.0
# the number of wind arrows over the whole planet (about half are in view):
# ~8 degrees apart, like the map plot's
N_ARROWS = 600
# the longest arrow, as a fraction of the globe's radius
LONGEST_ARROW = 0.15
# lines of latitude and longitude drawn every this many degrees
GRATICULE_SPACING = 30


def grid_interpolation(atmosphere):
    '''sparse matrices interpolating from the grid onto the texture (pixel
    values) and onto the arrow positions (boundary winds), and the arrow
    positions themselves. Worked out once for each grid.'''
    if getattr(atmosphere, 'globe_interpolation', None) is None:
        longitudes = np.radians(np.arange(-180, 180 + TEXTURE_SPACING / 2, TEXTURE_SPACING))
        latitudes = np.radians(np.arange(-90, 90 + TEXTURE_SPACING / 2, TEXTURE_SPACING))
        lon_grid, lat_grid = np.meshgrid(longitudes, latitudes)
        # arrows evenly spread over the sphere (a Fibonacci spiral, like the grid)
        height = 1 - 2*(np.arange(N_ARROWS) + 0.5)/N_ARROWS
        arrow_points = unit_vectors_on(np.pi*(3 - np.sqrt(5))*np.arange(N_ARROWS), np.arcsin(height))
        atmosphere.globe_interpolation = (
            triangle_interpolation(np.array(atmosphere.cartesian_coords), unit_vectors_on(lon_grid, lat_grid).reshape(-1, 3)),
            triangle_interpolation(np.array(atmosphere.cartesian_coords_boundaries), arrow_points),
            arrow_points, (len(latitudes), len(longitudes)))
    return atmosphere.globe_interpolation


class GlobeView:
    def __init__(self, fig, view_lon=0.0, view_lat=20.0):
        self.fig = fig
        # the longitude and latitude (degrees) at the centre of the view
        self.view_lon, self.view_lat = view_lon, view_lat
        # the globe in the middle of the figure (leaving room for the title),
        # with its colour bar just to its right
        self.ax = fig.add_axes((0.05, 0.02, 0.9, 0.88))
        self.ax.set_aspect('equal')
        self.ax.set_xlim(-1.02, 1.02)
        self.ax.set_ylim(-1.02, 1.02)
        self.ax.axis('off')

        # the picture: values on the visible hemisphere (NaN, drawn
        # transparent, outside the disc)
        self.image = self.ax.imshow(np.full((2, 2), np.nan), extent=(-1, 1, -1, 1),
                                    origin='lower', interpolation='nearest')
        self.colour_bar = fig.colorbar(self.image, cax=self.ax.inset_axes((1.04, 0.1, 0.03, 0.8)))
        # the overlays (clouds, rain: see claude_plotting.overlay_picture), over the colours
        self.overlay_image = self.ax.imshow(np.zeros((2, 2, 4)), extent=(-1, 1, -1, 1), origin='lower',
                                            interpolation='nearest', zorder=1.5)
        self.overlay_values = {}
        self.ax.add_patch(Circle((0, 0), 1, fill=False, linewidth=1, color='black'))
        n_lines = 360 // GRATICULE_SPACING + 180 // GRATICULE_SPACING - 1
        self.graticule = [self.ax.plot([], [], color='white', linewidth=0.5, alpha=0.6)[0] for _ in range(n_lines)]
        # the outline of the terrain (see set_outline)
        self.outline_line = self.ax.plot([], [], color='black', linewidth=0.6, alpha=0.8, zorder=2)[0]
        self.outline_points = None
        # points to mark (see set_points), e.g. the pixel centres
        self.marks = self.ax.plot([], [], linestyle='none', marker='.', markersize=2, color='red', zorder=4)[0]
        self.mark_points = None
        self.arrows = None
        self.values = None

        self.screens = {}
        self.use_screen(IMAGE_SIZE)

        # click and drag to turn the globe
        self.drag_from = None
        canvas = fig.canvas
        self.connections = [canvas.mpl_connect('button_press_event', self.on_press),
                            canvas.mpl_connect('motion_notify_event', self.on_drag),
                            canvas.mpl_connect('button_release_event', self.on_release)]
        self.turn()

    # ---- the geometry: once each time the globe is turned ----

    def use_screen(self, size):
        '''draw the picture size x size screen pixels from now on'''
        if size not in self.screens:
            # the screen pixels inside the disc, and how far each is to the
            # right of, above and towards the viewer from the centre (radius 1)
            x, y = np.meshgrid(np.linspace(-1, 1, size), np.linspace(-1, 1, size))
            inside = x**2 + y**2 < 1
            x, y = x[inside], y[inside]
            self.screens[size] = (inside, (x, y, np.sqrt(1 - x**2 - y**2)), np.full((size, size), np.nan))
        self.inside, self.screen, self.picture = self.screens[size]

    def turn(self):
        '''work out what each screen pixel and arrow shows, for the current view'''
        lon, lat = np.radians(self.view_lon), np.radians(self.view_lat)
        # three directions: towards the viewer (the centre of the view), and
        # the screen's right (east at the centre) and up (north at the centre)
        self.toward = unit_vectors_on(lon, lat)
        self.right = np.array([-np.sin(lon), np.cos(lon), 0.0])
        self.up = np.cross(self.toward, self.right)

        # each screen pixel of the disc is a point on the sphere: x right + y up + z toward
        x, y, z = self.screen
        points = np.outer(x, self.right) + np.outer(y, self.up) + np.outer(z, self.toward)
        # its longitude and latitude, as (fractional) positions on the texture,
        # for bilinear interpolation between the four nearest texture points
        point_lon = np.degrees(np.arctan2(points[:, 1], points[:, 0])) + 180
        point_lat = np.degrees(np.arcsin(np.clip(points[:, 2], -1, 1))) + 90
        i, j = point_lat / TEXTURE_SPACING, point_lon / TEXTURE_SPACING
        rows = np.minimum(i.astype(int), int(round(180 / TEXTURE_SPACING)) - 1)
        columns = np.minimum(j.astype(int), int(round(360 / TEXTURE_SPACING)) - 1)
        # the four texture points around each screen pixel (as positions in
        # the flattened texture), and their weights
        width = int(round(360 / TEXTURE_SPACING)) + 1
        corner = rows*width + columns
        self.corners = np.stack([corner, corner + 1, corner + width, corner + width + 1])
        wr, wc = i - rows, j - columns
        self.corner_weights = np.stack([(1 - wr)*(1 - wc), (1 - wr)*wc, wr*(1 - wc), wr*wc])

        self.draw_graticule()
        self.draw_outline()
        self.draw_marks()
        if self.values is not None:
            self.redraw()

    def draw_graticule(self):
        '''lines of latitude and longitude, on the visible side only'''
        lines = [(np.radians(np.full(181, lon)), np.radians(np.linspace(-90, 90, 181)))
                 for lon in range(-180, 180, GRATICULE_SPACING)]
        lines += [(np.radians(np.linspace(-180, 180, 361)), np.radians(np.full(361, lat)))
                  for lat in range(-90 + GRATICULE_SPACING, 90, GRATICULE_SPACING)]
        for line, (lon, lat) in zip(self.graticule, lines):
            points = unit_vectors_on(lon, lat)
            hidden = points @ self.toward < 0
            line.set_data(np.where(hidden, np.nan, points @ self.right), np.where(hidden, np.nan, points @ self.up))

    def set_outline(self, outline):
        '''show outline (terrain.outline: lines of (longitude, latitude),
        degrees), or nothing if it is None'''
        if outline:
            line = np.radians(joined(outline))
            self.outline_points = unit_vectors_on(line[:, 0], line[:, 1])
        else:
            self.outline_points = None
        self.draw_outline()

    def set_view(self, view_lon, view_lat):
        '''turn the globe to look straight at (view_lon, view_lat), degrees. At
        the north pole (90), longitude view_lon is at the bottom and east to
        the right; at the south pole (-90), view_lon is at the top'''
        self.view_lon, self.view_lat = float(view_lon), float(view_lat)
        self.turn()

    def set_points(self, points):
        '''mark points ((longitude, latitude) in degrees, e.g. the pixel
        centres) as red dots, or none if points is None'''
        if points is None:
            self.mark_points = None
        else:
            points = np.radians(np.asarray(points))
            self.mark_points = unit_vectors_on(points[:, 0], points[:, 1])
        self.draw_marks()

    def draw_marks(self):
        '''the marked points, on the visible side only'''
        if getattr(self, 'marks', None) is None:
            return
        if self.mark_points is None:
            self.marks.set_data([], [])
            return
        visible = self.mark_points @ self.toward > 0
        self.marks.set_data((self.mark_points @ self.right)[visible], (self.mark_points @ self.up)[visible])

    def draw_outline(self):
        '''the outline, on the visible side only'''
        if getattr(self, 'outline_line', None) is None:
            return
        if self.outline_points is None:
            self.outline_line.set_data([], [])
            return
        points = self.outline_points
        hidden = ~(points @ self.toward >= 0)            # (and the gaps between lines)
        self.outline_line.set_data(np.where(hidden, np.nan, points @ self.right),
                                   np.where(hidden, np.nan, points @ self.up))

    # ---- each redraw ----

    def update(self, atmosphere, time, variable, layer, overlays=()):
        '''show the atmosphere's current values of variable in layer (from 0 at
        the ground; surface pressure is shown with the winds in the lowest
        layer), with overlays (see claude_plotting.OVERLAYS) over them'''
        if variable in SURFACE_VARIABLES:
            layer = 0
        to_texture, to_arrows, self.arrow_points, shape = grid_interpolation(atmosphere)
        self.values = (to_texture @ map_values(atmosphere, variable, layer)).reshape(shape)
        self.overlay_values = {name: (to_texture @ values).reshape(shape)
                               for name, values in overlay_values(atmosphere, overlays).items()}
        ops = atmosphere.ops
        wind = (atmosphere.boundary_fields.wind_u[:, layer, None]*ops.boundary_east
                + atmosphere.boundary_fields.wind_v[:, layer, None]*ops.boundary_south)
        self.arrow_winds = to_arrows @ wind

        label, colours = MAP_VARIABLES[variable]
        self.image.set_cmap(colormaps[colours])
        self.colour_bar.set_label(label, rotation=270, labelpad=15)
        where = 'winds in the lowest layer' if variable in SURFACE_VARIABLES else layer_description(atmosphere, layer)
        self.title = f'{variable.capitalize()}, {where}.  TIME: {time / constants.DAY:.2f} days'
        self.diverging = colours == 'RdBu_r'
        self.redraw()

    def redraw(self):
        '''the picture and the arrows, from the values and the current view'''
        # bilinear interpolation on the texture
        v = self.values
        self.picture[:] = np.nan
        self.picture[self.inside] = (v.ravel()[self.corners]*self.corner_weights).sum(axis=0)
        self.image.set_data(self.picture)
        # the overlays, interpolated in the same way
        if self.overlay_values:
            seen = {name: (values.ravel()[self.corners]*self.corner_weights).sum(axis=0)
                    for name, values in self.overlay_values.items()}
            overlay = np.zeros(self.picture.shape + (4,))
            overlay[self.inside] = overlay_picture(seen)
            self.overlay_image.set_data(overlay)
        else:
            self.overlay_image.set_data(np.zeros((2, 2, 4)))
        # colours over the range of the whole planet, so they don't change as it turns
        if self.diverging:
            largest = max(np.abs(v).max(), 1e-6)
            self.image.set_norm(Normalize(-largest, largest))
        else:
            self.image.set_norm(Normalize(v.min(), v.max()))

        # the arrows on the visible side (not too near the edge, where they
        # would be seen side-on), as seen on the screen
        visible = self.arrow_points @ self.toward > 0.1
        positions = np.stack([self.arrow_points @ self.right, self.arrow_points @ self.up], axis=1)
        screen_u, screen_v = self.arrow_winds @ self.right, self.arrow_winds @ self.up
        speed = np.sqrt((self.arrow_winds**2).sum(axis=1))
        longest = max(speed[visible].max() if visible.any() else 0, 1e-6)
        screen_u = np.ma.masked_where(~visible, screen_u)
        screen_v = np.ma.masked_where(~visible, screen_v)
        if self.arrows is None:
            self.arrows = self.ax.quiver(positions[:, 0], positions[:, 1], screen_u, screen_v,
                                         angles='xy', scale_units='xy', width=0.0025, zorder=3)
        else:
            self.arrows.set_offsets(positions)
            self.arrows.set_UVC(screen_u, screen_v)
        self.arrows.scale = longest / LONGEST_ARROW
        self.ax.set_title(f'{self.title}\nlongest arrow: {longest:.3g} m/s   (drag the globe to turn it)', fontsize=10)

    # ---- turning the globe with the mouse ----

    # Redrawing the whole window takes ~0.1 s, so while the globe is being
    # dragged only the globe itself is redrawn ('blitting'): a picture of the
    # rest of the window is kept, and the globe's picture, arrows and lines
    # are drawn over it, more coarsely, each time the mouse moves. When the
    # mouse is let go, the whole window is drawn again in full.

    @property
    def dragging(self):
        return self.drag_from is not None

    def on_press(self, event):
        # (not while the toolbar's pan or zoom is switched on)
        toolbar = getattr(self.fig.canvas, 'toolbar', None)
        if event.inaxes is not self.ax or event.button != 1 or (toolbar and toolbar.mode) or self.values is None:
            return
        self.drag_from = (event.xdata, event.ydata, self.view_lon, self.view_lat)
        # (matplotlib would otherwise redraw the whole window after every change)
        self.stale_callback, self.fig.stale_callback = self.fig.stale_callback, None
        self.moving = [self.image, self.overlay_image, self.arrows, self.outline_line, self.marks] + self.graticule
        for artist in self.moving:
            artist.set_animated(True)       # left out of a normal draw
        canvas = self.fig.canvas
        canvas.draw()
        self.background = canvas.copy_from_bbox(self.ax.bbox)
        self.use_screen(DRAG_IMAGE_SIZE)
        self.turn()
        self.draw_globe_only()

    def on_drag(self, event):
        if not self.dragging or event.inaxes is not self.ax or event.xdata is None:
            return
        x0, y0, lon0, lat0 = self.drag_from
        # the surface follows the mouse: moving the mouse by the globe's
        # radius turns it by ~1 radian
        self.view_lon = (lon0 - np.degrees(event.xdata - x0) + 180) % 360 - 180
        self.view_lat = float(np.clip(lat0 - np.degrees(event.ydata - y0), -90, 90))
        self.turn()
        self.draw_globe_only()

    def draw_globe_only(self):
        canvas = self.fig.canvas
        canvas.restore_region(self.background)
        for artist in self.moving:
            self.ax.draw_artist(artist)
        canvas.blit(self.ax.bbox)

    def on_release(self, event):
        if not self.dragging:
            return
        self.drag_from = None
        for artist in self.moving:
            artist.set_animated(False)
        self.fig.stale_callback = self.stale_callback
        self.use_screen(IMAGE_SIZE)
        self.turn()
        self.fig.canvas.draw_idle()

    def disconnect(self):
        '''stop listening to the mouse (call before the figure is cleared)'''
        for connection in self.connections:
            self.fig.canvas.mpl_disconnect(connection)
