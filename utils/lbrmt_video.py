'''Video frames of one view: the frame layout, a fast frame renderer, ffmpeg segments, PNG frames and
paper stills.

A frame keeps the domain's proportions, its field's longer side is ``field_mm`` millimeters, and each
node covers whole pixels (or each pixel averages k x k nodes), at a resolution near 300 dpi. The
renderer draws the axes, colorbar and labels once and saves them; each frame restores that copy,
writes the colored field straight into the pixel buffer, and draws only the solids, spines and
title.
'''
import os
import subprocess
import tempfile
from dataclasses import dataclass

import numpy as np

MM_PER_INCH = 25.4
TARGET_DPI = 300.
# Margins around the field, colorbar gap and width, in mm
MARGINS_MM = {'left': 1.5, 'right': 13., 'bottom': 1.5, 'top': 4.5}
COLORBAR_GAP_MM, COLORBAR_WIDTH_MM = 1.5, 2.
# Solids: gray fill and black outline
SOLID_FILL = '#d4d4d4'
OUTLINE_WIDTH = 0.4


@dataclass(frozen=True)
class Layout:
    ''' Pixel layout of a frame.

    Attributes:
        s: Pixels per node along each axis (1 when nodes are averaged).
        k: Nodes per pixel along each axis (1 when nodes are repeated).
        dpi: Resolution, which sets the physical size of fonts and lines.
        W: Frame width in pixels (even).
        H: Frame height in pixels (even).
        x0: Left edge of the field in pixels.
        y0: Bottom edge of the field in pixels, from the bottom of the frame.
        w: Field width in pixels.
        h: Field height in pixels.
        cbar: Colorbar box (left, bottom, width, height) in pixels.
    '''
    s: int
    k: int
    dpi: float
    W: int
    H: int
    x0: int
    y0: int
    w: int
    h: int
    cbar: tuple

    @property
    def top(self):
        ''' Top row of the field in the pixel buffer (rows counted from the top). '''
        return self.H-self.y0-self.h


def layout(nx, ny, field_mm):
    ''' Lay out a frame: whole pixels per node, a resolution near 300 dpi.

    Args:
        nx: Grid points in x.
        ny: Grid points in y.
        field_mm: Length of the field's longer side in mm.

    Returns:
        The :class:`Layout`. With n = max(nx, ny) and r = field_mm/25.4*300/n pixels per node at
        300 dpi: each node is an s x s block with s = round(r) if r >= 1, otherwise each pixel
        averages k x k nodes with k = round(1/r); the dpi then makes the longer side field_mm long.
    '''
    n = max(nx, ny)
    r = field_mm/MM_PER_INCH*TARGET_DPI/n
    s, k = (int(round(r)), 1) if r >= 1. else (1, int(round(1./r)))
    w, h = -(-nx//k)*s, -(-ny//k)*s
    dpi = max(w, h)/(field_mm/MM_PER_INCH)

    def px(mm):
        ''' Millimeters to whole pixels at this dpi. '''
        return int(round(mm/MM_PER_INCH*dpi))
    x0, y0 = px(MARGINS_MM['left']), px(MARGINS_MM['bottom'])
    W, H = x0+w+px(MARGINS_MM['right']), y0+h+px(MARGINS_MM['top'])
    # yuv420p needs even sizes
    W, H = W+W % 2, H+H % 2
    cbar = (x0+w+px(COLORBAR_GAP_MM), y0, px(COLORBAR_WIDTH_MM), h)
    return Layout(s=s, k=k, dpi=dpi, W=W, H=H, x0=x0, y0=y0, w=w, h=h, cbar=cbar)


def colorbar_extend(view):
    ''' The colorbar ends that show clipped values.

    Args:
        view: The :class:`lbrmt_fields.View`.

    Returns:
        ``max`` for a view from 0 up, ``both`` otherwise.
    '''
    return 'max' if view.scale == 'positive' else 'both'


def build_figure(run, lay, view, cmap, vmin, vmax, animated):
    ''' The figure of a frame: the field axes at exact pixel positions and the colorbar.

    The figure has its own Agg canvas, outside pyplot. The caller sets the style first
    (``nature_style.use_nature_style()``).

    Args:
        run: The :class:`lbrmt_io.Run`.
        lay: The :class:`Layout`.
        view: The :class:`lbrmt_fields.View`.
        cmap: The Colormap.
        vmin: Value at the bottom of the colormap.
        vmax: Value at the top of the colormap.
        animated: Mark the spines as animated (left out of the saved background).

    Returns:
        Tuple ``(fig, ax)``.
    '''
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    from matplotlib.figure import Figure
    import lbrmt_colormaps as colormaps
    W, H, dpi = lay.W, lay.H, lay.dpi
    # A thousandth of a pixel more, so the canvas does not round down to W-1 or H-1
    fig = Figure(figsize=((W+1e-3)/dpi, (H+1e-3)/dpi), dpi=dpi, facecolor='white')
    # Agg whatever pyplot's backend (macosx would double the pixels)
    FigureCanvasAgg(fig)
    ax = fig.add_axes([lay.x0/W, lay.y0/H, lay.w/W, lay.h/H])
    ax.set_xlim(0, run.nx)
    ax.set_ylim(0, run.ny)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.minorticks_off()
    ax.set_facecolor('white')
    for spine in ax.spines.values():
        spine.set_animated(animated)
    left, bottom, width, height = lay.cbar
    cax = fig.add_axes([left/W, bottom/H, width/W, height/H])
    mappable = ScalarMappable(cmap=cmap, norm=Normalize(vmin, vmax))
    cbar = fig.colorbar(mappable, cax=cax, extend=colorbar_extend(view))
    if view.name == 'density':
        cbar.set_ticks(colormaps.RHO_VALUES, labels=['%g' % v for v in colormaps.RHO_VALUES])
    elif view.name == 'detF':
        values = (0.5, 0.75, 1., 1.5, 2.)
        cbar.set_ticks(np.log(values), labels=['%g' % v for v in values])
    cax.minorticks_off()
    cbar.set_label(r'$\det F$' if view.name == 'detF' else view.label, labelpad=1)
    return fig, ax


def compound_path(lines):
    ''' One path through every line, each line a separate sub-path.

    Args:
        lines: List of (n, 2) arrays.

    Returns:
        A matplotlib Path.
    '''
    from matplotlib.path import Path
    vertices = np.concatenate(lines)
    codes = np.full(len(vertices), Path.LINETO, dtype=np.uint8)
    starts = np.cumsum([0]+[len(line) for line in lines[:-1]])
    codes[starts] = Path.MOVETO
    return Path(vertices, codes)


class FrameRenderer:
    ''' Renders the frames of one view, reusing one figure.

    The axes, colorbar and labels are drawn once and kept as the background; a frame restores it,
    writes the field into the Agg buffer through the colormap's 256-bin lookup table, and draws the
    solids, spines and title over it.

    Attributes:
        lay: The :class:`Layout`.
        view: The :class:`lbrmt_fields.View`.
        vmin: Value at the bottom of the colormap.
        vmax: Value at the top of the colormap.
    '''

    def __init__(self, run, lay, view, cmap, vmin, vmax):
        ''' Build the figure and save its background.

        The caller sets the style first (``nature_style.use_nature_style()``).

        Args:
            run: The :class:`lbrmt_io.Run`.
            lay: The :class:`Layout`.
            view: The :class:`lbrmt_fields.View`.
            cmap: The Colormap.
            vmin: Value at the bottom of the colormap.
            vmax: Value at the top of the colormap.

        Raises:
            RuntimeError: The canvas is not W x H pixels.
        '''
        from matplotlib.collections import LineCollection
        from matplotlib.patches import PathPatch
        from matplotlib.path import Path
        import lbrmt_colormaps as colormaps
        self.lay, self.view, self.vmin, self.vmax = lay, view, vmin, vmax
        self.lut = colormaps.lookup_table(cmap)
        self.fig, self.ax = build_figure(run, lay, view, cmap, vmin, vmax, animated=True)
        empty = Path(np.zeros((1, 2)))
        self.fill = self.ax.add_patch(PathPatch(empty, facecolor=SOLID_FILL, edgecolor='none',
                                                animated=True))
        self.mask = self.ax.add_patch(PathPatch(empty, facecolor='k', edgecolor='none',
                                                animated=True))
        self.outline = self.ax.add_collection(LineCollection([], colors='k', linewidths=OUTLINE_WIDTH,
                                                             animated=True))
        self.title = self.ax.set_title(' ', loc='left', pad=2, animated=True)
        self.fig.canvas.draw()
        self.background = self.fig.canvas.copy_from_bbox(self.fig.bbox)
        self.buffer = np.asarray(self.fig.canvas.buffer_rgba())
        if self.buffer.shape != (lay.H, lay.W, 4):
            raise RuntimeError('canvas is %s, expected %dx%d' % (self.buffer.shape, lay.H, lay.W))

    def node_rgb(self, values, valid=None):
        ''' Color a field, one color per node (per k x k block when nodes are averaged).

        Args:
            values: (ny, nx) array.
            valid: (ny, nx) mask of the nodes to color (white elsewhere); None for all.

        Returns:
            (rows, cols, 3) uint8 array, top row first.
        '''
        k = self.lay.k
        bad = ~np.isfinite(values)
        if valid is not None:
            bad |= ~valid
        if bad.any():
            values = np.where(bad, self.vmin, values)
        if k > 1:
            ny, nx = values.shape
            pad = ((0, -ny % k), (0, -nx % k))

            def block_mean(a):
                ''' Mean over k x k blocks, the last row and column padded by repetition. '''
                a = np.pad(a, pad, mode='edge')
                return a.reshape(a.shape[0]//k, k, a.shape[1]//k, k).mean(axis=(1, 3))
            values = block_mean(values)
            bad = block_mean(bad.astype(float)) > 0.5
        index = np.clip((values-self.vmin)*(256./(self.vmax-self.vmin)), 0, 255).astype(np.uint8)
        rgb = self.lut[index[::-1]]
        rgb[bad[::-1]] = 255
        return rgb

    def paste(self, rgb, rows, cols):
        ''' Write node colors into the field box of the buffer, each node as an s x s block.

        Args:
            rgb: (rows, cols, 3) uint8 node colors, top row first.
            rows: (first, last+1) node rows to write, top first.
            cols: (first, last+1) node columns to write.
        '''
        lay, s = self.lay, self.lay.s
        (r0, r1), (c0, c1) = rows, cols
        box = self.buffer[lay.top+r0*s:lay.top+r1*s, lay.x0+c0*s:lay.x0+c1*s, :3]
        # Splitting the axes keeps a view of the buffer (copy=False raises otherwise)
        blocks = np.reshape(box, (r1-r0, s, c1-c0, s, 3), copy=False)
        blocks[...] = rgb[r0:r1, None, c0:c1, None, :]

    def node_box(self, path, shape):
        ''' The node rows and columns covering a path, with one node of margin.

        Args:
            path: A Path in data (grid) coordinates.
            shape: (rows, cols) of the node colors.

        Returns:
            Tuple ``(rows, cols)`` of (first, last+1), rows counted from the top.
        '''
        k = self.lay.k
        ext = path.get_extents()
        nrows, ncols = shape
        c0 = max(int(np.floor(ext.x0/k))-1, 0)
        c1 = min(int(np.ceil(ext.x1/k))+1, ncols)
        r0 = max(nrows-int(np.ceil(ext.y1/k))-1, 0)
        r1 = min(nrows-int(np.floor(ext.y0/k))+1, nrows)
        return (r0, r1), (c0, c1)

    def outside(self, path, rows, cols):
        ''' How much of each pixel lies outside a path, from Agg's antialiased fill.

        Args:
            path: The solids' Path in data coordinates.
            rows: (first, last+1) node rows of the box to read, top first.
            cols: (first, last+1) node columns of the box to read.

        Returns:
            (rows*s, cols*s) uint8 array: 0 inside the path, 255 outside.
        '''
        lay, s = self.lay, self.lay.s
        self.mask.set_path(path)
        self.fig.canvas.restore_region(self.background)
        self.ax.draw_artist(self.mask)
        return self.buffer[lay.top+rows[0]*s:lay.top+rows[1]*s,
                           lay.x0+cols[0]*s:lay.x0+cols[1]*s, 0].copy()

    def render(self, values, lines, title, valid=None):
        ''' Draw one frame.

        Args:
            values: (ny, nx) field.
            lines: The solid outlines, from :func:`lbrmt_fields.outlines`.
            title: Title text.
            valid: (ny, nx) mask of the nodes to color; None for all.

        Returns:
            The (H, W, 4) uint8 RGBA buffer of the canvas (overwritten by the next frame).
        '''
        lay = self.lay
        path = compound_path(lines) if lines else None
        rgb = self.node_rgb(values, valid)
        everything = ((0, rgb.shape[0]), (0, rgb.shape[1]))
        if self.view.solids == 'clip':
            # The field only inside the solids, blended over the white background by coverage
            if path is not None:
                rows, cols = self.node_box(path, rgb.shape[:2])
                out = self.outside(path, rows, cols).astype(np.uint16)[..., None]
                self.fig.canvas.restore_region(self.background)
                self.paste(rgb, rows, cols)
                s = lay.s
                box = self.buffer[lay.top+rows[0]*s:lay.top+rows[1]*s,
                                  lay.x0+cols[0]*s:lay.x0+cols[1]*s, :3]
                box[...] = (box*(255-out)+255*out+127)//255
            else:
                self.fig.canvas.restore_region(self.background)
        else:
            self.fig.canvas.restore_region(self.background)
            self.paste(rgb, *everything)
            if path is not None and self.view.solids == 'fill':
                self.fill.set_path(path)
                self.ax.draw_artist(self.fill)
        self.outline.set_segments(lines)
        self.ax.draw_artist(self.outline)
        for spine in self.ax.spines.values():
            self.ax.draw_artist(spine)
        self.title.set_text(title)
        self.ax.draw_artist(self.title)
        return self.buffer


def draw_still(run, lay, view, cmap, vmin, vmax, values, lines, title, valid=None,
               interpolation='none'):
    ''' Draw a frame as an ordinary matplotlib figure, for a PDF still (vector outlines, the field
    embedded at node resolution) or as a reference for the fast renderer.

    The caller sets the style first (``nature_style.use_nature_style()``).

    Args:
        run: The :class:`lbrmt_io.Run`.
        lay: The :class:`Layout`.
        view: The :class:`lbrmt_fields.View`.
        cmap: The Colormap.
        vmin: Value at the bottom of the colormap.
        vmax: Value at the top of the colormap.
        values: (ny, nx) field.
        lines: The solid outlines.
        title: Title text.
        valid: (ny, nx) mask of the nodes to color; None for all.
        interpolation: ``imshow`` interpolation: ``none`` embeds the nodes in a PDF, ``nearest``
            draws them as pixel blocks on Agg.

    Returns:
        The Figure.
    '''
    from matplotlib.collections import LineCollection
    from matplotlib.patches import PathPatch
    fig, ax = build_figure(run, lay, view, cmap, vmin, vmax, animated=False)
    bad = ~np.isfinite(values)
    if valid is not None:
        bad |= ~valid
    image = ax.imshow(np.ma.array(values, mask=bad), cmap=cmap, vmin=vmin, vmax=vmax, origin='lower',
                      extent=(0, run.nx, 0, run.ny), interpolation=interpolation, zorder=0)
    if lines:
        path = compound_path(lines)
        if view.solids == 'clip':
            image.set_clip_path(PathPatch(path, transform=ax.transData))
        elif view.solids == 'fill':
            ax.add_patch(PathPatch(path, facecolor=SOLID_FILL, edgecolor='none', zorder=1))
    elif view.solids == 'clip':
        image.set_visible(False)
    ax.add_collection(LineCollection(lines, colors='k', linewidths=OUTLINE_WIDTH, zorder=2))
    ax.set_title(title, loc='left', pad=2)
    return fig


class Segment:
    ''' An ffmpeg process encoding raw RGBA frames into one H.264 segment.

    Attributes:
        path: Path of the segment.
    '''

    def __init__(self, path, lay, fps, crf, preset, threads=2):
        ''' Start ffmpeg.

        Args:
            path: Output path (``.mp4``).
            lay: The :class:`Layout` (frame size).
            fps: Frames per second.
            crf: H.264 quality (lower is better and larger).
            preset: x264 preset.
            threads: Encoder threads.
        '''
        self.path = path
        self.log = tempfile.TemporaryFile()
        self.process = subprocess.Popen(
            ['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgba',
             '-s', '%dx%d' % (lay.W, lay.H), '-r', str(fps), '-i', '-',
             '-c:v', 'libx264', '-preset', preset, '-crf', str(crf), '-threads', str(threads),
             '-pix_fmt', 'yuv420p', path], stdin=subprocess.PIPE, stderr=self.log)

    def write(self, rgba):
        ''' Send one frame.

        Args:
            rgba: (H, W, 4) uint8 C-contiguous array.
        '''
        self.process.stdin.write(rgba)

    def close(self):
        ''' Finish the segment.

        Raises:
            RuntimeError: ffmpeg failed; the message holds its error output.
        '''
        self.process.stdin.close()
        code = self.process.wait()
        self.log.seek(0)
        message = self.log.read().decode(errors='replace')
        self.log.close()
        if code != 0:
            raise RuntimeError('ffmpeg failed on %s: %s' % (self.path, message))


def join_segments(paths, out):
    ''' Join H.264 segments into one video without re-encoding.

    Args:
        paths: Segment paths, in order.
        out: Output path (``.mp4``).

    Raises:
        subprocess.CalledProcessError: ffmpeg failed.
    '''
    listing = out+'.segments.txt'
    with open(listing, 'w') as f:
        for path in paths:
            f.write("file '%s'\n" % os.path.abspath(path))
    try:
        subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'concat', '-safe', '0', '-i', listing,
                        '-c', 'copy', '-movflags', '+faststart', out], check=True)
    finally:
        os.remove(listing)


def movie_command(view, run_name, fps, crf, preset):
    ''' The ffmpeg command that makes a view's video from its PNG frames, run inside ``frames/``.

    Args:
        view: View name (the PNGs are ``<view>_NNNN.png``).
        run_name: Run name (the video is ``../<run>_<view>.mp4``).
        fps: Frames per second.
        crf: H.264 quality.
        preset: x264 preset.

    Returns:
        List of the command's arguments.
    '''
    return ['ffmpeg', '-y', '-framerate', str(fps), '-pattern_type', 'glob', '-i', '%s_*.png' % view,
            '-c:v', 'libx264', '-preset', preset, '-crf', str(crf), '-pix_fmt', 'yuv420p',
            '-movflags', '+faststart', '../%s_%s.mp4' % (run_name, view)]


def save_png(rgba, path, dpi):
    ''' Save a frame as an RGB PNG.

    Args:
        rgba: (H, W, 4) uint8 array.
        path: Output path.
        dpi: Resolution stored in the file, so the image keeps its physical size.
    '''
    from PIL import Image
    Image.fromarray(np.ascontiguousarray(rgba[..., :3])).save(path, compress_level=3, dpi=(dpi, dpi))
