'''Colormaps of the rendered views: orange-teal maps built in OKLCH, the paper's density map, and
the map of each view.

OKLab (Ottosson 2020) is a perceptual color space, and OKLCH its polar form (lightness L, chroma C,
hue h). The orange-teal maps have a neutral midpoint and a lightness that falls linearly with |t| on
both arms, so a value and its negative look equally strong.
'''
import matplotlib
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, ListedColormap

# OKLCH hues of the orange-teal maps (degrees)
HUE_ORANGE = 55.
HUE_TEAL = 195.

# Density colormap of the paper notebooks: fluid near 1 (blue), solids 1.25-1.5 (pink)
RHO_VALUES = (0.667, 1., 1.5, 3.)
RHO_COLORS = ('#fff2cc', '#D6E6FD', '#F5BAB7', '#E02A2A')

# Colormap of each view; --cmap view=name overrides one
VIEW_CMAPS = {
    'omega': 'orange-teal',
    'pressure': 'RdBu_r',
    'stress': 'magma',
    'speed': 'viridis',
    'density': 'density',
    'detF': 'RdBu_r',
}


def srgb_to_linear(c):
    ''' Convert sRGB values to linear light.

    Args:
        c: Array of sRGB values in [0, 1].

    Returns:
        Array of linear values of the same shape.
    '''
    c = np.asarray(c, float)
    return np.where(c <= 0.04045, c/12.92, ((c+0.055)/1.055)**2.4)


def linear_to_srgb(c):
    ''' Convert linear light to sRGB values, without clipping.

    Args:
        c: Array of linear values.

    Returns:
        Array of sRGB values of the same shape (outside [0, 1] for colors outside sRGB).
    '''
    c = np.asarray(c, float)
    return np.where(c <= 0.0031308, 12.92*c, 1.055*np.abs(c)**(1/2.4)*np.sign(c)-0.055)


def oklab_from_rgb(rgb):
    ''' Convert sRGB colors to OKLab.

    Args:
        rgb: (n, 3) array of sRGB values in [0, 1].

    Returns:
        (n, 3) array of OKLab (L, a, b).
    '''
    r, g, b = srgb_to_linear(rgb).T
    l = np.cbrt(0.4122214708*r+0.5363325363*g+0.0514459929*b)
    m = np.cbrt(0.2119034982*r+0.6806995451*g+0.1073969566*b)
    s = np.cbrt(0.0883024619*r+0.2817188376*g+0.6299787005*b)
    return np.stack([0.2104542553*l+0.7936177850*m-0.0040720468*s,
                     1.9779984951*l-2.4285922050*m+0.4505937099*s,
                     0.0259040371*l+0.7827717662*m-0.8086757660*s], axis=-1)


def rgb_from_oklch(L, C, h):
    ''' Convert OKLCH colors to sRGB, without clipping.

    Args:
        L: Array of lightness.
        C: Array of chroma.
        h: Array of hue in degrees.

    Returns:
        (n, 3) array of sRGB values (outside [0, 1] for colors outside sRGB).
    '''
    a, b = C*np.cos(np.radians(h)), C*np.sin(np.radians(h))
    l = (L+0.3963377774*a+0.2158037573*b)**3
    m = (L-0.1055613458*a-0.0638541728*b)**3
    s = (L-0.0894841775*a-1.2914855480*b)**3
    lin = np.stack([4.0767416621*l-3.3077115913*m+0.2309699292*s,
                    -1.2684380046*l+2.6097574011*m-0.3413193965*s,
                    -0.0041960863*l-0.7034186147*m+1.7076147010*s], axis=-1)
    return linear_to_srgb(lin)


def in_gamut_rgb(L, C, h):
    ''' Convert OKLCH colors to sRGB, reducing the chroma of each color outside sRGB by bisection
    until it fits; lightness and hue are kept.

    Args:
        L: Array of lightness.
        C: Array of chroma (or a scalar).
        h: Array of hue in degrees (or a scalar).

    Returns:
        (n, 3) array of sRGB values in [0, 1].
    '''
    L, C, h = (np.broadcast_to(np.asarray(x, float), np.shape(L)).copy() for x in (L, C, h))
    lo, hi = np.zeros_like(C), C.copy()
    rgb = rgb_from_oklch(L, C, h)
    ok = np.all((rgb >= -1e-6) & (rgb <= 1+1e-6), axis=-1)
    for _ in range(40):
        mid = 0.5*(lo+hi)
        r = rgb_from_oklch(L, mid, h)
        good = np.all((r >= -1e-6) & (r <= 1+1e-6), axis=-1)
        lo = np.where(good, mid, lo)
        hi = np.where(good, hi, mid)
    final = np.where(ok, C, lo)
    return np.clip(rgb_from_oklch(L, final, h), 0, 1)


def diverging_oklch(name, hue_neg, hue_pos, L_mid, L_end, C_neg, C_pos, n=256):
    ''' Build a diverging map with a neutral midpoint and lightness linear in |t| on each arm.

    Args:
        name: Colormap name.
        hue_neg: OKLCH hue of the negative arm.
        hue_pos: OKLCH hue of the positive arm.
        L_mid: Lightness at the midpoint.
        L_end: Lightness at both ends.
        C_neg: Chroma at the negative end (reduced where out of gamut).
        C_pos: Chroma at the positive end.
        n: Number of colors.

    Returns:
        A ListedColormap.
    '''
    t = np.linspace(-1., 1., n)
    a = np.abs(t)
    L = L_mid-(L_mid-L_end)*a
    C = np.where(t < 0, C_neg, C_pos)*np.sin(0.5*np.pi*a)**0.7
    h = np.where(t < 0, hue_neg, hue_pos)
    return ListedColormap(in_gamut_rgb(L, C, h), name=name)


def sequential_oklch(name, hue_start, hue_end, L_start, L_end, C_peak, n=256):
    ''' Build a sequential map from light to dark with its chroma peaking mid-ramp.

    Args:
        name: Colormap name.
        hue_start: Hue at the light end.
        hue_end: Hue at the dark end.
        L_start: Lightness at the light end.
        L_end: Lightness at the dark end.
        C_peak: Peak chroma.
        n: Number of colors.

    Returns:
        A ListedColormap.
    '''
    t = np.linspace(0., 1., n)
    L = L_start+(L_end-L_start)*t
    C = C_peak*np.sin(np.pi*np.clip(t*0.85+0.05, 0, 1))**0.8
    h = hue_start+(hue_end-hue_start)*t
    return ListedColormap(in_gamut_rgb(L, C, h), name=name)


def density_cmap():
    ''' Build the density colormap of the paper notebooks.

    Returns:
        A LinearSegmentedColormap through RHO_COLORS at RHO_VALUES, for vmin and vmax the first and
        last of RHO_VALUES.
    '''
    lo, hi = RHO_VALUES[0], RHO_VALUES[-1]
    return LinearSegmentedColormap.from_list(
        'density', [((v-lo)/(hi-lo), c) for v, c in zip(RHO_VALUES, RHO_COLORS)])


# Maps built here, by name
OKLCH_MAPS = {
    'orange-teal': diverging_oklch('orange-teal', HUE_TEAL, HUE_ORANGE, 0.97, 0.50, 0.11, 0.17),
    'orange-teal light': diverging_oklch('orange-teal light', HUE_TEAL, HUE_ORANGE, 0.97, 0.62, 0.12,
                                         0.18),
    'orange sequential': sequential_oklch('orange sequential', 75., 40., 0.97, 0.32, 0.17),
    'teal sequential': sequential_oklch('teal sequential', 190., 210., 0.97, 0.30, 0.11),
}


def get(name):
    ''' Look up a colormap by name.

    Args:
        name: A map of :data:`OKLCH_MAPS`, ``density``, a matplotlib name (``RdBu_r``), or a cmocean
            or Crameri name (``balance``, ``lajolla``, ``vik_r``).

    Returns:
        The Colormap.

    Raises:
        ValueError: No colormap has this name.
    '''
    if name in OKLCH_MAPS:
        return OKLCH_MAPS[name]
    if name == 'density':
        return density_cmap()
    if name in matplotlib.colormaps:
        return matplotlib.colormaps[name]
    import cmcrameri.cm
    import cmocean
    for module in (cmocean.cm, cmcrameri.cm):
        cmap = getattr(module, name, None)
        if isinstance(cmap, matplotlib.colors.Colormap):
            return cmap
    raise ValueError('no colormap named %r' % name)


def lookup_table(cmap):
    ''' The colors of a map in 256 bins, as the renderer indexes them.

    Args:
        cmap: A Colormap.

    Returns:
        (256, 3) uint8 array: row b is the color of values in bin b of [vmin, vmax], as matplotlib
        draws a 256-color map (``cmap(x, bytes=True)``, which truncates).
    '''
    return cmap((np.arange(256)+0.5)/256., bytes=True)[:, :3]


def lightness(cmap, n=256):
    ''' The OKLab lightness along a colormap.

    Args:
        cmap: A Colormap.
        n: Number of samples from 0 to 1.

    Returns:
        (n,) array of lightness.
    '''
    return oklab_from_rgb(cmap(np.linspace(0, 1, n))[:, :3])[:, 0]
