'''Nature-format figure settings for the LBRMT plots.

scienceplots' ``['science', 'nature']`` style, rendered by matplotlib (no LaTeX) in Helvetica, with
7 pt labels and 5 pt ticks, 300 dpi, and figure sizes given in millimeters (Nature: one column
89 mm, two columns 183 mm).
'''
import matplotlib
import matplotlib.pyplot as plt
import scienceplots  # noqa: F401  (registers the 'science' and 'nature' styles)

MM_PER_INCH = 25.4
SINGLE_COLUMN_MM = 89.
DOUBLE_COLUMN_MM = 183.
LABEL_SIZE = 7
TICK_SIZE = 5


def use_nature_style():
    ''' Set matplotlib's global style to the Nature format used for all figures. '''
    plt.style.use(['science', 'nature'])
    matplotlib.rcParams.update({
        'figure.dpi': 300,
        'savefig.dpi': 300,
        'savefig.bbox': None,
        'text.usetex': False,
        'font.family': 'sans-serif',
        'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
        'mathtext.fontset': 'custom',
        'mathtext.rm': 'Helvetica',
        'mathtext.it': 'Helvetica:italic',
        'mathtext.bf': 'Helvetica:bold',
        'mathtext.sf': 'Helvetica',
        'mathtext.cal': 'Helvetica',
        'mathtext.tt': 'Helvetica',
        'font.size': LABEL_SIZE,
        'axes.labelsize': LABEL_SIZE,
        'axes.titlesize': LABEL_SIZE,
        'xtick.labelsize': TICK_SIZE,
        'ytick.labelsize': TICK_SIZE,
        'legend.fontsize': TICK_SIZE,
        'legend.title_fontsize': TICK_SIZE,
    })


def figsize_mm(width_mm, height_mm):
    ''' Convert a figure size in millimeters to matplotlib's inches.

    Args:
        width_mm: Figure width in millimeters.
        height_mm: Figure height in millimeters.

    Returns:
        Tuple ``(width, height)`` in inches.
    '''
    return width_mm/MM_PER_INCH, height_mm/MM_PER_INCH
