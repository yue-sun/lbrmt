'''Fields of the rendered views, computed from one frame: vorticity, pressure, solid stress, speed,
density and det F, and the solid outlines.

Each view lists the frame arrays it needs, so a renderer reads only those. Node (i, j) is at
(i+1/2, j+1/2) in grid units.
'''
from dataclasses import dataclass

import numpy as np

import lbrmt_io as io

# Lattice speed of sound squared
CS2 = 1./3.
# Nodes with a summed solid fraction above this are colored in the solid views
SOLID_MIN = 0.05
# Ref_map arrays every view needs for the solid fraction and the outlines
OUTLINE_ENTRIES = ('id', 'i', 'j', 'phi')


@dataclass(frozen=True)
class View:
    ''' What a view shows and how its colors are scaled.

    Attributes:
        name: View name, as on the command line.
        fields: Frame fields the view needs.
        entries: Ref_map arrays the view needs.
        label: Colorbar label.
        scale: ``symmetric`` (±limit), ``positive`` (0 to limit) or ``fixed`` (``fixed_limits``).
        sample: Nodes the limit is taken over: ``fluid`` (Λ < 1/2) or ``solid`` (where the field is
            defined).
        solids: How the solids are drawn: ``fill`` (gray), ``clip`` (the field only inside the
            outline) or ``outline`` (the outline only).
        fixed_limits: (vmin, vmax) of a ``fixed`` view.
    '''
    name: str
    fields: tuple
    entries: tuple
    label: str
    scale: str
    sample: str
    solids: str
    fixed_limits: tuple = None


VIEWS = {
    'omega': View('omega', ('ux', 'uy'), OUTLINE_ENTRIES, r'$\omega$ (1/s)', 'symmetric', 'fluid',
                  'fill'),
    'stress': View('stress', ('ss',), OUTLINE_ENTRIES, r'$\sigma_{\rm vM}/G$', 'positive', 'solid',
                   'clip'),
    'pressure': View('pressure', ('rho',), OUTLINE_ENTRIES, r'$p-\bar p$ (LB)', 'symmetric',
                     'fluid', 'fill'),
    'speed': View('speed', ('ux', 'uy'), OUTLINE_ENTRIES, r'$|\mathbf{u}|$ (LB)', 'positive',
                  'fluid', 'fill'),
    'density': View('density', ('rho',), OUTLINE_ENTRIES, r'$\rho$', 'fixed', 'fluid', 'outline',
                    (0.667, 3.)),
    'detF': View('detF', (), OUTLINE_ENTRIES+('cc', 'detF'), r'$\log\,\det F$', 'fixed', 'solid',
                 'clip', (-np.log(2.), np.log(2.))),
}

# Arrays the diagnostics need (lbrmt_diagnostics.frame_diagnostics)
DIAGNOSTIC_FIELDS = ('rho', 'ux', 'uy')
DIAGNOSTIC_ENTRIES = ('id', 'i', 'j', 'phi', 'cc', 'detF')


def needed_arrays(views, diagnostics=True):
    ''' The frame arrays a set of views (and the diagnostics) need.

    Args:
        views: Names of views.
        diagnostics: Include the arrays of the diagnostics.

    Returns:
        Tuple ``(fields, entries)`` of names, in the frame file's order.
    '''
    fields, entries = set(), set()
    for name in views:
        fields.update(VIEWS[name].fields)
        entries.update(VIEWS[name].entries)
    if diagnostics:
        fields.update(DIAGNOSTIC_FIELDS)
        entries.update(DIAGNOSTIC_ENTRIES)
    return (tuple(n for n in ('rho', 'ux', 'uy', 'Fx', 'Fy', 'ss') if n in fields),
            tuple(n for n in io.MMAP_COLUMNS if n in entries))


def shear_modulus_lb(run):
    ''' The shear modulus in LB units, as the drivers set it.

    Args:
        run: The :class:`lbrmt_io.Run`.

    Returns:
        G_dim (dt/dx)^2 with dx = Cx/ny (``convert_G`` with C_G = C_rho dx^2/dt^2 and
        G_ph = G_dim C_rho).
    '''
    dx = float(run.params.get('Cx', 1.))/run.ny
    return float(run.params.get('G_dim', 1.))*(run.dt/dx)**2


def vorticity(run, frame):
    ''' The vorticity, by central differences (one-sided at the edges).

    Args:
        run: The :class:`lbrmt_io.Run`.
        frame: Fields with ``ux`` and ``uy``.

    Returns:
        (ny, nx) array of d(uy)/dx - d(ux)/dy in 1/s.
    '''
    return (np.gradient(frame['uy'], axis=1)-np.gradient(frame['ux'], axis=0))/run.dt


def pressure(run, frame, total):
    ''' The pressure c_s^2 (rho - drho) minus its mean over the fluid nodes.

    drho is rebuilt as ``target_density()`` builds it, from the summed solid fraction and the run's
    solid density.

    Args:
        run: The :class:`lbrmt_io.Run`.
        frame: Fields with ``rho``.
        total: (ny, nx) summed solid fraction.

    Returns:
        (ny, nx) array of the pressure in LB units.
    '''
    rho_f = float(run.params.get('rho_f', 1.))
    rho_s = float(run.params.get('rho_s', 1.))
    sum_rho_s = total*rho_s
    # Where solids overlap there is no fluid, and the target is the mean solid density
    rho_t = np.where(total > 1., sum_rho_s/np.maximum(total, 1e-300), sum_rho_s+(1.-total)*rho_f)
    drho = np.where(total > 0., rho_t-rho_f, 0.)
    p = CS2*(frame['rho']-drho)
    fluid = total < 0.5
    return p-p[fluid].mean() if fluid.any() else p


def stress_over_shear_modulus(run, frame, total):
    ''' The solid von Mises stress over the shear modulus.

    Args:
        run: The :class:`lbrmt_io.Run`.
        frame: Fields with ``ss`` (the solid-fraction-weighted sum of the von Mises stresses).
        total: (ny, nx) summed solid fraction.

    Returns:
        Tuple ``(values, valid)``: (ny, nx) array of ss/(Λ G), zero where Λ <= SOLID_MIN, and the
        mask of the nodes where it is defined.
    '''
    valid = total > SOLID_MIN
    values = np.where(valid, frame['ss']/np.maximum(total, 1e-300), 0.)/shear_modulus_lb(run)
    return values, valid


def log_detF(run, mm):
    ''' The log of det F at each node, the smallest of its solid entries (cc=0).

    Args:
        run: The :class:`lbrmt_io.Run`.
        mm: Ref_maps with ``i``, ``j``, ``cc`` and ``detF``.

    Returns:
        Tuple ``(values, valid)``: (ny, nx) array of log det F (log 1e-12 where det F <= 0, a fold),
        zero at nodes without a solid entry, and the mask of the nodes with one.
    '''
    solid = mm['cc'] == 0
    smallest = np.full(run.nx*run.ny, np.inf)
    np.minimum.at(smallest, mm['j'][solid]*run.nx+mm['i'][solid], mm['detF'][solid])
    smallest = smallest.reshape(run.ny, run.nx)
    valid = np.isfinite(smallest)
    values = np.where(valid, np.log(np.maximum(np.where(valid, smallest, 1.), 1e-12)), 0.)
    return values, valid


def view_field(view, run, frame, mm, total):
    ''' The field a view shows.

    Args:
        view: View name, a key of :data:`VIEWS`.
        run: The :class:`lbrmt_io.Run`.
        frame: Fields with the view's ``fields``.
        mm: Ref_maps with the view's ``entries``.
        total: (ny, nx) summed solid fraction.

    Returns:
        Tuple ``(values, valid)``: (ny, nx) array, and the mask of the nodes where it is defined
        (None if everywhere).
    '''
    if view == 'omega':
        return vorticity(run, frame), None
    if view == 'stress':
        return stress_over_shear_modulus(run, frame, total)
    if view == 'pressure':
        return pressure(run, frame, total), None
    if view == 'speed':
        return np.hypot(frame['ux'], frame['uy']), None
    if view == 'density':
        return frame['rho'], None
    if view == 'detF':
        return log_detF(run, mm)
    raise ValueError('unknown view %r' % view)


def outlines(run, mm):
    ''' The solid-fluid interfaces (phi = 0) of every object, traced on its own patch with contourpy.

    Each object's entries with phi < 2 epsilon are put on the bounding box of those entries; nodes
    without an entry get 4 epsilon (outside), so the contour closes inside the box.

    Args:
        run: The :class:`lbrmt_io.Run`.
        mm: Ref_maps with ``id``, ``i``, ``j`` and ``phi``.

    Returns:
        List of (n, 2) arrays of (x, y) in grid units, one per line; closed loops end on their first
        point.
    '''
    import contourpy
    keep = mm['phi'] < 2.*run.epsilon
    ids, ii, jj, phi = mm['id'][keep], mm['i'][keep], mm['j'][keep], mm['phi'][keep]
    order = np.argsort(ids, kind='stable')
    ids, ii, jj, phi = ids[order], ii[order], jj[order], phi[order]
    lines = []
    starts = np.flatnonzero(np.r_[True, ids[1:] != ids[:-1]]) if len(ids) else []
    for a, b in zip(starts, list(starts[1:])+[len(ids)]):
        i0, j0 = ii[a:b].min(), jj[a:b].min()
        shape = (jj[a:b].max()-j0+1, ii[a:b].max()-i0+1)
        if shape[0] < 2 or shape[1] < 2:
            continue
        z = np.full(shape, 4.*run.epsilon)
        z[jj[a:b]-j0, ii[a:b]-i0] = phi[a:b]
        generator = contourpy.contour_generator(i0+0.5+np.arange(shape[1]), j0+0.5+np.arange(shape[0]),
                                                z, line_type='Separate')
        lines.extend(generator.lines(0.))
    return lines
