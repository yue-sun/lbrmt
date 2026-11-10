'''Diagnostics of one frame of an LBRMT run: solid centroids, velocities and deformation, fluid mass,
maximum speed and Mach number, and kinetic energy.

Every per-object quantity is weighted by the solid fraction of the object's ref_maps (the smoothed
Heaviside of phi), so the blur zone counts as in the solver. Node (i,j) is at (i+1/2, j+1/2).
'''
import numpy as np

from lbrmt_io import solid_fraction, total_solid_fraction

# Lattice speed of sound
CS = 1./np.sqrt(3.)

# Names of the per-object and per-frame diagnostics, in the order of the arrays they fill
OBJECT_KEYS = ('area', 'cx', 'cy', 'vx', 'vy', 'detF_min', 'detF_max', 'folds')
FRAME_KEYS = ('mass', 'speed_max', 'mach_max', 'ke_total', 'ke_solid', 'ke_fluid',
              'rho_min', 'rho_max')


def frame_diagnostics(run, frame, mm):
    ''' Compute the diagnostics of one frame.

    Args:
        run: The :class:`lbrmt_io.Run`.
        frame: The fields of the frame, from :func:`lbrmt_io.load_frame`.
        mm: The ref_maps of the frame, from :func:`lbrmt_io.load_mmap`.

    Returns:
        Dict with one float per key of FRAME_KEYS, and one (nobjs,) array per key of OBJECT_KEYS:
        area (sum of the solid fraction), centroid (cx, cy), velocity (vx, vy), smallest and largest
        det F of the solid entries (cc=0) and the number of solid entries with det F <= 0. Objects
        without solid fraction get NaN.
    '''
    nobjs = run.nobjs
    rho, ux, uy = frame['rho'], frame['ux'], frame['uy']
    lam = solid_fraction(mm['phi'], run.epsilon)
    ids, ii, jj = mm['id'], mm['i'], mm['j']
    out = {}

    # Per object: solid-fraction-weighted area, centroid and velocity
    area = np.bincount(ids, weights=lam, minlength=nobjs)
    with np.errstate(invalid='ignore', divide='ignore'):
        out['area'] = area
        out['cx'] = np.bincount(ids, weights=lam*(ii+0.5), minlength=nobjs)/area
        out['cy'] = np.bincount(ids, weights=lam*(jj+0.5), minlength=nobjs)/area
        out['vx'] = np.bincount(ids, weights=lam*ux[jj, ii], minlength=nobjs)/area
        out['vy'] = np.bincount(ids, weights=lam*uy[jj, ii], minlength=nobjs)/area
    for key in ('cx', 'cy', 'vx', 'vy'):
        out[key][area <= 0.] = np.nan

    # Per object: deformation of the solid entries
    solid = mm['cc'] == 0
    detF_min = np.full(nobjs, np.inf)
    detF_max = np.full(nobjs, -np.inf)
    np.minimum.at(detF_min, ids[solid], mm['detF'][solid])
    np.maximum.at(detF_max, ids[solid], mm['detF'][solid])
    detF_min[~np.isfinite(detF_min)] = np.nan
    detF_max[~np.isfinite(detF_max)] = np.nan
    out['detF_min'], out['detF_max'] = detF_min, detF_max
    out['folds'] = np.bincount(ids[solid], weights=(mm['detF'][solid] <= 0.).astype(float),
                               minlength=nobjs)

    # Domain: mass, speed, Mach number, kinetic energy split by the solid fraction (at most 1)
    speed2 = ux*ux+uy*uy
    lam_total = np.minimum(total_solid_fraction(run, mm), 1.)
    out['mass'] = rho.sum()
    out['speed_max'] = np.sqrt(speed2.max())
    out['mach_max'] = out['speed_max']/CS
    out['ke_total'] = 0.5*(rho*speed2).sum()
    out['ke_solid'] = 0.5*(rho*lam_total*speed2).sum()
    out['ke_fluid'] = out['ke_total']-out['ke_solid']
    out['rho_min'], out['rho_max'] = rho.min(), rho.max()
    return out
