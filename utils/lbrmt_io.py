'''Read the output of an LBRMT run: its config, its frames and its reference map (mmap) frames.

A run writes one binary file per frame, ``<cfg>.out/fr_NNNN.bin`` (the fields and the ref_maps,
read by :func:`lbrmt_frame.read_frame`). Runs from before that format wrote ``<cfg>.out/fr_NNNN.txt``
(header ``0 0 0 0 0 fr nx ny``, then ``i j rho ux uy Fx Fy ss`` per node, row by row) and
``<cfg>.out/mmap/fr_NNNN.txt`` (header ``0 0 0 0 fr nx ny nobjs``, then ``id i j X Y phi cc detF``
per ref_map); they are read here with pandas, which is faster than :mod:`lbrmt_frame`'s text
reader. Frame f is written at step floor(f*niters/nout).
'''
import os
import re
from dataclasses import dataclass, field

import numpy as np

import lbrmt_frame

# Columns of a mmap frame
MMAP_COLUMNS = ('id', 'i', 'j', 'X', 'Y', 'phi', 'cc', 'detF')

# Columns of a mmap frame that hold integers
INT_COLUMNS = ('id', 'i', 'j', 'cc')


@dataclass(frozen=True)
class Run:
    ''' Paths and parameters of one simulation run.

    Attributes:
        name: Run name, the config file name without ``.cfg``.
        cfg: Path of the config file.
        outdir: Directory the solver writes, ``<cfg without .cfg>.out``.
        results: Directory for the rendered frames, video and diagnostics.
        nx: Number of grid points in x.
        ny: Number of grid points in y.
        niters: Number of LB steps of the run.
        nout: Number of output intervals; frames 0..nout.
        epsilon: Blur zone half-width.
        nobjs: Number of solids.
        dt: Physical time of one LB step.
        params: Every key of the config, as strings.
    '''
    name: str
    cfg: str
    outdir: str
    results: str
    nx: int
    ny: int
    niters: int
    nout: int
    epsilon: float
    nobjs: int
    dt: float
    params: dict = field(default_factory=dict)

    def step(self, fr):
        ''' The LB step at which a frame is written.

        Args:
            fr: Frame number.

        Returns:
            The step floor(fr*niters/nout).
        '''
        return fr*self.niters//self.nout

    def time(self, fr):
        ''' The physical time of a frame.

        Args:
            fr: Frame number.

        Returns:
            The step of the frame times the physical time of one step.
        '''
        return self.step(fr)*self.dt


def read_cfg(path):
    ''' Read the keys of a config file.

    Args:
        path: Path of the config file.

    Returns:
        Dict mapping each key to the text of its value (the first word after the key); comments
        (``#`` to the end of a line) and blank lines are skipped.
    '''
    params = {}
    with open(path) as f:
        for line in f:
            words = line.split('#', 1)[0].split()
            if len(words) >= 2:
                params[words[0]] = words[1]
    return params


def default_results_dir(cfg):
    ''' The results directory of a run: ``sims/results/<run>`` for a config under ``sims/``.

    A config inside a run's output folder, ``sims/<name>.out/<run>.cfg``, maps to
    ``sims/results/<name>/<run>``. A config elsewhere maps to ``results/<run>`` next to it.

    Args:
        cfg: Path of the config file.

    Returns:
        Path of the results directory.
    '''
    cfg = os.path.abspath(cfg)
    parts = cfg.split(os.sep)
    if 'sims' in parts:
        k = len(parts)-1-parts[::-1].index('sims')
        rel = [re.sub(r'\.out$', '', p) for p in parts[k+1:-1]]
        return os.path.join(os.sep.join(parts[:k+1]), 'results', *rel,
                            re.sub(r'\.cfg$', '', parts[-1]))
    return os.path.join(os.path.dirname(cfg), 'results', re.sub(r'\.cfg$', '', parts[-1]))


def load_run(cfg, results=None):
    ''' Describe a run from its config file.

    Args:
        cfg: Path of the config file.
        results: Results directory; :func:`default_results_dir` if None.

    Returns:
        The :class:`Run`.

    Raises:
        FileNotFoundError: If the config file does not exist.
        KeyError: If the config lacks nx, ny, niters, nout or epsilon.
    '''
    params = read_cfg(cfg)
    nx, ny = int(params['nx']), int(params['ny'])
    # Physical time of one step: dt = nu/nu_ph*dx^2, nu = (tau-1/2)/3, dx = Cx/ny (as the drivers)
    nu = (float(params.get('tau', 1.))-0.5)/3.
    dx = float(params.get('Cx', 1.))/ny
    dt = nu/float(params['nu_ph'])*dx*dx if 'nu_ph' in params else 1.
    name = re.sub(r'\.cfg$', '', os.path.basename(cfg))
    return Run(name=name, cfg=os.path.abspath(cfg),
               outdir=re.sub(r'\.cfg$', '', os.path.abspath(cfg))+'.out',
               results=os.path.abspath(results) if results else default_results_dir(cfg),
               nx=nx, ny=ny, niters=int(params['niters']), nout=int(params['nout']),
               epsilon=float(params['epsilon']), nobjs=int(params.get('nobjs', 0)), dt=dt,
               params=params)


def frame_numbers(run):
    ''' The frames of a run: those with a binary file, and those with both text files.

    Args:
        run: The :class:`Run`.

    Returns:
        Sorted list of frame numbers.
    '''
    def numbers(directory, ext):
        if not os.path.isdir(directory):
            return set()
        pattern = re.compile(r'^fr_(\d{4,})\.%s$' % ext)
        return {int(m.group(1)) for m in map(pattern.match, os.listdir(directory)) if m}
    text = numbers(run.outdir, 'txt') & numbers(os.path.join(run.outdir, 'mmap'), 'txt')
    return sorted(numbers(run.outdir, 'bin') | text)


def binary_path(run, fr):
    ''' The binary file of a frame, if the run wrote one.

    Args:
        run: The :class:`Run`.
        fr: Frame number.

    Returns:
        Path of ``fr_NNNN.bin``, or None if it does not exist.
    '''
    path = os.path.join(run.outdir, 'fr_%04d.bin' % fr)
    return path if os.path.exists(path) else None


def read_table(path):
    ''' Read the rows of an output file after its header line.

    pandas' C parser reads a 300x300 frame in about 5 ms, four times faster than np.loadtxt.

    Args:
        path: Path of the text file.

    Returns:
        2D float array, one row per line (shape (0, 0) for a file without rows).
    '''
    # Imported here: only text frames need it, and it takes 0.3 s
    import pandas as pd
    try:
        return pd.read_csv(path, sep=' ', header=None, skiprows=1, engine='c').to_numpy(float)
    except pd.errors.EmptyDataError:
        return np.zeros((0, 0))


def load_arrays(run, fr, field_names=lbrmt_frame.FIELDS, entry_names=MMAP_COLUMNS):
    ''' Load some fields and ref_map arrays of one frame, reading its file once.

    Args:
        run: The :class:`Run`.
        fr: Frame number.
        field_names: Fields to load, from ``rho``, ``ux``, ``uy``, ``Fx``, ``Fy``, ``ss``.
        entry_names: Ref_map arrays to load, from :data:`MMAP_COLUMNS`.

    Returns:
        Tuple ``(frame, mm)``: a dict of (ny, nx) float64 fields, and a dict of 1D ref_map arrays,
        one value per ref_map (``id``, ``i``, ``j``, ``cc`` int, the others float64).
    '''
    path = binary_path(run, fr)
    if path:
        data = lbrmt_frame.read_binary_frame(path, tuple(field_names)+tuple(entry_names))
        frame = {name: data[name].astype(float) for name in field_names}
        mm = {name: data[name].astype(int if name in INT_COLUMNS else float) for name in entry_names}
        return frame, mm
    frame, mm = {}, {}
    if field_names:
        data = read_table(os.path.join(run.outdir, 'fr_%04d.txt' % fr))
        frame = {name: data[:, col].reshape(run.ny, run.nx)
                 for col, name in enumerate(lbrmt_frame.FIELDS, start=2) if name in field_names}
    if entry_names:
        data = read_table(os.path.join(run.outdir, 'mmap', 'fr_%04d.txt' % fr))
        if data.size == 0:
            data = np.zeros((0, len(MMAP_COLUMNS)))
        mm = {name: data[:, col].astype(int) if name in INT_COLUMNS else data[:, col]
              for col, name in enumerate(MMAP_COLUMNS) if name in entry_names}
    return frame, mm


def load_frame(run, fr, names=lbrmt_frame.FIELDS):
    ''' Load the fluid fields of one frame.

    Args:
        run: The :class:`Run`.
        fr: Frame number.
        names: Fields to load (all six by default).

    Returns:
        Dict of (ny, nx) float64 arrays, from ``rho``, ``ux``, ``uy``, ``Fx``, ``Fy``, ``ss``.
    '''
    return load_arrays(run, fr, names, ())[0]


def load_mmap(run, fr, names=MMAP_COLUMNS):
    ''' Load the ref_maps of one frame.

    Args:
        run: The :class:`Run`.
        fr: Frame number.
        names: Ref_map arrays to load (all of :data:`MMAP_COLUMNS` by default).

    Returns:
        Dict of 1D arrays, one entry per ref_map: ``id``, ``i``, ``j``, ``cc`` (int) and ``X``,
        ``Y``, ``phi``, ``detF`` (float64), each only if asked for.
    '''
    return load_arrays(run, fr, (), names)[1]


def solid_fraction(phi, epsilon):
    ''' The solid fraction of a ref_map from its level set value (``ref_map::trans_func``).

    Args:
        phi: Array of level set values.
        epsilon: Blur zone half-width.

    Returns:
        Array of the same shape: 1 for phi < -epsilon, 0 for phi > epsilon, and
        1/2 - phi/(2 epsilon) - sin(pi phi/epsilon)/(2 pi) in between.
    '''
    blur = 0.5-0.5*phi/epsilon-np.sin(np.pi*phi/epsilon)/(2.*np.pi)
    return np.where(phi > epsilon, 0., np.where(phi < -epsilon, 1., blur))


def total_solid_fraction(run, mm):
    ''' The solid fraction of all objects summed at each node.

    Args:
        run: The :class:`Run`.
        mm: A mmap frame from :func:`load_mmap`.

    Returns:
        (ny, nx) array of the summed solid fraction (above 1 where solids overlap).
    '''
    lam = solid_fraction(mm['phi'], run.epsilon)
    return np.bincount(mm['j']*run.nx+mm['i'], weights=lam,
                       minlength=run.nx*run.ny).reshape(run.ny, run.nx)


def object_patches(run, mm, max_phi=None):
    ''' The level set of each object on the bounding box of its entries.

    Building one full-grid array per object needs nobjs*nx*ny values (several GB for 500 solids);
    a patch covers only the nodes near the object.

    Args:
        run: The :class:`Run`.
        mm: A mmap frame from :func:`load_mmap`.
        max_phi: Keep only entries with phi below this value (all if None).

    Returns:
        List of tuples ``(id, i0, j0, phi)``: the object ID, the indices of the patch's lower-left
        node, and a (rows, cols) masked array of phi, masked where the object has no entry.
    '''
    keep = np.ones(len(mm['id']), bool) if max_phi is None else mm['phi'] < max_phi
    ids, ii, jj, phi = mm['id'][keep], mm['i'][keep], mm['j'][keep], mm['phi'][keep]
    order = np.argsort(ids, kind='stable')
    ids, ii, jj, phi = ids[order], ii[order], jj[order], phi[order]
    patches = []
    starts = np.flatnonzero(np.r_[True, ids[1:] != ids[:-1]]) if len(ids) else []
    for a, b in zip(starts, list(starts[1:])+[len(ids)]):
        i0, j0 = ii[a:b].min(), jj[a:b].min()
        grid = np.ma.masked_all((jj[a:b].max()-j0+1, ii[a:b].max()-i0+1))
        grid[jj[a:b]-j0, ii[a:b]-i0] = phi[a:b]
        patches.append((int(ids[a]), int(i0), int(j0), grid))
    return patches
