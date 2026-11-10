'''Read the output frames of an LBRMT run.

A run writes ``<outdir>/fr_NNNN.bin`` (``src/frame_io.cc``): a 48-byte header, then the float32 fields
rho, ux, uy, Fx, Fy, ss and the ref_map entries (int32 id, i, j, cc; float32 X, Y, phi, detF), each
array with its bytes shuffled and compressed with zlib. Runs from before that format wrote two text
files per frame, ``fr_NNNN.txt`` and ``mmap/fr_NNNN.txt``; :func:`read_frame` reads those when a frame
has no ``.bin`` file.
'''
import os
import zlib

import numpy as np

FIELDS = ('rho', 'ux', 'uy', 'Fx', 'Fy', 'ss')
'''The fields of a frame, each an (ny, nx) array.'''

ENTRY_ARRAYS = ('id', 'i', 'j', 'cc', 'X', 'Y', 'phi', 'detF')
'''The arrays of a frame's ref_map entries, one value per entry.'''

MAGIC = b'LBRMTFRM'
# The magic of a checkpoint file, and the names of its per-entry arrays
CHECKPOINT_MAGIC = b'LBRMTCKP'
ENTRY_FIELDS = ('X', 'Y', 'cX', 'cY', 'phi', 'detF', 'lambda', 'cc', 'id')
VERSION = 1


def frame_exists(outdir, fr):
    '''Check whether a run has written a frame, in either format.

    Args:
        outdir: Simulation output directory.
        fr: Frame number.

    Returns:
        True if ``fr_NNNN.bin`` or ``fr_NNNN.txt`` exists in ``outdir``.
    '''
    return any(os.path.exists(os.path.join(outdir, 'fr_%04d.%s' % (fr, ext))) for ext in ('bin', 'txt'))


def read_frame(outdir, fr):
    '''Read one output frame.

    Args:
        outdir: Simulation output directory.
        fr: Frame number.

    Returns:
        Dict with the frame number ``fr``, the grid size ``nx`` and ``ny``, the number of objects
        ``nobjs``, the solver's ``time`` (None for a text frame), the fields of :data:`FIELDS` as
        (ny, nx) arrays and the entry arrays of :data:`ENTRY_ARRAYS` as 1D arrays, the entries node by
        node in row order. Values are float32 and int32 from a binary frame, float64 and int64 from
        a text one.

    Raises:
        FileNotFoundError: The frame exists in neither format.
        ValueError: The binary file is not a frame of a known version.
    '''
    path = os.path.join(outdir, 'fr_%04d.bin' % fr)
    if os.path.exists(path):
        return read_binary_frame(path)
    return read_text_frame(outdir, fr)


def _read_array_file(path, magic):
    '''Read a file of the frame container format (``src/frame_io.cc``).

    Args:
        path: The file.
        magic: The 8 bytes it must start with.

    Returns:
        ``(header, time, arrays)``: the eight ``int32`` header values, the ``float64`` time and a dict of the
        decoded arrays by name.

    Raises:
        ValueError: The file starts with another magic, was written with the other byte order, or is cut short.
    '''
    with open(path, 'rb') as fh:
        buf = fh.read()
    if len(buf) < 48 or buf[:8] != magic:
        raise ValueError('%s is not an LBRMT %s file' % (path, magic[5:].decode()))
    header = [int(v) for v in np.frombuffer(buf, '<i4', 8, 8)]
    if header[1] != 1:
        raise ValueError('%s was written with the other byte order' % path)
    time = float(np.frombuffer(buf, '<f8', 1, 40)[0])
    arrays = {}
    off = 48
    for _ in range(header[7]):
        if off+32 > len(buf):
            raise ValueError('%s is cut short' % path)
        name = buf[off:off+8].rstrip(b'\0').decode()
        dtype = np.dtype(buf[off+8:off+16].rstrip(b'\0').decode())
        count, nbytes = (int(v) for v in np.frombuffer(buf, '<i8', 2, off+16))
        off += 32
        raw = zlib.decompress(buf[off:off+nbytes])
        off += nbytes
        # Undo the shuffle: byte b of value e was stored at b*count+e
        arrays[name] = np.frombuffer(raw, np.uint8).reshape(dtype.itemsize, count).T.copy().view(dtype).ravel()
    return header, time, arrays


def read_binary_frame(path):
    '''Read a binary frame file.

    Args:
        path: The ``fr_NNNN.bin`` file.

    Returns:
        The frame, as described in :func:`read_frame`.

    Raises:
        ValueError: The file is not a frame of a known version, or is cut short.
    '''
    header, time, arrays = _read_array_file(path, MAGIC)
    version, _, fr, nx, ny, nobjs, nentries, _ = header
    if version != VERSION:
        raise ValueError('%s has format version %d; this reader knows %d' % (path, version, VERSION))
    frame = dict(fr=fr, nx=nx, ny=ny, nobjs=nobjs, time=time)
    for name, values in arrays.items():
        frame[name] = values.reshape(ny, nx) if name in FIELDS else values
    if len(frame.get('id', ())) != nentries:
        raise ValueError('%s holds %d entries, its header says %d' % (path, len(frame.get('id', ())), nentries))
    return frame


def read_checkpoint(path):
    '''Read a checkpoint file ``ck_NNNN.bin`` (``lbrmt_2d::write_checkpoint_file``).

    Args:
        path: The checkpoint file.

    Returns:
        A dict with ``fr``, ``step``, ``time``, ``nxb``, ``nyb`` (the padded grid), ``nobjs`` and ``nentries``;
        the node fields (``rho``, ``ux``, ``uy``, ``f0``–``f8``, ``feq0``–``feq8``, ``Fx``, ``Fy``, ``tlambda``)
        and the list lengths ``nmmap`` as ``(nyb, nxb)`` arrays; and the ref_map entries in node then list
        order as flat arrays ``X``, ``Y``, ``cX``, ``cY``, ``phi``, ``detF``, ``lambda`` (``float64``), ``cc``,
        ``id`` (``int32``).

    Raises:
        ValueError: The file is not a checkpoint of a known version, or is cut short.
    '''
    header, time, arrays = _read_array_file(path, CHECKPOINT_MAGIC)
    version, _, fr, nxb, nyb, nobjs, nentries, _ = header
    if version != VERSION:
        raise ValueError('%s has format version %d; this reader knows %d' % (path, version, VERSION))
    ck = dict(fr=fr, step=int(round(time)), time=time, nxb=nxb, nyb=nyb, nobjs=nobjs, nentries=nentries)
    for name, values in arrays.items():
        ck[name] = values if name in ENTRY_FIELDS else values.reshape(nyb, nxb)
    return ck


def read_text_frame(outdir, fr):
    '''Read a frame in the text format of older runs: ``fr_NNNN.txt`` (header ``0 0 0 0 0 fr nx ny``,
    then ``i j rho ux uy Fx Fy ss`` per node in row order) and ``mmap/fr_NNNN.txt`` (header
    ``0 0 0 0 fr nx ny nobjs``, then ``id i j X Y phi cc detF`` per entry).

    Args:
        outdir: Simulation output directory.
        fr: Frame number.

    Returns:
        The frame, as described in :func:`read_frame`.

    Raises:
        FileNotFoundError: The frame's text files do not exist.
    '''
    fields = np.loadtxt(os.path.join(outdir, 'fr_%04d.txt' % fr))
    nx, ny = int(fields[0, -2]), int(fields[0, -1])
    # ndmin=2 keeps the header a row when a frame has no ref_maps
    entries = np.loadtxt(os.path.join(outdir, 'mmap', 'fr_%04d.txt' % fr), ndmin=2)
    frame = dict(fr=fr, nx=nx, ny=ny, nobjs=int(entries[0, -1]), time=None)
    for col, name in enumerate(FIELDS, start=2):
        frame[name] = fields[1:nx*ny+1, col].reshape(ny, nx)
    rows = entries[1:]
    for col, name in enumerate(('id', 'i', 'j', 'X', 'Y', 'phi', 'cc', 'detF')):
        frame[name] = rows[:, col].astype(int) if name in ('id', 'i', 'j', 'cc') else rows[:, col]
    return frame
