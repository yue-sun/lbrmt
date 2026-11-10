'''Render the output of LBRMT runs: videos of the views, diagnostics and stills, in parallel.

For each config given, reads ``<cfg>.out/`` and writes to the run's results directory
(``sims/results/<run>/`` for a config under ``sims/``, see ``lbrmt_io.default_results_dir``):

- ``<run>_omega.mp4`` and ``<run>_stress.mp4`` (``--views``): the vorticity with the solids, and the
  solid stress over the shear modulus, at color limits fixed for the run (``limits.json``);
- ``diagnostics.npz`` and ``diagnostics_{domain,solids,deformation}.{pdf,png}``: time series of the
  fluid mass, maximum Mach number, kinetic energy, solid trajectories and velocities, det F range,
  solid area and folds;
- ``stills/<view>_NNNN.{png,pdf}`` for the frames given with ``--stills``;
- with ``--png``, ``frames/<view>_NNNN.png`` and ``frames/make_movies.sh``, the ffmpeg commands that
  make the videos from those PNGs.

Each worker process takes a contiguous block of frames: it reads each frame once, computes its
diagnostics, renders every view and pipes the frames to one ffmpeg segment per view; the segments
are then joined without re-encoding. Run from the repository root, e.g.
``uv run python utils/render.py sims/fsi_ldc.cfg``.
'''
import argparse
import json
import os
import shlex
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import lbrmt_colormaps as colormaps  # noqa: E402
import lbrmt_diagnostics as diagnostics  # noqa: E402
import lbrmt_fields as fields  # noqa: E402
import lbrmt_io as io  # noqa: E402
import lbrmt_video as video  # noqa: E402
import nature_style as style  # noqa: E402

DEFAULT_VIEWS = ('omega', 'stress')
STREAM_COLOR = '#3399ff'
# Color limits: this percentile over this many evenly spaced frames
LIMIT_PERCENTILE = 99.
LIMIT_FRAMES = 20
# At most this many objects get their own line in the diagnostics; more are shown as a range
MAX_OBJECT_LINES = 10
# Timed phases of a worker, per frame
PHASES = ('read', 'diagnostics', 'outlines', 'fields', 'draw', 'encode', 'png')


def init_worker():
    ''' Set up a worker process: the Nature style. '''
    style.use_nature_style()


def frame_title(run, fr):
    ''' The title of a frame.

    Args:
        run: The :class:`lbrmt_io.Run`.
        fr: Frame number.

    Returns:
        The time and step of the frame.
    '''
    return r'$t$ = %.4g s (step %d)' % (run.time(fr), run.step(fr))


def parse_frames(spec, available):
    ''' Select frames from a ``start:stop:step`` range (stop inclusive).

    Args:
        spec: The range, or None for all frames.
        available: Frame numbers present.

    Returns:
        The selected frame numbers that are present, sorted.
    '''
    if not spec:
        return list(available)
    parts = [int(p) if p else None for p in spec.split(':')]
    start, stop, step = (parts+[None, None, None])[:3]
    start = available[0] if start is None else start
    stop = available[-1] if stop is None else stop
    wanted = set(range(start, stop+1, step or 1))
    return [fr for fr in available if fr in wanted]


def parse_assignments(items, option):
    ''' Parse ``view=value`` options.

    Args:
        items: List of ``view=value`` strings (comma-separated lists allowed).
        option: The option's name, for error messages.

    Returns:
        Dict mapping each view to its value (a string).

    Raises:
        SystemExit: An item has no ``=`` or names an unknown view.
    '''
    out = {}
    for item in ','.join(items or []).split(','):
        if not item:
            continue
        view, sep, value = item.partition('=')
        if not sep or view not in fields.VIEWS:
            sys.exit('render: %s takes view=value with a view of %s, not %r' % (
                option, ', '.join(fields.VIEWS), item))
        out[view] = value
    return out


def sample_frames(frames, n=LIMIT_FRAMES):
    ''' Evenly spaced frames for the color limits, without the first (the initial state).

    Args:
        frames: Frame numbers, sorted.
        n: Number of frames wanted.

    Returns:
        Sorted list of at most n frame numbers.
    '''
    if len(frames) < 2:
        return list(frames)
    picks = np.linspace(1, len(frames)-1, min(n, len(frames)-1)).round().astype(int)
    return [frames[k] for k in sorted(set(picks))]


def compute_limits(run, frames, views):
    ''' The color limits of views over a sample of frames.

    Args:
        run: The :class:`lbrmt_io.Run`.
        frames: Frame numbers to sample.
        views: View names.

    Returns:
        Dict mapping each view to ``(vmin, vmax)``: ±percentile of |field| for a symmetric view,
        0 to the percentile for a positive one, over the view's fluid or solid nodes; the fixed
        limits for a fixed view. A view without sample nodes, or with a zero limit, gets 1.
    '''
    computed = [v for v in views if fields.VIEWS[v].scale != 'fixed']
    samples = {v: [] for v in computed}
    if computed:
        needed = fields.needed_arrays(computed, diagnostics=False)
        for fr in frames:
            frame, mm = io.load_arrays(run, fr, *needed)
            total = io.total_solid_fraction(run, mm)
            for v in computed:
                values, valid = fields.view_field(v, run, frame, mm, total)
                nodes = total < 0.5 if fields.VIEWS[v].sample == 'fluid' else valid
                nodes = np.isfinite(values) if nodes is None else nodes & np.isfinite(values)
                samples[v].append(np.abs(values[nodes]))
    limits = {}
    for v in views:
        view = fields.VIEWS[v]
        if view.scale == 'fixed':
            limits[v] = tuple(view.fixed_limits)
            continue
        values = np.concatenate(samples[v]) if samples[v] else np.zeros(0)
        top = float(np.percentile(values, LIMIT_PERCENTILE)) if values.size else 0.
        top = top if top > 0. else 1.
        limits[v] = (-top, top) if view.scale == 'symmetric' else (0., top)
    return limits


def run_limits(run, frames, views, set_limits, new):
    ''' The color limits of a run: from ``limits.json`` where present, computed otherwise, with the
    limits set on the command line; the file is updated. Views with fixed limits are not stored.

    Args:
        run: The :class:`lbrmt_io.Run`.
        frames: Frame numbers of the run.
        views: View names to render.
        set_limits: Dict view -> value from ``--lim`` (``auto`` clears a set limit).
        new: Recompute every limit that is not set.

    Returns:
        Dict mapping each view to ``(vmin, vmax)``.
    '''
    path = os.path.join(run.results, 'limits.json')
    saved = {}
    if os.path.exists(path):
        with open(path) as f:
            saved = json.load(f)
    for v, value in set_limits.items():
        if value == 'auto':
            saved.pop(v, None)
        else:
            top = abs(float(value))
            saved[v] = {'vmin': 0. if fields.VIEWS[v].scale == 'positive' else -top, 'vmax': top,
                        'set': True}
    scaled = [v for v in views if fields.VIEWS[v].scale != 'fixed']
    missing = [v for v in scaled if v not in saved or (new and not saved[v].get('set'))]
    if missing:
        picks = sample_frames(frames)
        for v, (vmin, vmax) in compute_limits(run, picks, missing).items():
            saved[v] = {'vmin': vmin, 'vmax': vmax, 'set': False, 'percentile': LIMIT_PERCENTILE,
                        'frames': picks}
    with open(path, 'w') as f:
        json.dump(dict(sorted(saved.items())), f, indent=1)
    return {v: tuple(fields.VIEWS[v].fixed_limits) if fields.VIEWS[v].scale == 'fixed'
            else (saved[v]['vmin'], saved[v]['vmax']) for v in views}


def render_chunk(task):
    ''' Worker: compute the diagnostics of a block of frames and render each view into its own
    video segment (and PNGs).

    Args:
        task: Dict with ``run``, ``frames``, ``views``, ``limits`` (view -> (vmin, vmax)),
            ``cmaps`` (view -> colormap name), ``field_mm``, ``segments`` (view -> segment path, or
            None for no video), ``png_dir`` (or None), ``fps``, ``crf`` and ``preset``.

    Returns:
        Tuple ``(rows, times)``: dict mapping each frame to its
        :func:`lbrmt_diagnostics.frame_diagnostics`, and the seconds spent in each of PHASES.
    '''
    run, views = task['run'], task['views']
    lay = video.layout(run.nx, run.ny, task['field_mm'])
    renderers = {v: video.FrameRenderer(run, lay, fields.VIEWS[v], colormaps.get(task['cmaps'][v]),
                                        *task['limits'][v]) for v in views}
    segments = {}
    rows, times = {}, dict.fromkeys(PHASES, 0.)
    needed = fields.needed_arrays(views)
    try:
        if task['segments']:
            segments = {v: video.Segment(task['segments'][v], lay, task['fps'], task['crf'],
                                         task['preset']) for v in views}
        for fr in task['frames']:
            t0 = time.perf_counter()
            frame, mm = io.load_arrays(run, fr, *needed)
            t1 = time.perf_counter()
            rows[fr] = diagnostics.frame_diagnostics(run, frame, mm)
            t2 = time.perf_counter()
            times['read'] += t1-t0
            times['diagnostics'] += t2-t1
            if not views:
                continue
            lines = fields.outlines(run, mm)
            total = io.total_solid_fraction(run, mm)
            times['outlines'] += time.perf_counter()-t2
            title = frame_title(run, fr)
            for v in views:
                t0 = time.perf_counter()
                values, valid = fields.view_field(v, run, frame, mm, total)
                t1 = time.perf_counter()
                rgba = renderers[v].render(values, lines, title, valid)
                t2 = time.perf_counter()
                if segments:
                    segments[v].write(rgba)
                t3 = time.perf_counter()
                if task['png_dir']:
                    video.save_png(rgba, os.path.join(task['png_dir'], '%s_%04d.png' % (v, fr)), lay.dpi)
                t4 = time.perf_counter()
                for key, a, b in (('fields', t0, t1), ('draw', t1, t2), ('encode', t2, t3),
                                  ('png', t3, t4)):
                    times[key] += b-a
        t0 = time.perf_counter()
        for segment in segments.values():
            segment.close()
        times['encode'] += time.perf_counter()-t0
    except BaseException:
        for segment in segments.values():
            segment.process.kill()
        raise
    return rows, times


def collect_diagnostics(run, frames, rows):
    ''' Assemble the per-frame diagnostics into arrays and save them.

    Args:
        run: The :class:`lbrmt_io.Run`.
        frames: Frame numbers, in order.
        rows: Dict mapping each frame to its :func:`lbrmt_diagnostics.frame_diagnostics`.

    Returns:
        Dict of arrays: ``frame``, ``step``, ``time`` and each key of FRAME_KEYS with shape
        (nframes,), and each key of OBJECT_KEYS with shape (nframes, nobjs). Also saved to
        ``<results>/diagnostics.npz``.
    '''
    data = {'frame': np.array(frames), 'step': np.array([run.step(fr) for fr in frames]),
            'time': np.array([run.time(fr) for fr in frames])}
    for key in diagnostics.FRAME_KEYS:
        data[key] = np.array([rows[fr][key] for fr in frames])
    for key in diagnostics.OBJECT_KEYS:
        data[key] = np.array([rows[fr][key] for fr in frames]).reshape(len(frames), run.nobjs)
    np.savez(os.path.join(run.results, 'diagnostics.npz'), **data)
    return data


def plot_per_object(ax, t, values, label):
    ''' Plot a per-object time series: one line per object, or the range and median if many.

    Args:
        ax: The axes.
        t: (nframes,) times.
        values: (nframes, nobjs) values.
        label: Legend label for the range (when there are many objects).
    '''
    if values.shape[1] <= MAX_OBJECT_LINES:
        for n in range(values.shape[1]):
            ax.plot(t, values[:, n], lw=0.6, label='solid %d' % n)
    else:
        with np.errstate(all='ignore'):
            lo, hi = np.nanmin(values, axis=1), np.nanmax(values, axis=1)
            mid = np.nanmedian(values, axis=1)
        ax.fill_between(t, lo, hi, color='0.8', lw=0, label=label)
        ax.plot(t, mid, color='k', lw=0.6, label='median')


def save_figure(fig, run, name):
    ''' Save a diagnostics figure as PDF and PNG in the results directory and close it.

    Args:
        fig: The figure.
        run: The :class:`lbrmt_io.Run`.
        name: File name without extension.
    '''
    for ext in ('pdf', 'png'):
        fig.savefig(os.path.join(run.results, '%s.%s' % (name, ext)))
    plt.close(fig)


DIAGNOSTIC_FIGURES = ('domain', 'solids', 'deformation')


def plot_diagnostics(task):
    ''' Plot one figure of the time series of the diagnostics (one-column Nature figure); a worker
    task, so the figures are drawn in parallel.

    Args:
        task: Tuple ``(run, d, name)``: the :class:`lbrmt_io.Run`, the diagnostics from
            :func:`collect_diagnostics`, and the figure, one of DIAGNOSTIC_FIGURES (``solids`` and
            ``deformation`` are skipped for a run without solids).
    '''
    run, d, name = task
    t = d['time']
    width = style.SINGLE_COLUMN_MM

    if name == 'domain':
        # Mass conservation, Mach number, kinetic energy
        fig, axs = plt.subplots(3, 1, sharex=True, figsize=style.figsize_mm(width, 85.),
                                constrained_layout=True)
        axs[0].plot(t, d['mass']/d['mass'][0]-1., color='k', lw=0.6)
        axs[0].set_ylabel(r'$M/M_0-1$')
        axs[1].plot(t, d['mach_max'], color='k', lw=0.6)
        axs[1].set_ylabel('max Mach')
        for key, label, color in (('ke_total', 'total', 'k'), ('ke_fluid', 'fluid', STREAM_COLOR),
                                  ('ke_solid', 'solid', colormaps.RHO_COLORS[-1])):
            axs[2].plot(t, d[key], lw=0.6, color=color, label=label)
        axs[2].set_ylabel('kinetic energy')
        axs[2].legend(frameon=False)
        axs[2].set_xlabel(r'$t$ (s)')
        save_figure(fig, run, 'diagnostics_domain')
    elif run.nobjs == 0:
        return
    elif name == 'solids':
        # Trajectories of the centroids, speed
        fig = plt.figure(figsize=style.figsize_mm(width, 100.), constrained_layout=True)
        gs = fig.add_gridspec(2, 1, height_ratios=[2., 1.])
        ax = fig.add_subplot(gs[0])
        for n in range(run.nobjs):
            line, = ax.plot(d['cx'][:, n], d['cy'][:, n], lw=0.5,
                            color=None if run.nobjs <= MAX_OBJECT_LINES else '0.5')
            ax.plot(d['cx'][-1:, n], d['cy'][-1:, n], 'o', ms=1.5, color=line.get_color())
        ax.set_xlim(0, run.nx)
        ax.set_ylim(0, run.ny)
        ax.set_aspect('equal')
        ax.set_xlabel(r'$x$ (grid units)')
        ax.set_ylabel(r'$y$ (grid units)')
        ax = fig.add_subplot(gs[1])
        plot_per_object(ax, t, np.hypot(d['vx'], d['vy']), 'range over solids')
        ax.set_xlabel(r'$t$ (s)')
        ax.set_ylabel('solid speed (LB)')
        if run.nobjs <= MAX_OBJECT_LINES:
            ax.legend(frameon=False, ncol=2)
        save_figure(fig, run, 'diagnostics_solids')
    elif name == 'deformation':
        # Det F range, area change, folds
        fig, axs = plt.subplots(3, 1, sharex=True, figsize=style.figsize_mm(width, 85.),
                                constrained_layout=True)
        plot_per_object(axs[0], t, d['detF_max'], 'max over solids')
        plot_per_object(axs[0], t, d['detF_min'], 'min over solids')
        axs[0].axhline(1., color='0.6', lw=0.4, ls='--')
        axs[0].set_ylabel(r'det $F$ (min, max)')
        with np.errstate(all='ignore'):
            plot_per_object(axs[1], t, d['area']/d['area'][:1]-1., 'range over solids')
        axs[1].set_ylabel(r'$A/A_0-1$')
        axs[2].plot(t, d['folds'].sum(axis=1), color='k', lw=0.6)
        axs[2].set_ylim(bottom=0.)
        axs[2].yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
        axs[2].set_ylabel(r'nodes with det $F\leq 0$')
        axs[2].set_xlabel(r'$t$ (s)')
        save_figure(fig, run, 'diagnostics_deformation')


def save_stills(run, frames, views, limits, cmaps, field_mm):
    ''' Save frames of each view as PNG (as in the video) and PDF (vector outlines, the field at
    node resolution); the speed view adds streamlines, masked inside the solids.

    Args:
        run: The :class:`lbrmt_io.Run`.
        frames: Frame numbers.
        views: View names.
        limits: Dict view -> (vmin, vmax).
        cmaps: Dict view -> colormap name.
        field_mm: Length of the field's longer side in mm.
    '''
    lay = video.layout(run.nx, run.ny, field_mm)
    outdir = os.path.join(run.results, 'stills')
    os.makedirs(outdir, exist_ok=True)
    needed = fields.needed_arrays(views, diagnostics=False)
    for fr in frames:
        frame, mm = io.load_arrays(run, fr, *needed)
        total = io.total_solid_fraction(run, mm)
        lines = fields.outlines(run, mm)
        for v in views:
            values, valid = fields.view_field(v, run, frame, mm, total)
            cmap = colormaps.get(cmaps[v])
            for ext, interpolation in (('png', 'nearest'), ('pdf', 'none')):
                fig = video.draw_still(run, lay, fields.VIEWS[v], cmap, *limits[v], values, lines,
                                       frame_title(run, fr), valid, interpolation)
                if v == 'speed':
                    add_streamlines(fig.axes[0], run, frame, total)
                fig.savefig(os.path.join(outdir, '%s_%04d.%s' % (v, fr, ext)), dpi=lay.dpi)
        print('render:   stills of frame %d' % fr)


def add_streamlines(ax, run, frame, total):
    ''' Draw streamlines, masked inside the solids, with widths scaled by the speed.

    Args:
        ax: The axes of a still.
        run: The :class:`lbrmt_io.Run`.
        frame: Fields with ``ux`` and ``uy``.
        total: (ny, nx) summed solid fraction.
    '''
    x, y = np.arange(run.nx)+0.5, np.arange(run.ny)+0.5
    solid = total > 0.5
    speed = np.hypot(frame['ux'], frame['uy'])
    if speed.max() > 0.:
        ax.streamplot(x, y, np.ma.array(frame['ux'], mask=solid), np.ma.array(frame['uy'], mask=solid),
                      density=1.0, linewidth=0.5*speed/speed.max(), color=STREAM_COLOR, arrowsize=0.1,
                      arrowstyle='->', broken_streamlines=False, zorder=1.5)


def write_movie_script(run, views, args):
    ''' Write ``frames/make_movies.sh``, the ffmpeg commands that make the videos from the PNGs.

    Args:
        run: The :class:`lbrmt_io.Run`.
        views: View names.
        args: The parsed command-line arguments (fps, crf, preset).

    Returns:
        List of the commands, as shell lines.
    '''
    commands = [shlex.join(video.movie_command(v, run.name, args.fps, args.crf, args.preset))
                for v in views]
    path = os.path.join(run.results, 'frames', 'make_movies.sh')
    with open(path, 'w') as f:
        f.write('#!/bin/sh\n# Make the videos of %s from the PNG frames in this folder\n'
                'set -e\ncd "$(dirname "$0")"\n' % run.name)
        f.write('\n'.join(commands)+'\n')
    os.chmod(path, 0o755)
    return commands


def render_run(cfg, args, pool):
    ''' Render one run: videos, diagnostics, stills.

    Args:
        cfg: Path of the config file.
        args: The parsed command-line arguments.
        pool: A ProcessPoolExecutor.

    Returns:
        True if the run had frames to render, False otherwise.
    '''
    start = time.perf_counter()
    run = io.load_run(cfg, results=args.results if args.results else None)
    if args.results and len(args.cfg) > 1:
        run = io.load_run(cfg, results=os.path.join(args.results, run.name))
    available = io.frame_numbers(run)
    frames = parse_frames(args.frames, available)
    if not frames:
        print('render: no frames in %s' % run.outdir, file=sys.stderr)
        return False
    os.makedirs(run.results, exist_ok=True)
    print('render: %s, %d frames -> %s' % (run.name, len(frames), run.results))

    want_video = not args.no_video
    if want_video and shutil.which('ffmpeg') is None:
        print('render: ffmpeg not found, no video', file=sys.stderr)
        want_video = False
    views = args.views if (want_video or args.png) else []
    limit_views = sorted(set(views)|(set(args.views) if args.stills else set()))
    limits = run_limits(run, available, limit_views, args.lim, args.new_limits) if limit_views else {}
    for v in limit_views:
        print('render:   %s limits %.4g to %.4g, %s' % (v, limits[v][0], limits[v][1], args.cmaps[v]))

    png_dir = os.path.join(run.results, 'frames') if args.png and views else None
    if png_dir:
        os.makedirs(png_dir, exist_ok=True)
    jobs = max(1, min(args.jobs, len(frames)//4))
    chunks = [list(c) for c in np.array_split(np.array(frames), jobs) if len(c)]
    seg_dir = os.path.join(run.results, '.segments')
    if want_video and views:
        os.makedirs(seg_dir, exist_ok=True)
    tasks = [dict(run=run, frames=chunk, views=views, limits=limits, cmaps=args.cmaps,
                  field_mm=args.field_mm, png_dir=png_dir, fps=args.fps, crf=args.crf,
                  preset=args.preset,
                  segments={v: os.path.join(seg_dir, '%s_%03d.mp4' % (v, n)) for v in views}
                  if want_video and views else None)
             for n, chunk in enumerate(chunks)]
    t_pool = time.perf_counter()
    rows, times = {}, dict.fromkeys(PHASES, 0.)
    for chunk_rows, chunk_times in pool.map(render_chunk, tasks):
        rows.update(chunk_rows)
        for key in PHASES:
            times[key] += chunk_times[key]
    t_join = time.perf_counter()
    if want_video and views:
        for v in views:
            out = os.path.join(run.results, '%s_%s.mp4' % (run.name, v))
            video.join_segments([task['segments'][v] for task in tasks], out)
            print('render:   video %s' % out)
        shutil.rmtree(seg_dir)
    t_done = time.perf_counter()
    per_frame = ', '.join('%s %.1f' % (key, 1e3*times[key]/len(frames)) for key in PHASES if times[key])
    print('render:   %d frames, %d workers: %.1f s rendering, %.1f s joining; per frame (ms): %s' % (
        len(frames), len(tasks), t_join-t_pool, t_done-t_join, per_frame))

    t_plot = time.perf_counter()
    data = collect_diagnostics(run, frames, rows)
    list(pool.map(plot_diagnostics, [(run, data, name) for name in DIAGNOSTIC_FIGURES]))
    print('render:   diagnostics figures in %.1f s' % (time.perf_counter()-t_plot))
    if png_dir:
        for command in write_movie_script(run, views, args):
            print('render:   %s' % command)
        stale = {v: len([f for f in os.listdir(png_dir) if f.startswith(v+'_') and f.endswith('.png')])
                 for v in views}
        for v, count in stale.items():
            if count > len(frames):
                print('render:   frames/ holds %d %s PNGs from earlier renders too; make_movies.sh '
                      'takes all of them' % (count-len(frames), v), file=sys.stderr)
    if args.stills:
        stills = [fr for fr in args.stills if fr in available]
        missing = sorted(set(args.stills)-set(stills))
        if missing:
            print('render:   no frames %s for stills' % missing, file=sys.stderr)
        save_stills(run, stills, args.views, limits, args.cmaps, args.field_mm)
    print('render:   %.1f s in all' % (time.perf_counter()-start))
    return True


def main(argv=None):
    ''' Parse the command line and render each run.

    Args:
        argv: Command-line arguments (sys.argv[1:] if None).

    Returns:
        Exit status: 0 if every run was rendered, 1 otherwise.
    '''
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('cfg', nargs='+', help='config file(s) of the runs')
    parser.add_argument('--results', help='results directory (default: sims/results/<run>); '
                        'with several configs, the parent of one folder per run')
    parser.add_argument('--views', default=','.join(DEFAULT_VIEWS),
                        help='views to render, from %s (default: %s)' % (
                            ', '.join(fields.VIEWS), ','.join(DEFAULT_VIEWS)))
    parser.add_argument('--jobs', type=int, default=max(1, (os.cpu_count() or 2)-2),
                        help='worker processes (default: all cores but two)')
    parser.add_argument('--frames', help='frames as start:stop:step, stop inclusive (default: all)')
    parser.add_argument('--fps', type=int, default=20, help='video frames per second (default 20)')
    parser.add_argument('--crf', type=int, default=24,
                        help='H.264 quality, lower is better and larger (default 24)')
    parser.add_argument('--preset', default='medium', help='x264 preset (default medium)')
    parser.add_argument('--field-mm', type=float, default=60.,
                        help="length of the field's longer side in mm (default 60)")
    parser.add_argument('--lim', action='append', metavar='VIEW=VALUE',
                        help='set a color limit (saved in limits.json; VALUE auto clears it)')
    parser.add_argument('--new-limits', action='store_true',
                        help='recompute the color limits that were not set')
    parser.add_argument('--cmap', action='append', metavar='VIEW=NAME', help='colormap of a view')
    parser.add_argument('--stills', help='frames to save as PNG and PDF stills, comma-separated')
    parser.add_argument('--png', action='store_true',
                        help='also save every frame as PNG, with frames/make_movies.sh')
    parser.add_argument('--no-video', action='store_true', help='no videos')
    args = parser.parse_args(argv)

    args.views = [v for v in args.views.split(',') if v]
    for v in args.views:
        if v not in fields.VIEWS:
            parser.error('unknown view %r; views are %s' % (v, ', '.join(fields.VIEWS)))
    args.lim = parse_assignments(args.lim, '--lim')
    for v, value in args.lim.items():
        if fields.VIEWS[v].scale == 'fixed':
            parser.error('--lim: %s has fixed limits' % v)
        if value != 'auto':
            try:
                float(value)
            except ValueError:
                parser.error('--lim %s=%s is not a number' % (v, value))
    args.cmaps = dict(colormaps.VIEW_CMAPS, **parse_assignments(args.cmap, '--cmap'))
    for v in args.views:
        try:
            colormaps.get(args.cmaps[v])
        except ValueError as e:
            parser.error(str(e))
    args.stills = [int(fr) for fr in args.stills.split(',')] if args.stills else []

    style.use_nature_style()
    ok = True
    with ProcessPoolExecutor(max_workers=args.jobs, initializer=init_worker) as pool:
        for cfg in args.cfg:
            ok = render_run(cfg, args, pool) and ok
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
