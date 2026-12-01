#!/usr/bin/env python3
"""Benchmark block sizes, worker counts, and traversal order for rstats.
Image loading is timed separately; each configuration uses the same loaded arrays.

Example (run inside a sample directory):
    python benchmark_rstats_blocks.py -i 561 -a tissue_space/native_atlas_CCFv3_2020_30um_split.nii.gz -s 561_seg/561_seg_1.nii.gz

No CSVs are modified. Full-array mode (0) is opt-in because it may exhaust RAM.
"""
import argparse
import importlib
from importlib.metadata import entry_points
from pathlib import Path
from itertools import product
import inspect
import runpy
from statistics import median
from time import perf_counter

import numpy as np


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('-i', '--intensity', help='Required for mean benchmarks.')
    p.add_argument('-t', '--type', choices=['mean', 'mean_in_seg', 'region_volumes', 'label_volumes', 'label_densities'],
                   help='Benchmark metric. Default: both means with -s, otherwise mean.')
    p.add_argument('-a', '--atlas', required=True)
    p.add_argument('-s', '--segmentation', help='If supplied, benchmark both means by default.')
    p.add_argument('--seg-only', action='store_true')
    p.add_argument('-ch', '--channel', type=int, default=1)
    p.add_argument('-bs', '--block-sizes', type=int, nargs='+', default=[250_000], help='Block sizes in voxels; 0 is serial full-array mode.')
    p.add_argument('-j', '--jobs', nargs='+', default=['1', '2', '4', '8', '50%'], help='Worker counts or percentages (default: 1 2 4 8 50%%).')
    p.add_argument('--orders', nargs='+', choices=['K', 'C', 'F'], default=['K'], help='Traversal orders to benchmark (default: K).')
    p.add_argument('-n', '--repeats', type=int, default=2)
    p.add_argument('--script', type=Path, help='Path to updated rstats.py instead of the installed rstats module.')
    p.add_argument('--max-voxels', type=int, default=0, help='Optional approximate voxel limit (crop along axis 0 after loading). Default: full image.')
    args = p.parse_args()
    if args.repeats < 1 or min(args.block_sizes) < 0 or args.max_voxels < 0:
        p.error('Invalid repeats, block size or voxel limit')
    metric_type = args.type or ('mean_in_seg' if args.segmentation else 'mean')
    is_volume = metric_type in ('region_volumes', 'label_volumes', 'label_densities')
    need_seg = metric_type in ('mean_in_seg', 'label_volumes', 'label_densities')
    if need_seg and not args.segmentation:
        p.error(f'-t {metric_type} requires -s')
    if not is_volume and not args.intensity:
        p.error('Mean benchmarks require -i')
    if args.seg_only and metric_type != 'mean_in_seg':
        p.error('--seg-only requires mean_in_seg')
    if 0 in args.block_sizes:
        print('WARNING: full-array mode may exhaust RAM; use only if sufficient memory is available.', flush=True)
    from unravel.core.parallel import available_cpus, resolve_jobs
    try:
        workers = list(dict.fromkeys(resolve_jobs(j) for j in args.jobs))
    except ValueError as exc:
        p.error(str(exc))
    configs = list(dict.fromkeys((bs, 1 if bs == 0 else j, order)
                                 for bs, j, order in product(args.block_sizes, workers, args.orders)))
    # Put the serial baseline first if requested.
    configs.sort(key=lambda c: (c[1] != 1, c[0] == 0))
    print(f'Available logical CPUs: {available_cpus()}; resolved workers: {workers}', flush=True)
    print(f'Testing {len(configs)} configurations x {args.repeats} repeat(s)', flush=True)
    func_name = 'accumulate_regional_volumes' if is_volume else 'accumulate_regional_means'
    if args.script:
        accumulate = runpy.run_path(str(args.script)).get(func_name)
    else:
        ep = next(iter(entry_points(group='console_scripts', name='rstats')), None)
        if ep is None:
            p.error('rstats entry point not found; supply --script /path/to/rstats.py')
        accumulate = getattr(importlib.import_module(ep.module), func_name, None)
    if accumulate is None:
        p.error(f'Installed rstats lacks {func_name}; install the updated script or use --script.')
    if not {'jobs', 'order'}.issubset(inspect.signature(accumulate).parameters):
        p.error('Install the threaded rstats.py and core/parallel.py before benchmarking.')
    from unravel.core.img_io import load_3D_img

    t0 = perf_counter()
    atlas = load_3D_img(Path(args.atlas))
    intensity = None if is_volume else load_3D_img(Path(args.intensity), channel=args.channel)
    seg = load_3D_img(Path(args.segmentation)) if need_seg else None
    print(f'Image loading: {perf_counter()-t0:.2f} s', flush=True)
    if (intensity is not None and intensity.shape != atlas.shape) or (seg is not None and seg.shape != atlas.shape):
        raise ValueError('Image shapes do not match')
    if args.max_voxels and atlas.ndim > 0 and atlas.size:
        plane_size = int(np.prod(atlas.shape[1:]))
        n = min(atlas.shape[0], max(1, args.max_voxels // plane_size))
        atlas = atlas[:n]
        if intensity is not None:
            intensity = intensity[:n]
        if seg is not None:
            seg = seg[:n]
    if is_volume:
        metrics = {'region_volumes': ('volumes',), 'label_volumes': ('label_volumes',),
                   'label_densities': ('volumes', 'label_volumes')}[metric_type]
    else:
        metrics = ('mean_in_seg',) if args.seg_only else ('mean', 'mean_in_seg') if need_seg else ('mean',)
    print(f'Shape: {atlas.shape}; voxels: {atlas.size:,}; metrics: {metrics}', flush=True)
    print(f'Dtypes: atlas={atlas.dtype}, intensity={None if intensity is None else intensity.dtype}, seg={None if seg is None else seg.dtype}', flush=True)
    for name, array in [('atlas', atlas), ('intensity', intensity), ('seg', seg)]:
        if array is not None:
            print(f'{name}: strides={array.strides}; C={array.flags.c_contiguous}; F={array.flags.f_contiguous}', flush=True)
    timings = {config: [] for config in configs}
    reference = None
    # Alternate order to reduce fixed-order timing bias. All timings include
    # accumulator initialization, atlas maximum scan and final reduction.
    for repeat in range(args.repeats):
        for bs, j, order in (configs if repeat % 2 == 0 else configs[::-1]):
            t0 = perf_counter()
            result = (accumulate(atlas, seg, metrics, bs, jobs=j, order=order) if is_volume
                      else accumulate(intensity, atlas, seg, metrics, bs, jobs=j, order=order))
            elapsed = perf_counter() - t0
            if reference is None:
                reference = result
            for metric in metrics:
                if is_volume:
                    np.testing.assert_array_equal(result[metric], reference[metric])
                else:
                    counts, sums = result[metric]
                    ref_counts, ref_sums = reference[metric]
                    np.testing.assert_array_equal(counts, ref_counts)
                    np.testing.assert_allclose(sums, ref_sums, rtol=1e-10, atol=1e-8, equal_nan=True)
            timings[bs, j, order].append(elapsed)
            print(f'Run {repeat+1}: {bs or "full":>10} | jobs={j:3} | order={order} | '
                  f'{elapsed:9.2f} s | {atlas.size/elapsed/1e6:7.2f} Mvox/s | matched', flush=True)
    ranked = sorted(configs, key=lambda c: median(timings[c]))
    print('\nBlock size    Jobs  Order    Median (s)    Mvox/s      Min (s)      Max (s)  Speedup*')
    for bs, j, order in ranked:
        samples = timings[bs, j, order]
        seconds = median(samples)
        baseline = timings.get((bs, 1, order))
        speedup = f'{median(baseline)/seconds:.2f}x' if baseline else '-'
        print(f'{str(bs or "full"):>10} {j:7} {order:>6} {seconds:13.2f} '
              f'{atlas.size/seconds/1e6:9.2f} {min(samples):12.2f} {max(samples):12.2f} {speedup:>9}')
    print('* Relative to one worker with the same block size and order (if tested).')
    print('Jobs is the requested resolved worker count; small inputs may use fewer workers.')
    best = ranked[0]
    threshold = median(timings[best]) * 1.05
    near_best = min((c for c in ranked if median(timings[c]) <= threshold),
                    key=lambda c: (c[1], c[0] == 0, c[0], median(timings[c])))
    for label, (bs, j, order) in [('Fastest tested setting', best),
                                   ('Conservative setting within 5% of fastest', near_best)]:
        print(f'{label}: -bs {bs} -j {j} (benchmark traversal order: {order})')
    if best[2] != 'K':
        print('Non-default traversal order won this benchmark; rstats uses automatic K order.')


if __name__ == '__main__':
    main()
