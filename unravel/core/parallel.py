"""Shared-memory threading and bounded block reductions for aligned NumPy arrays.

Independent, read-only block operations only. Operations requiring neighbouring
voxels (e.g. filters or connected components) need separate boundary handling.
"""
from concurrent.futures import ThreadPoolExecutor, as_completed, wait, FIRST_COMPLETED
from math import floor, isfinite
from operator import index
import os

import numpy as np

DEFAULT_JOBS = '50%'


def available_cpus():
    """Logical CPUs visible to this process (affinity-aware where supported)."""
    if hasattr(os, 'sched_getaffinity'):
        try:
            return max(1, len(os.sched_getaffinity(0)))
        except OSError:
            pass
    process_count = getattr(os, 'process_cpu_count', None)
    return max(1, (process_count() if process_count else os.cpu_count()) or 1)


def resolve_jobs(jobs=DEFAULT_JOBS):
    """Resolve an integer or percentage; cap at the available logical CPUs."""
    n = available_cpus()
    value = str(jobs).strip()
    if value.endswith('%'):
        try:
            percent = float(value[:-1])
        except ValueError:
            raise ValueError(f'Invalid CPU percentage: {jobs!r}') from None
        if not isfinite(percent) or not 0 < percent <= 100:
            raise ValueError('CPU percentage must be > 0 and <= 100.')
        return max(1, floor(n * percent / 100))
    try:
        workers = int(value)
    except ValueError:
        raise ValueError(f'Invalid worker count: {jobs!r}; use an integer or percentage.') from None
    if workers < 1:
        raise ValueError('Number of workers must be >= 1.')
    return min(workers, n)


def _aligned_arrays(arrays):
    arrays = tuple(np.asarray(a) for a in arrays)
    if not arrays:
        raise ValueError('At least one array is required.')
    if any(a.shape != arrays[0].shape for a in arrays[1:]):
        raise ValueError('All input arrays must have the same shape.')
    return arrays


def iter_blocks(arrays, block_size, order='K'):
    """Yield aligned, read-only 1D blocks without flattening full input arrays.

    Positive block_size bounds the number of voxels per block. Zero explicitly
    uses whole arrays, which may require copies. Order K lets NumPy choose a
    common traversal based on strides; C and F force logical traversal order.
    Consume each block before advancing: iterator buffers may be reused.
    """
    arrays = _aligned_arrays(arrays)
    block_size = index(block_size)
    if block_size < 0:
        raise ValueError('block_size must be nonnegative.')
    if order not in ('K', 'C', 'F'):
        raise ValueError('order must be K, C or F.')
    if not arrays[0].size:
        return
    if block_size == 0:
        # Independently flattening in K order would misalign mixed-layout inputs.
        if order == 'K':
            # Choose the common logical order requiring the fewest copy bytes.
            c_bytes = sum(a.nbytes for a in arrays if not a.flags.c_contiguous)
            f_bytes = sum(a.nbytes for a in arrays if not a.flags.f_contiguous)
            common_order = 'F' if f_bytes < c_bytes else 'C'
        else:
            common_order = order
        blocks = tuple(a.ravel(order=common_order).view() for a in arrays)
        for block in blocks:
            block.flags.writeable = False
        yield blocks
        return
    with np.nditer(arrays, flags=['external_loop', 'buffered', 'zerosize_ok'],
                   op_flags=[['readonly']] * len(arrays), order=order,
                   buffersize=block_size) as iterator:
        for blocks in iterator:
            yield (blocks,) if len(arrays) == 1 else tuple(blocks)


def parallel_map(func, items, jobs=DEFAULT_JOBS, max_pending=None):
    """Yield (input index, result) in completion order with bounded submission.

    Tasks should be independent. Exceptions propagate; pending tasks are
    cancelled on early exit where possible. The caller can sort by index.
    """
    workers = resolve_jobs(jobs)
    limit = workers * 2 if max_pending is None else index(max_pending)
    if limit < 1:
        raise ValueError('max_pending must be >= 1.')
    if workers == 1:
        for i, item in enumerate(items):
            yield i, func(item)
        return
    source = iter(enumerate(items))
    with ThreadPoolExecutor(max_workers=workers) as executor:
        pending = {}
        def submit_one():
            try:
                i, item = next(source)
            except StopIteration:
                return
            pending[executor.submit(func, item)] = i
        try:
            for _ in range(limit):
                submit_one()
                if len(pending) < _ + 1:
                    break
            while pending:
                done, _ = wait(pending, return_when=FIRST_COMPLETED)
                for future in done:
                    i = pending.pop(future)
                    result = future.result()
                    submit_one()
                    yield i, result
        finally:
            for future in pending:
                future.cancel()


def _section_axis(arrays, workers, order):
    """Prefer slow-stride axes with enough slices for the workers."""
    shape = arrays[0].shape
    candidates = [i for i, n in enumerate(shape) if n > 1]
    if not candidates:
        return None
    enough = [i for i in candidates if shape[i] >= workers]
    if enough:
        candidates = enough
    else:
        largest = max(shape[i] for i in candidates)
        candidates = [i for i in candidates if shape[i] == largest]
    if order == 'C':
        return min(candidates)
    if order == 'F':
        return max(candidates)
    # Rank slower axes in each array, weighting by bytes per voxel. This is a
    # locality heuristic, not a guarantee of the fastest traversal.
    def score(axis):
        return sum(a.itemsize * sum(abs(s) < abs(a.strides[axis])
                                    for s in a.strides) for a in arrays)
    return max(candidates, key=lambda i: (score(i), shape[i]))


def parallel_block_reduce(arrays, block_func, init_func, reduce_func,
                          block_size=250_000, jobs=DEFAULT_JOBS, order='K'):
    """Reduce aligned blocks with private worker accumulators.

    init_func() returns a fresh accumulator; block_func(acc, blocks) updates
    it in place; reduce_func(acc, partial) merges a worker's result in place.
    Inputs are shared views and must not be modified. Each worker gets one
    disjoint slab and processes it serially in bounded blocks. At most one
    future per worker is submitted; results merge in slab order, not completion
    order, for reproducibility at a fixed configuration. Floating-point sums
    may differ slightly between configurations. Empty inputs return init_func().
    Whole-array mode (block_size=0) deliberately bypasses the pool.
    """
    arrays = _aligned_arrays(arrays)
    block_size = index(block_size)
    if block_size < 0:
        raise ValueError('block_size must be nonnegative.')
    if order not in ('K', 'C', 'F'):
        raise ValueError('order must be K, C or F.')
    workers = resolve_jobs(jobs)
    if not arrays[0].size:
        return init_func()

    def run(views):
        acc = init_func()
        for blocks in iter_blocks(views, block_size, order):
            block_func(acc, blocks)
        return acc

    if block_size == 0 or workers == 1 or arrays[0].size <= block_size:
        return run(arrays)
    # Avoid more workers than nominal blocks; partition along one axis using
    # views (no advanced indexing or full-volume copies).
    workers = min(workers, (arrays[0].size + block_size - 1) // block_size)
    axis = _section_axis(arrays, workers, order)
    if axis is None:
        return run(arrays)
    length = arrays[0].shape[axis]
    workers = min(workers, length)
    if workers <= 1:
        return run(arrays)

    def section(i):
        selection = [slice(None)] * arrays[0].ndim
        selection[axis] = slice(i * length // workers, (i + 1) * length // workers)
        return tuple(a[tuple(selection)] for a in arrays)

    partials = [None] * workers
    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = {executor.submit(run, section(i)): i for i in range(workers)}
        try:
            for future in as_completed(futures):
                partials[futures[future]] = future.result()
        except BaseException:
            for future in futures:
                future.cancel()
            raise
    acc = partials[0]
    for partial in partials[1:]:
        reduce_func(acc, partial)
    return acc
