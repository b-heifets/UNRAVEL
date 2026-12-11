#!/usr/bin/env python3

"""
Use ``cstats_fdr_range`` (``cstats_fr``) to output tested FDR q values
that yield at least one cluster meeting the minimum extent.

The FDR-adjusted 1-p map is computed once in a temporary directory.
Each q is evaluated with FSL cluster, using 6-neighbor connectivity.
No images are retained. By default there is no additional raw p cutoff.
Use -pmax 0.05 to retain the former strict uncorrected p cutoff.

Next command:
    - ``cstats_fdr`` with the reported q values and the same -ms.

Usage:
------
    cstats_fr -i path/vox_p_tstat1.nii.gz -mas path/mask.nii.gz [-q 0.01 0.05 0.1 0.2] [-ms 100] [-pmax 0.05] [-th 4] [-v]
"""

import concurrent.futures
from pathlib import Path
from tempfile import TemporaryDirectory

from rich import print
from rich.traceback import install

from unravel.cluster_stats.fdr import cluster_table, run_fdr
from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM
from unravel.core.config import Configuration
from unravel.core.utils import log_command, verbose_start_msg, verbose_end_msg


def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)
    q_values_default = [0.00001, 0.00005, 0.0001, 0.0005, 0.001, 0.005, 0.01, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99, 0.999, 0.9999]

    reqs = parser.add_argument_group('Required arguments')
    reqs.add_argument('-i', '--input', help='path/p_value_map.nii.gz', required=True, action=SM)
    reqs.add_argument('-mas', '--mask', help='path/mask.nii.gz', required=True, action=SM)

    opts = parser.add_argument_group('Optional args')
    opts.add_argument('-q', '--q_values', help='Space-separated list of q values. Default: grid from 0.00001 to 0.9999.', nargs='*', default=q_values_default, type=float, action=SM)
    opts.add_argument('-ms', '--min_size', help='Minimum cluster size in voxels. Default: 100', default=100, type=int, action=SM)
    opts.add_argument('-pmax', '--max_p', help='Strict upper limit on the uncorrected p-value threshold. Default: 0.05. Set to 1 to effectively disable this filter.', default=0.05, type=float, action=SM)
    opts.add_argument('-th', '--threads', help='Concurrent cluster checks. Default: 4', default=4, type=int, action=SM)

    general = parser.add_argument_group('General arguments')
    general.add_argument('-v', '--verbose', help='Increase verbosity. Default: False', action='store_true', default=False)
    return parser.parse_args()


def has_retained_clusters(table, min_size):
    """Read the index and voxel count columns from the FSL cluster table."""
    header_seen = False
    for line in table.splitlines():
        fields = line.split()
        if fields[:3] == ['Cluster', 'Index', 'Voxels']:
            header_seen = True
            continue
        if header_seen and len(fields) >= 2:
            try:
                index, size = int(fields[0]), int(fields[1])
            except ValueError:
                continue
            if index > 0 and size >= min_size:
                return True
    if not header_seen:
        raise RuntimeError(f"Unexpected FSL cluster table:\n{table}")
    return False


def fdr_range(input_path, mask_path, q_values, min_size=100, threads=4, max_p=0.05):
    """Return sorted tested q values yielding clusters (and passing optional p cap)."""
    qs = sorted(set(q_values))
    if any(not 0 < q < 1 for q in qs):
        raise ValueError("q must be between 0 and 1 (exclusive).")
    if min_size < 1 or threads < 1:
        raise ValueError("Minimum cluster size and thread count must be positive.")
    if max_p is not None and not 0 < max_p <= 1:
        raise ValueError("max_p must be greater than 0 and at most 1.")
    if not qs:
        return []

    with TemporaryDirectory(prefix='cstats_fdr_range_') as tmp:
        adjusted = Path(tmp) / 'adjusted_1-p.nii.gz'
        # The adjusted map (-a) does not depend on the q supplied to FSL.
        run_fdr(input_path, mask_path, qs[0], adjusted)

        def check(q):
            table = cluster_table(adjusted, min_size, 1 - q)
            if not has_retained_clusters(table, min_size):
                return False
            if max_p is not None:
                threshold, _ = run_fdr(input_path, mask_path, q)
                # A stored p of zero may represent finite-precision rounding.
                # The actual nonempty cluster test above resolves the ambiguity.
                return 0 <= threshold < max_p
            return True

        with concurrent.futures.ThreadPoolExecutor(max_workers=min(threads, len(qs))) as executor:
            return [q for q, keep in zip(qs, executor.map(check, qs)) if keep]


@log_command
def main():
    install()
    args = parse_args()
    Configuration.verbose = args.verbose
    verbose_start_msg()

    qs = fdr_range(args.input, args.mask, args.q_values, args.min_size, args.threads, args.max_p)
    print(' '.join(str(q) for q in qs))

    verbose_end_msg()


if __name__ == '__main__':
    main()
