#!/usr/bin/env python3

"""
Use ``cstats_clusters`` (``clusters``) from UNRAVEL to make a cluster
index image from a .nii.gz image.

Notes:
    - Uses the cluster command from FSL and reverses the cluster IDs
      so that the largest cluster is 1, the second largest is 2, etc.
    - If no clusters survive the threshold and minimum cluster size,
      prints a warning without creating an output directory or files.

Usage
-----
    cstats_clusters -i path/image.nii.gz [-ms 100] [-t 1]
    [-o path/image_rev_cluster_index.nii.gz] [-v]
"""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import nibabel as nib
from rich import print as rprint
from rich.traceback import install

from unravel.cluster_stats.fdr import cluster_index, reverse_clusters
from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM
from unravel.core.config import Configuration
from unravel.core.utils import log_command, verbose_start_msg, verbose_end_msg


def parse_args():
    parser = RichArgumentParser(
        formatter_class=SuppressMetavar,
        add_help=False,
        docstring=__doc__,
    )

    reqs = parser.add_argument_group('Required arguments')
    reqs.add_argument(
        '-i', '--input',
        help='path/image.nii.gz',
        required=True,
        action=SM,
    )

    opts = parser.add_argument_group('Optional args')
    opts.add_argument(
        '-ms', '--min_size',
        help='Min cluster size in voxels. Default: 100',
        default=100,
        type=int,
        action=SM,
    )
    opts.add_argument(
        '-t', '--threshold',
        help='Threshold for cluster formation. Default: 1',
        default=1,
        type=float,
        action=SM,
    )
    opts.add_argument(
        '-o', '--output',
        help='path/image_rev_cluster_index.nii.gz',
        default=None,
        action=SM,
    )

    general = parser.add_argument_group('General arguments')
    general.add_argument(
        '-v', '--verbose',
        help='Increase verbosity. Default: False',
        default=False,
        action='store_true',
    )

    return parser.parse_args()

# TODO: Some code here is redundant with code in fdr.py. Refactor to avoid redundancy.

@log_command
def main():
    install()
    args = parse_args()
    Configuration.verbose = args.verbose
    verbose_start_msg()

    output = Path(
        args.output if args.output else
        args.input.replace('.nii.gz', '_rev_cluster_index.nii.gz')
    )

    # Generate the initial cluster index in a temporary directory.
    # Do not create the requested output directory yet.
    with TemporaryDirectory(prefix='unravel_clusters_') as tmpdir:
        temp_output = str(Path(tmpdir) / 'cluster_index.nii.gz')

        cluster_info = cluster_index(
            args.input,
            args.min_size,
            args.threshold,
            temp_output,
        )

        # Load the temporary cluster index.
        cluster_index_nii = nib.load(temp_output)
        cluster_index_img = np.asanyarray(
            cluster_index_nii.dataobj
        ).squeeze()

        max_cluster_id = int(cluster_index_img.max())

        # Skip output creation if no clusters survived.
        if max_cluster_id == 0:
            rprint(
                f"[yellow]Warning: No clusters survived for "
                f"{args.input} "
                f"(threshold={args.threshold:g}, "
                f"min_size={args.min_size} voxels). "
                f"No outputs saved.[/yellow]"
            )
            verbose_end_msg()
            return

        # Use the smallest supported unsigned integer data type.
        data_type = (
            np.uint8 if max_cluster_id < 256 else
            np.uint16 if max_cluster_id < 65536 else
            np.uint32
        )
        cluster_index_img = cluster_index_img.astype(data_type)

        # Only create the output directory if clusters survived.
        output.parent.mkdir(parents=True, exist_ok=True)

        # Reverse cluster IDs and save the final cluster index.
        reverse_clusters(
            cluster_index_img,
            str(output),
            data_type,
            cluster_index_nii,
        )

        # Save cluster information.
        if str(output).endswith('_rev_cluster_index.nii.gz'):
            cluster_info_path = str(output).replace(
                '_rev_cluster_index.nii.gz',
                '_cluster_info.txt',
            )
        else:
            cluster_info_path = str(output).replace(
                '.nii.gz',
                '_cluster_info.txt',
            )

        with open(cluster_info_path, 'w') as f:
            f.write(cluster_info)

    verbose_end_msg()


if __name__ == '__main__':
    main()