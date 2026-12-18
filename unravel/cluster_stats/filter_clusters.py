#!/usr/bin/env python3

"""
Use ``cstats_filter_clusters`` (``filter_clusters``) from UNRAVEL to keep or drop clusters in a NIfTI image.

Specify either -d or -k. Retained clusters keep their original IDs.

Usage:
------
    cstats_filter_clusters -i clusters.nii.gz -d 1 3 5 [-o filtered.nii.gz] [-v]
    cstats_filter_clusters -i clusters.nii.gz -k 2 4 6 [-o selected.nii.gz] [-v]
"""

import numpy as np
import nibabel as nib
from pathlib import Path
from rich import print
from rich.traceback import install

from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM
from unravel.core.config import Configuration
from unravel.core.utils import log_command, verbose_start_msg, verbose_end_msg


def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)

    reqs = parser.add_argument_group('Required arguments')
    reqs.add_argument('-i', '--input', help='Path to the cluster index image.', required=True, action=SM)

    selection = reqs.add_mutually_exclusive_group(required=True)
    selection.add_argument('-d', '--drop_clusters', help='Space-separated list of cluster IDs to drop.', nargs='*', type=int, action=SM)
    selection.add_argument('-k', '--keep_clusters', help='Space-separated list of cluster IDs to keep.', nargs='*', type=int, action=SM)

    opts = parser.add_argument_group('Optional arguments')
    opts.add_argument('-o', '--output', help='Output NIfTI path. Default: append _dropped or _kept to the input stem.', action=SM)

    general = parser.add_argument_group('General arguments')
    general.add_argument('-v', '--verbose', help='Increase verbosity.', action='store_true', default=False)

    args = parser.parse_args()
    if not (args.drop_clusters or args.keep_clusters):
        parser.error('Provide at least one cluster ID after -d or -k.')

    return args


@log_command
def main():
    install()
    args = parse_args()
    Configuration.verbose = args.verbose
    verbose_start_msg()

    # Set the output path
    source = Path(args.input).expanduser()
    keep = args.keep_clusters is not None
    clusters = args.keep_clusters if keep else args.drop_clusters
    suffix = '_kept' if keep else '_dropped'
    ext = '.nii.gz' if source.name.endswith('.nii.gz') else '.nii'
    output = Path(args.output).expanduser() if args.output else source.with_name(source.name.removesuffix(ext) + suffix + ext)

    if not output.name.endswith(('.nii', '.nii.gz')):
        raise ValueError('Output must end in .nii or .nii.gz.')
    if source.resolve() == output.resolve() or (output.exists() and source.samefile(output)):
        raise ValueError('Output must differ from the input image.')

    # Validate cluster IDs before filtering
    nii = nib.load(source)
    img = np.array(nii.dataobj, copy=True)
    if img.ndim != 3 or img.dtype.kind not in 'iuf' or img.min() < 0:
        raise ValueError('Expected a 3D cluster index with nonnegative integer labels.')
    if img.dtype.kind == 'f' and (not np.isfinite(img).all() or not np.equal(img, np.trunc(img)).all()):
        raise ValueError('Cluster labels must be finite integers.')
    if min(clusters) <= 0:
        raise ValueError('Cluster IDs must be positive. Zero is background.')

    labels = np.unique(img[img != 0])
    missing = sorted(set(clusters) - set(labels))
    if missing:
        raise ValueError(f'Cluster IDs absent from input: {missing}')

    # Zero excluded voxels without renumbering the remaining clusters
    img[np.isin(img, clusters, invert=keep)] = 0

    # Save the filtered image
    output.parent.mkdir(parents=True, exist_ok=True)
    new_nii = type(nii)(img, nii.affine, nii.header.copy())
    new_nii.set_data_dtype(img.dtype)
    new_nii.header.set_slope_inter(1, 0)
    new_nii.header['cal_min'], new_nii.header['cal_max'] = 0, img.max()
    nib.save(new_nii, output)

    if args.verbose:
        retained = len(set(clusters)) if keep else len(labels) - len(set(clusters))
        print(f'    Retained {retained} of {len(labels)} clusters.')

    print(f'    Saved {output}')
    verbose_end_msg()


if __name__ == '__main__':
    main()
