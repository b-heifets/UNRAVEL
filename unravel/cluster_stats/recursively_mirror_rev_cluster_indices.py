#!/usr/bin/env python3

"""
Use ``cstats_mirror_indices`` (``mirror_ci``) from UNRAVEL to mirror unilateral cluster indices. Use --bilateral to save one map retaining the same IDs on both sides.

Note:
    - Use an explicit pattern for refined indices from ``zc`` or ``zcb``. The default selects original indices.
    - Use -ax 2 and -s 0 for the CCFv3 2020 atlas.
    - Use -ax 0 and -s 2 for the 25 um Gubra atlas (deprecated).

Next command:
    - ``cstats_quantification`` to quantify clusters in tissue space. Do not mirror already bilateral maps.

Usage:
------
    cstats_mirror_indices -m RH [-i glob_pattern] [-ax 2] [-s 0] [--bilateral]
    mirror_ci -m RH -i "**/*_cluster_mean_concordant.nii.gz" --bilateral
"""

import numpy as np
import nibabel as nib
import shutil
from pathlib import Path
from rich import print
from rich.traceback import install
from concurrent.futures import ThreadPoolExecutor

from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM
from unravel.core.config import Configuration
from unravel.core.utils import log_command, match_files, verbose_start_msg, verbose_end_msg
from unravel.voxel_stats.mirror import mirror

def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)

    reqs = parser.add_argument_group('Required arguments')
    reqs.add_argument('-m', '--mas_side', help='Side of the brain corresponding to the mask used for ``vstats`` and ``cstats_fdr`` (RH or LH)', choices=['RH', 'LH'], required=True, action=SM)

    opts = parser.add_argument_group('Optional args')
    opts.add_argument('-i', '--input', help='Glob pattern(s) to match files. Default (recursive): **/*rev_cluster_index.nii.gz', default='**/*rev_cluster_index.nii.gz', nargs='*', action=SM)
    opts.add_argument('--bilateral', action='store_true', help='Save one bilateral map instead of separate LH/RH maps')
    opts.add_argument('-ax', '--axis', help='Axis to flip the image along. Default: 2', default=2, type=int, action=SM)
    opts.add_argument('-s', '--shift', help='Number of voxels to shift content after flipping. Default: 0', default=0, type=int, action=SM)

    general = parser.add_argument_group('General arguments')
    general.add_argument('-v', '--verbose', help='Increase verbosity. Default: False', action='store_true', default=False)

    return parser.parse_args()

# TODO: consider using rglob (**/* might not work if shell is not expanding the globstar [**])


def bilateral_index(img, mirrored):
    """Combine label maps without summing IDs or silently accepting overlap."""
    if img.shape != mirrored.shape:
        raise ValueError('Mirrored image shape differs from original.')
    if np.any((img != 0) & (mirrored != 0)):
        raise ValueError('Original and mirrored labels overlap; check hemisphere, axis and shift.')
    return np.where(img != 0, img, mirrored)


def process_file(file_path, args):
    if not file_path.is_file():
        raise FileNotFoundError(file_path)
    basename = file_path.name.removesuffix('.nii.gz')
    if basename.endswith(('_LH', '_RH', '_bilateral')):
        raise ValueError(f'Use the original unilateral map, not {file_path.name}.')
    nii = nib.load(str(file_path))
    img = np.asanyarray(nii.dataobj)
    if img.ndim != 3 or not np.isfinite(img).all() or np.any(img < 0) or np.any(img != np.floor(img)):
        raise ValueError(f'Expected a 3D nonnegative integer label map: {file_path}')
    if not np.any(img):
        raise ValueError(f'Empty cluster map: {file_path}')
    mirrored = mirror(img, axis=args.axis, shift=args.shift)
    ids = np.unique(img[img > 0])
    if not np.array_equal(ids, np.unique(mirrored[mirrored > 0])) or np.count_nonzero(img) != np.count_nonzero(mirrored):
        message = f'Mirroring lost labels or voxels: {file_path}; check shift and axis.'
        if args.bilateral:
            raise ValueError(message)
        print(f'[yellow]{message}[/yellow]')
    def save(data, suffix):
        path = file_path.parent / f'{basename}_{suffix}.nii.gz'
        nib.save(nib.Nifti1Image(data, nii.affine, nii.header.copy()), path)
        print(f'    Saved {path}')
    if args.bilateral:
        save(bilateral_index(img, mirrored), 'bilateral')
    else:
        shutil.copy(file_path, file_path.parent / f'{basename}_{args.mas_side}.nii.gz')
        save(mirrored, 'LH' if args.mas_side == 'RH' else 'RH')

@log_command
def main():
    install()
    args = parse_args()
    Configuration.verbose = args.verbose
    verbose_start_msg()

    files = list(dict.fromkeys(p.resolve() for p in match_files(args.input)))
    with ThreadPoolExecutor() as executor:
        list(executor.map(lambda file: process_file(file, args), files))

    verbose_end_msg()
    

if __name__ == '__main__':
    main()