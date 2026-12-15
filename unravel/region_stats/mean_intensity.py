#!/usr/bin/env python3
"""Quantify mean voxel intensity in each atlas region (raw intensity or z-score).

Usage:
    rstats_mean_intensity -i '*.nii.gz' -a atlas.nii.gz [-mas brain_mask.nii.gz] [-r 12 34] [-mn z]

- Default measure intensity writes legacy directory rstats_mean_intensity/.
- -mn z writes regional_mean_z/; outputs always contain generic and legacy columns.
- The same ROI index is reused for all samples; absent regions are not fabricated as zeros.
"""
import csv
from pathlib import Path
import nibabel as nib
import numpy as np
from rich.traceback import install
from unravel.core.config import Configuration
from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM
from unravel.core.utils import log_command, match_files, verbose_start_msg, verbose_end_msg
from unravel.core.mean_intensity_common import (
    prepare_roi_index, roi_mean_rows, validate_measure_name, write_measure_manifest,
)
from unravel.voxel_stats.apply_mask import load_mask


def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)
    req = parser.add_argument_group('Required arguments')
    req.add_argument('-i', '--input', required=True, nargs='+', action=SM,
                     help='Paths or patterns for atlas-space 3D NIfTI samples.')
    req.add_argument('-a', '--atlas', required=True, action=SM,
                     help='Registered atlas label NIfTI.')
    opt = parser.add_argument_group('Optional arguments')
    opt.add_argument('-r', '--regions', nargs='*', type=int, action=SM,
                     help='Region IDs; default all present in atlas and mask.')
    opt.add_argument('-mas', '--masks', nargs='*', action=SM,
                     help='Optional additional spatial mask(s), intersected.')
    opt.add_argument('-mn', '--measure-name', default='intensity', action=SM,
                     help='Short output tag e.g. intensity or z (default intensity).')
    general = parser.add_argument_group('General arguments')
    general.add_argument('-v', '--verbose', action='store_true', default=False)
    return parser.parse_args()


def _read_integer_atlas(path):
    nii = nib.load(str(path))
    if len(nii.shape) != 3:
        raise ValueError('Atlas must be 3D')
    atlas = np.asanyarray(nii.dataobj)
    if not np.issubdtype(atlas.dtype, np.integer):
        # Do not use float32: it can silently corrupt large Allen CCF label IDs.
        atlas = nii.get_fdata(dtype=np.float64)
        if not np.all(np.isfinite(atlas)) or not np.all(atlas == np.rint(atlas)):
            raise ValueError('Atlas must contain finite integer-valued region IDs')
        atlas = atlas.astype(np.int64)
    return atlas, nii


def _aligned(nii, reference, name):
    if nii.shape != reference.shape or not np.allclose(nii.affine, reference.affine,
                                                       rtol=1e-5, atol=1e-4):
        raise ValueError(f'{name} shape/affine is not aligned with the atlas')


def calculate_mean_intensity(atlas, image, regions=None, verbose=False):
    """Backward-compatible helper; returns {region ID: mean} for present regions."""
    ix = prepare_roi_index(atlas, allowed_primary=regions)
    rows = roi_mean_rows(image, ix, primary_name='region_ID')
    return {r['region_ID']: r['mean_intensity'] for r in rows}


def write_to_csv(rows, output):
    """Generic columns plus original rstats columns for older downstream tools."""
    with Path(output).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=[
            'Region_Intensity', 'Mean_Intensity', 'region_ID', 'n_voxels', 'mean_intensity'
        ])
        writer.writeheader()
        for r in rows:
            writer.writerow({
                'Region_Intensity': r['region_ID'], 'Mean_Intensity': r['mean_intensity'],
                'region_ID': r['region_ID'], 'n_voxels': r['n_voxels'],
                'mean_intensity': r['mean_intensity']
            })


@log_command
def main():
    install()
    args = parse_args()
    Configuration.verbose = args.verbose
    verbose_start_msg()
    measure = validate_measure_name(args.measure_name)
    atlas, ref = _read_integer_atlas(args.atlas)
    masks = []
    for path in match_files(args.masks) if args.masks else []:
        nii = nib.load(str(path))
        _aligned(nii, ref, f'Mask {path}')
        masks.append(np.asarray(load_mask(path), dtype=bool))
    mask = np.logical_and.reduce(masks) if masks else None
    index = prepare_roi_index(atlas, allowed_primary=args.regions, mask=mask)
    out = Path('rstats_mean_intensity' if measure == 'intensity' else f'regional_mean_{measure}')
    out.mkdir(parents=True, exist_ok=True)
    write_measure_manifest(out, measure, analysis_type='region',
                           atlas=str(Path(args.atlas).resolve()), n_rois=len(index.counts))
    for path in match_files(args.input):
        if not str(path).endswith('.nii.gz'):
            continue
        nii = nib.load(str(path))
        _aligned(nii, ref, f'Image {path}')
        img = nii.get_fdata(dtype=np.float32)
        rows = roi_mean_rows(img, index, primary_name='region_ID')
        output = out / (Path(path).name[:-7] + '.csv')
        write_to_csv(rows, output)
        if args.verbose:
            print(f'    Saved {len(rows)} region means: {output}')
    print(f'    Regional mean {measure} results: {out}')
    verbose_end_msg()


if __name__ == '__main__':
    main()
