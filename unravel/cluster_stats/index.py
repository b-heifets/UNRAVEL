#!/usr/bin/env python3

"""
Use ``cstats_index`` (``ci``) from UNRAVEL to create an index of selected clusters (all by default) from a given NIfTI image.

Outputs:
    - path/valid_clusters/rev_cluster_index_valid_clusters.nii.gz
    - path/valid_clusters/cluster_``*``_sunburst.csv

Note:
    - Default csv: UNRAVEL/unravel/core/csvs/sunburst_IDPath_Abbrv.csv
    - CCFv3-2020_info.csv or CCFv3-2017_info.csv

Usage
-----
    cstats_index -i path/rev_cluster_index.nii.gz [-ids 1 2 3] [-a atlas/atlas_CCFv3_2020_30um.nii.gz] [-vcd valid_clusters_dir] [-rgb] [-scsv sunburst_IDPath_Abbrv.csv] [-in CCFv3-2020_info.csv] [-v]
"""

from pathlib import Path
import nibabel as nib
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from rich import print
from rich.traceback import install

from unravel.cluster_stats.sunburst import sunburst
from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM
from unravel.core.config import Configuration
from unravel.core.utils import log_command, verbose_start_msg, verbose_end_msg


def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)

    reqs = parser.add_argument_group('Required arguments')
    reqs.add_argument('-i', '--cluster_idx', help='Path to the reverse cluster index NIfTI file.', required=True, action=SM)

    opts = parser.add_argument_group('Optional args')
    opts.add_argument('-ids', '--valid_cluster_ids', help='Cluster IDs to include. Default: all nonzero IDs', nargs='*', type=int, action=SM)
    opts.add_argument('--quantified', action='store_true', help='Use quantified rather than valid cluster output names')
    opts.add_argument('-f', '--force', action='store_true', help='Regenerate existing index and sunburst outputs')
    opts.add_argument('-vcd', '--valid_clusters_dir', help='path/name_of_the_output_directory. Default: valid_clusters', default='_valid_clusters', action=SM)
    opts.add_argument('-a', '--atlas', help='path/atlas.nii.gz. Default: atlas/atlas_CCFv3_2020_30um.nii.gz', default='atlas/atlas_CCFv3_2020_30um.nii.gz', action=SM)
    opts.add_argument('-rgb', '--output_rgb_lut', help='Output sunburst_RGBs.csv if flag provided (for Allen brain atlas coloring)', action='store_true')
    opts.add_argument('-scsv', '--sunburst_csv', help='CSV name or path/name.csv. Default: sunburst_IDPath_Abbrv.csv', default='sunburst_IDPath_Abbrv.csv', action=SM)
    opts.add_argument('-in', '--info', help='CSV name or path/name.csv. Default: CCFv3-2020_info.csv', default='CCFv3-2020_info.csv', action=SM)

    general = parser.add_argument_group('General arguments')
    general.add_argument('-v', '--verbose', help='Increase verbosity. Default: False', action='store_true', default=False)

    return parser.parse_args()

# TODO: Look into consolidating csvs 
# TODO: make default for -ids all clusters. Perhaps make this less specific to valid cluster and more general.
# TODO: Run `legend` in the output dir

def generate_sunburst(cluster, img, atlas, xyz_res_in_um, data_type, output_dir, sunburst_csv_path, info_csv_path, output_rgb_lut):
    """Generate a sunburst plot for a given cluster.
    
    Args:
        - cluster (int): the cluster ID.
        - img (ndarray): the input image ndarray.
        - atlas (ndarray): the atlas ndarray.
        - atlas_res_in_um (tuple): the atlas resolution in microns. For example, (25, 25, 25)
        - data_type (type): the data type of the image.
        - output_dir (Path): the output directory.
    """
    mask = (img == cluster)
    if np.any(mask):
        cluster_image = np.where(mask, cluster, 0).astype(data_type)
        cluster_sunburst_path = output_dir / f'cluster_{cluster}_sunburst.csv'
        sunburst_df = sunburst(cluster_image, atlas, xyz_res_in_um, cluster_sunburst_path, sunburst_csv_path, info_csv_path, output_rgb_lut)


@log_command
def main():
    install()
    args = parse_args()
    Configuration.verbose = args.verbose
    verbose_start_msg()

    output_dir = Path(args.valid_clusters_dir)
    output_dir.mkdir(exist_ok=True, parents=True)
    output_image_path = output_dir / str(Path(args.cluster_idx).name).replace('.nii.gz', f'_{output_dir.name}.nii.gz')
    if output_image_path.exists() and not args.force:
        print(f"\n    {output_image_path.name} already exists. Skipping.")
        return

    # Load the cluster index and set the data type
    nii = nib.load(args.cluster_idx)
    img = np.asanyarray(nii.dataobj)
    if img.ndim != 3 or not np.isfinite(img).all() or np.any(img < 0) or np.any(img != np.floor(img)):
        raise ValueError('Cluster map must contain nonnegative integer labels in 3D.')
    ids = np.unique(img).astype(int)
    ids = ids[ids > 0]
    args.valid_cluster_ids = list(ids) if args.valid_cluster_ids is None else list(dict.fromkeys(args.valid_cluster_ids))
    if not args.valid_cluster_ids or not set(args.valid_cluster_ids) <= set(ids):
        raise ValueError('No selected clusters or requested IDs absent from map.')
    max_cluster_id = int(img.max())
    if max_cluster_id > np.iinfo(np.uint32).max:
        raise ValueError('Cluster IDs exceed uint32.')
    data_type = np.uint8 if max_cluster_id <= 255 else np.uint16 if max_cluster_id <= 65535 else np.uint32
    img = img.astype(data_type)
    
    # Load the atlas and get the resolution in microns
    atlas_nii = nib.load(args.atlas)
    atlas = np.asanyarray(atlas_nii.dataobj)
    if atlas.shape != img.shape or not np.allclose(atlas_nii.affine, nii.affine, rtol=1e-5, atol=1e-4):
        raise ValueError('Cluster map and atlas grids differ.')
    atlas_res = atlas_nii.header.get_zooms() # (x, y, z) in mm
    xyz_res_in_um = np.asarray(atlas_res[:3]) * 1000
    
    if args.force:
        for file in output_dir.glob('cluster_*_sunburst.csv'):
            file.unlink()

    # Write selected cluster indices to a file
    prefix = 'quantified_clusters' if args.quantified else 'valid_clusters'
    with open(output_dir / f'{prefix}.txt', 'w') as file:
        file.write(' '.join(map(str, args.valid_cluster_ids)))
    
    # Generate the valid cluster index
    valid_cluster_index = np.zeros_like(img, dtype=data_type)
    for cluster in args.valid_cluster_ids:
        valid_cluster_index = np.where(img == cluster, cluster, valid_cluster_index)
    
    # Parallel processing of sunburst plots
    with ThreadPoolExecutor() as executor:
        futures = [executor.submit(generate_sunburst, cluster, img, atlas, xyz_res_in_um, data_type, output_dir, args.sunburst_csv, args.info, False) for cluster in args.valid_cluster_ids]
        for future in futures:
            future.result()  # Wait for all threads to complete

    print(f'    Saved valid cluster index: {output_image_path}')
    header = nii.header.copy()
    header.set_data_dtype(data_type)
    nib.save(nib.Nifti1Image(valid_cluster_index, nii.affine, header), output_image_path)
    
    # Generate the sunburst plot for the valid cluster index
    sunburst_df = sunburst(valid_cluster_index, atlas, xyz_res_in_um, output_dir / f'{prefix}_sunburst.csv', args.sunburst_csv, args.info, args.output_rgb_lut)

    print(sunburst_df)

    verbose_end_msg()


if __name__ == '__main__':
    main()