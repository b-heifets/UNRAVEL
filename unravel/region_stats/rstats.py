#!/usr/bin/env python3

"""
Use ``rstats`` from UNRAVEL to quantify region-wise metrics in an atlas.

Supported metrics:
    - counts
    - region_volumes
    - cell_densities
    - label_volumes
    - label_densities
    - mean
    - mean_in_seg (also calculates mean unless --seg-only is used)

Prereqs: 
    - ``reg_prep``, ``reg``, and optionally ``seg_ilastik``

Inputs:
    - For counts / cell_densities / label_volumes / label_densities:
        - rel_path/segmentation_image.nii.gz (can be glob pattern)
    - For mean / mean_in_seg:
        - rel_path/intensity_image (e.g., .nii.gz, .tif, .ome.tif, .czi, .zarr, .h5, or dir of tifs)
    - rel_path/native_atlas_split.nii.gz (use this -a if this exists from ``warp_to_native``; otherwise, use -m to warp atlas to native space)

Outputs:
    - CSV files in ./sample??/<output_dir>/ (default: regional_stats)
    - CSV naming: <condition>_sample??__<tag1>__<tag2>__regional_<metric>.csv
    - Tags default to the intensity and/or segmentation image basenames (without image extensions). Atlas-only volumes have no automatic tag.
    - Use -tag to supply custom tags; each automatic tag is limited to 32 characters. Custom tags apply to both mean outputs in a combined run.
    - mean_in_seg also calculates mean unless --seg-only is supplied. Existing outputs are skipped independently.
    - Mean calculations use threaded blocks (-bs 250000, -j 50% by default). Use -j 1 for serial blocks or -bs 0 for serial full-array mode.
    - For mean-based metrics, CSVs include both a support column (voxel count in region or regional segmentation) and the mean intensity column (e.g., mean intensity in the region or mean intensity in the segmentation mask within the region)

Note: 
    - Default csv: UNRAVEL/unravel/core/csvs/CCFv3-2020__regionID_side_IDpath_region_abbr.csv
    - Columns in region info CSV: Region_ID, Side, ID_Path, Region, Abbr
    - If using serial-2 photon data, use the --stpt flag to interleave blank slices to prevent cells from fusing across slices during counting

Next steps:
    - Use ``utils_agg_files`` to aggregate the CSVs from sample directories to the current directory
    - Use ``rstats_summary`` to summarize the results

Usage if the atlas is already in native space from ``warp_to_native``:
----------------------------------------------------------------------
    rstats -s rel_path/segmentation_image.nii.gz -a rel_path/native_atlas_split.nii.gz -c Saline --dirs sample14 sample36 [-2p] [-t cell_densities] [-md parameters/metadata.txt] [-cc 6] [-ro reg_outputs] [-fri autofl_50um_masked_fixed_reg_input.nii.gz] [-r 50] [-csv CCFv3-2020__regionID_side_IDpath_region_abbr.csv] [-mi] [-d list of paths] [-p sample??] [-v]

Usage if the native atlas is not available; it is not saved (faster):
---------------------------------------------------------------------
    rstats -s rel_path/segmentation_image.nii.gz -m path/atlas_split.nii.gz -c Saline --dirs sample14 sample36 [-2p] [-t cell_densities] [-md parameters/metadata.txt] [-cc 6] [-ro reg_outputs] [-fri autofl_50um_masked_fixed_reg_input.nii.gz] [-r 50] [-csv CCFv3-2020__regionID_side_IDpath_region_abbr.csv] [-mi] [-d list of paths] [-p sample??] [-v]

Usage for regional mean intensity and mean intensity within segmented voxels:
---------------------------------------------------------------------
    rstats -t mean_in_seg -s iba1_seg/iba1_seg_1.nii.gz -i iba1_rb20 -m path/atlas_split.nii.gz -c Saline -d <Path to dir with Saline samples>
"""

import cc3d
import numpy as np
import os
import re
import pandas as pd
from pathlib import Path
from rich import print
from rich.live import Live
from rich.traceback import install

from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM

from unravel.core.config import Configuration
from unravel.core.parallel import DEFAULT_JOBS, resolve_jobs, parallel_block_reduce
from unravel.core.img_io import load_3D_img, load_image_metadata_from_txt
from unravel.core.utils import get_pad_percent, log_command, verbose_start_msg, verbose_end_msg, print_func_name_args_times, initialize_progress_bar, get_samples
from unravel.warp.to_native import to_native


def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)

    reqs = parser.add_argument_group('Required arguments')
    reqs.add_argument('-c', '--condition', help='One word name for group (prepended to sample ID for rstats_summary)', required=True, action=SM)

    key_opts = parser.add_argument_group('Key options')
    key_opts.add_argument('-s', '--seg_img_path', help='rel_path/segmentation_image.nii.gz (can be glob pattern) for counts, label volumes/densities, or mean in the segmentation mask', action=SM)
    key_opts.add_argument('-a', '--atlas_path', help='rel_path/native_atlas_split.nii.gz (use this -a if this exists from ``warp_to_native``, otherwise use -m ; "split" == left label IDs increased by 20,000)', default=None, action=SM)
    key_opts.add_argument('-m', '--moving_img', help='path/atlas_image.nii.gz to warp from atlas space', default=None, action=SM)
    key_opts.add_argument('-t', '--type', help='Type of measurement (counts, region_volumes, cell_densities [default], label_volumes, label_densities, mean, or mean_in_seg)', default='cell_densities', choices=['counts', 'region_volumes', 'cell_densities', 'label_volumes', 'label_densities', 'mean', 'mean_in_seg'], action=SM)
    key_opts.add_argument('-2p', '--stpt', help='For serial-2 photon data, use this flag to interleave blank slices (prevents cells from fusing across slices during counting). Only use with -t <counts or cell_densities>.', action='store_true', default=False)

    opts = parser.add_argument_group('Optional arguments')
    opts.add_argument('-bs', '--block_size', type=int, default=DEFAULT_BLOCK_SIZE, help='Voxels per block for mean calculations. Default: 250000. Use 0 for sequential full-array processing (high RAM usage).', action=SM)
    opts.add_argument('-j', '--jobs', default=DEFAULT_JOBS, help='Worker threads for mean calculations: integer or percentage of available logical CPUs (e.g., 4, 25%, 100%). Default: 50%.', action=SM)
    opts.add_argument('--block-order', choices=['K', 'C', 'F'], default='K', help='Block traversal order: K (stride-aware, default), C or F.', action=SM)
    opts.add_argument('--seg-only', action='store_true', help='With mean_in_seg, calculate only the segmented mean rather than both means.')
    opts.add_argument('-tag', '--tag', nargs='*', default=None, help='Output filename tags. Default: automatically derived from input image names. Specify multiple tags separated by spaces. Custom tags are used for both outputs when calculating both means.', action=SM)
    opts.add_argument('-o', '--output_dir', help='Output subdirectory within each sample directory. Default: regional_stats', default='regional_stats', action=SM)
    opts.add_argument('-md', '--metadata', help='path/metadata.txt. Default: parameters/metadata.txt', default="parameters/metadata.txt", action=SM)
    opts.add_argument('-cc', '--connect', help='Connected component connectivity (6, 18, or 26). Default: 6', type=int, default=6, action=SM)
    opts.add_argument('-ro', '--reg_outputs', help="Name of folder w/ outputs from registration. Default: reg_outputs", default="reg_outputs", action=SM)
    opts.add_argument('-fri', '--fixed_reg_in', help='Fixed input for registration (reg). Default: autofl_50um_masked_fixed_reg_input.nii.gz', default="autofl_50um_masked_fixed_reg_input.nii.gz", action=SM)
    opts.add_argument('-r', '--reg_res', help='Resolution of registration inputs in microns. Default: 50', default='50',type=int, action=SM)
    opts.add_argument('-csv', '--csv_path', help='CSV name or path/name.csv. Default: CCFv3-2020__regionID_side_IDpath_region_abbr.csv', default='CCFv3-2020__regionID_side_IDpath_region_abbr.csv', action=SM)
    opts.add_argument('-pad', '--pad_percent', help='Padding percentage from ``reg``. Default: from parameters/pad_percent.txt or 0.25.', type=float, action=SM)
    opts.add_argument('-min', '--min_voxels', help='Minimum voxel count per connected component to keep (default: 1 keeps all)', type=int, default=1, action=SM)
    opts.add_argument('-i', '--intensity_img', help='rel_path/intensity image used for mean or mean_in_seg', default=None, action=SM)
    opts.add_argument('-ch', '--channel', help='Channel number for .czi images (loaded with -i) for mean or mean_in_seg. Default: 1', default=1, type=int, action=SM)

    compatibility = parser.add_argument_group('Compatibility options')
    compatibility.add_argument('-mi', '--miracl', help='Mode for compatibility (accounts for tif to nii reorienting)', action='store_true', default=False)

    general = parser.add_argument_group('General arguments')
    general.add_argument('-d', '--dirs', help='Paths to sample?? dirs and/or dirs containing them (space-separated) for batch processing. Default: current dir', nargs='*', default=None, action=SM)
    general.add_argument('-p', '--pattern', help='Pattern for directories to process. Default: sample??', default='sample??', action=SM)
    general.add_argument('-v', '--verbose', help='Increase verbosity. Default: False', action='store_true', default=False)

    return parser.parse_args()

# TODO: Using the sample_key.csv would be better for batch processing than using -c for the condition. Then `agg` and `prepend` can be used.
# TODO: Check other parameters of cc3d.connected_components to see if processing can be sped up (e.g., binary_image=True; may need to update cc3d first)

DEFAULT_BLOCK_SIZE = 250_000
MAX_AUTO_TAG_LENGTH = 32
IMAGE_SUFFIXES = ('.ome.tiff', '.ome.tif', '.ome.zarr', '.nii.gz', '.tiff', '.tif', '.nii', '.czi', '.zarr', '.hdf5', '.h5')
SEG_TYPES = {'counts', 'cell_densities', 'label_volumes', 'label_densities', 'mean_in_seg'}
MEAN_TYPES = {'mean', 'mean_in_seg'}


def resolve_input(sample_path, pattern):
    """Resolve an input without silently choosing between multiple matches."""
    matches = sorted(sample_path.glob(str(pattern)))
    if not matches:
        print(f"    No files match {pattern} in {sample_path}")
        return None
    if len(matches) > 1:
        raise SystemExit(f"Multiple inputs match {pattern!r} in {sample_path}: "
                         + ', '.join(str(p) for p in matches) + '. Specify a unique input.')
    return matches[0]


def automatic_tag(path, channel=None):
    """Derive a short filename tag from an image or TIFF directory."""
    name = path.name
    # TIFF directories retain their basename, even if it ends in an image suffix.
    # Zarr stores are directories but their extension is still stripped.
    for suffix in IMAGE_SUFFIXES:
        if name.lower().endswith(suffix) and (not path.is_dir() or suffix.endswith('.zarr')):
            name = name[:-len(suffix)]
            break
    tag = re.sub(r'[^A-Za-z0-9.-]+', '_', name).strip('_.-')
    if path.suffix.lower() == '.czi' and channel is not None:
        tag += f'_ch{channel}'
    if not tag or len(tag) > MAX_AUTO_TAG_LENGTH:
        raise SystemExit(f"Cannot derive a short tag from {path} (maximum {MAX_AUTO_TAG_LENGTH} characters). "
                         "Specify output tags with -tag, e.g. -tag 561.")
    return tag


def validate_tags(tags):
    """Keep double underscores reserved for separating filename components."""
    for tag in tags:
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', tag) or '__' in tag or tag.endswith('_'):
            raise SystemExit(f"Invalid output tag {tag!r}. Use letters, numbers, dots, hyphens or single underscores; "
                             "start with a letter or number and do not end with an underscore.")
    return tuple(tags)


def make_output_filename(sample_path, condition, metric, tags=()):
    """Build filenames consistently for all CSV writers and existence checks."""
    sample_id = f"{condition}_{sample_path.name}" if condition else sample_path.name
    return '__'.join((sample_id, *tags, metric)) + '.csv'


def get_atlas_region_at_coords(atlas, x, y, z):
    """"Get the ndarray atlas region intensity at the given coordinates"""
    return atlas[int(x), int(y), int(z)]

@print_func_name_args_times()
def count_cells_in_regions(sample_path, seg_img, atlas_img, connectivity, condition, region_info_df, stpt=False, min_voxels=1, output_dir_name='regional_stats', tags=()):
    """Count the number of cells in each region based on atlas region intensities
    
    Parameters:
    -----------
    - sample_path (Path): Path to the sample directory.
    - seg_img (ndarray): 3D numpy array with the segmented image.
    - atlas_img (ndarray): 3D numpy array with the atlas image.
    - connectivity (int): Connectivity for connected components. Options: 6, 18, or 26.
    - condition (str): Name of the group.
    - region_info_df (DataFrame): DataFrame with region information (Region_ID, Side, ID_Path, Region, Abbr).
    - stpt (bool): Whether to account for interleaved blank slices (adjustment for serial-2 photon data).
    - min_voxels (int): Minimum voxel count per connected component to keep (default: 1 keeps all).

    Returns:
    --------
    - region_counts_df (DataFrame): DataFrame with regional cell counts in the last column (Region_ID, Side, ID_Path, Region, Abbr, <condition>_<sample_name>).
    - region_ids (list): List of region IDs in the atlas.

    Output:
    -------
    - Saves the regional cell counts as a CSV file in the sample directory (./sample??/regional_stats/)
    """

    # Check that the image and atlas have the same shape
    if seg_img.shape != atlas_img.shape:
        raise ValueError(f"    [red1]Image and atlas have different shapes: {seg_img.shape} != {atlas_img.shape}")

    # If the data is big-endian, convert it to little-endian
    if seg_img.dtype.byteorder == '>':
        seg_img = seg_img.byteswap().newbyteorder()
    seg_img = seg_img.astype(np.uint8)

    labels_out, n = cc3d.connected_components(seg_img, connectivity=connectivity, out_dtype=np.uint32, return_N=True)

    print(f"\n    Total cell count: {n}\n")

    # Get cell coordinates from the labeled image
    print("    Getting cell coordinates")
    stats = cc3d.statistics(labels_out)

    # Convert the dictionary to a dataframe
    print("    Converting to dataframe")
    centroids = stats['centroids']

    # Drop the first row, which is the background
    centroids = np.delete(centroids, 0, axis=0)
    sizes = np.delete(stats['voxel_counts'], 0, axis=0)

    # Apply min_voxels threshold
    keep_mask = sizes >= min_voxels
    centroids = centroids[keep_mask]

    # Adjust z-coordinate if interleaving was applied
    if stpt:
        centroids[:, 2] /= 2.0

    # Convert the centroids ndarray to a dataframe
    centroids_df = pd.DataFrame(centroids, columns=['x', 'y', 'z'])
    
    # Get the region ID for each cell
    os.makedirs(sample_path / output_dir_name, exist_ok=True)
    centroids_df['Region_ID'] = centroids_df.apply(lambda row: get_atlas_region_at_coords(atlas_img, row['x'], row['y'], row['z']), axis=1)

    # Save the centroids as a CSV file
    sample_name = sample_path.name
    centroid_output_filename = make_output_filename(sample_path, condition, "cell_centroids", tags)
    centroids_df.to_csv(sample_path / output_dir_name / centroid_output_filename, index=False)

    # Count how many centroids are in each region
    print("    Counting cells in each region")
    region_counts_series = centroids_df['Region_ID'].value_counts()

    # Add column header to the region counts
    region_counts_series = region_counts_series.rename_axis('Region_ID').reset_index(name=f'{condition}_{sample_name}')

    # Merge the region counts into the region information dataframe
    region_counts_df = region_info_df.merge(region_counts_series, on='Region_ID', how='left')

    # After merging, fill NaN values with 0 for regions without any cells
    region_counts_df[f'{condition}_{sample_name}'].fillna(0, inplace=True)
    region_counts_df[f'{condition}_{sample_name}'] = region_counts_df[f'{condition}_{sample_name}'].astype(int)

    # Save the region counts as a CSV file
    output_filename = make_output_filename(sample_path, condition, "regional_cell_counts", tags)
    output_path = sample_path / output_dir_name / output_filename
    region_counts_df.to_csv(output_path, index=False)

    # Sort the dataframe by counts and print the top 10 with count > 0
    region_counts_df.sort_values(by=f'{condition}_{sample_name}', ascending=False, inplace=True)
    print(f"\n{region_counts_df[region_counts_df[f'{condition}_{sample_name}'] > 0].head(10)}\n")

    region_ids = region_info_df['Region_ID']

    print(f"    Saving region counts to {output_path}\n")

    return region_counts_df, region_ids


def calculate_regional_volumes(sample_path, atlas, region_ids, xy_res, z_res, condition, region_info_df, output_suffix='volumes', output_dir_name='regional_stats', tags=()):
    """Calculate volumes for given regions in an atlas image.
    
    Parameters:
    -----------
    - sample_path (Path): Path to the sample directory.
    - atlas (ndarray): 3D numpy array with the atlas image.
    - region_ids (list): List of region IDs to calculate volumes for.
    - xy_res (float): Resolution in the xy plane in microns.
    - z_res (float): Resolution in the z plane in microns.
    - condition (str): Name of the group.
    - region_info_df (DataFrame): DataFrame with region information (Region_ID, Side, ID_Path, Region, Abbr).
    - output_suffix (str): Suffix for the output CSV file name (default: 'volumes').
    - tags (tuple): Input identifiers included in output filenames.
    - output_dir_name (str): Name of the subdirectory within each sample directory to save the output CSV (default: 'regional_stats').

    Returns:
    --------
    - regional_volumes_df (DataFrame): DataFrame with regional volumes in the last column (Region_ID, Side, ID_Path, Region, Abbr, <condition>_<sample_name>).

    Output:
    -------
    - Saves the regional volumes as a CSV file in the specified subdirectory within each sample directory.
    """

    print("\n    Calculating regional volumes\n")

    # Calculate the voxel volume in cubic millimeters
    voxel_volume = (xy_res * xy_res * z_res) / 1000**3

    # Use bincount to get counts for all intensities
    voxel_counts = np.bincount(atlas.flatten())

    # Ensure that region_ids are within the range of voxel_counts length
    region_ids = [rid for rid in region_ids if rid < len(voxel_counts)]

    # Map the counts to Region_IDs and calculate volumes
    regional_volumes = {region_id: voxel_counts[region_id] * voxel_volume for region_id in region_ids}

    # Merge the regional volumes into the region information dataframe
    sample_name = sample_path.name
    region_info_df[f'{condition}_{sample_name}'] = region_info_df['Region_ID'].map(regional_volumes)
    regional_volumes_df = region_info_df.fillna(0)

    # Save regional volumes as a CSV file
    output_filename = make_output_filename(sample_path, condition, f"regional_{output_suffix}", tags)

    output_path = sample_path / output_dir_name / output_filename
    regional_volumes_df.to_csv(output_path, index=False)
    print(f"    Saving regional {output_suffix} to {output_path}\n")


    return regional_volumes_df

def calculate_regional_densities(sample_path, regional_data_df, regional_volumes_df, condition, density_type='cell_densities', output_dir_name='regional_stats', tags=()):
    """Calculate cell or label densities for each region in the atlas.
    
    Parameters:
    -----------
    - sample_path (Path): Path to the sample directory.
    - regional_data_df (DataFrame): DataFrame with regional data (object counts or label volumes).
    - regional_volumes_df (DataFrame): DataFrame with regional volumes.
    - condition (str): Name of the group.
    - density_type (str): Type of density to calculate. Options: 'cell_densities' or 'label_densities'.
    
    Output:
    -------
    - Saves the regional densities as a CSV file in the specified subdirectory within each sample directory.
    - Columns: Region_ID, Side, ID_path, Region, Abbr, <condition>_<sample>_numerator, <condition>_<sample>_denominator, <condition>_<sample>
    - The numerator column contains the original counts or label volumes
    - The denominator column contains the regional volumes
    - The last column contains the calculated densities (cells per mm^3 for cell_densities or % volume for label_densities).
    """

    print(f"\n    Calculating regional {density_type}\n")

    sample_name = sample_path.name
    value_col = f'{condition}_{sample_name}'
    numerator_col = f'{condition}_{sample_name}_numerator'
    denominator_col = f'{condition}_{sample_name}_denominator'

    regional_densities_df = regional_data_df.copy()
    regional_densities_df[denominator_col] = regional_volumes_df[value_col]

    if density_type == 'cell_densities':
        regional_densities_df[numerator_col] = regional_data_df[value_col]
        regional_densities_df[value_col] = regional_densities_df[numerator_col] / regional_densities_df[denominator_col]

    elif density_type == 'label_densities':
        regional_densities_df[numerator_col] = regional_data_df[value_col]
        regional_densities_df[value_col] = regional_densities_df[numerator_col] / regional_densities_df[denominator_col] * 100

    else:
        raise ValueError("Invalid density type. Use 'cell_densities' or 'label_densities'.")

    regional_densities_df = regional_densities_df.fillna(0)
    regional_densities_df.sort_values(by='Region_ID', ascending=True, inplace=True)

    output_filename = make_output_filename(sample_path, condition, f"regional_{density_type}", tags)
    output_path = sample_path / output_dir_name / output_filename
    regional_densities_df.to_csv(output_path, index=False)

    print(f"    Saving regional {density_type} to {output_path}\n")


def interleave_blank_slices(img):
    """Interleave blank slices in a 3D image to prevent cells from fusing across slices during counting.

    Parameters:
        - img (ndarray): 3D numpy array with the image.

    Returns:
        - img_interleaved (ndarray): 3D numpy array with interleaved blank slices.
    """
    img_interleaved = np.zeros((img.shape[0], img.shape[1], img.shape[2]*2), dtype=img.dtype)
    img_interleaved[:, :, ::2] = img  # ::2 means every second slice
    return img_interleaved

def accumulate_regional_means(intensity_img, atlas_img, seg_img=None,
                              mean_types=('mean',), block_size=DEFAULT_BLOCK_SIZE,
                              jobs=DEFAULT_JOBS, order='K'):
    """Return {metric: (voxel counts, intensity sums)} without writing CSVs.

    Workers accumulate independent totals, then merge them in slab order.
    block_size=0 uses whole arrays sequentially; positive sizes bound temporary
    arrays per worker. All inputs are traversed in the same logical order.
    """
    mean_types = tuple(dict.fromkeys(mean_types))
    if not mean_types or set(mean_types) - MEAN_TYPES:
        raise ValueError(f"Invalid mean types: {mean_types}")
    if block_size < 0:
        raise ValueError("block_size must be nonnegative")
    if intensity_img.shape != atlas_img.shape:
        raise ValueError(f"Intensity image and atlas have different shapes: {intensity_img.shape} != {atlas_img.shape}")
    need_seg = 'mean_in_seg' in mean_types
    if need_seg and (seg_img is None or seg_img.shape != atlas_img.shape):
        raise ValueError("Segmentation is required and must match the atlas shape for mean_in_seg")

    # Preserve the previous integer-label conversion semantics.
    max_region_id = int(atlas_img.max()) if atlas_img.size else 0
    n = max(1, max_region_id + 1)

    def initialize():
        return {metric: (np.zeros(n, dtype=np.int64), np.zeros(n, dtype=np.float64))
                for metric in mean_types}

    def add(totals, metric, labels, values):
        labels = labels.astype(np.int64, copy=False)
        values = values.astype(np.float64, copy=False)
        counts, sums = totals[metric]
        counts += np.bincount(labels, minlength=n)
        sums += np.bincount(labels, weights=values, minlength=n)

    def process(totals, blocks):
        labels, values = blocks[:2]
        if 'mean' in totals:
            labels = labels.astype(np.int64, copy=False)
            values = values.astype(np.float64, copy=False)
            add(totals, 'mean', labels, values)
        if need_seg:
            mask = blocks[2] > 0
            if mask.any():
                add(totals, 'mean_in_seg', labels[mask], values[mask])

    def merge(totals, partial):
        for metric in mean_types:
            counts, sums = totals[metric]
            other_counts, other_sums = partial[metric]
            counts += other_counts
            sums += other_sums

    operands = (atlas_img, intensity_img) + ((seg_img,) if need_seg else ())
    return parallel_block_reduce(operands, process, initialize, merge,
                                 block_size=block_size, jobs=jobs, order=order)


def calculate_regional_means(sample_path, intensity_img, atlas_img, condition,
                             region_info_df, mean_type='mean', seg_img=None,
                             output_dir_name='regional_stats', tags=(),
                             block_size=DEFAULT_BLOCK_SIZE, precomputed=None,
                             jobs=DEFAULT_JOBS, order='K'):
    """Write one regional mean CSV, optionally using shared precomputed totals."""
    if precomputed is None:
        precomputed = accumulate_regional_means(intensity_img, atlas_img, seg_img,
                                               (mean_type,), block_size, jobs=jobs, order=order)[mean_type]
    voxel_counts, intensity_sums = precomputed

    sample_name = sample_path.name
    value_col = f'{condition}_{sample_name}'
    support_col = f'{condition}_{sample_name}_support'

    regional_means = {}
    regional_support = {}
    for region_id in region_info_df['Region_ID']:
        if region_id < len(voxel_counts) and voxel_counts[region_id] > 0:
            regional_means[region_id] = intensity_sums[region_id] / voxel_counts[region_id]
            regional_support[region_id] = int(voxel_counts[region_id])
        else:
            regional_means[region_id] = np.nan
            regional_support[region_id] = 0

    regional_means_df = region_info_df.copy()
    regional_means_df[support_col] = regional_means_df['Region_ID'].map(regional_support).fillna(0).astype(int)
    regional_means_df[value_col] = regional_means_df['Region_ID'].map(regional_means)

    output_filename = make_output_filename(sample_path, condition, f"regional_{mean_type}", tags)
    output_path = sample_path / output_dir_name / output_filename
    temporary_path = output_path.with_name(output_path.name + ".tmp")
    regional_means_df.to_csv(temporary_path, index=False)
    temporary_path.replace(output_path)

    print(f"    Saving regional {mean_type} to {output_path}\n")
    return regional_means_df


@log_command
def main():
    install()
    args = parse_args()
    Configuration.verbose = args.verbose
    verbose_start_msg()

    if args.type in SEG_TYPES and args.seg_img_path is None:
        raise ValueError(f"--seg_img_path is required for --type {args.type}")
    if args.type in MEAN_TYPES and args.intensity_img is None:
        raise ValueError(f"--intensity_img is required for --type {args.type}")
    if args.type in MEAN_TYPES and args.stpt:
        raise ValueError("--stpt is not compatible with mean or mean_in_seg.")

    if args.block_size < 0:
        raise ValueError("--block_size must be nonnegative")
    if args.seg_only and args.type != 'mean_in_seg':
        raise ValueError("--seg-only requires -t mean_in_seg")
    if args.type in MEAN_TYPES and args.block_size == 0:
        print("[yellow]Warning: full-array mean calculations can require substantial RAM.[/yellow]")

    worker_count = resolve_jobs(args.jobs)
    if args.type in MEAN_TYPES:
        if args.block_size == 0:
            worker_count = 1
        if args.verbose:
            print(f"    Mean calculation: up to {worker_count} worker(s), "
                  f"block size {args.block_size or 'full'}, order {args.block_order}")

    custom_tags = validate_tags(args.tag) if args.tag is not None else None
    sample_paths = get_samples(args.dirs, args.pattern, args.verbose)

    # Resolve paths and validate tags for every sample before loading large images.
    jobs = []
    for sample_path in sample_paths:
        seg_img_path = resolve_input(sample_path, args.seg_img_path) if args.type in SEG_TYPES else None
        intensity_img_path = resolve_input(sample_path, args.intensity_img) if args.type in MEAN_TYPES else None
        if (args.type in SEG_TYPES and seg_img_path is None) or (args.type in MEAN_TYPES and intensity_img_path is None):
            continue
        if custom_tags is not None:
            tags = custom_tags
        else:
            tags = tuple(
                automatic_tag(path, channel)
                for path, channel in ((intensity_img_path, args.channel), (seg_img_path, None))
                if path is not None
            )
        mean_tags = {}
        if args.type in MEAN_TYPES:
            mean_tags[args.type] = tags
            if args.type == 'mean_in_seg' and not args.seg_only:
                mean_tags['mean'] = custom_tags if custom_tags is not None else (automatic_tag(intensity_img_path, args.channel),)
        jobs.append((sample_path, seg_img_path, intensity_img_path, tags, mean_tags))

    progress, task_id = initialize_progress_bar(len(jobs), "Processing samples...")
    with Live(progress):
        for sample_path, seg_img_path, intensity_img_path, tags, mean_tags in jobs:
            # Use exactly the same filename as the corresponding CSV writer.
            metric = {'counts': 'cell_counts', 'region_volumes': 'volumes'}.get(args.type, args.type)
            output_dir = sample_path / args.output_dir
            output = output_dir / make_output_filename(sample_path, args.condition, f"regional_{metric}", tags)
            if mean_tags:
                pending_means = {}
                for mean_type, metric_tags in mean_tags.items():
                    mean_output = output_dir / make_output_filename(sample_path, args.condition, f"regional_{mean_type}", metric_tags)
                    if mean_output.exists():
                        print(f"    {mean_output.name} already exists. Skipping.")
                    else:
                        pending_means[mean_type] = metric_tags
                skip = not pending_means
            else:
                pending_means = {}
                skip = output.exists()
            if skip:
                if not mean_tags:
                    print(f"\n    {output.name} already exists for {sample_path.name}. Skipping.\n")
                progress.update(task_id, advance=1)
                continue
            output_dir.mkdir(exist_ok=True, parents=True)

            # Load resolutions from metadata
            metadata_path = sample_path / args.metadata
            xy_res, z_res, _, _, _ = load_image_metadata_from_txt(metadata_path)
            if xy_res is None:
                print("    [red1]./sample??/parameters/metadata.txt is missing. Generate w/ io_metadata")
                import sys ; sys.exit()

            # Load the segmentation image if needed.
            seg_img = None
            if seg_img_path is not None and (not mean_tags or 'mean_in_seg' in pending_means):
                seg_img = load_3D_img(seg_img_path, verbose=args.verbose)

                if args.stpt:
                    print(f"    Interleaving slices for serial-2 photon data to prevent cells from fusing across slices during counting")
                    seg_img = interleave_blank_slices(seg_img)

            # Load or generate the native atlas image
            if args.atlas_path is not None and Path(sample_path, args.atlas_path).exists():
                atlas_path = sample_path / args.atlas_path
                atlas_img = load_3D_img(atlas_path, verbose=args.verbose)
            elif args.moving_img is not None and Path(args.moving_img).exists():
                fixed_reg_input = sample_path / args.reg_outputs / args.fixed_reg_in
                if not fixed_reg_input.exists():
                    fixed_reg_input = sample_path / args.reg_outputs / "autofl_50um_fixed_reg_input.nii.gz"
                pad_percent = get_pad_percent(sample_path / args.reg_outputs, args.pad_percent)
                atlas_img = to_native(sample_path, args.reg_outputs, fixed_reg_input, args.moving_img, args.metadata, args.reg_res, args.miracl, int(0), 'multiLabel', output=None, pad_percent=pad_percent)
            else:
                print("    [red1]Atlas image not found. Please provide a path to the atlas image or the moving image")
                import sys ; sys.exit()

            if args.stpt:
                print(f"    Interleaving slices in atlas for serial-2 photon data to match segmentation image")
                atlas_img = interleave_blank_slices(atlas_img)

            intensity_img = None
            if intensity_img_path is not None:
                intensity_img = load_3D_img(intensity_img_path, channel=args.channel, verbose=args.verbose)

            # Load the region information dataframe
            if args.csv_path == 'CCFv3-2020__regionID_side_IDpath_region_abbr.csv' or args.csv_path == 'CCFv3-2017__regionID_side_IDpath_region_abbr.csv':
                region_info_df = pd.read_csv(Path(__file__).parent.parent / 'core' / 'csvs' / args.csv_path)
            else:
                region_info_df = pd.read_csv(args.csv_path)

            # Count cells in regions
            if args.type == 'counts' or args.type == 'cell_densities':
                regional_counts_df, region_ids = count_cells_in_regions(sample_path, seg_img, atlas_img, args.connect, args.condition, region_info_df, stpt=args.stpt, min_voxels=args.min_voxels, output_dir_name=args.output_dir, tags=tags)

            # Calculate volumes of segmented voxels in regions
            if args.type == 'label_densities' or args.type == 'label_volumes':
                # Multiply the segmented image by the atlas image to get the segmented regions
                
                # Binarize the segmentation image if needed
                if np.max(seg_img) > 1:
                    seg_img[seg_img > 0] = 1

                # Multiply the segmented image by the atlas image
                segmented_regions = seg_img * atlas_img

                # Calculate the volume of each segmented region (z_res not changed by interleaving)
                region_ids = region_info_df['Region_ID']
                regional_volumes_in_seg_df = calculate_regional_volumes(sample_path, segmented_regions, region_ids, xy_res, z_res, args.condition, region_info_df, output_suffix='label_volumes', output_dir_name=args.output_dir, tags=tags)

            # Calculate regional volumes
            if args.type == 'region_volumes' or args.type == 'cell_densities' or args.type == 'label_densities':

                # Calculate regional volumes (z_res not changed by interleaving)
                region_ids = region_info_df['Region_ID']
                regional_volumes_df = calculate_regional_volumes(sample_path, atlas_img, region_ids, xy_res, z_res, args.condition, region_info_df, output_suffix='volumes', output_dir_name=args.output_dir, tags=tags if args.type == 'region_volumes' else ())

            # Calculate regional cell densities
            if args.type == 'cell_densities':
                calculate_regional_densities(sample_path, regional_counts_df, regional_volumes_df, args.condition, density_type=args.type, output_dir_name=args.output_dir, tags=tags)
            
            # Calculate regional label densities
            if args.type == 'label_densities':
                calculate_regional_densities(sample_path, regional_volumes_in_seg_df, regional_volumes_df, args.condition, density_type=args.type, output_dir_name=args.output_dir, tags=tags)

            # Calculate all missing mean outputs in one traversal.
            if pending_means:
                totals = accumulate_regional_means(intensity_img, atlas_img, seg_img,
                                                  tuple(pending_means), args.block_size,
                                                  jobs=worker_count, order=args.block_order)
                for mean_type, metric_tags in pending_means.items():
                    calculate_regional_means(sample_path, intensity_img, atlas_img,
                                             args.condition, region_info_df,
                                             mean_type=mean_type, seg_img=seg_img,
                                             output_dir_name=args.output_dir, tags=metric_tags,
                                             block_size=args.block_size, precomputed=totals[mean_type])
                del totals

            # Drop large arrays before loading the next sample. Otherwise the
            # old volume stays alive while the next load_3D_img call executes.
            del atlas_img, intensity_img, seg_img
            if args.type in ('label_volumes', 'label_densities'):
                del segmented_regions

            progress.update(task_id, advance=1)
    
    verbose_end_msg()
    

if __name__ == '__main__':
    main()
