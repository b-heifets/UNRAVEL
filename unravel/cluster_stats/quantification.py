#!/usr/bin/env python3

"""
Use ``cstats_quantification`` (``cq``; formerly ``cstats_validation`` / ``cv``)
to quantify labeled atlas-space clusters in native tissue space.

Metrics: cell_density (cells/mm3), label_density (%), mean_in_cluster,
mean_in_seg_in_cluster. Multiple metrics and named intensity images are supported.
Mirror unilateral clusters first if the voxel-wise analysis used bilateral averages.
Use ``cstats_summary --descriptive`` for same-animal characterization, not validation.

Outputs: sample??/clusters/<cluster_map>/<metric>[_<tag>]_data.csv and
quantification_manifest.json. Existing matching results are reused; -f reruns.

Usage:
------
    cq -m path/cluster_index.nii.gz -s 'seg/*.nii.gz' -me label_density
    cq -m path/cluster_index.nii.gz -s 'seg/*.nii.gz' -me label_density mean_in_cluster mean_in_seg_in_cluster -i raw=561 rb20=561_rb20 --seg-mean-tags rb20
    cq -m path/cluster_index.nii.gz -me mean_in_cluster -i rb20=561_rb20
"""


import hashlib
import json
import re
from uuid import uuid4
import sys
import nibabel as nib
import cc3d
import numpy as np
import pandas as pd
from pathlib import Path
from rich import print
from rich.traceback import install

from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM

from unravel.core.config import Configuration
from unravel.core.parallel import parallel_block_reduce, parallel_map, resolve_jobs 
from unravel.core.img_io import load_3D_img, load_image_metadata_from_txt, load_single_tif, resolve_path
from unravel.core.utils import get_pad_percent, log_command, verbose_start_msg, verbose_end_msg, get_samples, match_files
from unravel.warp.to_native import to_native


def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)

    reqs = parser.add_argument_group('Required arguments')
    reqs.add_argument('-m', '--moving_img', help='Atlas-space labeled cluster map', required=True, action=SM)

    opts = parser.add_argument_group('Optional args')
    opts.add_argument('-s', '--seg', help='Sample-relative segmentation path/pattern; required for density and segmented means', action=SM)
    opts.add_argument('-me', '--metric', help='One or more metrics. Default: cell_density', default=['cell_density'], nargs='*', choices=['cell_density', 'label_density', 'mean_in_cluster', 'mean_in_seg_in_cluster'], action=SM)
    opts.add_argument('-i', '--intensity_img', help='Sample-relative intensity path(s), optionally tag=path (e.g., raw=561 rb20=561_rb20)', nargs='*', default=None, action=SM)
    opts.add_argument('--seg-mean-tags', nargs='*', help='Only compute segmented means for these intensity tags; default: all', action=SM)
    opts.add_argument('--array-grid', action='store_true', help='Check array shape only; use for verified aligned data with placeholder NIfTI headers')
    opts.add_argument('-ch', '--channel', help='Channel number for .czi images. Default: 0', default=0, type=int, action=SM)
    opts.add_argument('-o', '--output', help='rel_path/clusters_info.csv. Default: clusters/<cluster_index_dir>/<metric>_data.csv or <metric>_by_subregion_data.csv when --atlas_tissue is used', default=None, action=SM)
    opts.add_argument('-c', '--clusters', help='Clusters to process: all or list of clusters (e.g., 1 3 4). Default: Processes all clusters', nargs='*', default='all', action=SM)
    opts.add_argument('-at', '--atlas_tissue', help='rel_path/native atlas in tissue space (e.g., native/native_atlas_CCFv3_2020_30um.nii.gz from to_native). When provided, metrics are measured per atlas subregion within each cluster.', default=None, action=SM)
    opts.add_argument('-csv', '--info_csv_path', help='CSV name or path/name.csv for regional info with -at. Default: CCFv3-2020_info.csv', default='CCFv3-2020_info.csv', action=SM)
    opts.add_argument('-idc', '--region_id_col', help="Column in info_csv_path to use for region IDs with --atlas_tissue. Default: lowered_ID", default='lowered_ID', choices=['lowered_ID', 'structure_ID'], action=SM)

    # Optional to_native() args
    opts_to_native = parser.add_argument_group('Optional args for to_native()')
    opts_to_native.add_argument('-n', '--native_idx', help='Optional sample-relative .zarr or .nii.gz native index cache; -f regenerates', default=None, action=SM)
    opts_to_native.add_argument('-fri', '--fixed_reg_in', help='Fixed input for registration (unravel.register.reg). Default: autofl_50um_masked_fixed_reg_input.nii.gz', default="autofl_50um_masked_fixed_reg_input.nii.gz", action=SM)    
    opts_to_native.add_argument('-inp', '--interpol', help='Interpolator for ants.apply_transforms (nearestNeighbor (default), multiLabel)', default="nearestNeighbor", action=SM)
    opts_to_native.add_argument('-ro', '--reg_outputs', help="Name of folder w/ outputs from unravel.register.reg (e.g., transforms). Default: reg_outputs", default="reg_outputs", action=SM)
    opts_to_native.add_argument('-r', '--reg_res', help='Resolution of registration inputs in microns. Default: 50', default='50',type=int, action=SM)
    opts_to_native.add_argument('-md', '--metadata', help='path/metadata.txt. Default: parameters/metadata.txt', default="parameters/metadata.txt", action=SM)
    opts_to_native.add_argument('-zo', '--zoom_order', help='SciPy zoom order for scaling to full res. Default: 0 (nearest-neighbor)', default='0',type=int, action=SM)
    opts_to_native.add_argument('-pad', '--pad_percent', help='Padding percentage from ``reg``. Default: from parameters/pad_percent.txt or 0.25.', type=float, action=SM)

    # Compatability args
    compatability = parser.add_argument_group('Optional compatibility args for to_native()')
    compatability.add_argument('-mi', '--miracl', help='Mode for compatibility (accounts for tif to nii reorienting)', action='store_true', default=False)

    # Optional arg for count_cells()
    opts_cell_counts = parser.add_argument_group('Optional args for count_cells()')
    opts_cell_counts.add_argument('-cc', '--connect', help='Connected component connectivity (6, 18, or 26). Default: 6', type=int, default=6, action=SM)
    
    general = parser.add_argument_group('General arguments')
    general.add_argument('-d', '--dirs', help='Paths to sample?? dirs and/or dirs containing them (space-separated) for batch processing. Default: current dir', nargs='*', default=None, action=SM)
    general.add_argument('-p', '--pattern', help='Pattern for directories to process. Default: sample??', default='sample??', action=SM)
    general.add_argument('-f', '--force', action='store_true', help='Recompute outputs and native warp')
    general.add_argument('-j', '--jobs', help='Workers: integer or percentage. Default: up to 4 workers, limited to half of CPUs', action=SM)
    general.add_argument('-bs', '--block_size', type=int, default=250000, help='Block size for counts and means. Default: 250000', action=SM)
    general.add_argument('-v', '--verbose', help='Increase verbosity. Default: False', action='store_true', default=False)

    return parser.parse_args()

def cluster_bbox(cluster_ID, native_cluster_index_cropped):
    """Get bounding box for the current cluster. Return cluster_ID, xmin, xmax, ymin, ymax, zmin, zmax."""
    cluster_mask = native_cluster_index_cropped == cluster_ID
    if not cluster_mask.any():
        return cluster_ID, 0, 0, 0, 0, 0, 0
    presence_x = np.any(cluster_mask, axis=(1, 2))
    presence_y = np.any(cluster_mask, axis=(0, 2))
    presence_z = np.any(cluster_mask, axis=(0, 1))

    xmin, xmax = np.argmax(presence_x), len(presence_x) - np.argmax(presence_x[::-1])
    ymin, ymax = np.argmax(presence_y), len(presence_y) - np.argmax(presence_y[::-1])
    zmin, zmax = np.argmax(presence_z), len(presence_z) - np.argmax(presence_z[::-1])

    return cluster_ID, xmin, xmax, ymin, ymax, zmin, zmax

def count_cells(seg_in_cluster, connectivity=6):
    """Count cells (objects) in each cluster using connected-components-3d
    Return the number of cells in the cluster."""

    # If the data is big-endian, convert it to little-endian
    if not seg_in_cluster.size or not np.any(seg_in_cluster):
        return 0
    seg_in_cluster = (seg_in_cluster > 0).astype(np.uint8)

    # Count the number of cells in the cluster
    labels_out, n = cc3d.connected_components(seg_in_cluster, connectivity=connectivity, out_dtype=np.uint32, return_N=True)

    return n

def load_ccfv3_lookup(info_csv_path, region_id_col='lowered_ID'):
    """Load region lookup from a built-in or user-provided CCFv3 info CSV.

    Parameters
    ----------
    info_csv_path : str or Path
        Path to a custom info CSV, or one of the built-in names:
        ``CCFv3-2017_info.csv`` or ``CCFv3-2020_info.csv``.
    region_id_col : str, optional
        Column to use as the region-ID key. Default: ``lowered_ID``.
        Common options include ``lowered_ID`` and ``structure_ID``.

    Returns
    -------
    dict
        Mapping from region ID to a dictionary with ``abbreviation`` and
        ``region_name`` values.
    """

    columns_to_load = [region_id_col, 'abbreviation', 'full_structure_name']

    if info_csv_path in ['CCFv3-2017_info.csv', 'CCFv3-2020_info.csv']:
        info_df = pd.read_csv(
            Path(__file__).parent.parent / 'core' / 'csvs' / info_csv_path,
            usecols=columns_to_load
        )
    else:
        info_df = pd.read_csv(info_csv_path, usecols=columns_to_load)

    info_df[region_id_col] = pd.to_numeric(info_df[region_id_col], errors='coerce')

    lookup = {}
    for _, row in info_df.iterrows():
        if pd.isna(row[region_id_col]):
            continue

        lookup[int(row[region_id_col])] = {
            'abbreviation': row['abbreviation'] if pd.notna(row['abbreviation']) else np.nan,
            'region_name': row['full_structure_name'] if pd.notna(row['full_structure_name']) else np.nan,
        }

    return lookup

def metric_in_cluster(cluster_data, native_cluster_index_cropped, seg_cropped, xy_res, z_res,
                      connectivity=6, metric='cell_density', intensity_cropped=None):
    """Measure a validation metric in the current cluster.

    Supported metrics:
        - cell_density
        - label_density
        - mean_in_cluster
        - mean_in_seg_in_cluster

    Returns:
        cluster_ID, primary_value, cluster_volume_in_cubic_mm, metric_value,
        xmin, xmax, ymin, ymax, zmin, zmax
    """
    cluster_ID, xmin, xmax, ymin, ymax, zmin, zmax = cluster_data

    # Crop the cluster from the native cluster index
    cropped_cluster = native_cluster_index_cropped[xmin:xmax, ymin:ymax, zmin:zmax]

    # Crop segmentation image for the current cluster bbox
    seg_in_cluster = seg_cropped[xmin:xmax, ymin:ymax, zmin:zmax].copy() if seg_cropped is not None else None

    # Restrict to the current cluster only
    cluster_mask = cropped_cluster == cluster_ID
    if seg_in_cluster is not None:
        seg_in_cluster[~cluster_mask] = 0

    # Cluster volume
    cluster_voxel_count = np.count_nonzero(cluster_mask)
    cluster_volume_in_cubic_mm = ((xy_res**2) * z_res) * cluster_voxel_count / 1e9

    if metric == "cell_density":
        cell_count = count_cells(seg_in_cluster, connectivity=connectivity)
        cell_density = cell_count / cluster_volume_in_cubic_mm if cluster_volume_in_cubic_mm > 0 else np.nan
        return cluster_ID, cell_count, cluster_volume_in_cubic_mm, cell_density, xmin, xmax, ymin, ymax, zmin, zmax

    elif metric == "label_density":
        seg_voxel_count = np.count_nonzero(seg_in_cluster > 0)
        seg_volume_in_cubic_mm = ((xy_res**2) * z_res) * seg_voxel_count / 1e9
        label_density = (seg_volume_in_cubic_mm / cluster_volume_in_cubic_mm * 100) if cluster_volume_in_cubic_mm > 0 else np.nan
        return cluster_ID, seg_volume_in_cubic_mm, cluster_volume_in_cubic_mm, label_density, xmin, xmax, ymin, ymax, zmin, zmax

    elif metric == "mean_in_cluster":
        if intensity_cropped is None:
            raise ValueError("intensity_cropped is required for mean_in_cluster")

        intensity_in_cluster = intensity_cropped[xmin:xmax, ymin:ymax, zmin:zmax]
        voxel_count = cluster_voxel_count
        mean_intensity = float(intensity_in_cluster[cluster_mask].mean()) if voxel_count > 0 else np.nan
        return cluster_ID, voxel_count, cluster_volume_in_cubic_mm, mean_intensity, xmin, xmax, ymin, ymax, zmin, zmax

    elif metric == "mean_in_seg_in_cluster":
        if intensity_cropped is None:
            raise ValueError("intensity_cropped is required for mean_in_seg_in_cluster")

        intensity_in_cluster = intensity_cropped[xmin:xmax, ymin:ymax, zmin:zmax]
        seg_mask = seg_in_cluster > 0
        voxel_count = np.count_nonzero(seg_mask)
        mean_intensity = float(intensity_in_cluster[seg_mask].mean()) if voxel_count > 0 else np.nan
        return cluster_ID, voxel_count, cluster_volume_in_cubic_mm, mean_intensity, xmin, xmax, ymin, ymax, zmin, zmax

    else:
        raise ValueError(
            f"Unsupported metric: {metric} "
            f"(Use -me with 'cell_density', 'label_density', 'mean_in_cluster', or 'mean_in_seg_in_cluster')"
        )
    
def metric_in_subregions_of_cluster(cluster_data, native_cluster_index_cropped, atlas_cropped, seg_cropped,
                                    xy_res, z_res, connectivity=6, metric='cell_density',
                                    intensity_cropped=None, region_lookup=None):
    """Measure a metric in each atlas subregion within the current cluster.

    Returns:
        list of dicts, one row per (cluster_ID, region_ID)
    """
    cluster_ID, xmin, xmax, ymin, ymax, zmin, zmax = cluster_data

    cropped_cluster = native_cluster_index_cropped[xmin:xmax, ymin:ymax, zmin:zmax]
    cluster_mask = cropped_cluster == cluster_ID

    seg_in_cluster = seg_cropped[xmin:xmax, ymin:ymax, zmin:zmax].copy() if seg_cropped is not None else None
    if seg_in_cluster is not None:
        seg_in_cluster[~cluster_mask] = 0

    atlas_in_cluster = atlas_cropped[xmin:xmax, ymin:ymax, zmin:zmax].copy()
    atlas_in_cluster[~cluster_mask] = 0

    intensity_in_cluster = None
    if metric in ["mean_in_cluster", "mean_in_seg_in_cluster"]:
        if intensity_cropped is None:
            raise ValueError("intensity_cropped is required for mean-based metrics")
        intensity_in_cluster = intensity_cropped[xmin:xmax, ymin:ymax, zmin:zmax]

    cluster_voxel_count = np.count_nonzero(cluster_mask)
    cluster_volume_in_cubic_mm = ((xy_res**2) * z_res) * cluster_voxel_count / 1e9

    region_IDs = np.unique(atlas_in_cluster)
    region_IDs = region_IDs[region_IDs > 0]

    rows = []

    for region_ID in region_IDs:
        region_mask = atlas_in_cluster == region_ID
        region_voxel_count = np.count_nonzero(region_mask)
        if region_voxel_count == 0:
            continue

        subregion_volume_in_cubic_mm = ((xy_res**2) * z_res) * region_voxel_count / 1e9

        if metric == "cell_density":
            seg_in_region = seg_in_cluster.copy()
            seg_in_region[~region_mask] = 0
            primary_value = count_cells(seg_in_region, connectivity=connectivity)
            metric_value = primary_value / subregion_volume_in_cubic_mm if subregion_volume_in_cubic_mm > 0 else np.nan
            primary_header = "cell_count"
            metric_header = "cell_density"
            value_type = "density"
            support_type = "cell_count"
            aggregation_method = "recompute_from_support_and_volume"

        elif metric == "label_density":
            seg_voxel_count = np.count_nonzero(seg_in_cluster[region_mask] > 0)
            primary_value = ((xy_res**2) * z_res) * seg_voxel_count / 1e9
            metric_value = (primary_value / subregion_volume_in_cubic_mm * 100) if subregion_volume_in_cubic_mm > 0 else np.nan
            primary_header = "label_volume"
            metric_header = "label_density"
            value_type = "density"
            support_type = "label_volume"
            aggregation_method = "recompute_from_support_and_volume"

        elif metric == "mean_in_cluster":
            values = intensity_in_cluster[region_mask]
            values = values[np.isfinite(values)]
            primary_value = values.size
            metric_value = float(values.mean(dtype=np.float64)) if primary_value > 0 else np.nan
            primary_header = "subregion_voxel_count"
            metric_header = "mean_intensity"
            value_type = "mean_intensity"
            support_type = "subregion_voxel_count"
            aggregation_method = "weighted_mean_by_support"

        elif metric == "mean_in_seg_in_cluster":
            seg_region_mask = region_mask & (seg_in_cluster > 0)
            values = intensity_in_cluster[seg_region_mask]
            values = values[np.isfinite(values)]
            primary_value = values.size
            metric_value = float(values.mean(dtype=np.float64)) if primary_value > 0 else np.nan
            primary_header = "seg_voxel_count"
            metric_header = "mean_intensity"
            value_type = "mean_intensity"
            support_type = "seg_voxel_count"
            aggregation_method = "weighted_mean_by_support"

        else:
            raise ValueError(f"Unsupported metric: {metric}")

        row = {
            "cluster_ID": cluster_ID,
            "region_ID": int(region_ID),
            "metric": metric,
            "value": metric_value,
            "value_type": value_type,
            "support": primary_value,
            "support_type": support_type,
            "aggregation_method": aggregation_method,
            "cluster_volume": cluster_volume_in_cubic_mm,
            "subregion_volume": subregion_volume_in_cubic_mm,
            primary_header: primary_value,
            metric_header: metric_value,
            "xmin": xmin, "xmax": xmax,
            "ymin": ymin, "ymax": ymax,
            "zmin": zmin, "zmax": zmax
        }

        if region_lookup is not None:
            region_info = region_lookup.get(int(region_ID), {})
            row["abbreviation"] = region_info.get("abbreviation", np.nan)
            row["region_name"] = region_info.get("region_name", np.nan)

        rows.append(row)

    return rows

def unique_input(sample, pattern):
    path = Path(pattern)
    matches = [path] if path.is_absolute() else sorted(sample.glob(str(pattern)))
    if len(matches) != 1 or not matches[0].exists():
        raise ValueError(f'{sample.name}: expected one input for {pattern!r}, found {matches}')
    return matches[0]


def cluster_dir_name(path):
    return Path(path).name.removesuffix('.nii.gz').replace('_rev_cluster_index_', '_')


def file_stamp(path):
    """Metadata-based fingerprints, including files in TIFF/Zarr directories."""
    path = Path(path).resolve()
    files = sorted(p for p in path.rglob('*') if p.is_file()) if path.is_dir() else [path]
    return [str(path), [[str(p.relative_to(path)) if path.is_dir() else p.name,
                         p.stat().st_size, p.stat().st_mtime_ns] for p in files]]


def signature(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, default=str).encode()).hexdigest()


def read_manifest(path):
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return {}


def atomic_write(path, text=None, df=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.{uuid4().hex}.tmp')
    try:
        if df is None:
            tmp.write_text(text)
        else:
            df.to_csv(tmp, index=False)
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def accumulate(labels, ids, seg=None, intensity=None, means=(), jobs=1, block_size=250000):
    """Counts and sums for selected IDs; private bounded accumulators per worker."""
    n = int(max(ids)) + 1
    if n > 1_000_000:
        raise ValueError('Cluster IDs are too large for dense accumulators; use compact cluster labels.')
    selected = np.zeros(n, dtype=bool)
    selected[ids] = True
    fields = ['voxels'] + (['seg_voxels'] if seg is not None else [])
    for metric in means:
        fields.extend([metric + '_sum', metric + '_n'])

    def init():
        return {k: np.zeros(n, dtype=np.float64 if k.endswith('_sum') else np.int64) for k in fields}

    def process(acc, blocks):
        lab = blocks[0].astype(np.int64, copy=False)
        inside = (lab > 0) & (lab < n)
        if not inside.any():
            return
        ix = np.flatnonzero(inside)
        ix = ix[selected[lab[ix]]]
        if not ix.size:
            return
        lab = lab[ix]
        acc['voxels'] += np.bincount(lab, minlength=n)
        mask = None
        if seg is not None:
            seg_values = blocks[1][ix]
            if not np.isfinite(seg_values).all() or np.any(seg_values < 0):
                raise ValueError('Invalid segmentation values inside a selected cluster.')
            mask = seg_values > 0
            acc['seg_voxels'] += np.bincount(lab[mask], minlength=n)
        if intensity is not None:
            val = blocks[-1][ix].astype(np.float64, copy=False)
            for metric in means:
                use = np.isfinite(val)
                if metric == 'mean_in_seg_in_cluster':
                    use &= mask
                acc[metric + '_n'] += np.bincount(lab[use], minlength=n)
                acc[metric + '_sum'] += np.bincount(lab[use], weights=val[use], minlength=n)

    def merge(acc, part):
        for k in acc:
            acc[k] += part[k]

    arrays = (labels,) + ((seg,) if seg is not None else ()) + ((intensity,) if intensity is not None else ())
    return parallel_block_reduce(arrays, process, init, merge, jobs=jobs, block_size=block_size)


def metric_rows(sample, ids, counts, metric, voxel_volume, tag=None):
    rows = []
    for cid in ids:
        vox = int(counts['voxels'][cid])
        volume = vox * voxel_volume
        if metric == 'label_density':
            support = counts['seg_voxels'][cid] * voxel_volume
            value = 100 * support / volume if volume else np.nan
            support_type, value_type = 'label_volume', 'density'
            method = 'recompute_from_support_and_volume'
            value_header = 'label_density'
        elif metric == 'cell_density':
            support = int(counts['cell_count'][cid])
            value = support / volume if volume else np.nan
            support_type, value_type = 'cell_count', 'density'
            method = 'recompute_from_support_and_volume'
            value_header = 'cell_density'
        else:
            support = int(counts[metric + '_n'][cid])
            value = counts[metric + '_sum'][cid] / support if support else np.nan
            support_type = 'seg_voxel_count' if metric == 'mean_in_seg_in_cluster' else 'cluster_voxel_count'
            value_type, method, value_header = 'mean_intensity', 'weighted_mean_by_support', 'mean_intensity'
        rows.append(dict(sample=sample, cluster_ID=int(cid), metric=metric, value=value,
                         value_type=value_type, support=support, support_type=support_type,
                         aggregation_method=method, cluster_volume=volume,
                         **{support_type: support, value_header: value},
                         intensity_tag=tag or '', roi_voxel_count=vox,
                         roi_present=bool(vox)))
    return pd.DataFrame(rows)


def load_crop(path, shape, bounds, channel=0, reference=None, expected_res=None, jobs=1):
    """Read ROI bounds directly from NIfTI or TIFF stacks; other formats use existing loaders."""
    path = Path(path)
    if path.is_dir() and not str(path).endswith('.zarr'):
        # Same sorted file order and XYZ orientation as img_io.load_tifs.
        files = match_files('*.tif', base_path=path)
        if len(files) != shape[2]:
            raise ValueError(f'{path}: expected {shape[2]} TIFF slices, found {len(files)}')
        x, y, z = bounds
        def read_plane(file):
            plane = load_single_tif(file)
            if plane.shape != (shape[1], shape[0]):
                raise ValueError(f'{file}: incorrect TIFF plane shape {plane.shape}')
            return plane[y, x].T.copy()
        first = read_plane(files[0])
        result = np.empty(tuple(b.stop-b.start for b in bounds), dtype=first.dtype)
        for i, plane in parallel_map(read_plane, files[z], jobs=jobs):
            if plane.dtype != result.dtype:
                raise ValueError(f'{path}: inconsistent TIFF slice data types')
            result[:, :, i] = plane
        return result
    if str(path).endswith(('.nii.gz', '.nii')):
        nii = nib.load(str(path))
        if nii.shape != shape:
            raise ValueError(f'{path}: shape {nii.shape} != {shape}')
        if reference is not None and not np.allclose(nii.affine, reference, atol=1e-4, rtol=1e-5):
            raise ValueError(f'{path}: native NIfTI affine mismatch. Check alignment; --array-grid is only for verified placeholder headers.')
        if expected_res is not None and not np.allclose(nii.header.get_zooms()[:3], expected_res, rtol=0.01, atol=1e-6):
            raise ValueError(f'{path}: NIfTI voxel spacing differs from tissue metadata. Check alignment; --array-grid is only for verified placeholder headers.')
        if any(b.start == b.stop for b in bounds):
            return np.empty(tuple(b.stop-b.start for b in bounds), dtype=nii.get_data_dtype())
        return np.asanyarray(nii.dataobj[bounds])
    image = load_3D_img(path, channel=channel)
    if image.shape != shape:
        raise ValueError(f'{path}: shape {image.shape} != {shape}')
    return image[bounds]


def parse_intensities(values):
    inputs = {}
    for item in values or []:
        tag, sep, path = item.partition('=')
        if not sep:
            tag, path = '', tag
        if not path or (sep and not tag):
            raise ValueError(f'Invalid intensity input: {item}')
        if tag and not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', tag):
            raise ValueError(f'Invalid intensity tag: {tag}')
        if tag in inputs or (not tag and len(values) > 1):
            raise ValueError('Give each of multiple intensity inputs a unique tag=path.')
        inputs[tag] = path
    return inputs


def output_name(metric, tag, by_subregion=False):
    return metric + ('_' + tag if tag else '') + ('_by_subregion' if by_subregion else '') + '_data.csv'


@log_command
def main():
    install()
    args = parse_args()
    Configuration.verbose = args.verbose
    verbose_start_msg()
    metrics = list(dict.fromkeys(args.metric or []))
    if not metrics:
        raise ValueError('Specify at least one metric after -me.')
    need_seg = any(m != 'mean_in_cluster' for m in metrics)
    mean_metrics = [m for m in metrics if m.startswith('mean_')]
    if need_seg and not args.seg:
        raise ValueError('-s is required for the requested metric(s).')
    if args.zoom_order != 0 or args.interpol not in ('nearestNeighbor', 'multiLabel', 'genericLabel'):
        raise ValueError('Use label-preserving interpolation and -zo 0 for cluster IDs.')
    intensities = parse_intensities(args.intensity_img)
    if mean_metrics and not intensities:
        raise ValueError('-i is required for mean metrics.')
    if args.seg_mean_tags is not None and (not set(args.seg_mean_tags) <= set(intensities) or 'mean_in_seg_in_cluster' not in metrics):
        raise ValueError('--seg-mean-tags must name intensity inputs and requires mean_in_seg_in_cluster.')
    tasks = [(m, '') for m in metrics if not m.startswith('mean_')]
    tasks += [(m, tag) for tag in intensities for m in mean_metrics
              if m != 'mean_in_seg_in_cluster' or args.seg_mean_tags is None or tag in args.seg_mean_tags]
    if not tasks:
        raise ValueError('No outputs selected; check -me and --seg-mean-tags.')
    if args.output and len(tasks) != 1:
        raise ValueError('-o requires exactly one metric output; otherwise use automatic filenames.')
    if args.block_size < 0:
        raise ValueError('-bs must be nonnegative.')
    jobs = resolve_jobs(args.jobs) if args.jobs else min(4, resolve_jobs('50%'))
    moving = Path(args.moving_img).resolve(strict=True)
    atlas_labels = np.asanyarray(nib.load(str(moving)).dataobj)
    if atlas_labels.ndim != 3 or not np.isfinite(atlas_labels).all() or np.any(atlas_labels < 0) or np.any(atlas_labels != np.floor(atlas_labels)):
        raise ValueError('Cluster map must contain nonnegative integer labels in 3D.')
    if atlas_labels.max() > np.iinfo(np.uint32).max:
        raise ValueError('Cluster IDs exceed uint32.')
    all_ids = np.unique(atlas_labels).astype(int)
    all_ids = all_ids[all_ids > 0]
    ids = all_ids if args.clusters in (None, 'all', ['all']) else np.array(sorted(set(map(int, args.clusters))))
    if not len(ids) or not set(ids) <= set(all_ids):
        raise ValueError('Cluster selection is empty or contains IDs absent from the atlas map.')
    del atlas_labels
    moving_stamp = file_stamp(moving)
    code_paths = [Path(__file__)]
    for name in ('unravel.warp.to_native', 'unravel.warp.warp', 'unravel.core.parallel', 'unravel.core.img_io'):
        module = sys.modules.get(name)
        if module is not None and getattr(module, '__file__', None):
            code_paths.append(Path(module.__file__))
    code_stamps = [{'file': file_stamp(p), 'sha256': hashlib.sha256(p.read_bytes()).hexdigest()} for p in code_paths]
    samples = get_samples(args.dirs, args.pattern, args.verbose)
    if not samples:
        raise ValueError('No sample directories found.')
    lookup = load_ccfv3_lookup(args.info_csv_path, args.region_id_col) if args.atlas_tissue else None
    if len(samples) > 1 and any(p and Path(p).is_absolute() for p in (args.output, args.native_idx)):
        raise ValueError('-o and -n must be sample-relative when processing multiple samples.')
    for sample in (Path(p).resolve() for p in samples):
        print(f'\n[bold]{sample.name}[/]')
        folder = sample / 'clusters' / cluster_dir_name(moving)
        folder.mkdir(parents=True, exist_ok=True)
        manifest_path = folder / 'quantification_manifest.json'
        manifest = read_manifest(manifest_path)
        seg_path = unique_input(sample, args.seg) if need_seg else None
        paths = {tag: unique_input(sample, path) for tag, path in intensities.items() if any(t == tag and m.startswith('mean_') for m,t in tasks)}
        region_path = unique_input(sample, args.atlas_tissue) if args.atlas_tissue else None
        md = unique_input(sample, args.metadata)
        xy, z, *shape = load_image_metadata_from_txt(md)
        shape = tuple(shape)
        if not xy or not z or any(not d for d in shape):
            raise ValueError(f'{sample}: invalid tissue metadata')
        voxel_volume = xy * xy * z / 1e9
        expected_res = (xy/1000, xy/1000, z/1000)
        reg = sample / args.reg_outputs
        fixed = reg / args.fixed_reg_in
        if not fixed.exists():
            fixed = reg / 'autofl_50um_fixed_reg_input.nii.gz'
        pad = get_pad_percent(reg, args.pad_percent)
        # Only registration inputs/outputs outside the generated warp cache.
        reg_files = sorted(p for p in reg.rglob('*') if p.is_file() and 'warp_outputs' not in p.relative_to(reg).parts)
        warp_inputs = dict(moving=moving_stamp, metadata=file_stamp(md), registration=[file_stamp(p) for p in reg_files],
                           fixed=str(fixed.resolve()), pad=pad, res=args.reg_res, miracl=args.miracl, interpol=args.interpol,
                           code=code_stamps)
        warp_key = signature(warp_inputs)
        native_path = resolve_path(sample, args.native_idx) if args.native_idx else None
        if native_path and not str(native_path).endswith(('.zarr','.nii.gz')):
            raise ValueError('-n must end in .zarr or .nii.gz.')
        native_meta = Path(str(native_path) + '.manifest.json') if native_path else None
        native_record = read_manifest(native_meta) if native_meta else {}
        native_current = native_path is not None and native_path.exists() and native_record.get('signature') == warp_key and native_record.get('output') == file_stamp(native_path)
        # Explicit pre-existing indices without a manifest are not trusted automatically.
        if native_path is not None and native_path.exists() and not native_record and not args.force:
            raise ValueError(f'{native_path} has no matching warp manifest. Use -f to regenerate or a new -n path.')
        source_stamps = {tag: file_stamp(path) for tag,path in paths.items()}
        common = dict(warp=warp_key, warp_inputs=warp_inputs, ids=ids.tolist(), seg=file_stamp(seg_path) if seg_path else None,
                      atlas=file_stamp(region_path) if region_path else None, channel=args.channel, connectivity=args.connect,
                      lut=args.info_csv_path, region_id_col=args.region_id_col, array_grid=args.array_grid)
        if region_path and Path(args.info_csv_path).is_file():
            common['lut_file'] = file_stamp(args.info_csv_path)
        outputs = {(m,t): resolve_path(sample,args.output) if args.output else folder/output_name(m,t,bool(region_path)) for m,t in tasks}
        keys = {k: signature(dict(common, metric=k[0], tag=k[1], intensity=source_stamps.get(k[1]) if k[0].startswith('mean_') else None)) for k in tasks}
        pending = [k for k in tasks if args.force or not outputs[k].exists() or manifest.get(str(outputs[k].resolve()),{}).get('signature') != keys[k]
                   or manifest.get(str(outputs[k].resolve()),{}).get('output') != file_stamp(outputs[k])]
        if not pending:
            print('    Reusing matching quantification CSVs.')
            continue
        if native_current and not args.force:
            labels = load_3D_img(native_path)
        else:
            if not fixed.exists():
                raise FileNotFoundError(fixed)
            labels = to_native(sample_path=sample, reg_outputs=args.reg_outputs, fixed_reg_in=fixed, moving_img_path=str(moving),
                               metadata_rel_path=md, reg_res=args.reg_res, miracl=args.miracl, zoom_order=0, interpol=args.interpol,
                               output=native_path, pad_percent=pad, fresh_warp=True, compact_labels=True)
            if native_path:
                atomic_write(native_meta, json.dumps(dict(signature=warp_key, output=file_stamp(native_path), inputs=warp_inputs), indent=2))
        if not np.issubdtype(labels.dtype, np.integer):
            raise ValueError(f'{sample}: native cluster map must retain integer labels.')
        if labels.shape != shape:
            raise ValueError(f'{sample}: native map shape {labels.shape} != {shape}')
        # Use union bounding box; missing labels remain explicit zero-support rows.
        present_axes = [np.flatnonzero(np.any(labels, axis=tuple(j for j in range(3) if j != i))) for i in range(3)]
        bounds = tuple(slice(int(a[0]), int(a[-1])+1) if len(a) else slice(0,0) for a in present_axes)
        native = labels[bounds]
        atomic_write(folder/'outer_bounds.txt', ', '.join(f'{b.start}:{b.stop}' for b in bounds))
        # NIfTI-to-NIfTI comparison when available; the native warp itself uses tissue voxel coordinates.
        nifti_paths = [p for p in (seg_path, region_path, *paths.values()) if p and str(p).endswith(('.nii.gz','.nii'))]
        ref = nib.load(str(nifti_paths[0])).affine if nifti_paths and not args.array_grid else None
        if args.array_grid:
            expected_res = None
        seg = load_crop(seg_path, shape, bounds, reference=ref, expected_res=expected_res, jobs=jobs) if seg_path else None
        atlas = load_crop(region_path, shape, bounds, reference=ref, expected_res=expected_res, jobs=jobs) if region_path else None
        boxes = None
        if region_path or any(m == 'cell_density' for m,t in pending):
            boxes = [cluster_bbox(int(cid),native) for cid in ids]
        def save(metric, tag, df):
            key=(metric,tag); path=outputs[key]
            atomic_write(path, df=df)
            manifest[str(path.resolve())] = dict(signature=keys[key], output=file_stamp(path), inputs=common,
                                                intensity=source_stamps.get(tag) if metric.startswith('mean_') else None,
                                                cluster_map=str(moving), metric=metric, intensity_tag=tag)
            atomic_write(manifest_path,json.dumps(manifest,indent=2))
            print(f'    Saved {path}')
        def subregions(metric, tag, intensity=None):
            rows=[]
            for box in boxes:
                rows.extend(metric_in_subregions_of_cluster(box,native,atlas,seg,xy,z,args.connect,metric,intensity,lookup))
            df=pd.DataFrame(rows)
            if df.empty:
                raise ValueError(f'{sample}: no atlas subregions overlap selected clusters')
            df['sample']=sample.name; df['intensity_tag']=tag
            save(metric,tag,df.sort_values(['cluster_ID','region_ID']))
        density_tasks=[m for m,t in pending if not m.startswith('mean_')]
        if density_tasks:
            if region_path:
                for metric in density_tasks: subregions(metric,'')
            else:
                counts=accumulate(native,ids,seg=seg,jobs=jobs,block_size=args.block_size)
                if 'cell_density' in density_tasks:
                    counts['cell_count']=np.zeros_like(counts['voxels'])
                    for box in boxes:
                        result=metric_in_cluster(box,native,seg,xy,z,args.connect,'cell_density')
                        counts['cell_count'][box[0]]=result[1]
                for metric in density_tasks:
                    df = metric_rows(sample.name,ids,counts,metric,voxel_volume)
                    if metric == 'cell_density':
                        box_df = pd.DataFrame(boxes, columns=['cluster_ID','xmin','xmax','ymin','ymax','zmin','zmax'])
                        df = df.merge(box_df, on='cluster_ID', validate='one_to_one')
                    save(metric,'',df)
        for tag,path in paths.items():
            requested=[m for m,t in pending if t==tag and m.startswith('mean_')]
            if not requested: continue
            intensity=load_crop(path,shape,bounds,args.channel,reference=ref,expected_res=expected_res,jobs=jobs)
            if region_path:
                for metric in requested: subregions(metric,tag,intensity)
            else:
                counts=accumulate(native,ids,seg=seg if 'mean_in_seg_in_cluster' in requested else None,
                                  intensity=intensity,means=requested,jobs=jobs,block_size=args.block_size)
                for metric in requested: save(metric,tag,metric_rows(sample.name,ids,counts,metric,voxel_volume,tag))
            del intensity
    verbose_end_msg()


if __name__ == '__main__':
    main()
