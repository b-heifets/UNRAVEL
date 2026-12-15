#!/usr/bin/env python3

"""
Use ``cstats_mean_intensity`` (``cmi``) to extract mean voxel intensities (raw intensity or z-score) within clusters.

Specify -mn z for z-scored inputs; the default measurement tag is intensity.
Use -o to provide a concise output directory while retaining source-map provenance.

If an atlas is provided with ``--atlas/-a``, this measures mean intensity in each
atlas region within each cluster.

Prereqs:
    - ``vstats``
    - ``cstats_fdr`` or ``cstats_clusters`` to generate a rev_cluster_index.nii.gz

Inputs:
    - Cluster index image from ``cstats_fdr`` or ``cstats_clusters``
    - NIfTI images to measure
    - Optional atlas image in the same space/resolution as the cluster index

Outputs:
    - Cluster-only mode:
        ./cluster_mean_<measure>_<cluster_index>/image_name.csv
        (or the path specified with -o/--output-dir)
        Columns: condition, sample, cluster_ID, n_voxels, mean_intensity (unchanged for compatibility)

    - Cluster-region mode:
        ./cluster_region_mean_<measure>_<cluster_index>/image_name.csv
        (or the path specified with -o/--output-dir)
        Columns: condition, sample, cluster_ID, region_ID, region, abbr, n_voxels, mean_intensity

Next steps:
    - cd cluster_mean_intensity... or cluster_region_mean_intensity...
    - Concatenate outputs:
        tabular_concat -i '`*`.csv' -a 0 -o concat/concat.csv -v
    - Summarize:
        cstats_mean_intensity_summary --order Control Treatment --labels Control Treatment -t ttest

Usage:
------
    cstats_mean_intensity -mn z -i path/rev_cluster_index.nii.gz -ip '*.nii.gz' [-o cmz_contrast_t1] [-c 1 2 3] [-v]

Usage for region means within clusters:
---------------------------------------
    cstats_mean_intensity -mn z -i path/rev_cluster_index.nii.gz -a path/atlas.nii.gz [-ip '`*`.nii.gz'] [-c 1 2 3] [-r 10 20 30] [-v]
"""

import csv
import json
import re
import nibabel as nib
import numpy as np
import pandas as pd
from pathlib import Path
from rich.traceback import install

from unravel.core.config import Configuration
from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM
from unravel.core.img_io import load_3D_img
from unravel.core.utils import log_command, match_files, verbose_start_msg, verbose_end_msg
from unravel.core.mean_intensity_common import (
    prepare_roi_index, roi_mean_rows, validate_measure_name, write_measure_manifest,
)


def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)

    reqs = parser.add_argument_group('Required arguments')
    reqs.add_argument(
        '-i', '--input',
        help='Path/rev_cluster_index.nii.gz from ``cstats_fdr`` or ``cstats_clusters``',
        required=True,
        action=SM,
    )

    opts = parser.add_argument_group('Optional args')
    opts.add_argument(
        '-ip', '--input_pattern',
        help="Glob pattern(s) for NIfTI images to quantify. Default: '*.nii.gz'",
        default='*.nii.gz',
        nargs='*',
        action=SM,
    )
    opts.add_argument(
        '-a', '--atlas',
        help='Optional atlas image. If provided, measure mean intensity in each region within each cluster.',
        action=SM,
    )
    opts.add_argument(
        '-c', '--clusters',
        help='Space-separated list of cluster IDs to process. Default: all clusters',
        nargs='*',
        type=int,
        action=SM,
    )
    opts.add_argument(
        '-r', '--regions',
        help='Space-separated list of region IDs to process when --atlas is provided. Default: all regions within clusters',
        nargs='*',
        type=int,
        action=SM,
    )
    opts.add_argument(
        '-l', '--lut',
        help='Optional region LUT CSV path or CSV name in unravel/core/csvs/. Expected columns: Region_ID, Region, Abbr. Default: CCFv3-2020__regionID_side_IDpath_region_abbr.csv',
        default='CCFv3-2020__regionID_side_IDpath_region_abbr.csv',
        action=SM,
    )
    opts.add_argument(
        '-mn', '--measure-name',
        default='intensity', action=SM,
        help='Short measurement tag for output folders (e.g. z, intensity, raw). Default: intensity',
    )
    opts.add_argument(
        '-o', '--output-dir',
        help='Optional output directory for CSVs and provenance manifest. '
             'Default: cluster_mean_<measure>_<cluster_index> '
             '(or cluster_region_mean_<measure>_<cluster_index>).',
        action=SM,
    )

    general = parser.add_argument_group('General arguments')
    general.add_argument('-v', '--verbose', help='Increase verbosity', action='store_true', default=False)

    return parser.parse_args()

# TODO: With rstats, data from all samples is consolidated into a single CSV per metric. This could be done here too

def build_label_index(cluster_index, atlas=None, clusters=None, regions=None):
    """Build compact ROI index shared with rstats (supports large Allen IDs)."""
    return prepare_roi_index(cluster_index, secondary=atlas,
                             allowed_primary=clusters, allowed_secondary=regions)


def calculate_mean_intensity(img, index):
    """Compute cluster or cluster-region means from the reusable ROI index."""
    return roi_mean_rows(img, index, primary_name='cluster_ID', secondary_name='region_ID')


def write_rows_to_csv(rows, output_file, condition, sample):
    """Write mean intensity rows to CSV with a stable column order."""

    if not rows:
        return

    has_regions = "region_ID" in rows[0]

    if has_regions:
        fieldnames = [
            "condition",
            "sample",
            "cluster_ID",
            "region_ID",
            "region",
            "abbr",
            "n_voxels",
            "mean_intensity",
        ]
    else:
        fieldnames = [
            "condition",
            "sample",
            "cluster_ID",
            "n_voxels",
            "mean_intensity",
        ]

    with open(output_file, "w", newline="") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()

        for row in rows:
            writer.writerow({
                "condition": condition,
                "sample": sample,
                **row,
            })


def condition_sample_from_filename(file):
    """
    Extract condition and sample from filename.

    Expected after utils_prepend-style naming:
        `Condition_sampleXX_....`

    Falls back gracefully if the filename does not contain both fields.
    """

    stem = Path(file).name.replace(".nii.gz", "").replace(".nii", "")
    parts = stem.split("_")

    if len(parts) >= 2:
        return parts[0], parts[1]

    return "", stem


def add_region_metadata(rows, region_lut):
    """Add region and abbr columns to cluster-region rows."""
    if not rows or "region_ID" not in rows[0]:
        return rows

    for row in rows:
        info = region_lut.get(int(row["region_ID"]), {})
        row["region"] = info.get("region", "")
        row["abbr"] = info.get("abbr", "")

    return rows


def resolve_lut_path(lut):
    """Resolve LUT path from explicit path or unravel/core/csvs/."""
    if lut is None:
        return None

    lut_path = Path(lut)
    if lut_path.exists():
        return lut_path

    core_lut = Path(__file__).parent.parent / 'core' / 'csvs' / lut
    if core_lut.exists():
        return core_lut

    raise FileNotFoundError(f"Could not find LUT CSV: {lut}")


def load_region_lut(lut):
    """Load region LUT as a dictionary keyed by Region_ID."""

    lut_path = resolve_lut_path(lut)

    if lut_path is None:
        return {}

    df = pd.read_csv(lut_path)

    if "Region_ID" not in df.columns:
        raise KeyError("LUT must contain a Region_ID column.")

    if "Region" not in df.columns and "Name" in df.columns:
        df = df.rename(columns={"Name": "Region"})

    for col in ["Region", "Abbr"]:
        if col not in df.columns:
            df[col] = ""

    df = df[["Region_ID", "Region", "Abbr"]].drop_duplicates(subset=["Region_ID"])

    return {
        int(row["Region_ID"]): {
            "region": row["Region"],
            "abbr": row["Abbr"],
        }
        for _, row in df.iterrows()
    }


@log_command
def main():
    install()
    args = parse_args()
    measure = validate_measure_name(args.measure_name)
    Configuration.verbose = args.verbose
    verbose_start_msg()

    cluster_index_img = load_3D_img(args.input, verbose=args.verbose)

    if not np.issubdtype(cluster_index_img.dtype, np.integer):
        raise ValueError("The cluster index must be an integer image.")

    atlas_img = None
    if args.atlas:
        atlas_img = load_3D_img(args.atlas, verbose=args.verbose)

        if not np.issubdtype(atlas_img.dtype, np.integer):
            raise ValueError("The atlas must be an integer label image.")

        if cluster_index_img.shape != atlas_img.shape:
            raise ValueError("Cluster index and atlas must have the same shape.")
        
    region_lut = load_region_lut(args.lut) if args.atlas else {}

    label_index = build_label_index(
        cluster_index_img,
        atlas=atlas_img,
        clusters=args.clusters,
        regions=args.regions,
    )

    mode = f"cluster_region_mean_{measure}" if args.atlas else f"cluster_mean_{measure}"
    input_name = str(Path(args.input).name).replace(".nii.gz", "")
    output_folder = (Path(args.output_dir).expanduser() if args.output_dir
                     else Path(f"{mode}_{input_name}"))
    output_folder.mkdir(parents=True, exist_ok=True)

    # Preserve the source image and output measure for downstream summaries.
    source = Path(args.input).expanduser().resolve()
    stat = source.stat()
    write_measure_manifest(output_folder, measure,
                           cluster_map=[str(source), stat.st_size, stat.st_mtime_ns],
                           analysis_type='cluster_region' if args.atlas else 'cluster')

    if args.verbose:
        n_labels = len(label_index.counts)
        if args.atlas:
            print(f"\nProcessing {n_labels} cluster-region pairs.\n")
        else:
            print(f"\nProcessing {n_labels} clusters.\n")

    files = match_files(args.input_pattern)

    for file in files:
        if not str(file).endswith(".nii.gz"):
            continue

        nii = nib.load(file)
        img = np.asanyarray(nii.dataobj, dtype=nii.header.get_data_dtype()).squeeze()

        if img.shape != cluster_index_img.shape:
            raise ValueError(f"{file} does not have the same shape as the cluster index.")

        rows = calculate_mean_intensity(img, label_index)

        output_filename = str(file.name).replace(".nii.gz", ".csv")
        output = output_folder / output_filename

        if args.atlas:
            rows = add_region_metadata(rows, region_lut)

        condition, sample = condition_sample_from_filename(file)
        write_rows_to_csv(rows, output, condition, sample)

    print(f"Cluster mean {measure} intensity CSVs written to ./{output_folder}/")

    verbose_end_msg()


if __name__ == "__main__":
    main()