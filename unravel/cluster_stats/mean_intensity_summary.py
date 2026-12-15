#!/usr/bin/env python3

"""
Summarize and plot mean voxel intensities (e.g. raw intensity or standardized z-scores) in clusters.

This script handles two input schemas:

Cluster-only CSVs from ``cstats_mean_intensity``:
    sample, cluster_ID, n_voxels, mean_intensity

Cluster-region CSVs from ``cstats_mean_intensity -a atlas.nii.gz``:
    sample, cluster_ID, region_ID, n_voxels, mean_intensity

Outputs:
    - cluster_mean_intensity_summary/cluster_<cluster_id>.pdf
    - cluster_region_mean_intensity_summary/cluster_<cluster_id>_region_<region_id>.pdf
    - Summary CSV with t-test, Tukey, or Dunnett results
    - Wide group summary (N, mean, SD, SEM, differences, Hedges g)
    - Optional group-mean heatmap (PDF), centered within each cluster or cluster-region pair
    - Optional cluster_anatomy.csv, full-name anatomical subtitle, and anatomy annotations

Note:
    - The first word of each CSV filename is used as the group name.
      Example: Control_sample01_cFos_z.csv -> group = Control
    - If significant differences are found, a prefix '_' is added to the plot filename.
    - For Dunnett's test, the first group in --order is used as the control.
    - --heatmap -s generates the heatmap and CSVs without individual plots.
    - Heatmap centering subtracts the unweighted mean across groups; it does not z-score rows.
    - Use -mn z to label outputs/axes for z-score data (default: infer from cmi manifest).
    - The CSV data column remains mean_intensity for compatibility.
    - Whole-cluster anatomy uses --atlas or $ATLAS and the cluster map in the cmi manifest.
    - Use --cluster-index if the original map was moved or no manifest is available.
    - Region percentages refer to the entire original cluster, not just atlas-labeled voxels.
    - Anatomy legends use LUT RGB colors; heatmap label colors are darkened if needed for legibility.
    - --atlas annotates whole clusters; it does not split fluorescence measurements.

Usage for cluster-only t-tests:
-------------------------------
    cstats_mean_intensity_summary --order Control Treatment --labels Control Treatment -t ttest [-v]

Usage for cluster-region Dunnett tests:
---------------------------------------
    cstats_mean_intensity_summary \\
        --order Saline MBDB MDAI RMDMA SMDMA \\
        --labels Saline MBDB MDAI R-MDMA S-MDMA \\
        -t dunnett \\
        -alt greater \\
        [-c 1 2 3] \\
        [-r 101 102 103] \\
        [-v]

Usage with optional region LUT:
-------------------------------
    cstats_mean_intensity_summary \\
        --order Saline MBDB MDAI RMDMA SMDMA \\
        --labels Saline MBDB MDAI R-MDMA S-MDMA \\
        -t dunnett \\
        -l CCFv3-2020__regionID_side_IDpath_region_abbr.csv \\
        -v
"""

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch
from itertools import combinations
import numpy as np
import json
import os
import re
import pandas as pd
import seaborn as sns
import textwrap
from pathlib import Path
from rich import print
from rich.traceback import install
from scipy.stats import ttest_ind, dunnett
from statsmodels.stats.multicomp import pairwise_tukeyhsd

from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM
from unravel.core.config import Configuration
from unravel.core.utils import log_command, verbose_start_msg, verbose_end_msg
from unravel.core.mean_intensity_common import (
    pairwise_mean_tests, draw_mean_barplot, validate_measure_name as shared_validate_measure,
    measure_ylabel, group_descriptive_summary, apply_fdr_to_tests,
)


DEFAULT_ATLAS_LUT = "CCFv3-2020_info.csv"
DEFAULT_REGION_LUT = "CCFv3-2020__regionID_side_IDpath_region_abbr.csv"

# Prefer Arial, with portable fallbacks.
mpl.rcParams['font.family'] = 'sans-serif'
mpl.rcParams['font.sans-serif'] = ['Arial', 'Liberation Sans', 'DejaVu Sans']


def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)

    reqs = parser.add_argument_group('Required arguments')
    reqs.add_argument(
        '--order',
        nargs='*',
        help="Group order for plotting and stats. Must match first word of CSV filenames. For Dunnett's test, the first group is the control.",
        required=True,
        action=SM,
    )
    reqs.add_argument(
        '--labels',
        nargs='*',
        help='Group labels in the same order as --order.',
        required=True,
        action=SM,
    )

    opts = parser.add_argument_group('Optional args')
    opts.add_argument(
        '-c', '--cluster_ids',
        help='List of cluster IDs to process. Default: all clusters.',
        nargs='*',
        type=int,
        action=SM,
    )
    opts.add_argument(
        '-r', '--region_ids',
        help='List of region IDs to process when input CSVs contain region_ID. Default: all regions.',
        nargs='*',
        type=int,
        action=SM,
    )
    opts.add_argument(
        '-t', '--test',
        help='Choose between "tukey", "dunnett", and "ttest". Default: ttest for 2 groups, tukey for >2 groups.',
        default=None,
        choices=['tukey', 'dunnett', 'ttest'],
        action=SM,
    )
    opts.add_argument(
        '-alt', '--alternate',
        help="Alternative for Dunnett's test: {'two-sided', 'less', 'greater'}. Default: two-sided.",
        default='two-sided',
        action=SM,
    )
    opts.add_argument(
        '-y', '--ylabel',
        help='Plot Y-axis label. Default depends on --measure-name.',
        default=None,
        action=SM,
    )
    opts.add_argument(
        '-l', '--lut',
        help='Region LUT path or bundled CSV name. Default: CCFv3-2020_info.csv for cluster anatomy; CCFv3-2020 region/side LUT for subregions.',
        default=None,
        action=SM,
    )
    opts.add_argument(
        '-sa', '--symbol_alpha',
        help='Opacity of individual data-point symbols. Default: 0.5',
        type=float,
        default=0.5,
        action=SM,
    )
    opts.add_argument(
        '-s', '--skip_plots',
        help='Skip individual cluster plots; still write CSVs and any requested heatmap.',
        action='store_true',
        default=False,
    )

    opts.add_argument('-q', '--q', type=float, default=None, action=SM,
                      help='Optional BH-FDR across all tested cluster/region comparisons; default no cluster-level FDR.')

    opts.add_argument('-mn', '--measure-name', action=SM, default=None,
                      help='Short measurement tag (z, intensity, raw). Default: read from cmi manifest or input folder; otherwise "intensity".')

    opts.add_argument('-a', '--atlas', default=os.environ.get('ATLAS') or None, action=SM,
                      help='Atlas for whole-cluster anatomy. Default: $ATLAS if set.')
    opts.add_argument('--cluster-index', action=SM,
                      help='Cluster index for anatomy. Default: source from mean_intensity_manifest.json (or legacy mean_IF_manifest.json).')
    opts.add_argument('--heatmap', action='store_true',
                      help='Save a heatmap of group means centered within each cluster.')

    general = parser.add_argument_group('General arguments')
    general.add_argument('-v', '--verbose', help='Increase verbosity. Default: False.', action='store_true', default=False)

    return parser.parse_args()


def validate_measure_name(value):
    """Short tag used to distinguish normalized and unnormalized data in output paths."""
    return shared_validate_measure(value)


def resolve_measure_name(explicit):
    """Prefer explicit tag; otherwise infer from cmi metadata or its directory name."""
    if explicit is not None:
        return validate_measure_name(explicit)
    manifest = next((f for f in (Path('mean_intensity_manifest.json'), Path('mean_IF_manifest.json')) if f.is_file()), None)
    if manifest is not None:
        try:
            measure = json.loads(manifest.read_text()).get('measure_name')
            if measure:
                return validate_measure_name(measure)
        except (ValueError, TypeError, OSError):
            pass
    match = re.match(r'^cluster(?:_region)?_mean_(.+?)_.+$', Path.cwd().name)
    return validate_measure_name(match.group(1) if match else 'intensity')


def default_ylabel(measure):
    return measure_ylabel(measure)


def significance_label(p_value):
    """Return significance stars from a p-value."""
    if p_value < 0.0001:
        return '****'
    if p_value < 0.001:
        return '***'
    if p_value < 0.01:
        return '**'
    if p_value < 0.05:
        return '*'
    return 'n.s.'


def safe_filename(text):
    """Make text safe for file names."""
    return str(text).replace("/", "-").replace(" ", "_")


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


def parse_region_color(value):
    """Read an RGB triplet or hexadecimal color; missing/invalid values stay empty."""
    if pd.isna(value):
        return None
    value = str(value).strip()
    match = re.fullmatch(r'rgb\(\s*(\d+(?:\.0+)?)\s*,\s*(\d+(?:\.0+)?)\s*,\s*(\d+(?:\.0+)?)\s*\)', value, re.I)
    if match:
        rgb = np.array([float(v) for v in match.groups()])
        return mpl.colors.to_hex(rgb / 255) if np.all(rgb <= 255) else None
    if re.fullmatch(r'#?[0-9a-fA-F]{6}', value):
        return '#' + value.lstrip('#').lower()
    return None


def load_region_lut(lut):
    """Load optional region LUT."""
    lut_path = resolve_lut_path(lut)

    if lut_path is None:
        return None

    df = pd.read_csv(lut_path)

    if 'Region_ID' not in df:
        if 'lowered_ID' not in df:
            raise KeyError('LUT must contain Region_ID or lowered_ID.')
        df = df.rename(columns={'lowered_ID': 'Region_ID'})
    for old, new in [('Name', 'Region'), ('full_structure_name', 'Region'),
                     ('abbreviation', 'Abbr'), ('general_region', 'General_region')]:
        if new not in df and old in df:
            df = df.rename(columns={old: new})
    # The bundled CCFv3 info table uses sunburst = "rgb(r,g,b)".
    colors = pd.Series(None, index=df.index, dtype=object)
    for col in ('sunburst', 'color_hex_triplet', 'RGB', 'rgb'):
        if col in df:
            colors = colors.combine_first(df[col].map(parse_region_color))
    if {'R', 'G', 'B'} <= set(df.columns):
        colors = colors.combine_first(df[['R', 'G', 'B']].apply(
            lambda row: parse_region_color(f'rgb({row.R},{row.G},{row.B})'), axis=1))
    df['Color'] = colors
    cols = ['Region_ID', 'Region', 'Abbr', 'General_region', 'Color']
    df = df.reindex(columns=cols)
    df['Region_ID'] = pd.to_numeric(df['Region_ID'], errors='coerce')
    return df.dropna(subset=['Region_ID']).drop_duplicates('Region_ID')


def get_region_info(region_id, region_lut=None):
    """Return region name and abbreviation if available."""
    if region_lut is None:
        return None, None

    match = region_lut[region_lut["Region_ID"] == region_id]

    if match.empty:
        return None, None

    row = match.iloc[0]
    region = row["Region"] if "Region" in row.index else None
    abbr = row["Abbr"] if "Abbr" in row.index else None

    return (None if pd.isna(region) else region, None if pd.isna(abbr) else abbr)


def resolve_cluster_index(explicit=None):
    """Use the exact cluster index recorded by cmi, unless explicitly overridden."""
    if explicit:
        return Path(explicit).expanduser().resolve(strict=True)
    manifest = next((f for f in (Path('mean_intensity_manifest.json'), Path('mean_IF_manifest.json')) if f.is_file()), None)
    if manifest is None:
        raise FileNotFoundError('No mean-intensity manifest found; supply --cluster-index.')
    stamp = json.loads(manifest.read_text()).get('cluster_map')
    if not isinstance(stamp, list) or len(stamp) != 3:
        raise ValueError(f'Invalid cluster_map in {manifest.name}; supply --cluster-index.')
    path = Path(stamp[0])
    if not path.is_file():
        raise FileNotFoundError(f'{path}: source cluster map missing; supply --cluster-index.')
    stat = path.stat()
    if [stat.st_size, stat.st_mtime_ns] != stamp[1:]:
        raise ValueError(f'{path}: cluster map changed since cmi. Rerun cmi before annotating.')
    return path


def general_structure_name(name):
    """Remove only atlas laminar suffixes; retain named anatomical subregions."""
    if not isinstance(name, str) or not name.strip():
        return None
    return re.sub(r',\s*layer\s+[\w/+-]+$', '', name.strip(), flags=re.IGNORECASE)


def general_region_from_overlap(ranked, lookup, cluster_volume):
    """Dominant non-laminar full name, weighted by atlas overlap volume."""
    groups = {}
    for rid, volume in ranked:
        info = lookup.get(rid, {})
        full_name = general_structure_name(info.get('Region'))
        if full_name is None:
            continue
        entry = groups.setdefault(full_name, dict(volume=0.0, color=info.get('Color')))
        entry['volume'] += volume
    if not groups:
        return None, None, None
    name, entry = max(groups.items(), key=lambda pair: pair[1]['volume'])
    return name, 100 * entry['volume'] / cluster_volume, entry['color']


def cluster_anatomy(cluster_index, atlas_path, lut, ids):
    """Atlas overlap of the selected whole clusters; no fluorescence is remeasured."""
    import nibabel as nib
    from unravel.cluster_stats.sunburst import calculate_regional_volumes

    def affine_mm(nii):
        factor = {'unknown': 1, 'mm': 1, 'micron': .001, 'meter': 1000}[nii.header.get_xyzt_units()[0]]
        affine = nii.affine.copy()
        affine[:3, :] *= factor
        return affine

    ci, at = nib.load(str(cluster_index)), nib.load(str(atlas_path))
    affine, atlas_affine = affine_mm(ci), affine_mm(at)
    if len(ci.shape) != 3 or ci.shape != at.shape or not np.allclose(affine, atlas_affine, rtol=1e-5, atol=1e-4):
        raise ValueError('Cluster index and atlas grids differ. Use the matching atlas.')
    labels, atlas = np.asanyarray(ci.dataobj), np.asanyarray(at.dataobj)
    for img in (labels, atlas):
        if not np.isfinite(img).all() or np.any(img < 0) or np.any(img != np.floor(img)):
            raise ValueError('Cluster index and atlas must contain nonnegative integer labels.')
    res = nib.affines.voxel_sizes(affine) * 1000
    voxel_volume = np.prod(res) / 1e9
    if not np.isfinite(voxel_volume) or voxel_volume <= 0:
        raise ValueError('Invalid atlas voxel volume.')
    lookup = lut.set_index('Region_ID').to_dict('index')
    rows = []
    for cid in sorted(set(ids)):
        mask = labels == cid
        n = np.count_nonzero(mask)
        if not n:
            raise ValueError(f'Cluster {cid} absent from source cluster index.')
        volume = n * voxel_volume
        overlaps = calculate_regional_volumes(mask, atlas, res)
        ranked = sorted(overlaps.items(), key=lambda item: (-item[1], item[0]))
        cog = [axis.mean() for axis in np.nonzero(mask)]
        row = dict(cluster_ID=cid, cluster_volume_mm3=volume,
                   atlas_labeled_percent=100 * sum(overlaps.values()) / volume,
                   cog_x_vox=cog[0], cog_y_vox=cog[1], cog_z_vox=cog[2],
                   dominant_region_ID=None, dominant_region=None, dominant_abbr=None,
                   dominant_region_percent=None, general_region=None, top_regions='',
                   dominant_color=None, top_region_colors='',
                   general_region_percent=None, general_region_color=None)
        top, colors = [], []
        for i, (rid, rv) in enumerate(ranked[:4]):
            info = lookup.get(rid, {})
            abbr = info.get('Abbr')
            abbr = str(abbr) if pd.notna(abbr) and str(abbr) else f'ID {rid}'
            pct = 100 * rv / volume
            top.append(f'{abbr} ({pct:.1f}%)')
            color = info.get('Color')
            color = color if pd.notna(color) else '#808080'
            colors.append(color)
            if i == 0:
                row.update(dominant_region_ID=int(rid), dominant_region=info.get('Region'),
                           dominant_abbr=abbr, dominant_region_percent=pct,
                           general_region=info.get('General_region'),
                           dominant_color=info.get('Color'))
        general_name, general_percent, general_color = general_region_from_overlap(
            ranked, lookup, volume)
        row.update(general_region=general_name,
                   general_region_percent=general_percent,
                   general_region_color=general_color)
        row['top_regions'] = '; '.join(top)
        row['top_region_colors'] = '; '.join(colors)
        rows.append(row)
    return pd.DataFrame(rows)


def load_all_data():
    """Load all CSVs once and add group names from filenames."""
    dfs = []

    for filename in os.listdir():
        if filename.endswith(".csv"):
            group_name = filename.split("_")[0]
            df = pd.read_csv(filename)
            df["group"] = group_name
            dfs.append(df)

    if not dfs:
        raise FileNotFoundError("No CSV files found in the working directory.")

    df = pd.concat(dfs, ignore_index=True)

    if "cluster_ID" not in df.columns:
        raise KeyError("Input CSVs must contain cluster_ID.")

    # For backward compatibility
    if "mean_intensity" not in df.columns:
        if "mean_IF_intensity" in df.columns:
            df["mean_intensity"] = df["mean_IF_intensity"]
        else:
            raise KeyError(
                "Input CSVs must contain mean_intensity or mean_IF_intensity."
            )

    return df


# Statistical comparisons are centralized so cstats and rstats use identical
# underlying tests and full-precision Tukey p-values.


def safe_col_name(text):
    """Make text safe for CSV column names."""
    return (
        str(text)
        .replace(" ", "_")
        .replace("-", "_")
        .replace("/", "_")
        .replace("(", "")
        .replace(")", "")
    )


def group_summary(df, order, id_cols, region_lut=None):
    """Shared effect-size calculations; retain cstats anatomy annotations."""
    wide = group_descriptive_summary(df, order, id_cols)
    if 'region_ID' in id_cols and region_lut is not None:
        info = [get_region_info(r, region_lut) for r in wide['region_ID']]
        wide.insert(len(id_cols), 'region', [name for name, _ in info])
        wide.insert(len(id_cols) + 1, 'abbr', [abbr for _, abbr in info])
        wide['region_color'] = wide['region_ID'].map(region_lut.set_index('Region_ID')['Color'])
    return wide


def readable_anatomy_color(color):
    """Keep original atlas RGB; darken only exceptionally pale text on white.

    Most atlas colors remain unchanged. Only colors with relative luminance
    above 0.70 (e.g. pale cerebellar yellows) are adjusted, and then only to
    luminance 0.48. Legend swatches always retain the original atlas RGB.
    """
    try:
        rgb = np.asarray(mpl.colors.to_rgb(color), dtype=float)
    except (ValueError, TypeError):
        return '#333333'

    def luminance(v):
        linear = np.where(v <= .04045, v / 12.92, ((v + .055) / 1.055)**2.4)
        return float(np.dot(linear, [.2126, .7152, .0722]))

    if luminance(rgb) <= .70:
        return color  # Exact, unmodified atlas RGB for ordinary regions.
    while luminance(rgb) > .48:
        rgb *= .97
    return mpl.colors.to_hex(rgb)


def color_heatmap_ticklabels(ax, rows):
    """Color complete row labels, retaining contrast against a white background."""
    column = 'region_color' if 'region_ID' in rows else 'dominant_color'
    if column not in rows:
        return
    for tick, color in zip(ax.get_yticklabels(), rows[column]):
        if pd.isna(color):
            continue
        # Match subtitle colors: preserve original RGB unless exceptionally pale.
        tick.set_color(readable_anatomy_color(color))


def plot_heatmap(summary, order, labels, ylabel, output):
    """Center group means within each ROI, retaining the original measurement units."""
    means = summary[[f'mean_{safe_col_name(group)}' for group in order]].copy()
    means.columns = labels
    centered = means.sub(means.mean(axis=1), axis=0)
    row_labels = summary['cluster_ID'].astype(str)
    row_axis_label = 'Cluster ID: Region'
    if 'region_ID' in summary:
        regions = summary['region_ID'].astype(str)
        if 'abbr' in summary:
            regions = summary['abbr'].fillna('').astype(str)
            regions = regions.where(regions.eq(''), regions + ' | ') + summary['region_ID'].astype(str)
        row_labels += ': ' + regions
        row_axis_label = 'Cluster ID: Region'
    elif 'dominant_abbr' in summary:
        row_labels += ': ' + summary['dominant_abbr'].fillna('Unlabeled').replace('', 'Unlabeled')
        row_axis_label = 'Cluster ID: Region'
    centered.index = row_labels

    # Use a common symmetric color scale across pages, not per-row z-scores.
    limit = np.nanmax(np.abs(centered.to_numpy()))
    if not np.isfinite(limit) or limit == 0:
        limit = 1.0
    with PdfPages(output) as pdf:
        for start in range(0, len(centered), 40):
            page = centered.iloc[start:start + 40]
            fig, ax = plt.subplots(figsize=(max(5, 0.85 * len(order) + 2),
                                             max(2.8, 0.30 * len(page) + 1.6)))
            sns.heatmap(page, cmap='RdBu_r', center=0, vmin=-limit, vmax=limit,
                        mask=page.isna(), linewidths=0.25, linecolor='white',
                        cbar_kws={'label': f'{ylabel} (row-centered)'},
                        xticklabels=True, yticklabels=True, ax=ax)
            ax.set_xlabel('')
            ax.set_ylabel(row_axis_label)
            plt.setp(ax.get_xticklabels(), rotation=30, ha='right', rotation_mode='anchor')
            ax.tick_params(axis='y', rotation=0)
            color_heatmap_ticklabels(ax, summary.iloc[start:start + len(page)])
            ax.set_title('Group means centered within each row')
            fig.tight_layout()
            pdf.savefig(fig, bbox_inches='tight')
            plt.close(fig)
    print(f'Heatmap saved to ./{output}')


def write_dunnett_wide_csv(test_df_all, output_folder, output_prefix, order, anatomy=None):
    """
    Write a wide-format Dunnett summary CSV.

    One row per cluster or cluster-region pair.
    Columns include group means, n values, treatment-control diffs,
    adjusted p-values, and significance labels.
    """

    control_group = order[0]
    control_col = safe_col_name(control_group)

    id_cols = ["cluster_ID"]
    if "region_ID" in test_df_all.columns:
        id_cols.append("region_ID")

    metadata_cols = [col for col in ["region", "abbr"] if col in test_df_all.columns]

    rows = []

    for keys, df in test_df_all.groupby(id_cols, sort=True):
        if not isinstance(keys, tuple):
            keys = (keys,)

        row = dict(zip(id_cols, keys))

        for col in metadata_cols:
            values = df[col].dropna().unique()
            row[col] = values[0] if len(values) > 0 else ""

        row["control_group"] = control_group

        # Add n and mean columns for the control group.
        control_rows = df[df["group1"] == control_group]
        if not control_rows.empty:
            row[f"n_{control_col}"] = control_rows["n_group1"].iloc[0]
            row[f"mean_{control_col}"] = control_rows["mean_group1"].iloc[0]
        else:
            row[f"n_{control_col}"] = np.nan
            row[f"mean_{control_col}"] = np.nan

        # Add n and mean columns for each treatment group.
        for group in order[1:]:
            group_col = safe_col_name(group)
            match = df[df["group2"] == group]

            if match.empty:
                row[f"n_{group_col}"] = np.nan
                row[f"mean_{group_col}"] = np.nan
            else:
                match = match.iloc[0]
                row[f"n_{group_col}"] = match["n_group2"]
                row[f"mean_{group_col}"] = match["mean_group2"]

        # Add treatment-control differences.
        for group in order[1:]:
            group_col = safe_col_name(group)
            match = df[df["group2"] == group]

            if match.empty:
                row[f"diff_{group_col}_minus_{control_col}"] = np.nan
            else:
                row[f"diff_{group_col}_minus_{control_col}"] = match["diff_group2_minus_group1"].iloc[0]

        # Add Dunnett-adjusted p-values and significance labels.
        for group in order[1:]:
            group_col = safe_col_name(group)
            match = df[df["group2"] == group]

            if match.empty:
                row[f"p_adj_{control_col}_v_{group_col}"] = np.nan
                row[f"sig_{control_col}_v_{group_col}"] = ""
            else:
                match = match.iloc[0]
                row[f"p_adj_{control_col}_v_{group_col}"] = match["p-adj"]
                row[f"sig_{control_col}_v_{group_col}"] = match["significance"]

        rows.append(row)

    wide_df = pd.DataFrame(rows)
    if anatomy is not None:
        wide_df = wide_df.merge(anatomy, on='cluster_ID', validate='one_to_one')

    output_csv = output_folder / f"{output_prefix}_dunnett_wide.csv"
    wide_df.to_csv(output_csv, index=False)

    print(f"Wide Dunnett summary CSV saved to ./{output_csv}\n")

def run_stats(df, order, test_type, alt):
    """Shared statistics; preserve legacy cluster t-test 'p-adj' alias."""
    return pairwise_mean_tests(df, order, test_type, alt, legacy_ttest_p_adj=True)


def prepare_plot_df(df, order, labels):
    """Apply group order and labels for plotting."""
    df = df.copy()
    df["group"] = df["group"].astype(pd.CategoricalDtype(categories=order, ordered=True))
    df = df.sort_values("group")

    labels_mapping = dict(zip(order, labels))
    df["group_label"] = df["group"].map(labels_mapping)

    return df


def add_significance_bars(ax, significant_comparisons, groups, y_min, y_max):
    """Add significance bars to the plot."""
    data_range = y_max - y_min

    if data_range == 0:
        data_range = abs(y_max) if y_max != 0 else 1

    height_diff = data_range * 0.1
    y_pos = y_max + 0.5 * height_diff

    for _, row in significant_comparisons.iterrows():
        group1, group2 = row["group1"], row["group2"]

        if group1 not in groups or group2 not in groups:
            continue

        x1 = np.where(groups == group1)[0][0]
        x2 = np.where(groups == group2)[0][0]

        ax.plot(
            [x1, x1, x2, x2],
            [y_pos, y_pos + height_diff, y_pos + height_diff, y_pos],
            lw=1.0,
            c="black",
        )

        ax.text(
            (x1 + x2) * 0.5,
            y_pos + 0.8 * height_diff,
            significance_label(row["p-adj"]),
            horizontalalignment="center",
            size=12,
            color="black",
            weight="bold",
        )

        y_pos += 3 * height_diff

    return y_pos, height_diff

def get_pair_df(all_df, cluster_id, region_id=None):
    """Subset data for one cluster or cluster-region pair."""
    df = all_df[all_df["cluster_ID"] == cluster_id].copy()

    if region_id is not None:
        df = df[df["region_ID"] == region_id].copy()

    if df.empty:
        raise ValueError(f"No data found for cluster {cluster_id}, region {region_id}")

    return df

def summarize_pair(
    all_df,
    cluster_id,
    region_id=None,
    order=None,
    labels=None,
    test_type="tukey",
    alt="two-sided",
    region_lut=None,
):
    """Run stats for one cluster or cluster-region pair without plotting."""
    df = get_pair_df(all_df, cluster_id, region_id)
    df = prepare_plot_df(df, order, labels)

    test_df = run_stats(df, order, test_type, alt)

    test_df["cluster_ID"] = cluster_id

    if region_id is not None:
        region_name, region_abbr = get_region_info(region_id, region_lut)
        test_df["region_ID"] = region_id

        if region_name is not None:
            test_df["region"] = region_name
        if region_abbr is not None:
            test_df["abbr"] = region_abbr

    return test_df

def style_cluster_mean_axes(ax):
    """Use the point-outline thickness for bars, SEM, axes, and tick marks.

    Apply locally to cmis plots to avoid changing rmis or other callers of
    the shared draw_mean_barplot() function.
    """
    for patch in ax.patches:
        patch.set_linewidth(1.0)
    for line in ax.lines:  # SEM caps
        line.set_linewidth(1.0)
    for collection in ax.collections:  # SEM stems and scatter point outlines
        collection.set_linewidth(1.0)
    for name in ('left', 'bottom'):
        ax.spines[name].set_linewidth(1.0)
    ax.tick_params(axis='both', which='major', width=1.0, length=3.5)


def add_cluster_anatomy_legend(ax, anatomy, *, figure_y=None):
    """Draw original atlas-color legend, optionally in the compact figure header."""
    if anatomy is None:
        return None
    labels = [label for label in (anatomy.get('top_regions') or '').split('; ') if label]
    if not labels:
        return None
    colors = (anatomy.get('top_region_colors') or '').split('; ')
    handles = [Patch(facecolor=colors[i] if i < len(colors) and colors[i] else '#808080',
                     edgecolor='0.3', linewidth=.4, label=label)
               for i, label in enumerate(labels)]
    ncol = 1 if max(map(len, labels)) > 23 else min(2, len(labels))
    kwargs = dict(ncol=ncol, frameon=False, fontsize=8, handlelength=.9,
                  handletextpad=.45, columnspacing=1.0, labelspacing=.25,
                  borderaxespad=0)
    if figure_y is not None:
        return ax.figure.legend(handles=handles, loc='upper center',
                                bbox_to_anchor=(.57, figure_y), **kwargs)
    return ax.legend(handles=handles, loc='lower center',
                     bbox_to_anchor=(.5, 1.025), **kwargs)


def layout_cluster_anatomy_header(fig, ax, wrapped_title, anatomy):
    """Place title/subtitle/legend tightly above enlarged plotting axes.

    Header spacing is specified in inches so it remains stable for multi-line
    anatomical subtitles or legends with more than one row.
    """
    general_name = anatomy.get('general_region')
    if not isinstance(general_name, str) or not general_name:
        general_name = anatomy.get('dominant_region') or 'Unlabeled'
    subtitle = textwrap.fill(general_name, 46)
    general_color = (anatomy.get('general_region_color') or
                     anatomy.get('dominant_color') or '#333333')
    general_color = readable_anatomy_color(general_color)

    title_lines = wrapped_title.count('\n') + 1
    subtitle_lines = subtitle.count('\n') + 1
    entries = [label for label in (anatomy.get('top_regions') or '').split('; ') if label]
    ncol = (1 if max(map(len, entries)) > 23 else min(2, len(entries))) if entries else 0
    legend_rows = (len(entries) + ncol - 1) // ncol if entries else 0
    height = (4.05 + .21 * (title_lines - 1) + .18 * (subtitle_lines - 1)
              + .21 * max(0, legend_rows - 1))
    fig.set_size_inches(4.55, height)

    title_top = height - .08
    subtitle_top = title_top - .21 * title_lines - .025
    legend_top = subtitle_top - .18 * subtitle_lines - .02
    axes_top = legend_top - (.205 * legend_rows + .035 if entries else .075)

    fig.subplots_adjust(left=.168, right=.972, bottom=.52 / height,
                        top=axes_top / height)
    fig.text(.57, title_top / height, wrapped_title, ha='center', va='top',
             fontweight='bold', fontsize=12)
    fig.text(.57, subtitle_top / height, subtitle, ha='center', va='top',
             fontsize=9.2, fontweight='medium', color=general_color)
    add_cluster_anatomy_legend(ax, anatomy,
                               figure_y=legend_top / height if entries else None)


def plot_data(
    all_df,
    cluster_id,
    region_id=None,
    order=None,
    labels=None,
    test_type="tukey",
    alt="two-sided",
    ylabel="Mean intensity",
    region_lut=None,
    symbol_alpha=0.5,
    anatomy=None,
    measure_name="intensity",
    fdr_results=None,
):
    """Plot data and return stats for one cluster or cluster-region pair."""
    df = get_pair_df(all_df, cluster_id, region_id)
    df = prepare_plot_df(df, order, labels)
    test_df = run_stats(df, order, test_type, alt)
    if fdr_results is not None:
        # When -q was requested, annotate cluster plots with adjusted results.
        test_df = fdr_results.copy()
        test_df['reject'] = test_df['reject_fdr']
        test_df['significance'] = test_df['significance_fdr']

    predefined_colors = [
        "#2D67C8",  # blue
        "#D32525",  # red
        "#27AF2E",  # green
        "#FFD700",  # gold
        "#FF6347",  # tomato
        "#8A2BE2",  # blueviolet
    ]
    selected_colors = predefined_colors[:len(order)]
    group_colors = dict(zip(order, selected_colors))

    fig, ax = plt.subplots(figsize=(4.4, 4.1))
    draw_mean_barplot(ax, df, order, labels, ylabel, symbol_alpha=symbol_alpha)
    style_cluster_mean_axes(ax)

    y_max = df["mean_intensity"].max()
    y_min = df["mean_intensity"].min()

    significant_comparisons = test_df[test_df["reject"] == True]
    groups = np.array(order)

    y_pos, height_diff = add_significance_bars(
        ax,
        significant_comparisons,
        groups,
        y_min,
        y_max,
    )

    # Use modest data-space padding; large fixed margins leave unused space.
    ax.set_ylim(y_min - .9 * height_diff,
                max(y_max + 1.3 * height_diff, y_pos - .85 * height_diff))

    output_folder = Path(f"cluster_region_mean_{measure_name}_summary" if region_id is not None else f"cluster_mean_{measure_name}_summary")
    output_folder.mkdir(parents=True, exist_ok=True)

    region_name, region_abbr = get_region_info(region_id, region_lut) if region_id is not None else (None, None)

    if region_id is None:
        title = f"Cluster: {cluster_id}"
        file_stem = f"cluster_{cluster_id}"
    else:
        if region_abbr:
            safe_abbr = safe_filename(region_abbr)
            title = f"Cluster: {cluster_id}, Region: {region_id} ({region_abbr})"
            file_stem = f"cluster_{cluster_id}_{safe_abbr}_region_{region_id}"
        else:
            title = f"Cluster: {cluster_id}, Region: {region_id}"
            file_stem = f"cluster_{cluster_id}_region_{region_id}"

    wrapped_title = "\n".join(textwrap.fill(line, 42) for line in title.splitlines())
    if anatomy is not None and region_id is None:
        layout_cluster_anatomy_header(fig, ax, wrapped_title, anatomy)
    else:
        ax.set_title(wrapped_title, fontweight='bold')
        fig.tight_layout()

    file_prefix = "_" if not significant_comparisons.empty else ""
    plt.savefig(output_folder / f"{file_prefix}{file_stem}.pdf")
    plt.close()

    test_df["cluster_ID"] = cluster_id

    if region_id is not None:
        test_df["region_ID"] = region_id
        if region_name is not None:
            test_df["region"] = region_name
        if region_abbr is not None:
            test_df["abbr"] = region_abbr

    return test_df


@log_command
def main():
    install()
    args = parse_args()
    measure = resolve_measure_name(args.measure_name)
    args.ylabel = args.ylabel or default_ylabel(measure)
    Configuration.verbose = args.verbose
    verbose_start_msg()

    if (args.order and not args.labels) or (not args.order and args.labels):
        raise ValueError("Both --order and --labels must be provided together.")

    if len(args.order) != len(args.labels):
        raise ValueError("The number of entries in --order and --labels must match.")

    if len(args.order) < 2:
        raise ValueError("At least two groups are required for comparison.")

    if len(set(args.order)) != len(args.order) or len(set(args.labels)) != len(args.labels):
        raise ValueError("Group names and labels must be unique.")

    if len(args.order) == 2:
        test_type = "ttest" if args.test is None else args.test
    elif len(args.order) > 2 and args.test is None:
        test_type = "tukey"
    else:
        test_type = args.test
    
    if args.symbol_alpha < 0 or args.symbol_alpha > 1:
        raise ValueError("--symbol_alpha must be between 0 and 1.")

    print(f"\n[bold]CSVs in the working dir to process (the first word defines the groups):\n")
    for filename in os.listdir():
        if filename.endswith(".csv"):
            print(f"    {filename}")
    print()

    all_df = load_all_data()
    has_regions = "region_ID" in all_df.columns
    all_df = all_df[all_df["group"].isin(args.order)].copy()

    if args.cluster_ids:
        all_df = all_df[all_df["cluster_ID"].isin(args.cluster_ids)]

    if has_regions and args.region_ids:
        all_df = all_df[all_df["region_ID"].isin(args.region_ids)]

    if all_df.empty:
        raise ValueError("No data left after filtering by cluster_ID and/or region_ID.")

    if not np.isfinite(all_df["mean_intensity"]).all():
        raise ValueError("Non-finite mean intensities in selected data; check cmi outputs.")

    region_lut = load_region_lut(args.lut or DEFAULT_REGION_LUT) if has_regions else None
    anatomy = None
    if not has_regions and args.atlas:
        cluster_index = resolve_cluster_index(args.cluster_index)
        anatomy = cluster_anatomy(cluster_index, args.atlas,
                                  load_region_lut(args.lut or DEFAULT_ATLAS_LUT),
                                  all_df['cluster_ID'].unique())
        print(f'Anatomy: {cluster_index} | {args.atlas}')
        print(f'Anatomical labels available for {anatomy["dominant_abbr"].notna().sum()}/{len(anatomy)} clusters.')
        if not anatomy['dominant_color'].notna().any():
            print('[yellow]No region RGB values found in LUT; using gray legend swatches and black heatmap labels.[/yellow]')
    elif not has_regions and args.cluster_index:
        raise ValueError('--cluster-index requires --atlas or $ATLAS.')
    elif not has_regions:
        print('[yellow]No atlas supplied; cluster anatomy omitted. Use -a ATLAS or export ATLAS.[/yellow]')

    if has_regions:
        pairs_to_process = (
            all_df[["cluster_ID", "region_ID"]]
            .drop_duplicates()
            .sort_values(["cluster_ID", "region_ID"])
        )
    else:
        pairs_to_process = (
            all_df[["cluster_ID"]]
            .drop_duplicates()
            .sort_values("cluster_ID")
        )
        pairs_to_process["region_ID"] = None

    test_df_all = pd.DataFrame()

    for _, pair in pairs_to_process.iterrows():
        cluster_id = int(pair["cluster_ID"])
        region_id = int(pair["region_ID"]) if has_regions else None

        if args.verbose:
            if has_regions:
                print(f"Summarizing cluster {cluster_id}, region {region_id}")
            else:
                print(f"Summarizing cluster {cluster_id}")

        test_df = summarize_pair(
            all_df,
            cluster_id,
            region_id=region_id,
            order=args.order,
            labels=args.labels,
            test_type=test_type,
            alt=args.alternate,
            region_lut=region_lut,
        )

        test_df_all = pd.concat([test_df_all, test_df], ignore_index=True)

    if args.q is not None:
        test_df_all = apply_fdr_to_tests(test_df_all, args.q)

    id_cols = ["cluster_ID"] + (["region_ID"] if has_regions else [])
    optional_region_cols = [col for col in ["region", "abbr"] if col in test_df_all.columns]
    stats_cols = [
        "group1",
        "group2",
        "statistic",
        "p-adj",
        "p-value",
        "reject",
        "significance",
        "p-fdr",
        "reject_fdr",
        "significance_fdr",
        "fdr_q",
        "n_group1",
        "n_group2",
        "mean_group1",
        "mean_group2",
        "diff_group2_minus_group1",
    ]

    keep_cols = id_cols + optional_region_cols + [col for col in stats_cols if col in test_df_all.columns]
    test_df_all = test_df_all[keep_cols]

    output_folder = Path(f"cluster_region_mean_{measure}_summary" if has_regions else f"cluster_mean_{measure}_summary")
    output_folder.mkdir(parents=True, exist_ok=True)

    output_prefix = f"cluster_region_mean_{measure}_summary" if has_regions else f"cluster_mean_{measure}_summary"
    if anatomy is not None:
        anatomy.to_csv(output_folder / 'cluster_anatomy.csv', index=False)
        test_df_all = test_df_all.merge(anatomy, on='cluster_ID', validate='many_to_one')
    output_csv = output_folder / f"{output_prefix}_{test_type}.csv"
    test_df_all.to_csv(output_csv, index=False)

    print(f"\n{test_df_all}\n")
    print(f"Summary CSV saved to ./{output_csv}")

    summary = group_summary(all_df, args.order, id_cols, region_lut)
    if anatomy is not None:
        summary = summary.merge(anatomy, on='cluster_ID', validate='one_to_one')
    summary_csv = output_folder / f'{output_prefix}_descriptive.csv' 
    summary.to_csv(summary_csv, index=False)
    print(f'Group summary CSV saved to ./{summary_csv}')

    if args.heatmap:
        plot_heatmap(summary, args.order, args.labels, args.ylabel,
                     output_folder / f'{output_prefix}_heatmap.pdf')

    if test_type == "dunnett":
        write_dunnett_wide_csv(
            test_df_all,
            output_folder,
            output_prefix,
            args.order,
            anatomy=anatomy,
        )

    if not args.skip_plots:
        anatomy_by_id = anatomy.set_index('cluster_ID').to_dict('index') if anatomy is not None else {}
        for _, pair in pairs_to_process.iterrows():
            cluster_id = int(pair["cluster_ID"])
            region_id = int(pair["region_ID"]) if has_regions else None

            if args.verbose:
                if has_regions:
                    print(f"Plotting cluster {cluster_id}, region {region_id}")
                else:
                    print(f"Plotting cluster {cluster_id}")

            plot_data(
                all_df,
                cluster_id,
                region_id=region_id,
                order=args.order,
                labels=args.labels,
                test_type=test_type,
                alt=args.alternate,
                ylabel=args.ylabel,
                region_lut=region_lut,
                symbol_alpha=args.symbol_alpha,
                measure_name=measure,
                anatomy=anatomy_by_id.get(cluster_id),
                fdr_results=(test_df_all[(test_df_all['cluster_ID'] == cluster_id) &
                               ((test_df_all['region_ID'] == region_id) if has_regions else True)]
                             if args.q is not None else None),
            )

    verbose_end_msg()


if __name__ == "__main__":
    main()
