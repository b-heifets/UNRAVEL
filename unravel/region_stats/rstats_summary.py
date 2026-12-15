#!/usr/bin/env python3

"""
Use ``rstats_summary`` (``rss``) from UNRAVEL to plot and summarize region-wise results.

Prereqs:
    - ``rstats`` and ``agg`` to calculate regional stats and aggregate them to a single directory for analysis and plotting.

Inputs:
    - CSV files from rstats (e.g., <condition>_sample??__<tag>__regional_mean.csv or <condition>_sample??__<tag1>__<tag2>__regional_mean_in_seg.csv). Older filenames are also supported.
    - Select one measurement and tag combination per run with -i (e.g., '`*`__561_rb20__regional_mean.csv').
    - Input CSV columns: Region_ID, Side, ID_Path, Region, Abbr, <OneWordCondition>_sample??
    - The <OneWordCondition>_sample?? column has the values for each region
    - sample?? should be one word too (e.g., sample07 not sample_07)

Outputs:
    - Saved to ./<test_type>_plots_<side>
    - Plots for each region with values for each group (e.g., Saline, MDMA, Meth)
    - Regional comparisons (uncorrected across regions) and descriptive plots
    - regional_values_all.csv (Columns: columns: Region_ID,Side,Name,Abbr,Saline_sample06,Saline_sample07,...,MDMA_sample01,...,Meth_sample23,...)
    - Optionally: regional_values_all_w_hemi_exclusions.csv (same as above but with hemispheres excluded based on --exclude_hemi)
    - Note: p-values are not FDR-corrected across atlas regions; significance markers are exploratory.

Note: 
    - Example hex code list (flank arg w/ double quotes): ['#2D67C8', '#27AF2E', '#D32525', '#7F25D3']
    - Default csv: UNRAVEL/unravel/core/csvs/CCFv3-2020_regional_summary.csv
    - It has columns: Region_ID, ID_Path, Region, Abbr, General_Region, R, G, B
    - Alternatively, use CCFv3-2017_regional_summary.csv or provide a custom CSV with the same columns.

Usage for Tukey tests:
----------------------
    rstats_summary -g Saline MDMA Meth -s both -i '*__regional_label_densities.csv' -t tukey -y label_density [-b ABA] [-sc light:white] [-eh sample07:R sample12:L] [-v]

Usage for t-tests:
------------------
    rstats_summary -g Saline MDMA -s both -i '*__regional_mean.csv' -t ttest -c Saline [-alt two-sided] [-y 'Mean intensity'] [-sc light:white] [-v]

Usage for mean intensity in segmentation mask within each region:
-----------------------------------------------------------------
    rstats_summary --groups Saline LPS --side both -i '*mean_in_seg.csv' -y 'Mean Iba1-IF in segmentation mask'

"""

import ast
import os
from pathlib import Path
from functools import lru_cache
import re
import matplotlib as mpl
mpl.use("Agg")  # Must be before importing pyplot to suppress error about session managment (not relevant here since we're saving plots, not showing them)
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import textwrap
from rich import print
from rich.live import Live
from rich.traceback import install
from scipy.stats import ttest_ind, dunnett
from statsmodels.stats.multicomp import pairwise_tukeyhsd

from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM

from unravel.core.config import Configuration
from unravel.core.utils import log_command, match_files, verbose_start_msg, verbose_end_msg, initialize_progress_bar


def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)

    reqs = parser.add_argument_group('Required arguments')
    reqs.add_argument('-g', '--groups', nargs='*', help='Group prefixes (e.g., saline meth mdma)', required=True, action=SM)
    reqs.add_argument('-s', '--side', help='Side of brain to process (r, l or both)', choices=['r', 'l', 'both'], required=True, action=SM)
    reqs.add_argument('-i', '--input', help="Glob pattern for input CSV files (e.g. '*cell_densities.csv')", required=True, action=SM)

    opts = parser.add_argument_group('Optional arguments')
    opts.add_argument('-c', '--ctrl_group', help="Control group for t-test/Dunnett (default: first group)", action=SM)
    opts.add_argument('-t', '--test', choices=['auto', 'ttest', 'tukey', 'dunnett'],
                      default='auto', help='Statistical test. Default: ttest for two groups, Tukey for 3+.', action=SM)
    opts.add_argument('-alt', '--alternate', help="Alternative for t-tests/Dunnett: two-sided (default), less (treatment < control), or greater (treatment > control).", default='two-sided', action=SM)
    opts.add_argument('-y', '--ylabel', help='Y-axis label (Default: value). cell_density --> Cells*10^4/mm^3 (if -d 10000), label_density --> Label volume (percent), or use custom text', default='value', action=SM)
    opts.add_argument('-d', '--divide', type=float, help='Divide the cell densities by the specified value for plotting (default is None)', default=None, action=SM)
    opts.add_argument('-csv', '--csv_path', help='CSV name or path/name.csv. Default: CCFv3-2020_regional_summary.csv', default='CCFv3-2020_regional_summary.csv', action=SM)
    opts.add_argument('-b', '--bar_color', help="ABA (default), #hex_code, Seaborn palette, or #hex_code list matching # of groups", default='ABA', action=SM)
    opts.add_argument('-sc', '--symbol_color', help="ABA, #hex_code, Seaborn palette (Default: light:white), or #hex_code list matching # of groups", default='light:white', action=SM)
    opts.add_argument('-o', '--output', help='Output directory for plots (Default: <t-test or tukey>_plots)', action=SM)
    opts.add_argument('-e', '--extension', help='File extension for plots. Choices: pdf (default), svg, eps, tiff, png)', default='pdf', choices=['pdf', 'svg', 'eps', 'tiff', 'png'], action=SM)
    opts.add_argument('--pool-fallback', choices=['auto', 'mean', 'sum'], default='auto',
                      help='How to pool metrics lacking support/count denominators. Auto sums count/volume metrics and averages others.', action=SM)
    opts.add_argument('-eh', '--exclude_hemi', help='Exclude one hemisphere for specific samples. Example: --exclude_hemi sample07:R sample12:L', nargs='*', default=[], action=SM)
    opts.add_argument('-S', '--skip-plots', help='Save aggregated data and statistical summaries without saving plots', action='store_true', default=False)

    general = parser.add_argument_group('General arguments')
    general.add_argument('-v', '--verbose', help='Increase verbosity. Default: False', action='store_true', default=False)

    return parser.parse_args()

# Regional measurements are combined by Region_ID rather than by input row order.
# Regional p-values are exploratory: this utility does not apply across-region FDR.

@lru_cache(maxsize=8)
def _region_metadata(csv_path):
    path = Path(csv_path)
    if not path.is_file():
        path = Path(__file__).parent.parent / 'core' / 'csvs' / path.name
    return pd.read_csv(path)


def get_region_details(region_id, df):
    row = df.loc[df['Region_ID'].eq(region_id)]
    if row.empty:
        row = df.loc[df['Region_ID'].eq(region_id + 20000)]
    if row.empty:
        raise KeyError(f'Region {region_id} not found in regional data')
    return row.iloc[0]['Region'], row.iloc[0]['Abbr']


def parse_color_argument(color_arg, num_groups, region_id, csv_path):
    """Group colors or Allen atlas RGB for the selected anatomical region."""
    if not isinstance(color_arg, str):
        return list(color_arg)
    if color_arg.startswith('[') and color_arg.endswith(']'):
        colors = ast.literal_eval(color_arg)
        if len(colors) != num_groups:
            raise ValueError('Color list length must match the number of groups')
        return colors
    if color_arg.startswith('#'):
        return [color_arg] * num_groups
    if color_arg == 'ABA':
        base_id = region_id - 20000 if region_id >= 20000 else region_id
        table = _region_metadata(csv_path)
        row = table.loc[table['Region_ID'].eq(base_id), ['R', 'G', 'B']]
        if row.empty:
            raise KeyError(f'No Allen RGB color for region {base_id} in {csv_path}')
        rgb = tuple(float(n) / 255.0 for n in row.iloc[0])
        return [rgb] * num_groups
    return sns.color_palette(color_arg, num_groups)


def _sample_from_col(col: str) -> str | None:
    """Extract the sample name (e.g., "sample07") from a column name like "Saline_sample07".
    
    Args:
        - col (str): the column name from which to extract the sample name

    Returns:
        - str or None: the extracted sample name in lowercase (e.g., "sample07") or None if no sample name is found
    """
    parts = col.split('_')
    if len(parts) < 2:
        return None
    if parts[-1] in {'support', 'numerator', 'denominator'} and len(parts) >= 3:
        return parts[-2].lower()
    return parts[-1].lower()

def parse_exclude_hemi(exclude_args: list[str]) -> dict[str, str]:
    """Parse the --exclude_hemi arguments to determine which hemisphere to exclude for specific samples.

    Args:
        - exclude_args (list of str): List of strings in the format "sampleNN:R" or "sampleNN:L" indicating which hemisphere to exclude for each sample.

    Returns: 
        - dict mapping sample names (e.g., "sample07") to the hemisphere to exclude ("R" or "L"). For example, {"sample07": "R", "sample12": "L"}.
    """
    exclude_hemi_dict: dict[str, str] = {}
    for item in exclude_args or []:
        if ':' not in item:
            raise ValueError(f"--exclude_hemi must be like sampleNN:R (got {item})")
        samp, side = item.split(':', 1)
        samp = samp.strip().lower()
        side = side.strip().upper()
        if side not in {"L", "R"}:
            raise ValueError(f"Invalid side in --exclude_hemi '{item}'. Use L or R.")
        exclude_hemi_dict[samp] = side
    return exclude_hemi_dict

def mask_excluded_side(side_df: pd.DataFrame, side_letter: str, exclude_map: dict[str, str]) -> pd.DataFrame:
    """Mask the data for the specified side if it is marked for exclusion in the exclude_map.
    Args:
        - side_df (DataFrame): the DataFrame containing the data for the current side (columns: Region_ID, Side, ID_Path, Region, Abbr, <group_sample??>, ...)
        - side_letter (str): the letter representing the current side ("L" or "R")
        - exclude_map (dict): a dictionary mapping sample names to the hemisphere to exclude (e.g., {"sample07": "R", "sample12": "L"})
    Returns:
        - DataFrame: the modified DataFrame with the specified side masked (set to NaN) for the samples that are marked for exclusion in the exclude_map
    """
    if not exclude_map:
        return side_df
    side_df = side_df.copy()
    for col in side_df.columns[5:]: # Only check columns with sample data, not the first 5 metadata columns
        samp = _sample_from_col(col)
        if samp and exclude_map.get(samp) == side_letter:
            side_df[col] = np.nan
    return side_df

def summarize_significance(test_df, id):
    """Summarize the results of the statistical tests.
    
    Args:
        - test_df (DataFrame): the DataFrame containing the test results (w/ columns: group1, group2, p-value, meandiff)
        - id (int): the region or cluster ID

    Returns:
        - summary_df (DataFrame): the DataFrame containing the summarized results
    """
    summary_rows = []
    for _, row in test_df.iterrows():
        group1, group2 = row['group1'], row['group2']
        # Determine significance level
        sig = ''
        if row['p-value'] < 0.0001:
            sig = '****'
        elif row['p-value'] < 0.001:
            sig = '***'
        elif row['p-value'] < 0.01:
            sig = '**'
        elif row['p-value'] < 0.05:
            sig = '*'
        # Determine which group has a higher mean
        meandiff = row['meandiff']
        higher_group = (group2 if meandiff > 0 else group1) if np.isfinite(meandiff) else None
        summary_rows.append({
            'Region_ID': id,
            'Comparison': f'{group1} vs {group2}',
            'p-value': row['p-value'],
            'n_group1': row.get('n1', np.nan),
            'n_group2': row.get('n2', np.nan),
            'mean_diff_group2_minus_group1': row.get('meandiff', np.nan),
            'Higher_Mean_Group': higher_group,
            'Significance': sig
        })
    return pd.DataFrame(summary_rows)

def _group_vectors(region_df, group_columns, groups):
    """Finite values only, retaining original group order."""
    result = {}
    for group in groups:
        cols = group_columns[group]
        vals = pd.to_numeric(region_df[cols].to_numpy().ravel(), errors='coerce')
        vals = np.asarray(vals, dtype=float)
        result[group] = vals[np.isfinite(vals)]
    return result


def _region_tests(group_values, args, test_type):
    """Test each region; retain rows with NaN if sample sizes are insufficient."""
    groups = args.groups
    control = args.ctrl_group or groups[0]
    if test_type in ('ttest', 'dunnett'):
        pairs = [(control, g) for g in groups if g != control]
    else:
        from itertools import combinations
        pairs = list(combinations(groups, 2))

    rows = []
    for a, b in pairs:
        va, vb = group_values[a], group_values[b]
        rows.append(dict(group1=a, group2=b, n1=len(va), n2=len(vb),
                         meandiff=float(vb.mean() - va.mean()) if len(va) and len(vb) else np.nan,
                         **{'p-value': np.nan}))
    results = pd.DataFrame(rows)
    if results.empty:
        return results

    if test_type == 'ttest':
        for idx, row in results.iterrows():
            a, b = row['group1'], row['group2']
            if len(group_values[a]) < 2 or len(group_values[b]) < 2:
                continue
            # Difference and one-sided alternative are GROUP2 relative to GROUP1.
            test = ttest_ind(group_values[b], group_values[a], equal_var=True,
                             alternative=args.alternate)
            results.at[idx, 'p-value'] = float(test.pvalue)
    elif test_type == 'tukey':
        included = [g for g in groups if len(group_values[g]) >= 2]
        if len(included) < 2:
            return results
        values = np.concatenate([group_values[g] for g in included])
        labels = np.concatenate([np.repeat(g, len(group_values[g])) for g in included])
        test = pairwise_tukeyhsd(values, labels, alpha=0.05)
        # Full precision: statsmodels' printed summary rounds p values.
        for (a, b), p in zip(zip(*test._multicomp.pairindices), test.pvalues):
            g1, g2 = test.groupsunique[a], test.groupsunique[b]
            mask = ((results.group1 == g1) & (results.group2 == g2) |
                    (results.group1 == g2) & (results.group2 == g1))
            results.loc[mask, 'p-value'] = float(p)
    elif test_type == 'dunnett':
        treatment_groups = [g for g in groups if g != control and len(group_values[g]) >= 2]
        if len(group_values[control]) < 2 or not treatment_groups:
            return results
        test = dunnett(*(group_values[g] for g in treatment_groups),
                       control=group_values[control], alternative=args.alternate)
        for g, p in zip(treatment_groups, np.atleast_1d(test.pvalue)):
            results.loc[results.group2.eq(g), 'p-value'] = float(p)
    else:
        raise ValueError(f'Unsupported statistical test: {test_type}')
    return results


def process_and_plot_data(df, region_id, region_name, region_abbr, side,
                          out_dir, group_columns, test_type, args):
    """Compare groups and optionally plot a single atlas region."""
    values = _group_vectors(df, group_columns, args.groups)
    tests = _region_tests(values, args, test_type)
    if args.skip_plots:
        return tests

    fig, ax = plt.subplots(figsize=(4.5, 4.5))
    colors = parse_color_argument(args.bar_color, len(args.groups), region_id, args.csv_path)
    point_colors = parse_color_argument(args.symbol_color, len(args.groups), region_id, args.csv_path)
    rng = np.random.default_rng(2026)
    for idx, group in enumerate(args.groups):
        v = values[group]
        if not len(v):
            continue
        mean = float(v.mean())
        sem = float(v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else 0.0
        ax.bar(idx, mean, width=.7, color=colors[idx], edgecolor='black', linewidth=1.7, zorder=1)
        jitter = rng.uniform(-0.12, 0.12, size=len(v)) if len(v)>1 else np.zeros(1)
        ax.scatter(idx+jitter, v, s=55, color=point_colors[idx], alpha=0.5,
                   linewidths=0.75, edgecolors='black', zorder=3)
        ax.errorbar(idx, mean, yerr=sem, fmt='none', ecolor='black', capsize=5,
                    capthick=1.7, elinewidth=1.7, zorder=8)

    all_values = np.concatenate([v for v in values.values() if len(v)]) if any(len(v) for v in values.values()) else np.array([0.])
    finite_min, finite_max = float(all_values.min()), float(all_values.max())
    span = finite_max - finite_min
    step = 0.13 * span if span > 0 else max(abs(finite_max) * .15, .1)
    bottom = min(finite_min - step * 1.2, 0.0) if finite_min >= 0 else finite_min - step * 1.2
    top = finite_max + step * 1.5
    for _, result in tests.iterrows():
        p = result['p-value']
        if not np.isfinite(p) or p >= .05:
            continue
        x1, x2 = args.groups.index(result['group1']), args.groups.index(result['group2'])
        ax.plot([x1, x1, x2, x2], [top, top+step/2, top+step/2, top],
                lw=1.5, color='black', zorder=12)
        stars = '****' if p < 1e-4 else '***' if p < .001 else '**' if p < .01 else '*'
        ax.text((x1+x2)/2, top+step*.6, stars, ha='center', weight='bold', fontsize=12, zorder=13)
        top += step * 1.7

    ax.set_ylim(bottom, top + step * 1.5)
    ax.set_xlim(-.6, len(args.groups)-.4)
    ax.set_xticks(range(len(args.groups)))
    ax.set_xticklabels(args.groups, fontweight='bold')
    ax.set_xlabel('')
    if args.ylabel == 'cell_density' and args.divide == 10000:
        ylabel = r'Cells $\times 10^4$/mm$^3$'
    elif args.ylabel == 'label_density':
        ylabel = 'Label volume (%)'
    else:
        ylabel = args.ylabel
    ax.set_ylabel(ylabel, weight='bold')
    ax.tick_params(axis='both', which='major', width=1.8)
    ax.spines[['top', 'right']].set_visible(False)
    ax.spines[['left', 'bottom']].set_linewidth(1.8)

    meta = _region_metadata(args.csv_path)
    base_id = region_id - 20000 if region_id >= 20000 else region_id
    record = meta.loc[meta.Region_ID.eq(base_id)]
    general_region = str(record.iloc[0].General_Region) if not record.empty else 'Other'
    sig = tests['p-value'].lt(.05).fillna(False).any() if not tests.empty else False
    prefix = '_sig__' if sig else ''
    filename = f'{prefix}{general_region}__{base_id}_{region_abbr}_{side}'.replace('/', '-')
    title = f'{region_name} ({region_abbr}, {side})'
    ax.set_title(textwrap.fill(title, 42), pad=18)
    fig.tight_layout()
    fig.savefig(Path(out_dir) / f'{filename}.{args.extension}')
    plt.close(fig)
    return tests


def aggregate_regional_csvs(file_list, groups):
    """Merge by region ID with metadata validation; never align measurements by row order."""
    keys = ['Region_ID', 'Side', 'ID_Path', 'Region', 'Abbr']
    aggregate = None
    sources = {}
    for path in file_list:
        df = pd.read_csv(path)
        if not set(keys).issubset(df.columns):
            raise ValueError(f'{path}: expected regional metadata columns {keys}')
        if df.Region_ID.duplicated().any():
            raise ValueError(f'{path}: duplicate Region_ID values')
        rename = {}
        for col in df.columns:
            if col in keys:
                continue
            for group in groups:
                if col.lower().startswith(group.lower() + '_'):
                    rename[col] = group + col[len(group):]
                    break
        df = df.rename(columns=rename)
        data_cols = [c for c in df.columns if c not in keys]
        for col in data_cols:
            if col in sources:
                raise ValueError(f'Duplicate sample column {col!r}: {sources[col]} and {path}. Use a more specific -i pattern.')
            sources[col] = path
        if aggregate is None:
            aggregate = df[keys + data_cols].copy()
        else:
            # Validate the anatomical identity for each ID present in both sources.
            common = aggregate[keys].merge(df[keys], on='Region_ID', suffixes=('_old', '_new'))
            for key in keys[1:]:
                mismatch = common[f'{key}_old'].astype(str) != common[f'{key}_new'].astype(str)
                if mismatch.any():
                    raise ValueError(f'Inconsistent {key} for Region_ID in {path}: '
                                     f'{common.loc[mismatch, "Region_ID"].tolist()[:8]}')
            df_new = df.set_index('Region_ID')
            old = aggregate.set_index('Region_ID')
            old = old.reindex(old.index.union(df_new.index, sort=False))
            for key in keys[1:]:
                old[key] = old[key].combine_first(df_new[key])
            for col in data_cols:
                old[col] = df_new[col]
            aggregate = old.reset_index()
    if aggregate is None:
        raise ValueError('No CSV inputs')
    return aggregate


def pool_region_hemispheres(df, group_columns, exclude_map, is_label_density_input, fallback="mean"):
    """Match LH/RH by base anatomical region ID; pool within each animal."""
    keys = ['Region_ID', 'Side', 'ID_Path', 'Region', 'Abbr']
    rh = df[df.Side.astype(str).str.upper().eq('R')].copy()
    lh = df[df.Side.astype(str).str.upper().eq('L')].copy()
    rh['_base_id'] = rh.Region_ID.astype(int)
    lh['_base_id'] = lh.Region_ID.astype(int) - 20000
    for side, part in [('R',rh), ('L',lh)]:
        if part._base_id.duplicated().any():
            raise ValueError(f'Duplicate {side} hemisphere region IDs')
    rhi, lhi = rh.set_index('_base_id'), lh.set_index('_base_id')
    ids = rhi.index.union(lhi.index, sort=True)
    pooled = rhi.reindex(ids)[keys].combine_first(lhi.reindex(ids)[keys])
    pooled.Region_ID = ids.to_numpy()
    pooled.Side = 'Pooled'
    for cols in group_columns.values():
        for col in cols:
            sample = _sample_from_col(col)
            exclusion = exclude_map.get(sample)
            left = lhi.reindex(ids)[col].astype(float)
            right = rhi.reindex(ids)[col].astype(float)
            sup = f'{col}_support'
            num, den = f'{col}_numerator', f'{col}_denominator'
            if exclusion in ('L', 'R'):
                source = rhi if exclusion == 'L' else lhi
                pooled[col] = right if exclusion == 'L' else left
                for extra in (sup, num, den):
                    if extra in df.columns:
                        pooled[extra] = source.reindex(ids)[extra].astype(float)
                continue
            if sup in df.columns:
                sl = lhi.reindex(ids)[sup].astype(float)
                sr = rhi.reindex(ids)[sup].astype(float)
                valid_l = np.isfinite(sl) & (sl > 0) & np.isfinite(left)
                valid_r = np.isfinite(sr) & (sr > 0) & np.isfinite(right)
                wl = sl.where(valid_l, 0.0)
                wr = sr.where(valid_r, 0.0)
                total = wl + wr
                pooled[sup] = total
                pooled[col] = ((left.where(valid_l, 0) * wl +
                                right.where(valid_r, 0) * wr) / total.replace(0, np.nan))
            elif num in df.columns and den in df.columns:
                nl, nr = lhi.reindex(ids)[num].astype(float), rhi.reindex(ids)[num].astype(float)
                dl, dr = lhi.reindex(ids)[den].astype(float), rhi.reindex(ids)[den].astype(float)
                valid_l = np.isfinite(nl) & np.isfinite(dl) & (dl > 0)
                valid_r = np.isfinite(nr) & np.isfinite(dr) & (dr > 0)
                numerator = nl.where(valid_l, 0) + nr.where(valid_r, 0)
                denominator = dl.where(valid_l, 0) + dr.where(valid_r, 0)
                pooled[num], pooled[den] = numerator, denominator
                multiplier = 100 if is_label_density_input else 1
                pooled[col] = numerator / denominator.replace(0, np.nan) * multiplier
            else:
                both = pd.concat([left, right], axis=1)
                pooled[col] = (both.sum(axis=1, min_count=1) if fallback == 'sum'
                               else both.mean(axis=1, skipna=True))
    return pooled.reset_index(drop=True)


@log_command
def main():
    install()
    args = parse_args()
    Configuration.verbose = args.verbose
    verbose_start_msg()
    
    if args.exclude_hemi:
        exclude_map = parse_exclude_hemi(args.exclude_hemi)
    else:
        exclude_map = {}

    if exclude_map and args.verbose:
        print("\nHemisphere exclusions:")
        for samp, side in sorted(exclude_map.items()):
            print(f"  {samp}: {side}")
        print()

    if len(args.groups) < 2:
        raise ValueError('--groups requires at least two groups')
    if args.ctrl_group and args.ctrl_group not in args.groups:
        raise ValueError('--ctrl_group must appear in --groups')
    if args.divide is not None and args.divide == 0:
        raise ValueError('--divide must not be zero')
    test_type = ('ttest' if len(args.groups) == 2 else 'tukey') if args.test == 'auto' else args.test
    if test_type == 'dunnett' and len(args.groups) < 3:
        raise ValueError('Dunnett requires at least two treatment groups plus control')

    file_list = match_files(args.input)
    if not file_list:
        print(f"\n[red1]No files found matching the pattern {args.input!r}.\n")
        return
    is_label_density_input = any(Path(f).name.endswith('_regional_label_densities.csv') for f in file_list)
    pool_fallback = args.pool_fallback
    if pool_fallback == 'auto':
        count_or_volume = any(re.search(r'regional_(?:cell_counts?|label_volumes?|voxel_counts?)\.csv$',
                                        Path(f).name, re.IGNORECASE) for f in file_list)
        pool_fallback = 'sum' if count_or_volume else 'mean'
    aggregated_df = aggregate_regional_csvs(file_list, args.groups)

    # Sort all columns that are not part of the first five by group prefix
    all_data_columns = aggregated_df.columns[5:].tolist()
    support_columns = [c for c in all_data_columns if c.endswith('_support')]
    numerator_columns = [c for c in all_data_columns if c.endswith('_numerator')]
    denominator_columns = [c for c in all_data_columns if c.endswith('_denominator')]
    value_columns = [
        c for c in all_data_columns
        if not c.endswith('_support')
        and not c.endswith('_numerator')
        and not c.endswith('_denominator')
    ]

    sorted_value_columns = []
    sorted_support_columns = []
    sorted_numerator_columns = []
    sorted_denominator_columns = []

    for prefix in args.groups:
        prefixed_value_cols = [col for col in value_columns if col.startswith(f"{prefix}_")]
        prefixed_support_cols = [col for col in support_columns if col.startswith(f"{prefix}_")]
        prefixed_numerator_cols = [col for col in numerator_columns if col.startswith(f"{prefix}_")]
        prefixed_denominator_cols = [col for col in denominator_columns if col.startswith(f"{prefix}_")]

        sorted_value_columns += sorted(prefixed_value_cols, key=lambda x: int(re.search(r'\d+', x).group()))
        sorted_support_columns += sorted(prefixed_support_cols, key=lambda x: int(re.search(r'\d+', x).group()))
        sorted_numerator_columns += sorted(prefixed_numerator_cols, key=lambda x: int(re.search(r'\d+', x).group()))
        sorted_denominator_columns += sorted(prefixed_denominator_cols, key=lambda x: int(re.search(r'\d+', x).group()))

    sorted_columns = (
        aggregated_df.columns[:5].tolist()
        + sorted_support_columns
        + sorted_numerator_columns
        + sorted_denominator_columns
        + sorted_value_columns
    )

    df = aggregated_df[sorted_columns]

    # Save the aggregated data as a CSV
    df.to_csv('regional_values_all.csv', index=False)


    if args.exclude_hemi:
        # Also save a masked version with hemisphere exclusions applied (analysis-ready)
        df_masked = df.copy()
        if exclude_map:
            # Mask RH rows
            rh_rows = df_masked["Side"].astype(str).str.upper().eq("R")
            df_masked.loc[rh_rows] = mask_excluded_side(df_masked.loc[rh_rows], "R", exclude_map)

            # Mask LH rows
            lh_rows = df_masked["Side"].astype(str).str.upper().eq("L")
            df_masked.loc[lh_rows] = mask_excluded_side(df_masked.loc[lh_rows], "L", exclude_map)

        df_masked.to_csv("regional_values_all_w_hemi_exclusions.csv", index=False)


    # Prepare output directories
    if args.alternate == 'two-sided':
        suffix = ''
    else:
        suffix = f"_{args.alternate}" # Add suffix to indicate the alternative hypothesis

    # Preserve the original default directory naming for two-group t-tests.
    folder_test_type = 't-test' if test_type == 'ttest' else test_type
    # Make output directories
    if args.output:
        if args.side == 'both': 
            out_dirs = {side: f"{args.output}_{side}{suffix}" for side in ["L", "R", "pooled"]}
        elif args.side == 'r': 
            out_dirs = {side: f"{args.output}_{side}{suffix}" for side in ["R"]}
        elif args.side == 'l': 
            out_dirs = {side: f"{args.output}_{side}{suffix}" for side in ["L"]}
        else: 
            print("--side should be l, r, or both")
            import sys ; sys.exit()
    else:
        if args.side == 'both': 
            out_dirs = {side: f"{folder_test_type}_plots_{side}{suffix}" for side in ["L", "R", "pooled"]}
        elif args.side == 'r': 
            out_dirs = {side: f"{folder_test_type}_plots_{side}{suffix}" for side in ["R"]}
        elif args.side == 'l': 
            out_dirs = {side: f"{folder_test_type}_plots_{side}{suffix}" for side in ["L"]}
        else: 
            print("--side should be l, r, or both")
            import sys ; sys.exit()

    for out_dir in out_dirs.values():
        os.makedirs(out_dir, exist_ok=True)
    
    group_columns = {}
    support_group_columns = {}
    numerator_group_columns = {}
    denominator_group_columns = {}

    for prefix in args.groups:
        group_columns[prefix] = [col for col in df.columns if col.startswith(f"{prefix}_") and not col.endswith('_support') and not col.endswith('_numerator') and not col.endswith('_denominator')]
        support_group_columns[prefix] = [col for col in df.columns if col.startswith(f"{prefix}_") and col.endswith('_support')]
        numerator_group_columns[prefix] = [col for col in df.columns if col.startswith(f"{prefix}_") and col.endswith('_numerator')]
        denominator_group_columns[prefix] = [col for col in df.columns if col.startswith(f"{prefix}_") and col.endswith('_denominator')]

    missing_groups = [g for g, cols in group_columns.items() if len(cols) == 0]

    if missing_groups:
        available = [c for c in df.columns[5:]]

        raise ValueError(
            "\nNo data columns were found for the following groups:\n"
            f"  {', '.join(missing_groups)}\n\n"
            "rstats_summary expects data columns to begin with the group name (one word before the first underscore; "
            "e.g. 'saline_sample01', 'drug_sample02').\n\n"
            "Available columns include:\n"
            f"  {available[:10]}"
        )

    # Keep original values for support-weighted and numerator/denominator pooling.
    value_cols_only = [col for cols in group_columns.values() for col in cols]

    if args.side == 'both': 
        # Averaging data across hemispheres and plotting pooled data (DR)
        print(f"\nPlotting and summarizing pooled data for each region...\n")
        pooled_df = pool_region_hemispheres(df, group_columns, exclude_map, is_label_density_input, fallback=pool_fallback)
        if args.divide:
            pooled_df[value_cols_only] = pooled_df[value_cols_only].div(args.divide)
        all_summaries_pooled = pd.DataFrame()

        # Save the pooled data to a CSV for reference
        if args.divide:
            pooled_df.to_csv(f'regional_values_pooled_div{args.divide:g}.csv', index=False)
        else:
            pooled_df.to_csv('regional_values_pooled.csv', index=False)

        # Averaging data across hemispheres and plotting pooled data
        unique_region_ids = pooled_df["Region_ID"].unique()
        progress, task_id = initialize_progress_bar(len(unique_region_ids), "Processing regions (pooled)...")
        with Live(progress):
            for region_id in unique_region_ids:
                region_name, region_abbr = get_region_details(region_id, df)
                out_dir = out_dirs["pooled"]
                comparisons_summary = process_and_plot_data(pooled_df[pooled_df["Region_ID"] == region_id], region_id, region_name, region_abbr, "Pooled", out_dir, group_columns, test_type, args)
                summary_df = summarize_significance(comparisons_summary, region_id)
                all_summaries_pooled = pd.concat([all_summaries_pooled, summary_df], ignore_index=True)
                progress.update(task_id, advance=1)

        # Merge with the original CCFv3-2020_regional_summary.csv and write to a new CSV
        regional_summary = _region_metadata(args.csv_path)
        final_summary_pooled = pd.merge(regional_summary, all_summaries_pooled, on='Region_ID', how='left') 
        final_summary_pooled.to_csv(Path(out_dir) / '__significance_summary_pooled.csv', index=False)

    # Apply optional plotting scale to hemisphere-specific values only after pooling.
    if args.divide:
        df[value_cols_only] = df[value_cols_only].div(args.divide)

    # Perform analysis and plotting for each hemisphere
    if args.side == 'r':
        sides_to_process = ["R"]
    elif args.side == 'l': 
        sides_to_process = ["L"]
    else:
        sides_to_process = ["L", "R"]

    for side in sides_to_process:
        print(f"\nPlotting and summarizing data for {side} hemisphere...\n")

        # Initialize an empty dataframe to store all summaries
        all_summaries = pd.DataFrame()
        side_df = df[df['Side'] == side]
        side_df = mask_excluded_side(side_df, side, exclude_map)
        unique_region_ids = side_df["Region_ID"].unique() # Get unique region IDs for the current side
        progress, task_id = initialize_progress_bar(len(unique_region_ids), f"Processing regions ({side})...")
        with Live(progress):
            for region_id in unique_region_ids:
                region_name, region_abbr = get_region_details(region_id, side_df)
                out_dir = out_dirs[side]
                comparisons_summary = process_and_plot_data(side_df[side_df["Region_ID"] == region_id], region_id, region_name, region_abbr, side, out_dir, group_columns, test_type, args)
                summary_df = summarize_significance(comparisons_summary, region_id)
                all_summaries = pd.concat([all_summaries, summary_df], ignore_index=True)
                progress.update(task_id, advance=1)

        # Merge with the original CCFv3-2020_regional_summary.csv and write to a new CSV
        regional_summary = _region_metadata(args.csv_path)

        # Adjust Region_ID for left hemisphere
        if side == "L":
            all_summaries["Region_ID"] = all_summaries["Region_ID"] - 20000

        final_summary = pd.merge(regional_summary, all_summaries, on='Region_ID', how='left') 
        final_summary.to_csv(Path(out_dir) / f'__significance_summary_{side}.csv', index=False)

    verbose_end_msg()


if __name__ == '__main__':
    main()
