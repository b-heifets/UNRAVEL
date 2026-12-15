#!/usr/bin/env python3
"""Summarize and plot regional mean intensities, with BH-FDR across all regions.

Usage:
  rmis --order Control Treatment --labels Control Treatment [-mn z] [-t ttest]
  rmis --order Control Drug1 Drug2 --labels Control Drug1 Drug2 -t dunnett -q .05

Reads legacy Region_Intensity/Mean_Intensity CSVs and new
region_ID/mean_intensity CSVs. Uses -mn/--measure-name or the regional mean
extraction manifest to name outputs and label plots. Existing rmis and
rstats_mean_intensity_summary command names can point at the compatibility wrapper.

BH-FDR correction combines every region and comparison in the run. It does not
correct the upstream voxelwise cluster selection and is different from cstats'
uncorrected ROI-level summary tests.
"""
import os
import re
import textwrap
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import seaborn as sns
from rich.traceback import install
from unravel.core.config import Configuration
from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM
from unravel.core.utils import log_command, verbose_start_msg, verbose_end_msg
from unravel.core.mean_intensity_common import (
    resolve_measure_name, measure_ylabel, pairwise_mean_tests,
    apply_fdr_to_tests, group_descriptive_summary,
    draw_mean_barplot, draw_significance_brackets,
)

mpl.rcParams['font.family'] = 'sans-serif'
mpl.rcParams['font.sans-serif'] = ['Arial', 'Liberation Sans', 'DejaVu Sans']

DEFAULT_LUT = 'CCFv3-2020__regionID_side_IDpath_region_abbr.csv'


def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)
    req = parser.add_argument_group('Required arguments')
    req.add_argument('--order', nargs='+', required=True, action=SM,
                     help='Groups to compare, from CSV filename prefixes.')
    req.add_argument('--labels', nargs='+', required=True, action=SM,
                     help='Group labels for plots, same count as --order.')
    opt = parser.add_argument_group('Optional arguments')
    opt.add_argument('-t', '--test', default=None, choices=['ttest','tukey','dunnett'], action=SM)
    opt.add_argument('-alt', '--alternate', default='two-sided',
                     choices=['two-sided','less','greater'], action=SM)
    opt.add_argument('--region_ids', '-r', nargs='*', type=int, action=SM)
    opt.add_argument('-l', '--lut', default=DEFAULT_LUT, action=SM)
    opt.add_argument('-q', '--q', type=float, default=.05, action=SM)
    opt.add_argument('-mn', '--measure-name', default=None, action=SM)
    opt.add_argument('-y', '--ylabel', default=None, action=SM)
    opt.add_argument('-sa', '--symbol_alpha', type=float, default=.5, action=SM)
    opt.add_argument('-s', '--skip_plots', action='store_true', default=False)
    opt.add_argument('--heatmap', action='store_true', default=False,
                     help='Plot row-centered group mean intensities for each region.')
    gen = parser.add_argument_group('General arguments')
    gen.add_argument('-v', '--verbose', action='store_true', default=False)
    return parser.parse_args()


def load_all_data(directory='.'):
    """Load each animal only once; accept legacy and generic regional schemas."""
    parts = []
    for path in sorted(Path(directory).glob('*.csv')):
        df = pd.read_csv(path)
        rkey = 'region_ID' if 'region_ID' in df else 'Region_Intensity'
        vkey = 'mean_intensity' if 'mean_intensity' in df else 'Mean_IF_Intensity'
        if rkey not in df or vkey not in df:
            continue  # e.g. summary CSV left in the working directory
        if not path.name.split('_')[0]:
            raise ValueError(f'Cannot infer group from filename: {path}')
        part = pd.DataFrame({
            'region_ID': pd.to_numeric(df[rkey], errors='raise'),
            'mean_intensity': pd.to_numeric(df[vkey], errors='raise'),
            'group': path.name.split('_')[0],
            'sample': path.stem,
        })
        if (part['region_ID'].isna().any() or
                not (part['region_ID'] == part['region_ID'].round()).all()):
            raise ValueError(f'Non-integer region labels: {path}')
        part['region_ID'] = part['region_ID'].astype(np.int64)
        if part['region_ID'].duplicated().any():
            raise ValueError(f'Duplicate region in animal file: {path}')
        parts.append(part)
    if not parts:
        raise FileNotFoundError('No animal-level regional intensity CSV files found')
    return pd.concat(parts, ignore_index=True)


def resolve_lut_path(lut):
    given = Path(lut)
    if given.exists():
        return given
    bundled = Path(__file__).resolve().parent.parent / 'core' / 'csvs' / lut
    if bundled.exists():
        return bundled
    return None


def load_region_lut(lut):
    """Allow classic CCF regional LUT and full-name CCFv3-2020_info.csv."""
    path = resolve_lut_path(lut)
    if path is None:
        print(f'[yellow]Region LUT {lut} not found; region names will use IDs.[/yellow]')
        return pd.DataFrame(columns=['region_ID','region','abbr'])
    df = pd.read_csv(path)
    id_col = next((x for x in ('Region_ID','region_ID','lowered_ID','structure_ID') if x in df), None)
    if id_col is None:
        raise ValueError(f'LUT {path} lacks region IDs')
    name_col = next((x for x in ('Region', 'Name', 'full_structure_name', 'collapsed_region_name') if x in df), None)
    abbr_col = next((x for x in ('Abbr', 'abbr', 'abbreviation') if x in df), None)
    lut = pd.DataFrame({
        'region_ID': pd.to_numeric(df[id_col], errors='coerce'),
        'region': df[name_col] if name_col else '',
        'abbr': df[abbr_col] if abbr_col else '',
    }).dropna(subset=['region_ID'])
    lut = lut[lut['region_ID'] == np.floor(lut['region_ID'])].copy()
    lut['region_ID'] = lut['region_ID'].astype(np.int64)
    lut = lut.drop_duplicates('region_ID')
    return lut


def summarize_regions(data, groups, test_type, alternative, q):
    rows = []
    for rid, df in data.groupby('region_ID', sort=True):
        result = pairwise_mean_tests(df, groups, test_type, alternative,
                                     legacy_ttest_p_adj=False)
        result.insert(0, 'region_ID', int(rid))
        rows.append(result)
    return apply_fdr_to_tests(pd.concat(rows, ignore_index=True), q)


def _draw_region(ax, df, result, order, labels, ylabel, alpha, title, q):
    draw_mean_barplot(ax, df, order, labels, ylabel, symbol_alpha=alpha)
    ylim = df['mean_intensity']
    draw_significance_brackets(ax, result, order,
                               float(ylim.min()), float(ylim.max()),
                               p_key='significance_fdr', reject_key='reject_fdr')
    ax.set_title(textwrap.fill(title, width=50) + f'\nFDR q = {q:g}',
                 fontsize=10, fontweight='bold')


def plot_heatmap(summary, groups, labels, ylabel, output):
    means = summary[[f'mean_{str(g).replace("-", "_").replace(" ", "_")}' for g in groups]].copy()
    means.columns = labels
    centered = means.sub(means.mean(axis=1), axis=0)
    display = summary['region_ID'].astype(str)
    if 'abbr' in summary:
        display += ': ' + summary['abbr'].fillna('').astype(str)
    centered.index = display
    scale = np.nanmax(np.abs(centered.to_numpy()))
    if not np.isfinite(scale) or scale == 0:
        scale = 1
    with PdfPages(output) as pdf:
        for start in range(0, len(centered), 40):
            page = centered.iloc[start:start+40]
            fig, ax = plt.subplots(figsize=(max(5, .85*len(groups)+2), max(2.8,.3*len(page)+1.6)))
            sns.heatmap(page, cmap='RdBu_r', center=0, vmin=-scale, vmax=scale,
                        cbar_kws={'label': f'{ylabel} (row-centered)'},
                        linewidths=.25, ax=ax)
            ax.set_ylabel('Region ID: Region')
            ax.set_xlabel('')
            plt.setp(ax.get_xticklabels(), rotation=30, ha='right')
            fig.tight_layout()
            pdf.savefig(fig, bbox_inches='tight')
            plt.close(fig)


@log_command
def main():
    install()
    args = parse_args()
    Configuration.verbose = args.verbose
    verbose_start_msg()
    if len(args.order) < 2 or len(args.order) != len(args.labels):
        raise ValueError('Provide at least two groups and matching --order and --labels')
    if not 0 < args.q < 1:
        raise ValueError('-q must be between 0 and 1')
    measure = resolve_measure_name(args.measure_name)
    ylabel = args.ylabel or measure_ylabel(measure)
    test_type = args.test or ('ttest' if len(args.order)==2 else 'tukey')
    data = load_all_data()
    data = data[data['group'].isin(args.order)].copy()
    if args.region_ids:
        data = data[data.region_ID.isin(args.region_ids)]
    if data.empty:
        raise ValueError('No matching regions or groups after filtering')
    absent = sorted(set(args.order) - set(data['group']))
    if absent:
        raise ValueError(f'Missing group(s) from CSVs: {absent}')
    if not np.isfinite(data.mean_intensity).all():
        raise ValueError('Nonfinite mean intensities in selected animal CSVs')
    # Original rstats behavior excludes regions that are identically zero for all samples.
    # This does NOT discard low/negative z-scores unless every observed value is exactly 0.
    nonzero = data.groupby('region_ID')['mean_intensity'].transform(lambda x: (x != 0).any())
    data = data[nonzero]
    if data.empty:
        raise ValueError('No nonzero region intensities found')
    tests = summarize_regions(data, args.order, test_type, args.alternate, args.q)
    lut = load_region_lut(args.lut)
    if not lut.empty:
        tests = tests.merge(lut, on='region_ID', how='left', validate='many_to_one')
    else:
        tests['region'] = tests['region_ID'].astype(str)
        tests['abbr'] = ''
    out = Path(f'regional_mean_{measure}_summary')
    out.mkdir(parents=True, exist_ok=True)
    ordered_cols = ['region_ID','region','abbr','group1','group2','statistic',
                    'p-value','p-adj','reject','significance','p-fdr','reject_fdr',
                    'significance_fdr','fdr_q','n_group1','n_group2',
                    'mean_group1','mean_group2','diff_group2_minus_group1']
    tests = tests[[c for c in ordered_cols if c in tests]]
    summary_path = out / f'regional_mean_{measure}_summary_{test_type}.csv'
    tests.to_csv(summary_path, index=False)
    desc = group_descriptive_summary(data, args.order, ['region_ID'])
    desc = desc.merge(lut, on='region_ID', how='left') if not lut.empty else desc
    desc.to_csv(out / f'regional_mean_{measure}_descriptive.csv', index=False)
    if args.heatmap:
        plot_heatmap(desc, args.order, args.labels, ylabel,
                     out / f'regional_mean_{measure}_heatmap.pdf')
    if not args.skip_plots:
        for rid, df in data.groupby('region_ID', sort=True):
            res = tests[tests.region_ID == rid]
            info = res.iloc[0]
            regname = str(info.get('region') or rid)
            abbr = str(info.get('abbr') or '')
            title = f'{regname} ({abbr})' if abbr and abbr!='nan' else regname
            fig, ax = plt.subplots(figsize=(4.7, 4.4))
            _draw_region(ax, df, res, args.order, args.labels, ylabel,
                         args.symbol_alpha, title, args.q)
            fig.tight_layout()
            safe = re.sub(r'[^A-Za-z0-9_-]+', '-', abbr).strip('-') or str(rid)
            prefix = '_' if res['reject_fdr'].any() else ''
            fig.savefig(out / f'{prefix}region_{int(rid)}_{safe}.pdf')
            plt.close(fig)
    print(f'    Regional mean {measure} summary: {summary_path}')
    verbose_end_msg()


if __name__ == '__main__':
    main()
