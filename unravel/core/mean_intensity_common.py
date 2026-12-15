"""Shared ROI means, measurement naming, statistics and plotting for UNRAVEL.

The ROI index is calculated once, then reused for every animal. Labels are
compressed to consecutive indices; this supports large Allen CCF IDs without
allocating np.bincount arrays as large as the maximum atlas label.
"""
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
import json
import re

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind, dunnett
from statsmodels.stats.multicomp import pairwise_tukeyhsd
from statsmodels.stats.multitest import multipletests
from matplotlib.colors import to_rgb, to_rgba


@dataclass
class ROIIndex:
    mask: np.ndarray
    codes: np.ndarray
    ids: np.ndarray
    counts: np.ndarray
    has_secondary: bool


def _check_labels(arr, label):
    arr = np.asarray(arr)
    if arr.ndim != 3:
        raise ValueError(f'{label} must be a 3D label image')
    if not np.issubdtype(arr.dtype, np.integer):
        if not np.all(np.isfinite(arr)) or not np.all(arr == np.rint(arr)):
            raise ValueError(f'{label} must contain finite integers')
    return arr


def prepare_roi_index(primary, secondary=None, allowed_primary=None,
                      allowed_secondary=None, mask=None):
    """Build reusable compact 3D ROI index for region/cluster or cluster-region.

    Parameters
    ----------
    primary, secondary: 3D integer label images (secondary is optional)
    allowed_primary, allowed_secondary: optional selected IDs
    mask: additional boolean spatial mask
    """
    primary = _check_labels(primary, 'primary')
    if secondary is not None:
        secondary = _check_labels(secondary, 'secondary')
        if secondary.shape != primary.shape:
            raise ValueError('Primary and secondary label images have different shapes')
    valid = primary > 0
    if secondary is not None:
        valid &= secondary > 0
    if mask is not None:
        mask = np.asarray(mask, dtype=bool)
        if mask.shape != primary.shape:
            raise ValueError('Analysis mask and ROI images have different shapes')
        valid &= mask
    if allowed_primary is not None and len(allowed_primary):
        valid &= np.isin(primary, allowed_primary)
    if secondary is not None and allowed_secondary is not None and len(allowed_secondary):
        valid &= np.isin(secondary, allowed_secondary)
    if not np.any(valid):
        raise ValueError('No nonzero ROI voxels after filtering')

    ids1 = primary[valid].astype(np.int64, copy=False)
    if secondary is None:
        ids, codes, counts = np.unique(ids1, return_inverse=True, return_counts=True)
    else:
        ids2 = secondary[valid].astype(np.int64, copy=False)
        ids, codes, counts = np.unique(np.column_stack((ids1, ids2)),
                                      axis=0, return_inverse=True, return_counts=True)
    codes = codes.astype(np.int32 if len(counts) < 2**31 else np.int64, copy=False)
    return ROIIndex(valid, codes, ids, counts, secondary is not None)


def roi_mean_rows(image, index, primary_name='cluster_ID', secondary_name='region_ID'):
    """Return ROI mean intensity and voxel counts for one registered image."""
    image = np.asarray(image)
    if image.shape != index.mask.shape:
        raise ValueError('Image and ROI index shapes differ')
    values = image[index.mask].astype(np.float64, copy=False)
    if not np.all(np.isfinite(values)):
        raise ValueError('Image contains nonfinite values within ROI mask')
    sums = np.bincount(index.codes, weights=values, minlength=len(index.counts))
    means = sums / index.counts
    if index.has_secondary:
        return [
            {primary_name: int(ids[0]), secondary_name: int(ids[1]),
             'n_voxels': int(n), 'mean_intensity': float(mean)}
            for ids, n, mean in zip(index.ids, index.counts, means)
        ]
    return [
        {primary_name: int(id_), 'n_voxels': int(n), 'mean_intensity': float(mean)}
        for id_, n, mean in zip(index.ids, index.counts, means)
    ]


def validate_measure_name(value):
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]*', str(value)):
        raise ValueError('--measure-name must contain letters, numbers, dashes or underscores')
    return str(value)


def measure_ylabel(measure):
    low = measure.lower()
    if low == 'z' or low.startswith('z_'):
        return 'Mean z-score'
    if low in ('if', 'raw', 'rawif', 'raw_if'):
        return 'Mean fluorescence intensity'
    return f'Mean {measure} intensity'


def write_measure_manifest(folder, measure, **metadata):
    folder = Path(folder)
    path = folder / 'mean_intensity_manifest.json'
    path.write_text(json.dumps({'measure_name': validate_measure_name(measure), **metadata},
                               indent=2, default=str) + '\n')
    return path


def resolve_measure_name(explicit=None, folder='.', default='IF'):
    if explicit is not None:
        return validate_measure_name(explicit)
    path = Path(folder) / 'mean_intensity_manifest.json'
    if path.is_file():
        return validate_measure_name(json.loads(path.read_text()).get('measure_name', default))
    return validate_measure_name(default)


def significance_label(p):
    if not np.isfinite(p):
        return 'n.a.'
    return '****' if p < .0001 else '***' if p < .001 else '**' if p < .01 else '*' if p < .05 else 'n.s.'


def pairwise_mean_tests(df, order, test_type='ttest', alternative='two-sided',
                        legacy_ttest_p_adj=False):
    """Two-sample (pooled) t-test, Tukey HSD, or Dunnett; retain full p precision.

    NOTE: ttest_ind uses equal_var=True to preserve UNRAVEL's existing behavior.
    The `p-adj` value in the legacy cluster t-test output is unadjusted.
    """
    df = df[['group', 'mean_intensity']].copy()
    df['mean_intensity'] = pd.to_numeric(df['mean_intensity'], errors='raise')
    if not np.isfinite(df['mean_intensity']).all():
        raise ValueError('Cannot test nonfinite mean intensity values')
    missing = [g for g in order if not (df.group == g).any()]
    if missing:
        raise ValueError(f'Missing group(s): {missing}')
    grouped = {g: df.loc[df.group == g, 'mean_intensity'].to_numpy(dtype=float) for g in order}
    if any(len(v) < 2 for v in grouped.values()):
        raise ValueError('Each group must have at least 2 observations for statistical tests')

    if test_type == 'ttest':
        rows = []
        for g1, g2 in combinations(order, 2):
            stat, p = ttest_ind(grouped[g1], grouped[g2], equal_var=True)
            rows.append({'group1': g1, 'group2': g2, 'statistic': stat, 'p-value': p,
                         'p-adj': p if legacy_ttest_p_adj else np.nan,
                         'reject': bool(np.isfinite(p) and p < .05)})
        result = pd.DataFrame(rows)
        pcol = 'p-value'
    elif test_type == 'tukey':
        data = df[df.group.isin(order)]
        test = pairwise_tukeyhsd(data.mean_intensity, data.group)
        tab = pd.DataFrame(test.summary().data[1:], columns=test.summary().data[0])
        tab['p-adj'] = np.asarray(test.pvalues, dtype=float)  # never rounded table p-values
        if 'meandiff' in tab:
            tab = tab.rename(columns={'meandiff': 'mean_diff'})
        tab['statistic'] = np.nan
        tab['reject'] = tab['p-adj'] < .05
        result = tab
        pcol = 'p-adj'
    elif test_type == 'dunnett':
        test = dunnett(*(grouped[g] for g in order[1:]), control=grouped[order[0]],
                      alternative=alternative)
        ps = np.atleast_1d(test.pvalue)
        result = pd.DataFrame({'group1': [order[0]] * len(ps), 'group2': order[1:],
                               'statistic': np.atleast_1d(test.statistic), 'p-adj': ps,
                               'reject': ps < .05})
        pcol = 'p-adj'
    else:
        raise ValueError(f'Unknown test type: {test_type}')

    rows = []
    for _, row in result.iterrows():
        row = row.to_dict()
        a, b = row['group1'], row['group2']
        row.update(n_group1=len(grouped[a]), n_group2=len(grouped[b]),
                   mean_group1=float(grouped[a].mean()), mean_group2=float(grouped[b].mean()),
                   diff_group2_minus_group1=float(grouped[b].mean() - grouped[a].mean()))
        row['significance'] = significance_label(float(row[pcol]))
        rows.append(row)
    return pd.DataFrame(rows)


def apply_fdr_to_tests(df, q=0.05):
    """BH across all rows supplied, preserving original parametric p-values."""
    if not 0 < q < 1:
        raise ValueError('FDR q must be between 0 and 1')
    df = df.copy()
    p = df['p-value'].copy() if 'p-value' in df else pd.Series(np.nan, index=df.index)
    if 'p-adj' in df:
        p = p.fillna(df['p-adj'])
    good = np.isfinite(p)
    df['p-fdr'] = np.nan
    df['reject_fdr'] = False
    df['fdr_q'] = q
    if good.any():
        rej, adjusted, _, _ = multipletests(p[good].to_numpy(), alpha=q, method='fdr_bh')
        df.loc[good, 'p-fdr'] = adjusted
        df.loc[good, 'reject_fdr'] = rej
    df['significance_fdr'] = [significance_label(v) if r else 'n.s.'
                              for v, r in zip(df['p-fdr'], df['reject_fdr'])]
    return df


# DEFAULT_COLORS = ('#2D67C8', '#D32525', '#27AF2E', '#FFD700', '#FF6347', '#8A2BE2')
DEFAULT_COLORS = (
    "#29B9B6",  # Teal
    "#EB8C31",  # Orange
    "#60D580",  # Green
    "#9443C2",  # Purple
    "#7EC4F6",  # Blue
    "#EA74A9",  # Pink
    "#848589",  # Gray
    "#C14F4D",  # Red
    "#8C644D",  # Brown
    "#E3CA31",  # Yellow
)


def _darken_color(color, factor=0.6):
    r, g, b = to_rgb(color)
    return (r * factor, g * factor, b * factor)


def draw_mean_barplot(ax, df, order, labels, ylabel, symbol_alpha=0.5):
    """Common cluster and region styling: white bars, individual points, top SEM."""
    if not 0 <= symbol_alpha <= 1:
        raise ValueError('symbol_alpha must be between 0 and 1')
    rng = np.random.default_rng(2026)
    for i, g in enumerate(order):
        vals = df.loc[df['group'] == g, 'mean_intensity'].to_numpy(dtype=float)
        if not len(vals):
            raise ValueError(f'No data for group {g}')
        mean = float(np.mean(vals))
        sem = float(np.std(vals, ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.
        color = DEFAULT_COLORS[i % len(DEFAULT_COLORS)]
        edge = _darken_color(color, 0.58)
        ax.bar(i, mean, width=.72, color='white', edgecolor='black', linewidth=1.0, zorder=1)
        x = i + (rng.uniform(-.16, .16, len(vals)) if len(vals)>1 else np.zeros(1))
        ax.scatter(x, vals, s=64, facecolors=[to_rgba(color, symbol_alpha)],
                   edgecolors=[edge], linewidths=1.0, zorder=3)
        ax.errorbar(i, mean, yerr=sem, fmt='none', ecolor='#333333', elinewidth=1.0,
                    capsize=5, capthick=1.0, zorder=8)
    ax.set_xticks(np.arange(len(order)))
    ax.set_xticklabels(labels, fontweight='bold')
    ax.set_xlabel('')
    ax.set_ylabel(ylabel, fontweight='bold')
    ax.tick_params(axis='both', which='major', width=1.0)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_linewidth(1.0)
    ax.spines['left'].set_linewidth(1.0)
    return ax


def draw_significance_brackets(ax, results, order, y_min, y_max,
                               p_key='significance', reject_key='reject'):
    """Draw significant pairwise brackets and expand axis to include them."""
    spread = y_max - y_min
    step = spread * .13 if spread > 0 else max(abs(y_max)*.2, .1)
    pos = y_max + step * .5
    for _, row in results.iterrows():
        if not bool(row.get(reject_key, False)):
            continue
        g1, g2 = row['group1'], row['group2']
        x1, x2 = order.index(g1), order.index(g2)
        ax.plot([x1,x1,x2,x2], [pos, pos+step, pos+step, pos],
                c='black', lw=1.5, zorder=12)
        ax.text((x1+x2)/2, pos+step*1.1, str(row[p_key]),
                ha='center', va='bottom', fontweight='bold', fontsize=12, zorder=13)
        pos += 2.7*step
    ax.set_ylim(y_min-2*step, pos+2*step)
    return ax


def group_descriptive_summary(df, order, id_cols):
    """N/mean/SD/SEM and standardized pairwise effects for any ROI type."""
    stats = df.groupby(list(id_cols) + ['group'], observed=True)['mean_intensity'].agg(
        n='count', mean='mean', sd='std', sem='sem'
    ).unstack('group')
    wide = pd.DataFrame(index=stats.index)
    clean = lambda s: (str(s).replace(' ', '_').replace('-', '_').replace('/', '_')
                       .replace('(', '').replace(')', ''))
    names = {g:clean(g) for g in order}
    if len(set(names.values())) != len(order):
        raise ValueError('Group names produce duplicated sanitized output columns')
    for g in order:
        for metric in ('n', 'mean', 'sd', 'sem'):
            wide[f'{metric}_{names[g]}'] = stats[(metric, g)]
    for a, b in combinations(order, 2):
        n1, n2 = stats[('n', a)], stats[('n', b)]
        dof = n1 + n2 - 2
        delta = stats[('mean', b)] - stats[('mean', a)]
        pooled = np.sqrt(((n1 - 1) * stats[('sd', a)]**2 +
                          (n2 - 1) * stats[('sd', b)]**2) / dof.where(dof > 0))
        valid = (n1 >= 2) & (n2 >= 2) & (pooled > 0)
        suffix = f'{names[b]}_minus_{names[a]}'
        wide[f'diff_{suffix}'] = delta
        wide[f'hedges_g_{suffix}'] = delta / pooled.where(valid) * (1 - 3/(4*dof-1))
    return wide.reset_index()
