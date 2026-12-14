#!/usr/bin/env python3
r"""Batch whole-cluster direction checks for UNRAVEL pairwise comparisons.

Run from the z-scored analysis directory, or specify the group-average
directories explicitly when running elsewhere.

Use -cl with one or more quoted glob patterns or explicit paths. If -cl is
omitted or empty, all reverse-index maps in immediate glm_stats subdirectories
are selected (across thresholds). Relative patterns are resolved
by UNRAVEL match_files(). Absolute patterns with wildcard directories are
converted to relative patterns when possible (match_files only expands an
absolute glob's final component in older versions).

The default design is a two-group t-test: tstat1 = group1 > group2,
tstat2 = group1 < group2, parsed from group1_v_group2/glm_stats/...
For a GLM, use --design glm --contrast-map contrasts.csv. The CSV requires
comparison,stat,group1,group2,contrast. Each row must describe a simple signed
pairwise contrast, with group1 and group2 corresponding to the mean filenames.
The contrast field is the display label. F-tests and general weighted contrasts
are not supported by this four-group-average-image workflow.

Results are cached using input file metadata, options, and core implementation
metadata. --summary-only reads existing CSVs (including legacy zc outputs)
without running zc or loading image data. --force recomputes. The default run
saves whole-cluster maps only; --full-maps enables all original zc outputs.
A concise terminal table and extended CSV are produced, with one row per map.
Thresholds are read from filenames, not inferred from the cluster data.

Usage:
------
    # Check exploratory clusters across comparisons:
    zcb -cl '*/glm_stats/*_p0.001/*_rev_cluster_index.nii.gz' \
        -if ../vstats_IF_rb20/avg

    # Summarize existing outputs without processing images:
    zcb -cl '*/glm_stats/*_p0.001/*_rev_cluster_index.nii.gz' --summary-only

    # Select a single map from a comparison's glm_stats directory:
    zcb -cl '*_p0.001/*_rev_cluster_index.nii.gz' \
        -z ../../avg -if ../../../vstats_IF_rb20/avg

    # Save voxel-wise maps as well as whole-cluster maps:
    zcb -cl '*/glm_stats/*_p0.001/*_rev_cluster_index.nii.gz' \
        -if ../vstats_IF_rb20/avg --full-maps
"""

import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from collections import Counter

from rich.console import Console
from rich.table import Table
from rich.text import Text
from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM
from unravel.core.utils import match_files

DEFAULT_PATTERN = '*/glm_stats/*/*_rev_cluster_index.nii.gz'
CLASSES = ('concordant', 'discordant', 'uncertain')
NUMBER = r'(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?'
STAT_RE = re.compile(r'(?:^|_)((?:tstat|fstat)\d+)(?=_|$)', re.I)
THRESHOLD_RE = re.compile(rf'(?:^|_)(p|q|fwe|fdr)[_=-]?({NUMBER})(?=_|$)', re.I)
FIELDS = [
    'comparison', 'contrast', 'stat', 'threshold', 'threshold_type', 'threshold_value',
    'group1', 'group2', 'original_clusters', 'concordant_clusters',
    'discordant_clusters', 'uncertain_clusters', 'clusters_retained_pct',
    'total_cluster_voxels', 'total_cluster_volume_mm3', 'volume_method',
    'discordant_voxels', 'discordant_voxels_pct', 'concordant_voxels',
    'uncertain_voxels', 'invalid_voxels', 'source_cluster_map', 'cluster_summary_csv',
    'output_directory', 'status', 'error',
]
console = Console()


def parse_args(argv=None):
    p = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)

    inputs = p.add_argument_group('Input arguments')
    inputs.add_argument('-cl', '--clusters', nargs='*', default=None, action=SM,
                        help=f'Cluster-map patterns or explicit paths. Default: {DEFAULT_PATTERN}')
    inputs.add_argument('-z', '--z-dir', type=Path, default=Path('avg'), action=SM,
                        help='Z-scored group-average directory. Default: avg')
    inputs.add_argument('-if', '--if-dir', type=Path, action=SM,
                        help='Unstandardized IF group-average directory (required unless --summary-only).')
    inputs.add_argument('--avg-pattern', default='{group}_avg.nii.gz', action=SM,
                        help='Group-average filename template containing {group}. Default: {group}_avg.nii.gz')

    design = p.add_argument_group('Contrast definition')
    design.add_argument('--design', choices=('ttest', 'glm'), default='ttest', action=SM,
                        help='Two-group t-test or explicitly defined pairwise GLM contrast. Default: ttest')
    design.add_argument('--contrast-map', type=Path, action=SM,
                        help='CSV of explicit pairwise GLM contrast definitions (required for --design glm).')

    opts = p.add_argument_group('Processing and output options')
    opts.add_argument('-o', '--output', type=Path, default=Path('z_artifact_check_summary.csv'), action=SM,
                      help='Batch CSV path. Default: z_artifact_check_summary.csv')
    opts.add_argument('-ifmin', '--min-if-diff', type=float, default=0.0, action=SM,
                      help='Minimum absolute unstandardized IF group difference. Default: 0')
    opts.add_argument('-zmin', '--min-z-diff', type=float, default=0.0, action=SM,
                      help='Minimum absolute within-brain z-score group difference. Default: 0')
    opts.add_argument('-f', '--force', action='store_true', help='Recompute even if a matching cache exists.')
    opts.add_argument('--summary-only', action='store_true', help='Read existing CSVs without processing.')
    opts.add_argument('--full-maps', action='store_true', help='Also save voxel-wise maps (default: whole-cluster maps only).')

    general = p.add_argument_group('General arguments')
    general.add_argument('--zc-script', type=Path, action=SM,
                         help='Run this Python core script instead of the installed command.')
    general.add_argument('-v', '--verbose', action='store_true', help='Show the core command and its full output.')
    a = p.parse_args() if argv is None else p.parse_args(argv)
    if not a.summary_only and a.if_dir is None:
        p.error('-if/--if-dir is required unless --summary-only is used.')
    if a.summary_only and a.force:
        p.error('--summary-only and --force are incompatible.')
    if a.design == 'glm' and not a.contrast_map:
        p.error('--design glm requires --contrast-map.')
    if any(not math.isfinite(x) or x < 0 for x in (a.min_if_diff, a.min_z_diff)):
        p.error('Minimum differences must be finite and >= 0.')
    if '{group}' not in a.avg_pattern:
        p.error('--avg-pattern must contain {group}.')
    return a


def stem(path):
    name = Path(path).name
    for ext in ('.nii.gz', '.nii'):
        if name.endswith(ext):
            return name[:-len(ext)]
    raise ValueError(f'Expected a NIfTI cluster-index map: {path}')


def expand_patterns(patterns):
    # Preserve match_files ordering and deduplicate overlapping patterns. Split
    # absolute glob at the first wildcard so directory wildcards work, too.
    out = []
    seen = set()
    for pattern in patterns:
        pp = Path(pattern).expanduser()
        parts = pp.parts
        i = next((i for i, part in enumerate(parts) if any(c in part for c in '*?[')), None)
        try:
            if pp.is_absolute() and i is not None:
                matches = match_files([str(Path(*parts[i:]))], base_path=Path(*parts[:i]))
            else:
                matches = match_files([str(pp)])
        except ValueError:
            console.print(f'[yellow]No matches: {pattern}[/yellow]', markup=True)
            continue
        for path in matches:
            path = Path(path).absolute()
            key = path.resolve()
            if key not in seen:
                seen.add(key)
                out.append(path)
    if not out:
        raise ValueError('No cluster maps matched the input patterns.')
    return out


def load_contrast_map(path):
    if path is None:
        return {}
    with path.open(newline='') as f:
        reader = csv.DictReader(f)
        required = {'comparison', 'stat', 'group1', 'group2', 'contrast'}
        if not required <= set(reader.fieldnames or []):
            raise ValueError(f'Contrast map requires columns: {", ".join(sorted(required))}')
        mapping = {}
        for row in reader:
            if not all(row.get(k, '').strip() for k in required):
                raise ValueError('Empty field in contrast-map row.')
            key = (row['comparison'].strip(), row['stat'].strip().lower())
            if key in mapping:
                raise ValueError(f'Duplicate contrast definition: {key}')
            mapping[key] = tuple(row[k].strip() for k in ('group1', 'group2', 'contrast'))
    return mapping


def metadata(path):
    name = stem(path)
    ancestor = next((p for p in path.parents if p.name == 'glm_stats'), None)
    comparison = ancestor.parent.name if ancestor else ''
    m = STAT_RE.search(name) or STAT_RE.search(path.parent.name)
    stat = m.group(1).lower() if m else ''
    # Prefer the threshold embedded in the actual map's name. Fallback to the
    # immediate containing directory. Do not interpret the _vox_p_ token.
    matches = list(THRESHOLD_RE.finditer(name)) or list(THRESHOLD_RE.finditer(path.parent.name))
    thresholds = {(m.group(1).lower(), m.group(2)) for m in matches}
    if len(thresholds) == 1:
        kind, value = next(iter(thresholds))
        threshold = f'{kind}={value}'
    else:
        kind, value, threshold = '', '', 'unknown' if not thresholds else 'ambiguous'
    return dict(comparison=comparison, stat=stat, threshold=threshold,
                threshold_type=kind, threshold_value=value)


def resolve_contrast(meta, design, mapping):
    comparison, stat = meta['comparison'], meta['stat']
    if stat.startswith('fstat'):
        raise ValueError('F-statistics are nondirectional; a four-image pairwise direction check is not defined.')
    if (comparison, stat) in mapping:
        if not stat.startswith('tstat'):
            raise ValueError('Explicit contrast must identify a signed t-statistic.')
        return mapping[comparison, stat]
    if design == 'glm':
        raise ValueError(f'No explicit pairwise GLM contrast for {comparison}/{stat}.')
    groups = comparison.split('_v_')
    if len(groups) != 2 or not all(groups) or stat not in ('tstat1', 'tstat2'):
        raise ValueError('Cannot infer a pairwise t-test contrast; supply an explicit contrast map.')
    g1, g2 = groups
    return g1, g2, f'{g1} {">" if stat == "tstat1" else "<"} {g2}'


def output_dir(path):
    # Keep the exact output location of the original shell loop for the usual
    # reverse-index map. Other maps get their own stable subdirectory, regardless
    # of which other patterns happen to be selected in this run.
    root = path.parent / 'z_artifact_check'
    if stem(path) == path.parent.name + '_rev_cluster_index':
        return root
    return root / stem(path)


def summary_path(path, out):
    return out / f'{stem(path)}_summary.csv'


def read_summary(path, source):
    with path.open(newline='') as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError(f'Empty cluster summary: {path}')
    counts = Counter(row['cluster_mean_direction'] for row in rows)
    if set(counts) - set(CLASSES):
        raise ValueError(f'Unknown cluster direction class in {path}: {set(counts) - set(CLASSES)}')
    ids = [r['cluster_id'] for r in rows]
    if len(ids) != len(set(ids)):
        raise ValueError(f'Duplicate cluster IDs: {path}')
    n = len(rows)
    def total(key):
        return sum(int(r[key]) for r in rows)
    voxels, discordant = total('n_voxels'), total('discordant_voxels')
    concordant, uncertain, invalid = (total(k) for k in ('concordant_voxels', 'uncertain_voxels', 'invalid_voxels'))
    if voxels <= 0 or concordant + discordant + uncertain + invalid != voxels:
        raise ValueError(f'Inconsistent voxel counts: {path}')
    # New core outputs the exact voxel volume. Legacy CSVs have rounded
    # per-cluster volumes; recover exact volume from the NIfTI header if possible.
    if all(r.get('voxel_volume_mm3') for r in rows):
        volume = sum(int(r['n_voxels']) * float(r['voxel_volume_mm3']) for r in rows)
        method = 'csv_voxel_volume'
    else:
        try:
            import nibabel as nib
            import numpy as np
            volume = voxels * abs(float(np.linalg.det(nib.load(str(source)).affine[:3, :3])))
            method = 'nifti_affine'
        except (ImportError, OSError, ValueError):
            volume = sum(float(r['original_volume_mm3']) for r in rows)
            method = 'sum_rounded_legacy_volumes'
    return dict(original_clusters=n, concordant_clusters=counts['concordant'],
                discordant_clusters=counts['discordant'], uncertain_clusters=counts['uncertain'],
                clusters_retained_pct=round(100 * counts['concordant'] / n, 2),
                total_cluster_voxels=voxels, total_cluster_volume_mm3=round(volume, 6),
                volume_method=method, discordant_voxels=discordant,
                discordant_voxels_pct=round(100 * discordant / voxels, 2),
                concordant_voxels=concordant, uncertain_voxels=uncertain, invalid_voxels=invalid)


def core_command(args):
    if args.zc_script:
        script = args.zc_script.resolve(strict=True)
        return [sys.executable, str(script)], [script]
    executable = shutil.which('cstats_z_artifact_check') or shutil.which('zc')
    if not executable:
        # Convenient when testing the two downloaded files side by side.
        sibling = Path(__file__).with_name('z_artifact_check.py')
        if sibling.is_file():
            return [sys.executable, str(sibling)], [sibling]
        raise FileNotFoundError('Cannot find cstats_z_artifact_check or zc; use --zc-script.')
    files = [Path(executable)]
    # The entry point itself may not change when the installed module changes.
    try:
        from importlib.metadata import entry_points
        eps = entry_points(group='console_scripts')
        ep = next((e for e in eps if e.name == Path(executable).name), None)
        if ep:
            from importlib.util import find_spec
            spec = find_spec(ep.module)
            if spec and spec.origin and Path(spec.origin).is_file():
                files.append(Path(spec.origin))
    except (ImportError, AttributeError, ValueError):
        pass
    return [executable], files


def fingerprint(path, hash_content=False):
    p = Path(path).resolve(strict=True)
    st = p.stat()
    record = dict(path=str(p), size=st.st_size, mtime_ns=st.st_mtime_ns)
    if hash_content:
        record['sha256'] = hashlib.sha256(p.read_bytes()).hexdigest()
    return record


def required_outputs(path, out, full_maps):
    name = stem(path)
    files = [summary_path(path, out), out / 'summary.csv']
    files += [out / f'{name}_cluster_mean_{c}.nii.gz' for c in CLASSES]
    if full_maps:
        files += [out / f'{name}_{c}.nii.gz' for c in CLASSES]
        files += [out / f'{n}.nii.gz' for n in (
            'analysis_domain', 'cluster_union', 'direction_concordant', 'direction_discordant',
            'direction_uncertain', 'delta_z', 'delta_IF', 'cluster_concordant_display',
            'cluster_discordant_QC', 'cluster_uncertain_QC')]
    return files


def run_one(path, out, groups, args, command, core_files):
    g1, g2 = groups
    def avg(directory, group):
        return (directory / args.avg_pattern.format(group=group)).resolve(strict=True)
    inputs = [avg(args.z_dir, g2), avg(args.z_dir, g1), avg(args.if_dir, g2), avg(args.if_dir, g1)]
    if inputs[0] == inputs[1] or inputs[2] == inputs[3]:
        raise ValueError('The two groups resolve to the same average image.')
    manifest = out / 'batch_manifest.json'
    signature = dict(schema=1, inputs=[fingerprint(p) for p in [path, *inputs]],
                     core=[fingerprint(p, hash_content=True) for p in core_files],
                     min_if_diff=args.min_if_diff, min_z_diff=args.min_z_diff,
                     full_maps=args.full_maps)
    outputs = required_outputs(path, out, args.full_maps)
    if not args.force and manifest.is_file():
        try:
            saved = json.loads(manifest.read_text())
            if saved == signature and all(p.is_file() and p.stat().st_size for p in outputs):
                metrics = read_summary(summary_path(path, out), path)
                return metrics, 'cached'
        except (OSError, ValueError, KeyError):
            pass
    out.mkdir(parents=True, exist_ok=True)
    # Never mark an incomplete or failed rerun as a valid cache.
    manifest.unlink(missing_ok=True)
    cmd = [*command, '-cz', str(inputs[0]), '-tz', str(inputs[1]),
           '-ci', str(inputs[2]), '-ti', str(inputs[3]), '-cl', str(path), '-o', str(out),
           '-ifmin', str(args.min_if_diff), '-zmin', str(args.min_z_diff)]
    if not args.full_maps:
        cmd.append('--cluster-mean-only')
    if args.verbose:
        import shlex
        console.print(Text(shlex.join(cmd)))
        cmd.append('-v')
    proc = subprocess.run(cmd, stdout=None if args.verbose else subprocess.PIPE,
                          stderr=None if args.verbose else subprocess.STDOUT, text=True)
    if proc.returncode:
        if proc.stdout:
            console.print(Text(proc.stdout))
        raise RuntimeError(f'zc exited with status {proc.returncode}.')
    if not all(p.is_file() and p.stat().st_size for p in outputs):
        raise RuntimeError('zc did not create all expected outputs.')
    metrics = read_summary(summary_path(path, out), path)
    tmp = manifest.with_suffix('.tmp')
    tmp.write_text(json.dumps(signature, indent=2) + '\n')
    os.replace(tmp, manifest)
    return metrics, 'processed'


def print_table(rows):
    good = [r for r in rows if r['status'] != 'error']
    table = Table(title='Whole-cluster directional concordance')
    table.add_column('Contrast'); table.add_column('Threshold')
    for name in ('Original', 'Concordant', 'Discordant'):
        table.add_column(name, justify='right')
    show_uncertain = any(r['uncertain_clusters'] for r in good)
    if show_uncertain:
        table.add_column('Uncertain', justify='right')
    for r in good:
        cells = [Text(r['contrast']), Text(r['threshold']), str(r['original_clusters']),
                 str(r['concordant_clusters']), Text(str(r['discordant_clusters']),
                                                     style='red' if r['discordant_clusters'] else '')]
        if show_uncertain:
            cells.append(str(r['uncertain_clusters']))
        table.add_row(*cells)
    # Avoid mixing multiple thresholds, which may count the same clusters again.
    if good and len({(r['threshold_type'], r['threshold_value']) for r in good}) == 1 and all(r['threshold_value'] for r in good):
        table.add_section()
        cells = ['Total (across maps)', good[0]['threshold']]
        cells += [str(sum(r[k] for r in good)) for k in ('original_clusters', 'concordant_clusters', 'discordant_clusters')]
        if show_uncertain:
            cells.append(str(sum(r['uncertain_clusters'] for r in good)))
        table.add_row(*cells, style='bold')
    console.print(table)
    if good and not show_uncertain:
        console.print('No uncertain whole clusters.')
    counts = Counter(r['status'] for r in rows)
    console.print(Text('; '.join(f'{n} {k}' for k, n in counts.items())))


def main(argv=None):
    args = parse_args(argv)
    try:
        paths = expand_patterns(args.clusters or [DEFAULT_PATTERN])
        mapping = load_contrast_map(args.contrast_map)
        command, core_files = ([], []) if args.summary_only else core_command(args)
    except (OSError, ValueError) as exc:
        console.print(Text(str(exc), style='red'))
        return 1
    rows = []
    for path in paths:
        row = dict(source_cluster_map=str(path), status='error', error='')
        try:
            if not path.is_file():
                raise FileNotFoundError(f'Cluster map not found: {path}')
            row.update(metadata(path))
            g1, g2, label = resolve_contrast(row, args.design, mapping)
            row.update(group1=g1, group2=g2, contrast=label)
            out = output_dir(path)
            csv_path = summary_path(path, out)
            row.update(output_directory=str(out), cluster_summary_csv=str(csv_path))
            if row['threshold'] in ('unknown', 'ambiguous'):
                console.print(Text(f'Warning: {row["threshold"]} threshold for {path.name}', style='yellow'))
            if args.summary_only:
                # Older shell loops wrote all outputs in the common root.
                legacy = summary_path(path, path.parent / 'z_artifact_check')
                if not csv_path.is_file() and legacy.is_file():
                    csv_path = legacy
                    row.update(output_directory=str(legacy.parent), cluster_summary_csv=str(legacy))
                metrics, status = read_summary(csv_path, path), 'summary-only'
            else:
                console.print(Text(f'Checking {label} ({row["threshold"]}): {path.name}'))
                metrics, status = run_one(path, out, (g1, g2), args, command, core_files)
            row.update(metrics, status=status)
        except (OSError, ValueError, KeyError, RuntimeError) as exc:
            row['error'] = str(exc)
            console.print(Text(f'Skipped {path}: {exc}', style='red'))
        rows.append(row)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    print_table(rows)
    console.print(Text(f'Saved {args.output.resolve()}'))
    if args.summary_only:
        console.print('Existing CSVs were summarized; input freshness was not verified.')
    return int(any(row['status'] == 'error' for row in rows))


if __name__ == '__main__':
    raise SystemExit(main())
