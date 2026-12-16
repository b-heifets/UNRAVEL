"""All-cluster summaries and optional exploratory tests; never filter cluster IDs by p-value."""
from itertools import combinations
from pathlib import Path
import re
import json
import numpy as np
import pandas as pd
import nibabel as nib
from rich import print
from unravel.core.utils import get_samples
from unravel.cluster_stats.cstats import detect_metric_schema, pool_sample_metric
from unravel.cluster_stats.quantification import cluster_dir_name, file_stamp, read_manifest, atomic_write


def map_ids(path):
    nii = nib.load(str(path))
    labels = np.asanyarray(nii.dataobj)
    if labels.ndim != 3 or not np.isfinite(labels).all() or np.any(labels < 0) or np.any(labels != np.floor(labels)):
        raise ValueError(f'Invalid cluster map: {path}')
    ids = np.unique(labels).astype(int)
    return ids[ids > 0]


def read_native(sample, path, metric, ids):
    folder = sample / 'clusters' / cluster_dir_name(path)
    csv = folder / (metric + '_data.csv')
    if not csv.exists():
        print(f'    [yellow]Missing {csv}[/]')
        return None
    manifest = read_manifest(folder / 'quantification_manifest.json')
    record = manifest.get(str(csv.resolve()))
    if record:
        if record['inputs']['warp_inputs']['moving'] != file_stamp(path) or record['output'] != file_stamp(csv):
            raise ValueError(f'Stale or changed quantification: {csv}. Rerun cq.')
    else:
        print(f'    [yellow]No provenance manifest for {csv}; source identity not verified.[/]')
    df = pd.read_csv(csv)
    if 'region_ID' in df or df['cluster_ID'].duplicated().any():
        raise ValueError(f'Expected one row per cluster in {csv}; subregion summaries are separate.')
    if 'sample' not in df or set(df['sample'].astype(str)) != {sample.name}:
        raise ValueError(f'Sample identity differs from {csv}')
    if not set(df.cluster_ID) <= set(ids):
        raise ValueError(f'{csv} contains IDs absent from selected cluster map.')
    schema = detect_metric_schema(df)
    if 'intensity_tag' in df:
        tags = df.intensity_tag.fillna('').astype(str).unique()
        expected = schema['metric_name'] + ('_' + tags[0] if len(tags)==1 and tags[0] else '')
        if len(tags)!=1 or metric != expected:
            raise ValueError(f'Metric/tag mismatch in {csv}')
    data = df[['cluster_ID','cluster_volume',schema['value_col'],schema['support_col']]].copy()
    data.columns = ['cluster_ID','cluster_volume','value','support']
    return data.set_index('cluster_ID'), schema


def summarize_values(data, groups):
    """Group descriptives and pairwise observed mean differences / Hedges g."""
    summary=[]; effects=[]
    for (metric,cid), frame in data.groupby(['metric','cluster_ID'], sort=False):
        stats={}
        for group in groups:
            expected=frame.loc[frame.condition==group,'value']
            values=expected[np.isfinite(expected)].to_numpy(float)
            n=len(values); mean=float(np.mean(values)) if n else np.nan
            sd=float(np.std(values,ddof=1)) if n>1 else np.nan
            stats[group]=(n,mean,sd)
            summary.append(dict(metric=metric,cluster_ID=cid,condition=group,n_expected=len(expected),n=n,
                                mean=mean,sd=sd,sem=sd/np.sqrt(n) if n else np.nan,
                                median=float(np.median(values)) if n else np.nan))
        for a,b in combinations(groups,2):
            n1,m1,s1=stats[a]; n2,m2,s2=stats[b]
            dof=n1+n2-2
            pooled=np.sqrt(((n1-1)*s1*s1+(n2-1)*s2*s2)/dof) if n1>=2 and n2>=2 else np.nan
            delta=m1-m2
            # Common small-sample correction; no p-value or inferential CI.
            g=delta/pooled*(1-3/(4*dof-1)) if np.isfinite(pooled) and pooled>0 else np.nan
            effects.append(dict(metric=metric,cluster_ID=cid,group1=a,group2=b,n1=n1,n2=n2,
                                mean1=m1,mean2=m2,mean_difference=delta,hedges_g=g))
    return pd.DataFrame(summary),pd.DataFrame(effects)


def get_atlas_means(directory, ids, expected_map):
    """Read atlas-space cmi outputs, checking the source map when metadata exists.

    Supports the current mean_intensity_manifest.json as well as the older
    mean_IF_manifest.json. The newer manifest does not enumerate CSV outputs,
    so their individual checksums/timestamps cannot be verified.
    """
    if not directory:
        return None
    directory = Path(directory)
    modern_path = directory / 'mean_intensity_manifest.json'
    legacy_path = directory / 'mean_IF_manifest.json'
    manifest_path = modern_path if modern_path.exists() else legacy_path

    def stamp(path):
        path = Path(path).resolve()
        stat = path.stat()
        return [str(path), stat.st_size, stat.st_mtime_ns]

    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else None
    if manifest is not None:
        if manifest.get('cluster_map') != stamp(expected_map):
            raise ValueError('cmi source cluster map differs from the supplied --mean-intensity-map; rerun cmi or specify the correct map.')
        if manifest.get('atlas') or manifest.get('analysis_type', 'cluster') != 'cluster':
            raise ValueError('Use cluster-only cmi CSVs, not cluster-region means.')
        if 'outputs' in manifest:
            files = [directory / Path(row[0]).name for row in manifest['outputs']]
            if any(stamp(file)[1:] != row[1:] for file, row in zip(files, manifest['outputs'])):
                raise ValueError('cmi CSV changed since quantification; rerun cmi.')
        else:
            files = sorted(directory.glob('*.csv'))
            print('    [yellow]Current cmi manifest identifies the source map but does not fingerprint individual CSVs.[/]')
    else:
        print('    [yellow]No cmi manifest; atlas-space mean source map cannot be verified.[/]')
        files = sorted(directory.glob('*.csv'))

    if not files:
        raise ValueError(f'No cstats_mean_intensity CSVs in {directory}')
    df = pd.concat((pd.read_csv(file) for file in files), ignore_index=True)
    required = {'sample', 'cluster_ID', 'n_voxels', 'mean_intensity'}
    if not required <= set(df) or 'region_ID' in df or df.duplicated(['sample', 'cluster_ID']).any():
        raise ValueError('Use cluster-only cmi outputs, one file per animal (no hemisphere duplicates).')
    if not set(df.cluster_ID) <= set(ids):
        raise ValueError('Atlas mean cluster IDs do not match the supplied map(s).')

    # Preserve the measurement tag for css --all-clusters; e.g., -mn z -> mean_z.
    measure = manifest.get('measure_name') if manifest else None
    if not measure:
        match = re.search(r'cluster_mean_(.+?)_', directory.name)
        measure = match.group(1) if match else None
    df.attrs['measure_name'] = measure
    return df.set_index(['sample', 'cluster_ID'])



def exploratory_cluster_tests(data, groups, test='auto', q=0.05, alternative='two-sided'):
    """Test every original cluster; BH correction spans ROIs/comparisons per metric.

    Results are exploratory when cluster selection and testing use the same
    animals. Never use these p-values to define an independently validated ROI.
    Missing/untestable cluster comparisons remain in the output as NaN rows.
    """
    from unravel.core.mean_intensity_common import pairwise_mean_tests, apply_fdr_to_tests

    if not 0 < q < 1:
        raise ValueError('FDR q must be strictly between 0 and 1.')
    if len(groups) < 2:
        raise ValueError('At least two groups are required.')
    if test == 'auto':
        test = 'ttest' if len(groups) == 2 else 'tukey'
    if test not in {'ttest', 'tukey', 'dunnett'}:
        raise ValueError(f'Unsupported exploratory test: {test}')
    if alternative != 'two-sided' and test != 'dunnett':
        raise ValueError('One-sided alternatives are supported only for Dunnett tests.')

    planned = (list(combinations(groups, 2)) if test != 'dunnett'
               else [(groups[0], group) for group in groups[1:]])
    frames = []
    for (metric, cid), frame in data.groupby(['metric', 'cluster_ID'], sort=True):
        valid = frame.loc[np.isfinite(frame.value), ['condition', 'value']].copy()
        counts = valid.groupby('condition').size().to_dict()
        # Keep all originally requested comparisons even if a group is missing.
        if any(counts.get(group, 0) < 2 for group in groups):
            records = [dict(group1=a, group2=b, statistic=np.nan,
                            **{'p-value': np.nan, 'p-adj': np.nan},
                            n_group1=counts.get(a, 0), n_group2=counts.get(b, 0),
                            mean_group1=valid.loc[valid.condition == a, 'value'].mean(),
                            mean_group2=valid.loc[valid.condition == b, 'value'].mean(),
                            diff_group2_minus_group1=(valid.loc[valid.condition == b, 'value'].mean() -
                                                      valid.loc[valid.condition == a, 'value'].mean()),
                            status='insufficient_data') for a, b in planned]
            result = pd.DataFrame(records)
        else:
            ready = valid.rename(columns={'condition': 'group', 'value': 'mean_intensity'})
            result = pairwise_mean_tests(ready, groups, test_type=test,
                                         alternative=alternative).copy()
            # The shared implementation emits both the raw and (when relevant)
            # within-cluster-adjusted p values, with full precision.
            if 'p-value' not in result:
                result['p-value'] = np.nan
            if 'p-adj' not in result:
                result['p-adj'] = np.nan
            result['status'] = 'ok'
            pcol = 'p-value' if test == 'ttest' else 'p-adj'
            result.loc[~np.isfinite(result[pcol]), 'status'] = 'not_testable'
        result.insert(0, 'cluster_ID', int(cid))
        result.insert(0, 'metric', str(metric))
        result['test'] = test
        result['alternative'] = alternative
        frames.append(result)

    if not frames:
        raise ValueError('No clusters available for exploratory testing.')
    result = pd.concat(frames, ignore_index=True)
    # Do not pool unrelated metrics into a single multiple-testing family by
    # default. Each metric's cluster × comparison hypotheses form one family.
    corrected = []
    for _, subset in result.groupby('metric', sort=False):
        corrected.append(apply_fdr_to_tests(subset, q=q))
    result = pd.concat(corrected, ignore_index=True)
    # Tukey/Dunnett p-adj is already adjusted within each cluster.
    result['reject_before_BH'] = (result['p-value'].fillna(result['p-adj']) < .05).fillna(False).astype(bool)
    columns = ['metric', 'cluster_ID', 'test', 'alternative', 'group1', 'group2',
               'n_group1', 'n_group2', 'mean_group1', 'mean_group2',
               'diff_group2_minus_group1', 'statistic', 'p-value', 'p-adj',
               'reject_before_BH', 'p-fdr', 'reject_fdr', 'fdr_q',
               'significance_fdr', 'status']
    return result.reindex(columns=columns)


def resolve_sample_hemispheres(specs, maps, sides, ids, samples, selected_animals, metrics):
    """Resolve explicit native-space overrides without changing the default maps.

    A single bilateral map must have matching _LH and _RH siblings whose
    disjoint label-wise union exactly reconstructs the bilateral map. For an
    explicit pair of unilateral maps, use the supplied map for the chosen side.
    """
    overrides = {}
    for spec in specs or []:
        animal, sep, side = spec.partition('=')
        if not sep or not animal or side not in ('LH', 'RH'):
            raise ValueError(f'Invalid --sample-hemisphere {spec!r}; expected sample29=LH or sample29=RH.')
        if animal in overrides:
            raise ValueError(f'Duplicate hemisphere override for {animal}.')
        if animal not in selected_animals or animal not in samples:
            raise ValueError(f'Hemisphere override sample {animal} is not in the selected groups and sample directories.')
        overrides[animal] = side
    if not overrides:
        return {}, {}
    if not metrics:
        raise ValueError('--sample-hemisphere requires native-space metrics (-me).')
    if len(maps) == 2 and set(sides) == {'LH', 'RH'}:
        side_maps = dict(zip(sides, maps))
    elif len(maps) == 1 and maps[0].name.endswith('_bilateral.nii.gz'):
        bilateral = maps[0]
        stem = bilateral.name.removesuffix('_bilateral.nii.gz')
        side_maps = {side: bilateral.with_name(f'{stem}_{side}.nii.gz').resolve(strict=True)
                     for side in ('LH', 'RH')}
        ref = nib.load(str(bilateral))
        whole = np.asanyarray(ref.dataobj)
        halves = []
        for side, path in side_maps.items():
            img = nib.load(str(path))
            if img.shape != ref.shape or not np.allclose(img.affine, ref.affine, rtol=0, atol=1e-5):
                raise ValueError(f'{side} map grid differs from bilateral map: {path}')
            labels = np.asanyarray(img.dataobj)
            if not np.array_equal(ids, map_ids(path)):
                raise ValueError(f'{side} map must contain the same cluster IDs: {path}')
            halves.append(labels)
        lh, rh = halves
        if np.any((lh != 0) & (rh != 0)) or not np.array_equal(np.where(lh != 0, lh, rh), whole):
            raise ValueError('LH/RH maps must be disjoint and reconstruct the bilateral cluster index exactly.')
    else:
        raise ValueError('--sample-hemisphere requires a *_bilateral.nii.gz map with LH/RH siblings or an explicit LH/RH pair.')
    selected_maps = {animal: side_maps[side] for animal, side in overrides.items()}
    # Fail rather than silently omitting an explicitly requested sample.
    for animal, path in selected_maps.items():
        folder = samples[animal] / 'clusters' / cluster_dir_name(path)
        manifest = read_manifest(folder / 'quantification_manifest.json')
        for metric in metrics:
            csv = folder / (metric + '_data.csv')
            if not csv.is_file():
                raise FileNotFoundError(f'Hemisphere override requires cq output: {csv}')
            if not manifest.get(str(csv.resolve())):
                raise ValueError(f'Hemisphere override requires matching cq provenance: {csv}')
    return overrides, selected_maps


def run_descriptive(args, pattern='sample??'):
    if not args.cluster_maps or not args.sample_key:
        raise ValueError('--all-clusters requires -m cluster map(s) and -sk sample_key.csv.')
    if not args.metric and not args.mean_intensity_dir:
        raise ValueError('Specify -me metric output names and/or --mean-intensity-dir.')
    if args.higher_group or args.cluster_val_dirs or args.vstats_path:
        raise ValueError('Use explicit -m in all-clusters mode; -hg, -cvd and -vd are legacy validation options.')
    maps=[Path(p).resolve(strict=True) for p in args.cluster_maps]
    if len(maps)>2 or len(set(maps))!=len(maps):
        raise ValueError('Provide one bilateral/unilateral map or separate LH and RH maps.')
    sides=['LH' if p.name.endswith('_LH.nii.gz') else 'RH' if p.name.endswith('_RH.nii.gz') else None for p in maps]
    if len(maps)==2 and set(sides)!={'LH','RH'}:
        raise ValueError('Two maps must be matching LH/RH maps with the same IDs.')
    ids=map_ids(maps[0])
    if not len(ids) or any(not np.array_equal(ids,map_ids(p)) for p in maps[1:]):
        raise ValueError('Maps must contain the same nonempty set of cluster IDs.')
    groups=list(dict.fromkeys(args.groups))
    if len(groups)<2:
        raise ValueError('Specify at least two distinct groups with -g.')
    key=pd.read_csv(args.sample_key,dtype=str)
    if not {'dir_name','condition'} <= set(key) or key.dir_name.duplicated().any() or key[['dir_name','condition']].isna().any().any():
        raise ValueError('Sample key requires unique dir_name and nonempty condition.')
    if args.condition_prefixes:
        # Resolve against original labels to avoid accidental cascading replacements.
        original=key.condition.copy(); matched=np.zeros(len(key),bool)
        for prefix in args.condition_prefixes:
            mask=(original==prefix) if prefix in set(original) else original.str.startswith(prefix)
            if np.any(matched & mask):
                raise ValueError('Overlapping condition prefixes.')
            key.loc[mask,'condition']=prefix; matched |= mask
    key=key[key.condition.isin(groups)]
    if set(key.condition)!=set(groups):
        raise ValueError('One or more requested groups are missing from sample key.')
    samples={}
    if args.metric:
        for p in get_samples(args.dirs,pattern,args.verbose):
            p=Path(p).resolve()
            if p.name in samples and samples[p.name]!=p:
                raise ValueError(f'Duplicate sample directory name: {p.name}')
            samples[p.name]=p
    mean_map=Path(args.mean_intensity_map).resolve(strict=True) if args.mean_intensity_map else maps[0]
    if args.mean_intensity_dir and not np.array_equal(ids,map_ids(mean_map)):
        raise ValueError('Atlas mean map must contain the same cluster IDs.')
    atlas=get_atlas_means(args.mean_intensity_dir,ids,mean_map)
    atlas_metric_tag = args.mean_intensity_tag or ('mean_' + atlas.attrs['measure_name'] if atlas is not None and atlas.attrs.get('measure_name') else 'mean_intensity')
    if atlas is not None and not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', atlas_metric_tag):
        raise ValueError('Invalid atlas mean metric tag.')
    rows=[]
    metrics=list(dict.fromkeys(args.metric or []))
    if any(not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', m) for m in metrics):
        raise ValueError('Use metric output names without _data.csv or paths.')
    overrides, override_maps = resolve_sample_hemispheres(
        getattr(args, 'sample_hemisphere', None), maps, sides, ids, samples,
        set(key.dir_name), metrics)
    for animal, side in overrides.items():
        print(f'    {animal}: {side}-only native quantification ({override_maps[animal].name}); one observation per animal.')
    for animal,condition in key[['dir_name','condition']].itertuples(index=False,name=None):
        animal_maps = [override_maps[animal]] if animal in overrides else maps
        animal_sides = [overrides[animal]] if animal in overrides else sides
        for metric in metrics:
            loaded=[read_native(samples[animal],p,metric,ids) if animal in samples else None for p in animal_maps]
            if animal in overrides:
                if any(x is None for x in loaded):
                    raise ValueError(f'Missing hemisphere override data for {animal}, {metric}.')
                if set(loaded[0][0].index) != set(ids):
                    raise ValueError(f'Incomplete hemisphere override cluster IDs for {animal}, {metric}; rerun cq.')
            if any(x is None for x in loaded):
                for cid in ids:
                    rows.append(dict(metric=metric,cluster_ID=cid,sample=animal,condition=condition,value=np.nan,
                                     support=np.nan,cluster_volume=np.nan,status='missing_input'))
                continue
            schemas=[x[1] for x in loaded]
            if any(s!=schemas[0] for s in schemas):
                raise ValueError(f'Mixed metric schemas for {animal}, {metric}')
            schema=schemas[0]
            for cid in ids:
                parts=[]
                for (df,_),side in zip(loaded,animal_sides):
                    if cid not in df.index:
                        parts=[];break
                    part=df.loc[cid].to_dict()
                    parts.append(dict(**part,condition=condition,sample=animal,cluster_ID=cid,side=side))
                if not parts:
                    result=dict(value=np.nan,support=np.nan,cluster_volume=np.nan)
                    status='missing_cluster'
                elif len(parts)==2:
                    pooled=pool_sample_metric(pd.DataFrame(parts),schema['metric_name'],schema['aggregation_method']).iloc[0]
                    result=pooled[['value','support','cluster_volume']].to_dict();status='ok'
                else:
                    result={k:parts[0][k] for k in ('value','support','cluster_volume')};status='ok'
                if status=='ok' and not np.isfinite(result['value']):
                    status='no_valid_voxels'
                rows.append(dict(metric=metric,cluster_ID=cid,sample=animal,condition=condition,**result,status=status))
        if atlas is not None:
            for cid in ids:
                if (animal,cid) in atlas.index:
                    rec=atlas.loc[(animal,cid)];value=rec.mean_intensity;support=rec.n_voxels
                else:
                    value=support=np.nan
                rows.append(dict(metric=atlas_metric_tag,cluster_ID=cid,sample=animal,condition=condition,
                                 value=value,support=support,cluster_volume=np.nan,
                                 status='ok' if np.isfinite(value) else 'missing_or_nonfinite'))
    data=pd.DataFrame(rows)
    if overrides:
        # Record actual measurement coverage. No imputed support, volume or N.
        native = data.metric.isin(metrics)
        default_side = ('bilateral' if len(maps) == 2 or maps[0].name.endswith('_bilateral.nii.gz')
                        else sides[0] or 'unspecified')
        data['native_hemisphere'] = ''
        data['native_cluster_maps'] = ''
        data.loc[native, 'native_hemisphere'] = data.loc[native, 'sample'].map(overrides).fillna(default_side)
        map_names = {animal: json.dumps([str(path)]) for animal, path in override_maps.items()}
        data.loc[native, 'native_cluster_maps'] = data.loc[native, 'sample'].map(map_names).fillna(json.dumps([str(p) for p in maps]))
    if data.duplicated(['metric','cluster_ID','sample']).any():
        raise ValueError('Duplicate metric/sample/cluster rows; choose distinct metric tags.')
    name=cluster_dir_name(maps[0]);name=re.sub(r'_(LH|RH)$','',name) if len(maps)==2 else name
    out=Path(args.descriptive_output) if args.descriptive_output else Path('descriptive')/name
    out.mkdir(parents=True,exist_ok=True)
    group_stats,effects=summarize_values(data,groups)
    atomic_write(out/'individual_data.csv',df=data)
    atomic_write(out/'group_summary.csv',df=group_stats)
    atomic_write(out/'effect_sizes.csv',df=effects)
    chosen_test = getattr(args, 'test', None)
    if chosen_test:
        tests = exploratory_cluster_tests(data, groups, test=chosen_test,
                                          q=args.q, alternative=args.alternate)
        atomic_write(out/'exploratory_tests.csv', df=tests)
        print(f'    Exploratory tests written for {len(tests)} cluster comparisons '
              f'({int(tests.reject_fdr.sum())} passing per-metric BH-FDR at q={args.q:g}).')
        print('    [yellow]Caution:[/] Tests on ROIs discovered in the same animals '
              'are descriptive/exploratory, not independent confirmation.')
    for metric,df in data.groupby('metric',sort=False):
        # Prism-friendly wide table: one column per animal, group/sample headers.
        wide=df.pivot(index='cluster_ID',columns=['condition','sample'],values='value')
        columns=[(g,a) for g in groups for a in key.loc[key.condition==g,'dir_name']]
        wide=wide.reindex(index=ids,columns=pd.MultiIndex.from_tuples(columns,names=['condition','sample']))
        (out/'prism').mkdir(exist_ok=True)
        wide.to_csv(out/'prism'/f'{metric}_summary.csv')
    atomic_write(out/'summary_manifest.json',json.dumps(dict(cluster_maps=[file_stamp(p) for p in maps],
                 sample_hemispheres=overrides,
                 sample_hemisphere_maps={animal: file_stamp(path) for animal, path in override_maps.items()},
                 hemisphere_policy='Use observed hemisphere only; do not duplicate animals, support, or volume.' if overrides else None,
                 sample_key=file_stamp(args.sample_key),groups=groups,metrics=metrics,mean_intensity_dir=str(args.mean_intensity_dir or ''),mean_intensity_map=str(mean_map) if args.mean_intensity_dir else None, mean_intensity_tag=atlas_metric_tag if args.mean_intensity_dir else None,
                 test=(('ttest' if len(groups)==2 else 'tukey') if chosen_test=='auto' else chosen_test),
                 fdr_q=args.q if chosen_test else None,
                 correction_family='Across clusters and group comparisons, separately per metric' if chosen_test else None,
                 interpretation=('Exploratory cluster-level tests on same-animal ROIs; p-values may be selection-biased. All original clusters retained.'
                                 if chosen_test else 'Descriptive; ROIs selected upstream, no significance filtering.')),indent=2))
    print(f'    Saved all-cluster summaries for {len(ids)} clusters to {out}')
    if (data.status!='ok').any():
        print(f'    [yellow]{int((data.status!="ok").sum())} missing/nonfinite measurements; see individual_data.csv.[/]')
    return out,ids,maps
