"""Plot completed css summaries; never refit tests or change correction families."""
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from itertools import combinations
from pathlib import Path
import json
import re
import math

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd
import seaborn as sns
from rich import print

from unravel.core.mean_intensity_common import draw_mean_barplot, DEFAULT_COLORS
from unravel.cluster_stats.mean_intensity_summary import (
    style_cluster_mean_axes, layout_cluster_anatomy_header, load_region_lut,
    general_structure_name, readable_anatomy_color,
    significance_label,
)


def metric_label(metric):
    labels = {'label_density': 'Label density (%)', 'cell_density': 'Cell density (cells/mm³)',
              'mean_in_cluster_raw': 'Mean raw IF', 'mean_in_cluster_rb20': 'Mean RB20 IF',
              'mean_in_seg_in_cluster_rb20': 'Mean RB20 IF within segmentation',
              'mean_z': 'Mean z-scored IF'}
    return labels.get(metric, metric.replace('_', ' ').capitalize())


def compact_metric_label(metric):
    return {'mean_in_seg_in_cluster_rb20': 'RB20 IF in seg.',
            'mean_in_cluster_rb20': 'Mean RB20 IF',
            'mean_in_cluster_raw': 'Mean raw IF'}.get(metric, metric_label(metric))


def _require(df, columns, name):
    if not set(columns) <= set(df):
        raise ValueError(f'{name} missing columns: {sorted(set(columns)-set(df))}')
    return df


def read_summary(root):
    """Only read saved outputs. The manifest decides if tests are current/expected."""
    root = Path(root)
    manifest = json.loads((root/'summary_manifest.json').read_text())
    groups = manifest['groups']
    if len(groups) < 2 or len(set(groups)) != len(groups):
        raise ValueError('Invalid group order in summary_manifest.json')
    data = _require(pd.read_csv(root/'individual_data.csv'),
                    ['metric','cluster_ID','sample','condition','value'], 'individual_data.csv')
    if data.duplicated(['metric','cluster_ID','sample']).any():
        raise ValueError('Duplicate animal observations in saved summary.')
    if set(data.condition) != set(groups):
        raise ValueError('Group mismatch between data and summary manifest.')
    data['value'] = pd.to_numeric(data.value, errors='raise').replace([np.inf,-np.inf],np.nan)
    effects = _require(pd.read_csv(root/'effect_sizes.csv'),
                       ['metric','cluster_ID','group1','group2','hedges_g'], 'effect_sizes.csv')
    tests = pd.DataFrame()
    if manifest.get('test'):
        tests = _require(pd.read_csv(root/'exploratory_tests.csv'),
                         ['metric','cluster_ID','group1','group2','test','p-value','p-adj','p-fdr',
                          'reject_before_BH','reject_fdr','fdr_q'], 'exploratory_tests.csv')
        if set(tests.test) != {manifest['test']} or not np.allclose(tests.fdr_q, manifest['fdr_q']):
            raise ValueError('Saved tests disagree with the summary manifest.')
        for col in ('reject_before_BH','reject_fdr'):
            if not tests[col].isin([True,False]).all():
                raise ValueError(f'Invalid boolean values in {col}.')
        for frame, name in [(tests,'tests'),(effects,'effect sizes')]:
            pair = frame.apply(lambda r: tuple(sorted((r.group1,r.group2))),axis=1)
            if frame.assign(pair=pair).duplicated(['metric','cluster_ID','pair']).any():
                raise ValueError(f'Duplicate saved {name} pairs.')
    return data,effects,tests,manifest


def read_anatomy(root, ids, explicit=None, lut_name=None):
    """Reuse matching cmis anatomy CSV or the saved css table; no NIfTI needed."""
    if explicit:
        frame = pd.read_csv(explicit).fillna('')
        _require(frame, ['cluster_ID','dominant_abbr','top_regions'], str(explicit))
        source = str(Path(explicit).resolve())
    else:
        tables = sorted((root/'quantified_clusters').glob('*_quantified_clusters_table.xlsx'))
        if len(tables) > 1:
            raise ValueError('Multiple anatomy tables; supply --plot-anatomy matching CSV.')
        if not tables:
            print('    [yellow]No saved anatomy table; plotting without anatomy. Use --plot-anatomy to annotate.[/]')
            return {},None
        # Existing cstats_table uses a title row; find the actual header rather than assume row 1.
        raw = pd.read_excel(tables[0], header=None)
        headers = [i for i,row in raw.iterrows() if 'Cluster' in row.values and 'Top_Region_1' in row.values]
        if len(headers)!=1:
            raise ValueError(f'Cannot identify anatomy header in {tables[0]}')
        h=headers[0]
        table=raw.iloc[h+1:].copy(); table.columns=raw.iloc[h].tolist()
        table=table.loc[pd.to_numeric(table['Cluster'],errors='coerce').notna()]
        lut = load_region_lut(lut_name or 'CCFv3-2020_info.csv')
        lookup = lut.dropna(subset=['Abbr']).drop_duplicates('Abbr').set_index('Abbr').to_dict('index')
        rows=[]
        for _,r in table.iterrows():
            entries=[str(r[f'Top_Region_{i}']) for i in range(1,5)
                     if f'Top_Region_{i}' in table and pd.notna(r[f'Top_Region_{i}']) and str(r[f'Top_Region_{i}']) not in ('None','')]
            abbrs=[re.sub(r'\s*\([^()]*%\)$','',s).strip() for s in entries]
            colors=[]
            for a in abbrs:
                color=lookup.get(a,{}).get('Color')
                colors.append(color if isinstance(color,str) and mpl.colors.is_color_like(color) else '#808080')
            dominant=abbrs[0] if abbrs else 'Unlabeled'
            full=lookup.get(dominant,{}).get('Region')
            rows.append(dict(cluster_ID=int(r['Cluster']),dominant_abbr=dominant,
                             dominant_region=full if isinstance(full,str) else dominant,
                             general_region=general_structure_name(full) or dominant,
                             dominant_color=colors[0] if colors else '#808080',
                             general_region_color=colors[0] if colors else '#808080',
                             top_regions='; '.join(entries),top_region_colors='; '.join(colors)))
        frame=pd.DataFrame(rows); source=str(tables[0].resolve())
    if frame.cluster_ID.duplicated().any() or set(frame.cluster_ID)!=set(ids):
        raise ValueError('Anatomy table must contain exactly the IDs of the saved cluster map.')
    return frame.set_index('cluster_ID').fillna('').to_dict('index'),source


def _observed_barplot(ax, frame, groups, ylabel):
    """Use the shared cmis helper; leave empty groups blank, retain original colors."""
    df=frame.rename(columns={'condition':'group','value':'mean_intensity'}).dropna(subset=['mean_intensity'])
    counts=df.groupby('group').size().reindex(groups,fill_value=0)
    if (counts>0).all():
        draw_mean_barplot(ax,df,groups,groups,ylabel)
    else:
        # cmis shared helper expects at least one finite value per group.
        # Keep original x positions/colors for the rare all-missing group.
        rng=np.random.default_rng(2026)
        for i,g in enumerate(groups):
            vals=df.loc[df.group==g,'mean_intensity'].to_numpy(float)
            if not len(vals):
                ax.text(i,.025,'No data',ha='center',va='bottom',fontsize=8,color='#666666',transform=ax.get_xaxis_transform())
                continue
            mean=vals.mean()
            ax.bar(i,mean,width=.72,color='white',edgecolor='black',zorder=1)
            ax.scatter(i+rng.uniform(-.16,.16,len(vals)),vals,s=64,color=DEFAULT_COLORS[i%len(DEFAULT_COLORS)],edgecolors='black',linewidths=1,alpha=.5,zorder=3)
            if len(vals)>1:
                ax.errorbar(i,mean,yerr=vals.std(ddof=1)/np.sqrt(len(vals)),fmt='none',ecolor='#333333',capsize=5,zorder=8)
        ax.set_ylabel(ylabel,fontweight='bold');ax.set_xticks(range(len(groups)));ax.set_xticklabels(groups,fontweight='bold')
        ax.spines[['top','right']].set_visible(False)
    ax.set_xlim(-.6,len(groups)-.4)
    # Preserve normal baseline; reserve extra space for negative standardized means.
    lo=min(0.,float(df.mean_intensity.min())) if len(df) else 0.
    hi=max(0.,float(df.mean_intensity.max())) if len(df) else 1.
    for _,s in df.groupby('group'):
        vals=s.mean_intensity.to_numpy(float)
        sem=vals.std(ddof=1)/np.sqrt(len(vals)) if len(vals)>1 else 0.
        lo=min(lo,vals.mean()-sem);hi=max(hi,vals.mean()+sem)
    return lo,hi,counts


def select_brackets(tests, mode):
    if tests.empty or mode=='none':
        return tests.iloc[:0].copy()
    if mode=='fdr':
        return tests.loc[tests.reject_fdr & np.isfinite(tests['p-fdr'])].assign(plot_p=lambda d:d['p-fdr'])
    p=tests['p-adj'].where(tests.test!='ttest',tests['p-value'])
    return tests.loc[tests.reject_before_BH & np.isfinite(p)].assign(plot_p=p)


def _render(job):
    frame,tests,groups,metric,cid,anatomy,dest,mode=job
    fig,ax=plt.subplots(figsize=(4.55,3.9))
    try:
        lo,hi,counts=_observed_barplot(ax,frame,groups,metric_label(metric))
        style_cluster_mean_axes(ax)
        step=max((hi-lo)*.12,abs(hi)*.015,1e-6)
        sig=select_brackets(tests,mode)
        pos=hi+.65*step
        for _,r in sig.iterrows():
            a,b=groups.index(r.group1),groups.index(r.group2)
            ax.plot([a,a,b,b],[pos,pos+.5*step,pos+.5*step,pos],lw=1,c='black')
            # Report exact corrected values; stars indicate conventional .05/.01/.001 levels.
            ax.text((a+b)/2,pos+.54*step,significance_label(r.plot_p) if r.plot_p<.05 else f'{r.plot_p:.3g}',ha='center',va='bottom',fontsize=10,fontweight='bold')
            pos+=1.8*step
        ax.set_ylim(lo-.45*step,max(hi+.9*step,pos+.3*step))
        title=f'Cluster: {cid}'
        if anatomy:
            layout_cluster_anatomy_header(fig,ax,title,anatomy)
        else:
            ax.set_title(title,fontweight='bold');fig.tight_layout()
        # Display actual N for metrics with missing observations (incl. absent groups).
        expected=frame.groupby('condition').size().reindex(groups,fill_value=0)
        if (counts!=expected).any():
            ax.set_xticklabels([f'{g}\n(n={counts[g]})' for g in groups],fontweight='bold')
        # Keep the adjustment visible on exported standalone plots.
        if mode != 'none' and not tests.empty:
            test_name = str(tests.test.iloc[0])
            method = ('BH-FDR adjusted p-values' if mode == 'fdr' else
                      {'tukey':'Tukey-adjusted p-values','dunnett':'Dunnett-adjusted p-values',
                       'ttest':'Unadjusted t-test p-values'}.get(test_name,'Saved p-values'))
            fig.text(.98,-.028,'Exploratory · '+method,ha='right',va='top',fontsize=7,color='#555555')
        # One stable name per metric/ID: no stale significance-prefixed duplicates.
        fig.savefig(dest,bbox_inches='tight',pad_inches=.085)
    finally:
        plt.close(fig)
    return str(dest)


def _heatmap(pdf, values, anatomy, title, color_label, limit=None, annotate=False):
    """Same color scale on every page; NaNs masked rather than replaced by zero."""
    vals=values.to_numpy(float); finite=np.abs(vals[np.isfinite(vals)])
    limit=limit if limit is not None else (finite.max() if len(finite) else 1.)
    if not np.isfinite(limit) or limit<=0: limit=1.
    for start in range(0,len(values),40):
        page=values.iloc[start:start+40].copy()
        ids=list(page.index)
        page.index=[f'{i}: {anatomy[i].get("dominant_abbr","Unlabeled")}' if i in anatomy else str(i) for i in ids]
        fig,ax=plt.subplots(figsize=(max(5,1.1*len(page.columns)+2),max(2.8,.32*len(page)+1.8)))
        sns.heatmap(page,cmap='RdBu_r',center=0,vmin=-limit,vmax=limit,mask=page.isna(),linewidths=.25,linecolor='white',cbar_kws={'label':color_label},annot=annotate,fmt='.2f',annot_kws={'fontsize':8},ax=ax)
        ax.set_facecolor('#dedede');ax.set_title(title);ax.set_xlabel('');ax.set_ylabel('Cluster ID: Region' if anatomy else 'Cluster ID')
        plt.setp(ax.get_xticklabels(),rotation=30,ha='right',rotation_mode='anchor');ax.tick_params(axis='y',rotation=0)
        for tick,cid in zip(ax.get_yticklabels(),ids):
            color=anatomy.get(cid,{}).get('dominant_color')
            if color: tick.set_color(readable_anatomy_color(color))
        fig.tight_layout();pdf.savefig(fig,bbox_inches='tight');plt.close(fig)


def parse_contrast(spec,groups):
    if spec is None: return [([b],[a]) for a,b in combinations(groups,2)]
    a,b=[s.split(',') for s in spec]
    if not a or not b or set(a)&set(b) or len(set(a))!=len(a) or len(set(b))!=len(b) or not set(a+b)<=set(groups):
        raise ValueError('--plot-contrast must specify two disjoint sets of saved groups.')
    return [(a,b)]


def contrast_effects(data,effects,ids,metrics,higher,lower):
    """Use stored Hedges g (group1 minus group2); pooled effects are descriptive only."""
    out=pd.DataFrame(index=ids,columns=metrics,dtype=float)
    if len(higher)==len(lower)==1:
        h,l=higher[0],lower[0]
        for _,r in effects.iterrows():
            if r.cluster_ID not in ids or r.metric not in metrics: continue
            if (r.group1,r.group2)==(h,l): out.loc[r.cluster_ID,r.metric]=r.hedges_g
            elif (r.group1,r.group2)==(l,h): out.loc[r.cluster_ID,r.metric]=-r.hedges_g
    else:
        for (cid,m),frame in data.groupby(['cluster_ID','metric']):
            if cid not in ids or m not in metrics: continue
            a=frame.loc[frame.condition.isin(higher),'value'].dropna().to_numpy(float)
            b=frame.loc[frame.condition.isin(lower),'value'].dropna().to_numpy(float)
            if min(len(a),len(b))<2: continue
            dof=len(a)+len(b)-2
            pooled=math.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/dof)
            if pooled>0: out.loc[cid,m]=(a.mean()-b.mean())/pooled*(1-3/(4*dof-1))
    return out


def cross_metric_comparison(data, tests, panels, metrics, reference='label_density'):
    """Summarize saved effects and FDR screening; never refit or recorrect tests.

    Compare metric-specific rates on all testable displayed clusters, and on
    clusters with identical contributing animals for both metrics. For pooled
    contrasts no saved pairwise test corresponds to the pooled comparison.
    """
    rows, details = [], []
    for higher, lower, effects in panels:
        pooled = len(higher) != 1 or len(lower) != 1
        pair_tests = tests.iloc[:0].copy()
        if not pooled and not tests.empty:
            h, l = higher[0], lower[0]
            pair_tests = tests.loc[((tests.group1 == h) & (tests.group2 == l)) |
                                   ((tests.group1 == l) & (tests.group2 == h))]
        observed = data.loc[data.condition.isin(higher + lower) & np.isfinite(data.value)]
        support = observed.groupby(['cluster_ID', 'metric']).apply(
            lambda f: frozenset(zip(f.condition, f['sample']))).to_dict()
        test_support = data.loc[np.isfinite(data.value)].groupby(['cluster_ID', 'metric']).apply(
            lambda f: frozenset(zip(f.condition, f['sample']))).to_dict()
        lookup = {(r.cluster_ID, r.metric): r for _, r in pair_tests.iterrows()}
        for metric in metrics:
            metric_details = []
            for cid in effects.index:
                g = effects.loc[cid, metric]
                ref_g = effects.loc[cid, reference] if reference in effects else np.nan
                t = lookup.get((cid, metric)); rt = lookup.get((cid, reference))
                p = float(t['p-fdr']) if t is not None else np.nan
                rp = float(rt['p-fdr']) if rt is not None else np.nan
                match = bool(reference in effects and support.get((cid, metric)) and
                             support.get((cid, metric)) == support.get((cid, reference)))
                same_test_animals = match and (t is None or t.test == 'ttest' or
                    test_support.get((cid, metric)) == test_support.get((cid, reference)))
                r = dict(cluster_ID=cid, metric=metric, first_groups=','.join(higher),
                         second_groups=','.join(lower), pooled=pooled,
                         hedges_g=g, reference_metric=reference, reference_hedges_g=ref_g,
                         same_animals=match, same_test_animals=same_test_animals, p_fdr=p, reference_p_fdr=rp,
                         reject_fdr=bool(t.reject_fdr) if np.isfinite(p) else None,
                         reference_reject_fdr=bool(rt.reject_fdr) if np.isfinite(rp) else None)
                metric_details.append(r)
            details.extend(metric_details)
            f = pd.DataFrame(metric_details)
            finite = f.loc[np.isfinite(f.hedges_g)]
            testable = f.loc[np.isfinite(f.p_fdr)]
            paired_effects = f.loc[f.same_animals & np.isfinite(f.hedges_g) & np.isfinite(f.reference_hedges_g)]
            paired_tests = f.loc[f.same_test_animals & np.isfinite(f.p_fdr) & np.isfinite(f.reference_p_fdr)]
            n_test = len(testable); n_reject = int(testable.reject_fdr.sum()) if n_test else 0
            n_pair = len(paired_tests)
            rows.append(dict(metric=metric, first_groups=','.join(higher), second_groups=','.join(lower),
                pooled=pooled, n_clusters=len(f), n_effects=len(finite),
                mean_hedges_g=finite.hedges_g.mean(), median_hedges_g=finite.hedges_g.median(),
                median_abs_hedges_g=finite.hedges_g.abs().median(),
                n_fdr_testable=n_test, n_fdr_rejected=n_reject if n_test else np.nan,
                fdr_rejection_percent=100*n_reject/n_test if n_test else np.nan,
                reference_metric=reference, n_matched_effects=len(paired_effects),
                median_paired_abs_g_difference=(paired_effects.hedges_g.abs()-paired_effects.reference_hedges_g.abs()).median(),
                median_paired_signed_g_difference=(paired_effects.hedges_g-paired_effects.reference_hedges_g).median(),
                n_larger_abs_g=int((paired_effects.hedges_g.abs()>paired_effects.reference_hedges_g.abs()).sum()) if len(paired_effects) else np.nan,
                n_matched_fdr_tests=n_pair,
                matched_metric_fdr_rejected=int(paired_tests.reject_fdr.sum()) if n_pair else np.nan,
                matched_reference_fdr_rejected=int(paired_tests.reference_reject_fdr.sum()) if n_pair else np.nan,
                matched_metric_fdr_percent=100*paired_tests.reject_fdr.sum()/n_pair if n_pair else np.nan,
                matched_reference_fdr_percent=100*paired_tests.reference_reject_fdr.sum()/n_pair if n_pair else np.nan))
    return pd.DataFrame(rows), pd.DataFrame(details)


def render_summary_plots(root,args,default_lut=None):
    root=Path(root).resolve(strict=True)
    data,effects,tests,manifest=read_summary(root)
    groups=list(manifest['groups'])
    if args.groups and args.groups!=groups:
        raise ValueError('Plot-only group order is saved in summary_manifest.json; -g must match it.')
    all_ids=sorted(map(int,data.cluster_ID.unique()))
    all_metrics=list(dict.fromkeys(data.metric))
    ids=list(dict.fromkeys(args.plot_clusters or all_ids));metrics=list(dict.fromkeys(args.plot_metrics or all_metrics))
    if not set(ids)<=set(all_ids) or not set(metrics)<=set(all_metrics):
        raise ValueError('Requested plot IDs or metrics not present in the saved summary.')
    if any(not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',m) for m in metrics):
        raise ValueError('Unsafe metric name in saved summary.')
    contrasts=parse_contrast(args.plot_contrast,groups)
    anatomy,source=read_anatomy(root,all_ids,args.plot_anatomy,args.plot_lut or default_lut)
    data=data[data.cluster_ID.isin(ids)&data.metric.isin(metrics)]
    dest=root/'plots';dest.mkdir(exist_ok=True)
    heatmaps=dest/'heatmaps';heatmaps.mkdir(exist_ok=True)
    for metric in metrics:
        means=data[data.metric==metric].pivot_table(index='cluster_ID',columns='condition',values='value',aggfunc='mean').reindex(index=ids,columns=groups)
        centered=means.sub(means.mean(axis=1),axis=0)
        with PdfPages(heatmaps/f'{metric}_group_means.pdf') as pdf:
            _heatmap(pdf,centered,anatomy,metric_label(metric)+' — centered group means', 'Difference from row mean')
    # A single common effect-size scale across selected comparisons/pages.
    panels=[(h,l,contrast_effects(data,effects,ids,metrics,h,l)) for h,l in contrasts]
    finite=[abs(x) for _,_,p in panels for x in p.to_numpy(float).ravel() if np.isfinite(x)]
    limit=max(finite,default=1.) or 1.
    effect_rows=[]
    with PdfPages(heatmaps/'cross_metric_hedges_g.pdf') as pdf:
        for h,l,p in panels:
            pooled=len(h)>1 or len(l)>1
            title=f'{", ".join(h)} minus {", ".join(l)}'+(' (pooled, descriptive)' if pooled else '')
            for cid in ids:
                for metric in metrics:
                    effect_rows.append(dict(cluster_ID=cid,metric=metric,first_groups=','.join(h),
                                            second_groups=','.join(l),pooled=pooled,hedges_g=p.loc[cid,metric]))
            p=p.rename(columns=compact_metric_label)
            _heatmap(pdf,p,anatomy,title,'Hedges g (first minus second)',limit=limit,annotate=True)
    pd.DataFrame(effect_rows).to_csv(heatmaps/'cross_metric_hedges_g.csv',index=False)
    comparison, detail = cross_metric_comparison(data, tests, panels, metrics)
    comparison.insert(0, 'fdr_q', manifest.get('fdr_q') if manifest.get('test') else None)
    comparison.to_csv(heatmaps/'cross_metric_comparison.csv', index=False)
    detail.to_csv(heatmaps/'cross_metric_comparison_by_cluster.csv', index=False)
    print(f'    Saved cross-metric effect size and FDR comparison: {heatmaps / "cross_metric_comparison.csv"}')
    jobs=[]
    if not args.heatmap_only:
        for metric in metrics:
            folder=dest/metric;folder.mkdir(exist_ok=True)
            for cid in ids:
                f=data[(data.metric==metric)&(data.cluster_ID==cid)]
                if f.empty: continue
                t=tests[(tests.metric==metric)&(tests.cluster_ID==cid)] if not tests.empty else tests
                jobs.append((f,t,groups,metric,cid,anatomy.get(cid),folder/f'cluster_{cid}.pdf',args.plot_p_values))
        if args.jobs>1 and len(jobs)>1:
            with ProcessPoolExecutor(max_workers=min(args.jobs,len(jobs)),mp_context=get_context('spawn')) as pool:
                for _ in pool.map(_render,jobs): pass
        else:
            for job in jobs: _render(job)
    # Keep the original summary manifest untouched. A plotting manifest states exact selection and interpretation.
    (dest/'plot_manifest.json').write_text(json.dumps(dict(cluster_ids=ids,metrics=metrics,groups=groups,
        contrasts=[dict(first=h,second=l) for h,l in contrasts],p_value_mode=args.plot_p_values,
        test=manifest.get('test'),fdr_q=manifest.get('fdr_q'),anatomy_source=source,
        heatmap_centering='unweighted mean of available group means; original units',
        effects='Hedges g, first minus second; pooled effects descriptive, no pooled p-values',
        generated_individual_pdfs=[str(job[6].relative_to(dest)) for job in jobs],warning='Exploratory same-animal ROI tests; plot selection does not refit or recorrect tests.'),indent=2)+'\n')

    n_heatmaps = len(list(heatmaps.glob('*.pdf')))
    if args.heatmap_only:
        print(f"    Saved heatmaps to {heatmaps}")
        print(f"    {n_heatmaps} heatmap PDFs available.")
        print("    Individual cluster plots skipped (--heatmap-only).")
    else:
        print(f"    Saved {len(jobs)} individual cluster PDFs to {dest}")
        print(f"    {n_heatmaps} heatmap PDFs available in {heatmaps}")
