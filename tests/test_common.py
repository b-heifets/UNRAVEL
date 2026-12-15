import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from unravel.core.mean_intensity_common import (
    prepare_roi_index, roi_mean_rows, pairwise_mean_tests,
    apply_fdr_to_tests, group_descriptive_summary,
    draw_mean_barplot, draw_significance_brackets,
    write_measure_manifest, resolve_measure_name,
)

# Distinct Allen IDs > float32 exact-integer range must remain distinct.
labels = np.array([100000001, 100000002, 0, 100000001, 100000002, 100000003,
                   100000003, 0], dtype=np.int64).reshape(2,2,2)
img = np.array([3, 4, 1, 7, 8, -2, 0, 1], dtype=float).reshape(2,2,2)
i = prepare_roi_index(labels)
rows = roi_mean_rows(img, i, 'region_ID')
assert len(rows) == 3 and rows[0]['region_ID'] == 100000001
assert rows[0]['mean_intensity'] == 5 and rows[1]['mean_intensity'] == 6
assert rows[-1]['mean_intensity'] == -1
other = np.array([1,2,0,1,2,3,4,0],dtype=int).reshape(2,2,2)
j = prepare_roi_index(labels, secondary=other, allowed_secondary=[1,2,4])
rows2=roi_mean_rows(img,j)
assert len(rows2)==3 and 'region_ID' in rows2[0]

rng=np.random.default_rng(6)
x = pd.DataFrame({'group':['C']*8+['T']*8,
                  'mean_intensity':list(rng.normal(0,1,8))+list(rng.normal(1,1,8))})
for test in ('ttest','dunnett','tukey'):
    result=pairwise_mean_tests(x,['C','T'],test)
    assert result.shape[0]==1
    assert np.isfinite(result['mean_group1'].iloc[0])
    assert np.isfinite(result['diff_group2_minus_group1'].iloc[0])
    assert 'significance' in result
    out=apply_fdr_to_tests(result)
    assert 'p-fdr' in out and 'reject_fdr' in out
xx=x.copy()
xx['region_ID']=42
summary=group_descriptive_summary(xx,['C','T'],['region_ID'])
assert 'hedges_g_T_minus_C' in summary and 'mean_C' in summary
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig,ax=plt.subplots()
draw_mean_barplot(ax,x,['C','T'],['Control','Treatment'],'Mean z-score')
draw_significance_brackets(ax,apply_fdr_to_tests(pairwise_mean_tests(x,['C','T'])),['C','T'],-2,3,
                           p_key='significance_fdr',reject_key='reject_fdr')
fig.savefig('/mnt/data/unravel_harmonized/tests/shared_plot.png')
plt.close(fig)
from tempfile import TemporaryDirectory
with TemporaryDirectory() as td:
    write_measure_manifest(td,'z',analysis_type='region')
    assert resolve_measure_name(folder=td)=='z'
print('PASS shared ROI indexing, full label precision, both ROI types, tests, FDR, effect sizes, plots, manifest')
