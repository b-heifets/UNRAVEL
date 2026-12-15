"""Run with python tests/test_regional_summary.py from this update package."""
from __future__ import annotations
import importlib.util
from pathlib import Path
import sys
import tempfile
import types
from types import SimpleNamespace

import numpy as np
import pandas as pd

# Supply minimal UNRAVEL dependencies to test the standalone source in this environment.
for name in ['unravel', 'unravel.core']:
    module = types.ModuleType(name)
    module.__path__ = []
    sys.modules[name] = module
for name in ['unravel.core.config', 'unravel.core.help_formatter', 'unravel.core.utils']:
    sys.modules[name] = types.ModuleType(name)
sys.modules['unravel.core.config'].Configuration = type('Configuration', (), {'verbose': False})
for name in ['RichArgumentParser', 'SuppressMetavar', 'SM']:
    setattr(sys.modules['unravel.core.help_formatter'], name, object)
for name in ['verbose_start_msg', 'verbose_end_msg', 'initialize_progress_bar', 'match_files']:
    setattr(sys.modules['unravel.core.utils'], name, lambda *args, **kwargs: None)
sys.modules['unravel.core.utils'].log_command = lambda func: func

file = Path(__file__).resolve().parents[1]/'unravel/region_stats/rstats_summary.py'
spec = importlib.util.spec_from_file_location('regional_summary_update', file)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

with tempfile.TemporaryDirectory() as temp:
    work = Path(temp)
    metadata = ['Region_ID', 'Side', 'ID_Path', 'Region', 'Abbr']
    regions = [(11, 'R', 'x', 'Region A', 'A'),
               (20011, 'L', 'x', 'Region A', 'A'),
               (22, 'R', 'y', 'Region B', 'B'),
               (20022, 'L', 'y', 'Region B', 'B')]
    a = pd.DataFrame(regions, columns=metadata)
    a['Control_sample01'] = [6, 1, 5, 10]
    a['Control_sample01_support'] = [2, 1, 1, 3]
    b = a[metadata].iloc[::-1].reset_index(drop=True)
    b['Drug_sample02'] = [50, 40, 30, 20]
    b['Drug_sample02_support'] = [1, 3, 2, 1]
    pa, pb = work/'a.csv', work/'b.csv'
    a.to_csv(pa, index=False)
    b.to_csv(pb, index=False)
    result = mod.aggregate_regional_csvs([pa, pb], ['Control', 'Drug'])
    assert result.set_index('Region_ID').at[11, 'Drug_sample02'] == 20
    assert result.set_index('Region_ID').at[20011, 'Drug_sample02'] == 30
    assert result.set_index('Region_ID').at[22, 'Drug_sample02'] == 40
    assert result.set_index('Region_ID').at[20022, 'Drug_sample02'] == 50

    cols = {'Control':['Control_sample01'], 'Drug':['Drug_sample02']}
    pooled = mod.pool_region_hemispheres(result.sample(frac=1,random_state=7), cols, {}, False).set_index('Region_ID')
    assert np.isclose(pooled.at[11, 'Control_sample01'], (6*2+1*1)/3)
    assert np.isclose(pooled.at[22, 'Control_sample01'], (5*1+10*3)/4)
    assert np.isclose(pooled.at[11, 'Drug_sample02'], (20*1+30*2)/3)
    exclude = mod.pool_region_hemispheres(result, cols, {'sample01':'R'}, False).set_index('Region_ID')
    assert exclude.at[11, 'Control_sample01'] == 1
    assert exclude.at[22, 'Control_sample01'] == 10

    result2 = result.copy()
    result2.loc[result2.Region_ID.eq(20011), 'Control_sample01'] = np.nan
    result2.loc[result2.Region_ID.eq(20011), 'Control_sample01_support'] = 0
    missing = mod.pool_region_hemispheres(result2, cols, {}, False).set_index('Region_ID')
    assert missing.at[11, 'Control_sample01'] == 6

    # Density recomputation from numerator/denominator, respecting region alignment.
    density = a[metadata].copy()
    density['Control_sample01'] = [1, 1, 1, 1]
    density['Control_sample01_numerator'] = [2, 1, 3, 1]
    density['Control_sample01_denominator'] = [4, 6, 3, 7]
    dp = mod.pool_region_hemispheres(density, {'Control':['Control_sample01']}, {}, True).set_index('Region_ID')
    assert np.isclose(dp.at[11, 'Control_sample01'], 3/10*100)
    assert np.isclose(dp.at[22, 'Control_sample01'], 4/10*100)

    group_values = {'Control':np.array([2.,3.,4.]),'Drug':np.array([5.,6.,7.]),'Other':np.array([7.,8.,9.])}
    for test in ['ttest','tukey','dunnett']:
        args = SimpleNamespace(groups=list(group_values), ctrl_group='Control', alternate='two-sided')
        comparison = mod._region_tests(group_values,args,test)
        assert len(comparison) == (3 if test == 'tukey' else 2)
        assert comparison['p-value'].notna().all(), (test, comparison)
    assert mod._region_tests({'Control':np.array([1.]),'Drug':np.array([3.,4.])},
                              SimpleNamespace(groups=['Control','Drug'],ctrl_group=None,alternate='two-sided'),
                              'ttest')['p-value'].isna().all()

    # Generate figure with zero-crossing input and annotate without clipping negatives.
    atlas = work/'atlas.csv'
    pd.DataFrame({'Region_ID':[11,22], 'R':[255,30],'G':[80,70], 'B':[45,180],
                  'General_Region':['GroupA','GroupB']}).to_csv(atlas,index=False)
    sample_frame = pd.DataFrame({'Control_sample01':[-1.3],'Control_sample03':[-.8],
                                 'Drug_sample02':[.1], 'Drug_sample04':[.4]})
    args = SimpleNamespace(groups=['Control','Drug'],ctrl_group=None,alternate='two-sided',
                           skip_plots=False,bar_color='ABA',symbol_color='light:white',
                           csv_path=str(atlas), ylabel='Mean z-score',divide=None,extension='pdf')
    tests = mod.process_and_plot_data(sample_frame,11,'Region A','A','R',work,
                                      {'Control':['Control_sample01','Control_sample03'],
                                       'Drug':['Drug_sample02','Drug_sample04']},'ttest',args)
    assert len(tests) == 1
    assert len(list(work.glob('*.pdf'))) == 1
    print('All regional summary checks passed')

# Exercise the end-to-end driver with mock logging/progress and real CSV aggregation.
class _Progress:
    def update(self,*args,**kwargs): pass
class _Live:
    def __init__(self,p): pass
    def __enter__(self): return self
    def __exit__(self,*exc): return False
mod.initialize_progress_bar = lambda *a,**kw: (_Progress(), 'task')
mod.Live = _Live
mod.install = lambda *a,**kw: None
mod.verbose_start_msg = lambda *a,**kw: None
mod.verbose_end_msg = lambda *a,**kw: None
with tempfile.TemporaryDirectory() as td:
    from contextlib import chdir
    with chdir(td):
        paths = []
        rows = [(11, 'R','x','Region A','A'),(20011, 'L','x','Region A','A'),
                (22,'R','y','Region B','B'),(20022,'L','y','Region B','B')]
        for n, group in enumerate(['Control','Control','Drug','Drug']):
            df = pd.DataFrame(rows,columns=['Region_ID','Side','ID_Path','Region','Abbr'])
            df[f'{group}_sample{n:02d}'] = [n+2.,n+3.,n+4.,n+5.]
            paths.append(Path(f'{group}_{n}.csv'))
            df.iloc[::-1].to_csv(paths[-1],index=False)
        atlas = Path('atlas.csv')
        pd.DataFrame({'Region_ID':[11,22],'R':[255,55],'G':[80,70],
                      'B':[55,44],'General_Region':['A','B']}).to_csv(atlas,index=False)
        args=SimpleNamespace(
            groups=['Control','Drug'],side='both',input='*.csv',ctrl_group='Control',
            alternate='two-sided',ylabel='Mean raw intensity',divide=None,csv_path=str(atlas),
            bar_color='ABA',symbol_color='light:white',output='output',extension='pdf',
            exclude_hemi=['sample00:R'],skip_plots=True,verbose=False,test='auto',pool_fallback='auto')
        mod.parse_args=lambda:args
        mod.match_files=lambda *a,**kw: paths
        mod.main()
        pooled = pd.read_csv('regional_values_pooled.csv').set_index('Region_ID')
        assert pooled.at[11,'Control_sample00'] == 3.0  # RH excluded
        assert pooled.at[22,'Control_sample00'] == 5.0
        assert Path('output_pooled/__significance_summary_pooled.csv').exists()
        assert Path('output_L/__significance_summary_L.csv').exists()
        print('End-to-end regional aggregation and summary checks passed')

# Regression: normalization is applied only after pooled density recomputation.
with tempfile.TemporaryDirectory() as td:
    from contextlib import chdir
    with chdir(td):
        columns = ['Region_ID','Side','ID_Path','Region','Abbr']
        meta_rows = [(11,'R','x','Region A','A'),(20011,'L','x','Region A','A')]
        paths=[]
        for n, name in enumerate(['Control','Control','Drug','Drug']):
            frame=pd.DataFrame(meta_rows, columns=columns)
            frame[f'{name}_sample{n:02d}'] = [1000+n,2000+n]
            frame[f'{name}_sample{n:02d}_numerator'] = [1,3]
            frame[f'{name}_sample{n:02d}_denominator'] = [1,3]
            p=Path(f'{name}_{n}__regional_label_densities.csv')
            frame.to_csv(p,index=False)
            paths.append(p)
        atlas=Path('atlas.csv')
        pd.DataFrame({'Region_ID':[11], 'R':[120], 'G':[75], 'B':[23],
                      'General_Region':['A']}).to_csv(atlas,index=False)
        args=SimpleNamespace(groups=['Control','Drug'],side='both',input='*.csv',ctrl_group=None,
                             alternate='two-sided',ylabel='label_density',divide=10,
                             csv_path=str(atlas),bar_color='ABA',symbol_color='light:white',
                             output='output',extension='pdf',exclude_hemi=[],skip_plots=True,
                             verbose=False,test='auto',pool_fallback='auto')
        mod.parse_args=lambda:args
        mod.match_files=lambda *a,**kw:paths
        mod.main()
        pooled=pd.read_csv('regional_values_pooled_div10.csv').set_index('Region_ID')
        # 100% label density / 10 is 10; not 100 (forgot scaling), nor 1 (double scaling).
        assert np.isclose(pooled.at[11, 'Control_sample00'], 10.0)
        print('Post-pooling scale regression passed')

# Count/volume fallback: sum values; retain mean as the default for intensity.
count_df=pd.DataFrame({'Region_ID':[11,20011], 'Side':['R','L'], 'ID_Path':['x','x'],
                      'Region':['A','A'],'Abbr':['A','A'],'Control_sample01':[7.,13.]})
cols={'Control':['Control_sample01']}
assert mod.pool_region_hemispheres(count_df,cols,{},False, fallback='sum').at[0,'Control_sample01'] == 20.
assert mod.pool_region_hemispheres(count_df,cols,{},False, fallback='mean').at[0,'Control_sample01'] == 10.
assert mod._sample_from_col('Control_sample01_support') == 'sample01'
print('Count pooling and support-column sample parsing passed')
