import argparse
import sys,types,os,tempfile
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

# Minimal stand-ins for UNRAVEL's CLI/logging modules; real project supplies them.
helpmod=types.ModuleType('unravel.core.help_formatter')
class RichArgumentParser(argparse.ArgumentParser):
    def __init__(self, *a, docstring=None, **kw):
        super().__init__(*a, **kw)
helpmod.RichArgumentParser=RichArgumentParser
helpmod.SuppressMetavar=argparse.HelpFormatter
helpmod.SM='store'
sys.modules['unravel.core.help_formatter']=helpmod
con=types.ModuleType('unravel.core.config')
con.Configuration=type('Configuration',(),{'verbose':False})
sys.modules['unravel.core.config']=con
util=types.ModuleType('unravel.core.utils')
util.log_command=lambda fn:fn
util.verbose_start_msg=lambda:None
util.verbose_end_msg=lambda:None
sys.modules['unravel.core.utils']=util

from unravel.region_stats import mean_intensity_summary as rsummary
from unravel.cluster_stats import mean_intensity_summary as csummary

with tempfile.TemporaryDirectory() as td:
    d=Path(td)
    (d/'CCF.csv').write_text('Region_ID,Region,Abbr\n100000001,Primary region,R1\n100000002,Secondary region,R2\n')
    for group,shift in [('C',0),('T',1.2)]:
        for sample in range(4):
            df=pd.DataFrame({'Region_Intensity':[100000001,100000002],
                             'Mean_IF_Intensity':[shift+sample*.2, 2+shift*.25+sample*.1]})
            df.to_csv(d/f'{group}_sample{sample}.csv',index=False)
    old=os.getcwd(); os.chdir(d)
    sys.argv=['rmis','--order','C','T','--labels','Control','Treatment','-mn','z',
              '-l',str(d/'CCF.csv'),'-t','ttest','--heatmap','-q','0.05']
    try: rsummary.main()
    finally: os.chdir(old)
    out=d/'regional_mean_z_summary'
    assert (out/'regional_mean_z_summary_ttest.csv').exists()
    assert (out/'regional_mean_z_descriptive.csv').exists()
    assert (out/'regional_mean_z_heatmap.pdf').exists()
    res=pd.read_csv(out/'regional_mean_z_summary_ttest.csv')
    assert list(res.region_ID)==[100000001,100000002]
    assert 'p-fdr' in res and np.isfinite(res['p-fdr']).all()
    assert 'mean_group1' in res

with tempfile.TemporaryDirectory() as td:
    d=Path(td)
    for group,shift in [('C',0),('T',1.2)]:
        for sample in range(4):
            pd.DataFrame({'cluster_ID':[1,2],'n_voxels':[20,30],
                          'mean_intensity':[shift+sample*.1, 2+shift*.6+sample*.2]}).to_csv(
                              d/f'{group}_sample{sample}.csv',index=False)
    old=os.getcwd(); os.chdir(d)
    sys.argv=['cmis','--order','C','T','--labels','Control','Treatment','-mn','z',
              '-t','ttest','--heatmap','-q','0.05']
    try: csummary.main()
    finally: os.chdir(old)
    out=d/'cluster_mean_z_summary'
    assert (out/'cluster_mean_z_summary_ttest.csv').exists()
    assert (out/'cluster_mean_z_summary_descriptive.csv').exists()
    assert (out/'cluster_mean_z_summary_heatmap.pdf').exists()
    res=pd.read_csv(out/'cluster_mean_z_summary_ttest.csv')
    assert 'p-adj' in res and 'p-fdr' in res and len(res)==2
print('PASS regional legacy CSV + FDR/heatmap; cluster CSV + summary/heatmap')
