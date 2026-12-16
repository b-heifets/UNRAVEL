"""Regression tests for sample-specific native-space hemisphere selection."""
import json
from types import SimpleNamespace

import nibabel as nib
import numpy as np
import pandas as pd
import pytest

from unravel.cluster_stats import descriptive as desc
from unravel.cluster_stats.quantification import cluster_dir_name, file_stamp


@pytest.fixture
def inputs(tmp_path, monkeypatch):
    rh = np.zeros((2, 2, 4), dtype=np.int16)
    rh[0, 0, 0] = 1
    rh[1, 0, 1] = 3
    lh = np.flip(rh, axis=2).copy()
    maps = {}
    for side, labels in [('LH', lh), ('RH', rh), ('bilateral', lh + rh)]:
        path = tmp_path / f'roi_rev_cluster_index_{side}.nii.gz'
        nib.save(nib.Nifti1Image(labels, np.eye(4)), str(path))
        maps[side] = path
    samples = {}
    for animal, group, side, val in [('sample08','Control','bilateral',10),
                                    ('sample29','Control','LH',20),
                                    ('sample06','SD','bilateral',30),
                                    ('sample18','SD','bilateral',40)]:
        sample = tmp_path / 'samples' / group / animal
        samples[animal] = sample
        folder = sample / 'clusters' / cluster_dir_name(maps[side])
        folder.mkdir(parents=True)
        f = folder / 'label_density_data.csv'
        volume = 1 if side == 'LH' else 2
        pd.DataFrame([dict(sample=animal, cluster_ID=cid, metric='label_density',
                           value=val, value_type='density', support=volume*val/100,
                           support_type='label_volume', aggregation_method='recompute_from_support_and_volume',
                           cluster_volume=volume, intensity_tag='') for cid in (1,3)]).to_csv(f,index=False)
        manifest = {str(f.resolve()): {'inputs': {'warp_inputs': {'moving': file_stamp(maps[side])}},
                                     'output': file_stamp(f)}}
        (folder/'quantification_manifest.json').write_text(json.dumps(manifest))
    key=tmp_path/'sample_key.csv'
    pd.DataFrame({'dir_name':list(samples), 'condition':['Control','Control','SD','SD']}).to_csv(key,index=False)
    monkeypatch.setattr(desc,'get_samples',lambda *args: list(samples.values()))
    args=SimpleNamespace(cluster_maps=[str(maps['bilateral'])], sample_key=str(key),
                         metric=['label_density'], mean_intensity_dir=None, mean_intensity_map=None,
                         mean_intensity_tag=None, higher_group=None, cluster_val_dirs=None,
                         vstats_path=None, groups=['Control','SD'], condition_prefixes=None,
                         dirs=None, verbose=False, descriptive_output=str(tmp_path/'out'),
                         test=None, q=.05, alternate='two-sided', sample_hemisphere=['sample29=LH'])
    return args,maps,samples


def test_select_lh_and_preserve_one_animal(inputs):
    args,maps,_=inputs
    out,ids,selected=desc.run_descriptive(args)
    data=pd.read_csv(out/'individual_data.csv')
    assert len(data)==8 and not data.duplicated(['sample','cluster_ID','metric']).any()
    lh=data[data['sample']=='sample29']
    assert lh.value.eq(20).all() and lh.cluster_volume.eq(1).all() and lh.support.eq(.2).all()
    assert lh.native_hemisphere.eq('LH').all()
    assert data[data['sample']!='sample29'].native_hemisphere.eq('bilateral').all()
    assert json.loads(lh.native_cluster_maps.iloc[0])==[str(maps['LH'])]
    stats=pd.read_csv(out/'group_summary.csv')
    assert stats[stats.condition=='Control'].n.eq(2).all()
    assert stats[stats.condition=='Control']['mean'].eq(15).all()
    manifest=json.loads((out/'summary_manifest.json').read_text())
    assert manifest['sample_hemispheres']=={'sample29':'LH'}
    assert manifest['sample_hemisphere_maps']['sample29']==file_stamp(maps['LH'])
    assert selected==[maps['bilateral']] and list(ids)==[1,3]


def test_no_override_leaves_existing_behavior(inputs):
    args,_,_=inputs
    args.sample_hemisphere=[]
    out,_,_=desc.run_descriptive(args)
    data=pd.read_csv(out/'individual_data.csv')
    assert data[data['sample']=='sample29'].status.eq('missing_input').all()
    assert data[data['sample']=='sample29'].value.isna().all()


@pytest.mark.parametrize('specs', [['sample99=LH'],['sample29=XX'],['sample29=LH','sample29=RH']])
def test_reject_invalid_overrides(inputs,specs):
    args,_,_=inputs
    args.sample_hemisphere=specs
    with pytest.raises(ValueError):
        desc.run_descriptive(args)


def test_missing_override_csv(inputs):
    args,maps,samples=inputs
    (samples['sample29']/'clusters'/cluster_dir_name(maps['LH'])/'label_density_data.csv').unlink()
    with pytest.raises(FileNotFoundError, match='Hemisphere override requires cq output'):
        desc.run_descriptive(args)


def test_map_mismatch(inputs):
    args,maps,_=inputs
    img=nib.load(str(maps['LH']))
    data=np.asanyarray(img.dataobj).copy()
    data[0,0,3]=0
    data[0,1,3]=1
    nib.save(nib.Nifti1Image(data,img.affine),str(maps['LH']))
    with pytest.raises(ValueError,match='reconstruct'):
        desc.run_descriptive(args)


def test_stale_override_csv(inputs):
    args,maps,samples=inputs
    p=samples['sample29']/'clusters'/cluster_dir_name(maps['LH'])/'label_density_data.csv'
    p.write_text(p.read_text()+'\n')
    with pytest.raises(ValueError,match='Stale or changed'):
        desc.run_descriptive(args)


def test_missing_override_manifest(inputs):
    args,maps,samples=inputs
    (samples['sample29']/'clusters'/cluster_dir_name(maps['LH'])/'quantification_manifest.json').unlink()
    with pytest.raises(ValueError,match='requires matching cq provenance'):
        desc.run_descriptive(args)
