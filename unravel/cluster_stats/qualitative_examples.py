#!/usr/bin/env python3
""" Use ``cstats_qualitative_examples`` (``cqe``) from UNRAVEL to
export full-resolution native-space cluster crops for qualitative inspection.

Each crop contains aligned intensity images,
cluster labels, optional segmentation and atlas labels, and a JSON manifest.
No normalization, intensity masking, or resampling of the measured images.

Prefer a single-hemisphere atlas-space cluster map (same side for all animals)
for bilateral studies: a bilateral bounding box may span most of the brain.
Use --summary to select animals nearest their group median on a saved metric;
otherwise process every requested cluster in every supplied sample directory.
"""
import argparse
import json
import math
import re
import shlex
from pathlib import Path

import numpy as np
import pandas as pd


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('-m', '--cluster-map', required=True, type=Path, help='Atlas-space cluster index; preferably unilateral')
    p.add_argument('-c', '--clusters', required=True, type=int, nargs='+', help='Cluster IDs to crop')
    p.add_argument('-d', '--dirs', required=True, nargs='+', type=Path, help='Explicit sample directories (e.g. samples/F-control/sample??)')
    p.add_argument('-i', '--intensity', nargs='+', required=True, help='Sample-relative tag=path inputs, e.g. raw=561 rb20=561_rb20')
    p.add_argument('-s', '--seg', help='Optional native segmentation path or glob, relative to sample')
    p.add_argument('-a', '--atlas', help='Optional existing full-resolution native atlas path/glob, relative to sample')
    p.add_argument('--lut', type=Path, help='Optional niv atlas LUT CSV (used in printed launch command)')
    p.add_argument('-n', '--native-index', help='Optional sample-relative native cluster index path; otherwise discover cq cache in matching cluster folder')
    p.add_argument('--trust-native-index', action='store_true', help='Permit explicit cached indices without a matching source/output manifest; caller verifies alignment and provenance')
    p.add_argument('-pad', '--padding', type=float, default=25, help='Padding on EACH side, as percent of bounding-box length per axis (default 25)')
    p.add_argument('--min-pad-um', type=float, default=0, help='Optional minimum physical padding on each side in microns')
    p.add_argument('--outline-axis', nargs='+', choices=['x','y','z'], default=['z'], help='Export per-slice cluster outlines along these native voxel axes (default z)')
    p.add_argument('-o', '--output', type=Path, default=Path('qualitative_examples'), help='Output root; map-specific subfolder is added')
    p.add_argument('--summary', type=Path, help='css directory or individual_data.csv; select representative animals per cluster/group')
    p.add_argument('-g', '--groups', nargs='+', help='Groups to select when using --summary')
    p.add_argument('--rank-metric', default='label_density', help='Metric for median-based selection (default label_density)')
    p.add_argument('--representatives', type=int, default=1, help='Number of animals nearest each group median (default 1)')
    p.add_argument('--exclude-samples', nargs='+', default=[], help='Exclude samples from display candidate selection (not from median calculation)')
    p.add_argument('--select-only', action='store_true', help='Print and save representative selection without opening images')
    p.add_argument('-md', '--metadata', default='parameters/metadata.txt')
    p.add_argument('-ro', '--reg-outputs', default='reg_outputs')
    p.add_argument('-fri', '--fixed-reg-in', default='autofl_50um_masked_fixed_reg_input.nii.gz')
    p.add_argument('-r', '--reg-res', type=int, default=50)
    p.add_argument('--reg-pad', type=float, help='Registration padding fraction (NOT crop padding); defaults to UNRAVEL metadata')
    p.add_argument('-inp', '--interpol', choices=['nearestNeighbor', 'multiLabel', 'genericLabel'], default='nearestNeighbor')
    p.add_argument('-mi', '--miracl', action='store_true')
    p.add_argument('-j', '--jobs', type=int, default=4, help='TIFF crop read workers; samples processed sequentially')
    p.add_argument('--channel', type=int, default=0)
    p.add_argument('-f', '--force', action='store_true', help='Replace existing crop outputs; never modifies cq caches')
    return p.parse_args()


def family_name(path):
    name = Path(path).name.removesuffix('.nii.gz').removesuffix('.nii')
    return re.sub(r'_(?:bilateral|LH|RH)$', '', name)


def select_samples(samples, ids, summary=None, groups=None, metric='label_density', n=1, exclude=(), moving=None):
    """Median calculated from all finite original observations, not only display candidates."""
    if summary is None:
        return pd.DataFrame([dict(cluster_ID=cid, condition=p.parent.name, sample=p.name)
                             for p in samples.values() if p.name not in exclude for cid in ids])
    csv = summary / 'individual_data.csv' if summary.is_dir() else summary
    df = pd.read_csv(csv)
    required = {'metric','cluster_ID','sample','condition','value'}
    if not required <= set(df):
        raise ValueError(f'{csv} lacks required columns {required-set(df)}')
    manifest_path = csv.parent / 'summary_manifest.json'
    if manifest_path.is_file() and moving is not None:
        manifest = json.loads(manifest_path.read_text())
        names = {family_name(stamp[0]) for stamp in manifest.get('cluster_maps', [])}
        if names and family_name(moving) not in names:
            raise ValueError('Summary and crop map filenames identify different cluster families.')
    df = df.loc[(df.metric == metric) & df.cluster_ID.isin(ids)].copy()
    if df.duplicated(['sample','cluster_ID']).any():
        raise ValueError('Duplicate animal/cluster measurements for selection metric.')
    df['value'] = pd.to_numeric(df.value, errors='raise')
    if not groups:
        groups = list(df.condition.unique())
    rows = []
    for cid in ids:
        for group in groups:
            subset = df.loc[(df.cluster_ID == cid) & (df.condition == group) & np.isfinite(df.value)].copy()
            if subset.empty:
                raise ValueError(f'No finite {metric} values for {group}, cluster {cid}.')
            median = float(subset.value.median())
            subset['group_median'] = median
            subset['distance_to_median'] = (subset.value-median).abs()
            subset = subset.loc[subset['sample'].isin(samples) & ~subset['sample'].isin(exclude)]
            if len(subset) < n:
                raise ValueError(f'Only {len(subset)} eligible animals for {group}, cluster {cid}; requested {n}.')
            chosen = subset.sort_values(['distance_to_median','sample']).head(n)
            for rank, (_, row) in enumerate(chosen.iterrows(), 1):
                rows.append(dict(cluster_ID=cid,condition=group,sample=row['sample'],metric=metric,
                                 value=row.value,group_median=median,distance_to_median=row.distance_to_median,rank=rank))
    return pd.DataFrame(rows)


def find_boxes(labels, ids, slab=8):
    """Scan native index in Z slabs; avoid a whole-brain Boolean mask per cluster."""
    from scipy.ndimage import find_objects
    ids = sorted(set(ids))
    shape = tuple(labels.shape)
    boxes = {cid: None for cid in ids}
    # Map selected labels to compact positive IDs in each slab (not full volume).
    lookup = np.array(ids, dtype=np.int64)
    for z in range(0, shape[2], slab):
        data = np.asarray(labels[:, :, z:min(z+slab,shape[2])])
        if not np.issubdtype(data.dtype, np.integer):
            if not np.isfinite(data).all() or np.any(data != np.floor(data)):
                raise ValueError('Native cluster index contains noninteger/nonfinite labels.')
        if np.any(data < 0):
            raise ValueError('Negative cluster labels.')
        if not np.any(data):
            continue
        # find_objects is efficient for ordinary compact cluster indices; map sparse/large IDs.
        max_label = int(data.max())
        if max_label <= 100000:
            objects = find_objects(data.astype(np.int32,copy=False), max_label=max_label)
            local = [objects[cid-1] if cid <= max_label else None for cid in ids]
        else:
            local = []
            for cid in lookup:
                mask = data == cid
                local.append(find_objects(mask.astype(np.uint8),max_label=1)[0])
        for cid, obj in zip(ids, local):
            if obj is None:
                continue
            lo = np.array([obj[0].start,obj[1].start,obj[2].start+z])
            hi = np.array([obj[0].stop,obj[1].stop,obj[2].stop+z])
            old = boxes[cid]
            boxes[cid] = (lo,hi) if old is None else (np.minimum(old[0],lo),np.maximum(old[1],hi))
    return boxes


def padded_bounds(box, shape, spacing, pct, min_um=0):
    lo, hi = (np.asarray(x,dtype=int) for x in box)
    pad = np.maximum(np.ceil((hi-lo)*pct/100), np.ceil(min_um/np.asarray(spacing))).astype(int)
    return tuple(slice(int(a),int(b)) for a,b in zip(np.maximum(lo-pad,0), np.minimum(hi+pad,shape)))


def slice_outline(target, axis):
    """One-voxel inner perimeter in each slice, not a 3D surface shell."""
    from scipy.ndimage import binary_erosion
    structure = np.zeros((3,3,3),dtype=bool)
    index = 'xyz'.index(axis)
    structure[1,1,1] = True
    for i in range(3):
        if i != index:
            for offset in (0,2):
                coord = [1,1,1]; coord[i]=offset
                structure[tuple(coord)] = True
    mask = target != 0
    return np.where(mask & ~binary_erosion(mask,structure=structure,border_value=0),target,0).astype(target.dtype,copy=False)


def local_affine(bounds, spacing_um):
    """Physical spacing and crop offset in native array coordinates, NOT anatomical orientation."""
    mm = np.asarray(spacing_um,dtype=float)/1000
    affine = np.diag([*mm,1.])
    affine[:3,3] = np.array([s.start for s in bounds])*mm
    return affine


def save_nii(path, arr, affine):
    import nibabel as nib
    arr = np.asarray(arr)
    if arr.dtype == np.bool_:
        arr = arr.astype(np.uint8)
    # Explicit dtype avoids NIfTI int64 constructor restrictions and preserves data values.
    nii = nib.Nifti1Image(arr, affine, dtype=arr.dtype)
    nii.header.set_xyzt_units('mm')
    nii.set_sform(affine,code=2)
    nii.set_qform(affine,code=0)
    nib.save(nii,str(path))


def open_index(path):
    import nibabel as nib
    if str(path).endswith('.zarr'):
        import zarr
        arr = zarr.open(str(path), mode='r')
        if not hasattr(arr,'shape'):
            raise ValueError(f'{path} is a Zarr group, expected array.')
        return arr
    return nib.load(str(path),keep_file_open=True).dataobj


def native_index(sample, moving, args, shape, metadata):
    from unravel.cluster_stats.quantification import cluster_dir_name, file_stamp, read_manifest
    from unravel.warp.to_native import to_native
    from unravel.core.utils import get_pad_percent
    cache_dir = sample/'clusters'/cluster_dir_name(moving)
    candidates = ([sample/args.native_index] if args.native_index else
                  [cache_dir/'native_cluster_index.nii.gz',cache_dir/'native_cluster_index.zarr'])
    reg = sample/args.reg_outputs
    fixed = reg/args.fixed_reg_in
    if not fixed.is_file():
        fixed = reg/'autofl_50um_fixed_reg_input.nii.gz'
    pad = get_pad_percent(reg,args.reg_pad)
    for path in candidates:
        if not path.exists():
            continue
        rec = read_manifest(Path(str(path)+'.manifest.json'))
        inputs = rec.get('inputs',{})
        # Match map, metadata, cache bytes metadata, and registration file fingerprints.
        matches = bool(rec and inputs.get('moving') == file_stamp(moving)
                       and inputs.get('metadata') == file_stamp(metadata)
                       and rec.get('output') == file_stamp(path)
                       and inputs.get('fixed') == str(fixed.resolve())
                       and inputs.get('pad') == pad and inputs.get('res') == args.reg_res
                       and inputs.get('miracl') == args.miracl
                       and inputs.get('interpol') == args.interpol)
        if matches:
            try:
                reg_files = sorted(p for p in reg.rglob('*') if p.is_file() and 'warp_outputs' not in p.relative_to(reg).parts)
                matches = inputs.get('registration') == [file_stamp(p) for p in reg_files]
            except OSError:
                matches = False
        if matches:
            print(f'  Reusing verified native index: {path}')
            return open_index(path), str(path), 'cached'
        if args.trust_native_index and args.native_index:
            print(f'  WARNING: using explicitly trusted index without verified provenance: {path}')
            return open_index(path),str(path),'explicit_unverified'
        print(f'  Ignoring unverified/stale cache: {path}')
    if not fixed.is_file():
        raise FileNotFoundError(fixed)
    print(f'  Warping {moving.name} to full-resolution native grid (in memory; no cache overwritten).')
    labels = to_native(sample_path=sample, reg_outputs=args.reg_outputs, fixed_reg_in=fixed,
                       moving_img_path=str(moving), metadata_rel_path=metadata,
                       reg_res=args.reg_res, miracl=args.miracl, zoom_order=0,
                       interpol=args.interpol, output=None,
                       pad_percent=pad,fresh_warp=True,compact_labels=True)
    return labels, None, 'fresh_warp'


def main():
    args = parse_args()
    ids = sorted(set(args.clusters))
    if min(ids)<=0 or args.jobs<1 or args.representatives<1 or not all(math.isfinite(v) and v>=0 for v in [args.padding,args.min_pad_um]):
        raise ValueError('Cluster IDs, jobs and representatives must be positive; padding must be finite/nonnegative.')
    if args.groups and not args.summary:
        raise ValueError('-g requires --summary; without it supply explicit sample directories.')
    samples = {}
    for p in args.dirs:
        p = p.resolve(strict=True)
        if not p.is_dir() or not re.fullmatch(r'sample\d+',p.name):
            raise ValueError(f'Pass explicit sample directories, not condition directories: {p}')
        if p.name in samples and samples[p.name]!=p:
            raise ValueError(f'Duplicate sample name: {p.name}')
        samples[p.name] = p
    if len(samples)>1 and args.native_index and Path(args.native_index).is_absolute():
        raise ValueError('Use a sample-relative -n for multiple animals.')
    moving = args.cluster_map.resolve(strict=True)
    if '_bilateral' in moving.name:
        print('WARNING: bilateral masks may produce very large crops. Prefer the same unilateral map for all animals.')
    root = args.output.resolve()/moving.name.removesuffix('.nii.gz').removesuffix('.nii')
    root.mkdir(parents=True,exist_ok=True)
    selection = select_samples(samples,ids,args.summary,args.groups,args.rank_metric,args.representatives,args.exclude_samples,moving)
    if selection.empty:
        raise ValueError('No selected examples.')
    print(selection.to_string(index=False))
    selection.to_csv(root/'selection.csv',index=False)
    if args.select_only:
        return
    import nibabel as nib
    from unravel.cluster_stats.quantification import unique_input, parse_intensities, load_crop
    from unravel.core.img_io import load_image_metadata_from_txt
    atlas_labels = np.asanyarray(nib.load(str(moving)).dataobj)
    if atlas_labels.ndim!=3 or not np.isfinite(atlas_labels).all() or np.any(atlas_labels<0) or np.any(atlas_labels!=np.floor(atlas_labels)):
        raise ValueError('Invalid atlas-space cluster index.')
    absent = set(ids)-set(np.unique(atlas_labels))
    del atlas_labels
    if absent:
        raise ValueError(f'IDs absent from atlas-space cluster map: {sorted(absent)}')
    intensities = parse_intensities(args.intensity)
    if '' in intensities:
        intensities['intensity'] = intensities.pop('')
    if set(intensities)&{'cluster','atlas','segmentation','cluster_outline_x','cluster_outline_y','cluster_outline_z'}:
        raise ValueError('Intensity tags cluster, atlas and segmentation are reserved.')
    failures=[]
    for sample_name, chosen in selection.groupby('sample',sort=False):
        sample = samples[sample_name]
        print(f'\n{sample}')
        paths = {tag:unique_input(sample,pattern) for tag,pattern in intensities.items()}
        if args.seg:
            paths['segmentation']=unique_input(sample,args.seg)
        if args.atlas:
            paths['atlas']=unique_input(sample,args.atlas)
        metadata=unique_input(sample,args.metadata)
        xy,z,*dims = load_image_metadata_from_txt(metadata)
        shape=tuple(map(int,dims)); spacing=(float(xy),float(xy),float(z))
        if len(shape)!=3 or min(shape)<=0 or not all(math.isfinite(v) and v>0 for v in spacing):
            raise ValueError(f'Invalid tissue metadata: {metadata}')
        labels, cache, mode = native_index(sample,moving,args,shape,metadata)
        if tuple(labels.shape)!=shape:
            raise ValueError(f'Native index grid {labels.shape} != metadata {shape}')
        boxes = find_boxes(labels,chosen.cluster_ID.tolist())
        for row in chosen.to_dict('records'):
            cid=int(row['cluster_ID']); group=str(row['condition'])
            if not re.fullmatch(r'[A-Za-z0-9_.-]+',group) or group in ('.','..'):
                raise ValueError(f'Unsafe condition name: {group}')
            if boxes[cid] is None:
                print(f'  WARNING: cluster {cid} absent after warping; no crop written.')
                failures.append(dict(sample=sample_name,cluster_ID=cid,status='missing_native_cluster'))
                continue
            bounds=padded_bounds(boxes[cid],shape,spacing,args.padding,args.min_pad_um)
            crop_shape=tuple(b.stop-b.start for b in bounds)
            dest=root/f'cluster_{cid:03d}'/group/sample_name
            dest.mkdir(parents=True,exist_ok=True)
            manifest_path=dest/'crop_manifest.json'
            outline_tags=[f'cluster_outline_{axis}' for axis in dict.fromkeys(args.outline_axis)]
            outputs=['cluster',*outline_tags,*paths]
            if not args.force and (manifest_path.exists() or any((dest/f'{tag}.nii.gz').exists() for tag in outputs)):
                raise FileExistsError(f'{dest}: crop already exists; use -f to replace or a new -o.')
            # Remove stale manifest first: a partial rerun must not appear complete.
            manifest_path.unlink(missing_ok=True)
            affine=local_affine(bounds,spacing)
            arr=np.asarray(labels[bounds]); dtype=np.min_scalar_type(cid)
            target=np.where(arr==cid,cid,0).astype(dtype)
            save_nii(dest/'cluster.nii.gz',target,affine)
            count=int(np.count_nonzero(target))
            for tag in outline_tags:
                save_nii(dest/f'{tag}.nii.gz',slice_outline(target,tag[-1]),affine)
            del target,arr
            for tag,path in paths.items():
                # Match cq's TIFF orientation and loading convention; Zarr can be sliced directly.
                if str(path).endswith('.zarr'):
                    data=open_index(path)
                    if tuple(data.shape)!=shape:
                        raise ValueError(f'{path}: grid {data.shape} != {shape}')
                    crop=np.asarray(data[bounds]); del data
                else:
                    crop=load_crop(path,shape,bounds,channel=args.channel if tag in intensities else 0,jobs=args.jobs)
                if tuple(crop.shape)!=crop_shape:
                    raise ValueError(f'{path}: incorrect crop shape {crop.shape}')
                if tag in ('atlas','segmentation') and (not np.isfinite(crop).all() or np.any(crop<0) or np.any(crop!=np.floor(crop))):
                    raise ValueError(f'{path}: invalid labels')
                save_nii(dest/f'{tag}.nii.gz',crop,affine)
                del crop
            # Remove only known previous optional outputs, never user-created files.
            if args.force:
                for tag in ('atlas','segmentation','cluster_outline_x','cluster_outline_y','cluster_outline_z'):
                    if tag not in outputs:
                        (dest/f'{tag}.nii.gz').unlink(missing_ok=True)
            manifest=dict(sample=str(sample),selection=row,cluster_map=str(moving),native_index=cache,
                          native_index_mode=mode,metadata=str(metadata),sources={t:str(p) for t,p in paths.items()},
                          native_shape_xyz=shape,voxel_size_um_xyz=spacing,
                          bounds_xyz_half_open=[[b.start,b.stop] for b in bounds],
                          tight_bounds_xyz_half_open=[[int(a),int(b)] for a,b in zip(*boxes[cid])],
                          crop_shape_xyz=crop_shape,padding_percent_each_side=args.padding,min_padding_um=args.min_pad_um,
                          cluster_voxels=count,affine_mm_native_array=affine.tolist(),
                          orientation_note='Native array coordinates only; anatomical world orientation not asserted.',
                          alignment_note='Same native array grid as cq; verify alignment visually; no intensity resampling.',
                          output_layers=[f'{tag}.nii.gz' for tag in outputs])
            manifest_path.write_text(json.dumps(manifest,indent=2,default=str)+'\n')
            cmd=['niv',*(str(dest/f'{tag}.nii.gz') for tag in intensities),str(dest/f'{outline_tags[0]}.nii.gz')]
            if args.seg: cmd.append(str(dest/'segmentation.nii.gz'))
            if args.atlas:
                cmd.extend(['-a',str(dest/'atlas.nii.gz')])
                if args.lut: cmd.extend(['--lut',str(args.lut.resolve())])
            print(f'  Cluster {cid}: {crop_shape}, {count:,} cluster voxels -> {dest}')
            print('  '+shlex.join(cmd))
        del labels
    if failures:
        pd.DataFrame(failures).to_csv(root/'missing_clusters.csv',index=False)
        raise SystemExit(f'{len(failures)} selected crops missing; see {root}/missing_clusters.csv')
    (root/'missing_clusters.csv').unlink(missing_ok=True)
    print(f'\nFinished: {root}')


if __name__=='__main__':
    main()
