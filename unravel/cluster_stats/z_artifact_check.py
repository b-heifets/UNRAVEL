#!/usr/bin/env python3

r"""
Use ``cstats_z_artifact_check`` or ``zc`` from UNRAVEL to identify direction discordance between
within-brain z-score and raw IF group effects, and optionally refine clusters.

Provide four group-average NIfTI images in the same atlas space. For the usual
cluster-refinement workflow, only ``-cl`` is needed to define the analysis
domain: the script binarizes the union of the supplied cluster-index maps.
Cluster maps must already be thresholded: either exploratory uncorrected maps
or maps corrected across the ORIGINAL analysis mask (e.g., FDR or FWE).
No p-values are computed and filtering does not change their inferential status.

For batches of pairwise comparisons, use ``cstats_z_artifact_check_batch``
(``zcb``). It automatically resolves group-average images and thresholds from
cluster-map paths, saves whole-cluster maps by default, and produces a combined
terminal table and CSV. Use --summary-only to summarize existing zc outputs.

Optional ``-mas`` expands direction classification and QC to the full analysis
mask, allowing summaries both inside and outside selected clusters. When
both are provided, cluster voxels must be inside the analysis mask.

Outputs in -o directory:
    direction_concordant.nii.gz, direction_discordant.nii.gz,
    direction_uncertain.nii.gz, delta_z.nii.gz, delta_IF.nii.gz,
    analysis_domain.nii.gz, summary.csv

With -cl:
    cluster_union.nii.gz: binary union of all original selected clusters
    <stem>_concordant.nii.gz, <stem>_discordant.nii.gz,
    <stem>_uncertain.nii.gz: original cluster IDs retained
        Binarize these labeled maps if binary cluster-specific masks are needed.
    <stem>_summary.csv: one row per original cluster, including mean-direction
        concordance and percent of voxels with discordant directions
    <stem>_cluster_mean_concordant.nii.gz: WHOLE original clusters for which
        the cluster-wide mean z and IF differences have the same direction
    <stem>_cluster_mean_discordant.nii.gz: whole original clusters whose mean
        differences have opposite directions
    <stem>_cluster_mean_uncertain.nii.gz: whole original clusters with near-zero
        mean differences or invalid voxels

With --cluster-mean-only (requires -cl):
    Save only the three whole-cluster maps per input and both CSV summaries.
    Voxel-level metrics are still calculated, but voxel-level NIfTI outputs
    are omitted. Incompatible with connected-component refinement.

Optional connected-component refinement (-cc, requires -cl):
    <stem>_<class>_refined.nii.gz: original IDs, small components removed
    <stem>_<class>_components.nii.gz: unique component IDs (with -relabel)
    <stem>_<class>_components.csv: component-to-cluster correspondence
    <stem>_<class>_refinement_summary.csv: retained-volume/fragmentation QC

Notes:
    - Concordant = treatment-control differences have the same nonzero sign
      in z-score and raw IF means. This is descriptive, not a statistical
      conjunction test and not evidence that each retained voxel is true.
    - -ifmin and -zmin classify near-zero voxel differences as uncertain; the
      same thresholds are also applied to WHOLE-CLUSTER mean differences.
    - Whole-cluster classification retains/discards complete original ROIs.
      Unlike voxel filtering, it does not remove discordant subregions inside
      a cluster whose mean differences agree. Both outputs are provided to
      allow comparison without extra flags.
    - Group-average IF should be saved as float32, not rounded to integers.
    - Do FDR/FWE over the original analysis mask BEFORE making cluster maps.
      Do not recompute FDR after applying this data-derived direction filter.
    - Refined clusters may be used for descriptive mean z/IF quantification,
      but same-animal selection makes ordinary cluster-mean p-values biased.

Usage:
------
    # Standard cluster refinement (only -cl is needed):
    cstats_z_artifact_check -cz saline_z_avg.nii.gz -tz mdma_z_avg.nii.gz -ci saline_IF_avg.nii.gz -ti mdma_IF_avg.nii.gz -cl z_cluster_index.nii.gz -o artifact_check

    # Batch pairwise comparisons from the z-scored analysis directory:
    zcb -cl '*/glm_stats/*_p0.001/*_rev_cluster_index.nii.gz' -if ../vstats_IF_rb20/avg

    # Summarize existing batch or individual zc results:
    zcb -cl '*/glm_stats/*_p0.001/*_rev_cluster_index.nii.gz' --summary-only

    # The first command ALSO saves whole-cluster mean-concordant maps.
    # Add --cluster-mean-only to omit voxel-wise NIfTI outputs.

    # Optionally discard tiny disconnected concordant pieces:
    cstats_z_artifact_check -cz saline_z_avg.nii.gz -tz mdma_z_avg.nii.gz -ci saline_IF_avg.nii.gz -ti mdma_IF_avg.nii.gz -cl z_cluster_index.nii.gz -minvox 20 -relabel

    # Optional whole-analysis-mask direction summary (besides cluster QC):
    cstats_z_artifact_check -cz saline_z_avg.nii.gz -tz mdma_z_avg.nii.gz -ci saline_IF_avg.nii.gz -ti mdma_IF_avg.nii.gz -cl z_cluster_index.nii.gz -mas hemisphere_mask.nii.gz
"""

import csv
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy import ndimage
from rich import print
from rich.traceback import install

from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM
from unravel.core.img_io import save_as_nii
from unravel.voxel_stats.apply_mask import load_mask
from unravel.core.config import Configuration
from unravel.core.utils import (
    get_stem, log_command, match_files, verbose_start_msg, verbose_end_msg
)


CLASS_NAMES = ('concordant', 'discordant', 'uncertain')
COMPONENT_FIELDS = [
    'original_cluster_id', 'local_component_id', 'component_rank',
    'refined_component_id', 'retained', 'removed_reason',
    'component_voxels', 'component_volume_mm3',
    'pct_original_cluster', 'pct_candidate_class',
    'centroid_x_vox', 'centroid_y_vox', 'centroid_z_vox',
    'centroid_x_mm', 'centroid_y_mm', 'centroid_z_mm',
    'bbox_x_min', 'bbox_x_max', 'bbox_y_min', 'bbox_y_max',
    'bbox_z_min', 'bbox_z_max',
]
REFINEMENT_FIELDS = [
    'original_cluster_id', 'original_voxels', 'candidate_voxels',
    'candidate_pct_original', 'components_total', 'components_retained',
    'components_removed', 'retained_voxels', 'removed_small_voxels',
    'retained_volume_mm3', 'retained_pct_original',
    'retained_pct_candidate', 'largest_candidate_component_voxels',
    'largest_retained_component_voxels', 'fragmented_after_refinement',
    'all_candidates_removed',
]


def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)

    reqs = parser.add_argument_group('Required arguments')
    reqs.add_argument('-cz', '--control_z', required=True, action=SM,
                      help='Control-group mean of within-brain z-scored images.')
    reqs.add_argument('-tz', '--treatment_z', required=True, action=SM,
                      help='Treatment-group mean of within-brain z-scored images.')
    reqs.add_argument('-ci', '--control_IF', required=True, action=SM,
                      help='Control-group mean of raw IF images.')
    reqs.add_argument('-ti', '--treatment_IF', required=True, action=SM,
                      help='Treatment-group mean of raw IF images.')

    opts = parser.add_argument_group('Optional arguments')
    opts.add_argument('-cl', '--clusters', nargs='+', default=None, action=SM,
                      help='Thresholded cluster-index images (required unless -mas); their union defines the default analysis domain.')
    opts.add_argument('-mas', '--masks', nargs='+', default=None, action=SM,
                      help='Optional full analysis-mask path(s), intersected. Enables whole-mask QC; not needed to refine clusters.')
    opts.add_argument('-o', '--output', default='z_artifact_check', action=SM,
                      help='Output directory. Default: z_artifact_check')
    opts.add_argument('-ifmin', '--min_IF_diff', type=float, default=0.0, action=SM,
                      help='Minimum absolute raw IF group difference. Default: 0')
    opts.add_argument('-zmin', '--min_z_diff', type=float, default=0.0, action=SM,
                      help='Minimum absolute within-brain-z group difference. Default: 0')

    opts.add_argument('--cluster-mean-only', action='store_true',
                      help='Save whole-cluster maps and CSVs only; still calculate voxel-level QC.')

    comp = parser.add_argument_group('Optional connected-component refinement')
    comp.add_argument('-cc', '--components', action='store_true', default=False,
                      help='Refine selected classes into 3D connected components.')
    comp.add_argument('-minvox', '--min_component_voxels', type=int, default=1, action=SM,
                      help='Minimum voxels per retained component. Default: 1')
    comp.add_argument('-minmm3', '--min_component_mm3', type=float, default=0.0, action=SM,
                      help='Minimum volume per retained component (mm^3). Default: 0')
    comp.add_argument('-conn', '--connectivity', type=int, choices=[6, 18, 26],
                      default=26, action=SM,
                      help='3D adjacency: 6 faces, 18 edges, 26 corners. Default: 26')
    comp.add_argument('-relabel', '--relabel_components', action='store_true', default=False,
                      help='Save map with unique ID for each retained component.')
    comp.add_argument('-types', '--component_types', nargs='+', choices=CLASS_NAMES,
                      default=['concordant'], action=SM,
                      help='Classes to refine. Default: concordant')

    general = parser.add_argument_group('General arguments')
    general.add_argument('-v', '--verbose', action='store_true', default=False,
                         help='Increase verbosity. Default: False')
    return parser.parse_args()


def load_aligned_img(path, reference=None):
    """Load a 3D NIfTI as float32, confirming identical atlas grid."""
    nii = nib.load(str(path))
    if len(nii.shape) != 3:
        raise ValueError(f'Expected 3D image: {path} has shape {nii.shape}')
    if reference is not None:
        check_grid(nii, reference, path)
    return nii.get_fdata(dtype=np.float32), nii


def check_grid(nii, reference, path):
    """Check dimensions and affine, not just shape."""
    if nii.shape != reference.shape or not np.allclose(
        nii.affine, reference.affine, rtol=1e-5, atol=1e-4
    ):
        raise ValueError(f'Atlas grid differs from reference: {path}')


def load_cluster_labels(path, reference):
    """Load discrete cluster IDs without float32 rounding of large labels."""
    nii = nib.load(str(path))
    if len(nii.shape) != 3:
        raise ValueError(f'Expected 3D cluster-index image: {path}')
    check_grid(nii, reference, path)
    data = np.asanyarray(nii.dataobj)
    if not np.issubdtype(data.dtype, np.number) or not np.all(np.isfinite(data)):
        raise ValueError(f'Cluster-index image must contain finite numeric labels: {path}')
    if not np.all(np.abs(data - np.rint(data)) <= 1e-4):
        raise ValueError(f'Cluster-index image must contain integer labels: {path}')
    if data.min() < np.iinfo(np.int32).min or data.max() > np.iinfo(np.int32).max:
        raise ValueError(f'Cluster IDs exceed int32 range: {path}')
    return np.rint(data).astype(np.int32, copy=False)


def save_img(data, path, reference, dtype):
    """Save a 3D image with the original atlas geometry."""
    save_as_nii(data.astype(dtype, copy=False), path, reference=reference, data_type=dtype)


def describe_roi(roi, valid, concordant, discordant, uncertain,
                 delta_z, delta_if, voxel_volume_mm3):
    """Summarize voxel classifications for an analysis mask or original cluster."""
    n = int(np.count_nonzero(roi))
    n_valid = int(np.count_nonzero(roi & valid))
    n_concordant = int(np.count_nonzero(roi & concordant))
    n_discordant = int(np.count_nonzero(roi & discordant))
    n_uncertain = int(np.count_nonzero(roi & uncertain))
    n_classifiable = n_concordant + n_discordant
    good = roi & valid
    kept = roi & concordant
    z_up_if_up = roi & concordant & (delta_z > 0)
    z_down_if_down = roi & concordant & (delta_z < 0)
    z_up_raw_down = roi & discordant & (delta_z > 0)
    z_down_raw_up = roi & discordant & (delta_z < 0)
    pct = lambda numerator, denom: round(100 * numerator / denom, 2) if denom else 0.0
    return {
        'n_voxels': n,
        'valid_voxels': n_valid,
        'invalid_voxels': n - n_valid,
        'invalid_pct': pct(n - n_valid, n),
        'classifiable_voxels': n_classifiable,
        'concordant_voxels': n_concordant,
        'discordant_voxels': n_discordant,
        'uncertain_voxels': n_uncertain,
        'concordant_pct': pct(n_concordant, n),
        'discordant_pct': pct(n_discordant, n),
        'uncertain_pct': pct(n_uncertain, n),
        'discordant_pct_classifiable': pct(n_discordant, n_classifiable),
        'has_mixed_directions': bool(n_concordant and n_discordant),
        'concordant_up_z_up_IF': int(np.count_nonzero(z_up_if_up)),
        'concordant_down_z_down_IF': int(np.count_nonzero(z_down_if_down)),
        'discordant_up_z_down_IF': int(np.count_nonzero(z_up_raw_down)),
        'discordant_down_z_up_IF': int(np.count_nonzero(z_down_raw_up)),
        'voxel_volume_mm3': voxel_volume_mm3,
        'original_volume_mm3': round(n * voxel_volume_mm3, 4),
        'concordant_volume_mm3': round(n_concordant * voxel_volume_mm3, 4),
        'discordant_volume_mm3': round(n_discordant * voxel_volume_mm3, 4),
        'mean_delta_z_original': float(np.mean(delta_z[good])) if n_valid else float('nan'),
        'mean_delta_IF_original': float(np.mean(delta_if[good])) if n_valid else float('nan'),
        'mean_delta_z_concordant': float(np.mean(delta_z[kept])) if n_concordant else float('nan'),
        'mean_delta_IF_concordant': float(np.mean(delta_if[kept])) if n_concordant else float('nan'),
    }


def classify_cluster_mean(metrics, z_min=0.0, if_min=0.0):
    """Classify the original cluster by group-mean differences over its voxels.

    A whole cluster is only kept when *all* its voxels have finite mean images
    and both signed mean differences exceed the requested minimum magnitudes.
    """
    if metrics['invalid_voxels'] or not metrics['valid_voxels']:
        return 'uncertain'
    dz = metrics['mean_delta_z_original']
    di = metrics['mean_delta_IF_original']
    if not np.isfinite(dz) or not np.isfinite(di):
        return 'uncertain'
    if abs(dz) <= z_min or abs(di) <= if_min:
        return 'uncertain'
    return 'concordant' if np.signbit(dz) == np.signbit(di) else 'discordant'


def save_csv(path, rows, fieldnames=None):
    """Write CSV; permit header-only component CSVs when a class has no voxels."""
    if not rows and fieldnames is None:
        return
    with Path(path).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f'    Saved [default bold]{path}')


def connected_structure(connectivity):
    """Return the 3D neighborhood for 6-, 18-, or 26-neighbor connectivity."""
    return ndimage.generate_binary_structure(3, {6: 1, 18: 2, 26: 3}[connectivity])


def refine_components(labels, selector, affine, voxel_volume_mm3,
                      min_voxels=1, min_mm3=0.0, connectivity=26, relabel=False):
    """Filter connected pieces *within each original cluster ID*.

    Returns original-ID refined map, optional unique-component-ID map, component
    correspondence rows (including rejected pieces), and per-cluster QC rows.
    Components never connect across original cluster boundaries.
    """
    refined = np.zeros(labels.shape, dtype=np.int32)
    relabeled = np.zeros(labels.shape, dtype=np.int32) if relabel else None
    component_rows = []
    cluster_rows = []
    next_component_id = 1
    structure = connected_structure(connectivity)

    for original_id in np.unique(labels):
        if original_id == 0:
            continue
        # Restrict connected-component labeling to this cluster's bounding box.
        parent_coords = np.where(labels == original_id)
        parent_voxels = int(parent_coords[0].size)
        bounds = tuple(slice(int(c.min()), int(c.max()) + 1) for c in parent_coords)
        candidate = (labels[bounds] == original_id) & selector[bounds]
        candidate_voxels = int(candidate.sum())

        cc, n_components = ndimage.label(candidate, structure=structure)
        sizes = np.bincount(cc.ravel(), minlength=n_components + 1)
        # Larger pieces first; component ID order is deterministic on ties.
        ranked = sorted(range(1, n_components + 1), key=lambda k: (-int(sizes[k]), k))
        object_slices = ndimage.find_objects(cc)
        keep_ids = np.zeros(n_components + 1, dtype=bool)
        relabel_ids = np.zeros(n_components + 1, dtype=np.int32) if relabel else None
        n_retained = 0
        n_retained_voxels = 0
        largest_kept = 0

        for rank, local_id in enumerate(ranked, start=1):
            n = int(sizes[local_id])
            volume = n * voxel_volume_mm3
            large_enough_vox = n >= min_voxels
            large_enough_mm3 = volume >= min_mm3
            retained = large_enough_vox and large_enough_mm3
            reason = '' if retained else ('min_voxels+min_mm3' if not large_enough_vox and not large_enough_mm3
                                          else 'min_voxels' if not large_enough_vox else 'min_mm3')

            new_id = None
            if retained:
                keep_ids[local_id] = True
                n_retained += 1
                n_retained_voxels += n
                largest_kept = max(largest_kept, n)
                if relabel:
                    if next_component_id > np.iinfo(np.int32).max:
                        raise ValueError('More than int32 maximum connected components.')
                    new_id = next_component_id
                    relabel_ids[local_id] = new_id
                    next_component_id += 1

            # Compute the bounding box and centroid in voxel and world space.
            local_box = object_slices[local_id - 1]
            within_box = np.where(cc[local_box] == local_id)
            low = np.array([bounds[i].start + local_box[i].start for i in range(3)], dtype=float)
            high = np.array([bounds[i].start + local_box[i].stop - 1 for i in range(3)], dtype=int)
            centroid = low + np.array([float(c.mean()) for c in within_box])
            centroid_world = nib.affines.apply_affine(affine, centroid)
            component_rows.append({
                'original_cluster_id': int(original_id),
                'local_component_id': local_id,
                'component_rank': rank,
                'refined_component_id': new_id if new_id is not None else '',
                'retained': retained,
                'removed_reason': reason,
                'component_voxels': n,
                'component_volume_mm3': round(volume, 6),
                'pct_original_cluster': round(100 * n / parent_voxels, 2),
                'pct_candidate_class': round(100 * n / candidate_voxels, 2) if candidate_voxels else 0.0,
                'centroid_x_vox': round(float(centroid[0]), 3),
                'centroid_y_vox': round(float(centroid[1]), 3),
                'centroid_z_vox': round(float(centroid[2]), 3),
                'centroid_x_mm': round(float(centroid_world[0]), 3),
                'centroid_y_mm': round(float(centroid_world[1]), 3),
                'centroid_z_mm': round(float(centroid_world[2]), 3),
                'bbox_x_min': int(low[0]), 'bbox_x_max': int(high[0]),
                'bbox_y_min': int(low[1]), 'bbox_y_max': int(high[1]),
                'bbox_z_min': int(low[2]), 'bbox_z_max': int(high[2]),
            })

        keep = keep_ids[cc] & (cc != 0)
        # Editing these views updates their parent arrays.
        refined[bounds][keep] = original_id
        if relabel:
            relabeled[bounds][keep] = relabel_ids[cc[keep]]

        cluster_rows.append({
            'original_cluster_id': int(original_id),
            'original_voxels': parent_voxels,
            'candidate_voxels': candidate_voxels,
            'candidate_pct_original': round(100 * candidate_voxels / parent_voxels, 2),
            'components_total': n_components,
            'components_retained': n_retained,
            'components_removed': n_components - n_retained,
            'retained_voxels': n_retained_voxels,
            'removed_small_voxels': candidate_voxels - n_retained_voxels,
            'retained_volume_mm3': round(n_retained_voxels * voxel_volume_mm3, 6),
            'retained_pct_original': round(100 * n_retained_voxels / parent_voxels, 2),
            'retained_pct_candidate': round(100 * n_retained_voxels / candidate_voxels, 2)
            if candidate_voxels else 0.0,
            'largest_candidate_component_voxels': int(sizes[ranked[0]]) if ranked else 0,
            'largest_retained_component_voxels': largest_kept,
            'fragmented_after_refinement': n_retained > 1,
            'all_candidates_removed': candidate_voxels > 0 and n_retained == 0,
        })

    return refined, relabeled, component_rows, cluster_rows


@log_command
def main():
    install()
    args = parse_args()
    Configuration.verbose = args.verbose
    verbose_start_msg()

    if args.min_IF_diff < 0 or args.min_z_diff < 0:
        raise ValueError('Minimum group differences must be >= 0.')
    if args.min_component_voxels < 1 or args.min_component_mm3 < 0:
        raise ValueError('Minimum component size must be >= 1 voxel and >= 0 mm^3.')
    if not args.clusters and not args.masks:
        raise ValueError('Provide -cl (thresholded cluster-index map) or -mas (analysis mask).')

    # Component-specific arguments implicitly enable connected-component analysis.
    do_components = (args.components or args.min_component_voxels > 1 or
                     args.min_component_mm3 > 0 or args.relabel_components or
                     args.connectivity != 26 or args.component_types != ['concordant'])
    if do_components and not args.clusters:
        raise ValueError('Connected-component refinement requires -cl/--clusters.')

    if args.cluster_mean_only and (not args.clusters or do_components):
        raise ValueError('--cluster-mean-only requires -cl and is incompatible with component refinement.')

    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)

    cz, reference = load_aligned_img(args.control_z)
    tz, _ = load_aligned_img(args.treatment_z, reference)
    ci, ci_nii = load_aligned_img(args.control_IF, reference)
    ti, ti_nii = load_aligned_img(args.treatment_IF, reference)

    for label, nii in [('control IF', ci_nii), ('treatment IF', ti_nii)]:
        if np.issubdtype(nii.get_data_dtype(), np.integer):
            print(f'    [yellow]Warning: {label} mean is stored as integer data. '
                  'Save group-average IF as float32 to avoid rounding.[/yellow]')

    # Cluster indices are already thresholded (exploratory or corrected).
    # Their nonzero voxels define the default domain; no -sig is needed.
    cluster_data = []
    cluster_union = np.zeros(reference.shape, dtype=bool)
    if args.clusters:
        cluster_paths = match_files(args.clusters)
        names = [get_stem(path) for path in cluster_paths]
        if len(names) != len(set(names)):
            raise ValueError('Cluster maps have duplicate basenames; outputs would collide.')
        for path, stem in zip(cluster_paths, names):
            labels = load_cluster_labels(path, reference)
            cluster_union |= labels != 0
            cluster_data.append((path, stem, labels))
        if not np.any(cluster_union):
            raise ValueError('All supplied cluster-index images are empty.')

    if args.masks:
        masks = []
        for path in match_files(args.masks):
            mask_data, _ = load_aligned_img(path, reference)
            mask = np.asarray(load_mask(path), dtype=bool)
            if mask.shape != reference.shape:
                raise ValueError(f'Mask shape differs from reference: {path}')
            masks.append(mask & np.isfinite(mask_data))
        brain = np.logical_and.reduce(masks)
        if not np.any(brain):
            raise ValueError('The intersection of analysis masks is empty.')
        outside = int(np.count_nonzero(cluster_union & ~brain))
        if outside:
            raise ValueError(f'{outside:,} cluster voxels are outside -mas. '
                             'Use the original matching analysis mask or omit -mas.')
    else:
        brain = cluster_union.copy()

    if not args.cluster_mean_only:
        save_img(brain, output / 'analysis_domain.nii.gz', reference, np.uint8)
        if cluster_data:
            save_img(cluster_union, output / 'cluster_union.nii.gz', reference, np.uint8)

    valid = brain & np.isfinite(cz) & np.isfinite(tz) & np.isfinite(ci) & np.isfinite(ti)
    if not np.any(valid):
        raise ValueError('No voxels have finite data in all four input images.')

    delta_z = tz - cz
    delta_if = ti - ci
    classifiable = (valid & (np.abs(delta_z) > args.min_z_diff) &
                    (np.abs(delta_if) > args.min_IF_diff))
    same_sign = np.signbit(delta_z) == np.signbit(delta_if)
    concordant = classifiable & same_sign
    discordant = classifiable & ~same_sign
    uncertain = valid & ~classifiable
    selectors = {'concordant': concordant,
                 'discordant': discordant, 'uncertain': uncertain}

    if not args.cluster_mean_only:
        for name, data in (
            ('direction_concordant', concordant),
            ('direction_discordant', discordant),
            ('direction_uncertain', uncertain),
        ):
            save_img(data, output / f'{name}.nii.gz', reference, np.uint8)
        save_img(np.where(valid, delta_z, 0), output / 'delta_z.nii.gz', reference, np.float32)
        save_img(np.where(valid, delta_if, 0), output / 'delta_IF.nii.gz', reference, np.float32)

    voxel_volume_mm3 = abs(float(np.linalg.det(reference.affine[:3, :3])))
    summary_rows = [
        {'region': 'analysis_mask' if args.masks else 'cluster_union',
         **describe_roi(brain, valid, concordant, discordant, uncertain,
                        delta_z, delta_if, voxel_volume_mm3)}
    ]
    if cluster_data:
        cluster_summary = describe_roi(cluster_union, valid, concordant, discordant,
                                       uncertain, delta_z, delta_if, voxel_volume_mm3)
        if args.masks:
            summary_rows.append({'region': 'cluster_union', **cluster_summary})
        print(f"    Cluster-union discordant: [yellow]{cluster_summary['discordant_pct']}%[/yellow] "
              f"({cluster_summary['discordant_voxels']:,}/{cluster_summary['n_voxels']:,} voxels)")

    save_csv(output / 'summary.csv', summary_rows)
    if args.masks:
        whole_summary = summary_rows[0]
        print(f"    Whole-mask discordant: [yellow]{whole_summary['discordant_pct']}%[/yellow] "
              f"({whole_summary['discordant_voxels']:,}/{whole_summary['n_voxels']:,} voxels)")
    print('    [yellow]Direction filtering is descriptive; it does not change the '
          'original threshold or establish statistical significance.[/yellow]')

    if cluster_data:
        for path, stem, labels in cluster_data:
            region = labels != 0

            if not args.cluster_mean_only:
                for name, selector in selectors.items():
                    save_img(np.where(selector, labels, 0),
                             output / f'{stem}_{name}.nii.gz', reference, np.int32)

            rows = []
            for label in np.unique(labels[region]):
                roi = labels == label
                metrics = describe_roi(roi, valid, concordant, discordant, uncertain,
                                       delta_z, delta_if, voxel_volume_mm3)
                rows.append({'cluster_id': int(label), **metrics})
            # Whole-cluster alternative: classify by the mean group difference
            # across ALL voxels of the original cluster, not individual signs.
            # Keep these maps separate from the voxelwise filtered maps.
            mean_cluster_maps = {
                cls: np.zeros(labels.shape, dtype=np.int32)
                for cls in CLASS_NAMES
            }
            for row in rows:
                cls = classify_cluster_mean(row, args.min_z_diff, args.min_IF_diff)
                row['cluster_mean_direction'] = cls
                row['retain_whole_cluster'] = (cls == 'concordant')
                mean_cluster_maps[cls][labels == row['cluster_id']] = row['cluster_id']
            for cls, data in mean_cluster_maps.items():
                save_img(data, output / f'{stem}_cluster_mean_{cls}.nii.gz',
                         reference, np.int32)
            save_csv(output / f'{stem}_summary.csv', rows)
            n_mean_con = sum(r['cluster_mean_direction'] == 'concordant' for r in rows)
            n_mean_dis = sum(r['cluster_mean_direction'] == 'discordant' for r in rows)
            n_mean_unc = sum(r['cluster_mean_direction'] == 'uncertain' for r in rows)
            print(f'    {stem}: whole-cluster mean direction: '
                  f'{n_mean_con} concordant, {n_mean_dis} discordant, '
                  f'{n_mean_unc} uncertain')
            overall_cluster = (cluster_summary if len(cluster_data) == 1 else
                               describe_roi(region, valid, concordant, discordant,
                                            uncertain, delta_z, delta_if, voxel_volume_mm3))
            print(f"    {stem}: {len(rows)} clusters, "
                  f"[yellow]{overall_cluster['discordant_pct']}%[/yellow] "
                  'of cluster volume direction-discordant')

            if do_components:
                for class_name in dict.fromkeys(args.component_types):
                    refined, relabeled, component_rows, qc_rows = refine_components(
                        labels=labels, selector=selectors[class_name],
                        affine=reference.affine, voxel_volume_mm3=voxel_volume_mm3,
                        min_voxels=args.min_component_voxels,
                        min_mm3=args.min_component_mm3,
                        connectivity=args.connectivity,
                        relabel=args.relabel_components,
                    )
                    prefix = output / f'{stem}_{class_name}'
                    save_img(refined, Path(f'{prefix}_refined.nii.gz'), reference, np.int32)
                    if relabeled is not None:
                        save_img(relabeled, Path(f'{prefix}_components.nii.gz'),
                                 reference, np.int32)
                    save_csv(Path(f'{prefix}_components.csv'), component_rows, COMPONENT_FIELDS)
                    save_csv(Path(f'{prefix}_refinement_summary.csv'), qc_rows, REFINEMENT_FIELDS)
                    count_retained = sum(r['components_retained'] for r in qc_rows)
                    count_removed = sum(r['components_removed'] for r in qc_rows)
                    print(f'    {stem} ({class_name}): '
                          f'{count_retained} components retained, '
                          f'{count_removed} removed')

    verbose_end_msg()


if __name__ == '__main__':
    main()
