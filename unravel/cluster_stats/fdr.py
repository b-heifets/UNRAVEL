#!/usr/bin/env python3

"""
Use ``cstats_fdr`` (``cstats_f``) from UNRAVEL to perform FDR correction on a 1 - p value map to define clusters.

Inputs: 
    - p value map (e.g., `*`vox_p_`*`stat`*`.nii.gz from vstats)    

Outputs saved in the output directory (only if at least one cluster meets the minimum size):
    - FDR-adjusted 1-p value map (1 - q value defines the threshold for cluster maps)
    - Cluster information text file
    - Reversed cluster index image (output_dir/input_name_rev_cluster_index.nii.gz)
    - min_cluster_size_in_voxels.txt
    - p_value_threshold.txt
    - 1-p_value_threshold.txt

Note:
    - The q value does not influence the FDR-adjusted 1-p value map, but it does determine the threshold for cluster maps.
    - Cluster IDs are reversed in the cluster index image so that the largest cluster is 1, the second largest is 2, etc.
    - For bilateral data processed with a hemispheric mask, next run ``cstats_mirror_indices`` to mirror the cluster indices to the other hemisphere.
    - For unilateral data or bilateral data processed with a whole brain mask, the cluster indices are ready for validation with ``cstats_validation``.

Making directional cluster indices from non-directional p value maps output from ANOVAs: 
    - Provide the average immunostaining intensity images for each group being contrasted (``img_avg``)
    - The --output needs to have <group1>_v_<group2> in the name
    - _v_ will be replaced with _gt_ or _lt_ based on the effect direction 
    - The cluster index will be split accoding to the effect directions
    - ``cstats_fdr`` -i vox_p_fstat1.nii.gz -mas mask.nii.gz -q 0.05 -a1 group1_avg.nii.gz -a2 group2_avg.nii.gz -o stats_info_g1_v_g2 -v

Next commands:
    - ``cstats_mirror_indices`` to recursively mirror the cluster indices to the other hemisphere (if bilateral data was combined and processed w/ a hemispheric mask).
    - ``cstats_validation`` to validate the cluster indices (if unilateral data or bilateral data processed with a whole brain mask).

Usage
-----
    cstats_fdr -i path/vox_p_tstat1.nii.gz -mas path/mask.nii.gz -q 0.05 0.01 0.001 [-ms 100] [-o output_dir] [-a1 path/avg_img1.nii.gz] [-a2 path/avg_img2.nii.gz] [-th 10] [-v]
"""

import concurrent.futures
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
import nibabel as nib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from rich import print
from rich.traceback import install

from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM
from unravel.core.config import Configuration
from unravel.core.utils import log_command, verbose_start_msg, verbose_end_msg, print_func_name_args_times


def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)

    reqs = parser.add_argument_group('Required arguments')
    reqs.add_argument('-i', '--input', help='path/p_value_map.nii.gz', required=True, action=SM)
    reqs.add_argument('-mas', '--mask', help='path/mask.nii.gz', required=True, action=SM)
    reqs.add_argument('-q', '--q_value', help='Space-separated list of FDR q values', required=True, nargs='*', type=float, action=SM)

    opts = parser.add_argument_group('Optional args')
    opts.add_argument('-ms', '--min_size', help='Min cluster size in voxels. Default: 100', default=100, type=int, action=SM)
    opts.add_argument('-o', '--output', help='Output directory. Default: input_name_q{args.q_value}"', default=None, action=SM)
    opts.add_argument('-a1', '--avg_img1', help='path/averaged_immunofluo_group1.nii.gz for spliting the cluster index based on effect direction', action=SM)
    opts.add_argument('-a2', '--avg_img2', help='path/averaged_immunofluo_group2.nii.gz for spliting the cluster index based on effect direction', action=SM)
    opts.add_argument('-th', '--threads', help='Number of threads. Default: 10', default=10, type=int, action=SM)

    general = parser.add_argument_group('General arguments')
    general.add_argument('-v', '--verbose', help='Increase verbosity. Default: False', default=False, action='store_true')

    return parser.parse_args()

# TODO: could add optional args like in ``vstats`` for running the ``cstats_fdr`` command. 

@print_func_name_args_times()
def fdr(input_path, fdr_path, mask_path, q_value):
    """Perform FDR correction on the input p value map using a mask.
    
    Args:
        - input_path (str): the path to the p value map
        - fdr_path (str): the path to the output directory
        - mask_path (str): the path to the mask
        - q_value (float): the q value for FDR correction

    Saves in the fdr_path:
        - FDR-adjusted 1-p value map (1 - q value defines the threshold)

    Returns:
        - adjusted_pval_output_path (str): the path to the FDR-adjusted p value map 
        - probability_threshold (float): the probability threshold for the FDR correction
        """

    prefix = str(Path(input_path).name).replace('.nii.gz', '')
    adjusted_pval_output_path = fdr_path / f"{prefix}_q{q_value}_adjusted_1-p_values.nii.gz"

    probability_threshold, stdout = run_fdr(
        input_path, mask_path, q_value, adjusted_pval_output_path
    )
    print(stdout)
    print(f'[default]1-p Threshold is:[/]\n{1 - probability_threshold}')
    return adjusted_pval_output_path, probability_threshold


def run_fdr(input_path, mask_path, q_value, adjusted_output=None):
    """Run FSL FDR without printing; return the raw p threshold and stdout."""
    command = [
        'fdr', '-i', str(input_path), '--oneminusp',
        '-m', str(mask_path), '-q', str(q_value),
    ]
    if adjusted_output is not None:
        command.extend(['-a', str(adjusted_output)])
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"FDR correction failed: {result.stderr}")
    return float(result.stdout.strip().split()[-1]), result.stdout


def cluster_table(image, min_size, threshold, output_index=None):
    """Return the FSL cluster table, optionally writing an index image."""
    command = [
        'cluster', '-i', str(image), '-t', str(threshold),
        '--minextent=' + str(min_size), '--connectivity=6',
    ]
    if output_index is not None:
        command.append('--oindex=' + str(output_index))
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"Cluster formation failed: {result.stderr}")
    return result.stdout


@print_func_name_args_times()
def cluster_index(adj_p_val_img_path, min_size, threshold, output_index):
    cluster_info = cluster_table(adj_p_val_img_path, min_size, threshold, output_index)
    print("Output:", cluster_info)
    return cluster_info


@print_func_name_args_times()
def reverse_clusters(cluster_index_img, output, data_type, cluster_index_nii):
    """Reverse the cluster IDs in a cluster index image (ndarray). Return the reversed cluster index ndarray.
    
    Parameters:
    - cluster_index_img (ndarray): The input cluster index image as a NumPy array
    - output (str): The path to save the reversed cluster index image
    - data_type (np.dtype): The desired data type for the output image (e.g., np.uint8, np.uint16)
    - cluster_index_nii (Nifti1Image): The original cluster index NIfTI image for affine and header information

    Returns:
    - rev_cluster_index_img (ndarray): The reversed cluster index image as a NumPy array
    """
    max_cluster_id = int(cluster_index_img.max())
    rev_cluster_index_img = np.zeros_like(cluster_index_img)
    
    # Reassign cluster IDs in reverse order
    for cluster_id in range(1, max_cluster_id + 1):
        rev_cluster_index_img[cluster_index_img == cluster_id] = max_cluster_id - cluster_id + 1

    rev_cluster_index_img = rev_cluster_index_img.astype(data_type)
    rev_cluster_index_nii = nib.Nifti1Image(rev_cluster_index_img, cluster_index_nii.affine, cluster_index_nii.header)
    rev_cluster_index_nii.set_data_dtype(data_type)
    nib.save(rev_cluster_index_nii, output)
    
    return rev_cluster_index_img

@print_func_name_args_times()
def split_clusters_based_on_effect(rev_cluster_index_img, avg_img1, avg_img2, output, max_cluster_id, data_type, cluster_index_nii):
    if avg_img1 and avg_img2: 
        if Path(avg_img1).exists() and Path(avg_img2).exists():
            print("\n    Splitting the rev_cluster_index into 2 parts (group 1 > group 2 and group 1 < group 2)\n")
            avg_img1 = nib.load(avg_img1)
            avg_img2 = nib.load(avg_img2)
            avg_img1_data = np.asanyarray(avg_img1.dataobj, dtype=avg_img1.header.get_data_dtype()).squeeze()
            avg_img2_data = np.asanyarray(avg_img2.dataobj, dtype=avg_img2.header.get_data_dtype()).squeeze()

            # Create a dict w/ mean intensities in each cluster for each group
            cluster_means = {}
            for cluster_id in range(1, max_cluster_id + 1):
                cluster_mask = rev_cluster_index_img == cluster_id
                cluster_means[cluster_id] = {
                    "group1": avg_img1_data[cluster_mask].mean(),
                    "group2": avg_img2_data[cluster_mask].mean()
                }

            # Make two new cluster index images based on the effect directions (group1 > group2, group2 > group1)
            img_g1_gt_g2 = np.zeros_like(rev_cluster_index_img, dtype=data_type)
            img_g1_lt_g2 = np.zeros_like(rev_cluster_index_img, dtype=data_type)
            for cluster_id, means in cluster_means.items():
                if means["group1"] > means["group2"]:
                    img_g1_gt_g2[rev_cluster_index_img == cluster_id] = cluster_id
                else:
                    img_g1_lt_g2[rev_cluster_index_img == cluster_id] = cluster_id

            # Save the new cluster index images
            rev_cluster_index_g1_gt_g2 = nib.Nifti1Image(img_g1_gt_g2, cluster_index_nii.affine, cluster_index_nii.header)
            rev_cluster_index_g1_lt_g2 = nib.Nifti1Image(img_g1_lt_g2, cluster_index_nii.affine, cluster_index_nii.header)
            rev_cluster_index_g1_gt_g2.set_data_dtype(data_type)
            rev_cluster_index_g1_lt_g2.set_data_dtype(data_type)
            nib.save(rev_cluster_index_g1_gt_g2, output.parent / str(output.name).replace('_v_', '_gt_'))
            nib.save(rev_cluster_index_g1_lt_g2, output.parent / str(output.name).replace('_v_', '_lt_'))
        else: 
            print(f"\n [red]The specified average image files do not exist.")
            import sys ; sys.exit()


@print_func_name_args_times()
def process_fdr_and_clusters(input, mask, q, min_size, avg_img1, avg_img2, output=None):
    """Publish a q directory only after successful formation of nonempty clusters."""
    if not 0 < q < 1:
        raise ValueError("q must be between 0 and 1 (exclusive).")
    if min_size < 1:
        raise ValueError("Minimum cluster size must be positive.")

    prefix = Path(input).name[:-7] if output is None else output
    target = Path(input).parent / f"{prefix}_q{q}"
    name = target.name
    final_index = target / f"{name}_rev_cluster_index.nii.gz"
    if final_index.exists():
        return f"q={q}: existing cluster index, skipping ({final_index})"
    if target.exists():
        raise FileExistsError(f"Incomplete output directory exists: {target}. Move it before rerunning.")
    target.parent.mkdir(exist_ok=True, parents=True)

    # Stage on the same filesystem so completed directories can be renamed
    # atomically. Empty results and failed runs leave no new q directory.
    with TemporaryDirectory(prefix='.cstats_fdr_', dir=target.parent) as tmp:
        stage = Path(tmp) / name
        stage.mkdir()
        staged_index = stage / final_index.name
        adjusted, probability_threshold = fdr(input, stage, mask, q)
        cluster_index_path = stage / f"{name}_cluster_index.nii.gz"
        cluster_info = cluster_index(adjusted, min_size, 1 - float(q), cluster_index_path)

        cluster_nii = nib.load(cluster_index_path)
        cluster_img = np.asanyarray(cluster_nii.dataobj).squeeze()
        max_cluster_id = int(cluster_img.max())
        if max_cluster_id == 0:
            return f"q={q}: no clusters >= {min_size} voxels; no output saved."

        (stage / "p_value_threshold.txt").write_text(f"{probability_threshold}\n")
        (stage / "1-p_value_threshold.txt").write_text(f"{1 - probability_threshold}\n")
        (stage / "min_cluster_size_in_voxels.txt").write_text(f"{min_size}\n")
        (stage / f"{name}_cluster_info.txt").write_text(cluster_info)

        # Preserve labels even if more than 65,535 clusters are present.
        data_type = np.min_scalar_type(max_cluster_id)
        cluster_img = cluster_img.astype(data_type)
        reversed_img = reverse_clusters(cluster_img, staged_index, data_type, cluster_nii)
        split_clusters_based_on_effect(
            reversed_img, avg_img1, avg_img2, staged_index,
            max_cluster_id, data_type, cluster_nii
        )
        cluster_index_path.unlink()
        stage.rename(target)

    return f"q={q}: saved {max_cluster_id} clusters to {target}"

@log_command
def main():
    install()
    args = parse_args()
    Configuration.verbose = args.verbose
    verbose_start_msg()

    # Prepare directory paths and outputs
    errors = []
    with ThreadPoolExecutor(max_workers=args.threads) as executor:
        future_to_q = {
            executor.submit(process_fdr_and_clusters, args.input, args.mask, q, args.min_size, args.avg_img1, args.avg_img2, args.output): q
            for q in dict.fromkeys(args.q_value)
        }
        
        for future in concurrent.futures.as_completed(future_to_q):
            q_value = future_to_q[future]
            try:
                result = future.result()
                print(result)
            except Exception as exc:
                print(f'{q_value} generated an exception: {exc}')
                errors.append((q_value, exc))

    verbose_end_msg()
    if errors:
        raise RuntimeError(f"FDR processing failed for {len(errors)} q value(s).") from errors[0][1]


if __name__ == '__main__':
    main()