#!/usr/bin/env python3

"""
Use ``cstats_summary`` (``css``) to summarize cluster quantification.

Use --all-clusters to retain every cluster in the
supplied map. Export per-animal values and descriptive effect sizes; optionally
run exploratory t-tests, Tukey HSD, or Dunnett comparisons with -t/--test.
All clusters remain in outputs regardless of p-values. Specify -m and -sk.
For paired LH/RH maps, pool within animal; a single bilateral map is preferred.
Use --sample-hemisphere sample29=LH to use only the specified hemisphere for
an animal with a technically unusable contralateral hemisphere. Repeat the
option for additional animals. Quantify the matching unilateral map with cq
first. The animal contributes one value per cluster and metric.

Use --plots with --all-clusters to render individual plots and heatmaps.
Use --plot-only SUMMARY_DIR to render saved summaries without rerunning statistics.
--plot-clusters selects display IDs only; all original tests remain unchanged.

Legacy validation mode (without --all-clusters) retains the original pipeline.
Use separate working directories for each comparison and metric.

Usage:
------
    css --all-clusters -m cluster_index.nii.gz -sk sample_key.csv -g Control SD -me label_density mean_in_cluster_rb20 -d /path/to/samples
    css --all-clusters -m cluster_index.nii.gz -sk sample_key.csv -g Control SD -me label_density mean_in_cluster_rb20 -d /path/to/samples -t ttest -q 0.05
    css --all-clusters -m cluster_index.nii.gz -sk sample_key.csv -g Control SD --mean-intensity-dir cluster_mean_z_dir
    css --plot-only descriptive/cluster_map --plot-clusters 1 3 7 -j 4
    css --plot-only descriptive/cluster_map --heatmap-only --plot-contrast SD Control
    css -c cluster_summary.ini -cvd 'comparison_q*' -vd path/vstats -sk sample_key.csv -g Control SD -me cell_density -d /path/to/samples
"""

from fnmatch import fnmatch

import nibabel as nib
import numpy as np
import subprocess
from pathlib import Path
from rich import print
from rich.traceback import install

from unravel.cluster_stats.org_data import cp
from unravel.cluster_stats.cstats import get_matching_input_csvs
from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM
from unravel.core.config import Configuration 
from unravel.core.utils import log_command, verbose_start_msg, verbose_end_msg, load_config
from unravel.utilities.aggregate_files_recursively import find_and_copy_files


def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)

    reqs = parser.add_argument_group('Required arguments')
    reqs.add_argument('-c', '--config', help='Path to the config.ini file. Default: unravel/cluster_stats/summary.ini', default=Path(__file__).parent / 'summary.ini', action=SM)
    reqs.add_argument('-g', '--groups', help='Ordered groups (required except --plot-only); descriptive mode reports pairwise differences, legacy mode runs tests', required=False, nargs='*', action=SM)

    # cstats_org_data -d <list of experiment directories> -cvd '*' -td <target_dir> -vd <path/vstats_dir> -v
    cstats_org_data = parser.add_argument_group('Optional args for cstats_org_data')
    cstats_org_data.add_argument('-d', '--dirs', help='Paths to sample?? dirs and/or dirs containing them (space-separated) for batch processing. Default: current dir', nargs='*', default=None, action=SM)
    cstats_org_data.add_argument('-me', '--metric',help='Metric output name(s), without _data.csv (e.g., label_density mean_in_cluster_rb20)',nargs='*',action=SM)
    cstats_org_data.add_argument('-cvd', '--cluster_val_dirs', help='One or more glob patterns matching cluster validation output dirs (relative to ./sample??/clusters/) for cstats_org_data', nargs='*', default=None, action=SM)
    cstats_org_data.add_argument('-vd', '--vstats_path', help='path/vstats_dir (dir vstats was run from) to copy p val, info, and index files (for cstats_org_data)', action=SM)

    # utils_prepend -c <path/sample_key.csv> -f -r
    utils_prepend = parser.add_argument_group('Optional args for utils_prepend')
    utils_prepend.add_argument('-sk', '--sample_key', help='path/sample_key.csv w/ directory names and conditions (for utils_prepend)', action=SM)

    # cstats --groups <group1> <group2>
    cstats = parser.add_argument_group('Optional args for cstats')
    cstats.add_argument('-cp', '--condition_prefixes', help='Condition prefixes to group related data (optional for cstats)',  nargs='*', default=None, action=SM)
    cstats.add_argument('-hg', '--higher_group', help='Optional. Expected higher-mean group for directional validation in cstats.', default=None, action=SM)

    desc = parser.add_argument_group('All-cluster analysis (descriptive or exploratory)')
    desc.add_argument('--all-clusters', action='store_true',
                      help='Retain every cluster and export individual/group summaries; optional -t adds exploratory tests.')
    desc.add_argument('-t', '--test', choices=['auto', 'ttest', 'tukey', 'dunnett'],
                      help='Optional exploratory test for every cluster (auto: ttest for two groups, Tukey for three or more). No tests by default.', action=SM)
    desc.add_argument('-q', '--q', type=float, default=0.05, action=SM,
                      help='BH-FDR threshold across all clusters and comparisons within each metric. Default: 0.05.')
    desc.add_argument('-alt', '--alternate', default='two-sided', choices=['two-sided', 'less', 'greater'], action=SM,
                      help='Dunnett alternative (t-tests/Tukey are two-sided). Default: two-sided.')
    desc.add_argument('-m', '--cluster-maps', nargs='*', help='Exact cluster map used for cq; or matching LH and RH maps', action=SM)
    desc.add_argument('--sample-hemisphere', action='append', default=[],
                      help='Use one hemisphere for a sample (e.g., sample29=LH); repeat for other samples. Requires matching unilateral cq outputs and --all-clusters.')
    desc.add_argument('--mid', '--mean-intensity-dir', dest='mean_intensity_dir', help='Optional cluster-only cstats_mean_intensity CSV directory.', action=SM)
    desc.add_argument('--mim', '--mean-intensity-map', dest='mean_intensity_map', help='Exact atlas-space cluster map used by cmi if different from the native quantification map.', action=SM)
    desc.add_argument('--mit', '--mean-intensity-tag', dest='mean_intensity_tag', default=None, help='Metric label for atlas-space mean intensity; default inferred from the cmi manifest or folder name.', action=SM)
    desc.add_argument('-o', '--descriptive-output', help='Output directory. Default: descriptive/<cluster map>', action=SM)
    desc.add_argument('--anatomy', action='store_true', help='Generate anatomical overlap, tables and 3D model for all supplied IDs')
    desc.add_argument('--anatomy-mirror', action='store_true', help='Mirror a unilateral anatomy map for the 3D model only')
    desc.add_argument('--anatomy-map', help='Optional atlas-space map for anatomy (same IDs; e.g., unilateral original)', action=SM)

    plots = parser.add_argument_group('Optional plotting arguments')
    plots.add_argument('--plots', action='store_true', help='Render cluster PDFs and heatmaps after all-cluster summaries.')
    plots.add_argument('--plot-only', action=SM, help='Existing css summary directory; render plots without recomputing summaries, tests, or anatomy.')
    plots.add_argument('--plot-clusters', '--cluster-ids', nargs='+', type=int, action=SM,
                       help='Cluster IDs to display only (default all). Does not change test families.')
    plots.add_argument('--plot-metrics', nargs='+', action=SM, help='Metric names to display only (default all saved metrics).')
    plots.add_argument('--heatmap-only', action='store_true', help='Skip individual PDFs, retain heatmaps.')
    plots.add_argument('--plot-contrast', nargs=2, action=SM,
                       help='Effect heatmap: first group minus second. Comma-separated groups pool animals descriptively; pooled tests are not inferred. Default all group pairs.')
    plots.add_argument('--plot-p-values', choices=['fdr', 'within-cluster', 'none'], default='fdr', action=SM,
                       help='Significance brackets from saved tests: BH-FDR (default), within-cluster tests, or none.')
    plots.add_argument('--plot-anatomy', action=SM, help='Optional matching cmis cluster_anatomy.csv; otherwise read the saved css anatomy table if present.')
    plots.add_argument('--plot-lut', action=SM, help='Atlas info LUT for saved anatomy table labels/colors. Default: configured LUT or CCFv3-2020_info.csv.')
    plots.add_argument('-j', '--jobs', type=int, default=1, action=SM, help='Parallel PDF rendering processes. Default: 1.')

    general = parser.add_argument_group('General arguments')
    general.add_argument('-v', '--verbose', help='Increase verbosity. Default: False', action='store_true', default=False)

    return parser.parse_args()

# TODO: Could add a progress bar that advances after each subdir, but need to adapt running of the first few scripts for this. Include check for completeness (all samples have csvs [from both hemis]). Review outputs and output folders and consider consolidating them. Could make cells vs. labels are arg. Could add a raw data output organized for the SI table. # The valid cluster sunburst could have the val dir name and be copied to a central location
# TODO: Consider moving find_and_copy_files() to unravel/unravel/utils.py
# TODO: Move cell vs. label arg from config back to argparse and make it a required arg to prevent accidentally using the wrong metric
# TODO: Add a reset option to delete all output files and directories from the current working directory
# TODO: Aggregate CSVs for valid cluster sunburst plots
# TODO: Sort the overall valid cluster sunburst csv 
# TODO: Check if irrelevant directories are present in the current working directory and warn the user
# TODO: Replace this (find . -name "valid_clusters_sunburst.csv" -exec sh -c 'cp {} ./$(basename $(dirname $(dirname {})))_$(basename {})' \;) w/ example of utils_agg_files_rec
# TODO: Consider using env_var.sh instead of unravel/cluster_stats/summary.ini
# TODO: Could include warning if directories are present in the current working directory that should not be there
# TODO: Could make it possible to generate data for all clusters, not just valid clusters
# TODO: Given that the cluster_index_dir and cluster_info.txt names should be related, could add a check for this (perhaps also simplify logic for finding the cluster_info.txt file)
# TODO: Review legacy t-test p-value field naming in cstats summaries (avoid labeling unadjusted p-values as adjusted).
# TODO: Include some form of logging regarding the segmentation that was used in sample??/clusters/output_dir (in the dir name, output file names, or in a .txt file). Currently if a new segmentation is used, old outputs must be moved to a new directory to avoid confusion.
# TODO: Currently to exclude hemispheres I am moving the sample??/clusters/<cluster_val_dir>/ directories that correspond to hemispheres I want to exclude. Could instead add an arg to specify hemispheres to exclude and have the script ignore the corresponding directories. This would be more user-friendly and less prone to error than having the user move directories around. 

def run_script(script_name, script_args):
    """Run a command/script using subprocess that respects the system's PATH and captures output."""
    # Convert all script arguments to string
    script_args = [str(arg) for arg in script_args]
    command = [script_name] + script_args
    subprocess.run(command, check=True, stdout=None, stderr=None)


@log_command
def main():
    install()
    args = parse_args()
    Configuration.verbose = args.verbose
    verbose_start_msg()

    plot_requested = args.plots or args.plot_only is not None
    if args.jobs < 1:
        raise ValueError('-j must be at least 1.')
    if not plot_requested and (args.plot_clusters or args.plot_metrics or args.heatmap_only
                               or args.plot_contrast or args.plot_anatomy or args.plot_lut
                               or args.plot_p_values != 'fdr' or args.jobs != 1):
        raise ValueError('Plot options require --plots or --plot-only.')
    if args.plot_only is not None:
        if (args.plots or args.all_clusters or args.anatomy or args.anatomy_mirror
                or args.cluster_maps or args.sample_hemisphere or args.test or args.sample_key
                or args.dirs or args.metric or args.mean_intensity_dir or args.mean_intensity_map
                or args.mean_intensity_tag or args.anatomy_map or args.descriptive_output
                or args.condition_prefixes or args.higher_group or args.cluster_val_dirs or args.vstats_path
                or args.q != 0.05 or args.alternate != 'two-sided'):
            raise ValueError('--plot-only reads a saved summary; do not combine it with analysis options.')
        from unravel.cluster_stats.summary_plots import render_summary_plots
        render_summary_plots(args.plot_only, args)
        verbose_end_msg()
        return
    if not args.groups:
        raise ValueError('Specify -g/--groups unless using --plot-only.')
    if args.plots and not args.all_clusters:
        raise ValueError('--plots requires --all-clusters.')
    if not 0 < args.q < 1:
        raise ValueError('--q must be strictly between 0 and 1.')
    if args.sample_hemisphere and not args.all_clusters:
        raise ValueError('--sample-hemisphere requires --all-clusters.')
    if not args.all_clusters and args.test:
        raise ValueError('--test requires --all-clusters.')
    if args.alternate != 'two-sided' and args.test != 'dunnett':
        raise ValueError('-alt less/greater requires -t dunnett.')
    if args.all_clusters:
        from unravel.cluster_stats.descriptive import run_descriptive, map_ids
        # All-cluster mode does not need the legacy config unless anatomy is requested.
        out, ids, maps = run_descriptive(args)
        if args.anatomy:
            cfg = load_config(args.config)
            if len(maps) > 1 and not args.anatomy_map:
                raise ValueError('Provide --anatomy-map for separate LH/RH maps.')
            anatomy = Path(args.anatomy_map).resolve() if args.anatomy_map else maps[0]
            if not np.array_equal(ids, map_ids(anatomy)):
                raise ValueError('Anatomy map must have exactly the quantified cluster IDs.')
            folder = out / 'quantified_clusters'
            index_args = ['-i', anatomy, '-ids', *ids, '-vcd', folder,
                          '-a', cfg.index.atlas, '-scsv', cfg.index.sunburst_csv_path, '-in', cfg.index.info_csv_path, '-f', '--quantified']
            if cfg.index.output_rgb_lut:
                index_args.append('-rgb')
            run_script('cstats_index', index_args)
            selected = folder / anatomy.name.replace('.nii.gz', '_quantified_clusters.nii.gz')
            run_script('cstats_table', ['-ci', selected, '-vcd', folder, '-t', cfg.table.top_regions,
                                       '-pv', cfg.table.percent_vol, '-csv', cfg.index.info_csv_path,
                                       '-rgb', cfg.table.rgbs, '--quantified'])
            brain_args = ['-i', selected, '-ax', cfg.brain.axis, '-s', cfg.brain.shift,
                          '-sa', cfg.brain.split_atlas, '-csv', cfg.brain.csv_path, '-f']
            if args.anatomy_mirror:
                brain_args.append('-m')
            run_script('cstats_brain_model', brain_args)
            tables = sorted(folder.glob('*_quantified_clusters_table.xlsx'))
            if tables:
                run_script('cstats_legend', ['-i', *tables, '-csv', cfg.index.info_csv_path])
        elif args.anatomy_mirror:
            raise ValueError('--anatomy-mirror requires --anatomy.')
        if args.plots:
            from unravel.cluster_stats.summary_plots import render_summary_plots
            render_summary_plots(out, args, default_lut=cfg.index.info_csv_path if args.anatomy else None)
        verbose_end_msg()
        return
    if not args.metric or len(args.metric) != 1:
        raise ValueError('Legacy validation mode requires exactly one -me metric.')
    args.metric = args.metric[0]
    cfg = load_config(args.config)
    
    # Run cstats_org_data to aggregate data from cstats_validation (i.e., copy files from sample??/clusters/<cluster_val_dir>/ to .)
    if args.dirs and args.cluster_val_dirs and args.vstats_path:
        org_data_args = [
            '-d', *args.dirs,
            '-p', cfg.org_data.pattern,
            '-cvd', *args.cluster_val_dirs,
            '-vd', args.vstats_path,
            '-me', args.metric,
            '-pvt', cfg.org_data.p_val_txt
        ]
        if args.verbose:
            org_data_args.append('-v')
        run_script('cstats_org_data', org_data_args)

    # Run cstats_group_data
    if args.verbose:
        run_script('cstats_group_data', ['-v'])
    else:
        run_script('cstats_group_data', [])

    # Run utils_prepend
    if args.sample_key:
        prepend_conditions_args = [
            '-sk', args.sample_key,
            '-f',
            '-r'
        ]
        if args.verbose:
            prepend_conditions_args.append('-v')
        run_script('utils_prepend', prepend_conditions_args)

    # Run cstats
    if args.groups:
        stats_args = [
            '--groups', *args.groups,
            '-alt', cfg.stats.alternate,
            '-pvt', cfg.org_data.p_val_txt, 
        ]
        if args.higher_group:
            stats_args.extend(['-hg', args.higher_group])
        if args.condition_prefixes:
            stats_args.extend(['-cp', *args.condition_prefixes])
        if args.cluster_val_dirs:
            stats_args.extend(['-dp', *args.cluster_val_dirs])
        if args.verbose:
            stats_args.append('-v')
        run_script('cstats', stats_args)
    
    # If there are csvs in the cwd, process them. Otherwise, process csvs in matching input directories
    def matches_any_pattern(name, patterns):
        return any(fnmatch(name, pat) for pat in patterns)

    exclude_dirs = {
        '3D_brains',
        'valid_clusters_tables_and_legend',
        '_valid_clusters',
        '_valid_clusters_stats',
        '_valid_clusters_prism'
    }

    # If there are CSV files in the current working directory, process those. Otherwise, look for subdirectories that contain CSV files and process those (but exclude output directories from this script and from cstats_org_data).
    dirs_to_process = []
    cwd = Path.cwd()
    exclude_dirs = {
        '3D_brains',
        'valid_clusters_tables_and_legend',
        '_valid_clusters',
        '_valid_clusters_stats',
        '_valid_clusters_prism'
    }

    cwd_csv_files = get_matching_input_csvs(cwd, args.groups) if args.groups else []

    if cwd_csv_files:
        dirs_to_process = [cwd]
    else:
        dirs_to_process = [
            d for d in cwd.iterdir()
            if (
                d.is_dir()
                and d.name not in exclude_dirs
                and (d / '_valid_clusters_stats').exists()
                and (
                    not args.cluster_val_dirs
                    or matches_any_pattern(d.name, args.cluster_val_dirs)
                )
            )
        ]

    if len(dirs_to_process) == 0 and not args.dirs:
        print(f"\n    [red1]No input directories found in the current directory. Provide -d/--dirs so that data from sample??/clusters/ can be aggregated and processed.\n")
        return

    # Iterate over all input directories in the current working directory and run the following scripts
    for input_dir in dirs_to_process:

        # Load all .csv files in the current subdirectory
        csv_files = list(input_dir.glob('*.csv'))
        if not csv_files:
            continue  # Skip directories with no CSV files

        stats_output = input_dir / '_valid_clusters_stats'
        valid_clusters_ids_txt = stats_output / 'valid_cluster_IDs_t-test.txt' if len(args.groups) == 2 else stats_output / 'valid_cluster_IDs_tukey.txt'

        if not valid_clusters_ids_txt.exists():
            continue

        with open(valid_clusters_ids_txt, 'r') as f:
            valid_cluster_ids = f.read().split()

        rev_cluster_index_path = input_dir / f'{input_dir.name}_rev_cluster_index.nii.gz'
        if not Path(rev_cluster_index_path).exists():
            rev_cluster_index_path = input_dir / f'{input_dir.name}_rev_cluster_index_RH.nii.gz'
        if not Path(rev_cluster_index_path).exists():        
            rev_cluster_index_path = input_dir / f'{input_dir.name}_rev_cluster_index_LH.nii.gz'
        if not Path(rev_cluster_index_path).exists():
            rev_cluster_index_path = next(input_dir.glob("*rev_cluster_index*.nii.gz"), None)

        if rev_cluster_index_path is None:
            print(f"    No valid cluster index file found in {input_dir}. Skipping...")
            continue  # Skip this directory and move to the next

        valid_clusters_index_dir = input_dir / cfg.index.valid_clusters_dir
        
        if len(valid_cluster_ids) == 0: 
            print(f"    [red1]No clusters were valid for {input_dir.name}. Skipping cstats_index, cstats_brain_model, cstats_table, and cstats_prism for this subdir.\n")
            continue

        # Run cstats_index
        index_args = [
            '-i', rev_cluster_index_path,
            '-ids', *valid_cluster_ids,
            '-vcd', valid_clusters_index_dir,
            '-a', cfg.index.atlas,
            '-scsv', cfg.index.sunburst_csv_path,
            '-in', cfg.index.info_csv_path
        ]
        if cfg.index.output_rgb_lut:
            index_args.append('-rgb')
        if args.verbose:
            index_args.append('-v')
        run_script('cstats_index', index_args)

        # Run cstats_brain_model
        valid_cluster_index_path = valid_clusters_index_dir / str(rev_cluster_index_path.name).replace('.nii.gz', f'_{cfg.index.valid_clusters_dir}.nii.gz')
        brain_args = [
            '-i', valid_cluster_index_path,
            '-ax', cfg.brain.axis,
            '-s', cfg.brain.shift,
            '-sa', cfg.brain.split_atlas,
            '-csv', cfg.brain.csv_path
        ]
        if cfg.brain.mirror: 
            brain_args.append('-m')
        if args.verbose:
            brain_args.append('-v')
        run_script('cstats_brain_model', brain_args)

        # Aggregate files from cstats_brain_model
        if cfg.brain.mirror: 
            find_and_copy_files(f'*{cfg.index.valid_clusters_dir}_ABA_WB.nii.gz', input_dir, Path().cwd() / '3D_brains')
        else:
            find_and_copy_files(f'*{cfg.index.valid_clusters_dir}_ABA.nii.gz', input_dir, Path().cwd() / '3D_brains')
        find_and_copy_files(f'*{cfg.index.valid_clusters_dir}_rgba.txt', input_dir, Path().cwd() / '3D_brains')

        # Run cstats_table
        table_args = [
            '-vcd', valid_clusters_index_dir,
            '-ci', valid_cluster_index_path,
            '-t', cfg.table.top_regions,
            '-pv', cfg.table.percent_vol,
            '-csv', cfg.index.info_csv_path,
            '-rgb', cfg.table.rgbs
        ]
        if args.verbose:
            table_args.append('-v')
        run_script('cstats_table', table_args)
        find_and_copy_files('*_valid_clusters_table.xlsx', input_dir, Path().cwd() / 'valid_clusters_tables_and_legend')
    
        if Path('valid_clusters_tables_and_legend').exists():

            # Run cstats_prism
            valid_cluster_ids_sorted_txt = valid_clusters_index_dir / 'valid_cluster_IDs_sorted_by_anatomy.txt'
            if valid_cluster_ids_sorted_txt.exists():
                with open(valid_cluster_ids_sorted_txt, 'r') as f:
                    valid_cluster_ids_sorted = f.read().split()
            else: 
                valid_cluster_ids_sorted = valid_cluster_ids
            if len(valid_cluster_ids_sorted) > 0:
                prism_args = [
                    '-ids', *valid_cluster_ids_sorted,
                    '-p', input_dir,
                ]
                if args.verbose:
                    prism_args.append('-v')
                run_script('cstats_prism', prism_args)
            else:
                print(f"\n    No valid cluster IDs found for {input_dir}. Skipping cstats_prism...\n")

    # Copy the atlas and binarize it for visualization in DSI studio
    dest_atlas = Path().cwd() / '3D_brains' / Path(cfg.index.atlas).name
    if not dest_atlas.exists() and dest_atlas.parent.exists():
        cp(cfg.index.atlas, dest_atlas)
        atlas_nii = nib.load(dest_atlas)
        atlas_img = np.asanyarray(atlas_nii.dataobj, dtype=atlas_nii.header.get_data_dtype()).squeeze()
        atlas_img[atlas_img > 0] = 1
        atlas_img = atlas_img.astype(np.uint8)
        atlas_nii_bin = nib.Nifti1Image(atlas_img, atlas_nii.affine, atlas_nii.header)
        atlas_nii_bin.header.set_data_dtype(np.uint8)
        nib.save(atlas_nii_bin, str(dest_atlas).replace('.nii.gz', '_bin.nii.gz'))

    # Run cstats_legend
    if Path('valid_clusters_tables_and_legend').exists():
        legend_args = [
            '-i', 'valid_clusters_tables_and_legend/*_valid_clusters_table.xlsx',
            '-csv', cfg.index.info_csv_path
        ]
        run_script('cstats_legend', legend_args)

    verbose_end_msg()


if __name__ == '__main__':
    main()