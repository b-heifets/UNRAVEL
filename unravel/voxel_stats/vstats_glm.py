#!/usr/bin/env python3

"""
Use ``vstats_glm`` (``vsg``) from UNRAVEL as a fast parametric alternative to ``vstats`` for a
two-sample unpaired voxel-wise t-test.

The script is intentionally organized similarly to UNRAVEL's ``vstats``:
    - Input images are ``*.nii.gz`` files in the current directory.
    - Condition/group names are taken from the filename prefix before the first "_".
    - Files are merged in Python ``sorted()`` order.
    - Outputs are written to ``./glm_stats/``.
    - The current directory name is used as the output prefix.
    - The merge order is saved to ``glm_stats/merged_image_order.csv``.
    - Optional masking, smoothing, atlas copying, and extra FSL GLM options are supported.

Inputs:
    - ``*.nii.gz`` files in the current directory, with conditions as prefixes
      (e.g., saline_1.nii.gz, saline_2.nii.gz, drug_1.nii.gz, drug_2.nii.gz).

Group/order notes:
    - Files are merged in the order returned by Python's ``sorted()`` function.
    - This order determines group assignment in the design matrix.
    - Sorting is case-sensitive and follows Unicode code-point order.
    - ``design_ttest2`` creates:
        tstat1 / zstat1: group 1 > group 2
        tstat2 / zstat2: group 2 > group 1

Outputs:
    - ``glm_stats/all.nii.gz``: merged 4D input.
    - ``glm_stats/all_s<kernel_um>.nii.gz``: optional smoothed 4D input.
    - ``glm_stats/design.mat`` and ``glm_stats/design.con``.
    - ``glm_stats/<folder>_z.nii.gz``: 4D Z-statistics, validated and restored to input voxel orientation.
    - ``glm_stats/<folder>_zstat1.nii.gz`` and ``..._zstat2.nii.gz``.
    - ``glm_stats/<folder>_vox_p_tstat1.nii.gz`` and ``..._vox_p_tstat2.nii.gz``:
      uncorrected directional 1-p maps, analogous in display convention to
      ``randomise --uncorrp`` outputs.
    - ``glm_stats/groups.txt``, ``glm_stats/fsl_glm_params.txt``, and ``glm_stats/orientation.txt``.

Orientation and reruns:
    Some FSL versions write ``fsl_glm`` results in internal first-axis order
    while retaining the original affine. This is an AP flip for PIR CCFv3.
    The raw output is checked against the mask; if the mask is absent or
    ambiguous, a small synthetic GLM with the same geometry tests orientation.
    The final Z and 1-p maps retain the input voxel order and qform/sform.
    Existing analysis outputs are never reused: move glm_stats/ aside before
    rerunning. Extra FSL output options are not supported because those images
    would bypass orientation correction.

P-value convention:
    Each ``design_ttest2`` contrast is directional (one-sided). The ``vox_p``
    images contain 1-p, so:
        0.95 = p < 0.05
        0.99 = p < 0.01
    These are uncorrected parametric p-values. Apply FDR or another appropriate
    multiple-comparison correction before making whole-brain significance claims.

Usage:
------
    vstats_glm [-mas mask.nii.gz] [-k 0.05] [-a atlas/atlas_CCFv3_2020_30um.nii.gz] [-v]
               [--options <additional fsl_glm options>]

Examples:
---------
    vstats_glm -mas atlas/mask.nii.gz -k 0.05 -v

    vstats_glm -mas atlas/mask.nii.gz --options --demean

"""

import argparse
import csv
import tempfile
import shutil
import subprocess
import sys
from pathlib import Path
from rich import print
from rich.traceback import install

import nibabel as nib
import numpy as np
from scipy.special import ndtr

from unravel.core.help_formatter import RichArgumentParser, SuppressMetavar, SM
from unravel.core.config import Configuration
from unravel.core.utils import log_command, verbose_start_msg, verbose_end_msg


def parse_args():
    parser = RichArgumentParser(formatter_class=SuppressMetavar, add_help=False, docstring=__doc__)

    opts = parser.add_argument_group('Optional arguments')
    opts.add_argument(
        "-mas", "--mask",
        help="Path to mask.nii.gz. If omitted, fsl_glm is run without an explicit mask.",
        action=SM
    )
    opts.add_argument(
        "-k", "--kernel",
        help="Gaussian smoothing sigma in mm if > 0. Default: 0.",
        default=0,
        type=float,
        action=SM
    )
    opts.add_argument(
        "-a", "--atlas",
        help="Atlas copied to glm_stats/ for viewing. Default: atlas/atlas_CCFv3_2020_30um.nii.gz",
        default="atlas/atlas_CCFv3_2020_30um.nii.gz",
        action=SM
    )
    opts.add_argument(
        "-v", "--verbose",
        help="Stream FSL command output. Default: False.",
        action="store_true",
    )
    opts.add_argument(
        "-opt", "--options",
        help="Optional normalization/demeaning flags for fsl_glm; must be final argument.",
        nargs=argparse.REMAINDER,
        default=[],
    )

    return parser.parse_args()

# TODO: Remove -k arg, since that can be done with lr_avg or smooth

def run_command(command, verbose=False):
    """Run a command, optionally streaming combined stdout/stderr."""
    print(f"\n[bold]{' '.join(map(str, command))}[/bold]\n")

    if verbose:
        with subprocess.Popen(
            [str(x) for x in command],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1,
        ) as proc:
            assert proc.stdout is not None
            for line in proc.stdout:
                print(line, end="")
            if proc.wait() != 0:
                raise subprocess.CalledProcessError(proc.returncode, command)
    else:
        result = subprocess.run(
            [str(x) for x in command],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        if result.returncode:
            print(result.stdout, markup=False)
            result.check_returncode()


def match_images():
    """Return sorted input NIfTI files in the current directory."""
    return sorted(Path.cwd().glob("*.nii.gz"))


def group_from_filename(path):
    """Use the text before the first underscore as the group name."""
    return path.name.split("_", 1)[0]


def get_groups_info(images):
    """Return insertion-ordered {group: [files]} based on sorted image order."""
    groups = {}
    for image in images:
        group = group_from_filename(image)
        groups.setdefault(group, []).append(image)
    return groups


def create_design_ttest2(stats_dir, group1_n, group2_n, verbose=False):
    """Create design.mat and design.con for a two-group unpaired t-test."""
    design_prefix = stats_dir / "design"
    run_command(
        ["design_ttest2", design_prefix, str(group1_n), str(group2_n)],
        verbose=verbose,
    )


def merge_images(images, merged_file, verbose=False):
    """Merge 3D subject images into one 4D file."""
    print("\n    Merging *.nii.gz in this order:")
    for image in images:
        print(f"    {image.name}")

    run_command(
        ["fslmerge", "-t", merged_file, *images],
        verbose=verbose,
    )


def smooth_image(merged_file, kernel, verbose=False):
    """Smooth 4D merged data with fslmaths -s; return GLM input path."""
    if kernel <= 0:
        return merged_file

    kernel_in_um = int(round(kernel * 1000))
    smoothed_file = merged_file.with_name(f"all_s{kernel_in_um}.nii.gz")

    run_command(
        ["fslmaths", merged_file, "-s", str(kernel), smoothed_file],
        verbose=verbose,
    )
    return smoothed_file


# Small tolerance for rounding of NIfTI spatial transforms (mm).
AFFINE_ATOL = 1e-4


def same_affine(a, b):
    return np.allclose(a, b, rtol=0, atol=AFFINE_ATOL)


def check_geometry(img, reference, label, ndim=None):
    """Reject incompatible grids or conflicting active qform/sform transforms."""
    if ndim is not None and img.ndim != ndim:
        raise ValueError(f"{label}: expected {ndim}D, got {img.shape}.")
    if img.shape[:3] != reference.shape[:3]:
        raise ValueError(f"{label}: spatial shape differs from the first input.")
    if not same_affine(img.affine, reference.affine):
        raise ValueError(f"{label}: affine differs from the first input.")
    det = np.linalg.det(img.affine[:3, :3])
    if not np.isfinite(det) or det == 0:
        raise ValueError(f"{label}: singular or invalid affine.")
    q, qc = img.get_qform(coded=True)
    s, sc = img.get_sform(coded=True)
    if not (qc or sc):
        raise ValueError(f"{label}: no active NIfTI qform or sform.")
    if qc and sc and not same_affine(q, s):
        raise ValueError(f"{label}: active qform and sform disagree.")
    # Handedness must agree even if the affine tolerance is satisfied.
    if np.sign(det) != np.sign(np.linalg.det(reference.affine[:3, :3])):
        raise ValueError(f"{label}: affine handedness differs from the first input.")


def save_stat(data, path, source, reference):
    """Write float32 statistics with original input geometry, atomically."""
    hdr = source.header.copy()
    hdr.set_data_dtype(np.float32)
    out = nib.Nifti1Image(np.asarray(data, dtype=np.float32), reference.affine, hdr)
    # Explicitly preserve both spatial transforms and their codes.
    out.set_qform(reference.get_qform(), int(reference.header['qform_code']))
    out.set_sform(reference.get_sform(), int(reference.header['sform_code']))
    out.header.set_slope_inter(1, 0)
    tmp = path.with_name(f".tmp_{path.name}")
    try:
        nib.save(out, tmp)
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def mask_orientation(data, mask):
    """Return decision and support overlap; never guess if ambiguous."""
    active = np.any(np.isfinite(data) & (data != 0), axis=3)
    n = np.count_nonzero(active)
    if not n:
        return None, None, None
    normal = np.count_nonzero(active & mask) / n
    flipped = np.count_nonzero(active & mask[::-1, ...]) / n
    if normal == 1 and flipped < 1:
        return False, normal, flipped
    if flipped == 1 and normal < 1:
        return True, normal, flipped
    if normal < 1 and flipped < 1:
        raise ValueError(
            "GLM statistics extend outside both possible mask orientations "
            f"(original {normal:.4%}; reversed {flipped:.4%})."
        )
    return None, normal, flipped


def probe_glm_orientation(workdir, reference, design_dir, n1, n2, use_mask,
                          verbose=False):
    """Test this FSL installation with a known asymmetric group effect.

    Uses the same spatial transforms, group sizes and design as the real GLM.
    It does not touch the real subject images or assume a particular FSL version.
    """
    shape = (6, 3, 2)
    # Deliberately opposite signs at the two ends of voxel axis 0.
    effect = np.array([-4, -3, -2, 2, 3, 4], dtype=np.float32)[:, None, None, None]
    # Nonzero within-group variance; both groups have centered residuals.
    a = np.linspace(-0.5, 0.5, n1, dtype=np.float32)
    b = np.linspace(-0.5, 0.5, n2, dtype=np.float32)
    data = np.empty((*shape, n1 + n2), dtype=np.float32)
    data[..., :n1] = 10 + effect + a
    data[..., n1:] = 10 + b
    probe = workdir / "probe_input.nii.gz"
    probe_z = workdir / "probe_z.nii.gz"
    save_stat(data, probe, reference, reference)
    command = ["fsl_glm", "-i", probe,
               "-d", design_dir / "design.mat", "-c", design_dir / "design.con",
               f"--out_z={probe_z}"]
    if use_mask:
        probe_mask = workdir / "probe_mask.nii.gz"
        save_stat(np.ones(shape, dtype=np.float32), probe_mask, reference, reference)
        command.extend(["-m", probe_mask])
    run_command(command, verbose=verbose)
    img = nib.load(probe_z)
    if img.shape != (*shape, 2) or not same_affine(img.affine, reference.affine):
        raise ValueError("Orientation probe returned unexpected shape or affine.")
    z = np.asarray(img.dataobj)
    expected = np.broadcast_to(np.sign(effect[..., 0]), shape)
    if not np.all(np.isfinite(z)):
        raise ValueError("Orientation probe returned nonfinite Z-statistics.")
    observed = np.sign(z)
    if np.array_equal(observed[..., 0], expected) and np.array_equal(observed[..., 1], -expected):
        return False
    if np.array_equal(observed[..., 0], expected[::-1]) and np.array_equal(observed[..., 1], -expected[::-1]):
        return True
    raise ValueError("Orientation probe could not establish the voxel order.")


def correct_glm_orientation(raw_file, z_file, reference, mask, workdir,
                            n1, n2, verbose=False):
    """Correct the raw GLM array exactly once, before producing derived maps."""
    img = nib.load(raw_file)
    check_geometry(img, reference, raw_file.name, ndim=4)
    if img.shape[3] != 2:
        raise ValueError(f"Expected two GLM contrasts, got {img.shape[3]}.")
    data = np.asarray(img.dataobj, dtype=np.float32)
    decision = None
    normal = flipped = None
    if mask is not None:
        decision, normal, flipped = mask_orientation(data, mask)
        if normal is not None:
            print(f"    Original mask overlap:   {normal:.4%}")
            print(f"    Axis-0 flip mask overlap: {flipped:.4%}")
    if decision is None:
        print("    Mask orientation unavailable/ambiguous; running synthetic GLM probe.")
        decision = probe_glm_orientation(
            workdir, reference, z_file.parent, n1, n2, mask is not None, verbose
        )
        method = "synthetic GLM probe"
    else:
        method = "mask overlap"
    if decision:
        axis = nib.aff2axcodes(reference.affine)[0]
        print(f"[yellow]    Correcting GLM voxel-axis 0 flip ({axis}).[/yellow]")
        data = data[::-1, ...]
    else:
        print("    GLM voxel orientation verified; no flip needed.")
    if mask is not None:
        active = np.any(np.isfinite(data) & (data != 0), axis=3)
        if np.any(active & ~mask):
            raise ValueError("Corrected GLM statistics extend outside the input mask.")
    save_stat(data, z_file, img, reference)
    (z_file.parent / "orientation.txt").write_text(
        f"Input orientation: {nib.aff2axcodes(reference.affine)}\n"
        f"Affine determinant: {np.linalg.det(reference.affine[:3, :3])}\n"
        f"Validation method: {method}\n"
        f"Raw original mask overlap: {normal}\n"
        f"Raw reversed mask overlap: {flipped}\n"
        f"Axis 0 reversed: {decision}\n"
        "Final Z maps saved in original input voxel orientation.\n"
    )


def split_zstat_4d(z_file, output_prefix, reference):
    """Generate split Z-stat and directional 1-p maps from corrected Z data."""
    img = nib.load(z_file)
    check_geometry(img, reference, z_file.name, ndim=4)
    if img.shape[3] != 2:
        raise ValueError(f"Expected two contrasts, got {img.shape[3]}.")
    for index in range(2):
        z = np.asarray(img.dataobj[..., index], dtype=np.float32)
        z_out = output_prefix.parent / f"{output_prefix.name}_zstat{index + 1}.nii.gz"
        p_out = output_prefix.parent / f"{output_prefix.name}_vox_p_tstat{index + 1}.nii.gz"
        save_stat(z, z_out, img, reference)
        # Normal CDF = 1 - upper-tail p; Z=0 maps to 0.5, including background.
        save_stat(ndtr(z), p_out, img, reference)


def copy_if_available(source, stats_dir, label):
    """Copy a mask/atlas to glm_stats/ if it exists."""
    if not source:
        return None

    source = Path(source)
    if not source.exists():
        print(f"\n    [yellow]{label} not found: {source}. Skipping copy.[/yellow]\n")
        return None

    destination = stats_dir / source.name
    if not destination.exists():
        shutil.copy2(source, destination)
    return source


@log_command
def main():
    install()
    args = parse_args()
    Configuration.verbose = args.verbose
    verbose_start_msg()

    cwd = Path.cwd()
    stats_dir = cwd / "glm_stats"
    if stats_dir.exists() and any(stats_dir.iterdir()):
        sys.exit(
            "Error: glm_stats/ is not empty. Existing outputs will not be reused.\n"
            "Move glm_stats/ aside before rerunning; corrected results need no rerun."
        )

    # Reject extra options that could bypass geometry correction or replace core inputs.
    for opt in args.options:
        key = opt.split("=", 1)[0]
        if key not in ("--demean", "--des_norm", "--dat_norm", "--vn"):
            sys.exit(f"Unsupported extra GLM option: {opt}. Only normalization/demeaning flags are allowed.")

    if not np.isfinite(args.kernel) or args.kernel < 0:
        sys.exit("Error: smoothing sigma must be finite and nonnegative.")
    images = match_images()

    groups = get_groups_info(images)
    group_names = list(groups)

    if len(group_names) != 2:
        group_summary = ", ".join(f"{g} (n={len(groups[g])})" for g in group_names)
        sys.exit(
            "Error: This fsl_glm alternative currently supports exactly two groups.\n"
            f"Detected: {group_summary}"
        )

    group1, group2 = group_names
    group1_n = len(groups[group1])
    group2_n = len(groups[group2])

    if min(group1_n, group2_n) < 2:
        sys.exit("Error: at least two images per group are required.")

    reference = nib.load(images[0])
    for path in images:
        check_geometry(nib.load(path), reference, path.name, ndim=3)
    mask = None
    if args.mask:
        mask_img = nib.load(args.mask)
        check_geometry(mask_img, reference, args.mask, ndim=3)
        mask_data = np.asarray(mask_img.dataobj)
        if not np.all(np.isfinite(mask_data)) or not np.all((mask_data == 0) | (mask_data == 1)):
            raise ValueError("The mask must contain only 0 and 1.")
        mask = mask_data > 0
        if not np.any(mask):
            raise ValueError("The mask is empty.")
    if args.atlas and Path(args.atlas).exists():
        check_geometry(nib.load(args.atlas), reference, args.atlas, ndim=3)
    stats_dir.mkdir(exist_ok=True)

    print(f"\n    Group 1: {group1}, N={group1_n}")
    print(f"    Group 2: {group2}, N={group2_n}")
    print(f"    zstat1 / vox_p_tstat1: {group1} > {group2}")
    print(f"    zstat2 / vox_p_tstat2: {group2} > {group1}\n")

    # Save exact merge/group order.
    order_csv = stats_dir / "merged_image_order.csv"
    with order_csv.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["index", "group", "filename"])
        for i, image in enumerate(images):
            writer.writerow([i, group_from_filename(image), image.name])

    # Copy viewing/support files.
    mask_path = copy_if_available(args.mask, stats_dir, "Mask")
    copy_if_available(args.atlas, stats_dir, "Atlas")

    # Merge and optionally smooth.
    merged_file = stats_dir / "all.nii.gz"
    merge_images(images, merged_file, verbose=args.verbose)
    glm_input = smooth_image(merged_file, args.kernel, verbose=args.verbose)
    check_geometry(nib.load(glm_input), reference, str(glm_input), ndim=4)
    if nib.load(glm_input).shape[3] != len(images):
        raise ValueError("Merged input volume count differs from the design.")

    # Create t-test design.
    create_design_ttest2(
        stats_dir,
        group1_n,
        group2_n,
        verbose=args.verbose,
    )

    output_prefix = stats_dir / cwd.name
    z_file = stats_dir / f"{cwd.name}_z.nii.gz"

    # Save a simple human-readable analysis log.
    groups_file = stats_dir / "groups.txt"
    groups_file.write_text(
        f"Group 1 and N: {group1} {group1_n}\n"
        f"Group 2 and N: {group2} {group2_n}\n"
        f"*stat1: {group1} > {group2}\n"
        f"*stat2: {group2} > {group1}\n"
    )

    # Raw output lives in a temporary directory; only validated maps are published.
    with tempfile.TemporaryDirectory(prefix=".glm_raw_", dir=stats_dir) as tmp:
        workdir = Path(tmp)
        raw_file = workdir / z_file.name
        command = [
            "fsl_glm", "-i", glm_input,
            "-d", stats_dir / "design.mat",
            "-c", stats_dir / "design.con",
            f"--out_z={raw_file}",
        ]
        if mask_path is not None:
            command.extend(["-m", mask_path])
        command.extend(args.options)

        params_file = stats_dir / "fsl_glm_params.txt"
        params_file.write_text(
            f"Input: {glm_input}\n"
            f"Mask: {mask_path if mask_path else 'None'}\n"
            f"Kernel_mm: {args.kernel}\n"
            f"Group1: {group1} n={group1_n}\n"
            f"Group2: {group2} n={group2_n}\n"
            f"Command: {' '.join(map(str, command))}\n"
            f"Final corrected Z output: {z_file}\n"
        )
        run_command(command, verbose=args.verbose)
        correct_glm_orientation(raw_file, z_file, reference, mask, workdir,
                                group1_n, group2_n, args.verbose)

    split_zstat_4d(z_file, output_prefix, reference)

    print("\n[bold green]fsl_glm finished.[/bold green]")
    print(f"    Output directory: {stats_dir}")
    print(f"    Contrast 1: {group1} > {group2}")
    print(f"    Contrast 2: {group2} > {group1}")
    print("    vox_p maps are uncorrected 1-p maps: 0.95 = p < 0.05.")
    print("    Apply FDR or another multiple-comparison correction for whole-brain inference.\n")


    verbose_end_msg()

if __name__ == '__main__':
    main()
