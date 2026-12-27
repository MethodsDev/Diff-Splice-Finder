#!/usr/bin/env python3

"""
Main pipeline orchestrator for differential splicing analysis.

Coordinates the full workflow:
1. Load intron count matrix
2. Load or compute splice-plus-retained depth for PSI and model inputs
3. Filter introns by count, splice-plus-retained depth, and pre-test delta PSI thresholds
4. Run the selected statistical model
5. Add PSI summaries to model results
"""

import sys
import os
import argparse
import logging
import subprocess
import concurrent.futures
import glob
import shlex
import re
import json
import pandas as pd
import numpy as np

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s : %(levelname)s : %(message)s",
    datefmt="%H:%M:%S",
    stream=sys.stdout,
)
logger = logging.getLogger(__name__)

# Release version. Keep in sync with Docker/VERSION.txt (checked by Docker/build_docker.sh)
# and record each release in CHANGELOG.txt.
VERSION = "0.1.0"


def get_git_commit():
    """Return the short git commit of this checkout, or None outside a git checkout."""
    try:
        out = subprocess.run(
            ["git", "-C", os.path.dirname(os.path.abspath(__file__)), "rev-parse", "--short", "HEAD"],
            capture_output=True, text=True, timeout=10,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    if out.returncode != 0:
        return None
    return out.stdout.strip() or None

MATRIX_METADATA_COLS = {
    "intron_info",
    "donor_cluster",
    "acceptor_cluster",
    "gene_name",
    "intron_status",
    "overlapping_genes",
    "donor_cluster_size",
    "acceptor_cluster_size",
    "both_splice_sites_singleton",
    "offset_mode",
    "offset_source",
    "model_denominator_mode",
    "psi_denominator_mode",
    "count_unit",
    "site_depth_fallback_used",
    "delta_PSI",
}

OFFSET_MODE_SPECS = {
    "splice_plus_retained": {
        "denominator_key": "max_splice_plus_retained_depth",
        "model_denominator_label": "splice_plus_retained",
        "psi_denominator_label": "splice_plus_retained",
        "stat_engine": "edgeR",
        "requires_gtf": False,
    },
    "splice_vs_rest": {
        # Same input matrix as splice_plus_retained; svr denominator is computed
        # inside the pipeline from gene-total junction counts + local spr remainder.
        "denominator_key": "max_splice_plus_retained_depth",
        "model_denominator_label": "splice_vs_rest",
        "psi_denominator_label": "splice_plus_retained",
        "stat_engine": "edgeR",
        "requires_gtf": True,
    },
}


# Defaults that --single_cell applies unless the option is given on the command line
SC_DEFAULTS = {
    "intx_engine": "betabinom",
    "min_intron_count": 3,
    "min_intron_samples": 1,
    "min_offset_depth": 1,
    "min_offset_samples": 3,
}


def apply_fdr_strata(intron_results_file, strata_file, fdr_threshold, min_logFC):
    """Replace FDR by BH within a priori strata (chrom, start, end, stratum); keep FDR_unstratified."""
    from statsmodels.stats.multitest import multipletests
    res = pd.read_csv(intron_results_file, sep="\t")
    st = pd.read_csv(strata_file, sep="\t", dtype={"chrom": str})
    need = {"chrom", "start", "end", "stratum"}
    if need - set(st.columns):
        raise ValueError(f"--fdr_strata needs columns {sorted(need)}")
    lookup = dict(zip(zip(st.chrom.astype(str), st.start.astype(int), st.end.astype(int)), st.stratum.astype(str)))
    coords = res["intron_id"].astype(str).str.split("^").str[0]
    chrom = coords.str.rsplit(":", n=1).str[0]
    se = coords.str.rsplit(":", n=1).str[1].str.split("-")
    keys = zip(chrom, se.str[0].astype(int), se.str[1].astype(int))
    res["fdr_stratum"] = [lookup.get(k, "other") for k in keys]
    if "FDR_unstratified" not in res.columns:
        res["FDR_unstratified"] = res["FDR"]
    fdr = np.full(len(res), np.nan)
    for name, idx in res.groupby("fdr_stratum").indices.items():
        p = res["PValue"].values[idx].astype(float)
        m = ~np.isnan(p)
        if m.any():
            q = np.full(len(idx), np.nan)
            q[m] = multipletests(p[m], method="fdr_bh")[1]
            fdr[idx] = q
        logger.info(f"FDR stratum {name}: {int(m.sum())} tested, {int(np.nansum(fdr[idx] < fdr_threshold))} with FDR < {fdr_threshold}")
    res["FDR"] = fdr
    res["significant"] = (res["FDR"] < fdr_threshold).fillna(False) & (res["logFC"].abs() >= min_logFC)
    res.to_csv(intron_results_file, sep="\t", index=False, na_rep="NA")
    return intron_results_file


def file_exists_and_valid(filepath):
    """
    Check if a file exists and is non-empty.
    
    Args:
        filepath: Path to check
        
    Returns:
        True if file exists and has size > 0
    """
    return os.path.exists(filepath) and os.path.getsize(filepath) > 0


def file_is_current(output_path, input_paths):
    """
    Return True if output_path exists and is newer than all existing input_paths.
    """
    if not file_exists_and_valid(output_path):
        return False

    output_mtime = os.path.getmtime(output_path)
    for input_path in input_paths:
        if input_path and os.path.exists(input_path) and os.path.getmtime(input_path) > output_mtime:
            return False
    return True


def sanitize_filename_token(value):
    """
    Convert a sample identifier into a conservative filename token.
    """
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value)).strip("_")


def run_command(cmd, description, skip_if_exists=None):
    """
    Run a shell command and handle errors.
    
    Args:
        cmd: Command string or list
        description: Description for logging
        skip_if_exists: Optional path to check; if exists, skip command
        
    Returns:
        Result object or None if skipped
    """
    # Check if we should skip this step
    if skip_if_exists and file_exists_and_valid(skip_if_exists):
        logger.info(f"=== {description} ===")
        logger.info(f"SKIPPING - Output already exists: {skip_if_exists}")
        return None
    
    logger.info(f"=== {description} ===")
    logger.info(f"Command: {' '.join(cmd) if isinstance(cmd, list) else cmd}")
    
    # Run command with real-time output to terminal
    process = subprocess.Popen(
        cmd,
        shell=isinstance(cmd, str),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1
    )
    
    # Stream output in real-time
    output_lines = []
    for line in process.stdout:
        print(line, end='', flush=True)  # Print to terminal in real-time
        output_lines.append(line)
    
    process.wait()
    
    if process.returncode != 0:
        logger.error(f"Command failed with return code {process.returncode}")
        raise RuntimeError(f"Failed: {description}")
    
    # Create a result object similar to subprocess.run
    class Result:
        def __init__(self, returncode, stdout):
            self.returncode = returncode
            self.stdout = stdout
            self.stderr = ""
    
    return Result(process.returncode, ''.join(output_lines))


def run_commands_parallel(jobs, n_jobs):
    """
    Run (cmd, description, skip_if_exists) jobs with up to n_jobs at a time.
    """
    if n_jobs <= 1 or len(jobs) <= 1:
        for cmd, description, skip_if_exists in jobs:
            run_command(cmd, description, skip_if_exists=skip_if_exists)
        return
    with concurrent.futures.ThreadPoolExecutor(max_workers=n_jobs) as pool:
        futures = [
            pool.submit(run_command, cmd, description, skip_if_exists)
            for cmd, description, skip_if_exists in jobs
        ]
        for future in concurrent.futures.as_completed(futures):
            future.result()


def parse_contrast(contrast):
    """
    Parse the single supported contrast format: GroupA,GroupB.
    """
    if not contrast:
        raise ValueError("--contrast is required")

    parts = [part.strip() for part in contrast.split(",", 1)]
    if len(parts) != 2 or not all(parts):
        raise ValueError("--contrast must be in format 'GroupA,GroupB'")

    group1, group2 = parts
    if ";" in group1 or ";" in group2:
        raise ValueError("Only individual contrasts are supported; do not use semicolon-separated groups")

    return group1, group2


def normalize_intx_engine(value):
    """
    Normalize interaction engine names for the command line.
    """
    normalized = str(value).strip().lower().replace("_", "").replace("-", "")
    if normalized == "edger":
        return "edgeR"
    if normalized == "dexseq":
        return "DEXSeq"
    if normalized in ("betabinom", "betabinomial", "bb"):
        return "betabinom"
    raise argparse.ArgumentTypeError("--intx_engine must be 'edgeR', 'DEXSeq' or 'betabinom'")


def get_sample_columns(df):
    """
    Identify sample columns in a count matrix.
    """
    return [col for col in df.columns if col not in MATRIX_METADATA_COLS]


def load_and_align_counts_offsets(matrix_file, site_depth_offsets_file, samples_file, group_col):
    """
    Load count/offset matrices and subset both to samples listed in metadata.
    """
    logger.info(f"Loading intron count matrix from {matrix_file}")
    counts_df = pd.read_csv(matrix_file, sep="\t", index_col=0)
    sample_cols = get_sample_columns(counts_df)
    if not sample_cols:
        raise ValueError(f"No sample columns found in count matrix: {matrix_file}")

    logger.info(f"Loading denominator matrix from {site_depth_offsets_file}")
    offsets_df = pd.read_csv(site_depth_offsets_file, sep="\t", index_col=0)

    logger.info(f"Loading sample metadata from {samples_file}")
    samples_df = pd.read_csv(samples_file, sep="\t", comment="#")
    required_cols = {"sample_id", group_col}
    missing_cols = required_cols - set(samples_df.columns)
    if missing_cols:
        raise ValueError(
            f"Sample metadata must contain columns: {', '.join(sorted(required_cols))}; "
            f"missing: {', '.join(sorted(missing_cols))}"
        )

    samples_df = samples_df.copy()
    samples_df["sample_id"] = samples_df["sample_id"].astype(str)
    samples_df[group_col] = samples_df[group_col].astype(str)

    metadata_samples = [
        sample_id for sample_id in samples_df["sample_id"].tolist()
        if sample_id and sample_id.lower() != "nan"
    ]
    missing_count_samples = [sample for sample in metadata_samples if sample not in sample_cols]
    missing_offset_samples = [sample for sample in metadata_samples if sample not in offsets_df.columns]
    if missing_count_samples:
        raise ValueError(
            "Samples from metadata missing in count matrix: "
            + ", ".join(missing_count_samples[:10])
        )
    if missing_offset_samples:
        raise ValueError(
            "Samples from metadata missing in denominator matrix: "
            + ", ".join(missing_offset_samples[:10])
        )

    missing_introns = counts_df.index.difference(offsets_df.index)
    if len(missing_introns) > 0:
        raise ValueError(
            "Site-depth offsets are missing introns from count matrix: "
            + ", ".join(missing_introns[:5])
            + ("..." if len(missing_introns) > 5 else "")
        )

    counts_df = counts_df.loc[:, metadata_samples].apply(pd.to_numeric, errors="coerce").fillna(0)
    offsets_df = offsets_df.loc[counts_df.index, metadata_samples].apply(pd.to_numeric, errors="coerce").fillna(0)

    logger.info(f"Using {len(counts_df)} introns and {len(metadata_samples)} samples")
    return counts_df, offsets_df, samples_df, metadata_samples


def build_basic_intron_annotations(intron_ids):
    """
    Build annotation columns that do not require clustering.
    """
    util_dir = os.path.join(os.path.dirname(__file__), "util")
    sys.path.insert(0, util_dir)
    from cluster_introns import parse_intron_id

    records = []
    for intron_id in intron_ids:
        info = parse_intron_id(intron_id)
        records.append(
            {
                "intron_id": intron_id,
                "chr": info["chr"],
                "start": info["start"],
                "end": info["end"],
                "strand": info["strand"],
                "donor": info["donor"],
                "acceptor": info["acceptor"],
                "splice_pair": info["splice_pair"],
                "splice_flag": info["flag"],
            }
        )

    return pd.DataFrame.from_records(records, index=intron_ids)


INTRON_ANNOTATION_COLUMNS = (
    "intron_id",
    "gene_name",
    "intron_status",
    "overlapping_genes",
)
INTRON_ANNOTATION_STATUSES = {"known", "novel", "unknown"}


def load_intron_annotations(annotation_file, matrix_intron_ids):
    """Load and strictly validate a matrix-aligned annotation artifact."""
    annotation_df = pd.read_csv(
        annotation_file,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    missing_columns = set(INTRON_ANNOTATION_COLUMNS) - set(annotation_df.columns)
    if missing_columns:
        raise ValueError(
            "Intron annotation file is missing required columns: "
            + ", ".join(sorted(missing_columns))
        )

    annotation_ids = annotation_df["intron_id"].tolist()
    duplicate_mask = annotation_df["intron_id"].duplicated(keep=False)
    if duplicate_mask.any():
        duplicates = annotation_df.loc[duplicate_mask, "intron_id"].drop_duplicates().tolist()
        raise ValueError(
            "Intron annotation IDs must be unique; duplicates: "
            + ", ".join(duplicates[:5])
        )

    matrix_ids = [str(intron_id) for intron_id in matrix_intron_ids]
    if annotation_ids != matrix_ids:
        annotation_set = set(annotation_ids)
        matrix_set = set(matrix_ids)
        missing_ids = [intron_id for intron_id in matrix_ids if intron_id not in annotation_set]
        extra_ids = [intron_id for intron_id in annotation_ids if intron_id not in matrix_set]
        if missing_ids or extra_ids:
            details = []
            if missing_ids:
                details.append("missing: " + ", ".join(missing_ids[:5]))
            if extra_ids:
                details.append("extra: " + ", ".join(extra_ids[:5]))
            raise ValueError(
                "Intron annotation IDs do not exactly match the matrix ("
                + "; ".join(details)
                + ")"
            )
        raise ValueError("Intron annotation IDs are reordered relative to the matrix")

    invalid_statuses = sorted(
        set(annotation_df["intron_status"]) - INTRON_ANNOTATION_STATUSES
    )
    if invalid_statuses:
        raise ValueError(
            "Intron annotation file contains invalid intron_status values: "
            + ", ".join(repr(value) for value in invalid_statuses)
        )

    for row_number, row in enumerate(annotation_df.itertuples(index=False), start=2):
        gene_name = row.gene_name
        status = row.intron_status
        overlapping = row.overlapping_genes
        if not gene_name or not overlapping:
            raise ValueError(
                f"Intron annotation row {row_number} must use '.' for missing gene values"
            )
        if status == "unknown":
            if gene_name != "." or overlapping != ".":
                raise ValueError(
                    f"Unknown intron annotation row {row_number} must use '.' gene placeholders"
                )
            continue
        if (gene_name == ".") != (overlapping == "."):
            raise ValueError(
                f"Intron annotation row {row_number} has inconsistent gene placeholders"
            )
        if overlapping == ".":
            continue
        genes = overlapping.split(",")
        if any(not gene or gene == "." for gene in genes):
            raise ValueError(f"Intron annotation row {row_number} has invalid gene values")
        if genes != sorted(set(genes)) or gene_name != genes[0]:
            raise ValueError(
                f"Intron annotation row {row_number} must contain sorted, unique genes "
                "with gene_name equal to the first overlapping gene"
            )

    return annotation_df.loc[:, list(INTRON_ANNOTATION_COLUMNS)].set_index("intron_id")


def add_gene_annotations(annotation_df, gtf_file=None, intron_annotations_file=None):
    """Add gene columns from a validated artifact or, otherwise, from a GTF."""
    if intron_annotations_file:
        logger.info(f"Loading intron annotations from {intron_annotations_file}")
        cached_df = load_intron_annotations(intron_annotations_file, annotation_df.index)
        annotation_df[["gene_name", "intron_status", "overlapping_genes"]] = cached_df.loc[
            annotation_df.index,
            ["gene_name", "intron_status", "overlapping_genes"],
        ]
        return annotation_df

    if not gtf_file:
        annotation_df["gene_name"] = "."
        annotation_df["intron_status"] = "unknown"
        annotation_df["overlapping_genes"] = "."
        return annotation_df

    util_dir = os.path.join(os.path.dirname(__file__), "util")
    sys.path.insert(0, util_dir)
    from integrate_results import parse_gtf_file, parse_intron_id, build_gene_index, find_overlapping_genes

    logger.info(f"Annotating introns with genes from {gtf_file}")
    gene_map, annotated_introns, transcript_genes, transcript_exons, intron_gene_map = parse_gtf_file(gtf_file)
    gene_index = build_gene_index(gene_map, transcript_genes, transcript_exons)

    gene_names = []
    intron_statuses = []
    overlapping_values = []
    for intron_id in annotation_df.index:
        coords = parse_intron_id(intron_id)
        if coords is None:
            gene_names.append(".")
            intron_statuses.append("unknown")
            overlapping_values.append(".")
            continue

        intron_statuses.append("known" if coords in annotated_introns else "novel")
        overlapping = find_overlapping_genes(coords, gene_index, intron_gene_map)
        if overlapping:
            gene_names.append(overlapping[0])
            overlapping_values.append(",".join(overlapping))
        else:
            gene_names.append(".")
            overlapping_values.append(".")

    annotation_df["gene_name"] = gene_names
    annotation_df["intron_status"] = intron_statuses
    annotation_df["overlapping_genes"] = overlapping_values
    logger.info(
        f"Gene annotation complete: known={sum(x == 'known' for x in intron_statuses)}, "
        f"novel={sum(x == 'novel' for x in intron_statuses)}, "
        f"with_genes={sum(x != '.' for x in gene_names)}"
    )
    return annotation_df


def compute_site_depth_psi_values(counts_df, offsets_df, samples_df, group_col, contrast):
    """
    Compute per-sample PSI and group-level delta PSI from selected denominators.
    """
    group1, group2 = parse_contrast(contrast)
    groups = set(samples_df[group_col].astype(str))
    missing_groups = [group for group in (group1, group2) if group not in groups]
    if missing_groups:
        raise ValueError(
            "Contrast groups not found in sample metadata: "
            + ", ".join(missing_groups)
            + f". Available groups: {', '.join(sorted(groups))}"
        )

    sample_cols = list(counts_df.columns)
    psi_df = pd.DataFrame(index=counts_df.index)
    for sample in sample_cols:
        psi_df[f"{sample}_PSI"] = np.where(
            offsets_df[sample] > 0,
            counts_df[sample] / offsets_df[sample],
            0.0,
        )

    for group in samples_df[group_col].dropna().astype(str).unique():
        group_samples = samples_df.loc[samples_df[group_col].astype(str) == group, "sample_id"].astype(str).tolist()
        group_psi_cols = [f"{sample}_PSI" for sample in group_samples if f"{sample}_PSI" in psi_df.columns]
        if group_psi_cols:
            psi_df[f"{group}_mean_PSI"] = psi_df[group_psi_cols].mean(axis=1)
            psi_df[f"{group}_median_PSI"] = psi_df[group_psi_cols].median(axis=1)
            psi_df[f"{group}_std_PSI"] = psi_df[group_psi_cols].std(axis=1)

    psi_df["delta_PSI"] = psi_df[f"{group1}_mean_PSI"] - psi_df[f"{group2}_mean_PSI"]
    logger.info(f"Computed delta_PSI for contrast: {group1} - {group2}")
    return psi_df


def prepare_site_depth_edgeR_inputs(
    matrix_file,
    site_depth_offsets_file,
    samples_file,
    output_dir,
    filter_params,
    edgeR_params,
    gtf_file=None,
    intron_annotations_file=None,
    force_rerun=False,
    offset_mode_label="site_depth",
    model_denominator_label="site_depth",
    psi_denominator_label="site_depth",
    stat_mode_label="offset",
    count_unit_label="read",
):
    """
    Filter/report with SPR denominators and prepare mode-specific model inputs.
    """
    output_prefix = os.path.join(output_dir, "edgeR_input")
    output_files = {
        "counts": f"{output_prefix}.counts.tsv",
        "offsets": f"{output_prefix}.offsets.tsv",
        "annotations": f"{output_prefix}.annotations.tsv",
        "raw_offsets": os.path.join(output_dir, "site_depth_offsets.filtered.tsv"),
        "filtered_matrix": os.path.join(output_dir, "introns_filtered.tsv"),
        "psi": os.path.join(output_dir, "psi.psi_values.tsv"),
        "params": f"{output_prefix}.filter_params.json",
    }

    input_paths = [
        matrix_file,
        site_depth_offsets_file,
        samples_file,
        gtf_file,
        intron_annotations_file,
    ]
    params_record = {
        "filter_params": filter_params,
        "edgeR_params": {
            "group_col": edgeR_params.get("group_col"),
            "contrast": edgeR_params.get("contrast"),
        },
        "gtf_file": gtf_file,
        "intron_annotations_file": intron_annotations_file,
        "offset_mode_label": offset_mode_label,
        "model_denominator_label": model_denominator_label,
        "psi_denominator_label": psi_denominator_label,
        "count_unit_label": count_unit_label,
        "stat_mode_label": stat_mode_label,
    }
    params_match = False
    if file_exists_and_valid(output_files["params"]):
        try:
            with open(output_files["params"], "rt") as params_fh:
                params_match = json.load(params_fh) == params_record
        except Exception:
            params_match = False

    all_exist = all(file_is_current(path, input_paths) for key, path in output_files.items() if key != "params")
    if not force_rerun and all_exist and params_match:
        logger.info("=== Preparing model inputs ===")
        logger.info("SKIPPING - All model input files already exist")
        return output_files

    counts_df, offsets_df, samples_df, sample_cols = load_and_align_counts_offsets(
        matrix_file,
        site_depth_offsets_file,
        samples_file,
        edgeR_params["group_col"],
    )
    # PSI, delta-PSI, and all pre-test denominator filtering always use the
    # splice-plus-retained input denominator. Model offsets may be transformed
    # below for splice_vs_rest without changing those shared eligibility values.
    psi_offsets_df = offsets_df.copy()

    annotations_df = build_basic_intron_annotations(counts_df.index)
    annotations_df = add_gene_annotations(
        annotations_df,
        gtf_file=gtf_file,
        intron_annotations_file=intron_annotations_file,
    )
    annotations_df["offset_mode"] = offset_mode_label
    annotations_df["model_denominator_mode"] = model_denominator_label
    annotations_df["psi_denominator_mode"] = psi_denominator_label
    annotations_df["count_unit"] = count_unit_label
    annotations_df["offset_source"] = model_denominator_label

    # For splice_vs_rest, replace the spr denominator with the gene-scoped denominator:
    #   D^svr = gene_total_junction_count + max(0, D^spr - Y_i)
    # where gene_total = sum of all intron counts in gene(i), and the second term
    # is the local spr remainder (competing splices at this site + retained depth).
    # Ungrouped introns (no gene assignment) naturally fall back to splice_plus_retained
    # because their singleton gene_total == Y_i, so D^svr == D^spr.
    if offset_mode_label == "splice_vs_rest":
        gene_labels = annotations_df["gene_name"].copy()
        no_gene = gene_labels.eq(".") | gene_labels.isna()
        # Give ungrouped introns a unique singleton group using their own index
        gene_labels[no_gene] = counts_df.index[no_gene]
        annotations_df.loc[no_gene, "offset_source"] = "splice_plus_retained"
        # Per-gene total junction counts across all samples
        gene_totals = counts_df.groupby(gene_labels).transform("sum")
        # Local spr remainder: D^spr - Y_i, clamped >= 0
        spr_local_other = (offsets_df - counts_df).clip(lower=0)
        # D^svr = gene_total + spr_local_other
        offsets_df = (gene_totals + spr_local_other).astype(float)
        n_with_gene = int((~no_gene).sum())
        logger.info(
            f"splice_vs_rest: {n_with_gene} introns with gene assignment use "
            f"gene-total + spr-local-other denominator; "
            f"{int(no_gene.sum())} ungrouped introns fall back to splice_plus_retained"
        )

    n_start = len(counts_df)
    keep_mask = pd.Series(True, index=counts_df.index)

    if not filter_params.get("keep_noncanonical", False):
        canonical_mask = annotations_df["splice_flag"].eq("OK")
        logger.info(
            f"Canonical splice filter: kept {int(canonical_mask.sum())}/{n_start} introns"
        )
        keep_mask &= canonical_mask

    total_counts = counts_df.sum(axis=1)
    nonzero_samples = counts_df.gt(0).sum(axis=1)
    count_mask = total_counts.ge(filter_params["min_intron_count"])
    sample_mask = nonzero_samples.ge(filter_params["min_intron_samples"])
    logger.info(
        "Intron count filter: "
        f"{int((count_mask & sample_mask).sum())}/{n_start} pass "
        f"total_count >= {filter_params['min_intron_count']} and "
        f"nonzero_samples >= {filter_params['min_intron_samples']}"
    )
    keep_mask &= count_mask & sample_mask

    offset_samples = psi_offsets_df.ge(filter_params["min_offset_depth"]).sum(axis=1)
    offset_mask = offset_samples.ge(filter_params["min_offset_samples"])
    logger.info(
        f"{psi_denominator_label} PSI-denominator depth filter: "
        f"{int(offset_mask.sum())}/{n_start} pass "
        f"offset >= {filter_params['min_offset_depth']} in "
        f">= {filter_params['min_offset_samples']} samples"
    )
    keep_mask &= offset_mask

    # Alternative-observed filter: an intron whose alternative (model denominator minus its own count: competing
    # splices plus retained reads) is never reproducibly observed cannot change usage detectably; testing it only
    # adds to the multiple-testing burden. The filter ignores the condition labels, so it does not bias the test
    # (independent filtering).
    min_other_depth = filter_params.get("min_other_depth", 0)
    min_other_total = filter_params.get("min_other_total", 0)
    if min_other_depth or min_other_total:
        other_df = (offsets_df - counts_df).clip(lower=0)
        other_depth_mask = other_df.ge(max(min_other_depth, 1)).sum(axis=1).ge(filter_params["min_other_samples"])
        other_depth_mask &= other_df.sum(axis=1).ge(min_other_total)
        logger.info(
            "Alternative-observed filter: "
            f"{int(other_depth_mask.sum())}/{n_start} pass "
            f"D - Y >= {max(min_other_depth, 1)} in >= {filter_params['min_other_samples']} samples "
            f"and sum(D - Y) >= {min_other_total}"
        )
        keep_mask &= other_depth_mask
    else:
        logger.info("Alternative-observed filter disabled")

    if stat_mode_label == "offset":
        positive_offset_mask = offsets_df.gt(0).all(axis=1)
        logger.info(
            "Positive model-denominator filter: "
            f"{int(positive_offset_mask.sum())}/{n_start} have D >= 1 in every sample"
        )
        keep_mask &= positive_offset_mask
        min_other_fraction = filter_params["min_other_fraction"]
        required_other_samples = max(1, int(np.ceil(len(sample_cols) * min_other_fraction)))
        other_samples = (offsets_df - counts_df).gt(0).sum(axis=1)
        other_mask = other_samples.ge(required_other_samples)
        logger.info(
            "Alternative-evidence filter: "
            f"{int(other_mask.sum())}/{n_start} have D - Y > 0 in "
            f">= {required_other_samples}/{len(sample_cols)} samples "
            f"({min_other_fraction:.1%} minimum)"
        )
        keep_mask &= other_mask

    psi_df = compute_site_depth_psi_values(
        counts_df,
        psi_offsets_df,
        samples_df,
        edgeR_params["group_col"],
        edgeR_params["contrast"],
    )
    min_delta_psi = filter_params.get("min_delta_psi", 0)
    if min_delta_psi:
        delta_mask = psi_df["delta_PSI"].abs().ge(min_delta_psi)
        logger.info(
            "Pre-test delta PSI filter: "
            f"{int(delta_mask.sum())}/{n_start} pass |delta_PSI| >= {min_delta_psi}"
        )
        keep_mask &= delta_mask
    else:
        logger.info("Pre-test delta PSI filter disabled")

    # Testability filter (Tarone 1990; Gilbert 2005): drop introns that could not reach significance under any
    # assignment of samples to groups, given only their pooled junction (sum Y) and alternative (sum O) reads. The
    # most extreme split puts all junction reads in one group and all alternative reads in the other; its binomial
    # likelihood-ratio statistic is dev_max = 2 N H(sum Y / N), N = sum Y + sum O, H the binary entropy (nats), and
    # p_min = P(chi2_1 >= dev_max). K is the smallest k with #{p_min <= alpha / k} <= k; only those K introns are
    # tested (BH is then applied to them). The bound ignores overdispersion, so it is optimistic: it never removes an
    # intron DEXSeq could call, but removes fewer than an exact bound would. Label-blind.
    if filter_params.get("testable_filter", "none") == "tarone":
        idx = keep_mask[keep_mask].index
        sy = counts_df.loc[idx, sample_cols].sum(axis=1).astype(float)
        so = (offsets_df.loc[idx, sample_cols] - counts_df.loc[idx, sample_cols]).clip(lower=0).sum(axis=1).astype(float)
        n_tot = sy + so
        with np.errstate(divide="ignore", invalid="ignore"):
            dev_max = 2.0 * (
                np.where(sy > 0, sy * np.log(sy / n_tot), 0.0) + np.where(so > 0, so * np.log(so / n_tot), 0.0)
            ) * -1.0
        dev_max = np.nan_to_num(dev_max, nan=0.0)
        from math import erfc, sqrt
        p_min = np.array([erfc(sqrt(max(d, 0.0) / 2.0)) for d in dev_max])
        alpha = filter_params.get("tarone_alpha", 0.05)
        ps = np.sort(p_min)
        ks = np.arange(1, len(ps) + 1)
        k_counts = np.searchsorted(ps, alpha / ks, side="right")
        K = int(ks[np.argmax(k_counts <= ks)]) if len(ps) else 0
        testable = pd.Series(p_min <= alpha / max(K, 1), index=idx)
        logger.info(
            f"Testability filter (Tarone, alpha={alpha}): K={K}; {int(testable.sum())}/{len(idx)} prefiltered introns "
            f"can reach p <= {alpha / max(K, 1):.3g} (binomial bound on pooled junction and alternative reads)"
        )
        keep_mask &= testable.reindex(keep_mask.index, fill_value=False)
    else:
        logger.info("Testability filter disabled")

    kept_introns = keep_mask[keep_mask].index
    if len(kept_introns) == 0:
        raise ValueError("No introns passed the count/site-depth/delta-PSI filters")

    logger.info(
        f"Final pre-test filter: kept {len(kept_introns)}/{n_start} introns "
        f"({100.0 * len(kept_introns) / n_start:.1f}%)"
    )

    filtered_counts = counts_df.loc[kept_introns, sample_cols]
    filtered_offsets = offsets_df.loc[kept_introns, sample_cols]
    filtered_annotations = annotations_df.loc[kept_introns].copy()
    filtered_psi = psi_df.loc[kept_introns].copy()

    test_offsets = filtered_offsets
    filtered_matrix = pd.concat([filtered_annotations, filtered_counts], axis=1)

    logger.info(f"Writing filtered intron matrix to {output_files['filtered_matrix']}")
    filtered_matrix.to_csv(output_files["filtered_matrix"], sep="\t", na_rep="NA")

    logger.info(f"Writing raw filtered denominator offsets to {output_files['raw_offsets']}")
    filtered_offsets.to_csv(output_files["raw_offsets"], sep="\t", na_rep="NA")

    logger.info(f"Writing pre-test PSI values to {output_files['psi']}")
    filtered_psi.to_csv(output_files["psi"], sep="\t", na_rep="NA")

    logger.info(f"Writing model count matrix to {output_files['counts']}")
    filtered_counts.to_csv(output_files["counts"], sep="\t", na_rep="NA")

    if stat_mode_label == "offset":
        logger.info(f"Writing exact model log-offset matrix to {output_files['offsets']}")
        np.log(test_offsets).to_csv(output_files["offsets"], sep="\t", na_rep="NA")
    else:
        logger.info(f"Writing unused compatibility log-offset matrix to {output_files['offsets']}")
        np.log(test_offsets + 0.5).to_csv(output_files["offsets"], sep="\t", na_rep="NA")

    logger.info(f"Writing model annotations to {output_files['annotations']}")
    filtered_annotations.to_csv(output_files["annotations"], sep="\t", na_rep="NA")

    logger.info(f"Writing filter parameter metadata to {output_files['params']}")
    with open(output_files["params"], "wt") as params_fh:
        json.dump(params_record, params_fh, indent=2, sort_keys=True)

    return output_files


def prepare_inputs_from_bam_manifest(
    samples_manifest,
    genome_fa,
    workdir,
    force_rerun=False,
    site_depth_window_radius=10,
    retained_depth_inner_offset=20,
    retained_depth_window_radius=None,
    min_mapping_quality=60,
    site_depth_strand_mode="unstranded",
    cpu=1,
):
    """
    Count introns from BAMs and build count/depth denominator matrices.

    The manifest must contain:
        sample_type    replicate_id    bam_file

    Returns:
        Dict with matrix, depth denominator matrices, sample metadata, and BAM manifest paths.
    """
    util_dir = os.path.join(os.path.dirname(__file__), "util")

    logger.info(f"Loading BAM sample manifest from {samples_manifest}")
    manifest_df = pd.read_csv(samples_manifest, sep="\t", comment="#")
    required_cols = {"sample_type", "replicate_id", "bam_file"}
    missing_cols = required_cols - set(manifest_df.columns)
    if missing_cols:
        raise ValueError(
            "BAM manifest must contain columns sample_type, replicate_id, bam_file; "
            f"missing: {', '.join(sorted(missing_cols))}"
        )

    manifest_df = manifest_df.copy()
    manifest_df["sample_type"] = manifest_df["sample_type"].astype(str)
    manifest_df["replicate_id"] = manifest_df["replicate_id"].astype(str)
    manifest_df["bam_file"] = manifest_df["bam_file"].astype(str)

    if manifest_df["replicate_id"].duplicated().any():
        duplicated = manifest_df.loc[manifest_df["replicate_id"].duplicated(), "replicate_id"].tolist()
        raise ValueError(f"replicate_id values must be unique; duplicated: {', '.join(duplicated[:5])}")

    unsafe_ids = [
        sample_id for sample_id in manifest_df["replicate_id"]
        if sanitize_filename_token(sample_id) != sample_id or "." in sample_id
    ]
    if unsafe_ids:
        raise ValueError(
            "replicate_id values must be usable as matrix sample names and filename prefixes "
            "(letters, numbers, underscore, or dash; no dots/spaces). Invalid examples: "
            + ", ".join(unsafe_ids[:5])
        )

    missing_bams = [path for path in manifest_df["bam_file"] if not os.path.exists(path)]
    if missing_bams:
        raise FileNotFoundError(
            "BAM files not found: " + ", ".join(missing_bams[:5]) +
            ("..." if len(missing_bams) > 5 else "")
        )

    if not os.path.exists(genome_fa):
        raise FileNotFoundError(f"Genome FASTA not found: {genome_fa}")

    input_dir = os.path.join(workdir, "bam_inputs")
    discovery_dir = os.path.join(input_dir, "discovery_introns")
    targeted_dir = os.path.join(input_dir, "targeted_introns")
    os.makedirs(discovery_dir, exist_ok=True)
    os.makedirs(targeted_dir, exist_ok=True)

    discovery_files = []
    targeted_files = []

    retained_depth_window_arg = ""
    if retained_depth_window_radius is not None:
        retained_depth_window_arg = (
            f"--retained_depth_window_radius {int(retained_depth_window_radius)} "
        )

    count_script = shlex.quote(os.path.join(util_dir, "count_introns_from_bam.py"))
    common_args = (
        f"--genome_fa {shlex.quote(genome_fa)} "
        f"--site_depth_window_radius {int(site_depth_window_radius)} "
        f"--retained_depth_inner_offset {int(retained_depth_inner_offset)} "
        f"{retained_depth_window_arg}"
        f"--min_mapping_quality {int(min_mapping_quality)} "
        f"--site_depth_strand_mode {shlex.quote(site_depth_strand_mode)} "
    )
    # Samples are counted in parallel; leftover cores go to per-contig junction counting.
    n_jobs = max(1, min(int(cpu), len(manifest_df)))
    per_job_cpu = max(1, int(cpu) // n_jobs)

    def count_cmd(extra_args, output_file):
        # Write to a temporary file and rename on success, so an interrupted run
        # never leaves a partial .introns file that a resumed run would skip.
        tmp_file = f"{output_file}.tmp"
        return (
            f"{shlex.quote(sys.executable)} {count_script} {common_args}{extra_args}"
            f"> {shlex.quote(tmp_file)} && mv -f {shlex.quote(tmp_file)} {shlex.quote(output_file)}"
        )

    # Discovery pass: junction counts only. Its job is to define the shared intron
    # list; depth columns are computed once, in the targeted pass.
    logger.info(f"Counting observed introns from BAMs (discovery pass; {n_jobs} parallel jobs)")
    jobs = []
    for _, row in manifest_df.iterrows():
        sample_id = row["replicate_id"]
        sample_token = sanitize_filename_token(sample_id)
        output_file = os.path.join(discovery_dir, f"{sample_token}.introns")
        discovery_files.append(output_file)
        cmd = count_cmd(
            f"--bam {shlex.quote(row['bam_file'])} --counts_only --cpu {per_job_cpu} ",
            output_file,
        )
        jobs.append((cmd, f"Counting introns for {sample_id} (discovery)",
                     None if force_rerun else output_file))
    run_commands_parallel(jobs, n_jobs)

    discovery_matrix = os.path.join(input_dir, "discovery_intron_counts.matrix")
    cmd = [
        sys.executable,
        os.path.join(util_dir, "build_intron_count_matrix.py"),
        "--intron_files",
        *discovery_files,
        "--output_matrix",
        discovery_matrix,
    ]
    run_command(
        cmd,
        "Building discovery intron matrix",
        skip_if_exists=None if force_rerun else discovery_matrix,
    )

    # Targeted pass: every shared intron in every sample. Junction counts are
    # reused from the sample's discovery file (same BAM and MAPQ filter), so the
    # BAM is read here only for the depth columns.
    logger.info(f"Counting target introns from BAMs (complete depth-column pass; {n_jobs} parallel jobs)")
    jobs = []
    for (_, row), discovery_file in zip(manifest_df.iterrows(), discovery_files):
        sample_id = row["replicate_id"]
        sample_token = sanitize_filename_token(sample_id)
        output_file = os.path.join(targeted_dir, f"{sample_token}.introns")
        targeted_files.append(output_file)
        cmd = count_cmd(
            f"--bam {shlex.quote(row['bam_file'])} "
            f"--target_introns {shlex.quote(discovery_matrix)} "
            f"--intron_counts {shlex.quote(discovery_file)} ",
            output_file,
        )
        jobs.append((cmd, f"Counting introns for {sample_id} (targeted)",
                     None if force_rerun else output_file))
    run_commands_parallel(jobs, n_jobs)

    final_matrix = os.path.join(input_dir, "intron_counts.matrix")
    final_offset_matrix = os.path.join(input_dir, "intron_counts.offsets.matrix")
    cmd = [
        sys.executable,
        os.path.join(util_dir, "build_intron_count_matrix.py"),
        "--intron_files",
        *targeted_files,
        "--output_matrix",
        final_matrix,
        "--output_offset_matrix",
        final_offset_matrix,
    ]
    run_command(
        cmd,
        "Building final intron count and depth matrices",
        skip_if_exists=None if force_rerun else (
            final_offset_matrix if file_exists_and_valid(final_matrix) else None
        ),
    )

    downstream_samples = os.path.join(input_dir, "sample_metadata.tsv")
    if force_rerun or not file_exists_and_valid(downstream_samples):
        logger.info(f"Writing downstream sample metadata to {downstream_samples}")
        output_df = manifest_df.copy()
        output_df.insert(0, "sample_id", output_df["replicate_id"])
        output_df.insert(1, "group", output_df["sample_type"])
        output_df.to_csv(downstream_samples, sep="\t", index=False)

    bam_list = os.path.join(input_dir, "bam_list.tsv")
    if force_rerun or not file_exists_and_valid(bam_list):
        logger.info(f"Writing BAM list to {bam_list}")
        manifest_df[["replicate_id", "bam_file"]].rename(
            columns={"replicate_id": "sample_id", "bam_file": "bam"}
        ).to_csv(bam_list, sep="\t", index=False)

    depth_prefix = final_matrix[:-7] if final_matrix.endswith(".matrix") else final_matrix

    return {
        "matrix": final_matrix,
        "samples": downstream_samples,
        "bam_list": bam_list,
        "max_splice_plus_retained_depth": f"{depth_prefix}.max_splice_plus_retained_depth.matrix",
    }


def apply_contrast_ordered_delta_psi(results_df, psi_df):
    """
    Recompute delta_PSI using each row's contrast direction.

    This keeps delta_PSI aligned with the logFC direction even when group labels
    do not sort the way the contrast was specified, and it also supports
    combined multi-contrast result tables.
    """
    if "contrast" not in results_df.columns:
        return results_df

    def compute_row_delta(row):
        contrast = row.get("contrast")
        if pd.isna(contrast) or "_vs_" not in contrast:
            return np.nan

        group1, group2_raw = contrast.split("_vs_", 1)
        group2_list = [g for g in group2_raw.split("_") if g]

        needed_cols = [f"{group1}_mean_PSI"] + [f"{g}_mean_PSI" for g in group2_list]
        if any(col not in row.index for col in needed_cols):
            return np.nan

        group1_value = row[f"{group1}_mean_PSI"]
        group2_values = [row[f"{g}_mean_PSI"] for g in group2_list]

        if any(pd.isna([group1_value, *group2_values])):
            return np.nan

        return group1_value - float(np.mean(group2_values))

    results_df = results_df.copy()
    results_df["delta_PSI"] = results_df.apply(compute_row_delta, axis=1)
    return results_df


def run_edgeR(edgeR_inputs, samples_file, output_dir, edgeR_params, force_rerun=False, cpu=1):
    """
    Run edgeR differential analysis.
    
    Args:
        edgeR_inputs: Dict with paths to counts, offsets, annotations
        samples_file: Sample metadata file
        output_dir: Output directory
        edgeR_params: Dict with edgeR parameters
        force_rerun: If True, rerun even if outputs exist
        cpu: Accepted for compatibility; not used by the single-contrast runner
        
    Returns:
        Path to intron results file
    """
    util_dir = os.path.join(os.path.dirname(__file__), "util")
    
    output_prefix = os.path.join(output_dir, "edgeR_results")
    intron_results_file = f"{output_prefix}.intron_results.tsv"
    params_file = f"{output_prefix}.params.json"
    
    contrast = edgeR_params.get("contrast")
    if not contrast:
        raise ValueError("--contrast is required; only individual contrasts are supported")

    params_record = {
        "edgeR_params": edgeR_params,
    }
    params_match = False
    if file_exists_and_valid(params_file):
        try:
            with open(params_file, "rt") as params_fh:
                params_match = json.load(params_fh) == params_record
        except Exception:
            params_match = False

    result_current = file_is_current(
        intron_results_file,
        [
            edgeR_inputs["counts"],
            edgeR_inputs["offsets"],
            edgeR_inputs["annotations"],
            samples_file,
        ],
    )
    if not force_rerun and result_current and params_match:
        logger.info("=== Running edgeR analysis ===")
        logger.info(f"SKIPPING - Results already exist: {intron_results_file}")
        return intron_results_file

    logger.info("=== Running edgeR analysis ===")
    logger.info(f"Single contrast: {contrast}")

    cmd = [
        "Rscript",
        os.path.join(util_dir, "run_edgeR_analysis.R"),
        "--counts", edgeR_inputs["counts"],
        "--offsets", edgeR_inputs["offsets"],
        "--annotations", edgeR_inputs["annotations"],
        "--samples", samples_file,
        "--output", output_prefix,
        "--group_col", edgeR_params["group_col"],
        "--contrast", contrast,
    ]

    if edgeR_params.get("batch_col"):
        cmd.extend(["--batch_col", edgeR_params["batch_col"]])

    if edgeR_params.get("fdr_threshold"):
        cmd.extend(["--fdr_threshold", str(edgeR_params["fdr_threshold"])])

    if edgeR_params.get("min_logFC"):
        cmd.extend(["--min_logFC", str(edgeR_params["min_logFC"])])

    run_command(cmd, "Running edgeR analysis")

    with open(params_file, "wt") as params_fh:
        json.dump(params_record, params_fh, indent=2, sort_keys=True)
    
    return intron_results_file


def run_edgeR_interaction(edgeR_inputs, samples_file, output_dir, edgeR_params, force_rerun=False, cpu=1):
    """
    Run edgeR stacked NB interaction analysis.

    Builds a doubled count matrix (focal + other pseudo-samples per original sample),
    fits ~ sample_id + exon_type + group:exon_type in edgeR, and tests the interaction
    term.  logFC is the log2 focal/other odds-ratio change, not a PSI log-ratio.
    """
    util_dir = os.path.join(os.path.dirname(__file__), "util")

    output_prefix = os.path.join(output_dir, "edgeR_results")
    intron_results_file = f"{output_prefix}.intron_results.tsv"
    params_file = f"{output_prefix}.interaction.params.json"

    contrast = edgeR_params.get("contrast")
    if not contrast:
        raise ValueError("--contrast is required")

    params_record = {
        "edgeR_params": edgeR_params,
        "stat_mode": "interaction",
        "intx_engine": "edgeR",
    }
    params_match = False
    if file_exists_and_valid(params_file):
        try:
            with open(params_file, "rt") as fh:
                params_match = json.load(fh) == params_record
        except Exception:
            params_match = False

    result_current = file_is_current(
        intron_results_file,
        [
            edgeR_inputs["counts"],
            edgeR_inputs["raw_offsets"],
            edgeR_inputs["annotations"],
            samples_file,
        ],
    )
    if not force_rerun and result_current and params_match:
        logger.info("=== Running edgeR interaction analysis ===")
        logger.info(f"SKIPPING - Results already exist: {intron_results_file}")
        return intron_results_file

    logger.info("=== Running edgeR interaction analysis ===")
    logger.info(f"Single contrast: {contrast}")

    cmd = [
        "Rscript",
        os.path.join(util_dir, "run_edgeR_interaction_analysis.R"),
        "--counts",       edgeR_inputs["counts"],
        "--denominators", edgeR_inputs["raw_offsets"],
        "--annotations",  edgeR_inputs["annotations"],
        "--samples",      samples_file,
        "--output",       output_prefix,
        "--group_col",    edgeR_params["group_col"],
        "--contrast",     contrast,
    ]
    if edgeR_params.get("batch_col"):
        cmd.extend(["--batch_col", edgeR_params["batch_col"]])
    if edgeR_params.get("fdr_threshold") is not None:
        cmd.extend(["--fdr_threshold", str(edgeR_params["fdr_threshold"])])
    if edgeR_params.get("min_logFC") is not None:
        cmd.extend(["--min_logFC", str(edgeR_params["min_logFC"])])

    run_command(cmd, "Running edgeR interaction analysis")

    with open(params_file, "wt") as fh:
        json.dump(params_record, fh, indent=2, sort_keys=True)

    return intron_results_file


def run_DEXSeq_interaction(edgeR_inputs, samples_file, output_dir, edgeR_params, force_rerun=False, cpu=1):
    """
    Run DEXSeq interaction analysis on DSF focal/other count data.

    The input contract matches run_edgeR_interaction: focal counts are the
    filtered intron counts, and alternative counts are selected denominator
    minus focal count.
    """
    util_dir = os.path.join(os.path.dirname(__file__), "util")

    output_prefix = os.path.join(output_dir, "edgeR_results")
    intron_results_file = f"{output_prefix}.intron_results.tsv"
    params_file = f"{output_prefix}.interaction.params.json"

    contrast = edgeR_params.get("contrast")
    if not contrast:
        raise ValueError("--contrast is required")

    params_record = {
        "edgeR_params": edgeR_params,
        "stat_mode": "interaction",
        "intx_engine": "DEXSeq",
    }
    params_match = False
    if file_exists_and_valid(params_file):
        try:
            with open(params_file, "rt") as fh:
                params_match = json.load(fh) == params_record
        except Exception:
            params_match = False

    result_current = file_is_current(
        intron_results_file,
        [
            edgeR_inputs["counts"],
            edgeR_inputs["raw_offsets"],
            edgeR_inputs["annotations"],
            samples_file,
        ],
    )
    if not force_rerun and result_current and params_match:
        logger.info("=== Running DEXSeq interaction analysis ===")
        logger.info(f"SKIPPING - Results already exist: {intron_results_file}")
        return intron_results_file

    logger.info("=== Running DEXSeq interaction analysis ===")
    logger.info(f"Single contrast: {contrast}")

    cmd = [
        "Rscript",
        os.path.join(util_dir, "run_DEXSeq_interaction_analysis.R"),
        "--counts", edgeR_inputs["counts"],
        "--denominators", edgeR_inputs["raw_offsets"],
        "--annotations", edgeR_inputs["annotations"],
        "--samples", samples_file,
        "--output", output_prefix,
        "--group_col", edgeR_params["group_col"],
        "--contrast", contrast,
    ]
    if edgeR_params.get("batch_col"):
        cmd.extend(["--batch_col", edgeR_params["batch_col"]])
    if edgeR_params.get("covariate_cols"):
        cmd.extend(["--covariate_cols", edgeR_params["covariate_cols"]])
    if edgeR_params.get("sva"):
        cmd.extend(["--sva", str(edgeR_params["sva"]), "--sva_max_cor", str(edgeR_params["sva_max_cor"])])
    if edgeR_params.get("fdr_threshold") is not None:
        cmd.extend(["--fdr_threshold", str(edgeR_params["fdr_threshold"])])
    if edgeR_params.get("min_logFC") is not None:
        cmd.extend(["--min_logFC", str(edgeR_params["min_logFC"])])
    if cpu and int(cpu) > 1:
        cmd.extend(["--cpu", str(int(cpu))])

    run_command(cmd, "Running DEXSeq interaction analysis")

    with open(params_file, "wt") as fh:
        json.dump(params_record, fh, indent=2, sort_keys=True)

    return intron_results_file


def run_betabinom_interaction(edgeR_inputs, samples_file, output_dir, edgeR_params, force_rerun=False, cpu=1):
    """
    Run the beta-binomial interaction engine (util/run_betabinom_interaction.py) on the
    same focal-count / denominator contract as the DEXSeq and edgeR interaction engines.
    """
    util_dir = os.path.join(os.path.dirname(__file__), "util")
    output_prefix = os.path.join(output_dir, "edgeR_results")
    intron_results_file = f"{output_prefix}.intron_results.tsv"
    params_file = f"{output_prefix}.interaction.params.json"
    contrast = edgeR_params.get("contrast")
    if not contrast:
        raise ValueError("--contrast is required")
    params_record = {
        "edgeR_params": edgeR_params,
        "stat_mode": "interaction",
        "intx_engine": "betabinom",
    }
    params_match = False
    if file_exists_and_valid(params_file):
        try:
            with open(params_file, "rt") as fh:
                params_match = json.load(fh) == params_record
        except Exception:
            params_match = False
    result_current = file_is_current(
        intron_results_file,
        [edgeR_inputs["counts"], edgeR_inputs["raw_offsets"], edgeR_inputs["annotations"], samples_file],
    )
    if not force_rerun and result_current and params_match:
        logger.info("=== Running beta-binomial interaction analysis ===")
        logger.info(f"SKIPPING - Results already exist: {intron_results_file}")
        return intron_results_file

    logger.info("=== Running beta-binomial interaction analysis ===")
    cmd = [
        sys.executable,
        os.path.join(util_dir, "run_betabinom_interaction.py"),
        "--counts", edgeR_inputs["counts"],
        "--denominators", edgeR_inputs["raw_offsets"],
        "--annotations", edgeR_inputs["annotations"],
        "--samples", samples_file,
        "--output", output_prefix,
        "--group_col", edgeR_params["group_col"],
        "--contrast", contrast,
        "--alternative", edgeR_params.get("bb_alternative") or "two-sided",
        "--min_samples_per_group", str(edgeR_params.get("bb_min_samples") or 3),
        "--cpu", str(max(1, int(cpu or 1))),
    ]
    if edgeR_params.get("batch_col"):
        cmd.extend(["--batch_col", edgeR_params["batch_col"]])
    if edgeR_params.get("covariate_cols"):
        cmd.extend(["--covariate_cols", edgeR_params["covariate_cols"]])
    if edgeR_params.get("fdr_threshold") is not None:
        cmd.extend(["--fdr_threshold", str(edgeR_params["fdr_threshold"])])
    if edgeR_params.get("min_logFC") is not None:
        cmd.extend(["--min_logFC", str(edgeR_params["min_logFC"])])
    run_command(cmd, "Running beta-binomial interaction analysis")
    with open(params_file, "wt") as fh:
        json.dump(params_record, fh, indent=2, sort_keys=True)
    return intron_results_file


def add_psi_and_filter(
    intron_results_file,
    psi_file,
    output_dir,
    min_delta_psi=None,
    force_rerun=False,
    fdr_threshold=0.05,
    min_logFC=0.0,
):
    """
    Add precomputed PSI values to model results.
    
    Writes intermediate PSI/model artifacts into output_dir and promotes only the
    primary user-facing result files to the parent directory.
    
    Args:
        intron_results_file: Path to intron results from the selected model
        psi_file: Path to PSI values file
        output_dir: Working directory for intermediate PSI-enhanced outputs
        min_delta_psi: Pre-test delta PSI threshold, used only for reporting
        force_rerun: If True, rerun even if outputs exist
        fdr_threshold: FDR threshold used to define significance
        min_logFC: Minimum absolute log2FC used to define significance
        
    Returns:
        Tuple of (all_results_file, significant_results_file)
    """
    if not psi_file or not file_exists_and_valid(psi_file):
        logger.warning("No PSI file available, skipping PSI annotation")
        return (intron_results_file, None)
    
    final_output_dir = os.path.dirname(output_dir.rstrip(os.sep))
    output_prefix = os.path.join(output_dir, "edgeR_results")
    final_output_prefix = os.path.join(final_output_dir, "edgeR_results")
    
    # Intermediate files in workdir
    unfiltered_file = f"{output_prefix}.intron_results_with_psi.tsv"
    # User-facing files in main output dir
    final_all_file = f"{final_output_prefix}.all.tsv"
    final_sig_file = f"{final_output_prefix}.significant_introns.tsv"
    
    logger.info("=== Adding PSI to results ===")
    
    try:
        # Load results and PSI
        results_df = pd.read_csv(intron_results_file, sep="\t")
        psi_df = pd.read_csv(psi_file, sep="\t", index_col=0)
        
        # Keep only summary PSI columns (not per-sample)
        psi_summary_cols = [col for col in psi_df.columns
                           if 'mean_PSI' in col or 'median_PSI' in col or
                              'std_PSI' in col]
        
        # Merge PSI data with results
        results_with_index = results_df.set_index('intron_id')
        
        for col in psi_summary_cols:
            if col in psi_df.columns:
                results_with_index[col] = psi_df.loc[results_with_index.index, col]
        
        results_with_psi = results_with_index.reset_index()
        results_with_psi = apply_contrast_ordered_delta_psi(results_with_psi, psi_df)
        
        # Write intermediate and final unfiltered PSI-enhanced results
        logger.info(f"Writing PSI-enhanced results to {unfiltered_file}")
        results_with_psi.to_csv(unfiltered_file, sep="\t", index=False, na_rep='NA')
        logger.info(f"Writing primary results to {final_all_file}")
        results_with_psi.to_csv(final_all_file, sep="\t", index=False, na_rep='NA')
        logger.info(f"Added {len(psi_summary_cols)} PSI columns to results")

        sig_source = results_with_psi.copy()

        final_sig_results = sig_source[sig_source['significant']].copy() if 'significant' in sig_source.columns else pd.DataFrame(columns=sig_source.columns)

        total_final_tests = len(sig_source)
        pct_significant = 100 * len(final_sig_results) / total_final_tests if total_final_tests else 0
        criteria = [f"FDR <= {fdr_threshold}", f"|logFC| >= {min_logFC}"]
        if min_delta_psi and 'delta_PSI' in sig_source.columns:
            criteria.append(f"pre-test |delta_PSI| >= {min_delta_psi}")

        logger.info("=== Results Summary ===")
        logger.info(f"Final introns evaluated: {total_final_tests}")
        logger.info(
            "Significant introns "
            f"({', '.join(criteria)}): {len(final_sig_results)} ({pct_significant:.1f}%)"
        )

        if 'logFC' in final_sig_results.columns:
            sig_up = (final_sig_results['logFC'] > 0).sum()
            sig_down = (final_sig_results['logFC'] < 0).sum()
            direction_label = "usage"
            if 'contrast' in sig_source.columns:
                contrasts = sig_source['contrast'].dropna().unique()
                if len(contrasts) == 1 and "_vs_" in contrasts[0]:
                    group1, group2 = contrasts[0].split("_vs_", 1)
                    direction_label = f"usage ({group1} vs {group2})"
            logger.info(f"  Increased {direction_label}: {sig_up}")
            logger.info(f"  Decreased {direction_label}: {sig_down}")

        logger.info(f"Writing significant results to {final_sig_file}")
        final_sig_results.to_csv(final_sig_file, sep="\t", index=False, na_rep='NA')
        
        return (final_all_file, final_sig_file)
        
    except Exception as e:
        logger.error(f"Error adding PSI to results: {e}")
        logger.warning("Failed to add PSI, will use original results")
        return (intron_results_file, None)


def cleanup_legacy_top_level_outputs(output_dir):
    """
    Remove legacy top-level artifacts so only the current primary result files remain.
    """
    legacy_paths = [
        os.path.join(output_dir, "edgeR_results.intron_results.tsv"),
        os.path.join(output_dir, "edgeR_results.intron_results_with_psi.tsv"),
        os.path.join(output_dir, "edgeR_results.intron_results_with_psi.psi_filtered.tsv"),
        os.path.join(output_dir, "edgeR_results.diagnostics.pdf"),
        os.path.join(output_dir, "edgeR_results.RData"),
        os.path.join(output_dir, "psi.psi_values.tsv"),
    ]

    legacy_paths.extend(glob.glob(os.path.join(output_dir, "*_edgeR_results.intron_results.tsv")))
    legacy_paths.extend(glob.glob(os.path.join(output_dir, "*_edgeR_results.significant_introns.tsv")))
    legacy_paths.extend(glob.glob(os.path.join(output_dir, "*_edgeR_results.diagnostics.pdf")))
    legacy_paths.extend(glob.glob(os.path.join(output_dir, "*_edgeR_results.RData")))

    for path in sorted(set(legacy_paths)):
        if os.path.exists(path):
            os.remove(path)
            logger.info(f"Removed legacy top-level output: {path}")

def run_matrix_pipeline(args, matrix_file, samples_file, offset_matrix_file, output_dir,
                        input_mode_label="matrix", count_unit_label="read"):
    """
    Filter, test and annotate one count / denominator matrix pair (the shared back end of
    matrix, BAM-manifest and single-cell modes). Writes <output_dir>/edgeR_results.*.tsv and
    <output_dir>/workdir/.
    """
    workdir = os.path.join(output_dir, "workdir")
    os.makedirs(workdir, exist_ok=True)

    # Resolve the shared SPR PSI denominator and the mode-specific model denominator.
    mode_spec = OFFSET_MODE_SPECS[args.offset_mode]
    count_file = matrix_file
    psi_denominator_file = offset_matrix_file
    model_denominator_label = mode_spec["model_denominator_label"]
    psi_denominator_label = mode_spec["psi_denominator_label"]
    logger.info("=== Differential Splicing Analysis Pipeline ===")
    logger.info(f"Input mode: {input_mode_label}")
    logger.info(f"Input matrix: {matrix_file}")
    logger.info(f"Sample metadata: {samples_file}")
    if offset_matrix_file:
        logger.info(f"Offset denominator matrix: {offset_matrix_file}")
    if args.intron_annotations:
        logger.info(f"Intron annotations: {args.intron_annotations}")
    logger.info(f"Offset mode: {args.offset_mode}")
    logger.info(f"Statistical model denominator: {model_denominator_label}")
    logger.info(f"PSI/filtering denominator: {psi_denominator_label}")
    logger.info(f"Statistical mode: {args.stat_mode}")
    if args.stat_mode == "interaction":
        logger.info(f"Interaction engine: {args.intx_engine}")
    logger.info(f"Output directory: {output_dir}")
    logger.info(f"Work directory (intermediates): {workdir}")
    logger.info("Analysis mode: Intron-level with selected depth offsets")
    if input_mode_label == "BAM manifest":
        logger.info(f"Site-depth strand mode: {args.site_depth_strand_mode}")
    
    if args.min_delta_psi:
        logger.info(f"Pre-test PSI filtering: |delta_PSI| >= {args.min_delta_psi}")
    else:
        logger.info("Pre-test PSI filtering: disabled")
    
    if args.force_rerun:
        logger.info("Force rerun enabled - will regenerate all outputs")
    else:
        logger.info("Resume mode enabled - will skip completed steps")
    
    # Prepare parameter dicts
    filter_params = {
        "min_intron_count": args.min_intron_count,
        "min_intron_samples": args.min_intron_samples,
        "min_offset_depth": args.min_offset_depth,
        "min_offset_samples": args.min_offset_samples,
        "min_delta_psi": args.min_delta_psi,
        "keep_noncanonical": args.keep_noncanonical,
        "min_other_fraction": args.min_other_fraction,
        "min_other_depth": args.min_other_depth,
        "min_other_samples": args.min_other_samples,
        "min_other_total": args.min_other_total,
        "testable_filter": args.testable_filter,
        "tarone_alpha": args.tarone_alpha,
    }
    
    edgeR_params = {
        "group_col": args.group_col,
        "batch_col": args.batch_col,
        "covariate_cols": args.covariate_cols,
        "sva": args.sva,
        "sva_max_cor": args.sva_max_cor,
        "contrast": args.contrast,
        "fdr_threshold": args.fdr_threshold,
        "min_logFC": args.min_logFC,
    }
    if args.stat_mode == "interaction" and args.intx_engine == "betabinom":
        edgeR_params["bb_alternative"] = args.bb_alternative
        edgeR_params["bb_min_samples"] = args.bb_min_samples
    
    # Step 1: Filter with SPR PSI and prepare mode-specific model inputs.
    logger.info(f"\n{'='*60}")
    logger.info("Preparing model inputs")
    logger.info(f"{'='*60}\n")
    
    prepared_files = prepare_site_depth_edgeR_inputs(
        count_file,
        psi_denominator_file,
        samples_file=samples_file,
        output_dir=workdir,
        filter_params=filter_params,
        edgeR_params=edgeR_params,
        gtf_file=args.gtf,
        intron_annotations_file=args.intron_annotations,
        force_rerun=args.force_rerun,
        offset_mode_label=args.offset_mode,
        model_denominator_label=model_denominator_label,
        psi_denominator_label=psi_denominator_label,
        count_unit_label=count_unit_label,
        stat_mode_label=args.stat_mode,
    )
    edgeR_inputs = {
        "counts": prepared_files["counts"],
        "offsets": prepared_files["offsets"],
        "raw_offsets": prepared_files["raw_offsets"],
        "annotations": prepared_files["annotations"],
    }
    
    # Step 2: Run statistical analysis
    logger.info(f"\n{'='*60}")
    logger.info("Running statistical analysis")
    logger.info(f"{'='*60}\n")

    if args.stat_mode == "interaction" and args.intx_engine == "betabinom":
        intron_results = run_betabinom_interaction(
            edgeR_inputs, samples_file, workdir, edgeR_params,
            force_rerun=args.force_rerun,
            cpu=args.cpu,
        )
    elif args.stat_mode == "interaction" and args.intx_engine == "DEXSeq":
        intron_results = run_DEXSeq_interaction(
            edgeR_inputs, samples_file, workdir, edgeR_params,
            force_rerun=args.force_rerun,
            cpu=args.cpu,
        )
    elif args.stat_mode == "interaction":
        intron_results = run_edgeR_interaction(
            edgeR_inputs, samples_file, workdir, edgeR_params,
            force_rerun=args.force_rerun,
            cpu=args.cpu,
        )
    else:
        intron_results = run_edgeR(
            edgeR_inputs, samples_file, workdir, edgeR_params,
            force_rerun=args.force_rerun,
            cpu=args.cpu
        )

    if getattr(args, "fdr_strata", None):
        logger.info(f"Applying stratified BH from {args.fdr_strata}")
        apply_fdr_strata(intron_results, args.fdr_strata, args.fdr_threshold, args.min_logFC)

    # Step 3: Add precomputed PSI values to results.
    logger.info(f"\n{'='*60}")
    logger.info("Adding PSI to results")
    logger.info(f"{'='*60}\n")
    
    intron_results_with_psi, significant_results = add_psi_and_filter(
        intron_results, prepared_files["psi"], workdir,  # Keep intermediates in workdir and promote final outputs
        min_delta_psi=args.min_delta_psi,
        force_rerun=args.force_rerun,
        fdr_threshold=args.fdr_threshold,
        min_logFC=args.min_logFC,
    )

    cleanup_legacy_top_level_outputs(output_dir)
    
    logger.info("\n" + "="*60)
    logger.info("PIPELINE COMPLETE!")
    logger.info("="*60)
    logger.info(f"\nFinal results saved to: {output_dir}")
    logger.info(f"Intermediate files saved to: {workdir}")
    
    # Print summary of key output files
    logger.info("\nFinal output files:")
    if file_exists_and_valid(f"{output_dir}/edgeR_results.all.tsv"):
        logger.info(f"  - All intron results with PSI: {output_dir}/edgeR_results.all.tsv")
    sig_file = f"{output_dir}/edgeR_results.significant_introns.tsv"
    if file_exists_and_valid(sig_file):
        logger.info(f"  - Significant introns: {sig_file}")
    
    logger.info(f"\nIntermediate files (in workdir/):")
    logger.info(f"  - Filtered introns: {workdir}/introns_filtered.tsv")
    logger.info(f"  - Filtered raw denominator offsets: {workdir}/site_depth_offsets.filtered.tsv")
    logger.info(f"  - Raw model results: {workdir}/edgeR_results.intron_results.tsv")
    logger.info(f"  - PSI values: {workdir}/psi.psi_values.tsv")
    diagnostics_pdf = f"{workdir}/edgeR_results.diagnostics.pdf"
    if file_exists_and_valid(diagnostics_pdf):
        logger.info(f"  - Diagnostics plots: {diagnostics_pdf}")
    return intron_results_with_psi


def write_run_info(args):
    """Record which code produced this output directory (<output_dir>/dsf_run_info.json)."""
    git_commit = get_git_commit()
    logger.info(f"Diff-Splice-Finder {VERSION}" + (f" (commit {git_commit})" if git_commit else ""))
    run_info_file = os.path.join(args.output_dir, "dsf_run_info.json")
    with open(run_info_file, "wt") as run_info_fh:
        json.dump(
            {
                "dsf_version": VERSION,
                "git_commit": git_commit,
                "command_line": " ".join(shlex.quote(a) for a in sys.argv),
                "arguments": vars(args),
            },
            run_info_fh, indent=2, sort_keys=True, default=str,
        )


def run_single_cell(args, parser):
    """
    Single-cell / single-nucleus mode: build per-cell-group molecule matrices
    (util/sc_build_matrices.py), then run the shared matrix back end once per cell group.
    """
    if args.matrix or args.offset_matrix:
        parser.error("--single_cell builds its own matrices; do not give --matrix / --offset_matrix")
    if not args.cell_groups:
        parser.error("--single_cell requires --cell_groups")
    if not args.genome_fa:
        parser.error("--single_cell requires --genome_fa (splice motifs)")
    if (args.require_annotated_end or args.test_novel_only) and not args.gtf:
        parser.error("--require_annotated_end and --test_novel_only require --gtf")
    logger.info(
        f"Single-cell settings: engine {args.intx_engine}"
        + (f" ({args.bb_alternative})" if args.intx_engine == "betabinom" else "")
        + f"; filters total >= {args.min_intron_count}, nonzero samples >= {args.min_intron_samples}, "
        f"D >= {args.min_offset_depth} in >= {args.min_offset_samples} samples"
    )
    if args.offset_mode != "splice_plus_retained" or args.stat_mode != "interaction":
        parser.error("--single_cell supports --offset_mode splice_plus_retained with --stat_mode interaction")
    if args.keep_noncanonical:
        parser.error("Noncanonical introns are not supported; omit --keep_noncanonical")
    parse_contrast(args.contrast)

    os.makedirs(args.output_dir, exist_ok=True)
    write_run_info(args)
    sc_dir = os.path.join(args.output_dir, "workdir", "sc_inputs")
    util_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "util")
    cmd = [
        sys.executable, os.path.join(util_dir, "sc_build_matrices.py"),
        "--samples", args.samples,
        "--cell_groups", args.cell_groups,
        "--genome_fa", args.genome_fa,
        "--output_dir", sc_dir,
        "--barcode_tag", args.barcode_tag,
        "--umi_tag", args.umi_tag,
        "--read_strand", args.sc_read_strand,
        "--min_mapq", str(args.sc_min_mapq),
        "--min_intron_length", str(args.sc_min_intron_length),
        "--min_cells", str(args.min_cells_per_pseudobulk),
        "--min_competitor_count", str(args.min_competitor_count),
        "--min_total_count", str(max(1, args.min_intron_count)),
        "--cpu", str(max(1, args.cpu)),
    ]
    if args.gtf:
        cmd += ["--gtf", args.gtf]
    if args.sc_groups:
        cmd += ["--groups", args.sc_groups]
    if args.sc_retention:
        cmd += ["--retention"]
    if args.require_annotated_end:
        cmd += ["--require_annotated_end"]
    if args.test_novel_only:
        cmd += ["--novel_only"]
    groups_file = os.path.join(sc_dir, "groups.tsv")
    params_file = os.path.join(sc_dir, "build_cmd.json")
    same_cmd = False
    if file_exists_and_valid(params_file):
        with open(params_file) as fh:
            same_cmd = json.load(fh) == cmd
    if args.force_rerun or not (same_cmd and file_is_current(groups_file, [args.samples, args.cell_groups])):
        run_command(cmd, "Building single-cell pseudobulk matrices")
        with open(params_file, "wt") as fh:
            json.dump(cmd, fh, indent=2)
    else:
        logger.info(f"SKIPPING - single-cell matrices already built: {groups_file}")

    groups = pd.read_csv(groups_file, sep="\t", dtype=str)
    group1, group2 = parse_contrast(args.contrast)
    all_rows, sig_rows = [], []
    for _, g in groups.iterrows():
        samples_file = os.path.join(g["dir"], "sample_metadata.tsv")
        meta = pd.read_csv(samples_file, sep="\t", dtype=str)
        present = set(meta[args.group_col])
        if not {group1, group2} <= present:
            logger.warning(f"cell group {g['cell_group']}: contrast groups missing among included samples; skipped")
            continue
        out = os.path.join(args.output_dir, "groups", os.path.basename(g["dir"]))
        logger.info(f"\n{'#' * 60}\nCell group {g['cell_group']}: {g['n_samples']} samples\n{'#' * 60}")
        try:
            run_matrix_pipeline(
                args,
                os.path.join(g["dir"], "intron_counts.matrix"),
                samples_file,
                os.path.join(g["dir"], "denominators.matrix"),
                out,
                input_mode_label="single-cell pseudobulk",
                count_unit_label="molecule",
            )
        except (ValueError, RuntimeError) as exc:
            # one cell group failing (e.g. DEXSeq size factors when every intron has a zero) must not lose the others
            logger.warning(f"cell group {g['cell_group']}: {exc}; skipped")
            continue
        all_file = os.path.join(out, "edgeR_results.all.tsv")
        if file_exists_and_valid(all_file):
            df = pd.read_csv(all_file, sep="\t")
            df.insert(0, "cell_group", g["cell_group"])
            all_rows.append(df)
            if "significant" in df.columns:
                sig_rows.append(df[df["significant"].astype(str).str.upper().eq("TRUE")])
    if all_rows:
        pd.concat(all_rows).to_csv(os.path.join(args.output_dir, "sc_results.all.tsv"), sep="\t", index=False, na_rep="NA")
        pd.concat(sig_rows).to_csv(os.path.join(args.output_dir, "sc_results.significant_introns.tsv"), sep="\t",
                                   index=False, na_rep="NA")
        logger.info(f"Combined results: {os.path.join(args.output_dir, 'sc_results.all.tsv')}")


def _util_import(name):
    util_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "util")
    if util_dir not in sys.path:
        sys.path.insert(0, util_dir)
    import importlib
    return importlib.import_module(name)


def validate_pseudo_args(args, parser):
    if args.n_pseudoreps < 2:
        parser.error("--n_pseudoreps must be at least 2")
    if not 1 <= args.min_stable_seeds <= args.n_seeds:
        parser.error("--min_stable_seeds must be between 1 and --n_seeds")
    if args.null_split and (args.shuffle_control or args.contrasts_file or (args.contrast not in (None, "all"))):
        parser.error("--null_split is a control run of its own: do not combine it with --contrast, "
                     "--contrasts_file or --shuffle_control")
    if args.contrasts_file and args.contrast not in (None, "all"):
        parser.error("give either --contrast or --contrasts_file")


def run_single_cell_pseudo(args, parser):
    """
    Single-cell introns with pseudo-replicates (--single_cell --replicates pseudo): for each contrast between two
    cell groups of one specimen, deal each side's cells into --n_pseudoreps pseudo-replicates, run the donor-mode
    single-cell pipeline once per seed (each pseudo-replicate is a sample), and call an intron stable when it is
    significant in >= --min_stable_seeds seeds (util/sc_pseudoreps.py).
    """
    psr = _util_import("sc_pseudoreps")
    validate_pseudo_args(args, parser)
    if not args.cell_groups:
        parser.error("--single_cell requires --cell_groups")
    if not args.samples:
        parser.error("--single_cell --replicates pseudo requires --samples (one specimen: sample_id and one of "
                     "bam_file / read_table / junction_table)")
    samples = pd.read_csv(args.samples, sep="\t", dtype=str, comment="#", keep_default_na=False)
    src_cols = [c for c in ("bam_file", "read_table", "junction_table") if c in samples.columns]
    if len(samples) != 1 or len(src_cols) != 1:
        parser.error("--replicates pseudo needs --samples with exactly one specimen row and one of "
                     "bam_file / read_table / junction_table")
    source_col, source = src_cols[0], samples.iloc[0][src_cols[0]]
    cg = pd.read_csv(args.cell_groups, sep="\t", dtype=str, keep_default_na=False)
    if "sample_id" in cg.columns:
        cg = cg[cg.sample_id.isin(["", samples.iloc[0]["sample_id"]])]
    labels = cg["cell_group"].values.astype(object)
    if args.null_split:
        labels = psr.null_halves(labels, args.null_split, args.null_split_seed)
    sizes = pd.Series(labels).value_counts()
    groups = sorted(sizes[sizes >= args.min_cells_per_group].index, key=psr.group_sort_key)
    if args.null_split:
        pairs = [(g + ".h1", g + ".h2") for g in args.null_split if g + ".h1" in groups and g + ".h2" in groups]
    else:
        try:
            pairs = psr.parse_contrast_list(args.contrasts_file or args.contrast, groups)
        except ValueError as exc:
            parser.error(str(exc))
        bad = sorted({x for p in pairs for x in p} - set(groups))
        if bad:
            parser.error(f"contrast cell group(s) absent or with fewer than --min_cells_per_group cells: {bad}")
    if not pairs:
        parser.error("no contrast to test")
    min_abs = 0.0 if args.min_abs_delta is None else args.min_abs_delta
    seeds = list(range(args.first_seed, args.first_seed + args.n_seeds))
    os.makedirs(args.output_dir, exist_ok=True)
    write_run_info(args)
    logger.info(f"Pseudo-replicate introns: {len(pairs)} contrast(s); {args.n_pseudoreps} pseudo-replicates x seeds "
                f"{seeds[0]}..{seeds[-1]}; stable in >= {args.min_stable_seeds} (|delta_PSI| >= {min_abs})")

    def runner(seed_dir, contrast):
        out = os.path.join(seed_dir, "dsf")
        res = os.path.join(out, "sc_results.all.tsv")
        if os.path.exists(res) and not args.force_rerun:
            return res, 0
        seed_args = argparse.Namespace(**vars(args))
        seed_args.samples = os.path.join(seed_dir, "samples.tsv")
        seed_args.cell_groups = os.path.join(seed_dir, "cell_groups.tsv")
        seed_args.contrast = contrast
        seed_args.output_dir = out
        seed_args.group_col = "group"
        seed_args.sc_groups = None
        seed_args.replicates = "donors"
        try:
            run_single_cell(seed_args, parser)
        except (ValueError, RuntimeError) as exc:
            logger.warning(f"{seed_dir}: {exc}")
            return res, 1
        return res, 0 if os.path.exists(res) else 1

    runs = [(a, b, False) for a, b in pairs] + ([(a, b, True) for a, b in pairs] if args.shuffle_control else [])
    merged_all, summ_all = [], []
    for a, b, shuffle in runs:
        # the per-seed DSF runs name the sides sideA / sideB: DSF's contrast naming (make_names, the '_vs_' split
        # behind delta_PSI) does not survive cell-group names with '_' or a leading digit (Cluster_0, 0)
        cells = {"sideA": cg.barcode.values[labels == a].tolist(), "sideB": cg.barcode.values[labels == b].tolist()}
        tag = psr.contrast_tag(a, b) + (".shuffled" if shuffle else "")
        logger.info(f"\n{'#' * 60}\nContrast {a} vs {b}{' (shuffled labels)' if shuffle else ''}\n{'#' * 60}")
        try:
            merged, summ = psr.run_contrast(cells, os.path.join(args.output_dir, "contrasts", tag), args.n_pseudoreps,
                                            seeds, shuffle, source_col, os.path.abspath(source), runner, min_abs,
                                            args.min_stable_seeds)
        except RuntimeError as exc:
            logger.warning(f"contrast {tag}: {exc}; skipped")
            continue
        for df in (merged, summ):
            df.insert(0, "control", "shuffled" if shuffle else ("null_split" if args.null_split else "none"))
            df.insert(0, "contrast", f"{a}_vs_{b}")
        merged_all.append(merged)
        summ_all.append(summ)
        logger.info(f"{a} vs {b}{' (shuffled)' if shuffle else ''}: {int(merged.stable.sum())} stable introns")
    if not merged_all:
        raise SystemExit("no contrast completed")
    merged = pd.concat(merged_all, ignore_index=True)
    merged.to_csv(os.path.join(args.output_dir, "stability.all.tsv"), sep="\t", index=False, na_rep="NA")
    merged[merged.stable].to_csv(os.path.join(args.output_dir, "stability.stable_introns.tsv"), sep="\t", index=False,
                                 na_rep="NA")
    pd.concat(summ_all, ignore_index=True).to_csv(os.path.join(args.output_dir, "stability.summary.tsv"), sep="\t",
                                                  index=False)
    logger.info(f"Combined stability table: {os.path.join(args.output_dir, 'stability.all.tsv')}")


def run_termini(args, parser):
    """--feature termini: TSS / PolyA site usage from LRAA's per-cell site counts (util/sc_termini.py)."""
    if args.termini_engine == "dexseq" and args.replicates != "pseudo":
        parser.error("--termini_engine dexseq applies to --replicates pseudo")
    n_inputs = sum(bool(x) for x in (args.site_counts, args.site_sparse))
    if n_inputs > 1:
        parser.error("give only one of --site_counts / --site_sparse")
    if args.site_sparse and not (args.site_table and args.cell_groups):
        parser.error("--site_sparse requires --site_table and --cell_groups")
    if not n_inputs and not args.samples:
        parser.error("--feature termini requires --site_counts, --site_sparse, or --samples with a site_counts / "
                     "site_sparse column")
    if not n_inputs and not args.site_table:
        parser.error("--feature termini with --samples requires --site_table")
    kinds = [k.strip() for k in args.site_kinds.split(",") if k.strip()]
    if not kinds:
        parser.error("--site_kinds is empty")
    if args.site_sparse and set(kinds) - {"TSS", "PolyA"}:
        parser.error("--site_sparse input carries TSS and PolyA sites only; other kinds need --site_counts")
    if args.min_abs_delta is None:
        args.min_abs_delta = 0.2
    if args.replicates == "pseudo":
        validate_pseudo_args(args, parser)
        if args.samples and not n_inputs:
            n = len(pd.read_csv(args.samples, sep="\t", comment="#", dtype=str))
            if n != 1:
                parser.error("--replicates pseudo tests cell groups of one specimen: give one input")
    else:
        if not args.samples:
            parser.error("--replicates donors requires --samples (sample_id, the --group_col column, and "
                         "site_counts / site_sparse per sample)")
        if args.shuffle_control or args.null_split or args.contrasts_file:
            parser.error("--shuffle_control, --null_split and --contrasts_file apply to --replicates pseudo")
        try:
            parse_contrast(args.contrast)
        except ValueError as exc:
            parser.error(str(exc))
    os.makedirs(args.output_dir, exist_ok=True)
    write_run_info(args)
    try:
        _util_import("sc_termini").run(args)
    except ValueError as exc:
        parser.error(str(exc))


def main():
    parser = argparse.ArgumentParser(
        description="Run full differential splicing analysis pipeline",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"Diff-Splice-Finder {VERSION}",
    )
    
    # Input files
    parser.add_argument(
        "--matrix",
        type=str,
        default=None,
        help=(
            "Input intron count matrix (supports .tsv or .tsv.gz). "
            "If omitted, --samples must be a BAM manifest and --genome_fa is required."
        ),
    )
    
    parser.add_argument(
        "--samples",
        type=str,
        default=None,
        help=(
            "Sample metadata TSV. Matrix mode expects sample_id and group columns. "
            "BAM mode expects sample_type, replicate_id, and bam_file columns."
        ),
    )
    
    parser.add_argument(
        "--output_dir",
        type=str,
        required=True,
        help="Output directory for results",
    )

    parser.add_argument(
        "--genome_fa",
        type=str,
        default=None,
        help="Reference genome FASTA required when --matrix is omitted and introns are counted from BAMs",
    )
    
    parser.add_argument(
        "--gtf",
        type=str,
        default=None,
        help="GTF annotation file for gene annotation and known/novel intron status (optional)",
    )
    parser.add_argument(
        "--intron_annotations",
        type=str,
        default=None,
        help=(
            "Precomputed matrix-aligned intron annotation TSV. When supplied, "
            "gene columns are loaded from this artifact instead of parsing --gtf."
        ),
    )


    parser.add_argument(
        "--offset_matrix",
        type=str,
        default=None,
        help="Precomputed intron x sample raw denominator matrix. Required in matrix mode.",
    )

    parser.add_argument(
        "--site_depth_window_radius",
        type=int,
        default=10,
        help="Bases in each exon-adjacent depth window",
    )

    parser.add_argument(
        "--retained_depth_inner_offset",
        type=int,
        default=20,
        help="Bases inside the intron to skip before retained-depth windows begin",
    )

    parser.add_argument(
        "--retained_depth_window_radius",
        type=int,
        default=None,
        help="Bases in each intron-interior retained-depth window; defaults to --site_depth_window_radius",
    )

    parser.add_argument(
        "--site_depth_min_mapq",
        type=int,
        default=60,
        help="Minimum mapping quality for reads counted in depth denominators",
    )

    parser.add_argument(
        "--site_depth_strand_mode",
        choices=["unstranded", "F", "R", "FR", "RF"],
        default="unstranded",
        help=(
            "Strand mode for BAM-manifest depth denominators. "
            "F/R are single-end modes; FR/RF are paired-end modes describing "
            "read1/read2 orientations relative to the transcript."
        ),
    )

    # Filtering parameters
    parser.add_argument(
        "--min_intron_count",
        type=int,
        default=10,
        help="Minimum total count for an intron",
    )
    
    parser.add_argument(
        "--min_intron_samples",
        type=int,
        default=2,
        help="Minimum samples with non-zero counts for an intron",
    )
    
    parser.add_argument(
        "--min_offset_depth",
        type=int,
        default=5,
        help="Minimum splice-plus-retained PSI denominator depth required in a sample [default: 5]",
    )

    parser.add_argument(
        "--min_offset_samples",
        type=int,
        default=2,
        help="Minimum samples meeting --min_offset_depth [default: 2]",
    )

    parser.add_argument(
        "--min_other_depth",
        type=int,
        default=1,
        help="Alternative-observed filter: minimum reads of the alternative to an intron (its model denominator minus "
             "its own count: competing splices and retained reads) required in a sample; 0 disables [default: 1, i.e. observed at all]",
    )

    parser.add_argument(
        "--min_other_samples",
        type=int,
        default=2,
        help="Alternative-observed filter: minimum samples meeting --min_other_depth [default: 2]",
    )

    parser.add_argument(
        "--testable_filter",
        choices=["tarone", "none"],
        default="tarone",
        help="Drop introns that cannot reach significance for any sample labelling given their pooled junction and "
             "alternative reads (Tarone 1990; Gilbert 2005), before BH [default: tarone]",
    )

    parser.add_argument(
        "--tarone_alpha",
        type=float,
        default=0.05,
        help="Level used to find the testable set for --testable_filter tarone [default: 0.05]",
    )

    parser.add_argument(
        "--min_other_total",
        type=int,
        default=0,
        help="Alternative-observed filter: minimum alternative reads (D - Y) summed over all samples; 0 disables "
             "[default: 0]",
    )

    parser.add_argument(
        "--min_other_fraction",
        type=float,
        default=0.25,
        help="Offset mode: minimum fraction of samples with D - Y > 0 [default: 0.25]",
    )

    parser.add_argument(
        "--keep_noncanonical",
        action="store_true",
        help="Keep non-canonical splice sites",
    )
    
    # Statistical model parameters
    parser.add_argument(
        "--group_col",
        type=str,
        default="group",
        help="Column name for sample groups in metadata file",
    )
    
    parser.add_argument(
        "--batch_col",
        type=str,
        default=None,
        help="Optional column name for batch effects",
    )

    parser.add_argument(
        "--covariate_cols",
        type=str,
        default=None,
        help=(
            "Comma-separated sample-metadata columns to adjust for (categorical or numeric). "
            "Each enters the DEXSeq models as covariate:exon. DEXSeq interaction engine only."
        ),
    )

    parser.add_argument(
        "--sva",
        type=str,
        default=None,
        help=(
            "Estimate surrogate variables from the filtered introns' focal-vs-other log-odds and adjust for "
            "them: 'auto' (number chosen by sva::num.sv) or an integer. Each enters as sv:exon. "
            "DEXSeq interaction engine only; needs the sva R package."
        ),
    )

    parser.add_argument(
        "--sva_max_cor",
        type=float,
        default=0.8,
        help="Drop surrogate variables whose |correlation| with condition is at or above this",
    )
    
    parser.add_argument(
        "--contrast",
        type=str,
        default=None,
        help=(
            "Single contrast to test (e.g., 'perturb,control' where log2FC = perturb/control); required except "
            "with --replicates pseudo, where it names cell groups: 'A,B', 'A,B;C,D' or 'all' (default: all pairs)"
        ),
    )
    
    parser.add_argument(
        "--fdr_threshold",
        type=float,
        default=0.05,
        help="FDR threshold for significance",
    )
    
    parser.add_argument(
        "--min_logFC",
        type=float,
        default=0.0,
        help="Minimum absolute log2FC for significance",
    )
    
    # PSI filtering parameters
    parser.add_argument(
        "--min_delta_psi",
        type=float,
        default=0.0,
        help=(
            "Minimum absolute delta PSI required before statistical testing [default: 0, no prefilter]. "
            "A pre-test delta PSI filter raises the false-call rate on null comparisons; prefer filtering results."
        ),
    )
    
    # Pipeline control
    parser.add_argument(
        "--cpu",
        type=int,
        default=1,
        help="Parallel jobs for BAM intron counting (samples in parallel, then contigs within a sample)",
    )
    
    parser.add_argument(
        "--force_rerun",
        action="store_true",
        help="Force rerun of all steps even if output files exist (disables resume)",
    )

    parser.add_argument(
        "--offset_mode",
        choices=sorted(OFFSET_MODE_SPECS),
        default="splice_plus_retained",
        help=(
            "Denominator mode for statistical model inputs. PSI, delta PSI, and pre-test "
            "denominator filtering always use splice_plus_retained depth. "
            "splice_vs_rest changes only the model denominator by adding gene-total "
            "junction counts; requires --gtf."
        ),
    )

    parser.add_argument(
        "--stat_mode",
        choices=["offset", "interaction"],
        default="interaction",
        help=(
            "Statistical model. "
            "interaction (default): focal/other interaction model testing the "
            "focal/other ratio change between groups "
            "(logFC is a log2 odds ratio, not a PSI log-ratio). "
            "offset: edgeR NB GLM with log-depth offset "
            "(logFC approximates log2 PSI ratio). "
            "Use --intx_engine to choose edgeR or DEXSeq for interaction mode."
        ),
    )

    parser.add_argument(
        "--intx_engine",
        type=normalize_intx_engine,
        default="DEXSeq",
        help=(
            "Interaction-mode engine. Applies only with --stat_mode interaction. "
            "DEXSeq (default) uses the DEXSeq package with focal and other counts; "
            "edgeR uses a stacked focal/other NB LRT on the same inputs."
        ),
    )

    parser.add_argument(
        "--fdr_strata",
        type=str,
        default=None,
        help=(
            "Optional TSV (chrom, start, end, stratum; start/end = first/last intron base) defining a priori strata. "
            "FDR is then Benjamini-Hochberg within each stratum (introns not listed form the stratum 'other'); "
            "the unstratified FDR is kept as FDR_unstratified. Off by default"
        ),
    )

    parser.add_argument(
        "--bb_alternative",
        choices=["two-sided", "greater", "less"],
        default="two-sided",
        help="betabinom engine: alternative hypothesis for group1 vs group2 usage (greater = group1 higher)",
    )

    parser.add_argument(
        "--bb_min_samples",
        type=int,
        default=3,
        help="betabinom engine: minimum samples with denominator > 0 in each group for a test",
    )

    sc = parser.add_argument_group(
        "single-cell mode",
        "UMI-collapsed pseudobulk per cell group (see README, 'Single-cell / single-nucleus mode')",
    )
    sc.add_argument(
        "--single_cell",
        action="store_true",
        help=(
            "Single-cell mode: --samples lists sample_id, the contrast column and one input per sample "
            "(bam_file, read_table or junction_table); --cell_groups maps barcodes to cell groups. "
            "Molecules are collapsed by (sample, barcode, UMI, intron), pseudobulked per sample x cell group, "
            "and each cell group is analysed separately with samples (donors) as replicates."
        ),
    )
    sc.add_argument("--cell_groups", type=str, default=None,
                    help="Single-cell mode: TSV with sample_id, barcode, cell_group")
    sc.add_argument("--barcode_tag", type=str, default="CB",
                    help="Single-cell mode: cell-barcode BAM tag (also the barcode column name of read / junction tables)")
    sc.add_argument("--umi_tag", type=str, default="UB",
                    help="Single-cell mode: UMI BAM tag (also the UMI column name of read tables), e.g. UB or XM")
    sc.add_argument("--sc_read_strand", choices=["minimap2_ts", "alignment", "unstranded"], default="minimap2_ts",
                    help=(
                        "Single-cell mode: transcript strand of a read. minimap2_ts: alignment orientation flipped "
                        "when ts:A:- (reads without ts are unstranded and do not count toward junctions); "
                        "a 'strand' column in read / junction tables is used as given"
                    ))
    sc.add_argument("--sc_min_mapq", type=int, default=1, help="Single-cell mode: minimum read MAPQ")
    sc.add_argument("--sc_min_intron_length", type=int, default=30,
                    help="Single-cell mode: minimum N-gap length counted as an intron")
    sc.add_argument("--min_cells_per_pseudobulk", type=int, default=50,
                    help="Single-cell mode: a (sample, cell group) pseudobulk enters that group's analysis only with at least this many cells")
    sc.add_argument("--min_competitor_count", type=int, default=1,
                    help=(
                        "Single-cell mode: a canonical intron contributes to other introns' splice-site depth only with "
                        "at least this many molecules over all samples and groups (noise floor for competitors)"
                    ))
    sc.add_argument("--sc_groups", type=str, default=None,
                    help="Single-cell mode: comma-separated cell groups to analyse (default: all)")
    sc.add_argument("--sc_retention", action="store_true",
                    help=(
                        "Single-cell mode: add UMI-aware retained molecules (reads running from the exon across the site "
                        "into the retained window) to each site depth. Off by default; needs read-level input"
                    ))
    sc.add_argument("--require_annotated_end", action="store_true",
                    help="Single-cell mode: test only introns with at least one end at a --gtf splice site")
    sc.add_argument("--test_novel_only", action="store_true",
                    help="Single-cell mode: test only introns absent from --gtf (annotated introns still count in site depth)")


    rep = parser.add_argument_group(
        "replicate design and feature type (single-cell)",
        "Donors as replicates or pseudo-replicates with seed stability, for introns or termini (see README, "
        "'Pseudo-replicates and termini')",
    )
    rep.add_argument("--feature", choices=["introns", "termini"], default="introns",
                     help=(
                         "Feature tested. introns: splice junctions (needs --single_cell for the single-cell modes). "
                         "termini: TSS / PolyA site usage from LRAA's per-cell site counts (always single-cell)"
                     ))
    rep.add_argument("--replicates", choices=["donors", "pseudo"], default="donors",
                     help=(
                         "donors: samples are the replicates, each cell group analysed separately (as --single_cell). "
                         "pseudo: one specimen; the cells of each side of a cell-group contrast are dealt at random "
                         "into --n_pseudoreps pseudo-replicates, repeated over --n_seeds seeds"
                     ))
    rep.add_argument("--n_pseudoreps", type=int, default=3, help="Pseudo-replicates per side")
    rep.add_argument("--n_seeds", type=int, default=5, help="Random seeds (splits) per contrast")
    rep.add_argument("--first_seed", type=int, default=1, help="Seeds are --first_seed .. --first_seed + --n_seeds - 1")
    rep.add_argument("--min_stable_seeds", type=int, default=4,
                     help="A feature is stable when significant in at least this many seeds")
    rep.add_argument("--min_abs_delta", type=float, default=None,
                     help=(
                         "A seed's call (pseudo) or a site's call (termini donors) also needs |delta usage / PSI| "
                         ">= this [default: 0.2 for termini, 0 for introns]"
                     ))
    rep.add_argument("--min_cells_per_group", type=int, default=30,
                     help="Pseudo-replicates: cell groups with fewer cells are not tested")
    rep.add_argument("--contrasts_file", type=str, default=None,
                     help="Pseudo-replicates: TSV of cell-group pairs (group1<tab>group2), one contrast per line")
    rep.add_argument("--shuffle_control", action="store_true",
                     help=(
                         "Pseudo-replicates: also test a shuffled-label twin of every contrast (the two sides' cells "
                         "pooled and dealt back at random keeping the sizes; new permutation per seed)"
                     ))
    rep.add_argument("--null_split", type=lambda x: [g for g in x.split(",") if g], default=None,
                     help=(
                         "Pseudo-replicates null control (a run of its own): comma-separated cell groups, each halved "
                         "at random, the halves tested against each other"
                     ))
    rep.add_argument("--null_split_seed", type=int, default=11, help="Seed of the --null_split halving")
    rep.add_argument("--site_counts", type=str, default=None,
                     help=(
                         "Termini: prefix of LRAA's combined site counts (PREFIX.site_counts.mtx.gz, .sites.tsv.gz, "
                         ".barcodes.tsv.gz; site table PREFIX.sites.tsv)"
                     ))
    rep.add_argument("--site_sparse", type=str, default=None,
                     help="Termini: prefix of LRAA's PREFIX.TSS-sparseM/ and PREFIX.PolyA-sparseM/ dirs")
    rep.add_argument("--site_table", type=str, default=None,
                     help="Termini: LRAA site table (site_id, kind, gene_key, gene_symbol, competing)")
    rep.add_argument("--site_kinds", type=str, default="TSS,PolyA", help="Termini: site kinds to test (the site table's kind column: TSS, PolyA, or another LRAA "
                          "feature kind such as SplicePattern / IsoformTermini with its features table)")
    rep.add_argument("--termini_engine", choices=["betabinom", "dexseq"], default="betabinom",
                     help=(
                         "Termini test. betabinom: per-contrast beta-binomial on pseudo-replicates dealt per pair. "
                         "dexseq (pseudo-replicates only): LRAA site_usage_dexseq.R's test, all-group DEXSeq fit per "
                         "seed with a gene screen, then each pair's LRT with the all-group dispersions"
                     ))
    rep.add_argument("--dexseq_dispersion_parts", type=int, default=8,
                     help="Termini dexseq: fixed blocks DEXSeq fits dispersions in (results do not depend on --cpu)")
    rep.add_argument("--min_site_count", type=int, default=10, help="Termini: minimum molecules at a site, all cells")
    rep.add_argument("--min_site_usage", type=float, default=0.1,
                     help="Termini: a site needs this usage in some cell group (with --min_gene_group_count)")
    rep.add_argument("--min_gene_group_count", type=int, default=20,
                     help="Termini: gene molecules needed in that cell group for --min_site_usage to count")
    rep.add_argument("--min_sites_per_gene", type=int, default=2, help="Termini: tested sites needed per gene")

    def option_given(name):
        return any(arg == name or arg.startswith(name + "=") for arg in sys.argv[1:])

    intx_engine_was_provided = option_given("--intx_engine")
    args = parser.parse_args()
    if args.feature == "termini":
        if not option_given("--intx_engine"):
            args.intx_engine = "betabinom"
        return run_termini(args, parser)
    termini_only = [opt for opt in ("--site_counts", "--site_sparse", "--site_table", "--site_kinds",
                                    "--termini_engine", "--dexseq_dispersion_parts",
                                    "--min_site_count", "--min_site_usage", "--min_gene_group_count",
                                    "--min_sites_per_gene") if option_given(opt)]
    if termini_only:
        parser.error(f"{', '.join(termini_only)} require --feature termini")
    if args.single_cell:
        # single-cell defaults: beta-binomial engine and label-free UMI filters (bulk defaults unchanged)
        for opt, value in SC_DEFAULTS.items():
            if not option_given("--" + opt):
                setattr(args, opt, value)
    if args.single_cell and args.replicates == "pseudo":
        return run_single_cell_pseudo(args, parser)
    pseudo_only = [opt for opt in ("--n_pseudoreps", "--n_seeds", "--first_seed", "--min_stable_seeds",
                                   "--min_abs_delta", "--min_cells_per_group", "--contrasts_file", "--shuffle_control",
                                   "--null_split", "--null_split_seed") if option_given(opt)]
    if args.replicates == "pseudo" or pseudo_only:
        if pseudo_only:
            parser.error(f"{', '.join(pseudo_only)} require --replicates pseudo with --single_cell or --feature termini")
        parser.error("--replicates pseudo requires --single_cell or --feature termini")
    if not args.samples:
        parser.error("the following arguments are required: --samples")

    # Validate mutually exclusive options
    try:
        parse_contrast(args.contrast)
    except ValueError as exc:
        parser.error(str(exc))

    if args.single_cell:
        return run_single_cell(args, parser)
    sc_only = [opt for opt, val in (("--cell_groups", args.cell_groups), ("--sc_retention", args.sc_retention),
                                    ("--require_annotated_end", args.require_annotated_end),
                                    ("--test_novel_only", args.test_novel_only),
                                    ("--sc_groups", args.sc_groups)) if val]
    if sc_only:
        parser.error(f"{', '.join(sc_only)} require --single_cell")

    bam_input_mode = args.matrix is None
    if not args.matrix and not args.genome_fa:
        parser.error("--genome_fa is required when --matrix is omitted and BAMs are counted from --samples")
    if bam_input_mode and args.offset_matrix:
        parser.error(
            "When --matrix is omitted, depth matrices are generated from the BAMs listed in --samples; "
            "do not also provide --offset_matrix."
        )
    if not bam_input_mode and not args.offset_matrix:
        parser.error("Matrix mode requires --offset_matrix")
    if OFFSET_MODE_SPECS[args.offset_mode].get("requires_gtf") and not args.gtf:
        parser.error(f"--offset_mode {args.offset_mode} requires --gtf for gene assignment")
    if args.sva and not (args.stat_mode == "interaction" and args.intx_engine == "DEXSeq"):
        parser.error("--sva requires --stat_mode interaction --intx_engine DEXSeq")
    if args.covariate_cols and not (args.stat_mode == "interaction" and args.intx_engine in ("DEXSeq", "betabinom")):
        parser.error("--covariate_cols requires --stat_mode interaction --intx_engine DEXSeq or betabinom")
    if args.stat_mode != "interaction" and intx_engine_was_provided:
        parser.error("--intx_engine applies only with --stat_mode interaction")
    if not 0 < args.min_other_fraction <= 1:
        parser.error("--min_other_fraction must lie in (0, 1]")
    if args.keep_noncanonical:
        parser.error("Noncanonical introns are not supported in the offset-mode refactor; omit --keep_noncanonical")
    
    # Create output directory and workdir for intermediates
    os.makedirs(args.output_dir, exist_ok=True)
    workdir = os.path.join(args.output_dir, "workdir")
    os.makedirs(workdir, exist_ok=True)

    write_run_info(args)

    matrix_file = args.matrix
    samples_file = args.samples
    offset_matrix_file = args.offset_matrix

    if bam_input_mode:
        logger.info("=== Preparing count and offset matrices from BAM manifest ===")
        prepared_inputs = prepare_inputs_from_bam_manifest(
            samples_manifest=args.samples,
            genome_fa=args.genome_fa,
            workdir=workdir,
            force_rerun=args.force_rerun,
            site_depth_window_radius=args.site_depth_window_radius,
            retained_depth_inner_offset=args.retained_depth_inner_offset,
            retained_depth_window_radius=args.retained_depth_window_radius,
            min_mapping_quality=args.site_depth_min_mapq,
            site_depth_strand_mode=args.site_depth_strand_mode,
            cpu=args.cpu,
        )
        matrix_file = prepared_inputs["matrix"]
        samples_file = prepared_inputs["samples"]
        offset_matrix_file = prepared_inputs[OFFSET_MODE_SPECS[args.offset_mode]["denominator_key"]]

    if not file_exists_and_valid(offset_matrix_file):
        parser.error(
            f"Offset denominator matrix not found or empty for mode {args.offset_mode}: "
            f"{offset_matrix_file}. If resuming an older BAM-mode run, rerun with --force_rerun."
        )
    
    run_matrix_pipeline(
        args, matrix_file, samples_file, offset_matrix_file, args.output_dir,
        input_mode_label='BAM manifest' if bam_input_mode else 'matrix',
    )


if __name__ == "__main__":
    main()
