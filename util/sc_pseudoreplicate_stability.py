#!/usr/bin/env python3
"""
Within-specimen DSF-sc contrasts with pseudo-replicates, repeated over random seeds.

With one donor (or one specimen), there are no biological replicates. This driver
compares two sets of cells within the specimen, for example two cell types or two
sets of clusters, and gives DSF --single_cell the replicate structure it needs:

  1. Each side's cells are dealt at random into --n_pseudoreps pseudo-replicates of
     near-equal size. Each pseudo-replicate becomes a DSF "sample", and all cells sit
     in one cell group, "all".
  2. DSF --single_cell runs on that split.
  3. Steps 1-2 are repeated for --n_seeds seeds (--first_seed, --first_seed + 1, ...).
  4. The per-seed results are merged. An intron is "stable" when DSF calls it
     significant (DSF's own `significant` column, optionally also |delta PSI| >=
     --min_abs_dpsi) under at least --min_stable_seeds of the seeds.

Why repeat: pseudo-replicates measure cell-to-cell sampling noise only, so the
p-values are not calibrated as population-level inference. They depend on which
cells land together, and one split can make a borderline intron look significant
by chance. Requiring the call under most of several random splits keeps the ones
that do not depend on the split.

--shuffle permutes the side labels over the pooled cells of both sides before the
split, keeping the side sizes; a new permutation is drawn per seed. Run it as a null
control next to the real contrast: it should give few or no stable introns.

The results are a ranking within the sampled cells of one specimen, not evidence
that the difference recurs across donors (docs/SINGLE_CELL_TRANSCRIPTOMICS.md,
"Single-Donor, Within-Specimen Analysis").

Example:
    util/sc_pseudoreplicate_stability.py \\
        --cell_labels clusters.tsv --barcode_col cell_barcode --label_col seurat_clusters \\
        --group1 memCD4=0,5 --group2 naiveCD4=3,7 \\
        --source_col junction_table --source PBMC.junctions.tsv.gz \\
        --output_dir out/memCD4_vs_naiveCD4 --min_abs_dpsi 0.2 \\
        -- --genome_fa GRCh38.fa --gtf genes.gtf --barcode_tag CB --umi_tag XM

Everything after "--" goes to DSF.py unchanged.

Outputs in --output_dir:
    seed<N>/samples.tsv, seed<N>/cell_groups.tsv   the split given to DSF
    seed<N>/dsf/                                   DSF's own output for that seed
    stability.all.tsv               one row per (cell_group, intron_id) tested under any seed
    stability.stable_introns.tsv    the stable rows
    stability.summary.tsv           per seed: introns tested, significant; and the stable count
"""

import argparse
import os
import random
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DSF = os.path.join(os.path.dirname(HERE), "DSF.py")
SOURCE_COLUMNS = ("bam_file", "read_table", "junction_table")
# annotation columns carried over from the first seed that tested the intron
ANNOT = ["chr", "start", "end", "strand", "donor", "acceptor", "splice_pair", "splice_flag",
         "gene_name", "intron_status", "overlapping_genes"]


def parse_group(text):
    name, _, labels = text.partition("=")
    labs = [x for x in labels.split(",") if x]
    if not name or not labs:
        raise argparse.ArgumentTypeError(f"expected NAME=label1,label2,...; got {text!r}")
    return name, labs


def read_labels(path, barcode_col, label_col):
    df = pd.read_csv(path, sep="\t", dtype=str)
    missing = {barcode_col, label_col} - set(df.columns)
    if missing:
        sys.exit(f"--cell_labels {path} lacks column(s) {sorted(missing)}")
    df = df[[barcode_col, label_col]].dropna()
    dup = df[barcode_col].duplicated()
    if dup.any():
        sys.exit(f"--cell_labels: {dup.sum()} barcode(s) listed more than once")
    return df.rename(columns={barcode_col: "barcode", label_col: "label"})


def split_cells(cells, n_reps, seed, shuffle):
    """{side: [barcodes]} -> {(side, rep): [barcodes]}; deterministic for a given seed."""
    rng = random.Random(seed)
    sides = list(cells)
    if shuffle:
        pooled = sorted(b for s in sides for b in cells[s])
        rng.shuffle(pooled)
        sizes = [len(cells[s]) for s in sides]
        cells, start = {}, 0
        for s, n in zip(sides, sizes):
            cells[s] = pooled[start:start + n]
            start += n
    out = {}
    for s in sides:
        bcs = sorted(cells[s])
        rng.shuffle(bcs)
        for r in range(n_reps):
            out[(s, r + 1)] = bcs[r::n_reps]
    return out


def write_split(seed_dir, split, source_col, source):
    os.makedirs(seed_dir, exist_ok=True)
    with open(os.path.join(seed_dir, "samples.tsv"), "w") as s, \
            open(os.path.join(seed_dir, "cell_groups.tsv"), "w") as g:
        s.write(f"sample_id\tgroup\t{source_col}\n")
        g.write("sample_id\tbarcode\tcell_group\n")
        for (side, rep), bcs in split.items():
            sid = f"{side}_r{rep}"
            s.write(f"{sid}\t{side}\t{source}\n")
            for b in bcs:
                g.write(f"{sid}\t{b}\tall\n")


def run_seed(seed_dir, contrast, dsf_args, dsf_py):
    out = os.path.join(seed_dir, "dsf")
    os.makedirs(out, exist_ok=True)
    res = os.path.join(out, "sc_results.all.tsv")
    if os.path.exists(res):
        return res, 0
    cmd = [sys.executable, dsf_py, "--single_cell", "--samples", os.path.join(seed_dir, "samples.tsv"),
           "--cell_groups", os.path.join(seed_dir, "cell_groups.tsv"), "--contrast", contrast,
           "--output_dir", out] + list(dsf_args)
    with open(os.path.join(seed_dir, "dsf.log"), "w") as log:
        rc = subprocess.call(cmd, stdout=log, stderr=subprocess.STDOUT)
    return res, rc


def merge(results, min_abs_dpsi, min_stable):
    """results: {seed: DataFrame of sc_results.all.tsv} -> (merged table, per-seed summary rows)."""
    key = ["cell_group", "intron_id"]
    merged, summary, annot = None, [], []
    for seed, df in sorted(results.items()):
        sig = df["significant"].astype(str).str.lower().eq("true")
        if min_abs_dpsi > 0 and "delta_PSI" in df.columns:
            sig &= df["delta_PSI"].abs() >= min_abs_dpsi
        part = df[key].copy()
        part[f"PValue_s{seed}"] = df["PValue"].values
        part[f"FDR_s{seed}"] = df["FDR"].values
        part[f"delta_PSI_s{seed}"] = df["delta_PSI"].values if "delta_PSI" in df.columns else np.nan
        part[f"sig_s{seed}"] = sig.values
        summary.append(dict(seed=seed, introns_tested=int(df["PValue"].notna().sum()), significant=int(sig.sum())))
        annot.append(df[key + [c for c in ANNOT if c in df.columns]])
        merged = part if merged is None else merged.merge(part, on=key, how="outer")
    seeds = sorted(results)
    sig_cols = [f"sig_s{s}" for s in seeds]
    merged[sig_cols] = merged[sig_cols].fillna(False).astype(bool)
    merged["n_seeds_tested"] = merged[[f"PValue_s{s}" for s in seeds]].notna().sum(axis=1)
    merged["n_seeds_significant"] = merged[sig_cols].sum(axis=1)
    merged["median_FDR"] = merged[[f"FDR_s{s}" for s in seeds]].median(axis=1, skipna=True)
    merged["median_delta_PSI"] = merged[[f"delta_PSI_s{s}" for s in seeds]].median(axis=1, skipna=True)
    merged["stable"] = merged["n_seeds_significant"] >= min_stable
    ann = pd.concat(annot).drop_duplicates(key)
    merged = ann.merge(merged, on=key, how="right")
    merged = merged.sort_values(["stable", "n_seeds_significant", "median_FDR"], ascending=[False, False, True])
    return merged, summary


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    dsf_args = []
    if "--" in argv:
        i = argv.index("--")
        argv, dsf_args = argv[:i], argv[i + 1:]
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cell_labels", required=True, help="TSV with a barcode column and a label (cell type / cluster) column")
    ap.add_argument("--barcode_col", default="barcode")
    ap.add_argument("--label_col", default="label")
    ap.add_argument("--group1", required=True, type=parse_group, help="NAME=label1,label2,...: the first side")
    ap.add_argument("--group2", required=True, type=parse_group, help="NAME=label1,label2,...: the second side")
    ap.add_argument("--source_col", required=True, choices=SOURCE_COLUMNS, help="DSF --samples input column")
    ap.add_argument("--source", required=True, help="the BAM, read table or junction table holding all the cells")
    ap.add_argument("--n_pseudoreps", type=int, default=3)
    ap.add_argument("--n_seeds", type=int, default=5)
    ap.add_argument("--first_seed", type=int, default=1)
    ap.add_argument("--min_stable_seeds", type=int, default=4)
    ap.add_argument("--min_abs_dpsi", type=float, default=0.0,
                    help="also require |delta_PSI| >= this for a seed's call (DSF's own `significant` is always required)")
    ap.add_argument("--shuffle", action="store_true", help="null control: permute side labels (sizes kept), per seed")
    ap.add_argument("--jobs", type=int, default=1, help="seeds run at once (each DSF run uses its own --cpu)")
    ap.add_argument("--output_dir", required=True)
    ap.add_argument("--dsf", default=DSF, help=argparse.SUPPRESS)
    a = ap.parse_args(argv)
    if not 1 <= a.min_stable_seeds <= a.n_seeds:
        ap.error("--min_stable_seeds must be between 1 and --n_seeds")
    if a.n_pseudoreps < 2:
        ap.error("--n_pseudoreps must be at least 2")
    for bad in ("--samples", "--cell_groups", "--contrast", "--output_dir", "--single_cell"):
        if any(x == bad or x.startswith(bad + "=") for x in dsf_args):
            ap.error(f"{bad} is set by this driver; do not pass it after --")

    (n1, l1), (n2, l2) = a.group1, a.group2
    if n1 == n2:
        ap.error("--group1 and --group2 need different names")
    if set(l1) & set(l2):
        ap.error(f"labels on both sides: {sorted(set(l1) & set(l2))}")
    lab = read_labels(a.cell_labels, a.barcode_col, a.label_col)
    cells = {n1: lab.loc[lab.label.isin(l1), "barcode"].tolist(), n2: lab.loc[lab.label.isin(l2), "barcode"].tolist()}
    for n, labs in ((n1, l1), (n2, l2)):
        if not cells[n]:
            sys.exit(f"no cells with label(s) {labs} for {n}")
    print(f"{n1}: {len(cells[n1])} cells; {n2}: {len(cells[n2])} cells; {a.n_pseudoreps} pseudo-replicates per side; "
          f"seeds {a.first_seed}..{a.first_seed + a.n_seeds - 1}{' (shuffled labels)' if a.shuffle else ''}", file=sys.stderr)

    os.makedirs(a.output_dir, exist_ok=True)
    seeds = list(range(a.first_seed, a.first_seed + a.n_seeds))
    for s in seeds:
        write_split(os.path.join(a.output_dir, f"seed{s}"), split_cells(cells, a.n_pseudoreps, s, a.shuffle),
                    a.source_col, os.path.abspath(a.source))
    contrast = f"{n1},{n2}"
    with ThreadPoolExecutor(max_workers=max(1, a.jobs)) as pool:
        runs = dict(zip(seeds, pool.map(lambda s: run_seed(os.path.join(a.output_dir, f"seed{s}"), contrast, dsf_args, a.dsf),
                                        seeds)))
    failed = [s for s, (res, rc) in runs.items() if rc != 0 or not os.path.exists(res)]
    if failed:
        sys.exit(f"DSF failed for seed(s) {failed}; see {a.output_dir}/seed<N>/dsf.log")
    results = {s: pd.read_csv(res, sep="\t", low_memory=False) for s, (res, _) in runs.items()}
    merged, summary = merge(results, a.min_abs_dpsi, a.min_stable_seeds)
    merged.to_csv(os.path.join(a.output_dir, "stability.all.tsv"), sep="\t", index=False, na_rep="NA")
    merged[merged.stable].to_csv(os.path.join(a.output_dir, "stability.stable_introns.tsv"), sep="\t", index=False,
                                 na_rep="NA")
    summ = pd.DataFrame(summary)
    summ.loc[len(summ)] = dict(seed="stable", introns_tested=int((merged.n_seeds_tested > 0).sum()),
                               significant=int(merged.stable.sum()))
    summ.to_csv(os.path.join(a.output_dir, "stability.summary.tsv"), sep="\t", index=False)
    print(summ.to_string(index=False), file=sys.stderr)


if __name__ == "__main__":
    main()
