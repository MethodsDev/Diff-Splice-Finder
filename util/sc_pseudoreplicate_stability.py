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
    seed<N>/samples.tsv, seed<N>/cell_groups.tsv   the split given to DSF (sides named sideA = --group1,
                                                   sideB = --group2)
    seed<N>/dsf/                                   DSF's own output for that seed
    stability.all.tsv               one row per (cell_group, intron_id) tested under any seed
    stability.stable_introns.tsv    the stable rows
    stability.summary.tsv           per seed: introns tested, significant; and the stable count
"""

import argparse
import os
import subprocess
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
# the split, merge and per-contrast seed loop are shared with DSF.py --single_cell --replicates pseudo
from sc_pseudoreps import ANNOT, merge, run_contrast, split_cells, write_split  # noqa: E402,F401

DSF = os.path.join(os.path.dirname(HERE), "DSF.py")
SOURCE_COLUMNS = ("bam_file", "read_table", "junction_table")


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

    seeds = list(range(a.first_seed, a.first_seed + a.n_seeds))
    # DSF runs each seed with the sides named sideA / sideB: its contrast naming (make_names, the '_vs_' split behind
    # delta_PSI) does not survive names with '_' or a leading digit (Cluster_0, 0)
    cells = {"sideA": cells[n1], "sideB": cells[n2]}
    try:
        _, summ = run_contrast(cells, a.output_dir, a.n_pseudoreps, seeds, a.shuffle, a.source_col,
                               os.path.abspath(a.source), lambda d, c: run_seed(d, c, dsf_args, a.dsf),
                               a.min_abs_dpsi, a.min_stable_seeds, jobs=a.jobs)
    except RuntimeError as exc:
        sys.exit(f"{exc}; see {a.output_dir}/seed<N>/dsf.log")
    print(summ.to_string(index=False), file=sys.stderr)


if __name__ == "__main__":
    main()
