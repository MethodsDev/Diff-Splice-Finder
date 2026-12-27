#!/usr/bin/env python3
"""
Synthetic test for DSF.py --feature termini (all data generated here; no real reads).

Site table (LRAA layout) with TSS and PolyA sites:
    GT1 (TSS, 2 sites)    cell type X uses site a far more than Y        -> differential
    GT2 (TSS, 2 sites)    same usage in X, Y and Z                       -> not differential
    GP1 (PolyA, 3 sites)  X favours the proximal site, Y the distal one; a third site below the usage filter
    GP2 (PolyA, 2 sites)  same usage everywhere
    GS  (TSS, 1 site)     single tested site -> dropped by the site filter
    GN  (TSS, 2 sites)    competing = False -> dropped
Cells: one specimen, 150 X, 150 Y, 120 Z cells (Z like Y), in LRAA's combined site-count files.

Checks:
  1. pseudo-replicates, all pairs, --shuffle_control: the output layout LRAA's event caller reads; GT1 and GP1
     sites stable in X vs Y and X vs Z, not in Y vs Z; GT2 / GP2 never stable; filtered sites absent;
     stable => padj < FDR; the shuffled twins give no stable site;
  2. --null_split X: the halves X.h1 vs X.h2, no stable site;
  3. the same data as LRAA's per-kind sparse dirs + --cell_groups give the same pairwise table; --contrast X,Y
     tests only that pair;
  4. donors: 3 case + 3 control samples, cell groups T and B; GT1 differs between case and control in T only:
     significant in T, not in B; GT2 never;
  5. --termini_engine dexseq (skipped without the DEXSeq R package), on the same design plus 60 overdispersed
     background genes: GT1 / GP1 sites stable in X vs Y, equal-usage genes not, shuffled twins 0 stable;
     then the same counts as an LRAA feature kind (SplicePattern) with fractional EM-style counts: the counts reach R
     as real values and GT1 is still stable in X vs Y, not in Y vs Z.
  6. another feature kind (the TSS rows relabelled SplicePattern, fractional counts, feature table
     PREFIX.features.tsv found without --site_table), beta-binomial engine: GT1 stable in X vs Y, GT2 never;
     a --site_kinds value absent from the table is an error.
"""
import gzip
import os
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(HERE, "sc_termini_test_output")
PY = sys.executable
DSF = os.path.join(ROOT, "DSF.py")

# site_id, kind, gene, competing
SITES = [
    ("TSS:chrT:1000:+", "TSS", "GT1", "True"), ("TSS:chrT:1500:+", "TSS", "GT1", "True"),
    ("TSS:chrT:5000:+", "TSS", "GT2", "True"), ("TSS:chrT:5600:+", "TSS", "GT2", "True"),
    ("PolyA:chrT:3000:+", "PolyA", "GP1", "True"), ("PolyA:chrT:3800:+", "PolyA", "GP1", "True"),
    ("PolyA:chrT:4200:+", "PolyA", "GP1", "True"),
    ("PolyA:chrT:9000:+", "PolyA", "GP2", "True"), ("PolyA:chrT:9500:+", "PolyA", "GP2", "True"),
    ("TSS:chrT:12000:+", "TSS", "GS", "True"),
    ("TSS:chrT:15000:+", "TSS", "GN", "False"), ("TSS:chrT:15500:+", "TSS", "GN", "False"),
]
# per gene: molecules per cell (Poisson mean) and site probabilities per condition
PROBS = {
    "GT1": {"hi": [0.75, 0.25], "lo": [0.25, 0.75]},
    "GT2": {"hi": [0.5, 0.5], "lo": [0.5, 0.5]},
    "GP1": {"hi": [0.68, 0.30, 0.02], "lo": [0.28, 0.70, 0.02]},
    "GP2": {"hi": [0.6, 0.4], "lo": [0.6, 0.4]},
    "GS": {"hi": [1.0], "lo": [1.0]},
    "GN": {"hi": [0.8, 0.2], "lo": [0.2, 0.8]},
}
DIFF = {"TSS:chrT:1000:+", "TSS:chrT:1500:+", "PolyA:chrT:3000:+", "PolyA:chrT:3800:+"}
NULL_SITES = {"TSS:chrT:5000:+", "TSS:chrT:5600:+", "PolyA:chrT:9000:+", "PolyA:chrT:9500:+"}
DROPPED = {"PolyA:chrT:4200:+", "TSS:chrT:12000:+", "TSS:chrT:15000:+", "TSS:chrT:15500:+"}
PAIRWISE_COLS = ["gene_key", "site_id", "cluster_A", "cluster_B", "pvalue", "padj", "reads_A", "gene_reads_A",
                 "usage_A", "reads_B", "gene_reads_B", "usage_B", "delta_usage"]


def check(cond, msg):
    print(("[sc-termini] ok: " if cond else "[sc-termini] FAIL: ") + msg)
    if not cond:
        sys.exit(1)


def gene_key(g):
    return f"{g}|chrT|+"


def site_table(path, sites=None):
    rows = [dict(site_id=s, kind=k, chrom=s.split(":")[1], strand="+", pos=s.split(":")[2], gene_symbol=g,
                 gene_key=gene_key(g), competing=c) for s, k, g, c in (sites or SITES)]
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


def simulate(rng, conds, mean=6):
    """conds: per cell 'hi' / 'lo' -> sites x cells counts."""
    M = np.zeros((len(SITES), len(conds)), int)
    for g, pr in PROBS.items():
        rows = [i for i, s in enumerate(SITES) if s[2] == g]
        for j, c in enumerate(conds):
            n = rng.poisson(mean)
            M[rows, j] = rng.multinomial(n, pr[c])
    return M


def write_combined(prefix, M, barcodes, groups, sites=None):
    sites = sites or SITES
    m = sp.coo_matrix(M)
    with gzip.open(prefix + ".site_counts.mtx.gz", "wt") as fh:
        fh.write("%%MatrixMarket matrix coordinate integer general\n")
        fh.write(f"{M.shape[0]} {M.shape[1]} {m.nnz}\n")
        for r, c, v in zip(m.row + 1, m.col + 1, m.data):
            fh.write(f"{r} {c} {v}\n")
    with gzip.open(prefix + ".sites.tsv.gz", "wt") as fh:
        fh.writelines(s[0] + "\n" for s in sites)
    with gzip.open(prefix + ".barcodes.tsv.gz", "wt") as fh:
        fh.writelines(f"{b}\t{g}\n" for b, g in zip(barcodes, groups))
    site_table(prefix + ".sites.tsv", sites)


def as_feature_kind(prefix, M, barcodes, groups, sites, kind="SplicePattern"):
    """LRAA feature_counts_from_sparse_matrix.py layout: fractional counts (each molecule 0.9 or 1.1 cell-units,
    as EM shares are) and PREFIX.features.tsv (no PREFIX.sites.tsv) with the TSS rows relabelled as kind."""
    m = sp.coo_matrix(M)
    rng = np.random.default_rng(3)
    vals = m.data * rng.choice([0.9, 1.1], size=m.nnz)
    with gzip.open(prefix + ".site_counts.mtx.gz", "wt") as fh:
        fh.write("%%MatrixMarket matrix coordinate real general\n")
        fh.write(f"{M.shape[0]} {M.shape[1]} {m.nnz}\n")
        for r, c, v in zip(m.row + 1, m.col + 1, vals):
            fh.write(f"{r} {c} {v:.6f}\n")
    with gzip.open(prefix + ".sites.tsv.gz", "wt") as fh:
        fh.writelines(x[0] + "\n" for x in sites)
    with gzip.open(prefix + ".barcodes.tsv.gz", "wt") as fh:
        fh.writelines(f"{b}\t{g}\n" for b, g in zip(barcodes, groups))
    site_table(prefix + ".features.tsv", [(x[0], kind if x[1] == "TSS" else x[1], x[2], x[3]) for x in sites])


def write_sparse(prefix, M, barcodes):
    for kind in ("TSS", "PolyA"):
        d = f"{prefix}.{kind}-sparseM"
        os.makedirs(d, exist_ok=True)
        rows = [i for i, s in enumerate(SITES) if s[1] == kind][::-1]     # a different row order than the table
        scipy.io.mmwrite(os.path.join(d, "matrix.mtx"), sp.coo_matrix(M[rows]), field="integer")
        with open(os.path.join(d, "matrix.mtx"), "rb") as src, gzip.open(os.path.join(d, "matrix.mtx.gz"), "wb") as dst:
            shutil.copyfileobj(src, dst)
        os.remove(os.path.join(d, "matrix.mtx"))
        with gzip.open(os.path.join(d, "features.tsv.gz"), "wt") as fh:
            fh.writelines(SITES[i][0] + "\n" for i in rows)
        with gzip.open(os.path.join(d, "barcodes.tsv.gz"), "wt") as fh:
            fh.writelines(b + "\n" for b in barcodes)


def dsf(name, *args):
    out = os.path.join(OUT, name)
    cmd = [PY, DSF, "--feature", "termini", "--output_dir", out, "--cpu", "1"] + list(args)
    rc = subprocess.call(cmd, stdout=open(out + ".log", "w"), stderr=subprocess.STDOUT)
    check(rc == 0, f"DSF exits 0 ({name}; log {out}.log)")
    return out


def read_pw(out, prefix, kind):
    return pd.read_csv(os.path.join(out, f"{prefix}.{kind}.pairwise.tsv.gz"), sep="\t")


def main():
    shutil.rmtree(OUT, ignore_errors=True)
    os.makedirs(OUT)
    rng = np.random.default_rng(7)
    groups = ["X"] * 150 + ["Y"] * 150 + ["Z"] * 120
    barcodes = [f"{g}CELL{i:04d}" for i, g in enumerate(groups)]
    M = simulate(rng, ["hi" if g == "X" else "lo" for g in groups])
    spec = os.path.join(OUT, "spec")
    write_combined(spec, M, barcodes, groups)

    # 1. pseudo-replicates, all pairs, shuffled twins
    out = dsf("pseudo", "--replicates", "pseudo", "--site_counts", spec, "--shuffle_control")
    stable_pairs = {}
    for kind in ("TSS", "PolyA"):
        pre = os.path.join(out, f"termini.{kind}")
        for suf in ("pairwise.tsv.gz", "genes.tsv", "sites.tsv", "cluster_usage.tsv.gz", "contrasts.tsv"):
            check(os.path.exists(f"{pre}.{suf}"), f"{kind}: termini.{kind}.{suf} written")
        pw = read_pw(out, "termini", kind)
        check(all(c in pw.columns for c in PAIRWISE_COLS), f"{kind}: pairwise has the event-caller columns")
        check(all(c in pw.columns for c in ["p_seed1", "padj_seed5", "delta_seed3", "n_seeds_sig", "n_seeds_tested", "stable",
                                            "tarone_testable"]), f"{kind}: per-seed and filter columns present")
        genes = pd.read_csv(f"{pre}.genes.tsv", sep="\t")
        check(list(genes.columns) == ["gene_key", "gene_symbol", "n_seeds_significant", "median_q"],
              f"{kind}: genes.tsv layout")
        check(list(pd.read_csv(f"{pre}.sites.tsv", sep="\t").columns) == ["site_id", "n_seeds_confirmed"],
              f"{kind}: sites.tsv layout")
        cu = pd.read_csv(f"{pre}.cluster_usage.tsv.gz", sep="\t")
        check(list(cu.columns) == ["site_id", "gene_key", "cluster", "reads", "gene_reads", "usage"],
              f"{kind}: cluster_usage layout")
        check(set(zip(pw.cluster_A, pw.cluster_B)) == {("X", "Y"), ("X", "Z"), ("Y", "Z")}, f"{kind}: all three pairs")
        check(not (set(pw.site_id) & DROPPED), f"{kind}: filtered sites (non-competing, single-site, low usage) absent")
        st = pw[pw.stable]
        check(bool((st.padj < 0.05).all()), f"{kind}: stable rows have padj < 0.05")
        check(bool(((pw.n_seeds_sig >= 4) == pw.stable).all()), f"{kind}: stable = n_seeds_sig >= 4")
        stable_pairs[kind] = set(zip(st.site_id, st.cluster_A, st.cluster_B))
        sh = read_pw(out, "termini_shuffled", kind)
        check(len(sh) > 0 and int(sh.stable.sum()) == 0,
              f"{kind}: shuffled twins tested ({len(sh)} rows), 0 stable ({int(sh.stable.sum())})")
    allst = stable_pairs["TSS"] | stable_pairs["PolyA"]
    for s in DIFF:
        check((s, "X", "Y") in allst and (s, "X", "Z") in allst, f"{s} stable in X vs Y and X vs Z")
        check((s, "Y", "Z") not in allst, f"{s} not stable in Y vs Z")
    check(not any(s in NULL_SITES for s, _, _ in allst), "equal-usage genes never stable")
    pwX = read_pw(out, "termini", "TSS")
    r = pwX[(pwX.site_id == "TSS:chrT:1000:+") & (pwX.cluster_A == "X") & (pwX.cluster_B == "Y")].iloc[0]
    check(abs(r.delta_usage - (r.usage_B - r.usage_A)) < 1e-12 and r.delta_usage < -0.3,
          f"delta_usage = usage_B - usage_A ({r.delta_usage:.2f}; X uses site a more)")

    # 2. null split
    out = dsf("null", "--replicates", "pseudo", "--site_counts", spec, "--null_split", "X")
    for kind in ("TSS", "PolyA"):
        pw = read_pw(out, "termini_null", kind)
        check(set(zip(pw.cluster_A, pw.cluster_B)) == {("X.h1", "X.h2")} and int(pw.stable.sum()) == 0,
              f"{kind} null split: X.h1 vs X.h2 only, 0 stable")

    # 3. sparse input + explicit contrast
    sparse = os.path.join(OUT, "spec_sparse")
    write_sparse(sparse, M, barcodes)
    pd.DataFrame(dict(barcode=barcodes, cell_group=groups)).to_csv(os.path.join(OUT, "cell_groups.tsv"), sep="\t",
                                                                    index=False)
    out = dsf("pseudo_sparse", "--replicates", "pseudo", "--site_sparse", sparse, "--site_table", spec + ".sites.tsv",
              "--cell_groups", os.path.join(OUT, "cell_groups.tsv"))
    for kind in ("TSS", "PolyA"):
        a = read_pw(os.path.join(OUT, "pseudo"), "termini", kind)
        b = read_pw(out, "termini", kind)
        check(a.equals(b), f"{kind}: sparse-dir input gives the same pairwise table as the combined files")
    out = dsf("pseudo_XY", "--replicates", "pseudo", "--site_counts", spec, "--contrast", "X,Y", "--site_kinds", "TSS")
    pw = read_pw(out, "termini", "TSS")
    check(set(zip(pw.cluster_A, pw.cluster_B)) == {("X", "Y")}, "--contrast X,Y tests only X vs Y")
    check(not os.path.exists(os.path.join(out, "termini.PolyA.pairwise.tsv.gz")), "--site_kinds TSS writes TSS only")
    full = read_pw(os.path.join(OUT, "pseudo"), "termini", "TSS")
    full = full[(full.cluster_A == "X") & (full.cluster_B == "Y")].reset_index(drop=True)
    pcols = [c for c in pw.columns if c.startswith(("p_seed", "padj_seed", "delta_seed"))]
    check(pw[pcols].reset_index(drop=True).equals(full[pcols]), "a pair is dealt the same alone and under all pairs")
    sh = read_pw(os.path.join(OUT, "pseudo"), "termini_shuffled", "TSS")
    r = sh[(sh.site_id == "TSS:chrT:1000:+") & (sh.cluster_A == "X") & (sh.cluster_B == "Y")].iloc[0]
    check(abs(r.delta_seed1) < 0.2 < abs(r.delta_usage),
          f"shuffled twins gate on their own delta (seed 1 {r.delta_seed1:.2f}; real {r.delta_usage:.2f})")

    # 4. donors
    rows = []
    for i, cond in enumerate(["case"] * 3 + ["control"] * 3):
        sid = f"S{i + 1}"
        cg = ["T"] * 120 + ["B"] * 100
        bcs = [f"{g}{i}CELL{j:04d}" for j, g in enumerate(cg)]
        # case T cells use GT1 site a more ('hi'); every other cell is 'lo'
        Ms = simulate(np.random.default_rng(100 + i), ["hi" if (cond == "case" and g == "T") else "lo" for g in cg])
        write_combined(os.path.join(OUT, sid), Ms, bcs, cg)
        rows.append(dict(sample_id=sid, group=cond, site_counts=os.path.join(OUT, sid)))
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "donor_samples.tsv"), sep="\t", index=False)
    out = dsf("donors", "--samples", os.path.join(OUT, "donor_samples.tsv"), "--site_table", spec + ".sites.tsv",
              "--contrast", "case,control", "--min_cells_per_pseudobulk", "50")
    for kind in ("TSS", "PolyA"):
        for suf in ("donor_results.tsv.gz", "significant_sites.tsv", "cluster_usage.tsv.gz"):
            check(os.path.exists(os.path.join(out, f"termini.{kind}.{suf}")), f"donors: termini.{kind}.{suf} written")
    dr = pd.read_csv(os.path.join(out, "termini.TSS.donor_results.tsv.gz"), sep="\t")
    check(set(dr.cell_group) == {"T", "B"}, "donors: both cell groups tested")
    gt1 = dr[dr.gene_key == gene_key("GT1")]
    check(bool(gt1[gt1.cell_group == "T"].significant.all()) and len(gt1[gt1.cell_group == "T"]) == 2,
          f"donors: GT1 significant in T (padj {gt1[gt1.cell_group == 'T'].padj.round(4).tolist()})")
    check(not gt1[gt1.cell_group == "B"].significant.any(), "donors: GT1 not significant in B")
    check(not dr[dr.gene_key == gene_key("GT2")].significant.any(), "donors: GT2 never significant")
    r = gt1[(gt1.cell_group == "T") & (gt1.site_id == "TSS:chrT:1000:+")].iloc[0]
    check(r.delta_usage > 0.3 and abs(r.delta_usage - (r.usage_group1 - r.usage_group2)) < 1e-12,
          f"donors: delta_usage = case - control ({r.delta_usage:.2f})")
    # 6. another LRAA feature kind, fractional counts, beta-binomial engine
    fk = os.path.join(OUT, "spec_fk")
    as_feature_kind(fk, M, barcodes, groups, SITES)
    out = dsf("feature_kind", "--replicates", "pseudo", "--site_counts", fk, "--site_kinds", "SplicePattern")
    pw = read_pw(out, "termini", "SplicePattern")
    st = set(zip(pw.site_id[pw.stable], pw.cluster_A[pw.stable], pw.cluster_B[pw.stable]))
    check(("TSS:chrT:1000:+", "X", "Y") in st and ("TSS:chrT:1000:+", "Y", "Z") not in st,
          "SplicePattern kind (fractional counts): GT1 stable in X vs Y, not in Y vs Z")
    check(not any(x in NULL_SITES for x, _, _ in st), "SplicePattern kind: GT2 never stable")
    rc = subprocess.call([PY, DSF, "--feature", "termini", "--replicates", "pseudo", "--site_counts", fk, "--site_kinds",
                          "IsoformTermini", "--output_dir", os.path.join(OUT, "absent_kind")],
                         stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    check(rc != 0, "a --site_kinds value absent from the feature table is an error")

    # 5. DEXSeq engine
    if subprocess.call(["Rscript", "-e", "suppressPackageStartupMessages(library(DEXSeq))"],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL) != 0:
        print("[sc-termini] SKIP: --termini_engine dexseq (R package DEXSeq not installed)")
    else:
        rng = np.random.default_rng(21)
        bg = []
        for i in range(60):
            n_sites = 2 + i % 2
            base = rng.dirichlet(np.ones(n_sites) * 2)
            bg.append((f"BG{i}", "TSS" if i % 2 else "PolyA", base))
        sites_dx = SITES + [(f"{k}:chrB:{1000 * i + j * 100}:+", k, g, "True")
                            for i, (g, k, base) in enumerate(bg) for j in range(len(base))]
        rows_dx = []
        for g, k, base in bg:
            Mg = np.zeros((len(base), len(groups)), int)
            for j in range(len(groups)):
                Mg[:, j] = rng.multinomial(rng.poisson(5), rng.dirichlet(base * 4))
            rows_dx.append(Mg)
        Mdx = np.vstack([M] + rows_dx)
        spec_dx = os.path.join(OUT, "spec_dx")
        write_combined(spec_dx, Mdx, barcodes, groups, sites_dx)
        out = dsf("dexseq", "--replicates", "pseudo", "--site_counts", spec_dx, "--termini_engine", "dexseq",
                  "--shuffle_control", "--contrast", "X,Y;Y,Z")
        for kind in ("TSS", "PolyA"):
            pw = read_pw(out, "termini", kind)
            check(all(c in pw.columns for c in PAIRWISE_COLS + ["p_seed1", "padj_seed5", "delta_seed1", "stable",
                                                              "gene_screened"]),
                  f"dexseq {kind}: pairwise layout")
            check(os.path.exists(os.path.join(out, f"termini.{kind}.dexseq_genes.tsv")), f"dexseq {kind}: gene q table")
            st = set(zip(pw.site_id[pw.stable], pw.cluster_A[pw.stable], pw.cluster_B[pw.stable]))
            for site in DIFF:
                if site.startswith(kind):
                    check((site, "X", "Y") in st and (site, "Y", "Z") not in st,
                          f"dexseq: {site} stable in X vs Y, not in Y vs Z")
            check(not any(x in NULL_SITES for x, _, _ in st), f"dexseq {kind}: equal-usage genes not stable")
            sh = read_pw(out, "termini_shuffled", kind)
            check(len(sh) > 0 and int(sh.stable.sum()) == 0, f"dexseq {kind}: shuffled twins 0 stable ({len(sh)} rows)")
        fk_dx = os.path.join(OUT, "spec_fk_dx")
        as_feature_kind(fk_dx, Mdx, barcodes, groups, sites_dx)
        out = dsf("dexseq_fk", "--replicates", "pseudo", "--site_counts", fk_dx, "--site_kinds", "SplicePattern",
                  "--termini_engine", "dexseq", "--contrast", "X,Y;Y,Z")
        with open(os.path.join(out, "workdir", "dexseq.SplicePattern", "counts.mtx")) as fh:
            check("real" in fh.readline(), "dexseq SplicePattern: fractional counts reach R as real values")
        pw = read_pw(out, "termini", "SplicePattern")
        st = set(zip(pw.site_id[pw.stable], pw.cluster_A[pw.stable], pw.cluster_B[pw.stable]))
        check(("TSS:chrT:1000:+", "X", "Y") in st and ("TSS:chrT:1000:+", "Y", "Z") not in st,
              "dexseq SplicePattern (fractional): GT1 stable in X vs Y, not in Y vs Z")
    print("[sc-termini] all checks passed")


if __name__ == "__main__":
    main()
