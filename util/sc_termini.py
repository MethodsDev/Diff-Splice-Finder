#!/usr/bin/env python3
"""
Termini (TSS / PolyA site) usage between cell groups: DSF.py --feature termini.
The same machinery tests any LRAA feature-usage kind given as per-cell counts plus a feature table, e.g. the
splice-pattern and isoform-termini features of LRAA util/sc/site_usage/feature_counts_from_sparse_matrix.py
(--site_counts PREFIX.SplicePattern --site_table PREFIX.SplicePattern.features.tsv --site_kinds SplicePattern):
each feature is a "site" and its gene_key the group it competes in (a gene, or a splice pattern for IsoformTermini).

DSF does not count read ends. The input is LRAA's per-cell site molecule counts and its site table:

  --site_counts PREFIX   LRAA util/sc/site_usage/site_counts_from_lraa_support.py output:
                           PREFIX.site_counts.mtx.gz   sites x cells MatrixMarket (integer molecules)
                           PREFIX.sites.tsv.gz         site ids, one per matrix row
                           PREFIX.barcodes.tsv.gz      barcode <tab> cell group, one per matrix column
                         and the site table PREFIX.sites.tsv (default --site_table; PREFIX.features.tsv when
                         there is no PREFIX.sites.tsv). Counts may be fractional (EM-assigned reads): replicate
                         pseudobulks are rounded before the test, as DEXSeq rounds them.
  --site_sparse PREFIX   LRAA util/sc/site_read_support_to_sparse_matrix.py output: 10x-style
                         PREFIX.TSS-sparseM/ and PREFIX.PolyA-sparseM/ (matrix.mtx.gz features x barcodes,
                         features.tsv.gz = site ids, barcodes.tsv.gz); needs --site_table and --cell_groups
  --site_table FILE      LRAA site table (prep_site_table.py) or feature table (feature_counts_from_sparse_matrix.py):
                         site_id, kind (TSS / PolyA / SplicePattern / IsoformTermini ...), gene_key,
                         gene_symbol, competing (True / False), ...
  In donor mode, --samples lists one prefix per sample in a site_counts or site_sparse column instead.

Model, per site: Y = the site's molecules, D = the molecules of its gene (gene_key) at the gene's tested sites;
the same beta-binomial engine as introns (util/run_betabinom_interaction.py), group as the factor.

Site filter (once per site kind, on the cell-group pseudobulks pooled over samples, before any test):
  competing sites with a gene_key only; usage >= --min_site_usage with >= --min_gene_group_count gene molecules
  in at least one cell group; >= --min_site_count molecules in all; then >= --min_sites_per_gene such sites per gene
  (D is the gene's molecules at the sites left).
Per contrast, as DSF does for introns: the alternative-observed filter (D - Y >= --min_other_depth in
>= --min_other_samples replicates), the Tarone testability filter on the contrast's pooled Y and D - Y
(label-blind; sites with gene molecules on both sides), and Benjamini-Hochberg within the contrast.

--replicates pseudo (one specimen): for each contrast (a pair of cell groups) and each seed, the cells of each
side are dealt at random into --n_pseudoreps pseudo-replicates (numpy Generator seeded by a hash of 'A|B|seed', so a pair
is dealt the same way alone or among other contrasts);
a site is stable when padj < --fdr_threshold and |delta usage| >= --min_abs_delta in >= --min_stable_seeds seeds
(each seed's own delta: for shuffled twins, between the shuffled sides).
  --shuffle_control  adds a shuffled-label twin of every contrast (the two sides' cells pooled and dealt back at
                     random keeping the sizes, a new permutation per seed), written with prefix termini_shuffled.
  --null_split G,..  null-split control run: each named group halved at random (--null_split_seed, input cell
                     order) and the halves tested against each other (prefix termini_null).
Outputs, per site kind K, in the layout LRAA's annotate_site_usage_events.py --dexseq_prefix <dir>/termini reads:
  termini.K.pairwise.tsv.gz       site x contrast rows tested under any seed: gene_key, site_id, cluster_A,
                                  cluster_B, pvalue (seed 1), padj (the --min_stable_seeds-th smallest per-seed padj,
                                  so padj < FDR <=> significant in enough seeds), reads_A, gene_reads_A, usage_A,
                                  reads_B, gene_reads_B, usage_B, delta_usage (= usage_B - usage_A), tarone_testable,
                                  p_seed<N>, padj_seed<N>, delta_seed<N>, n_seeds_tested, n_seeds_sig, stable
  termini.K.genes.tsv             gene_key, gene_symbol, n_seeds_significant (max over its rows), median_q (NA)
  termini.K.sites.tsv             site_id, n_seeds_confirmed (max n_seeds_sig over contrasts)
  termini.K.cluster_usage.tsv.gz  site_id, gene_key, cluster, reads, gene_reads, usage (cell-group pseudobulk)
  termini.K.contrasts.tsv         per contrast: sites testable / tested in seed 1 / stable

--replicates donors: pseudobulk per sample x cell group (>= --min_cells_per_pseudobulk cells), and within each cell
group the samples' --group_col groups are contrasted (--contrast g1,g2), samples as replicates, BH per cell group.
Outputs termini.K.donor_results.tsv.gz (all tested rows), termini.K.significant_sites.tsv, and
termini.K.cluster_usage.tsv.gz; delta_usage = usage_group1 - usage_group2 (DSF's delta_PSI convention).
"""

import gzip
import hashlib
import logging
import os
import subprocess
import sys
from math import erfc, sqrt

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_betabinom_interaction import bb_test_parallel, covariate_matrix  # noqa: E402
from sc_pseudoreps import bh, group_sort_key, null_halves, parse_contrast_list  # noqa: E402

logger = logging.getLogger(__name__)
KINDS = ("TSS", "PolyA")
SITE_SOURCE_COLUMNS = ("site_counts", "site_sparse")


def tarone_testable(sy, so, alpha):
    """DSF's testability filter: binomial bound on the most extreme split of pooled Y and O (see DSF.py)."""
    n = sy + so
    with np.errstate(divide="ignore", invalid="ignore"):
        dev = -2.0 * (np.where(sy > 0, sy * np.log(sy / n), 0.0) + np.where(so > 0, so * np.log(so / n), 0.0))
    dev = np.nan_to_num(dev, nan=0.0)
    pmin = np.array([erfc(sqrt(max(d, 0.0) / 2.0)) for d in dev])
    ps = np.sort(pmin)
    ks = np.arange(1, len(ps) + 1)
    if not len(ps):
        return np.zeros(0, bool)
    K = int(ks[np.argmax(np.searchsorted(ps, alpha / ks, side="right") <= ks)])
    return pmin <= alpha / max(K, 1)


# ----------------------------------------------------------------------------------------------- inputs


def read_site_table(path):
    st = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    missing = {"site_id", "kind", "gene_key", "competing"} - set(st.columns)
    if missing:
        raise ValueError(f"site table {path} lacks column(s) {sorted(missing)}")
    if "gene_symbol" not in st.columns:
        st["gene_symbol"] = ""
    if st.site_id.duplicated().any():
        raise ValueError(f"site table {path}: duplicate site_id values")
    return st[["site_id", "kind", "gene_key", "gene_symbol", "competing"]].reset_index(drop=True)


def _read_lines(path):
    with gzip.open(path, "rt") if path.endswith(".gz") else open(path) as fh:
        return [line.rstrip("\n") for line in fh]


def _align_rows(M, row_ids, site_ids):
    """M (len(row_ids) x cells) -> rows in site_ids order; site ids absent from the matrix are zero rows."""
    if list(row_ids) == list(site_ids):
        return M.tocsr()
    pos = {s: i for i, s in enumerate(site_ids)}
    src = np.array([pos.get(r, -1) for r in row_ids])
    ok = np.where(src >= 0)[0]
    P = sp.csr_matrix((np.ones(len(ok)), (src[ok], ok)), shape=(len(site_ids), len(row_ids)))
    return (P @ M.tocsr()).tocsr()


def load_site_counts(prefix, site_ids):
    """LRAA combined counts -> (sites x cells csr in site_ids order, barcodes, groups from the barcodes file)."""
    M = scipy.io.mmread(f"{prefix}.site_counts.mtx.gz").tocsr()
    rows = [line.split("\t")[0] for line in _read_lines(f"{prefix}.sites.tsv.gz")]
    bc = pd.read_csv(f"{prefix}.barcodes.tsv.gz", sep="\t", header=None, dtype=str, keep_default_na=False)
    if M.shape[0] != len(rows):
        M = M.T.tocsr()
    if M.shape != (len(rows), len(bc)):
        raise ValueError(f"{prefix}: matrix {M.shape} vs {len(rows)} sites x {len(bc)} barcodes")
    groups = bc[1].values if bc.shape[1] > 1 else np.array([None] * len(bc), dtype=object)
    return _align_rows(M, rows, site_ids), bc[0].values, groups


def load_site_sparse(prefix, site_ids):
    """LRAA per-kind 10x-style dirs -> (sites x cells csr in site_ids order, barcodes)."""
    blocks, barcodes = [], None
    for kind in KINDS:
        d = f"{prefix}.{kind}-sparseM"
        if not os.path.isdir(d):
            continue
        m = scipy.io.mmread(os.path.join(d, "matrix.mtx.gz")).tocsr()
        feats = [line.split("\t")[0] for line in _read_lines(os.path.join(d, "features.tsv.gz"))]
        cells = [line.split("\t")[0] for line in _read_lines(os.path.join(d, "barcodes.tsv.gz"))]
        if m.shape[0] != len(feats):
            m = m.T.tocsr()
        if barcodes is None:
            barcodes = cells
        elif cells != barcodes:
            pos = {c: i for i, c in enumerate(cells)}
            extra = [c for c in cells if c not in set(barcodes)]
            barcodes = barcodes + extra
            src = np.array([pos.get(c, -1) for c in barcodes])
            ok = np.where(src >= 0)[0]
            Pm = sp.csr_matrix((np.ones(len(ok)), (src[ok], ok)), shape=(len(cells), len(barcodes)))
            m = (m @ Pm).tocsr()
            blocks = [sp.hstack([b, sp.csr_matrix((b.shape[0], len(extra)))]).tocsr() for b in blocks]
        blocks.append(_align_rows(m, feats, site_ids))
    if not blocks:
        raise ValueError(f"no {prefix}.TSS-sparseM/ or {prefix}.PolyA-sparseM/ directory")
    M = blocks[0]
    for b in blocks[1:]:
        M = M + b
    return M.tocsr(), np.array(barcodes, dtype=object)


def read_cell_groups(path):
    cg = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if not {"barcode", "cell_group"} <= set(cg.columns):
        raise ValueError(f"--cell_groups {path} needs barcode and cell_group columns (sample_id optional)")
    if "sample_id" not in cg.columns:
        cg["sample_id"] = ""
    if cg.duplicated(["sample_id", "barcode"]).any():
        raise ValueError(f"--cell_groups {path}: a (sample_id, barcode) is listed more than once")
    return cg


def load_inputs(args, site_ids):
    """-> (M: all site-table sites x cells csr, cells: DataFrame sample_id, barcode, cell_group, in matrix order)."""
    if args.site_counts or args.site_sparse:
        specs = [("", "site_counts" if args.site_counts else "site_sparse", args.site_counts or args.site_sparse)]
    else:
        sm = pd.read_csv(args.samples, sep="\t", dtype=str, comment="#", keep_default_na=False)
        cols = [c for c in SITE_SOURCE_COLUMNS if c in sm.columns]
        if "sample_id" not in sm.columns or len(cols) != 1:
            raise ValueError("--samples for --feature termini needs sample_id and one of site_counts / site_sparse")
        specs = [(r.sample_id, cols[0], r[cols[0]]) for _, r in sm.iterrows()]
    cg = read_cell_groups(args.cell_groups) if args.cell_groups else None
    mats, cells = [], []
    for sid, kind, prefix in specs:
        if kind == "site_counts":
            M, bcs, groups = load_site_counts(prefix, site_ids)
        else:
            M, bcs = load_site_sparse(prefix, site_ids)
            groups = np.array([None] * len(bcs), dtype=object)
        c = pd.DataFrame(dict(sample_id=sid, barcode=bcs, cell_group=groups))
        if cg is not None:
            sub = cg[(cg.sample_id == sid) | (cg.sample_id == "")] if sid else cg
            mp = dict(zip(sub.barcode, sub.cell_group))
            c["cell_group"] = c.barcode.map(mp)
        elif kind == "site_sparse":
            raise ValueError("--site_sparse input needs --cell_groups (the sparse dirs carry no cell groups)")
        keep = c.cell_group.notna() & (c.cell_group.astype(str) != "")
        logger.info(f"{prefix}: {M.shape[1]} cells, {int(keep.sum())} with a cell group")
        mats.append(M[:, np.where(keep.values)[0]])
        cells.append(c[keep])
    M = sp.hstack(mats).tocsr() if len(mats) > 1 else mats[0]
    return M, pd.concat(cells, ignore_index=True)


# ----------------------------------------------------------------------------------------------- shared steps


def pseudobulk(M, labels, order):
    g = pd.Categorical(labels, categories=order)
    ok = g.codes >= 0
    ind = sp.csr_matrix((np.ones(ok.sum()), (np.where(ok)[0], g.codes[ok])), shape=(len(g), len(order)))
    return np.asarray((M @ ind).todense())


def gene_tot(cm, keys):
    """Per row, its gene's (keys') column totals. Summed site by site in row order, as R's rowsum does in
    site_usage_dexseq.R (pandas' compensated sums differ in the last bit, which moves fractional-count sites across
    the site filter's thresholds)."""
    codes, uniq = pd.factorize(np.asarray(keys))
    acc = np.zeros((len(uniq), cm.shape[1]))
    np.add.at(acc, codes, np.asarray(cm, float))
    return acc[codes]


def select_sites(M_all, sites_all, kind, labels, groups, a):
    """The site filter (see module doc) -> (kind's tested sites table, their rows of M_all)."""
    sel = ((sites_all.kind == kind) & (sites_all.competing.astype(str) == "True") & (sites_all.gene_key != "")).values
    sites = sites_all[sel]
    M = M_all[np.where(sel)[0]]
    cc = pseudobulk(M, labels, groups)
    gt = gene_tot(cc, sites.gene_key.values)
    with np.errstate(invalid="ignore", divide="ignore"):
        use = np.where(gt > 0, cc / gt, np.nan)
    passes = np.nanmax(np.where((gt >= a.min_gene_group_count) & (use >= a.min_site_usage), 1, 0), axis=1) > 0
    keep = passes & (cc.sum(1) >= a.min_site_count)
    sites = sites[keep]
    M = M[np.where(keep)[0]]
    k2 = sites.groupby("gene_key").site_id.transform("size").values >= a.min_sites_per_gene
    return sites[k2].reset_index(drop=True), M[np.where(k2)[0]]


def other_observed(pb, pgt, a):
    """DSF's alternative-observed filter on one contrast's replicate pseudobulks (all True when disabled)."""
    if not (a.min_other_depth or a.min_other_total):
        return np.ones(len(pb), bool)
    other = np.clip(pgt - pb, 0, None)
    return ((other >= max(a.min_other_depth, 1)).sum(1) >= a.min_other_samples) & (other.sum(1) >= a.min_other_total)


def testable_set(pool_y, pool_o, live, a):
    t = np.zeros(len(pool_y), bool)
    if a.testable_filter == "tarone":
        t[live] = tarone_testable(pool_y[live].astype(float), pool_o[live].astype(float), a.tarone_alpha)
    else:
        t[live] = True
    return t


def cluster_usage_table(sites, groups, cc, gt):
    gk = sites.gene_key.values
    with np.errstate(invalid="ignore", divide="ignore"):
        return pd.DataFrame(dict(site_id=np.repeat(sites.site_id.values, len(groups)), gene_key=np.repeat(gk, len(groups)),
                                 cluster=np.tile(groups, len(sites)), reads=cc.ravel(), gene_reads=gt.ravel(),
                                 usage=np.where(gt.ravel() > 0, cc.ravel() / gt.ravel(), np.nan)))


# ----------------------------------------------------------------------------------------------- pseudo-replicates


def pair_seed(a, b, seed):
    """RNG seed of one contrast and seed: a stable hash of 'A|B|seed', so a pair is dealt the same way whether it
    is run alone or among other contrasts."""
    return int.from_bytes(hashlib.sha256(f"{a}|{b}|{seed}".encode()).digest()[:8], "little")


def side_usage(y, d, k):
    """Per-seed usage of sides A (first k replicate columns) and B from replicate pseudobulks."""
    yA, dA, yB, dB = y[:, :k].sum(1), d[:, :k].sum(1), y[:, k:].sum(1), d[:, k:].sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(dA > 0, yA / dA, np.nan), np.where(dB > 0, yB / dB, np.nan)


def assemble_pair(A, B, sites, cc, gt, gi, P, Q, DELTA, tested, testable, seeds, a):
    """One contrast's rows: usage from the cell-group pseudobulks, per-seed p / padj / delta, and the stability call
    (padj < FDR and |that seed's delta| >= --min_abs_delta in >= --min_stable_seeds seeds)."""
    iA, iB = gi[A], gi[B]
    rA, gA, rB, gB = cc[:, iA], gt[:, iA], cc[:, iB], gt[:, iB]
    with np.errstate(invalid="ignore", divide="ignore"):
        uA = np.where(gA > 0, rA / gA, np.nan)
        uB = np.where(gB > 0, rB / gB, np.nan)
    d = pd.DataFrame(dict(gene_key=sites.gene_key.values, site_id=sites.site_id.values, cluster_A=A, cluster_B=B,
                          pvalue=P[0], reads_A=rA, gene_reads_A=gA, usage_A=uA, reads_B=rB, gene_reads_B=gB,
                          usage_B=uB, delta_usage=uB - uA, tarone_testable=testable))
    nsig = np.zeros(len(d), int)
    for si, seed in enumerate(seeds):
        d[f"p_seed{seed}"] = P[si]
        d[f"padj_seed{seed}"] = Q[si]
        d[f"delta_seed{seed}"] = DELTA[si]
        nsig += ((Q[si] < a.fdr_threshold) & (np.abs(DELTA[si]) >= a.min_abs_delta)).astype(int)
    d["n_seeds_tested"] = tested.sum(0)
    d["n_seeds_sig"] = nsig
    d["padj"] = np.sort(np.nan_to_num(Q, nan=1.0), axis=0)[a.min_stable_seeds - 1]
    d["stable"] = nsig >= a.min_stable_seeds
    return d[tested.any(0)]


def finish_pairs(rows):
    lead = ["gene_key", "site_id", "cluster_A", "cluster_B", "pvalue", "padj"]
    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=lead + ["n_seeds_sig", "stable"])
    # the event-caller columns first
    return out[lead + [c for c in out.columns if c not in lead]]


def pseudo_contrasts(M, sites, labels, groups, pairs, a, shuffle):
    """All contrasts of one site kind over seeds -> (pairwise rows, per-contrast summary rows)."""
    gk = sites.gene_key.values
    cc = pseudobulk(M, labels, groups)
    gt = gene_tot(cc, gk)
    gi = {g: i for i, g in enumerate(groups)}
    seeds = list(range(a.first_seed, a.first_seed + a.n_seeds))
    rows, summ = [], []
    for A, B in pairs:
        iA, iB = gi[A], gi[B]
        pool_y = cc[:, iA] + cc[:, iB]
        pool_o = (gt[:, iA] + gt[:, iB]) - pool_y
        testable = testable_set(pool_y, pool_o, (gt[:, iA] > 0) & (gt[:, iB] > 0), a)
        pair_cells = np.where(np.isin(labels, [A, B]))[0]
        nA = int((labels[pair_cells] == A).sum())
        P = np.full((len(seeds), len(sites)), np.nan)
        Q = np.full_like(P, np.nan)
        DELTA = np.full_like(P, np.nan)
        tested = np.zeros_like(P, bool)
        for si, seed in enumerate(seeds):
            rng = np.random.default_rng(pair_seed(A, B, seed))
            lab = labels[pair_cells].astype(object).copy()
            if shuffle:
                perm = rng.permutation(len(pair_cells))
                lab = np.where(np.isin(np.arange(len(pair_cells)), perm[:nA]), A, B).astype(object)
            rep = np.empty(len(pair_cells), dtype=object)
            for g in (A, B):
                idx = np.where(lab == g)[0]
                r = rng.permutation(np.resize(np.arange(a.n_pseudoreps), len(idx)))
                rep[idx] = [f"{g}.r{x}" for x in r]
            cols = [f"{g}.r{x}" for g in (A, B) for x in range(a.n_pseudoreps)]
            full = np.empty(len(labels), dtype=object)
            full[:] = None
            full[pair_cells] = rep
            pb = np.round(pseudobulk(M, full, cols))   # fractional (EM) counts: whole molecules, as DEXSeq rounds
            pgt = gene_tot(pb, gk)
            uA_s, uB_s = side_usage(pb, pgt, a.n_pseudoreps)
            DELTA[si] = uB_s - uA_s           # this seed's own delta (shuffled twins: of the shuffled sides)
            t = testable & other_observed(pb, pgt, a) & (pgt.sum(1) > 0)
            ti = np.where(t)[0]
            if len(ti):
                o = bb_test_parallel(pb[ti], pgt[ti], np.array([True] * a.n_pseudoreps + [False] * a.n_pseudoreps),
                                     min_samples=min(a.bb_min_samples, a.n_pseudoreps),
                                     alternative=a.bb_alternative, cpu=max(1, a.cpu))
                P[si, ti] = o["p"]
                ok = ~np.isnan(P[si, ti])
                Q[si, ti[ok]] = bh(P[si, ti[ok]])
                tested[si, ti[ok]] = True
        d = assemble_pair(A, B, sites, cc, gt, gi, P, Q, DELTA, tested, testable, seeds, a)
        rows.append(d)
        summ.append(dict(cluster_A=A, cluster_B=B, testable=int(testable.sum()), tested_seed1=int(tested[0].sum()),
                         stable=int(d.stable.sum())))
        logger.info(f"pair {A} vs {B}: testable {testable.sum()}, tested (seed {seeds[0]}) {tested[0].sum()}, "
                    f"stable {int(d.stable.sum())}")
    return finish_pairs(rows), pd.DataFrame(summ), cc, gt


def dexseq_contrasts(M, sites, labels, groups, runs, a, kind):
    """--termini_engine dexseq: util/run_termini_dexseq.R fits all groups per seed (LRAA site_usage_dexseq.R's test),
    screens genes, and runs each pair's LRT per seed with the all-group dispersions, BH within the pair.
    runs: [(name, pairs, shuffle)] sharing the fits. -> {name: (pairwise rows, per-contrast summary)}, cc, gt."""
    gk = sites.gene_key.values
    cc = pseudobulk(M, labels, groups)
    gt = gene_tot(cc, gk)
    gi = {g: i for i, g in enumerate(groups)}
    seeds = list(range(a.first_seed, a.first_seed + a.n_seeds))
    wd = os.path.join(a.output_dir, "workdir", f"dexseq.{kind}")
    os.makedirs(wd, exist_ok=True)
    keep = np.where(pd.Series(labels).notna().values)[0]
    Mk = sp.coo_matrix(M[:, keep])
    integral = bool(np.all(Mk.data == np.round(Mk.data)))
    # fractional (EM) counts go to R as they are, at full precision: R sums the cells and rounds the pseudobulks
    scipy.io.mmwrite(os.path.join(wd, "counts.mtx"), Mk, field="integer" if integral else "real",
                     precision=None if integral else 17)
    sites[["site_id", "gene_key"]].to_csv(os.path.join(wd, "sites.tsv"), sep="\t", index=False)
    pd.DataFrame(dict(barcode=[f"c{i}" for i in keep], group=labels[keep])).to_csv(
        os.path.join(wd, "cells.tsv"), sep="\t", index=False)
    plist, pseeds = [], []
    for name, prs, shuffle in runs:
        for A, B in prs:
            pid = len(plist)
            plist.append(dict(pair_id=pid, cluster_A=A, cluster_B=B, shuffle=int(shuffle), run=name))
            pseeds += [dict(pair_id=pid, seed=s, rng_seed=pair_seed(A, B, s) % 2147483647) for s in seeds]
    pairs = pd.DataFrame(plist)
    pairs.drop(columns="run").to_csv(os.path.join(wd, "pairs.tsv"), sep="\t", index=False)
    pd.DataFrame(pseeds).to_csv(os.path.join(wd, "pair_seeds.tsv"), sep="\t", index=False)
    cmd = ["Rscript", os.path.join(os.path.dirname(os.path.abspath(__file__)), "run_termini_dexseq.R"),
           "--counts", os.path.join(wd, "counts.mtx"), "--sites", os.path.join(wd, "sites.tsv"),
           "--cells", os.path.join(wd, "cells.tsv"), "--pairs", os.path.join(wd, "pairs.tsv"),
           "--pair_seeds", os.path.join(wd, "pair_seeds.tsv"), "--seeds", ",".join(map(str, seeds)),
           "--pseudoreps", str(a.n_pseudoreps), "--fdr", str(a.fdr_threshold),
           "--min_stable_seeds", str(a.min_stable_seeds), "--dispersion_parts", str(a.dexseq_dispersion_parts),
           "--cpu", str(max(1, a.cpu)), "--output", os.path.join(wd, "dexseq")]
    logger.info(f"{kind}: DEXSeq ({len(pairs)} contrasts x {len(seeds)} seeds): {' '.join(cmd)}")
    with open(os.path.join(wd, "dexseq.log"), "w") as log:
        rc = subprocess.call(cmd, stdout=log, stderr=subprocess.STDOUT)
    if rc != 0:
        raise RuntimeError(f"DEXSeq engine failed (exit {rc}); see {wd}/dexseq.log")
    genes = pd.read_csv(os.path.join(wd, "dexseq.genes.tsv"), sep="\t")
    res = pd.read_csv(os.path.join(wd, "dexseq.pairs.tsv.gz"), sep="\t")
    pos = {s: i for i, s in enumerate(sites.site_id)}
    res["row"] = res.site_id.map(pos)
    sidx = {s: i for i, s in enumerate(seeds)}
    out = {}
    na = np.full(len(sites), np.nan)
    screened = set(genes.gene_key[genes.screened.astype(str).str.upper() == "TRUE"])
    for name, prs, shuffle in runs:
        rows, summ = [], []
        for _, pr in pairs[pairs.run == name].iterrows():
            A, B = pr.cluster_A, pr.cluster_B
            r = res[res.pair_id == pr.pair_id]
            P = np.full((len(seeds), len(sites)), np.nan)
            Q, DELTA = P.copy(), P.copy()
            si, ri = r.seed.map(sidx).values, r.row.values
            P[si, ri] = r.pvalue.values
            Q[si, ri] = r.padj.values
            with np.errstate(invalid="ignore", divide="ignore"):
                DELTA[si, ri] = (r.reads_B / r.gene_reads_B - r.reads_A / r.gene_reads_A).values
            tested = ~np.isnan(P)
            d = assemble_pair(A, B, sites, cc, gt, gi, P, Q, DELTA, tested, na, seeds, a)
            rows.append(d)
            summ.append(dict(cluster_A=A, cluster_B=B, testable=int(np.isin(gk, list(screened)).sum()),
                             tested_seed1=int(tested[0].sum()), stable=int(d.stable.sum())))
            logger.info(f"pair {A} vs {B}{' (shuffled)' if shuffle else ''}: screened sites "
                        f"{summ[-1]['testable']}, tested (seed {seeds[0]}) {summ[-1]['tested_seed1']}, "
                        f"stable {summ[-1]['stable']}")
        o = finish_pairs(rows).rename(columns={"tarone_testable": "gene_screened"})
        o["gene_screened"] = o.gene_key.isin(screened)
        out[name] = (o, pd.DataFrame(summ))
    return out, cc, gt, genes


def write_pseudo(prefix, kind, out, summ, sites, groups, cc, gt, gene_q=None):
    pre = f"{prefix}.{kind}"
    out.to_csv(f"{pre}.pairwise.tsv.gz", sep="\t", index=False, na_rep="NA")
    sym = dict(zip(sites.site_id, sites.gene_symbol))
    g = out.groupby("gene_key").agg(site=("site_id", "first"), n=("n_seeds_sig", "max")).reset_index()
    g["gene_symbol"] = [sym.get(s, "") for s in g.site]
    g["n_seeds_significant"] = g.n
    g["median_q"] = np.nan
    if gene_q is not None:
        qc = [c for c in gene_q.columns if c.startswith("q_seed")]
        g["median_q"] = g.gene_key.map(dict(zip(gene_q.gene_key, gene_q[qc].median(axis=1, skipna=True))))
    g[["gene_key", "gene_symbol", "n_seeds_significant", "median_q"]].to_csv(f"{pre}.genes.tsv", sep="\t", index=False,
                                                                             na_rep="NA")
    out.groupby("site_id").n_seeds_sig.max().rename("n_seeds_confirmed").reset_index().to_csv(
        f"{pre}.sites.tsv", sep="\t", index=False)
    cluster_usage_table(sites, groups, cc, gt).to_csv(f"{pre}.cluster_usage.tsv.gz", sep="\t", index=False,
                                                      na_rep="NA")
    summ.to_csv(f"{pre}.contrasts.tsv", sep="\t", index=False)
    stab = out[out.stable]
    logger.info(f"{kind} -> {pre}.*: rows {len(out)}; stable rows {len(stab)} in {stab.gene_key.nunique()} genes "
                f"over {len(summ)} pairs")


def run_pseudo(a, M_all, sites_all, cells, kinds):
    labels = cells.cell_group.values.astype(object)
    if a.null_split:
        missing = [g for g in a.null_split if g not in set(labels)]
        if missing:
            raise ValueError(f"--null_split group(s) not among the cells: {missing}")
        labels = null_halves(labels, a.null_split, a.null_split_seed)
    sz = pd.Series(labels).value_counts()
    big = set(sz[sz >= a.min_cells_per_group].index)
    keepc = np.isin(labels, list(big))
    M_all = M_all[:, np.where(keepc)[0]]
    labels = labels[keepc]
    groups = sorted(set(labels), key=group_sort_key)
    if a.null_split:
        pairs = [(g + ".h1", g + ".h2") for g in a.null_split if g + ".h1" in big and g + ".h2" in big]
        runs = [("termini_null", pairs, False)]
    else:
        pairs = parse_contrast_list(a.contrasts_file or a.contrast, groups)
        bad = sorted({x for p in pairs for x in p} - set(groups))
        if bad:
            raise ValueError(f"contrast group(s) with no cells or fewer than --min_cells_per_group "
                             f"({a.min_cells_per_group}) cells: {bad}")
        runs = [("termini", pairs, False)] + ([("termini_shuffled", pairs, True)] if a.shuffle_control else [])
    logger.info(f"{len(labels)} cells in {len(groups)} cell groups (>= {a.min_cells_per_group} cells); "
                f"{len(pairs)} contrasts; {a.n_pseudoreps} pseudo-replicates x seeds "
                f"{a.first_seed}..{a.first_seed + a.n_seeds - 1}, stable in >= {a.min_stable_seeds}")
    for kind in kinds:
        sites, M = select_sites(M_all, sites_all, kind, labels, groups, a)
        logger.info(f"{kind}: {len(sites)} sites in {sites.gene_key.nunique()} genes pass the site filter")
        if a.termini_engine == "dexseq":
            res, cc, gt, gene_q = dexseq_contrasts(M, sites, labels, groups, runs, a, kind)
            gene_q.to_csv(os.path.join(a.output_dir, f"termini.{kind}.dexseq_genes.tsv"), sep="\t", index=False,
                          na_rep="NA")
            for name, _, _ in runs:
                write_pseudo(os.path.join(a.output_dir, name), kind, *res[name], sites, groups, cc, gt, gene_q)
            continue
        for name, prs, shuffle in runs:
            logger.info(f"=== {kind} {name} ===")
            out, summ, cc, gt = pseudo_contrasts(M, sites, labels, groups, prs, a, shuffle)
            write_pseudo(os.path.join(a.output_dir, name), kind, out, summ, sites, groups, cc, gt)


# ----------------------------------------------------------------------------------------------- donors


def run_donors(a, M_all, sites_all, cells, kinds):
    g1, g2 = [x.strip() for x in a.contrast.split(",", 1)]
    sm = pd.read_csv(a.samples, sep="\t", dtype=str, comment="#", keep_default_na=False).set_index("sample_id")
    if a.group_col not in sm.columns:
        raise ValueError(f"--samples lacks the --group_col column {a.group_col!r}")
    cov_cols = [c for c in ([a.batch_col] if a.batch_col else []) +
                ([x.strip() for x in a.covariate_cols.split(",")] if a.covariate_cols else []) if c]
    labels = cells.cell_group.values.astype(object)
    groups = sorted(set(labels), key=group_sort_key)
    if a.sc_groups:
        want = [x.strip() for x in a.sc_groups.split(",") if x.strip()]
        test_groups = [g for g in groups if g in want]
    else:
        test_groups = groups
    samples = cells.sample_id.values.astype(object)
    for kind in kinds:
        sites, M = select_sites(M_all, sites_all, kind, labels, groups, a)
        gk = sites.gene_key.values
        logger.info(f"{kind}: {len(sites)} sites in {len(set(gk))} genes pass the site filter")
        rows, sig = [], []
        for cg in test_groups:
            inc = labels == cg
            ncell = pd.Series(samples[inc]).value_counts()
            use = [s for s in ncell.index if ncell[s] >= a.min_cells_per_pseudobulk and s in sm.index
                   and sm.loc[s, a.group_col] in (g1, g2)]
            use = sorted(use, key=lambda s: (sm.loc[s, a.group_col] != g1, s))
            isG1 = np.array([sm.loc[s, a.group_col] == g1 for s in use])
            if isG1.sum() == 0 or (~isG1).sum() == 0:
                logger.warning(f"{kind} cell group {cg}: contrast groups missing among included samples; skipped")
                continue
            lab = np.where(inc, samples, None)
            pb = np.round(pseudobulk(M, lab, use))
            pgt = gene_tot(pb, gk)
            sy, sd = pb.sum(1), pgt.sum(1)
            y1, d1 = pb[:, isG1].sum(1), pgt[:, isG1].sum(1)
            y2, d2 = pb[:, ~isG1].sum(1), pgt[:, ~isG1].sum(1)
            testable = testable_set(sy, sd - sy, (d1 > 0) & (d2 > 0), a)
            alt = other_observed(pb, pgt, a)
            t = testable & alt & (sd > 0)
            ti = np.where(t)[0]
            Xe = covariate_matrix(sm.loc[use], cov_cols) if cov_cols else None
            res = {k: np.full(len(sites), np.nan) for k in ("p", "b1", "psi_g1", "psi_g2", "rho")}
            if len(ti):
                o = bb_test_parallel(pb[ti], pgt[ti], isG1, Xe, a.bb_min_samples, a.bb_alternative, max(1, a.cpu))
                for k in res:
                    res[k][ti] = o[k]
            q = np.full(len(sites), np.nan)
            okp = ~np.isnan(res["p"])
            q[okp] = bh(res["p"][okp])
            with np.errstate(invalid="ignore", divide="ignore"):
                u1 = np.where(d1 > 0, y1 / d1, np.nan)
                u2 = np.where(d2 > 0, y2 / d2, np.nan)
            d = pd.DataFrame(dict(cell_group=cg, gene_key=gk, gene_symbol=sites.gene_symbol.values,
                                  site_id=sites.site_id.values, group1=g1, group2=g2, pvalue=res["p"], padj=q,
                                  reads_group1=y1, gene_reads_group1=d1, usage_group1=u1, reads_group2=y2,
                                  gene_reads_group2=d2, usage_group2=u2, delta_usage=u1 - u2,
                                  logFC=res["b1"] / np.log(2), bb_psi_group1=res["psi_g1"],
                                  bb_psi_group2=res["psi_g2"], bb_rho=res["rho"],
                                  n_group1_covered=((pgt > 0) & isG1).sum(1), n_group2_covered=((pgt > 0) & ~isG1).sum(1),
                                  tarone_testable=testable, alt_observed=alt))
            d["significant"] = (d.padj < a.fdr_threshold).fillna(False) & (d.delta_usage.abs() >= a.min_abs_delta)
            d = d[okp]
            logger.info(f"{kind} cell group {cg}: {isG1.sum()} {g1} vs {(~isG1).sum()} {g2} samples; "
                        f"testable {int(testable.sum())}, tested {int(okp.sum())}, significant {int(d.significant.sum())}")
            rows.append(d)
            sig.append(d[d.significant])
        pre = os.path.join(a.output_dir, f"termini.{kind}")
        cols = ["cell_group", "gene_key", "gene_symbol", "site_id", "group1", "group2", "pvalue", "padj"]
        out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=cols)
        out = out.sort_values(["cell_group", "pvalue"], na_position="last") if len(out) else out
        out.to_csv(f"{pre}.donor_results.tsv.gz", sep="\t", index=False, na_rep="NA")
        (pd.concat(sig, ignore_index=True) if sig else pd.DataFrame(columns=cols)).to_csv(
            f"{pre}.significant_sites.tsv", sep="\t", index=False, na_rep="NA")
        cc = pseudobulk(M, labels, groups)
        cluster_usage_table(sites, groups, cc, gene_tot(cc, gk)).to_csv(f"{pre}.cluster_usage.tsv.gz", sep="\t",
                                                                        index=False, na_rep="NA")
        logger.info(f"{kind} -> {pre}.*: {len(out)} tested rows, {int(out.significant.sum()) if len(out) else 0} significant")


def run(a):
    """Entry point from DSF.py (arguments already validated there)."""
    os.makedirs(a.output_dir, exist_ok=True)
    site_table = a.site_table
    if not site_table and a.site_counts:
        site_table = f"{a.site_counts}.sites.tsv"
        if not os.path.exists(site_table) and os.path.exists(f"{a.site_counts}.features.tsv"):
            site_table = f"{a.site_counts}.features.tsv"
    sites_all = read_site_table(site_table)
    M_all, cells = load_inputs(a, list(sites_all.site_id))
    kinds = [k.strip() for k in a.site_kinds.split(",") if k.strip()]
    absent = [k for k in kinds if not (sites_all.kind == k).any()]
    if absent:
        raise ValueError(f"site table {site_table}: no rows of kind {absent} (kinds present: "
                         f"{sorted(sites_all.kind.unique())})")
    logger.info(f"termini: {len(sites_all)} sites in the table, {len(cells)} cells with a cell group; "
                f"kinds {kinds}; replicates: {a.replicates}")
    if a.replicates == "pseudo":
        run_pseudo(a, M_all, sites_all, cells, kinds)
    else:
        run_donors(a, M_all, sites_all, cells, kinds)
