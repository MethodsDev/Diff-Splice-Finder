#!/usr/bin/env python3
"""
Shared pseudo-replicate helpers for single-cell DSF (introns and termini).

Introns (DSF.py --single_cell --replicates pseudo, and util/sc_pseudoreplicate_stability.py):
  split_cells / write_split   deal each side's cells into pseudo-replicates for one seed (random.Random(seed))
  run_contrast                run DSF --single_cell once per seed on those splits and merge the seeds
  merge                       per-seed sc_results.all.tsv -> stability table

Both features:
  null_halves                 halve named cell groups at random (the null-split control)
  group_sort_key              natural order of cell-group names (Cluster_2 before Cluster_10)
  bh                          Benjamini-Hochberg adjusted p-values
"""

import os
import random
import re
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

# annotation columns carried over from the first seed that tested the intron
ANNOT = ["chr", "start", "end", "strand", "donor", "acceptor", "splice_pair", "splice_flag",
         "gene_name", "intron_status", "overlapping_genes"]


def bh(p):
    """Benjamini-Hochberg adjusted p-values (no NaN allowed)."""
    p = np.asarray(p, float)
    m = len(p)
    if m == 0:
        return p
    o = np.argsort(p)
    q = p[o] * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    r = np.empty(m)
    r[o] = np.minimum(q, 1)
    return r


def group_sort_key(c):
    """Cell groups in natural order: numeric labels (Cluster_ prefix ignored) first, by value, then the rest by
    name; the null-split halves <group>.h1 / .h2 sort with their group."""
    base = re.sub(r"\.h[12]$", "", c)
    lab = re.sub("^Cluster_", "", base)
    key = (0, float(lab), "") if re.fullmatch(r"-?\d+", lab) else (1, 0, lab)
    return key + (c,)


def null_halves(labels, groups, seed):
    """Relabel the cells of each named group (in the order given) at random into <group>.h1 / <group>.h2.

    labels: cell labels in the input's cell order. One numpy Generator(seed) is used across the groups in order,
    so a halving is reproducible from (cell order, groups, seed)."""
    rng = np.random.default_rng(seed)
    lab = np.asarray(labels).astype(object).copy()
    for c in groups:
        idx = np.where(lab == c)[0]
        half = rng.permutation(len(idx)) % 2
        lab[idx] = np.where(half == 0, c + ".h1", c + ".h2")
    return lab


def parse_contrast_list(text_or_file, groups):
    """'all' -> every pair of groups (natural order); a file -> one 'A<tab>B' (or 'A,B') pair per line
    (a 'group1 group2' / '#' header line is skipped); else 'A,B' or 'A,B;C,D'."""
    groups = sorted(groups, key=group_sort_key)
    if text_or_file in (None, "", "all"):
        return [(groups[i], groups[j]) for i in range(len(groups)) for j in range(i + 1, len(groups))]
    if os.path.exists(text_or_file):
        items = []
        for line in open(text_or_file):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = [x.strip() for x in re.split(r"[\t,]", line) if x.strip()]
            if len(parts) != 2:
                raise ValueError(f"contrast file line {line!r}: expected two cell groups")
            if parts == ["group1", "group2"]:
                continue
            items.append(tuple(parts))
    else:
        items = []
        for chunk in text_or_file.split(";"):
            parts = [x.strip() for x in chunk.split(",") if x.strip()]
            if len(parts) != 2:
                raise ValueError(f"contrast {chunk!r}: expected 'A,B'")
            items.append(tuple(parts))
    for a, b in items:
        if a == b:
            raise ValueError(f"contrast {a},{b}: the two sides are the same group")
    return items


def contrast_tag(a, b):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{a}_vs_{b}")


# ----------------------------------------------------------------------------------------------- introns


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


def run_contrast(cells, out_dir, n_reps, seeds, shuffle, source_col, source, runner, min_abs_dpsi, min_stable,
                 jobs=1):
    """One intron contrast over seeds. cells: {side: [barcodes]} (two sides, group1 first).

    For each seed: deal the cells (split_cells), write <out_dir>/seed<N>/{samples.tsv,cell_groups.tsv}, and call
    runner(seed_dir, "side1,side2") -> (path of that seed's sc_results.all.tsv, return code). The runner skips seeds
    whose result exists (resume). Writes <out_dir>/stability.{all,stable_introns,summary}.tsv and returns
    (merged table, summary table); raises RuntimeError naming the failed seeds."""
    os.makedirs(out_dir, exist_ok=True)
    for s in seeds:
        write_split(os.path.join(out_dir, f"seed{s}"), split_cells(cells, n_reps, s, shuffle), source_col, source)
    contrast = ",".join(cells)
    with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        runs = dict(zip(seeds, pool.map(lambda s: runner(os.path.join(out_dir, f"seed{s}"), contrast), seeds)))
    failed = [s for s, (res, rc) in runs.items() if rc != 0 or not os.path.exists(res)]
    if failed:
        raise RuntimeError(f"DSF failed for seed(s) {failed}; see {out_dir}/seed<N>/")
    results = {s: pd.read_csv(res, sep="\t", low_memory=False) for s, (res, _) in runs.items()}
    merged, summary = merge(results, min_abs_dpsi, min_stable)
    merged.to_csv(os.path.join(out_dir, "stability.all.tsv"), sep="\t", index=False, na_rep="NA")
    merged[merged.stable].to_csv(os.path.join(out_dir, "stability.stable_introns.tsv"), sep="\t", index=False,
                                 na_rep="NA")
    summ = pd.DataFrame(summary)
    summ.loc[len(summ)] = dict(seed="stable", introns_tested=int((merged.n_seeds_tested > 0).sum()),
                               significant=int(merged.stable.sum()))
    summ.to_csv(os.path.join(out_dir, "stability.summary.tsv"), sep="\t", index=False)
    return merged, summ
