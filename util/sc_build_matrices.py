#!/usr/bin/env python3
"""
Build per-cell-group DSF matrices from single-cell / single-nucleus UMI data.

Writes, under --output_dir:
  pseudobulk_junctions.tsv.gz      sample_id, cell_group, chrom, start, end, splice_pair, motif_strand, n_mol
  pseudobulk_retention.tsv.gz      (--retention) sample_id, cell_group, chrom, pos, side, n_mol
  pseudobulk_cells.tsv             sample_id, cell_group, n_cells, included
  count_stats.tsv                  per-sample read / molecule counts
  groups/<group>/intron_counts.matrix          introns x included samples (molecules)
  groups/<group>/denominators.matrix           D = max(S_L [+R_L], S_R [+R_R])
  groups/<group>/site_components.tsv.gz        intron_id, sample_id, J, S_L, S_R, R_L, R_R, D, max_side
  groups/<group>/intron_flags.tsv              pool membership, annotation flags
  groups/<group>/sample_metadata.tsv           metadata rows of the included samples (+ n_cells)
See sc_molecules.py for the definitions.
"""

import argparse
import json
import logging
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc_molecules as scm  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s : %(levelname)s : %(message)s", datefmt="%H:%M:%S",
                    stream=sys.stdout)
logger = logging.getLogger("sc_build_matrices")


def safe_token(x):
    import re
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(x)).strip("_")


def _count_job(args):
    sample_id, source, path, cells, opts, cache_dir = args
    res = scm.count_sample(sample_id, source, path, cells, opts, cache_dir)
    res["junctions"].insert(0, "sample_id", sample_id)
    logger.info(f"counted {sample_id}: {res['stats']}")
    return res


def _ret_job(args):
    sample_id, cache_dir, left, right = args
    r = scm.retention_sample(sample_id, cache_dir, left, right)
    r.insert(0, "sample_id", sample_id)
    logger.info(f"retention {sample_id}: {int(r.n_mol.sum()) if len(r) else 0} site-molecules")
    return r


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--samples", required=True, help="sample metadata: sample_id, group, one of bam_file / read_table / junction_table")
    p.add_argument("--cell_groups", required=True, help="sample_id, barcode, cell_group")
    p.add_argument("--genome_fa", required=True)
    p.add_argument("--output_dir", required=True)
    p.add_argument("--gtf", default=None)
    p.add_argument("--barcode_tag", default="CB")
    p.add_argument("--umi_tag", default="UB")
    p.add_argument("--read_strand", choices=["minimap2_ts", "alignment", "unstranded"], default="minimap2_ts")
    p.add_argument("--min_mapq", type=int, default=1)
    p.add_argument("--min_intron_length", type=int, default=30)
    p.add_argument("--min_cells", type=int, default=50)
    p.add_argument("--min_competitor_count", type=int, default=1)
    p.add_argument("--min_total_count", type=int, default=1,
                   help="write only introns with at least this many molecules over the group's samples "
                        "(site depths still use every intron)")
    p.add_argument("--groups", default=None, help="comma-separated cell groups to build (default all)")
    p.add_argument("--retention", action="store_true")
    p.add_argument("--require_annotated_end", action="store_true")
    p.add_argument("--novel_only", action="store_true", help="write only introns absent from --gtf")
    p.add_argument("--cpu", type=int, default=1)
    p.add_argument("--keep_block_cache", action="store_true")
    a = p.parse_args(argv)

    os.makedirs(a.output_dir, exist_ok=True)
    cache_dir = os.path.join(a.output_dir, "block_cache")
    if a.retention:
        os.makedirs(cache_dir, exist_ok=True)
    meta = pd.read_csv(a.samples, sep="\t", comment="#", dtype=str, keep_default_na=False)
    if "sample_id" not in meta.columns:
        raise SystemExit("--samples needs a sample_id column")
    cg = scm.load_cell_groups(a.cell_groups)
    unknown = set(cg.sample_id) - set(meta.sample_id)
    if unknown:
        logger.warning(f"--cell_groups has {len(unknown)} sample_id(s) not in --samples; ignored")
    opts = dict(barcode_tag=a.barcode_tag, umi_tag=a.umi_tag, strand_rule=a.read_strand, min_mapq=a.min_mapq,
                min_intron_length=a.min_intron_length, retention=a.retention)
    jobs = []
    for _, row in meta.iterrows():
        src, path = scm.source_of(row)
        cells = cg[cg.sample_id == row.sample_id][["barcode", "cell_group"]]
        jobs.append((row.sample_id, src, path, cells, opts, cache_dir))

    with ProcessPoolExecutor(max_workers=max(1, a.cpu)) as ex:
        res = list(ex.map(_count_job, jobs))
    pd.DataFrame([r["stats"] for r in res]).to_csv(os.path.join(a.output_dir, "count_stats.tsv"), sep="\t", index=False)
    J = pd.concat([r["junctions"] for r in res], ignore_index=True)
    samples = list(meta.sample_id)

    # motif per unique coordinate pair, strand resolution
    uk = J[["chrom", "start", "end"]].drop_duplicates().reset_index(drop=True)
    uk["splice_pair"] = scm.splice_motifs(uk, a.genome_fa)
    J = J.merge(uk, on=["chrom", "start", "end"])
    J = scm.resolve_strands(J, read_stranded=a.read_strand != "unstranded")
    J.to_csv(os.path.join(a.output_dir, "pseudobulk_junctions.tsv.gz"), sep="\t", index=False, compression="gzip")
    canon = J[J.motif_strand != "?"]
    pool_totals = canon.groupby(["chrom", "start", "end", "motif_strand"]).n_mol.sum()
    logger.info(f"{len(uk):,} distinct intron coordinates; {len(pool_totals):,} canonical; "
                f"{int((pool_totals >= a.min_competitor_count).sum()):,} in the competitor pool "
                f"(>= {a.min_competitor_count} molecules)")

    R = None
    if a.retention:
        # R is needed only at the ends of introns that can be written (>= --min_total_count molecules in total)
        tot = pool_totals[pool_totals >= a.min_total_count].reset_index()
        ends = tot[["chrom", "start", "end"]].drop_duplicates()
        ends = ends[(ends.end - ends.start + 1) > 2 * scm.RETAINED_INNER_OFFSET]
        left = {c: np.unique(g.start.values.astype(np.int64)) for c, g in ends.groupby("chrom")}
        right = {c: np.unique(g.end.values.astype(np.int64)) for c, g in ends.groupby("chrom")}
        with ProcessPoolExecutor(max_workers=max(1, a.cpu)) as ex:
            R = pd.concat(list(ex.map(_ret_job, [(s, cache_dir, left, right) for s in samples])), ignore_index=True)
        R.to_csv(os.path.join(a.output_dir, "pseudobulk_retention.tsv.gz"), sep="\t", index=False, compression="gzip")
        if not a.keep_block_cache:
            import shutil
            shutil.rmtree(cache_dir, ignore_errors=True)

    ncell = cg[cg.sample_id.isin(samples)].groupby(["sample_id", "cell_group"]).size().rename("n_cells").reset_index()
    ncell["included"] = ncell.n_cells >= a.min_cells
    ncell.to_csv(os.path.join(a.output_dir, "pseudobulk_cells.tsv"), sep="\t", index=False)
    ann = scm.annotated_ends(a.gtf) if a.gtf else None
    groups = sorted(ncell.cell_group.unique()) if not a.groups else [g.strip() for g in a.groups.split(",")]
    manifest = []
    for grp in groups:
        inc = [s for s in samples if ((ncell.sample_id == s) & (ncell.cell_group == grp) & ncell.included).any()]
        if len(inc) < 2:
            logger.warning(f"group {grp}: {len(inc)} pseudobulk(s) with >= {a.min_cells} cells; skipped")
            continue
        Jg = J[(J.cell_group == grp) & J.sample_id.isin(inc)]
        Rg = R[(R.cell_group == grp) & R.sample_id.isin(inc)] if R is not None else None
        counts, denom, flags, comp, side, ids = scm.build_group_matrices(
            Jg, Rg, grp, inc, a.min_competitor_count, pool_totals, ann=ann,
            require_annotated_end=a.require_annotated_end, retention=a.retention, min_total_count=a.min_total_count,
            novel_only=a.novel_only)
        gdir = os.path.join(a.output_dir, "groups", safe_token(grp))
        os.makedirs(gdir, exist_ok=True)
        counts.to_csv(os.path.join(gdir, "intron_counts.matrix"), sep="\t")
        denom.to_csv(os.path.join(gdir, "denominators.matrix"), sep="\t")
        flags.to_csv(os.path.join(gdir, "intron_flags.tsv"), sep="\t", index=False)
        scm.components_long(ids, inc, counts.values, comp, side).to_csv(
            os.path.join(gdir, "site_components.tsv.gz"), sep="\t", index=False, compression="gzip")
        sm = meta[meta.sample_id.isin(inc)].copy()
        sm = sm[[c for c in sm.columns if c not in scm.SOURCE_COLUMNS]]
        sm["n_cells"] = [int(ncell[(ncell.sample_id == s) & (ncell.cell_group == grp)].n_cells.iloc[0]) for s in sm.sample_id]
        sm.to_csv(os.path.join(gdir, "sample_metadata.tsv"), sep="\t", index=False)
        manifest.append(dict(cell_group=grp, dir=gdir, n_samples=len(inc), n_introns=len(counts)))
        logger.info(f"group {grp}: {len(inc)} samples, {len(counts):,} canonical introns -> {gdir}")
    pd.DataFrame(manifest).to_csv(os.path.join(a.output_dir, "groups.tsv"), sep="\t", index=False)
    with open(os.path.join(a.output_dir, "build_params.json"), "wt") as fh:
        json.dump(vars(a), fh, indent=2, sort_keys=True)


if __name__ == "__main__":
    main()
