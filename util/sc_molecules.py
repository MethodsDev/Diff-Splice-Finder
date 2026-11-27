#!/usr/bin/env python3
"""
Single-cell / single-nucleus input layer for DSF: molecule (UMI) counting, cell-group
pseudobulks and DSF-format count / denominator matrices, one set per cell group.

Data flow
---------
1. Per sample, reads come from one of three sources (sample-manifest column):
     bam_file        BAM with cell-barcode and UMI tags (--barcode_tag / --umi_tag)
     read_table      per-read TSV(.gz): barcode and UMI columns (named like the tags),
                     chrom, start, end (1-based, inclusive), introns ("a-b;c-d", 1-based
                     first/last intron base), optional mapq, and either a strand column
                     or minimap2-style reverse + ts columns. Several tables may be given
                     separated by ';' and, when a 'read' column exists, a read keeps the
                     row of the first table it appears in (e.g. realigned reads first,
                     original alignments second).
     junction_table  already UMI-collapsed per-barcode junction counts
                     (chrom, start, end, strand, <barcode column>, n_umi). Retention is
                     unavailable from this input.
2. Reads are kept when mapped, MAPQ >= --sc_min_mapq, with barcode and UMI, and the barcode
   is in --cell_groups for that sample. One molecule = (sample, barcode, UMI). A junction
   (intron >= --sc_min_intron_length) is counted once per molecule.
3. Pseudobulk = (sample, cell group) sum of molecule counts.
4. Per cell group, a DSF matrix (introns x samples) and a denominator matrix
     D = max(S_L [+ R_L], S_R [+ R_R])
   where S_L / S_R are the molecule counts of canonical introns sharing the intron's left /
   right coordinate on the same motif strand (the intron itself included), and R_L / R_R
   (--sc_retention only) are retained molecules: distinct molecules whose aligned block runs
   from the exon across the splice site into DSF's retained window (the 10 nt starting 20 nt
   inside the intron), excluding molecules spliced at that site. This is the molecule-level
   counterpart of DSF's max per-base depth over that window; it is unstranded.

Strand: when reads carry a transcript strand, a canonical intron's count uses only molecules
whose read strand agrees with the motif strand (antisense-labelled and unstranded reads are
dropped from junction counts), so DSF's motif-derived intron IDs stay strand-consistent.
"""

import gzip
import logging
import os
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

OK_SPLICES = {"GT--AG", "GC--AG", "AT--AC", "CT--AC", "CT--GC", "GT--AT"}
FORWARD_SPLICES = {"GT--AG", "GC--AG", "AT--AC"}
REVERSE_SPLICES = {"CT--AC", "CT--GC", "GT--AT"}

# DSF retained window (count_introns_from_bam.py defaults): 10 nt starting 20 nt inside the intron
RETAINED_INNER_OFFSET = 20
RETAINED_WINDOW = 10

SOURCE_COLUMNS = ("bam_file", "read_table", "junction_table")


# --------------------------------------------------------------------------------------------
# Inputs
# --------------------------------------------------------------------------------------------
def load_cell_groups(path):
    """sample_id, barcode, cell_group -> DataFrame (strings)."""
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    need = {"sample_id", "barcode", "cell_group"}
    missing = need - set(df.columns)
    if missing:
        raise ValueError(f"--cell_groups needs columns {sorted(need)}; missing {sorted(missing)}")
    df = df[(df.barcode != "") & (df.cell_group != "")]
    dup = df.duplicated(["sample_id", "barcode"])
    if dup.any():
        raise ValueError(f"--cell_groups: {int(dup.sum())} duplicated (sample_id, barcode) rows")
    return df[["sample_id", "barcode", "cell_group"]].reset_index(drop=True)


def source_of(row):
    present = [c for c in SOURCE_COLUMNS if c in row.index and isinstance(row[c], str) and row[c].strip()]
    if len(present) != 1:
        raise ValueError(
            f"sample {row['sample_id']}: exactly one of {', '.join(SOURCE_COLUMNS)} must be given "
            f"(found {present or 'none'})"
        )
    return present[0], row[present[0]].strip()


def minimap2_strand(reverse, ts):
    """Transcript strand from alignment orientation and minimap2's ts tag ('.' without ts)."""
    reverse = np.asarray(reverse).astype(int)
    ts = np.asarray(ts).astype(str)
    aln = np.where(reverse == 1, "-", "+")
    flip = np.where(aln == "+", "-", "+")
    return np.where(ts == "+", aln, np.where(ts == "-", flip, "."))


CHUNK_ROWS = 2_000_000


def _hash64(*cols):
    """Stable 64-bit hash of string columns joined by tabs (molecule and read identities)."""
    s = pd.Series(cols[0], dtype=object).astype(str)
    for c in cols[1:]:
        s = s + "\t" + pd.Series(c, dtype=object).astype(str).values
    return pd.util.hash_pandas_object(s, index=False).values.astype(np.uint64).view(np.int64)


def _normalise_chunk(d, barcode_col, umi_col, strand_rule):
    for c in ("chrom", "start", "end", "introns", barcode_col, umi_col):
        if c not in d.columns:
            raise ValueError(f"read table: missing column {c}")
    if "strand" in d.columns and strand_rule != "unstranded":
        strand = d["strand"].astype(str).values
    elif strand_rule == "minimap2_ts" and {"reverse", "ts"} <= set(d.columns):
        strand = minimap2_strand(d["reverse"].values, d["ts"].values)
    elif strand_rule == "alignment" and "reverse" in d.columns:
        strand = np.where(d["reverse"].astype(int).values == 1, "-", "+")
    else:
        strand = np.full(len(d), "?")
    mapq = d["mapq"].astype(int).values if "mapq" in d.columns else np.full(len(d), 255)
    return pd.DataFrame({
        "barcode": d[barcode_col].values, "umi": d[umi_col].values, "chrom": d["chrom"].values,
        "start": pd.to_numeric(d["start"], errors="coerce").fillna(0).astype(np.int64).values,
        "end": pd.to_numeric(d["end"], errors="coerce").fillna(0).astype(np.int64).values,
        "introns": d["introns"].values, "strand": strand, "mapq": mapq,
    })


def iter_read_table_chunks(paths, barcode_col, umi_col, strand_rule, chunk_rows=CHUNK_ROWS):
    """Stream one or more per-read tables in chunks.

    When several tables are given and they have a 'read' column, a read keeps the row of the first table it
    appears in: the read names of earlier tables are remembered as sorted 64-bit hashes (8 bytes per read), so
    later tables are filtered without holding names in memory. Duplicate rows of one read within a table need
    no special handling, because every count is molecule-deduplicated.
    """
    earlier = np.zeros(0, np.int64)
    dtypes = {barcode_col: str, umi_col: str, "chrom": str, "introns": str, "ts": str, "strand": str, "read": str}
    for ti, p in enumerate(paths):
        this = []
        for d in pd.read_csv(p, sep="\t", dtype=dtypes, keep_default_na=False, chunksize=chunk_rows):
            if "read" in d.columns and len(paths) > 1:
                h = _hash64(d["read"].values)
                if len(earlier):
                    d = d[~np.isin(h, earlier)]
                    h = h[~np.isin(h, earlier)]
                if ti < len(paths) - 1:
                    this.append(np.unique(h))
            yield _normalise_chunk(d, barcode_col, umi_col, strand_rule)
        if this:
            earlier = np.unique(np.concatenate([earlier] + this))


def iter_bam_chunks(path, barcode_tag, umi_tag, strand_rule, chunk_rows=CHUNK_ROWS):
    """Stream primary alignments of a BAM (contig by contig when indexed) as read-table chunks."""
    import pysam
    rows = []
    cols = ["barcode", "umi", "chrom", "start", "end", "introns", "strand", "mapq"]
    with pysam.AlignmentFile(path, "rb") as fh:
        try:
            fh.check_index()
            it = (r for c in fh.references for r in fh.fetch(c))
        except (ValueError, AttributeError):
            it = fh.fetch(until_eof=True)
        for r in it:
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            if not (r.has_tag(barcode_tag) and r.has_tag(umi_tag)):
                continue
            pos = r.reference_start
            introns = []
            for op, ln in r.cigartuples:
                if op in (0, 2, 7, 8):
                    pos += ln
                elif op == 3:
                    introns.append(f"{pos + 1}-{pos + ln}")
                    pos += ln
            if strand_rule == "minimap2_ts":
                ts = r.get_tag("ts") if r.has_tag("ts") else "."
                aln = "-" if r.is_reverse else "+"
                strand = aln if ts == "+" else (("+" if aln == "-" else "-") if ts == "-" else ".")
            elif strand_rule == "alignment":
                strand = "-" if r.is_reverse else "+"
            else:
                strand = "?"
            rows.append((r.get_tag(barcode_tag), r.get_tag(umi_tag), r.reference_name, r.reference_start + 1,
                         r.reference_end, ";".join(introns), strand, r.mapping_quality))
            if len(rows) >= chunk_rows:
                yield pd.DataFrame(rows, columns=cols)
                rows = []
    if rows:
        yield pd.DataFrame(rows, columns=cols)


def explode_introns(reads):
    """(read index, a, b) for every N gap of every read; reads = DataFrame with an 'introns' column."""
    s = reads["introns"].astype(str)
    has = s.str.len() > 0
    if not has.any():
        return np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, np.int64)
    ex = s[has].str.split(";").explode()
    ex = ex[ex.str.len() > 0]
    ab = ex.str.split("-", n=1, expand=True)
    return ex.index.values.astype(np.int64), ab[0].astype(np.int64).values, ab[1].astype(np.int64).values


# --------------------------------------------------------------------------------------------
# Per-sample molecule counting (streaming)
# --------------------------------------------------------------------------------------------
STRAND_CODE = {"+": 0, "-": 1, ".": 2, "?": 3}
STRAND_NAME = np.array(["+", "-", ".", "?"])


def count_sample(sample_id, source, path, cells, opts, cache_dir=None):
    """Junction pseudobulk (and, with opts['retention'], a per-chromosome block cache) for one sample.

    Reads are streamed in chunks. Each chunk is reduced at once to compact integer arrays per chromosome:
    junction keys (start, end, strand code, molecule hash, group code) and, for retention, aligned blocks
    (start, end, molecule hash) and spliced sites. Molecule identity = 64-bit hash of barcode + UMI, so a
    molecule whose reads fall in different chunks is still counted once. Junction keys are deduplicated per
    chunk and again per chromosome at the end, so memory is bounded by the unique (junction, molecule) pairs
    and blocks of one sample, never by the raw read rows or strings.
    Returns {'junctions': DataFrame cell_group, chrom, start, end, strand, n_mol, 'stats': dict}.
    """
    bc2grp = dict(zip(cells.barcode, cells.cell_group))
    groups = sorted(set(cells.cell_group))
    gcode = {g: i for i, g in enumerate(groups)}
    stats = {"sample_id": sample_id, "source": source}
    if source == "junction_table":
        if opts.get("retention"):
            raise ValueError(f"{sample_id}: --sc_retention needs read-level input (bam_file or read_table)")
        parts = []
        bcol = opts["barcode_tag"]
        n_in = 0
        for d in pd.read_csv(path, sep="\t", dtype={"chrom": str, bcol: str, "strand": str}, keep_default_na=False,
                             chunksize=CHUNK_ROWS):
            n_in += len(d)
            d = d.rename(columns={bcol: "barcode"})
            d = d[d.barcode.isin(bc2grp) & ((d.end - d.start + 1) >= opts["min_intron_length"])]
            d = d.assign(cell_group=d.barcode.map(bc2grp))
            if opts["strand_rule"] == "unstranded":
                d = d.assign(strand="?")
            parts.append(d.groupby(["cell_group", "chrom", "start", "end", "strand"], as_index=False).n_umi.sum())
        g = pd.concat(parts).groupby(["cell_group", "chrom", "start", "end", "strand"], as_index=False).n_umi.sum()
        g = g.rename(columns={"n_umi": "n_mol"})
        stats.update(rows_in=n_in, junction_molecules=int(g.n_mol.sum()))
        return {"junctions": g, "stats": stats}

    it = (iter_bam_chunks(path, opts["barcode_tag"], opts["umi_tag"], opts["strand_rule"]) if source == "bam_file"
          else iter_read_table_chunks(path.split(";"), opts["barcode_tag"], opts["umi_tag"], opts["strand_rule"]))
    jk = defaultdict(list)                   # chrom -> list of (n,5) int64 [start, end, strand, mol, grp]
    blk = defaultdict(list)                  # chrom -> list of (n,3) int64 [bs, be, mol]
    spl = defaultdict(list)                  # chrom -> list of (n,3) int64 [a, b, mol] (every gap, any length)
    molgrp = {}
    bc2code = {b: gcode[g] for b, g in bc2grp.items()}
    n_in = n_kept = 0
    for reads in it:
        n_in += len(reads)
        keep = ((reads.chrom != "*") & (reads.mapq >= opts["min_mapq"]) & (reads.barcode != "") &
                (reads.umi != "") & reads.barcode.isin(bc2grp))
        reads = reads[keep].reset_index(drop=True)
        n_kept += len(reads)
        if not len(reads):
            continue
        mol = _hash64(reads.barcode.values, reads.umi.values)
        grp = reads.barcode.map(bc2code).values.astype(np.int64)
        strand = pd.Series(reads.strand.values).map(STRAND_CODE).fillna(3).values.astype(np.int64)
        ri, a, b = explode_introns(reads)
        chrom = reads.chrom.values
        st = reads.start.values.astype(np.int64); en = reads.end.values.astype(np.int64)
        ok = (b - a + 1) >= opts["min_intron_length"]
        for c, idx in pd.Series(chrom[ri[ok]]).groupby(chrom[ri[ok]]).indices.items():
            r = ri[ok][idx]
            arr = np.column_stack([a[ok][idx], b[ok][idx], strand[r], mol[r], grp[r]])
            jk[c].append(np.unique(arr, axis=0))
        if opts.get("retention"):
            n = len(reads)
            order = np.lexsort((a, ri))
            ri_s, a_s, b_s = ri[order], a[order], b[order]
            bs = np.concatenate([st, b_s + 1]); bri = np.concatenate([np.arange(n), ri_s])
            be_ = np.concatenate([en, a_s - 1]); eri = np.concatenate([np.arange(n), ri_s])
            o1 = np.lexsort((bs, bri)); o2 = np.lexsort((be_, eri))
            bs, bri, be_ = bs[o1], bri[o1], be_[o2]
            for c, idx in pd.Series(chrom[bri]).groupby(chrom[bri]).indices.items():
                blk[c].append(np.column_stack([bs[idx], be_[idx], mol[bri[idx]]]))
            for c, idx in pd.Series(chrom[ri]).groupby(chrom[ri]).indices.items():
                spl[c].append(np.column_stack([a[idx], b[idx], mol[ri[idx]]]))
            u, ui = np.unique(mol, return_index=True)
            molgrp.update(zip(u.tolist(), grp[ui].tolist()))
    stats.update(reads_in=n_in, reads_kept=n_kept)
    out = []
    for c, lst in jk.items():
        arr = np.unique(np.concatenate(lst), axis=0)          # one row per (intron, strand, molecule)
        key, cnt = np.unique(arr[:, [0, 1, 2, 4]], axis=0, return_counts=True)
        out.append(pd.DataFrame({"cell_group": np.array(groups, dtype=object)[key[:, 3]], "chrom": c,
                                 "start": key[:, 0], "end": key[:, 1], "strand": STRAND_NAME[key[:, 2]], "n_mol": cnt}))
    g = pd.concat(out, ignore_index=True) if out else pd.DataFrame(
        columns=["cell_group", "chrom", "start", "end", "strand", "n_mol"])
    stats["junction_molecules"] = int(g.n_mol.sum()) if len(g) else 0
    if opts.get("retention"):
        sdir = os.path.join(cache_dir, sample_id)
        os.makedirs(sdir, exist_ok=True)
        mk = np.fromiter(molgrp.keys(), np.int64, len(molgrp)); mv = np.fromiter(molgrp.values(), np.int64, len(molgrp))
        o = np.argsort(mk)
        np.savez(os.path.join(sdir, "molecules.npz"), mol=mk[o], grp=mv[o], groups=np.array(groups, dtype=object))
        stats["molecules"] = len(mk)
        for c in blk:
            B = np.concatenate(blk[c])
            S = np.concatenate(spl[c]) if spl.get(c) else np.zeros((0, 3), np.int64)
            np.savez(os.path.join(sdir, f"{safe_name(c)}.npz"), blocks=B, spliced=S, chrom=c)
    return {"junctions": g, "stats": stats}


def safe_name(x):
    import re
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(x))


def _range_pairs(sites, lo_vals, hi_vals):
    """For intervals [lo, hi] (inclusive, per block) return (block index, site index) pairs with lo <= site <= hi."""
    lo = np.searchsorted(sites, lo_vals, side="left")
    hi = np.searchsorted(sites, hi_vals, side="right")
    cnt = np.maximum(hi - lo, 0)
    tot = int(cnt.sum())
    if tot == 0:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    b = np.repeat(np.arange(len(lo)), cnt)
    start = np.repeat(lo, cnt)
    offs = np.arange(tot) - np.repeat(np.cumsum(cnt) - cnt, cnt)
    return b, start + offs


def retention_sample(sample_id, cache_dir, left_sites, right_sites):
    """R for one sample from its per-chromosome block cache (one chromosome in memory at a time).

    left_sites / right_sites: dict chrom -> sorted int64 array of intron start (a) / end (b) coordinates.
    R_L(a): molecules with an aligned block bs <= a-1 and be >= a + RETAINED_INNER_OFFSET (the block runs
    from the exon across the site into the first base of the window a+20..a+29; for a block crossing the
    site, the per-base molecule depth over the window is largest at that first base, so this is the molecule
    analogue of DSF's max per-base window depth), minus molecules with a gap starting at a. R_R(b) mirrors
    it: be >= b+1 and bs <= b - RETAINED_INNER_OFFSET, minus molecules with a gap ending at b.
    Returns DataFrame cell_group, chrom, pos, side ('L'/'R'), n_mol.
    """
    sdir = os.path.join(cache_dir, sample_id)
    mz = np.load(os.path.join(sdir, "molecules.npz"), allow_pickle=True)
    mk, mg, groups = mz["mol"], mz["grp"], np.array(mz["groups"], dtype=object)
    out = []
    for f in sorted(os.listdir(sdir)):
        if f == "molecules.npz":
            continue
        z = np.load(os.path.join(sdir, f), allow_pickle=True)
        chrom = str(z["chrom"])
        B, S = z["blocks"], z["spliced"]
        for side, spl_col in (("L", 0), ("R", 1)):
            sites = (left_sites if side == "L" else right_sites).get(chrom)
            if sites is None or not len(sites) or not len(B):
                continue
            if side == "L":
                lo, hi = B[:, 0] + 1, B[:, 1] - RETAINED_INNER_OFFSET
            else:
                lo, hi = B[:, 0] + RETAINED_INNER_OFFSET, B[:, 1] - 1
            bi, si = _range_pairs(sites, lo, hi)
            if not len(bi):
                continue
            pairs = np.unique(np.column_stack([si, B[bi, 2]]), axis=0)
            if len(S):
                pos = S[:, spl_col]
                pi = np.searchsorted(sites, pos)
                hit = (pi < len(sites)) & (sites[np.minimum(pi, len(sites) - 1)] == pos)
                if hit.any():
                    sp = np.unique(np.column_stack([pi[hit], S[hit, 2]]), axis=0)
                    v = pairs.view([("s", np.int64), ("m", np.int64)]).ravel()
                    w = sp.view([("s", np.int64), ("m", np.int64)]).ravel()
                    pairs = pairs[~np.isin(v, w)]
            g = mg[np.searchsorted(mk, pairs[:, 1])]
            key, cnt = np.unique(np.column_stack([pairs[:, 0], g]), axis=0, return_counts=True)
            out.append(pd.DataFrame({"cell_group": groups[key[:, 1]], "chrom": chrom, "pos": sites[key[:, 0]],
                                     "side": side, "n_mol": cnt}))
    if not out:
        return pd.DataFrame(columns=["cell_group", "chrom", "pos", "side", "n_mol"])
    return pd.concat(out, ignore_index=True)



# --------------------------------------------------------------------------------------------
# Motifs, annotation, matrices
# --------------------------------------------------------------------------------------------
def splice_motifs(keys_df, genome_fa):
    """DSF splice token (+ strand dinucleotides, e.g. GT--AG) for unique (chrom, start, end)."""
    import pysam
    fa = pysam.FastaFile(genome_fa)
    refs = set(fa.references)
    tok = np.full(len(keys_df), "NN--NN", dtype=object)
    for chrom, idx in keys_df.groupby("chrom").indices.items():
        if chrom not in refs:
            continue
        seq = fa.fetch(chrom).upper()
        st = keys_df.start.values[idx]; en = keys_df.end.values[idx]
        tok[idx] = [f"{seq[a - 1:a + 1]}--{seq[b - 2:b]}" for a, b in zip(st, en)]
    return tok


def motif_strand(tok):
    tok = np.asarray(tok)
    return np.where(np.isin(tok, list(FORWARD_SPLICES)), "+", np.where(np.isin(tok, list(REVERSE_SPLICES)), "-", "?"))


def annotated_ends(gtf_file):
    """(set of (chrom, start, strand), set of (chrom, end, strand), set of (chrom, start, end, strand)) of GTF introns."""
    util_dir = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, util_dir)
    from integrate_results import parse_gtf_file
    _, annotated_introns, _, _, _ = parse_gtf_file(gtf_file)
    left = {(c, a, s) for c, a, b, s in annotated_introns}
    right = {(c, b, s) for c, a, b, s in annotated_introns}
    return left, right, set(annotated_introns)


def resolve_strands(J, read_stranded):
    """Attach motif-derived strand; keep molecules whose read strand agrees with it for canonical introns.

    J: pseudobulk junction rows (sample_id, cell_group, chrom, start, end, strand, n_mol, splice_pair).
    """
    J = J.copy()
    J["motif_strand"] = motif_strand(J.splice_pair.values)
    canon = J.motif_strand != "?"
    if read_stranded:
        keep = (~canon) | (J.strand == J.motif_strand)
        J = J[keep]
    return J.groupby(["sample_id", "cell_group", "chrom", "start", "end", "splice_pair", "motif_strand"],
                     as_index=False).n_mol.sum()


def build_group_matrices(J, R, group, samples, min_competitor_count, pool_totals, ann=None,
                         require_annotated_end=False, retention=False, min_total_count=1, novel_only=False):
    """Count / denominator matrices and site components for one cell group.

    J: resolved junction rows for this group (sample_id, chrom, start, end, splice_pair, motif_strand, n_mol).
    R: retention rows for this group (sample_id, chrom, pos, side, n_mol) or None.
    pool_totals: Series indexed by (chrom, start, end, motif_strand) of total molecules over every sample and
      group; canonical introns with total >= min_competitor_count form the competitor pool.
    """
    J = J[J.motif_strand != "?"]
    key = ["chrom", "start", "end", "splice_pair", "motif_strand"]
    W = J.pivot_table(index=key, columns="sample_id", values="n_mol", aggfunc="sum", fill_value=0)
    W = W.reindex(columns=samples, fill_value=0)
    W = W[W.sum(1) > 0]
    idx = W.index.to_frame(index=False)
    vals = W.values.astype(np.int64)
    pk = list(zip(idx.chrom, idx.start, idx.end, idx.motif_strand))
    tot = pool_totals.reindex(pd.MultiIndex.from_tuples(pk)).fillna(0).values
    in_pool = tot >= min_competitor_count
    lkey = list(zip(idx.chrom, idx.start, idx.motif_strand))
    rkey = list(zip(idx.chrom, idx.end, idx.motif_strand))
    # site sums over pool introns, then the intron itself added back when it is not in the pool
    lcodes, luniq = pd.factorize(pd.Series(lkey))
    rcodes, runiq = pd.factorize(pd.Series(rkey))
    SL = np.zeros((len(luniq), len(samples)), np.int64)
    SR = np.zeros((len(runiq), len(samples)), np.int64)
    np.add.at(SL, lcodes[in_pool], vals[in_pool])
    np.add.at(SR, rcodes[in_pool], vals[in_pool])
    S_L = SL[lcodes] + np.where(in_pool[:, None], 0, vals)
    S_R = SR[rcodes] + np.where(in_pool[:, None], 0, vals)
    R_L = np.zeros_like(S_L); R_R = np.zeros_like(S_R)
    long_enough = (idx.end.values - idx.start.values + 1) > 2 * RETAINED_INNER_OFFSET
    if retention and R is not None and len(R):
        for side, arr, pos in (("L", R_L, idx.start.values), ("R", R_R, idx.end.values)):
            Rs = R[R.side == side].pivot_table(index=["chrom", "pos"], columns="sample_id", values="n_mol",
                                               aggfunc="sum", fill_value=0).reindex(columns=samples, fill_value=0)
            look = Rs.reindex(pd.MultiIndex.from_arrays([idx.chrom.values, pos])).fillna(0).values.astype(np.int64)
            arr[:] = look * long_enough[:, None]
    TL = S_L + R_L; TR = S_R + R_R
    D = np.maximum(TL, TR)
    side = np.where(TL > TR, "L", np.where(TR > TL, "R", "tie"))
    ids = [f"{c}:{a}-{b}^{p}^OK" for c, a, b, p in zip(idx.chrom, idx.start, idx.end, idx.splice_pair)]
    flags = pd.DataFrame({"intron_id": ids, "chrom": idx.chrom.values, "start": idx.start.values,
                          "end": idx.end.values, "strand": idx.motif_strand.values, "in_competitor_pool": in_pool,
                          "total_molecules": vals.sum(1)})
    if ann is not None:
        left, right, introns = ann
        flags["annotated"] = [(c, a, b, s) in introns for c, a, b, s in pk]
        flags["left_annotated"] = [k in left for k in lkey]
        flags["right_annotated"] = [k in right for k in rkey]
        flags["annotated_end"] = flags.left_annotated | flags.right_annotated
    counts = pd.DataFrame(vals, index=ids, columns=samples)
    denom = pd.DataFrame(D, index=ids, columns=samples)
    comp = {"S_L": S_L, "S_R": S_R, "R_L": R_L, "R_R": R_R, "D": D}
    # introns below the downstream total-count filter are written to no matrix (they still count toward
    # other introns' site depth above); the filter is label-free
    keep = vals.sum(1) >= min_total_count
    if require_annotated_end:
        if ann is None:
            raise ValueError("--require_annotated_end needs --gtf")
        keep &= flags.annotated_end.values
    if novel_only:
        if ann is None:
            raise ValueError("--novel_only needs --gtf")
        keep &= ~flags.annotated.values
    return counts[keep], denom[keep], flags[keep].reset_index(drop=True), {k: v[keep] for k, v in comp.items()}, side[keep], np.array(ids)[keep]


def components_long(ids, samples, J, comp, side):
    n = len(ids)
    rep = lambda x: np.repeat(np.asarray(x), len(samples))
    out = pd.DataFrame({"intron_id": rep(ids), "sample_id": np.tile(samples, n), "J": J.ravel()})
    for k, v in comp.items():
        out[k] = v.ravel()
    out["max_side"] = side.ravel()
    return out[(out.J > 0) | (out.D > 0)]
