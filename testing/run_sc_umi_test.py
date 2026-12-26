#!/usr/bin/env python3
"""
Synthetic single-cell UMI test for DSF --single_cell (all data generated here; no real reads).

Genome: one 6 kb contig, chrSC, with canonical GT..AG introns
    I1 = chrSC:1001-2000 (annotated)     I2 = chrSC:1001-2500 (alternative acceptor, novel)
    I3 = chrSC:3001-4000 (annotated, constitutive)
Six samples (A1-A3, B1-B3), two cell groups (Neu, Gli). For each (sample, group) the test writes a
known number of molecules per intron, duplicate reads of the same molecule, reads that must be ignored
(low MAPQ, barcode outside --cell_groups, antisense ts, missing UMI), and unspliced reads that run from
exon 1 across the I1/I2 donor into the retained window (R_L at 1001). Group A uses I2 more in Neu.

Checks:
  1. read_table and bam_file inputs give identical molecule matrices;
  2. per-(sample, group) counts and site components (S_L, S_R, R_L, D) equal the designed values,
     with and without --sc_retention;
  3. --min_cells_per_pseudobulk drops a pseudobulk; --require_annotated_end drops nothing here
     (I2 shares the annotated donor) but a no-annotated-end intron is removed;
  4. the full DSF --single_cell run completes with the betabinom engine and writes combined results.
"""
import gzip
import os
import random
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(HERE, "sc_umi_test_output")
PY = sys.executable

SAMPLES = {"A1": "A", "A2": "A", "A3": "A", "B1": "B", "B2": "B", "B3": "B"}
GROUPS = ["Neu", "Gli"]
CELLS_PER = 4                      # cells per (sample, group); B3/Gli gets 1 cell (dropped by min_cells 2)


def make_genome(path):
    rng = random.Random(7)
    seq = [rng.choice("ACGT") for _ in range(6000)]
    def put(pos1, s):
        for i, ch in enumerate(s):
            seq[pos1 - 1 + i] = ch
    for a, b in ((1001, 2000), (1001, 2500), (3001, 4000), (4401, 4800)):
        put(a, "GT"); put(b - 1, "AG")
    # the decoy no-annotated-end intron 4401-4800 is canonical too
    with open(path, "w") as fh:
        fh.write(">chrSC\n")
        s = "".join(seq)
        for i in range(0, len(s), 60):
            fh.write(s[i:i + 60] + "\n")
    import pysam
    pysam.faidx(path)


def make_gtf(path):
    rows = [("chrSC", "t", "gene", 500, 4500, "+", 'gene_id "G1"; gene_name "SCG1";'),
            ("chrSC", "t", "transcript", 500, 4500, "+", 'gene_id "G1"; transcript_id "T1"; gene_name "SCG1";'),
            ("chrSC", "t", "exon", 500, 1000, "+", 'gene_id "G1"; transcript_id "T1"; gene_name "SCG1";'),
            ("chrSC", "t", "exon", 2001, 3000, "+", 'gene_id "G1"; transcript_id "T1"; gene_name "SCG1";'),
            ("chrSC", "t", "exon", 4001, 4500, "+", 'gene_id "G1"; transcript_id "T1"; gene_name "SCG1";')]
    with open(path, "w") as fh:
        for r in rows:
            fh.write("\t".join(map(str, r[:3])) + f"\t{r[3]}\t{r[4]}\t.\t{r[5]}\t.\t{r[6]}\n")


def design():
    """Designed molecules per (sample, group): dict of counts for I1, I2, I3, decoy, retained-at-1001."""
    d = {}
    for s, cond in SAMPLES.items():
        k = int(s[1])
        for g in GROUPS:
            i2 = (6 + k) if (cond == "A" and g == "Neu") else (1 + (k % 2))
            d[(s, g)] = dict(I1=10 + k, I2=i2, I3=8, decoy=2 if (s == "A1" and g == "Neu") else 0, ret=3 + k)
    return d


def write_reads(table_path, bam_path, cell_groups_path, genome_fa):
    import pysam
    D = design()
    reads, cg = [], []
    rid = 0
    for (s, g), n in D.items():
        ncell = 1 if (s == "B3" and g == "Gli") else CELLS_PER
        bcs = [f"{g[0]}{s}{i:02d}BC" for i in range(ncell)]
        cg += [(s, b, g) for b in bcs]
        umi = 0
        def mol(chain, start, end, dup=1, ts="+", mapq=60, bc=None, um=None):
            nonlocal umi, rid
            umi += 1
            for _ in range(dup):
                rid += 1
                reads.append(dict(read=f"r{rid}", CB=bc or bcs[umi % len(bcs)], UB=um if um is not None else f"U{umi:05d}",
                                  sample=s, chrom="chrSC", start=start, end=end, reverse=0, mapq=mapq, ts=ts,
                                  introns=chain))
        for _ in range(n["I1"]):
            mol("1001-2000;3001-4000", 901, 4100, dup=2)          # I1 + I3 molecule, read twice
        for _ in range(n["I2"]):
            mol("1001-2500", 901, 2600)
        for _ in range(n["I3"] - n["I1"] if n["I3"] > n["I1"] else 0):
            mol("3001-4000", 2901, 4100)
        for _ in range(n["decoy"]):
            mol("4401-4800", 4301, 4900)
        for _ in range(n["ret"]):
            mol("", 901, 1100)                                     # exon 1 -> 1100: crosses 1001 into 1021-1030
        mol("", 901, 1015)                                         # stops before the window: not retained
        mol("", 1010, 1200)                                        # starts inside the intron: not retained
        # ignored reads
        mol("1001-2000", 901, 2100, mapq=0)
        mol("1001-2000", 901, 2100, bc="NOTACELL")
        mol("1001-2000", 901, 2100, ts="-")                        # antisense: junction strand '-' vs motif '+'
        mol("1001-2000", 901, 2100, um="")
    df = pd.DataFrame(reads)
    # I1 molecules (counted from the I1+I3 chain) also carry I3; total I3 = I1 + extra
    os.makedirs(os.path.dirname(table_path), exist_ok=True)
    paths = {}
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"},
                                           "SQ": [{"SN": "chrSC", "LN": 6000}]})
    for s in SAMPLES:
        x = df[df["sample"] == s].drop(columns="sample")
        tp = table_path.format(s=s)
        x.to_csv(tp, sep="\t", index=False, compression="gzip")
        bp = bam_path.format(s=s)
        unsorted = bp + ".unsorted.bam"
        with pysam.AlignmentFile(unsorted, "wb", header=hdr) as out:
            for r in x.itertuples():
                a = pysam.AlignedSegment(hdr)
                a.query_name = r.read; a.reference_id = 0; a.reference_start = r.start - 1
                a.mapping_quality = r.mapq; a.flag = 0
                cig, pos = [], r.start
                for iv in [t for t in r.introns.split(";") if t]:
                    ia, ib = map(int, iv.split("-"))
                    cig += [(0, ia - pos), (3, ib - ia + 1)]
                    pos = ib + 1
                cig.append((0, r.end - pos + 1))
                a.cigartuples = cig
                qlen = sum(l for op, l in cig if op == 0)
                a.query_sequence = "A" * qlen
                a.query_qualities = pysam.qualitystring_to_array("I" * qlen)
                tags = [("CB", r.CB), ("ts", r.ts)]
                if r.UB:
                    tags.append(("UB", r.UB))
                a.set_tags(tags)
                out.write(a)
        pysam.sort("-o", bp, unsorted); pysam.index(bp); os.remove(unsorted)
        paths[s] = (tp, bp)
    pd.DataFrame(cg, columns=["sample_id", "barcode", "cell_group"]).to_csv(cell_groups_path, sep="\t", index=False)
    return paths


def build(inputs_tsv, cell_groups, genome, outdir, extra=()):
    cmd = [PY, os.path.join(ROOT, "util", "sc_build_matrices.py"), "--samples", inputs_tsv, "--cell_groups", cell_groups,
           "--genome_fa", genome, "--output_dir", outdir, "--barcode_tag", "CB", "--umi_tag", "UB",
           "--min_cells", "2", "--cpu", "2", *extra]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)


def comps(outdir, g):
    return pd.read_csv(os.path.join(outdir, "groups", g, "site_components.tsv.gz"), sep="\t")


def check(cond, msg):
    if not cond:
        raise SystemExit(f"[sc-umi] FAIL: {msg}")
    print(f"[sc-umi] ok: {msg}")


def main():
    shutil.rmtree(OUT, ignore_errors=True)
    os.makedirs(OUT)
    genome = os.path.join(OUT, "chrSC.fa"); make_genome(genome)
    gtf = os.path.join(OUT, "chrSC.gtf"); make_gtf(gtf)
    cg = os.path.join(OUT, "cell_groups.tsv")
    paths = write_reads(os.path.join(OUT, "reads", "{s}.reads.tsv.gz"), os.path.join(OUT, "reads", "{s}.bam"), cg, genome)
    meta = pd.DataFrame({"sample_id": list(SAMPLES), "group": list(SAMPLES.values())})
    m_tab = meta.assign(read_table=[paths[s][0] for s in SAMPLES]); m_tab.to_csv(os.path.join(OUT, "samples_table.tsv"), sep="\t", index=False)
    m_bam = meta.assign(bam_file=[paths[s][1] for s in SAMPLES]); m_bam.to_csv(os.path.join(OUT, "samples_bam.tsv"), sep="\t", index=False)

    build(os.path.join(OUT, "samples_table.tsv"), cg, genome, os.path.join(OUT, "b_tab"), ["--retention", "--gtf", gtf])
    build(os.path.join(OUT, "samples_bam.tsv"), cg, genome, os.path.join(OUT, "b_bam"), ["--retention", "--gtf", gtf])
    build(os.path.join(OUT, "samples_table.tsv"), cg, genome, os.path.join(OUT, "b_noret"))
    build(os.path.join(OUT, "samples_table.tsv"), cg, genome, os.path.join(OUT, "b_annot"), ["--gtf", gtf, "--require_annotated_end"])

    for g in GROUPS:
        a = pd.read_csv(os.path.join(OUT, "b_tab", "groups", g, "intron_counts.matrix"), sep="\t", index_col=0)
        b = pd.read_csv(os.path.join(OUT, "b_bam", "groups", g, "intron_counts.matrix"), sep="\t", index_col=0)
        check(a.equals(b), f"{g}: read_table and bam_file inputs give identical counts")
        a = pd.read_csv(os.path.join(OUT, "b_tab", "groups", g, "denominators.matrix"), sep="\t", index_col=0)
        b = pd.read_csv(os.path.join(OUT, "b_bam", "groups", g, "denominators.matrix"), sep="\t", index_col=0)
        check(a.equals(b), f"{g}: read_table and bam_file inputs give identical denominators")

    D = design()
    I1, I2, I3 = "chrSC:1001-2000^GT--AG^OK", "chrSC:1001-2500^GT--AG^OK", "chrSC:3001-4000^GT--AG^OK"
    cells = pd.read_csv(os.path.join(OUT, "b_tab", "pseudobulk_cells.tsv"), sep="\t")
    check(not cells[(cells.sample_id == "B3") & (cells.cell_group == "Gli")].included.iloc[0],
          "B3/Gli (1 cell) is excluded by --min_cells")
    for tag, ret in (("b_tab", True), ("b_noret", False)):
        for g in GROUPS:
            C = comps(os.path.join(OUT, tag), g).set_index(["intron_id", "sample_id"])
            for s in SAMPLES:
                if s == "B3" and g == "Gli":
                    check((s not in C.index.get_level_values(1)), f"{tag} {g}: B3 absent")
                    continue
                n = D[(s, g)]
                r1, r2, r3 = C.loc[(I1, s)], C.loc[(I2, s)], C.loc[(I3, s)]
                ok = (r1.J == n["I1"] and r2.J == n["I2"] and r3.J == max(n["I3"], n["I1"]) and
                      r1.S_L == n["I1"] + n["I2"] and r1.S_R == n["I1"] and r2.S_R == n["I2"] and
                      r1.R_L == (n["ret"] if ret else 0) and r1.R_R == 0 and
                      r1.D == n["I1"] + n["I2"] + (n["ret"] if ret else 0))
                if not ok:
                    print(C.loc[[(I1, s), (I2, s), (I3, s)]].to_string())
                check(ok, f"{tag} {g} {s}: J, S_L, S_R, R_L, D as designed")
    fl = pd.read_csv(os.path.join(OUT, "b_annot", "groups", "Neu", "intron_flags.tsv"), sep="\t")
    check(set(fl.intron_id) == {I1, I2, I3}, "--require_annotated_end keeps I1, I2 (annotated donor), I3 and drops the decoy")

    # full DSF single-cell run (betabinom engine; fast)
    run = os.path.join(OUT, "dsf_run")
    cmd = [PY, os.path.join(ROOT, "DSF.py"), "--single_cell", "--samples", os.path.join(OUT, "samples_table.tsv"),
           "--cell_groups", cg, "--genome_fa", genome, "--gtf", gtf, "--output_dir", run, "--contrast", "A,B",
           "--barcode_tag", "CB", "--umi_tag", "UB", "--min_cells_per_pseudobulk", "2",
           "--bb_min_samples", "2",
           "--min_intron_count", "1", "--min_intron_samples", "1", "--min_offset_depth", "1", "--min_offset_samples", "1",
           "--fdr_threshold", "1", "--force_rerun", "--sc_retention"]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    R = pd.read_csv(os.path.join(run, "sc_results.all.tsv"), sep="\t")
    check(set(R.cell_group) == set(GROUPS) and {"PValue", "logFC", "A_mean_PSI", "B_mean_PSI"} <= set(R.columns),
          "DSF --single_cell writes combined per-group results")
    x = R[(R.cell_group == "Neu") & (R.intron_id == I2)].iloc[0]
    check(x.logFC > 0 and x.PValue < 0.05, f"Neu I2 (higher in A by design): logFC {x.logFC:.2f}, p {x.PValue:.2g}")
    check(set(R.intx_engine) == {"betabinom"}, "--single_cell defaults to the betabinom engine")
    # FTLD-style policy: one-sided, novel introns only, BH stratified a priori
    strata = os.path.join(OUT, "strata.tsv")
    pd.DataFrame({"chrom": ["chrSC"], "start": [1001], "end": [2500], "stratum": ["catalog"]}).to_csv(strata, sep="\t", index=False)
    run2 = os.path.join(OUT, "dsf_run_policy")
    cmd2 = [c for c in cmd if c != "--sc_retention"]
    cmd2[cmd2.index(run)] = run2
    cmd2 += ["--test_novel_only", "--bb_alternative", "greater", "--fdr_strata", strata]
    subprocess.run(cmd2, check=True, stdout=subprocess.DEVNULL)
    R2 = pd.read_csv(os.path.join(run2, "sc_results.all.tsv"), sep="\t")
    check(I1 not in set(R2.intron_id) and I3 not in set(R2.intron_id) and I2 in set(R2.intron_id),
          "--test_novel_only removes annotated introns from the tests")
    y = R2[(R2.cell_group == "Neu") & (R2.intron_id == I2)].iloc[0]
    check(y.fdr_stratum == "catalog" and abs(y.FDR - y.PValue) < 1e-12 and y.PValue < x.PValue,
          "--fdr_strata: I2 alone in its stratum (FDR = p); one-sided p below the two-sided p")
    print("[sc-umi] all checks passed")


if __name__ == "__main__":
    main()
