#!/usr/bin/env python3
"""
Synthetic test for util/sc_pseudoreplicate_stability.py (all data generated here; no real reads).

One 6 kb contig, chrST, with two alternative-acceptor pairs:
    pair A: A1 = chrST:1001-2000, A2 = chrST:1001-2500   (cell type X uses A2 far more than Y)
    pair B: B1 = chrST:3001-4000, B2 = chrST:3001-4400   (same usage in X and Y)
240 cells, 120 of type X and 120 of type Y, in one per-barcode junction table.

Checks:
  1. the split is deterministic per seed, covers every cell once, and gives near-equal pseudo-replicates;
     --shuffle keeps the side sizes and changes with the seed;
  2. X vs Y: A1 and A2 are stable (significant under >= 4 of 5 seeds), B1 and B2 are not;
  3. the same contrast with --shuffle gives no stable intron;
  4. a rerun reuses the per-seed DSF results and reproduces the stability table;
  5. the built-in mode (DSF.py --single_cell --replicates pseudo, same seeds) gives the same stability table as
     the driver, and its --shuffle_control twin gives no stable intron.
"""
import gzip
import os
import random
import shutil
import subprocess
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(HERE, "sc_stability_test_output")
PY = sys.executable
DRIVER = os.path.join(ROOT, "util", "sc_pseudoreplicate_stability.py")
sys.path.insert(0, os.path.join(ROOT, "util"))
import sc_pseudoreplicate_stability as stab  # noqa: E402

INTRONS = {"A1": (1001, 2000), "A2": (1001, 2500), "B1": (3001, 4000), "B2": (3001, 4400)}
N_CELLS = 120


def check(cond, msg):
    print(("PASS  " if cond else "FAIL  ") + msg)
    if not cond:
        sys.exit(1)


def make_genome(path):
    rng = random.Random(11)
    seq = [rng.choice("ACGT") for _ in range(6000)]
    for a, b in INTRONS.values():
        seq[a - 1:a + 1] = list("GT")
        seq[b - 2:b] = list("AG")
    with open(path, "w") as fh:
        fh.write(">chrST\n")
        s = "".join(seq)
        for i in range(0, len(s), 60):
            fh.write(s[i:i + 60] + "\n")
    import pysam
    pysam.faidx(path)


def make_inputs():
    rng = random.Random(5)
    rows, labels = [], []
    for ctype in ("X", "Y"):
        for i in range(N_CELLS):
            bc = f"{ctype}CELL{i:04d}"
            labels.append((bc, ctype))
            p_a2 = 0.6 if ctype == "X" else 0.1      # pair A: X favours A2
            for _ in range(rng.randint(6, 10)):
                rows.append(("chrST", *(INTRONS["A2"] if rng.random() < p_a2 else INTRONS["A1"]), "+", bc, 1))
            for _ in range(rng.randint(6, 10)):      # pair B: 30% B2 in both
                rows.append(("chrST", *(INTRONS["B2"] if rng.random() < 0.3 else INTRONS["B1"]), "+", bc, 1))
    jt = pd.DataFrame(rows, columns=["chrom", "start", "end", "strand", "CB", "n_umi"])
    jt = jt.groupby(["chrom", "start", "end", "strand", "CB"], as_index=False).n_umi.sum()
    jt.to_csv(os.path.join(OUT, "junctions.tsv.gz"), sep="\t", index=False, compression="gzip")
    pd.DataFrame(labels, columns=["cell_barcode", "cell_type"]).to_csv(os.path.join(OUT, "labels.tsv"), sep="\t", index=False)


def run(outdir, shuffle=False):
    cmd = [PY, DRIVER, "--cell_labels", os.path.join(OUT, "labels.tsv"), "--barcode_col", "cell_barcode",
           "--label_col", "cell_type", "--group1", "Xt=X", "--group2", "Yt=Y",
           "--source_col", "junction_table", "--source", os.path.join(OUT, "junctions.tsv.gz"),
           "--output_dir", outdir, "--jobs", "2"] + (["--shuffle"] if shuffle else []) + \
          ["--", "--genome_fa", os.path.join(OUT, "genome.fa"), "--barcode_tag", "CB",
           "--min_cells_per_pseudobulk", "10", "--cpu", "1"]
    rc = subprocess.call(cmd, stdout=open(outdir + ".log", "w"), stderr=subprocess.STDOUT)
    check(rc == 0, f"driver exits 0 ({os.path.basename(outdir)}; log {outdir}.log)")
    return pd.read_csv(os.path.join(outdir, "stability.all.tsv"), sep="\t")


def intron_id(name):
    a, b = INTRONS[name]
    return f"chrST:{a}-{b}^GT--AG^OK"


def main():
    shutil.rmtree(OUT, ignore_errors=True)
    os.makedirs(OUT)
    make_genome(os.path.join(OUT, "genome.fa"))
    make_inputs()

    # 1. the split
    cells = {"Xt": [f"XCELL{i:04d}" for i in range(N_CELLS)], "Yt": [f"YCELL{i:04d}" for i in range(N_CELLS)]}
    s1, s1b, s2 = stab.split_cells(cells, 3, 1, False), stab.split_cells(cells, 3, 1, False), stab.split_cells(cells, 3, 2, False)
    check(s1 == s1b, "split is deterministic for a seed")
    check(s1 != s2, "split changes with the seed")
    for side in cells:
        got = sorted(b for (sd, r), bcs in s1.items() if sd == side for b in bcs)
        check(got == sorted(cells[side]), f"{side}: every cell in exactly one pseudo-replicate")
        sizes = [len(bcs) for (sd, r), bcs in s1.items() if sd == side]
        check(max(sizes) - min(sizes) <= 1, f"{side}: pseudo-replicate sizes {sizes}")
    h1, h2 = stab.split_cells(cells, 3, 1, True), stab.split_cells(cells, 3, 2, True)
    check(all(sum(len(v) for (sd, r), v in h.items() if sd == side) == N_CELLS for h in (h1, h2) for side in cells),
          "--shuffle keeps the side sizes")
    mixed = {b for (sd, r), bcs in h1.items() if sd == "Xt" for b in bcs}
    check(0 < len(mixed & set(cells["Yt"])) < N_CELLS, "--shuffle mixes the sides")
    check(h1 != h2, "--shuffle permutation changes with the seed")

    # 2. real contrast
    real = run(os.path.join(OUT, "real")).set_index("intron_id")
    for n in ("A1", "A2"):
        check(intron_id(n) in real.index and bool(real.loc[intron_id(n), "stable"]),
              f"{n} stable (n_seeds_significant {real.loc[intron_id(n), 'n_seeds_significant'] if intron_id(n) in real.index else 'NA'})")
    for n in ("B1", "B2"):
        check(intron_id(n) not in real.index or not bool(real.loc[intron_id(n), "stable"]), f"{n} not stable")

    # 3. shuffled labels
    null = run(os.path.join(OUT, "shuffled"), shuffle=True)
    check(int(null["stable"].sum()) == 0, f"shuffled labels: no stable intron ({int(null['stable'].sum())})")

    # 4. rerun reuses per-seed results
    before = open(os.path.join(OUT, "real", "stability.all.tsv")).read()
    run(os.path.join(OUT, "real"))
    check(open(os.path.join(OUT, "real", "stability.all.tsv")).read() == before, "rerun reproduces the stability table")
    # 5. built-in pseudo-replicate mode: same splits (seeds 1-5), same per-seed DSF runs
    lab = pd.read_csv(os.path.join(OUT, "labels.tsv"), sep="\t")
    pd.DataFrame(dict(sample_id="spec", barcode=lab.cell_barcode, cell_group=lab.cell_type.map({"X": "Xt", "Y": "Yt"}))
                 ).to_csv(os.path.join(OUT, "builtin_cell_groups.tsv"), sep="\t", index=False)
    pd.DataFrame([dict(sample_id="spec", junction_table=os.path.join(OUT, "junctions.tsv.gz"))]).to_csv(
        os.path.join(OUT, "builtin_samples.tsv"), sep="\t", index=False)
    bdir = os.path.join(OUT, "builtin")
    cmd = [PY, os.path.join(ROOT, "DSF.py"), "--single_cell", "--replicates", "pseudo",
           "--samples", os.path.join(OUT, "builtin_samples.tsv"), "--cell_groups", os.path.join(OUT, "builtin_cell_groups.tsv"),
           "--contrast", "Xt,Yt", "--shuffle_control", "--output_dir", bdir, "--genome_fa", os.path.join(OUT, "genome.fa"),
           "--barcode_tag", "CB", "--min_cells_per_pseudobulk", "10", "--cpu", "1"]
    rc = subprocess.call(cmd, stdout=open(bdir + ".log", "w"), stderr=subprocess.STDOUT)
    check(rc == 0, f"DSF.py --single_cell --replicates pseudo exits 0 (log {bdir}.log)")
    built = pd.read_csv(os.path.join(bdir, "stability.all.tsv"), sep="\t")
    check(set(built.control) == {"none", "shuffled"} and set(built.contrast) == {"Xt_vs_Yt"},
          "built-in: contrast and control columns")
    b_real = built[built.control == "none"].drop(columns=["contrast", "control"]).reset_index(drop=True)
    drv = pd.read_csv(os.path.join(OUT, "real", "stability.all.tsv"), sep="\t")
    check(list(b_real.columns) == list(drv.columns) and b_real.equals(drv),
          "built-in stability table equals the driver's (same seeds)")
    check(int(built[built.control == "shuffled"].stable.sum()) == 0, "built-in --shuffle_control: no stable intron")
    check(os.path.exists(os.path.join(bdir, "contrasts", "Xt_vs_Yt", "seed1", "dsf", "sc_results.all.tsv")),
          "built-in: per-contrast seed layout contrasts/<A>_vs_<B>/seed<N>/dsf/")
    # 6. built-in mode with cluster-style names (underscore, leading digit) keeps delta_PSI, and --null_split runs
    for names in (("Cluster_0", "Cluster_1"), ("0", "1")):
        cgf = os.path.join(OUT, f"builtin_cell_groups.{names[0]}.tsv")
        pd.DataFrame(dict(sample_id="spec", barcode=lab.cell_barcode, cell_group=lab.cell_type.map(dict(zip("XY", names))))
                     ).to_csv(cgf, sep="\t", index=False)
        nd = os.path.join(OUT, f"builtin_{names[0]}")
        extra = ["--min_abs_delta", "0.2"] if names[0] == "0" else ["--null_split", "Cluster_0", "--min_abs_delta", "0.2"]
        for out_dir, args in ((nd, ["--contrast", ",".join(names), "--min_abs_delta", "0.2"]), (nd + "_null", extra)):
            if args is extra and names[0] == "0":
                continue
            cmd2 = cmd[:cmd.index("--cell_groups") + 1] + [cgf] + [x for x in cmd[cmd.index("--cell_groups") + 2:]
                                                                    if x not in ("--shuffle_control",)]
            cmd2 = cmd2[:cmd2.index("--contrast")] + cmd2[cmd2.index("--contrast") + 2:]
            cmd2[cmd2.index("--output_dir") + 1] = out_dir
            rc = subprocess.call(cmd2 + args, stdout=open(out_dir + ".log", "w"), stderr=subprocess.STDOUT)
            check(rc == 0, f"built-in run exits 0 ({os.path.basename(out_dir)})")
            t = pd.read_csv(os.path.join(out_dir, "stability.all.tsv"), sep="\t").set_index("intron_id")
            check(t["delta_PSI_s1"].notna().all(), f"{os.path.basename(out_dir)}: delta_PSI present")
            if out_dir == nd:
                check(all(bool(t.loc[intron_id(n), "stable"]) for n in ("A1", "A2")),
                      f"{names}: A1, A2 stable with --min_abs_delta 0.2")
                check(abs(t.loc[intron_id("A2"), "delta_PSI_s1"] - real.loc[intron_id("A2"), "delta_PSI_s1"]) < 1e-12,
                      f"{names}: delta_PSI sign = group1 - group2, as the driver")
            else:
                check(set(t.contrast) == {"Cluster_0.h1_vs_Cluster_0.h2"} and int(t.stable.sum()) == 0,
                      "--null_split Cluster_0: halves tested, no stable intron")
    # 7. the driver with cluster-style side names keeps delta_PSI (sides run as sideA / sideB)
    cl = pd.read_csv(os.path.join(OUT, "labels.tsv"), sep="\t")
    cl["cell_type"] = cl.cell_type.map({"X": "0", "Y": "1"})
    cl.to_csv(os.path.join(OUT, "labels_num.tsv"), sep="\t", index=False)
    dcmd = [PY, DRIVER, "--cell_labels", os.path.join(OUT, "labels_num.tsv"), "--barcode_col", "cell_barcode",
            "--label_col", "cell_type", "--group1", "Cluster_0=0", "--group2", "1=1", "--min_abs_dpsi", "0.2",
            "--source_col", "junction_table", "--source", os.path.join(OUT, "junctions.tsv.gz"),
            "--output_dir", os.path.join(OUT, "driver_names"), "--jobs", "2",
            "--", "--genome_fa", os.path.join(OUT, "genome.fa"), "--barcode_tag", "CB",
            "--min_cells_per_pseudobulk", "10", "--cpu", "1"]
    rc = subprocess.call(dcmd, stdout=open(os.path.join(OUT, "driver_names.log"), "w"), stderr=subprocess.STDOUT)
    check(rc == 0, "driver with names Cluster_0 / 1 exits 0")
    t = pd.read_csv(os.path.join(OUT, "driver_names", "stability.all.tsv"), sep="\t").set_index("intron_id")
    check(t["delta_PSI_s1"].notna().all(), "driver, names Cluster_0 / 1: delta_PSI present")
    check(all(bool(t.loc[intron_id(n), "stable"]) for n in ("A1", "A2")),
          "driver, names Cluster_0 / 1: A1, A2 stable with --min_abs_dpsi 0.2")
    print("ALL SC STABILITY TESTS PASSED")


if __name__ == "__main__":
    main()
