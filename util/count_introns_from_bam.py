#!/usr/bin/env python3

import sys, os, re
import gzip
import pysam
from collections import defaultdict
import logging
import argparse
import multiprocessing

from depth_windows import compute_depth_columns
from site_depth import STRAND_MODES, write_strand_partitioned_bams

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s : %(levelname)s : %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger(__name__)


MIN_MAPPING_QUALITY = 60
DEFAULT_SITE_DEPTH_WINDOW_RADIUS = 10

OK_SPLICES = (
    "GT--AG",
    "GC--AG",
    "AT--AC",  # forward strand
    "CT--AC",
    "CT--GC",
    "GT--AT",  # reverse strand
)

FORWARD_SPLICES = {"GT--AG", "GC--AG", "AT--AC"}
REVERSE_SPLICES = {"CT--AC", "CT--GC", "GT--AT"}


def main():

    parser = argparse.ArgumentParser(
        description="annotate introns",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "--genome_fa",
        type=str,
        required=True,
        help="reference genome fasta file",
    )

    parser.add_argument("--bam", type=str, required=True, help="bam file")

    parser.add_argument(
        "--target_introns",
        type=str,
        default=None,
        help=(
            "Optional intron list or count matrix. When provided, report every "
            "target intron with its count and splice-site depth offset, even if "
            "the junction count is zero in this BAM."
        ),
    )

    parser.add_argument(
        "--site_depth_window_radius",
        type=int,
        default=DEFAULT_SITE_DEPTH_WINDOW_RADIUS,
        help="Bases in each exon-adjacent window to include for depth denominators",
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
        "--min_mapping_quality",
        type=int,
        default=MIN_MAPPING_QUALITY,
        help="Minimum read mapping quality",
    )

    parser.add_argument(
        "--site_depth_strand_mode",
        choices=STRAND_MODES,
        default="unstranded",
        help=(
            "Strand mode for site-depth offsets. F/R are single-end modes; "
            "FR/RF are paired-end modes describing read1/read2 orientations "
            "relative to the transcript."
        ),
    )

    parser.add_argument(
        "--cpu",
        type=int,
        default=1,
        help="Worker processes for junction counting (contigs are counted in parallel)",
    )

    parser.add_argument(
        "--counts_only",
        action="store_true",
        help=(
            "Report only intron, splice_pair, splice_flag and count (no depth columns). "
            "Used for the discovery pass, whose depth columns are not needed."
        ),
    )

    parser.add_argument(
        "--intron_counts",
        type=str,
        default=None,
        help=(
            "Take junction counts from an existing .introns file for this BAM (for example "
            "the discovery-pass output, made with the same --min_mapping_quality) instead of "
            "re-reading junctions from the BAM. The BAM is still used for depth columns."
        ),
    )

    parser.add_argument(
        "--strand_bam_prefix",
        type=str,
        default=None,
        help=(
            "Optional prefix for transcript_plus/transcript_minus BAM outputs. "
            "Only used when --site_depth_strand_mode is not unstranded."
        ),
    )

    args = parser.parse_args()

    genome_fasta_filename = args.genome_fa
    bam_file = args.bam

    if not os.path.exists(genome_fasta_filename):
        exit(f"Error, genome fasta file not found: {genome_fasta_filename}")
    if not os.path.exists(bam_file):
        exit(f"Error, bam file not found: {bam_file}")

    fasta_reader = pysam.FastaFile(genome_fasta_filename)

    intron_counter = defaultdict(lambda: defaultdict(int))

    if args.intron_counts:
        load_intron_counts(args.intron_counts, intron_counter)
    else:
        evaluate_introns_from_bam_file(
            bam_file,
            intron_counter,
            min_mapping_quality=args.min_mapping_quality,
            cpu=args.cpu,
        )

    target_introns = load_target_introns(args.target_introns) if args.target_introns else set()
    if target_introns:
        logger.info(f"Loaded {len(target_introns)} target introns")

    report_introns_by_chrom = defaultdict(set)
    for chrom, chrom_icounter in intron_counter.items():
        report_introns_by_chrom[chrom].update(chrom_icounter.keys())
    for intron in target_introns:
        chrom, _, _ = parse_intron_coord(intron)
        report_introns_by_chrom[chrom].add(intron)

    ######
    logger.info("reporting intron annotations")

    intron_annotations = {}
    intron_sites_by_chrom = defaultdict(dict)

    for chrom, chrom_introns in report_introns_by_chrom.items():

        if "_" in chrom:  # only main chromosomes
            continue

        chrom_seq = fasta_reader.fetch(chrom)

        for intron in sorted(chrom_introns):

            _, lend, rend = parse_intron_coord(intron)

            left_dinuc = chrom_seq[lend - 1 : lend + 1]
            right_dinuc = chrom_seq[rend - 1 - 1 : rend]

            splice_tok = f"{left_dinuc}--{right_dinuc}"

            splice_flag = "OK" if splice_tok in OK_SPLICES else "NON"
            strand = infer_splice_strand(splice_tok)
            intron_annotations[intron] = {
                "splice_pair": splice_tok,
                "splice_flag": splice_flag,
                "strand": strand,
            }
            intron_sites_by_chrom[chrom][intron] = [
                (lend, strand),
                (rend, strand),
            ]

    if args.counts_only:
        print("\t".join(["intron", "splice_pair", "splice_flag", "count"]))
        for chrom, chrom_introns in report_introns_by_chrom.items():
            if "_" in chrom:
                continue
            for intron in sorted(chrom_introns):
                annotation = intron_annotations[intron]
                print(
                    f"{intron}\t{annotation['splice_pair']}\t{annotation['splice_flag']}\t"
                    f"{intron_counter[chrom][intron]}"
                )
        return

    intron_to_strand = {
        intron: annotation["strand"]
        for intron, annotation in intron_annotations.items()
    }
    depth_columns = compute_depth_columns(
        bam_file,
        intron_to_strand,
        radius=args.site_depth_window_radius,
        min_mapping_quality=args.min_mapping_quality,
        strand_mode=args.site_depth_strand_mode,
        retained_inner_offset=args.retained_depth_inner_offset,
        retained_window_radius=args.retained_depth_window_radius,
    )

    left_splice_totals = defaultdict(int)
    right_splice_totals = defaultdict(int)
    for chrom, chrom_introns in report_introns_by_chrom.items():
        if "_" in chrom:
            continue
        for intron in chrom_introns:
            annotation = intron_annotations.get(intron)
            if not annotation or annotation["splice_flag"] != "OK":
                continue
            _, lend, rend = parse_intron_coord(intron)
            count = intron_counter[chrom][intron]
            left_splice_totals[(chrom, lend)] += count
            right_splice_totals[(chrom, rend)] += count

    if args.strand_bam_prefix and args.site_depth_strand_mode != "unstranded":
        write_strand_partitioned_bams(
            bam_file,
            args.strand_bam_prefix,
            args.site_depth_strand_mode,
            min_mapping_quality=args.min_mapping_quality,
        )

    # print header
    print(
        "\t".join(
            [
                "intron",
                "splice_pair",
                "splice_flag",
                "count",
                "left_adjacent_depth",
                "right_adjacent_depth",
                "max_adjacent_depth",
                "left_splice_depth",
                "right_splice_depth",
                "left_retained_depth",
                "right_retained_depth",
                "left_splice_plus_retained_depth",
                "right_splice_plus_retained_depth",
                "max_splice_plus_retained_depth",
                "splice_plus_retained_depth_source",
                "site_depth_offset",
            ]
        )
    )

    for chrom, chrom_introns in report_introns_by_chrom.items():

        if "_" in chrom:  # only main chromosomes
            continue

        for intron in sorted(chrom_introns):

            count = intron_counter[chrom][intron]
            annotation = intron_annotations[intron]
            _, lend, rend = parse_intron_coord(intron)
            depth_values = depth_columns.get(intron, {})
            left_adjacent_depth = int(depth_values.get("left_adjacent_depth", 0))
            right_adjacent_depth = int(depth_values.get("right_adjacent_depth", 0))
            max_adjacent_depth = int(depth_values.get("max_adjacent_depth", 0))
            left_retained_depth = int(depth_values.get("left_retained_depth", 0))
            right_retained_depth = int(depth_values.get("right_retained_depth", 0))

            if annotation["splice_flag"] == "OK":
                left_splice_depth = int(left_splice_totals[(chrom, lend)])
                right_splice_depth = int(right_splice_totals[(chrom, rend)])
            else:
                left_splice_depth = 0
                right_splice_depth = 0

            left_splice_plus_retained_depth = left_splice_depth + left_retained_depth
            right_splice_plus_retained_depth = right_splice_depth + right_retained_depth
            max_splice_plus_retained_depth = max(
                left_splice_plus_retained_depth,
                right_splice_plus_retained_depth,
            )
            if left_splice_plus_retained_depth > right_splice_plus_retained_depth:
                source = "left"
            elif right_splice_plus_retained_depth > left_splice_plus_retained_depth:
                source = "right"
            else:
                source = "tied"

            print(
                "\t".join(
                    [
                        intron,
                        annotation["splice_pair"],
                        annotation["splice_flag"],
                        str(count),
                        str(left_adjacent_depth),
                        str(right_adjacent_depth),
                        str(max_adjacent_depth),
                        str(left_splice_depth),
                        str(right_splice_depth),
                        str(left_retained_depth),
                        str(right_retained_depth),
                        str(left_splice_plus_retained_depth),
                        str(right_splice_plus_retained_depth),
                        str(max_splice_plus_retained_depth),
                        source,
                        str(max_adjacent_depth),
                    ]
                )
            )


def parse_intron_coord(intron):
    """
    Parse either raw intron coordinates or annotated intron IDs.
    """
    intron = intron.split("^", 1)[0]
    chromval, coords_val = intron.split(":")
    lend, rend = coords_val.split("-")
    return chromval, int(lend), int(rend)


def infer_splice_strand(splice_pair):
    if splice_pair in FORWARD_SPLICES:
        return "+"
    if splice_pair in REVERSE_SPLICES:
        return "-"
    return "?"


def _open_text(path):
    """Open a plain or gzipped (.gz) text file for reading."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def load_target_introns(target_introns_file):
    """
    Load target introns from a one-column list or a matrix whose first column is
    intron IDs.
    """
    target_introns = set()
    with _open_text(target_introns_file) as fh:
        header = fh.readline()
        if not header:
            return target_introns

        first_field = header.rstrip("\n").split("\t", 1)[0]
        if first_field and first_field not in {"intron", "intron_id"} and ":" in first_field:
            target_introns.add(first_field.split("^", 1)[0])

        for line in fh:
            if not line.strip():
                continue
            intron = line.rstrip("\n").split("\t", 1)[0]
            if intron in {"intron", "intron_id"}:
                continue
            target_introns.add(intron.split("^", 1)[0])

    return target_introns


def load_intron_counts(intron_file, intron_counter):
    """
    Load junction counts (intron and count columns) from an existing .introns file.
    """
    logger.info(f"-loading junction counts from {intron_file}")
    with _open_text(intron_file) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        intron_idx = header.index("intron")
        count_idx = header.index("count")
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= max(intron_idx, count_idx):
                continue
            intron = fields[intron_idx].split("^", 1)[0]
            chrom = intron.split(":", 1)[0]
            intron_counter[chrom][intron] += int(fields[count_idx])


# CIGAR operations that consume the reference: M, D, =, X. N (3) is the intron.
_REF_ADVANCE_OPS = frozenset((0, 2, 7, 8))
_BAM_CREF_SKIP = 3
_SKIP_FLAGS = 0x4 | 0x100  # unmapped, secondary


def _count_junctions(bam_filename, min_mapping_quality, chrom=None):
    """
    Return {(chrom, start0, end): count} for split reads in one contig (or the whole BAM).
    """
    junction_counts = defaultdict(int)
    ref_advance = _REF_ADVANCE_OPS
    with pysam.AlignmentFile(bam_filename, "rb") as bam_reader:
        references = bam_reader.references
        reads = bam_reader.fetch(chrom) if chrom is not None else bam_reader.fetch()
        for read in reads:
            if read.flag & _SKIP_FLAGS or read.mapping_quality < min_mapping_quality:
                continue
            cigar = read.cigartuples
            if cigar is None:
                continue
            pos = read.reference_start
            tid = read.reference_id
            for op, length in cigar:
                if op in ref_advance:
                    pos += length
                elif op == _BAM_CREF_SKIP:
                    junction_counts[(tid, pos, pos + length)] += 1
                    pos += length
    return {(references[tid], start0, end): n for (tid, start0, end), n in junction_counts.items()}


def _count_junctions_star(args):
    return _count_junctions(*args)


def evaluate_introns_from_bam_file(
    bam_filename, intron_counter, min_mapping_quality=MIN_MAPPING_QUALITY, cpu=1
):
    """
    Count split-read junctions (CIGAR N operations) per intron.

    Same reads and intron coordinates as pysam's find_introns() on each read
    (unmapped and secondary alignments and reads below min_mapping_quality are
    skipped), but walks the CIGAR directly and keys on integer tuples, formatting
    intron IDs once per distinct intron rather than once per read. With cpu > 1,
    contigs are counted in parallel worker processes.
    """

    logger.info("-searching bam file")

    if cpu > 1:
        with pysam.AlignmentFile(bam_filename, "rb") as bam_reader:
            header_order = [stat.contig for stat in bam_reader.get_index_statistics() if stat.mapped > 0]
            lengths = {contig: bam_reader.get_reference_length(contig) for contig in header_order}
        # Largest contigs first for load balance; merge back in BAM header order so
        # the output is identical to the single-process run.
        tasks = [
            (bam_filename, min_mapping_quality, contig)
            for contig in sorted(header_order, key=lambda contig: -lengths[contig])
        ]
        ctx = multiprocessing.get_context("fork")
        with ctx.Pool(min(cpu, max(1, len(tasks)))) as pool:
            by_contig = dict(zip((task[2] for task in tasks), pool.map(_count_junctions_star, tasks, chunksize=1)))
        results = [by_contig[contig] for contig in header_order]
    else:
        results = [_count_junctions(bam_filename, min_mapping_quality)]

    for junction_counts in results:
        for (chrom, start0, end), count in junction_counts.items():
            intron_counter[chrom][f"{chrom}:{start0 + 1}-{end}"] += count

    return


if __name__ == "__main__":
    main()
