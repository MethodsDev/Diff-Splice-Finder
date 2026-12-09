#!/usr/bin/env python3

import sys, os, re
import csv
from collections import defaultdict
import argparse
import logging
import gzip


logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s : %(levelname)s : %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger(__name__)

BASE_INTRON_COLUMNS = {
    "intron",
    "splice_pair",
    "splice_flag",
    "count",
}

DEPTH_MATRIX_COLUMNS = {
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
    "site_depth_offset",
}


def main():

    parser = argparse.ArgumentParser(
        description="build sample-vs-intron count matrix from *.introns files",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "--output_matrix",
        type=str,
        required=True,
        help="output intron count matrix",
    )

    parser.add_argument(
        "--output_offset_matrix",
        type=str,
        default=None,
        help=(
            "output site-depth offset matrix. By default, writes next to "
            "--output_matrix when input intron files include site_depth_offset."
        ),
    )

    parser.add_argument(
        "--intron_files",
        type=str,
        nargs="+",
        required=True,
        help="space-delimited list of ${sample_name}.*.introns files to build into matrices (need at least 2)",
    )

    args = parser.parse_args()

    output_matrix = args.output_matrix
    output_offset_matrix = args.output_offset_matrix
    intron_files = args.intron_files

    if len(intron_files) < 2:
        print(
            "Error, need at least 2 introns files specified to build the matrices",
            file=sys.stderr,
        )

    # Per sample: intron_token -> count, and per depth column: intron_token -> max value.
    # Only observed (intron, sample) entries are stored; absent entries are written as 0.
    sample_counts = {}
    sample_offsets = {}
    sample_depths = {}
    intron_ids = set()
    saw_offsets = False
    saw_depth_columns = set()
    seen_samples = set()

    for intron_file in intron_files:
        sample_name = os.path.basename(intron_file)
        sample_name = sample_name.split(".")[0]

        logger.info("Parsing {}".format(intron_file))

        # Handle both plain and gzipped files
        if intron_file.endswith('.gz'):
            fh = gzip.open(intron_file, "rt")
        else:
            fh = open(intron_file, "rt")

        with fh:
            header_line = fh.readline()
            if not header_line.strip():
                continue
            header = header_line.rstrip("\n").split("\t")
            counts = sample_counts.setdefault(sample_name, {})
            offsets = sample_offsets.setdefault(sample_name, {})
            depths = sample_depths.setdefault(sample_name, {})
            col_idx = {name: idx for idx, name in enumerate(header)}
            intron_idx = col_idx["intron"]
            pair_idx = col_idx["splice_pair"]
            flag_idx = col_idx["splice_flag"]
            count_idx = col_idx["count"]
            offset_idx = col_idx.get("site_depth_offset")
            depth_cols = [
                (col, col_idx[col]) for col in sorted(DEPTH_MATRIX_COLUMNS) if col in col_idx
            ]
            for col, _ in depth_cols:
                depths.setdefault(col, {})

            saw_row = sample_name in seen_samples
            for line in fh:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < len(header):
                    fields += [""] * (len(header) - len(fields))

                intron_token = "^".join(
                    (fields[intron_idx], fields[pair_idx], fields[flag_idx])
                )
                intron_ids.add(intron_token)
                saw_row = True
                count = int(fields[count_idx])
                if count:  # zeros are not stored; absent entries are written as 0
                    counts[intron_token] = counts.get(intron_token, 0) + count

                if offset_idx is not None:
                    value = fields[offset_idx].strip()
                    if value:
                        saw_offsets = True
                        numeric_value = int(float(value))
                        if numeric_value > offsets.get(intron_token, 0):
                            offsets[intron_token] = numeric_value

                for col, idx in depth_cols:
                    value = fields[idx].strip()
                    if not value:
                        continue
                    try:
                        numeric_value = int(float(value))
                    except ValueError:
                        continue
                    saw_depth_columns.add(col)
                    col_values = depths[col]
                    if numeric_value > col_values.get(intron_token, 0):
                        col_values[intron_token] = numeric_value

            if saw_row:
                seen_samples.add(sample_name)
            else:
                # A sample with no intron rows gets no matrix column (as before).
                del sample_counts[sample_name], sample_offsets[sample_name], sample_depths[sample_name]

    sample_names = list(sample_counts.keys())
    sorted_intron_ids = sorted(intron_ids)

    def write_matrix(path, per_sample_values):
        columns = [per_sample_values[sample_name] for sample_name in sample_names]
        with open(path, "wt") as ofh:
            ofh.write("\t" + "\t".join(sample_names) + "\n")
            ofh.writelines(
                intron_id
                + "\t"
                + "\t".join([str(values.get(intron_id, 0)) for values in columns])
                + "\n"
                for intron_id in sorted_intron_ids
            )

    logger.info("-writing output intron count matrix {}".format(output_matrix))
    write_matrix(output_matrix, sample_counts)

    if saw_offsets:
        if not output_offset_matrix:
            if output_matrix.endswith(".matrix"):
                output_offset_matrix = output_matrix[:-7] + ".offsets.matrix"
            else:
                output_offset_matrix = output_matrix + ".offsets.tsv"

        logger.info("-writing output site-depth offset matrix {}".format(output_offset_matrix))
        missing_offsets = sum(
            1
            for sample_name in sample_names
            for intron_id in sorted_intron_ids
            if sample_offsets[sample_name].get(intron_id, 0) == 0
            and sample_counts[sample_name].get(intron_id, 0) == 0
        )
        write_matrix(output_offset_matrix, sample_offsets)

        if missing_offsets:
            logger.warning(
                f"{missing_offsets} intron-sample combinations have zero site-depth offsets. "
                "For complete offsets, generate per-sample intron files with "
                "count_introns_from_bam.py --target_introns using a shared target intron list."
            )
    elif output_offset_matrix:
        logger.warning(
            "--output_offset_matrix was provided, but no input rows contained site_depth_offset; "
            "offset matrix was not written."
        )

    if saw_depth_columns:
        if output_matrix.endswith(".matrix"):
            depth_prefix = output_matrix[:-7]
        else:
            depth_prefix = output_matrix

        for col in sorted(saw_depth_columns):
            # site_depth_offset is already written through the historical offsets
            # matrix path above; still write the explicit column-named matrix so
            # mode selection can use uniform names.
            depth_matrix = f"{depth_prefix}.{col}.matrix"
            logger.info("-writing depth matrix {} for column {}".format(depth_matrix, col))
            write_matrix(
                depth_matrix,
                {name: sample_depths[name].get(col, {}) for name in sample_names},
            )

    return


if __name__ == "__main__":
    main()
