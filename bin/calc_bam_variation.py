#!/usr/bin/env python3

import argparse
import math
import re
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
import pysam

# Global REGEXES
INSERTION_PATTERN = re.compile(r"\d+")

# Ambiguous base codes
AMBIGUOUS_BASE_CODES = {
    "R": ["A", "G"],
    "Y": ["C", "T"],
    "S": ["G", "C"],
    "W": ["A", "T"],
    "K": ["G", "T"],
    "M": ["A", "C"],
    "B": ["C", "G", "T"],
    "D": ["A", "G", "T"],
    "H": ["A", "C", "T"],
    "V": ["A", "C", "G"],
    "N": ["A", "C", "G", "T"],
}


# Bounds for int and float args
def bounded_int(min_val: int | None, max_val: int | None):
    def validator(arg: str) -> int:
        try:
            val = int(arg)
        except ValueError:
            raise argparse.ArgumentTypeError(f"'{arg}' is not a valid integer.")
        if min_val is not None and val < min_val:
            raise argparse.ArgumentTypeError(f"Value must be at least {min_val}.")
        if max_val is not None and val > max_val:
            raise argparse.ArgumentTypeError(f"Value must be at most {max_val}.")
        return val

    return validator


def bounded_float(min_val: float | None, max_val: float | None):
    def validator(arg: str) -> float:
        try:
            val = float(arg)
        except ValueError:
            raise argparse.ArgumentTypeError(f"'{arg}' is not a valid float.")
        if not math.isfinite(val):
            raise argparse.ArgumentTypeError(f"'{arg}' is not a finite float.")
        if min_val is not None and val < min_val:
            raise argparse.ArgumentTypeError(f"Value must be at least {min_val}.")
        if max_val is not None and val > max_val:
            raise argparse.ArgumentTypeError(f"Value must be at most {max_val}.")
        return val

    return validator


def init_parser() -> argparse.ArgumentParser:
    """
    Purpose
    -------
    Parse CL inputs to be used in script

    Returns
    argparse.ArgumentParser
    """
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-b",
        "--bam",
        required=True,
        help="Path to input BAM file. Make sure that the BAI file is also on the same path",
    )
    parser.add_argument(
        "-r", "--reference", required=True, help="Input reference fasta file"
    )
    parser.add_argument(
        "--sample",
        required=False,
        help="Input sample name to be used in output file creation",
    )
    parser.add_argument(
        "--min_base_qual",
        required=False,
        type=bounded_int(0, None),
        default=20,
        help="Minimum base quality to use read for position",
    )
    parser.add_argument(
        "--min_map_qual",
        required=False,
        type=bounded_int(0, 60),
        default=30,
        help="Minimum mapping quality to use read for position",
    )
    parser.add_argument(
        "--min_read_count",
        required=False,
        type=bounded_int(1, None),
        default=10,
        help="Minimum number of reads to report position",
    )
    parser.add_argument(
        "--min_report_percent",
        required=False,
        type=bounded_float(1, 100),
        default=15,
        help="Minimum percentage of non-reference bases to report out",
    )
    parser.add_argument(
        "--variant_call_threshold",
        required=False,
        type=bounded_float(1, 100),
        default=75,
        help="Minimum percentage for a variant to called",
    )
    parser.add_argument(
        "--indel_call_threshold",
        required=False,
        type=bounded_float(1, 100),
        default=60,
        help="Minimum percentage for an indel variant to called",
    )

    return parser


def create_ref_dict(ref_fasta: str) -> dict:
    """
    Purpose
    -------
    Process reference fasta file with pysam to create a dictionary of indexes with their bases
        It is 0-based and keyed first by segment (Chrom) name so segmented genomes
        represent all segments

    Parameters
    ----------
    ref_fasta : str
        Path to input reference fasta file

    Returns
    -------
    dict{ chrom: str sequence }
    """
    ref_dict = {}
    ref_fasta = pysam.FastaFile(ref_fasta)
    for chrom in ref_fasta.references:
        ref_dict[chrom] = ref_fasta.fetch(chrom).upper()

    ref_fasta.close()
    return ref_dict


def ensure_all_bases_dict_from_counter(counter: Counter) -> dict:
    """Write a summary"""
    d = {base: counter.get(base, 0) for base in ["A", "T", "G", "C", "*", "ins", "N"]}
    d["del"] = d.pop("*")
    return d


def calculate_non_ref_percent(pileup_dict: dict, ref_base: str) -> float:
    """
    Purpose
    -------
    Calculate the non-reference base percentage for the given position

    Parameters
    ----------
    pileup_dict: dict
        Contains read counts for the current position
    ref_base: str
        Reference base

    Returns
    -------
    Non-reference percentage as float
    """
    total = pileup_dict["total_reads"]
    non_ref_percent = 0

    if ref_base not in AMBIGUOUS_BASE_CODES.keys():
        ref_base_count = pileup_dict[ref_base]
        if total == 0:
            non_ref_percent = 0
        elif ref_base_count == 0:
            non_ref_percent = 100
        else:
            non_ref_percent = round((100 - ((ref_base_count / total) * 100)), 2)
    # Ns always non_ref_percent at 0 as they are considered unknown bases
    elif ref_base != "N":
        # For ambiguous bases, consider all possible bases to calculate
        possible_bases = AMBIGUOUS_BASE_CODES[ref_base]
        ref_base_count = sum(pileup_dict.get(base, 0) for base in possible_bases)
        if total == 0:
            non_ref_percent = 0
        elif ref_base_count == 0:
            non_ref_percent = 100
        else:
            non_ref_percent = round((100 - ((ref_base_count / total) * 100)), 2)

    return non_ref_percent


def calc_base_percent(pileup_dict: dict, base: str) -> float:
    """
    Purpose
    -------
    Calculate the base percentage for the position

    Parameters
    ----------
    pileup_dict: dict
        Contains read counts for the current position
    base: str
        Dict key of the base to use for percent calculation

    Returns
    -------
    Given base percentage as float
    """
    return round(((pileup_dict[base] / pileup_dict["total_reads"]) * 100), 2)


def determine_type(
    pileup_dict: dict,
    most_common_base: str,
    variant_call_threshold: float,
    indel_call_threshold: float,
) -> str:
    """
    Purpose
    -------
    Determine if the location is a mutation, mixed site, or reference base

    Parameters
    ----------
    pileup_dict: dict
        Contains read counts for the current position
    most_common_base: str
        The most common base found at pileup location
    variant_call_threshold: float
        Threshold at which a variant is called. Default: 75
    indel_call_threshold: float
        Threshold at which an indel variant is called. Default: 60

    Returns
    -------
    String location status
    """
    # Report Indels slightly differently
    if most_common_base not in ["A", "T", "C", "G"]:
        if "+" in most_common_base:
            most_common_base = "ins"
        if calc_base_percent(pileup_dict, most_common_base) >= indel_call_threshold:
            if most_common_base == "del":
                return "Deletion"
            else:
                return "Insertion"
        else:
            return "Mixed"

    # SNPs
    if (100 - variant_call_threshold) >= pileup_dict["percentage_nonref"]:
        return "Ref"
    elif calc_base_percent(pileup_dict, most_common_base) >= variant_call_threshold:
        return f"{most_common_base} SNP"
    else:
        return "Mixed"


def parse_variation_from_bam(
    bamfile: str,
    ref_dict: dict,
    base_q: int,
    map_q: int,
    min_read_count: int,
    min_report_percent: float,
    variant_call_threshold: float,
    indel_call_threshold: float,
) -> list:
    """
    Purpose
    -------
    Parse BAM file using AlignmentFile.pileup() to find positions where non-ref base count is above
        the min_report_percent percent and min_read_count

    Parameters
    ----------
    bamfile : str
        Path to input BAM file
    ref_dict: dict
        Contains: {chrom: str} for the reference genome(s)
    base_q: int
        Minimum base quality to use read. Default: 10
    map_q: int
        Minimum mapping quality to use read. Default: 30
    min_read_count: int
        Minimum reads required to report position. Default: 20
    min_report_percent: float
        Minimum non-reference base percentage to report out. Default: 15
    variant_call_threshold: float
        Threshold at which a variant is called. Default: 70
    indel_call_threshold: float
        Threshold at which an indel variant is called. Default: 60

    Returns
    -------
    list of dictionaries containing positional variation information if variation is above min_report_percent
    """
    bamfile = pysam.AlignmentFile(bamfile, "rb")
    variation_info = []

    # Iterate over every reference (Chrom) in the BAM file so all segments (or genes) are included
    for chrom in bamfile.references:
        # If someone gives the wrong reference and BAM combination
        if chrom not in ref_dict:
            print(
                f"Warning: Reference ID '{chrom}' not found in reference FASTA supplied. Skipping"
            )
            continue

        # Then check that length is consistent
        chrom_ref_dict = ref_dict[chrom]
        if len(chrom_ref_dict) != bamfile.get_reference_length(chrom):
            print(
                f"Warning: Length mismatch for reference ID '{chrom}'. "
                f"BAM length: {bamfile.get_reference_length(chrom)}, "
                f"Tracking dictionary length: {len(chrom_ref_dict)}. "
                "Skipping."
            )
            continue

        # Based on pysam docs for iterating over each base and Piranha's variation analysis
        #  Also add max_depth to avoid excessive memory usage
        for pileupcolumn in bamfile.pileup(
            chrom, min_base_quality=base_q, min_mapping_quality=map_q, max_depth=10000
        ):
            # Set vars to make access more concise and easier
            zero_idx_pos = pileupcolumn.reference_pos
            ref_base = (
                chrom_ref_dict[zero_idx_pos]
                if zero_idx_pos < len(chrom_ref_dict)
                else "N"
            )

            #  Stops 0 read locations from making it in
            if pileupcolumn.n == 0:
                continue

            # For each read in the specific position, count total base found
            data_list = [
                base
                for base in pileupcolumn.get_query_sequences(add_indels=True)
                if base.upper() != "N"
            ]
            case_insensitive_pos_counter = Counter(map(str.upper, data_list))

            if not case_insensitive_pos_counter:
                continue

            # Reset num_reads to only the informative reads saved in our counter
            num_reads = sum(case_insensitive_pos_counter.values())
            if num_reads < min_read_count:
                continue

            # Positions before deletions have "-" in them with the deletion length along with the next positions
            #  containing *s for the deletions. We are going to summarize deletions basd on the *s so need
            #  to skip the spots before while tracking the base in the current position
            #  Ex. ['a-1n', 'a-1n', 'A-1N', 'A-1N']
            if any([x for x in data_list if "-" in x]):
                case_insensitive_pos_counter = Counter(
                    {
                        k: c
                        for k, c in case_insensitive_pos_counter.items()
                        if "-" not in k
                    }
                )
                base_list = [x[0].upper() for x in data_list if "-" in x]
                case_insensitive_pos_counter = case_insensitive_pos_counter + Counter(
                    base_list
                )

            # Reset per-position so a previous position's insertion summary can't leak forward
            ins_summary_str = "NA"

            # Analyze insertions differently
            # Insertions are hard as they can be quite variable and we want a summary for them
            #  Ex. ['A+6AAAAAG', 'A+6AAAAAG', 'a+5aaagg', 'a+6aaaaag']
            if any([x for x in data_list if "+" in x]):
                ins_list = [x for x in data_list if "+" in x]
                case_insensitive_pos_counter["ins"] = len(ins_list)

                # Track specific length insertions to summarize
                ins_len_counts = Counter(
                    f"{m.group(0)}bp"
                    for x in ins_list
                    if (m := INSERTION_PATTERN.search(x))
                )
                ins_summary_str = ", ".join(
                    f"{length}: {count}"
                    for length, count in ins_len_counts.most_common()
                )

            # Can skip spots where we have the reference base as the most common and it isn't above the minimum report percent
            most_common_base, read_count = case_insensitive_pos_counter.most_common(1)[
                0
            ]
            if (most_common_base == ref_base) and (
                read_count / num_reads * 100 > 100 - min_report_percent
            ):
                continue
            # Ns as most common mean lots of missing data so skip
            elif most_common_base == "N":
                continue

            # Add missing bases to the counter, change * to del, and make dict
            pileup_dict = ensure_all_bases_dict_from_counter(
                case_insensitive_pos_counter
            )

            # Add values to dictionary
            pileup_dict["position"] = zero_idx_pos + 1
            pileup_dict["chrom"] = pileupcolumn.reference_name
            pileup_dict["total_reads"] = num_reads
            pileup_dict["percentage_nonref"] = calculate_non_ref_percent(
                pileup_dict, ref_base
            )
            pileup_dict["ref_base"] = ref_base

            # Type of mutation
            if most_common_base == "*":
                most_common_base = "del"
            pileup_dict["variant_type"] = determine_type(
                pileup_dict,
                most_common_base,
                variant_call_threshold,
                indel_call_threshold,
            )

            # If INS < 100 - variant_call_threshold we don't want to add insertion summary data
            #  As then the underlying insertion is not significant enough to summarize
            if calc_base_percent(pileup_dict, "ins") < (100 - variant_call_threshold):
                ins_summary_str = "NA"
            pileup_dict["distribution"] = ins_summary_str

            # Add to report
            variation_info.append(pileup_dict)

    bamfile.close()
    return variation_info


def main() -> None:
    """
    Main entry point into script
    """
    ## Init Parser and Set Arguments ##
    parser = init_parser()
    args = parser.parse_args()

    # Validate BAM file existence and format
    path_bam = Path(args.bam)
    if not path_bam.is_file():
        print(f"Error: {args.bam} does not exist")
        sys.exit(1)
    if not path_bam.suffix == ".bam":
        print(f"Error: {args.bam} is not a .BAM file")
        sys.exit(1)
    if not path_bam.with_name(f"{path_bam.name}.bai").is_file():
        print(
            f"Error: {args.bam}.bai index file is missing. Index with samtools index and rerun"
        )
        sys.exit(1)

    # Determine sample name based on user input or BAM file name
    if args.sample:
        sample_name = args.sample
    else:
        sample_name = path_bam.name.split(".")[0]
    # IF the file is small its either empty or malformed so skip to prevent errors
    #  The downstream steps handle this as the output is optional
    if path_bam.stat().st_size < 200:
        print(f"{args.bam} is too small a file. Skipping")
        sys.exit(0)

    ref_dict = create_ref_dict(args.reference)
    var_info = parse_variation_from_bam(
        path_bam,
        ref_dict,
        args.min_base_qual,
        args.min_map_qual,
        args.min_read_count,
        args.min_report_percent,
        args.variant_call_threshold,
        args.indel_call_threshold,
    )

    # Exit if no variation information was found to match small or malformatted BAMs
    if var_info == []:
        sys.exit(0)
    df = pd.DataFrame.from_dict(var_info)
    # Reorder cols the lazy way
    df = df[
        [
            "chrom",
            "position",
            "A",
            "C",
            "T",
            "G",
            "del",
            "ins",
            "total_reads",
            "percentage_nonref",
            "ref_base",
            "variant_type",
            "distribution",
        ]
    ]
    df.to_csv(f"{sample_name}_variation.csv", index=False)


if __name__ == "__main__":
    main()
