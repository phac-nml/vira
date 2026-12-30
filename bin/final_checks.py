#!/usr/bin/env python3
""""""

import argparse
from collections import defaultdict

import pandas as pd
from Bio import SeqIO


def init_parser() -> argparse.ArgumentParser:
    """Parse CL inputs to be used in script

    Returns:
    --------
        argparse.ArgumentParser
    """
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-p",
        "--platform",
        required=True,
        choices=["illumina", "nanopore"],
        help="Platform used - nanopore or illumina",
    )
    parser.add_argument(
        "-c", "--csv", required=False, type=str, help="Concatenated sample QC files"
    )
    parser.add_argument(
        "-r",
        "--reference",
        required=True,
        type=str,
        help="Reference genome to calculate genome length",
    )
    parser.add_argument(
        "-m",
        "--metadata",
        required=False,
        type=str,
        help="Metadata TSV file to add to failed samples",
    )
    parser.add_argument(
        "--version",
        required=True,
        type=str,
        help="Pipeline version to include in output",
    )
    parser.add_argument(
        "-f",
        "--filter_tracking",
        required=False,
        type=str,
        help='Filtered out sample CSV file with "sample" and "qc_pass" columns',
    )
    parser.add_argument(
        "-F",
        "--fill_str",
        required=False,
        default="NA",
        type=str,
        help='What to fill in columns with missing data. Default is "NA"',
    )
    parser.add_argument(
        "-T",
        "--threshold",
        required=False,
        default=0.10,
        type=float,
        help="Proportion genome completeness threshold to fail negative control samples by. Default: 0.10",
    )
    parser.add_argument(
        "--neg_ctrl_substrings",
        required=False,
        default="neg,ntc,blank",
        type=str,
        help='Comma separated substrings to be used to find negative control samples. Default: "neg,ntc,blank"',
    )
    return parser


def validate_df_columns(df: pd.DataFrame, needed_columns: list) -> None:
    """Check that input CSV contains the correct columns needed. Exits program if not

    Params:
    -------
        df (DataFrame): Dataframe made from the input CSV file
        needed_columns (list): List of columns to confirm exist
    """
    columns = list(df.columns)
    if any(x not in columns for x in needed_columns):
        missing_str = ", ".join([x for x in needed_columns if x not in columns])
        raise ValueError(f"Missing {missing_str} column(s) needed for validation")


def assess_control(row: pd.Series, threshold: float) -> str:
    """Assess control values to pass or fail them based on float threshold given

    Params:
    -------
        row (Series): Object containing all of the rows values
        threshold (float): Contamination threshold to check against

    Returns:
    --------
        str: 'PASS' or Warning for samples above contamination threshold

    """
    if row["genome_completeness"] >= threshold:
        return f"Warning - Above {threshold}% contamination threshold"
    return "PASS"


def main() -> None:
    """Run the program"""
    # Init Parser and set arguments
    parser = init_parser()
    args = parser.parse_args()
    neg_ctrl_substrings = args.neg_ctrl_substrings.split(",")

    # Get the length of the genome / segments for giving to failed samples
    genome_lengths = defaultdict(dict)
    with open(args.reference) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            chrom = record.id
            genome_lengths[chrom] = len(record.seq)

    # Fill these columns with 0 if they have no data
    numeric_columns = [
        "num_aligned_reads",
        "num_segment_reads",
        "genome_completeness",
        "mean_sequencing_depth",
        "median_sequencing_depth",
        "total_variants",
        "num_snps",
        "num_iupacs",
        "num_deletions",
        "num_deletion_sites",
        "num_insertions",
        "num_insertion_sites",
    ]

    # Do stuff
    if args.csv:
        df = pd.read_csv(args.csv)
        validate_df_columns(
            df,
            [
                "sample",
                "num_aligned_reads",
                "num_segment_reads",
                "genome_completeness",
                "mean_sequencing_depth",
                "median_sequencing_depth",
                "qc_pass",
            ],
        )
    else:
        df = pd.DataFrame()

    # Adding in filtered out samples and give them back their metadata if available
    if args.filter_tracking:
        filter_df = pd.read_csv(args.filter_tracking)
        validate_df_columns(filter_df, ["sample", "qc_pass"])
        if args.metadata:
            metadata_df = pd.read_csv(args.metadata, sep="\t")
            validate_df_columns(filter_df, ["sample"])
            filter_df = filter_df.merge(metadata_df, on="sample", how="left").fillna(
                args.fill_str
            )
        # Fill important numeric columns with 0 before merging and checking controls
        filter_df[numeric_columns] = 0

        # Going to have to copy / create rows for each segment
        df_ref = pd.DataFrame(
            genome_lengths.items(), columns=["reference", "num_consensus_n"]
        )
        filter_df = filter_df.merge(df_ref, how="cross")

        df = pd.concat([df, filter_df])
        df = df.reset_index(drop=True)

    # Check negative controls, can add more here
    neg_df = df[
        df["sample"].str.contains("|".join(neg_ctrl_substrings), na=False, case=False)
    ]
    if not neg_df.empty:
        # Check neg columns
        run_control_status = "PASS"
        run_control_info = ""

        # Apply checks on controls and update normal df qc_pass column
        df["neg_control_info"] = neg_df.apply(
            assess_control, threshold=args.threshold, axis=1
        )
        df.loc[df["neg_control_info"] == "PASS", "qc_pass"] = "PASS"
        df.loc[df["neg_control_info"].str.contains("Warning", na=False), "qc_pass"] = (
            "CONTROL_WARN"
        )

        # Have to adjust this later
        if any(neg_df["genome_completeness"] >= args.threshold):
            failing_samples = neg_df[neg_df["genome_completeness"] >= args.threshold][
                "sample"
            ].to_list()
            run_control_status = "WARN"
            run_control_info = f"Controls: {';'.join(failing_samples)} exceed {args.threshold}% contamination threshold"
    else:
        # Add neg control columns as not available
        run_control_status = "NO_CONTROLS"
        run_control_info = "No negative controls found in run"

    # Drop columns if we are not segmented
    if df["reference"].nunique() == 1:
        df.drop(columns=["reference", "num_segment_reads"], inplace=True)
    # Drop iupacs, we don't assign them for nanopore data
    if args.platform == "nanopore":
        df.drop(columns=["num_iupacs"])

    # Adding final columns and output
    df["run_status"] = run_control_status
    df["run_summary"] = run_control_info
    df = df.fillna(args.fill_str)
    df["pipeline_name"] = "VIRA"
    df["pipeline_version"] = args.version
    df.sort_values(by="sample", inplace=True)
    df.to_csv("overall.qc.csv", index=False)


if __name__ == "__main__":
    main()
