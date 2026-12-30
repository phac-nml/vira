#!/usr/bin/env python3
"""Output the sample name matching the input barcode in the metadata, or the original ID if not found"""

import argparse
import csv
import re
from typing import Optional

BARCODE_REGEX = re.compile(r"barcode(\d+)")


def init_parser() -> argparse.ArgumentParser:
    """
    Purpose
    -------
    Parse CL inputs to be used in script

    Returns
    -------
    argparse.ArgumentParser
    """
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-m",
        "--metadata",
        required=True,
        type=str,
        help='TSV metadata file containing the "barcode" and "sample" columns to be used to rename',
    )
    parser.add_argument(
        "-b",
        "--barcode",
        required=True,
        type=str,
        help='Input sample ID containing the barcode number. Ex. "barcode05"',
    )
    return parser


def match_sample_barcode(barcode: str, metadata: str) -> Optional[str]:
    """
    Purpose
    -------
    Match the barcode given to the correct sample in the input metadata file

    Parameters
    ----------
    barcode: str
        The detected barcode from the input sample name
    metadata: str
        Path to metadata file
    Returns
    -------
    Str sample name if match found
        Otherwise None
    """
    with open(metadata) as tsv:
        tsv_reader = csv.DictReader(tsv, delimiter="\t")
        for row in tsv_reader:
            # If the barcode is only 1 char its between 1-9 so add a 0 infront to match nanopore format
            if len(row["barcode"]) == 1:
                row["barcode"] = f"0{row['barcode']}"
            # Return only exact match (should be 1 or weird input, maybe need a validation)
            if barcode == row["barcode"]:
                return row["sample"]
    return None


def main() -> None:
    """Run the program"""
    # Init Parser and set arguments
    parser = init_parser()
    args = parser.parse_args()

    # Default to the input ID so barcodes missing from the metadata (ex. demux bleed-through)
    #  still continue through the pipeline under their barcode name
    sample = args.barcode
    barcode_match = re.search(BARCODE_REGEX, args.barcode)
    if barcode_match:
        sample = match_sample_barcode(barcode_match.group(1), args.metadata) or sample

    print(sample)


if __name__ == "__main__":
    main()
