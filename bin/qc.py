#!/usr/bin/env python3
"""Create QC CSV file based on pipeline outputs"""

import argparse
import csv
import re
import statistics
import subprocess
from collections import defaultdict
from typing import Optional, Tuple

import pandas as pd
from Bio import SeqIO, SeqRecord
from cyvcf2 import VCF, Variant

# Global REGEXES
NEXTCLADE_STOP_PATTERN = re.compile(":\\*")


def init_parser() -> argparse.ArgumentParser:
    """Parse CL inputs to be used in script

    Returns:
    --------
        argparse.ArgumentParser
    """
    parser = argparse.ArgumentParser()
    parser.add_argument("-s", "--sample", required=True, type=str, help="Sample name")
    parser.add_argument(
        "-i",
        "--irida_id",
        required=True,
        type=str,
        help="IRIDA ID to upload metadata to",
    )
    parser.add_argument(
        "-b",
        "--bam",
        required=True,
        type=str,
        help="Bam file used to call variants from",
    )
    parser.add_argument(
        "-v", "--vcf", required=True, type=str, help="Input sample passing vcf file"
    )
    parser.add_argument(
        "-c",
        "--consensus",
        required=True,
        type=str,
        help="Final sample consensus sequence file",
    )
    parser.add_argument(
        "-d",
        "--depth",
        required=True,
        type=str,
        help="Positional depth bed file from samtools depth",
    )
    parser.add_argument(
        "--min_vcf", required=False, type=str, help="Input sample minor vcf file"
    )
    parser.add_argument(
        "-m", "--metadata", required=False, type=str, help="Input run TSV metadata file"
    )
    parser.add_argument(
        "--ambiguity_warning_threshold", required=False, type=int, default=5, help=""
    )
    parser.add_argument(
        "--seq_bed",
        required=False,
        type=str,
        help="Input Sequencing primer bed file to test variants against",
    )
    parser.add_argument(
        "--pcr_bed",
        required=False,
        type=str,
        help="Input PCR bed file to test variants against",
    )
    parser.add_argument(
        "--add_nextclade_columns",
        action="store_true",
        help="Add nextclade columns to the final output only if params.skip_nextclade is not invoked",
    )
    parser.add_argument(
        "--nextclade_csv", required=False, type=str, help="Nextclade CSV file"
    )
    parser.add_argument(
        "--pangolin_csv",
        required=False,
        type=str,
        help="Pangolin CSV file to parse lineage from",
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
        raise ValueError(
            f"Missing {missing_str} column(s) needed for validation".format()
        )


def get_read_count(bam: str, chrom: Optional[str] = None) -> int:
    """Get the number of aligned reads from given bamfile and optionally the given chrom using samtools view and subprocess

    Params:
    -------
        bam (str): Path to the bam file used to call variants
        chrom (None | str): Optional name of the segment/chromosome to get the stats for

    Returns:
    --------
        integer: Number of aligned reads
    """
    cmd = ["samtools", "view", "-c", "-F0x900", bam]
    if chrom:
        cmd.append(chrom)
    read_count = subprocess.run(
        cmd, capture_output=True, check=True, text=True
    ).stdout.strip("\n")
    return int(read_count)


def parse_depth_bed(bed: str) -> defaultdict:
    """Calculate the mean and median sequencing depth for each chrom from samtools depth bed file

    Params:
    -------
        bed (str): Path to the input depth bed file from samtools depth

    Returns:
    --------
        defaultdict: Containing chrom as keys with median and mode underlying
    """
    depth = defaultdict(list)
    with open(bed) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for d in reader:
            depth[d["chrom"]].append(int(d["depth"]))

    # Empty file return nothing
    depth_stats = defaultdict(dict)
    for chrom, depth_list in depth.items():
        if depth_list == []:
            depth_stats[chrom]["mean"] = 0
            depth_stats[chrom]["median"] = 0
            continue
        # Otherwise calc
        mean_dep = round(statistics.mean(depth_list), 2)
        median_dep = round(statistics.median(depth_list), 1)
        depth_stats[chrom]["mean"] = mean_dep
        depth_stats[chrom]["median"] = median_dep
    return depth_stats


def parse_consensus(fasta: SeqRecord) -> Tuple[int, float]:
    """Parse consensus file to get the genome completeness and N count

    Params:
    -------
        fasta (SeqRecord): Single consensus sequence input

    Returns:
    --------
        integer: Number of Ns
        float: Genome completeness calculated from the number of Ns and the genome length
    """
    n_pos = [i for i, base in enumerate(fasta.seq.lower()) if base == "n"]
    count_n = len(n_pos)
    if len(fasta.seq) == 0:
        completeness = 0.0
    else:
        completeness = 1 - (count_n / len(fasta.seq))
    completeness = round(completeness, 4)
    return count_n, completeness


def _create_variantpos_dict(var: str, var_range: range) -> dict:
    """Create variant position dict for tracking variants

    Params:
    -------
        var (str): Variant string formatted as 'RefPosAlt'
        var_range (range): Genomic range the variant spans

    Returns:
    --------
        dict: with keys "variant" and "range"
    """
    return {"variant": var, "range": var_range}


def _has_frameshift_annotation(record: Variant) -> bool:
    """Return whether a vcf record contains a frameshift ANN consequence."""
    annotations = record.INFO.get("ANN")
    if not annotations:
        return False

    if isinstance(annotations, str):
        annotations = annotations.split(",")

    for annotation in annotations:
        fields = str(annotation).split("|")
        if len(fields) > 1 and "frameshift" in fields[1].lower():
            return True
    return False


def _new_variant_summary() -> dict:
    """Create an default empty per-chrom variant summary dict to populate

    Returns:
    --------
        dict: With previous summary keys
            variants (list[str]): Parsed variants formatted as 'RefPosAlt'
            variant_positions (list[dict]): Variant-range dicts
            frameshift_variants (list[str]): Potential frameshift variants
            counts (dict): Variant type counts
    """
    return {
        "variants": [],
        "variant_positions": [],
        "frameshift_variants": [],
        "counts": {
            "total_variants": 0,
            "num_snps": 0,
            "num_iupacs": 0,
            "num_deletions": 0,
            "num_deletion_sites": 0,
            "num_insertions": 0,
            "num_insertion_sites": 0,
        },
    }


def _new_minor_variant_summary() -> dict:
    """Create a default empty per-chrom minor variant summary dict"""
    return {"minor_snps": 0, "minor_indels": 0}


def parse_vcf(vcf_file: str) -> dict:
    """Parse input VCF file once to find variants and their locations for every chrom

    Params:
    -------
        vcf_file (str): Path to input vcf file (plain or bgzipped)

    Returns:
    --------
        dict[str, dict]: Per-chrom final_summaries (see _new_variant_summary) with
            counts['total_variants'] set. Chroms without variants are absent.
    """
    # Use defaultdict to automatically create new final_summaries for new ids/chroms
    final_summaries = defaultdict(_new_variant_summary)
    seen_variants = defaultdict(set)

    # Using cyvcf2 now over PyVCF for VCF parsing
    reader = VCF(vcf_file)
    for record in reader:
        alt_alleles = record.ALT or []
        if not alt_alleles or alt_alleles[0] is None:
            continue
        # Skip over N alts in vcf if they exist as well
        if str(alt_alleles[0]).upper() == "N":
            continue

        # Base information
        ref_len = len(record.REF)
        alt_len = len(alt_alleles[0])
        alt_str = str(alt_alleles[0])

        consensus_tag = record.INFO.get("ConsensusTag")
        iupac = consensus_tag == "ambiguous"
        if iupac:
            alt_str = record.INFO.get("ConsensusBase") or alt_str

        # Multiple alleles should be removed by now by all methods. Exit if not for bugfixing
        #  IUPAC do contain multiple though so that is the only exception here
        if len(alt_alleles) > 1 and not iupac:
            raise ValueError(
                f"Multiple alleles should have been resolved previously. Check intermediate VCFs at position: {record.POS}"
            )

        # Create string of variant and add to list of variants along with getting the lengths of the REF and ALT
        variant = f"{record.REF}{record.POS}{alt_str}"

        summary = final_summaries[record.CHROM]
        seen = seen_variants[record.CHROM]
        variants = summary["variants"]
        variant_positions = summary["variant_positions"]
        frameshift_variants = summary["frameshift_variants"]
        var_count_dict = summary["counts"]

        # Type of mutation leads to different spots affected and tracking
        if variant not in seen:
            seen.add(variant)
            # Deletions
            if ref_len > alt_len:
                # For dels, POS is the kept genomic position so +1 to start to get the deleted positions
                # The range works as a 9bp deletion would be length 10 in vcf record
                del_range = range(record.POS + 1, record.POS + ref_len)
                if len(del_range) % 3 != 0 and (_has_frameshift_annotation(record)):
                    frameshift_variants.append(variant)
                variants.append(variant)
                variant_positions.append(_create_variantpos_dict(variant, del_range))
                var_count_dict["num_deletions"] += len(del_range)
                var_count_dict["num_deletion_sites"] += 1

            # Insertions
            elif ref_len < alt_len:
                # Ins we need to check the ins length based on the alt the reference lengths
                ins_len = alt_len - ref_len
                if ins_len % 3 != 0 and (_has_frameshift_annotation(record)):
                    frameshift_variants.append(variant)
                variants.append(variant)
                # The insertion range is just the position of the insertion itself as
                # there are no additional reference bases involved
                variant_positions.append(
                    _create_variantpos_dict(variant, range(record.POS, record.POS + 1))
                )
                var_count_dict["num_insertions"] += ins_len
                var_count_dict["num_insertion_sites"] += 1

            # Multiple SNPs together
            #  Note: Should have been resolved previously
            elif (ref_len > 1) and (ref_len == alt_len):
                mult_snp_range = range(record.POS, record.POS + len(record.REF))
                for i, ref_base in enumerate(record.REF):
                    # Include only snps incase the variant is like ref=ATG alt=TTC where the T isn't a SNP
                    if ref_base == alt_str[i]:
                        continue
                    variant = f"{ref_base}{mult_snp_range[i]}{alt_str[i]}"
                    seen.add(variant)
                    variants.append(variant)
                    variant_positions.append(
                        _create_variantpos_dict(
                            variant, range(mult_snp_range[i], mult_snp_range[i] + 1)
                        )
                    )
                    var_count_dict["num_snps"] += 1
            else:
                variants.append(variant)
                variant_positions.append(
                    _create_variantpos_dict(variant, range(record.POS, record.POS + 1))
                )
                if iupac:
                    var_count_dict["num_iupacs"] += 1
                else:
                    var_count_dict["num_snps"] += 1

    reader.close()

    for summary in final_summaries.values():
        summary["counts"]["total_variants"] = len(summary["variants"])
    return dict(final_summaries)


def range_contains(r1: range, r2: range) -> bool:
    """Returns True if range1 partially contains range2"""
    return max(r1.start, r2.start) < min(r1.stop, r2.stop)


def check_primers(bed: str, variant_locations: list, chrom: str) -> str:
    """Parse input bed file for any variant regions that overlap

    Params:
    -------
        bed (str): Path to primer bed file
        variant_locations (list[dict]): Variant position dictionaries with variant and range keys
        chrom (str): Name of the segment the variants are from

    Returns:
    --------
        str: Primer mutations found or string "none" if there were none
    """
    if not variant_locations:
        return "none"

    primer_mutations = []
    with open(bed) as handle:
        reader = csv.reader(handle, delimiter="\t")
        for row in reader:
            # Bed file needs at least 4 rows (chrom, start, stop, name)
            if len(row) < 4:
                continue
            # Only check on the right chrom for variants
            if row[0] != chrom:
                continue

            # Set primer values, make sure start lower than stop for range
            #  Also BED files use zero-based half-open intervals so need to adjust start and stop
            start, stop, name = int(row[1]) + 1, int(row[2]) + 1, str(row[3])
            if start > stop:
                start, stop = stop, start
            primer_loc = range(start, stop)

            # Check if the location range overlaps with any variant ranges
            for var_dict in variant_locations:
                if range_contains(primer_loc, var_dict["range"]):
                    primer_mutations.append(f"{var_dict['variant']}-{name}")

    if primer_mutations:
        return ";".join(primer_mutations)
    return "none"


def parse_metadata(metadata: str, sample: str) -> pd.DataFrame:
    """Parse metadata file to find metadata for given sample

    Params:
    -------
        metadata (str): Path to metadata file
        sample  (str): Sample name to look for

    Returns:
    --------
        DataFrame: Containing columns from the wanted sample or empty df
    """
    df = pd.read_csv(metadata, sep="\t")
    validate_df_columns(df, ["sample"])
    df = df.loc[df["sample"] == sample]
    if len(df) == 1:
        return df
    elif len(df) > 1:
        raise RuntimeError(
            f"Sample {sample} exists more than once in the metadata file"
        )
    else:
        # Can return an empty df
        return df


def count_minor_variants(vcf_file: str) -> dict:
    """Count passing SNPs and indels per chrom in the minor VCF file in a single pass

    Params:
    -------
        vcf_file (str): Path to the minor VCF file.

    Returns:
    --------
        dict[str, dict]: Per-chrom {'minor_snps': int, 'minor_indels': int}.
            Chroms without passing minor variants are absent.
    """
    final_summaries = defaultdict(_new_minor_variant_summary)

    reader = VCF(vcf_file)
    for record in reader:
        if record.FILTER and "PASS" not in record.FILTER:
            continue

        alt_alleles = record.ALT or []
        if not alt_alleles or alt_alleles[0] is None:
            continue
        ref_len = len(record.REF)
        alt_len = len(alt_alleles[0])

        if ref_len == 1 and alt_len == 1:
            final_summaries[record.CHROM]["minor_snps"] += 1
        elif ref_len != alt_len:
            final_summaries[record.CHROM]["minor_indels"] += 1
    reader.close()
    return dict(final_summaries)


def get_nextclade_vals(nextclade_csv: str) -> dict:
    """Parse sample nextclade CSV file to find information on potential issue sites

    Parameters:
    -----------
        nextclade_csv (str): Path to nextclade CSV file. ';' delimited

    Returns:
    --------
        dict: Dictionary containing frameshifts, stop codons, mutated stop codons, frameshift count with chroms as keys
    """
    # Nextclade CDS Checks
    with open(nextclade_csv, mode="r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter=";")
        rows = list(reader)

    result = defaultdict(
        lambda: dict(frameshifts="", stop_codons="", mutated_stop_codons="", fs_count=0)
    )
    if rows:
        if not all(
            col in rows[0]
            for col in [
                "seqName",
                "qc.frameShifts.frameShifts",
                "qc.stopCodons.stopCodons",
                "aaSubstitutions",
                "qc.frameShifts.totalFrameShifts",
                "qc.frameShifts.totalFrameShiftsIgnored",
            ]
        ):
            raise RuntimeError("Nextclade CSV is missing required columns")
        for d in rows:
            chrom = str(d["seqName"]).split(" ")[
                1
            ]  # Same as based on our consensus headers
            frameshifts = d["qc.frameShifts.frameShifts"]
            stop_codons = d["qc.stopCodons.stopCodons"]

            aa_mutations = d["aaSubstitutions"]
            mutated_stop_codons_match = re.findall(NEXTCLADE_STOP_PATTERN, aa_mutations)
            mutated_stop_codons = "|".join(mutated_stop_codons_match)

            # Have to set these to int as dict reader is bringing the values back as strings
            # Failing samples or unmatched samples have the column but as an empty string so need the fallback 0
            #  Ints conversion after as the empty string would give ValueError
            total_fs = d["qc.frameShifts.totalFrameShifts"] or 0
            ignored_fs = d["qc.frameShifts.totalFrameShiftsIgnored"] or 0
            fs_count = int(total_fs) - int(ignored_fs)

            # Add to final result
            result[chrom]["frameshifts"] = frameshifts
            result[chrom]["stop_codons"] = stop_codons
            result[chrom]["mutated_stop_codons"] = mutated_stop_codons
            result[chrom]["fs_count"] = fs_count

    return result


def parse_pangolin_csv(pango_csv: str, sample: str) -> Tuple[str, str]:
    """Parse pangolin lineage_report CSV file to find lineage and database information

    Parameters:
    -----------
        pango_csv (str): Path to pangolin lineage_report CSV file to parse lineage and version from
        sample (str): The name of the sample to grab information for

    Returns:
    --------
        Tuple[str, str]: The lineage and assignment version
    """
    df = pd.read_csv(pango_csv)

    # Want to filter to just the sample we are creating the CSV for
    validate_df_columns(df, ["taxon", "lineage", "version"])
    df[["sample", "description"]] = df["taxon"].str.split(" ", n=1, expand=True)
    df = df.loc[df["sample"] == sample]

    if len(df) > 1:
        raise RuntimeError(
            f"Sample {sample} exists more than once in the pango lineage report file"
        )
    elif not df.empty:
        lineage = df.iloc[0]["lineage"]
        assignment_version = df.iloc[0]["version"]
        return lineage, assignment_version
    return "No Data", "No Data"


def grade_qc(
    completeness: float,
    mean_dep: float,
    median_dep: float,
    excess_ambiguity: bool,
    fs_status: bool,
    nonsense_status: bool,
    mutated_stop_status: bool,
) -> str:
    """Determine if the sample passes internal QC metrics and assign a PASS or why it failed

    Params:
    -------
        completeness (float): Final genome completeness
        mean_dep (float): Mean sequencing depth
        median_dep (float): Median sequencing depth
        excess_ambiguity (bool): True if there are >= the set number of ambiguous bases (default 5)
        fs_status (bool): True if any potential frameshift variants from VCF parsing or Nextclade are found
        nonsense_status (bool): True if any nonsensus mutations from Nextclade are found
        mutated_stop_status (bool): True if any stop codon mutations from Nextclade are found

    Returns:
    --------
        str: Final QC status
    """
    qc_status = []
    # Completeness
    if completeness < 0.9:
        # If we are failing just want to report that
        if completeness < 0.5:
            return "INCOMPLETE_GENOME"
        else:
            qc_status.append("PARTIAL_GENOME")
    # Coverage Depth
    if (mean_dep < 20) or (median_dep < 20):
        qc_status.append("LOW_SEQ_DEPTH")
    # Frameshifts
    if fs_status:
        qc_status.append("POTENTIAL_FRAMESHIFTS")
    # Nonsense
    if nonsense_status:
        qc_status.append("NONSENSE_MUTATION")
    # Stop Codon Mutations
    if mutated_stop_status:
        qc_status.append("STOP_CODON_MUTATION")
    # Excess Ambiguity
    if excess_ambiguity:
        qc_status.append("EXCESS_AMBIGUITY")

    if qc_status:
        return ";".join(qc_status)
    return "PASS"


def main() -> None:
    """Main entry to the program"""
    # Init Parser and set arguments
    parser = init_parser()
    args = parser.parse_args()

    # Checks that Chrom in them already and output a dict or overall setting
    #  Depth/Reads
    depth_dict = parse_depth_bed(args.depth)
    total_reads = get_read_count(args.bam)

    # Get nextclade values if provided
    nextclade_d = {}
    if args.nextclade_csv and not args.add_nextclade_columns:
        raise RuntimeError(
            "Nextclade CSV provided but add_nextclade_columns is not set"
        )
    elif args.nextclade_csv:
        nextclade_d = get_nextclade_vals(args.nextclade_csv)

    # Variants and minor variants are parsed once up front and summarized by chrom
    variant_summaries = parse_vcf(args.vcf)
    minor_variant_summaries = (
        count_minor_variants(args.min_vcf) if args.min_vcf else None
    )

    # Per chrom/segment information and final output setup
    final_out = []
    with open(args.consensus) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            # The chrom/segment is ALWAYS after the sample name based on how the pipeline is setup to rename consensus seqs
            #  and there are no spaces allowed in the sample name
            chrom = record.description.split(" ")[1]

            # Reads
            num_reads = get_read_count(args.bam, chrom)
            count_n, completeness = parse_consensus(record)

            # Variants, get new variant summary in case the chrom had no variants
            #  Which makes sense for like a failing segment/gene
            chrom_variants = variant_summaries.get(chrom, _new_variant_summary())
            variant_positions = chrom_variants["variant_positions"]
            var_count_dict = chrom_variants["counts"]
            variants = ";".join(chrom_variants["variants"]) or "none"
            frameshift_variants = (
                ";".join(chrom_variants["frameshift_variants"]) or "none"
            )

            # Optional primer checks, same as variants parsing multiple times for now
            pcr_primer_overlap = "NA"
            seq_primer_overlap = "NA"
            if args.seq_bed:
                seq_primer_overlap = check_primers(
                    args.seq_bed, variant_positions, chrom
                )
            if args.pcr_bed:
                pcr_primer_overlap = check_primers(
                    args.pcr_bed, variant_positions, chrom
                )

            # Grade QC
            mean_depth = depth_dict[chrom].get("mean", 0)
            median_depth = depth_dict[chrom].get("median", 0)
            excess_ambiguity = (
                var_count_dict["num_iupacs"] >= args.ambiguity_warning_threshold
            )

            # Frameshift status takes into account both VCF and Nextclade frameshift counts
            #  They both need to confirm a frameshift for it to be considered present
            fs_status = (frameshift_variants != "none") and (
                nextclade_d.get(chrom, {}).get("fs_count", 0) > 0
            )

            nonsense_status = nextclade_d.get(chrom, {}).get("nonsense", "") != ""
            mutated_stop_status = (
                nextclade_d.get(chrom, {}).get("mutated_stop_codons", "") != ""
            )

            qc_status = grade_qc(
                completeness,
                mean_depth,
                median_depth,
                excess_ambiguity,
                fs_status,
                nonsense_status,
                mutated_stop_status,
            )

            # Final Output
            #  Main columns
            sample_data = {
                "sample": args.sample,
                "reference": chrom,
                "qc_pass": qc_status,
                "num_aligned_reads": total_reads,
                "num_segment_reads": num_reads,
                "num_consensus_n": count_n,
                "genome_completeness": completeness,
                "mean_sequencing_depth": mean_depth,
                "median_sequencing_depth": median_depth,
                "total_variants": var_count_dict["total_variants"],
                "num_snps": var_count_dict["num_snps"],
                "num_iupacs": var_count_dict["num_iupacs"],
                "num_deletions": var_count_dict["num_deletions"],
                "num_deletion_sites": var_count_dict["num_deletion_sites"],
                "num_insertions": var_count_dict["num_insertions"],
                "num_insertion_sites": var_count_dict["num_insertion_sites"],
            }

            # Pangolin is important so have it further up
            if args.pangolin_csv:
                lineage, assignment_version = parse_pangolin_csv(
                    args.pangolin_csv, args.sample
                )
                sample_data["lineage"] = lineage
                sample_data["assignment_version"] = assignment_version

            # Conditionally add nextclade mutation data
            if args.add_nextclade_columns:
                sample_data["nextclade_frameshifts"] = nextclade_d.get(chrom, {}).get(
                    "frameshifts", ""
                )
                sample_data["nonsense_mutations"] = nextclade_d.get(chrom, {}).get(
                    "nonsense", ""
                )
                sample_data["mutated_stop_codons"] = nextclade_d.get(chrom, {}).get(
                    "mutated_stop_codons", ""
                )

            # Conditionally add the minor variant data
            if minor_variant_summaries is not None:
                sample_data.update(
                    minor_variant_summaries.get(chrom, _new_minor_variant_summary())
                )

            # Remaining 'busy' columns
            sample_data["variants"] = variants
            sample_data["possible_frameshift_variants"] = frameshift_variants
            sample_data["sequencing_primer_variants"] = seq_primer_overlap
            sample_data["diagnostic_primer_variants"] = pcr_primer_overlap
            sample_data["irida_id"] = args.irida_id

            final_out.append(sample_data)

    # Create and output final CSV
    df = pd.DataFrame.from_dict(final_out)
    if args.metadata:
        metadata_df = parse_metadata(args.metadata, args.sample)
        df = df.merge(metadata_df, on="sample", how="left")
    df.to_csv(f"{args.sample}.qc.csv", index=False)


if __name__ == "__main__":
    main()
