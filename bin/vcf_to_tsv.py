#!/usr/bin/env python3
"""
Simple script to parse snpeff annotated VCF file to create a tsv file
    Based off of ncov-tools convert_recurrent_snpeff_data.py script
"""

import argparse

from cyvcf2 import VCF, Variant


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
    parser.add_argument("-s", "--sample", required=True, type=str, help="Sample name")
    parser.add_argument(
        "-v", "--vcf", required=True, type=str, help="Path to annotated VCF file"
    )
    parser.add_argument(
        "-o",
        "--outfile",
        required=False,
        type=str,
        help='Name of outfile. Default is "SAMPLE.vcf.tsv"',
    )
    parser.add_argument(
        "--annotated",
        required=False,
        default=False,
        action="store_true",
        help="Specify if the vcf is annotated or not",
    )
    return parser


def _format_qual(qual):
    """Format QUAL to remove any trailing 0s or give string 'None' if nothing"""
    if qual is not None and float(qual).is_integer():
        return str(int(qual))
    return str(qual)


def process_variants_details(
    var: Variant, annotated: bool, variants_analyzed=[]
) -> dict:
    """
    Purpose
    -------
        Process variant and create dictionary for entry.
        Remove duplicated variants

    Parameters
    ----------
        var (cyvcf2.Variant): Variant record from cyvcf2
        annotated (bool): True if the data was annotated with SnpEff
        variants_analyzed (list): Keep track of the variants analyzed to not repeat the same ones

    Returns
    -------
        dict of parsed variant
    """
    # Check if seen before - if not add it to list and continue on
    # Only first alt allele, shouldn't have more than one with the process currently
    #  cyvcf2 gives an empty ALT list for '.'
    alt = str(var.ALT[0]) if var.ALT else "None"
    variant_str = f"{var.CHROM}:{var.REF}{var.POS}{alt}"
    if variant_str in variants_analyzed:
        return {}
    variants_analyzed.append(variant_str)

    # Nanopore (Clair3) stores DP/AF per sample in FORMAT, Illumina stores DP/VAF in INFO,
    depth = var.format("DP")[0][0] if "DP" in var.FORMAT else None
    if depth is None:
        depth = var.INFO.get("DP", None)

    af = var.format("AF")[0][0] if "AF" in var.FORMAT else None
    if af is None:
        af = var.INFO.get("VAF", None)

    depth = int(depth) if depth is not None else ""
    vaf = round(float(af), 4) if af is not None else ""

    # Non-annotated we just need the info in TSV format
    if not annotated:
        out = {
            "Chrom": str(var.CHROM),
            "Pos": int(var.POS),
            "Ref": str(var.REF),
            "Alt": alt,
            "Qual": _format_qual(var.QUAL),
            "Depth": depth,
            "Alt Allele Fraction": vaf,
        }
        return out

    # VCF ANN is formatted as a raw string with ","s so if exists have to split on "," and then on "|"
    var_ann = var.INFO.get("ANN")
    if not var_ann:
        out = {
            "Chrom": str(var.CHROM),
            "Pos": int(var.POS),
            "Variant": "",
            "Consequence": "",
            "Ref": str(var.REF),
            "Alt": alt,
            "Qual": _format_qual(var.QUAL),
            "Depth": depth,
            "Alt Allele Fraction": vaf,
        }
        return out
    ann_list = var_ann.split(",")[0].split("|")

    # Create output detail dict based on VCFannotation format position
    #  https://pcingola.github.io/SnpEff/adds/VCFannotationformat_v1.0.pdf
    impact = ann_list[2]
    gene = ann_list[3]
    prot = ann_list[10]
    pro_var = f"{gene}"
    if prot:
        pro_var = f"{gene} {prot}"
    consequence = ann_list[1]
    out = {
        "Chrom": str(var.CHROM),
        "Pos": int(var.POS),
        "Variant": pro_var,
        "Consequence": consequence,
        "Ref": str(var.REF),
        "Alt": alt,
        "Qual": _format_qual(var.QUAL),
        "Depth": depth,
        "Alt Allele Fraction": vaf,
    }
    return out


def write_outfile(outfile: str, variants: list) -> None:
    """
    Purpose
    -------
        Write output variants to given file

    Parameters
    ----------
        outfile (str): Name of the outfile to write to
        variants (list): List of variants to write to the output file
    """
    columns = variants[0].keys()
    header = "\t".join(columns)
    with open(outfile, "w") as f:
        f.write(header)
        f.write("\n")
        for var_dict in variants:
            f.write("\t".join([str(var_dict[col]) for col in columns]))
            f.write("\n")


def main() -> None:
    """Main process"""
    # Init Parser and set arguments
    parser = init_parser()
    args = parser.parse_args()

    # Load in VCF and parse
    vcf_reader = VCF(args.vcf)
    variants = []
    for var in vcf_reader:
        var_dict = process_variants_details(var, args.annotated)
        if var_dict != {}:
            variants.append(var_dict)
    vcf_reader.close()

    # Write outfile
    outfile = f"{args.sample}.vcf.tsv"
    if args.outfile:
        outfile = args.outfile

    if variants != []:
        write_outfile(outfile, variants)


if __name__ == "__main__":
    main()
