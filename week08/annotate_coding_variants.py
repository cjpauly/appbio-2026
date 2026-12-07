#!/usr/bin/env python3

import argparse
import gzip
import re
from urllib.parse import unquote


GENETIC_CODE = dict(
    zip(
        "TTT TTC TTA TTG TCT TCC TCA TCG TAT TAC TAA TAG TGT TGC TGA TGG "
        "CTT CTC CTA CTG CCT CCC CCA CCG CAT CAC CAA CAG CGT CGC CGA CGG "
        "ATT ATC ATA ATG ACT ACC ACA ACG AAT AAC AAA AAG AGT AGC AGA AGG "
        "GTT GTC GTA GTG GCT GCC GCA GCG GAT GAC GAA GAG GGT GGC GGA GGG".split(),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    )
)
AA_NAMES = {
    "A": "Ala",
    "C": "Cys",
    "D": "Asp",
    "E": "Glu",
    "F": "Phe",
    "G": "Gly",
    "H": "His",
    "I": "Ile",
    "K": "Lys",
    "L": "Leu",
    "M": "Met",
    "N": "Asn",
    "P": "Pro",
    "Q": "Gln",
    "R": "Arg",
    "S": "Ser",
    "T": "Thr",
    "V": "Val",
    "W": "Trp",
    "Y": "Tyr",
    "*": "Stop",
}
COMPLEMENT = str.maketrans("ACGT", "TGCA")
DEFAULT_SITES = (
    "NZ_FUFC01000046.1:492,"
    "NZ_FUFC01000046.1:538,"
    "NZ_FUFC01000046.1:955"
)


def parse_attributes(text):
    attributes = {}
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            attributes[key] = unquote(value)
    return attributes


def read_fasta(path):
    sequences = {}
    name = None
    with open(path, encoding="utf-8") as fasta:
        for line in fasta:
            if line.startswith(">"):
                name = line[1:].split()[0]
                sequences[name] = []
            elif name is not None:
                sequences[name].append(line.strip().upper())
    return {name: "".join(parts) for name, parts in sequences.items()}


def read_cds(path):
    genes = {}
    cds = {}
    with open(path, encoding="utf-8") as gff:
        for line in gff:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue
            attributes = parse_attributes(fields[8])
            tag = attributes.get("locus_tag")
            if not tag:
                continue
            if fields[2] == "gene":
                genes[tag] = attributes
            elif fields[2] == "CDS":
                cds.setdefault(tag, []).append((fields, attributes))
    return genes, cds


def open_vcf(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def parse_sites(text):
    sites = {}
    for item in text.split(","):
        chrom, pos = item.rsplit(":", 1)
        sites[(chrom, int(pos))] = None
    return sites


def translate_variant(chrom, pos, ref, alt, sequences, genes, cds_by_gene):
    hits = []
    for tag, parts in cds_by_gene.items():
        if tag not in genes:
            continue
        matching = [
            (fields, attributes)
            for fields, attributes in parts
            if fields[0] == chrom and int(fields[3]) <= pos <= int(fields[4])
        ]
        if not matching:
            continue
        strands = {fields[6] for fields, _ in parts}
        contigs = {fields[0] for fields, _ in parts}
        if len(strands) != 1 or len(contigs) != 1:
            raise ValueError(f"Inconsistent CDS records for {tag}")
        strand = next(iter(strands))
        ordered = sorted(
            parts,
            key=lambda part: int(part[0][3]),
            reverse=strand == "-",
        )
        coding_sequence = []
        offset = 0
        variant_offset = None
        for fields, _ in ordered:
            start, end = int(fields[3]), int(fields[4])
            genomic = sequences[fields[0]][start - 1 : end]
            coding = genomic if strand == "+" else genomic.translate(COMPLEMENT)[::-1]
            if fields[7] != "0":
                raise ValueError(
                    f"Nonzero CDS phase for selected coding variant in {tag}"
                )
            if start <= pos <= end:
                variant_offset = offset + (
                    pos - start if strand == "+" else end - pos
                )
            coding_sequence.append(coding)
            offset += len(coding)

        if variant_offset is None:
            continue
        sequence = "".join(coding_sequence)
        codon_start = variant_offset - variant_offset % 3
        ref_codon = sequence[codon_start : codon_start + 3]
        if len(ref_codon) != 3:
            raise ValueError(f"Incomplete codon at {chrom}:{pos}")
        coding_ref = ref if strand == "+" else ref.translate(COMPLEMENT)
        coding_alt = alt if strand == "+" else alt.translate(COMPLEMENT)
        if ref_codon[variant_offset % 3] != coding_ref:
            raise ValueError(f"VCF REF does not match CDS at {chrom}:{pos}")
        alt_codon = (
            ref_codon[: variant_offset % 3]
            + coding_alt
            + ref_codon[variant_offset % 3 + 1 :]
        )
        ref_aa = GENETIC_CODE[ref_codon]
        alt_aa = GENETIC_CODE[alt_codon]
        aa_position = codon_start // 3 + 1
        aa_change = (
            f"{AA_NAMES[ref_aa]}{aa_position}{AA_NAMES[alt_aa]} "
            f"({ref_aa}{aa_position}{alt_aa})"
        )
        product = next(
            (attributes.get("product") for _, attributes in matching if attributes.get("product")),
            ".",
        )
        hits.append((tag, product, strand, ref_codon, alt_codon, aa_change))
    if len(hits) != 1:
        raise ValueError(f"Expected one CDS at {chrom}:{pos}, found {len(hits)}")
    return hits[0]


def write_translation_track(path, sequences, cds_by_gene, variants):
    variants_by_gene = {}
    for gene, ref_codon, alt_codon, aa_change in variants:
        match = re.search(r"\([A-Z*](\d+)", aa_change)
        if not match:
            raise ValueError(f"Could not determine amino-acid position from {aa_change}")
        aa_position = int(match.group(1))
        variants_by_gene.setdefault(gene, {})[aa_position] = (ref_codon, alt_codon, aa_change)

    with open(path, "w", encoding="utf-8", newline="\n") as output:
        output.write(
            'track name="Translated amino acids (NCBI table 11)" '
            'description="Per-codon translation; variant codons show ref>alt"\n'
        )
        for gene, variant_codons in variants_by_gene.items():
            parts = cds_by_gene[gene]
            if len(parts) != 1:
                raise ValueError(f"Expected one CDS segment for IGV track gene {gene}")
            fields, _ = parts[0]
            chrom, strand = fields[0], fields[6]
            start, end = int(fields[3]), int(fields[4])
            if fields[7] != "0":
                raise ValueError(f"Nonzero CDS phase for IGV track gene {gene}")
            genomic = sequences[chrom][start - 1 : end]
            coding = genomic if strand == "+" else genomic.translate(COMPLEMENT)[::-1]

            for codon_start in range(0, len(coding) - 2, 3):
                codon = coding[codon_start : codon_start + 3]
                aa_position = codon_start // 3 + 1
                amino_acid = GENETIC_CODE[codon]
                name = f"{AA_NAMES[amino_acid]}{aa_position}"
                variant = variant_codons.get(aa_position)
                if variant:
                    ref_codon, alt_codon, aa_change = variant
                    name = f"{aa_change.split()[0]} {ref_codon}>{alt_codon}"
                if strand == "+":
                    bed_start = start - 1 + codon_start
                    bed_end = bed_start + 3
                else:
                    bed_start = end - codon_start - 3
                    bed_end = end - codon_start
                output.write(
                    f"{chrom}\t{bed_start}\t{bed_end}\t{name}\t0\t{strand}\n"
                )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--gff", required=True)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--sites", default=DEFAULT_SITES)
    parser.add_argument("--output")
    parser.add_argument("--bed-output")
    args = parser.parse_args()
    if not args.output and not args.bed_output:
        parser.error("at least one of --output or --bed-output is required")

    sites = parse_sites(args.sites)
    sequences = read_fasta(args.fasta)
    genes, cds = read_cds(args.gff)
    rows = {}
    samples = []

    with open_vcf(args.vcf) as vcf:
        for line in vcf:
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
                continue
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            key = (fields[0], int(fields[1]))
            if key not in sites:
                continue
            chrom, pos = key
            ref, alt = fields[3], fields[4]
            if len(ref) != 1 or len(alt) != 1:
                raise ValueError(f"Expected a SNP at {chrom}:{pos}")
            gene, product, strand, ref_codon, alt_codon, aa_change = translate_variant(
                chrom, pos, ref, alt, sequences, genes, cds
            )
            bcsq = next(
                (item[5:] for item in fields[7].split(";") if item.startswith("BCSQ=")),
                ".",
            )
            format_fields = fields[8].split(":")
            gt_index = format_fields.index("GT") if "GT" in format_fields else None
            genotypes = []
            for sample, sample_data in zip(samples, fields[9:]):
                values = sample_data.split(":")
                genotype = values[gt_index] if gt_index is not None else "."
                genotypes.append(f"{sample}={genotype}")
            rows[key] = (
                chrom,
                pos,
                ref,
                alt,
                gene,
                product,
                strand,
                ref_codon,
                alt_codon,
                aa_change,
                bcsq,
                ",".join(genotypes),
            )

    missing = set(sites) - set(rows)
    if missing:
        raise ValueError(f"Selected variants missing from VCF: {sorted(missing)}")
    if args.output:
        with open(args.output, "w", encoding="utf-8", newline="\n") as output:
            output.write(
                "CHROM\tPOS\tREF\tALT\tGENE\tPRODUCT\tSTRAND\tREF_CODON\t"
                "ALT_CODON\tAMINO_ACID_CHANGE\tBCSQ\tGENOTYPES\n"
            )
            for key in sites:
                output.write("\t".join(map(str, rows[key])) + "\n")
    if args.bed_output:
        variants = [
            (
                rows[key][4],
                rows[key][7],
                rows[key][8],
                rows[key][9],
            )
            for key in sites
        ]
        write_translation_track(args.bed_output, sequences, cds, variants)


if __name__ == "__main__":
    main()
