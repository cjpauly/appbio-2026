#!/usr/bin/env python3

import sys
from collections import defaultdict
from urllib.parse import quote


def parse_attributes(text):
    attributes = {}
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            attributes[key] = value
    return attributes


def main():
    if len(sys.argv) != 3:
        raise SystemExit("Usage: gff_to_csq.py input.gff output.gff")

    input_path, output_path = sys.argv[1:]
    genes = {}
    gene_order = []
    cds_by_gene = defaultdict(list)

    with open(input_path, encoding="utf-8") as source:
        for line in source:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue
            attributes = parse_attributes(fields[8])
            if fields[2] == "gene" and attributes.get("gene_biotype") == "protein_coding":
                tag = attributes.get("locus_tag")
                if tag:
                    genes[tag] = (fields, attributes)
                    gene_order.append(tag)
            elif fields[2] == "CDS":
                tag = attributes.get("locus_tag")
                if tag:
                    cds_by_gene[tag].append(fields)

    with open(output_path, "w", encoding="utf-8", newline="\n") as output:
        output.write("##gff-version 3\n")
        for tag in gene_order:
            cds_features = cds_by_gene.get(tag)
            if not cds_features:
                continue
            gene, attributes = genes[tag]
            name = quote(attributes.get("Name", tag), safe="._-:")
            identifier = quote(tag, safe="._-:")
            start = min(int(feature[3]) for feature in cds_features)
            end = max(int(feature[4]) for feature in cds_features)
            strand = gene[6]
            gene_id = "gene:" + identifier
            transcript_id = "transcript:" + identifier

            output.write(
                "\t".join(
                    (
                        gene[0],
                        "RefSeq",
                        "gene",
                        str(start),
                        str(end),
                        ".",
                        strand,
                        ".",
                        f"ID={gene_id};Name={name};biotype=protein_coding;gene_id={identifier}",
                    )
                )
                + "\n"
            )
            output.write(
                "\t".join(
                    (
                        gene[0],
                        "RefSeq",
                        "transcript",
                        str(start),
                        str(end),
                        ".",
                        strand,
                        ".",
                        f"ID={transcript_id};Parent={gene_id};Name={name};biotype=protein_coding;transcript_id={identifier}",
                    )
                )
                + "\n"
            )
            for feature in cds_features:
                if feature[0] != gene[0] or feature[6] != strand:
                    raise ValueError(f"Inconsistent CDS records for locus_tag {tag}")
                output.write(
                    "\t".join(
                        (
                            feature[0],
                            "RefSeq",
                            "CDS",
                            feature[3],
                            feature[4],
                            ".",
                            strand,
                            feature[7],
                            f"Parent={transcript_id};Name={name}",
                        )
                    )
                    + "\n"
                )

    if not any(cds_by_gene.get(tag) for tag in gene_order):
        raise ValueError("No protein-coding CDS features found in the input GFF")


if __name__ == "__main__":
    main()
