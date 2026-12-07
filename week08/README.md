# Week 08: Multi-sample variant effects

This workflow uses the *Porphyromonas gingivalis* strain 3A1 reference
(`GCF_900157325.1_3A1`) downloaded by [week05](../week05/README.md). It
combines three haploid samples from the same species:

| Sample | Week05 BAM | VCF input |
| --- | --- | --- |
| `ERR985462` | `../week05/results/ERR985462/ERR985462.bam` | Called in this workflow |
| `ERR985463` | `../week05/results/ERR985463/ERR985463.bam` | Reuses the single-sample call from [week07](../week07/README.md) |
| `ERR985464` | `../week05/results/ERR985464/ERR985464.bam` | Called in this workflow |

The week07 VCF stores its sample name as the BAM path, so this workflow
reheaders it to `ERR985463` before merging. The other two BAMs are called with
the same haploid `bcftools` settings. All three samples must be aligned to the
same reference.

## Run the workflows

Run these commands from the repository root. Week05 downloads and aligns each
sample; week07 calls variants for `ERR985463`; week08 merges the calls, writes
statistics, and runs consequence annotation. If a required week05 BAM is
missing, week08 invokes the corresponding week05 `all` target.

```bash
make -C week05 all RUN=ERR985462
make -C week05 all RUN=ERR985463
make -C week05 all RUN=ERR985464
make -C week07 all RUN=ERR985463
make -C week08 all
```

The week08 Makefile requires GNU Make, `samtools`, `bcftools`, `curl`, `gzip`,
and Python 3. It downloads the NCBI GFF3 and converts its gene/CDS hierarchy
for `bcftools csq`. Running the commands from a clean setup also invokes the
week05/week07 Makefiles to create missing inputs, so install their documented
prerequisites from [week05](../week05/README.md) and
[week07](../week07/README.md). Its principal outputs are:

- `week08/results/cohort.vcf.gz` and `.csi`: indexed VCF containing all three
  samples.
- `week08/results/cohort.vcf.stats.txt`: `bcftools stats` report.
- `week08/results/cohort.annotated.vcf`: per-record
  `bcftools csq --local-csq` consequences using the matching NCBI GFF3
  annotation.
- `week08/results/protein-effects.tsv`: the selected coding variants with gene,
  codons, translated amino-acid changes, `bcftools csq` output, and sample
  genotypes.
- `week08/results/selected-cds-translation.bed`: an IGV BED track with each
  codon displayed as an amino-acid feature; selected variant codons include the
  reference-to-alternate codons in the feature name.

The default `all` target runs the full week08 workflow. To run an individual
stage:

```bash
make -C week08 calls
make -C week08 merge
make -C week08 stats
make -C week08 annotate
make -C week08 igv-track
make -C week08 igv
```

`make -C week08 igv` opens the reference, `ERR985463` BAM and VCF, the NCBI
GFF3, and the translated-codon BED track in IGV. Navigate to
`NZ_FUFC01000046.1:492` to inspect the variant codon. The track is BED (0-based,
half-open), one 3-bp feature per residue, with each selected variant codon
labeled with its amino-acid change and codon substitution. The `igv` target
also requires the `igv` executable; when its BAM, VCF and indexes, reference
index, GFF3, and BED track already exist, opening them does not require
`bcftools`.

To remove week08 generated files, run `make -C week08 clean`.

## Manually checked coding variants

The Makefile selects these three SNPs from the existing `ERR985463` week07 VCF
by their positions in `SITES` and verifies that each overlaps an annotated
coding sequence. Codons below are shown in coding-strand orientation
(including reverse-complementing the genomic alleles on minus-strand genes).
Translation uses the bacterial genetic code (NCBI table 11).

| Genomic variant | Gene / product | Reference codon | Alternate codon | Amino-acid change |
| --- | --- | --- | --- | --- |
| `NZ_FUFC01000046.1:492 A>G` | `B0496_RS09500`, methyltransferase family protein | `ATA` | `ATG` | Ile146Met (`I146M`, missense) |
| `NZ_FUFC01000046.1:538 C>T` | `B0496_RS09500`, methyltransferase family protein | `CTG` | `TTG` | Leu162Leu (`L162L`, synonymous) |
| `NZ_FUFC01000046.1:955 C>T` | `B0496_RS09505`, class I SAM-dependent methyltransferase | `TCG` | `TTG` | Ser105Leu (`S105L`, missense; CDS is partial) |

The codon changes were obtained by locating each VCF position in the matching
GFF3 CDS feature, applying the strand and CDS phase, and translating the
reference and alternate codons with table 11. The variants are candidate calls,
not experimentally validated changes; an amino-acid prediction alone does not
establish a functional effect.

## Software consequence output

`bcftools csq` 1.22 was run on the week07 `ERR985463` VCF and the converted
NCBI GFF3. The full-cohort Makefile uses `--local-csq`, which predicts each
record independently; default haplotype-aware mode aborts on the long deletion
and overlapping calls at `NZ_FUFC01000049.1:21584` in `ERR985464`. Local mode
completes, and reproduces the selected variants' `BCSQ` output:

```text
NZ_FUFC01000046.1  492  A  G  BCSQ=missense|B0496_RS09500|B0496_RS09500|protein_coding|+|146I>146M|492A>G
NZ_FUFC01000046.1  538  C  T  BCSQ=synonymous|B0496_RS09500|B0496_RS09500|protein_coding|+|162L|538C>T
NZ_FUFC01000046.1  955  C  T  BCSQ=missense|B0496_RS09505|B0496_RS09505|protein_coding|+|105S>105L|955C>T
```

The 492 record means missense, gene `B0496_RS09500`, protein change
`146I>146M`, and genomic coding change `492A>G`. In the full cohort run,
`make -C week08 annotate` writes annotated VCF output to
`week08/results/cohort.annotated.vcf` and records those effects, codons, and
sample genotypes in `week08/results/protein-effects.tsv`.

## IGV

![IGV results showing the translated amino-acid track](igv-results.PNG)

The screenshot shows the reference, ERR985463 BAM and VCF, GFF annotation, and
translated-codon BED track loaded in IGV. It is at overview scale; navigate to
`NZ_FUFC01000046.1:492` in IGV to inspect the variant codon at higher zoom.
