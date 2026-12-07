# Week 07: Variant calling

This workflow uses the reference and coordinate-sorted BAM produced in
[week05](../week05):

- Reference: `../week05/genome.fasta`
- Sample: `ERR985463`
- BAM: `../week05/results/ERR985463/ERR985463.bam`

## Run the workflow

From the repository root, GNU Make, `samtools`, and `bcftools` are required.
`igv` is additionally required for visualization; `bwa` is needed only if
week05 must create the alignment.

```bash
make -C week05 all RUN=ERR985463
make -C week07 all
make -C week07 stats
make -C week07 igv
```

`make all` checks that the BAM contains at least `MIN_COVERAGE` nominal input
coverage (default `10x`), calls haploid variants, indexes the compressed VCF,
creates a `bcftools stats` report, and writes SAMtools coverage/depth reports.
The files are written to `results/ERR985463/`. Override the threshold with,
for example, `make -C week07 all MIN_COVERAGE=10`.

The main outputs are:

- `results/ERR985463/ERR985463.vcf.gz` and `.csi`: compressed, indexed VCF
- `results/ERR985463/ERR985463.vcf.stats.txt`: variant statistics
- `results/ERR985463/ERR985463.coverage.txt` and
  `results/ERR985463/ERR985463.depth-summary.txt`: alignment coverage reports

`make -C week07 igv` opens the reference, BAM, and VCF together in IGV.

## Coverage

The BAM contains 23,432,800 primary-read bases and the reference is 2,343,280
bases, giving exactly `10.000x` nominal input coverage. The observed mean
aligned depth is `9.874x` (`samtools depth -aa`); 708 reference bases
(`0.0302%`) have no aligned coverage. The Makefile checks the nominal read-base
coverage, not a 10x mapped-depth threshold. The small difference is expected
from unmapped reads and uneven placement and should not be reported as 10x
observed depth.

## Variant results

`bcftools stats` reports 31 unfiltered variant records:

| Type | Count |
| --- | ---: |
| SNPs | 26 |
| Insertions | 5 |
| Deletions | 0 |
| Transitions | 18 |
| Transversions | 8 |

The SNP transition/transversion ratio is `2.25`. The caller is set to haploid
ploidy, appropriate for this bacterial sample. These are candidate calls, not
validated biological variants.

### Alignment support and interpretation

Several calls have good read evidence. For example, `NZ_FUFC01000046.1:492
A>G` has 16 reads, 7 reference and 9 alternate bases, mapping quality 60, and
alternate support on both read orientations. `NZ_FUFC01000005.1:380 G>A` is
similarly supported (22 reads; 10 reference and 12 alternate bases; mapping
quality 60). These look like plausible true variants, but should not be
considered confirmed without independent validation.

Other calls are weak or suspicious. `NZ_FUFC01000027.1:8 A>T` is supported by
only one read, so it is more likely an error or an unresolved call.
`NZ_FUFC01000003.1:8869 A>G` has low mapping quality (6) and many reads with
mapping quality zero, making a mapping artifact plausible. Indels in repeats
also need caution; for example, the insertion at
`NZ_FUFC01000007.1:4170` is in an AT-rich repeat. The alignment evidence helps
rank calls but does not prove which allele is biologically real.

The VCF stores read depth, allele depth, and strand-specific allele depth
(`FORMAT/DP`, `FORMAT/AD`, `FORMAT/ADF`, and `FORMAT/ADR`) to support this
review in IGV.

## IGV screenshot

In IGV, navigate to `NZ_FUFC01000046.1:492` to inspect the call and supporting
alignments.

![IGV variant screenshot](igv-variant.png)

The IGV image is saved as `igv-variant.png` in this directory.
