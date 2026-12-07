# Week 10: *S. agalactiae* ChIP-seq peak calling

## Project and organism switch

This workflow uses [BioProject PRJNA663857](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA663857), the CovR ChIP-seq study in Group B *Streptococcus* described in [GEO series GSE158046](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158046). The selected libraries are six single-end ChIP-seq samples from strain BM110, grown in THY medium with 50 mM HEPES:

| Group | Libraries | Replicates |
| --- | --- | ---: |
| Background | Non-tagged CovR, no aTc (input) | 2 |
| Control | FLAG-CovR IP, 0 ng/ml aTc | 2 |
| Condition | FLAG-CovR IP, 50 ng/ml aTc | 2 |

The background inputs are the matched no-tag/no-aTc libraries. MACS3 uses both
as pooled controls for each IP sample. The study reports two independent
replicates per sample and describes aTc induction of FLAG-CovR in BM110.

**Organism switch:** weeks 05-09 use *Porphyromonas gingivalis* 3A1, but the
ATAC-seq project previously listed in this directory was *S. agalactiae* and
did not provide the required replicated background/condition design. This
workflow therefore switches week 10 to the replicated *S. agalactiae*
ChIP-seq project above. It uses the matching BM110 reference assembly
[GCF_900155855.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_900155855.1/)
(2,170,276 bp); week05-09 BAMs are not reused because they are from a different
organism and assay.

## Reproduce

Run from the course `bioinfo` Pixi environment. MACS3 is required; add it to
that environment if it is not already installed:

```bash
cd /path/to/bioinfo
pixi add macs3
pixi shell
cd /path/to/appbio-2026/week10
make all THREADS=4
```

`make all` downloads the BM110 reference, retrieves the six SRA runs listed in
[`design.csv`](design.csv), converts their single-end reads to FASTQ, aligns
them with Bowtie2, sorts and indexes each BAM, writes per-sample bedGraph
coverage tracks, and calls peaks with MACS3. The IP samples are called against
both matched background BAMs. Input libraries are also called without a
control as a background-noise check; those peaks are not interpreted as
CovR-binding calls.

Useful targets and variables:

```bash
make validate-design  # Check unique rows, metadata, groups, and replicate IDs
make batch            # Download, align, index, and write coverage tracks
make peaks            # Call peaks for all six samples
make igv              # Open BAMs, coverage tracks, and narrowPeak tracks
make clean            # Remove generated results; retain the reference FASTA
```

Override `DESIGN`, `OUT`, `REF`, `REF_URL`, `THREADS`, `GENOME_SIZE`, or
`EXTSIZE` on the Make command line. The default MACS3 settings follow the GEO
processing description: `--nomodel`, 300 bp fragment extension, duplicate cap
40, and `p < 0.01`. `EXTSIZE=300` is an explicit reproducible setting; the
original study estimated fragment size separately.

Outputs are written under `results/`: one sorted BAM and BAI, one bedGraph
coverage track, and one narrowPeak file per run. MACS3 calls for background
libraries are diagnostic; control and condition IP peak files are the sets to
compare within replicate groups.

## Results and replicate comparison

Peak counts (number of rows in each narrowPeak file):

| Sample group | Run | Replicate | Peaks |
| --- | --- | ---: | ---: |
| Background | `SRR12651271` | 1 | 550 |
| Background | `SRR12651272` | 2 | 341 |
| Control | `SRR12651273` | 1 | 260 |
| Control | `SRR12651274` | 2 | 245 |
| Condition | `SRR12651275` | 1 | 320 |
| Condition | `SRR12651276` | 2 | 415 |

`bedtools intersect` was used to count each peak that overlaps at least one
peak in the other replicate. The remaining calls are replicate-specific:

| Group | Replicate 1 overlapping / total | Replicate 1 only | Replicate 2 overlapping / total | Replicate 2 only |
| --- | ---: | ---: | ---: | ---: |
| Background (diagnostic) | 249 / 550 | 301 | 264 / 341 | 77 |
| Control | 168 / 260 | 92 | 221 / 245 | 24 |
| Condition | 300 / 320 | 20 | 282 / 415 | 133 |

The condition replicates agree at the strong peak `NZ_LT714196.1:12,799-13,380`:
replicate 1 called bases 12,843-13,380 and replicate 2 called 12,799-13,355.
One condition call that does not overlap a replicate 2 call is
`NZ_LT714196.1:3,710-4,211` from replicate 1. These examples show both the
strong shared signal and a replicate-specific call; they should be reviewed
alongside the coverage tracks in IGV.

### Replicates agree

Condition replicates overlap at `NZ_LT714196.1:12,799-13,380` (see the peak
intervals above).

![IGV view of a region where replicate peak calls agree](igv_agreement.png)

### Replicates differ

The condition replicate 1 call at `NZ_LT714196.1:3,710-4,211` has no
overlapping call in replicate 2.

![IGV view of a region where replicate peak calls differ](igv-disagreement.png)
