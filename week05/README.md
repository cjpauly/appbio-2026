# Generate a BAM File

The default run, `ERR985463`, is from *Porphyromonas gingivalis*. The Makefile
downloads and decompresses the NCBI reference assembly `GCF_900157325.1`
(`GCF_900157325.1_3A1`) into `genome.fasta`.

## Usage

Run `make help` to list the available targets. The main targets are:

| Target | Purpose |
| --- | --- |
| `make estimate` | Calculate the paired-read spot count for target coverage. |
| `make reads` | Download and limit paired FASTQ reads from SRA. |
| `make index` | Build the BWA index. |
| `make align` | Align reads with BWA MEM and create a coordinate-sorted BAM. |
| `make stats` | Produce flagstat, idxstats, coverage, and depth summaries. |
| `make igv` | Open the reference and BAM in IGV. |
| `make all` | Run the complete pipeline. |
| `make clean` | Remove run results and BWA reference indexes. |

For the current run, `N` is 117,164 spots. Each spot produces two 100-base
reads, for approximately 10x reference coverage.

Install these required tools before running the pipeline:

- `bwa`
- `samtools`
- `prefetch`
- `fastq-dump`
- `vdb-dump`
- `igv` (optional)

## Prompting and Development Log

### Initial prompt

The initial VS Code prompt was:

> I am generating a Makefile to align downloaded reads (from the Porphyromonas
> gingivalis 3A1 NCBI accession ERR985463) to a genome and create a BAM
> alignment file. Using the genome size and the sequencing data properties,
> estimate the `N` number of reads you should download to get a coverage of at
> least `10x`.

This task was routed to GPT-6 Luna. I then asked GPT-6 Luna to review the
current code. It reported that the read length was incorrect, Bowtie2 needed to
be available, and `make reads` did nothing. I asked it to:

> Correct the code so that `READ_LENGTH` is chosen based on the length reported
> for that accession, Bowtie2 is available, read downloading is properly assigned
> to `make reads`, and the syntax is appropriate.

It updated the Makefile to derive `READ_LENGTH` from the accession's `READ_LEN`,
calculate the download count from it, and add a reads target for the paired
FASTQ outputs. It also added checks that the required SRA, Bowtie2, and
samtools commands were available before running their recipes.

I then asked GPT-6 Luna to ensure the Makefile:

- Aligns the reads and creates a BAM file.
- Runs a statistics report on the BAM file.
- Visualizes the BAM file in IGV.

It updated the Makefile so it builds and indexes the aligned BAM, then saves a
samtools flagstat report at
`results/<accession>.sorted.bam.flagstat.txt`. Run `make igv` to index the
reference if needed and open the BAM in IGV.

I also asked GPT-6 Luna:

> Can you change `GENOME_SIZE` to be detected from the accession, `OUT` to be
> named after the accession, and verify there will be no stale indices or BAMs?

The Makefile was updated so that:

- `GENOME_SIZE` defaults to the total sequence length in the reference FASTA.
- `RUN` identifies the read accession.
- Output defaults to `results/$(RUN)`.
- Bowtie2 index and BAM filenames include the reference FASTA's full SHA-256
  hash, preventing reuse of stale artifacts after reference content changes.
- The reference `.fai` is rebuilt when `make igv` runs.
- The Bowtie2 index check supports both standard and large-index suffixes.

### Dry-run and tool validation

After running the Makefile, I received:

```text
mkdir -p results/ERR985463
Could not determine genome size from reference genome.fasta
make: *** [Makefile:38: check-read-tools] Error 1
```

I then asked GPT-6 Luna to make Make dry-runs possible. It updated the Makefile
so accession read-length lookup and FASTA genome-size calculation happen inside
the FASTQ recipe, rather than while Make parses the file. This allows
`make -n` to print a build plan even when the reference FASTA is absent and
avoids make-time external lookups and empty-value arithmetic errors. Make dry-runs
can now print the download recipe without downloading reads. Reference validation
runs as a recipe during a real build.

The next run returned:

```text
mkdir -p results/ERR985463
command -v "vdb-dump" >/dev/null || { echo "Required command not found: vdb-dump" >&2; exit 1; }
command -v "fasterq-dump" >/dev/null || { echo "Required command not found: fasterq-dump" >&2; exit 1; }
test -s "genome.fasta" || { echo "Reference FASTA not found or empty: genome.fasta" >&2; exit 1; }
Reference FASTA not found or empty: genome.fasta
make: *** [Makefile:48: check-ref] Error 1
```

I then asked MAI-Code-2-Flash to ensure the Makefile runs properly. It improved
path quoting, atomic output handling, tool validation, and error behavior, and
validated GNU Make syntax, the default `all` dry-run, and invalid `THREADS`
rejection.

GPT-6 Luna also identified several remaining issues:

- An index stamp could mask missing index files.
- The default run and reference were not checked for a matching organism.
- Grouped-target syntax requires GNU Make 4.3 or later.

I asked GPT-6 Luna to correct these issues and verify the Makefile against the
actual data and installed tools. It updated the Makefile so that:

- The index stamp rule checks for all six non-empty Bowtie2 index files and
  rebuilds the index if a file is missing or the reference is newer.
- Before downloading reads or building the index, Make compares the SRA run's
  ENA taxonomy ID with the NCBI assembly's taxonomy ID. Set `REF_ACCESSION`
  when using a different reference.
- GNU Make 4.3 or newer is required because grouped-target syntax is used.

## BWA Pipeline

I realized that I had generated a Makefile using Bowtie2 instead of BWA. I gave
the existing Makefile to a Copilot Fusion agent in VS Code, which routed it to
MAI-Code-2-Flash, with these instructions:

1. Edit the Makefile using
   `C:\Users\cjpau\Downloads\short-read-align.mk` for guidance.
   - Add a target that downloads the URL and unpacks it into a FASTA file.
   - Add code to download the FASTQ files from SRA.
   - Limit downloads to `N` reads.
   - Index the genome with BWA.
   - Align the reads to the reference.
   - Include `help`, `all`, and `clean` targets.
2. Ensure that the file:
   - Estimates `N` using the genome size and sequencing data properties, stopping
     if `N` exceeds 1,000,000.
   - Aligns reads with BWA and creates a BAM file.
   - Runs a statistics report on the BAM file.
   - Visualizes the BAM file in IGV.
3. Determine:
   - How `N` was estimated.
   - What percentage of reads align.
   - What the alignments look like, with attention to errors and variations.
   - The uniformity of the coverage.

The agent updated the Makefile and ran the complete BWA pipeline.

## N Estimation

| Measurement | Value |
| --- | ---: |
| Genome size | 2,343,280 bp |
| Read length | 100 bp |
| Target coverage | 10x |
| Estimated result | 117,164 paired-end spots |
| Maximum permitted | 1,000,000 |

The estimate used:

```text
ceil(10 x 2,343,280 / (2 x 100))
```

## Alignment Results

| Metric | Result |
| --- | ---: |
| Primary mapped reads | 232,078 / 234,328 (99.04%) |
| Properly paired | 226,608 (96.71%) |
| Unmapped | 2,250 |
| Singleton mappings | 736 |
| Supplementary alignments | 182 |
| PCR/optical duplicates | 0 |
| Mismatches | 64,724 |
| Mismatch/error rate | 0.2797% |
| Average read quality | 34.4 |
| Average insert size | 371.9 bp |

Representative BAM records showed normal 100-base mappings, some soft clipping,
and substitutions indicated through `NM` and `MD` tags.

## Coverage Uniformity

| Metric | Result |
| --- | ---: |
| Mean depth | 9.874x |
| Zero-coverage bases | 708 / 2,343,280 (0.0302%) |
| Maximum depth | 118x |

Contigs were generally covered at 8-10x, with most exceeding 99.9% coverage.

## IGV

![BAM alignment in IGV](image.png)
