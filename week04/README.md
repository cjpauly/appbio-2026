# Analyze SRA FASTQ

## Strain

1. **Porphyromonas gingivalis 3A1** is a strain identified from a single clinical isolate. There is currently only one such genome on [NCBI](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_900157325.1/).
2. This strain is represented by a **contig-level assembly**, sequenced on an **Illumina HiSeq 2000** with **100 bp paired-end reads** and assembled into **56 contigs**.
3. It is surprising that this strain has not been sequenced again because it is a common reference strain. However, re-sequencing a reference strain may not be necessary.
4. The reads were very high quality, as expected for a common reference strain that maps, in part, to itself. **391 reads out of 100,000 were dropped**. QC did not make a large difference for this strain.

## VS Code Prompt

> For database `DB` (`DB=NCBI`) accession number `XRR` (`XRR=ERR985463`), determine the total number of reads and download the first `N` (`N=100000`) reads.
>
> Place the downloaded files in directories named after the data type. Change the string `XRR` (`XRR=ERR985463`) in the FASTQ file names to `HUM_NAME` (`HUM_NAME=Porphyromonas_gingivalis_3A1`).
>
> Run a FastQC visualization on the downloaded reads and save the report to the present working directory. Run Trimmomatic on the downloaded reads, then run a FastQC visualization on the trimmed reads and save that report to the present working directory.

## Initial Makefile Review

I asked GPT-6 Luna to compare the Makefile with the prompt. It found three problems:

- **Total reads:** `count` printed CSV field 5, which contains bases in SRA RunInfo rather than reads. It should use the `spots` field, with the caveat that spots can represent paired reads.
- **First 100,000 reads:** `--max-spot-id 100000` limits spot IDs; it does not guarantee exactly 100,000 individual reads, especially for paired-end data.
- **Renaming:** The Make recipe used Bash-style pattern replacement, but Make typically runs recipes with `/bin/sh`. On Ubuntu's default `dash`, that substitution could fail and stop the download target.

I then asked GPT-6 Luna how to correct the "first 100,000 reads" and rename operations.

### Download and Rename

`fasterq-dump --max-spot-id N` limits spot IDs rather than the number of FASTQ reads. For a strict first-`N`-record limit, download the run and then truncate the FASTQ files with a FASTQ-aware tool such as SeqKit:

```make
fasterq-dump --split-files --outdir $(RAW_DIR) $(XRR)
for f in $(RAW_DIR)/$(XRR)*.fastq; do \
    [ -e "$$f" ] || continue; \
    mv "$$f" "$${f/$(XRR)/$(HUM_NAME)}"; \
done
```

Then run `seqkit head -n $(N)` on the renamed files, writing to temporary files before replacing the originals. For paired-end data, truncate both mate files to the same number of records so the pairs stay aligned.

```make
for f in $(RAW_DIR)/$(HUM_NAME)*.fastq; do \
    [ -e "$$f" ] || continue; \
    seqkit head -n $(N) "$$f" -o "$$f.tmp" || exit $$?; \
    mv "$$f.tmp" "$$f"; \
done
```

This downloads the full run, but unlike the spot-ID limit, it ensures the requested number of records if the run contains that many.

GPT-6 Luna also recommended defining:

```make
SHELL := /bin/bash
```

## Read-Count Correction

The Makefile originally used:

```make
count:
    mkdir -p $(DATA_DIR)
    esearch -db sra -query '$(XRR)' | efetch -format runinfo | awk -F, 'NR==2 {print "Total reads:", $$4}' | tee $(DATA_DIR)/total_reads.txt
```

It was corrected to:

```make
count:
    mkdir -p $(DATA_DIR)
    set -o pipefail; esearch -db sra -query '$(XRR)' | efetch -format runinfo | awk -F, 'NR==1 { for (i=1; i<=NF; i++) { sub(/\r$$/, "", $$i); if ($$i == "spots") spots=i; if ($$i == "spots_with_mates") mates=i } next } NR==2 { found=1; if (!spots || !mates || $$spots !~ /^[0-9]+$$/ || $$mates !~ /^[0-9]+$$/) { print "Missing or invalid spots fields in SRA run info" > "/dev/stderr"; exit 1 } print "Total reads:", $$spots + $$mates } END { if (!found) { print "No run info row found" > "/dev/stderr"; exit 1 } }' | tee $(DATA_DIR)/total_reads.txt
```

## Trimmomatic Adapter Fix

I ran the Makefile and `make trim` failed. The relevant output was:

```text
TrimmomaticPE: Started with arguments:
 -threads 4 -phred33 NCBI/fastq/Porphyromonas_gingivalis_3A1_1.fastq NCBI/fastq/Porphyromonas_gingivalis_3A1_2.fastq NCBI/trimmed/Porphyromonas_gingivalis_3A1_1.paired.fastq NCBI/trimmed/Porphyromonas_gingivalis_3A1_1.unpaired.fastq NCBI/trimmed/Porphyromonas_gingivalis_3A1_2.paired.fastq NCBI/trimmed/Porphyromonas_gingivalis_3A1_2.unpaired.fastq ILLUMINACLIP:adapters/TruSeq3-PE.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
Exception in thread "main" java.io.IOException: Unable to open adapter sequence file. Searched in user-provided path, Trimmomatic adapters folder, and current working directory: adapters/TruSeq3-PE.fa
        at org.usadellab.trimmomatic.trim.IlluminaClippingTrimmer.makeIlluminaClippingTrimmer(IlluminaClippingTrimmer.java:100)
        at org.usadellab.trimmomatic.trim.TrimmerFactory.makeTrimmer(TrimmerFactory.java:27)
        at org.usadellab.trimmomatic.Trimmomatic.createTrimmers(Trimmomatic.java:51)
        at org.usadellab.trimmomatic.Trimmomatic.main(Trimmomatic.java:88)
make: *** [Makefile:38: trim] Error 1
```

GPT-6 Luna determined that the FASTA adapters for Trimmomatic were missing. The Makefile was updated to generate the necessary adapter file.

## FastQC Report Organization

I then asked GPT-6 Luna to move FastQC output files into their own directory. It added the following to the Makefile:

```make
QC_DIR := $(DATA_DIR)/fastqc
```

Both the raw-read and trimmed-read FastQC targets now create this directory and write reports there instead of in the current working directory. `git diff --check` passed.

## FastQC Browser Opening

I asked GPT-6 Luna whether the Makefile could open the FastQC graphical interface directly. The Makefile was updated so both raw and trimmed FastQC targets opened the generated HTML reports in the default browser after FastQC completed. The browser command defaults to `xdg-open` and can be overridden:

```bash
make fastqc BROWSER=firefox
```

Because `xdg-open` was unavailable in the WSL environment, GPT-6 Luna updated both FastQC targets to:

- Use `xdg-open` when available.
- Fall back to `explorer.exe` with a WSL-to-Windows path conversion.

The Makefile then halted after the first file was opened. I requested that browser opening be moved to the end and that the user be allowed to select a report. GPT-6 Luna moved browser opening out of `fastqc` and `trimmed-fastqc` and into a new `open-fastqc` target.

The target now:

- Runs after both sets of reports are generated.
- Lists the available HTML reports.
- Opens the report selected by the user.
- Makes `make all` end with a selection prompt.

I then asked GPT-6 Luna to allow multiple reports to be opened. The `open-fastqc` prompt was updated to accept:

- Multiple report numbers separated by spaces or commas, such as `1,3 5`.
- `all` to open every report.

The selection parser passed a check with multiple reports.

Selecting `all` initially opened only one file and returned:

```text
make: *** [Makefile:60: open-fastqc] Error 1
```

GPT-6 Luna determined that the WSL fallback used `explorer.exe` directly, which can return a nonzero status even after opening a file. The Makefile treated that status as a failure and stopped after the first report.

The fallback was changed to launch each selected report through Windows `cmd.exe /c start`, which allows the loop to continue.

## Successful Makefile Output

The Makefile now runs successfully:

```text
Total reads: 13995716
spots read      : 6,997,858
reads read      : 13,995,716
reads written   : 13,995,716
TrimmomaticPE: Started with arguments:
 -threads 4 -phred33 NCBI/fastq/Porphyromonas_gingivalis_3A1_1.fastq NCBI/fastq/Porphyromonas_gingivalis_3A1_2.fastq NCBI/trimmed/Porphyromonas_gingivalis_3A1_1.paired.fastq NCBI/trimmed/Porphyromonas_gingivalis_3A1_1.unpaired.fastq NCBI/trimmed/Porphyromonas_gingivalis_3A1_2.paired.fastq NCBI/trimmed/Porphyromonas_gingivalis_3A1_2.unpaired.fastq ILLUMINACLIP:adapters/TruSeq3-PE.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
ILLUMINACLIP: Using adapter file from current working directory: /home/cjpauly/appbio-2026/week04/adapters/TruSeq3-PE.fa
Using PrefixPair: 'TACACTCTTTCCCTACACGACGCTCTTCCGATCT' and 'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT'
ILLUMINACLIP: Using 1 prefix pairs, 0 forward/reverse sequences, 0 forward only sequences, 0 reverse only sequences
Input Read Pairs: 100000 Both Surviving: 95671 (95.67%) Forward Only Surviving: 3306 (3.31%) Reverse Only Surviving: 632 (0.63%) Dropped: 391 (0.39%)
Available FastQC reports:
1) NCBI/fastqc/Porphyromonas_gingivalis_3A1_1.paired_fastqc.html
2) NCBI/fastqc/Porphyromonas_gingivalis_3A1_1.unpaired_fastqc.html
3) NCBI/fastqc/Porphyromonas_gingivalis_3A1_1_fastqc.html
4) NCBI/fastqc/Porphyromonas_gingivalis_3A1_2.paired_fastqc.html
5) NCBI/fastqc/Porphyromonas_gingivalis_3A1_2.unpaired_fastqc.html
6) NCBI/fastqc/Porphyromonas_gingivalis_3A1_2_fastqc.html
Enter report numbers separated by spaces or commas, or "all":
```
