# RNA-Seq Analysis with the HISAT2 aligner

# The location for the data
DATA_URL=https://data.biostarhandbook.com/data/rnaseq.airway.2026.tar.gz

# The reference genome file
FASTA=fasta/GRCh38.chr16.genome.fa

# HISAT2 index name
FASTA_IDX_NAME = idx/$(notdir ${FASTA})

# HISAT2 index file
FASTA_IDX_FILE = ${FASTA_IDX_NAME}.1.ht2

# The annotation file
GTF=gtf/GRCh38.chr16.annotation.gtf

# The sample name
SAMPLE = Ctrl_N61311

# The path to the read file
R1=fastq/${SAMPLE}_1.fq

# Alignment file
BAM = bam/${SAMPLE}.bam

# Coverage file
BW = bw/${SAMPLE}.bw

# featureCounts output
COUNTS = counts/${SAMPLE}.txt

# Design file
DESIGN = design.csv

# Threads for HISAT2
CPU = 4

# Current directory
DIR = $(shell pwd)

# Run two jobs at a time since the alignment is already multithreaded with 4 threads, thus using 2x4=8 cores
PARALLEL = parallel --eta --colsep , --header : --jobs 2 --lb

# This makefile's filename
MAKE_FILE = $(lastword $(MAKEFILE_LIST))

# --- All definitions above this line. All code below this line ---

# First target is the help.
help:
	@echo "# "
	@echo "# SAMPLE=${SAMPLE}"
	@echo "# FASTA=${FASTA}"
	@echo "# R1=${R1}"
	@echo "# BAM=${BAM}"
	@echo "# BW=${BW}"
	@echo "# COUNTS=${COUNTS}"
	@echo "# "
	@echo "# make data"
	@echo "# make index"
	@echo "# make align"
	@echo "# make counts"
	@echo "# "
	@echo "# make all"
	@echo "# "


# Download and unpack the data
${FASTA} ${GTF} ${R1} ${DESIGN} &:
	echo ${FASTA} ${GTF} ${R1} ${DESIGN}
	curl ${DATA_URL} | tar xzvf -

data: ${FASTA} ${GTF} ${R1} ${DESIGN}
	ls -lh ${FASTA} ${GTF} ${R1}

# Build the HISAT2 index.
${FASTA_IDX_FILE}: ${FASTA}
	mkdir -p $(dir $@)
	hisat2-build ${FASTA} ${FASTA_IDX_NAME}

# Index the genome.
index: ${FASTA_IDX_FILE}
	@echo "# HISAT2 index: ${FASTA_IDX_NAME}"

# Align reads and write a sorted, indexed BAM.
${BAM}: ${FASTA_IDX_FILE} ${R1}
	mkdir -p $(dir $@)
	hisat2 --threads ${CPU} --sensitive -x ${FASTA_IDX_NAME} -U ${R1} | \
		samtools sort --write-index -o ${BAM}

# Coverage track for IGV.
${BW}: ${BAM}
	mkdir -p $(dir $@)
	bamCoverage --binSize 1 -b ${BAM} -o ${BW}

align: ${BAM} ${BW}
	ls -lh ${BAM}
	ls -lh ${BW}

# Count reads overlapping genes.
${COUNTS}: ${BAM} ${GTF}
	mkdir -p $(dir $@)
	featureCounts -a ${GTF} -s 2 -o ${COUNTS} ${BAM}

counts: ${COUNTS}
	ls -lh ${COUNTS}

all: ${BAM} ${BW} ${COUNTS}

# Generate alignments and counts for every sample
batch:
	# Ensure the index is built before running the alignments.
	make -f ${MAKE_FILE} index

	# Run the workflow for each sample.
	cat $(DESIGN) | $(PARALLEL) make -f ${MAKE_FILE} SAMPLE={sample} all

# Visualize with IGV
igv:
	igv -g ${DIR}/${FASTA} ${DIR}/${GTF} \
	    $$(parallel --colsep , --header : --jobs 1 \
	        'echo ${DIR}/bw/{sample}.bw' < $(DESIGN))

# These targets are not files.
.PHONY: all help data index align counts batch igv

# Additional Makefile settings
SHELL := bash
.DELETE_ON_ERROR:
.ONESHELL:
.SHELLFLAGS := -eu -o pipefail -c
MAKEFLAGS += --warn-undefined-variables --no-print-directory
