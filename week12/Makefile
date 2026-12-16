# Build transcript- and gene-level count matrices from Salmon quantifications.
# Run inside the stats pixi environment from the week12 project root.

# Directory containing one sample subdirectory per Salmon quantification.
INPUT_COUNTS_DIR := rnaseq/counts

# GTF annotation used to map transcript IDs to gene IDs and names.
ANNOTATION_GTF := rnaseq/gtf/GRCh38.chr16.annotation.gtf

# Directory for the generated count matrices.
OUTPUT_DIR := src/results

# Filename for the annotated transcript-level matrix.
TRANSCRIPT_OUTPUT_FILE := transcript_counts.csv

# Filename for the annotated gene-level matrix.
GENE_OUTPUT_FILE := gene_counts.csv

# tximport countsFromAbundance mode.
COUNTS_FROM_ABUNDANCE := no

# R executable available in the stats pixi environment.
RSCRIPT := Rscript

# Count-matrix builder script.
BUILD_SCRIPT := src/build_count_matrices.R

TRANSCRIPT_OUTPUT := $(OUTPUT_DIR)/$(TRANSCRIPT_OUTPUT_FILE)
GENE_OUTPUT := $(OUTPUT_DIR)/$(GENE_OUTPUT_FILE)
QUANT_FILES := $(wildcard $(INPUT_COUNTS_DIR)/*/quant.sf)

.PHONY: all build clean help

all: build

build: $(TRANSCRIPT_OUTPUT) $(GENE_OUTPUT)

$(TRANSCRIPT_OUTPUT) $(GENE_OUTPUT) &: $(BUILD_SCRIPT) $(ANNOTATION_GTF) $(QUANT_FILES)
	@echo "# Running count-matrix generation"
	@$(RSCRIPT) $(BUILD_SCRIPT) \
		--input-counts-dir "$(INPUT_COUNTS_DIR)" \
		--annotation-gtf "$(ANNOTATION_GTF)" \
		--output-dir "$(OUTPUT_DIR)" \
		--transcript-output "$(TRANSCRIPT_OUTPUT_FILE)" \
		--gene-output "$(GENE_OUTPUT_FILE)" \
		--counts-from-abundance "$(COUNTS_FROM_ABUNDANCE)"
	@echo "# Count-matrix generation complete"
	@echo "# Outputs: $(TRANSCRIPT_OUTPUT) and $(GENE_OUTPUT)"

clean:
	@echo "# Removing generated count matrices from: $(OUTPUT_DIR)"
	@$(RM) -r "$(OUTPUT_DIR)"

help:
	@printf '%s\n' \
		'# Build transcript- and gene-level count matrices' \
		'# Usage: make build' \
		'# Change INPUT_COUNTS_DIR, ANNOTATION_GTF, OUTPUT_DIR,' \
		'# TRANSCRIPT_OUTPUT_FILE, GENE_OUTPUT_FILE,' \
		'# COUNTS_FROM_ABUNDANCE, or RSCRIPT in this Makefile.' \
		'# Run from the week12 project root in the stats pixi environment.'
