# Validate edgeR and DESeq2 classifications against simulated RNA-Seq ground truth.
# Run inside the stats pixi environment from the Makefile directory.

# Input simulated count ground truth.
GROUND_TRUTH := simulated_counts.csv

# Input edgeR differential-expression results.
EDGER_RESULTS := edger.csv

# Input DESeq2 differential-expression results.
DESEQ2_RESULTS := deseq2.csv

# Directory for CSV reports and PDF plots.
OUTPUT_DIR := results

# FDR threshold used to call significance.
FDR_CUTOFF := 0.05

# Number of FP and FN genes to list for each method.
EXAMPLE_COUNT := 5

# R executable available in the stats pixi environment.
RSCRIPT := Rscript

# Path to the validation script.
VALIDATION_SCRIPT := src/validate_results.R

.PHONY: all validate clean help

all: validate

validate: $(GROUND_TRUTH) $(EDGER_RESULTS) $(DESEQ2_RESULTS) $(VALIDATION_SCRIPT)
	@echo "# Running differential-expression validation"
	@$(RSCRIPT) $(VALIDATION_SCRIPT) \
		--ground-truth "$(GROUND_TRUTH)" \
		--edger "$(EDGER_RESULTS)" \
		--deseq2 "$(DESEQ2_RESULTS)" \
		--output-dir "$(OUTPUT_DIR)" \
		--fdr-cutoff "$(FDR_CUTOFF)" \
		--example-count "$(EXAMPLE_COUNT)"
	@echo "# Validation complete"
	@echo "# Results: $(OUTPUT_DIR)/"

clean:
	@echo "# Removing validation results from: $(OUTPUT_DIR)"
	@$(RM) -r "$(OUTPUT_DIR)"

help:
	@printf '%s\n' \
		'# Validate edgeR and DESeq2 on simulated RNA-Seq data' \
		'# Usage: make validate' \
		'# Change GROUND_TRUTH, EDGER_RESULTS, DESEQ2_RESULTS, OUTPUT_DIR,' \
		'# FDR_CUTOFF, EXAMPLE_COUNT, or RSCRIPT in this Makefile.' \
		'# Run from the stats pixi environment.'