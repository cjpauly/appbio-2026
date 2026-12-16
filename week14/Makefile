SHELL := /bin/sh

# Override these executable names if the tools are installed under other names.
R_SCRIPT ?= Rscript
CURL ?= curl

DESIGN_URL := https://data.biostarhandbook.com/data/design.mrsa.2026.csv
COUNTS_URL := https://data.biostarhandbook.com/data/gene_counts.mrsa.2026.csv

.PHONY: all inputs plots

all: plots

inputs: data/design.csv data/gene_counts.csv

plots: data/design.csv data/gene_counts.csv src/plots.R
	@command -v "$(R_SCRIPT)" >/dev/null 2>&1 || { echo "Rscript is required; install R yourself, then retry." >&2; exit 1; }
	$(R_SCRIPT) src/plots.R

data:
	mkdir -p "$@"

data/design.csv: | data
	@command -v "$(CURL)" >/dev/null 2>&1 || { echo "curl is required; install it yourself, then retry." >&2; exit 1; }
	$(CURL) --fail --location --retry 3 --output "$@" "$(DESIGN_URL)"

data/gene_counts.csv: | data
	@command -v "$(CURL)" >/dev/null 2>&1 || { echo "curl is required; install it yourself, then retry." >&2; exit 1; }
	$(CURL) --fail --location --retry 3 --output "$@" "$(COUNTS_URL)"