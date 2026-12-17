# Download the input CSVs when missing, then run the R analysis.
# Tools used: GNU Make (workflow automation), curl (downloads),
# R/Rscript (execution), and the R packages checked by the R script.
# No tools or packages are installed automatically.

R_SCRIPT := src/differential_enrichment.R
DESIGN := design.csv
COUNTS := count-matrix.csv

DESIGN_URL := https://data.biostarhandbook.com/data/design.airway.2026.csv
COUNTS_URL := https://data.biostarhandbook.com/data/gene_counts.airway.2026.csv

.PHONY: all check-rscript check-curl clean
.DELETE_ON_ERROR:

all: check-rscript $(DESIGN) $(COUNTS)
	Rscript --vanilla "$(R_SCRIPT)"

check-rscript:
	@command -v Rscript >/dev/null 2>&1 || { \
		echo "Rscript is required; install it manually." >&2; exit 1; \
	}

check-curl:
	@command -v curl >/dev/null 2>&1 || { \
		echo "curl is required to download missing inputs; install it manually." >&2; exit 1; \
	}

$(DESIGN): | check-curl
	curl -fL --retry 2 "$(DESIGN_URL)" -o "$@.tmp"
	mv "$@.tmp" "$@"

$(COUNTS): | check-curl
	curl -fL --retry 2 "$(COUNTS_URL)" -o "$@.tmp"
	mv "$@.tmp" "$@"

clean:
	rm -rf results
