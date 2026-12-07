SHELL := /bin/bash
.ONESHELL:
.DELETE_ON_ERROR:

RUN ?= ERR985463
REF ?= ../week05/genome.fasta
BAM ?= ../week05/results/$(RUN)/$(RUN).bam
OUT ?= results/$(RUN)
THREADS ?= 4
MIN_COVERAGE ?= 10
BCFTOOLS ?= bcftools
SAMTOOLS ?= samtools
IGV ?= igv

VCF := $(OUT)/$(RUN).vcf.gz
VCF_STATS := $(OUT)/$(RUN).vcf.stats.txt
COVERAGE_REPORT := $(OUT)/$(RUN).coverage.txt
DEPTH_REPORT := $(OUT)/$(RUN).depth-summary.txt

.PHONY: all vcf stats coverage igv check-tools check-input coverage-check clean
all: $(VCF) $(VCF_STATS) $(COVERAGE_REPORT) $(DEPTH_REPORT)

check-tools:
	command -v "$(SAMTOOLS)" >/dev/null || { echo "Required command not found: $(SAMTOOLS)" >&2; exit 1; }
	command -v "$(BCFTOOLS)" >/dev/null || { echo "Required command not found: $(BCFTOOLS)" >&2; exit 1; }

check-input:
	test -s "$(REF)" || { echo "Reference FASTA not found: $(REF). Run week05 alignment first." >&2; exit 1; }
	test -s "$(BAM)" || { echo "BAM not found: $(BAM). Run week05 alignment first." >&2; exit 1; }

$(OUT):
	mkdir -p "$@"

$(REF).fai: $(REF)
	"$(SAMTOOLS)" faidx "$(REF)"

$(BAM).bai: $(BAM)
	"$(SAMTOOLS)" index "$<"

coverage-check: $(BAM) $(REF).fai | check-tools check-input
	@set -euo pipefail
	[[ "$(MIN_COVERAGE)" =~ ^[0-9]+([.][0-9]+)?$$ ]] && awk -v minimum="$(MIN_COVERAGE)" 'BEGIN {exit !(minimum > 0)}' || { echo "MIN_COVERAGE must be a positive number" >&2; exit 1; }
	genome_bases=$$(awk '{sum += $$2} END {printf "%.0f", sum}' "$(REF).fai")
	read_bases=$$("$(SAMTOOLS)" view -F 0x900 "$(BAM)" | awk '$$10 != "*" {sum += length($$10)} END {printf "%.0f", sum}')
	nominal=$$(awk -v bases="$$read_bases" -v genome="$$genome_bases" 'BEGIN {printf "%.6f", bases / genome}')
	echo "Nominal input coverage: $${nominal}x (minimum $(MIN_COVERAGE)x)"
	awk -v coverage="$$nominal" -v minimum="$(MIN_COVERAGE)" 'BEGIN {exit !(coverage >= minimum)}' || { echo "Input coverage is below $(MIN_COVERAGE)x" >&2; exit 1; }

$(VCF): $(BAM) $(BAM).bai $(REF) $(REF).fai | $(OUT) check-tools check-input coverage-check
	@set -euo pipefail
	tmp="$@.tmp"
	trap 'rm -f "$$tmp" "$$tmp.csi"' EXIT
	"$(BCFTOOLS)" mpileup --threads "$(THREADS)" --annotate FORMAT/DP,FORMAT/AD,FORMAT/ADF,FORMAT/ADR -Ou -f "$(REF)" "$(BAM)" \
		| "$(BCFTOOLS)" call --threads "$(THREADS)" --ploidy 1 --annotate FORMAT/GQ -mv -Oz -o "$$tmp"
	"$(BCFTOOLS)" index -f "$$tmp"
	mv "$$tmp" "$@"
	mv "$$tmp.csi" "$@.csi"
	trap - EXIT

vcf: $(VCF)

$(VCF).csi: $(VCF) | check-tools
	test -s "$@" || "$(BCFTOOLS)" index -f "$(VCF)"

$(VCF_STATS): $(VCF) | check-tools
	"$(BCFTOOLS)" stats "$(VCF)" > "$@"

stats: $(VCF_STATS)

$(COVERAGE_REPORT): $(BAM) $(BAM).bai | check-tools
	"$(SAMTOOLS)" coverage "$(BAM)" > "$@"

$(DEPTH_REPORT): $(BAM) $(BAM).bai | check-tools
	@set -euo pipefail
	"$(SAMTOOLS)" depth -aa "$(BAM)" | awk '{sum += $$3; n++; if (n == 1 || $$3 < min) min = $$3; if ($$3 > max) max = $$3; if ($$3 == 0) zeros++} END {printf "bases=%d\nmean_depth=%.6f\nmin_depth=%d\nmax_depth=%d\nzero_coverage_bases=%d\nzero_coverage_percent=%.6f\n", n, sum / n, min, max, zeros, 100 * zeros / n}' > "$@"

coverage: $(COVERAGE_REPORT) $(DEPTH_REPORT) coverage-check

igv: $(VCF) $(VCF).csi $(BAM).bai $(REF).fai | check-input
	command -v "$(IGV)" >/dev/null || { echo "Required command not found: $(IGV)" >&2; exit 1; }
	"$(IGV)" -g "$(REF)" "$(BAM)" "$(VCF)"

clean:
	rm -rf -- "$(OUT)"