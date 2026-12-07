SHELL := /bin/bash
.ONESHELL:
.DELETE_ON_ERROR:
.DEFAULT_GOAL := all

DESIGN ?= design.csv
OUT ?= results
REF ?= reference.fasta
REF_URL ?= https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/900/155/855/GCF_900155855.1_BM110/GCF_900155855.1_BM110_genomic.fna.gz
GENOME_SIZE ?= 2170276
THREADS ?= 4
PREFETCH ?= prefetch
FASTQ_DUMP ?= fastq-dump
BOWTIE2 ?= bowtie2
BOWTIE2_BUILD ?= bowtie2-build
SAMTOOLS ?= samtools
BEDTOOLS ?= bedtools
MACS ?= macs3
IGV ?= igv
EXTSIZE ?= 300

INDEX_PREFIX := $(OUT)/BM110
INDEX_SUFFIXES := .1.bt2 .2.bt2 .3.bt2 .4.bt2 .rev.1.bt2 .rev.2.bt2
RUNS := $(shell awk -F, 'NR > 1 {gsub(/\r/, "", $$2); if ($$2 != "") print $$2}' "$(DESIGN)")
BACKGROUND_RUNS := $(shell awk -F, 'NR > 1 {gsub(/\r/, "", $$2); gsub(/\r/, "", $$4); if ($$4 == "background") print $$2}' "$(DESIGN)")
FASTQS := $(addprefix $(OUT)/,$(addsuffix .fastq.gz,$(RUNS)))
BAMS := $(addprefix $(OUT)/,$(addsuffix .sorted.bam,$(RUNS)))
COVERAGE_TRACKS := $(addprefix $(OUT)/,$(addsuffix .coverage.bedgraph,$(RUNS)))
PEAKS := $(addprefix $(OUT)/,$(addsuffix .narrowPeak,$(RUNS)))

.PHONY: all batch peaks background index igv validate-design check-tools clean
.SECONDARY: $(FASTQS)
all: validate-design $(BAMS) $(COVERAGE_TRACKS) $(PEAKS)
batch: validate-design $(BAMS) $(COVERAGE_TRACKS)
peaks: validate-design $(PEAKS)
background: validate-design $(addprefix $(OUT)/,$(addsuffix .narrowPeak,$(BACKGROUND_RUNS)))

check-tools:
	@set -euo pipefail
	for tool in curl gzip "$(PREFETCH)" "$(FASTQ_DUMP)" "$(BOWTIE2)" "$(BOWTIE2_BUILD)" "$(SAMTOOLS)" "$(BEDTOOLS)" "$(MACS)"; do
		command -v "$$tool" >/dev/null || { echo "Required command not found: $$tool" >&2; exit 1; }
	done

validate-design:
	@set -euo pipefail
	test -s "$(DESIGN)" || { echo "Design file not found or empty: $(DESIGN)" >&2; exit 1; }
	awk -F, 'NR == 1 {gsub(/\r/, "", $$0); if ($$0 != "sample,run,assay,group,strain,medium,replicate,atc,layout") exit 1; next}
	{
		for (i = 1; i <= NF; i++) gsub(/\r/, "", $$i)
		if (NF != 9) exit 1
		for (i = 1; i <= NF; i++) if ($$i !~ /^[A-Za-z][A-Za-z0-9_-]*$$/) exit 1
		if ($$3 !~ /^(input|ip)$$/ || $$4 !~ /^(background|control|condition)$$/) exit 1
		if (($$4 == "background") != ($$3 == "input")) exit 1
		if ($$5 != "BM110" || $$6 != "THY" || $$9 != "Single") exit 1
		if ($$7 !~ /^Rep[12]$$/ || seen_replicate[$$4, $$7]++) exit 1
		if (($$4 == "background" || $$4 == "control") && $$8 != "ATc000") exit 1
		if ($$4 == "condition" && $$8 != "ATc050") exit 1
		if (seen_row[$$0]++ || seen_sample[$$1]++ || seen_run[$$2]++) exit 1
		count[$$4]++
		n++
	}
	END {if (n != 6 || count["background"] != 2 || count["control"] != 2 || count["condition"] != 2) exit 1}' "$(DESIGN)" || {
		echo "Design must contain 2 unique replicates each of the BM110 THY input background, uninduced CovR control, and ATc050 CovR condition; values must be alphanumeric with optional _ or -" >&2
		exit 1
	}

$(REF):
	@set -euo pipefail
	mkdir -p "$(@D)"
	tmp_gz="$@.tmp.gz"
	tmp_ref="$@.tmp"
	trap 'rm -f "$$tmp_gz" "$$tmp_ref"' EXIT
	curl --fail --location --retry 3 "$(REF_URL)" -o "$$tmp_gz"
	gzip -dc "$$tmp_gz" > "$$tmp_ref"
	test -s "$$tmp_ref"
	mv "$$tmp_ref" "$@"
	rm -f "$$tmp_gz"
	trap - EXIT

index: $(REF) | check-tools
	@set -euo pipefail
	rebuild=0
	for suffix in $(INDEX_SUFFIXES); do
		if [[ ! -s "$(INDEX_PREFIX)$$suffix" || "$(REF)" -nt "$(INDEX_PREFIX)$$suffix" ]]; then rebuild=1; fi
	done
	if [[ "$$rebuild" -eq 1 ]]; then
		mkdir -p "$(OUT)"
		"$(BOWTIE2_BUILD)" "$(REF)" "$(INDEX_PREFIX)"
	fi

$(OUT)/%.fastq.gz: | validate-design check-tools
	@set -euo pipefail
	run="$*"
	mkdir -p "$(OUT)/sra" "$(OUT)"
	sra="$(OUT)/sra/$$run/$$run.sra"
	if [[ ! -s "$$sra" ]]; then "$(PREFETCH)" -O "$(OUT)/sra" "$$run"; fi
	test -s "$$sra" || { echo "SRA archive not found after prefetch: $$sra" >&2; exit 1; }
	tmpdir="$@.tmp"
	trap 'rm -rf -- "$$tmpdir"' EXIT
	mkdir -p "$$tmpdir"
	"$(FASTQ_DUMP)" --gzip --skip-technical -O "$$tmpdir" "$$sra"
	test -s "$$tmpdir/$$run.fastq.gz" || { echo "Expected single-end FASTQ was not produced for $$run" >&2; exit 1; }
	mv "$$tmpdir/$$run.fastq.gz" "$@"
	rm -rf -- "$$tmpdir"
	trap - EXIT

$(OUT)/%.sorted.bam: $(OUT)/%.fastq.gz $(REF) | validate-design check-tools index
	@set -euo pipefail
	tmp="$@.tmp"
	trap 'rm -f "$$tmp" "$$tmp.bai"' EXIT
	"$(BOWTIE2)" -p "$(THREADS)" -x "$(INDEX_PREFIX)" -U "$<" \
		| "$(SAMTOOLS)" sort -@ "$(THREADS)" -o "$$tmp" -
	"$(SAMTOOLS)" index -@ "$(THREADS)" "$$tmp" "$$tmp.bai"
	mv "$$tmp" "$@"
	mv "$$tmp.bai" "$@.bai"
	trap - EXIT

$(OUT)/%.coverage.bedgraph: $(OUT)/%.sorted.bam | check-tools
	@set -euo pipefail
	tmp="$@.tmp"
	trap 'rm -f "$$tmp"' EXIT
	"$(BEDTOOLS)" genomecov -ibam "$<" -bg > "$$tmp"
	mv "$$tmp" "$@"
	trap - EXIT

$(OUT)/%.narrowPeak: $(OUT)/%.sorted.bam $(addprefix $(OUT)/,$(addsuffix .sorted.bam,$(BACKGROUND_RUNS))) | validate-design check-tools
	@set -euo pipefail
	run="$*"
	row=$$(awk -F, -v run="$$run" 'NR > 1 {gsub(/\r/, "", $$2); if ($$2 == run) {print; count++}} END {if (count != 1) exit 1}' "$(DESIGN)") || {
		echo "Expected exactly one design row for $$run" >&2
		exit 1
	}
	IFS=, read -r sample design_run assay group strain medium replicate atc layout <<< "$$row"
	out="$(OUT)/$$run"
	tmpdir="$$out/.macs3.$$$$"
	trap 'rm -rf -- "$$tmpdir"' EXIT
	mkdir -p "$$tmpdir"
	args=(callpeak -t "$<" -f BAM -g "$(GENOME_SIZE)" --nomodel --extsize "$(EXTSIZE)" --keep-dup 40 -p 0.01 --outdir "$$tmpdir" -n "$$run")
	if [[ "$$group" != background ]]; then
		mapfile -t controls < <(awk -F, -v strain="$$strain" -v medium="$$medium" 'NR > 1 {gsub(/\r/, "", $$2); if ($$3 == "input" && $$4 == "background" && $$5 == strain && $$6 == medium) print $$2}' "$(DESIGN)")
		[[ "$${#controls[@]}" -ge 2 ]] || { echo "At least two matched background inputs are required for $$run" >&2; exit 1; }
		control_bams=()
		for control_run in "$${controls[@]}"; do
			control_bam="$(OUT)/$$control_run.sorted.bam"
			test -s "$$control_bam" || { echo "Matched background BAM is missing: $$control_bam" >&2; exit 1; }
			control_bams+=("$$control_bam")
		done
		args+=(-c "$${control_bams[@]}")
	fi
	"$(MACS)" "$${args[@]}"
	test -f "$$tmpdir/$${run}_peaks.narrowPeak" || { echo "MACS3 did not produce a narrowPeak file for $$run" >&2; exit 1; }
	mv "$$tmpdir/$${run}_peaks.narrowPeak" "$@"
	rm -rf -- "$$tmpdir"
	trap - EXIT

$(REF).fai: $(REF) | check-tools
	"$(SAMTOOLS)" faidx "$(REF)"

igv: all $(REF).fai
	@set -euo pipefail
	command -v "$(IGV)" >/dev/null || { echo "Required command not found: $(IGV)" >&2; exit 1; }
	"$(IGV)" -g "$(REF)" $(BAMS) $(COVERAGE_TRACKS) $(PEAKS)

clean:
	rm -rf -- "$(OUT)"
