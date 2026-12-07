SHELL := /bin/bash
.ONESHELL:
.DELETE_ON_ERROR:

DESIGN ?= design.csv
REF ?= ../week05/genome.fasta
REF_ABS := $(abspath $(REF))
REFERENCE_ID ?= GCF_900157325_1_3A1
OUT ?= results
RUN ?= ERR985463
THREADS ?= 4
JOBS ?= 4
COVERAGE ?=
BCFTOOLS ?= bcftools
SAMTOOLS ?= samtools
PARALLEL ?= parallel
IGV ?= igv

RUNS := $(shell awk -F, 'NR > 1 {gsub(/\r/, "", $$2); if ($$2 != "") print $$2}' "$(DESIGN)")
SAMPLE_VCFS := $(addprefix $(OUT)/,$(addsuffix .vcf.gz,$(RUNS)))
MERGED := $(OUT)/cohort.vcf.gz
MERGED_STATS := $(OUT)/cohort.vcf.stats.txt

.PHONY: all design sample sample-worker batch prepare-reference merge stats igv validate-design check-tools clean

all: stats

design:
	@printf '%s\n' \
		'sample,run,organism,taxid,layout,read_length,reference,coverage' \
		'SAMEA3505341,ERR985462,Porphyromonas_gingivalis,TaxID837,Paired,100,GCF_900157325_1_3A1,10' \
		'SAMEA3505342,ERR985463,Porphyromonas_gingivalis,TaxID837,Paired,100,GCF_900157325_1_3A1,10' \
		'SAMEA3505343,ERR985464,Porphyromonas_gingivalis,TaxID837,Paired,100,GCF_900157325_1_3A1,10' \
		'SAMEA3505344,ERR985465,Porphyromonas_gingivalis,TaxID837,Paired,100,GCF_900157325_1_3A1,10' \
		'SAMEA3505345,ERR985466,Porphyromonas_gingivalis,TaxID837,Paired,100,GCF_900157325_1_3A1,10' \
		'SAMEA3505346,ERR985467,Porphyromonas_gingivalis,TaxID837,Paired,100,GCF_900157325_1_3A1,10' \
		'SAMEA3505347,ERR985468,Porphyromonas_gingivalis,TaxID837,Paired,100,GCF_900157325_1_3A1,10' \
		'SAMEA3505348,ERR985469,Porphyromonas_gingivalis,TaxID837,Paired,100,GCF_900157325_1_3A1,10' \
		'SAMEA3505349,ERR985470,Porphyromonas_gingivalis,TaxID837,Paired,100,GCF_900157325_1_3A1,10' \
		'SAMEA3505350,ERR985471,Porphyromonas_gingivalis,TaxID837,Paired,100,GCF_900157325_1_3A1,10' > "$(DESIGN)"

sample: validate-design prepare-reference
	$(MAKE) --no-print-directory sample-worker RUN="$(RUN)" DESIGN="$(DESIGN)" REF="$(REF)" REF_ABS="$(REF_ABS)" REFERENCE_ID="$(REFERENCE_ID)" OUT="$(OUT)" THREADS="$(THREADS)" COVERAGE="$(COVERAGE)"

sample-worker: validate-design check-tools
	@set -euo pipefail
	run="$(RUN)"
	row=$$(awk -F, -v run="$$run" 'NR > 1 {for (i = 1; i <= NF; i++) gsub(/\r/, "", $$i); if ($$2 == run) {print; count++}} END {if (count != 1) exit 1}' "$(DESIGN)") || { echo "Expected exactly one design row for run $$run" >&2; exit 1; }
	IFS=, read -r sample design_run organism taxid layout read_length reference design_coverage <<< "$$row"
	[[ "$$design_run" == "$$run" && "$$organism" == "Porphyromonas_gingivalis" && "$$taxid" == "TaxID837" && "$$layout" == "Paired" && "$$reference" == "$(REFERENCE_ID)" ]] || { echo "Unsupported metadata for run $$run" >&2; exit 1; }
	coverage='$(COVERAGE)'
	if [[ -z "$$coverage" ]]; then coverage="$$design_coverage"; fi
	[[ "$$read_length" =~ ^[1-9][0-9]*$$ && "$$coverage" =~ ^[1-9][0-9]*$$ ]] || { echo "Read length and coverage must be positive integers" >&2; exit 1; }
	$(MAKE) -C ../week05 all RUN="$$run" REF="$(REF_ABS)" OUT="results/$$run" READ_LENGTH="$$read_length" COVERAGE="$$coverage" THREADS="$(THREADS)"
	$(MAKE) -C ../week07 all RUN="$$run" REF="$(REF_ABS)" OUT="results/$$run" BAM="../week05/results/$$run/$$run.bam" MIN_COVERAGE="$$coverage" THREADS="$(THREADS)"
	mkdir -p "$(OUT)"
	tmp="$(OUT)/$$run.vcf.gz.tmp"
	samples="$$tmp.samples"
	trap 'rm -f "$$tmp" "$$tmp.csi" "$$samples"' EXIT
	printf '%s\n' "$$sample" > "$$samples"
	"$(BCFTOOLS)" reheader -s "$$samples" -o "$$tmp" "../week07/results/$$run/$$run.vcf.gz"
	"$(BCFTOOLS)" index -f "$$tmp"
	mv "$$tmp" "$(OUT)/$$run.vcf.gz"
	mv "$$tmp.csi" "$(OUT)/$$run.vcf.gz.csi"
	rm -f "$$samples"
	trap - EXIT

batch: validate-design prepare-reference check-tools
	@set -euo pipefail
	[[ "$(JOBS)" =~ ^[1-9][0-9]*$$ ]] || { echo "JOBS must be a positive integer" >&2; exit 1; }
	"$(PARALLEL)" --will-cite --header : --colsep ',' --jobs "$(JOBS)" --halt soon,fail=1 \
		'$(MAKE) --no-print-directory sample-worker RUN={run} DESIGN="$(DESIGN)" REF="$(REF)" REF_ABS="$(REF_ABS)" REFERENCE_ID="$(REFERENCE_ID)" OUT="$(OUT)" THREADS="$(THREADS)" COVERAGE="$(COVERAGE)"' \
		:::: "$(DESIGN)"

prepare-reference: | check-tools
	$(MAKE) -C ../week05 genome index REF="$(REF_ABS)" OUT=results
	if [[ ! -s "$(REF_ABS).fai" || "$(REF_ABS)" -nt "$(REF_ABS).fai" ]]; then "$(SAMTOOLS)" faidx "$(REF_ABS)"; fi

merge: batch | check-tools
	@set -euo pipefail
	mkdir -p "$(OUT)"
	tmp="$(MERGED).tmp.vcf.gz"
	trap 'rm -f "$$tmp" "$$tmp.csi"' EXIT
	"$(BCFTOOLS)" merge --threads "$(THREADS)" -Oz -o "$$tmp" $(SAMPLE_VCFS)
	"$(BCFTOOLS)" index -f "$$tmp"
	"$(BCFTOOLS)" query -l "$$tmp" | awk 'END {if (NR != 10) exit 1}'
	mv "$$tmp" "$(MERGED)"
	mv "$$tmp.csi" "$(MERGED).csi"
	trap - EXIT

stats: merge | check-tools
	"$(BCFTOOLS)" stats "$(MERGED)" > "$(MERGED_STATS)"

validate-design:
	@set -euo pipefail
	test -s "$(DESIGN)" || { echo "Design file not found or empty: $(DESIGN); run 'make design' to create it" >&2; exit 1; }
	awk -F, -v expected_reference="$(REFERENCE_ID)" 'NR == 1 {for (i = 1; i <= NF; i++) gsub(/\r/, "", $$i); if (NF != 8 || $$1 != "sample" || $$2 != "run" || $$3 != "organism" || $$4 != "taxid" || $$5 != "layout" || $$6 != "read_length" || $$7 != "reference" || $$8 != "coverage") exit 1; next} {for (i = 1; i <= NF; i++) {gsub(/\r/, "", $$i); if ($$i !~ /^[A-Za-z0-9_-]+$$/) exit 1} if (NF != 8 || $$1 !~ /^[A-Za-z][A-Za-z0-9_-]*$$/ || $$2 !~ /^[A-Za-z][A-Za-z0-9_-]*$$/ || $$3 !~ /^[A-Za-z][A-Za-z0-9_-]*$$/ || $$4 !~ /^[A-Za-z][A-Za-z0-9_-]*$$/ || $$5 !~ /^[A-Za-z][A-Za-z0-9_-]*$$/ || $$7 !~ /^[A-Za-z][A-Za-z0-9_-]*$$/ || $$6 !~ /^[0-9]+$$/ || $$8 !~ /^[0-9]+$$/ || $$3 != "Porphyromonas_gingivalis" || $$4 != "TaxID837" || $$5 != "Paired" || $$7 != expected_reference || $$6 < 1 || $$8 < 1 || seen_row[$$0]++ || seen_sample[$$1]++ || seen_run[$$2]++) exit 1; n++} END {if (n != 10) exit 1}' "$(DESIGN)" || { echo "Design must have the expected 8-column header, 10 unique rows, valid alphanumeric values, paired 100 bp reads, and positive coverage" >&2; exit 1; }

check-tools:
	@set -euo pipefail
	for tool in "$(BCFTOOLS)" "$(SAMTOOLS)" "$(PARALLEL)"; do
		command -v "$$tool" >/dev/null || { echo "Required command not found: $$tool" >&2; exit 1; }
	done

igv: merge
	@set -euo pipefail
	command -v "$(IGV)" >/dev/null || { echo "Required command not found: $(IGV) (IGV is optional)" >&2; exit 1; }
	"$(IGV)" -g "$(REF_ABS)" $(foreach run,$(RUNS),../week05/results/$(run)/$(run).bam) "$(MERGED)"

clean:
	rm -rf -- "$(OUT)"
