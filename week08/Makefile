SHELL := /bin/bash
.ONESHELL:
.DELETE_ON_ERROR:

RUNS ?= ERR985462 ERR985463 ERR985464
REF ?= ../week05/genome.fasta
OUT ?= results
THREADS ?= 4
BCFTOOLS ?= bcftools
SAMTOOLS ?= samtools
CURL ?= curl
PYTHON ?= python3
IGV ?= igv

WEEK07_RUN := ERR985463
WEEK07_VCF := ../week07/results/$(WEEK07_RUN)/$(WEEK07_RUN).vcf.gz
WEEK07_BAM := ../week05/results/$(WEEK07_RUN)/$(WEEK07_RUN).bam
GFF_URL ?= https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/900/157/325/GCF_900157325.1_3A1/GCF_900157325.1_3A1_genomic.gff.gz
GFF ?= $(OUT)/GCF_900157325.1_3A1_genomic.gff
CSQ_GFF := $(OUT)/GCF_900157325.1_3A1_bcftools.gff3
SITES ?= NZ_FUFC01000046.1:492,NZ_FUFC01000046.1:538,NZ_FUFC01000046.1:955
IGV_TRACK := $(OUT)/selected-cds-translation.bed

SAMPLE_VCFS := $(addprefix $(OUT)/,$(addsuffix .vcf.gz,$(RUNS)))
MERGED := $(OUT)/cohort.vcf.gz
STATS := $(OUT)/cohort.vcf.stats.txt
ANNOTATED := $(OUT)/cohort.annotated.vcf
EFFECTS := $(OUT)/protein-effects.tsv

.PHONY: all calls merge stats annotate gff igv-track igv clean check-tools check-gff-tools
all: $(MERGED) $(STATS) annotate
calls: $(SAMPLE_VCFS)
merge: $(MERGED)
stats: $(STATS)
annotate: $(ANNOTATED) $(EFFECTS) $(IGV_TRACK)
gff: $(GFF)
igv-track: $(IGV_TRACK)

define WEEK05_INPUT_RULE
../week05/results/$(1)/$(1).bam:
	$(MAKE) -C ../week05 all RUN="$(1)"

../week05/results/$(1)/$(1).bam.bai: ../week05/results/$(1)/$(1).bam
	@test -s "$$@" || $(MAKE) -C ../week05 all RUN="$(1)"
endef

$(foreach run,$(RUNS),$(eval $(call WEEK05_INPUT_RULE,$(run))))

check-tools:
	@set -euo pipefail
	for tool in "$(BCFTOOLS)" "$(SAMTOOLS)" "$(CURL)" gzip; do
		command -v "$$tool" >/dev/null || { echo "Required command not found: $$tool" >&2; exit 1; }
	done

check-gff-tools:
	@set -euo pipefail
	for tool in "$(CURL)" "$(PYTHON)" gzip; do
		command -v "$$tool" >/dev/null || { echo "Required command not found: $$tool" >&2; exit 1; }
	done

$(OUT):
	mkdir -p "$@"

$(REF).fai: $(REF)
	command -v "$(SAMTOOLS)" >/dev/null || { echo "Required command not found: $(SAMTOOLS)" >&2; exit 1; }
	"$(SAMTOOLS)" faidx "$(REF)"

$(WEEK07_VCF): $(WEEK07_BAM) $(WEEK07_BAM).bai $(REF) $(REF).fai
	$(MAKE) -C ../week07 vcf RUN="$(WEEK07_RUN)" REF="$(abspath $(REF))" BAM="$(abspath $(WEEK07_BAM))" THREADS="$(THREADS)"

$(WEEK07_VCF).csi: $(WEEK07_VCF)
	@if [ ! -s "$@" ]; then
		command -v "$(BCFTOOLS)" >/dev/null || { echo "Required command not found to index the week07 VCF: $(BCFTOOLS)" >&2; exit 1; }
		"$(BCFTOOLS)" index -f "$<"
	fi

$(OUT)/ERR985463.vcf.gz: $(WEEK07_VCF) | $(OUT) check-tools
	@set -euo pipefail
	tmp="$@.tmp.vcf.gz"
	trap 'rm -f "$$tmp" "$$tmp.csi" "$$tmp.samples"' EXIT
	printf '%s\n' "$(WEEK07_RUN)" > "$$tmp.samples"
	"$(BCFTOOLS)" reheader -s "$$tmp.samples" -o "$$tmp" "$<"
	"$(BCFTOOLS)" index -f "$$tmp"
	mv "$$tmp" "$@"
	mv "$$tmp.csi" "$@.csi"
	rm -f "$$tmp.samples"
	trap - EXIT

define SAMPLE_CALL_RULE
$(OUT)/$(1).vcf.gz: ../week05/results/$(1)/$(1).bam ../week05/results/$(1)/$(1).bam.bai $(REF) $(REF).fai | $(OUT) check-tools
	@set -euo pipefail
	tmp="$$@.tmp.vcf.gz"
	raw="$$$$tmp.raw.vcf.gz"
	samples="$$$$tmp.samples"
	trap 'rm -f "$$$$tmp" "$$$$tmp.csi" "$$$$raw" "$$$$raw.csi" "$$$$samples"' EXIT
	"$(BCFTOOLS)" mpileup --threads "$(THREADS)" --annotate FORMAT/DP,FORMAT/AD,FORMAT/ADF,FORMAT/ADR -Ou -f "$(REF)" "$$<" \
		| "$(BCFTOOLS)" call --threads "$(THREADS)" --ploidy 1 --annotate FORMAT/GQ -mv -Oz -o "$$$$raw"
	printf '%s\n' "$(1)" > "$$$$samples"
	"$(BCFTOOLS)" reheader -s "$$$$samples" -o "$$$$tmp" "$$$$raw"
	"$(BCFTOOLS)" index -f "$$$$tmp"
	mv "$$$$tmp" "$$@"
	mv "$$$$tmp.csi" "$$@.csi"
	rm -f "$$$$raw" "$$$$samples"
	trap - EXIT
endef

$(foreach run,$(filter-out $(WEEK07_RUN),$(RUNS)),$(eval $(call SAMPLE_CALL_RULE,$(run))))

$(MERGED): $(SAMPLE_VCFS) | check-tools
	@set -euo pipefail
	samples="$(words $(RUNS))"
	distinct="$(words $(sort $(RUNS)))"
	[[ "$$samples" -ge 3 && "$$samples" -eq "$$distinct" ]] || { echo "RUNS must contain at least three distinct samples" >&2; exit 1; }
	"$(BCFTOOLS)" merge --threads "$(THREADS)" -Oz -o "$@" $(SAMPLE_VCFS)
	"$(BCFTOOLS)" index -f "$@"
	"$(BCFTOOLS)" query -l "$@" | awk 'END {if (NR < 3) exit 1}'

$(STATS): $(MERGED) | check-tools
	"$(BCFTOOLS)" stats "$<" > "$@"

$(GFF): | $(OUT)
	@set -euo pipefail
	command -v "$(CURL)" >/dev/null || { echo "Required command not found: $(CURL)" >&2; exit 1; }
	command -v gzip >/dev/null || { echo "Required command not found: gzip" >&2; exit 1; }
	tmp="$@.tmp.gz"
	trap 'rm -f "$$tmp" "$@.tmp"' EXIT
	"$(CURL)" --fail --location --retry 3 "$(GFF_URL)" -o "$$tmp"
	gzip -dc "$$tmp" > "$@.tmp"
	test -s "$@.tmp"
	mv "$@.tmp" "$@"
	rm -f "$$tmp"
	trap - EXIT

$(CSQ_GFF): $(GFF) gff_to_csq.py | check-gff-tools
	"$(PYTHON)" gff_to_csq.py "$(GFF)" "$@"

$(ANNOTATED): $(MERGED) $(CSQ_GFF) $(REF) | check-tools
	"$(BCFTOOLS)" csq --local-csq --ncsq 40 -f "$(REF)" -g "$(CSQ_GFF)" -Ov -o "$@" "$(MERGED)"

$(EFFECTS): $(ANNOTATED) $(GFF) annotate_coding_variants.py | check-gff-tools
	"$(PYTHON)" annotate_coding_variants.py --fasta "$(REF)" --gff "$(GFF)" --vcf "$(ANNOTATED)" --sites "$(SITES)" --output "$@"

$(IGV_TRACK): $(WEEK07_VCF) $(REF) $(GFF) annotate_coding_variants.py
	command -v "$(PYTHON)" >/dev/null || { echo "Required command not found: $(PYTHON)" >&2; exit 1; }
	"$(PYTHON)" annotate_coding_variants.py --fasta "$(REF)" --gff "$(GFF)" --vcf "$(WEEK07_VCF)" --sites "$(SITES)" --bed-output "$@"

igv: $(WEEK07_BAM) $(WEEK07_BAM).bai $(WEEK07_VCF) $(WEEK07_VCF).csi $(REF) $(REF).fai $(GFF) $(IGV_TRACK)
	command -v "$(IGV)" >/dev/null || { echo "Required command not found: $(IGV)" >&2; exit 1; }
	"$(IGV)" -g "$(REF)" "$(WEEK07_BAM)" "$(WEEK07_VCF)" "$(GFF)" "$(IGV_TRACK)"

clean:
	rm -rf -- "$(OUT)"
