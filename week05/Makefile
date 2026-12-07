SHELL := /bin/bash
.DELETE_ON_ERROR:

RUN ?= ERR985463
REF ?= genome.fasta
REF_URL ?= https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/900/157/325/GCF_900157325.1_3A1/GCF_900157325.1_3A1_genomic.fna.gz
OUT ?= results/$(RUN)
THREADS ?= 4
COVERAGE ?= 10
N ?=
N_MAX ?= 1000000
READ_LENGTH ?=
GENOME_SIZE ?=

CURL ?= curl
PREFETCH ?= prefetch
FASTQ_DUMP ?= fastq-dump
VDB_DUMP ?= vdb-dump
BWA ?= bwa
SAMTOOLS ?= samtools
IGV ?= igv

READ1 := $(OUT)/$(RUN)_1.fastq
READ2 := $(OUT)/$(RUN)_2.fastq
SRA_DIR := $(OUT)/sra
SRA_FILE := $(SRA_DIR)/$(RUN)/$(RUN).sra
BAM := $(OUT)/$(RUN).bam
BAI := $(BAM).bai
FLAGSTAT := $(OUT)/$(RUN).flagstat.txt
IDXSTAT := $(OUT)/$(RUN).idxstats.txt
COVERAGE_REPORT := $(OUT)/$(RUN).coverage.txt
DEPTH_REPORT := $(OUT)/$(RUN).depth-summary.txt
BWA_INDEX := $(REF).bwt

.PHONY: help all genome reads estimate index align stats igv clean check-tools

help:
	@echo "Targets:"
	@echo "  make all       Download genome/read data, align with BWA, and report results"
	@echo "  make genome    Download and decompress the reference FASTA"
	@echo "  make reads     Download and limit the paired FASTQ reads"
	@echo "  make estimate  Print the estimated spot count for the requested coverage"
	@echo "  make index     Build the BWA genome index"
	@echo "  make align     Create a sorted BAM file"
	@echo "  make stats     Run SAMtools flagstat, idxstats, coverage, and depth reports"
	@echo "  make igv       Open the BAM and reference in IGV"
	@echo "  make clean     Remove generated results and indexes"
	@echo ""
	@echo "Variables: RUN=$(RUN) REF=$(REF) COVERAGE=$(COVERAGE) N=$(if $(N),$(N),estimated) THREADS=$(THREADS)"

all: $(BAM) $(BAI) $(FLAGSTAT) $(IDXSTAT) $(COVERAGE_REPORT) $(DEPTH_REPORT)

check-tools:
	@set -euo pipefail; \
	for tool in "$(CURL)" "$(PREFETCH)" "$(FASTQ_DUMP)" "$(VDB_DUMP)" "$(BWA)" "$(SAMTOOLS)" ; do \
		command -v "$$tool" >/dev/null || { echo "Required command not found: $$tool" >&2; exit 1; }; \
	done

$(OUT):
	mkdir -p "$@"

$(REF):
	@set -euo pipefail
	@if [[ -s "$@" ]]; then exit 0; fi
	@mkdir -p "$(@D)"
	@tmp="$@.tmp"; trap 'rm -f "$$tmp"' EXIT; \
	"$(CURL)" --fail --location --retry 3 "$(REF_URL)" | gzip -dc > "$$tmp"; \
	test -s "$$tmp"; mv "$$tmp" "$@"; trap - EXIT

genome: $(REF)

$(SRA_FILE): | $(OUT) check-tools
	@set -euo pipefail
	@if [[ -s "$@" ]]; then exit 0; fi
	@mkdir -p "$(SRA_DIR)"
	@"$(PREFETCH)" --max-size 2G -O "$(SRA_DIR)" "$(RUN)"
	@test -s "$@" || { echo "SRA archive not created: $@" >&2; exit 1; }

estimate:
	@set -euo pipefail; \
	read_length='$(READ_LENGTH)'; \
	if [[ -z "$$read_length" && -f "$(READ1)" ]]; then read_length=$$(awk 'NR==2{print length($$0);exit}' "$(READ1)"); fi; \
	if [[ -z "$$read_length" && -f "$(SRA_FILE)" ]]; then read_length=$$("$(VDB_DUMP)" "$(SRA_FILE)" -C READ_LEN -R 1 2>/dev/null | awk '{for(i=1;i<=NF;i++) if($$i~/^[0-9]+$$/ && $$i>m)m=$$i} END{print m}'); fi; \
	[[ "$$read_length" =~ ^[1-9][0-9]*$$ ]] || { echo "Could not determine read length" >&2; exit 1; }; \
	genome_size='$(GENOME_SIZE)'; \
	if [[ -z "$$genome_size" ]]; then \
		if [[ -f "$(REF).fai" ]]; then genome_size=$$(awk -F '\t' '{s+=$$2} END{print s}' "$(REF).fai"); else genome_size=$$(awk '/^>/{next}{gsub(/[[:space:]]/,\"\");s+=length($$0)}END{print s}' "$(REF)"); fi; \
	fi; \
	[[ "$$genome_size" =~ ^[1-9][0-9]*$$ ]] || { echo "Could not determine genome size" >&2; exit 1; }; \
	[[ "$(COVERAGE)" =~ ^[1-9][0-9]*$$ ]] || { echo "COVERAGE must be positive" >&2; exit 1; }; \
	spots=$$((($(COVERAGE) * genome_size + 2 * read_length - 1) / (2 * read_length))); \
	[[ "$$spots" -le "$(N_MAX)" ]] || { echo "Estimated N=$$spots exceeds N_MAX=$(N_MAX)" >&2; exit 1; }; \
	echo "N=$$spots spots (paired reads); genome=$$genome_size bp; read length=$$read_length bp; coverage=$(COVERAGE)x"

$(READ1) $(READ2) &: $(SRA_FILE) $(REF) | check-tools
	@set -euo pipefail; \
	read_length='$(READ_LENGTH)'; \
	if [[ -z "$$read_length" ]]; then read_length=$$(awk 'NR==2{print length($$0);exit}' "$(READ1)" 2>/dev/null || true); fi; \
	if [[ -z "$$read_length" ]]; then read_length=$$("$(VDB_DUMP)" "$(SRA_FILE)" -C READ_LEN -R 1 2>/dev/null | awk '{for(i=1;i<=NF;i++) if($$i~/^[0-9]+$$/ && $$i>m)m=$$i} END{print m}'); fi; \
	[[ "$$read_length" =~ ^[1-9][0-9]*$$ ]] || { echo "Could not determine read length" >&2; exit 1; }; \
	genome_size='$(GENOME_SIZE)'; \
	if [[ -z "$$genome_size" ]]; then \
		if [[ -f "$(REF).fai" ]]; then genome_size=$$(awk -F '\t' '{s+=$$2} END{print s}' "$(REF).fai"); else genome_size=$$(awk '/^>/{next}{gsub(/[[:space:]]/,\"\");s+=length($$0)}END{print s}' "$(REF)"); fi; \
	fi; \
	[[ "$$genome_size" =~ ^[1-9][0-9]*$$ ]] || { echo "Could not determine genome size" >&2; exit 1; }; \
	spots='$(N)'; \
	if [[ -z "$$spots" ]]; then spots=$$((($(COVERAGE) * genome_size + 2 * read_length - 1) / (2 * read_length))); fi; \
	[[ "$$spots" =~ ^[1-9][0-9]*$$ ]] || { echo "N must be positive" >&2; exit 1; }; \
	[[ "$$spots" -le "$(N_MAX)" ]] || { echo "Estimated N=$$spots exceeds N_MAX=$(N_MAX)" >&2; exit 1; }; \
	echo "Estimated N=$$spots paired-end spots (genome=$$genome_size bp, reads=$$read_length bp, target=$(COVERAGE)x)" >&2; \
	"$(FASTQ_DUMP)" --split-files --skip-technical -X "$$spots" -O "$(OUT)" "$(SRA_FILE)"; \
	test -s "$(READ1)" && test -s "$(READ2)"

reads: $(READ1) $(READ2)

$(BWA_INDEX): $(REF) | check-tools
	"$(BWA)" index "$(REF)"

index: $(BWA_INDEX)

$(REF).fai: $(REF) | check-tools
	"$(SAMTOOLS)" faidx "$(REF)"

$(BAM): $(READ1) $(READ2) $(BWA_INDEX) | check-tools
	@set -euo pipefail; \
	tmp="$@.tmp"; \
	trap 'rm -f "$$tmp"' EXIT; \
	"$(BWA)" mem -t "$(THREADS)" "$(REF)" "$(READ1)" "$(READ2)" \
		| "$(SAMTOOLS)" sort -@ "$(THREADS)" -o "$$tmp" -; \
	mv "$$tmp" "$@"; \
	trap - EXIT

align: $(BAM)

$(BAI): $(BAM)
	"$(SAMTOOLS)" index "$<"

$(FLAGSTAT): $(BAM) | check-tools
	"$(SAMTOOLS)" flagstat -@ "$(THREADS)" "$<" > "$@"

$(IDXSTAT): $(BAM) $(BAI) | check-tools
	"$(SAMTOOLS)" idxstats "$<" > "$@"

$(COVERAGE_REPORT): $(BAM) $(BAI) | check-tools
	"$(SAMTOOLS)" coverage "$<" > "$@"

$(DEPTH_REPORT): $(BAM) $(BAI) | check-tools
	@set -euo pipefail; \
	"$(SAMTOOLS)" depth -aa "$<" | awk '{sum+=$$3;n++;if(n==1||$$3<min)min=$$3;if($$3>max)max=$$3;if($$3==0)zeros++} END{printf "bases=%d\nmean_depth=%.6f\nmin_depth=%d\nmax_depth=%d\nzero_coverage_bases=%d\nzero_coverage_percent=%.6f\n",n,sum/n,min,max,zeros,100*zeros/n}' > "$@"

stats: $(FLAGSTAT) $(IDXSTAT) $(COVERAGE_REPORT) $(DEPTH_REPORT)

igv: $(BAM) $(BAI) $(REF).fai
	@"$(IGV)" -g "$(REF)" "$(BAM)"

clean:
	@set -euo pipefail
	@rm -rf -- "$(OUT)"
	@rm -f "$(REF).bwt" "$(REF).amb" "$(REF).ann" "$(REF).pac" "$(REF).sa" "$(REF).fai"
