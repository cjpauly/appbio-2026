SHELL := /bin/bash
DB ?= NCBI
XRR ?= ERR985463
HUM_NAME ?= Porphyromonas_gingivalis_3A1
N ?= 100000
THREADS ?= 4
BROWSER ?= xdg-open
DATA_DIR := $(DB)
RAW_DIR := $(DATA_DIR)/fastq
TRIM_DIR := $(DATA_DIR)/trimmed
QC_DIR := $(DATA_DIR)/fastqc
ADAPTERS ?= adapters/TruSeq3-PE.fa

.PHONY: all count download fastqc trim trimmed-fastqc open-fastqc

all: count open-fastqc

$(ADAPTERS):
	mkdir -p "$(@D)"
	printf '%s\n' '>PrefixPE/1' 'TACACTCTTTCCCTACACGACGCTCTTCCGATCT' '>PrefixPE/2' 'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT' > "$@"

count:
	mkdir -p $(DATA_DIR)
	set -o pipefail; esearch -db sra -query '$(XRR)' | efetch -format runinfo | awk -F, 'NR==1 { for (i=1; i<=NF; i++) { sub(/\r$$/, "", $$i); if ($$i == "spots") spots=i; if ($$i == "spots_with_mates") mates=i } next } NR==2 { found=1; if (!spots || !mates || $$spots !~ /^[0-9]+$$/ || $$mates !~ /^[0-9]+$$/) { print "Missing or invalid spots fields in SRA run info" > "/dev/stderr"; exit 1 } print "Total reads:", $$spots + $$mates } END { if (!found) { print "No run info row found" > "/dev/stderr"; exit 1 } }' | tee $(DATA_DIR)/total_reads.txt

download:
	mkdir -p $(RAW_DIR)
	fasterq-dump --split-files --outdir $(RAW_DIR) $(XRR)
	for f in $(RAW_DIR)/$(XRR)*.fastq; do \
		[ -e "$$f" ] || continue; \
		mv "$$f" "$${f/$(XRR)/$(HUM_NAME)}"; \
	done
	for f in $(RAW_DIR)/$(HUM_NAME)*.fastq; do \
		[ -e "$$f" ] || continue; \
		seqkit head -n $(N) "$$f" -o "$$f.tmp" || exit $$?; \
		mv "$$f.tmp" "$$f"; \
	done

fastqc: download
	mkdir -p $(QC_DIR)
	fastqc --outdir $(QC_DIR) $(RAW_DIR)/$(HUM_NAME)*.fastq

trim: download $(ADAPTERS)
	mkdir -p $(TRIM_DIR)
	@if [ -f $(RAW_DIR)/$(HUM_NAME)_1.fastq ] && [ -f $(RAW_DIR)/$(HUM_NAME)_2.fastq ]; then \
		trimmomatic PE -threads $(THREADS) -phred33 $(RAW_DIR)/$(HUM_NAME)_1.fastq $(RAW_DIR)/$(HUM_NAME)_2.fastq \
		$(TRIM_DIR)/$(HUM_NAME)_1.paired.fastq $(TRIM_DIR)/$(HUM_NAME)_1.unpaired.fastq \
		$(TRIM_DIR)/$(HUM_NAME)_2.paired.fastq $(TRIM_DIR)/$(HUM_NAME)_2.unpaired.fastq \
		ILLUMINACLIP:$(ADAPTERS):2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36; \
	else \
		trimmomatic SE -threads $(THREADS) -phred33 $(RAW_DIR)/$(HUM_NAME).fastq $(TRIM_DIR)/$(HUM_NAME).trimmed.fastq \
		ILLUMINACLIP:$(ADAPTERS):2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36; \
	fi

trimmed-fastqc: trim
	mkdir -p $(QC_DIR)
	fastqc --outdir $(QC_DIR) $(TRIM_DIR)/*.fastq

open-fastqc: fastqc trimmed-fastqc
	@reports=(); \
	while IFS= read -r report; do reports+=("$$report"); done < <(find "$(QC_DIR)" -maxdepth 1 -type f -name '*_fastqc.html' -print | sort); \
	if [ "$${#reports[@]}" -eq 0 ]; then \
		printf 'No FastQC HTML reports found in %s\n' "$(QC_DIR)" >&2; exit 1; \
	fi; \
	printf 'Available FastQC reports:\n'; \
	for ((i=0; i<$${#reports[@]}; i++)); do printf '%d) %s\n' "$$((i+1))" "$${reports[i]}"; done; \
	while true; do \
		read -r -p 'Enter report numbers separated by spaces or commas, or "all": ' choice || exit 1; \
		selected=(); \
		valid=1; \
		if [ "$$choice" = all ]; then \
			for ((i=0; i<$${#reports[@]}; i++)); do selected[i]=1; done; \
		else \
			choice=$${choice//,/ }; \
			read -r -a selections <<< "$$choice"; \
			if [ "$${#selections[@]}" -eq 0 ]; then valid=0; fi; \
			for selection in "$${selections[@]}"; do \
				if [[ ! "$$selection" =~ ^[0-9]+$$ ]]; then valid=0; break; fi; \
				index=$$((10#$$selection)); \
				if [ "$$index" -lt 1 ] || [ "$$index" -gt "$${#reports[@]}" ]; then valid=0; break; fi; \
				selected[$$((index-1))]=1; \
			done; \
		fi; \
		if [ "$$valid" -eq 1 ]; then break; fi; \
		printf 'Invalid selection; enter one or more listed numbers, or "all".\n' >&2; \
	done; \
	for ((i=0; i<$${#reports[@]}; i++)); do \
		[ -n "$${selected[i]}" ] || continue; \
		report=$${reports[i]}; \
		if command -v "$(BROWSER)" >/dev/null 2>&1; then \
			$(BROWSER) "$$report" || exit $$?; \
		elif [ "$(BROWSER)" = xdg-open ] && command -v cmd.exe >/dev/null 2>&1 && command -v wslpath >/dev/null 2>&1; then \
			cmd.exe /c start "" "$$(wslpath -w "$$report")" || exit $$?; \
		else \
			printf 'Cannot open FastQC report: browser command "%s" is unavailable\n' "$(BROWSER)" >&2; exit 1; \
		fi; \
	done
