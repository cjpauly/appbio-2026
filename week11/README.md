# Evaluating Gene Expression

## Pre-work: Genome-based RNA-seq

RNA-Seq data was aligned with Hisat2 and gene-level counts were generated from curated data using the Makefile.

Use `make batch` to align and generate counts; use `make igv` to visualize the alignments. Do not have IGV create an index.

Makefile was modified slightly from that at <https://data.biostarhandbook.com/make/rnaseq.hisat.2026.mk>:

- `make all` previously did not construct BigWig files; it now calls `${BAM} ${BW} ${COUNTS}`.

- `make batch` now calls `index` first, then subsequently runs `make all`.

- `make igv` was changed to avoid relying on `nc`:

  ```text
  igv:
  	igv -g ${DIR}/${FASTA} ${DIR}/${GTF} \
  	    $$(parallel --colsep , --header : --jobs 1 \
  	        'echo ${DIR}/bw/{sample}.bw' < $(DESIGN))
  ```

Original script and curated data courtesy of Prof. Istvan Albert. Data originally comes from <https://doi.org/10.1371/journal.pone.0099625>.


## Visualization


