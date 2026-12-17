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

1. Look at a wide region (millions of bases wide). Do the groups express differently at a large scale?

![Full genome view](images/igv_wide.png)

The two groups do not appear to be markedly different in expression across the whole genome.

2. Zoom in and navigate across the genome. How consistent are the replicates within a group?

![Zoomed in](images/igv_zoom.png)

I've selected a region with high levels of expression. You can see that the four replicates are very similar.

3. Find a gene that is not expressed in any of the samples.

![Unexpressed gene](images/igv_noexpress.png)

4. Find a gene that is reliably expressed in all samples. What is its coverage in the two groups?

![Gene with reliable expression](images/igv_gene.png)

Coverage in the dexamethasone treatment group is markedly higher.

5. Can you visually exclude some of the transcripts of this gene as not expressed?

Yes, some of the expressed regions are longer in some tracks than others, indicating variable expression of transcripts.

6. Can you identify the transcripts that are reliably expressed?

Yes, many regions are expressed equally and with high coverage across all eight tracks.

7. Can you find a gene/transcript where the expression is clearly different between the two groups? What is the fold change?

![Differentially-expressed gene](images/igv_differentialexpression.png)

The fold change is ~3x in the dexamethasone group compared to controls.

8. Are the transcripts for this gene upregulated or downregulated?

They are upregulated in the treatment group.

9. How certain are you that the difference is not due to random variation?

This locus is more highly expressed in all four of the treatment group tracks than in any of the control group tracks. Multiple replicates suggest there is biological truth here.
