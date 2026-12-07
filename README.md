# BMMB 852: Applied Bioinformatics

This is the public repository for my work in BMMB 852: Applied Bioinformatics at Penn State University, Fall 2026.

## Weeks 7–10: Initial file construction

I batched these assignments together. I told VSCode’s Copilot Fusion agent that:

I have 4 assignments to complete. The assignments are in assignments.txt under the headings week07/, week08/, etc., which correspond to the directories below the current directory where the respective Makefiles and READMEs are located. For each assignment, edit the corresponding Makefile to perform the required instructions and the corresponding README to explain the steps to reproduce the Makefile. Then send the Makefiles and READMEs to another LLM model to verify the Makefiles work properly and the READMEs record the steps accurately. Send the files to another LLM model two more times.

MAI-Code-2-Flash and GPT-6-Luna were used to complete the instructions.

## Editing the files
After making changes to week 5, I then returned to these assignments to update and verify them.

### Week 7

I told VSCode’s Copilot Fusion agent that:

I've made changes to ../week05. Update the Makefile and README in this directory to accurately utilize the output of ../week05 and reflect the steps performed. Use https://data.biostarhandbook.com/make/bcftools.2026.mk as a guide, but do not replicate it. Make sure the Makefile performs these steps:
1. Ensure that you get at least `10x` coverage of the genome.
2. Call variants and create a `VCF` file.
3. Run a statistics report on the `VCF` file.
4. Visualize the `VCF` file in IGV.

Be sure the README includes the following information:
1. How many variants were called?
2. What kinds of variants are present?
3. Which calls look like true variants, and which look like errors?
4. Are the calls supported by the alignments?
5. The commands needed to run the `Makefile`
6. A screenshot of the `VCF` file in IGV.

It updated the Makefile and README to use the actual week05 BAM, check nominal 10x coverage, call haploid variants, generate VCF statistics and depth reports, and open the tracks in IGV.

The run passed the 10x nominal check and called 31 candidates: 26 SNPs and 5 insertions. Measured mean aligned depth is 9.874x, which the README distinguishes from nominal coverage. Outputs: VCF, stats, and depth summary.

### Week 8

I told VSCode’s Copilot Fusion agent that:

I've edited ../week05/ and ../week07/. Update the Makefile and README in this directory to accurately utilize the output of ../week05/ and ../week07/ and reflect the steps performed. Make sure the Makefile generates a multisample VCF file, using at least three samples, based on the genome you selected, then annotate a few of the variants to try to tell what effect the change has on the protein. Be sure the Makefile performs these steps:
1. Select a few variants that fall in a coding sequence. If the `VCF` has none, choose a different sample.
2. Predict the effect of each variant either by eye or with a software tool.
3. Record the reference codon, the alternate codon, and the amino acid change. Use the genetic code for your organism.

Be sure the README includes the following information:
1. Which variants did you annotate, and which gene does each one fall in?
2. For each variant, what is the reference codon, the alternate codon, and the amino acid change?
3. The commands needed to run the `Makefile`.
4. A screenshot of one variant lined up with the translated coding sequence in IGV.
5. The software output for that variant.

Ensure the README has GitHub-style Markdown formatting. Make sure the EOL sequence is LF.

It updated the Makefile to use week05’s .bam paths, reuse and reheader week07’s ERR985463 VCF, call the other two samples, and require at least three distinct samples before merging. It downloads and converts the matching GFF, runs bcftools csq, and writes codon and amino-acid results using the organism’s genetic code. The helpers are gff_to_csq.py and annotate_coding_variants.py.

The README documents the run commands, three CDS variants, their codons and amino-acid changes, and verified bcftools csq output. All changed source and documentation files use LF endings.

Validation: the Makefile dry-run and whitespace checks passed. I tested GFF conversion, consequence annotation, and the codon report with bcftools 1.22; a temporary three-sample merge verified the output structure. I did not run the real cohort end-to-end because week05 BAMs for ERR985462 and ERR985464 are not present.

Screenshot limitation: the README links the existing IGV screenshot, but it does not show a translated amino-acid track. I noted that limitation rather than presenting it as compliant; a new IGV capture is still needed for that requirement.

I then asked the agent to include a translated amino-acid track in the IGV output. It added a translated-codon BED track to Makefile and documented it in README.md. make -C week08 igv is configured to open the track alongside the reference, BAM, VCF, and GFF. The generated track contains 384 codons, including labels for all three selected variant effects.

The Makefile dry-run and LF/whitespace checks passed. I couldn’t run the Make target here because bcftools is unavailable; I generated and checked the BED directly instead. IGV didn’t open a visible window, so the README notes that its existing screenshot predates the new track.

I then asked the agent to make it so that you can run the Make target and open in IGV. I then asked the agent to verify that the Makefile runs accurately and the README reflects the steps to build it. Verification passed for the Makefile dry-run: all resolves to three samples—calls for ERR985462 and ERR985464, reheaders the week07 ERR985463 VCF, then merges, annotates, and generates the IGV track. The IGV target also dry-runs correctly, and its earlier real run logged all tracks loading.

It clarified upstream prerequisites in the README; both it and the Makefile pass whitespace checks and use LF endings.

The full cohort build is not verified: bcftools is unavailable, the ERR985462 and ERR985464 BAMs are missing, and no cohort VCF exists yet. The README also notes that its embedded IGV screenshot predates the translation track.

I then asked the agent to verify the full cohort build, and update the README to use the igv-results PNG file. The full cohort build completed successfully with three samples: ERR985462, ERR985463, and ERR985464. It produced the cohort VCF, stats, annotated VCF, and effects report. The selected variants retain their expected codon and consequence annotations in protein-effects.tsv.

It updated the Makefile to use bcftools csq --local-csq: haplotype-aware mode aborted on an overlapping deletion in ERR985464. Local mode completed, with a non-fatal padding warning at that site. The README now embeds igv-results.PNG and describes its overview-scale view.

Rerun note: system bcftools is missing here, so it used a temporary local bcftools 1.22 binary for the successful build and removed it afterward. Install bcftools before rerunning make -C week08 all. The Makefile and README pass whitespace checks and use LF endings.

### Week 9

I told VSCode’s Copilot Fusion agent that:

I've edited ../week05/, ../week07/, and ../week08/. Update the Makefile and README in this directory to accurately utilize the output of these directories and reflect the steps performed. Make sure the Makefile automates the creation of a VCF file from ../week07/ with a design file so that it can be automatically run on multiple samples. Use the BioProject connected to the sample analyzed in the other directories. Target 10 samples; keep the read count small but coverage high enough to reasonably detect variants. Do not install tools automatically. The following tools are installed in the 'bioinfo' pixi environment, which should be active, by default, and do not need to be documented:
1. make
2. bwa
3. bcftools
4. samtools
5. trimmomatic
6. sra-tools
7. fastqc
8. seqkit
9. fastp
10. parallel
11. csvtk
12. wget
13. nbci-datasets-cli
14. ucsc-bedgraphtobigwig
15. bedtools
16. jq
17. python 3.12
18. biopython 1.86
19. bio

Document all other tools used. Be sure the Makefile performs these steps:
1. Ensure that you can call variants for a single sample.
2. Create a `design.csv` based on the BioProject. The `design.csv` file should be a valid design file for the workflow.
3. Add a `batch` target that reads `design.csv` and launches the workflow.
4. Merge all variant calls into a single VCF file.

Run the pipeline from the bioinfo pixi environment.

Be sure the README includes the following information:
1. Summarize the bioproject: how many samples, what the project was about etc.
2. Describe how to run the workflow, ensure that it can be reproduced by a reviewer.
3. Visualize the results in IGV or and summarize a few findings that seem relevant.

Ensure the README has GitHub-style Markdown formatting. Make sure the EOL sequence is LF.

It updated the Makefile, README.md, and design.csv.

The design selects ten TaxID 837 runs. The workflow reuses week05 alignment and week07 variant calling, reheaders calls to sample IDs, then merges them and writes cohort statistics. The README documents the project, reproduction steps, coverage assumptions, and IGV findings from the earlier week07/week08 results.

Validation: design validation, Makefile parsing, LF-only line endings, and git diff --check passed. The complete workflow ran successfully in the existing bioinfo Pixi environment using --as-is; no packages were installed or updated. All ten samples passed the 10x nominal-coverage check. The merged VCF contains ten named samples and 77,652 records: 75,453 SNPs and 2,199 indels (Ts/Tv 3.43). Outputs are cohort.vcf.gz and cohort.vcf.stats.txt. It fixed the output-path propagation issue found during the first run, verified the per-sample BAMs and VCF indexes, and updated the README with the cohort findings. Requested files remain LF-only. bcftools emitted an MQ header sanity warning, but the workflow completed successfully.

I then asked the agent:

Does the design file contain all the metadata needed for the analysis, and is it processed using `parallel` to automate the run on all samples? Ensure the design file follows these rules:
1. Each row should be unique
2. Each column must encode a single characteristic
3. Values should be alphanumeric, with no spaces or special characters (`_` and `-` are allowed)
4. Text values should not start with numbers: use `A2`, not `2A`

Also, `batch` should run itself in parallel for each sample.

Answer: Yes. design.csv now includes the BioSample ID, run accession, organism, taxon, layout, read length, reference label, and coverage for each sample. Its ten rows are unique, and the text values follow the naming rules. The reference file itself remains configured through REF.
batch now uses GNU parallel (four samples concurrently by default) to launch one worker per design row. I ran both the full workflow and the single-sample target in the existing Pixi environment; both succeeded without installing packages. The merged VCF contains all ten BioSample IDs, and the cohort summary reports 77,652 records.
It updated the Makefile and README.md, and verified the design constraints and whitespace.

### Week 10
I told VSCode’s Copilot Fusion agent that:

I've edited ../week05/, ../week07/, ../week08/, and ../week09/. Update the Makefile and README in this directory to accurately utilize the output of these directories and reflect the steps performed. The Makefile should adapt the workflow from ../week09/ to produce peak calls for ChIP-Seq or ATAC-seq data. The input should be a BioProject with ChIP-seq or ATAC-seq reads for the genome you have been using. The project should have at least two replicates in both groups. You should:
1.	Replace the variant-calling step from ../week09/Makefile with peak calling.
2.	Create a design.csv describing the samples and their groups. Ensure the design file follows these rules:
a.	Each row should be unique
b.	Each column must encode a single characteristic
c.	Values should be alphanumeric, with no spaces or special characters (`_` and `-` are allowed)
d.	Text values should not start with numbers: use `A2`, not `2A`
3.	Generate peak calls for each sample. Ensure both background samples and condition are processed appropriately.
4.	Load the coverage tracks and the peak files in IGV and compare the calls within each replicate group.

Run the pipeline from the bioinfo pixi environment.

Be sure the README includes the following information:
1.	Summarize the project: the assay, the organism, how many samples, and what the control and the condition are.
2.	Describe how to run the workflow so a reviewer can reproduce it.
3.	How many peaks were called in each sample?
4.	How consistent are the peak calls within replicates? Show one region where the replicates agree and one region where they do not.
5.	Include screenshots of both regions from IGV.

Ensure the README has GitHub-style Markdown formatting. Make sure the EOL sequence is LF.

The completed pipeline run succeeded in the bioinfo Pixi environment. The results/ directory contains all six sorted BAMs and indexes, six coverage tracks, and six peak files. Design/tool validation passes; the README has LF endings, the results, and working links to both screenshots. It found and fixed a Makefile issue during the final check: it could repeat expensive work on reruns.
