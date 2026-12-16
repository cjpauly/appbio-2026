# RNA-Seq Count Matrices

## Assignment

Salmon was used to generate transcript-level count estimates for individual samples. Each sample has a `quant.sf` file in its own directory under `rnaseq/counts/`.

The goal is to create transcript- and gene-level count matrices from these files. Each matrix includes gene IDs and gene names alongside its count rows.

### Deliverables

1. Combine the sample quantifications into a transcript-level count matrix.
2. Sum transcript counts by gene to create a gene-level count matrix.
3. Associate gene IDs and gene names with the rows in both matrices.

The finalized R script is in `src/`. It uses Bioconductor's `tximport` package.

### Raw Copilot Fusion Prompts

I have an assignment to complete. I have used the `salmon` software to generate transcript-level count matrices for individual samples.

Each sample has its own directory under `rnaseq/counts/`, and each directory has a `quant.sf` file.

The assignment is to build a single transcript-count matrix that represents all RNA-Seq measurements, where each row corresponds to a transcript and each column corresponds to a sample.

Your task is to write R scripts to generate two count matrices from transcript-level quantification.

You may want to use bioconductor-tximport to do this. This package should be installed in the `stats` pixi environment, which should be active.

If you use any tools that are not already installed in the `stats` environment, document them. Do not install tools automatically.

Specifically, you must write one or more R scripts that:

1. Combine the individual transcript counts from the `quant.sf` files into a single transcript-level count matrix.
2. Combine the transcript-level counts into a gene-level count matrix, AKA the sum of the transcript-level counts for all transcripts in a gene.
3. Ensure that both count matrices also have gene names associated with each row.

Run the R scripts from the `stats` pixi environment.

After writing the R scripts, send them to another LLM model to verify the scripts work properly. Edit the scripts as such two more times.

Once you are done, place the finalized scripts into the `src` subdirectory of the current directory. Explain how to run the scripts as well.

Some general rules for writing code:

1. Summarize what the program does at the start of the code.
2. List parameters for input, output, and other tunable values at the top of the script.
3. Write parameters in capital letters so it is obvious what the user ought to change.
4. Add a comment to each parameter that explains what it is for, and to each function that describes what it does.
5. After each step print messages to inform the user what is happening. Write these logging messages like so (including the hash prefix `#`):
  ```text
  # Loading gene counts from: results/gene_counts.csv
  ```
6. Plots should be generated in PDF format by default.


## Inputs

- Salmon quantifications: `rnaseq/counts/<sample>/quant.sf`
- GTF annotation: `rnaseq/gtf/GRCh38.chr16.annotation.gtf`

## Run the script

From the `week12` project root, with the `stats` Pixi environment active, run:

```bash
Rscript src/build_count_matrices.R
```

The script expects the input paths above relative to the project root and writes:

- `src/results/transcript_counts.csv`
- `src/results/gene_counts.csv`

R and Bioconductor's `tximport` must be installed in the active R environment. The script does not install dependencies and reports an error if `tximport` is unavailable.

## Implementation guidelines

- Summarize the program at the start of each script.
- List input, output, and tunable parameters at the top, using uppercase names and comments explaining each parameter.
- Comment each function to describe its purpose.
- Print a `#`-prefixed message after each step to report progress. For example:

  ```text
  # Loading gene counts from: results/gene_counts.csv
  ```

- Generate plots as PDF files by default.

## Challenges

The Copilot Fusion agent could not activate Pixi from a new shell or enter commands in the active Ubuntu shell. I ran the script in the active environment to verify its accuracy. The output directory was also updated to `src/results/` after the initial run.

## Editing - adding a Makefile wrapper around the R script

I forgot to write a Makefile controlling the R script. I told Copilot Fusion to: "Write a Makefile which wraps around src/build_count_matrices.R and controls parameter passing and workflow cleanup/execution. You can see what src/build_count_matrices.R is meant to do by consulting README.md"

Copilot Fusion changed the outputs to GNU Make grouped-target syntax (&:), then verified a clean build invoked the R script once and a subsequent build was a no-op.

You can now run the R script by itself or through the Makefile.
