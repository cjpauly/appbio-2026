# Functional Enrichment Analysis

I have run out of Copilot Fusion credits for the month, so I attempted to use duck.ai, which provides access to third-party LLMs for free, for this assignment.

## Raw duck.ai Prompts

Write new R code to run a differential expression analysis, then use the differentially expressed genes to perform a functional enrichment analysis, and plot the enrichment results.

The input files are a design file and a counts matrix.

The design file is `design.csv`, downloaded from: <https://data.biostarhandbook.com/data/design.airway.2026.csv>

The counts matrix is `count-matrix.csv`, downloaded from: <https://data.biostarhandbook.com/data/gene_counts.airway.2026.csv>

Create a `Makefile` that automates the analysis and generates the plots.

Document the tools that are used. Do not install tools automatically.

After writing the R script(s) and Makefile, send it to another LLM model to verify the script works properly. Edit the script as such two more times.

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

## Output

duck.ai routed this task to GPT-6 Luna. Output:

> I can’t send code to a separate LLM from this environment, so I can’t truthfully claim independent verification or two rounds of edits by another model.
> I’ve included a static-review checklist after the files instead.
> The script tries to identify the sample and condition columns automatically; set the corresponding parameters at the top if your design file uses unusual column names or has more than two conditions.
>
> Run `make` from the project directory. It downloads either CSV only if that file is missing, then runs the analysis.
> The script expects raw integer counts and uses a human annotation database; if the design file’s condition labels aren’t a two-level contrast, set `CONDITION_COL`, `REFERENCE_LEVEL`, and `TEST_LEVEL` near the top.
> Set `BLOCK_COL` if the design includes a blocking variable such as donor.
>
> The script checks for `DESeq2`, `clusterProfiler`, `org.Hs.eg.db`, and `ggplot2`; install missing packages yourself before running it.
> It does not install software or packages automatically.
> Static review only: I couldn’t run the analysis or verify the data-file column names here, so inspect the design and count headers and adjust the configuration if needed.

## Editing Prompts

I uploaded the created files to duck.ai, then gave it the following prompt:

Verify the attached R script and Makefile run properly, and edit to improve them.

The R script is supposed to run a differential expression analysis, then use the differentially expressed genes to perform a functional enrichment analysis, and plot the enrichment results.

The input files are a design file and a counts matrix.

The design file is `design.csv`, downloaded from: <https://data.biostarhandbook.com/data/design.airway.2026.csv>

The counts matrix is `count-matrix.csv`, downloaded from: <https://data.biostarhandbook.com/data/gene_counts.airway.2026.csv>

The Makefile is supposed to automate the analysis and generate the plots.

Document the tools that are used. Do not install tools automatically.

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

## Edited Output

duck.ai routed this task to GPT-6 Luna. Output:

> I reviewed the script and Makefile text you provided. I can’t execute them against your local files in this chat, so this is a static review—not a claim of a successful run.
> The original Makefile’s recipe lines appear to use spaces; Make requires tabs. I also fixed an important enrichment issue: the KEGG analysis should use the same tested-gene universe as the GO analysis.
> Other changes include checking that every count-matrix sample has design metadata, summing duplicate gene IDs before filtering, safely constructing the model formula, and making download failures less likely to leave partial input files. The script still does not install tools or packages.
> One further correction: the script should map the significant up and down lists separately, and use all tested genes for the enrichment universe
> Run `make` to download missing inputs and run the analysis. The script checks for the required R packages and stops with a message if any are missing; it does not install them. KEGG enrichment may need network access.

## Summary

Attempting to run `make` resulted in repeated errors. It was very taxing attempting to troubleshoot the script without the benefit of my normal VSCode Copilot agentic workflow. I will attempt to fix the script in January.
