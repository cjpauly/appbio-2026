# Evaluate RNA-Seq Simulations

## Raw Copilot Fusion Prompts

I have an assignment to complete. I have simulated RNA-Seq counts and used `edgeR` and `DESeq2` to run differential expression analyses on the simulated data.

The output files, `edger.csv` and `deseq2.csv`, contain a `status` column indicating whether each gene is `changed` or `unchanged`.

The `filter` column in these files indicate whether the gene passed the coverage filter: `pass` or `fail`. The files also contain the FDR-adjusted p-value.

The `status` and `filter` columns in `simulated_counts.csv` are the known simulation ground truth.

Some genes may not be detected simply there is not enough coverage for the feature.

Some genes may be misclassified because the background variability was too high and made the gene appear changed when it was not - or vice versa.

The assignment is to validate the results of these differential expression analyses.

Your task is to write code to `Makefile` in this directory that compares the known simulation ground truth with the differential expression results obtained from the simulated data.

We'd want to know whether the method is able to recover the known state from the simulated data.

Specifically, you must determine how many genes `edgeR` and `DESeq2` classified into each of the following categories:

1. *TP*: True positives - genes that were `changed` and have an `FDR < 0.05`
2. *FP*: False positives - genes that were `unchanged` yet have `FDR < 0.05`
3. *TN*: True negatives - genes that were `unchanged` and have `FDR >= 0.05`
4. *FN*: False negatives - genes that were `changed` yet have `FDR >= 0.05`

Write the code needed to calculate these values for `edgeR` and `DESeq2`, and compare them.

Come up with one (or more) scoring formula(s) that use these values to quantify the performance of `edgeR` and of `DESeq2` as a single number.

Additionally, select a few *FP* and *FN* genes and look at the data for those genes. Explain why `edgeR` and `DESeq2` made the decisions they did.

The Makefile should run from the `stats` pixi environment, from which VSCode was launched.

If you use any tools that are not already installed in the `stats` environment, document them. Do not install tools automatically.

After writing the Makefile, send it to another LLM model to verify the script works properly. Edit the script as such two more times.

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

The Makefile runs `src/validate_results.R` and produces these outputs in `results/`:

1. `confusion.csv`: edgeR and DESeq2 TP, FP, TN, and FN counts.
2. `scores.csv`: accuracy, sensitivity, specificity, precision, balanced accuracy, F1, and MCC.
3. `fp_fn_examples.csv`: raw replicate counts and FDR values for selected FP and FN genes.
4. `comparison.txt`: human-readable counts, scores, example explanations, and interpretation.
5. `confusion.pdf` and `scores.pdf`: PDF plots for confusion counts and performance scores.
6. `evaluation_population.csv`: compares the number of genes tested by each method.
7. `common_confusion.csv` and `common_scores.csv`: comparison restricted to genes tested by both methods.

`edgeR` evaluated 2,237 genes because 615 pass-ground-truth genes were excluded by `edgeR`’s coverage filter. `DESeq2` evaluated all 2,852 pass-filter genes.

On the common 2,237-gene set:

`edgeR` MCC: 0.6963

`DESeq2` MCC: 0.6983

MCC is the strongest overall single-number comparison because it considers all four categories. Accuracy alone is less informative here because most genes are unchanged.

## Summary

1. How many TP, FP, TN, and FN did you get?

| method | TP | FP | TN   | FN |
| ------ | -- | -- | ---- | -- |
| edgeR  | 62 | 6  | 2118 | 51 |
| DESeq2 | 68 | 14 | 2698 | 72 |

2. Do edgeR and DESeq2 produce the same results?

`DESeq2` recovered more changed genes, but `edgeR` had fewer false positives.

3. Which method seems to be more accurate?

Both are very similar overall, with distinct pros and cons to each.

4.If you rerun the simulation, do you get the same results?

No. In fact, the simulation I ran had different parameters than the simulation in the textbook.