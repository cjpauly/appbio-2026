#!/usr/bin/env Rscript

# Compare edgeR and DESeq2 classifications with simulated RNA-Seq ground truth.
# Genes that fail the ground-truth coverage filter are not used in classification.
# TP/FP/TN/FN use ground-truth status and method FDR values.
# Outputs include CSV summaries, FP/FN examples, explanations, and PDF plots.

# Known simulation ground truth with status and coverage filter.
GROUND_TRUTH_FILE <- "simulated_counts.csv"

# edgeR differential-expression output.
EDGER_FILE <- "edger.csv"

# DESeq2 differential-expression output.
DESEQ2_FILE <- "deseq2.csv"

# Directory for reports and plots.
OUTPUT_DIR <- "results"

# FDR significance cutoff.
FDR_CUTOFF <- 0.05

# Number of FP and FN example genes printed and saved per method.
EXAMPLE_COUNT <- 5

# Read a command-line option with a default value.
option_value <- function(args, name, default) {
  prefix <- paste0("--", name, "=")
  matches <- args[startsWith(args, prefix)]
  if (length(matches) > 0) {
    return(sub(prefix, "", matches[length(matches)], fixed = TRUE))
  }
  flag <- paste0("--", name)
  index <- match(flag, args)
  if (is.na(index) || index == length(args)) return(default)
  args[index + 1]
}

# Read and validate a required CSV table.
read_table <- function(path, required) {
  cat("# Loading table from:", path, "\n")
  if (!file.exists(path)) stop("Required input file does not exist: ", path)
  tab <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  missing <- setdiff(required, colnames(tab))
  if (length(missing)) {
    stop("Missing required columns in ", path, ": ", paste(missing, collapse = ", "))
  }
  tab
}

# Calculate common binary-classification measures safely.
calculate_metrics <- function(counts) {
  tp <- counts["TP"]
  fp <- counts["FP"]
  tn <- counts["TN"]
  fn <- counts["FN"]
  total <- tp + fp + tn + fn
  safe_divide <- function(numerator, denominator) {
    if (is.na(denominator) || denominator == 0) NA_real_ else numerator / denominator
  }
  sensitivity <- safe_divide(tp, tp + fn)
  specificity <- safe_divide(tn, tn + fp)
  precision <- safe_divide(tp, tp + fp)
  accuracy <- safe_divide(tp + tn, total)
  balanced_accuracy <- if (is.na(sensitivity) || is.na(specificity)) NA_real_ else
    (sensitivity + specificity) / 2
  f1 <- safe_divide(2 * tp, 2 * tp + fp + fn)
  mcc_denominator <- sqrt(as.double(tp + fp) * as.double(tp + fn) *
                          as.double(tn + fp) * as.double(tn + fn))
  mcc <- if (is.na(mcc_denominator) || mcc_denominator == 0) NA_real_ else
    ((tp * tn) - (fp * fn)) / mcc_denominator
  data.frame(
    accuracy = accuracy,
    sensitivity = sensitivity,
    specificity = specificity,
    precision = precision,
    balanced_accuracy = balanced_accuracy,
    f1 = f1,
    mcc = mcc
  )
}

# Classify pass-filtered genes using known status and method FDR.
classify_method <- function(truth, method, cutoff) {
  truth <- truth[truth$filter == "pass", c("id", "status",
                                             intersect(c("A1", "A2", "A3", "B1", "B2", "B3"),
                                                       colnames(truth))), drop = FALSE]
  if ("filter" %in% colnames(method)) {
    method <- method[method$filter == "pass", , drop = FALSE]
  }
  joined <- merge(truth, method, by = "id", suffixes = c("_truth", "_method"), all.x = FALSE)
  joined$FDR[is.na(joined$FDR)] <- 1
  if (nrow(joined) == 0) stop("No pass-filtered genes remain after joining method results")
  if (!all(joined$status_truth %in% c("changed", "unchanged"))) {
    stop("Ground-truth status must contain only changed or unchanged")
  }
  joined$category <- with(joined, ifelse(
    status_truth == "changed" & FDR < cutoff, "TP",
    ifelse(status_truth == "unchanged" & FDR < cutoff, "FP",
      ifelse(status_truth == "unchanged" & FDR >= cutoff, "TN", "FN"))
  ))
  cat("# Classifying", nrow(joined), "pass-filtered genes\n")
  joined
}

# Select the strongest FP and FN examples by FDR distance.
select_examples <- function(joined, n) {
  fp <- joined[joined$category == "FP", , drop = FALSE]
  fn <- joined[joined$category == "FN", , drop = FALSE]
  if (nrow(fp) > 0) fp <- fp[order(fp$FDR), ][seq_len(min(n, nrow(fp))), , drop = FALSE]
  if (nrow(fn) > 0) fn <- fn[order(fn$FDR), ][seq_len(min(n, nrow(fn))), , drop = FALSE]
  list(FP = fp, FN = fn)
}

# Summarize model evidence for selected FP and FN genes.
format_examples <- function(examples, method_name) {
  lines <- character()
  for (category in c("FP", "FN")) {
    tab <- examples[[category]]
    if (nrow(tab) == 0) {
      lines <- c(lines, paste0(method_name, " ", category, ": none"))
      next
    }
    for (i in seq_len(nrow(tab))) {
      gene <- tab[i, , drop = FALSE]
      log2FC <- if ("log2FC" %in% colnames(gene)) gene$log2FC else NA_real_
      a_cols <- intersect(c("A1_truth", "A2_truth", "A3_truth"), colnames(gene))
      b_cols <- intersect(c("B1_truth", "B2_truth", "B3_truth"), colnames(gene))
      a_values <- if (length(a_cols) > 0) as.numeric(gene[1, a_cols, drop = TRUE]) else numeric()
      b_values <- if (length(b_cols) > 0) as.numeric(gene[1, b_cols, drop = TRUE]) else numeric()
      a_mean <- if (length(a_values) > 0) mean(a_values, na.rm = TRUE) else NA_real_
      b_mean <- if (length(b_values) > 0) mean(b_values, na.rm = TRUE) else NA_real_
      a_sd <- if (length(a_values) > 1) sd(a_values, na.rm = TRUE) else NA_real_
      b_sd <- if (length(b_values) > 1) sd(b_values, na.rm = TRUE) else NA_real_
      fc_text <- if (is.na(log2FC)) "" else sprintf(", log2FC=%.3f", log2FC)
      if (category == "FP") {
        reason <- sprintf(
          "the method detected the observed separation (means %.1f vs %.1f; SDs %.1f vs %.1f) as statistically significant",
          a_mean, b_mean, a_sd, b_sd
        )
      } else {
        reason <- sprintf(
          "the observed separation (means %.1f vs %.1f; SDs %.1f vs %.1f) was insufficient or too uncertain for significance",
          a_mean, b_mean, a_sd, b_sd
        )
      }
      lines <- c(lines, sprintf(
        "%s %s %s: ground truth=%s, FDR=%.4g, A=%s, B=%s, meanA=%.1f, meanB=%.1f, SDA=%.1f, SDB=%.1f%s; %s.",
        method_name, category, gene$id, gene$status_truth, gene$FDR,
        paste(a_values, collapse = ","), paste(b_values, collapse = ","),
        a_mean, b_mean, a_sd, b_sd, fc_text, reason
      ))
    }
  }
  lines
}

# Write a data frame while first creating its output directory.
write_report_table <- function(tab, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(tab, path, row.names = FALSE, quote = FALSE)
}

# Plot confusion counts for edgeR and DESeq2.
plot_confusion <- function(confusion, path) {
  pdf(path, width = 8, height = 5)
  on.exit(dev.off())
  values <- as.matrix(confusion[, c("TP", "FP", "TN", "FN"), drop = FALSE])
  barplot(t(values), beside = TRUE, col = c("#2A9D8F", "#E76F51", "#264653", "#F4A261"),
          names.arg = confusion$method, ylim = c(0, max(values) * 1.15),
          main = "Classification Counts", ylab = "Genes")
  legend("topright", legend = c("TP", "FP", "TN", "FN"),
         fill = c("#2A9D8F", "#E76F51", "#264653", "#F4A261"), bty = "n")
  grid(nx = NA, ny = NULL)
}

# Plot accuracy and MCC-style balanced method scores.
plot_scores <- function(metrics, path) {
  pdf(path, width = 8, height = 5)
  on.exit(dev.off())
  score_columns <- c("accuracy", "sensitivity", "specificity", "balanced_accuracy", "f1", "mcc")
  values <- as.matrix(metrics[, score_columns, drop = FALSE])
  values[is.na(values)] <- 0
  barplot(t(values), beside = TRUE, col = rainbow(length(score_columns)),
          names.arg = metrics$method, ylim = c(-1, 1),
          main = "Performance Scores", ylab = "Score")
  abline(h = 0, lty = 2)
  legend("bottomright", legend = score_columns, fill = rainbow(length(score_columns)),
         bty = "n", cex = 0.8)
}

args <- commandArgs(trailingOnly = TRUE)
GROUND_TRUTH_FILE <- option_value(args, "ground-truth", GROUND_TRUTH_FILE)
EDGER_FILE <- option_value(args, "edger", EDGER_FILE)
DESEQ2_FILE <- option_value(args, "deseq2", DESEQ2_FILE)
OUTPUT_DIR <- option_value(args, "output-dir", OUTPUT_DIR)
FDR_CUTOFF <- as.numeric(option_value(args, "fdr-cutoff", as.character(FDR_CUTOFF)))
EXAMPLE_COUNT <- as.integer(option_value(args, "example-count", as.character(EXAMPLE_COUNT)))

if (!is.finite(FDR_CUTOFF) || FDR_CUTOFF < 0 || FDR_CUTOFF > 1) {
  stop("FDR cutoff must be between 0 and 1")
}
if (!is.finite(EXAMPLE_COUNT) || EXAMPLE_COUNT < 1) stop("Example count must be positive")

truth <- read_table(GROUND_TRUTH_FILE, c("id", "status", "filter",
                                         "A1", "A2", "A3", "B1", "B2", "B3"))
edger <- read_table(EDGER_FILE, c("id", "status", "filter", "FDR"))
deseq2 <- read_table(DESEQ2_FILE, c("id", "status", "filter", "FDR"))

count_columns <- c("A1", "A2", "A3", "B1", "B2", "B3")
numeric_counts <- suppressWarnings(apply(truth[, count_columns, drop = FALSE], 2, as.numeric))
if (any(!is.finite(numeric_counts))) stop("Ground-truth count columns must be numeric")

cat("# Restricting evaluation to ground-truth coverage-pass genes\n")
edge_joined <- classify_method(truth, edger, FDR_CUTOFF)
deseq_joined <- classify_method(truth, deseq2, FDR_CUTOFF)

confusion_rows <- list()
metric_rows <- list()
example_rows <- list()
explanations <- character()

for (method_name in c("edgeR", "DESeq2")) {
  joined <- if (method_name == "edgeR") edge_joined else deseq_joined
  counts <- table(factor(joined$category, levels = c("TP", "FP", "TN", "FN")))
  counts <- as.integer(counts)
  names(counts) <- c("TP", "FP", "TN", "FN")
  confusion_rows[[method_name]] <- data.frame(
    method = method_name,
    evaluation_set = "method-pass",
    TP = counts["TP"], FP = counts["FP"], TN = counts["TN"], FN = counts["FN"]
  )
  metrics <- calculate_metrics(counts)
  metric_rows[[method_name]] <- cbind(
    data.frame(method = method_name, evaluation_set = "method-pass"), metrics
  )
  examples <- select_examples(joined, EXAMPLE_COUNT)
  for (category in c("FP", "FN")) {
    if (nrow(examples[[category]]) > 0) {
      keep_columns <- intersect(c("id", "status_truth", "FDR", "PValue",
                                  "log2FC", "A1_truth", "A2_truth", "A3_truth",
                                  "B1_truth", "B2_truth", "B3_truth"),
                                colnames(examples[[category]]))
      examples_out <- examples[[category]][, keep_columns, drop = FALSE]
      examples_out$category <- category
      examples_out$method <- method_name
      example_rows[[paste(method_name, category)]] <- examples_out
    }
  }
  explanations <- c(explanations, format_examples(examples, method_name))
}

confusion <- do.call(rbind, confusion_rows)
metrics <- do.call(rbind, metric_rows)
example_data <- do.call(rbind, example_rows)
if (is.null(example_data)) {
  example_data <- data.frame(
    id = character(), status_truth = character(), FDR = numeric(), PValue = numeric(),
    log2FC = numeric(), A1_truth = numeric(), A2_truth = numeric(), A3_truth = numeric(),
    B1_truth = numeric(), B2_truth = numeric(), B3_truth = numeric(),
    category = character(), method = character(), stringsAsFactors = FALSE
  )
}

common_ids <- intersect(edge_joined$id, deseq_joined$id)
common_edge <- edge_joined[edge_joined$id %in% common_ids, , drop = FALSE]
common_deseq <- deseq_joined[deseq_joined$id %in% common_ids, , drop = FALSE]
common_confusion_rows <- list()
common_metric_rows <- list()
for (method_name in c("edgeR", "DESeq2")) {
  joined <- if (method_name == "edgeR") common_edge else common_deseq
  counts <- table(factor(joined$category, levels = c("TP", "FP", "TN", "FN")))
  counts <- as.integer(counts)
  names(counts) <- c("TP", "FP", "TN", "FN")
  common_confusion_rows[[method_name]] <- data.frame(
    method = method_name,
    evaluation_set = "common-pass",
    TP = counts["TP"], FP = counts["FP"], TN = counts["TN"], FN = counts["FN"]
  )
  common_metrics <- calculate_metrics(counts)
  common_metric_rows[[method_name]] <- cbind(
    data.frame(method = method_name, evaluation_set = "common-pass"), common_metrics
  )
}
common_confusion <- do.call(rbind, common_confusion_rows)
common_metrics <- do.call(rbind, common_metric_rows)

population <- data.frame(
  method = c("edgeR", "DESeq2"),
  pass_ground_truth = c(sum(truth$filter == "pass"), sum(truth$filter == "pass")),
  method_classified = c(nrow(edge_joined), nrow(deseq_joined)),
  method_excluded = c(sum(truth$filter == "pass") - nrow(edge_joined),
                      sum(truth$filter == "pass") - nrow(deseq_joined)),
  stringsAsFactors = FALSE
)

write_report_table(confusion, file.path(OUTPUT_DIR, "confusion.csv"))
write_report_table(metrics, file.path(OUTPUT_DIR, "scores.csv"))
write_report_table(example_data, file.path(OUTPUT_DIR, "fp_fn_examples.csv"))
write_report_table(population, file.path(OUTPUT_DIR, "evaluation_population.csv"))
write_report_table(common_confusion, file.path(OUTPUT_DIR, "common_confusion.csv"))
write_report_table(common_metrics, file.path(OUTPUT_DIR, "common_scores.csv"))

plot_confusion(confusion, file.path(OUTPUT_DIR, "confusion.pdf"))
plot_scores(metrics, file.path(OUTPUT_DIR, "scores.pdf"))

cat("# FDR cutoff:", FDR_CUTOFF, "\n")
cat("# Coverage-pass ground truth:", sum(truth$filter == "pass"), "genes\n")
cat("# EdgeR classified:", nrow(edge_joined), "genes\n")
cat("# DESeq2 classified:", nrow(deseq_joined), "genes\n")
cat("# Common pass-filtered genes:", length(common_ids), "\n")
cat("# Writing confusion and score tables to:", OUTPUT_DIR, "\n")

report_path <- file.path(OUTPUT_DIR, "comparison.txt")
report <- c(
  "RNA-Seq differential-expression validation",
  sprintf("FDR cutoff: %.2f", FDR_CUTOFF),
  "",
  "Confusion counts:",
  paste(utils::capture.output(print(confusion, row.names = FALSE)), collapse = "\n"),
  "",
  "Evaluation populations:",
  paste(utils::capture.output(print(population, row.names = FALSE)), collapse = "\n"),
  sprintf("Common pass-filtered genes classified by both methods: %d", length(common_ids)),
  "",
  "Confusion counts on the common gene set:",
  paste(utils::capture.output(print(common_confusion, row.names = FALSE)), collapse = "\n"),
  "",
  "Performance scores on the common gene set:",
  paste(utils::capture.output(print(common_metrics, row.names = FALSE, digits = 4)), collapse = "\n"),
  "",
  "Performance scores:",
  paste(utils::capture.output(print(metrics, row.names = FALSE, digits = 4)), collapse = "\n"),
  "",
  "Selected FP and FN explanations:",
  explanations,
  "",
  "Interpretation:",
  "Accuracy and balanced accuracy summarize overall correctness, while sensitivity measures changed-gene recovery and specificity measures unchanged-gene control.",
  "F1 emphasizes changed-gene precision and recall. MCC provides one balanced measure across all four confusion categories.",
  "For this simulation, a higher score generally indicates better recovery of the known changed/unchanged status.",
  "Because edgeR and DESeq2 use different dispersion and p-value models, differences in FP and FN genes are informative about method behavior rather than evidence that the ground truth is wrong."
)
writeLines(report, report_path)

cat("# FP/FN examples:", nrow(example_data), "rows\n")
cat("# Saving PDF plots:", file.path(OUTPUT_DIR, "confusion.pdf"), "and",
    file.path(OUTPUT_DIR, "scores.pdf"), "\n")
cat("# Saving comparison report:", report_path, "\n")
