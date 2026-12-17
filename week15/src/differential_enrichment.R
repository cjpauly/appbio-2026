#!/usr/bin/env Rscript

# Differential-expression and functional-enrichment workflow:
# validates and matches the design table and raw count matrix, runs a
# DESeq2 condition contrast, tests significant genes for GO BP and KEGG
# enrichment, and saves CSV tables and PDF plots.
#
# Tools used: R/Rscript; DESeq2; clusterProfiler; org.Hs.eg.db; ggplot2.
# GNU Make and curl are used by the accompanying Makefile.
# Packages and tools are checked for but never installed automatically.
# Assumes human gene identifiers for annotation and enrichment.

# DESIGN_FILE: CSV with one row per sample and a sample-ID column.
DESIGN_FILE <- "design.csv"
# COUNTS_FILE: CSV of raw integer counts; first column contains gene IDs.
COUNTS_FILE <- "count-matrix.csv"
# OUTPUT_DIR: Directory for result tables and PDF plots.
OUTPUT_DIR <- "results"

# SAMPLE_COL: Sample-ID column in the design file; NULL tries to detect it.
SAMPLE_COL <- NULL
# CONDITION_COL: Condition/group column; NULL tries common column names.
CONDITION_COL <- NULL
# BLOCK_COL: Optional blocking column, such as donor; NULL means no block.
BLOCK_COL <- NULL

# REFERENCE_LEVEL: Baseline condition; NULL auto-selects if there are two levels.
REFERENCE_LEVEL <- NULL
# TEST_LEVEL: Condition compared with the reference; NULL auto-selects if possible.
TEST_LEVEL <- NULL

# MIN_COUNT: Minimum raw count for a gene to pass the expression filter.
MIN_COUNT <- 10
# MIN_SAMPLES: Minimum number of samples meeting MIN_COUNT for a gene to pass.
MIN_SAMPLES <- 2
# FDR_CUTOFF: Adjusted p-value cutoff for significant genes.
FDR_CUTOFF <- 0.05
# MIN_ABS_LOG2FC: Minimum absolute log2 fold change for significant genes.
MIN_ABS_LOG2FC <- 1
# TOP_N: Maximum enrichment terms shown per direction in each PDF.
TOP_N <- 15
# KEGG_ORGANISM: KEGG organism code; "hsa" denotes human.
KEGG_ORGANISM <- "hsa"

# log_step: Print a hash-prefixed progress message.
log_step <- function(text) {
  cat("# ", text, "\n", sep = "")
}

# choose_column: Use a requested data column or identify it by common names.
choose_column <- function(data, requested, candidates, purpose) {
  if (!is.null(requested)) {
    if (length(requested) != 1L || !requested %in% names(data)) {
      stop(purpose, " column '", requested, "' not found in design file.")
    }
    return(requested)
  }

  matched <- names(data)[tolower(names(data)) %in% tolower(candidates)]
  if (length(matched) > 0L) {
    return(matched[[1L]])
  }

  stop(
    "Could not identify the ", purpose, " column automatically. ",
    "Set the corresponding parameter at the top of the script."
  )
}

# to_entrez: Map supported human gene IDs to unique Entrez IDs.
to_entrez <- function(ids) {
  ids <- unique(trimws(as.character(ids)))
  ids <- ids[!is.na(ids) & nzchar(ids)]

  if (length(ids) == 0L) {
    return(character())
  }

  if (all(grepl("^ENSG[0-9]+(\\.[0-9]+)?$", ids))) {
    ids <- sub("\\.[0-9]+$", "", ids)
    from_type <- "ENSEMBL"
  } else if (all(grepl("^[0-9]+$", ids))) {
    return(ids)
  } else {
    from_type <- "SYMBOL"
  }

  mapped <- tryCatch(
    clusterProfiler::bitr(
      ids,
      fromType = from_type,
      toType = "ENTREZID",
      OrgDb = org.Hs.eg.db::org.Hs.eg.db
    ),
    error = function(e) {
      log_step(paste("Identifier mapping failed:", conditionMessage(e)))
      NULL
    }
  )

  if (is.null(mapped) || nrow(mapped) == 0L) {
    return(character())
  }

  unique(as.character(mapped$ENTREZID))
}

# run_enrichment: Run GO BP or KEGG over-representation analysis.
run_enrichment <- function(genes, universe, kind) {
  genes <- intersect(unique(genes), unique(universe))
  universe <- unique(universe)

  if (length(genes) == 0L || length(universe) == 0L) {
    return(data.frame())
  }

  result <- tryCatch(
    {
      if (kind == "GO_BP") {
        clusterProfiler::enrichGO(
          gene = genes,
          universe = universe,
          OrgDb = org.Hs.eg.db::org.Hs.eg.db,
          keyType = "ENTREZID",
          ont = "BP",
          pAdjustMethod = "BH",
          pvalueCutoff = 1,
          qvalueCutoff = 1,
          readable = TRUE
        )
      } else if (kind == "KEGG") {
        clusterProfiler::enrichKEGG(
          gene = genes,
          universe = universe,
          organism = KEGG_ORGANISM,
          pAdjustMethod = "BH",
          pvalueCutoff = 1,
          qvalueCutoff = 1
        )
      } else {
        stop("Unsupported enrichment kind: ", kind)
      }
    },
    error = function(e) {
      log_step(paste(kind, "enrichment failed:", conditionMessage(e)))
      NULL
    }
  )

  if (is.null(result)) {
    return(data.frame())
  }

  as.data.frame(result)
}

# plot_enrichment: Save a directional enrichment dot plot as a PDF.
plot_enrichment <- function(enrichment_data, output_file, plot_title) {
  if (nrow(enrichment_data) == 0L) {
    empty_plot <- ggplot2::ggplot() +
      ggplot2::annotate(
        "text", x = 0, y = 0, label = "No enrichment terms returned"
      ) +
      ggplot2::labs(title = plot_title) +
      ggplot2::theme_void()

    ggplot2::ggsave(
      output_file, empty_plot, width = 8, height = 5, device = "pdf"
    )
    return(invisible(NULL))
  }

  ratio_parts <- strsplit(
    as.character(enrichment_data$GeneRatio), "/", fixed = TRUE
  )
  enrichment_data$GeneRatioValue <- vapply(
    ratio_parts,
    function(parts) {
      if (length(parts) != 2L) {
        return(NA_real_)
      }
      numerator <- suppressWarnings(as.numeric(parts[1L]))
      denominator <- suppressWarnings(as.numeric(parts[2L]))
      if (is.na(numerator) || is.na(denominator) || denominator == 0) {
        return(NA_real_)
      }
      numerator / denominator
    },
    numeric(1)
  )

  enrichment_data <- enrichment_data[
    is.finite(enrichment_data$GeneRatioValue) &
      !is.na(enrichment_data$p.adjust),
    ,
    drop = FALSE
  ]

  if (nrow(enrichment_data) == 0L) {
    plot_enrichment(data.frame(), output_file, plot_title)
    return(invisible(NULL))
  }

  enrichment_data <- do.call(
    rbind,
    lapply(split(enrichment_data, enrichment_data$Direction), function(group) {
      group <- group[order(group$p.adjust), , drop = FALSE]
      head(group, TOP_N)
    })
  )

  p <- ggplot2::ggplot(
    enrichment_data,
    ggplot2::aes(
      x = GeneRatioValue,
      y = stats::reorder(Description, GeneRatioValue),
      size = Count,
      color = p.adjust
    )
  ) +
    ggplot2::geom_point() +
    ggplot2::facet_wrap(~Direction, scales = "free_y") +
    ggplot2::scale_color_viridis_c(direction = -1) +
    ggplot2::labs(
      title = plot_title,
      x = "Gene ratio",
      y = NULL,
      size = "Gene count",
      color = "Adjusted p-value"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))

  ggplot2::ggsave(
    output_file, p, width = 11, height = 7, device = "pdf"
  )
}

# Check parameters before reading inputs.
if (
  length(MIN_COUNT) != 1L || is.na(MIN_COUNT) || MIN_COUNT < 0 ||
  length(MIN_SAMPLES) != 1L || is.na(MIN_SAMPLES) ||
  MIN_SAMPLES < 1 || MIN_SAMPLES != as.integer(MIN_SAMPLES)
) {
  stop("MIN_COUNT must be nonnegative and MIN_SAMPLES must be a positive integer.")
}
if (
  length(FDR_CUTOFF) != 1L || is.na(FDR_CUTOFF) ||
  FDR_CUTOFF <= 0 || FDR_CUTOFF > 1
) {
  stop("FDR_CUTOFF must be greater than 0 and at most 1.")
}
if (
  length(MIN_ABS_LOG2FC) != 1L || is.na(MIN_ABS_LOG2FC) ||
  MIN_ABS_LOG2FC < 0
) {
  stop("MIN_ABS_LOG2FC must be nonnegative.")
}
if (length(TOP_N) != 1L || is.na(TOP_N) || TOP_N < 1) {
  stop("TOP_N must be a positive integer.")
}

required_packages <- c("DESeq2", "clusterProfiler", "org.Hs.eg.db", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop(
    "Missing R packages: ", paste(missing_packages, collapse = ", "),
    ". Install them manually before running this script; ",
    "no tools or packages are installed automatically."
  )
}

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

log_step(paste("Loading design from:", DESIGN_FILE))
design <- read.csv(
  DESIGN_FILE, check.names = FALSE, stringsAsFactors = FALSE
)
if (nrow(design) == 0L || ncol(design) < 2L) {
  stop("Design file must contain sample IDs and at least one design variable.")
}

log_step(paste("Loading gene counts from:", COUNTS_FILE))
counts_table <- read.csv(
  COUNTS_FILE, check.names = FALSE, stringsAsFactors = FALSE
)
if (nrow(counts_table) == 0L || ncol(counts_table) < 3L) {
  stop("Count matrix must have a gene-ID column and at least two sample columns.")
}

gene_ids <- trimws(as.character(counts_table[[1L]]))
if (anyNA(gene_ids) || any(!nzchar(gene_ids))) {
  stop("The gene-ID column contains missing or empty identifiers.")
}

count_values <- as.matrix(counts_table[, -1L, drop = FALSE])
suppressWarnings(storage.mode(count_values) <- "numeric")
if (
  anyNA(count_values) || any(!is.finite(count_values)) ||
  any(count_values < 0)
) {
  stop("Count matrix contains missing, non-numeric, non-finite, or negative values.")
}
if (any(abs(count_values - round(count_values)) > 1e-8)) {
  stop("Count matrix contains non-integer values; DESeq2 requires raw integer counts.")
}
if (any(count_values > .Machine$integer.max)) {
  stop("Count values exceed the maximum supported integer value.")
}

storage.mode(count_values) <- "integer"
sample_names <- names(counts_table)[-1L]
if (
  is.null(sample_names) || anyNA(sample_names) ||
  any(!nzchar(sample_names)) || anyDuplicated(sample_names)
) {
  stop("Count-matrix sample column names must be nonempty and unique.")
}
colnames(count_values) <- sample_names

log_step("Matching design rows to count-matrix sample columns")
sample_col <- choose_column(
  design,
  SAMPLE_COL,
  c("sample", "sample_id", "sampleid", "id"),
  "sample ID"
)
design[[sample_col]] <- trimws(as.character(design[[sample_col]]))

if (anyNA(design[[sample_col]]) || any(!nzchar(design[[sample_col]]))) {
  stop("Design sample IDs contain missing or empty values.")
}
if (anyDuplicated(design[[sample_col]])) {
  stop("Design file contains duplicate sample IDs.")
}

missing_samples <- setdiff(colnames(count_values), design[[sample_col]])
if (length(missing_samples) > 0L) {
  stop(
    "No design row found for count-matrix sample(s): ",
    paste(missing_samples, collapse = ", ")
  )
}

design <- design[
  match(colnames(count_values), design[[sample_col]]),
  ,
  drop = FALSE
]
if (!identical(design[[sample_col]], colnames(count_values))) {
  stop("Internal sample-order check failed.")
}

condition_col <- choose_column(
  design,
  CONDITION_COL,
  c("condition", "treatment", "group", "status", "dex", "stimulus"),
  "condition"
)
design[[condition_col]] <- trimws(as.character(design[[condition_col]]))
if (anyNA(design[[condition_col]]) || any(!nzchar(design[[condition_col]]))) {
  stop("Condition column contains missing or empty values.")
}

observed_levels <- sort(unique(design[[condition_col]]))
if (is.null(REFERENCE_LEVEL) && is.null(TEST_LEVEL)) {
  if (length(observed_levels) != 2L) {
    stop(
      "Set REFERENCE_LEVEL and TEST_LEVEL explicitly when there are not ",
      "exactly two conditions."
    )
  }
  reference_level <- observed_levels[1L]
  test_level <- observed_levels[2L]
} else {
  if (is.null(REFERENCE_LEVEL) || is.null(TEST_LEVEL)) {
    stop("Set both REFERENCE_LEVEL and TEST_LEVEL, or leave both NULL.")
  }
  reference_level <- as.character(REFERENCE_LEVEL)
  test_level <- as.character(TEST_LEVEL)
}

if (!all(c(reference_level, test_level) %in% observed_levels)) {
  stop("Selected reference/test level is not present in the condition column.")
}
if (identical(reference_level, test_level)) {
  stop("Reference and test conditions must differ.")
}

log_step(paste("Contrast:", test_level, "versus", reference_level))

log_step("Summing duplicate gene identifiers")
if (anyDuplicated(gene_ids)) {
  count_values <- rowsum(count_values, group = gene_ids, reorder = FALSE)
  gene_ids <- rownames(count_values)
}
rownames(count_values) <- gene_ids

log_step("Filtering low-count genes")
keep <- rowSums(count_values >= MIN_COUNT) >= MIN_SAMPLES
count_values <- count_values[keep, , drop = FALSE]
if (nrow(count_values) == 0L) {
  stop("No genes passed the count filter.")
}

log_step("Preparing the DESeq2 model")
condition_factor <- factor(
  design[[condition_col]],
  levels = c(reference_level, setdiff(observed_levels, reference_level))
)
coldata <- data.frame(
  condition = condition_factor,
  row.names = design[[sample_col]]
)

if (!is.null(BLOCK_COL)) {
  if (length(BLOCK_COL) != 1L || !BLOCK_COL %in% names(design)) {
    stop("BLOCK_COL was not found in the design file.")
  }
  block_values <- trimws(as.character(design[[BLOCK_COL]]))
  if (anyNA(block_values) || any(!nzchar(block_values))) {
    stop("Blocking column contains missing or empty values.")
  }
  coldata$block <- factor(block_values)
  model_formula <- stats::reformulate(c("block", "condition"))
} else {
  model_formula <- stats::reformulate("condition")
}

if (length(unique(condition_factor)) < 2L) {
  stop("Matched samples must include both selected condition levels.")
}

log_step("Running DESeq2 differential-expression analysis")
dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = count_values,
  colData = coldata,
  design = model_formula
)
dds <- DESeq2::DESeq(dds, quiet = TRUE)
res <- DESeq2::results(
  dds,
  contrast = c("condition", test_level, reference_level),
  alpha = FDR_CUTOFF
)

res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
res_df <- res_df[, c("gene_id", setdiff(names(res_df), "gene_id")), drop = FALSE]

log_step("Writing differential-expression table")
utils::write.csv(
  res_df,
  file.path(OUTPUT_DIR, "differential_expression.csv"),
  row.names = FALSE
)

log_step("Selecting significant up- and down-regulated genes")
significant <- !is.na(res_df$padj) &
  res_df$padj < FDR_CUTOFF &
  abs(res_df$log2FoldChange) >= MIN_ABS_LOG2FC

up_ids <- res_df$gene_id[significant & res_df$log2FoldChange > 0]
down_ids <- res_df$gene_id[significant & res_df$log2FoldChange < 0]

utils::write.csv(
  res_df[significant & res_df$log2FoldChange > 0, , drop = FALSE],
  file.path(OUTPUT_DIR, "upregulated_genes.csv"),
  row.names = FALSE
)
utils::write.csv(
  res_df[significant & res_df$log2FoldChange < 0, , drop = FALSE],
  file.path(OUTPUT_DIR, "downregulated_genes.csv"),
  row.names = FALSE
)

log_step("Creating the differential-expression volcano plot")
volcano <- res_df
volcano$negLog10Padj <- -log10(pmax(volcano$padj, .Machine$double.xmin))
volcano$Status <- ifelse(
  !is.na(volcano$padj) &
    volcano$padj < FDR_CUTOFF &
    volcano$log2FoldChange >= MIN_ABS_LOG2FC,
  "Up",
  ifelse(
    !is.na(volcano$padj) &
      volcano$padj < FDR_CUTOFF &
      volcano$log2FoldChange <= -MIN_ABS_LOG2FC,
    "Down",
    "Not significant"
  )
)

volcano_plot <- ggplot2::ggplot(
  volcano,
  ggplot2::aes(x = log2FoldChange, y = negLog10Padj, color = Status)
) +
  ggplot2::geom_point(alpha = 0.65, size = 1, na.rm = TRUE) +
  ggplot2::scale_color_manual(
    values = c(
      "Up" = "#c0392b",
      "Down" = "#2471a3",
      "Not significant" = "grey70"
    )
  ) +
  ggplot2::labs(
    title = paste(test_level, "versus", reference_level),
    x = "Log2 fold change",
    y = "-log10 adjusted p-value",
    color = NULL
  ) +
  ggplot2::theme_bw()

ggplot2::ggsave(
  file.path(OUTPUT_DIR, "volcano.pdf"),
  volcano_plot,
  width = 7,
  height = 5,
  device = "pdf"
)

log_step("Mapping significant and tested genes to Entrez IDs")
up_entrez <- to_entrez(
  res_df$gene_id[significant & res_df$log2FoldChange > 0]
)
down_entrez <- to_entrez(
  res_df$gene_id[significant & res_df$log2FoldChange < 0]
)
universe_entrez <- to_entrez(rownames(count_values))

log_step("Running GO Biological Process enrichment")
go_up <- run_enrichment(up_entrez, universe_entrez, "GO_BP")
go_down <- run_enrichment(
  to_entrez(res_df$gene_id[significant & res_df$log2FoldChange < 0]),
  universe_entrez,
  "GO_BP"
)
if (nrow(go_up) > 0L) go_up$Direction <- "Up"
if (nrow(go_down) > 0L) go_down$Direction <- "Down"
go_all <- rbind(go_up, go_down)

utils::write.csv(
  go_all,
  file.path(OUTPUT_DIR, "go_bp_enrichment.csv"),
  row.names = FALSE
)
plot_enrichment(
  go_all,
  file.path(OUTPUT_DIR, "go_bp_enrichment.pdf"),
  "GO Biological Process enrichment"
)

log_step("Running KEGG pathway enrichment")
kegg_up <- run_enrichment(up_entrez, universe_entrez, "KEGG")
kegg_down <- run_enrichment(
  to_entrez(res_df$gene_id[significant & res_df$log2FoldChange < 0]),
  universe_entrez,
  "KEGG"
)
if (nrow(kegg_up) > 0L) kegg_up$Direction <- "Up"
if (nrow(kegg_down) > 0L) kegg_down$Direction <- "Down"
kegg_all <- rbind(kegg_up, kegg_down)

utils::write.csv(
  kegg_all,
  file.path(OUTPUT_DIR, "kegg_enrichment.csv"),
  row.names = FALSE
)
plot_enrichment(
  kegg_all,
  file.path(OUTPUT_DIR, "kegg_enrichment.pdf"),
  "KEGG pathway enrichment"
)

log_step(paste("Analysis complete; outputs are in:", OUTPUT_DIR))
