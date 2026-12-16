#!/usr/bin/env Rscript

# Generate a PCA scatter plot and a hierarchically clustered heatmap from
# a sample design and gene-count table. Both plots use library-size-normalized
# log2 counts; the heatmap additionally displays per-gene z-scores.

# Input sample design CSV; must contain unique sample names and a group column.
DESIGN_FILE <- "data/design.csv"
# Input gene-count CSV; must contain an id column and one column per sample.
COUNT_FILE <- "data/gene_counts.csv"
# Output PDF path for the PCA plot.
PCA_PLOT <- "results/pca.pdf"
# Output PDF path for the clustered heatmap.
HEATMAP_PLOT <- "results/heatmap.pdf"
# Design column used to color and annotate samples.
COLOR_BY <- "group"
# Minimum raw count in at least as many samples as the smallest group, for PCA.
MIN_COUNT <- 10
# Number of most-variable genes used for PCA.
TOP_PCA_GENES <- 500L
# Pseudocount added to CPM before taking log2.
PSEUDOCOUNT <- 0.5
# Absolute z-score limit for the heatmap color scale.
Z_LIMIT <- 2
# Maximum number of heatmap row labels to display.
MAX_ROW_LABELS <- 35L
# Width of each output PDF in inches.
PLOT_WIDTH <- 9
# Height of each output PDF in inches.
PLOT_HEIGHT <- 6

# Print a consistently prefixed progress message.
log_step <- function(...) {
  cat("# ", ..., "\n", sep = "")
}

# Reject invalid tuning values before reading data or opening graphics devices.
validate_parameters <- function() {
  if (length(COLOR_BY) != 1L || is.na(COLOR_BY) || !nzchar(COLOR_BY)) {
    stop("COLOR_BY must be one non-empty design column name")
  }
  if (length(MIN_COUNT) != 1L || !is.finite(MIN_COUNT) || MIN_COUNT < 0) {
    stop("MIN_COUNT must be a finite, non-negative number")
  }
  if (length(TOP_PCA_GENES) != 1L || !is.finite(TOP_PCA_GENES) ||
      TOP_PCA_GENES < 1L || TOP_PCA_GENES != as.integer(TOP_PCA_GENES)) {
    stop("TOP_PCA_GENES must be a positive integer")
  }
  if (length(PSEUDOCOUNT) != 1L || !is.finite(PSEUDOCOUNT) || PSEUDOCOUNT <= 0) {
    stop("PSEUDOCOUNT must be a finite, positive number")
  }
  if (length(Z_LIMIT) != 1L || !is.finite(Z_LIMIT) || Z_LIMIT <= 0) {
    stop("Z_LIMIT must be a finite, positive number")
  }
  if (length(MAX_ROW_LABELS) != 1L || !is.finite(MAX_ROW_LABELS) ||
      MAX_ROW_LABELS < 1L || MAX_ROW_LABELS != as.integer(MAX_ROW_LABELS)) {
    stop("MAX_ROW_LABELS must be a positive integer")
  }
  if (length(PLOT_WIDTH) != 1L || !is.finite(PLOT_WIDTH) || PLOT_WIDTH <= 0 ||
      length(PLOT_HEIGHT) != 1L || !is.finite(PLOT_HEIGHT) || PLOT_HEIGHT <= 0) {
    stop("PLOT_WIDTH and PLOT_HEIGHT must be finite, positive numbers")
  }
}

# Read and validate sample metadata against the count table's sample columns.
read_inputs <- function(design_path, count_path, color_by) {
  log_step("Loading design from: ", design_path)
  design <- read.csv(design_path, strip.white = TRUE, check.names = FALSE,
                     stringsAsFactors = FALSE)
  required_design <- c("sample", color_by)
  if (!all(required_design %in% names(design))) {
    stop("Design file must contain columns: ",
         paste(required_design, collapse = ", "))
  }
  if (!nrow(design) || anyNA(design$sample) || any(!nzchar(design$sample))) {
    stop("Design file must contain non-empty sample names")
  }
  if (anyDuplicated(design$sample)) {
    stop("Design sample names must be unique")
  }
  if (nrow(design) < 3L) {
    stop("At least three samples are required to draw two PCA components")
  }
  if (anyNA(design[[color_by]]) || any(!nzchar(as.character(design[[color_by]])))) {
    stop("Design column '", color_by, "' must not contain missing or empty values")
  }

  log_step("Loading gene counts from: ", count_path)
  counts <- read.csv(count_path, strip.white = TRUE, check.names = FALSE,
                     stringsAsFactors = FALSE)
  if (!"id" %in% names(counts)) {
    stop("Count file must have an id column")
  }
  if (anyNA(counts$id) || any(!nzchar(as.character(counts$id)))) {
    stop("Count identifiers must not be missing or empty")
  }
  if (anyDuplicated(counts$id)) {
    stop("Count identifiers in the id column must be unique")
  }
  missing_samples <- setdiff(design$sample, names(counts))
  if (length(missing_samples)) {
    stop("Count file is missing samples: ", paste(missing_samples, collapse = ", "))
  }
  if (!nrow(counts)) {
    stop("Count file has no gene rows")
  }

  count_columns <- lapply(counts[, design$sample, drop = FALSE], function(column) {
    suppressWarnings(as.numeric(column))
  })
  mat <- do.call(cbind, count_columns)
  dimnames(mat) <- list(as.character(counts$id), design$sample)
  if (anyNA(mat) || any(!is.finite(mat)) || any(mat < 0)) {
    stop("Count matrix must contain only finite, non-negative numeric values")
  }

  list(design = design, counts = mat)
}

# Return a named color for each group, honoring a valid design color column.
group_colors <- function(design, color_by) {
  groups <- unique(as.character(design[[color_by]]))
  if ("color" %in% names(design)) {
    values <- as.character(design$color)
    if (anyNA(values) || any(!grepl("^#[[:xdigit:]]{6}$", values))) {
      stop("Design color column must contain six-digit hexadecimal colors")
    }
    colors <- vapply(groups, function(group) {
      group_values <- unique(values[as.character(design[[color_by]]) == group])
      if (length(group_values) != 1L) {
        stop("Each '", color_by, "' group must have exactly one color")
      }
      group_values
    }, character(1))
    names(colors) <- groups
    return(colors)
  }
  stats::setNames(grDevices::rainbow(length(groups), s = 0.7, v = 0.75), groups)
}

# Convert raw counts into log2 counts per million using library-size scaling.
log2_cpm <- function(mat) {
  library_sizes <- colSums(mat)
  if (any(library_sizes <= 0)) {
    stop("Every sample must have a positive total count")
  }
  cpm <- sweep(mat, 2, library_sizes, "/") * 1e6
  log2(cpm + PSEUDOCOUNT)
}

# Keep genes meeting the minimum count threshold in the smallest group.
filter_pca_genes <- function(mat, design, min_count, color_by) {
  group_sizes <- table(design[[color_by]])
  smallest_group <- min(group_sizes)
  keep <- rowSums(mat >= min_count) >= smallest_group
  log_step("Smallest group has ", smallest_group, " samples")
  log_step("Genes retained for PCA: ", sum(keep), " of ", nrow(mat))
  if (sum(keep) < 2L) {
    stop("Fewer than two genes passed the PCA count filter")
  }
  mat[keep, , drop = FALSE]
}

# Save a PCA of the most variable genes, with sample labels and group colors.
save_pca <- function(log_mat, design, colors, output_path) {
  variances <- apply(log_mat, 1, stats::var)
  usable <- is.finite(variances) & variances > 0
  log_step("Variable genes available for PCA: ", sum(usable))
  if (sum(usable) < 2L) {
    stop("Fewer than two variable genes are available for PCA")
  }
  variable_mat <- log_mat[usable, , drop = FALSE]
  selected <- order(variances[usable], decreasing = TRUE)
  selected <- head(selected, min(TOP_PCA_GENES, length(selected)))
  pca <- stats::prcomp(t(variable_mat[selected, , drop = FALSE]),
                       center = TRUE, scale. = FALSE)
  if (ncol(pca$x) < 2L) {
    stop("At least three samples are required to draw two PCA components")
  }
  explained <- pca$sdev^2 / sum(pca$sdev^2)
  point_groups <- as.character(design[[COLOR_BY]][
    match(rownames(pca$x), design$sample)
  ])
  point_colors <- unname(colors[point_groups])
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  log_step("Saving PCA plot to: ", output_path)
  grDevices::pdf(output_path, width = PLOT_WIDTH, height = PLOT_HEIGHT)
  on.exit(grDevices::dev.off(), add = TRUE)
  plot(pca$x[, 1], pca$x[, 2], col = point_colors, pch = 19,
       xlab = sprintf("PC1 (%.1f%%)", 100 * explained[1]),
       ylab = sprintf("PC2 (%.1f%%)", 100 * explained[2]),
       main = paste("PCA:", COLOR_BY))
  text(pca$x[, 1], pca$x[, 2], labels = rownames(pca$x),
       pos = 3, cex = 0.75, offset = 0.5)
  legend("topright", legend = names(colors), col = unname(colors),
         pch = 19, title = COLOR_BY, bty = "n")
}

# Save a gene-wise z-score heatmap with clustered genes and samples.
save_heatmap <- function(log_mat, design, colors, output_path) {
  row_sd <- apply(log_mat, 1, stats::sd)
  keep <- is.finite(row_sd) & row_sd > 0
  log_step("Variable genes available for heatmap: ", sum(keep), " of ", nrow(log_mat))
  if (sum(keep) < 2L) {
    stop("Fewer than two variable genes are available for the heatmap")
  }
  mat <- log_mat[keep, , drop = FALSE]
  means <- rowMeans(mat)
  row_sd <- row_sd[keep]
  z <- sweep(sweep(mat, 1, means, "-"), 1, row_sd, "/")
  z[z > Z_LIMIT] <- Z_LIMIT
  z[z < -Z_LIMIT] <- -Z_LIMIT

  log_step("Clustering heatmap rows and samples")
  row_order <- stats::hclust(stats::dist(z))$order
  col_order <- stats::hclust(stats::dist(t(z)))$order
  ordered_groups <- as.character(design[[COLOR_BY]][
    match(colnames(z)[col_order], design$sample)
  ])
  ordered_colors <- unname(colors[ordered_groups])
  ordered_mat <- z[row_order, col_order, drop = FALSE]
  ordered_names <- rownames(ordered_mat)
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  log_step("Saving heatmap to: ", output_path)
  grDevices::pdf(output_path, width = PLOT_WIDTH, height = PLOT_HEIGHT)
  on.exit(grDevices::dev.off(), add = TRUE)
  par(oma = c(0, 0, 2, 0))
  layout(matrix(c(1, 2), nrow = 2), heights = c(1.4, 5))
  palette <- grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101)

  par(mar = c(0, 5, 2, 8))
  plot.new()
  plot.window(xlim = c(0.5, ncol(ordered_mat) + 4.5), ylim = c(0, 1.5))
  rect(seq_len(ncol(ordered_mat)) - 0.45, 0.95,
       seq_len(ncol(ordered_mat)) + 0.45, 1.3,
       col = ordered_colors, border = NA)
  legend(ncol(ordered_mat) + 0.7, 1.45, legend = names(colors),
         fill = unname(colors), xjust = 0, yjust = 1, bty = "n",
         title = COLOR_BY, cex = 0.8, xpd = NA)
  mtext(paste("Sample groups:", COLOR_BY), side = 2, line = 3, cex = 0.8)
  scale_x <- seq(0.65, 3.65, length.out = length(palette) + 1L)
  rect(head(scale_x, -1), 0.25, tail(scale_x, -1), 0.5,
       col = palette, border = NA)
  text(c(0.65, 2.15, 3.65), rep(0.65, 3),
       labels = c(-Z_LIMIT, 0, Z_LIMIT), cex = 0.7)
  text(2.15, 0.82, "Row z-score", cex = 0.7)

  label_count <- min(MAX_ROW_LABELS, nrow(ordered_mat))
  label_rows <- unique(as.integer(round(seq(
    1, nrow(ordered_mat), length.out = label_count
  ))))
  label_margin <- min(18, max(8, ceiling(max(nchar(ordered_names[label_rows])) * 0.45)))
  par(mar = c(7, 5, 1, label_margin))
  graphics::image(seq_len(ncol(ordered_mat)), seq_len(nrow(ordered_mat)),
                  t(ordered_mat), col = palette, zlim = c(-Z_LIMIT, Z_LIMIT),
                  axes = FALSE, xlab = "", ylab = "", useRaster = TRUE)
  axis(1, at = seq_len(ncol(ordered_mat)),
       labels = colnames(ordered_mat), las = 2, cex.axis = 0.8)
  axis(4, at = label_rows, labels = ordered_names[label_rows],
       las = 2, cex.axis = 0.55)
  box()
  mtext("Samples", side = 1, line = 5.5)
  mtext("Genes (clustered)", side = 4, line = label_margin - 1)
  title(main = "Gene expression (row z-scores)", outer = TRUE, line = -1)
}

validate_parameters()
log_step("Starting PCA and heatmap workflow")
inputs <- read_inputs(DESIGN_FILE, COUNT_FILE, COLOR_BY)
design <- inputs$design
counts <- inputs$counts
colors <- group_colors(design, COLOR_BY)
log_step("Normalizing counts to log2 CPM")
normalized <- log2_cpm(counts)
log_step("Filtering low-count genes for PCA")
pca_counts <- filter_pca_genes(counts, design, MIN_COUNT, COLOR_BY)
pca_normalized <- normalized[rownames(pca_counts), , drop = FALSE]
save_pca(pca_normalized, design, colors, PCA_PLOT)
save_heatmap(normalized, design, colors, HEATMAP_PLOT)
log_step("Plot generation complete")
