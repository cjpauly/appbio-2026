# Build transcript- and gene-level count matrices from Salmon quant.sf files.
# Transcript and gene rows are annotated with gene IDs and gene names from the GTF.
# Requires base R and Bioconductor package tximport; the script installs no packages.

# Directory containing one sample subdirectory per Salmon quantification.
INPUT_COUNTS_DIR <- "rnaseq/counts"
# GTF annotation containing transcript-to-gene relationships and gene names.
ANNOTATION_GTF <- "rnaseq/gtf/GRCh38.chr16.annotation.gtf"
# Directory where the output CSV matrices will be written.
OUTPUT_DIR <- "src/results"
# Output filename for the annotated transcript-level count matrix.
TRANSCRIPT_OUTPUT_FILE <- "transcript_counts.csv"
# Output filename for the annotated gene-level count matrix.
GENE_OUTPUT_FILE <- "gene_counts.csv"
# tximport count mode; "no" uses Salmon's estimated NumReads counts.
COUNTS_FROM_ABUNDANCE <- "no"

# Read one command-line option with a default value.
option_value <- function(args, name, default) {
  equals_prefix <- paste0("--", name, "=")
  equals_matches <- args[startsWith(args, equals_prefix)]
  if (length(equals_matches) > 0L) {
    return(sub(equals_prefix, "", equals_matches[length(equals_matches)], fixed = TRUE))
  }
  flag <- paste0("--", name)
  index <- match(flag, args)
  if (is.na(index) || index == length(args)) {
    return(default)
  }
  args[[index + 1L]]
}

# Override defaults with command-line parameters passed by the Makefile.
command_args <- commandArgs(trailingOnly = TRUE)
INPUT_COUNTS_DIR <- option_value(command_args, "input-counts-dir", INPUT_COUNTS_DIR)
ANNOTATION_GTF <- option_value(command_args, "annotation-gtf", ANNOTATION_GTF)
OUTPUT_DIR <- option_value(command_args, "output-dir", OUTPUT_DIR)
TRANSCRIPT_OUTPUT_FILE <- option_value(command_args, "transcript-output", TRANSCRIPT_OUTPUT_FILE)
GENE_OUTPUT_FILE <- option_value(command_args, "gene-output", GENE_OUTPUT_FILE)
COUNTS_FROM_ABUNDANCE <- option_value(command_args, "counts-from-abundance", COUNTS_FROM_ABUNDANCE)
if (!COUNTS_FROM_ABUNDANCE %in% c("no", "scaledTPM", "lengthScaledTPM")) {
  stop("COUNTS_FROM_ABUNDANCE must be 'no', 'scaledTPM', or 'lengthScaledTPM'")
}

# Extract a quoted attribute value from one or more GTF attribute strings.
extract_gtf_attribute <- function(attributes, key) {
  pattern <- paste0('(?:^|;)[[:space:]]*', key, '[[:space:]]+"([^"]+)"')
  matches <- regmatches(attributes, regexec(pattern, attributes, perl = TRUE))
  vapply(matches, function(match) {
    if (length(match) >= 2L) match[[2L]] else NA_character_
  }, character(1))
}

message("# Checking required input files")
if (!dir.exists(INPUT_COUNTS_DIR)) {
  stop("Counts directory does not exist: ", INPUT_COUNTS_DIR)
}
if (!file.exists(ANNOTATION_GTF)) {
  stop("GTF annotation does not exist: ", ANNOTATION_GTF)
}
if (!requireNamespace("tximport", quietly = TRUE)) {
  stop("The Bioconductor package 'tximport' is required in the active R environment.")
}

message("# Discovering Salmon quantifications in: ", INPUT_COUNTS_DIR)
sample_dirs <- list.files(INPUT_COUNTS_DIR, full.names = TRUE, recursive = FALSE)
sample_dirs <- sample_dirs[dir.exists(sample_dirs)]
if (length(sample_dirs) == 0L) {
  stop("No sample directories were found in: ", INPUT_COUNTS_DIR)
}
sample_dirs <- sort(sample_dirs)
sample_names <- basename(sample_dirs)
if (anyDuplicated(sample_names)) {
  stop("Sample directory names must be unique.")
}
quant_files <- file.path(sample_dirs, "quant.sf")
missing_quant_files <- quant_files[!file.exists(quant_files)]
if (length(missing_quant_files) > 0L) {
  stop("Missing quant.sf file(s): ", paste(missing_quant_files, collapse = ", "))
}
names(quant_files) <- sample_names
message("# Found ", length(quant_files), " sample quantification file(s)")

message("# Loading transcript annotations from: ", ANNOTATION_GTF)
gtf <- read.delim(
  ANNOTATION_GTF,
  header = FALSE,
  sep = "\t",
  quote = "",
  comment.char = "#",
  stringsAsFactors = FALSE,
  colClasses = "character",
  check.names = FALSE
)
if (ncol(gtf) != 9L) {
  stop("Expected a nine-column GTF file: ", ANNOTATION_GTF)
}

gene_rows <- gtf[gtf[[3L]] == "gene", , drop = FALSE]
gene_map <- unique(data.frame(
  gene_id = extract_gtf_attribute(gene_rows[[9L]], "gene_id"),
  gene_name = extract_gtf_attribute(gene_rows[[9L]], "gene_name"),
  stringsAsFactors = FALSE
))
if (nrow(gene_map) == 0L || anyNA(gene_map$gene_id) || anyNA(gene_map$gene_name)) {
  stop("The GTF must provide gene_id and gene_name attributes on gene records.")
}
gene_name_counts <- tapply(gene_map$gene_name, gene_map$gene_id, function(names) {
  length(unique(names))
})
if (any(gene_name_counts > 1L)) {
  stop("The GTF assigns multiple gene names to at least one gene ID.")
}
gene_map <- gene_map[!duplicated(gene_map$gene_id), , drop = FALSE]

transcript_rows <- gtf[gtf[[3L]] == "transcript", , drop = FALSE]
transcript_map <- unique(data.frame(
  transcript_id = extract_gtf_attribute(transcript_rows[[9L]], "transcript_id"),
  gene_id = extract_gtf_attribute(transcript_rows[[9L]], "gene_id"),
  stringsAsFactors = FALSE
))
if (nrow(transcript_map) == 0L || anyNA(transcript_map$transcript_id) || anyNA(transcript_map$gene_id)) {
  stop("The GTF must provide transcript_id and gene_id attributes on transcript records.")
}
if (anyDuplicated(transcript_map$transcript_id)) {
  stop("The GTF assigns at least one transcript ID to multiple gene IDs.")
}
transcript_gene_names <- gene_map$gene_name[
  match(transcript_map$gene_id, gene_map$gene_id)
]
if (anyNA(transcript_gene_names)) {
  stop("The GTF is missing a gene record for at least one transcript's gene ID.")
}
transcript_map$gene_name <- transcript_gene_names

message("# Importing transcript counts with tximport")
txi <- tximport::tximport(
  files = quant_files,
  type = "salmon",
  txOut = TRUE,
  countsFromAbundance = COUNTS_FROM_ABUNDANCE
)
transcript_ids <- rownames(txi$counts)
if (is.null(transcript_ids) || anyDuplicated(transcript_ids)) {
  stop("Imported transcript counts must have unique transcript IDs.")
}
if (!identical(colnames(txi$counts), sample_names)) {
  stop("Imported count columns do not match the discovered sample names.")
}
if (!is.numeric(txi$counts) || any(!is.finite(txi$counts))) {
  stop("Imported transcript counts must be finite numeric values.")
}
transcript_matches <- match(transcript_ids, transcript_map$transcript_id)
if (anyNA(transcript_matches)) {
  missing_transcripts <- transcript_ids[is.na(transcript_matches)]
  stop(
    "The GTF has no annotation for transcript(s): ",
    paste(head(missing_transcripts, 10L), collapse = ", ")
  )
}

message("# Building annotated transcript-level count matrix")
transcript_annotations <- transcript_map[transcript_matches, , drop = FALSE]
transcript_counts <- data.frame(
  transcript_id = transcript_ids,
  gene_id = transcript_annotations$gene_id,
  gene_name = transcript_annotations$gene_name,
  as.data.frame(txi$counts, check.names = FALSE),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

message("# Summing transcript counts by gene")
transcript_gene_ids <- transcript_annotations$gene_id
gene_counts <- rowsum(txi$counts, group = transcript_gene_ids, reorder = TRUE)
if (!isTRUE(all.equal(
  colSums(gene_counts),
  colSums(txi$counts),
  tolerance = 1e-10
))) {
  stop("Gene-level aggregation did not preserve the total counts per sample.")
}
gene_ids <- rownames(gene_counts)
gene_names <- gene_map$gene_name[match(gene_ids, gene_map$gene_id)]
if (anyNA(gene_names)) {
  stop("Could not find a gene name for at least one aggregated gene ID.")
}
gene_counts_with_names <- data.frame(
  gene_id = gene_ids,
  gene_name = gene_names,
  as.data.frame(gene_counts, check.names = FALSE),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

message("# Creating output directory: ", OUTPUT_DIR)
if (!dir.exists(OUTPUT_DIR)) {
  dir.create(OUTPUT_DIR, recursive = TRUE)
}
transcript_output_path <- file.path(OUTPUT_DIR, TRANSCRIPT_OUTPUT_FILE)
gene_output_path <- file.path(OUTPUT_DIR, GENE_OUTPUT_FILE)
if (identical(
  normalizePath(transcript_output_path, winslash = "/", mustWork = FALSE),
  normalizePath(gene_output_path, winslash = "/", mustWork = FALSE)
)) {
  stop("Transcript and gene output paths must be different.")
}

message("# Writing transcript counts to: ", transcript_output_path)
write.csv(transcript_counts, transcript_output_path, row.names = FALSE)
message("# Writing gene counts to: ", gene_output_path)
write.csv(gene_counts_with_names, gene_output_path, row.names = FALSE)
message("# Count matrix generation complete")
