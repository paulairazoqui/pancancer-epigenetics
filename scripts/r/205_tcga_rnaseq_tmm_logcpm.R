runtime_script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(runtime_script) != 1L) stop("Use an authenticated Rscript invocation")
runtime_root <- dirname(dirname(dirname(normalizePath(sub("^--file=", "", runtime_script)))))
source(file.path(runtime_root, "scripts", "r", "runtime_identity.R"))
runtime_receipt <- verify_stage_runtime("205", runtime_root)

# =============================================================================
# Normalize the authorized Notebook 205 RNA count exchange with edgeR TMM
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (Sys.getenv("PANCANCER_REBUILD_205") != "1" || length(args) != 3L) {
  stop("Notebook 205 authorization and a pinned staged exchange are required.")
}

required <- c("BiocManager", "digest", "jsonlite", "edgeR", "rhdf5")
for (package in required) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop("Missing R package: ", package)
  }
}
version_of <- function(package) as.character(utils::packageVersion(package))
versions <- c(
  R = as.character(getRversion()),
  Bioconductor = as.character(BiocManager::version()),
  setNames(vapply(required, version_of, character(1)), required)
)
expected <- c(R = "4.3.1", Bioconductor = "3.18", edgeR = "4.0.16", rhdf5 = "2.46.1")
if (!identical(versions[names(expected)], expected)) {
  stop("Expected R 4.3.1, Bioconductor 3.18, edgeR 4.0.16 and rhdf5 2.46.1.")
}
suppressPackageStartupMessages({
  library(edgeR)
  library(rhdf5)
})

sha256_file <- sha
if (!identical(sha256_file(args[1]), args[2])) {
  stop("The staged exchange manifest does not match its SHA-256.")
}
exchange <- jsonlite::read_json(args[1], simplifyVector = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L ||
    !isTRUE(file.size(script) == exchange$script$size_bytes) ||
    !identical(sha256_file(script), exchange$script$sha256)) {
  stop("The R script differs from the staged exchange declaration.")
}
settings <- list(method = "TMM", log = TRUE, prior_count = 2L, normalized_lib_sizes = TRUE)
if (
  !identical(exchange$schema_version, 1L) ||
  !identical(exchange$normalization[names(settings)], settings) ||
  !identical(exchange$orientation, "genes_x_samples") ||
  !identical(exchange$counts_dtype, "uint32")
) {
  stop("Incompatible normalization exchange.")
}

# Every file is confined to a candidate directory created by Notebook 205.
staged_path <- function(path) {
  parent <- normalizePath(dirname(path), winslash = "/", mustWork = TRUE)
  if (!startsWith(basename(parent), ".phase2-205-candidate-")) {
    stop("Normalization files must be staged by Notebook 205: ", path)
  }
  file.path(parent, basename(path))
}
identity <- function(path) list(size_bytes = file.size(path), sha256 = sha256_file(path))
input_path <- function(key) {
  entry <- exchange$inputs[[key]]
  path <- staged_path(entry$candidate)
  actual <- identity(path)
  if (!isTRUE(actual$size_bytes == entry$size_bytes) || !identical(actual$sha256, entry$sha256)) {
    stop("Staged exchange identity differs for ", key)
  }
  path
}
counts_path <- input_path("counts")
genes_path <- input_path("genes")
samples_path <- input_path("samples")
outputs <- lapply(exchange$outputs[c("expression", "factors", "session")], staged_path)
if (any(file.exists(c(unlist(outputs), args[3]))) || anyDuplicated(unlist(outputs))) {
  stop("Normalization candidates must have new, distinct paths.")
}

genes <- read.csv(genes_path, stringsAsFactors = FALSE, check.names = FALSE)
samples <- read.csv(samples_path, stringsAsFactors = FALSE, check.names = FALSE)
shape <- c(nrow(genes), nrow(samples))
if (
  !identical(shape, exchange$shape) || any(shape <= 0L) ||
  nrow(genes) != exchange$axes$genes$count || nrow(samples) != exchange$axes$samples$count ||
  anyNA(genes$gene_id) || any(!nzchar(genes$gene_id)) || anyDuplicated(genes$gene_id) ||
  anyNA(genes$matrix_row_index) || any(diff(genes$matrix_row_index) <= 0) ||
  anyNA(samples$case_submitter_id) || any(!nzchar(samples$case_submitter_id)) ||
  anyDuplicated(samples$case_submitter_id) ||
  !identical(samples$final_sample_column_index, seq_len(nrow(samples)) - 1L) ||
  !identical(h5readAttributes(counts_path, "counts")$orientation, "genes_x_samples")
) {
  stop("Invalid ordered RNA count and metadata axes.")
}

# rhdf5's default view reverses the h5py axes. Transpose each row block
# and read it as double to preserve the full range of uint32.
layout <- h5ls(counts_path, datasetinfo = TRUE)
if (!identical(layout$dim[layout$name == "counts"], paste(rev(shape), collapse = " x "))) {
  stop("The count matrix is not in genes-by-samples orientation.")
}
counts <- matrix(0, shape[1], shape[2])
for (start in seq.int(1L, shape[1], by = 256L)) {
  rows <- start:min(start + 255L, shape[1])
  block <- t(h5read(
    counts_path, "counts", index = list(NULL, rows), bit64conversion = "double"
  ))
  if (any(!is.finite(block) | block < 0 | block != floor(block))) {
    stop("Filtered count values must be nonnegative integers.")
  }
  counts[rows, ] <- block
}
rm(block)
library_sizes <- colSums(counts)
if (any(!is.finite(library_sizes) | library_sizes <= 0) ||
    !identical(as.numeric(library_sizes), as.numeric(exchange$library_sizes))) {
  stop("Filtered library sizes differ from the staged exchange.")
}
rownames(counts) <- genes$gene_id
colnames(counts) <- samples$case_submitter_id

dge <- DGEList(counts = counts, genes = genes, samples = samples)
rm(counts)
invisible(gc())
dge <- calcNormFactors(dge, method = "TMM")
factors <- dge$samples
factors$effective_library_size <- factors$lib.size * factors$norm.factors
if (
  !identical(as.numeric(factors$lib.size), as.numeric(library_sizes)) ||
  !identical(rownames(factors), samples$case_submitter_id) ||
  any(!is.finite(factors$norm.factors) | factors$norm.factors <= 0) ||
  any(!is.finite(factors$effective_library_size) | factors$effective_library_size <= 0)
) {
  stop("Invalid TMM library sizes or normalization factors.")
}
logcpm <- cpm(dge, log = TRUE, prior.count = 2, normalized.lib.sizes = TRUE)
rm(dge)
invisible(gc())
if (
  !identical(dim(logcpm), shape) || typeof(logcpm) != "double" ||
  !identical(rownames(logcpm), genes$gene_id) ||
  !identical(colnames(logcpm), samples$case_submitter_id)
) {
  stop("Unexpected log-CPM output axes or type.")
}

h5write(logcpm, file = outputs$expression, name = "logcpm", native = TRUE)
h5_file <- H5Fopen(outputs$expression)
dataset <- H5Dopen(h5_file, "logcpm")
h5writeAttribute("genes_x_samples", dataset, "orientation")
H5Dclose(dataset)
H5Fclose(h5_file)
for (start in seq.int(1L, nrow(logcpm), by = 256L)) {
  rows <- start:min(start + 255L, nrow(logcpm))
  written <- t(h5read(outputs$expression, "logcpm", index = list(NULL, rows)))
  if (any(!is.finite(written)) || !identical(written, unname(logcpm[rows, , drop = FALSE]))) {
    stop("Persisted log-CPM values differ or are nonfinite at row ", start)
  }
}
write.csv(factors, outputs$factors, row.names = FALSE)
written <- read.csv(outputs$factors, stringsAsFactors = FALSE, check.names = FALSE)
same_column <- function(column) {
  expected <- factors[[column]]
  actual <- written[[column]]
  if (is.numeric(expected)) {
    return(isTRUE(all.equal(actual, expected, tolerance = 1e-12)))
  }
  identical(as.character(actual), as.character(expected))
}
if (!identical(names(written), names(factors)) ||
    !all(vapply(names(factors), same_column, logical(1)))) {
  stop("Persisted normalization factors differ from the calculated factors.")
}
writeLines(enc2utf8(capture.output(sessionInfo())), outputs$session, useBytes = TRUE)

jsonlite::write_json(
  list(
    exchange_sha256 = args[2], shape = shape, normalization = settings,
    runtime = runtime_receipt, versions = as.list(versions), outputs = lapply(outputs, identity)
  ),
  args[3], auto_unbox = TRUE, digits = NA
)
