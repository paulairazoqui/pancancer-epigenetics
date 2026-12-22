runtime_script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(runtime_script) != 1L) stop("Use an authenticated Rscript invocation")
runtime_root <- dirname(dirname(dirname(normalizePath(sub("^--file=", "", runtime_script)))))
source(file.path(runtime_root, "scripts", "r", "runtime_identity.R"))
runtime_receipt <- verify_stage_runtime("800", runtime_root)

# Notebook 800 independently normalizes the authorized CPTAC-3 count exchange.

normalize <- function() {
  if (!identical(Sys.getenv("NOTEBOOK800_STAGE"), "normalize")) {
    stop("Notebook 800 R normalization is disabled. Owner must authorize normalize.")
  }
  id <- Sys.getenv("NOTEBOOK800_EXECUTION_ID")
  pin <- Sys.getenv("NOTEBOOK800_PREPARED_SHA256")
  if (!grepl("^[a-z0-9][a-z0-9_-]{0,63}$", id) ||
      !grepl("^[0-9a-f]{64}$", pin)) {
    stop("Set the Notebook 800 execution ID and authorized preparation SHA-256.")
  }

  packages <- c("edgeR", "rhdf5", "jsonlite", "digest")
  available <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  if (!all(available)) {
    stop("Missing required packages: ", paste(packages[!available], collapse = ", "))
  }

  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script_arg) != 1L) stop("Invoke the Notebook 800 script with Rscript.")
  script <- normalizePath(sub("^--file=", "", script_arg), winslash = "/")
  root <- dirname(dirname(dirname(script)))
  run <- file.path(root, "data/interim/phase8/executions", id)
  canonical <- function(path) {
    resolved <- normalizePath(path, winslash = "/", mustWork = TRUE)
    if (!identical(resolved, path)) stop("Noncanonical execution path: ", path)
    resolved
  }
  canonical(run)
  prepared <- canonical(file.path(run, "prepared"))
  final <- file.path(run, "normalized")
  if (file.exists(final)) stop("Normalized bundle already exists: ", final)

  staging <- tempfile(".normalization-", tmpdir = run)
  if (!dir.create(staging)) stop("Cannot create private normalization staging.")
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  snapshot <- file.path(staging, "prepared")
  dir.create(snapshot)
  copy_input <- function(name) {
    original <- canonical(file.path(prepared, name))
    copy <- file.path(snapshot, name)
    if (!file.copy(original, copy, overwrite = FALSE)) stop("Cannot snapshot: ", name)
    copy
  }
  manifest_path <- copy_input("manifest.json")
  if (!identical(sha(manifest_path), pin)) stop("Preparation SHA-256 mismatch.")
  manifest <- jsonlite::read_json(manifest_path)
  script_relative <- "scripts/r/800_cptac3_tmm_logcpm.R"
  script_sha <- sha(script)
  if (!identical(manifest$schema_version, 1L) ||
      !identical(manifest$execution_id, id) ||
      !identical(manifest$context$implementation[[script_relative]], script_sha)) {
    stop("Incompatible execution schema, ID or R implementation.")
  }

  config <- list(
    representation = "unstranded", reference = "broad_protein_coding",
    filter = "filterByExpr", group = "tcga_lineage",
    filter_defaults = list(min.count = 10L, min.total.count = 15L, large.n = 10L, min.prop = 0.7),
    keep_lib_sizes = FALSE, method = "TMM", log = TRUE,
    prior_count = 2L, output = "all_frozen_genes"
  )
  same_fields <- function(left, right) {
    if (is.list(left) && is.list(right)) {
      return(setequal(names(left), names(right)) &&
             all(vapply(names(right), function(key) same_fields(left[[key]], right[[key]]), logical(1))))
    }
    identical(left, right)
  }
  if (!same_fields(manifest$normalization, config)) stop("Incompatible normalization configuration.")
  known <- c("counts.h5", "genes.csv", "samples.csv", "frozen_reference.csv")
  if (!setequal(names(manifest$files), known)) stop("Unexpected preparation members.")
  feature <- manifest$context$phase4[["phase4.400.cross_system_shared_gene_universe"]]
  if (!same_fields(manifest$files[["frozen_reference.csv"]], feature[c("size_bytes", "sha256")])) {
    stop("Preparation uses a different frozen reference.")
  }
  get_verified <- function(name) {
    path <- copy_input(name)
    record <- manifest$files[[name]]
    if (!isTRUE(file.size(path) == record$size_bytes) || !identical(sha(path), record$sha256)) {
      stop("Preparation member identity mismatch: ", name)
    }
    path
  }

  read_table <- function(path) read.csv(
    path, colClasses = "character", check.names = FALSE, na.strings = character()
  )
  genes <- read_table(get_verified("genes.csv"))
  samples <- read_table(get_verified("samples.csv"))
  frozen_reference <- read_table(get_verified("frozen_reference.csv"))
  frozen <- sub("\\.[0-9]+$", "", frozen_reference$tumor_gene_id)
  gene_ids <- genes$ensembl_gene_id
  sample_ids <- samples$file_id
  check_axis <- function(values, expected) {
    if (!length(values) || anyNA(values) || any(!nzchar(values)) ||
        anyDuplicated(values) || !identical(values, unlist(expected, use.names = FALSE))) {
      stop("Prepared axis differs from the authorized ordering.")
    }
  }
  check_axis(gene_ids, manifest$axes$genes)
  check_axis(sample_ids, manifest$axes$samples)
  check_axis(frozen, manifest$axes$frozen_genes)
  if (!all(grepl("^ENSG[0-9]{11}(\\.[0-9]+_PAR_Y|_PAR_Y)?$", gene_ids)) ||
      !all(sub("\\.[0-9]+$", "", genes$gene_id) == gene_ids) ||
      !all(genes$gene_type == "protein_coding") || !all(frozen %in% gene_ids) ||
      anyNA(samples$tcga_lineage) || any(!nzchar(samples$tcga_lineage))) {
    stop("Incompatible count metadata or frozen features.")
  }

  counts_path <- get_verified("counts.h5")
  if (!identical(as.character(rhdf5::h5readAttributes(counts_path, "counts")$orientation),
                 "genes_x_samples")) {
    stop("Count dataset is missing its authorized orientation.")
  }
  # rhdf5's default read transposes an HDF5 dataset written by h5py.
  counts <- t(rhdf5::h5read(counts_path, "counts", bit64conversion = "double"))
  if (!identical(dim(counts), c(nrow(genes), nrow(samples))) ||
      any(!is.finite(counts) | counts < 0 | counts > 2^53 - 1 | counts != floor(counts))) {
    stop("Incompatible count matrix dimensions or integer counts.")
  }
  rownames(counts) <- gene_ids
  colnames(counts) <- sample_ids
  lineage <- factor(samples$tcga_lineage)
  full <- edgeR::DGEList(counts = counts, genes = genes, samples = samples, group = lineage)
  # The approved filter determines the broad TMM reference. All frozen genes
  # enter the output using effective library sizes from the filtered matrix.
  keep <- do.call(edgeR::filterByExpr, c(list(y = full, group = lineage), config$filter_defaults))
  if (!any(keep)) stop("The broad TMM filter retained zero genes.")
  filtered <- full[keep, , keep.lib.sizes = FALSE]
  if (any(filtered$samples$lib.size <= 0)) stop("A filtered library is empty.")
  filtered <- edgeR::normLibSizes(filtered, method = "TMM")
  factors <- filtered$samples
  effective <- factors$lib.size * factors$norm.factors
  if (any(!is.finite(effective) | effective <= 0)) stop("Invalid effective library sizes.")
  factors$effective_library_size <- effective
  logcpm <- edgeR::cpm(full$counts[frozen, , drop = FALSE],
                       lib.size = effective, log = TRUE, prior.count = 2)
  if (any(!is.finite(logcpm)) || !identical(rownames(logcpm), frozen) ||
      !identical(colnames(logcpm), sample_ids) || !identical(factors$file_id, sample_ids)) {
    stop("Normalized output or factor axes are incompatible.")
  }

  output <- file.path(staging, "normalized")
  dir.create(output)
  logcpm_path <- file.path(output, "logcpm.h5")
  rhdf5::h5write(logcpm, file = logcpm_path, name = "logcpm", native = TRUE)
  file <- rhdf5::H5Fopen(logcpm_path)
  dataset <- rhdf5::H5Dopen(file, "logcpm")
  rhdf5::h5writeAttribute("genes_x_samples", dataset, "orientation")
  rhdf5::H5Dclose(dataset)
  rhdf5::H5Fclose(file)
  axes <- rbind(
    data.frame(axis = "gene", position = seq_along(frozen), id = rownames(logcpm)),
    data.frame(axis = "sample", position = seq_along(sample_ids), id = colnames(logcpm))
  )
  old_options <- options(digits = 17)
  on.exit(options(old_options), add = TRUE)
  write.csv(axes, file.path(output, "axes.csv"), row.names = FALSE)
  write.csv(factors, file.path(output, "factors.csv"), row.names = FALSE)
  writeLines(enc2utf8(capture.output(sessionInfo())), file.path(output, "session.txt"), useBytes = TRUE)
  software <- as.list(vapply(packages, function(pkg) as.character(packageVersion(pkg)), character(1)))
  software$R <- as.character(getRversion())

  files <- c("logcpm.h5", "axes.csv", "factors.csv", "session.txt")
  records <- setNames(lapply(file.path(output, files), function(path) {
    list(size_bytes = file.size(path), sha256 = sha(path))
  }), files)
  jsonlite::write_json(
    list(
      schema_version = 1L, execution_id = id, prepared_sha256 = pin,
      r_script_sha256 = script_sha, normalization = config, runtime = runtime_receipt, software = software,
      filtering = list(
        broad_genes = nrow(full), retained_genes = sum(keep),
        frozen_retained_genes = sum(keep[match(frozen, gene_ids)])
      ),
      shape = as.list(dim(logcpm)), files = records
    ),
    file.path(output, "completion.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA
  )
  # Independent staging avoids shared writes and an atomic directory rename
  # publishes at most one nonempty completion. Abandoned staging is ignored.
  if (file.exists(final) || !file.rename(output, final)) stop("Could not publish normalized bundle.")
  cat("Published normalized execution", id, "with", nrow(logcpm), "genes and",
      ncol(logcpm), "samples.\n")
}

normalize()
