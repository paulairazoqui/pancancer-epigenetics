# Resolve before loading any contributed namespace.
canonical <- function(p) normalizePath(p, winslash = "/", mustWork = TRUE)
sha <- function(path) {
  # file.access() can disagree with actual Windows read access. Hash the
  # opened stream and require a complete read, including for large HDF5 files.
  stream <- file(path, "rb")
  on.exit(close(stream))
  result <- paste0(openssl::sha256(stream))
  if (!isTRUE(seek(stream) == file.size(path))) stop("Incomplete file read")
  result
}
hash_files <- function(paths) {
  paths <- sort(unique(canonical(paths)), method = "radix")
  as.list(setNames(vapply(paths, sha, character(1)), paths))
}

hub_files <- function() {
  paths <- unname(Sys.getenv(c("PANCANCER_EH7317", "PANCANCER_EH8558")))
  expected <- c(EH7317 = "99300ba1d45aec5d5fdcdb12b61923f7313b1600c4ec9c8b9ca573d09bfc1655",
                EH8558 = "e530dce40fed5d7eeee49a543f91756bf5316ce667871f7d577ecc139e6441d0")
  if (!identical(file.size(paths), c(8013256, 15313627)) ||
      !identical(unname(vapply(paths, sha, character(1))), unname(expected)))
    stop("Changed ExperimentHub resource")
  setNames(lapply(paths, function(p) list(path = canonical(p), bytes = file.size(p),
                                         sha256 = sha(p))), names(expected))
}

observe_stage <- function(stage) {
  direct <- switch(stage,
    "205" = , "800" = c("edgeR", "rhdf5"),
    "205-hg19" = c("minfi", "IlluminaHumanMethylation450kanno.ilmn12.hg19"),
    "451" = c("sesameData", "ExperimentHub", "AnnotationHub", "GenomeInfoDb",
              "GenomicRanges", "S4Vectors", "BiocGenerics"),
    stop("Unknown procedure"))
  version <- if (stage == "451") "4.6.1" else "4.3.1"
  home <- canonical(Sys.getenv("PANCANCER_R_HOME"))
  lib <- canonical(Sys.getenv("R_LIBS_USER"))
  launcher <- canonical(file.path(home, "bin/Rscript.exe"))
  exe <- canonical(commandArgs(FALSE)[1])
  if (!identical(as.character(getRversion()), version) || canonical(R.home()) != home ||
      exe != canonical(file.path(home, "bin/x64/Rterm.exe")) ||
      canonical(Sys.getenv("PANCANCER_RSCRIPT")) != launcher ||
      canonical(Sys.getenv("R_LIBS_USER")) != lib ||
      Sys.getenv("PANCANCER_R_STAGE") != stage || !"--vanilla" %in% commandArgs(FALSE))
    stop("Incorrect R invocation")
  .libPaths(lib, include.site = FALSE)
  if (!identical(canonical(.libPaths()), c(lib, file.path(home, "library"))))
    stop("Unexpected library path")
  roots <- unique(c(direct, "digest", "jsonlite", "openssl", "BiocManager", "BiocVersion",
                    "base", "compiler", "tools", "stats", "utils", "methods", "graphics",
                    "grDevices", "datasets"))
  db <- utils::installed.packages(noCache = TRUE)
  db <- db[!duplicated(db[, "Package"]), , drop = FALSE]
  deps <- tools::package_dependencies(roots, db = db, recursive = TRUE)
  needed <- tools::package_dependencies(roots, db = db, which = c("Depends", "Imports"),
                                        recursive = TRUE)
  # LinkingTo can name build-only headers absent from binary installations.
  # Keep installed build dependencies, and pin any absent build metadata.
  missing <- setdiff(unlist(deps), db[, "Package"])
  if (length(intersect(missing, unlist(needed)))) stop("Missing runtime dependency")
  pkgs <- sort(unique(c(roots, setdiff(unlist(deps), missing))), method = "radix")
  inventory <- setNames(lapply(pkgs, function(pkg) {
    path <- canonical(find.package(pkg))
    if (path != canonical(file.path(db[pkg, "LibPath"], pkg))) stop("Shadowed package")
    files <- c(file.path(path, c("DESCRIPTION", "NAMESPACE")),
               list.files(file.path(path, c("R", "libs", "Meta", "data", "extdata",
                                            "exec", "etc", "plugins", "modules")),
                          recursive = TRUE, full.names = TRUE, all.files = TRUE))
    files <- files[file.exists(files)]
    if (!length(files)) stop("Empty package")
    list(path = path, version = db[pkg, "Version"], built = db[pkg, "Built"],
         files = hash_files(files))
  }), pkgs)
  for (pkg in setdiff(loadedNamespaces(), "base")) {
    if (is.null(inventory[[pkg]]) ||
        canonical(getNamespaceInfo(pkg, "path")) != inventory[[pkg]]$path)
      stop("Unexpected loaded namespace: ", pkg)
  }
  bioc <- paste(strsplit(inventory$BiocVersion$version, ".", fixed = TRUE)[[1]][1:2], collapse = ".")
  required <- if (stage == "451") c(sesameData = "1.30.0", ExperimentHub = "3.2.2",
      AnnotationHub = "4.2.2") else if (stage == "205-hg19")
      c(minfi = "1.48.0", IlluminaHumanMethylation450kanno.ilmn12.hg19 = "0.6.1") else
      c(edgeR = "4.0.16", rhdf5 = "2.46.1")
  if (bioc != (if (stage == "451") "3.23" else "3.18") ||
      any(db[names(required), "Version"] != required)) stop("Wrong release")
  software <- as.list(c(R = version, setNames(db[c(direct, "jsonlite", "digest"), "Version"],
                                              c(direct, "jsonlite", "digest"))))
  if (stage != "800") software <- c(software, list(BiocManager = db["BiocManager","Version"],
                                                   Bioconductor = bioc))
  native <- list.files(file.path(home, "bin"), "\\.(dll|exe)$", full.names = TRUE,
                       recursive = TRUE, ignore.case = TRUE)
  locations <- sha("config/r_locations.json")
  if (!identical(locations, Sys.getenv("PANCANCER_R_LOCATIONS_SHA256"))) stop("R locations changed")
  list(stage = stage, locations_sha256 = locations, build_only_absent = as.list(missing), launcher = launcher, launcher_sha256 = sha(launcher),
       executable = exe, executable_sha256 = sha(exe), runtime = R.version.string,
       platform = R.version$platform, os = as.list(Sys.info()[c("sysname","release","version","machine")]),
       libraries = .libPaths(), installed = inventory, software = software, bioc = bioc,
       resources = if (stage == "451") hub_files() else list(),
       native = hash_files(native), blas = unname(extSoftVersion()["BLAS"]),
       lapack = La_version(), locale = Sys.getlocale(), rng = RNGkind(),
       environment = as.list(Sys.getenv(c("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS",
                                         "BLIS_NUM_THREADS","R_LIBS","R_LIBS_USER","R_LIBS_SITE",
                                         "R_DEFAULT_PACKAGES","LANG","TZ","PATH"))),
       flags = commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--") &
                                  !startsWith(commandArgs(FALSE), "--file=") & commandArgs(FALSE) != "--args"])
}

stage_hash <- function(snapshot) {
  digest::digest(jsonlite::toJSON(snapshot, auto_unbox = TRUE, null = "null"),
                 algo = "sha256", serialize = FALSE)
}

verify_stage_runtime <- function(stage, root) {
  snapshot <- observe_stage(stage)
  manifest <- file.path(root, "config", "runtime_approval.json")
  plan <- jsonlite::read_json(file.path(root, "config", "definitive_execution.json"))
  pin <- plan$runtime_approval_sha256
  if (is.null(pin) || !identical(pin, Sys.getenv("PANCANCER_RUNTIME_APPROVAL")) ||
      !identical(sha(manifest), pin)) stop("Unapproved R runtime")
  approval <- jsonlite::read_json(manifest)$stages[[stage]]
  observed <- stage_hash(snapshot)
  expected <- approval$r
  if (!identical(sha(manifest), pin) || !identical(observed, expected$sha256) ||
      !identical(canonical(expected$launcher), snapshot$launcher) ||
      !identical(expected$launcher_sha256, snapshot$launcher_sha256) ||
      !setequal(names(expected$software), names(snapshot$software)) ||
      !identical(snapshot$software[names(expected$software)], expected$software))
    stop("R identity differs from authorized runtime")
  files <- snapshot$native
  for (pkg in snapshot$installed) files[names(pkg$files)] <- pkg$files
  if (!setequal(names(files), names(expected$files)) ||
      !identical(files[names(expected$files)], expected$files)) stop("Incomplete file leases")
  for (path in c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)),
                 file.path(root, "scripts/r/runtime_identity.R"))) {
    if (!identical(sha(path), expected$scripts[[basename(path)]])) stop("Changed R script")
  }
  for (name in names(approval$annotations)) {
    item <- approval$annotations[[name]]
    if (!nzchar(item$provider) || !nzchar(item$release) ||
        !identical(sha(file.path(root, name)), item$sha256)) stop("Changed annotation snapshot")
  }
  list(stage = stage, approval = pin, sha256 = observed)
}

annotation_stage <- function(directory, paths) {
  # Only the launcher publishes. Reserve a fresh private subdirectory even
  # when a second R process is started with the same environment.
  pending <- Sys.getenv("PANCANCER_ANNOTATION_PENDING")
  finals <- c(paths, paste0(paths[[1]], ".runtime.json"))
  if (!nzchar(pending) || !dir.exists(pending) ||
      !identical(canonical(pending), file.path(canonical(directory), ".annotation-pending")) ||
      any(file.exists(finals))) stop("Missing reservation or existing annotation output")
  stage <- file.path(pending, "candidates")
  if (!dir.create(stage, showWarnings = FALSE)) stop("Occupied annotation stage")
  stage
}

record_annotation <- function(receipt, paths) {
  target <- paste0(paths[[1]], ".runtime.json")
  if (file.exists(target)) stop("Existing annotation receipt")
  resources <- if (receipt$stage == "451") hub_files() else list()
  hashes <- hash_files(paths)
  directory <- canonical(file.path(dirname(paths[[1]]), "..", ".."))
  names(hashes) <- file.path(directory, basename(names(hashes)))
  record <- list(runtime = receipt, resources = resources, outputs = hashes)
  temp <- tempfile(tmpdir = dirname(target))
  jsonlite::write_json(record, temp, auto_unbox = TRUE)
  if (!file.rename(temp, target)) stop("Cannot stage annotation receipt")
}
