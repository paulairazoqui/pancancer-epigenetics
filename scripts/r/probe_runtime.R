args <- commandArgs(TRUE)
source("scripts/r/runtime_identity.R")
snapshot <- observe_stage(args[1])
jsonlite::write_json(list(snapshot = snapshot, sha256 = stage_hash(snapshot)),
                     args[2], auto_unbox = TRUE, null = "null")
cat(args[1], snapshot$executable, snapshot$bioc, length(snapshot$installed), stage_hash(snapshot), "\n")
for (p in list.files("scripts", pattern = "[.]R$", full.names = TRUE, recursive = TRUE)) parse(file = p)
