#!/usr/bin/env Rscript
# Precompute the differential products (differential_index / _results / _qc per study, plus
# differential_catalog and differential_studies) of one collection on the app product contract
# (R/precompute_contract.R, R/differential_study.R).
#
# Only PUBLIC online studies are built: a study is taken from the Ribo-seq done-sample metadata of
# NGS_pipeline, and its design from the FINAL_LIST.csv of each pipeline (KEEP = TRUE rows).
# Only STABLE studies are built when a stability table is given (library_stability product or a
# csv with study, stable): unstable studies are listed with status "unstable" and stay on the live
# fallback of the app.
#
# Resumable: a study whose three products are a contract hit is skipped. Writes into
# <out>/<collection name>/app_products (staging); publishing = copying that folder into the
# collection directory (see phase3/leadC/REPORT.md).
#
# Usage:
#   Rscript precompute_differential.R --pkg <RiboCrypt worktree> --collection <collection dir> \
#     --out <staging root> --organism "Homo sapiens" [--stability <csv>] [--studies a,b,c] \
#     [--workers 6] [--progress <file>] [--done <marker file>] [--lib <extra R library>] [--force] \
#     [--method edger4|deseq2|...]   (default: the package default, edger4; other backends are written to their
#                                     own files, differential_<method>/, and never replace the default's)

args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) return(default)
  if (i == length(args) || startsWith(args[i + 1L], "--")) TRUE else args[i + 1L]
}
lib <- arg("lib")
if (!is.null(lib)) .libPaths(c(lib, .libPaths()))
suppressMessages({
  library(data.table)
  if (is.null(arg("pkg"))) library(RiboCrypt) else devtools::load_all(arg("pkg"), quiet = TRUE)
})
rc <- function(name) get(name, envir = asNamespace("RiboCrypt"))
bio <- arg("bio_data", "~/livemount/Bio_data")
collection <- path.expand(arg("collection"))
out_root <- path.expand(arg("out"))
organism <- arg("organism")
exp_dir <- path.expand(arg("exp_dir", file.path(bio, "ORFik_experiments_local")))
workers <- as.integer(arg("workers", 4L))
progress_file <- arg("progress", file.path(out_root, paste0("differential_", basename(collection), ".progress.log")))
done_file <- arg("done", sub("\\.progress\\.log$", ".DONE", progress_file))
force <- isTRUE(arg("force", FALSE))
metadata_sources <- path.expand(file.path(bio, c("NGS_pipeline", "NGS_pipeline_RNA", "NGS_pipeline_disome", "NGS_pipeline_SSU"),
                                          "FINAL_LIST.csv"))
metadata_sources <- metadata_sources[file.exists(metadata_sources)]
options(RiboCrypt.differential_metadata = metadata_sources, RiboCrypt.product_root = out_root,
        RiboCrypt.product_root_first = TRUE)
out_dir <- file.path(out_root, basename(collection), "app_products")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
unlink(done_file)
say <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), " ", sprintf(...))
  cat(line, "\n", file = progress_file, append = TRUE, sep = "")
  message(line)
}

# Public studies of the organism: Ribo-seq studies of the online pipeline with an experiment
done <- fread(path.expand(file.path(bio, "NGS_pipeline", "metadata_done_samples_extended_qc.csv")),
              select = c("Run", "study", "ScientificName"))
available <- sub("\\.csv$", "", list.files(exp_dir, "\\.csv$"))
studies <- sort(unique(done[ScientificName == organism, study]))
studies <- studies[studies %in% available]
if (!is.null(arg("studies"))) studies <- intersect(strsplit(arg("studies"), ",")[[1]], studies)
status <- data.table(study = studies, status = "todo", reason = "", n_contrasts = 0L, n_tested = 0L, modalities = "",
                     n_libraries = 0L, seconds = NA_real_)
stab_file <- arg("stability")
if (!is.null(stab_file)) {
  stab <- fread(stab_file)
  stab[, study := sub("_(RNA-seq|disome|SSU)$", "", study)]  # companions carry the study name + suffix
  # Reasons that cannot change a per-study gene count table are ignored for THIS product: membership
  # of the collection / done-metadata csv (both lag behind the studies), collection-level staleness,
  # and codon register flags (reading frame only).
  ignore <- strsplit(arg("ignore_reasons", "not in collection,not in done metadata,downstream stale,codon register flag"), ",")[[1]]
  relevant <- function(r) {
    p <- trimws(gsub(" \\([0-9]+\\)", "", strsplit(r, ";")[[1]]))
    paste(setdiff(p[nzchar(p)], ignore), collapse = "; ")
  }
  stab[, reasons := vapply(as.character(reasons), relevant, character(1))]
  stab[, stable := stable | !nzchar(reasons)]
  # every modality of the study must be stable
  bad <- stab[, .(stable = all(stable), reasons = paste(unique(reasons[!stable]), collapse = "; ")), by = study][stable == FALSE]
  known <- unique(stab$study)
  status[study %in% bad$study, `:=`(status = "unstable", reason = bad$reasons[match(study, bad$study)])]
  status[!study %in% known, `:=`(status = "unstable", reason = "not in the stability table")]
}
todo <- status[status == "todo", study]
if (!is.null(arg("method"))) options(RiboCrypt.differential_method = arg("method"))
params <- rc("differential_params")()
pid <- function(base) rc("differential_product_id")(base, params$method)  # products of a non-default backend have their own ids / files
say("START %s: backend %s; %d public studies, %d to build (%d unstable -> live fallback), %d workers", basename(collection),
    params$method, nrow(status), length(todo), sum(status$status == "unstable"), workers)

build_one <- function(study) {
  t0 <- proc.time()[["elapsed"]]
  row <- list(study = study, status = "built", reason = "", n_contrasts = 0L, n_tested = 0L, modalities = "",
              n_libraries = 0L, seconds = NA_real_)
  res <- tryCatch({
    if (!force) {
      st <- vapply(c(pid("differential_index"), pid("differential_results"), pid("differential_qc")),
                   function(id) rc("rc_product_status")(id, collection, study, params = params)$status, character(1))
      if (all(st == "hit")) {
        idx <- rc("rc_product_get")(pid("differential_index"), collection, study)
        row$status <- "built"; row$reason <- "kept"
        row$n_contrasts <- uniqueN(idx$contrast_id); row$n_tested <- uniqueN(idx$contrast_id[idx$tested])
        row$modalities <- paste(unique(idx$measure[idx$kind == "modality"]), collapse = ",")
        return(row)
      }
    }
    inp <- rc("differential_study_inputs")(study, exp_dir, available, metadata_sources)
    row$n_libraries <- sum(vapply(inp$counts, ncol, integer(1)))
    row$modalities <- paste(names(inp$counts), collapse = ",")
    out <- rc("differential_study_run")(inp, alpha = params$alpha, max_contrasts = params$max_contrasts)
    if (!nrow(out$index)) {
      row$status <- "no_contrasts"; row$reason <- "no two cells of the design differ in one factor"
      return(row)
    }
    secs <- proc.time()[["elapsed"]] - t0
    runs <- unlist(lapply(inp$counts, colnames), use.names = FALSE)
    w <- function(id, value) rc("rc_product_write")(id, value, out_dir, key = study, inputs = inp$inputs, runs = runs, content = inp$content,
                                                    params = params, seconds = secs)
    w(pid("differential_results"), out$results); w(pid("differential_qc"), out$qc); w(pid("differential_index"), out$index)
    row$n_contrasts <- uniqueN(out$index$contrast_id); row$n_tested <- uniqueN(out$index$contrast_id[out$index$tested])
    row
  }, error = function(e) { row$status <- "failed"; row$reason <- substr(conditionMessage(e), 1L, 300L); row })
  res$seconds <- proc.time()[["elapsed"]] - t0
  res
}

write_catalog <- function(status) {
  built <- status[status == "built", study]
  idx <- rbindlist(lapply(built, function(s) tryCatch(rc("rc_product_get")(pid("differential_index"), collection, s), error = function(e) NULL)))
  if (nrow(idx)) rc("rc_product_write")(pid("differential_catalog"), idx, out_dir, params = params)
  rc("rc_product_write")(pid("differential_studies"), status, out_dir, params = params)
}

t_start <- proc.time()[["elapsed"]]
# One forked worker per study, no chunks (a large study must not block the others); every worker
# appends its own progress line. The catalog is refreshed by a side process every 5 minutes.
counter <- tempfile("diffcount_", tmpdir = dirname(progress_file))
file.create(counter)
build_logged <- function(study) {
  say("batch %s start", study)   # "batch ... start / end" lines: the job watcher's stall pattern
  r <- build_one(study)
  cat(study, "\n", file = counter, append = TRUE, sep = "")
  n <- length(readLines(counter, warn = FALSE))
  el <- proc.time()[["elapsed"]] - t_start
  say("PROGRESS %d/%d studies; %s %s (%s libraries, %.0f s); elapsed %.0f min; ETA %.0f min", n, length(todo), study, r$status,
      r$n_libraries, r$seconds, el / 60, el / n * (length(todo) - n) / 60)
  say("batch %s end (%s)", study, r$status)
  r
}
refresher <- parallel::mcparallel({
  repeat {
    Sys.sleep(300)
    done_now <- sub("\\.index\\.fst$", "", list.files(file.path(out_dir, dirname(rc("rc_products")(pid("differential_index"))$file)), "\\.index\\.fst$"))
    st <- copy(status); st[study %in% rc("rc_product_safe_key")(done_now) | study %in% done_now, status := "built"]
    try(write_catalog(st[status != "todo"]), silent = TRUE)
  }
}, detached = TRUE)
rows <- parallel::mclapply(todo, build_logged, mc.cores = workers, mc.preschedule = FALSE)
try(tools::pskill(refresher$pid), silent = TRUE)
for (i in seq_along(rows)) {
  r <- rows[[i]]
  if (!is.list(r)) r <- list(study = todo[i], status = "failed", reason = "worker died", n_contrasts = 0L, n_tested = 0L,
                             modalities = "", n_libraries = 0L, seconds = NA_real_)
  status[study == r$study, names(r) := r]
}
unlink(counter)
write_catalog(status)
fwrite(status, file.path(out_root, paste0(pid("differential_studies"), "_", basename(collection), ".csv")))
say("DONE %s (%s): built %d, no_contrasts %d, failed %d, unstable %d; %.0f min", basename(collection), params$method, sum(status$status == "built"),
    sum(status$status == "no_contrasts"), sum(status$status == "failed"), sum(status$status == "unstable"),
    (proc.time()[["elapsed"]] - t_start) / 60)
writeLines(c(format(Sys.time(), tz = "UTC", usetz = TRUE), capture.output(print(status[, .N, by = status]))), done_file)
