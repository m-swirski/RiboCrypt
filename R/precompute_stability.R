# Library stability model (app v2 phase 3, workstream C): which libraries will most likely not
# change, so precompute jobs only build (and rebuild) what is needed.
#
#   library_stability(sources, organism, modality)  one row per library: stable + reasons
#   study_stability(lib)                            per study: n, n_stable, stable, reasons
#   library_stability_sources()                     paths of every source (options override)
#   stability_source_<name>(sources, lib)           one small reader per source
#
# A library is STABLE when it is done (study flags complete, in the done-sample metadata, in the
# collection, outputs on disk), its P-shift is fresh (the offsets on disk are the ones that were
# applied; nothing staged), and it is in no pending re-trim / re-shift / strand-rebuild /
# reprocess queue, Valen batch or board hold. Every source that says otherwise adds one reason.
#
# Unverifiable is NOT stable: when a source cannot be read, the libraries it covers get the
# reason "unknown: <source>", a warning is raised and the source is listed in
# attr(x, "sources_not_checked").

stability_modalities <- c("RFP", "RNA", "disome", "SSU")

#' Sources of the library stability model
#'
#' Every entry can be replaced with `options(RiboCrypt.stability_sources = list(...))` (merged
#' over the defaults with `utils::modifyList()`) or through `...`. Roots:
#' `options(RiboCrypt.stability_bio_data =)` (default `~/livemount/Bio_data`),
#' `options(RiboCrypt.stability_workspace =)` (default `~/shared_workspace`) and
#' `options(RiboCrypt.stability_scripts =)` (default `~/livemount/shared_scripts`).
#'
#' Entries: `projects` (pipeline directory per modality), `processed` (processed-data root per
#' modality), `suffix` (experiment name suffix), `collection_csv` (sprintf template of the
#' collection experiment, organism then suffix) with `collection_suffix`, `done_metadata` (per
#' modality, NA = the project has none), `flag_steps` (study flags that must exist), `codon_register`,
#' `jobs_dir` (agent_sync job JSON files), `board` + `board_roots`, `valen_lists` (per modality,
#' globs) + `valen_finalized` (globs of finalize logs), `retrim_plans` and `reshift_plans` (lists of
#' plan specifications), `strand_check`, `todo_processing`, `subset_days`,
#' `table_tolerance_min`, `use` (source names to run) and `inject` (named list of ready tables that
#' replace a source: used by tests).
#' @param ... entries that override the defaults and the option
#' @return named list
#' @keywords internal
library_stability_sources <- function(...) {
  bio <- path.expand(getOption("RiboCrypt.stability_bio_data", "~/livemount/Bio_data"))
  ws <- path.expand(getOption("RiboCrypt.stability_workspace", "~/shared_workspace"))
  scripts <- path.expand(getOption("RiboCrypt.stability_scripts", "~/livemount/shared_scripts"))
  megafst <- file.path(ws, "open_workspace", "claude-megafst")
  valen <- file.path(scripts, "massiveNGSpipe_scripts", "valen")
  b5 <- file.path(megafst, "valen_batch5_20261130", "batch5")
  late <- c("merged_lib", "covrle", "bigwig", "pcounts")
  defaults <- list(
    projects = c(RFP = file.path(bio, "NGS_pipeline"), RNA = file.path(bio, "NGS_pipeline_RNA"),
                 disome = file.path(bio, "NGS_pipeline_disome"), SSU = file.path(bio, "NGS_pipeline_SSU")),
    processed = c(RFP = file.path(bio, "processed_data"), RNA = file.path(bio, "processed_data", "RNA-seq"),
                  disome = file.path(bio, "processed_data", "disome"), SSU = file.path(bio, "processed_data", "SSU")),
    suffix = c(RFP = "", RNA = "_RNA-seq", disome = "_disome", SSU = "_SSU"),
    collection_csv = file.path(bio, "ORFik_experiments_local", "all_samples-%s%s.csv"),
    collection_suffix = c(RFP = "", RNA = "_RNA", disome = "_disome", SSU = "_SSU"),
    done_metadata = c(RFP = file.path(bio, "NGS_pipeline", "metadata_done_samples.csv"), RNA = NA_character_,
                      disome = NA_character_, SSU = file.path(bio, "NGS_pipeline_SSU", "metadata_done_samples.csv")),
    flag_steps = list(RFP = c("aligned", "exp", "ofst", "pshifted", "valid_pshift", late),
                      RNA = c("aligned", "exp", "ofst", late), disome = c("aligned", "exp", "ofst", late),
                      SSU = c("aligned", "exp", "ofst", late)),
    codon_register = file.path(bio, "NGS_pipeline", "codon_register_flags.fst"),
    jobs_dir = file.path(ws, "hakon_playground", "agent_sync", "state", "jobs"),
    board = file.path(ws, "hakon_playground", "AGENT_COORDINATION.md"),
    board_roots = c(ws, dirname(scripts), file.path(ws, "hakon_playground"), megafst),
    valen_lists = list(RFP = c(file.path(valen, "batch4", "valen_batch4_wave*.txt"),
                               file.path(b5, "valen_batch5_RFP_studies.txt"),
                               file.path(b5, "valen_batch5_retrim_RFP_studies.txt")),
                       RNA = file.path(b5, "valen_batch5_RNA_studies.txt"),
                       disome = file.path(b5, "valen_batch5_disome_studies.txt")),
    valen_finalized = c(file.path(valen, "valen_import_finalize_2*.csv"),
                        file.path(megafst, "valen_batch4_*review*", "valen_import_finalize_2*.csv")),
    retrim_plans = list(
      list(plan = file.path(megafst, "pshift_regression_20261122", "retrim_plan", "local_batch.csv"),
           verify = file.path(megafst, "pshift_regression_20261122", "retrim_plan", "reports", "wave_*_verify.csv")),
      list(plan = file.path(megafst, "reprocess_trimshift_20261130", "plan_runs.csv"),
           verify = file.path(megafst, "reprocess_trimshift_20261130", "reports", "wave_*_verify.csv")),
      list(plan = file.path(b5, "valen_batch5_retrim_runs.csv"), verify = NA_character_)),
    reshift_plans = list(
      list(plan = c(file.path(megafst, "pshift_review_20261201", "csv", "proposals_classified.csv.gz"),
                    file.path(megafst, "pshift_apply_20261201", "apply_plan.tsv")),
           applied = file.path(megafst, "pshift_apply_20261201", "APPLY_LOG.tsv"),
           excluded = file.path(megafst, "pshift_apply_20261201", "excluded.tsv"))),
    strand_check = file.path(bio, "NGS_pipeline_RNA", "strand_check_per_study.csv"),
    todo_processing = c(RNA = file.path(bio, "NGS_pipeline_RNA", "todo_processing.rds")),
    subset_days = 14, table_tolerance_min = 30,
    use = c("flags", "done_metadata", "collection", "outputs", "manual_logs", "subsets", "jobs", "valen",
            "retrim", "reshift", "strand", "codon_register", "board"),
    inject = list())
  utils::modifyList(utils::modifyList(defaults, as.list(getOption("RiboCrypt.stability_sources", list()))), list(...))
}

# ---- helpers -------------------------------------------------------------------------------------

stability_empty <- function() {
  data.table::data.table(Run = character(), study = character(), reason = character(), modality = character())
}

# Rows of a source: Run and/or study key, reason, optional modality (NA = every modality)
stability_rows <- function(Run = NA_character_, study = NA_character_, reason, modality = NA_character_) {
  n <- if (missing(study)) length(Run) else if (missing(Run)) length(study) else max(length(Run), length(study))
  if (!n) return(stability_empty())
  data.table::data.table(Run = rep_len(as.character(Run), n), study = rep_len(as.character(study), n),
                         reason = rep_len(as.character(reason), n), modality = rep_len(as.character(modality), n))
}

# Rows for libraries a source could not check + the note that ends in attr "sources_not_checked"
stability_unknown <- function(lib, source, why = "") {
  out <- if (NROW(lib)) stability_rows(Run = lib$Run, reason = paste0("unknown: ", source), modality = lib$modality) else stability_empty()
  data.table::setattr(out, "not_checked", paste0(source, if (nzchar(why)) paste0(" (", why, ")")))
  out
}

stability_bind <- function(...) {
  parts <- Filter(Negate(is.null), list(...))
  if (length(parts) == 1L && !data.table::is.data.table(parts[[1]])) parts <- parts[[1]]
  notes <- unlist(lapply(parts, attr, "not_checked", exact = TRUE))
  skipped <- unlist(lapply(parts, attr, "not_applicable", exact = TRUE))
  out <- data.table::rbindlist(c(list(stability_empty()), parts), use.names = TRUE, fill = TRUE)
  if (length(notes)) data.table::setattr(out, "not_checked", unique(notes))
  if (length(skipped)) data.table::setattr(out, "not_applicable", unique(skipped))
  out
}

stability_study_re <- "(?:GSE|PRJ[A-Z]{2}|[SED]RP)[0-9]+-[a-z][a-z0-9]*(?:_[a-z0-9]+)*(?:_RNA-seq|_disome|_SSU)?"

#' Study, accession and Run identifiers in free text (job argv, notes, list files, board rows)
#' @param text character
#' @return list(study = experiment names, accession = bare accessions, run = Run accessions)
#' @keywords internal
stability_tokens <- function(text) {
  text <- paste(as.character(text), collapse = "\n")
  grab <- function(pattern, x) unique(unlist(regmatches(x, gregexpr(pattern, x, perl = TRUE))))
  study <- grab(stability_study_re, text)
  rest <- gsub(stability_study_re, " ", text, perl = TRUE)
  study <- unique(sub("_[0-9]{6,}(_[a-z0-9]+)*$", "", study))
  # an organism is genus_species: "PRJNA1-strand" (job ids, file names) is the bare accession
  named <- grepl("-[a-z0-9]+_", study)
  bare <- c(grab("\\b(?:GSE|PRJ[A-Z]{2}|[SED]RP)[0-9]+\\b", rest), sub("-.*$", "", study[!named]))
  study <- study[named]
  list(study = study, accession = unique(bare),
       run = grab("\\b[SED]RR[0-9]{5,}\\b", text))
}

stability_read_text <- function(path, max_mb = 8) {
  if (!file.exists(path) || dir.exists(path) || file.size(path) > max_mb * 1024^2) return(character())
  con <- if (grepl("\\.gz$", path)) gzfile(path) else file(path)
  on.exit(close(con))
  tryCatch(readLines(con, warn = FALSE), error = function(e) character())
}

stability_token_rows <- function(tok, reason, modality = NA_character_) {
  stability_bind(stability_rows(Run = tok$run, reason = reason, modality = modality),
                 stability_rows(study = c(tok$study, tok$accession), reason = reason, modality = modality))
}

stability_glob <- function(patterns) {
  patterns <- patterns[!is.na(patterns) & nzchar(patterns)]
  unique(unlist(lapply(path.expand(patterns), Sys.glob)))
}

stability_first_col <- function(x, candidates) {
  hit <- candidates[candidates %in% names(x)]
  if (length(hit)) hit[1] else NA_character_
}

stability_organism_key <- function(x) tolower(gsub("[ ]+", "_", trimws(x)))

# ---- the libraries (universe) --------------------------------------------------------------------

#' Libraries of the pipeline FINAL lists
#'
#' @inheritParams library_stability
#' @return data.table(Run, study (experiment name), study_base (without the modality suffix),
#'  study_accession, BioProject, organism, modality, keep); attr "not_checked" names missing lists
#' @keywords internal
stability_source_final <- function(sources, organism = NULL, modality = stability_modalities) {
  notes <- character()
  parts <- lapply(modality, function(m) {
    path <- file.path(sources$projects[[m]], "FINAL_LIST.csv")
    if (!file.exists(path)) { notes <<- c(notes, paste0("final (", m, ": no FINAL_LIST.csv)")); return(NULL) }
    x <- data.table::fread(path, select = c("study_accession", "Run", "BioProject", "ScientificName", "KEEP"),
                           colClasses = list(character = c("study_accession", "Run", "BioProject", "ScientificName")))
    base <- paste0(x$study_accession, "-", stability_organism_key(x$ScientificName))
    data.table::data.table(Run = x$Run, study = paste0(base, sources$suffix[[m]]), study_base = base,
                           study_accession = x$study_accession, BioProject = x$BioProject,
                           organism = x$ScientificName, modality = m, keep = x$KEEP %in% TRUE)
  })
  lib <- data.table::rbindlist(c(list(data.table::data.table(
    Run = character(), study = character(), study_base = character(), study_accession = character(),
    BioProject = character(), organism = character(), modality = character(), keep = logical())), parts))
  wanted <- stability_organism_key(organism)
  if (!is.null(organism)) lib <- lib[which(stability_organism_key(lib$organism) %in% wanted), ]
  lib <- unique(lib, by = c("Run", "modality"))
  if (length(notes)) data.table::setattr(lib, "not_checked", notes)
  lib
}

# ---- done: flags, done-sample metadata, collection ------------------------------------------------

#' Study flags: every required step flag (`<project>/flags/<step>/<study>.rds`) must exist
#' @inheritParams stability_source_jobs
#' @return data.table(Run, study, reason, modality): "not done"
#' @keywords internal
stability_source_flags <- function(sources, lib) {
  stability_bind(lapply(unique(lib$modality), function(m) {
    one <- lib[lib$modality == m]
    dir <- file.path(sources$projects[[m]], "flags")
    if (!dir.exists(dir)) return(stability_unknown(one, "flags", paste(m, "flags directory missing")))
    studies <- unique(one$study)
    done <- rep(TRUE, length(studies))
    for (step in sources$flag_steps[[m]]) done <- done & paste0(studies, ".rds") %in% list.files(file.path(dir, step))
    stability_rows(study = studies[!done], reason = "not done", modality = m)
  }))
}

#' Done-sample metadata (`metadata_done_samples.csv`): the library must be listed
#' @inheritParams stability_source_jobs
#' @return data.table(Run, study, reason, modality): "not in done metadata"
#' @keywords internal
stability_source_done_metadata <- function(sources, lib) {
  stability_bind(lapply(unique(lib$modality), function(m) {
    path <- sources$done_metadata[m]
    if (is.na(path)) return(NULL) # the project keeps no done-sample metadata: flags + outputs decide
    one <- lib[lib$modality == m]
    if (!file.exists(path)) return(stability_unknown(one, "done_metadata", paste(m, "file missing")))
    done <- data.table::fread(path, select = "Run", colClasses = "character")$Run
    stability_rows(Run = setdiff(one$Run, done), reason = "not in done metadata", modality = m)
  }))
}

#' Collection experiment (`all_samples-<Organism><suffix>.csv`): the library must be a row
#' @inheritParams stability_source_jobs
#' @return data.table(Run, study, reason, modality): "not in collection". An organism without a
#'  collection of that assay is not applicable (no rows, attribute "not_applicable").
#' @keywords internal
stability_source_collection <- function(sources, lib) {
  groups <- unique(lib[, c("organism", "modality"), with = FALSE])
  stability_bind(lapply(seq_len(nrow(groups)), function(i) {
    m <- groups$modality[i]
    one <- lib[lib$organism == groups$organism[i] & lib$modality == m]
    path <- sprintf(sources$collection_csv, gsub(" ", "_", groups$organism[i]), sources$collection_suffix[[m]])
    if (!file.exists(path)) { # no collection of this assay for the organism: nothing to be a member of
      return(data.table::setattr(stability_empty(), "not_applicable", paste0("collection (", basename(path), " does not exist)")))
    }
    lines <- stability_read_text(path, max_mb = 64)
    start <- grep("^\"?libtype\"?,", lines)[1]
    if (is.na(start)) return(stability_unknown(one, "collection", paste(basename(path), "has no library table")))
    x <- data.table::fread(text = lines[start:length(lines)], colClasses = "character")
    runs <- if ("Run" %in% names(x)) x$Run else sub("\\.[A-Za-z]+$", "", basename(x$filepath))
    stability_rows(Run = setdiff(one$Run, runs), reason = "not in collection", modality = m)
  }))
}

# ---- outputs and P-shift freshness -----------------------------------------------------------------

stability_offsets_key <- function(x) {
  if (!is.data.frame(x) || !all(c("fraction", "offsets_start") %in% names(x))) return(NA_character_)
  i <- order(x$fraction)
  paste(as.integer(x$fraction[i]), as.integer(x$offsets_start[i]), sep = ":", collapse = ";")
}

stability_dir_info <- function(dir, pattern) {
  files <- list.files(dir, pattern = pattern)
  if (!length(files)) return(data.table::data.table(id = character(), mtime = numeric(), size = numeric()))
  info <- file.info(file.path(dir, files), extra_cols = FALSE)
  data.table::data.table(id = sub(pattern, "", files), mtime = as.numeric(info$mtime), size = as.numeric(info$size))
}

# Library files are named <Run>.<ext>, or <Run>_<...>.<ext> for paired-end libraries
stability_match_files <- function(runs, ids) {
  i <- match(runs, ids)
  miss <- is.na(i)
  if (any(miss)) i[miss] <- match(runs[miss], sub("_.*$", "", ids))
  i
}

# One mapper branch of one study: a row per requested Run
stability_scan_branch <- function(dir, runs, pshifted) {
  out <- data.table::data.table(Run = runs, has_raw = FALSE, raw_mtime = NA_real_, has_output = FALSE, out_mtime = NA_real_,
                                has_downstream = FALSE, down_mtime = NA_real_, table_entry = NA, table_mtime = NA_real_,
                                pending = FALSE, provenance = NA_character_, unfinalized = FALSE)
  raw <- stability_dir_info(file.path(dir, "ofst"), "\\.ofst$")
  i <- stability_match_files(runs, raw$id)
  ids <- ifelse(is.na(i), runs, raw$id[i]) # file stem of the library (paired-end: <Run>_2_Aligned...)
  out$has_raw <- !is.na(i); out$raw_mtime <- raw$mtime[i]
  cov_dir <- file.path(dir, "cov_RLE")
  cov <- stability_dir_info(cov_dir, if (pshifted) "_pshifted\\.cov(qs|rds)$" else "\\.cov(qs|rds)$")
  j <- stability_match_files(runs, cov$id)
  out$has_downstream <- !is.na(j); out$down_mtime <- cov$mtime[j]
  if (!pshifted) {
    out$has_output <- out$has_raw; out$out_mtime <- out$raw_mtime
    return(out)
  }
  pdir <- file.path(dir, "pshifted")
  shifted <- stability_dir_info(pdir, "_pshifted\\.ofst$")
  k <- stability_match_files(runs, shifted$id)
  out$has_output <- !is.na(k); out$out_mtime <- shifted$mtime[k]
  out$pending <- paste0(ids, ".rds") %in% list.files(file.path(pdir, ".offsets_pending"))
  table_path <- file.path(pdir, "shifting_table.rds")
  table <- if (file.exists(table_path)) tryCatch(readRDS(table_path), error = function(e) NULL)
  keys <- character()
  if (is.list(table) && length(table)) {
    keys <- sub("\\.ofst$", "", basename(names(table)))
    out$table_mtime <- as.numeric(file.mtime(table_path))
    out$unfinalized <- any(startsWith(names(table), "/storage/"))
  }
  out$table_entry <- ids %in% keys
  records <- list.files(file.path(pdir, ".offset_provenance"))
  for (r in which(paste0(ids, ".rds") %in% records & out$has_output)) {
    rec <- tryCatch(readRDS(file.path(pdir, ".offset_provenance", paste0(ids[r], ".rds"))), error = function(e) NULL)
    entry <- if (out$table_entry[r]) table[[match(ids[r], keys)]]
    same <- function(a, mtime, size) isTRUE(a$size == size) && isTRUE(abs(a$mtime - mtime) < 1e-3)
    ok <- is.list(rec) && !is.null(entry) && identical(stability_offsets_key(rec$offsets), stability_offsets_key(entry)) &&
      same(rec$shifted, shifted$mtime[k[r]], shifted$size[k[r]]) && same(rec$raw, raw$mtime[i[r]], raw$size[i[r]])
    out$provenance[r] <- if (ok) "ok" else "mismatch"
  }
  out
}

#' Scan the per-library outputs of the studies in `lib` (read-only)
#'
#' Per study and mapper branch (all, unique): raw OFST, the library output (P-shifted OFST for
#' Ribo-seq, OFST otherwise), the covRle downstream file, the saved shifting table (entry per
#' library, mtime, Valen path keys = import not finalized), staged offsets (`.offsets_pending`)
#' and the massiveNGSpipe offset provenance record (`.offset_provenance/<Run>.rds`: applied
#' offsets + identity of the raw and shifted files).
#' @inheritParams stability_source_jobs
#' @return data.table, one row per Run and existing branch (`branch` "all" / "unique"); a study
#'  without directory has one row per Run with `has_output = FALSE`
#' @keywords internal
stability_scan_outputs <- function(sources, lib) {
  groups <- unique(lib[, c("study", "study_base", "modality"), with = FALSE])
  data.table::rbindlist(lapply(seq_len(nrow(groups)), function(g) {
    m <- groups$modality[g]
    runs <- lib$Run[lib$study == groups$study[g] & lib$modality == m]
    aligned <- file.path(sources$processed[[m]], groups$study_base[g], "aligned")
    branches <- c(all = aligned, unique = file.path(aligned, "unique_mappers"))
    branches <- branches[c(TRUE, dir.exists(file.path(branches[["unique"]], "ofst")))]
    data.table::rbindlist(lapply(names(branches), function(b) {
      cbind(data.table::data.table(study = groups$study[g], modality = m, branch = b),
            stability_scan_branch(branches[[b]], runs, pshifted = m == "RFP"))
    }))
  }), use.names = TRUE)
}

#' Outputs present and P-shift fresh
#'
#' Reasons: "outputs missing" (no library output or no covRle), "queued: re-shift" (offsets staged
#' in `.offsets_pending`), "pshift stale" (provenance record does not match the saved table or the
#' files; without record: no table entry, or the table is more than `table_tolerance_min` newer
#' than every P-shifted file of the branch = table edited and nothing rewritten), "downstream
#' stale" (covRle older than the library output), "valen batch pending" (shifting table still has
#' Valen paths: imported, not finalized).
#' @inheritParams stability_source_jobs
#' @param scan result of [stability_scan_outputs()] (tests inject a table)
#' @return data.table(Run, study, reason, modality)
#' @keywords internal
stability_source_outputs <- function(sources, lib, scan = NULL) {
  if (is.null(scan)) scan <- stability_scan_outputs(sources, lib)
  if (!nrow(scan)) return(stability_empty())
  s <- data.table::copy(scan)
  tol <- as.numeric(sources$table_tolerance_min %||% 30) * 60
  newest <- s[, list(newest = suppressWarnings(max(out_mtime, na.rm = TRUE))), by = c("study", "modality", "branch")]
  s <- merge(s, newest, by = c("study", "modality", "branch"), sort = FALSE)
  rfp <- s$modality == "RFP"
  legacy_stale <- rfp & s$has_output & is.na(s$provenance) &
    (!(s$table_entry %in% TRUE) | (is.finite(s$newest) & !is.na(s$table_mtime) & s$table_mtime - s$newest > tol))
  flag <- function(which, reason) stability_rows(Run = s$Run[which], reason = reason, modality = s$modality[which])
  stability_bind(
    flag(!s$has_output | !s$has_downstream, "outputs missing"),
    flag(s$pending %in% TRUE, "queued: re-shift"),
    flag((rfp & s$provenance %in% "mismatch") | legacy_stale, "pshift stale"),
    flag(s$has_output & s$has_downstream & s$down_mtime < s$out_mtime - 60, "downstream stale"),
    flag(s$unfinalized %in% TRUE, "valen batch pending"))
}

#' Manual fix logs newer than the outputs they should have changed
#'
#' `manual_trim_fix_log.csv` (timestamp, exp, run): the Run's raw OFST is older than the fix =
#' "queued: re-trim". `manual_reshift_log.csv` (timestamp, exp): every P-shifted file of the study
#' is more than `table_tolerance_min` older than the entry = "pshift stale" (`manual_reshift()`
#' rewrites the files first and logs a few minutes later).
#' @inheritParams stability_source_outputs
#' @return data.table(Run, study, reason, modality)
#' @keywords internal
stability_source_manual_logs <- function(sources, lib, scan = NULL) {
  if (is.null(scan)) scan <- stability_scan_outputs(sources, lib)
  when <- function(x) as.numeric(as.POSIXct(x, tz = "UTC"))
  tol <- as.numeric(sources$table_tolerance_min %||% 30) * 60
  stability_bind(lapply(unique(lib$modality), function(m) {
    s <- scan[scan$modality == m]
    out <- list()
    trim <- file.path(sources$projects[[m]], "manual_trim_fix_log.csv")
    if (file.exists(trim) && nrow(s)) {
      x <- data.table::fread(trim, select = c("timestamp", "run"), colClasses = "character")
      x <- x[, list(fixed = max(when(timestamp))), by = "run"]
      raw <- s[, list(raw = suppressWarnings(min(raw_mtime, na.rm = TRUE))), by = "Run"]
      x <- merge(x, raw, by.x = "run", by.y = "Run")
      out$trim <- stability_rows(Run = x$run[!is.finite(x$raw) | x$raw < x$fixed], reason = "queued: re-trim", modality = m)
    }
    shift <- file.path(sources$projects[[m]], "manual_reshift_log.csv")
    if (file.exists(shift) && nrow(s)) {
      x <- data.table::fread(shift, select = c("timestamp", "exp"), colClasses = "character")
      x <- x[, list(logged = max(when(timestamp))), by = "exp"]
      newest <- s[, list(newest = suppressWarnings(max(out_mtime, na.rm = TRUE))), by = "study"]
      x <- merge(x, newest, by.x = "exp", by.y = "study")
      out$shift <- stability_rows(study = x$exp[is.finite(x$newest) & x$newest < x$logged - tol], reason = "pshift stale", modality = m)
    }
    stability_bind(out)
  }))
}

#' Processing subsets and to-do lists newer than the study's final flag
#'
#' A subset CSV in `<project>/processing_subsets` (written when a pipeline run is launched on
#' those Runs; only files of the last `subset_days` are read) or a BioProject in
#' `todo_processing.rds` marks "reprocess" while the study's `pcounts` flag is missing or older
#' than the file.
#' @inheritParams stability_source_jobs
#' @return data.table(Run, study, reason, modality)
#' @keywords internal
stability_source_subsets <- function(sources, lib, now = Sys.time()) {
  stability_bind(lapply(unique(lib$modality), function(m) {
    one <- lib[lib$modality == m]
    studies <- unique(one$study)
    flag <- as.numeric(file.mtime(file.path(sources$projects[[m]], "flags", "pcounts", paste0(studies, ".rds"))))
    names(flag) <- studies
    behind <- function(study, mtime) is.na(flag[study]) | flag[study] < mtime
    out <- list()
    files <- list.files(file.path(sources$projects[[m]], "processing_subsets"), pattern = "\\.csv$", full.names = TRUE)
    mt <- as.numeric(file.mtime(files))
    keep <- mt > as.numeric(now) - as.numeric(sources$subset_days %||% 14) * 86400
    for (f in files[keep]) {
      runs <- tryCatch(data.table::fread(f, select = "Run", colClasses = "character")$Run, error = function(e) character(),
                       warning = function(w) character())
      hit <- one[one$Run %in% runs]
      hit <- hit[behind(hit$study, mt[files == f])]
      if (nrow(hit)) out[[f]] <- stability_rows(Run = hit$Run, reason = "reprocess", modality = m)
    }
    todo <- sources$todo_processing[m]
    if (!is.na(todo) && file.exists(todo)) {
      ids <- as.character(unlist(readRDS(todo)))
      hit <- one[one$BioProject %in% ids | one$study_accession %in% ids]
      hit <- hit[behind(hit$study, as.numeric(file.mtime(todo)))]
      if (nrow(hit)) out$todo <- stability_rows(Run = hit$Run, reason = "reprocess", modality = m)
    }
    stability_bind(out)
  }))
}

# ---- queues: jobs, Valen, re-trim, re-shift, strand, register, board ----------------------------------

stability_job_reason <- function(text) {
  if (grepl("re-?trim", text, ignore.case = TRUE)) return("queued: re-trim")
  if (grepl("strand", text, ignore.case = TRUE)) return("strand rebuild")
  if (grepl("p-?shift|re-?shift", text, ignore.case = TRUE)) return("queued: re-shift")
  "reprocess"
}

#' Pending agent_sync jobs
#'
#' Reads `<jobs_dir>/*.json` (the store behind `agent_sync.py job list`). Active = queued, running,
#' held, or blocked without an end time. Studies and Runs are taken from the job id, note and argv,
#' and from the list files named in argv (.txt / .csv / .tsv / .sh below 8 MB, relative to the job's
#' cwd). Jobs whose note says read-only are skipped. The reason follows the job text: re-trim,
#' strand, P-shift / reshift, else "reprocess".
#' @param sources list from [library_stability_sources()]
#' @param lib data.table of libraries from [stability_source_final()]
#' @return data.table(Run, study, reason, modality)
#' @keywords internal
stability_source_jobs <- function(sources, lib) {
  dir <- sources$jobs_dir
  if (is.null(dir) || !dir.exists(dir)) return(stability_unknown(lib, "jobs", "job directory missing"))
  files <- list.files(dir, pattern = "\\.json$", full.names = TRUE)
  unreadable <- 0L
  out <- lapply(files, function(f) {
    raw <- paste(stability_read_text(f), collapse = "\n")
    if (!grepl("\"status\"\\s*:\\s*\"(queued|running|held|hold|blocked)\"", raw)) return(NULL)
    job <- tryCatch(jsonlite::fromJSON(raw, simplifyVector = FALSE), error = function(e) NULL)
    if (is.null(job)) { unreadable <<- unreadable + 1L; return(NULL) }
    if (identical(job$status, "blocked") && !is.null(job$ended)) return(NULL) # dependency failed: not pending
    note <- paste(unlist(job$note), collapse = " ")
    if (grepl("read[- ]?only", note, ignore.case = TRUE)) return(NULL)
    argv <- as.character(unlist(job$argv))
    text <- c(job$id, note, argv)
    paths <- argv[grepl("\\.(txt|csv|tsv|sh)$", argv)]
    relative <- !(startsWith(paths, "/") | startsWith(paths, "~"))
    paths[relative] <- file.path(job$cwd %||% ".", paths[relative])
    listed <- unlist(lapply(path.expand(as.character(paths)), stability_read_text))
    reason <- stability_job_reason(paste(job$id, note, paste(argv, collapse = " ")))
    # P-shift work only touches Ribo-seq, strand rebuilds only RNA-seq: a bare accession must not mark the other assay
    modality <- switch(reason, "queued: re-shift" = "RFP", "strand rebuild" = "RNA", NA_character_)
    stability_token_rows(stability_tokens(c(text, listed)), reason, modality)
  })
  out <- stability_bind(out)
  if (unreadable) {
    out <- stability_bind(out, stability_unknown(lib, "jobs", paste(unreadable, "active job file(s) unreadable")))
  }
  out
}

#' Valen batches that have not been imported and finalized
#'
#' A study on a batch list (`valen_lists`, per modality) is pending until a finalize log
#' (`valen_finalized`: csv with `exp`, `status`) newer than the list names it with status "ok".
#' Lists whose name contains "retrim" also give "queued: re-trim".
#' @inheritParams stability_source_jobs
#' @return data.table(Run, study, reason, modality)
#' @keywords internal
stability_source_valen <- function(sources, lib) {
  logs <- stability_glob(sources$valen_finalized)
  logs <- logs[!grepl("dryrun", logs)]
  finalized <- data.table::rbindlist(lapply(logs, function(f) {
    x <- tryCatch(data.table::fread(f, select = c("exp", "status"), colClasses = "character"), error = function(e) NULL)
    if (is.null(x)) return(NULL)
    data.table::data.table(exp = x$exp[x$status == "ok"], at = as.numeric(file.mtime(f)))
  }))
  parts <- list()
  for (m in names(sources$valen_lists)) {
    files <- stability_glob(sources$valen_lists[[m]])
    if (!length(files)) {
      parts[[m]] <- stability_unknown(lib[lib$modality == m], "valen", paste(m, "batch lists not found"))
      next
    }
    for (f in files) {
      tok <- stability_tokens(stability_read_text(f))
      keys <- c(tok$study, tok$accession)
      done <- if (nrow(finalized)) finalized$exp[finalized$at > as.numeric(file.mtime(f))] else character()
      # a finalized experiment clears its own name, its accession and its BioProject
      keys <- keys[!(keys %in% c(done, sub("-.*$", "", done), lib$BioProject[lib$study_base %in% done & lib$modality == m]))]
      parts[[f]] <- stability_bind(
        stability_rows(study = keys, reason = "valen batch pending", modality = m),
        if (grepl("retrim", basename(f))) stability_rows(study = keys, reason = "queued: re-trim", modality = m))
    }
  }
  stability_bind(parts)
}

#' Re-trim plans: planned Runs without a passed verification
#'
#' Each plan: `plan` = csv with a Run column (`Run` / `run`); rows are kept when `category` starts
#' with "retrim" and `in_final` is true (where those columns exist). `verify` = glob of wave
#' verification tables (`run`, `pass`): passed Runs are no longer pending.
#' @inheritParams stability_source_jobs
#' @return data.table(Run, study, reason, modality): "queued: re-trim"
#' @keywords internal
stability_source_retrim <- function(sources, lib) {
  truthy <- function(x) toupper(as.character(x)) %in% "TRUE"
  stability_bind(lapply(sources$retrim_plans, function(p) {
    if (!file.exists(p$plan)) return(stability_unknown(lib[lib$modality == "RFP"], "retrim", paste(basename(p$plan), "missing")))
    x <- data.table::fread(p$plan, colClasses = "character")
    col <- stability_first_col(x, c("Run", "run"))
    if (is.na(col)) return(stability_unknown(lib[lib$modality == "RFP"], "retrim", paste(basename(p$plan), "has no Run column")))
    if ("category" %in% names(x)) x <- x[startsWith(x$category, "retrim")]
    if ("in_final" %in% names(x)) x <- x[truthy(x$in_final) | !nzchar(x$in_final)]
    passed <- unlist(lapply(stability_glob(p$verify), function(f) {
      v <- tryCatch(data.table::fread(f, colClasses = "character"), error = function(e) NULL)
      rc <- if (!is.null(v)) stability_first_col(v, c("run", "Run"))
      if (is.null(v) || is.na(rc) || !"pass" %in% names(v)) return(character())
      v[[rc]][truthy(v$pass)]
    }))
    stability_rows(Run = setdiff(unique(x[[col]]), passed), reason = "queued: re-trim", modality = "RFP")
  }))
}

#' Re-shift plans: proposed offset changes that have not been applied
#'
#' Each plan: `plan` = table(s) with Run and read_length; rows with a `class` column count when it
#' starts with "apply" (to apply = "queued: re-shift") or "hold" ("re-shift proposal held");
#' `applied` = log with Run and read_length of applied changes; `excluded` = rows left out of the
#' apply set with `why` (already applied = done; anything else stays pending).
#' @inheritParams stability_source_jobs
#' @return data.table(Run, study, reason, modality)
#' @keywords internal
stability_source_reshift <- function(sources, lib) {
  key <- function(x) paste(x$Run, x$read_length)
  rfp <- lib[lib$modality == "RFP"]
  stability_bind(lapply(sources$reshift_plans, function(p) {
    missing <- p$plan[!file.exists(p$plan)]
    if (length(missing)) return(stability_unknown(rfp, "reshift", paste(basename(missing[1]), "missing")))
    done <- character()
    if (!is.null(p$applied) && file.exists(p$applied)) done <- key(data.table::fread(p$applied, colClasses = "character"))
    if (!is.null(p$excluded) && file.exists(p$excluded)) {
      ex <- data.table::fread(p$excluded, colClasses = "character")
      done <- c(done, key(ex[grepl("already", ex$why, ignore.case = TRUE)]))
    }
    stability_bind(lapply(p$plan, function(f) {
      x <- data.table::fread(f, colClasses = "character")
      if (!all(c("Run", "read_length") %in% names(x))) return(stability_unknown(rfp, "reshift", paste(basename(f), "has no Run / read_length")))
      class <- if ("class" %in% names(x)) x$class else rep("apply", nrow(x))
      open <- !(key(x) %in% done)
      stability_bind(
        stability_rows(Run = unique(x$Run[open & startsWith(class, "apply")]), reason = "queued: re-shift", modality = "RFP"),
        stability_rows(Run = unique(x$Run[open & startsWith(class, "hold")]), reason = "re-shift proposal held", modality = "RFP"))
    }))
  }))
}

#' RNA strand check: studies flagged as possibly counted on the wrong strand
#'
#' `strand_check_per_study.csv` (`id`, `possible_error`): flagged RNA studies are "strand rebuild"
#' until a strand decision exists for the study (`aligned/QC_STATS/rna_strand.csv` or a
#' `rna_strand_recount_*.csv` newer than the check). The queued rebuild batches themselves come
#' from [stability_source_jobs()].
#' @inheritParams stability_source_jobs
#' @return data.table(Run, study, reason, modality)
#' @keywords internal
stability_source_strand <- function(sources, lib) {
  rna <- lib[lib$modality == "RNA"]
  if (!nrow(rna)) return(stability_empty())
  path <- sources$strand_check
  if (is.null(path) || is.na(path)) return(stability_empty())
  if (!file.exists(path)) return(stability_unknown(rna, "strand", "strand check table missing"))
  x <- data.table::fread(path, colClasses = list(character = "id"))
  flagged <- intersect(x$id[x$possible_error %in% TRUE], rna$study_base)
  checked <- as.numeric(file.mtime(path))
  fixed <- vapply(flagged, function(s) {
    qc <- file.path(sources$processed[["RNA"]], s, "aligned", "QC_STATS")
    files <- c(file.path(qc, "rna_strand.csv"), list.files(qc, pattern = "^rna_strand_recount.*\\.csv$", full.names = TRUE))
    any(as.numeric(file.mtime(files)) > checked, na.rm = TRUE)
  }, logical(1))
  stability_rows(study = paste0(flagged[!fixed], sources$suffix[["RNA"]]), reason = "strand rebuild", modality = "RNA")
}

#' Codon register flags: libraries whose P-sites are in the wrong codon register
#'
#' `codon_register_flags.fst` (Run, mapper, codon_register_bad): a library flagged on either
#' mapper is expected to be re-shifted. Libraries missing from the table are not marked.
#' @inheritParams stability_source_jobs
#' @return data.table(Run, study, reason, modality): "codon register flag"
#' @keywords internal
stability_source_codon_register <- function(sources, lib) {
  rfp <- lib[lib$modality == "RFP"]
  path <- sources$codon_register
  if (!nrow(rfp) || is.null(path) || is.na(path)) return(stability_empty())
  if (!file.exists(path)) return(stability_unknown(rfp, "codon_register", "flag table missing"))
  x <- fst::read_fst(path, columns = c("Run", "codon_register_bad"), as.data.table = TRUE)
  stability_rows(Run = unique(x$Run[x$codon_register_bad %in% TRUE]), reason = "codon register flag", modality = "RFP")
}

#' Active holds of the coordination board
#'
#' Rows of the "Active holds and windows" table whose state does not start with DONE, READY or
#' SUPERSEDED (or that still say HELD / HOLD without "LIFTED"). Studies and Runs named in the row,
#' and in list files (.txt / .csv / .tsv paths resolvable under `board_roots`) named in the row,
#' get "board hold". An old hold is still a hold.
#' @inheritParams stability_source_jobs
#' @return data.table(Run, study, reason, modality)
#' @keywords internal
stability_source_board <- function(sources, lib) {
  path <- sources$board
  if (is.null(path) || !file.exists(path)) return(stability_unknown(lib, "board", "board file missing"))
  lines <- stability_read_text(path)
  start <- grep("^## +Active holds", lines)[1]
  if (is.na(start)) return(stability_unknown(lib, "board", "no 'Active holds' section"))
  later <- grep("^## ", lines)
  end <- c(later[later > start], length(lines) + 1L)[1] - 1L
  rows <- lines[start:end]
  rows <- rows[grepl("^\\|", rows) & !grepl("^\\| *(-+|Work) *\\|", rows)]
  stability_bind(lapply(rows, function(row) {
    cells <- trimws(strsplit(row, "|", fixed = TRUE)[[1]])
    cells <- cells[-1]
    state <- if (length(cells) >= 3L) cells[3] else ""
    closed <- grepl("^(DONE|READY|SUPERSEDED)", state)
    held <- grepl("\\b(HELD|HOLD)\\b(?! LIFTED)", state, perl = TRUE)
    if (closed && !held) return(NULL)
    refs <- unique(unlist(regmatches(row, gregexpr("[A-Za-z0-9_.~/-]+/[A-Za-z0-9_.-]+\\.(txt|csv|tsv)", row))))
    files <- unlist(lapply(refs, function(r) {
      cand <- c(path.expand(r), file.path(sources$board_roots, r))
      cand[file.exists(cand)][1]
    }))
    listed <- unlist(lapply(files[!is.na(files)], stability_read_text))
    stability_token_rows(stability_tokens(c(row, listed)), "board hold")
  }))
}

# ---- the model -------------------------------------------------------------------------------------

# Source rows -> library rows. A Run key matches the Run; a study key matches the experiment name,
# or (bare accession) the BioProject / study accession; with a modality on the row, the name
# without modality suffix matches too.
stability_match <- function(lib, rows) {
  if (!NROW(rows)) return(data.table::data.table(Run = character(), modality = character(), reason = character()))
  rows <- data.table::as.data.table(rows)
  for (col in c("Run", "study", "modality")) if (!col %in% names(rows)) rows[[col]] <- NA_character_
  hit <- function(i, j) data.table::data.table(Run = lib$Run[i], modality = lib$modality[i], reason = rows$reason[j])
  same_modality <- function(i, j) is.na(rows$modality[j]) | rows$modality[j] == lib$modality[i]
  out <- list()
  by_run <- which(!is.na(rows$Run))
  if (length(by_run)) {
    pairs <- merge(data.table::data.table(Run = lib$Run, i = seq_len(nrow(lib))),
                   data.table::data.table(Run = rows$Run[by_run], j = by_run), by = "Run", allow.cartesian = TRUE)
    pairs <- pairs[same_modality(pairs$i, pairs$j)]
    out$run <- hit(pairs$i, pairs$j)
  }
  by_study <- which(is.na(rows$Run) & !is.na(rows$study))
  for (col in c("study", "study_base", "BioProject", "study_accession")) {
    if (!length(by_study)) break
    pairs <- merge(data.table::data.table(id = lib[[col]], i = seq_len(nrow(lib))),
                   data.table::data.table(id = rows$study[by_study], j = by_study), by = "id", allow.cartesian = TRUE)
    pairs <- pairs[same_modality(pairs$i, pairs$j)]
    # the suffix-free name is the Ribo-seq experiment unless the row names its modality
    if (col == "study_base") pairs <- pairs[!is.na(rows$modality[pairs$j]) | lib$modality[pairs$i] == "RFP"]
    out[[col]] <- hit(pairs$i, pairs$j)
  }
  unique(data.table::rbindlist(out))
}

#' Stability of every library
#'
#' Stable = done, P-shift fresh and in no pending queue (see the file header). A library that a
#' source could not verify is NOT stable: reason "unknown: <source>", with a warning and
#' `attr(x, "sources_not_checked")`. Libraries with `KEEP = FALSE` are unstable ("not kept").
#' Libraries that are not in the FINAL list are not in the table: treat an absent Run as unstable.
#' @param sources list from [library_stability_sources()]
#' @param organism character or NULL (all), scientific name ("Homo sapiens")
#' @param modality character, any of "RFP", "RNA", "disome", "SSU"
#' @param now POSIXct, time written to `checked_at`
#' @return data.table(Run, study, BioProject, organism, modality, stable, reason, checked_at) with
#'  attributes "sources_checked", "sources_not_checked", "sources_not_applicable" (e.g. no
#'  collection of that assay) and "source_counts" (libraries marked per source and reason)
#' @keywords internal
library_stability <- function(sources = library_stability_sources(), organism = NULL,
                              modality = c("RFP", "RNA", "disome", "SSU"), now = Sys.time()) {
  modality <- assays <- match.arg(modality, stability_modalities, several.ok = TRUE)
  inject <- sources$inject %||% list()
  lib <- if (is.null(inject$final)) stability_source_final(sources, organism, modality) else {
    x <- data.table::as.data.table(inject$final)
    if (!"study_base" %in% names(x)) x$study_base <- sub("(_RNA-seq|_disome|_SSU)$", "", x$study)
    if (!"study_accession" %in% names(x)) x$study_accession <- sub("-.*$", "", x$study)
    if (!"keep" %in% names(x)) x$keep <- TRUE
    x <- x[which(x[["modality"]] %in% assays), ]
    wanted <- stability_organism_key(organism)
    if (!is.null(organism)) x <- x[which(stability_organism_key(x$organism) %in% wanted), ]
    x
  }
  not_checked <- attr(lib, "not_checked", exact = TRUE)
  reasons <- list(final = data.table::data.table(Run = lib$Run[!lib$keep], modality = lib$modality[!lib$keep], reason = "not kept"))
  scan <- NULL
  not_applicable <- character()
  for (name in sources$use) {
    rows <- if (!is.null(inject[[name]])) inject[[name]] else tryCatch({
      fn <- get(paste0("stability_source_", name), mode = "function")
      if (name %in% c("outputs", "manual_logs")) {
        if (is.null(scan)) scan <- inject$scan %||% stability_scan_outputs(sources, lib)
        fn(sources, lib, scan = scan)
      } else fn(sources, lib)
    }, error = function(e) stability_unknown(lib, name, conditionMessage(e)))
    not_checked <- c(not_checked, attr(rows, "not_checked", exact = TRUE))
    not_applicable <- c(not_applicable, attr(rows, "not_applicable", exact = TRUE))
    reasons[[name]] <- stability_match(lib, rows)
  }
  all_reasons <- data.table::rbindlist(reasons, idcol = "source")
  per_lib <- unique(all_reasons[, c("Run", "modality", "reason"), with = FALSE])
  per_lib <- per_lib[, list(reason = paste(sort(unique(reason)), collapse = "; ")), by = c("Run", "modality")]
  out <- merge(lib[, c("Run", "study", "BioProject", "organism", "modality"), with = FALSE], per_lib,
               by = c("Run", "modality"), all.x = TRUE, sort = FALSE)
  out$reason[is.na(out$reason)] <- ""
  out$stable <- !nzchar(out$reason)
  out$checked_at <- format(now, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  data.table::setcolorder(out, c("Run", "study", "BioProject", "organism", "modality", "stable", "reason", "checked_at"))
  data.table::setorderv(out, c("organism", "modality", "study", "Run"))
  counts <- unique(all_reasons)[, list(libraries = .N), by = c("source", "modality", "reason")]
  data.table::setattr(out, "sources_checked", c("final", sources$use))
  data.table::setattr(out, "sources_not_checked", unique(as.character(not_checked)))
  data.table::setattr(out, "sources_not_applicable", unique(not_applicable))
  data.table::setattr(out, "source_counts", counts)
  if (length(not_checked)) {
    warning("Library stability: source(s) not checked, affected libraries are 'unknown' (not stable): ",
            paste(unique(not_checked), collapse = "; "), call. = FALSE)
  }
  out[]
}

#' Stability per study
#' @param lib data.table from [library_stability()]
#' @return data.table(study, BioProject, organism, modality, n, n_stable, stable (all libraries
#'  stable), reasons ("; " separated, with the number of libraries per reason))
#' @keywords internal
study_stability <- function(lib) {
  lib <- data.table::as.data.table(lib)
  summarise <- function(reason) {
    parts <- unlist(strsplit(reason[nzchar(reason)], "; ", fixed = TRUE))
    if (!length(parts)) return("")
    tab <- sort(table(parts), decreasing = TRUE)
    paste0(names(tab), " (", as.integer(tab), ")", collapse = "; ")
  }
  out <- lib[, list(BioProject = BioProject[1], n = .N, n_stable = sum(stable), stable = all(stable),
                    reasons = summarise(reason)), by = c("study", "organism", "modality")]
  data.table::setcolorder(out, c("study", "BioProject", "organism", "modality", "n", "n_stable", "stable", "reasons"))
  data.table::setorderv(out, c("organism", "modality", "study"))
  out[]
}

#' Register the stability product (called from the central product registration)
#'
#' `library_stability`: one file per organism collection (`<collection>/app_products/
#' library_stability.fst`) with the libraries of all modalities of that organism.
#' @return the registration, invisibly
#' @keywords internal
rc_register_stability_products <- function() {
  rc_product_register(
    "library_stability", file = "library_stability.fst", scope = "collection", version = 1L, format = "fst",
    schema = c(Run = "character", study = "character", BioProject = "character", organism = "character",
               modality = "character", stable = "logical", reason = "character", checked_at = "character"),
    description = "Per library: stable (done, P-shift fresh, in no pending queue) or the reasons it may still change")
}
