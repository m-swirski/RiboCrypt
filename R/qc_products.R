# QC section (app v2, PLAN_PHASE2.md section 4): readers of the STORED QC products and the
# per-library summary every QC tab uses. Nothing here is computed from reads.
#
# Products and where their location comes from (never hard-coded):
#  - per-library QC table (STAR stats, biotypes, frame usage, TIS / TTS, end bias):
#    options(RiboCrypt.library_qc = <metadata_done_samples_extended_qc.csv>)
#  - pipeline QC files next to that table, each overridable by its own option:
#    codon_register_flags.fst (RiboCrypt.qc_register_flags), codon_register_lengths.fst
#    (RiboCrypt.qc_register_lengths), manual_reshift_log.csv (RiboCrypt.qc_reshift_log),
#    cell_identity/accepted_flags.csv (RiboCrypt.qc_cell_identity)
#  - digestion enzyme calls (INTERNAL): only when options(RiboCrypt.qc_digestion = <dir or csv>)
#  - collection: <collection>/QC_STATS/frames_per_library_length.fst (or option RiboCrypt.qc_frames),
#    <collection>/meta_collection_tables/meta_collection_table_{TIS,TTS}.fst
#  - study (directory of the library's file in the collection experiment):
#    ofst/read_length_distribution/<Run>.csv, ../trim/ fastp report
# Read counts in the frame / length tables are score-weighted (collapsed reads expanded); depth
# uses unique mappers.

qc_cache <- new.env(parent = emptyenv())

#' Read a file once per process (re-read when its path, size or modification time changes)
#' @param path character, existing file
#' @param reader function(path) returning the content
#' @param tag character, extra key part (e.g. the selected columns)
#' @keywords internal
qc_cached_read <- function(path, reader, tag = "") {
  info <- file.info(path)
  key <- paste(normalizePath(path), info$size, as.numeric(info$mtime), tag)
  hit <- qc_cache[[key]]
  if (!is.null(hit)) return(hit)
  value <- reader(path)
  assign(key, value, envir = qc_cache)
  value
}

#' Location of a pipeline QC file: its option, else the default file next to the library QC table
#' @param option character, option name (RiboCrypt.qc_*)
#' @param default character, file name relative to the directory of the library QC table, or NULL
#' (no default: only the option enables the product)
#' @param qc_table character, path of the library QC table (option RiboCrypt.library_qc)
#' @return existing file path or NULL
#' @keywords internal
qc_option_file <- function(option, default = NULL, qc_table = getOption("RiboCrypt.library_qc")) {
  p <- getOption(option)
  if (is.null(p) && !is.null(default) && is.character(qc_table) && length(qc_table) == 1L)
    p <- file.path(dirname(path.expand(qc_table)), default)
  if (!is.character(p) || length(p) != 1L || is.na(p)) return(NULL)
  p <- path.expand(p)
  if (file.exists(p) && !dir.exists(p)) p else NULL
}

#' Columns read from the library QC table, by section (names = labels shown in the app)
#' @keywords internal
qc_library_columns <- function() {
  list(
    id = c("Run", "BioProject", "study", "ScientificName", "LIBRARYTYPE", "YEAR", "INHIBITOR",
           "CELL_LINE", "TISSUE", "CONDITION", "sample_title", "LibraryLayout"),
    mapping = c(`Input reads` = "# of input reads", `Mapped` = "total mapped reads #",
                `Unique` = "Uniquely mapped reads #", `Multi-mapped` = "# of reads multimapped"),
    mapping_pct = c(`Mapped` = "total mapped reads %", `Unique` = "Uniquely mapped reads %",
                    `Multi-mapped` = "% of reads multimapped", `Too many loci` = "% of reads mapped to too many loci",
                    `Too short` = "% of reads unmapped: too short", `Soft clipped` = "Soft_Clipped_Reads_Pct"),
    biotype = c(`Protein coding` = "ProteinCoding_Pct", rRNA = "rRNA_Pct", lncRNA = "lncRNA_Pct",
                Pseudogene = "Pseudogene_Pct", `Other exonic` = "OtherExonic_Pct", Intron = "Intron_Pct",
                Intergenic = "Intergenic_Pct"),
    region = c(Leader = "Leader_Pct_mRNA", CDS = "CDS_Pct_mRNA", Trailer = "Trailer_Pct_mRNA"),
    end_bias = c(`5' A` = "A5'", `5' C` = "C5'", `5' G` = "G5'", `5' T` = "T5'",
                 `3' A` = "A3'", `3' C` = "C3'", `3' G` = "G3'", `3' T` = "T3'"),
    frame = c(`Frame 0` = "Frame_usage_0", `Frame +1` = "Frame_usage_1", `Frame +2` = "Frame_usage_2"),
    peaks = c(`TIS peak` = "tis_peak_strength", `TTS peak` = "tts_peak_strength",
              `Read length mode` = "Read_Length_Mode", `Strandedness` = "Library_Strandedness",
              `Sense %` = "Sense_Mapping_Pct", `Top read length` = "top_readlength"),
    tis = paste0("TIS_distr_", -2:4), tts = paste0("TTS_distr_A_site_", -3:3))
}

#' The library QC table (one row per Run): the columns of qc_library_columns() and of the Global
#' level's metrics (global_qc_metric_columns()). The only reader of this csv (QC pages and Global).
#' @param path character, the csv (option RiboCrypt.library_qc)
#' @return data.table keyed by Run, or NULL when the file is missing
#' @keywords internal
qc_library_table <- function(path = getOption("RiboCrypt.library_qc")) {
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) return(NULL)
  cols <- unique(c(unname(unlist(qc_library_columns())), unname(global_qc_metric_columns())))
  qc_cached_read(path, function(p) {
    tab <- suppressWarnings(data.table::fread(p, select = cols, showProgress = FALSE))
    tab <- tab[!duplicated(Run)]
    data.table::setkeyv(tab, "Run")
    tab
  }, tag = "library_qc")
}

#' Frames per library and read length of a collection (QC_STATS/frames_per_library_length.fst)
#' @param collection_dir character, collection directory
#' @param option NULL or a file path (vector named by collection) overriding the collection file
#' @return data.table(Run, mapper, read_length, frame0, frame1, frame2, offset) or NULL
#' @keywords internal
qc_frames_table <- function(collection_dir, option = getOption("RiboCrypt.qc_frames")) {
  path <- if (!is.null(collection_dir)) file.path(collection_dir, "QC_STATS", "frames_per_library_length.fst")
  if (is.null(path) || !file.exists(path)) {
    path <- NULL
    if (is.character(option)) {
      if (!is.null(names(option))) option <- option[names(option) == basename(collection_dir %||% "")]
      if (length(option) == 1L && file.exists(option)) path <- option
    }
  }
  if (is.null(path)) return(NULL)
  qc_cached_read(path, function(p) {
    tab <- fst::read_fst(p, columns = c("Run", "mapper", "read_length", "frame0", "frame1", "frame2", "offset"),
                         as.data.table = TRUE)
    tab[, psites := frame0 + frame1 + frame2]
    data.table::setkeyv(tab, c("Run", "mapper", "read_length"))
    tab
  }, tag = "frames")
}

#' Codon register flags per library (one row per Run x mapper)
#' @param path character or NULL
#' @return data.table or NULL
#' @keywords internal
qc_register_flags <- function(path = qc_option_file("RiboCrypt.qc_register_flags", "codon_register_flags.fst")) {
  if (is.null(path)) return(NULL)
  qc_cached_read(path, function(p) {
    tab <- fst::read_fst(p, columns = c("Run", "mapper", "codon_register_bad", "share_contradicted",
                                        "share_ok", "contradicted_lengths", "tested", "psites"),
                         as.data.table = TRUE)
    data.table::setkeyv(tab, c("Run", "mapper"))
    tab
  }, tag = "register_flags")
}

#' Codon register calls per library and read length (offset, flag, supported offset, P-sites)
#'
#' Also the fallback length table of collections without a frame table (no frame split).
#' @param path character or NULL
#' @return data.table(Run, mapper, read_length, offset, flag, supported_offset, psites) or NULL
#' @keywords internal
qc_register_lengths <- function(path = qc_option_file("RiboCrypt.qc_register_lengths", "codon_register_lengths.fst")) {
  if (is.null(path)) return(NULL)
  qc_cached_read(path, function(p) {
    tab <- fst::read_fst(p, columns = c("Run", "mapper", "length", "offset", "flag", "supported_offset", "psites"),
                         as.data.table = TRUE)
    data.table::setnames(tab, "length", "read_length")
    data.table::setkeyv(tab, c("Run", "mapper", "read_length"))
    tab
  }, tag = "register_lengths")
}

#' Parse the manual reshift log: one row per changed library x read length
#'
#' Log entries look like "all:liver_r1@28:-14->-15(37.2->49.0);unique:...": mapper, library label,
#' read length, old -> new offset, frame-0 share (%) before -> after.
#' @param log data.table(timestamp, exp, offsets, note)
#' @return data.table(timestamp, study, mapper, library, read_length, offset_from, offset_to,
#' frame0_from, frame0_to, note)
#' @keywords internal
qc_parse_reshift_log <- function(log) {
  empty <- data.table::data.table(timestamp = character(), study = character(), mapper = character(),
                                  library = character(), read_length = integer(), offset_from = integer(),
                                  offset_to = integer(), frame0_from = numeric(), frame0_to = numeric(),
                                  note = character())
  if (is.null(log) || !nrow(log)) return(empty)
  rx <- "^([^:]+):(.+)@([0-9]+):(-?[0-9]+)->(-?[0-9]+)(\\(([0-9.]+)->([0-9.]+)\\))?$"
  out <- data.table::rbindlist(lapply(seq_len(nrow(log)), function(i) {
    parts <- trimws(strsplit(as.character(log$offsets[i]), ";", fixed = TRUE)[[1]])
    parts <- parts[grepl(rx, parts)]
    if (!length(parts)) return(NULL)
    m <- regmatches(parts, regexec(rx, parts))
    data.table::data.table(timestamp = as.character(log$timestamp[i]), study = as.character(log$exp[i]),
                           mapper = vapply(m, `[`, "", 2), library = vapply(m, `[`, "", 3),
                           read_length = as.integer(vapply(m, `[`, "", 4)),
                           offset_from = as.integer(vapply(m, `[`, "", 5)),
                           offset_to = as.integer(vapply(m, `[`, "", 6)),
                           frame0_from = suppressWarnings(as.numeric(vapply(m, `[`, "", 8))),
                           frame0_to = suppressWarnings(as.numeric(vapply(m, `[`, "", 9))),
                           note = as.character(log$note[i]))
  }))
  if (!nrow(out)) empty else out
}

#' Manual reshifts (parsed) of the pipeline log
#' @keywords internal
qc_reshift_log <- function(path = qc_option_file("RiboCrypt.qc_reshift_log", "manual_reshift_log.csv")) {
  if (is.null(path)) return(qc_parse_reshift_log(NULL))
  qc_cached_read(path, function(p) qc_parse_reshift_log(data.table::fread(p, showProgress = FALSE)), tag = "reshift")
}

#' Reviewed cell-identity notes (study x cell-line label); display only, never used to relabel
#' @return data.table(study, label, reason, date) or NULL
#' @keywords internal
qc_cell_identity <- function(path = qc_option_file("RiboCrypt.qc_cell_identity", "cell_identity/accepted_flags.csv")) {
  if (is.null(path)) return(NULL)
  qc_cached_read(path, function(p) {
    tab <- data.table::fread(p, showProgress = FALSE)
    keep <- intersect(c("study", "label", "reason", "date"), names(tab))
    tab <- tab[, ..keep]
    tab[, label := tolower(as.character(label))]
    tab
  }, tag = "cell_identity")
}

#' Cell-identity note of a library (matched on BioProject and lower-case cell line / tissue label)
#' @param ci qc_cell_identity() table
#' @param bioproject character(1)
#' @param labels character, the library's cell line / tissue labels
#' @return character, reasons (possibly empty)
#' @keywords internal
qc_cell_identity_note <- function(ci, bioproject, labels) {
  if (is.null(ci) || !nrow(ci) || !length(bioproject) || is.na(bioproject)) return(character())
  wanted <- tolower(stats::na.omit(labels))
  unique(ci$reason[ci$study == bioproject & ci$label %in% wanted])
}

#' Digestion enzyme calls (INTERNAL product): read only when options(RiboCrypt.qc_digestion) is set
#' @param organism character, e.g. "Homo sapiens"
#' @param option NULL, a csv, or a directory holding current_<organism>.csv
#' @return data.table(Run, digestion, evidence) or NULL (option unset or no file)
#' @keywords internal
qc_digestion <- function(organism, option = getOption("RiboCrypt.qc_digestion")) {
  if (!is.character(option) || length(option) != 1L || is.na(option)) return(NULL)
  p <- path.expand(option)
  if (dir.exists(p)) p <- file.path(p, paste0("current_", gsub(" ", "_", tolower(organism)), ".csv"))
  if (!file.exists(p) || dir.exists(p)) return(NULL)
  qc_cached_read(p, function(f) {
    tab <- suppressWarnings(data.table::fread(f, select = c("Run", "digestion_final", "evidence_type"),
                                              showProgress = FALSE))
    data.table::setnames(tab, c("digestion_final", "evidence_type"), c("digestion", "evidence"), skip_absent = TRUE)
    tab[!duplicated(Run)]
  }, tag = "digestion")
}

#' Shifting table of a study: offset per library and read length
#' @param study_dir character, aligned/ directory of the study
#' @param mapper "all" or "unique"
#' @return data.table(Run, read_length, offset) or NULL
#' @keywords internal
qc_shifting_table <- function(study_dir, mapper = "all") {
  branch <- if (identical(mapper, "unique")) file.path(study_dir, "unique_mappers") else study_dir
  p <- file.path(branch, "pshifted", "shifting_table.rds")
  if (!file.exists(p)) return(NULL)
  qc_cached_read(p, function(f) {
    st <- readRDS(f)
    if (!is.list(st) || !length(st)) return(NULL)
    runs <- sub("(_Aligned.*|_pshifted)?\\.(ofst|bam)$", "", basename(names(st)))
    data.table::rbindlist(lapply(seq_along(st), function(i) {
      x <- data.table::as.data.table(st[[i]])
      if (!all(c("fraction", "offsets_start") %in% names(x))) return(NULL)
      data.table::data.table(Run = runs[i], read_length = as.integer(x$fraction), offset = as.integer(x$offsets_start))
    }))
  }, tag = "shifting_table")
}

#' Per-library frame and length table from the study's per-sample QC files
#'
#' Fallback for collections without a frame table: <aligned>[/unique_mappers]/QC_STATS/per_sample_qc/
#' v2_complete_TIS_windows/<mapper>/<Run>_frames.csv (P-sites per frame and read length, keyed by
#' Run) plus the offsets of the study's shifting table. Only for a few libraries (one study).
#' @param runs data.table(Run, study_dir)
#' @param max_runs integer, more Runs return NULL (too many small files for an interactive view)
#' @return data.table in the qc_length_table() format, or NULL
#' @keywords internal
qc_per_sample_lengths <- function(runs, max_runs = 400L) {
  if (!nrow(runs) || nrow(runs) > max_runs) return(NULL)
  out <- data.table::rbindlist(lapply(c("all", "unique"), function(mapper) {
    data.table::rbindlist(lapply(seq_len(nrow(runs)), function(i) {
      dir <- runs$study_dir[i]
      branch <- if (mapper == "unique") file.path(dir, "unique_mappers") else dir
      p <- file.path(branch, "QC_STATS", "per_sample_qc", "v2_complete_TIS_windows", mapper,
                     paste0(runs$Run[i], "_frames.csv"))
      if (!file.exists(p)) return(NULL)
      x <- data.table::fread(p, showProgress = FALSE)
      if (!all(c("frame", "score", "length") %in% names(x)) || !nrow(x)) return(NULL)
      w <- data.table::dcast(x, length ~ frame, value.var = "score", fun.aggregate = sum, fill = 0)
      for (f in c("0", "1", "2")) if (!f %in% names(w)) w[, (f) := 0]
      res <- data.table::data.table(Run = runs$Run[i], mapper = mapper, read_length = as.integer(w$length),
                                    frame0 = as.numeric(w[["0"]]), frame1 = as.numeric(w[["1"]]),
                                    frame2 = as.numeric(w[["2"]]))
      st <- qc_shifting_table(dir, mapper)
      res[, offset := if (is.null(st)) NA_integer_ else
        st[Run == runs$Run[i]][match(res$read_length, read_length), offset]]
      res
    }))
  }), fill = TRUE)
  if (!nrow(out)) return(NULL)
  out[, psites := frame0 + frame1 + frame2]
  out[]
}

#' Per-library length table: collection frame table, else per-sample QC files, else register table
#' @param frames qc_frames_table() or NULL
#' @param lengths qc_register_lengths() or NULL
#' @param runs data.table(Run, study_dir) (or a character of Runs: no per-sample fallback)
#' @param max_per_sample integer, Runs above this skip the per-sample fallback
#' @return data.table(Run, mapper, read_length, psites, frame0, frame1, frame2, offset); attribute
#' "source" = "frames" / "per_sample" / "register" / "none" (register: frame columns are NA)
#' @keywords internal
qc_length_table <- function(frames, lengths, runs, max_per_sample = 400L) {
  cols <- c("Run", "mapper", "read_length", "psites", "frame0", "frame1", "frame2", "offset")
  ids <- if (is.character(runs)) runs else runs$Run
  tagged <- function(x, source) { data.table::setattr(x, "source", source); x }
  if (!is.null(frames) && any(ids %in% frames$Run)) return(tagged(frames[Run %in% ids, ..cols], "frames"))
  if (!is.character(runs)) {
    ps <- qc_per_sample_lengths(runs, max_per_sample)
    if (!is.null(ps)) return(tagged(ps[, ..cols], "per_sample"))
  }
  if (!is.null(lengths) && any(ids %in% lengths$Run)) {
    return(tagged(lengths[Run %in% ids, .(Run, mapper, read_length, psites, frame0 = NA_real_,
                                          frame1 = NA_real_, frame2 = NA_real_, offset)], "register"))
  }
  tagged(data.table::data.table(Run = character(), mapper = character(), read_length = integer(),
                                psites = numeric(), frame0 = numeric(), frame1 = numeric(),
                                frame2 = numeric(), offset = integer()), "none")
}

#' Library summary of a length table: P-sites, top read length, frame-0 share there, best frame
#' @param len qc_length_table()
#' @return data.table(Run, psites_all, psites_unique, top_length, top_offset, frame0_top, best_frame_top,
#' frame0_all)
#' @keywords internal
qc_length_summary <- function(len) {
  if (!nrow(len)) return(data.table::data.table(Run = character(), psites_all = numeric(),
                                                psites_unique = numeric(), top_length = integer(),
                                                top_offset = integer(), frame0_top = numeric(),
                                                best_frame_top = integer(), frame0_all = numeric()))
  depth <- data.table::dcast(len[, .(psites = sum(psites, na.rm = TRUE)), by = .(Run, mapper)],
                             Run ~ mapper, value.var = "psites")
  for (m in c("all", "unique")) if (!m %in% names(depth)) depth[, (m) := NA_real_]
  data.table::setnames(depth, c("all", "unique"), c("psites_all", "psites_unique"))
  main <- len[mapper == "all"]
  if (!nrow(main)) main <- len[mapper == "unique"]
  top <- main[main[, .I[which.max(psites)], by = Run]$V1]
  top[, `:=`(frame0_top = frame0 / psites,
             best_frame_top = max.col(cbind(frame0, frame1, frame2), ties.method = "first") - 1L)]
  overall <- main[, .(frame0_all = sum(frame0) / sum(psites)), by = Run]
  out <- merge(depth[, .(Run, psites_all, psites_unique)],
               top[, .(Run, top_length = read_length, top_offset = offset, frame0_top, best_frame_top)],
               by = "Run", all = TRUE)
  merge(out, overall, by = "Run", all.x = TRUE)
}

#' The QC table of a collection: one row per library with metadata, summary metrics, flags and grade
#' @param runs data.table(Run, libtype, study_dir) of the collection experiment (qc_collection_runs())
#' @param qc qc_library_table() or NULL
#' @param len qc_length_table() of the runs
#' @param flags qc_register_flags() or NULL
#' @param digestion qc_digestion() or NULL
#' @param thresholds qc_grade_thresholds()
#' @return data.table, one row per Run (columns: see qc_metric_labels() plus grade, reasons)
#' @keywords internal
qc_collection_table <- function(runs, qc, len, flags = NULL, digestion = NULL,
                                thresholds = qc_grade_thresholds()) {
  tab <- data.table::copy(runs)
  cols <- qc_library_columns()
  keep <- c("Run", intersect(c(cols$id[-1], unname(cols$mapping_pct), unname(cols$biotype),
                               unname(cols$region), unname(cols$peaks), unname(cols$frame),
                               unname(cols$mapping)), names(qc)))
  if (!is.null(qc)) tab <- merge(tab, qc[Run %in% tab$Run, ..keep], by = "Run", all.x = TRUE, sort = FALSE)
  tab <- merge(tab, qc_length_summary(len), by = "Run", all.x = TRUE, sort = FALSE)
  tab[, register_bad := NA]
  tab[, register_lengths := NA_character_]
  if (!is.null(flags)) {
    f <- flags[Run %in% tab$Run & tested %in% TRUE,
               .(register_bad = any(codon_register_bad %in% TRUE),
                 register_lengths = paste(unique(stats::na.omit(contradicted_lengths[nzchar(contradicted_lengths)])),
                                          collapse = "; ")), by = Run]
    tab[f, `:=`(register_bad = i.register_bad, register_lengths = i.register_lengths), on = "Run"]
  }
  if (!is.null(digestion)) {
    calls <- digestion
    tab[calls, digestion := i.digestion, on = "Run"]
  }
  if (!"LIBRARYTYPE" %in% names(tab)) tab[, LIBRARYTYPE := NA_character_]
  tab[is.na(LIBRARYTYPE) | !nzchar(LIBRARYTYPE), LIBRARYTYPE := libtype]
  if (!"study" %in% names(tab)) tab[, study := NA_character_]
  tab[is.na(study) | !nzchar(study), study := basename(dirname(study_dir))]
  if (!"BioProject" %in% names(tab)) tab[, BioProject := sub("-.*", "", study)]
  g <- qc_grade(tab, thresholds)
  tab[, `:=`(grade = g$grade, reasons = g$reasons)]
  tab[]
}

#' Runs, library types and study directories of a collection experiment
#' @param df ORFik experiment of all_samples-<Organism>
#' @return data.table(Run, libtype, study_dir)
#' @keywords internal
qc_collection_runs <- function(df) {
  runs <- if ("Run" %in% colnames(df)) as.character(df$Run) else ORFik::bamVarName(df)
  data.table::data.table(Run = runs, libtype = as.character(df$libtype),
                         study_dir = dirname(as.character(df$filepath)))
}

#' Peer band of numeric values: median and the 10 / 90 % quantiles (per column of a matrix)
#' @param x numeric vector or matrix (libraries in rows)
#' @return data.table(median, lo, hi, n) (one row per column for a matrix)
#' @keywords internal
qc_peer_band <- function(x) {
  band <- function(v) {
    v <- v[is.finite(v)]
    if (!length(v)) return(c(NA_real_, NA_real_, NA_real_, 0))
    c(stats::median(v), stats::quantile(v, c(0.1, 0.9), names = FALSE), length(v))
  }
  m <- if (is.matrix(x)) t(apply(x, 2L, band)) else matrix(band(x), nrow = 1L)
  data.table::data.table(median = m[, 1], lo = m[, 2], hi = m[, 3], n = as.integer(m[, 4]))
}

#' Share of P-sites per read length, libraries x lengths (percent of each library's P-sites)
#' @param len qc_length_table()
#' @param mapper_type "all" or "unique"
#' @return numeric matrix (rows Runs, columns read lengths)
#' @keywords internal
qc_length_share_matrix <- function(len, mapper_type = "all") {
  sel <- len[len$mapper == mapper_type]
  if (!nrow(sel)) return(matrix(numeric(), 0, 0))
  w <- data.table::dcast(sel, Run ~ read_length, value.var = "psites", fill = 0)
  m <- as.matrix(w[, -1L, with = FALSE])
  rownames(m) <- w$Run
  100 * m / pmax(rowSums(m), 1)
}

#' Frame-0 share per read length, libraries x lengths (NA where a length has no P-sites)
#' @keywords internal
qc_frame0_matrix <- function(len, mapper_type = "all") {
  sel <- len[len$mapper == mapper_type & len$psites > 0]
  if (!nrow(sel) || all(is.na(sel$frame0))) return(matrix(numeric(), 0, 0))
  sel[, share := frame0 / psites]
  w <- data.table::dcast(sel, Run ~ read_length, value.var = "share")
  m <- as.matrix(w[, -1L, with = FALSE])
  rownames(m) <- w$Run
  m
}

#' Raw read length distribution of a library (all reads before the length filter)
#' @param study_dir character, directory of the library's files (aligned/)
#' @param run character
#' @return data.table(read_length, count, percent) or NULL
#' @keywords internal
qc_read_lengths_raw <- function(study_dir, run) {
  if (!length(study_dir) || is.na(study_dir)) return(NULL)
  p <- file.path(study_dir, "ofst", "read_length_distribution", paste0(run, ".csv"))
  if (!file.exists(p)) return(NULL)
  tab <- data.table::fread(p, showProgress = FALSE)
  if (!all(c("read_length", "percent") %in% names(tab))) return(NULL)
  tab
}

#' Metaprofile around start (TIS) or stop (TTS) codons from the stored collection motif tables
#' @param collection_dir character
#' @param anchor "TIS" or "TTS"
#' @param runs character, Runs to read
#' @param window integer(2), nt from the first nt of the anchor codon
#' @return numeric matrix libraries x positions, each row as percent of its window P-sites; NULL
#' when the table is missing
#' @keywords internal
qc_motif_profile <- function(collection_dir, anchor, runs, window = c(-30L, 60L)) {
  files <- metalocus_motif_files(file.path(collection_dir, "meta_collection_tables"))
  if (is.na(files[anchor])) return(NULL)
  runs <- intersect(runs, fst::metadata_fst(files[[anchor]])$columnNames)
  if (!length(runs)) return(NULL)
  m <- metalocus_read(files[[anchor]], runs, window, anchor)
  100 * m / pmax(rowSums(m), 1)
}

#' Collection band of a motif profile (cached per collection, anchor and window)
#' @keywords internal
qc_motif_band <- function(collection_dir, anchor, window = c(-30L, 60L)) {
  files <- metalocus_motif_files(file.path(collection_dir, "meta_collection_tables"))
  if (is.na(files[anchor])) return(NULL)
  qc_cached_read(files[[anchor]], function(p) {
    m <- qc_motif_profile(collection_dir, anchor, fst::metadata_fst(p)$columnNames, window)
    m <- m[rowSums(m) > 0, , drop = FALSE]
    cbind(position = as.integer(colnames(m)), qc_peer_band(m))
  }, tag = paste("band", anchor, paste(window, collapse = ":")))
}

#' QC data of a collection (cached per process; keyed by the input files and their modification times)
#' @param df ORFik experiment of all_samples-<Organism>
#' @return list(table = qc_collection_table(), lengths = qc_length_table() of all libraries,
#' source = length source, organism)
#' @keywords internal
qc_collection_data <- function(df) {
  dir <- rc_collection_dir(df)
  organism <- as.character(BiocGenerics::organism(df))
  files <- c(getOption("RiboCrypt.library_qc", ""),
             file.path(dir %||% "", "QC_STATS", "frames_per_library_length.fst"),
             qc_option_file("RiboCrypt.qc_register_flags", "codon_register_flags.fst") %||% "",
             qc_option_file("RiboCrypt.qc_register_lengths", "codon_register_lengths.fst") %||% "",
             getOption("RiboCrypt.qc_digestion", ""), unlist(getOption("RiboCrypt.qc_frames", "")))
  key <- paste(c("collection", ORFik::name(df), nrow(df), files, as.numeric(file.mtime(files)),
                 digest::digest(qc_grade_thresholds(), algo = "xxhash64")), collapse = "|")
  hit <- qc_cache[[key]]
  if (!is.null(hit)) return(hit)
  runs <- qc_collection_runs(df)
  len <- qc_length_table(qc_frames_table(dir), qc_register_lengths(), runs, max_per_sample = 0L)
  tab <- qc_collection_table(runs, qc_library_table(), len, qc_register_flags(), qc_digestion(organism))
  value <- list(table = tab, lengths = len, source = attr(len, "source"), organism = organism, key = key)
  assign(key, value, envir = qc_cache)
  value
}

#' QC rows and length table of a few libraries (one study or one library), with the per-sample
#' fallback when the collection has no frame table (cached per process)
#' @param data qc_collection_data()
#' @param run_ids character
#' @return list(table, lengths, source)
#' @keywords internal
qc_runs_data <- function(data, run_ids) {
  key <- paste(data$key, "runs", digest::digest(sort(run_ids), algo = "xxhash64"))
  hit <- qc_cache[[key]]
  if (!is.null(hit)) return(hit)
  value <- qc_runs_data_build(data, run_ids)
  assign(key, value, envir = qc_cache)
  value
}

#' @rdname qc_runs_data
#' @keywords internal
qc_runs_data_build <- function(data, run_ids) {
  tab <- data$table[Run %in% run_ids]
  if (identical(data$source, "frames")) {
    return(list(table = tab, lengths = data$lengths[Run %in% run_ids], source = "frames"))
  }
  len <- qc_length_table(NULL, NULL, tab[, .(Run, study_dir)])
  if (identical(attr(len, "source"), "none")) {
    return(list(table = tab, lengths = data$lengths[Run %in% run_ids], source = data$source))
  }
  base <- tab[, setdiff(names(tab), c(names(qc_length_summary(len))[-1], "grade", "reasons")), with = FALSE]
  tab <- merge(base, qc_length_summary(len), by = "Run", all.x = TRUE, sort = FALSE)
  g <- qc_grade(tab)
  tab[, `:=`(grade = g$grade, reasons = g$reasons)]
  list(table = tab, lengths = len, source = attr(len, "source"))
}

#' Collection matrices per read length (frame-0 share and P-site share), cached per collection data
#' @param data qc_collection_data()
#' @param mapper_type "all" or "unique"
#' @return list(frame0, share): libraries x read lengths matrices in % (frame-0 share of the length's
#' P-sites; share of the library's P-sites)
#' @keywords internal
qc_collection_matrices <- function(data, mapper_type = "all") {
  key <- paste(data$key, "matrices", mapper_type)
  hit <- qc_cache[[key]]
  if (!is.null(hit)) return(hit)
  f0 <- qc_frame0_matrix(data$lengths, mapper_type)
  value <- list(frame0 = if (length(f0)) 100 * f0 else f0, share = qc_length_share_matrix(data$lengths, mapper_type))
  assign(key, value, envir = qc_cache)
  value
}
