# Depletion oligos tab of the QC section: tables of the massiveNGSpipe product
# `massiveNGSpipe::oligo_candidates_update()` stored in <collection result folder>/QC/:
#  - oligo_rrna_peaks.csv            rRNA fragment peaks (biological depletion-oligo candidates)
#  - oligo_technical_organism.csv    adapters and recurrent overrepresented non-rRNA sequences
#  - oligo_technical_by_library.csv  per library: adapter, dimer / too short / too long %, top-N shares
#  - oligo_rrna_peaks_by_study.csv, oligo_overrepresented_by_library.csv, oligo_candidates_manifest.json
# QC only: the shares are lower bounds from the most abundant unique sequences per library; no read is removed.

#' File names of the depletion-oligo product
#' @return named character (table id -> file name)
#' @keywords internal
qc_oligo_files <- function() {
  c(peaks = "oligo_rrna_peaks.csv", technical = "oligo_technical_organism.csv",
    by_library = "oligo_technical_by_library.csv", peaks_by_study = "oligo_rrna_peaks_by_study.csv",
    overrepresented_by_library = "oligo_overrepresented_by_library.csv", manifest = "oligo_candidates_manifest.json")
}

#' Folder holding the depletion-oligo tables of a collection
#'
#' `<ORFik::resFolder(collection)>/QC`, or options(RiboCrypt.depletion_oligos_dir = <dir>) (one folder for every
#' collection, or a character vector named by collection name) for a staged copy.
#' @param df ORFik experiment of the collection, or NULL
#' @return character(1) folder or NULL
#' @keywords internal
qc_oligo_dir <- function(df) {
  opt <- getOption("RiboCrypt.depletion_oligos_dir")
  if (is.character(opt) && length(opt)) {
    nm <- if (!is.null(df)) tryCatch(ORFik::name(df), error = function(e) NA_character_) else NA_character_
    p <- if (is.null(names(opt))) opt[[1]] else if (!is.na(nm) && nm %in% names(opt)) opt[[nm]] else NA_character_
    if (!is.na(p)) return(path.expand(p))
  }
  dir <- rc_collection_dir(df)
  if (is.null(dir)) return(NULL)
  file.path(dir, "QC")
}

#' Depletion-oligo tables of a folder (cached per process, keyed by the files and their modification times)
#' @param dir character(1) folder (qc_oligo_dir()) or NULL
#' @return NULL when none of the three main tables exists, else list(peaks, technical, by_library = data.table
#'  or NULL each, manifest = list or NULL, files = named character of existing paths, key)
#' @keywords internal
qc_oligo_tables <- function(dir) {
  if (!is.character(dir) || length(dir) != 1L || is.na(dir) || !dir.exists(dir)) return(NULL)
  files <- file.path(dir, qc_oligo_files())
  names(files) <- names(qc_oligo_files())
  files <- files[file.exists(files)]
  if (!any(c("peaks", "technical", "by_library") %in% names(files))) return(NULL)
  key <- paste(c("oligos", files, as.numeric(file.mtime(files))), collapse = "|")
  hit <- rc_mem_get("qc", key)
  if (!is.null(hit)) return(hit)
  read <- function(id) {
    if (is.na(files[id])) return(NULL)
    tryCatch(data.table::fread(files[[id]], integer64 = "double", colClasses = list(character = c("Run", "study"))),
             error = function(e) NULL, warning = function(w) suppressWarnings(
               data.table::fread(files[[id]], integer64 = "double")))
  }
  manifest <- if (!is.na(files["manifest"])) tryCatch(jsonlite::read_json(files[["manifest"]]), error = function(e) NULL)
  value <- list(peaks = read("peaks"), technical = read("technical"), by_library = read("by_library"),
                manifest = manifest, files = files, key = key)
  rc_mem_set("qc", key, value)
  value
}

#' Display table of the rRNA fragment peaks
#' @param x oligo_rrna_peaks.csv as data.table
#' @param compact TRUE (phones): fewer columns
#' @return data.table with display column names
#' @keywords internal
qc_oligo_peaks_display <- function(x, compact = FALSE) {
  if (is.null(x) || !nrow(x)) return(NULL)
  col <- function(n, default = NA) if (n %in% names(x)) x[[n]] else rep(default, nrow(x))
  d <- data.table::data.table(
    Rank = as.integer(col("rank")),
    rRNA = as.character(col("class")),
    Record = as.character(col("record")),
    Position = ifelse(is.na(col("seed_start")), NA_character_, paste0(col("seed_start"), "-", col("seed_end"))),
    `45S position` = ifelse(is.na(col("source_start")), NA_character_,
                            paste0(col("source_acc"), ":", col("source_start"))),
    `Oligo (antisense)` = as.character(col("oligo_antisense")),
    `GC %` = as.numeric(col("oligo_gc_pct")),
    `Mean share %` = as.numeric(col("mean_share_pct")),
    `Median share %` = as.numeric(col("median_share_pct")),
    Libraries = as.integer(col("n_libraries")),
    Studies = as.integer(col("n_studies")))
  if (compact) d <- d[, c("Rank", "rRNA", "Position", "Oligo (antisense)", "Mean share %"), with = FALSE]
  d
}

#' Display table of the technical candidates (adapters and recurrent overrepresented sequences)
#' @param x oligo_technical_organism.csv as data.table
#' @param compact TRUE (phones): fewer columns
#' @return data.table with display column names
#' @keywords internal
qc_oligo_technical_display <- function(x, compact = FALSE) {
  if (is.null(x) || !nrow(x)) return(NULL)
  col <- function(n, default = NA) if (n %in% names(x)) x[[n]] else rep(default, nrow(x))
  kind <- as.character(col("kind"))
  kind <- ifelse(kind == "adapter", "Adapter", ifelse(kind == "overrepresented_non_rRNA", "Overrepresented (non-rRNA)", kind))
  d <- data.table::data.table(
    Kind = kind, Rank = as.integer(col("rank")), Sequence = as.character(col("sequence")),
    Width = as.integer(col("width")), Label = as.character(col("label")),
    Libraries = as.integer(col("n_libraries")), Studies = as.integer(col("n_studies")),
    `Median dimer %` = as.numeric(col("median_dimer_pct")),
    `Median too short %` = as.numeric(col("median_too_short_pct")),
    `Median adapter trimmed %` = as.numeric(col("median_adapter_trimmed_pct")),
    `Mean share %` = 100 * as.numeric(col("mean_share_supporting")),
    `Max share %` = 100 * as.numeric(col("max_share")))
  if (compact) d <- d[, c("Kind", "Sequence", "Label", "Libraries"), with = FALSE]
  d
}

#' Display table of the per-library technical summary
#' @param x oligo_technical_by_library.csv as data.table
#' @param compact TRUE (phones): fewer columns
#' @return data.table with display column names
#' @keywords internal
qc_oligo_by_library_display <- function(x, compact = FALSE) {
  if (is.null(x) || !nrow(x)) return(NULL)
  col <- function(n, default = NA) if (n %in% names(x)) x[[n]] else rep(default, nrow(x))
  d <- data.table::data.table(
    Run = as.character(col("Run")), Study = as.character(col("study")), Adapter = as.character(col("adapter")),
    `Dimer %` = as.numeric(col("dimer_pct")), `Too short %` = as.numeric(col("too_short_pct")),
    `Too long %` = as.numeric(col("too_long_pct")), `Adapter trimmed %` = as.numeric(col("adapter_trimmed_pct")),
    `Top-N share %` = 100 * as.numeric(col("top_n_share")),
    `rRNA share (top N) %` = 100 * as.numeric(col("rRNA_share_topN")),
    `rRNA RPF-length share (top N) %` = 100 * as.numeric(col("rRNA_rpf_share_topN")),
    `Top sequence` = as.character(col("top1_seq")), `Top share %` = 100 * as.numeric(col("top1_share")),
    `Top class` = as.character(col("top1_class")))
  if (compact) d <- d[, c("Run", "Adapter", "Dimer %", "Too short %", "rRNA share (top N) %"), with = FALSE]
  d
}

#' Adapter per library for the "Grades by: Adapter" grouping (does not change any grade)
#' @param runs character Runs (the QC table rows)
#' @param tables qc_oligo_tables() or NULL
#' @return character, adapter per Run ("NA" when unknown or the table is missing)
#' @keywords internal
qc_oligo_adapter_of <- function(runs, tables) {
  out <- rep("NA", length(runs))
  x <- tables$by_library
  if (is.null(x) || !all(c("Run", "adapter") %in% names(x))) return(out)
  a <- as.character(x$adapter)[match(as.character(runs), as.character(x$Run))]
  ok <- !is.na(a) & nzchar(a)
  out[ok] <- a[ok]
  out
}

#' Depletion oligos tab: UI (content of a tab)
#' @param id module id
#' @keywords internal
qc_depletion_oligos_ui <- function(id) {
  ns <- shiny::NS(id)
  spin <- function(x) shinycssloaders::withSpinner(x, color = "#0dc5c1")
  dl <- function(what, label) shiny::downloadButton(ns(paste0("dl_", what)), label, class = "btn-outline-secondary btn-sm")
  card <- function(title, what, ..., help = NULL)
    bslib::card(full_screen = TRUE, bslib::card_header(title),
                bslib::card_body(shiny::div(class = "rc-oligo-dl", dl(what, "Full table (csv)")), ...,
                                 if (!is.null(help)) shiny::helpText(help)))
  shiny::tagList(
    shiny::tags$style(shiny::HTML(
      ".rc-oligo-dl{margin-bottom:6px}.rc-oligo-note{color:var(--rc-muted,#74888a);font-size:.92rem;margin:2px 0 10px}")),
    shiny::p(class = "rc-oligo-note", qc_oligo_note()),
    shiny::uiOutput(ns("status")),
    shiny::conditionalPanel("output.available", ns = ns,
      card("rRNA fragment peaks (depletion-oligo candidates)", "peaks", spin(rc_table_output(ns("peaks"))),
           help = paste("One row per rRNA position where many libraries pile up reads of one fragment. Position: seed on the",
                        "rRNA record; 45S position: start on the 45S pre-rRNA accession. The oligo is the reverse complement",
                        "of the fragment. Share: % of a library's top-N reads in the peak.")),
      card("Technical candidates", "technical", spin(rc_table_output(ns("technical"))),
           help = "3' adapters detected by fastp and recurrent overrepresented non-rRNA sequences across libraries."),
      card("Per library", "by_library", spin(rc_table_output(ns("by_library"))),
           help = "fastp trimming statistics and the share of the most abundant sequences that are rRNA, per library.")))
}

#' The one-line note of the Depletion oligos tab
#' @keywords internal
qc_oligo_note <- function() "Shares are lower bounds from the most abundant sequences per library; QC only, reads are never removed."

#' Depletion oligos tab: server
#' @param id module id
#' @param collection reactive, ORFik experiment of the collection shown by the QC section
#' @param is_phone logical(1), compact tables on phones
#' @return reactive, qc_oligo_tables() of the collection or NULL
#' @keywords internal
qc_depletion_oligos_server <- function(id, collection, is_phone = FALSE) {
  shiny::moduleServer(id, function(input, output, session) {
    tables <- shiny::reactive({
      df <- tryCatch(collection(), error = function(e) NULL)
      qc_oligo_tables(qc_oligo_dir(df))
    })
    output$available <- shiny::reactive(!is.null(tables()))
    shiny::outputOptions(output, "available", suspendWhenHidden = FALSE)
    output$status <- shiny::renderUI({
      t <- tables()
      if (is.null(t)) return(rc_empty_state("No depletion-oligo table for this collection yet.", icon = "filter"))
      m <- t$manifest
      if (is.null(m)) return(NULL)
      shiny::p(class = "rc-oligo-note", sprintf("%s: %s libraries (%s with collapsed reads used for shares), top %s sequences per library, built %s.",
        m$collection %||% "Collection", m$libraries %||% "?", m$libraries_used_for_shares %||% "?",
        format(m$top_n %||% NA), substr(as.character(m$date_utc %||% "?"), 1L, 10L)))
    })
    page <- if (isTRUE(is_phone)) 10L else 15L
    output$peaks <- rc_render_table({
      d <- shiny::req(qc_oligo_peaks_display(tables()$peaks, isTRUE(is_phone)))
      rc_table(d, page_length = page, digits = 3L)
    })
    output$technical <- rc_render_table({
      d <- shiny::req(qc_oligo_technical_display(tables()$technical, isTRUE(is_phone)))
      rc_table(d, page_length = page, digits = 3L)
    })
    output$by_library <- rc_render_table({
      d <- shiny::req(qc_oligo_by_library_display(tables()$by_library, isTRUE(is_phone)))
      rc_table(d, page_length = page, digits = 3L)
    })
    download <- function(what) shiny::downloadHandler(
      filename = function() {
        nm <- tryCatch(ORFik::name(collection()), error = function(e) "collection")
        paste0(nm, "_", qc_oligo_files()[[what]])
      },
      content = function(file) {
        p <- tables()$files[what]
        if (is.null(p) || is.na(p)) {
          writeLines("No depletion-oligo table for this collection yet.", file)
        } else file.copy(p, file, overwrite = TRUE)
      }, contentType = "text/csv")
    output$dl_peaks <- download("peaks")
    output$dl_technical <- download("technical")
    output$dl_by_library <- download("by_library")
    tables
  })
}
