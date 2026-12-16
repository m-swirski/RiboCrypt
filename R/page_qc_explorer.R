# QC section of app v2 (PLAN_PHASE2.md section 4): Library, Study and Collection tabs over the
# stored QC products (R/qc_products.R), graded by R/qc_grades.R and drawn by R/qc_plots.R.
# Replaces the "Frame bias" page (periodicity recomputed from reads) and the fastp "FastQ report"
# iframe (the fastp report stays as a link in the library card).

#' Target of a QC view request: list(run, study, tab) or NULL
#'
#' Accepts an rc_view_request with level "qc" and fields `run` / `study` (or a plain list with the
#' same fields, e.g. parsed URL parameters).
#' @param r request or NULL
#' @keywords internal
qc_request_target <- function(r) {
  if (!is.list(r) || !identical(r$level, "qc")) return(NULL)
  one <- function(x) if (is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)) x else NULL
  run <- one(r$run); study <- one(r$study)
  # QA-12: a link to the Read lengths tab (tab=readlengths) opens that tab
  if (identical(one(r$tab), "readlengths")) return(list(run = run, study = study, tab = "readlengths"))
  if (identical(one(r$tab), "oligos")) return(list(run = run, study = study, tab = "oligos"))  # Depletion oligos tab
  if (is.null(run) && is.null(study)) return(list(run = NULL, study = NULL, tab = "collection"))
  list(run = run, study = study, tab = if (!is.null(run)) "library" else "study")
}

#' Metric selects of the Collection tab: the link's values when the collection lists them, else the defaults
#' @param r rc_view_request or NULL
#' @param metrics character, available metrics (qc_available_metrics())
#' @return list(hist_metric, x, y)
#' @keywords internal
qc_link_metric_selection <- function(r, metrics) {
  schema <- rc_link_schema()$qc
  pick <- function(key) {
    v <- if (is_rc_view_request(r) && identical(r$level, "qc")) rc_view_request_setting(r, key)
    if (!is.null(v) && v %in% metrics) v else schema[[key]]$default
  }
  list(hist_metric = pick("qc_hist"), x = pick("qc_x"), y = pick("qc_y"))
}

#' Choices of the library picker: names "Run | study | grade", values Run
#' @keywords internal
qc_library_choices <- function(tab) {
  stats::setNames(tab$Run, paste0(tab$Run, " | ", tab$study, " | ", tab$grade))
}

#' QC study named by a request: the study itself, or the one study whose accession / BioProject it is
#' (Data > Studies and study cards send "PRJNA231536"; the QC table names it "PRJNA231536-saccharomyces_cerevisiae")
#' @param study character(1) or NULL
#' @param tab QC collection table (columns study, optionally BioProject)
#' @return character(1) or NULL (unknown or ambiguous)
#' @keywords internal
qc_resolve_study <- function(study, tab) {
  if (!is.character(study) || length(study) != 1L || is.na(study) || !nzchar(study) || !nrow(tab)) return(NULL)
  studies <- unique(as.character(tab$study))
  if (study %in% studies) return(study)
  hit <- unique(c(studies[sub("-.*$", "", studies) == study],
                  if ("BioProject" %in% names(tab)) as.character(tab$study[tab$BioProject %in% study])))
  hit <- hit[!is.na(hit)]
  if (length(hit) == 1L) hit else NULL
}

#' Choices of the study picker: names "study (n libraries)", values study, largest first
#' @keywords internal
qc_study_choices <- function(tab) {
  n <- tab[, .N, by = study][order(-N)]
  stats::setNames(n$study, sprintf("%s (%d)", n$study, n$N))
}

#' Grade badge (HTML)
#' @keywords internal
qc_grade_badge <- function(grade, size = "1.6em") {
  col <- qc_grade_colours()[[as.character(grade)]]
  shiny::span(as.character(grade), style = sprintf(paste(
    "display:inline-block;min-width:2em;padding:0.1em 0.5em;border-radius:0.4em;font-weight:700;",
    "text-align:center;color:%s;background:%s;font-size:%s;"), if (grade %in% c("A", "D")) "white" else "#222",
    col, size))
}

#' Grade tiles: libraries per grade
#' @keywords internal
qc_grade_tiles <- function(grades) {
  n <- table(factor(grades, levels = names(qc_grade_colours())))
  tiles <- lapply(names(n), function(g) shiny::div(
    style = sprintf("flex:1;min-width:6em;border-radius:0.6em;padding:0.5em;text-align:center;background:%s;color:%s;",
                    grDevices::adjustcolor(qc_grade_colours()[[g]], 0.9), if (g %in% c("A", "D")) "white" else "#222"),
    shiny::div(g, style = "font-size:0.85em;"), shiny::div(n[[g]], style = "font-size:1.6em;font-weight:700;"),
    shiny::div(sprintf("%.0f%%", 100 * n[[g]] / max(sum(n), 1)), style = "font-size:0.8em;")))
  shiny::div(style = "display:flex;gap:0.5em;flex-wrap:wrap;margin-bottom:0.6em;", tiles)
}

#' External links of a study / library (NCBI BioProject, GEO, SRA run)
#' @keywords internal
qc_source_links <- function(bioproject = NULL, run = NULL, study = NULL) {
  a <- function(href, text) shiny::tags$a(href = href, target = "_blank", rel = "noopener", text)
  gse <- regmatches(study %||% "", regexpr("^GSE[0-9]+", study %||% ""))
  shiny::span(
    if (length(bioproject) && !is.na(bioproject) && nzchar(bioproject))
      a(paste0("https://www.ncbi.nlm.nih.gov/bioproject/", bioproject), "BioProject"),
    if (length(gse) && nzchar(gse)) list(" | ", a(paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", gse), "GEO")),
    if (!is.null(run)) list(" | ", a(paste0("https://www.ncbi.nlm.nih.gov/sra/", run), "SRA run")))
}

#' Library flags in words (register, reshift log, cell identity, digestion)
#' @param row one-row QC table
#' @param reshifts qc_reshift_log() rows of the study
#' @param cell_notes character
#' @keywords internal
qc_library_flags <- function(row, reshifts = NULL, cell_notes = character()) {
  out <- character()
  if (isTRUE(row$register_bad)) out <- c(out, paste0("Codon register flag: the P-site offsets put the start / stop peaks out of codon register",
                                                     if (!is.na(row$register_lengths) && nzchar(row$register_lengths))
                                                       paste0(" (", row$register_lengths, ")"), "."))
  if (isFALSE(row$register_bad)) out <- c(out, "Codon register: consistent.")
  if (!is.null(reshifts) && nrow(reshifts))
    out <- c(out, sprintf("Study P-shift was corrected by hand (%s): %d library x length offsets changed.",
                          paste(unique(substr(reshifts$timestamp, 1, 10)), collapse = ", "), nrow(reshifts)))
  if (length(cell_notes)) out <- c(out, paste0("Cell identity (reviewed note, label unchanged): ", cell_notes))
  if ("digestion" %in% names(row) && !is.na(row$digestion)) out <- c(out, paste0("Digestion: ", row$digestion))
  out
}

#' Page-local CSS of the QC section: picker + action row, quiet "not stored" messages
#' @keywords internal
qc_explorer_css <- function() {
  shiny::tags$style(shiny::HTML("
  .rc-qc-pick { display: flex; flex-wrap: wrap; align-items: flex-end; gap: 8px 16px; margin-bottom: 6px; }
  .rc-qc-pick > .shiny-input-container { flex: 1 1 320px; max-width: 640px; margin-bottom: 0; }
  .rc-qc-pick .selectize-control, .rc-qc-pick .form-group { margin-bottom: 0 !important; }
  .rc-qc-pick > .rc-actions { padding-bottom: 0; }
  .rc-qc-pick > .rc-qc-links .rc-note { margin: 0 0 10px 0; }
  .rc-qc-ends:has(.rc-empty) .shiny-spinner-output-container { display: none; }
  .rc-qc .datatables.rc-table-wrap { max-height: none; overflow-y: visible; }
  .rc-qc .shiny-output-error-validation { color: var(--rc-muted, #74888a); font-size: .95rem; padding: 28px 16px;
    text-align: center; background: var(--rc-surface, #f6faf8); border-radius: 10px; }"))
}

#' Empty state of the QC Library tab before a library is chosen
#' @keywords internal
qc_pick_library_state <- function() {
  rc_empty_state("Pick a library (Run) above to see its QC: grade, frame usage, read lengths and mapping. You can also search a study or a grade.",
                 icon = "vials")
}

#' QC section: UI
#' @param id module id
#' @param label tab title
#' @return a tabPanel
#' @keywords internal
qc_explorer_ui <- function(id, label = "QC") {
  ns <- shiny::NS(id)
  spin <- function(x) shinycssloaders::withSpinner(x, color = "#0dc5c1")
  card <- function(title, ..., help = NULL, height = NULL)
    bslib::card(full_screen = TRUE, height = height, bslib::card_header(title),
                bslib::card_body(..., if (!is.null(help)) shiny::helpText(help)))
  mapper <- function(id) shiny::radioButtons(ns(id), NULL, c(`All mappers` = "all", `Unique mappers` = "unique"),
                                             inline = TRUE)
  library_tab <- bslib::nav_panel(
    "Library", value = "library", icon = shiny::icon("vials"),
    shiny::div(class = "rc-qc-pick",
      shiny::selectizeInput(ns("run"), "Library (Run)", choices = NULL, width = "100%",
                            options = list(placeholder = "Run (SRR...), study or grade")),
      shiny::div(class = "rc-actions",
        shiny::actionButton(ns("open_browser"), "Open in Tracks", icon = shiny::icon("chart-line")),
        shiny::actionButton(ns("show_study"), "Open study", icon = shiny::icon("table")),
        shiny::actionButton(ns("open_codon_atlas"), "Codon dwell", icon = shiny::icon("layer-group")))),
    # phase 3 T1: "Example library ..." while the default library is shown; the empty state until the server draws it
    htmltools::tagAppendChild(shiny::uiOutput(ns("example_note")), qc_pick_library_state()),
    shiny::conditionalPanel("input.run && input.run.length > 0", ns = ns,
    shiny::uiOutput(ns("library_card")),
    bslib::layout_columns(col_widths = c(6, 6),
      card("Frame usage per read length", mapper("lib_mapper"), spin(plotly::plotlyOutput(ns("lib_frames"), height = "340px")),
           help = paste("Bars: share of P-sites in each frame (CDS). Diamonds: study median of frame 0, grey bars:",
                        "collection 10-90 %. Labels: P-site offset; ✓ register ok, ~ weak, ✕ contradicted.")),
      card("Read lengths", spin(plotly::plotlyOutput(ns("lib_lengths"), height = "340px")),
           help = "Bars: P-sites per accepted length; lines: study / collection median with 10-90 % band; dotted: all reads.")),
    bslib::layout_columns(col_widths = c(6, 6),
      card("Start / stop metaprofile",
           shiny::radioButtons(ns("lib_anchor"), NULL, c(`Start codons (TIS)` = "TIS", `Stop codons (TTS)` = "TTS"), inline = TRUE),
           spin(plotly::plotlyOutput(ns("lib_profile"), height = "320px")),
           help = "Stored collection motif tables: P-sites around sampled start / stop codons, coloured by frame."),
      card("Mapping (STAR)", spin(plotly::plotlyOutput(ns("lib_funnel"), height = "160px")),
           spin(plotly::plotlyOutput(ns("lib_mapping"), height = "200px")),
           help = "STAR counts collapsed reads (identical sequences once); P-site counts elsewhere are weighted by copies.")),
    bslib::layout_columns(col_widths = c(6, 6),
      card("Composition", spin(plotly::plotlyOutput(ns("lib_biotype"), height = "330px")),
           help = "% of reads per biotype and % of mRNA reads in leader / CDS / trailer."),
      card("End bias", shiny::div(class = "rc-qc-ends", shiny::uiOutput(ns("lib_ends_note")),
                                  spin(plotly::plotlyOutput(ns("lib_ends"), height = "330px"))),
           help = "Share of reads by first (5') and last (3') base; enzyme and ligation biases show here.")),
    qc_gene_periodicity_ui(ns("gene"))))
  study_tab <- bslib::nav_panel(
    "Study", value = "study", icon = shiny::icon("book-open"),
    shiny::div(class = "rc-qc-pick",
      shiny::selectizeInput(ns("study"), "Study", choices = NULL, width = "100%",
                            options = list(placeholder = "Study (GSE..., PRJNA...)")),
      shiny::uiOutput(ns("study_links"), class = "rc-qc-links")),
    shiny::conditionalPanel("!(input.study && input.study.length > 0)", ns = ns,
      rc_empty_state("Pick a study above to compare its libraries: frame and read-length strips and one graded row per library.",
                     icon = "book-open")),
    shiny::conditionalPanel("input.study && input.study.length > 0", ns = ns,
    shiny::uiOutput(ns("study_tiles")),
    bslib::layout_columns(col_widths = c(6, 6),
      card("Frame-0 share per read length", spin(plotly::plotlyOutput(ns("study_frame_strip"), height = "420px"))),
      card("P-site share per read length", spin(plotly::plotlyOutput(ns("study_length_strip"), height = "420px")))),
    card("Libraries (click a row to open it)",
         shiny::downloadButton(ns("study_csv"), "All study libraries (CSV)", class = "btn-sm"),
         spin(rc_table_output(ns("study_table"))),
         help = "Sorted by grade, worst first. Reasons list every unmet grade-A criterion.")))
  collection_tab <- bslib::nav_panel(
    "Collection", value = "collection", icon = shiny::icon("layer-group"),
    shiny::uiOutput(ns("collection_note")),
    bslib::layout_columns(col_widths = c(4, 4, 4),
      shiny::radioButtons(ns("scope"), "Libraries", c(`All in collection` = "all", `Active subset` = "subset"), inline = TRUE),
      shiny::selectInput(ns("grade_by"), "Grades by", c(Year = "YEAR", Inhibitor = "INHIBITOR", Study = "study",
                                                         `Cell line` = "CELL_LINE", Tissue = "TISSUE",
                                                         Adapter = "adapter")),
      shiny::selectInput(ns("hist_metric"), "Distribution of", choices = NULL)),
    shiny::uiOutput(ns("collection_tiles")),
    bslib::layout_columns(col_widths = c(6, 6),
      card("Grades", spin(plotly::plotlyOutput(ns("grade_bars"), height = "380px"))),
      card("Distribution", spin(plotly::plotlyOutput(ns("histogram"), height = "380px")),
           help = "Dashed lines: grade A / B thresholds where the metric is graded.")),
    card("Two metrics",
         bslib::layout_columns(col_widths = c(3, 3, 3, 3),
           shiny::selectInput(ns("x"), "X", choices = NULL), shiny::selectInput(ns("y"), "Y", choices = NULL),
           shiny::selectInput(ns("colour"), "Colour", c(Grade = "grade", `Subset group` = "group", Inhibitor = "INHIBITOR")),
           shiny::div(shiny::actionButton(ns("send_lasso"), "Send lasso to Select", icon = shiny::icon("paper-plane")),
                      shiny::textOutput(ns("lasso_info")))),
         spin(plotly::plotlyOutput(ns("scatter"), height = "520px"))),
    bslib::accordion(open = FALSE, bslib::accordion_panel("How grades are defined", shiny::uiOutput(ns("grade_help")))))
  bslib::nav_panel(label, value = id, icon = shiny::icon("clipboard-check"), qc_explorer_css(),
                   shiny::div(class = "rc-qc", bslib::navset_card_underline(id = ns("tabs"), library_tab, study_tab, collection_tab,
                     bslib::nav_panel("Read lengths", value = "readlengths", icon = shiny::icon("ruler-horizontal"), readlength_explorer_ui(ns("readlengths"))),  # phase 3 F3
                     bslib::nav_panel("Depletion oligos", value = "oligos", icon = shiny::icon("filter"),
                                      qc_depletion_oligos_ui(ns("oligos"))))))
}

#' Colour of the "Subset group" scatter colouring: the selection's groups in their order and colours,
#' then the other values, then "Not in subset" / "NA" (grey)
#' @param group group per library (scoped table: subset group, "Not in subset" or "All")
#' @param subset rc_subset or NULL
#' @return list(f = factor, pal = named colours)
#' @keywords internal
qc_group_colour <- function(group, subset = NULL) {
  v <- as.character(group)
  v[is.na(v) | !nzchar(v)] <- "NA"
  first <- if (is.null(subset)) character() else rc_subset_group_names(subset)
  rest <- setdiff(names(sort(table(v), decreasing = TRUE)), c(first, "Not in subset", "NA"))
  lev <- c(intersect(first, v), rest, intersect(c("Not in subset", "NA"), v))
  pal <- global_palette(lev, rc_subset_group_colours(subset))
  pal[names(pal) == "Not in subset"] <- "#BBBBBB"
  list(f = factor(v, levels = lev), pal = pal)
}

#' QC section: server
#' @param id module id
#' @param subset reactive, rc_subset or NULL
#' @param collection reactive, ORFik experiment of the all_samples-<Organism> collection
#' @param metadata data.frame or reactive (unused: the QC table carries the metadata columns; module contract)
#' @param browser_options named character (default_gene_meta / default_gene: locus of "Open in browser")
#' @param request reactive, rc_view_request (level "qc", run / study) or NULL
#' @return list(subset_out = reactive(rc_subset or NULL), view_request = reactive(rc_view_request or NULL))
#' @keywords internal
qc_explorer_server <- function(id, subset, collection, metadata = NULL, browser_options = NULL,
                               request = shiny::reactive(NULL)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    is_phone <- rc_session_is_cellphone(session)
    data <- shiny::reactive({
      shiny::req(collection())
      d <- qc_collection_data(collection())
      shiny::validate(shiny::need(nrow(d$table) > 0, "This collection has no libraries."))
      d
    })
    tab <- shiny::reactive(data()$table)

    # a request for a library / study of another collection waits until that collection is loaded
    pending <- shiny::reactiveVal(NULL)
    shiny::observeEvent(data()$key, {
      want <- shiny::isolate(pending())
      # phase 3 T1: no blank page: without a chosen Run the page opens on an example library
      # (rc_qc_example_run(): first library of the selection, else a median library of the collection)
      current <- shiny::isolate(input$run)
      run_sel <- if (isTRUE(want$run %in% tab()$Run)) want$run else if (isTRUE(current %in% tab()$Run)) current else {
        example_run(rc_qc_example_run(tab(), shiny::isolate(subset())))
        example_run()
      }
      shiny::updateSelectizeInput(session, "run", choices = qc_library_choices(tab()), server = TRUE,
                                  selected = run_sel)
      want_study <- qc_resolve_study(want$study, tab())
      shiny::updateSelectizeInput(session, "study", choices = qc_study_choices(tab()), server = TRUE,
                                  selected = want_study)
      if (isTRUE(want$run %in% tab()$Run) || !is.null(want_study)) pending(NULL)
      m <- qc_available_metrics(tab())
      # link state (app_link_state.R): a link's metric choices are applied now that the metrics are listed
      want_m <- qc_link_metric_selection(shiny::isolate(request()), m)
      shiny::updateSelectInput(session, "hist_metric", choices = m, selected = want_m$hist_metric)
      shiny::updateSelectInput(session, "x", choices = m, selected = want_m$x)
      shiny::updateSelectInput(session, "y", choices = m, selected = want_m$y)
    })

    example_run <- shiny::reactiveVal(NULL)
    output$example_note <- shiny::renderUI({
      if (!is.null(example_run()) && identical(input$run, example_run())) return(rc_qc_example_note())
      want <- pending()$run
      # a requested Run of another collection (search box, cross-species): say it is loading, not "pick a library"
      if (!is.null(want) && !isTRUE(want %in% tab()$Run)) return(rc_loading_note(sprintf(
        "Opening %s: loading the collection that holds it.", want)))
      if (!isTRUE(input$run %in% tab()$Run)) qc_pick_library_state()
    })
    # Arrivals: rc_view_request(level = "qc", run = / study =)
    shiny::observeEvent(request(), {
      t <- qc_request_target(request())
      shiny::req(t)
      pending(t)
      if (!is.null(t$run)) example_run(NULL)
      if (!is.null(t$run)) shiny::updateSelectizeInput(session, "run", choices = qc_library_choices(tab()),
                                                       selected = t$run, server = TRUE)
      # QA 2026-12-13, 02: Data > Studies sends the BioProject (PRJNA231536); select the QC study it names
      study <- if (!is.null(t$study)) tryCatch(qc_resolve_study(t$study, tab()), error = function(e) NULL)
      if (!is.null(study)) shiny::updateSelectizeInput(session, "study", choices = qc_study_choices(tab()),
                                                       selected = study, server = TRUE)
      bslib::nav_select("tabs", t$tab, session = session)
      rc_link_apply(session, "qc", request(), prefix = "qc-")  # chart settings of the link (mapper, landmark, ...)
    })

    # ---- Library ----
    run <- shiny::reactive({
      shiny::req(input$run %in% tab()$Run)
      input$run
    })
    lib_study <- shiny::reactive(tab()[Run == run()]$study[1])
    study_data <- shiny::reactive(qc_runs_data(data(), tab()[study == lib_study()]$Run)) |>
      shiny::bindCache(data()$key, lib_study())
    lib_row <- shiny::reactive(study_data()$table[Run == run()])
    output$library_card <- shiny::renderUI({
      r <- lib_row()
      shiny::req(nrow(r) == 1L)
      reasons <- strsplit(r$reasons, "; ", fixed = TRUE)[[1]]
      reshifts <- qc_reshift_log()
      reshifts <- reshifts[study == r$study]
      flags <- qc_library_flags(r, reshifts, qc_cell_identity_note(qc_cell_identity(), r$BioProject,
                                                                   c(r$CELL_LINE, r$TISSUE)))
      fastp <- qc_fastp_report_path(r$study_dir, r$Run)
      fastp_link <- if (!is.null(fastp)) shiny::tags$a(href = rc_fastq_report_url(fastp$path, fastp$directory),
                                                      target = "_blank", "fastp report")
      stat <- function(label, value, sub = NULL) shiny::div(style = "flex:1;min-width:8em;",
        shiny::div(label, style = "font-size:0.8em;color:#666;"), shiny::div(value, style = "font-size:1.25em;font-weight:600;"),
        if (!is.null(sub)) shiny::div(sub, style = "font-size:0.75em;color:#888;"))
      pct <- function(x) if (length(x) && !is.na(x)) sprintf("%.1f%%", x) else "NA"
      bslib::card(bslib::card_body(
        shiny::div(style = "display:flex;gap:1em;align-items:center;flex-wrap:wrap;",
          qc_grade_badge(r$grade, "2.2em"),
          shiny::div(shiny::strong(r$Run), " ", r$LIBRARYTYPE, " | ", r$study,
                     if ("INHIBITOR" %in% names(r) && !is.na(r$INHIBITOR) && nzchar(r$INHIBITOR)) paste(" | inhibitor", r$INHIBITOR),
                     if ("CELL_LINE" %in% names(r) && !is.na(r$CELL_LINE) && nzchar(r$CELL_LINE)) paste(" |", r$CELL_LINE),
                     shiny::br(), qc_source_links(r$BioProject, r$Run, r$study), if (!is.null(fastp_link)) list(" | ", fastp_link))),
        shiny::div(style = "display:flex;gap:1em;flex-wrap:wrap;margin-top:0.6em;",
          stat("Unique CDS P-sites", qc_format_count(r$psites_unique), "score-weighted, per CDS isoform"),
          stat("Frame 0 at top length", if (is.na(r$frame0_top)) "NA" else sprintf("%.2f", r$frame0_top),
               if (!is.na(r$top_length)) sprintf("%s nt, offset %s", r$top_length, r$top_offset)),
          stat("TIS peak", if (is.null(r$tis_peak_strength) || is.na(r$tis_peak_strength)) "NA" else sprintf("%.2f", r$tis_peak_strength), "1 = no peak"),
          stat("Uniquely mapped", pct(r[["Uniquely mapped reads %"]]), "of input reads"),
          stat("rRNA", pct(r[["rRNA_Pct"]]), "of reads")),
        if (length(reasons) && nzchar(reasons[1])) shiny::tags$ul(style = "margin:0.5em 0 0 0;font-size:0.9em;",
                                                                  lapply(reasons, shiny::tags$li)),
        if (length(flags)) shiny::div(style = "font-size:0.9em;color:#444;", lapply(flags, shiny::p, style = "margin:0.1em 0;"))))
    })
    lib_mapper_len <- shiny::reactive({
      len <- study_data()$lengths
      len[mapper == (input$lib_mapper %||% "all")]
    })
    output$lib_frames <- rc_render_plotly({
      len <- lib_mapper_len()
      lib <- len[Run == run()]
      shiny::validate(shiny::need(nrow(lib) && any(!is.na(lib$frame0)),
                                  "Frame usage is not stored for this library yet. Pick another library of the study to compare."))
      m <- input$lib_mapper %||% "all"
      study_m <- 100 * qc_frame0_matrix(len, m)
      coll <- qc_collection_matrices(data(), m)$frame0
      flags <- qc_register_lengths()
      flags <- if (!is.null(flags)) flags[Run == run() & mapper == m, .(read_length, flag)]
      lib <- lib[order(read_length)]
      qc_frame_length_plot(lib, qc_matrix_band(study_m, lib$read_length), qc_matrix_band(coll, lib$read_length), flags)
    }) |> shiny::bindCache(data()$key, run(), input$lib_mapper)
    output$lib_lengths <- rc_render_plotly({
      len <- study_data()$lengths
      share <- qc_length_share_matrix(len, "all")
      shiny::validate(shiny::need(run() %in% rownames(share), "Read lengths are not stored for this library yet."))
      lengths <- sort(as.integer(colnames(share)))
      coll <- qc_collection_matrices(data(), "all")$share
      lengths <- sort(unique(c(lengths, as.integer(colnames(coll)[colSums(coll > 0.5) > 0]))))
      lib_share <- share[run(), ]
      qc_length_share_plot(lib_share, lengths, qc_matrix_band(share, lengths), qc_matrix_band(coll, lengths),
                           qc_read_lengths_raw(lib_row()$study_dir, run()))
    }) |> shiny::bindCache(data()$key, run())
    output$lib_profile <- rc_render_plotly({
      dir <- rc_collection_dir(collection())
      anchor <- input$lib_anchor %||% "TIS"
      window <- if (anchor == "TTS") c(-60L, 30L) else c(-30L, 60L)
      study_runs <- tab()[study == lib_study()]$Run
      m <- qc_motif_profile(dir, anchor, study_runs, window)
      shiny::validate(shiny::need(!is.null(m) && run() %in% rownames(m), "No start / stop profile is stored for this library yet."))
      coll <- qc_motif_band(dir, anchor, window)
      qc_profile_plot(m[run(), ], qc_peer_band(m), coll, anchor)
    }) |> shiny::bindCache(data()$key, run(), input$lib_anchor)
    peers <- shiny::reactive(list(study = study_data()$table, collection = tab()))
    output$lib_funnel <- rc_render_plotly({
      r <- lib_row()
      cols <- qc_library_columns()$mapping
      shiny::validate(shiny::need(all(cols[1:3] %in% names(r)) && !is.na(r[[cols[[1]]]]), "No mapping statistics are stored for this library."))
      qc_funnel_plot(r[[cols[[1]]]], r[[cols[[2]]]], r[[cols[[3]]]])
    })
    compare <- function(columns, scale = 1, xtitle = "%") {
      tabc <- qc_compare_table(lib_row(), peers()$study, peers()$collection, columns, scale)
      shiny::validate(shiny::need(!is.null(tabc) && any(is.finite(tabc$value)), "Not measured for this library."))
      qc_compare_plot(tabc, xtitle)
    }
    output$lib_mapping <- rc_render_plotly(compare(qc_library_columns()$mapping_pct, xtitle = "% of input reads")) |>
      shiny::bindCache(data()$key, run(), "mapping")
    output$lib_biotype <- rc_render_plotly(compare(c(qc_library_columns()$biotype, qc_library_columns()$region))) |>
      shiny::bindCache(data()$key, run(), "biotype")
    ends_table <- shiny::reactive({  # NULL when the QC table has no end-bias values for this library
      ends <- qc_library_columns()$end_bias
      qc <- qc_library_table()
      if (is.null(qc) || !all(ends %in% names(qc))) return(NULL)
      lib <- qc[Run == run()]
      if (nrow(lib) != 1L) return(NULL)
      tabc <- qc_compare_table(lib, qc[Run %in% study_data()$table$Run], qc[Run %in% tab()$Run], ends, 100)
      if (is.null(tabc) || !any(is.finite(tabc$value))) NULL else tabc
    })
    output$lib_ends_note <- shiny::renderUI({
      if (is.null(ends_table())) rc_empty_state("End bias was not measured for this library. Pick another library to compare its read ends.",
                                                icon = "scissors")
    })
    output$lib_ends <- rc_render_plotly({
      tabc <- ends_table()
      shiny::validate(shiny::need(!is.null(tabc), message = FALSE))  # the note above explains it
      qc_compare_plot(tabc, "% of reads")
    }) |> shiny::bindCache(data()$key, run(), "ends")
    qc_gene_periodicity_server("gene", collection, run)

    view_request <- shiny::reactiveVal(NULL)
    browse_gene <- browser_options[["default_gene_meta"]] %||% browser_options[["default_gene"]]
    shiny::observeEvent(input$open_browser, {
      if (is.null(browse_gene)) {
        shiny::showNotification("No default gene is configured for the browser (browser_options default_gene_meta).",
                                type = "warning")
        return()
      }
      view_request(rc_view_request("single_locus", rc_subset(list(Library = run()), data()$organism, label = run()),
                                   locus = browse_gene, target = "browser"))
    })
    shiny::observeEvent(input$open_codon_atlas, view_request(rc_view_request("codon_atlas", run = run())))
    shiny::observeEvent(input$show_study, {
      shiny::updateSelectizeInput(session, "study", choices = qc_study_choices(tab()), selected = lib_study(), server = TRUE)
      bslib::nav_select("tabs", "study", session = session)
    })

    # ---- Study ----
    study_id <- shiny::reactive({
      shiny::req(input$study %in% tab()$study)
      input$study
    })
    sdata <- shiny::reactive(qc_runs_data(data(), tab()[study == study_id()]$Run)) |>
      shiny::bindCache(data()$key, study_id())
    output$study_links <- shiny::renderUI({
      r <- sdata()$table[1]
      shiny::div(class = "rc-note", qc_source_links(r$BioProject, study = r$study),
                 sprintf(" | %d libraries | frame source: %s", nrow(sdata()$table), sdata()$source))
    })
    output$study_tiles <- shiny::renderUI({
      reshifts <- qc_reshift_log()[study == study_id()]
      shiny::tagList(qc_grade_tiles(sdata()$table$grade),
        if (nrow(reshifts)) shiny::helpText(sprintf("Manual P-shift corrections (%s): %s", paste(unique(substr(reshifts$timestamp, 1, 10)), collapse = ", "),
                                                    paste(utils::head(sprintf("%s %s @%d nt %+d -> %+d", reshifts$mapper, reshifts$library,
                                                                              reshifts$read_length, reshifts$offset_from, reshifts$offset_to), 12), collapse = "; "))))
    })
    strip_rows <- function(m) {
      cap <- if (is_phone) 60L else 200L
      if (nrow(m) > cap) m[seq_len(cap), , drop = FALSE] else m
    }
    strip_labels <- function(runs) {
      g <- sdata()$table[match(runs, Run), grade]
      paste0(runs, " (", g, ")")
    }
    output$study_frame_strip <- rc_render_plotly({
      m <- qc_frame0_matrix(sdata()$lengths, "all")
      shiny::validate(shiny::need(length(m) > 0, "Frame usage is not stored for this study yet."))
      m <- strip_rows(m[, order(as.integer(colnames(m))), drop = FALSE])
      qc_heat_strip_plot(m, "Frame 0", c(0, 1), strip_labels(rownames(m)),
                         colours = list(c(0, "#F7F7F7"), c(0.33, "#FDDBC7"), c(0.6, "#F4A582"), c(1, "#B2182B")))
    }) |> shiny::bindCache(data()$key, study_id(), is_phone)
    output$study_length_strip <- rc_render_plotly({
      m <- qc_length_share_matrix(sdata()$lengths, "all")
      shiny::validate(shiny::need(length(m) > 0, "Read lengths are not stored for this study yet."))
      m <- strip_rows(m[, order(as.integer(colnames(m))), drop = FALSE])
      qc_heat_strip_plot(m, "% P-sites", NULL, strip_labels(rownames(m)))
    }) |> shiny::bindCache(data()$key, study_id(), is_phone)
    output$study_csv <- shiny::downloadHandler(
      filename = function() paste0("RC_QC_", gsub("[^A-Za-z0-9._-]", "_", study_id()), "_libraries.csv"),
      content = function(file) {
        rows <- qc_study_export(sdata()$table, study_id(), qc_reshift_log())
        data.table::fwrite(rows, file)
      })
    study_table <- shiny::reactive({
      t <- sdata()$table[order(match(as.character(grade), c("D", "C", "B", "A", "not graded")), frame0_top)]
      cols <- intersect(c("Run", "grade", "frame0_top", "top_length", "psites_unique", "tis_peak_strength",
                          "Uniquely mapped reads %", "rRNA_Pct", "INHIBITOR", "CELL_LINE", "reasons"), names(t))
      t[, ..cols]
    })
    output$study_table <- rc_render_table({
      t <- data.table::copy(study_table())
      t[, frame0_top := round(frame0_top, 3)]
      t[, psites_unique := qc_format_count(psites_unique)]
      # QA 2026-12-14 05: the Run cell is a button (Tab + Enter / Space opens the library); row click and sort stay
      t[, Run := qc_run_open_buttons(Run, ns("open_run"))]
      rc_table(t, selection = "single", digits = NULL, escape = setdiff(names(t), "Run"))
    })
    open_study_run <- function(r) {
      if (length(r) != 1L || is.na(r) || !nzchar(r)) return()
      shiny::updateSelectizeInput(session, "run", choices = qc_library_choices(tab()), selected = r, server = TRUE)
      bslib::nav_select("tabs", "library", session = session)
    }
    shiny::observeEvent(input$study_table_rows_selected, open_study_run(study_table()$Run[input$study_table_rows_selected]))
    shiny::observeEvent(input$open_run, {
      r <- as.character(input$open_run$run %||% "")
      if (r %in% study_table()$Run) open_study_run(r)
    })

    # ---- Read lengths (phase 3 F3): click a row -> library card ----
    readlength_explorer_server("readlengths", data, subset, on_run = function(r) {
      shiny::updateSelectizeInput(session, "run", choices = qc_library_choices(tab()), selected = r, server = TRUE)
      bslib::nav_select("tabs", "library", session = session)
    }, collection = collection, request = request)

    # ---- Depletion oligos (massiveNGSpipe::oligo_candidates_update tables in <collection>/QC/) ----
    oligo_tables <- qc_depletion_oligos_server("oligos", collection, is_phone)

    # ---- Collection ----
    subset_hash <- shiny::reactive(rc_subset_display_key(subset()))  # libraries + group names, order, colours
    scoped <- shiny::reactive({
      t <- tab()
      g <- if (is.null(subset())) data.table::data.table(Run = t$Run, group = factor("All")) else rc_subset_table(subset())
      t <- merge(t, g, by = "Run", all.x = TRUE, sort = FALSE)
      if (identical(input$scope, "subset") && !is.null(subset())) t <- t[!is.na(group)]
      t[is.na(group), group := "Not in subset"]
      t
    }) |> shiny::bindCache(data()$key, subset_hash(), input$scope)
    output$collection_note <- shiny::renderUI({
      d <- data()
      msgs <- c(if (!identical(d$source, "frames"))
                  sprintf(paste("This collection has no frame table: libraries are not graded here. Build it with",
                                "massiveNGSpipe::collection_frames_update(\"%s\"); the Library and Study tabs read the",
                                "per-sample QC files instead."), ORFik::name(collection())),
                if (is.null(qc_library_table())) "The library QC table is not configured: options(RiboCrypt.library_qc = <csv>).")
      # QA 2026-12-13, 04: "Active subset" without one falls back to all libraries: say so
      if (identical(input$scope, "subset") && is.null(subset()))
        msgs <- c(msgs, sprintf("No active subset: showing all %s libraries of the collection. Make a selection in Select to narrow this.",
                                format(nrow(tab()), big.mark = ",")))
      if (length(msgs)) shiny::div(class = "alert alert-secondary", lapply(msgs, shiny::p))
    })
    output$collection_tiles <- shiny::renderUI(qc_grade_tiles(scoped()$grade))
    # "Adapter" groups by the 3' adapter of the depletion-oligo product (grades themselves are unchanged)
    grade_table <- shiny::reactive({
      by <- shiny::req(input$grade_by)
      if (!identical(by, "adapter")) return(scoped())
      t <- data.table::copy(scoped())
      t[, adapter := qc_oligo_adapter_of(Run, oligo_tables())]
      t
    })
    output$grade_bars <- rc_render_plotly(qc_grade_bar_plot(grade_table(), shiny::req(input$grade_by),
                                                                if (is_phone) 12L else 30L)) |>
      shiny::bindCache(data()$key, subset_hash(), input$scope, input$grade_by, is_phone,
                       if (identical(input$grade_by, "adapter")) oligo_tables()$key)
    output$histogram <- rc_render_plotly({
      m <- shiny::req(input$hist_metric)
      th <- qc_grade_thresholds()
      marks <- switch(m, frame0_top = c(A = th$A$frame0_top, B = th$B$frame0_top),
                      tis_peak_strength = c(A = th$A$tis_peak, B = th$B$tis_peak),
                      psites_unique = c(A = th$A$psites, B = th$B$psites, D = th$D$psites), NULL)
      qc_histogram_plot(scoped(), m, marks)
    }) |> shiny::bindCache(data()$key, subset_hash(), input$scope, input$hist_metric)
    colour <- shiny::reactive({
      t <- scoped()
      what <- input$colour %||% "grade"
      if (what == "grade") return(list(f = t$grade, pal = qc_grade_colours()))
      if (what == "group") return(qc_group_colour(t$group, subset()))
      v <- if (what %in% names(t)) as.character(t[[what]]) else rep("NA", nrow(t))
      v[is.na(v) | !nzchar(v)] <- "NA"
      top <- names(sort(table(v), decreasing = TRUE))[seq_len(min(9L, data.table::uniqueN(v)))]
      v[!v %in% top] <- "Other"
      f <- factor(v, levels = unique(c(setdiff(top, c("Other", "NA")), "Other", "NA")))
      list(f = f, pal = global_palette(levels(f)))
    })
    output$scatter <- rc_render_plotly({
      shiny::req(input$x, input$y)
      qc_scatter_plot(scoped(), input$x, input$y, colour()$f, colour()$pal, is_phone, source = ns("scatter"))
    }) |> shiny::bindCache(data()$key, subset_hash(), input$scope, input$x, input$y, input$colour, is_phone)
    lasso_runs <- shiny::reactive({
      e <- suppressWarnings(plotly::event_data("plotly_selected", source = ns("scatter"))) # unregistered until drawn
      unique(as.character(unlist(e$customdata)))
    })
    output$lasso_info <- shiny::renderText({
      n <- length(lasso_runs())
      if (n) paste(n, "libraries selected") else "Lasso libraries in the scatter"
    })
    subset_out <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$send_lasso, {
      runs <- lasso_runs()
      if (!length(runs)) {
        shiny::showNotification("Draw a lasso around libraries first.", type = "warning")
        return()
      }
      g <- scoped()[Run %in% runs]
      groups <- if (identical(input$colour, "grade")) split(g$Run, droplevels(g$grade)) else list(`QC selection` = g$Run)
      subset_out(rc_subset(groups, data()$organism, source = "manual", label = "QC lasso selection",
                           recipe = list(level = "qc", x = input$x, y = input$y)))
    })
    output$grade_help <- shiny::renderUI(shiny::tags$ul(lapply(qc_grade_help(), shiny::tags$li)))

    list(subset_out = shiny::reactive(subset_out()), view_request = shiny::reactive(view_request()))
  })
}

#' Keyboard-reachable "open this library" buttons for the Run cells of the QC study table (QA 2026-12-14 05)
#'
#' A native button: focusable, Enter and Space click it. The click sends the Run to `input_id` and stops the event,
#' so the row's own click (DataTables selection -> the same library) does not fire twice. The text stays the Run, so
#' sorting and search behave as on the plain column.
#' @param runs character Runs
#' @param input_id character(1), namespaced input id (input value list(run, n))
#' @return character HTML, one button per Run
#' @keywords internal
qc_run_open_buttons <- function(runs, input_id) {
  runs <- as.character(runs)
  esc <- htmltools::htmlEscape(runs, attribute = TRUE)
  js <- sprintf("event.stopPropagation();Shiny.setInputValue('%s',{run:this.dataset.run,n:Date.now()},{priority:'event'});",
                gsub("[^A-Za-z0-9_-]", "", input_id))
  ifelse(is.na(runs), NA_character_,
         sprintf('<button type="button" class="btn btn-link btn-sm p-0 rc-run-open" data-run="%s" aria-label="Open library %s" onclick="%s">%s</button>',
                 esc, esc, js, esc))
}

# Manual shifts are keyed by study and library label, which need not be a Run.
# Keep the entire study log explicitly scoped, including changes beyond the UI preview.
qc_study_export <- function(tab, study_id, log, thresholds = qc_grade_thresholds()) {
  cols <- intersect(c("Run", "BioProject", "study", "LIBRARYTYPE", "grade", "reasons",
                      "frame0_top", "best_frame_top", "top_length", "top_offset",
                      "psites_unique", "psites_all", "tis_peak_strength", "register_bad",
                      "register_lengths", "Uniquely mapped reads %", "rRNA_Pct", "INHIBITOR", "CELL_LINE"), names(tab))
  out <- data.table::copy(tab[, ..cols])
  limits <- unlist(thresholds[c("A", "B", "D")])
  for (nm in names(limits)) data.table::set(out, j = paste0("threshold_", nm), value = limits[[nm]])
  changes <- log[log$study == study_id]
  detail <- if (!nrow(changes)) NA_character_ else with(changes, paste(
    sprintf("%s %s %s @%d nt %+d -> %+d", timestamp, mapper, library, read_length, offset_from, offset_to),
    collapse = "; "))
  out[, study_manual_offset_log := detail]
  out
}
