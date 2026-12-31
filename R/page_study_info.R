study_info_ui <- function(id, label = "study_info") {
  ns <- NS(id)
  tabPanel(title = "Studies", icon = icon("book-open"),
           rc_pages_style(), rc_data_page_css(),
           div(class = "rc-page rc-data-page",
             tags$h2(class = "rc-page-title", "Studies"),
             rc_row_actions_hint("study"),  # phase 3 T4: row click -> "Open in ..." (rc_open_in.R)
             # phase 3: study card of the clicked / requested study (R/study_card.R)
             study_card_ui(ns("card")),
             div(class = "rc-card",
               rc_table_output(ns("metadata")) %>% rc_spinner(color = "#218477")))
  )
}

#' @param metadata sample metadata or NULL (maps a GEO / SRA study id to its BioProject)
#' @param request reactive rc_view_request or NULL (level "data" with `study`: the table is searched for it)
#' @noRd
study_info_server <- function(id, all_exp, metadata = NULL, request = shiny::reactive(NULL),
                              collections = character()) {
  moduleServer(
    id,
    function(input, output, session) {
      # a Data request that opened this tab is applied in the first render (the proxy needs a table)
      r0 <- shiny::isolate(request())
      init <- if (is_rc_view_request(r0) && identical(r0$level, "data") && !is.null(r0$study))
        rc_study_search_key(r0$study, metadata, all_exp$name) else ""
      # Client-side (a few thousand short rows): the CSV / Excel buttons export every (filtered) study.
      # Server-side paging exported only the 15 rows of the current page (full test 2026-12-02).
      # a pure function of the study list and the initial search (client-side table, no per-session state): the
      # widget is built once and shared by all sessions (bindCache, 0.8 s per new session)
      studies_table <- rc_studies_table(all_exp, metadata)
      studies_key <- rlang::hash(studies_table)
      output$metadata <- rc_render_table(
        rc_table(studies_table, filter = "top", selection = "single", export = TRUE,
                 # the other ids of a study are searched but not shown (nor exported)
                 options = list(search = list(search = init),
                                columnDefs = list(list(targets = ncol(studies_table) - 1L, visible = FALSE)))), server = FALSE) |>
        shiny::bindCache(studies_key, init)
      shiny::observeEvent(request(), {
        r <- request()
        shiny::req(is_rc_view_request(r), identical(r$level, "data"), !is.null(r$study), !identical(r, r0))
        DT::updateSearch(DT::dataTableProxy("metadata"),
                         keywords = list(global = rc_study_search_key(r$study, metadata, all_exp$name)))
      })
      # phase 3: study card above the table, opened by a row click or a Data request with `study`
      # source: the card came from a table row ("row") or from a link / the global search ("request")
      picked <- shiny::reactiveVal(if (nzchar(init)) list(id = r0$study, organism = r0$organism, source = "request"))
      shiny::observeEvent(request(), {
        r <- request()
        if (is_rc_view_request(r) && identical(r$level, "data") && !is.null(r$study))
          picked(list(id = r$study, organism = r$organism, source = "request"))
      })
      shiny::observeEvent(input$metadata_rows_selected, {
        sel <- input$metadata_rows_selected
        if (!length(sel) || is.na(sel[1])) {
          # the row the card came from was deselected: the card closes with it, and no empty card is
          # opened. A card opened by a link or the global search has no row and stays (nightly QA
          # review 2026-12-27)
          if (identical(shiny::isolate(picked())$source, "row")) picked(NULL)
          return(invisible(NULL))
        }
        row <- all_exp[sel[1]]
        picked(list(id = row$name, organism = row$organism, source = "row"))
      }, ignoreNULL = FALSE)
      card <- study_card_server("card", picked, metadata, experiments = all_exp, collections = collections)
      # "Open <other experiment of this study>" on a card without a curated sheet (study_card_missing_ui())
      shiny::observeEvent(card$study_request(), {
        r <- card$study_request()
        if (is.null(r)) return(invisible(NULL))
        # the table follows the card: the row of the experiment we left would stay selected otherwise,
        # and clicking it again would send no event (nightly QA review 2026-12-27)
        i <- match(as.character(r$id)[1], as.character(all_exp$name))
        DT::selectRows(DT::dataTableProxy("metadata"), if (is.na(i)) NULL else i)
        picked(list(id = r$id, organism = r$organism, source = if (is.na(i)) "request" else "row"))
      }, ignoreInit = TRUE, ignoreNULL = TRUE)
      shiny::observeEvent(card$closed(), {
        picked(NULL)
        # the row stays selected in the table after Close, so clicking it again sent no new event and no
        # card opened (nightly QA 2026-12-27, reproduction note of BUG 1): clear the selection with the card
        DT::selectRows(DT::dataTableProxy("metadata"), NULL)
      }, ignoreInit = TRUE)
      card
    }
  )
}

#' Studies table with the other ids of each study in a last, hidden column
#'
#' An experiment is named by one accession (GEO, BioProject or SRA); a search in the table for another id of the same
#' study found no row (nightly QA 2026-12-31: PRJNA637897 = GSE151959). Every experiment of an accession gets
#' the ids, whatever its species or library type.
#' @param all_exp experiment table (column name)
#' @param metadata sample metadata or NULL
#' @return data.table, rows and columns of all_exp plus "Other ids"
#' @keywords internal
rc_studies_table <- function(all_exp, metadata = NULL) {
  out <- data.table::copy(data.table::as.data.table(all_exp))
  study <- toupper(sub("-.*$", "", as.character(out$name)))
  other <- rep("", nrow(out))
  cols <- intersect(c("study_accession", "BioProject", "SRAStudy"), names(metadata))
  if (length(cols) > 1L && nrow(metadata)) {
    ids <- unique(data.table::as.data.table(metadata)[, cols, with = FALSE])
    ids <- ids[, lapply(.SD, function(x) { x <- toupper(trimws(as.character(x))); x[is.na(x)] <- ""; x })]
    long <- data.table::rbindlist(lapply(cols, function(cl) data.table::data.table(
      id = rep(ids[[cl]], length(cols)), alias = unlist(ids, use.names = FALSE))))
    long <- unique(long[nzchar(id) & nzchar(alias) & id != alias])[id %in% study]
    long <- long[, list(alias = paste(alias, collapse = " ")), by = "id"]
    hit <- match(study, long$id)
    other[!is.na(hit)] <- long$alias[hit[!is.na(hit)]]
  }
  out[["Other ids"]] <- other
  out[]
}

#' Search key of a study in the Studies table
#'
#' Experiment names start with the study accession of the sheet, which is a GEO, BioProject or SRA id.
#' An id that no experiment name contains is mapped through the sample metadata to its other ids
#' (study_accession, BioProject, SRAStudy of the same rows); the first one an experiment name contains is the key
#' (nightly QA 2026-12-24: a BioProject search of a GEO-named study filtered the table to no rows).
#' Without such an alias the BioProject (else the id itself) is returned, as before.
#' @param study character(1) study id (GSE, PRJNA, SRP, ...)
#' @param metadata data.table with study_accession / BioProject / SRAStudy columns, or NULL
#' @param experiments character, experiment names
#' @return character(1)
#' @keywords internal
rc_study_search_key <- function(study, metadata = NULL, experiments = character()) {
  if (any(grepl(study, experiments, fixed = TRUE)) || is.null(metadata)) return(study)
  cols <- intersect(c("study_accession", "BioProject", "SRAStudy"), names(metadata))
  if (!length(cols)) return(study)
  u <- toupper(study)
  hit <- Reduce(`|`, lapply(cols, function(cl) toupper(as.character(metadata[[cl]])) %in% u), rep(FALSE, nrow(metadata)))
  if (!any(hit)) return(study)
  aliases <- unique(unlist(lapply(cols, function(cl) as.character(metadata[[cl]][hit])), use.names = FALSE))
  aliases <- aliases[!is.na(aliases) & nzchar(aliases)]
  named <- aliases[vapply(aliases, function(a) any(grepl(a, experiments, fixed = TRUE)), logical(1))]
  if (length(named)) return(named[1])
  bp <- if ("BioProject" %in% cols) unique(stats::na.omit(as.character(metadata$BioProject[hit])))
  bp <- bp[nzchar(bp)]
  if (length(bp)) bp[1] else study
}
