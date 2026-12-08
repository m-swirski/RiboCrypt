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
               rc_table_output(ns("metadata")) %>% shinycssloaders::withSpinner(color = "#218477")))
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
      studies_key <- rlang::hash(all_exp)
      output$metadata <- rc_render_table(
        rc_table(all_exp, filter = "top", selection = "single", export = TRUE,
                 options = list(search = list(search = init))), server = FALSE) |>
        shiny::bindCache(studies_key, init)
      shiny::observeEvent(request(), {
        r <- request()
        shiny::req(is_rc_view_request(r), identical(r$level, "data"), !is.null(r$study), !identical(r, r0))
        DT::updateSearch(DT::dataTableProxy("metadata"),
                         keywords = list(global = rc_study_search_key(r$study, metadata, all_exp$name)))
      })
      # phase 3: study card above the table, opened by a row click or a Data request with `study`
      picked <- shiny::reactiveVal(if (nzchar(init)) list(id = r0$study, organism = r0$organism))
      shiny::observeEvent(request(), {
        r <- request()
        if (is_rc_view_request(r) && identical(r$level, "data") && !is.null(r$study)) picked(list(id = r$study, organism = r$organism))
      })
      shiny::observeEvent(input$metadata_rows_selected, {
        row <- all_exp[input$metadata_rows_selected[1]]
        picked(list(id = row$name, organism = row$organism))
      })
      card <- study_card_server("card", picked, metadata, experiments = all_exp, collections = collections)
      shiny::observeEvent(card$closed(), picked(NULL), ignoreInit = TRUE)
      card
    }
  )
}

#' Search key of a study in the Studies table (experiment names start with the BioProject)
#'
#' A GEO / SRA study id is mapped to its BioProject through the sample metadata when the experiment
#' names do not contain the id itself.
#' @param study character(1) study id (GSE, PRJNA, SRP, ...)
#' @param metadata data.table with study_accession / BioProject / SRAStudy columns, or NULL
#' @param experiments character, experiment names
#' @return character(1)
#' @keywords internal
rc_study_search_key <- function(study, metadata = NULL, experiments = character()) {
  if (any(grepl(study, experiments, fixed = TRUE)) || is.null(metadata) || !"BioProject" %in% names(metadata))
    return(study)
  cols <- intersect(c("study_accession", "SRAStudy", "BioProject"), names(metadata))
  hit <- Reduce(`|`, lapply(cols, function(cl) as.character(metadata[[cl]]) %in% study))
  bp <- unique(stats::na.omit(as.character(metadata$BioProject[hit])))
  if (length(bp)) bp[1] else study
}
