study_info_ui <- function(id, label = "study_info") {
  ns <- NS(id)
  tabPanel(title = "Studies", icon = icon("rectangle-list"),
           h2("Supported studies overview"),
           rc_row_actions_hint("study"),  # phase 3 T4: row click -> "Open in ..." (rc_open_in.R)
           mainPanel(
             DT::DTOutput(ns("metadata")) %>% shinycssloaders::withSpinner(color="#0dc5c1")
           )
  )
}

#' @param metadata sample metadata or NULL (maps a GEO / SRA study id to its BioProject)
#' @param request reactive rc_view_request or NULL (level "data" with `study`: the table is searched for it)
#' @noRd
study_info_server <- function(id, all_exp, metadata = NULL, request = shiny::reactive(NULL)) {
  moduleServer(
    id,
    function(input, output, session) {
      # a Data request that opened this tab is applied in the first render (the proxy needs a table)
      r0 <- shiny::isolate(request())
      init <- if (is_rc_view_request(r0) && identical(r0$level, "data") && !is.null(r0$study))
        rc_study_search_key(r0$study, metadata, all_exp$name) else ""
      output$metadata <- DT::renderDT(all_exp,
                                      extensions = 'Buttons',
                                      filter = "top",
                                      options = list(dom = 'Bfrtip', scrollX = TRUE, search = list(search = init),
                                                     buttons = rc_access_export_buttons(c('csv', 'excel'))))
      shiny::observeEvent(request(), {
        r <- request()
        shiny::req(is_rc_view_request(r), identical(r$level, "data"), !is.null(r$study), !identical(r, r0))
        DT::updateSearch(DT::dataTableProxy("metadata"),
                         keywords = list(global = rc_study_search_key(r$study, metadata, all_exp$name)))
      })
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
