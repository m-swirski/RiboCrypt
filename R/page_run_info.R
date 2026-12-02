sample_info_ui <- function(id, label = "sample_info") {
  ns <- NS(id)
  tabPanel(title = "Samples", icon = icon("rectangle-list"),
           h2("All samples (processed subset)"),
           rc_row_actions_hint("library"),  # phase 3 T4: row click -> "Open in ..." (rc_open_in.R)
           mainPanel(
             DT::DTOutput(ns("sample_info")) %>% shinycssloaders::withSpinner(color="#0dc5c1")
           )
  )
}

#' @param request reactive rc_view_request or NULL (level "data" with `run` or `study`: the table is
#'  searched for it)
#' @noRd
sample_info_server <- function(id, metadata, search_on_init = "", request = shiny::reactive(NULL)) {
  moduleServer(
    id,
    function(input, output, session) {
      # a Data request that opened this tab is applied in the first render (the proxy needs a table)
      r0 <- shiny::isolate(request())
      if (is_rc_view_request(r0) && identical(r0$level, "data")) search_on_init <- r0$run %||% r0$study %||% search_on_init
      colnames(metadata)[colnames(metadata) == "Run"] <- "Sample"
      colnames(metadata)[colnames(metadata) == "ScientificName"] <- "Organism"
      output$sample_info <- DT::renderDT(metadata,
                                         extensions = 'Buttons',
                                         filter = "top",
                                         options = list(dom = 'Bfrtip',
                                                        buttons = NULL,
                                                        # wide table scrolls in its own box (was: page 3,000 px wide)
                                                        scrollX = TRUE,
                                                        search = list(search = as.character(search_on_init))))
      shiny::observeEvent(request(), {
        r <- request()
        shiny::req(is_rc_view_request(r), identical(r$level, "data"))
        key <- r$run %||% r$study
        shiny::req(key, !identical(r, r0))
        DT::updateSearch(DT::dataTableProxy("sample_info"), keywords = list(global = key))
      })
    }
  )
}
