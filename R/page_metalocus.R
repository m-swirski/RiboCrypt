# Meta-loci level (app v2): libraries of the selected subset aligned on every sampled anchor of
# the collection (start / stop codons, amino-acid motifs), per-library heatmap grouped by the
# subset's groups and merged frame profile per group (paper Fig. 2F/G). Computation:
# metalocus_helpers.R; data: the collection's stored meta_collection_tables (never from reads).

#' Meta-loci page UI
#' @param id character, module id
#' @param label character, tab title
#' @return a shiny tabPanel
#' @keywords internal
metalocus_ui <- function(id, label = "Meta-loci") {
  ns <- shiny::NS(id)
  tabPanel(
    title = label, icon = icon("align-center"),
    sidebarLayout(
      sidebarPanel(
        width = 3,
        selectInput(ns("motif"), "Anchor", choices = NULL),
        sliderInput(ns("window"), "Window (nt from anchor)", min = -300, max = 299,
                    value = c(-60, 90), step = 3),
        radioButtons(ns("normalise"), "Normalisation per library",
                     choices = c("Share of window P-sites" = "share", "z-score" = "z", "P-sites" = "raw"),
                     selected = "share"),
        radioButtons(ns("heatmap_mode"), "Heatmap colour",
                     choices = c("P-sites per codon, green = frame excess" = "frame",
                                 "Normalised value" = "value"),
                     selected = "frame"),
        numericInput(ns("min_psites"), "Minimum P-sites in window per library", value = 500, min = 0, step = 100),
        radioButtons(ns("order_by"), "Order libraries in group by",
                     choices = c("Anchor peak" = "anchor", "Depth" = "depth"), inline = TRUE),
        shiny::uiOutput(ns("summary")),
        downloadButton(ns("download_libraries"), "Libraries (csv)"),
        downloadButton(ns("download_profiles"), "Group profiles (csv)")
      ),
      mainPanel(
        width = 9,
        tabsetPanel(
          tabPanel("Libraries", plotly::plotlyOutput(ns("heatmap"), height = "750px") %>%
                     shinycssloaders::withSpinner(color = "#0dc5c1")),
          tabPanel("Merged per group", plotly::plotlyOutput(ns("profile"), height = "650px") %>%
                     shinycssloaders::withSpinner(color = "#0dc5c1")),
          tabPanel("Frame share", plotly::plotlyOutput(ns("frame_share"), height = "450px") %>%
                     shinycssloaders::withSpinner(color = "#0dc5c1"))
        )
      )
    )
  )
}

#' Meta-loci page server
#' @param id character, module id
#' @param subset reactive returning an rc_subset or NULL (all libraries, one group "All")
#' @param collection reactive returning the all_samples-<Organism> ORFik experiment
#' @param metadata unused (module contract)
#' @param browser_options named character, app options (unused here)
#' @return list(subset_out = reactive(NULL)); this level makes no library selections
#' @keywords internal
metalocus_server <- function(id, subset, collection, metadata = NULL, browser_options = NULL) {
  moduleServer(id, function(input, output, session) {
    is_cellphone <- isTRUE(grepl("Android|iPhone|iPad|iPod", session$request$HTTP_USER_AGENT,
                                 ignore.case = TRUE))
    row_cap <- if (is_cellphone) 400L else 1500L

    motif_dir <- reactive(file.path(resFolder(collection()), "meta_collection_tables"))
    files <- reactive(metalocus_motif_files(motif_dir()))
    observeEvent(files(), {
      choices <- metalocus_motif_choices(names(files()))
      selected <- if (isTruthy(input$motif) && input$motif %in% choices) input$motif else choices[1]
      updateSelectInput(session, "motif", choices = choices, selected = selected)
    })

    groups <- reactive({
      file <- files()[[req(input$motif)]]
      metalocus_groups(subset(), fst::metadata_fst(file)$columnNames)
    })

    result <- reactive({
      file <- files()[[req(input$motif)]]
      req(nrow(groups()) > 0)
      metalocus_compute(file, groups(), input$window, input$normalise, input$order_by, input$motif,
                        min_psites = input$min_psites %||% 0)
    }) %>%
      bindCache(files()[[req(input$motif)]], file.mtime(files()[[input$motif]]),
                if (is.null(subset())) "All" else subset()$hash, input$window, input$normalise,
                input$order_by, input$motif, input$min_psites, cache = "session")

    output$summary <- shiny::renderUI({
      res <- result()
      missing <- attr(groups(), "missing")
      shiny::tags$p(sprintf("%d libraries in %d group(s)%s%s. Position 0 = first nt of the anchor codon.",
                            nrow(res$counts), nlevels(droplevels(res$groups$group)),
                            if (res$n_low) sprintf("; %d below the P-site minimum", res$n_low) else "",
                            if (length(missing)) sprintf("; %d without a stored meta table", length(missing)) else ""))
    })
    output$heatmap <- plotly::renderPlotly(metalocus_heatmap_plot(result(), input$heatmap_mode, row_cap))
    output$profile <- plotly::renderPlotly(metalocus_profile_plot(result()$profile, result()$normalise))
    output$frame_share <- plotly::renderPlotly(metalocus_frame_share_plot(result()$frame_share, result()$region))

    output$download_libraries <- downloadHandler(
      filename = function() sprintf("metaloci_%s_%s_libraries.csv", input$motif, input$normalise),
      content = function(file) data.table::fwrite(metalocus_library_table(result()), file))
    output$download_profiles <- downloadHandler(
      filename = function() sprintf("metaloci_%s_%s_group_profiles.csv", input$motif, input$normalise),
      content = function(file) data.table::fwrite(result()$profile, file))

    list(subset_out = reactive(NULL))
  })
}
