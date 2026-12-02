browser_allsamp_ui = function(id,  all_exp, browser_options,
                      metadata, gene_names_init, label = "Browser_allsamp") {
  ns <- NS(id)
  genomes <- unique(all_exp$organism)
  experiments <- all_exp$name
  normalizations <- normalizations("metabrowser")
  enrichment_test_types <- c(`Clusters (Order factor 1)` = "Clusters", `Ratio bins` = "Ratio bins", `Other gene expression bins` = "Other gene expression bins")
  if (!is.null(metadata)) {
    columns_to_show <- c("BioProject", "YEAR","CONDITION", "INHIBITOR",
                         "BATCH", "TIMEPOINT", "TISSUE", "CELL_LINE", "GENE", "FRACTION",
                         "Cancer_type", "Cell_model", "Cell_type")
    columns_to_show <- columns_to_show[columns_to_show %in% colnames(metadata)]
    metadata <- metadata[, ..columns_to_show]
  }

  full_annotation <- as.logical(browser_options["full_annotation"])
  translons <- isTRUE(as.logical(browser_options["translons"]))
  translons_transcode <- isTRUE(as.logical(browser_options["translons_transcode"]))
  if (!is.null(browser_options["default_gene_meta"])) {
    all_isoforms <- subset(gene_names_init, label == browser_options["default_gene_meta"])
  } else all_isoforms <- NULL

  viewMode <- browser_options["default_view_mode"] == "genomic"
  introns_width <- as.numeric(browser_options["collapsed_introns_width"])
  panel_hidden_or_not_class <- ifelse(browser_options["hide_settings"] == "TRUE",
                                      "floating_settings_panel hidden",
                                      "floating_settings_panel")
  tabPanel(
    title = "MegaBrowser", icon = icon("chart-line"),
    megabrowser_layout_assets(),
    div(id = ns("workspace"), class = "mega-workspace",
    # ---- HEAD with floating settings style ----
    browser_ui_settings_style(),
    # ---- Floating Settings Panel ----
    fluidRow(
      column(1, div(style = "position: relative;",
                    actionButton(ns("toggle_settings"), "", icon = icon("sliders-h"),
                                 style = "color: #fff; background-color: rgba(0,123,255,0.6); border-color: rgba(0,123,255,1); font-weight: bold;"),
                    # Floating settings panel overlays and drops down
                    div(id = ns("floating_settings"),
                        class = panel_hidden_or_not_class,  # Add a custom class
                        style = "position: absolute; top: 100%; left: 0; z-index: 10; background-color: white; padding: 10px; border: 1px solid #ddd; border-radius: 6px; width: max-content; min-width: 300px; box-shadow: 0px 4px 10px rgba(0,0,0,0.1);",
                        tabsetPanel(
                          tabPanel("MegaBrowser",
                                   fluidRow(
                                     column(6, organism_input_select(c("ALL", genomes), ns)),
                                     column(6, experiment_input_select(experiments, ns, browser_options,
                                                             "default_experiment_meta")),
                                   ),
                                   fluidRow(column(6, metadata_input_select(ns, metadata, TRUE)),
                                            column(6, metadata_input_select(ns, metadata, FALSE,
                                                                            label = "Enrichment test on:",
                                                                            id = "enrichment_term",
                                                                            selected = enrichment_test_types[1],
                                                                            add = enrichment_test_types))),
                                   fluidRow(column(6, region_view_select(ns, "region_type", "Select region to view")),
                                            column(6, radioButtons(ns("plotType"), "Choose Plot Type:",
                                                choices = c("Plotly" = "plotly", "ComplexHeatmap" = "ggplot2"),
                                                selected = "plotly", inline = TRUE))),
                                   tags$hr(style = "padding-top: 50px; padding-bottom: 50px;"),
                                   helper_button_redirect_call()
                          ),
                          tabPanel("Settings",
                                   fluidRow(
                                     numericInput(ns("extendLeaders"), "5' extension", 0),
                                     numericInput(ns("extendTrailers"), "3' extension", 0),
                                     numericInput(ns("collapsed_introns_width"), "Collapse Introns (nt flanks)",
                                                  introns_width)
                                   ),
                                   normalization_input_select(ns, choices = normalizations,
                                                              help_link = "mbrowser"),
                                   fluidRow(column(6, heatmap_color_select(ns)),
                                            column(6, sliderInput(ns("color_mult"), "Color scale zoom", min = 1, max = 10,
                                                                  value = 3))),
                                   fluidRow(column(6, gene_input_select(ns, label = "Sort by other gene", id = "other_gene")),
                                            column(6, textInput(ns("ratio_interval"), label = "Sort on interval/ratio : a:b;x:y", value = NULL))),
                                   checkboxInput(ns("display_annot"), label = "Display annotation", value = TRUE),
                                   sequence_flags_setting_ui(ns),
                                   checkboxInput(ns("region_support"), "Mark low-support region cells", TRUE),
                                   fluidRow(column(6, numericInput(ns("region_min_coverage"), "Min per-library coverage sum", 10, min = 0)),
                                            column(6, numericInput(ns("region_min_libraries"), "Min supporting libraries per group", 3, min = 1, step = 1))),
                                   fluidRow(
                                     column(4, checkboxInput(ns("add_translon"), "Predicted translons (Our all-merged: T)", translons)),
                                     column(4, checkboxInput(ns("add_translons_transcode"), "Predicted translons (TransCode: TC)",
                                                             translons_transcode))
                                   ),
                                   checkboxInput(ns("summary_track"), label = "Summary top track", value = FALSE),
                                   checkboxInput(ns("frame"), label = "Split by frame", value = FALSE),
                                   tags$small("Red, green and blue show frames 0, 1 and 2. Position view uses the selected CDS frame when present; otherwise it uses the displayed start. Noncoding positions follow displayed-coordinate phase. Collapsed translons use each translon's start (clean CDS uses its parent CDS). Bins pool phases separately and round width up to a multiple of 3."),
                                   frame_type_select(ns, "summary_track_type", "Select summary display type"),
                                   fluidRow(column(6, numericInput(ns("min_count"), "Minimum counts", min = 0, value = 100)),
                                            column(6, sliderInput(ns("kmer"), "K-mer length", min = 1, max = 20,
                                                                  value = as.numeric(browser_options["default_kmer"]))))
                          )
                        )
                    ))),
      column(2, gene_input_select(ns, FALSE, browser_options)),
      column(2, tx_input_select(ns, FALSE, all_isoforms, browser_options["default_isoform_meta"])),
      column(1, NULL, plot_button(ns("go"))),
      column(2, prettySwitch(ns("viewMode"), "Genomic View", value = viewMode,
                             status = "success", fill = TRUE, bigger = TRUE),
             prettySwitch(ns("other_tx"), "Full annotation", value = full_annotation,
                          status = "success", fill = TRUE, bigger = TRUE),
             prettySwitch(ns("collapsed_introns"), "Collapse introns", value = FALSE,
                          status = "success", fill = TRUE, bigger = TRUE)),
      column(2, sliderInput(ns("clusters"), "K-means clusters", min = 1, max = 20,
                  value = 5)),
      column(2, actionButton(ns("to_metaloci"), "Meta-loci of this set", icon = icon("align-center"),
                             title = "Open the start-codon meta-locus of all coding transcripts with the same libraries"))
    ),
    tags$hr(),
    megabrowser_view_controls(ns),
    # ---- Full Width Main Panel ----
    fluidRow(
      tabsetPanel(id = ns("mb_tabs"), type = "tabs",
                  tabPanel("Heatmap", fluidRow(
                    jqui_resizable(
                      div(
                        class = "mega-plot-grid",
                        div(
                          class = "mega-plot-sidebar",
                          plotly::plotlyOutput(outputId = ns("d"),
                                               height = "100%", width = "100%")
                        ),
                        div(
                          class = "mega-plot-main",
                          uiOutput(outputId = ns("c")) %>%
                            shinycssloaders::withSpinner(color = "#0dc5c1")
                        )
                      )
                    )
                  )),
                  tabPanel("Factor enrichment", tabsetPanel(id = ns("factor_tabs"),
                  tabPanel("Enrichment", plotlyOutput(outputId = ns("e"))),
                  tabPanel("Group summary",
                           div(class = "mega-layout-controls",
                               downloadButton(ns("download_groups"), "Group summary CSV"),
                               downloadButton(ns("download_membership"), "Library membership CSV")),
                           DTOutput(ns("group_summary"))),
                  tabPanel("Subset groups",
                           tags$p("CDS share = CDS / (leader + CDS) signal per library of the active subset; ",
                                  "two-sided Wilcoxon test against the reference group (descriptive: groups may mix studies)."),
                           plotlyOutput(ns("cds_share_plot")),
                           tableOutput(ns("cds_share_stats")),
                           tags$p("Frame share inside the CDS per group (frame 0 = CDS frame; mean over libraries)."),
                           plotlyOutput(ns("group_frame_share"), height = "260px")),
                  tabPanel("Statistics",
                           DTOutput(outputId = ns("stats")) %>% shinycssloaders::withSpinner(color="#0dc5c1")),
                  tabPanel("Result table",
                           uiOutput(outputId = ns("result_table_controls")),
                           DTOutput(outputId = ns("result_table")) %>%
                             shinycssloaders::withSpinner(color="#0dc5c1")))),
                  megabrowser_translon_ui(ns)
      )
    ))
  )
}

#' Full x reset range for the active megabrowser state.
#' @noRd
megabrowser_reset_range_shiny <- function(controller, table) {
  megabrowser_full_x_range(controller()$display_region, table()$table)
}

#' Reset layout for the central megabrowser heatmap.
#' @noRd
megabrowser_mid_reset_layout <- function(full_range, table_obj) {
  list(
    "xaxis.range" = full_range,
    "xaxis.autorange" = FALSE,
    "yaxis.range" = c(0.5, ncol(table_obj$table) + 0.5),
    "yaxis.autorange" = FALSE
  )
}

#' Reset layout for top and bottom megabrowser peer tracks.
#' @noRd
megabrowser_peer_reset_layout <- function(full_range) {
  list("xaxis.range" = full_range, "xaxis.autorange" = FALSE)
}

#' Add double-click reset behavior to the central megabrowser heatmap.
#' @noRd
megabrowser_mid_reset_plot <- function(plot, controller, table, ns) {
  full_range <- megabrowser_reset_range_shiny(controller, table)
  addMegabrowserDoubleClickReset(
    plot,
    reset_range = full_range,
    peer_ids = c(ns("mb_top_summary"), ns("mb_bottom_gene")),
    reset_layout = megabrowser_mid_reset_layout(full_range, table()),
    peer_reset_layout = megabrowser_peer_reset_layout(full_range)
  )
}

#' Add double-click reset behavior to a megabrowser peer track.
#' @noRd
megabrowser_peer_reset_plot <- function(plot, controller, table, peer_ids) {
  full_range <- megabrowser_reset_range_shiny(controller, table)
  addMegabrowserDoubleClickReset(plot, reset_range = full_range, peer_ids = peer_ids)
}

#' @param subset reactive rc_subset or NULL (app v2). When set, the heatmap is restricted to the
#' subset's runs and rows are grouped by its groups; NULL keeps the k-means behaviour.
#' @param request reactive rc_view_request or NULL: a single-locus megabrowser request selects its
#' gene / transcript and plots it
#' @return list(rv, subset_out = reactive(rc_subset of the current k-means clusters or NULL),
#' view_request = reactive(rc_view_request or NULL): library click -> track browser, "Meta-loci of
#' this set" -> meta-loci)
#' @noRd
browser_allsamp_server <- function(id, all_exp, df, experiments,
                                   gene_name_list, tx, cds, org,
                                   metadata, browser_options, rv,
                                   templates = NULL, subset = shiny::reactive(NULL),
                                   request = shiny::reactive(NULL)
) {
  moduleServer(
    id,
    function(input, output, session) {
      ns <- NS(id)
      allsamples_observer_controller(input, output, session)
      plot_type <- "plotly"
      # Main plot controller, this code is only run if 'plot' is pressed
      controller <- reactive(mb_controller_shiny(input, df, gene_name_list, cds, tx)) %>%
        bindCache(browser_controller_cache_version(), input_to_list(input)) %>%
        bindEvent(input$go, ignoreInit = TRUE, ignoreNULL = FALSE)
      # Table
      table_all <- reactive(compute_collection_table_shiny(controller, metadata = metadata)) %>%
        bindCache(controller()$table_hash) %>%
        bindEvent(controller()$table_hash, ignoreInit = FALSE, ignoreNULL = TRUE)
      # User-defined subset (app v2): restrict + group rows; NULL keeps the full table.
      active_subset <- reactive({
        s <- subset()
        if (is.null(s)) return(NULL)
        rc_subset_restrict(s, colnames(table_all()$table))
      })
      subset_order_key <- reactive(if (is.null(active_subset())) "none" else
        paste(active_subset()$hash, input$subset_order, sep = ":"))
      # Raw counts of the subset's libraries: CDS share and relative colours use P-sites, not the
      # normalized display values.
      subset_counts <- reactive({
        s <- req(active_subset())
        megabrowser_subset_counts(controller()$table_path, rc_subset_runs(s))
      }) %>% bindCache(controller()$table_hash, active_subset()$hash)
      cds_share <- reactive({
        megabrowser_cds_share(subset_counts(),
          megabrowser_cds_bounds(controller()$display_region, controller()$annotation, controller()$id))
      }) %>% bindCache(controller()$table_hash, active_subset()$hash)
      table <- reactive({
        if (is.null(active_subset())) return(table_all())
        megabrowser_subset_table(table_all(), subset(), input$subset_order, cds_share())
      }) %>% bindCache(controller()$table_hash, subset_order_key())
      relative_reference <- reactive({
        groups <- attr(table()$table, "subset_groups")
        if (!isTRUE(input$relative_reference) || is.null(groups)) return("")
        if (isTruthy(input$reference_group) && input$reference_group %in% groups) input$reference_group else groups[1]
      })
      subset_key <- reactive(paste(subset_order_key(), relative_reference(), sep = ":"))
      # Paper preset: the Methods definitions of "Megabrowser stratified by condition" (Fig. 2D).
      observeEvent(input$paper_preset, {
        preset <- megabrowser_paper_preset()
        updateSliderInput(session, "kmer", value = preset$kmer)
        updateSelectizeInput(session, "region_type", selected = preset$region_type)
        updateNumericInput(session, "min_count", value = preset$min_count)
        updateSelectizeInput(session, "normalization", selected = preset$normalization)
        updateCheckboxInput(session, "relative_reference", value = TRUE)
        showNotification("Paper preset set: press Plot to redraw.", type = "message")
      })
      output$subset_active <- reactive(!is.null(active_subset()))
      outputOptions(output, "subset_active", suspendWhenHidden = FALSE)
      output$subset_label <- renderText({
        s <- req(active_subset())
        missing <- attr(table()$table, "subset_missing")
        sprintf("Subset '%s': %d groups%s", s$label, length(s$groups),
                if (isTRUE(missing > 0)) sprintf(" (%d libraries below minimum counts hidden)", missing) else "")
      })
      observeEvent(active_subset(), {
        groups <- rc_subset_group_names(active_subset())
        current <- isolate(input$reference_group)
        updateSelectInput(session, "reference_group", choices = groups,
                          selected = if (isTRUE(current %in% groups)) current else groups[1])
      })
      grouped_metadata <- reactive(allsamples_metadata_clustering(table(), controller()$enrichment_term, compute_stats = FALSE)) %>%
        bindCache(controller()$table_hash, controller()$enrichment_term, subset_order_key())
      selected_groups <- reactive({
        available <- names(megabrowser_display_groups(grouped_metadata()$meta, colnames(table()$table)))
        selected <- intersect(available, input$visible_groups)
        if (!length(selected) || length(selected) == length(available)) character() else selected
      })
      observeEvent(table(), {
        groups <- megabrowser_display_groups(grouped_metadata()$meta, colnames(table()$table))
        labels <- paste0(names(groups), " (", format(lengths(groups), big.mark = ","), " libraries)")
        updateSelectizeInput(session, "visible_groups", choices = stats::setNames(names(groups), labels),
                             selected = character(), server = TRUE)
      })
      translon_workspace <- megabrowser_translon_workspace(controller, table)
      view_table <- reactive({
        if (!isTRUE(input$collapsed_translons)) return(table()$table)
        megabrowser_translon_display(table()$table, translon_workspace$raw(), translon_workspace$regions())
      })
      display_table <- reactive({
        view <- view_table()
        if (nzchar(relative_reference())) view <- megabrowser_relative_to_reference(view, relative_reference(), subset_counts())
        focused <- megabrowser_focused_display(view, grouped_metadata()$meta, selected_groups())
        if (!isTRUE(input$collapsed_clusters)) return(focused)
        collapsed <- megabrowser_collapsed_display(focused$table, focused$meta)
        if (isTRUE(input$collapsed_translons)) megabrowser_translon_cluster_score(collapsed) else collapsed
      }) %>% bindCache(controller()$table_hash, controller()$enrichment_term, isTRUE(input$collapsed_clusters),
        isTRUE(input$collapsed_translons), translon_workspace$custom(), selected_groups(), subset_key())
      megabrowser_zoom_server(input, session, display_table)  # full-resolution rows on y zoom (binned heatmaps)
      output$display_counts <- renderText(megabrowser_display_counts(table()$table, display_table()))
      observeEvent(list(display_table(), input$region_support), {
        shinyjs::toggleClass("workspace", "mega-translon-score", condition = isTRUE(attr(display_table()$table, "translon_score")))
        shinyjs::toggleClass("workspace", "mega-frame-score", condition =
          isTRUE(attr(display_table()$table, "translon_score")) && isTRUE(attr(display_table()$table, "split_by_frame")))
        shinyjs::toggleClass("workspace", "mega-region-support", condition = isTRUE(input$region_support) && isTRUE(attr(display_table()$table, "collapsed_translons")))
      })
      megabrowser_group_outputs(output, table, grouped_metadata, selected_groups)
      megabrowser_translon_outputs(input, output, session, controller, table, grouped_metadata, translon_workspace)
      megabrowser_cell_outputs(input, output, session, view_table, display_table, grouped_metadata, metadata)
      # Heatmap (middle right)
      plot_object <- reactive(mb_plot_object_shiny(display_table()$table, input, templates = templates)) %>%
        bindCache(controller()$table_plot_hash, controller()$enrichment_term, isTRUE(input$collapsed_clusters),
          isTRUE(input$collapsed_translons), translon_workspace$custom(), selected_groups(), subset_key()) %>%
        bindEvent(display_table(), controller()$table_plot_hash, ignoreInit = FALSE, ignoreNULL = TRUE)

      output$region_score_legend <- renderUI({
        req(isTRUE(attr(display_table()$table, "translon_score")))
        if (isTRUE(attr(display_table()$table, "split_by_frame"))) {
          return(tags$span("Frame 0 / 1 / 2: ",
            tags$span(style = "color:#e3524a", "red"), " / ",
            tags$span(style = "color:#3aa35b", "green"), " / ",
            tags$span(style = "color:#3f7fd6", "blue"),
            "; intensity maps log2 fold change from -1 (white) to +1 (full color)."))
        }
        megabrowser_score_legend(megabrowser_heatmap_colors(isolate(input$heatmap_color), isolate(input$color_mult)))
      }) %>% bindEvent(plot_object(), ignoreInit = FALSE, ignoreNULL = TRUE)
      # An initially empty, CSS-hidden legend has zero size; Shiny otherwise
      # suspends it before it can populate when the frame view becomes visible.
      outputOptions(output, "region_score_legend", suspendWhenHidden = FALSE)
      output$frame_legend <- renderUI({
        current <- display_table()$table
        req(isTRUE(attr(current, "split_by_frame")) && !isTRUE(attr(current, "translon_score")))
        tags$span("Frame: ", tags$span(style = "color:#e3524a", "0"), " / ",
          tags$span(style = "color:#3aa35b", "1"), " / ",
          tags$span(style = "color:#3f7fd6", "2"),
          if (isTRUE(attr(current, "collapsed_translons"))) " (relative to each translon start)" else if (identical(attr(current, "frame_reference"), "CDS")) " (CDS-relative; noncoding positions use display coordinates)" else " (relative to displayed start)")
      })
      outputOptions(output, "frame_legend", suspendWhenHidden = FALSE)

      mb_top_plot <- reactive({
        if (isTRUE(input$collapsed_translons)) return(megabrowser_translon_summary_plot(view_table()))
        if (!is.null(active_subset())) return(megabrowser_group_profile_plot(
          megabrowser_group_profiles(table()$table), megabrowser_reset_range_shiny(controller, table)))
        summary_track_allsamples(
          attr(table()$table, "summary_cov"),
          template = templates$cov_panel_columns_plotly
        )
      }) %>%
        bindCache(controller()$table_hash, isTRUE(input$collapsed_translons), translon_workspace$custom(), subset_order_key())

      mb_mid_plot <- reactive(mb_mid_plot_shiny(plot_object(), input$plotType)) %>%
        bindEvent(plot_object(), ignoreInit = FALSE, ignoreNULL = TRUE)

      # Oligo-A flag lane (sequence_flags.R): shapes on the gene track, nt display coordinates
      flags_key <- reactive(sequence_flags_hash(input, controller()$dff))
      mb_bottom_plot <- reactive({
        if (isTRUE(input$collapsed_translons)) return(megabrowser_translon_annotation_plot(view_table()))
        p <- get_megabrowser_annotation_plot_shiny(controller, templates = templates,
                                                  custom = translon_workspace$custom())
        flags <- sequence_flags_controller(input, controller()$dff)
        if (isTRUE(flags$active)) p$x$layout$shapes <- c(p$x$layout$shapes,
          sequence_flags_megabrowser_shapes(flags, controller()$dff, controller()$display_region))
        p
      }) %>% bindCache(controller()$table_hash, isTRUE(input$collapsed_translons), translon_workspace$custom(),
                       flags_key())

      output$myPlotlyPlot <- renderPlotly({
        req(input$plotType == "plotly")
        p <- megabrowser_mid_reset_plot(mb_mid_plot(), controller, display_table, ns)
        megabrowser_support_plot(p, view_table(), display_table(), grouped_metadata()$meta, input)
      }) %>%
        bindCache(controller()$table_plot_hash, controller()$enrichment_term,
                  isTRUE(input$collapsed_clusters), isTRUE(input$collapsed_translons),
                  translon_workspace$custom(), selected_groups(), subset_key(), input$region_support,
                  input$region_min_coverage, input$region_min_libraries, ns("myPlotlyPlot")) %>%
        bindEvent(plot_object(), input$region_support, input$region_min_coverage, input$region_min_libraries,
                  ignoreInit = FALSE, ignoreNULL = TRUE)

      mb_mid_image <- reactive(mb_mid_image_shiny(plot_object(), session, ns)) %>%
        bindEvent(plot_object(), ignoreInit = FALSE, ignoreNULL = TRUE)

      output$mb_subplot_static <- renderPlotly({
        req(input$plotType == "ggplot2")
        mb_static_subplot_shiny(mb_top_plot(), mb_mid_image(), mb_bottom_plot())
      }) %>%
        bindEvent(plot_object(), ignoreInit = FALSE, ignoreNULL = TRUE)

      output$mb_top_summary <- renderPlotly({
        megabrowser_peer_reset_plot(
          mb_top_plot(), controller, display_table,
          c(ns("myPlotlyPlot"), ns("mb_bottom_gene"))
        )
      }) %>%
        bindCache(controller()$table_hash, isTRUE(input$collapsed_translons), translon_workspace$custom(), subset_order_key()) %>%
        bindEvent(mb_top_plot(), ignoreInit = FALSE, ignoreNULL = TRUE)

      output$mb_bottom_gene <- renderPlotly({
        megabrowser_peer_reset_plot(
          mb_bottom_plot(), controller, display_table,
          c(ns("myPlotlyPlot"), ns("mb_top_summary"))
        )
      }) %>%
        bindCache(controller()$table_hash, isTRUE(input$collapsed_translons), translon_workspace$custom(),
                  flags_key()) %>%
        bindEvent(mb_bottom_plot(), ignoreInit = FALSE, ignoreNULL = TRUE)

      rendered_plot_type <- reactiveVal(NULL)
      observeEvent(plot_object(), {
        type <- controller()$plotType
        if (!identical(isolate(rendered_plot_type()), type)) rendered_plot_type(type)
      })
      observeEvent(rendered_plot_type(), {
        shinyjs::toggleState("reset_view", condition = rendered_plot_type() == "plotly")
        shinyjs::toggleState("heatmap_only", condition = rendered_plot_type() == "plotly")
        shinyjs::toggleClass("workspace", "mega-static-view", condition = rendered_plot_type() != "plotly")
      })
      output$c <- renderUI({
        req(rendered_plot_type())
        renderMegabrowser(rendered_plot_type(), ns, height = "var(--mega-height, 700px)")
      })

      # Additional plots and tables
      observeEvent(table(), {
        choices <- c("Grouping" = "grouping", stats::setNames(names(metadata), names(metadata)))
        selected <- isolate(input$enrichment_metadata)
        if (is.null(selected) || !selected %in% choices) selected <- "grouping"
        updateSelectizeInput(session, "enrichment_metadata", choices = choices, selected = selected, server = TRUE)
      })
      enrichment_field <- reactive({
        value <- input$enrichment_metadata
        if (isTruthy(value)) value else "grouping"
      })
      meta_and_clusters <- reactive(megabrowser_metadata_enrichment(
        grouped_metadata(), metadata, enrichment_field())) %>%
        bindCache(controller()$table_hash, controller()$enrichment_term, enrichment_field(), subset_order_key())

      output$d <- renderPlotly({
        rc_plotly_slim(allsamples_sidebar_plotly(display_table()$meta, templates = templates))  # no second copy of the per-library text
      }) %>%
        bindCache(controller()$table_hash, controller()$enrichment_term, isTRUE(input$collapsed_clusters), selected_groups(),
                  subset_key()) %>%
        bindEvent(display_table(),
                  ignoreInit = FALSE,
                  ignoreNULL = TRUE)
      output$e <- renderPlotly(allsamples_enrich_bar_plotly(meta_and_clusters()$enrich_dt)) %>%
        bindCache(controller()$table_hash, controller()$enrichment_term, enrichment_field(), subset_order_key()) %>%
        bindEvent(meta_and_clusters(),
                  ignoreInit = FALSE,
                  ignoreNULL = TRUE)

      output$stats <- renderDT(allsamples_meta_stats_shiny(meta_and_clusters()$enrich_dt)) %>%
        bindEvent(meta_and_clusters(),
                  ignoreInit = FALSE,
                  ignoreNULL = TRUE)

      subset_groups_runs <- reactive({
        groups <- attr(table()$table, "row_order_list")
        req(!is.null(names(groups)))
        lapply(groups, function(i) colnames(table()$table)[i])
      })
      output$cds_share_plot <- renderPlotly({
        share <- cds_share()
        validate(need(!is.null(share), "CDS share needs a coding transcript with a displayed leader."))
        megabrowser_cds_share_plot(share, subset_groups_runs())
      })
      output$cds_share_stats <- renderTable({
        share <- req(cds_share())
        reference <- if (isTRUE(input$reference_group %in% names(subset_groups_runs()))) input$reference_group else
          names(subset_groups_runs())[1]
        megabrowser_cds_share_stats(share, subset_groups_runs(), reference)
      }, digits = 3)

      output$group_frame_share <- renderPlotly({
        bounds <- megabrowser_cds_bounds(controller()$display_region, controller()$annotation, controller()$id)
        share <- megabrowser_group_frame_share(subset_counts(), bounds, subset_groups_runs())
        validate(need(!is.null(share), "Frame share needs a coding transcript."))
        libmatrix_frame_share_plot(share, c(0L, diff(bounds)))
      }) %>% bindCache(controller()$table_hash, subset_order_key())

      module_additional_megabrowser(input, output, session)
      # Navigation (app v2): requests for other views, and incoming single-locus requests.
      view_request <- reactiveVal(NULL)
      clicked_library <- reactiveVal(NULL)
      observeEvent(get_plotly_session_event(session, "plotly_click", "mb_mid"), {
        run <- megabrowser_clicked_library(get_plotly_session_event(session, "plotly_click", "mb_mid"), display_table()$table)
        req(run)
        clicked_library(run)
        showModal(modalDialog(title = run, easyClose = TRUE,
          tags$p(sprintf("Open library %s at %s in the track browser?", run, controller()$id)),
          footer = tagList(actionButton(ns("open_library"), "Open in track browser", icon = icon("chart-line")),
                           modalButton("Close"))))
      })
      observeEvent(input$open_library, {
        removeModal()
        organism <- as.character(BiocGenerics::organism(controller()$dff))
        view_request(rc_view_request("single_locus", rc_subset(list(Library = clicked_library()), organism, label = clicked_library()),
                                     locus = controller()$id, target = "browser"))
      })
      observeEvent(input$to_metaloci, {
        locus <- if (isTruthy(input$tx)) input$tx else NULL
        # The shared subset itself (not its restriction to this table), so the levels keep one subset.
        view_request(rc_view_request("meta_loci", subset(), locus = locus,
                                     locus_set = list(source = "stored", id = "TIS")))
      })
      observeEvent(request(), {
        r <- request()
        req(is_rc_view_request(r), r$level == "single_locus", identical(r$target, "megabrowser"))
        locus <- megabrowser_request_locus(r, gene_name_list())
        if (is.null(locus)) {
          showNotification(paste("Locus not found in this collection:", r$locus$id), type = "warning")
          req(FALSE)
        }
        gene_update_select(gene_name_list, selected = locus$gene)
        # The gene observer resets the isoform after the gene round trip. The requested isoform stays pending:
        # megabrowser_pending_locus_step() re-applies it when it is overwritten and plots as soon as it is
        # selected (no fixed wait). The timed steps remain as the fallback for a request that changes
        # neither gene nor isoform (no input event arrives).
        genes <- gene_name_list()
        locus$until <- Sys.time() + 15
        pending_locus(locus)
        shinyjs::delay(400, isolate(if (!is.null(pending_locus()) && !identical(input$tx, locus$tx))
          tx_update_select_isolated(locus$gene, genes, selected = locus$tx, page = id)))
        shinyjs::delay(900, isolate(if (!is.null(pending_locus())) { pending_locus(NULL); shinyjs::click("go") }))
      })
      pending_locus <- reactiveVal(NULL)
      observeEvent(list(input$gene, input$tx), {
        p <- pending_locus()
        req(p)
        step <- megabrowser_pending_locus_step(p, input$gene, input$tx)
        if (step == "expired") return(pending_locus(NULL))
        if (step == "apply") tx_update_select_isolated(p$gene, gene_name_list(), selected = p$tx, page = id)
        # plot once the isoform is still the requested one a moment later (late resets of the init round)
        if (step == "plot") shinyjs::delay(megabrowser_request_settle_ms(), isolate({
          if (!is.null(pending_locus()) && identical(input$tx, p$tx)) { pending_locus(NULL); shinyjs::click("go") }
        }))
      }, ignoreInit = TRUE)
      # K-means clusters as an rc_subset, offered to the Observatory subset builder (round trip).
      subset_out <- reactive({
        tab <- table_all()$table
        if (!is.null(active_subset()) || isTRUE(attr(tab, "clusters") < 2)) return(NULL)
        rc_subset_from_clusters(colnames(tab), attr(tab, "km")$cluster,
                                as.character(BiocGenerics::organism(controller()$dff)),
                                label = paste("Megabrowser clusters", controller()$id))
      })
      return(list(rv = rv, subset_out = subset_out, view_request = reactive(view_request())))
    }
  )
}
