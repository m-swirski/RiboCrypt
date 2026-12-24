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
  tabPanel(
    title = "Heatmap", value = "MegaBrowser", icon = icon("table-cells"),  # label per naming contract; value / links unchanged
    megabrowser_layout_assets(),
    div(id = ns("workspace"), class = "mega-workspace",
    # ---- HEAD with floating settings style ----
    browser_ui_settings_style(),
    rc_settings_style(),
    rc_locus_toolbar_page_css(),
    # ---- Locus toolbar + floating settings (sections, rc_settings_layout.R; ids unchanged) ----
    div(class = "rc-locus-toolbar",
      div(class = "rc-tool rc-settings-anchor",
        rc_settings_button(ns),
        rc_settings_panel(ns, hidden = isTRUE(browser_options["hide_settings"] == "TRUE"),
          rc_settings_section("Data", icon_name = "database",
            rc_settings_pair(organism_input_select(c("ALL", genomes), ns),
                             experiment_input_select(experiments, ns, browser_options, "default_experiment_meta")),
            region_view_select(ns, "region_type", "Transcript region"),
            normalization_input_select(ns, choices = normalizations, help_link = "mbrowser"),
            numericInput(ns("min_count"), "Minimum reads per library in the region", min = 0, value = 100)),
          rc_settings_section("Order and groups", icon_name = "arrow-down-wide-short",
            metadata_input_select(ns, metadata, TRUE, label = "Order libraries by"),
            gene_input_select(ns, label = "Order by another gene", id = "other_gene"),
            textInput(ns("ratio_interval"), label = "Order by region ratio (a:b;x:y)", value = NULL),
            uiOutput(ns("ratio_interval_problem")),
            metadata_input_select(ns, metadata, FALSE, label = "Enrichment test on", id = "enrichment_term",
                                  selected = enrichment_test_types[1], add = enrichment_test_types)),
          rc_settings_section("Heatmap", icon_name = "table-cells",
            rc_settings_pair(heatmap_color_select(ns, label = "Colours"),
                             sliderInput(ns("color_mult"), "Colour contrast", min = 1, max = 10, value = 3)),
            sliderInput(ns("kmer"), "Smoothing window (k-mer, nt)", min = 1, max = 20,
                        value = as.numeric(browser_options["default_kmer"])),
            checkboxInput(ns("frame"), label = "Split by reading frame", value = FALSE),
            conditionalPanel(sprintf("input['%s'] == true", ns("frame")),
              tags$small("Red, green and blue: frames 0, 1 and 2 of the selected CDS (else the displayed start; noncoding positions by displayed coordinate). Collapsed translons use each translon's start. Bins pool phases separately; bin width is rounded up to a multiple of 3.")),
            checkboxInput(ns("summary_track"), label = "Summary track on top", value = FALSE),
            conditionalPanel(sprintf("input['%s'] == true", ns("summary_track")),
              frame_type_select(ns, "summary_track_type", "Summary track style"))),
          rc_settings_section("Translons and support", icon_name = "layer-group",
            checkboxInput(ns("add_translon"), "Predicted translons: RiboCrypt (T)", translons),
            checkboxInput(ns("add_translons_transcode"), "Predicted translons: TransCode (TC)", translons_transcode),
            checkboxInput(ns("region_support"), "Mark low-support region cells (x)", TRUE),
            conditionalPanel(sprintf("input['%s'] == true", ns("region_support")),
              rc_settings_pair(numericInput(ns("region_min_coverage"), "Min reads per library", 10, min = 0),
                               numericInput(ns("region_min_libraries"), "Min libraries per group", 3, min = 1, step = 1)))),
          rc_settings_section("Region and annotation", icon_name = "ruler-horizontal",
            rc_settings_pair(numericInput(ns("extendLeaders"), "Extend 5' (nt)", 0),
                             numericInput(ns("extendTrailers"), "Extend 3' (nt)", 0)),
            numericInput(ns("collapsed_introns_width"), "Intron flank kept when collapsed (nt)", introns_width),
            checkboxInput(ns("display_annot"), label = "Gene model track", value = TRUE),
            sequence_flags_setting_ui(ns)),
          tags$div(class = "rc-settings-section", helper_button_redirect_call()))),
      div(class = "rc-tool rc-tool-select", gene_input_select(ns, FALSE, browser_options)),
      div(class = "rc-tool rc-tool-select", tx_input_select(ns, FALSE, all_isoforms, browser_options["default_isoform_meta"])),
      div(class = "rc-tool", megabrowser_draw_button(ns("go"))),
      div(class = "rc-tool rc-tool-switches",
        rc_pretty_switch(ns("viewMode"), "Genomic view", value = viewMode, status = "success", fill = TRUE),
        rc_pretty_switch(ns("other_tx"), "All isoforms", value = full_annotation, status = "success", fill = TRUE),
        rc_pretty_switch(ns("collapsed_introns"), "Collapse introns", value = FALSE, status = "success", fill = TRUE)),
      # rows are grouped by the selection's groups while one is active: k-means only without a selection
      conditionalPanel("!output.subset_active", ns = ns, class = "rc-tool rc-tool-wide",
                       sliderInput(ns("clusters"), "K-means clusters", min = 1, max = 20, value = 5)),
      # daily QA 2026-12-14 D1: the handoff waits (disabled) while the heatmap redraws, so it always sends the drawn set
      # (inst/js/result_pending.js)
      div(class = "rc-tool rc-tool-end", `data-rc-pending-recalc` = ns("myPlotlyPlot"),
        htmltools::singleton(includeScript(system.file("js", "result_pending.js", package = "RiboCrypt"))),
        tagAppendAttributes(actionButton(ns("to_metaloci"), "Meta-loci of this set", icon = icon("align-center"),
          class = "btn-outline-secondary",
          title = "Open the start-codon meta-locus of all coding transcripts with the libraries plotted here"), `data-rc-pending-action` = ""))
    ),
    tags$hr(),
    megabrowser_view_controls(ns),
    # ---- Full Width Main Panel ----
    fluidRow(
      tabsetPanel(id = ns("mb_tabs"), type = "tabs",
                  tabPanel("Heatmap", icon = icon("table-cells"), fluidRow(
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
                            rc_spinner(color = "#0dc5c1")
                        )
                      )
                    )
                  )),
                  tabPanel("Factor enrichment", icon = icon("scale-unbalanced"), tabsetPanel(id = ns("factor_tabs"),
                  tabPanel("Enrichment", icon = icon("chart-bar"), plotlyOutput(outputId = ns("e"))),
                  tabPanel("Group summary", icon = icon("layer-group"),
                           div(class = "mega-layout-controls",
                               downloadButton(ns("download_groups"), "Group summary CSV"),
                               downloadButton(ns("download_membership"), "Library membership CSV")),
                           rc_table_output(ns("group_summary"))),
                  tabPanel("Subset groups", icon = icon("object-group"),
                           tags$p("CDS share = CDS / (leader + CDS) signal per library of the active subset; ",
                                  "difference of medians to the reference group (descriptive). P: per-study differences (studies with libraries in both groups), Wilcoxon signed-rank over studies, BH over groups; given only from 6 such studies."),
                           plotlyOutput(ns("cds_share_plot")),
                           tableOutput(ns("cds_share_stats")),
                           tags$p("Frame share inside the CDS per group (frame 0 = CDS frame; mean over libraries)."),
                           plotlyOutput(ns("group_frame_share"), height = "260px")),
                  tabPanel("Statistics", icon = icon("calculator"),
                           rc_table_output(ns("stats")) %>% rc_spinner(color="#0dc5c1")),
                  tabPanel("Result table", icon = icon("table"),
                           uiOutput(outputId = ns("result_table_controls")),
                           rc_table_output(ns("result_table")) %>%
                             rc_spinner(color="#0dc5c1")))),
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
  # zoom / pan sync of the peer tracks in the browser (megabrowser_client_sync(); was a server round trip per zoom)
  plot <- megabrowser_add_peer_sync(plot, ncol(table()$table), full_range,
                                    c(ns("mb_top_summary"), ns("mb_bottom_gene")), ns("d"))
  addMegabrowserDoubleClickReset(
    plot,
    reset_range = full_range,
    peer_ids = c(ns("mb_top_summary"), ns("mb_bottom_gene")),
    reset_layout = megabrowser_mid_reset_layout(full_range, table()),
    peer_reset_layout = megabrowser_peer_reset_layout(full_range)
  )
}

#' Gene symbol of the plotted transcript (CDS box and x title of the layout options)
#'
#' From the gene list row of the plotted transcript, not the gene input: a preset link plots before the gene
#' box has reported its value, which drew "Position from the  start codon" and a bare "CDS" (2026-12-13).
#' @param tx plotted transcript id; @param genes gene list (column value = transcript, column 2 = gene label)
#' @param gene_input the gene input, fallback when the transcript is not in the list
#' @noRd
megabrowser_gene_symbol <- function(tx, genes, gene_input = NULL) {
  label <- NULL
  if (length(tx) == 1L && is.data.frame(genes) && "value" %in% names(genes) && ncol(genes) >= 2L) {
    hit <- match(tx, genes$value)
    if (!is.na(hit)) label <- as.character(genes[[2]][hit])
  }
  if (!length(label) || !nzchar(label)) label <- gene_input %||% ""
  sub("-.*$", "", as.character(label)[1])
}

#' Rank view sidebar (score, metadata strip, region ratio) instead of the metadata sidebar
#' @noRd
megabrowser_is_rank_sidebar <- function(table) {
  !is.null(attr(table, "rank_view")) && !isTRUE(attr(table, "collapsed_clusters")) &&
    !isTRUE(attr(table, "collapsed_translons"))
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
      # Main plot controller, this code is only run if 'plot' is pressed
      # A press of "go" draws only once the isoform belongs to the open collection (a species change
      # refills the gene list; drawing before crashed with "Empty transcript isoform given"): the press
      # is replayed when the new species' isoform is selected (megabrowser_draw_gate()).
      draw <- megabrowser_draw_gate(input, df, tx, reactive(rv$curval))
      # Inline check of the region-ratio interval before any draw (QA 2026-12-12 r3 #15)
      output$ratio_interval_problem <- renderUI({
        problem <- megabrowser_ratio_interval_problem(input$ratio_interval)
        if (!is.null(problem)) tags$p(class = "rc-note text-danger", role = "alert", problem)
      })
      controller <- reactive(mb_controller_shiny(input, df, gene_name_list, cds, tx)) %>%
        bindCache(browser_controller_cache_version(), input_to_list(input)) %>%
        bindEvent(draw(), ignoreInit = FALSE, ignoreNULL = TRUE)
      # Link state (megabrowser_link_state.R): draw-time controls as they were when the shown result was drawn, and the
      # paper preset that is the base of the link (set by the preset button or by a link, cleared by Fig. 2D)
      # page defaults of the link controls (kmer, Genomic view, intron flank, All isoforms: app options)
      link_kmer <- megabrowser_link_page_defaults(browser_options)
      drawn_controls <- reactive(c(megabrowser_link_values(input, link_kmer)[megabrowser_link_draw_keys()],
                                   list(min_count = input$min_count))) %>%
        bindEvent(draw(), ignoreInit = FALSE, ignoreNULL = TRUE)
      link_preset <- reactiveVal(NULL)
      # The selection as it was at the last draw (Håkon 2026-12-13): the heatmap draws only on Update plot (or a
      # link / preset that presses it). A selection, collection or species changed elsewhere (Selection page)
      # must not read the libraries again or redraw while the user is in another mode; it takes effect on the
      # next draw (the arrival line says the settings changed). live_subset stays for the preset notice.
      live_subset <- subset
      drawn_subset <- reactive(live_subset()) %>% bindEvent(draw(), ignoreInit = FALSE, ignoreNULL = TRUE)
      # Libraries to read: with a subset only its libraries of this collection (the ATF4 showcase reads
      # 14 columns instead of all ~5,400 and skips k-means over the whole collection); NULL = all.
      read_runs <- reactive(megabrowser_read_runs(live_subset(), tryCatch(runIDs(df()), error = function(e) NULL))) %>%
        bindEvent(draw(), ignoreInit = FALSE, ignoreNULL = TRUE)
      if (rc_async_enabled()) {
        # Async table (megabrowser_async.R): computed in the worker pool, "latest click wins"; the draw-time values
        # below move on together with the table, so the previous heatmap stays (dimmed) until the new one arrives
        mb_async <- megabrowser_async_table(session, draw, controller, read_runs, drawn_subset, drawn_controls, metadata,
                                            gene_label = function() rc_context_gene_label(input$gene) %||% "")
        controller <- mb_async$controller
        read_runs <- mb_async$read_runs
        read_runs_key <- mb_async$read_runs_key
        drawn_subset <- mb_async$drawn_subset
        drawn_controls <- mb_async$drawn_controls
        table_all <- mb_async$table_all
        table_value <- mb_async$table_value
      } else {
      read_runs_key <- reactive(if (is.null(read_runs())) "all" else rc_product_runs_digest(read_runs()))
      # Table
      table_all <- reactive(compute_collection_table_shiny(controller, metadata = metadata, runs = read_runs())) %>%
        bindCache(controller()$table_hash, read_runs_key()) %>%
        bindEvent(controller()$table_hash, read_runs_key(), ignoreInit = FALSE, ignoreNULL = TRUE)
      table_value <- table_all
      }
      # phase 3 T2 (rc_defaults.R): draw on arrival when cheap, else ask; state / loading / dropped lines
      rc_megabrowser_arrival_server(input, output, session, df, live_subset, request, table_all, function() table(),
                                    drawn_subset = drawn_subset)
      # The arrival line owns the empty / failed message (one scoped state, QA 2026-12-12 r3 #11):
      # downstream panels go blank instead of each repeating the same validation text.
      # (table_value: a repeated draw of the same table invalidates nothing downstream, async; the arrival line above
      # reads table_all, which fires for every draw)
      table_shown <- reactive(megabrowser_quiet_failure(table_value()))
      # User-defined subset (app v2): restrict + group rows; NULL keeps the full table.
      active_subset <- reactive({
        s <- drawn_subset()
        if (is.null(s)) return(NULL)
        rc_subset_restrict(s, colnames(table_shown()$table))
      })
      # Row grouping follows the selection's libraries, group names and group order (hash is order free);
      # colours only change the drawn group lines / labels (subset_colour_key).
      # Rank view options (View options drawer; megabrowser_rank_view.R). Text inputs are debounced; the keys
      # are "" while an option is off, so the cache keys of the default view are unchanged; an edit that changes no key
      # (an option that is off) changes nothing downstream (megabrowser_stable_rank_options()).
      rank_options <- megabrowser_stable_rank_options(shiny::debounce(reactive(megabrowser_rank_options(input)), 600))
      metadata_plus <- reactive(megabrowser_metadata_plus(metadata, tryCatch(megabrowser_library_columns(df()), error = function(e) NULL)))
      rank_counts <- reactive(megabrowser_subset_counts(controller()$table_path, colnames(table_shown()$table))) %>%
        bindCache(controller()$table_hash, read_runs_key(), "rank_counts")
      subset_order_key <- reactive({
        key <- if (is.null(active_subset())) "none" else paste(rc_subset_order_key(active_subset()), input$subset_order, sep = ":")
        if (nzchar(rank_options()$table_key)) paste(key, rank_options()$table_key, sep = ":") else key
      })
      megabrowser_rank_server(input, session, df, metadata_plus, controller, gene_name_list, id,
                              go_to_locus = function(locus) go_to_locus(locus), selection = function() live_subset())
      subset_colours <- reactive(if (is.null(active_subset())) NULL else rc_subset_group_colours(active_subset()))
      subset_colour_key <- reactive(if (is.null(subset_colours())) "none" else paste(subset_colours(), collapse = ""))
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
      table_cached <- reactive({
        base <- if (is.null(active_subset())) table_shown() else
          # the full subset (not active_subset()): its runs missing from the table are counted as hidden
          megabrowser_subset_table(table_shown(), drawn_subset(), input$subset_order, cds_share())
        # rank view (megabrowser_rank_view.R; unchanged when "Rank libraries by" is off)
        megabrowser_rank_apply(base, rank_options(), metadata_plus(),
                               counts = if (!is.null(rank_options()$rank_by) && !is.null(rank_options()$window)) rank_counts(),
                               min_count = controller()$min_count)
      }) %>% bindCache(controller()$table_hash, subset_order_key())
      # Without a selection and without ranking the table is table_shown() itself: not stored again under another key
      # (the app cache sizes every entry, so the same 65-110 MB object counted 2-3 times and evicted Tracks entries)
      table <- reactive(if (megabrowser_table_passthrough(active_subset(), rank_options())) table_shown() else table_cached())
      relative_reference <- reactive({
        groups <- attr(table()$table, "subset_groups")
        if (!isTRUE(input$relative_reference) || is.null(groups)) return("")
        if (isTruthy(input$reference_group) && input$reference_group %in% groups) input$reference_group else groups[1]
      })
      subset_key <- reactive({
        key <- paste(subset_order_key(), relative_reference(), sep = ":")
        if (nzchar(rank_options()$fc_key)) paste(key, rank_options()$fc_key, sep = ":") else key
      })
      window_key <- reactive(rank_options()$window_key)
      # QA7 H09-H13: name every View options value that is ignored or clamped, with the value used instead
      rank_issues <- reactive({
        o <- rank_options()
        npos <- if (!is.null(o$rank_by) || isTRUE(o$fc)) tryCatch(nrow(rank_counts()), error = function(e) NULL)
        megabrowser_rank_issues(input, npos)
      })
      rank_issues_sent <- rc_output_memory()
      output$rank_issues <- renderUI({
        rc_output_begin(rank_issues_sent)
        issues <- rank_issues()
        rc_output_changed(rank_issues_sent, if (!length(issues)) NULL else
          div(class = "alert alert-warning mega-rank-issues", role = "alert",
              tags$strong("View options not applied as typed:"), tags$ul(lapply(issues, tags$li))))
      })
      observeEvent(rank_issues(), {
        if (length(rank_issues())) showNotification(paste(rank_issues(), collapse = " "), type = "warning", duration = 8)
      }, ignoreInit = TRUE)
      # QA7 H08: the minimum read count cannot be negative (the controller uses 0): show the value used
      observeEvent(input$min_count, {
        v <- suppressWarnings(as.numeric(input$min_count))
        if (length(v) == 1L && !is.na(v) && v < 0) {
          updateNumericInput(session, "min_count", value = 0)
          showNotification(sprintf("Minimum reads per library cannot be negative (%s): using 0.", format(v)), type = "warning")
        }
      })
      # Layout options (megabrowser_rank_view.R): what the heatmap and its top track need to draw them
      layout_info <- reactive({
        layout <- rank_options()$layout
        shown <- display_table()$table
        view <- attr(shown, "rank_view")
        cds <- megabrowser_cds_bounds(controller()$display_region, controller()$annotation, controller()$id)
        gene <- megabrowser_gene_symbol(controller()$id, isolate(gene_name_list()), isolate(input$gene))
        boxes <- if (isTRUE(layout$model_top)) megabrowser_model_boxes(layout$model_regions, cds, paste(gene, "CDS"))
        full <- megabrowser_reset_range_shiny(controller, table)
        window <- rank_options()$window
        runs <- colnames(table()$table)
        list(libraries = length(runs), studies = data.table::uniqueN(metadata$BioProject[match(runs, metadata$Run)]),
             column = view$column, label = view$label, cds = cds, gene = gene, boxes = boxes, guides = attr(boxes, "guides"),
             x_range = if (is.null(window)) full else c(window[1] - 0.5, window[2] + 0.5),
             margins = megabrowser_layout_margins(layout, !is.null(megabrowser_rank_axis(shown))))
      })
      observe(shinyjs::toggleClass("workspace", "mega-paper-layout", condition = isTRUE(rank_options()$layout$below)))
      # Paper preset: the Methods definitions of "Megabrowser stratified by condition" (Fig. 2D).
      observeEvent(input$paper_preset, {
        # QA7-H04: the full state, Fig. 6C-only controls (ranking, anchor fold change, position bin) reset
        megabrowser_apply_preset_state(session, megabrowser_preset_state("fig2d"))
        link_preset(NULL)
        showNotification("Fig. 2D settings set: press Update plot to redraw.", type = "message")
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
        display <- attr(table()$table, "subset_groups")  # selection groups: list them in the selection's order
        if (!is.null(display) && setequal(display, names(groups))) groups <- groups[display]
        labels <- paste0(names(groups), " (", format(lengths(groups), big.mark = ","), " libraries)")
        # QA7 H02: a redraw keeps the visible-group filter; groups that no longer exist are named, not dropped silently
        current <- isolate(input$visible_groups)
        kept <- intersect(current, names(groups))
        lost <- setdiff(current, names(groups))
        if (length(lost)) showNotification(sprintf("Visible groups no longer in the result: %s. %s", paste(lost, collapse = ", "),
          if (length(kept)) "The other selected groups stay visible." else "All groups are shown."), type = "warning", duration = 8)
        updateSelectizeInput(session, "visible_groups", choices = stats::setNames(names(groups), labels),
                             selected = kept, server = TRUE)
      })
      translon_workspace <- megabrowser_translon_workspace(controller, table)
      view_table <- reactive({
        if (!isTRUE(input$collapsed_translons)) return(table()$table)
        megabrowser_translon_display(table()$table, translon_workspace$raw(), translon_workspace$regions())
      })
      display_compute <- function() {
        view <- view_table()
        if (nzchar(relative_reference())) view <- megabrowser_relative_to_reference(view, relative_reference(), subset_counts())
        o <- rank_options()   # fold change against anchors (off by default)
        if (isTRUE(o$fc)) view <- megabrowser_anchor_fold_change(view, rank_counts(),
                                                                 megabrowser_anchor_in_region(o$anchor, nrow(rank_counts())), o$reference, o$bin,
                                                                 o$smooth, o$clip, o$window)
        focused <- megabrowser_focused_display(view, grouped_metadata()$meta, selected_groups())
        if (!isTRUE(input$collapsed_clusters)) return(focused)
        collapsed <- megabrowser_collapsed_display(focused$table, focused$meta)
        if (isTRUE(input$collapsed_translons)) megabrowser_translon_cluster_score(collapsed) else collapsed
      }
      display_cached <- reactive(display_compute()) %>%
        bindCache(controller()$table_hash, controller()$enrichment_term, isTRUE(input$collapsed_clusters),
          isTRUE(input$collapsed_translons), translon_workspace$custom(), selected_groups(), subset_key())
      # Plain view (no selection / ranking / focus / collapse / reference / fold change): only a small list around the
      # table that is already in the cache, so it is not stored again (megabrowser_display_passthrough())
      display_table <- reactive(if (megabrowser_display_passthrough(rank_options(), relative_reference(), selected_groups(),
                                                                  isTRUE(input$collapsed_clusters), isTRUE(input$collapsed_translons)))
        display_compute() else display_cached())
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
        # the plot reads the current colour inputs (mb_plot_object_shiny()), so they are part of the key: otherwise a
        # colour changed without Plot was stored under the key of the controller's colours (app-wide cache)
        bindCache(controller()$table_plot_hash, controller()$enrichment_term, isTRUE(input$collapsed_clusters),
          isTRUE(input$collapsed_translons), translon_workspace$custom(), selected_groups(), subset_key(),
          isolate(input$heatmap_color), isolate(input$color_mult)) %>%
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
        profiles <- if (isTRUE(rank_options()$fc)) attr(display_table()$table, "anchor_profiles")
        if (!is.null(profiles)) return(megabrowser_anchor_profile_plot(profiles, megabrowser_reset_range_shiny(controller, table),
                                                                       dark = isTRUE(rank_options()$layout$profile_dark)))
        if (!is.null(active_subset())) return(megabrowser_group_profile_plot(
          megabrowser_group_profiles(table()$table), megabrowser_reset_range_shiny(controller, table), subset_colours()))
        summary_track_allsamples(
          attr(table()$table, "summary_cov"),
          template = templates$cov_panel_columns_plotly
        )
      }) %>%
        bindCache(controller()$table_hash, isTRUE(input$collapsed_translons), translon_workspace$custom(), subset_order_key(),
                  subset_colour_key(), rank_options()$fc_key, isTRUE(rank_options()$layout$profile_dark))

      mb_mid_plot <- reactive(mb_mid_plot_shiny(plot_object())) %>%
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
        p <- megabrowser_mid_reset_plot(mb_mid_plot(), controller, display_table, ns)
        p <- megabrowser_window_plot(p, rank_options()$window)
        p <- megabrowser_layout_mid(p, rank_options()$layout, layout_info())
        megabrowser_support_plot(p, view_table(), display_table(), grouped_metadata()$meta, input)
      }) %>%
        bindCache(controller()$table_plot_hash, controller()$enrichment_term,
                  isTRUE(input$collapsed_clusters), isTRUE(input$collapsed_translons),
                  translon_workspace$custom(), selected_groups(), subset_key(), input$region_support,
                  input$region_min_coverage, input$region_min_libraries, ns("myPlotlyPlot"), window_key()) %>%
        bindEvent(plot_object(), input$region_support, input$region_min_coverage, input$region_min_libraries,
                  ignoreInit = FALSE, ignoreNULL = TRUE)

      output$mb_top_summary <- renderPlotly({
        p <- megabrowser_window_plot(megabrowser_peer_reset_plot(
          mb_top_plot(), controller, display_table,
          c(ns("myPlotlyPlot"), ns("mb_bottom_gene"))
        ), rank_options()$window)
        mb_peer_plot_events(megabrowser_layout_top(p, rank_options()$layout, layout_info(), layout_info()$boxes))
      }) %>%
        bindCache(controller()$table_hash, isTRUE(input$collapsed_translons), translon_workspace$custom(), subset_order_key(),
                  subset_colour_key(), rank_options()$fc_key, window_key()) %>%
        bindEvent(mb_top_plot(), ignoreInit = FALSE, ignoreNULL = TRUE)

      output$mb_bottom_gene <- renderPlotly({
        mb_peer_plot_events(megabrowser_window_plot(megabrowser_peer_reset_plot(
          mb_bottom_plot(), controller, display_table,
          c(ns("myPlotlyPlot"), ns("mb_top_summary"))
        ), rank_options()$window))
      }) %>%
        bindCache(controller()$table_hash, isTRUE(input$collapsed_translons), translon_workspace$custom(),
                  flags_key(), window_key()) %>%
        bindEvent(mb_bottom_plot(), ignoreInit = FALSE, ignoreNULL = TRUE)

      # The plot containers are sent as soon as a plot is coming (Plot pressed, or a megabrowser request
      # arrived), not after the first heatmap was computed: the client then binds the outputs while the
      # table is built, and the heatmap is sent in the same flush (was: one more round trip + flush after
      # the table, ~0.3-0.5 s on the first plot of a session).
      # (The static ComplexHeatmap view was retired 2026-12-03: the interactive heatmap is the only
      # renderer, and an old input or URL value plotType=ggplot2 is ignored.)
      plot_ui_ready <- reactiveVal(FALSE)
      plot_coming <- function() plot_ui_ready(TRUE)
      observeEvent(plot_object(), plot_coming())
      observeEvent(input$go, plot_coming(), ignoreInit = TRUE)
      output$c <- renderUI({
        req(plot_ui_ready())
        renderMegabrowser(ns, height = "var(--mega-height, 700px)")
      })

      # Additional plots and tables
      pending_enrichment <- reactiveVal(NULL)
      observeEvent(input$fig6c_preset, {
        link_preset("fig6c_v1")
        pending_enrichment(list(value = megabrowser_fig6c_preset()$view$enrichment_metadata, until = Sys.time() + 30))
      }, priority = 10)
      observeEvent(table(), {
        choices <- c("Grouping" = "grouping", stats::setNames(names(metadata_plus()), names(metadata_plus())))
        # value set by a preset: its column may not be listed yet, and the tables the preset draws arrive before the
        # browser has reported the new value, so it is kept for a short time instead of being read back from the input
        pending <- isolate(pending_enrichment())
        if (!is.null(pending) && Sys.time() > pending$until) pending <- pending_enrichment(NULL)
        selected <- if (!is.null(pending) && pending$value %in% choices) pending$value else isolate(input$enrichment_metadata)
        if (is.null(selected) || !selected %in% choices) selected <- "grouping"
        # the box already lists these choices (sent before in this session) with this value: no update. A server-side
        # selectize update empties the box for a moment, and the empty value redrew the rank sidebar twice (to the
        # default grouping and back) after every Fig. 6C draw.
        if (megabrowser_enrichment_choices_sent(session, choices) && identical(isolate(input$enrichment_metadata), selected)) return()
        megabrowser_update_enrichment(session, choices, selected)
      })
      enrichment_field <- reactive({
        value <- input$enrichment_metadata
        if (isTruthy(value)) value else "grouping"
      })
      meta_and_clusters <- reactive(megabrowser_metadata_enrichment(
        grouped_metadata(), metadata_plus(), enrichment_field())) %>%
        bindCache(controller()$table_hash, controller()$enrichment_term, enrichment_field(), subset_order_key())

      # The class lets the rank sidebar's strip headers draw above its plot area. Set by an observer, not inside
      # output$d: that output is cached (bindCache), and a cache hit (e.g. the Fig. 6C preset link after the same
      # view was drawn once) skips its body, so the class stayed off and the headers were clipped (2026-12-13).
      observe(shinyjs::toggleClass("workspace", "mega-rank-sidebar", condition = megabrowser_is_rank_sidebar(display_table()$table)))
      output$d <- renderPlotly({
        shown <- display_table()
        rank_sidebar <- megabrowser_is_rank_sidebar(shown$table)
        if (rank_sidebar) {  # rank view: score, the Enrichment metadata column and the region ratio on the heatmap's row axis
          field <- enrichment_field()
          strip <- if (!identical(field, "grouping") && field %in% names(metadata_plus()) && !is.numeric(metadata_plus()[[field]]))
            stats::setNames(metadata_plus()[[field]], metadata_plus()$Run)
          regions <- rank_options()$ratio
          ratio <- if (!is.null(regions)) megabrowser_region_ratio(rank_counts(), regions[[1]], regions[[2]])
          stats <- if (!is.null(ratio) && isTRUE(rank_options()$layout$stats)) {   # over all ranked libraries, not only the visible groups
            runs <- colnames(table()$table)
            megabrowser_rank_stats(table()$metadata_field[runs], ratio[runs], metadata$BioProject[match(runs, metadata$Run)])
          }
          return(mb_peer_plot_events(rc_plotly_slim(megabrowser_rank_sidebar_plotly(shown$meta, shown$table, strip, megabrowser_score_label(field), ratio,
            megabrowser_ratio_label(regions, megabrowser_fig6c_preset(), controller()$id), stats = stats))))
        }
        mb_peer_plot_events(rc_plotly_slim(allsamples_sidebar_plotly(display_table()$meta, templates = templates,  # no second copy of the per-library text
                                                 group_colours = subset_colours())))
      }) %>%
        bindCache(controller()$table_hash, controller()$enrichment_term, isTRUE(input$collapsed_clusters), selected_groups(),
                  subset_key(), subset_colour_key(), rank_options()$side_key,
                  if (nzchar(rank_options()$table_key)) enrichment_field() else "") %>%
        bindEvent(display_table(), rank_options()$side_key, if (nzchar(rank_options()$table_key)) enrichment_field() else "",
                  ignoreInit = FALSE,
                  ignoreNULL = TRUE)
      output$e <- renderPlotly(allsamples_enrich_bar_plotly(meta_and_clusters()$enrich_dt)) %>%
        bindCache(controller()$table_hash, controller()$enrichment_term, enrichment_field(), subset_order_key()) %>%
        bindEvent(meta_and_clusters(),
                  ignoreInit = FALSE,
                  ignoreNULL = TRUE)

      output$stats <- rc_render_table(allsamples_meta_stats_shiny(meta_and_clusters()$enrich_dt)) %>%
        bindEvent(meta_and_clusters(),
                  ignoreInit = FALSE,
                  ignoreNULL = TRUE)

      subset_groups_runs <- reactive({  # selection order (row_order_list is bottom-up)
        groups <- attr(table()$table, "row_order_list")
        req(!is.null(names(groups)))
        display <- attr(table()$table, "subset_groups")
        if (!is.null(display) && setequal(display, names(groups))) groups <- groups[display]
        lapply(groups, function(i) colnames(table()$table)[i])
      })
      output$cds_share_plot <- renderPlotly({
        share <- cds_share()
        validate(need(!is.null(share), "CDS share needs a coding transcript with a displayed leader."))
        megabrowser_cds_share_plot(share, subset_groups_runs(), subset_colours())
      })
      output$cds_share_stats <- renderTable({
        share <- req(cds_share())
        reference <- if (isTRUE(input$reference_group %in% names(subset_groups_runs()))) input$reference_group else
          names(subset_groups_runs())[1]
        megabrowser_cds_share_stats(share, subset_groups_runs(), reference,
                                    study = megabrowser_run_studies(grouped_metadata()$meta, names(share)))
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
      # input$mb_click (megabrowser_layout.js): a single click only, after the double-click window, so a
      # double-click (zoom reset) opens no dialog and a click opens exactly one.
      observeEvent(input$mb_click, {
        run <- megabrowser_clicked_library(input$mb_click, display_table()$table)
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
        rc_emit_view_request(view_request, rc_view_request("single_locus", rc_subset(list(Library = clicked_library()), organism, label = clicked_library()),
                                     locus = controller()$id, target = "browser"))
      })
      observeEvent(input$to_metaloci, {
        locus <- if (isTruthy(input$tx)) input$tx else NULL
        # daily QA 2026-12-13 02: the libraries plotted here (minimum reads, ranking, visible groups), in the selection's
        # groups; the full selection when all of it is plotted
        cols <- tryCatch(colnames(table()$table), error = function(e) character())
        shown <- tryCatch(selected_groups(), error = function(e) character())
        if (length(cols) && length(shown)) {
          g <- megabrowser_display_groups(grouped_metadata()$meta, cols)
          cols <- cols[unlist(g[intersect(shown, names(g))], use.names = FALSE)]
        }
        h <- rc_handoff_plotted_subset(drawn_subset(), cols, tryCatch(runIDs(df()), error = function(e) cols),
                                       as.character(BiocGenerics::organism(controller()$dff)))
        # daily QA 2026-12-14 D1: the same set handed off again (back to Heatmap, click again) must navigate again
        rc_emit_view_request(view_request, rc_view_request("meta_loci", h$subset, locus = locus,
                                                           locus_set = list(source = "stored", id = "TIS")))
        # daily QA 2026-12-14 D1: acknowledge after the flush that sends the tab switch and the cohort to Meta-loci, not
        # at the click (a notification is sent at once, the navigation only when the flush completes)
        if (!is.null(h$note)) session$onFlushed(function() showNotification(h$note, type = "message", duration = 8, session = session), once = TRUE)
      })
      observeEvent(request(), {
        r <- request()
        req(is_rc_view_request(r), r$level == "single_locus", identical(r$target, "megabrowser"))
        # phase 3 T2: an unknown gene in a link shows the default gene with a notice (was: blank page)
        locus <- rc_request_locus_or_default(r, gene_name_list(), browser_options,
                                             tryCatch(as.character(BiocGenerics::organism(df())), error = function(e) NULL))
        if (is.null(locus)) {
          showNotification(paste("Locus not found in this collection:", r$locus$id), type = "warning")
          req(FALSE)
        }
        if (isTRUE(locus$fallback)) showNotification(locus$notice, type = "warning", duration = 8)
        # a mode switch (Tracks -> Heatmap) only carries the locus: no draw until Update plot (Håkon 2026-12-13)
        if (isFALSE(attr(r, "draw"))) return(go_to_locus(locus, draw = FALSE))
        # QA7-F6-A + daily QA 2026-12-13 01: the link's paper preset (preset=fig6c_v1) and its overrides (hv=): the
        # full control state (base + overrides), then plot after it arrived
        preset <- megabrowser_link_decode(r, link_kmer)
        if (!is.null(preset)) {
          link_preset(preset$preset)
          megabrowser_apply_preset_state(session, preset)
          # the rank choices may not be listed yet on a fresh page: send them with the value
          updateSelectizeInput(session, "rank_by", selected = preset$view$rank_by,
                               choices = c("Off (clusters / metadata order)" = "", megabrowser_rank_choices(metadata_plus())))
          if (identical(preset$preset, "fig6c_v1") && identical(preset$view$rank_by, megabrowser_fig6c_preset()$view$rank_by))
            pending_enrichment(list(value = megabrowser_fig6c_preset()$view$enrichment_metadata, until = Sys.time() + 30))
          min_reads <- megabrowser_request_min_reads(r)
          if (!is.null(min_reads)) updateNumericInput(session, "min_count", value = min_reads)
          # link audit 2026-12-16: after the draw, the drawn controls are compared with the link's; a control that did
          # not apply is reported (never shown as a successful restore)
          want <- c(preset$settings, preset$view)
          if (!is.null(min_reads)) want$min_count <- min_reads
          return(megabrowser_when_inputs(input, megabrowser_link_expected(preset, min_reads), function(ok, missing) {
            link_check(list(want = want))
            go_to_locus(locus)
          }))
        }
        # QA-08: the link's minimum reads per library; the numeric input reaches the server debounced,
        # so the plot waits for it
        min_reads <- megabrowser_request_min_reads(r)
        if (!is.null(min_reads) && !identical(as.numeric(isolate(input$min_count)), min_reads)) {
          updateNumericInput(session, "min_count", value = min_reads)
          # plot once the value is back from the browser (read-back, not a fixed delay)
          megabrowser_when_inputs(input, list(min_count = min_reads), function(ok) go_to_locus(locus))
        } else go_to_locus(locus)
      })
      # Read-back of a link's state against the drawn result (link audit 2026-12-16, rule 2): armed by a link request,
      # checked once at the next draw
      link_check <- reactiveVal(NULL)
      observeEvent(drawn_controls(), {
        chk <- link_check()
        req(chk)
        link_check(NULL)
        parts <- megabrowser_link_check_split(chk$want, link_kmer)
        bad <- megabrowser_link_mismatch(parts$draw, drawn_controls())
        # display controls act on the shown result as they arrive: checked for up to 20 s
        until <- Sys.time() + 20
        obs <- NULL
        obs <- observe({
          invalidateLater(500)
          miss <- megabrowser_link_mismatch(parts$display, megabrowser_link_values(input, link_kmer))
          if (length(miss) && Sys.time() < until) return()
          obs$destroy()
          msg <- megabrowser_link_mismatch_message(c(bad, miss))
          if (!is.null(msg)) showNotification(msg, type = "warning", duration = 15)
        })
      })  # not ignoreInit: a link's draw is often the first draw of the session
      # Select a gene / isoform (list(gene, tx)) and plot it: used by incoming requests and the Fig. 6C preset.
      # draw = FALSE selects it only (Tracks -> Heatmap mode switch): the user presses Update plot.
      go_to_locus <- function(locus, draw = TRUE) {
        if (draw) plot_coming()
        locus$draw <- draw
        press <- function() if (isTRUE(locus$draw)) shinyjs::click("go")
        start <- megabrowser_request_start(isolate(input$gene), isolate(input$tx), locus)
        if (start == "plot") { pending_locus(NULL); press(); return() }
        if (start == "tx") {
          locus$until <- Sys.time() + 15
          pending_locus(locus)  # the isoform observer plots once it is selected (megabrowser_pending_locus_step())
          tx_update_select_isolated(locus$gene, gene_name_list(), selected = locus$tx, page = id)
          return()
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
        # fallback for a request that changes neither gene nor isoform; never plots with another (or an empty)
        # isoform (phase 3 T2: a fixed delay drew "Empty transcript isoform given" on a busy server)
        shinyjs::delay(900, isolate(if (!is.null(pending_locus()) && identical(input$tx, locus$tx)) {
          pending_locus(NULL); press() }))
      }
      pending_locus <- reactiveVal(NULL)
      observeEvent(list(input$gene, input$tx), {
        p <- pending_locus()
        req(p)
        step <- megabrowser_pending_locus_step(p, input$gene, input$tx)
        if (step == "expired") return(pending_locus(NULL))
        if (step == "apply") tx_update_select_isolated(p$gene, gene_name_list(), selected = p$tx, page = id)
        # plot once the isoform is still the requested one a moment later (late resets of the init round)
        if (step == "plot") shinyjs::delay(megabrowser_request_settle_ms(), isolate({
          if (!is.null(pending_locus()) && identical(input$tx, p$tx)) {
            pending_locus(NULL)
            if (!isFALSE(p$draw)) shinyjs::click("go")
          }
        }))
      }, ignoreInit = TRUE)
      # K-means clusters as an rc_subset, offered to the Observatory subset builder (round trip).
      subset_out <- reactive({
        tab <- table_shown()$table
        if (!is.null(active_subset()) || isTRUE(attr(tab, "clusters") < 2)) return(NULL)
        rc_subset_from_clusters(colnames(tab), attr(tab, "km")$cluster,
                                as.character(BiocGenerics::organism(controller()$dff)),
                                label = paste("Megabrowser clusters", controller()$id))
      })
      # QA7-F6-A + daily QA 2026-12-13 01: the share link of the plotted (committed) transcript: draw-time controls of
      # that result, display controls as shown, written as the preset base + overrides
      current_view <- reactive({
        tx <- tryCatch(controller()$id, error = function(e) NULL)
        if (!is.character(tx) || length(tx) != 1L || !nzchar(tx)) return(NULL)
        drawn <- drawn_controls()
        values <- utils::modifyList(megabrowser_link_values(input, link_kmer), drawn[setdiff(names(drawn), "min_count")])
        enc <- megabrowser_link_encode(values, link_preset(), link_kmer)
        settings <- megabrowser_share_settings(drawn$min_count, enc$preset)
        if (!is.null(enc$hv)) settings$hv <- enc$hv
        rc_view_request("single_locus", tryCatch(drawn_subset(), error = function(e) NULL), locus = tx, target = "megabrowser", settings = settings)
      })
      return(list(rv = rv, subset_out = subset_out, view_request = reactive(view_request()), current_view = current_view))
    }
  )
}
