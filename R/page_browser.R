browser_ui_shared <- function(id, browser_options, gene_names_init = NULL,
                              all_exp = NULL, libs = NULL,
                              label = "browser",
                              title = "browser",
                              value = title,
                              icon_name = "chart-line",
                              include_global_init = TRUE,
                              include_browser_sources = TRUE,
                              include_library_controls = TRUE,
                              include_download_button = TRUE,
                              include_aux_outputs = TRUE,
                              main_plot_output_id = "c",
                              main_plot_height = "550px") {
  browser_option <- function(name, default = "") {
    value <- browser_options[name]
    if (is.null(value) || length(value) == 0 || is.na(value)) default else value[[1]]
  }

  ns <- NS(id)
  genomes <- if (include_browser_sources) unique(all_exp$organism) else character()
  experiments <- if (include_browser_sources) all_exp$name else character()
  all_isoforms <- if (is.null(gene_names_init)) {
    data.frame(label = character(), stringsAsFactors = FALSE)
  } else {
    subset(gene_names_init, label == browser_options["default_gene"])
  }
  init_libs <- if (include_library_controls) {
    unlist(strsplit(browser_option("default_libs"), "\\|"))
  } else {
    character()
  }
  viewMode <- identical(browser_option("default_view_mode", "tx"), "genomic")
  introns_width <- suppressWarnings(as.numeric(browser_option("collapsed_introns_width", "100")))
  if (is.na(introns_width)) introns_width <- 100
  full_annotation <- isTRUE(as.logical(browser_option("full_annotation", "FALSE")))
  translons <- isTRUE(as.logical(browser_option("translons", "FALSE")))
  translons_transcode <- isTRUE(as.logical(browser_option("translons_transcode", "FALSE")))
  browser_tab_children <- list(
    if (include_global_init) shinyjs::useShinyjs(),
    if (include_global_init) rclipboardSetup(),
    if (include_global_init) tags$head(includeHTML(system.file("google_analytics_html", "google_analytics.html", package = "RiboCrypt"))),
    tags$script(HTML(sprintf("
      (function() {
      function rcSendUserAgent() {
        Shiny.setInputValue('%s', navigator.userAgent, {priority: 'event'});
      }
      $(document).on('shiny:connected', rcSendUserAgent);
      if (window.Shiny && Shiny.shinyapp && Shiny.shinyapp.$socket &&
          Shiny.shinyapp.$socket.readyState === 1) rcSendUserAgent();
      })();
    ", ns("js_user_agent")))),
    # ---- HEAD with floating settings style ----
    browser_ui_settings_style(),
    rc_settings_style(),
    rc_locus_toolbar_page_css(),
    # ---- Locus toolbar + floating settings (sections, rc_settings_layout.R; ids unchanged) ----
    div(class = "rc-locus-toolbar",
      div(class = "rc-tool rc-settings-anchor",
        rc_settings_button(ns),
        rc_settings_panel(ns, hidden = browser_option("hide_settings", "TRUE") == "TRUE",
          if (include_browser_sources || include_library_controls) rc_settings_section("Data", icon_name = "database",
            if (include_browser_sources) rc_settings_pair(organism_input_select(c("ALL", genomes), ns),
                                                          experiment_input_select(experiments, ns, browser_options)),
            if (include_library_controls) tags$div(class = "rc-settings-libs",
              library_input_select(ns, TRUE, libs, init_libs),
              actionButton(ns("select_all_btn"), "All libraries", icon = icon("check"),
                           class = "btn btn-sm btn-outline-secondary", title = "Select all libraries")),
            if (include_library_controls) tagList(
              rc_pretty_switch(ns("unique_align"), "Unique mappers only", value = FALSE, status = "success", fill = TRUE),
              rc_pretty_switch(ns("dual_mappers"), "Unique + all mappers (both)", value = FALSE, status = "success", fill = TRUE),
              # With a selection made in Select, Tracks draws one track per selection group (selection_tracks_routing.R)
              checkboxInput(ns("use_selection"), "Draw the active selection (one track per group)", TRUE))),
          rc_settings_section("Coverage display", icon_name = "chart-column",
            radioButtons(ns("display_mode"), "Frames and smoothing",
              choices = c("Automatic" = "dynamic", "Manual" = "manual"),
              selected = browser_option("default_display_mode", "dynamic"), inline = TRUE),
            conditionalPanel(sprintf("input['%s'] == 'dynamic'", ns("display_mode")),
              tags$small("Adapts to the visible region: > 10,000 nt lines (k = 9), 501-10,000 nt area (k = 9), ≤ 500 nt columns (k = 1)."),
              textOutput(ns("dynamic_display_status"))),
            conditionalPanel(sprintf("input['%s'] == 'manual'", ns("display_mode")),
              frame_type_select(ns, label = "Track style", selected = browser_option("default_frame_type", "columns")),
              sliderInput(ns("kmer"), "Smoothing window (k-mer, nt)", min = 1, max = 20,
                          value = as.numeric(browser_option("default_kmer", "1")))),
            checkboxInput(ns("withFrames"), "Colour by reading frame", TRUE),
            rc_settings_pair(
              selectizeInput(ns("colors"), "Frame colours", choices = c("Default" = "R", "Colour-blind safe" = "Color_blind")),
              frame_subsetter_select(ns, label = "Show frames")),
            checkboxInput(ns("summary_track"), "Summary track on top (all libraries)", FALSE),
            conditionalPanel(sprintf("input['%s'] == true", ns("summary_track")),
              frame_type_select(ns, "summary_track_type", "Summary track style"))),
          rc_settings_section("Y axis", icon_name = "arrows-up-down",
            textInput(ns("y_range"), "Range (auto, max or min:max)", "auto"),
            checkboxInput(ns("local_y_max"), "Rescale to the visible region on zoom", TRUE),
            checkboxInput(ns("log_scale"), "Log scale (coverage)", FALSE),
            checkboxInput(ns("log_scale_protein"), "Log scale (protein structure track)", FALSE)),
          rc_settings_section("Region", icon_name = "ruler-horizontal",
            rc_settings_pair(numericInput(ns("extendLeaders"), "Extend 5' (nt)", 0),
                             numericInput(ns("extendTrailers"), "Extend 3' (nt)", 0)),
            numericInput(ns("collapsed_introns_width"), "Intron flank kept when collapsed (nt)", introns_width),
            textInput(ns("genomic_region"), "Genomic region (chr:start-end:strand)", ""),
            uiOutput(ns("genomic_region_problem")),
            textInput(ns("zoom_range"), "Zoom to (start:end)", ""),
            textInput(ns("customSequence"), "Highlight sequence (e.g. ATG, motif)", "",
                      placeholder = "e.g. ATG, CTG RRACH"),
            tags$small(paste0("Allowed: ", custom_motif_alphabet_text, ". Invalid motifs are skipped with a warning."))),
          rc_settings_section("Annotation tracks", icon_name = "layer-group",
            checkboxInput(ns("add_uorfs"), "uORFs (all candidates)", FALSE),
            checkboxInput(ns("add_translon"), "Predicted translons: RiboCrypt (T)", translons),
            checkboxInput(ns("add_translons_transcode"), "Predicted translons: TransCode (TC)", translons_transcode),
            checkboxInput(ns("useCustomRegions"), "Protein structures", TRUE),
            checkboxInput(ns("exon_strip"), "Exons (alternating shading)", FALSE),
            conditionalPanel(sprintf("input['%s'] == true", ns("exon_strip")), exon_strip_legend_ui()),
            custom_annot_setting_ui(ns),
            checkboxInput(ns("expression_plot"), "Gene expression panel", FALSE)),
          rc_settings_section("Sequence context", icon_name = "dna",
            checkboxInput(ns("phyloP"), "Conservation (phyloP)", FALSE),
            checkboxInput(ns("mapability"), "Mappability (28-mers: unique / ≤2 mismatches)", FALSE),
            conditionalPanel(sprintf("input['%s'] == true", ns("mapability")), mappability_legend_ui()),
            checkboxInput(ns("mappability_shading"), "Shade low-mappability regions", rc_mappability_shading_default()),
            conditionalPanel(sprintf("input['%s'] == true", ns("mappability_shading")), mappability_shading_legend_ui()),
            junction_setting_ui(ns),
            sequence_flags_setting_ui(ns)),
          rc_settings_section("Export", icon_name = "download",
            if (include_download_button) downloadButton(ns("download_plot_html"), "Interactive HTML",
                                                        class = "btn-sm btn-outline-secondary"),
            downloadButton(ns("download_coverage"), "Coverage table", class = "btn-sm btn-outline-secondary",
                           title = "Displayed coverage values for the last generated plot"),
            export_format_of_plot(ns),
            uiOutput(ns("clip"))),
          experimental_settings_ui(ns))),
      div(class = "rc-tool rc-tool-select", gene_input_select(ns, FALSE, browser_options)),
      div(class = "rc-tool rc-tool-select", tx_input_select(ns, FALSE, all_isoforms, browser_options["default_isoform"])),
      div(class = "rc-tool", plot_button(ns("go"))),
      div(class = "rc-tool rc-tool-switches",
        rc_pretty_switch(ns("viewMode"), "Genomic view", value = viewMode, status = "success", fill = TRUE),
        rc_pretty_switch(ns("other_tx"), "All isoforms", value = full_annotation, status = "success", fill = TRUE),
        rc_pretty_switch(ns("collapsed_introns"), "Collapse introns", value = FALSE, status = "success", fill = TRUE))
    ),
    if (include_library_controls) uiOutput(ns("selection_status")),
    uiOutput(ns("cov_transform_status")),
    # Colour of selection-group tracks (Håkon 2026-12-03): reading frames (default) or the group colour;
    # shown only while a selection is drawn (browser_selection_server())
    if (include_library_controls) shinyjs::hidden(div(id = ns("colour_mode_wrap"), class = "rc-colour-mode",
      tags$span("Colour:"),
      shinyWidgets::radioGroupButtons(ns("colour_mode"), NULL, choices = c(Frame = "frame", Group = "group"),
                                      selected = "frame", size = "xs", individual = FALSE))),
    tags$hr(),
    # ---- Full Width Main Panel ----
    fluidRow(
      column(12,
             jqui_resizable(rc_tracks_plot_output(ns(main_plot_output_id), main_plot_height)) %>% rc_spinner(color="#0dc5c1"),
             if (include_aux_outputs) uiOutput(ns("proteinStruct")),
             if (include_aux_outputs) plotlyOutput(ns("d")) %>% rc_spinner(color="#0dc5c1")
      )
    )
  )
  do.call(tabPanel, c(list(title = title, value = value, icon = icon(icon_name)), browser_tab_children))
}

#' Page-local layout of the locus toolbar on Tracks and Heatmap (design pass 2026-12-08)
#'
#' Phones: the gene box shares its row with the settings toggle and the transcript box takes a
#' full row (the shared rule caps both at 320 px); the switches sit in one wrapped row. The selectors
#' are more specific than rc_settings_style(), which is emitted once per page (not a singleton).
#' Requested as a shared rule for rc_settings_style() (rc_settings_layout.R).
#' @noRd
rc_locus_toolbar_page_css <- function() {
  htmltools::singleton(tags$style(HTML("
  .rc-colour-mode { display: flex; align-items: center; gap: 6px; font-size: .85em; margin: 2px 0 0 4px; }
  @media (max-width: 600px) {
    div.rc-locus-toolbar { gap: 10px; }
    div.rc-locus-toolbar > div.rc-tool-select { max-width: none; min-width: 0; flex: 1 1 200px; }
    div.rc-locus-toolbar > div.rc-tool-select .shiny-input-container { width: 100%; }
    div.rc-locus-toolbar > div.rc-tool-switches { flex: 1 1 100%; min-width: 0; flex-direction: row; flex-wrap: wrap; gap: 2px 14px; }
    div.rc-locus-toolbar > div.rc-tool-wide { flex: 1 1 100%; }
    div.rc-locus-toolbar > div.rc-tool-end { margin-left: 0; }
  }")))
}

browser_ui <- function(id, all_exp, browser_options, gene_names_init,
                       libs, label = "Browser") {
  tab <- browser_ui_shared(
    id = id,
    browser_options = browser_options,
    gene_names_init = gene_names_init,
    all_exp = all_exp,
    libs = libs,
    label = label,
    title = "Tracks",   # user-facing name (naming contract 2.4); the tab value and #browser links stay "browser"
    value = "browser",
    icon_name = "chart-line",
    include_global_init = TRUE,
    include_browser_sources = TRUE,
    include_library_controls = TRUE,
    include_download_button = TRUE,
    include_aux_outputs = TRUE,
    main_plot_output_id = "c",
    main_plot_height = "550px"
  )
  # "Copy link" row (joins the page-group switch row, rc_page_group_member()); the link is the classic
  # browser API (?dff=&gene=&tx=&library=&go=TRUE#browser), server: rc_browser_share_server()
  tab$children <- c(list(rc_browser_share_row(NS(id))), tab$children)
  tab
}

#' "Copy link" / "?" row of the track browser page
#' @param ns namespace of the browser module
#' @noRd
rc_browser_share_row <- function(ns) {
  help <- rc_help_sections()[["share_tracks"]]
  shiny::div(class = "rc-share-row", style = "display:flex; justify-content:flex-end; align-items:center; margin:4px 0;",
             app_share_link_ui(ns("share")), rc_help_button(help))
}

#' "Copy link" server of the track browser: the link reopens the experiment, gene, isoform,
#' libraries and display settings, and draws (go=TRUE). While Tracks draws a selection (one track per
#' group), the link is the level link of that view (`?level=single_locus&target=browser&locus=&subset=`,
#' as rc_level_current_views()$tracks) plus the display settings, so it reopens the same groups.
#' @param input,session module session of the browser
#' @param sel NULL or the browser_selection_server() result (active selection and the subset it draws)
#' @noRd
rc_browser_share_server <- function(input, session, sel = NULL) {
  app_share_link_server("share", url = shiny::reactive({
    shiny::req(nzchar(input$tx %||% ""))
    a <- if (!is.null(sel)) sel$active()
    sub <- if (!is.null(a) && !is.null(sel$subset)) sel$subset()
    if (is.null(sub)) return(clipboard_url_text(input, session, mode = "browser"))
    collection <- tryCatch(name(a$collection), error = function(e) NULL)
    rc_browser_selection_share_url(input, getHostFromURL(session), sub, collection)
  }), note = shiny::reactive(rc_browser_share_note(input)))
}

#' Warning shown when Tracks "Copy link" leaves out part of the view (pure; tested)
#' @param input list or reactivevalues with the browser inputs
#' @return NULL, or the message: the custom annotation track (free text) is not put in links
#' @noRd
rc_browser_share_note <- function(input) {
  if (isTRUE(input$custom_annot) && nzchar(trimws(input$custom_annot_regions %||% ""))) {
    return(paste("Link copied without the custom annotation track: its regions are not included in links.",
                 "Send the regions separately (Settings > Custom annotation track)."))
  }
  NULL
}

#' Share link of Tracks drawing a selection (pure; tested)
#'
#' The view request (single locus, target browser, locus = isoform, the selection's subset) through
#' app_share_link_url(), plus the classic display settings of the page (frames, k-mer, scales, ...;
#' read at start by browser_specific_url_checker()) and the experiment (dff). Gene, isoform, libraries and
#' go are left to the request, which draws once the locus is selected.
#' @param input list or reactivevalues with the browser inputs
#' @param base character, host part of the URL
#' @param subset rc_subset drawn by Tracks
#' @param collection character or NULL, collection of the selection
#' @return character URL (no #hash: the request opens Single locus > Tracks)
#' @noRd
rc_browser_selection_share_url <- function(input, base, subset, collection = NULL) {
  r <- rc_view_request("single_locus", subset, locus = input$tx, target = "browser")
  url <- app_share_link_url(r, base = base, collection = collection, store = TRUE)  # built only when the link is copied
  display <- strsplit(make_url_from_inputs_parameters(input, go = FALSE, settings = ""), "&", fixed = TRUE)[[1]]
  keys <- sub("=.*$", "", display)
  display <- display[!keys %in% c("gene", "tx", "library", "go", "") & grepl("=.", display)]  # (empty values dropped)
  paste0(url, if (length(display)) paste0("&", paste(display, collapse = "&")))
}

browser_server <- function(id, all_experiments, env, df, experiments,
                           tx, cds, libs, org, gene_name_list, rv,
                           browser_options,
                           templates = NULL, selection = NULL) {
  moduleServer(
    id,
    function(input, output, session, all_exp = all_experiments) {
      study_and_gene_observers(input, output, session)
      experimental_unlock_server(input, output, session)
      explain_organism_observer(input, session, df)
      browser_mapper_switch_observers(input, session)  # unique-only and unique + all exclude each other

      # The app's selection (Select page: groups, names, order, colours) -> one track per group.
      # NULL selection: today's Tracks (the experiment's libraries), unchanged and as fast.
      sel <- browser_selection_server(input, session, selection, df, all_exp, gene_name_list, rv, id)

      # Main plot controller, this code is only run if 'plot' is pressed
      output$genomic_region_problem <- renderUI({
        problem <- browser_genomic_region_problem(input$genomic_region)
        if (!is.null(problem)) tags$p(class = "rc-note text-danger", role = "alert", problem)
      })
      mainPlotControls <- reactive({ req(input$tx); click_plot_browser_main_controller(input, tx, cds, libs, df, user_info,
                                                                                         selection = sel$active()) }) %>%
        bindCache(browser_controller_cache_version(), input_to_list(input, user_info()),
                  name(df()), df()@txdb, df()@fafile, selection_tracks_hash(sel$active()$routes),
                  track_ext_cache_key(input)) %>%
        bindEvent(list(input$go, kickoff(), input$dynamic_view), ignoreInit = TRUE, ignoreNULL = FALSE)
      # "Colour: Frame | Group" redraws at once (as pressing Update plot); not an event of the controller itself,
      # so the default view's first screen gets no extra event when the input arrives
      observeEvent(input$colour_mode, shinyjs::click("go"), ignoreInit = TRUE)

      # status line of the optional coverage transform (empty unless unlocked + switched on)
      output$cov_transform_status <- renderUI(cov_transform_status_ui(mainPlotControls()$cov_transform))

      output$dynamic_display_status <- renderText({
        settings <- mainPlotControls()$dynamic_display
        req(isTRUE(settings$active))
        sprintf("Current: %s, k=%s", settings$type, settings$kmer)
      })

      bottom_panel <- reactive(bottom_panel_shiny(mainPlotControls, templates = templates))  %>%
        bindCache(mainPlotControls()$hash_bottom) %>%
        bindEvent(mainPlotControls()$hash_bottom, ignoreInit = FALSE, ignoreNULL = TRUE)

      browser_plot <- reactive(browser_plot_for_controls(
        mainPlotControls, bottom_panel(), session, templates = templates
      )) %>%
        bindCache(mainPlotControls()$hash_browser) %>%
        bindEvent(list(bottom_panel(), mainPlotControls()$hash_browser), ignoreInit = FALSE, ignoreNULL = TRUE)

      # one build per plot (rc_plotly_finished) and no R build state in the message (rc_render_plotly)
      output$c <- rc_render_plotly(rc_plotly_finished(browser_plot())) %>%
        bindCache(mainPlotControls()$hash_browser) %>%
        bindEvent(browser_plot(), ignoreInit = FALSE, ignoreNULL = TRUE)



      # Additional outputs
      browser_coverage_download(output, mainPlotControls, browser_plot, input)
      browser_export_state_server(session, browser_plot)  # QA6-07: no export of a failed redraw
      module_additional_browser(input, output, session)
      # Draw on arrival (independent of plot_on_start): first visit, Home "Open in Tracks", deep links
      arrival_pending <- rc_browser_arrival_server(input, session, kickoff, rv, gene_name_list = gene_name_list)
      sel$connect_arrival(arrival_pending)
      rc_browser_share_server(input, session, sel)
      explain_window_server(input, output, session, bottom_panel)  # R5-04/09 (data only when unlocked)

      return(rv)
    }
  )
}

#' Should the track browser draw when the page is shown? (pure; tested)
#'
#' @param visible logical, the Tracks tab is the active navbar tab
#' @param pending logical, a draw is owed (first arrival, or a new experiment from another page)
#' @param gene,tx,library current inputs of the page
#' @param experiment,wanted_experiment current experiment input and the experiment the request asked for
#'  (NULL: any)
#' @return logical(1)
#' @noRd
rc_browser_arrival_ready <- function(visible, pending, gene, tx, library,
                                     experiment = NULL, wanted_experiment = NULL) {
  ok <- function(x) is.character(x) && length(x) >= 1L && !anyNA(x) && all(nzchar(x))
  if (!isTRUE(visible) || !isTRUE(pending)) return(FALSE)
  if (!ok(gene) || !ok(tx) || !ok(library)) return(FALSE)
  if (ok(wanted_experiment) && !identical(experiment, wanted_experiment)) return(FALSE)
  TRUE
}

#' Is a draw owed when the page starts? (pure; tested)
#'
#' An explicit "go=FALSE" in the link opts out; otherwise the first arrival draws. With plot_on_start
#' (or "go=TRUE") go_when_input_is_ready() draws at app start and the arrival draw is skipped.
#' @param url_go value of the "go" query parameter or NULL
#' @noRd
rc_browser_arrival_initial <- function(url_go = NULL) {
  go <- suppressWarnings(as.logical(url_go))
  !(length(go) == 1L && identical(go, FALSE))
}

#' Track browser: draw on arrival
#'
#' The plot is drawn the first time the Tracks page is shown, and again when another page changed its
#' experiment (Home "Open an experiment directly" -> Open in Tracks) while it was hidden. It presses the
#' page's own "Update plot" once the isoform select has settled on the client and the app is idle
#' (rc-click-when-ready, rc_flow_js()): the same cached path as a user click.
#' @param input,session module session of the browser
#' @param kickoff reactiveVal of the plot_on_start draw (browser_specific_url_checker())
#' @param rv shared reactiveValues (rv$exp: experiment chosen on another page)
#' @param tab navbar value of the page
#' @param visible NULL (the root navbar shows `tab`) or a reactive returning logical (tests)
#' @noRd
rc_browser_arrival_server <- function(input, session, kickoff, rv, tab = "browser", visible = NULL,
                                      gene_name_list = NULL) {
  ns <- session$ns
  if (is.null(visible)) {
    root_input <- tryCatch(session$rootScope()$input, error = function(e) NULL)
    visible <- shiny::reactive(is.null(root_input) || identical(root_input$navbarID, tab))
  }
  url_go <- tryCatch(shiny::isolate(shiny::getQueryString())[["go"]], error = function(e) NULL)
  pending <- shiny::reactiveVal(rc_browser_arrival_initial(url_go))
  wanted <- shiny::reactiveVal(NULL)
  shiny::observeEvent(input$go, pending(FALSE), ignoreInit = TRUE)
  shiny::observeEvent(kickoff(), if (isTRUE(kickoff())) pending(FALSE))
  # an experiment chosen on another page while Tracks is hidden is drawn when the page is shown
  shiny::observeEvent(rv$exp, {
    if (!shiny::isolate(visible()) && !identical(rv$exp, shiny::isolate(input$dff))) {
      wanted(rv$exp)
      pending(TRUE)
    }
  }, ignoreInit = TRUE)
  # Species switch while Tracks is shown and a plot was drawn (Håkon 2026-12-10, t1210-rc-speed-r4): draw again
  # once the gene and isoform of the new species are set. Not on hidden pages (drawn on the next visit, above),
  # not in Heatmap mode (its own page), not before a first draw (a go=FALSE link stays undrawn).
  switched <- shiny::reactiveVal(FALSE)
  shiny::observeEvent(rv$changed, {
    has_drawn <- isTRUE(shiny::isolate(input$go) > 0) || isTRUE(shiny::isolate(kickoff()))
    if (shiny::isolate(visible()) && has_drawn && rc_browser_auto_draw_on_switch()) {
      # the gene observer (priority 5, same flush) stored the isoform it sent: press as soon as the client shows
      # it (no debounce on the inputs' round trip, which waited for the annotation prewarm)
      page <- sub("-$", "", ns(""))
      tx <- tryCatch(session$userData$rc_annotation_tx[[page]], error = function(e) NULL)
      if (is.character(tx) && length(tx) == 1L && nzchar(tx)) {
        session$userData$rc_annotation_tx[[page]] <- NULL
        session$sendCustomMessage("rc-click-when-ready", list(button = ns("go"), select = ns("tx"), output = ns("c"),
                                                              value = tx, cancel_on_user_click = TRUE))
        return()
      }
      switched(TRUE)
      pending(TRUE)
    }
  }, ignoreInit = TRUE, priority = 1)
  shiny::observeEvent(input$go, switched(FALSE), ignoreInit = TRUE, priority = 10)
  ready <- shiny::debounce(shiny::reactive(list(visible(), pending(), input$gene, input$tx,
                                                input$library, input$dff)), 300)
  shiny::observeEvent(ready(), {
    shiny::req(rc_browser_arrival_ready(visible(), pending(), input$gene, input$tx, input$library,
                                        input$dff, wanted()))
    msg <- list(button = ns("go"), select = ns("tx"), output = ns("c"))
    if (isTRUE(switched())) {
      # the isoform must belong to the new species (the client may still show the old one for a moment)
      genes <- if (is.null(gene_name_list)) NULL else shiny::isolate(gene_name_list())
      shiny::req(is.null(genes) || isTRUE(input$tx %in% genes[[1]]))
      # click only with this isoform, and not if the user pressed "Update plot" in between (no double draw)
      msg$value <- input$tx
      msg$cancel_on_user_click <- TRUE
      switched(FALSE)
    }
    pending(FALSE)
    wanted(NULL)
    session$sendCustomMessage("rc-click-when-ready", msg)
  })
  invisible(pending)
}

#' Cache schema for session-independent browser controller snapshots.
#'
#' Including this in the cache key prevents older entries containing
#' session-owned reactiveValues from being reused after an upgrade.
#' @noRd
browser_controller_cache_version <- function() "plain-list-v1"

#' When input is ready, start ploting if specified.
#' @noRd
go_when_input_is_ready <- function(input, browser_options, fired, kickoff, libs,
                                   run_ids = NULL) {
  if (fired()) return()
  if (!isTRUE(as.logical(browser_options[["plot_on_start"]]))) {
    fired(TRUE)
    return()
  }
  if (!nzchar(input$gene) || !nzchar(input$tx)) return()
  if (!identical(input$gene, browser_options[["default_gene"]])) return()
  if (!identical(input$tx,   browser_options[["default_isoform"]])) return()
  libs_wanted <- libraries_string_split(
    browser_options[["default_libs"]], isolate(libs()), run_ids
  )
  if (!identical(input$library, libs_wanted)) {
    message("Libraries wanted not matching yet!")
    print(libs_wanted)
    print(isolate(input$library))
    return()
  }
  fired(TRUE)
  kickoff(TRUE)
}

#' Inputs that only the browser sets after a draw (not read by any controller)
#' @return character
#' @keywords internal
rc_client_only_inputs <- function() {
  c("selectedRegion", "selectedRegion_copy", "dynamic_client_mode", "dynamic_display_status",
    "mb_zoom_rows", "mb_click", "visible_groups", "enrichment_metadata", "rc_async_cancel")
}

#' Convert input to list, and remove irrelevant items and add user_info
#' @noRd
input_to_list <- function(input, user_info = NULL) {

  a <- reactiveValuesToList(input, TRUE)
  to_ignore <- c("go", "toggle_settings", "select_all_btn", "clip_button", "clipboard_copy_result")
  resize_input_pattern <- "(__shinyjquiBookmarkState__resizable|_is_resizing|_size)$"
  # Client dimensions arrive after initial render and vary per session. They do
  # not affect browser plot construction, so they must not fragment the cache.
  cache_user_info <- user_info[-1]
  cache_user_info <- cache_user_info[setdiff(names(cache_user_info), c("width", "height"))]

  # The unlock code box is never part of a cache key (it holds the typed code).
  # Client-only inputs: set by the browser after a draw (visible region, dynamic display mode, heatmap zoom / click, group
  # filter) and never read by the controllers. In the key they made the next press of the same request miss the
  # controller cache (0.6 s rebuild after any zoom). Every input the controllers read stays in the key.
  to_ignore <- c(to_ignore, rc_client_only_inputs())
  a <- a[!(names(a) %in% to_ignore | grepl(resize_input_pattern, names(a)) |
             grepl("^(\\.clientValue-)?plotly_[a-z]+-", names(a)) |  # plotly event inputs (afterplot, relayout, click ...)
             grepl("experimental_unlock_", names(a), fixed = TRUE) |
             startsWith(names(a), "share-") |  # "Copy link" button (rc_browser_share_server())
             # shinyjs::delay() timers: a new random id per call, so every session (and every locus
             # request) had its own key and the controller cache never hit across sessions
             startsWith(names(a), "shinyjs-delay-"))]
  if (identical(a$display_mode, "dynamic") && !is.null(a$dynamic_view)) a$dynamic_go <- input$go
  a <- c(a, user.info = cache_user_info)
  # Plot caches are app-wide: unlocked and locked sessions must not share entries.
  a$rc_experimental <- experimental_features_key()
  return(a)
}

#' Does Tracks draw by itself after a species switch made while it is shown?
#' (`options(RiboCrypt.auto_draw_species_switch = FALSE)` or `RiboCrypt.auto_draw = FALSE` turn it off)
#' @return logical(1)
#' @keywords internal
rc_browser_auto_draw_on_switch <- function() {
  rc_auto_draw_enabled() && !isFALSE(getOption("RiboCrypt.auto_draw_species_switch", TRUE))
}

#' Main Tracks plot output: redraws with Plotly.react when the figure keeps its structure
#'
#' Adds class "rc-plotly-react-tracks" and inst/js/browser_plotly_react.js (once per page): a redraw whose
#' structure signature (layout axes and domains, axis pair and type of each trace kind, height) is unchanged
#' uses Plotly.react inside the htmlwidget's own renderValue (handlers and render hooks bound again as after a
#' newPlot); any structure change takes the full purge + newPlot. `options(RiboCrypt.tracks_plotly_react = FALSE)`
#' gives the plain plotlyOutput.
#' @param id output id
#' @param height plot height
#' @return tag list
#' @keywords internal
rc_tracks_plot_output <- function(id, height) {
  out <- plotlyOutput(id, height = height)
  if (isFALSE(getOption("RiboCrypt.tracks_plotly_react", TRUE))) return(out)
  out <- htmltools::tagQuery(out)$addClass("rc-plotly-react-tracks")$allTags()
  htmltools::tagList(out, htmltools::singleton(shiny::tags$script(shiny::HTML(
    paste(readLines(system.file("js", "browser_plotly_react.js", package = "RiboCrypt"), warn = FALSE), collapse = "\n")))))
}
