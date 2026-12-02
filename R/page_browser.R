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
              prettySwitch(ns("unique_align"), "Unique mappers only", value = FALSE, status = "success", fill = TRUE),
              prettySwitch(ns("dual_mappers"), "Unique + all mappers (both)", value = FALSE, status = "success", fill = TRUE))),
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
            textInput(ns("zoom_range"), "Zoom to (start:end)", ""),
            textInput(ns("customSequence"), "Highlight sequence (e.g. ATG, motif)", "")),
          rc_settings_section("Annotation tracks", icon_name = "layer-group",
            checkboxInput(ns("add_uorfs"), "uORFs (all candidates)", FALSE),
            checkboxInput(ns("add_translon"), "Predicted translons: RiboCrypt (T)", translons),
            checkboxInput(ns("add_translons_transcode"), "Predicted translons: TransCode (TC)", translons_transcode),
            checkboxInput(ns("useCustomRegions"), "Protein structures", TRUE),
            checkboxInput(ns("exon_strip"), "Exons (alternating shading)", FALSE),
            conditionalPanel(sprintf("input['%s'] == true", ns("exon_strip")), exon_strip_legend_ui()),
            checkboxInput(ns("expression_plot"), "Gene expression panel", FALSE)),
          rc_settings_section("Sequence context", icon_name = "dna",
            checkboxInput(ns("phyloP"), "Conservation (phyloP)", FALSE),
            checkboxInput(ns("mapability"), "Mappability (28-mers: unique / ≤2 mismatches)", FALSE),
            conditionalPanel(sprintf("input['%s'] == true", ns("mapability")), mappability_legend_ui()),
            checkboxInput(ns("mappability_shading"), "Shade low-mappability regions", rc_mappability_shading_default()),
            conditionalPanel(sprintf("input['%s'] == true", ns("mappability_shading")), mappability_shading_legend_ui()),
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
        prettySwitch(ns("viewMode"), "Genomic view", value = viewMode, status = "success", fill = TRUE),
        prettySwitch(ns("other_tx"), "All isoforms", value = full_annotation, status = "success", fill = TRUE),
        prettySwitch(ns("collapsed_introns"), "Collapse introns", value = FALSE, status = "success", fill = TRUE))
    ),
    tags$hr(),
    # ---- Full Width Main Panel ----
    fluidRow(
      column(12,
             jqui_resizable(plotlyOutput(ns(main_plot_output_id), height = main_plot_height)) %>% shinycssloaders::withSpinner(color="#0dc5c1"),
             if (include_aux_outputs) plotlyOutput(ns("e"), height = "50px"),
             if (include_aux_outputs) uiOutput(ns("proteinStruct")),
             if (include_aux_outputs) plotlyOutput(ns("d")) %>% shinycssloaders::withSpinner(color="#0dc5c1")
      )
    )
  )
  do.call(tabPanel, c(list(title = title, value = value, icon = icon(icon_name)), browser_tab_children))
}

browser_ui <- function(id, all_exp, browser_options, gene_names_init,
                       libs, label = "Browser") {
  browser_ui_shared(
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
}

browser_server <- function(id, all_experiments, env, df, experiments,
                           tx, cds, libs, org, gene_name_list, rv,
                           browser_options,
                           templates = NULL) {
  moduleServer(
    id,
    function(input, output, session, all_exp = all_experiments) {
      study_and_gene_observers(input, output, session)
      experimental_unlock_server(input, output, session)
      explain_organism_observer(input, session, df)

      # Main plot controller, this code is only run if 'plot' is pressed
      mainPlotControls <- reactive({ req(input$tx); click_plot_browser_main_controller(input, tx, cds, libs, df, user_info) }) %>%
        bindCache(browser_controller_cache_version(), input_to_list(input, user_info())) %>%
        bindEvent(list(input$go, kickoff(), input$dynamic_view), ignoreInit = TRUE, ignoreNULL = FALSE)

      output$dynamic_display_status <- renderText({
        settings <- mainPlotControls()$dynamic_display
        req(isTRUE(settings$active))
        sprintf("Current: %s, k=%s", settings$type, settings$kmer)
      })

      bottom_panel <- reactive(bottom_panel_shiny(mainPlotControls, templates = templates))  %>%
        bindCache(mainPlotControls()$hash_bottom) %>%
        bindEvent(mainPlotControls()$hash_bottom, ignoreInit = FALSE, ignoreNULL = TRUE)

      browser_plot <- reactive(browser_track_panel_shiny(
        mainPlotControls, bottom_panel(), session, templates = templates
      )) %>%
        bindCache(mainPlotControls()$hash_browser) %>%
        bindEvent(list(bottom_panel(), mainPlotControls()$hash_browser), ignoreInit = FALSE, ignoreNULL = TRUE)

      output$c <- renderPlotly(browser_plot()) %>%
        bindCache(mainPlotControls()$hash_browser) %>%
        bindEvent(browser_plot(), ignoreInit = FALSE, ignoreNULL = TRUE)



      # Additional outputs
      browser_coverage_download(output, mainPlotControls, browser_plot, input)
      module_additional_browser(input, output, session)

      return(rv)
    }
  )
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

#' Convert input to list, and remove irrelevant items and add user_info
#' @noRd
input_to_list <- function(input, user_info = NULL) {

  a <- reactiveValuesToList(input, TRUE)
  to_ignore <- c("go", "toggle_settings", "select_all_btn")
  resize_input_pattern <- "(__shinyjquiBookmarkState__resizable|_is_resizing|_size)$"
  # Client dimensions arrive after initial render and vary per session. They do
  # not affect browser plot construction, so they must not fragment the cache.
  cache_user_info <- user_info[-1]
  cache_user_info <- cache_user_info[setdiff(names(cache_user_info), c("width", "height"))]

  # The unlock code box is never part of a cache key (it holds the typed code).
  a <- a[!(names(a) %in% to_ignore | grepl(resize_input_pattern, names(a)) |
             grepl("experimental_unlock_", names(a), fixed = TRUE))]
  if (identical(a$display_mode, "dynamic") && !is.null(a$dynamic_view)) a$dynamic_go <- input$go
  a <- c(a, user.info = cache_user_info)
  # Plot caches are app-wide: unlocked and locked sessions must not share entries.
  a$rc_experimental <- experimental_features_key()
  return(a)
}
