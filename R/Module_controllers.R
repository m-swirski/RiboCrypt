### NGLVieweR (protein structures) ###
# TODO: Move as much as possible of protein stuff out of page_browser

module_protein <- function(input, output, gene_name_list, session) {
  with(rlang::caller_env(), {
    # Setup reactive values needed for structure viewer
    dynamicVisible <- reactiveVal(FALSE)
    selectedRegion <- reactiveVal(NULL)
    selectedTX <- reactiveVal(NULL)
    if (FALSE) cds <- NULL # Avoid biocCheck error

    # When user clicks on region
    # start displaying structure viewer
    # and set selected structure to one which was clicked
    observeEvent(input$selectedRegion, {
      req(input$selectedRegion, input$useCustomRegions)
      selectedRegion(input$selectedRegion)
      selectedTX(input$tx)
      dynamicVisible(TRUE)
    }, priority = 1)

    # When user clicks close button
    # stop displaying structure viewer
    # and set selected structure to NULL
    observeEvent(input$dynamicClose, {
      selectedRegion(NULL)
      dynamicVisible(FALSE)
    })

    protein_structure_dir <- reactive({
      file.path(refFolder(df()), "protein_structure_predictions")
    })
    region_dir <- reactive({
      file.path(protein_structure_dir(), selectedTX())
    })

    # Structure files of the clicked region: CDS cache (<ref>/protein_structures), legacy
    # translon / uORF folders, online AlphaFold (3D-Beacons)
    structure_variants <- reactive({
      req(selectedRegion(), selectedRegion() != "...")
      # a failed lookup shows "Structure not computed yet / not available" (structure_missing_ui), not an error
      tryCatch(get_protein_structure(gene_name_list(), selectedRegion(), selectedTX(), region_dir(),
                                     protein_structure_dir(), df(), mainPlotControls()$customRegions,
                                     ref_folder = refFolder(df())),
               error = function(e) {
                 # silent req() and access-control denials keep their behaviour
                 if (inherits(e, "shiny.silent.error") ||
                     grepl("access denied|not enabled for this dataset", conditionMessage(e))) stop(e)
                 message("Protein structure lookup failed: ", conditionMessage(e))
                 character()
               })
    }) %>% bindCache(selectedRegion(), selectedTX(), refFolder(df())) %>%
      bindEvent(selectedRegion(), ignoreNULL = TRUE, ignoreInit = FALSE)

    # Ribo-seq per residue of the displayed libraries (browser page; flat elsewhere)
    selectedRegionProfile <- reactive({
      req(selectedRegion(), selectedRegion() != "...", input$useCustomRegions)
      tryCatch(getCoverageProtein(mainPlotControls(), cds(), selectedRegion(), FALSE, id),
               error = function(e) { message("Protein Ribo-seq colouring failed: ", conditionMessage(e)); NULL })
    }) %>% bindCache(selectedRegion(), selectedTX(), id,
                     if (identical(id, "browser")) mainPlotControls()$hash_browser else "")

    output$proteinStruct <- renderUI(
      protein_struct_plot(selectedRegion, dynamicVisible, session, structure_variants)
    )

    # The viewer announces itself when its container is in the page (structure_viewer.js), then the
    # server sends the structure; the variant selector re-sends.
    observeEvent(list(input$structure_viewer_ready, input$structureViewerSelector), {
      req(dynamicVisible(), selectedRegion())
      paths <- structure_variants()
      residues <- attr(paths, "residues")
      rows <- attr(paths, "rows")
      ok <- nzchar(paths) & file.exists(paths)
      paths <- paths[ok]
      if (!is.null(residues)) residues <- residues[ok]
      if (!is.null(rows)) rows <- rows[ok]
      if (!length(paths)) {
        showNotification(paste("No protein structure found for", selectedRegion()), type = "warning")
        return()
      }
      k <- suppressWarnings(as.integer(input$structureViewerSelector))
      if (!isTruthy(k) || k > length(paths)) k <- 1L
      info <- structure_viewer_info(selectedRegion(), selectedTX(), names(paths)[k],
                                    if (!is.null(rows)) rows[k] else NULL, paths[k])
      n_res <- if (!is.null(rows)) suppressWarnings(as.integer(rows$n_res[k])) else NULL
      msg <- structure_viewer_message(session, paths[[k]], names(paths)[k],
                                      profile = selectedRegionProfile(),
                                      residues = if (!is.null(residues)) residues[[k]] else NA,
                                      info = info, log_default = isTRUE(input$log_scale_protein),
                                      n_res = if (isTRUE(n_res > 0)) n_res else NULL)
      session$sendCustomMessage("rc-structure-load", msg)
    }, ignoreInit = TRUE)
  })
}

module_browser_shared_ui <- function(input, output, session, clip_ui,
                                     clip_text = NULL) {
  observeEvent(input$toggle_settings, {
    shinyjs::toggleClass(id = "floating_settings", class = "hidden")
  })

  output$clip <- renderUI({
    clip_ui()
  })
  shiny::outputOptions(output, "clip", suspendWhenHidden = FALSE)

  observeEvent(input$clip_button, {
    req(!is.null(clip_text))
    text <- clip_text()
    session$sendCustomMessage(
      "ribocrypt-copy-url",
      list(
        text = text,
        resultInputId = session$ns("clipboard_copy_result")
      )
    )
  }, ignoreInit = TRUE)

  observeEvent(input$clipboard_copy_result, {
    result <- input$clipboard_copy_result
    if (isTRUE(result$ok)) {
      showNotification(paste("Copied", result$n, "characters to clipboard"),
                       type = "message")
    } else {
      showNotification(
        paste("Could not copy URL to clipboard:", result$error),
        type = "error"
      )
    }
  }, ignoreInit = TRUE)
}

#' @noRd
get_plotly_session_event <- function(session, event, source) {
  event_id <- paste(event, source, sep = "-")
  raw <- session$rootScope()$input[[event_id]]
  if (is.null(raw)) return(NULL)
  if (is.character(raw) && length(raw) == 1) {
    parsed <- tryCatch(
      jsonlite::parse_json(raw, simplifyVector = TRUE),
      error = function(e) NULL
    )
    return(parsed)
  }
  raw
}

module_additional_browser <- function(input, output, session) {
  evalq({
    # Protein display
    module_protein(input, output, gene_name_list, session)

    module_browser_shared_ui(
      input, output, session,
      clip_ui = function() {
        clipboard_url_button(input, session)
      },
      clip_text = function() {
        clipboard_url_text(input, session, mode = "browser")
      }
    )

    output$download_plot_html <- rc_download_handler(
      filename = function() {
        paste0("RiboCrypt_", isolate(input$tx), Sys.Date(), ".html")
      },
      content = function(file) {
        htmlwidgets::saveWidget(as_widget(browser_plot()), file)
      }
    )

    observe({
      if(!isTruthy(input$go)) {
        shinyjs::hideElement(id = "download_plot_html")
      } else {
        shinyjs::showElement(id = "download_plot_html")
      }
    })

    output$d <- renderPlotly({
      req(input$expression_plot == TRUE)
      click_plot_boxplot(mainPlotControls, session)}) %>%
      bindCache(mainPlotControls()$hash_expression)
  }, envir = new.env(parent = rlang::caller_env()))
}

module_additional_megabrowser <- function(input, output, session) {
  with(rlang::caller_env(), {
    selected_enrich_filters <- reactiveVal(NULL)
    observeEvent(list(controller()$table_hash, enrichment_field()), {
      selected_enrich_filters(NULL)
    }, ignoreInit = TRUE)

    observeEvent(get_plotly_session_event(session, "plotly_click", "mb_enrich"), {
      ed <- get_plotly_session_event(session, "plotly_click", "mb_enrich")
      req(!is.null(ed))

      category <- as.character(ed$x)
      cluster <- NULL
      if (!is.null(ed$customdata) && !identical(ed$customdata, "counts")) {
        cluster <- as.character(ed$customdata)
      }

      selected_enrich_filters(list(category = category, cluster = cluster))
      updateTabsetPanel(session, "mb_tabs", selected = "Factor enrichment")
      updateTabsetPanel(session, "factor_tabs", selected = "Result table")
      shinyjs::runjs(
        sprintf(
          "document.getElementById('%s').scrollIntoView({behavior:'smooth'});",
          ns("result_table")
        )
      )
    })

    observeEvent(get_plotly_session_event(session, "plotly_clickannotation", "mb_sidebar"), {
      ed <- get_plotly_session_event(session, "plotly_clickannotation", "mb_sidebar")
      req(!is.null(ed))

      cluster_val <- NULL
      if (is.list(ed) && !is.null(ed$text)) {
        cluster_val <- as.character(ed$text)
      } else if (is.data.frame(ed) && "text" %in% names(ed)) {
        cluster_val <- as.character(ed$text[[1]])
      } else if (is.list(ed) && !is.null(ed$annotation) && !is.null(ed$annotation$text)) {
        cluster_val <- as.character(ed$annotation$text)
      } else if (is.data.frame(ed) && "annotation.text" %in% names(ed)) {
        cluster_val <- as.character(ed[["annotation.text"]][[1]])
      }
      req(!is.null(cluster_val))
      # a label shared by neighbouring small groups reads "<group> +k" (rc_declutter_axis_labels()): its group
      cluster_val <- sub(" \\+[0-9]+$", "", cluster_val)

      selected_enrich_filters(list(category = NULL, cluster = cluster_val))
      updateTabsetPanel(session, "mb_tabs", selected = "Factor enrichment")
      updateTabsetPanel(session, "factor_tabs", selected = "Result table")
      shinyjs::runjs(
        sprintf(
          "document.getElementById('%s').scrollIntoView({behavior:'smooth'});",
          ns("result_table")
        )
      )
    })

    if (!megabrowser_client_sync()) observeEvent(get_plotly_session_event(session, "plotly_relayout", "mb_mid"), {
      ed <- get_plotly_session_event(session, "plotly_relayout", "mb_mid")
      req(!is.null(ed))
      y_max <- ncol(display_table()$table)
      x_reset_range <- megabrowser_full_x_range(controller()$display_region, display_table()$table)
      sync_megabrowser_x_shiny(
        ed, session,
        y_max = y_max,
        y_reversed = TRUE,
        x_reset_range = x_reset_range
      )
    }, ignoreInit = TRUE)

    selected_cluster_from_filtered <- reactive({
      filt <- selected_enrich_filters()
      if (is.null(filt)) return(NULL)
      if (!is.null(filt$cluster)) return(as.character(filt$cluster))

      tbl <- filtered_meta_table()
      if ("cluster" %in% names(tbl)) {
        vals <- unique(tbl$cluster)
      } else if ("Cluster" %in% names(tbl)) {
        vals <- unique(tbl$Cluster)
      } else {
        vals <- character(0)
      }
      if (length(vals) == 1) return(as.character(vals))
      NULL
    })

    output$result_table_controls <- renderUI({
      filt <- selected_enrich_filters()
      if (is.null(filt)) return(NULL)

      show_cluster_btn <- FALSE
      cluster_val <- selected_cluster_from_filtered()
      if (!is.null(cluster_val)) {
        already_full_cluster <- is.null(filt$category) && !is.null(filt$cluster)
        show_cluster_btn <- !already_full_cluster
      }

      tagList(
        actionButton(ns("reset_result_table"), "Show full table"),
        if (show_cluster_btn) actionButton(ns("expand_cluster"), "Show full cluster") else NULL
      )
    })

    observeEvent(input$reset_result_table, {
      selected_enrich_filters(NULL)
    }, ignoreInit = TRUE)

    observeEvent(input$expand_cluster, {
      cluster_val <- selected_cluster_from_filtered()
      req(!is.null(cluster_val))
      selected_enrich_filters(list(category = NULL, cluster = cluster_val))
    }, ignoreInit = TRUE)

    filtered_meta_table <- reactive({
      tbl <- allsamples_meta_table(meta_and_clusters())
      filt <- selected_enrich_filters()
      if (is.null(filt)) return(tbl)
      if (!is.null(filt$category) && "grouping" %in% names(tbl)) {
        category_values <- if ("grouping_numeric_bins" %in% names(tbl)) tbl$grouping_numeric_bins else tbl$grouping
        tbl <- tbl[as.character(category_values) %in% filt$category]
      }
      if (!is.null(filt$cluster)) {
        if ("cluster" %in% names(tbl)) {
          tbl <- tbl[as.character(cluster) %in% filt$cluster]
        } else if ("Cluster" %in% names(tbl)) {
          tbl <- tbl[as.character(Cluster) %in% filt$cluster]
        }
      }
      tbl
    })

    output$result_table <- rc_render_table(rc_table(filtered_meta_table(), filter = "top", page_length = 25L)) %>%
      bindEvent(meta_and_clusters(), selected_enrich_filters(),
                ignoreInit = FALSE,
                ignoreNULL = TRUE)

    observeEvent(input$toggle_settings, {
      # Toggle visibility by adding/removing 'hidden' class
      shinyjs::toggleClass(id = "floating_settings", class = "hidden")
    })
  })
}

#' This function sets up default backend for genome specific reactives
#'
#' It is a rlang module for all submodules.\cr
#' It has branch points for setup to be more flexible for modules.
#' @noRd
study_and_gene_observers <- function(input, output, session) {
  with(rlang::caller_env(), {
    # Checks for which flags to set from parent function
    if (!exists("all_is_gene", mode = "logical")) all_is_gene <- FALSE
    if (!exists("uses_exps", mode = "logical")) uses_exps <- TRUE
    if (!exists("uses_gene", mode = "logical")) uses_gene <- TRUE
    if (!exists("uses_libs", mode = "logical")) uses_libs <- TRUE
    if (!exists("env")) env <- new.env()
    collection_ids <- c("browser_allsamp", "selector")
    if (uses_exps) {
      observe(if (isTRUE(!identical(rv$genome, input$genome) && isTruthy(input$genome))) {
        message("Changing org from org switch in other page")
        rv$genome <- input$genome},
        priority = 2) %>%
        bindEvent(input$genome, ignoreInit = TRUE, ignoreNULL = TRUE)
      observe(if (isTRUE(!identical(rv$exp, input$dff) && isTruthy(input$dff))) {
        message("Setting rv from page: ", id)
        rv$exp <- input$dff}) %>%
        bindEvent(input$dff, ignoreInit = TRUE, ignoreNULL = TRUE)

      observeEvent(rv$exp, if (isTRUE(!identical(rv$exp, input$dff) && isTruthy(input$dff))) {
        experiment_update_select(org, all_exp, experiments, rv$exp)},
        ignoreInit = TRUE, ignoreNULL = TRUE)

      observe(if (isTRUE(!identical(rv$genome, input$genome))) {
        updateSelectizeInput(
          inputId = "genome",
          choices = c("ALL", unique(all_exp$organism)),
          selected = rv$genome,
          server = TRUE
        )}, priority = 1) %>%
        bindEvent(rv$genome, ignoreInit = TRUE, ignoreNULL = TRUE)
      experiment_update_select_isolated(isolate(org()), all_exp, experiments,
                                        isolate(rv$exp))

      observeEvent(org(), if (isTRUE(!identical(org(), input$genome) && isTruthy(input$genome))) {
        message("Changing exp from org switch")
        experiment_update_select(org, all_exp, experiments)},
        ignoreInit = TRUE, ignoreNULL = TRUE)
    }

    # Gene & tx updaters
    if (all_is_gene) {
      updateSelectizeInput(
        inputId = "gene",
        choices = c("all", unique(isolate(gene_name_list())[,2][[1]])),
        selected = "all",
        server = TRUE
      )
      observeEvent(gene_name_list(), gene_update_select_heatmap(gene_name_list),
                   ignoreInit = FALSE)
      observeEvent(input$gene, {
        req(input$gene != "")
        tx_update_select(isolate(input$gene), gene_name_list, "all", page = id)
      }, ignoreNULL = TRUE, ignoreInit = FALSE)

    } else if (uses_gene) {
      print(id)
      gene_name_list_local <- isolate(gene_name_list())
      browser_options <- resolve_browser_default_options(
        browser_options,
        gene_name_list_local,
        id,
        query = isolate(getQueryString())
      )
      choices <- unique(gene_name_list_local[,2][[1]])
      default_options <- browser_default_option_names(id)
      default_gene <- browser_options[default_options["gene"]]
      default_tx <- browser_options[default_options["tx"]]
      initial_gene <- resolve_gene_selection(
        gene_name_list_local,
        preferred = default_gene
      )
      # Init round gene
      if (id %in% collection_ids) {
        print("Updating collection gene set")
        gene_update_select_internal(gene_name_list_local, selected = initial_gene)
        if (id == collection_ids[1]) {
          gene_update_select_internal(NULL, choices = c("", choices),
                                      id = "other_gene")
          observeEvent(gene_name_list(), gene_update_select(gene_name_list, "",
                                                            id = "other_gene"),
                       ignoreNULL = TRUE, ignoreInit = FALSE, priority = 6)
        }
      } else {
        gene_update_select_internal(gene_name_list_local, selected = initial_gene)
      }
      # Non init round gene
      observeEvent(gene_name_list(), {
        gene_name_list_local <- isolate(gene_name_list())
        selected_gene <- resolve_gene_selection(
          gene_name_list_local,
          preferred = isolate(input$gene),
          fallback = c(default_gene, rc_species_default_gene(gene_name_list_local))  # species switch: ATF4 ortholog, not the first gene
        )
        gene_update_select(gene_name_list, selected = selected_gene)

        selected_tx <- resolve_tx_selection(
          gene_name_list_local,
          gene = selected_gene,
          preferred = isolate(input$tx),
          fallback = default_tx
        )
        if (length(selected_tx) > 0) {
          tx_update_select_isolated(
            selected_gene,
            gene_name_list_local,
            selected = selected_tx,
            page = id
          )
          # the isoform just sent for the new annotation (Tracks auto-draw after a species switch presses with it)
          session$userData$rc_annotation_tx[[id]] <- selected_tx
        }
      }, ignoreNULL = TRUE, ignoreInit = TRUE, priority = 5)

      # Tx id update
      # Init round
      initial_tx <- resolve_tx_selection(
        gene_name_list_local,
        gene = initial_gene,
        preferred = default_tx
      )
      if (length(initial_tx) > 0) {
        tx_update_select_isolated(
          initial_gene,
          gene_name_list_local,
          selected = initial_tx,
          page = id
        )
      }
      # Non int rounds
      observeEvent(input$gene, {
        req(input$gene != "")
        gene_name_list_local <- isolate(gene_name_list())
        req(gene_exists_in_gene_list(gene_name_list_local, isolate(input$gene)))
        selected_tx <- resolve_tx_selection(
          gene_name_list_local,
          gene = isolate(input$gene),
          preferred = isolate(input$tx),
          fallback = default_tx
        )
        req(length(selected_tx) > 0)
        # the gene observer (gene_name_list) already sent this isoform with the gene: a second update
        # would clear and refill the select for nothing (species switch: the 2 s isoform delay)
        req(!identical(isolate(input$tx), selected_tx))
        print(paste("Page:", id, "(General observer)"))
        tx_update_select_isolated(
          isolate(input$gene),
          gene_name_list_local,
          selected = selected_tx,
          page = id
        )
        },
        ignoreNULL = TRUE, ignoreInit = TRUE, priority = -15)
    }
    if (uses_libs) {
      if (!exists("init_round") && exists("browser_options")) {
        selected_libs <- libraries_string_split(
          browser_options["default_libs"],
          isolate(libs()),
          runIDs(isolate(df()))
        )
        library_update_select_safe(isolate(libs()), selected_libs)
      }
      observeEvent(libs(), library_update_select(libs),
                   ignoreNULL = TRUE, ignoreInit = TRUE)
      if (id == "browser") {
        observeEvent(input$select_all_btn, {
          print("Pressed select all libs")
          library_update_select(libs, selected = libs())
        }, ignoreNULL = TRUE, ignoreInit = TRUE)  # Ensure the event is triggered on every click, including after initialization
      } else if (id == "Codon") {
        observeEvent(libs(), library_update_select(libs, id = "background"),
                     ignoreNULL = TRUE, ignoreInit = TRUE)
      }
    }
    browser_specific_url_checker(
      target = if (id %in% c("selector", "browser_allsamp")) {
        "observatory"
      } else {
        "browser"
      }
    )

    init_round <- FALSE
  }
  )
}

org_and_study_changed_checker <- function(input, output, session) {
  with(rlang::caller_env(), {
    ## Static values
    experiments <- all_exp$name
    ## Set reactive values
    org <- reactiveVal("ALL")

    df <- reactiveVal(get_exp(browser_options["default_experiment"],
                              experiments, without_readlengths_env, exps_dir))
    df_with <- reactiveVal(get_exp(browser_options["default_experiment"],
                              experiments, with_readlengths_env, exps_dir))
    init_df <- isolate(df())
    use_cached_init <- identical(name(init_df), name(exp_init))
    init_tx <- if (use_cached_init) tx_init else loadRegion(init_df)
    init_cds <- if (use_cached_init) cds_init else loadRegion(init_df, "cds")
    init_gene_names <- if (use_cached_init) names_init else get_gene_name_categories(init_df)

    libs <- reactive(bamVarName(df()))
    # The shared reactive values (rv)
    # This must be passed to all submodules that share experiment
    rv <- reactiveValues(lstval=isolate(df())@txdb,
                         curval=isolate(df())@txdb,
                         initval=isolate(df())@txdb,
                         genome = "ALL",
                         exp = browser_options["default_experiment"],
                         changed=isolate(df())@txdb != init_df@txdb)
    observe(update_rv_changed(rv), priority = 1) %>%
      bindEvent(rv$curval, ignoreInit = TRUE)
    observe({update_rv(rv, df)}) %>%
      bindEvent(df(), ignoreInit = TRUE)
    observe({update_rv(rv, df_with)}) %>%
      bindEvent(df_with(), ignoreInit = TRUE)

    observe(if (org() != rv$genome) org(rv$genome)) %>%
      bindEvent(rv$genome, ignoreInit = TRUE, ignoreNULL = TRUE)
    observe({df(get_exp(rv$exp, experiments, without_readlengths_env, exps_dir))}) %>%
      bindEvent(rv$exp, ignoreInit = TRUE, ignoreNULL = TRUE)
    observe({df_with(get_exp(rv$exp, experiments, with_readlengths_env, exps_dir))}) %>%
      bindEvent(rv$exp, ignoreInit = TRUE, ignoreNULL = TRUE)

    # Annotation change reactives
    tx <- reactive({
      if(rv$curval == rv$initval) {message("Settings tx to init:"); init_tx}
      else {loadRegion(isolate(df()))}}) %>%
      bindCache(rv$curval) %>%
      bindEvent(rv$changed, ignoreNULL = TRUE)
    cds <- reactive({
      if(rv$curval == rv$initval) {
        message("Settings cds to init:"); init_cds}
      else {loadRegion(isolate(df()), "cds")}}) %>%
      bindCache(rv$curval) %>%
      bindEvent(rv$changed, ignoreNULL = TRUE)
    # gene_name_list <- reactiveVal(names_init)
    gene_name_list <- reactive({
      if(rv$curval == rv$initval) {
        message("Settings gene_list to init:"); init_gene_names}
      else {get_gene_name_categories(df())}}) %>%
      bindCache(rv$curval) %>%
      bindEvent(rv$changed, ignoreNULL = TRUE)
    # Speed (t1210-rc-speed-r3): load the new species' transcript and CDS annotation right after the gene and
    # isoform boxes were sent, while the user looks at them, so "Update plot" finds them cached (cold: ~0.7 s)
    observe(rc_prewarm_after_flush(session, function() {tx(); cds()})) %>%
      bindEvent(rv$changed, ignoreInit = TRUE)

  }
  )
}
org_and_study_changed_checker_collection <- function(input, output, session) {
  with(rlang::caller_env(), {
    # Init values
    org <- reactiveVal("ALL")
    experiments <- all_exp$name

    df <- reactiveVal({
      if(name(exp_init) == browser_options["default_experiment_meta"]) {
        print(paste("Loading exp:", name(exp_init)))
        print("- Init experiment loaded")
        exp_init
      } else {get_exp(browser_options["default_experiment_meta"],
                      experiments, .GlobalEnv, exps_dir)}
    })


    rv <- reactiveValues(lstval=isolate(df())@txdb,
                         curval=isolate(df())@txdb,
                         initval=isolate(df())@txdb,
                         genome = "ALL",
                         exp = name(isolate(df())),
                         changed=isolate(df())@txdb != exp_init@txdb)
    observe(update_rv_changed(rv), priority = 1) %>%
      bindEvent(rv$curval, ignoreInit = TRUE)
    observe({update_rv(rv, df)}) %>%
      bindEvent(df(), ignoreInit = TRUE)

    observe(if (org() != rv$genome) org(rv$genome)) %>%
      bindEvent(rv$genome, ignoreInit = TRUE, ignoreNULL = TRUE)
    observe({df(get_exp(rv$exp, experiments, envExp(df()), exps_dir))}) %>%
      bindEvent(rv$exp, ignoreInit = TRUE, ignoreNULL = TRUE)

    tx <- reactive({
      if(rv$curval == rv$initval) {message("Settings tx to init:"); tx_init}
      else {loadRegion(isolate(df()))}}) %>%
      bindCache(rv$curval) %>%
      bindEvent(rv$changed, ignoreNULL = TRUE)
    cds <- reactive({
      if(rv$curval == rv$initval) {
        message("Settings cds to init:"); cds_init}
      else {loadRegion(isolate(df()), "cds")}}) %>%
      bindCache(rv$curval) %>%
      bindEvent(rv$changed, ignoreNULL = TRUE)

    gene_name_list <- reactive({
      if(rv$curval == rv$initval) {
        message("Settings gene_list to init:"); names_init}
      else {get_gene_name_categories(df())}}) %>%
      bindCache(rv$curval) %>%
      bindEvent(rv$changed)
  }
  )
}


allsamples_observer_controller <- function(input, output, session) {
  with(rlang::caller_env(), {
  uses_libs <- FALSE # Assign for line below
  if (id == "selector") uses_gene <- FALSE
  study_and_gene_observers(input, output, session)
  })
}

#' Run a function in idle time after the current flush has been sent
#'
#' The function runs in the session's reactive domain, isolated, once the values of the current flush reached
#' the browser (session$onFlushed + later::later). Errors are ignored: the next real use recomputes.
#' @param session shiny session
#' @param fun function() to run
#' @return invisible NULL
#' @keywords internal
rc_prewarm_after_flush <- function(session, fun) {
  if (is.null(session)) return(invisible(NULL))
  session$onFlushed(function() later::later(function() {
    if (isTRUE(session$isClosed())) return()
    try(shiny::withReactiveDomain(session, shiny::isolate(fun())), silent = TRUE)
  }, 0), once = TRUE)
  invisible(NULL)
}
