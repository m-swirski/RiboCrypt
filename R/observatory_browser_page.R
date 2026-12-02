observatory_browser_ui <- function(id, browser_options) {
  browser_ui_shared(
    id = id,
    browser_options = browser_options,
    title = "Browse",
    icon_name = "chart-line",
    include_global_init = FALSE,
    include_browser_sources = FALSE,
    include_library_controls = FALSE,
    include_download_button = FALSE,
    include_aux_outputs = FALSE,
    main_plot_output_id = "browser_plot",
    main_plot_height = "700px"
  )
}

#' Normalize a run vector used by observatory browser selections.
#' @noRd
observatory_clean_run_vector <- function(runs) {
  runs <- unique(as.character(runs %||% character()))
  runs[!is.na(runs) & nzchar(runs)]
}

#' Selection ids known to the observatory browser.
#' @noRd
observatory_browser_selection_ids <- function(selections, selection_index = NULL) {
  as.character(selection_index %||% names(selections) %||% character())
}

#' Active selection id constrained to the known selection ids.
#' @noRd
observatory_browser_active_selection_id <- function(active_selection_id, selection_ids) {
  selection_id <- as.character(active_selection_id %||% selection_ids[[1]])
  if (selection_id %in% selection_ids) selection_id else selection_ids[[1]]
}

#' TRUE when an empty selection should expand to all available runs.
#' @noRd
observatory_browser_should_expand_selection <- function(id, active_id, ids, label) {
  identical(label, "All merged") || (id == active_id && length(ids) == 1L)
}

#' Ensure every visible selection id has a slot in the selection list.
#' @noRd
observatory_browser_ensure_selection_slots <- function(selections, selection_ids) {
  for (id in selection_ids) {
    if (is.null(selections[[id]])) selections[[id]] <- NULL
  }
  selections
}

#' Expand empty All merged selections to the full run list.
#' @noRd
observatory_browser_expand_empty_selections <- function(selections, selection_ids,
                                                       active_id, labels, all_runs) {
  for (id in selection_ids) {
    selection <- observatory_clean_run_vector(selections[[id]])
    label <- labels[[id]] %||% ""
    if (length(selection) == 0 && length(all_runs) > 0 &&
        observatory_browser_should_expand_selection(id, active_id, selection_ids, label)) {
      selections[[id]] <- all_runs
    }
  }
  selections
}

#' Create the default observatory browser selection when none exists.
#' @noRd
observatory_browser_default_selection <- function(selections, active_selection_id, all_runs) {
  if (!length(all_runs)) return(selections)
  selection_id <- as.character(active_selection_id %||% "1")
  selections[[selection_id]] <- all_runs
  selections
}

observatory_resolve_library_selections <- function(
  library_selections,
  all_library_runs,
  active_selection_id = NULL,
  library_selection_labels = NULL,
  selection_index = NULL
) {
  selections <- library_selections %||% list()
  all_runs <- observatory_clean_run_vector(all_library_runs)

  selection_ids <- observatory_browser_selection_ids(selections, selection_index)
  if (length(selection_ids) == 0) {
    return(observatory_browser_default_selection(selections, active_selection_id, all_runs))
  }

  selections <- observatory_browser_ensure_selection_slots(selections, selection_ids)
  selection_id <- observatory_browser_active_selection_id(active_selection_id, selection_ids)
  observatory_browser_expand_empty_selections(
    selections, selection_ids, selection_id,
    library_selection_labels %||% list(), all_runs
  )
}

#' User info used by the observatory browser cache.
#' @noRd
observatory_browser_cache_user_info <- function(user_agent = NULL) {
  list(userAgent = user_agent,
       is_cellphone = isTRUE(grepl("Android|iPhone|iPad|iPod", user_agent, ignore.case = TRUE)),
       width = NULL, height = NULL)
}

#' Resolved library selections reactive for observatory browser plots.
#' @noRd
observatory_browser_library_selections <- function(library_selections,
                                                   all_library_runs,
                                                   active_selection_id,
                                                   library_selection_labels,
                                                   selection_index) {
  shiny::reactive({
    observatory_resolve_library_selections(
      library_selections = library_selections(),
      all_library_runs = all_library_runs(),
      active_selection_id = active_selection_id(),
      library_selection_labels = if (is.null(library_selection_labels)) NULL else library_selection_labels(),
      selection_index = if (is.null(selection_index)) NULL else selection_index()
    )
  })
}

#' Build observatory browser main-plot controller data.
#' @noRd
observatory_browser_main_controller <- function(input, tx, cds, df,
                                                library_selections,
                                                library_selection_labels,
                                                user_info = observatory_browser_cache_user_info,
                                                explorer_dataset = NULL, explorer_cache = NULL) {
  click_plot_browser_main_controller(
    input = input, tx = tx, cds = cds, libs = NULL, df = df,
    user_info = user_info,
    library_selections = library_selections,
    library_selection_labels = library_selection_labels,
    explorer_dataset = explorer_dataset, explorer_cache = explorer_cache
  )
}

#' Plotly browser plot for observatory library selections.
#' @noRd
observatory_browser_plot <- function(main_plot_controls, bottom_panel, session,
                                     templates = NULL) {
  browser_track_panel_shiny(
    main_plot_controls, bottom_panel, session,
    ylabels = names(main_plot_controls()$library_selections),
    profiles = main_plot_controls()$profiles,
    use_fst = TRUE,
    selected_libraries = main_plot_controls()$library_selections,
    templates = templates
  )
}

#' URL context passed to shared browser auxiliary outputs.
#' @noRd
observatory_browser_url_context <- function(selected_experiment, color_by,
                                           selection_index, library_selections,
                                           library_selection_labels,
                                           active_selection_id,
                                           observatory_url_state,
                                           kickoff) {
  list(
    selected_experiment = selected_experiment,
    color_by = color_by,
    selection_index = selection_index,
    library_selections = library_selections,
    library_selection_labels = library_selection_labels,
    active_selection_id = active_selection_id,
    observatory_url_state = observatory_url_state,
    kickoff = kickoff
  )
}

# TODO
# Add settings for kmer, leader and trailer extensions and aggregation method
observatory_browser_server <- function(
  id,
  df,
  library_selections,
  all_library_runs,
  library_selection_labels,
  gene_name_list, tx, cds, experiments, org,
  rv, browser_options,
  templates = NULL,
  selection_index = shiny::reactive(NULL),
  active_selection_id = shiny::reactive(NULL),
  selected_experiment = shiny::reactive(NULL),
  color_by = shiny::reactive(NULL),
  observatory_url_state = shiny::reactiveVal(NULL),
  explorer_dataset = shiny::reactive(NULL),
  request = shiny::reactive(NULL)
) {
  shiny::moduleServer(id, function(input, output, session) {
    # -- Gene / transcript input wiring ------------------------------------
    allsamples_observer_controller(input, output, session)
    experimental_unlock_server(input, output, session)
    explain_organism_observer(input, session, df)
    kickoff <- shiny::reactiveVal(FALSE)
    cache_user_info <- shiny::reactive(observatory_browser_cache_user_info(input$js_user_agent))
    resolved_library_selections <- observatory_browser_library_selections(
      library_selections, all_library_runs, active_selection_id,
      library_selection_labels, selection_index
    )

    explorer_cache <- new.env(parent = emptyenv())
    main_plot_controls <- shiny::reactive({
      shiny::req(input$tx)
      observatory_browser_main_controller(
        input, tx, cds, df, resolved_library_selections,
        library_selection_labels, user_info = cache_user_info,
        explorer_dataset = explorer_dataset(),
        explorer_cache = explorer_cache
      )
    }) |>
      shiny::bindCache(
        browser_controller_cache_version(),
        input_to_list(input, cache_user_info()),
        observatory_selection_cache_key(
          library_selections(),
          if (is.null(library_selection_labels)) NULL else library_selection_labels()
        ),
        selected_experiment(), explorer_dataset()$hash
      ) |>
      shiny::bindEvent(list(input$go, kickoff(), input$dynamic_view), ignoreNULL = TRUE, ignoreInit = TRUE)

    output$dynamic_display_status <- shiny::renderText({
      settings <- main_plot_controls()$dynamic_display
      shiny::req(isTRUE(settings$active))
      sprintf("Current: %s, k=%s", settings$type, settings$kmer)
    })

    # -- Plot rendering ----------------------------------------------------

    bottom_panel <- shiny::reactive({
      bottom_panel_shiny(main_plot_controls, templates = templates)
    }) |>
      shiny::bindCache(main_plot_controls()$hash_bottom) |>
      shiny::bindEvent(main_plot_controls(), ignoreNULL = TRUE)

    browser_plot <- shiny::reactive({
      observatory_browser_plot(
        main_plot_controls, bottom_panel(), session,
        templates = templates
      )
    }) |>
      shiny::bindCache(main_plot_controls()$hash_browser) |>
      shiny::bindEvent(list(bottom_panel(), main_plot_controls()$hash_browser), ignoreNULL = TRUE)

    output$browser_plot <- plotly::renderPlotly({
      browser_plot()
    }) |>
      shiny::bindCache(main_plot_controls()$hash_browser) |>
      shiny::bindEvent(browser_plot(), ignoreNULL = TRUE)

    # App v2: a single-locus request for the track browser (e.g. a library clicked in the
    # megabrowser) selects its gene / transcript and plots it.
    shiny::observeEvent(request(), {
      r <- request()
      shiny::req(is_rc_view_request(r), r$level == "single_locus", identical(r$target, "browser"))
      locus <- megabrowser_request_locus(r, gene_name_list())
      if (is.null(locus)) {
        shiny::showNotification(paste("Locus not found in this collection:", r$locus$id), type = "warning")
        shiny::req(FALSE)
      }
      gene_update_select(gene_name_list, selected = locus$gene)
      # The gene observers (and, on the first Browse open, the init round) reset the isoform after
      # the gene round trip, at a time that depends on the client: keep the requested isoform
      # pending, re-apply it whenever it is overwritten, and plot once it is selected.
      locus$until <- Sys.time() + 15
      pending_locus(locus)
      genes <- gene_name_list()
      shinyjs::delay(400, tx_update_select_isolated(locus$gene, genes, selected = locus$tx, page = id))
      shinyjs::delay(900, shiny::isolate({
        p <- pending_locus()
        if (!is.null(p) && identical(input$tx, p$tx)) { pending_locus(NULL); shinyjs::click("go") }
      }))
    })
    pending_locus <- shiny::reactiveVal(NULL)
    shiny::observeEvent(list(input$gene, input$tx), {
      p <- pending_locus()
      shiny::req(p)
      if (Sys.time() > p$until) return(pending_locus(NULL))
      if (identical(input$tx, p$tx)) {
        pending_locus(NULL)
        shinyjs::delay(300, shinyjs::click("go"))
      } else if (identical(input$gene, p$gene)) {
        tx_update_select_isolated(p$gene, gene_name_list(), selected = p$tx, page = id)
      }
    }, ignoreInit = TRUE)

    browser_coverage_download(output, main_plot_controls, browser_plot, input)
    module_additional_browser(input, output, session,
                              mode = "observatory",
                              observatory = observatory_browser_url_context(
                                selected_experiment, color_by, selection_index,
                                library_selections, library_selection_labels,
                                active_selection_id, observatory_url_state,
                                kickoff
                              )
    )
  })
}
