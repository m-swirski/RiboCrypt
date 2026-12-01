observatory_ui <- function(id, meta_experiment_list, browser_options) {
  ns <- shiny::NS(id)

  shiny::tabPanel(
    "Observatory",
    shiny::tabsetPanel(
      id = ns("observatory_view"),
      observatory_selector_ui(ns("selector"), meta_experiment_list, browser_options),
      observatory_browser_ui(ns("browser_obs"), browser_options)
    )
  )
}

observatory_server <- function(
  id,
  all_exp, df, experiments,
  gene_name_list, tx, cds, org,
  metadata, browser_options, rv,
  templates = NULL,
  clusters = shiny::reactive(NULL),
  subset_in = shiny::reactive(NULL)
) {
  shiny::moduleServer(id, function(input, output, session) {
    observatory_url_state <- shiny::reactiveVal(
      parse_observatory_url(
        query = shiny::isolate(shiny::getQueryString()),
        hash = shiny::isolate(session$clientData$url_hash)
      )
    )
    recipe <- explorer_recipe_from_hash(shiny::isolate(session$clientData$url_hash))
    if (!is.null(recipe$exp)) observatory_url_state(list(exp = recipe$exp, view = "umap"))
    browser_options <- observatory_browser_url_defaults(
      browser_options,
      shiny::isolate(observatory_url_state()),
      gene_name_list = shiny::isolate(gene_name_list())
    )
    observatory_url_state(observatory_resolve_browser_url_state(
      shiny::isolate(observatory_url_state()), browser_options
    ))

    shiny::observe({
      st <- observatory_url_state()
      if (is.null(st$view)) return()
      selected <- if (identical(st$view, "browser")) "Browse" else "Select libraries"
      shiny::updateTabsetPanel(session, "observatory_view", selected = selected)
    }) |> shiny::bindEvent(observatory_url_state(), ignoreInit = FALSE, once = TRUE)

    selections <- observatory_selector_server(
      "selector",
      all_exp, df, metadata, experiments, org, rv, browser_options,
      observatory_url_state = observatory_url_state,
      templates = templates,
      clusters = clusters,
      subset_in = subset_in
    )

    # The browser loads gene and transcript state; postpone it until its tab
    # is first opened so it cannot block the selector's initial plot.
    browser_started <- FALSE
    shiny::observeEvent(input$observatory_view, {
      if (!identical(input$observatory_view, "Browse") || browser_started) return()
      browser_started <<- TRUE
      observatory_browser_server(
        "browser_obs",
        selections$meta_experiment_df,
        shiny::reactive(selections$selected_libraries_snapshot()$data_table_selections),
        selections$all_library_runs,
        shiny::reactive(selections$selected_libraries_snapshot()$labels), gene_name_list,
        tx, cds, experiments, org, rv, browser_options,
        templates = templates,
        selection_index = shiny::reactive(selections$selected_libraries_snapshot()$index),
        active_selection_id = shiny::reactive(selections$selected_libraries_snapshot()$active_selection_id),
        selected_experiment = selections$selected_experiment,
        color_by = selections$color_by,
        observatory_url_state = observatory_url_state,
        explorer_dataset = selections$dataset
      )
    }, ignoreInit=FALSE)
    # App v2: the active rc_subset (NULL = all libraries) and the level chosen for it
    # (list(level = "single_locus" | "meta_loci" | "global", n)); the app switches tab.
    list(rv = rv, subset = selections$dataset, level = selections$level)
  })
}
