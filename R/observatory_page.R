observatory_ui <- function(id, meta_experiment_list, browser_options, metadata = NULL) {
  ns <- shiny::NS(id)

  shiny::tabPanel(
    "Select", value = "Observatory", icon = shiny::icon("filter"),
    shiny::tabsetPanel(
      id = ns("observatory_view"),
      observatory_selector_ui(ns("selector"), meta_experiment_list, browser_options, metadata = metadata),
      rc_with_share_link(observatory_browser_ui(ns("browser_obs"), browser_options), "share_tracks")  # phase 3 T5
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
  subset_in = shiny::reactive(NULL),
  request = shiny::reactive(NULL),
  collection_request = shiny::reactive(NULL),
  gene = shiny::reactive(NULL)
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
      subset_in = subset_in,
      collection_request = collection_request, gene = gene
    )

    # App v2: a track-browser request shows its own subset (e.g. one clicked library) until the
    # builder's subset changes; it opens the "Browse" view.
    request_dataset <- shiny::reactiveVal(NULL)
    shiny::observeEvent(selections$dataset(), request_dataset(NULL), ignoreNULL = FALSE, ignoreInit = TRUE)
    browser_request <- shiny::reactiveVal(NULL)
    observatory_view_routing(session, request, collection_request, request_dataset, browser_request)
    browser_dataset <- shiny::reactive(request_dataset() %||% selections$dataset())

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
        explorer_dataset = browser_dataset,
        request = shiny::reactive(browser_request())
      )
    }, ignoreInit=FALSE)
    # App v2: the active rc_subset (NULL = all libraries) and the level chosen for it
    # (list(level = "single_locus" | "meta_loci" | "global", n)); the app switches tab.
    list(rv = rv, subset = selections$dataset, level = selections$level,
         collection = selections$meta_experiment_df)
  })
}

#' Which Observatory view (Select libraries / Browse) a request opens
#'
#' A track-browser request (single_locus, target browser) opens "Browse" with its own subset; a NEW
#' collection request opens "Select libraries". The collection request that is already there when the
#' module starts (e.g. the collection of the page's link) is ignored: it would override a track-browser
#' request made in the same flush (MegaBrowser "Open in track browser" opened Select libraries and never
#' drew; full test 2026-12-02).
#' @param session module session
#' @param request,collection_request reactives
#' @param request_dataset,browser_request reactiveVals set from a track-browser request
#' @keywords internal
observatory_view_routing <- function(session, request, collection_request, request_dataset, browser_request) {
  shiny::observeEvent(request(), {
    r <- request()
    shiny::req(is_rc_view_request(r), r$level == "single_locus", identical(r$target, "browser"))
    request_dataset(r$subset)
    browser_request(r)
    shiny::updateTabsetPanel(session, "observatory_view", selected = "Browse")
  })
  shiny::observeEvent(collection_request(),
    shiny::updateTabsetPanel(session, "observatory_view", selected = "Select libraries"), ignoreInit = TRUE)
  invisible(NULL)
}
