observatory_ui <- function(id, meta_experiment_list, browser_options, metadata = NULL) {
  ns <- shiny::NS(id)
  # The Select page is the library selector only (UMAP, groups, level chooser). The former "Browse"
  # sub-page is removed (Selection flow, 2026-12-03): Single locus > Tracks is the one track browser,
  # old Browse links and requests open it (rc_legacy_browse_request(), rc_view_request_tab()).
  sel <- observatory_selector_ui(ns("selector"), meta_experiment_list, browser_options, metadata = metadata)
  do.call(shiny::tabPanel, c(list("Select", value = "Observatory", icon = shiny::icon("filter")), sel$children))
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
    # Old Observatory URLs (obs_state / explorer_recipe) restore the collection and the selection
    # groups here; an old Browse view (view = "browser") is opened in Tracks by the app server.
    observatory_url_state <- shiny::reactiveVal(
      parse_observatory_url(
        query = shiny::isolate(shiny::getQueryString()),
        hash = shiny::isolate(session$clientData$url_hash)
      )
    )
    recipe <- explorer_recipe_from_hash(shiny::isolate(session$clientData$url_hash))
    if (!is.null(recipe$exp)) observatory_url_state(list(exp = recipe$exp, view = "umap"))

    selections <- observatory_selector_server(
      "selector",
      all_exp, df, metadata, experiments, org, rv, browser_options,
      observatory_url_state = observatory_url_state,
      templates = templates,
      clusters = clusters,
      subset_in = subset_in,
      collection_request = collection_request, gene = gene
    )
    # App v2: the active rc_subset (NULL = all libraries) and the level chosen for it
    # (list(level = "single_locus" | "meta_loci" | "global", n)); the app switches tab.
    list(rv = rv, subset = selections$dataset, level = selections$level,
         collection = selections$meta_experiment_df)
  })
}
