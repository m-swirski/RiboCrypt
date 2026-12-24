# Process-wide pre-renders of the app (2026-12-08): what RiboCrypt_app() computes once per process so the first
# visitor of a page does not wait for it. Which items run is decided by the pre-render level and the item
# options (rc_prerender_items(), rc_init_log.R); every item logs one line (rc_init_step()).

#' Run the process-wide pre-renders of an app
#'
#' "start" items run now (before the app listens), "deferred" items after "Listening", one per event-loop
#' turn (rc_init_defer(): a waiting request is served between two items), shortest first so more pages are
#' warm sooner (seconds measured on the human collection, 2026-12-08): Translons atlas (0.4), its extra
#' figures ("all", 0.6), QC library page (1-3), QC collection tabs ("all", 1.3), ortholog table (1-3
#' precomputed, 7-10 live), Atlas in numbers (3-4), Translons table (5-8), gene card (10-14; reuses the
#' ortholog table). The Translons table and the gene card ran before "Listening" until 2026-12-08.
#' @param all_exp,all_exp_meta,metadata,browser_options as prepared by RiboCrypt_app() (rc_parameter_setup())
#' @return invisible(NULL)
#' @keywords internal
rc_app_prerender <- function(all_exp, all_exp_meta, metadata, browser_options) {
  collection <- if (!is.null(all_exp_meta) && nrow(all_exp_meta) > 0L) browser_options[["default_experiment_meta"]]
  no_collection <- if (is.null(collection) || is.na(collection) || !nzchar(collection)) "no collection in the app"
  no_metadata <- if (is.null(metadata)) "no metadata"
  # Translons > Atlas: species summary and default figure
  rc_init_step(item = "translon_atlas", defer = TRUE, expr = rc_translon_atlas_prerender(all_exp, browser_options))
  rc_init_step(item = "translon_atlas_views", defer = TRUE,
               expr = rc_translon_atlas_prerender(all_exp, browser_options, views = "extra"))
  # QC, ortholog table and Atlas in numbers run as steps (one queue turn each): a visitor waits for one step
  rc_init_step(item = "qc", unavailable = no_collection, defer = TRUE,
               steps = if (is.null(no_collection)) qc_prerender_steps(collection))
  rc_init_step(item = "qc_collection", unavailable = no_collection, defer = TRUE,
               steps = if (is.null(no_collection)) qc_prerender_steps(collection, tabs = "collection"))
  # Ortholog table + gene classes of the ortholog species (Translon card conservation, Orthologs page, gene card)
  orth_state <- new.env(parent = emptyenv())
  rc_init_step(item = "translon_orthologs", defer = TRUE, steps = c(
    rc_translon_ortholog_prerender_steps(function() {
      sp <- translon_request_experiment(NULL, predicted_translons_experiments(all_exp)$name)
      if (is.null(sp)) rc_init_unavailable("no species with a translon table")
      rc_read_experiment(sp, validate = FALSE)
    }, browser_options, orth_state),
    function() {
      if (!isTRUE(orth_state$n > 0))
        rc_init_unavailable("no ortholog table (<collection>/app_products/ortholog_table.fst or options(RiboCrypt.ortholog_table))")
      NULL
    }))
  # All-species ortholog index (R/ortholog_species_index.R, ~2 s): species with an ortholog of a gene, fast loci
  rc_init_step(item = "ortholog_index", defer = TRUE, expr = {
    if (is.null(ortholog_species_index_read()))
      rc_init_unavailable("no all-species ortholog index (options(RiboCrypt.ortholog_species_index) or <processed_data>/ortholog_tables/ortholog_species_index/)")
  })
  # Atlas in numbers: tables and default plots (desktop and phone), shared by all sessions
  rc_init_step(item = "census", unavailable = no_metadata, defer = TRUE,
               steps = census_prerender_steps(metadata, all_exp, all_exp_meta$name))
  # Translons page data of the default species (prepared table, default filter set, card conservation)
  rc_init_step(item = "translon_table", defer = TRUE, expr = {
    if (is.null(rc_translon_preload(all_exp, browser_options, atlas = FALSE, orthologs = FALSE, catch = FALSE)))
      rc_init_unavailable("no translon table of the default species")
  })
  # Gene card (Single locus > Gene) of the default collection and gene
  rc_init_step(item = "gene_card", unavailable = no_collection %||% no_metadata, defer = TRUE, expr = {
    if (is.null(rc_gene_card_preload(browser_options, metadata, catch = FALSE)))
      rc_init_unavailable(paste(collection, "is a local collection"))
  })
  invisible(NULL)
}

#' Pre-render the Translons > Atlas subtab: species summary and figure, under the keys the page uses
#'
#' The species table is kept for 10 minutes (translon_atlas_cached()); the figures are kept per species table.
#' @param all_exp experiments of the app
#' @param browser_options app browser options
#' @param views "default": the figure a desktop session opens ("Share per class"); "extra": the counts
#'  figure and the phone figures
#' @return invisible(number of species)
#' @keywords internal
rc_translon_atlas_prerender <- function(all_exp, browser_options, views = c("default", "extra")) {
  views <- match.arg(views)
  root <- tryCatch(translon_atlas_root(all_exp, browser_options), error = function(e) NULL)
  if (is.null(root)) rc_init_unavailable("no merged experiment with a reference directory")
  species <- translon_atlas_cached(root)
  if (is.null(species) || !nrow(species)) rc_init_unavailable(paste("no translon tables under", root))
  source <- shiny::NS("predicted_translons")("atlas")
  todo <- if (views == "default") list(list("share", FALSE)) else list(list("count", FALSE), list("share", TRUE), list("count", TRUE))
  for (v in todo) translon_atlas_plot_cached(species, v[[1]], v[[2]], source = source)
  invisible(nrow(species))
}

#' Pre-render the QC page of a collection: the stored QC products the first visit reads, in the shared
#' memory cache under the keys the page uses
#'
#' "library" (what QC opens on): the collection QC data (library QC table, frame table, register flags,
#' grades: qc_collection_data()), the example library the page shows (rc_qc_example_run()) with its study,
#' the collection bands (frame-0 / read length matrices, start codon metaprofile) and the flag tables.
#' "collection": the unique-mapper matrices, the stop codon metaprofile and the gene annotation of the
#' "Periodicity at a gene" panel.
#' @param collection character(1), collection experiment name
#' @param tabs "library" or "collection"
#' @return invisible(number of libraries)
#' @keywords internal
qc_prerender <- function(collection, tabs = c("library", "collection")) {
  steps <- qc_prerender_steps(collection, tabs)
  rc_init_run_steps(steps)
  invisible(attr(steps, "state")$n)
}

#' Steps of qc_prerender() (rc_init_step(steps =)): the deferred start-up item runs one per queue turn, so a
#' visitor waits for at most one step (~0.1-1.5 s) instead of the whole page (~4 s)
#' @inheritParams qc_prerender
#' @return rc_init_steps() list; attribute "state" (environment) holds n (number of libraries) after the first step
#' @keywords internal
qc_prerender_steps <- function(collection, tabs = c("library", "collection")) {
  tabs <- match.arg(tabs)
  s <- new.env(parent = emptyenv())
  quiet <- function(expr) try(expr, silent = TRUE)
  setup <- function() {
    df <- rc_read_experiment(collection, validate = FALSE)
    d <- qc_collection_data(df)
    if (!nrow(d$table)) rc_init_unavailable(paste(collection, "has no libraries"))
    if (is.null(qc_library_table()) && !identical(d$source, "frames"))
      rc_init_unavailable("no library QC table (options(RiboCrypt.library_qc)) and no collection frame table")
    run <- rc_qc_example_run(d$table, NULL) %||% d$table$Run[1]
    study_runs <- d$table[study == d$table[Run == run]$study[1]]$Run
    s$df <- df; s$d <- d; s$dir <- rc_collection_dir(df); s$run <- run; s$study_runs <- study_runs
    s$n <- nrow(d$table)
    NULL
  }
  steps <- if (tabs == "library") list(
    setup,
    function() { s$study <- qc_runs_data(s$d, s$study_runs); NULL },
    function() { quiet(qc_collection_matrices(s$d, "all")); NULL },
    function() { quiet(qc_register_lengths()); quiet(qc_reshift_log()); quiet(qc_cell_identity()); NULL },
    function() { quiet(qc_motif_profile(s$dir, "TIS", s$study_runs, c(-30L, 60L))); NULL },
    function() { quiet(qc_motif_band(s$dir, "TIS", c(-30L, 60L))); NULL },
    function() { run <- s$run; quiet(qc_read_lengths_raw(s$study$table[Run == run]$study_dir, run)); NULL },
    function() { quiet(qc_prerender_outputs(s$df, s$run)); NULL })
  else list(
    setup,
    function() { quiet(qc_collection_matrices(s$d, "unique")); NULL },
    function() { quiet(qc_motif_profile(s$dir, "TTS", s$study_runs, c(-60L, 30L))); NULL },
    function() { quiet(qc_motif_band(s$dir, "TTS", c(-60L, 30L))); NULL },
    function() { quiet(qc_gene_annotation(s$df)); NULL })
  structure(rc_init_steps(steps), state = s)
}

#' Fill the shared Shiny cache (bindCache) with the default QC library panels
#'
#' bindCache() fills only when a renderer runs, so the first visitor after a start paid ~1.5 s of plot building
#' (frame usage, read lengths, start-codon profile, mapping, biotype) although the pre-render had read the data.
#' This runs the QC module once in a mock session (shiny::testServer) on the app cache, with the page's default
#' inputs and the example library, so the keys and values are those of a real first visit. Only effective when
#' called from the running app (the cache of the app is found with getShinyOption("cache")); otherwise it does
#' nothing. Switch off with `options(RiboCrypt.qc_prerender_outputs = FALSE)`.
#' @param df ORFik experiment of the collection
#' @param run character(1), library of the page default
#' @return invisible(TRUE) when the module ran
#' @keywords internal
qc_prerender_outputs <- function(df, run) {
  default_run <- run  # the module code below sees its own `run` reactive
  cache <- shiny::getShinyOption("cache")
  if (!isTRUE(getOption("RiboCrypt.qc_prerender_outputs", TRUE)) || is.null(cache)) return(invisible(FALSE))
  rc_isolated_test_server(suppressWarnings(shiny::testServer(qc_explorer_server, args = list(subset = shiny::reactive(NULL),
                                                                    collection = shiny::reactive(df)), {
    shiny::shinyOptions(cache = cache)  # the mock session has its own cache object: use the app's
    session$flushReact()
    session$setInputs(run = default_run, lib_mapper = "all", lib_anchor = "TIS")
    for (o in c("lib_frames", "lib_lengths", "lib_profile", "lib_mapping", "lib_biotype", "lib_ends")) try(output[[o]], silent = TRUE)
  })))
  invisible(TRUE)
}

#' Run shiny::testServer() inside a running app without touching the app's event loop
#'
#' MockShinySession$flushReact() (and setInputs()) end with later::run_now() on the current loop while the mock
#' session is the default reactive domain. In a running app that loop is the global loop httpuv uses, so a browser
#' connecting meanwhile got its ShinySession built inside the mock domain: its `input` reactiveValues registered
#' with the mock session's onDestroy, testServer() closed the mock session, and every later input message of that
#' browser failed with "Can't access reactive `input`; its module session has been destroyed". A private loop
#' keeps httpuv callbacks, other deferred start-up items and session callbacks on the global loop.
#' @param expr expression that calls shiny::testServer()
#' @return the value of expr
#' @keywords internal
rc_isolated_test_server <- function(expr) {
  later::with_temp_loop(expr)
}
