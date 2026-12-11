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
  rc_init_step(item = "qc", unavailable = no_collection, defer = TRUE, expr = qc_prerender(collection))
  rc_init_step(item = "qc_collection", unavailable = no_collection, defer = TRUE,
               expr = qc_prerender(collection, tabs = "collection"))
  # Ortholog table + gene classes of the ortholog species (Translon card conservation, Orthologs page, gene card)
  rc_init_step(item = "translon_orthologs", defer = TRUE, expr = {
    sp <- translon_request_experiment(NULL, predicted_translons_experiments(all_exp)$name)
    if (is.null(sp)) rc_init_unavailable("no species with a translon table")
    if (!rc_translon_ortholog_prerender(rc_read_experiment(sp, validate = FALSE), browser_options))
      rc_init_unavailable("no ortholog table (<collection>/app_products/ortholog_table.fst or options(RiboCrypt.ortholog_table))")
  })
  # All-species ortholog index (R/ortholog_species_index.R, ~2 s): species with an ortholog of a gene, fast loci
  rc_init_step(item = "ortholog_index", defer = TRUE, expr = {
    if (is.null(ortholog_species_index_read()))
      rc_init_unavailable("no all-species ortholog index (options(RiboCrypt.ortholog_species_index) or <processed_data>/ortholog_tables/ortholog_species_index/)")
  })
  # Atlas in numbers: tables and default plots (desktop and phone), shared by all sessions
  rc_init_step(item = "census", unavailable = no_metadata, defer = TRUE,
               expr = census_prerender(metadata, all_exp, all_exp_meta$name))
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
  tabs <- match.arg(tabs)
  df <- rc_read_experiment(collection, validate = FALSE)
  d <- qc_collection_data(df)
  if (!nrow(d$table)) rc_init_unavailable(paste(collection, "has no libraries"))
  if (is.null(qc_library_table()) && !identical(d$source, "frames"))
    rc_init_unavailable("no library QC table (options(RiboCrypt.library_qc)) and no collection frame table")
  dir <- rc_collection_dir(df)
  run <- rc_qc_example_run(d$table, NULL) %||% d$table$Run[1]
  study_runs <- d$table[study == d$table[Run == run]$study[1]]$Run
  quiet <- function(expr) try(expr, silent = TRUE)
  if (tabs == "library") {
    study <- qc_runs_data(d, study_runs)
    quiet(qc_collection_matrices(d, "all"))
    quiet(qc_register_lengths()); quiet(qc_reshift_log()); quiet(qc_cell_identity())
    quiet(qc_motif_profile(dir, "TIS", study_runs, c(-30L, 60L)))
    quiet(qc_motif_band(dir, "TIS", c(-30L, 60L)))
    quiet(qc_read_lengths_raw(study$table[Run == run]$study_dir, run))
    quiet(qc_prerender_outputs(df, run))
  } else {
    quiet(qc_collection_matrices(d, "unique"))
    quiet(qc_motif_profile(dir, "TTS", study_runs, c(-60L, 30L)))
    quiet(qc_motif_band(dir, "TTS", c(-60L, 30L)))
    quiet(qc_gene_annotation(df))
  }
  invisible(nrow(d$table))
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
