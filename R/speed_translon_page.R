# Translons page speed (t1202-68, 2026-12-02): the work the page did per session (prepare the table,
# build the 60,784-row table widget with links, summarise and draw the atlas) is done once per process
# and table version and shared by all sessions; for the default species it is done at app start
# (rc_translon_preload()), and the module servers are built in idle time after a page load. Values are
# unchanged: the same functions run on the same inputs, only fewer times.

#' Prepared translon table of a species (derived rc_ columns, genome start codons, TI columns), once per
#' process and table / TI product version
#' @param df ORFik experiment of the species
#' @param table stored translon table (load_data_internal(); not modified)
#' @param ti_path character(1) or NULL, TI support product (translon_ti_product_path())
#' @return data.table, as translon_prepare_table() + translon_add_ti_columns(); shared: do not modify
#' @keywords internal
translon_page_table <- function(df, table, ti_path = NULL) {
  path <- translon_table_file(refFolder(df))
  stamp <- function(p) if (is.null(p)) "" else paste(p, format(as.numeric(file.mtime(p)), digits = 15))
  key <- paste(attr(table, "exp"), stamp(path), stamp(ti_path), nrow(table), sep = "|")
  rc_mem_cached("translon_page", key, function() {
    x <- translon_prepare_table(table, translon_genome_start_codons(df, table))
    if (is.null(ti_path)) x else translon_add_ti_columns(x, translon_ti_read_product(ti_path))
  }, max_n = 3L)
}

#' Filter values of the Table tab from its inputs, absent inputs = the sidebar's defaults
#'
#' The sidebar (predicted_translons_filter_ui()) starts with all classes and start classes, the full
#' length range of its slider, the first score column, no minimum, no biotype / method / localisation /
#' TI choice, structures off and an empty search. Before the sidebar is drawn these inputs are NULL;
#' filling them with the same defaults gives the same filter list before and after, so the table is
#' rendered once (was three times: NULL inputs, sidebar inputs, debounced search). Empty selections are
#' NULL, a missing / non-finite minimum is NULL (translon_apply_filters() ignores both).
#' @param inp list of input values: class, start_class, length (codons), score_column, score_min, biotype,
#'  method, localisation, ti, structures (character IDs or NULL), search
#' @param spec translon_filter_spec() of the table
#' @return list for translon_apply_filters()
#' @keywords internal
translon_filter_values <- function(inp, spec) {
  empty <- function(v) is.null(v) || !length(v) || (length(v) == 1L && is.na(v))
  or_null <- function(v) if (empty(v)) NULL else v
  len <- if (!empty(inp$length)) inp$length else if (!is.null(spec$length))
    c(floor(spec$length[1] / 3), ceiling(spec$length[2] / 3)) else NULL
  score_min <- suppressWarnings(as.numeric(or_null(inp$score_min)))
  list(class = inp$class %||% spec$classes, start_class = inp$start_class %||% spec$start_classes,
       length = if (!is.null(len)) as.numeric(len) * 3 else NULL,
       score_column = or_null(inp$score_column) %||% (if (length(spec$scores)) names(spec$scores)[1]),
       score_min = if (length(score_min) == 1L && is.finite(score_min)) score_min else NULL,
       biotype = or_null(inp$biotype), method = or_null(inp$method), localisation = or_null(inp$localisation),
       ti = or_null(inp$ti), structures = inp$structures, search = as.character(inp$search %||% ""))
}

#' Table widget of the Translons Table tab, once per table, filter set and access scope for all sessions
#'
#' Links (60,784 URLs, ~0.7 s) and the DataTables widget (column filters: DT counts the decimals of every
#' number, rounding; ~0.2 s alone, 1-2 s inside a large app process) were built per session and copied the
#' ~60 MB table twice. Now the widget is built once without the app URL; an app URL only prefixes the link
#' column (the host is a plain prefix of every link, make_rc_url()), which gives the widget
#' render_translon_datatable(translon_table_with_links(...)) would build for that host.
#' @param x filtered table (translon_apply_filters())
#' @param key list, table version + filters (plot_key of the page)
#' @param host character(1), app URL (getHostFromURL(session))
#' @param session Shiny session (namespace of the callbacks), or list(ns = NS(id))
#' @return DT widget (render_translon_datatable())
#' @keywords internal
translon_table_widget <- function(x, key, host, session) {
  base <- translon_table_widget_base(x, key, session)
  rc_app_memo(rlang::hash(list(base$id, host)), {
    w <- base$widget
    w$x$data$link <- paste0("<a href=", host, base$tails)
    w
  }, store = "translon_display", max_n = 4L)
}

#' Host-free table widget and link tails (translon_table_widget())
#' @inheritParams translon_table_widget
#' @return list(id, widget (links without host), tails (translon_link_tails()))
#' @keywords internal
translon_table_widget_base <- function(x, key, session) {
  can_export <- length(rc_access_export_buttons(list(TRUE))) > 0L
  id <- rlang::hash(list(key, attr(x, "exp"), rc_access_memo_scope(), can_export, session$ns("")))
  rc_app_memo(id, {
    shown <- translon_display_columns(x)
    tails <- translon_link_tails(shown)
    widget <- render_translon_datatable(translon_table_with_links(shown, "", tails), session,
                                        add_links = FALSE, selection = "single")
    list(id = id, widget = widget, tails = tails)
  }, store = "translon_widget_base", max_n = 4L)
}

#' Atlas figure, once per atlas, mode, device and source (translon_atlas_plot(); built at app start for the
#' default view, ~0.3 s)
#' @inheritParams translon_atlas_plot
#' @keywords internal
translon_atlas_plot_cached <- function(species, mode = "share", is_cellphone = FALSE, source = "translon_atlas") {
  mode <- mode %||% "share"
  rc_app_memo(rlang::hash(list(species, mode, isTRUE(is_cellphone), source)),
              translon_atlas_plot(species, mode, is_cellphone, source = source), store = "translon_atlas_plot", max_n = 8L)
}

#' References directory holding the species' translon tables (parent of the organism directories)
#' @keywords internal
translon_atlas_root <- function(all_exp, browser_options) {
  name <- browser_options["default_experiment_translon"] %|NA|% all_exp$name[grep("all_merged", all_exp$name)[1]]
  rc_app_memo(paste(name, rc_access_memo_scope()),
              dirname(refFolder(rc_read_experiment(name, validate = FALSE))), store = "translon_atlas_root", max_n = 8L)
}

#' Species table of the Atlas: one per process, access scope and 10 minutes (new / rebuilt translon
#' tables appear after that)
#' @param root translon_atlas_root()
#' @param progress logical, show a Shiny progress bar while species are summarised (needs a session)
#' @keywords internal
translon_atlas_cached <- function(root, progress = FALSE) {
  rc_app_memo(paste(root, rc_access_memo_scope(), floor(as.numeric(Sys.time()) / 600)), {
    tables <- translon_atlas_tables(root)
    s <- if (isTRUE(progress)) {
      withProgress(message = "Summarising translon tables", value = 0,
                   translon_atlas_summary(tables, translon_atlas_product_path(root),
                                          progress = function(i, n, sp) incProgress(1 / n, detail = sp)))
    } else translon_atlas_summary(tables, translon_atlas_product_path(root))
    translon_atlas_species(s)
  }, store = "translon_atlas", max_n = 4L)
}

#' Delay (s) after a session's first flush before the Translons module servers are built in the background
#' (on_first_tab(prewarm =)), or NULL to disable: `options(ribocrypt.translon_module_prewarm = FALSE)`.
#' Building them took ~0.3 s of the first click on Translons (closures compiled per session, observers'
#' first run); outputs stay suspended until the page is shown.
#' @noRd
rc_translon_module_prewarm_delay <- function() rc_prewarm_delay("prewarm_translons", "ribocrypt.translon_module_prewarm", 2)

#' Translons page data of the default species, without the app URL (app start)
#'
#' Atlas, stored table, prepared table (genome start codons, TI columns), default filter set, the
#' ortholog table and the gene classes of the species with orthologs (card conservation): what the
#' page computes on its first visit with the default species, under the same memo keys.
#' `options(ribocrypt.translon_preload = FALSE)` skips it at app start (then the first visit computes it).
#' @param all_exp experiments of the app
#' @param browser_options app browser options
#' @param atlas logical, also the Atlas subtab (FALSE in the app: its own start-up item, rc_translon_atlas_prerender())
#' @param orthologs logical, also the ortholog table and the gene classes of the ortholog species (FALSE in the
#'  app: its own start-up item, rc_translon_ortholog_prerender())
#' @param catch logical, return NULL on an error (FALSE: the error is raised, for the init log)
#' @return list(x = prepared table, filters, key = plot_key of the page) or NULL
#' @keywords internal
rc_translon_preload <- function(all_exp, browser_options, atlas = TRUE, orthologs = TRUE, catch = TRUE) {
  t0 <- Sys.time()
  out <- tryCatch({
    if (atlas) try(translon_atlas_plot_cached(translon_atlas_cached(translon_atlas_root(all_exp, browser_options)), "share", FALSE,
                                   source = shiny::NS("predicted_translons")("atlas")), silent = TRUE)
    sp <- translon_request_experiment(NULL, predicted_translons_experiments(all_exp)$name)
    d <- if (!is.null(sp)) load_data_internal(sp)
    if (is.null(d$translon_table)) NULL else {
      organism <- as.character(BiocGenerics::organism(d$df))
      x <- translon_page_table(d$df, d$translon_table, translon_ti_product_path(refFolder(d$df), organism))
      f <- translon_filter_values(list(), translon_filter_spec(x))
      path <- translon_table_file(refFolder(d$df))
      if (orthologs) rc_translon_ortholog_prerender(d$df, browser_options)
      key <- list(list(path, as.numeric(file.mtime(path))), f)  # plot_key of the page
      # the widget's DataTables style follows the bslib theme ("auto" -> bootstrap5 in a session): use the app's
      # theme here too, so the widget equals the one a session builds
      old_theme <- bslib::bs_global_set(rc_theme())
      tryCatch(translon_table_widget_base(translon_apply_filters(x, f), key, list(ns = shiny::NS("predicted_translons"))),
               finally = bslib::bs_global_set(old_theme))
      list(x = x, filters = f, key = key)
    }
  }, error = function(e) if (catch) NULL else stop(e))
  if (isTRUE(getOption("ribocrypt.verbose_prewarm", FALSE)))
    message(sprintf("translon preload %.2f s (%s)", as.numeric(difftime(Sys.time(), t0, units = "secs")), !is.null(out)))
  out
}

#' Ortholog table of the default collection and the gene classes of the ortholog species' translon tables
#' (Translon card "Conservation"; the table is also what Single locus > Orthologs reads), in the shared caches
#' @param df ORFik experiment of the translon species (the default one: translon_request_experiment())
#' @param browser_options app browser options (default_experiment_meta: the collection holding the ortholog table)
#' @return invisible(number of ortholog pairs), 0 without an ortholog table
#' @keywords internal
rc_translon_ortholog_prerender <- function(df, browser_options) {
  s <- new.env(parent = emptyenv())
  rc_init_run_steps(rc_translon_ortholog_prerender_steps(function() df, browser_options, s))
  invisible(s$n %||% 0L)
}

#' Steps of rc_translon_ortholog_prerender() (rc_init_step(steps =)): the ortholog table, then the gene classes
#' of one ortholog species per step
#' @param df_fun function() returning the ORFik experiment of the translon species (called by the first step)
#' @param browser_options app browser options
#' @param state environment: `n` = number of ortholog pairs (0 without an ortholog table) after the first step
#' @return rc_init_steps() list (the first step adds the species steps)
#' @keywords internal
rc_translon_ortholog_prerender_steps <- function(df_fun, browser_options, state = new.env(parent = emptyenv())) {
  rc_init_steps(function() {
    state$n <- 0L
    df <- df_fun()  # evaluated here: inside an S4 dispatch an rc_init_unavailable() would be rewrapped as an error
    plan <- rc_translon_ortholog_plan(df, browser_options)
    if (is.null(plan)) return(NULL)
    state$n <- plan$n
    rc_init_steps(lapply(plan$paths, function(p) function() { try(translon_species_gene_classes(p), silent = TRUE); NULL }))
  })
}

#' First part of rc_translon_ortholog_prerender(): ortholog table (cached) and the translon tables of its species
#' @return NULL without an ortholog table, else list(n = ortholog pairs, paths = translon tables of the species)
#' @keywords internal
rc_translon_ortholog_plan <- function(df, browser_options) {
  organism <- as.character(BiocGenerics::organism(df))
  coll <- tryCatch(rc_read_experiment(browser_options[["default_experiment_meta"]], validate = FALSE), error = function(e) NULL)
  src <- ortholog_table_source(if (!is.null(coll)) rc_collection_dir(coll))
  orth <- if (!is.null(src)) ortholog_table_option(src)
  if (is.null(orth) || !nrow(orth)) return(NULL)
  info <- ortholog_table_info(src)
  if (!is.null(info)) rc_init_note(paste0(
    if (identical(info$source, "precomputed")) "precomputed" else
      paste0("not precomputed", if (nzchar(info$reason %||% "")) paste0(" (", info$reason, ")"), ": run build_ortholog_table_product()"),
    if (is.numeric(info$seconds) && !is.na(info$seconds)) sprintf(", table %.1f s", info$seconds)))
  tables <- translon_atlas_tables(dirname(refFolder(df)))
  # plain vector scan (~0.2 s): a data.table subset on organism_a alone would build a second index (~2 s)
  targets <- unique(orth$organism_b[orth$organism_a == ortholog_norm_organism(organism)])
  list(n = nrow(orth), paths = tables$path[ortholog_norm_organism(tables$organism) %in% targets])
}
