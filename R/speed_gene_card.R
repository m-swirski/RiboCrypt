# Gene tab (Single locus > Gene, module gene_card) speed pass (t1202-76, 2026-12-02): the page renders from the
# click / gene choice in about the time of one Shiny round trip plus the two Plotly draws.
#
# Where the time went (human collection, 4,390 Ribo-seq libraries, 17,100 metadata rows, app via load_all):
#   - per gene, ~1 s of R in the app process (0.33 s in a small process: allocations trigger full GCs in the big
#     app heap): Run digest of the library sizes for the product status key (each read), Run column of all three
#     product files re-read and compared, gene lookup by symbol / suffix over all genes, the metadata join and
#     group labels of all 17,100 metadata rows, then one data.table group with stats::median / quantile per
#     (group, study) and per group, computed twice (studies() and gene_card_stats()).
#   - two Plotly figures built by plot_ly() + plotly_build() per render (~40 ms each) and sent with the
#     builder's copy of the data (`attrs`, ~45 % of the 110-190 KB payload), drawn with Plotly.newPlot.
#   - first visit of the tab: the module server and its first gene built in the click's flush.
# What changed (values unchanged, tests/testthat/test_speed_gene_card.R compares with the old functions):
#   - gene_by_library_read(): Run list of the product read and checked once per product files (size + mtime),
#     only the gene's column read; gene lookup tables built once per gene table; the Run digest memoised.
#   - gene_card_libraries(): per-Run metadata columns (study, group, inhibitor, type, grade) joined once per
#     (Run list, metadata, grades); a gene only adds its counts.
#   - study medians and group statistics vectorised (gene_card_studies(), gene_group_stats()); exact
#     stats::median / stats::quantile(type 7) values.
#   - gene card data of a gene memoised per process (gene_card_gene_data(), shared memory cache), plots
#     bindCache'd, built figures sent without the builder data; later renders of a plot use Plotly.react.
#   - module server built in idle time after the first page flush (`options(ribocrypt.gene_card_prewarm = FALSE)`
#     turns it off) and the card of the start gene computed there (outputs rendered while hidden), the default
#     collection's gene card context and default gene computed at app start (`options(ribocrypt.gene_card_preload = FALSE)`).

#' Library sizes of a collection, read once per file version (process cache)
#' @param path libSizes file (collection_lib_sizes_file())
#' @return named numeric (collection_lib_sizes())
#' @keywords internal
collection_lib_sizes_cached <- function(path) {
  if (is.null(path) || !file.exists(path)) return(collection_lib_sizes(path))
  info <- file.info(path, extra_cols = FALSE)
  key <- paste(path, info$size, format(as.numeric(info$mtime), digits = 15))
  rc_mem_cached("lib_sizes", key, function() collection_lib_sizes(path), max_n = 8L)
}

#' Run list of a gene_by_library product directory, read and checked once per file version
#'
#' The same check as gene_by_library_read() made per read before: the `Run` column of every region file,
#' identical between the regions.
#' @param dir product directory
#' @param regions regions read
#' @return character, the Runs in row order of the region files
#' @keywords internal
gene_by_library_runs_cached <- function(dir, regions) {
  paths <- file.path(dir, gene_by_library_file(regions))
  info <- file.info(paths, extra_cols = FALSE)
  key <- paste(c(paths, info$size, format(as.numeric(info$mtime), digits = 15)), collapse = "|")
  hit <- gene_by_library_cache[[paste("runs", key)]]
  if (!is.null(hit)) return(hit)
  runs <- NULL
  for (p in paths) {
    r <- as.character(fst::read_fst(p, columns = "Run")$Run)
    if (is.null(runs)) runs <- r else if (!identical(r, runs)) stop("gene_by_library: Run order differs between regions")
  }
  assign(paste("runs", key), runs, envir = gene_by_library_cache)
  runs
}

#' Lookup tables of a product gene table (built once per table object)
#' @param genes gene_by_library_genes() / gene_by_library_genes_live()
#' @return environment: id (gene_id -> TRUE), symbol (upper-case symbol -> first gene_id); the last 4 tables kept
#' @keywords internal
gene_by_library_lookup <- function(genes) {
  # kept beside the table (an attribute would follow row subsets of it into the card's gene row)
  for (e in gene_by_library_cache$lookups) if (identical(e$genes, genes)) return(e$value)
  ids <- as.character(genes$gene_id)
  sym <- toupper(as.character(genes$symbol))
  first <- !duplicated(sym) & !is.na(sym)
  out <- new.env(parent = emptyenv(), size = 2L)
  out$id <- list2env(stats::setNames(as.list(rep(TRUE, sum(!is.na(ids) & nzchar(ids)))), ids[!is.na(ids) & nzchar(ids)]),
                     parent = emptyenv(), hash = TRUE)
  ok <- first & nzchar(sym)
  out$symbol <- list2env(stats::setNames(as.list(ids[ok]), sym[ok]), parent = emptyenv(), hash = TRUE)
  tab <- table(sym[!is.na(sym) & nzchar(sym)])
  out$symbol_n <- list2env(as.list(stats::setNames(as.integer(tab), names(tab))), parent = emptyenv(), hash = TRUE)
  assign("lookups", c(list(list(genes = genes, value = out)), utils::head(gene_by_library_cache$lookups, 3L)), envir = gene_by_library_cache)
  out
}

#' Exact per-group median (stats::median of each group's values)
#' @param value numeric
#' @param g integer group ids in 1..ng
#' @param ng number of groups
#' @return numeric(ng); NA for a group with an NA value
#' @keywords internal
rc_median_by <- function(value, g, ng) {
  out <- rep(NA_real_, ng)
  if (!length(value)) return(out)
  n <- tabulate(g, ng)
  bad <- tabulate(g[is.na(value)], ng) > 0L
  o <- order(g, value, method = "radix")
  v <- value[o]
  start <- cumsum(c(0L, n[-ng]))
  half <- (n + 1L) %/% 2L
  odd <- n %% 2L == 1L & !bad
  out[odd] <- v[start[odd] + half[odd]]
  even <- n %% 2L == 0L & n > 0L & !bad
  if (any(even)) {
    a <- v[start[even] + half[even]]; b <- v[start[even] + half[even] + 1L]
    # mean(c(a, b)) as median.default does (long double sum with its correction step)
    out[even] <- vapply(seq_along(a), function(k) mean(c(a[k], b[k])), numeric(1))
  }
  out
}

#' Study medians of a library table: one row per (group, study) in order of first appearance
#'
#' Same rows and values as `libs[, .(n_libraries = .N, value = stats::median(get(value))), by = .(group, study)]`.
#' @param libs data.table with columns group, study and `value`
#' @param value column with the values
#' @param group column with the groups
#' @return data.table(group, study, n_libraries, value)
#' @keywords internal
gene_card_studies <- function(libs, value = "cpm", group = "group") {
  grp <- as.character(libs[[group]]); study <- as.character(libs$study)
  if (!length(grp)) return(data.table::data.table(group = character(), study = character(), n_libraries = integer(), value = numeric()))
  key <- paste(grp, study, sep = "\r")
  u <- unique(key)
  g <- match(key, u)
  first <- match(seq_along(u), g)
  data.table::data.table(group = grp[first], study = study[first], n_libraries = tabulate(g, length(u)),
                         value = rc_median_by(as.numeric(libs[[value]]), g, length(u)))
}

#' Per-study median CPM and detection of a library table (gene_card_stats())
#'
#' Same as `libs[, .(value = stats::median(cpm), detected = any(cds >= min_count)), by = study]`.
#' @keywords internal
gene_card_per_study <- function(libs, min_count = 10) {
  study <- as.character(libs$study)
  u <- unique(study); g <- match(study, u); ng <- length(u)
  hit <- libs$cds >= min_count
  any_true <- tabulate(g[which(hit)], ng) > 0L
  any_na <- tabulate(g[is.na(hit)], ng) > 0L
  data.table::data.table(study = u, value = rc_median_by(as.numeric(libs$cpm), g, ng),
                         detected = ifelse(any_true, TRUE, ifelse(any_na, NA, FALSE)))
}

.gene_card_run_meta <- new.env(parent = emptyenv())

#' Per-Run columns of the gene card library table (gene_card_libraries()), memoised
#'
#' The join of the Runs to the app metadata (17,100 rows for human) and the QC grades does not depend on the
#' gene: it is made once per (Run list, metadata, grades) and reused for every gene (the last 4 kept).
#' @param runs character, Runs of the gene's count table
#' @param metadata app metadata (data.frame)
#' @param grades data.frame(Run, grade) or NULL
#' @return list(study, group, inhibitor, libtype, grade, no_meta, ribo), one value per Run
#' @keywords internal
gene_card_run_meta <- function(runs, metadata, grades = NULL) {
  for (e in .gene_card_run_meta$entries)
    if (identical(e$runs, runs) && identical(e$metadata, metadata) && identical(e$grades, grades)) return(e$value)
  md <- data.table::as.data.table(metadata)
  i <- match(runs, md$Run)
  col <- function(name) if (name %in% names(md)) as.character(md[[name]])[i] else rep(NA_character_, length(i))
  study <- col("BioProject")
  if (all(is.na(study))) study <- col("study_accession")
  libtype <- col("LIBRARYTYPE")
  value <- list(study = study, group = gene_group_label(md)[i], inhibitor = gene_card_inhibitor_label(col("INHIBITOR")),
                libtype = libtype, grade = if (is.null(grades)) NA_character_ else as.character(grades$grade)[match(runs, grades$Run)],
                no_meta = is.na(i) | is.na(study) | !nzchar(study), ribo = is.na(libtype) | libtype %in% gene_card_ribo_types())
  .gene_card_run_meta$entries <- c(list(list(runs = runs, metadata = metadata, grades = grades, value = value)),
                                   utils::head(.gene_card_run_meta$entries, 3L))
  value
}

.gene_card_tokens <- new.env(parent = emptyenv())

#' Process-wide token of an object, by identity (same object -> same token; equal copies may get a new one)
#' @keywords internal
rc_object_token <- function(x, store = "metadata") {
  entries <- .gene_card_tokens[[store]]
  for (e in entries) if (identical(e$x, x)) return(e$token)
  .gene_card_tokens$n <- (.gene_card_tokens$n %||% 0L) + 1L
  token <- paste0(store, .gene_card_tokens$n)
  .gene_card_tokens[[store]] <- c(list(list(x = x, token = token)), utils::head(entries, 3L))
  token
}

#' Data of the gene card for one gene, memoised per process
#'
#' Everything the card shows that does not depend on the plot settings: the gene's counts (gene_by_library_read()),
#' the library table with and without grade D, study medians, group statistics, headline numbers, translons and
#' orthologs; plus an environment for the ratio panels and built plots (gene_card_ratio_cached(),
#' gene_card_plot_cached()). Key: collection, gene, grade-D setting, product state, metadata object, QC grades.
#' @param df ORFik collection experiment
#' @param gene gene id of the product (the card's current gene)
#' @param metadata app metadata
#' @param lib_sizes named library sizes (collection_lib_sizes_cached())
#' @param show_d include libraries of QC grade D
#' @return list(counts, libs_all, libs, studies, group_stats, stats, translons, orthologs, memo) or NULL (gene not in the
#' collection)
#' @keywords internal
gene_card_gene_data <- function(df, gene, metadata, lib_sizes, show_d = FALSE) {
  cdir <- rc_collection_dir(df)
  dir <- gene_by_library_dir(cdir)
  st <- if (!is.null(lib_sizes)) gene_by_library_status(dir, names(lib_sizes)) else list(status = "none", built_at = "")
  qc <- tryCatch(qc_collection_data(df), error = function(e) NULL)
  key <- paste(ORFik::name(df), cdir %||% "", gene, isTRUE(show_d), st$status, st$built_at, dir %||% "",
               rc_object_token(metadata), rc_object_token(lib_sizes, "lib_sizes"), qc$key %||% "", sep = "|")
  rc_mem_cached("gene_card", key, function() {
    counts <- gene_by_library_read(cdir, gene, df = df, lib_sizes = lib_sizes)
    if (is.null(counts)) return(list(counts = NULL))
    grades <- if (!is.null(qc)) qc$table[, .(Run, grade)]
    libs_all <- gene_card_libraries(counts, metadata, grades, hide_grade_d = FALSE)
    libs <- if (isTRUE(show_d)) libs_all else libs_all[!grade %in% "D"]
    studies <- gene_card_studies(libs)
    g <- attr(counts, "gene")
    ref <- tryCatch(ORFik::refFolder(df), error = function(e) NULL)
    orth <- tryCatch(gene_card_orthologs(ortholog_table_option(ortholog_table_source(cdir)), as.character(BiocGenerics::organism(df)),
                                         c(g$gene_id, g$symbol)), error = function(e) NULL)
    list(counts = counts, libs_all = libs_all, libs = libs, studies = studies, group_stats = gene_group_stats(studies),
         stats = gene_card_stats(libs, studies = studies),
         translons = gene_card_translons(if (!is.null(ref)) translon_table_file(ref), g$gene_id),
         orthologs = orth, memo = new.env(parent = emptyenv()), key = key)
  }, max_n = 64L)
}

#' Leader / trailer ratio panel data of a gene card (memoised in the card)
#' @param card gene_card_gene_data()
#' @param region "leaders" or "trailers"
#' @keywords internal
gene_card_ratio_cached <- function(card, region = "leaders") {
  k <- paste0("ratio_", region)
  hit <- card$memo[[k]]
  if (!is.null(hit)) return(hit)
  value <- gene_card_ratio(card$libs, attr(card$counts, "gene"), region)
  assign(k, value, envir = card$memo)
  value
}

#' Key of the active selection for the expression plot cache
#' @param sel gene_card_selection() or NULL
#' @keywords internal
rc_gene_card_subset_key <- function(sel) {
  if (is.null(sel)) return("none")
  digest::digest(list(sel$studies, sel$stats, sel$label), algo = "xxhash64")
}

#' Built gene card plot, memoised in the card
#' @param card gene_card_gene_data()
#' @param key character, every setting the plot depends on beyond the card's data
#' @param build function() returning the plotly figure
#' @keywords internal
gene_card_plot_cached <- function(card, key, build, payload = FALSE) {
  k <- paste(c("plot", key), collapse = "|")
  hit <- card$memo[[k]]
  if (!is.null(hit)) return(hit)
  value <- if (payload) build() else rc_plotly_payload(build())  # payload = TRUE: build() returns the payload itself
  assign(k, value, envir = card$memo)
  value
}

#' Output value of a plotly figure, as plotly::renderPlotly() sends it (computed once, sent many times)
#'
#' The steps of renderPlotly() + htmlwidgets::shinyRenderWidget(): plotly_build(), the widget's pre-render hook
#' (plotly_build() again), payload with JS evals and render hooks, web dependencies, JSON. Kept with the figure's
#' dependencies (attribute "deps") and plotly event ids (attribute "rc_plotly_events") for rc_render_plotly_payload().
#' @param p plotly htmlwidget
#' @return character(1) of class "json"
#' @keywords internal
rc_plotly_payload <- function(p) {
  instance <- plotly::plotly_build(p)
  instance$x$attrs <- NULL; instance$x$visdat <- NULL; instance$x$cur_data <- NULL  # not read by plotly.js
  events <- paste(instance$x$shinyEvents, instance$x$source, sep = "-")
  if (!is.null(instance$preRenderHook)) { instance <- instance$preRenderHook(instance); instance$preRenderHook <- NULL }
  x <- .subset2(instance, "x")
  deps <- .subset2(instance, "dependencies")
  payload <- list(x = x, evals = htmlwidgets::JSEvals(x), jsHooks = instance$jsHooks,
                  deps = lapply(htmltools::resolveDependencies(deps), shiny::createWebDependency))
  out <- utils::getFromNamespace("toJSON", "htmlwidgets")(payload)
  attr(out, "deps") <- deps
  attr(out, "rc_plotly_events") <- events
  out
}

#' renderPlotly() for a value made by rc_plotly_payload()
#'
#' Sends the stored payload; registers the figure's plotly events in the session (as plotly's
#' register_plot_events()) and its web dependencies, as renderPlotly() does on every render.
#' @param expr expression returning rc_plotly_payload() (or NULL)
#' @keywords internal
rc_render_plotly_payload <- function(expr, env = parent.frame(), quoted = FALSE) {
  func <- shiny::installExprFunction(expr, "func", env, quoted, label = "rc_render_plotly_payload")
  shiny::createRenderFunction(func, function(value, session, name, ...) {
    if (is.null(value)) return(NULL)
    rc_plotly_register_events(session, attr(value, "rc_plotly_events", exact = TRUE))
    lapply(htmltools::resolveDependencies(attr(value, "deps", exact = TRUE)), shiny::createWebDependency)
    value
  }, plotly::plotlyOutput, NULL)
}

#' Register plotly event ids in a session (plotly's register_plot_events(); event_data() needs them)
#' @param session Shiny session (or module session proxy)
#' @param ids character "<event>-<source>"
#' @keywords internal
rc_plotly_register_events <- function(session, ids) {
  if (is.null(session) || !length(ids)) return(invisible(NULL))
  have <- session$userData$plotlyShinyEventIDs
  if (!all(ids %in% have)) session$userData$plotlyShinyEventIDs <- unique(c(have, ids))
  invisible(NULL)
}

#' Expression plot of the gene card (study medians by tissue | cell line), built once per card and settings
#' @param card gene_card_gene_data()
#' @param scale "log" or "linear"; mode "top", "boxed" or "all" (input `rows`)
#' @param sel gene_card_selection() or NULL; is_phone logical; source plotly event source
#' @keywords internal
gene_card_expression_plot <- function(card, scale = "log", mode = "top", sel = NULL, is_phone = FALSE, source = NULL) {
  gene_card_plot_cached(card, c("expression", scale, mode, is_phone, source %||% "", rc_gene_card_subset_key(sel)), payload = TRUE, function() {
    rows <- rc_strip_rows(card$group_stats, sel, max_rows = if (identical(mode, "top")) 30L else 1000L, only_boxes = !identical(mode, "all"))
    rc_study_strip_payload(card$studies, rows, sel, scale = scale,
      x_title = paste0(if (is_phone) "CPM" else "CPM in the CDS", if (identical(scale, "log")) " (log scale)"),
      value_label = "CPM", digits = 1L, is_cellphone = is_phone, source = source)
  })
}

#' Leader / trailer : CDS plot of the gene card, built once per card and settings
#' @param card gene_card_gene_data()
#' @param region "leaders" or "trailers"
#' @keywords internal
gene_card_ratio_plot <- function(card, region = "leaders", is_phone = FALSE) {
  gene_card_plot_cached(card, c("ratio", region, is_phone), function() {
    r <- gene_card_ratio_cached(card, region)
    if (!is.null(r$message)) return(rc_plotly_payload(rc_empty_plot("")))
    col <- gene_card_colours()
    rows <- rc_strip_rows(r$stats, NULL, max_rows = 8L, only_boxes = sum(r$stats$box) > 0L)
    colours <- stats::setNames(ifelse(gene_card_is_initiation_inhibitor(rows$group), col[["selection"]], col[["main"]]), rows$group)
    rc_study_strip_payload(r$studies, rows, scale = "linear", x_title = if (is_phone) "log2 density ratio" else "log2 density ratio (0 = same density as the CDS)",
                           value_label = "log2 ratio", digits = 2L, row_colours = colours, zero_line = TRUE, is_cellphone = is_phone)
  }, payload = TRUE)
}

#' Outputs of the gene card page (rendered hidden once by an idle prewarm)
#' @keywords internal
gene_card_page_outputs <- function() c("title", "jumps", "notice", "tiles", "chips", "expression", "picked", "ratio_title",
                                       "ratio_sub", "ratio", "translon_title", "translons", "orthologs")

#' Render the gene card outputs once while the tab is hidden
#'
#' Sets suspendWhenHidden = FALSE on the page outputs until the flush in which the card data was first computed has
#' been sent, then back to TRUE (a gene chosen on another page later does not draw the hidden card).
#' @param output,session module output and session
#' @param card reactive gene_card_gene_data()
#' @keywords internal
gene_card_render_hidden_once <- function(output, session, card) {
  outs <- gene_card_page_outputs()
  for (o in outs) shiny::outputOptions(output, o, suspendWhenHidden = FALSE)
  obs <- shiny::observe({
    card()
    obs$destroy()
    session$onFlushed(function() for (o in outs) shiny::outputOptions(output, o, suspendWhenHidden = TRUE), once = TRUE)
  })
  invisible(obs)
}

#' Seconds after the first page flush at which a session builds the gene card module in idle time
#' (`options(ribocrypt.gene_card_prewarm = FALSE)` builds it on the first visit instead)
#' @keywords internal
rc_gene_card_prewarm_delay <- function() rc_prewarm_delay("prewarm_gene_card", "ribocrypt.gene_card_prewarm", 3)

#' Gene card of the default collection and gene, computed at app start
#'
#' Library sizes, product Run list, gene lookups, per-Run metadata join, the default gene's card data and its two
#' plots with the page's default settings, under the keys the page uses. `options(ribocrypt.gene_card_preload = FALSE)`
#' skips it (the first visit computes them).
#' @param browser_options app browser options (default_experiment_meta, default_gene_meta)
#' @param metadata app metadata (the object given to the server)
#' @param catch logical, return NULL on an error (FALSE: the error is raised, for the init log)
#' @return the card (gene_card_gene_data()) or NULL
#' @keywords internal
rc_gene_card_preload <- function(browser_options, metadata, catch = TRUE) {
  t0 <- Sys.time()
  out <- tryCatch({
    df <- rc_read_experiment(browser_options[["default_experiment_meta"]], validate = FALSE)
    if (grepl("^local", ORFik::name(df))) NULL else {
      ls <- collection_lib_sizes_cached(collection_lib_sizes_file(df))
      genes <- gene_by_library_gene_index(rc_collection_dir(df), df, ls)
      gid <- NULL
      for (x in c(browser_options[["default_gene_meta"]], browser_options[["default_gene"]], genes$gene_id[1]))
        if (is.null(gid)) gid <- gene_by_library_resolve(x %||% "", genes)
      rc_gene_card_warm_files(rc_collection_dir(df))
      card <- gene_card_gene_data(df, gid, metadata, ls, show_d = FALSE)
      if (!is.null(card$counts)) {
        gene_card_expression_plot(card, "log", "top", NULL, FALSE, shiny::NS("gene_card")("expr"))
        gene_card_ratio_plot(card, "leaders", FALSE)
      }
      card
    }
  }, error = function(e) if (catch) NULL else stop(e))
  if (isTRUE(getOption("ribocrypt.verbose_prewarm", FALSE)))
    message(sprintf("gene card preload %.2f s (%s)", as.numeric(difftime(Sys.time(), t0, units = "secs")), !is.null(out)))
  out
}

#' plotlyOutput whose later values are drawn with Plotly.react (inst/js/plotly_react_update.js)
#' @param id output id
#' @param height plotlyOutput height
#' @keywords internal
rc_plotly_react_output <- function(id, height = "auto") {
  htmltools::tagQuery(plotly::plotlyOutput(id, height = height))$addClass("rc-plotly-react")$allTags()
}

#' Script that makes "rc-plotly-react" plotly outputs update with Plotly.react
#' @keywords internal
rc_plotly_react_script <- function() {
  htmltools::singleton(shiny::tags$script(shiny::HTML(paste(readLines(system.file("js", "plotly_react_update.js", package = "RiboCrypt"),
                                                                    warn = FALSE), collapse = "\n"))))
}

#' Prerender of the gene card tab (inst/js/gene_card_prerender.js), only with the idle prewarm on
#'
#' CSS: a hidden tab pane marked "rc-prerender" keeps its width (zero height, visibility hidden) until the card's
#' plots are drawn once.
#' @keywords internal
gene_card_prerender_ui <- function() {
  if (is.null(rc_gene_card_prewarm_delay())) return(NULL)
  htmltools::tagList(
    shiny::tags$style(shiny::HTML(".tab-content > .tab-pane.rc-prerender:not(.active) { display: block !important; height: 0; overflow: hidden; visibility: hidden; pointer-events: none; }")),
    shiny::tags$script(shiny::HTML(paste(readLines(system.file("js", "gene_card_prerender.js", package = "RiboCrypt"), warn = FALSE), collapse = "\n"))))
}

#' Order in which the gene card outputs are computed and sent (first screen first)
#' @param output module output
#' @keywords internal
gene_card_output_priorities <- function(output) {
  # Shiny sends a flush's values in the reverse order of computation (lower priority = computed later = sent earlier)
  pr <- c(title = 5, tiles = 6, chips = 7, expression = 8, jumps = 9, notice = 10, picked = 11,
          ratio_title = 20, ratio_sub = 21, ratio = 22, translon_title = 23, translons = 24, orthologs = 25)
  for (o in names(pr)) shiny::outputOptions(output, o, priority = pr[[o]])
  invisible(NULL)
}

#' Compute the card of a gene the user is about to choose (gene box: highlighted option)
#'
#' Fills the per-process caches the page reads (gene_card_gene_data(), both plot payloads with the page's
#' current settings), so the choice itself only reads caches. Nothing is shown or sent.
#' @inheritParams gene_card_gene_data
#' @param scale,mode,subset,is_phone,source,region the page's current plot settings
#' @return the card, invisibly (NULL when the gene has none)
#' @keywords internal
gene_card_prefetch <- function(df, gene, metadata, lib_sizes, show_d = FALSE, scale = "log", mode = "top", subset = NULL,
                               is_phone = FALSE, source = NULL, region = "leaders") {
  if (!isTRUE(getOption("ribocrypt.gene_card_prefetch", TRUE))) return(invisible(NULL))
  card <- tryCatch(gene_card_gene_data(df, gene, metadata, lib_sizes, show_d = show_d), error = function(e) NULL)
  if (is.null(card$counts)) return(invisible(NULL))
  try({
    gene_card_expression_plot(card, scale, mode, gene_card_selection(card$libs, subset), is_phone, source)
    gene_card_ratio_plot(card, region, is_phone)
  }, silent = TRUE)
  invisible(card)
}

#' Client side of the prefetch: the gene box sends the option under the mouse, or the first match after typing
#' @param id module id
#' @keywords internal
gene_card_prefetch_script <- function(id = "gene_card") {
  if (!isTRUE(getOption("ribocrypt.gene_card_prefetch", TRUE))) return(NULL)
  ns <- shiny::NS(id)
  shiny::tags$script(shiny::HTML(sprintf(
    "(function () { var box = '%s', input = '%s', last = null, timer = null;
  function send(v) { if (!v || v === last || !window.Shiny || !Shiny.setInputValue) return; last = v;
    Shiny.setInputValue(input, {id: v, n: Math.random()}, {priority: 'event'}); }
  function soon(v) { clearTimeout(timer); timer = setTimeout(function () { send(v); }, 60); }
  function hook() { var el = document.getElementById(box); var s = el && el.selectize; if (!s) return false;
    s.on('load', function () { if (!s.isFocused || !(s.lastQuery || '').length) return;  // a typed query only
      var o = s.$dropdown_content.find('.option').first(); if (o.length) soon(o.attr('data-value')); });
    s.$dropdown.on('mouseenter', '.option', function () { if (s.isOpen) soon(this.getAttribute('data-value')); });
    s.on('item_add', function () { clearTimeout(timer); });
    return true; }
  function tryHook(n) { if (!hook() && n > 0) setTimeout(function () { tryHook(n - 1); }, 250); }
  if (window.jQuery) jQuery(document).one('shiny:connected', function () { tryHook(40); });
})();", ns("gene"), ns("prefetch"))))
}

.rc_strip_templates <- new.env(parent = emptyenv())

#' Payload of a study strip plot without plot_ly() / plotly_build() for every gene
#'
#' rc_study_strip_plot() builds four traces with plot_ly() and plotly_build() runs twice per render (~100 ms per
#' plot in the app). The figure's structure (traces, their defaults, layout defaults, config, events) depends only on
#' whether the plot has boxes, the axis scale, the zero line, the phone layout and the event source: one built figure
#' per structure is kept as a template, and a gene's plot is that template with the values of
#' rc_study_strip_parts() put in the same places. The result is checked to be the same payload as
#' rc_plotly_payload(rc_study_strip_plot(...)) (tests/testthat/test_speed_gene_card.R); plots the template cannot
#' represent (no rows, or a trace or axis with fewer than 2 values, which plotly may unbox) use the old path.
#' @inheritParams rc_study_strip_plot
#' @return rc_plotly_payload() value
#' @keywords internal
rc_study_strip_payload <- function(studies, rows, selection = NULL, scale = "log", x_title = "", value_label = "value",
                                   digits = 1L, row_colours = NULL, zero_line = FALSE, is_cellphone = FALSE, source = NULL) {
  slow <- function() rc_plotly_payload(rc_study_strip_plot(studies, rows, selection, scale, x_title, value_label, digits,
                                                            row_colours, zero_line, is_cellphone, source))
  if (!nrow(rows) || !isTRUE(getOption("ribocrypt.gene_card_fast_plots", TRUE))) return(slow())
  q <- rc_study_strip_parts(studies, rows, selection, scale, x_title, value_label, digits, row_colours, zero_line, is_cellphone)
  if (length(q$pts_x) < 2L || nrow(rows) < 2L || anyNA(q$pts_x) || anyNA(q$pts_y) || anyNA(q$sum_x) || (q$has_boxes && length(q$med$x) < 2L) || length(q$xaxis$tickvals %||% 1:2) < 2L)
    return(slow())
  key <- paste(q$has_boxes, identical(scale, "log"), zero_line, is_cellphone, source %||% "<none>", sep = "|")
  tpl <- .rc_strip_templates[[key]]
  if (is.null(tpl)) {  # the first plot of this structure: built the old way, kept as the template
    p <- rc_study_strip_plot(studies, rows, selection, scale, x_title, value_label, digits, row_colours, zero_line, is_cellphone, source)
    instance <- plotly::plotly_build(p)
    instance$x$attrs <- NULL; instance$x$visdat <- NULL; instance$x$cur_data <- NULL
    events <- paste(instance$x$shinyEvents, instance$x$source, sep = "-")
    if (!is.null(instance$preRenderHook)) { instance <- instance$preRenderHook(instance); instance$preRenderHook <- NULL }
    tpl <- list(x = .subset2(instance, "x"), jsHooks = instance$jsHooks, deps = .subset2(instance, "dependencies"), events = events)
    assign(key, tpl, envir = .rc_strip_templates)
  }
  x <- tpl$x
  i <- 0L
  if (q$has_boxes) {
    # plotly_build() drops the trailing gap (NA) of a line trace
    trim <- function(seg) { n <- length(seg$x); while (n > 0L && is.na(seg$x[n]) && is.na(seg$y[n])) n <- n - 1L; list(x = seg$x[seq_len(n)], y = seg$y[seq_len(n)]) }
    w <- trim(q$whisk); m <- trim(q$med)
    hov <- function(v) ifelse(is.na(v), NA_character_, "skip")  # recycled per point, missing at the gaps
    x$data[[1]]$x <- w$x; x$data[[1]]$y <- w$y; x$data[[1]]$hoverinfo <- hov(w$x)
    x$data[[2]]$x <- m$x; x$data[[2]]$y <- m$y; x$data[[2]]$hoverinfo <- hov(m$x)
    i <- 2L
  }
  x$data[[i + 1L]]$x <- q$pts_x; x$data[[i + 1L]]$y <- q$pts_y; x$data[[i + 1L]]$customdata <- q$pts_customdata
  x$data[[i + 1L]]$marker$color <- q$pts_marker$color; x$data[[i + 1L]]$text <- q$pts_text
  x$data[[i + 1L]]$hoverinfo <- rep("text", length(q$pts_x))
  x$data[[i + 2L]]$x <- q$sum_x; x$data[[i + 2L]]$y <- q$sum_y; x$data[[i + 2L]]$text <- q$sum_text
  x$data[[i + 2L]]$hoverinfo <- rep("text", length(q$sum_x))
  x$layout$height <- q$height
  for (k in names(q$margin)) x$layout$margin[[k]] <- q$margin[[k]]
  x$layout$shapes <- q$shapes
  for (k in names(q$xaxis)) x$layout$xaxis[[k]] <- q$xaxis[[k]]
  for (k in names(q$yaxis)) x$layout$yaxis[[k]] <- q$yaxis[[k]]
  deps_payload <- lapply(htmltools::resolveDependencies(tpl$deps), shiny::createWebDependency)
  out <- rc_plotly_payload_json(x, tpl$jsHooks, deps_payload)
  attr(out, "deps") <- tpl$deps
  attr(out, "rc_plotly_events") <- tpl$events
  out
}


#' JSON of a plotly widget payload, as htmlwidgets' toJSON() writes it with plotly's to_JSON(), made faster
#'
#' jsonlite walks nested lists element by element (~50 us per node): the 30-40 box shapes of a strip plot were half
#' of the time. The payload is written piece by piece with the same function (plotly:::to_JSON arguments) and the
#' rectangle shapes, which all have the same fields, with jsonlite's vectorised number and string writers. Same string as
#' htmlwidgets:::toJSON(list(x, evals, jsHooks, deps)) (tested); a figure with JavaScript evals uses that path.
#' @param x widget x (plotly_build() output's x)
#' @param jsHooks the widget's jsHooks
#' @param deps web dependencies (createWebDependency())
#' @return character(1) of class "json"
#' @keywords internal
rc_plotly_payload_json <- function(x, jsHooks, deps) {
  evals <- htmlwidgets::JSEvals(x)
  js <- function(v) as.character(jsonlite::toJSON(v, digits = 50, auto_unbox = TRUE, force = TRUE, null = "null", na = "null",
                                                  time_format = "%Y-%m-%d %H:%M:%OS6"))
  if (length(evals)) return(utils::getFromNamespace("toJSON", "htmlwidgets")(list(x = x, evals = evals, jsHooks = jsHooks, deps = deps)))
  obj <- function(v, field = function(k, e) js(e)) {
    if (!length(v)) return(js(v))
    paste0("{", paste0(vapply(names(v), function(k) paste0(js(k), ":", field(k, v[[k]])), ""), collapse = ","), "}")
  }
  shapes <- function(sh) {
    if (!length(sh)) return(js(sh))
    rect_names <- c("type", "xref", "yref", "layer", "x0", "x1", "y0", "y1", "fillcolor", "line")
    is_rect <- vapply(sh, function(e) identical(names(e), rect_names) && identical(e$type, "rect") && identical(names(e$line), c("color", "width")) &&
                        all(lengths(e) == c(1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 2L)), logical(1))
    n <- sum(cumprod(is_rect))  # leading rectangles
    if (n < 2L) return(js(sh))
    r <- sh[seq_len(n)]
    num <- utils::getFromNamespace("num_to_char", "jsonlite")      # jsonlite's own scalar writers, vectorised
    str <- utils::getFromNamespace("deparse_vector", "jsonlite")
    f <- function(k) { v <- vapply(r, function(e) e[[k]], if (k %in% c("x0", "x1", "y0", "y1")) numeric(1) else character(1))
                       if (is.numeric(v)) num(v, digits = 50) else str(v) }
    lc <- str(vapply(r, function(e) e$line$color, character(1)))
    lw <- num(vapply(r, function(e) as.numeric(e$line$width), numeric(1)), digits = 50)
    rect_json <- paste0("[", paste0('{"type":', f("type"), ',"xref":', f("xref"), ',"yref":', f("yref"), ',"layer":', f("layer"),
                                    ',"x0":', f("x0"), ',"x1":', f("x1"), ',"y0":', f("y0"), ',"y1":', f("y1"), ',"fillcolor":', f("fillcolor"),
                                    ',"line":{"color":', lc, ',"width":', lw, '}}', collapse = ","), "]")
    rest <- if (n < length(sh)) vapply(sh[-seq_len(n)], js, "") else character()
    paste0("[", paste(c(substr(rect_json, 2L, nchar(rect_json) - 1L), rest), collapse = ","), "]")
  }
  x_json <- obj(x, function(k, e) {
    if (identical(k, "layout")) obj(e, function(k2, e2) if (identical(k2, "shapes")) shapes(e2) else js(e2))
    else if (identical(k, "data")) paste0("[", paste(vapply(e, js, ""), collapse = ","), "]")
    else js(e)
  })
  structure(paste0("{\"x\":", x_json, ",\"evals\":", js(evals), ",\"jsHooks\":", js(jsHooks), ",\"deps\":", js(deps), "}"), class = "json")
}


#' Read the gene_by_library product files once in a background process (operating system file cache)
#'
#' A gene's three columns are read from the product files (~100-300 MB each for human). From disk a column read
#' takes 11-24 ms, from the file cache ~4.5 ms (the fst header of ~20,000 columns); a new gene paid ~80-110 ms
#' for the three reads in the app. A detached, niced `cat > /dev/null` of the files at app start fills the cache
#' without blocking R. `options(ribocrypt.gene_card_warm_files = FALSE)` skips it.
#' @param collection_dir collection directory
#' @return the files given to cat (invisibly) or NULL
#' @keywords internal
rc_gene_card_warm_files <- function(collection_dir) {
  if (!isTRUE(getOption("ribocrypt.gene_card_warm_files", TRUE)) || .Platform$OS.type != "unix") return(invisible(NULL))
  dir <- gene_by_library_dir(collection_dir)
  if (is.null(dir)) return(invisible(NULL))
  files <- file.path(dir, gene_by_library_file(gene_by_library_regions()))
  files <- files[file.exists(files)]
  if (!length(files) || !nzchar(Sys.which("cat"))) return(invisible(NULL))
  cmd <- paste(if (nzchar(Sys.which("nice"))) "nice -n 19", "cat", paste(shQuote(files), collapse = " "), "> /dev/null 2>&1")
  try(system(cmd, wait = FALSE, ignore.stdout = TRUE, ignore.stderr = TRUE), silent = TRUE)
  invisible(files)
}
