#' Controls shared by Observatory URL capture, restore and autostart readiness.
#' @noRd
observatory_url_controls <- function() {
  list(
    select = c("gene", "tx", "frames_type", "colors", "summary_track_type", "frames_subset"),
    radio = "display_mode",
    slider = "kmer",
    numeric = c("extendLeaders", "extendTrailers", "collapsed_introns_width"),
    switch = c("viewMode", "other_tx", "collapsed_introns"),
    checkbox = c("add_uorfs", "add_translon", "add_translons_transcode", "log_scale",
                 "log_scale_protein", "phyloP", "mapability", "mappability_shading", "junction_track", "exon_strip", "withFrames", "summary_track", "local_y_max"),
    text = c("genomic_region", "zoom_range", "customSequence", "y_range")
  )
}

#' Load URL collection annotations before resolving gene and transcript defaults.
#' @noRd
observatory_url_collection_init <- function(state, experiments, initial, exps_dir) {
  experiment <- state$exp
  if (!shiny::isTruthy(experiment) || !experiment %in% experiments ||
      identical(experiment, name(initial))) return(NULL)
  df <- get_exp(experiment, experiments, .GlobalEnv, exps_dir)
  list(df = df, names = get_gene_name_categories(df),
       tx = loadRegion(df), cds = loadRegion(df, "cds"))
}

#' Normalize JSON controls, rejecting malformed or impossible scalar values.
#' @noRd
observatory_normalize_browser_settings <- function(settings) {
  if (is.null(settings)) return(list())
  if (!is.list(settings)) stop("Browser settings must be an object")
  controls <- observatory_url_controls()
  types <- rep(names(controls), lengths(controls))
  names(types) <- unlist(controls, use.names = FALSE)
  types <- c(types, go = "switch")
  if (is.null(settings$display_mode) && any(c("frames_type", "kmer") %in% names(settings))) settings$display_mode <- "manual"
  fields <- intersect(names(settings), names(types))
  stats::setNames(lapply(fields, function(field) {
    observatory_normalize_control(settings[[field]], field, types[[field]])
  }), fields)
}

#' @noRd
observatory_normalize_control <- function(value, field, type) {
  if (is.null(value)) return(NULL)
  value <- unlist(value, use.names = FALSE)
  if (field == "frames_subset") {
    if (!all(value %in% c("all", "red", "green", "blue"))) stop("Invalid frame subset")
    return(as.character(value))
  }
  if (length(value) != 1L || is.na(value)) stop("Invalid URL control: ", field)
  if (type %in% c("switch", "checkbox")) value <- as.logical(value)
  else if (type %in% c("numeric", "slider")) value <- as.numeric(value)
  else value <- as.character(value)
  if (is.na(value) || (is.numeric(value) && !is.finite(value))) stop("Invalid URL control: ", field)
  if (field == "kmer" && (value < 1 || value > 20)) stop("Invalid kmer")
  if (field %in% c("frames_type", "summary_track_type") &&
      !value %in% c("lines", "columns", "stacks", "area", "lines_alpha", "heatmap", "animate")) stop("Invalid display type")
  if (field == "display_mode" && !value %in% c("dynamic", "manual")) stop("Invalid display mode")
  if (field == "colors" && !value %in% c("R", "Color_blind")) stop("Invalid color theme")
  if (field == "y_range") browser_parse_y_range(value)
  value
}

#' Validate the versioned URL object before it reaches reactive UI code.
#' @noRd
observatory_validate_url_state <- function(state) {
  if (!is.list(state) || is.null(names(state))) stop("Invalid URL state")
  version <- state[["v"]]
  if (!is.null(version) && (length(version) != 1L || is.na(version) || version != 1)) stop("Unsupported URL version")
  for (field in c("exp", "view")) {
    value <- state[[field]]
    if (!is.null(value) && (!is.character(value) || length(value) != 1L || is.na(value))) stop("Invalid ", field)
  }
  state$browser <- observatory_normalize_browser_settings(state$browser)
  if (!is.null(state$selections)) observatory_validate_url_selections(state$selections)
  colors <- unlist(state$color_by, use.names = FALSE)
  if (!is.null(colors) && !is.character(colors)) stop("Invalid color columns")
  state
}

#' @noRd
observatory_validate_url_selections <- function(selections) {
  if (!is.list(selections)) stop("Invalid selections")
  ids <- unlist(selections$order, use.names = FALSE)
  if (!is.character(ids) || !length(ids) || anyNA(ids) ||
      any(!grepl("^[1-9][0-9]*$", ids)) || anyDuplicated(ids)) stop("Invalid selection IDs")
  active <- selections$active
  if (length(active) != 1L || !active %in% ids) stop("Invalid active selection")
  runs <- unlist(selections$runs, use.names = FALSE)
  if (!is.null(runs) && (!is.character(runs) || anyNA(runs))) stop("Invalid runs")
  for (field in c("p", "d", "labels")) {
    values <- selections[[field]]
    if (!is.null(values) && !is.list(values)) stop("Invalid selection map")
    for (id in names(values)) {
      value <- unlist(values[[id]], use.names = FALSE)
      if (field == "labels") {
        if (!is.character(value) || length(value) != 1L || is.na(value)) stop("Invalid label")
      } else if (length(value) && (!is.numeric(value) || anyNA(value) ||
                  any(!is.finite(value) | value != trunc(value) | value < 1 | value > length(runs)))) {
        stop("Invalid run indices")
      }
    }
  }
  invisible(NULL)
}

#' Single-locus Tracks request of an old Select > Browse URL
#'
#' The Browse sub-page of Select was removed (Selection flow, 2026-12-03); Single locus > Tracks is the
#' one track browser. Old Browse links (`#Observatory?obs_state=<state with view "browser">`, made by
#' its "Get URL" button) open Tracks with the same locus (transcript, gene) and the same selection
#' groups (one group per Browse selection, names = selection labels; a run in several selections goes
#' to the smallest one, rc_subset_from_selections()). Track display settings of the old state (frame
#' type, kmer, zoom, ...) are not carried over. Without a gene / transcript the request opens Tracks
#' with the selection only (level "select", tab "browser").
#' @param state parsed Observatory URL state (parse_observatory_url()) or NULL
#' @param organism character(1) or NULL, organism of the state's collection (needed for the subset)
#' @return rc_view_request or NULL (not a Browse URL)
#' @keywords internal
rc_legacy_browse_request <- function(state, organism = NULL) {
  if (!is.list(state) || !identical(state$view, "browser")) return(NULL)
  ok <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  br <- state$browser %||% list()
  gene <- if (ok(br$gene)) br$gene else NULL
  tx <- if (ok(br$tx)) br$tx else NULL
  subset <- NULL
  sel <- state$selections
  if (ok(organism) && is.list(sel) && length(sel$data_table_selections %||% sel$plot_selections)) {
    runs <- sel$data_table_selections %||% sel$plot_selections
    ids <- as.character(sel$index %||% names(runs))
    runs <- runs[ids]
    labels <- vapply(ids, function(id) {
      l <- sel$labels[[id]]
      if (ok(l)) l else paste("Selection", id)
    }, character(1))
    names(runs) <- make.unique(unname(labels))
    subset <- tryCatch(rc_subset_from_selections(runs, organism, label = "Browse selection"),
                       error = function(e) NULL)
  }
  tryCatch({
    if (is.null(tx %||% gene)) return(rc_view_request("select", subset, tab = "browser"))
    rc_view_request("single_locus", subset, locus = list(id = tx %||% gene, gene = gene), target = "browser")
  }, error = function(e) NULL)
}

#' Organism of a collection by name (all_exp table with columns name, organism)
#' @keywords internal
rc_collection_organism <- function(collection, all_exp) {
  if (!is.character(collection) || length(collection) != 1L || is.null(all_exp) || !"organism" %in% names(all_exp)) return(NULL)
  hit <- match(collection, all_exp$name)
  org <- if (is.na(hit)) NULL else as.character(all_exp$organism[hit])
  if (is.null(org) || is.na(org) || !nzchar(org)) {
    org <- sub("^all_samples-", "", collection)
    if (identical(org, collection)) return(NULL)
    org <- gsub("_", " ", org)
  }
  org
}
