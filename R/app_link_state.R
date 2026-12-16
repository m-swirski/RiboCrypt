# Link state (2026-12-13): one mechanism for what a "Copy link" carries and how an opened link is applied.
#
# 1. Schema: rc_link_schema() lists, per level, the page settings a link carries (key, input id, allowed values,
#    default). The same table builds the link (rc_link_capture()) and applies it (rc_link_apply()); a round-trip test
#    runs over every key. Values equal to the default are left out of the link (short, stable links).
# 2. Precedence (Håkon 2026-12-13): a URL that carries any selection or setting wins, as a whole, over restored or
#    remembered state (last selection of Select, remembered gene); keys the URL does not carry fall to the
#    defaults, not to the remembered values. Without URL state: restored state, then defaults. rc_link_resolve() is
#    the pure rule, rc_link_query_has_state() decides whether a URL carries state.
# 3. Deferred apply: values are applied when their choices exist and read back before a success message
#    (rc_link_confirm()).
# 4. Canonical address bar: after a request is resolved (unknown gene replaced, preset overrides folded in) the
#    address bar is replaced with the link of what is shown (rc_link_canonical_server()).
# Old links keep working: every key is optional, unknown keys are ignored, aliases stay (rc_view_request.R).

#' Version of packed link state (the `v` field of packed JSON such as the Heatmap view `hv=`); unknown keys of a
#' link are ignored, so older apps open newer links with their own defaults for the new keys
#' @keywords internal
rc_link_schema_version <- function() 1L

#' Page settings each level's link carries
#'
#' @return named list (level) of named lists (query key) of list(input = input id relative to the app root,
#'  choices = allowed values (character) or NULL, default = value left out of the link,
#'  type = "radio" / "select" / "checkbox" / "numeric")
#' @keywords internal
rc_link_schema <- function() {
  list(
    # QA 2026-12-13 overnight 03: QC Library chart settings; Collection tab view (scope, grouping, axes, colour)
    qc = list(
      qc_mapper = list(input = "qc-lib_mapper", choices = c("all", "unique"), default = "all", type = "radio", tab = "library"),
      qc_anchor = list(input = "qc-lib_anchor", choices = c("TIS", "TTS"), default = "TIS", type = "radio", tab = "library"),
      qc_scope = list(input = "qc-scope", choices = c("all", "subset"), default = "all", type = "radio", tab = "collection"),
      qc_grade_by = list(input = "qc-grade_by", choices = c("YEAR", "INHIBITOR", "study", "CELL_LINE", "TISSUE", "adapter"),
                         default = "YEAR", type = "select", tab = "collection"),
      qc_colour = list(input = "qc-colour", choices = c("grade", "group", "INHIBITOR"), default = "grade", type = "select",
                       tab = "collection"),
      # choices are the collection's metrics: applied by the page when they are listed (deferred)
      qc_hist = list(input = "qc-hist_metric", choices = NULL, default = "frame0_top", type = "deferred", tab = "collection"),
      qc_x = list(input = "qc-x", choices = NULL, default = "psites_unique", type = "deferred", tab = "collection"),
      qc_y = list(input = "qc-y", choices = NULL, default = "frame0_top", type = "deferred", tab = "collection")),
    # link audit 2026-12-16 (1b): Meta-loci window and view settings (the sub-tab is `tab=`); group A / B are applied by
    # the page once the groups are listed (deferred)
    meta_loci = list(
      ml_window = list(input = "metalocus-window", choices = NULL, default = "-60,90", type = "range"),
      ml_norm = list(input = "metalocus-normalise", choices = c("share", "z", "raw"), default = "share", type = "radio"),
      ml_colour = list(input = "metalocus-heatmap_mode", choices = c("frame", "value"), default = "frame", type = "radio"),
      ml_min = list(input = "metalocus-min_psites", choices = NULL, default = "500", type = "numeric"),
      ml_order = list(input = "metalocus-order_by", choices = c("anchor", "depth"), default = "anchor", type = "radio"),
      ml_max = list(input = "metalocus-max_loci", choices = NULL, default = "500", type = "numeric"),
      ml_within = list(input = "metalocus-within_study", choices = c("TRUE", "FALSE"), default = "FALSE", type = "checkbox"),
      ml_a = list(input = "metalocus-group_a", choices = NULL, default = NULL, type = "deferred"),
      ml_b = list(input = "metalocus-group_b", choices = NULL, default = NULL, type = "deferred"))
  )
}

#' Text of a range input value (two numbers) as a link value ("-60,90"), NULL when it is not one
#' @keywords internal
rc_link_range_text <- function(v) {
  if (is.character(v) && length(v) == 1L) v <- suppressWarnings(as.numeric(strsplit(v, ",", fixed = TRUE)[[1]]))
  if (!is.numeric(v) || length(v) != 2L || anyNA(v)) return(NULL)
  paste(format(v, scientific = FALSE, trim = TRUE, drop0trailing = TRUE), collapse = ",")
}

#' Query keys of all schema settings
#' @keywords internal
rc_link_schema_keys <- function() unique(unlist(lapply(rc_link_schema(), names), use.names = FALSE))

#' Is a value allowed for a schema entry
#' @keywords internal
rc_link_value_ok <- function(entry, v) {
  if (identical(entry$type, "range")) return(!is.null(rc_link_range_text(v)))
  if (is.logical(v)) v <- if (isTRUE(v)) "TRUE" else "FALSE"
  if (!(length(v) == 1L && !is.na(v) && nzchar(as.character(v)))) return(FALSE)
  v <- as.character(v)
  if (!is.null(entry$choices)) return(v %in% entry$choices)
  if (identical(entry$type, "numeric")) return(!is.na(suppressWarnings(as.numeric(v))))
  TRUE
}

#' Settings of a level from its inputs (values equal to the default are left out)
#'
#' @param level character(1), a name of rc_link_schema()
#' @param values app input, or a named list keyed by input id
#' @param tab NULL, or the page sub-tab: only its settings (entries without `tab` always)
#' @return named list of character (rc_view_request settings), possibly empty
#' @keywords internal
rc_link_capture <- function(level, values, tab = NULL) {
  schema <- rc_link_schema()[[level]]
  if (!is.null(tab)) schema <- Filter(function(e) is.null(e$tab) || identical(e$tab, tab), schema)
  out <- list()
  for (k in names(schema)) {
    e <- schema[[k]]
    v <- tryCatch(values[[e$input]], error = function(err) NULL)
    if (!rc_link_value_ok(e, v)) next
    if (identical(e$type, "range")) v <- rc_link_range_text(v)
    if (is.logical(v)) v <- if (isTRUE(v)) "TRUE" else "FALSE"
    if (identical(e$type, "numeric")) v <- format(as.numeric(v), scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
    v <- as.character(v)
    if (!is.null(e$default) && identical(v, as.character(e$default))) next
    out[[k]] <- v
  }
  out
}

#' Settings of a request to apply on a level: input id -> value, invalid values dropped
#'
#' @param level character(1)
#' @param r rc_view_request
#' @param defaults logical, TRUE: keys the request does not carry get their default (the link wins as a whole)
#' @return list(values = named list input id -> value, dropped = character keys with invalid values)
#' @keywords internal
rc_link_settings_to_apply <- function(level, r, defaults = FALSE) {
  schema <- rc_link_schema()[[level]]
  values <- list(); dropped <- character()
  for (k in names(schema)) {
    e <- schema[[k]]
    v <- if (is_rc_view_request(r)) r$settings[[k]] else NULL
    if (!is.null(v) && !rc_link_value_ok(e, v)) { dropped <- c(dropped, k); v <- NULL }
    if (is.null(v) && isTRUE(defaults)) v <- e$default
    if (is.null(v)) next
    values[[e$input]] <- if (identical(e$type, "checkbox")) isTRUE(as.logical(v)) else
      if (identical(e$type, "numeric")) as.numeric(v) else
      if (identical(e$type, "range")) as.numeric(strsplit(rc_link_range_text(v), ",", fixed = TRUE)[[1]]) else as.character(v)
  }
  list(values = values, dropped = dropped)
}

#' Apply a request's settings to a level's inputs
#'
#' @param session the module session whose namespace the input ids are in, or the root session
#' @param level character(1)
#' @param r rc_view_request
#' @param prefix character(1), the module id prefix stripped from the root ids (e.g. "qc-"), "" for the root
#' @return named list input id (as in the schema) -> value applied (invisible)
#' @keywords internal
rc_link_apply <- function(session, level, r, prefix = "") {
  a <- rc_link_settings_to_apply(level, r)
  schema <- rc_link_schema()[[level]]
  types <- stats::setNames(vapply(schema, function(e) e$type, character(1)), vapply(schema, function(e) e$input, character(1)))
  for (id in names(a$values)) {
    if (identical(types[[id]], "deferred")) next  # the page applies it when the choices exist
    local_id <- if (nzchar(prefix) && startsWith(id, prefix)) substring(id, nchar(prefix) + 1L) else id
    v <- a$values[[id]]
    tryCatch(switch(types[[id]],
      radio = shiny::updateRadioButtons(session, local_id, selected = v),
      select = shiny::updateSelectInput(session, local_id, selected = v),
      checkbox = shiny::updateCheckboxInput(session, local_id, value = v),
      range = shiny::updateSliderInput(session, local_id, value = v),
      numeric = shiny::updateNumericInput(session, local_id, value = v)), error = function(e) NULL)
  }
  if (length(a$dropped)) tryCatch(shiny::showNotification(paste("The link's", paste(a$dropped, collapse = ", "),
    "value is not valid here; the default is used."), type = "warning", duration = 6, session = session), error = function(e) NULL)
  invisible(a$values)
}

# ------------------------------------------------------------------------------------------- precedence

#' URL keys that carry a selection or a view setting (Håkon 2026-12-13: any of them makes the link win over
#' restored state). `level=`, `collection=` / `org=` and `from=` alone are navigation, not state.
#' The selection keys are also listed in inst/js/umap_selection_restore.js (a test compares them).
#' @keywords internal
rc_link_state_keys <- function() {
  unique(c("subset", "subset_hash", "run", "runs", "study", "selection", "selections", "explorer_recipe", "libraries", "scope",
           "locus", "locus_set", "motif", "isoform", "region", "tab", "translon",
           rc_view_request_setting_fields(),
           # classic browser API and Observatory URLs; Atlas in numbers facet (census_share_url())
           "gene", "tx", "library", "obs_state", "census_species", "census_by"))
}

#' Does a URL carry any selection or setting?
#' @param query named list (parsed query string)
#' @param hash character(1), URL hash ("#tab?key=...")
#' @keywords internal
rc_link_query_has_state <- function(query = list(), hash = "") {
  hash <- as.character(hash %||% "")[1]; if (is.na(hash)) hash <- ""
  hash_query <- if (grepl("?", hash, fixed = TRUE)) names(shiny::parseQueryString(sub("^[^?]*\\?", "", hash))) else character()
  any(rc_link_state_keys() %in% c(names(query), hash_query))
}

#' Precedence of URL, restored and default state (pure)
#'
#' A URL that carries state wins as a whole: its keys over the defaults, restored values are not used. Without URL
#' state the restored state is used over the defaults. Keys are compared after dropping NULL / empty values.
#' @param url named list of the URL's state (NULL / empty: the URL carries none)
#' @param restored named list of restored / remembered state, or NULL
#' @param defaults named list
#' @return list(source = "url" / "restored" / "default", state = named list)
#' @keywords internal
rc_link_resolve <- function(url = NULL, restored = NULL, defaults = list()) {
  clean <- function(x) {
    x <- as.list(x %||% list())
    x[!vapply(x, function(v) is.null(v) || !length(v) || (length(v) == 1L && (is.na(v) || identical(v, ""))), logical(1))]
  }
  url <- clean(url); restored <- clean(restored); defaults <- as.list(defaults %||% list())
  if (length(url)) return(list(source = "url", state = utils::modifyList(defaults, url)))
  if (length(restored)) return(list(source = "restored", state = utils::modifyList(defaults, restored)))
  list(source = "default", state = defaults)
}

# ------------------------------------------------------------------------------------- deferred apply

#' Wait until inputs hold the expected values, then report
#'
#' Read-back of an applied link: `on_done(TRUE)` runs once every expected input equals its value (so a success
#' message never describes a state that was not committed), `on_done(FALSE, missing)` after `timeout_s`.
#' @param input module or root input
#' @param expected named list input id -> value
#' @param on_done function(ok, missing = character())
#' @param timeout_s numeric
#' @return the observer (invisible)
#' @keywords internal
rc_link_confirm <- function(input, expected, on_done, timeout_s = 20) {
  if (!length(expected)) { on_done(TRUE, character()); return(invisible(NULL)) }
  until <- Sys.time() + timeout_s
  obs <- NULL
  obs <- shiny::observe({
    same <- vapply(names(expected), function(id) {
      v <- input[[id]]
      length(v) == length(expected[[id]]) && length(v) >= 1L && identical(as.character(v), as.character(expected[[id]]))
    }, logical(1))
    if (all(same)) { obs$destroy(); return(on_done(TRUE, character())) }
    if (Sys.time() > until) { obs$destroy(); return(on_done(FALSE, names(expected)[!same])) }
    shiny::invalidateLater(250)
  })
  invisible(obs)
}

# ----------------------------------------------------------------------------- canonical address bar

#' Query of a request whose locus was resolved to another one by its page
#'
#' Only the resolution is taken from the page's committed view (the locus, e.g. a gene of another species replaced by
#' a default gene); everything else stays as the request asked for it (settings and subset are applied from the request
#' itself, and a view committed while the controls still arrive would describe an intermediate state).
#' @param r rc_view_request (the request that was applied)
#' @param view rc_view_request or NULL (the page's committed view)
#' @param collection character(1) or NULL
#' @return character(1) query ("?level=...") or NULL when the locus is the same / no view
#' @keywords internal
rc_link_canonical_query <- function(r, view, collection = NULL) {
  if (!is_rc_view_request(r) || !is_rc_view_request(view)) return(NULL)
  if (!identical(r$level, view$level) || !identical(r$target, view$target)) return(NULL)
  if (is.null(view$locus) || identical(r$locus$id, view$locus$id) || identical(r$isoform, view$locus$id)) return(NULL)
  r$locus <- view$locus
  r$isoform <- NULL
  app_share_link_url(r, "", collection = collection)
}

#' Keys of state$views that hold the committed view of a request's page
#' @keywords internal
rc_link_view_key <- function(r) {
  if (!is_rc_view_request(r)) return(NULL)
  if (identical(r$level, "single_locus")) return(if (identical(r$target, "megabrowser")) "single_locus_megabrowser")
  if (r$level %in% c("translons", "codon_atlas", "stop_atlas", "tis_atlas", "gene_card")) r$level else NULL
}

#' Replace the address bar with the link of the resolved view (one time per applied request)
#'
#' After rc_apply_view_request() the address bar holds the request's link; a page that resolves it to something
#' else (an unknown or other-species gene replaced by a default, preset overrides) commits a different view. The
#' first committed view after the request, while its tab is open, replaces the query of the current entry.
#' @param input,session root
#' @param state rc_app_v2_state()
#' @param timeout_s numeric, a view committed later than this is not a resolution of the request
#' @keywords internal
rc_link_canonical_server <- function(input, session, state, timeout_s = 60) {
  if (is.null(state$views)) return(invisible(NULL))
  armed <- NULL
  shiny::observeEvent(state$request(), {
    r <- state$request()
    key <- rc_link_view_key(r)
    armed <<- if (!is.null(key)) list(r = r, key = key, until = Sys.time() + timeout_s, before = shiny::isolate(state$views[[key]]))
  }, ignoreNULL = TRUE)
  shiny::observe({
    a <- armed
    if (is.null(a)) return()
    view <- state$views[[a$key]]
    if (Sys.time() > a$until) { armed <<- NULL; return() }
    if (!is_rc_view_request(view) || identical(view, a$before)) return()
    tab <- rc_view_request_tab(a$r)
    if (!identical(shiny::isolate(input$navbarID), tab)) return()
    armed <<- NULL
    col <- tryCatch(shiny::isolate(state$collection_request())$name %||% name(shiny::isolate(state$collection())),
                    error = function(e) NULL)
    if (identical(a$key, "single_locus_megabrowser")) col <- shiny::isolate(input[["browser_allsamp-dff"]]) %||% col
    q <- rc_link_canonical_query(a$r, view, col)
    if (!is.null(q)) shiny::updateQueryString(rc_history_entry(tab, q), mode = "replace", session = session)
  })
  invisible(NULL)
}
