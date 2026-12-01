# App v2 wiring: one shared rc_subset for the three levels, the level chooser and rc_view_request
# navigation between tabs (PLAN.md, 2026-12-01). The app server keeps the state in
# rc_app_v2_state(); modules only read `subset` and return `subset_out` / `view_request`.

#' Navbar tab values of the app v2 levels (existing tab values are kept for old URLs)
#' @keywords internal
rc_level_tabs <- function() c(single_locus = "MegaBrowser", meta_loci = "metalocus", global = "global")

#' Navbar tab of a view request
#' @param r rc_view_request
#' @return character tab value
#' @keywords internal
rc_view_request_tab <- function(r) {
  stopifnot(is_rc_view_request(r))
  if (identical(r$level, "single_locus") && identical(r$target, "browser")) return("Observatory")
  rc_level_tabs()[[r$level]]
}

#' Read a view request from the page URL
#'
#' Looks at the query string and at the query part of the hash ("#MegaBrowser?motif=TIS"), so old
#' megabrowser links with a motif open the Meta-loci page. Other URLs give NULL.
#' @param query named list (shiny::getQueryString())
#' @param hash character, session$clientData$url_hash
#' @param known_runs character or NULL
#' @return rc_view_request or NULL
#' @keywords internal
rc_view_request_from_url <- function(query = list(), hash = NULL, known_runs = NULL) {
  q <- as.list(query)
  if (is.character(hash) && length(hash) == 1L && grepl("?", hash, fixed = TRUE)) {
    from_hash <- shiny::parseQueryString(sub("^[^?]*\\?", "", hash))
    q[names(from_hash)] <- from_hash
  }
  if (is.null(q$level) && is.null(q$motif)) return(NULL)
  rc_view_request_from_query(q, known_runs)
}

#' Shared app v2 state (one per session)
#'
#' subset: active rc_subset of all levels (NULL = all libraries); collection: ORFik experiment of the
#' active collection; subset_back: subsets sent back to the selector; clusters: megabrowser k-means
#' clusters offered to the selector; request: last rc_view_request; metrics: per-library metrics
#' sent to the Global level.
#' @keywords internal
rc_app_v2_state <- function() {
  list(subset = shiny::reactiveVal(NULL), collection = shiny::reactiveVal(NULL),
       subset_back = shiny::reactiveVal(NULL), clusters = shiny::reactiveVal(NULL),
       request = shiny::reactiveVal(NULL), metrics = shiny::reactiveVal(NULL))
}

#' Apply a view request: share its subset, remember it for the target module and switch tab
#' @param state rc_app_v2_state()
#' @param r rc_view_request or NULL
#' @param session shiny session
#' @keywords internal
rc_apply_view_request <- function(state, r, session = shiny::getDefaultReactiveDomain()) {
  if (!is_rc_view_request(r)) return(invisible(NULL))
  # A track-browser request carries a one-off subset (the clicked library); it does not replace the
  # active subset of the levels.
  if (!is.null(r$subset) && !identical(r$target, "browser")) {
    state$subset(r$subset)
    state$subset_back(r$subset)
  }
  state$request(r)
  rc_switch_tab(session, rc_view_request_tab(r))
  invisible(r)
}

#' Switch the navbar tab
#' @keywords internal
rc_switch_tab <- function(session, tab) shiny::updateNavbarPage(session, "navbarID", selected = tab)

#' Connect a module's outputs (subset_out, view_request, metrics_out) to the shared state
#' @param state rc_app_v2_state()
#' @param out list returned by a level module
#' @param subset_to "subset_back" (activated in the selector) or "clusters" (offered as a source)
#' @keywords internal
rc_connect_level <- function(state, out, subset_to = "subset_back",
                             session = shiny::getDefaultReactiveDomain()) {
  if (is.null(out)) return(invisible(NULL))
  if (shiny::is.reactive(out$subset_out)) shiny::observe({
    x <- out$subset_out()
    if (identical(subset_to, "clusters")) { state$clusters(x); return() }
    if (is.null(x)) return()
    state$subset_back(x)
    shiny::showNotification(sprintf("Subset '%s' sent to the selector (Select tab) and used by every level.", x$label),
                            type = "message")
  })
  if (shiny::is.reactive(out$view_request)) shiny::observe({
    r <- out$view_request()
    if (!is.null(r)) rc_apply_view_request(state, r, session)
  })
  if (shiny::is.reactive(out$metrics_out)) shiny::observe(state$metrics(out$metrics_out()))
  invisible(NULL)
}

#' Is the session's user agent a phone or tablet (same rule as URL_helpers: Android|iPhone|iPad|iPod)
#' @param session shiny session
#' @keywords internal
rc_session_is_cellphone <- function(session) {
  isTRUE(grepl("Android|iPhone|iPad|iPod", as.character(session$request$HTTP_USER_AGENT), ignore.case = TRUE))
}
