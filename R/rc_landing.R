# Landing page (app v2 phase 3, workflow T11): the bare app address opens Home.
#
# The static UI keeps `init_tab_focus` (default "browser") selected, so every old link without a hash
# (classic API "?dff=..&gene=..&go=TRUE", "?collection=..", "?level=..") behaves as before. Only an
# address with neither a hash nor a query string gets "#home" before Shiny starts: the routing of
# reactive_url() (and the early tab script of the speed work, when present) then opens Home.

#' Is this the bare app address (JS twin: rc_landing_script())
#' @param search,hash character(1): location.search ("?a=b" or "") and location.hash ("#tab" or "")
#' @return logical(1)
#' @keywords internal
rc_landing_is_root <- function(search = "", hash = "") {
  empty <- function(x, lead) is.null(x) || length(x) != 1L || is.na(x) || !nzchar(sub(paste0("^[", lead, "]"), "", x))
  empty(search, "?") && empty(hash, "#")
}

#' Head script that sends the bare app address to "#home"
#' @param home_enabled logical, the app has a Home page
#' @return a script tag, or NULL without Home
#' @keywords internal
rc_landing_script <- function(home_enabled = TRUE) {
  if (!isTRUE(home_enabled)) return(NULL)
  shiny::tags$head(shiny::tags$script(shiny::HTML(
    "(function(){ try { var l = window.location; if (l.hash.replace(/^#/, '') === '' && l.search.replace(/^\\?/, '') === '')
      history.replaceState(null, '', l.pathname + '#home'); } catch (e) {} })();")))
}
