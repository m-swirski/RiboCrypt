# "Open this selection in Select": feature pages (study card, atlas in numbers, showcase, selection
# report) return
#   subset_out      reactive rc_subset: replace the active selection, stay on the page (report buttons)
#   select_request  reactive list(subset = rc_subset or NULL, collection = "all_samples-<Organism>" or NULL,
#                   n = counter): open the collection in Select and make the subset the active one
#   view_request    reactive rc_view_request (as every level module)
# rc_connect_feature() wires them to the app v2 state. A subset of another species can only be
# activated after Select has opened that collection (the subset builder drops Runs it does not
# know), so the request is kept pending and offered again until Select reports it as the active
# subset (or 20 s have passed).

#' Collection of an organism ("Homo sapiens" -> "all_samples-Homo_sapiens") if the app has it
#' @param organism character(1)
#' @param collections character, collection names of the app (all_exp_meta$name)
#' @return character(1) or NULL
#' @keywords internal
rc_organism_collection <- function(organism, collections) {
  if (!is.character(organism) || length(organism) != 1L || is.na(organism)) return(NULL)
  name <- paste0("all_samples-", gsub(" ", "_", organism))
  hit <- collections[tolower(collections) == tolower(name)]
  if (length(hit)) hit[1] else NULL
}

#' A select request (returned by feature pages)
#' @param subset rc_subset or NULL (NULL: only open the collection)
#' @param collection character(1) collection name or NULL (keep the open collection)
#' @return list with a unique counter, so the same request can be sent twice
#' @keywords internal
rc_select_request <- local({
  n <- 0L
  function(subset = NULL, collection = NULL) {
    if (!is.null(subset) && !is_rc_subset(subset)) stop("subset must be an rc_subset or NULL")
    n <<- n + 1L
    list(subset = subset, collection = collection, n = n)
  }
})

#' Apply a select request: open the collection in Select, activate the subset there
#' @param state rc_app_v2_state()
#' @param r rc_select_request()
#' @param session shiny session
#' @param retry_ms,max_tries the subset is offered to Select every `retry_ms` until it is active
#' @keywords internal
rc_apply_select_request <- function(state, r, session = shiny::getDefaultReactiveDomain(), retry_ms = 700, max_tries = 30L) {
  if (!is.list(r)) return(invisible(NULL))
  active_name <- function() tryCatch(ORFik::name(shiny::isolate(state$collection())), error = function(e) NULL)
  if (!is.null(r$collection) && !identical(active_name(), r$collection)) {
    k <- (shiny::isolate(state$collection_request())$n %||% 0L) + 1L
    state$collection_request(list(name = r$collection, n = k))
  }
  rc_switch_tab(session, "Observatory")
  x <- r$subset
  if (is.null(x)) return(invisible(r))
  tries <- 0L
  offer <- function() {
    if (is.null(session) || isTRUE(session$isClosed())) return()
    shiny::withReactiveDomain(session, shiny::isolate({
      if (identical(state$subset()$hash, x$hash)) return()
      tries <<- tries + 1L
      if (tries > max_tries) {
        shiny::showNotification("The selection could not be activated in Select (collection still loading?). Try again.",
                                type = "warning", duration = 6)
        return()
      }
      ready <- is.null(r$collection) || identical(active_name(), r$collection)
      if (ready) {
        y <- x
        attr(y, "offer") <- tries  # a changed attribute makes the reactiveVal fire again
        state$subset_back(y)
      }
      later::later(offer, retry_ms / 1000)
    }))
  }
  offer()
  invisible(r)
}

#' Connect a feature page to the app v2 state
#' @param state rc_app_v2_state()
#' @param out list returned by the page server (any of subset_out, select_request, view_request)
#' @param session shiny session
#' @keywords internal
rc_connect_feature <- function(state, out, session = shiny::getDefaultReactiveDomain()) {
  if (is.null(out)) return(invisible(NULL))
  if (shiny::is.reactive(out$subset_out)) shiny::observeEvent(out$subset_out(), {
    x <- out$subset_out()
    state$subset(x)       # every level reads this
    state$subset_back(x)  # Select shows it as the active subset
  }, ignoreNULL = TRUE)
  if (shiny::is.reactive(out$select_request)) shiny::observeEvent(out$select_request(),
    rc_apply_select_request(state, out$select_request(), session), ignoreNULL = TRUE)
  if (shiny::is.reactive(out$view_request)) shiny::observeEvent(out$view_request(),
    rc_apply_view_request(state, out$view_request(), session), ignoreNULL = TRUE)
  invisible(NULL)
}

#' Add the selection "Report" button at the top of a tab (temporary place until the context bar has it)
#' @param tab tabPanel
#' @param id module id of rc_subset_report_server()
#' @keywords internal
rc_with_report_button <- function(tab, id) {
  btn <- shiny::div(class = "rc-report-row", style = "display:flex; justify-content:flex-end; margin:4px 0;",
                    rc_subset_report_button_ui(id, label = "Selection report"))
  tab$children <- c(list(btn), tab$children)
  tab
}
