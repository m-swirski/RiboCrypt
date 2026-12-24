# Do not re-send a renderUI output whose HTML did not change (load-time perf, lt-a14).
# A renderUI whose inputs are invalidated again but give the same value is sent again and replaced in the
# browser. rank_issues was sent 4 times and rc_arrival twice for one Paper-preset click.

#' Remember the last value of one output
#' @return environment holding `value`, `has` (the value was sent and nothing failed since), to pass to
#'   rc_output_begin() and rc_output_changed()
#' @keywords internal
rc_output_memory <- function() {
  e <- new.env(parent = emptyenv())
  e$has <- FALSE
  e$has_prev <- FALSE
  e$value <- NULL
  e
}

#' First call of a renderUI that uses rc_output_changed()
#'
#' Forgets that the last value is on screen until this run reaches rc_output_changed(): when the run stops on an
#' error or req() before that, the output was blanked or errored in the browser, so the next run sends its value
#' even if it equals the older one.
#' @param memory rc_output_memory() of this output
#' @return NULL, invisibly
#' @keywords internal
rc_output_begin <- function(memory) {
  memory$has_prev <- memory$has
  memory$has <- FALSE
  invisible(NULL)
}

#' Value of a renderUI, or a silent cancel when it equals the value sent before
#'
#' Call rc_output_begin(memory) first in the renderUI and rc_output_changed(memory, html) last. The first value is
#' always sent. An identical value keeps the output as the browser shows it (req(cancelOutput = TRUE) sends nothing).
#' @param memory rc_output_memory() of this output (one per session)
#' @param value the value the renderUI would return
#' @return `value`
#' @keywords internal
rc_output_changed <- function(memory, value) {
  force(value)
  if (isTRUE(memory$has_prev) && identical(memory$value, value)) {
    memory$has <- TRUE
    shiny::req(FALSE, cancelOutput = TRUE)
  }
  memory$value <- value
  memory$has <- TRUE
  value
}
