# Do not re-send a renderUI output whose HTML did not change (load-time perf, lt-a14).
# A renderUI whose inputs are invalidated again but give the same value is sent again and replaced in the
# browser. rank_issues was sent 4 times and rc_arrival twice for one Paper-preset click.

#' Remember the last value of one output
#' @return environment holding `value` and `has`, to pass to rc_output_changed()
#' @keywords internal
rc_output_memory <- function() {
  e <- new.env(parent = emptyenv())
  e$has <- FALSE
  e$value <- NULL
  e
}

#' Value of a renderUI, or a silent cancel when it equals the value sent before
#'
#' Call as the last step of a renderUI: `rc_output_changed(memory, html)`. The first value is always sent. An
#' identical value keeps the output as the browser shows it (req(cancelOutput = TRUE) sends nothing).
#' @param memory rc_output_memory() of this output (one per session)
#' @param value the value the renderUI would return
#' @return `value`
#' @keywords internal
rc_output_changed <- function(memory, value) {
  if (isTRUE(memory$has) && identical(memory$value, value)) shiny::req(FALSE, cancelOutput = TRUE)
  memory$value <- value
  memory$has <- TRUE
  value
}
