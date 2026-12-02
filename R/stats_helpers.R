# Small statistics helpers shared by the pages (statistics review, 2026-12-01).

#' Evaluate an expression with a fixed random seed, then restore the caller's random number stream
#'
#' For randomised algorithms whose result is shown to the user (k-means starts): the same input must
#' give the same output on every call, without making later random draws of the session predictable.
#' @param seed integer seed; NULL evaluates `expr` unseeded
#' @param expr expression
#' @return the value of `expr`
#' @keywords internal
rc_with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv())
  on.exit(if (is.null(old)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  } else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  set.seed(seed)
  expr
}
