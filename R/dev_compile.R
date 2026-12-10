#' Is RiboCrypt loaded from source (pkgload / devtools::load_all) rather than installed?
#' @return logical(1)
#' @keywords internal
rc_is_dev_load <- function() {
  exists(".__DEVTOOLS__", envir = asNamespace("RiboCrypt"), inherits = FALSE)
}

#' Byte-compile the package functions of a development load in idle time
#'
#' An installed package is byte-compiled, functions defined inside functions included (module servers, observers).
#' Under `devtools::load_all()` nothing is: R's JIT compiles each new closure on its first call, and every session
#' creates new closures (module servers, handlers), so every session compiled again (measured 2026-12-09 on the human
#' app: ~3.5 s of compiler time in one Tracks session, first plot 7.1 s vs 3.4 s installed). This compiles the
#' namespace functions once, in chunks queued after "Listening" (rc_init_defer(): requests are served between two
#' chunks); later sessions run compiled code. Off with `options(RiboCrypt.dev_compile = FALSE)`; installed packages
#' are left alone.
#' @param chunk number of functions per event-loop turn
#' @return invisible(number of functions queued), 0 when off or not a development load
#' @keywords internal
rc_dev_compile <- function(chunk = 20L) {
  if (isFALSE(getOption("RiboCrypt.dev_compile", TRUE)) || !rc_is_dev_load()) return(invisible(0L))
  if (isTRUE(.rc_init_queue$dev_compile_queued)) return(invisible(0L))  # once per load (apps built per session)
  .rc_init_queue$dev_compile_queued <- TRUE
  ns <- asNamespace("RiboCrypt")
  fns <- Filter(function(n) {
    f <- get(n, envir = ns, inherits = FALSE)
    is.function(f) && !is.primitive(f)
  }, ls(ns, all.names = TRUE))
  if (!length(fns)) return(invisible(0L))
  groups <- split(fns, ceiling(seq_along(fns) / chunk))
  start <- rc_init_now(); done <- 0L
  lapply(groups, function(g) rc_init_defer(function() {  # lapply: each chunk keeps its own `g`
    for (n in g) {
      f <- get(n, envir = ns, inherits = FALSE)
      cf <- tryCatch(suppressWarnings(suppressMessages(compiler::cmpfun(f))), error = function(e) NULL)
      if (is.null(cf)) next
      locked <- bindingIsLocked(n, ns)
      if (locked) unlockBinding(n, ns)
      assign(n, cf, envir = ns)
      if (locked) lockBinding(n, ns)
    }
    done <<- done + length(g)
    if (done == length(fns) && is.null(rc_access_context()))
      message(sprintf("Development load: %d functions byte-compiled in idle time (%.1f s)", done, rc_init_now() - start))
  }))
  invisible(length(fns))
}
