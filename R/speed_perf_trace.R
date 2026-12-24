# Opt-in performance trace (load-time harness, rc_loadtime_20261224)
#
# Off by default and free when off: every hook first checks rc_perf_file(), which is NULL unless
# options(RiboCrypt.perf_trace = "<file>") or the environment variable RIBOCRYPT_PERF_TRACE (inherited by the
# async heatmap daemons) names a file. When on, each traced step appends one line:
#   <epoch ms at start> <pid> <duration ms> <label> [key=value ...]
# rc_perf_wrap() instruments whole functions by name (namespace RiboCrypt or another loaded namespace) for a
# profiling session, without editing them; the harness lists the functions (HARNESS.md).

#' File of the performance trace, or NULL (trace off)
#' @return character(1) or NULL
#' @keywords internal
rc_perf_file <- function() {
  f <- getOption("RiboCrypt.perf_trace")
  if (is.null(f)) {
    f <- Sys.getenv("RIBOCRYPT_PERF_TRACE")
    if (!nzchar(f)) return(NULL)
  }
  f
}

#' Append one trace line (no-op when the trace is off)
#' @param label character(1), step name (no spaces)
#' @param t0 start, epoch seconds (as.numeric(Sys.time()))
#' @param dur_ms duration in ms (NA: an instant mark)
#' @param ... key = value pairs added to the line (e.g. bytes = 1234)
#' @keywords internal
rc_perf_log <- function(label, t0 = as.numeric(Sys.time()), dur_ms = NA_real_, ...) {
  f <- rc_perf_file()
  if (is.null(f)) return(invisible(NULL))
  extra <- list(...)
  extra <- if (length(extra)) paste0(" ", paste0(names(extra), "=", vapply(extra, function(x) paste(format(x), collapse = ","), ""), collapse = " ")) else ""
  cat(sprintf("%.1f %d %.1f %s%s\n", t0 * 1000, Sys.getpid(), dur_ms, gsub("\\s+", "_", label), extra),
      file = f, append = TRUE)
  invisible(NULL)
}

#' Time an expression into the trace (the expression alone when the trace is off)
#' @param label character(1)
#' @param expr expression, evaluated once in the caller's frame
#' @return value of expr
#' @keywords internal
rc_perf <- function(label, expr) {
  if (is.null(rc_perf_file())) return(expr)
  t0 <- as.numeric(Sys.time())
  on.exit(rc_perf_log(label, t0, (as.numeric(Sys.time()) - t0) * 1000))
  expr
}

#' Instrument functions by name for a profiling session (each call becomes one trace line)
#'
#' The body is wrapped in place (formals, environment, missing() and substitute() keep working). With
#' \code{size = TRUE} the line also gets bytes = nchar of a character result (JSON serialisers). A wrapped
#' function that calls on.exit(add = FALSE) itself drops its line.
#' Call it only in a perf launcher; it does nothing while the trace is off.
#' @param fns character, function names
#' @param ns namespace name
#' @param size logical, log the result size
#' @return invisible character of the names wrapped
#' @keywords internal
rc_perf_wrap <- function(fns, ns = "RiboCrypt", size = FALSE) {
  if (is.null(rc_perf_file())) return(invisible(character()))
  env <- asNamespace(ns)
  done <- character()
  for (fn in fns) {
    if (!exists(fn, envir = env, inherits = FALSE)) next
    f <- get(fn, envir = env, inherits = FALSE)
    if (!is.function(f) || is.primitive(f) || isTRUE(attr(f, "rc_perf_wrapped"))) next
    label <- if (identical(ns, "RiboCrypt")) fn else paste0(ns, "::", fn)
    body(f) <- if (size) bquote({
      .rc_perf_t0 <- as.numeric(Sys.time())
      on.exit({
        .rc_perf_value <- returnValue(NULL)
        RiboCrypt:::rc_perf_log(.(label), .rc_perf_t0, (as.numeric(Sys.time()) - .rc_perf_t0) * 1000,
                                bytes = if (is.character(.rc_perf_value)) sum(nchar(.rc_perf_value, type = "bytes")) else NA)
      }, add = TRUE)
      .(body(f))
    }) else bquote({
      .rc_perf_t0 <- as.numeric(Sys.time())
      on.exit(RiboCrypt:::rc_perf_log(.(label), .rc_perf_t0, (as.numeric(Sys.time()) - .rc_perf_t0) * 1000), add = TRUE)
      .(body(f))
    })
    attr(f, "rc_perf_wrapped") <- TRUE
    locked <- bindingIsLocked(fn, env)
    if (locked) unlockBinding(fn, env)
    assign(fn, f, envir = env)
    if (locked) lockBinding(fn, env)
    done <- c(done, fn)
  }
  invisible(done)
}

#' Instrument the functions listed in the environment variable RIBOCRYPT_PERF_WRAP
#'
#' Comma separated entries "fn" (RiboCrypt), "ns::fn", optional suffix ":size" (log the result size), e.g.
#' "compute_collection_table,plotly::plotly_build,htmlwidgets::toJSON:size". Used by the perf launcher and by
#' the async daemons (rc_async_worker_init_expr()), so worker-side steps are traced too.
#' @return invisible character of the names wrapped
#' @keywords internal
rc_perf_wrap_env <- function() {
  spec <- Sys.getenv("RIBOCRYPT_PERF_WRAP")
  if (!nzchar(spec) || is.null(rc_perf_file())) return(invisible(character()))
  done <- character()
  for (e in trimws(strsplit(spec, ",", fixed = TRUE)[[1]])) {
    if (!nzchar(e)) next
    size <- grepl(":size$", e)
    e <- sub(":size$", "", e)
    ns <- if (grepl("::", e, fixed = TRUE)) sub("::.*$", "", e) else "RiboCrypt"
    fn <- sub("^.*::", "", e)
    if (!requireNamespace(ns, quietly = TRUE)) next
    done <- c(done, rc_perf_wrap(fn, ns = ns, size = size))
  }
  invisible(done)
}
