# Byte-compile the package closures in idle time (2026-12-24, load-time item a11).
#
# The app runs from devtools::load_all(): the closures are NOT byte-compiled (an installed package is, at install). R's JIT compiles
# a closure on its first/second call, in the middle of the visitor's request: measured on the first Heatmap (MegaBrowser) draw of a
# process, 40 of the 58 profile ticks of the gene-model plot (0.4 s) and 35 of 39 of the summary track (0.3 s) were the byte-code
# compiler (cmpfun), not the plot. Compiling all ~2800 closures takes ~40 s, so it runs after "Listening" in small chunks, hot paths
# (browser, heatmap, plots) first, and waits while a visitor is served (rc_bytecompile_wait()). The compiled closure replaces the
# binding in the namespace (and the attached package environment); the source, environment and attributes are unchanged, so the
# output is identical. A reference to the old closure (an S3 table entry) stays valid and is JIT-compiled by R as before.

#' Names of the package closures in compile order: hot paths first
#' @param ns namespace environment
#' @return character
#' @keywords internal
#' @noRd
rc_bytecompile_names <- function(ns = asNamespace("RiboCrypt")) {
  nm <- ls(ns, all.names = TRUE)
  is_fn <- vapply(nm, function(n) {
    f <- get0(n, envir = ns, inherits = FALSE)
    typeof(f) == "closure"
  }, logical(1))
  nm <- nm[is_fn]
  hot <- grepl(paste0("^(mb_|megabrowser|get_megabrowser|annotation_|createGeneModel|gene_|geneModel|combine_gene|flatten_gene|",
                      "colour_bars|geneTrack|trimOverlaps|createSinglePlot|singlePlot|summary_track|browser_|lineDe|addColumns|",
                      "allsamples|createMulti|plotly|rc_plotly|compute_collection|load_collection|build_browser|get_track|",
                      "get_meta_browser|rc_async|rc_blob|speed_|renderMegabrowser|rc_render)"), nm)
  c(nm[hot], nm[!hot])
}

#' Byte-compile closures of the package namespace in place (their binding), a few at a time
#' @param names character, closures to compile
#' @param ns namespace environment
#' @param budget seconds: stop after the first closure that ends past this time
#' @param yield function() returning TRUE to stop before the next closure
#' @return integer, number of closures compiled (attribute "visited": closures looked at, compiled or skipped)
#' @keywords internal
#' @noRd
rc_bytecompile_is_compiled <- function(f) {
  !inherits(try(utils::capture.output(compiler::disassemble(f)), silent = TRUE), "try-error")
}

rc_bytecompile_chunk <- function(names, ns = asNamespace("RiboCrypt"), budget = Inf, yield = function() FALSE) {
  pkg_env <- tryCatch(as.environment(paste0("package:", environmentName(ns))), error = function(e) NULL)
  start <- proc.time()[["elapsed"]]
  done <- 0L; done_n <- 0L
  for (n in names) {
    if (yield()) break  # a visitor is being served: stop before the next closure
    done_n <- done_n + 1L
    f <- get0(n, envir = ns, inherits = FALSE)
    if (typeof(f) == "closure" && !rc_bytecompile_is_compiled(f)) {
      g <- tryCatch(compiler::cmpfun(f), error = function(e) NULL)
      if (!is.null(g)) {
        for (env in list(ns, pkg_env)) {
          if (is.null(env) || !exists(n, envir = env, inherits = FALSE) || !identical(get(n, envir = env), f)) next
          locked <- bindingIsLocked(n, env)
          if (locked) unlockBinding(n, env)
          assign(n, g, envir = env)
          if (locked) lockBinding(n, env)
        }
        done <- done + 1L
      }
    }
    if (proc.time()[["elapsed"]] - start > budget) break
  }
  structure(done, visited = done_n)
}

#' Seconds a11's idle compile loop should wait: the quiet rule and the visitor waits of the start-up queue, but without
#' its max_wait cap and global deadline and without touching their state (review5 fix 3: the shared waiting_since let
#' this loop consume the queue's cap). The loop is a dev-only background task: it may wait as long as visitors keep coming.
#' @return numeric(1) seconds, 0 = compile now
#' @keywords internal
#' @noRd
rc_bytecompile_wait <- function(now = Sys.time()) {
  quiet <- suppressWarnings(as.numeric(getOption("RiboCrypt.deferred_quiet", 2)))
  if (length(quiet) != 1L || is.na(quiet) || quiet <= 0) return(0)
  last <- .rc_init_queue$activity
  since <- if (is.null(last)) Inf else as.numeric(difftime(now, last, units = "secs"))
  max(0, quiet - since, rc_init_visitor_wait(deadline = FALSE))
}

#' Compile the package in idle time: hot paths now (one deferred item), the rest chunk by chunk
#' @return invisible(number of closures compiled in the item)
#' @keywords internal
#' @noRd
rc_bytecompile_run <- function(hot_seconds = 0, chunk_seconds = 0.3) {
  # hot_seconds = 0 (merge with a13, 2026-12-24): the hot paths are compiled first too, but in the same short chunks as the
  # rest, each one only when rc_bytecompile_wait() is 0 (no visitor arriving or landing, no async heatmap in flight). A 6 s
  # hot chunk ran in one go and could not yield: requests are only seen between chunks (the event loop is blocked inside one).
  # Only a package loaded by pkgload (load_all) has uncompiled closures; an installed package is byte-compiled already
  if (!isNamespaceLoaded("pkgload") || is.null(pkgload::dev_meta("RiboCrypt"))) return(invisible(0L))
  if (isTRUE(.rc_init_queue$bytecompile_running)) return(invisible(0L))  # one compile loop per process
  .rc_init_queue$bytecompile_running <- TRUE
  ns <- asNamespace("RiboCrypt")
  todo <- rc_bytecompile_names(ns)
  first <- if (hot_seconds > 0) rc_bytecompile_chunk(todo, ns, budget = hot_seconds) else structure(0L, visited = 0L)
  todo <- todo[-seq_len(min(attr(first, "visited"), length(todo)))]
  state <- new.env(parent = emptyenv())
  state$todo <- todo
  step <- function() {
    if (!length(state$todo)) { .rc_init_queue$bytecompile_running <- FALSE; return(invisible(NULL)) }
    wait <- rc_bytecompile_wait()
    if (wait > 0) return(later::later(step, delay = min(wait, 0.25)))
    k <- rc_bytecompile_chunk(state$todo, ns, budget = chunk_seconds, yield = function() rc_bytecompile_wait() > 0)
    # only the closures looked at are done (a yield before the first one drops none)
    v <- attr(k, "visited")
    if (v > 0) state$todo <- state$todo[-seq_len(min(v, length(state$todo)))]
    later::later(step, delay = 0.05)
  }
  if (length(todo)) later::later(step, delay = 0.05) else .rc_init_queue$bytecompile_running <- FALSE
  invisible(as.integer(first))
}
