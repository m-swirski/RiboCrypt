# Byte-compile the package closures in idle time (2026-12-24, load-time item a11).
#
# The app runs from devtools::load_all(): the closures are NOT byte-compiled (an installed package is, at install). R's JIT compiles
# a closure on its first/second call, in the middle of the visitor's request: measured on the first Heatmap (MegaBrowser) draw of a
# process, 40 of the 58 profile ticks of the gene-model plot (0.4 s) and 35 of 39 of the summary track (0.3 s) were the byte-code
# compiler (cmpfun), not the plot. Compiling all ~2800 closures takes ~40 s, so it runs after "Listening" in small chunks, hot paths
# (browser, heatmap, plots) first, and waits while a visitor is served (rc_init_queue_wait()). The compiled closure replaces the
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
#' @return integer, number of closures compiled
#' @keywords internal
#' @noRd
rc_bytecompile_chunk <- function(names, ns = asNamespace("RiboCrypt"), budget = Inf) {
  pkg_env <- tryCatch(as.environment(paste0("package:", environmentName(ns))), error = function(e) NULL)
  start <- proc.time()[["elapsed"]]
  done <- 0L
  for (n in names) {
    f <- get0(n, envir = ns, inherits = FALSE)
    if (typeof(f) == "closure") {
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
  done
}

#' Compile the package in idle time: hot paths now (one deferred item), the rest chunk by chunk
#' @return invisible(number of closures compiled in the item)
#' @keywords internal
#' @noRd
rc_bytecompile_run <- function(hot_seconds = 6, chunk_seconds = 0.3) {
  ns <- asNamespace("RiboCrypt")
  todo <- rc_bytecompile_names(ns)
  first <- rc_bytecompile_chunk(todo, ns, budget = hot_seconds)
  todo <- todo[-seq_len(first)]
  state <- new.env(parent = emptyenv())
  state$todo <- todo
  step <- function() {
    if (!length(state$todo)) return(invisible(NULL))
    wait <- rc_init_queue_wait()
    if (wait > 0) return(later::later(step, delay = min(wait, 0.25)))
    # a few closures per turn; a visitor's request is served between two turns
    k <- rc_bytecompile_chunk(state$todo, ns, budget = chunk_seconds)
    state$todo <- state$todo[-seq_len(max(k, 1L))]
    later::later(step, delay = 0.05)
  }
  if (length(todo)) later::later(step, delay = 0.05)
  invisible(first)
}
