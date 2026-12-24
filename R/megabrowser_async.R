# MegaBrowser heatmap table in the async worker pool (rc_async_task.R; plan 2026-12-16 phase 1)
#
# The synchronous chain is controller -> read_runs -> table_all (compute_collection_table_shiny()). With
# options(RiboCrypt.async_heatmap) on (default TRUE) the draw-time values (controller, libraries, selection, link controls)
# are captured at the click and sent as one request; the module keeps showing the previous heatmap (dimmed) until
# the result of the LATEST request arrives, and only then do controller(), read_runs(), drawn_subset(),
# drawn_controls() and table_all() move on together (so every downstream cache key matches the shown table).

#' Size guard of a heatmap request (positions x libraries read)
#'
#' Phase 0 (2026-12-16, all 6,753 human libraries, open_workspace/claude-megafst/heatmap_async_impl_20261216/phase0):
#' time grows with the cells kept after the read filter (k-means over libraries x positions / kmer: a 22 kb
#' transcript with 3,452 expressed libraries took 72 s at k = 1, 25 s at k = 6), peak memory with the cells read
#' (about 1.2 GB + 17 bytes per cell: 109 kb x 6,753 = 13.8 GB, 348 kb x 6,753 = 40 GB, whatever the k-mer).
#' So the k-mer is raised above `max_cells` (time, result size) and a request above `max_read_cells` is refused
#' (memory: the k-mer does not shrink the read).
#' @param positions integer, nucleotides of the display region
#' @param libraries integer, libraries read
#' @param kmer integer, requested smoothing window
#' @param max_cells numeric, cells / kmer above which the k-mer is raised (options(RiboCrypt.async_max_cells), 2.5e7)
#' @param max_read_cells numeric, cells read above which the request is refused (RiboCrypt.async_max_read_cells, 1e9)
#' @param max_kmer integer, largest k-mer of the slider
#' @return list(kmer, raised = logical, refuse = logical, cells, max_libraries = libraries that fit)
#' @keywords internal
megabrowser_size_guard <- function(positions, libraries, kmer, max_cells = rc_async_options()$max_cells,
                                   max_read_cells = rc_async_options()$max_read_cells, max_kmer = 20L) {
  kmer <- max(1L, as.integer(kmer %||% 1L))
  cells <- as.numeric(positions) * as.numeric(libraries)
  out <- list(kmer = kmer, raised = FALSE, refuse = FALSE, cells = cells, max_libraries = NA_integer_)
  if (!is.finite(cells)) return(out)
  if (is.finite(max_read_cells) && max_read_cells > 0 && cells > max_read_cells) {
    out$refuse <- TRUE
    out$max_libraries <- as.integer(floor(max_read_cells / max(1, as.numeric(positions))))
  }
  if (is.finite(max_cells) && max_cells > 0 && cells / kmer > max_cells) {
    need <- min(as.integer(max_kmer), as.integer(ceiling(cells / max_cells)))
    out$kmer <- max(kmer, need)
    out$raised <- need > kmer
  }
  out
}

#' Rough duration of a heatmap table in a worker, seconds (phase 0: ATF4 x 6,753 libraries 9 s, 22 kb at k = 6 25 s,
#' TTN 109 kb at k = 20 43 s): the per-library cost of rc_heatmap_estimate_s() plus 5e-8 s per cell read
#' @keywords internal
megabrowser_async_estimate_s <- function(libraries, positions) {
  cells <- as.numeric(libraries) * as.numeric(positions)
  if (!is.finite(cells)) return(rc_heatmap_estimate_s(libraries))
  as.integer(round(rc_heatmap_estimate_s(libraries) + 5e-8 * cells))
}

#' A failed async table as a Shiny validation error (keeps its message and classes)
#'
#' table_all() is read by observeEvent(table_all()) (arrival line): an ordinary error there ends the session
#' ("disconnected" screen). As a validation error the observers ignore it, the arrival line shows its message
#' (state "failed") and the panels go blank, as for the synchronous validation errors.
#' @param e condition or NULL
#' @keywords internal
megabrowser_async_quiet_error <- function(e) {
  if (is.null(e) || inherits(e, "shiny.silent.error")) return(e)
  structure(class = unique(c(setdiff(class(e), c("error", "condition")), "rc_async_failed", "validation", "shiny.silent.error",
                             "error", "condition")),
            list(message = conditionMessage(e), call = NULL))
}

#' Message of a refused (too large) heatmap
#' @keywords internal
megabrowser_size_refused_text <- function(positions, libraries, max_libraries) {
  f <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
  sprintf("This region is too large for a heatmap of %s libraries (%s nt; it would need more memory than one heatmap may use). Choose a selection of at most %s libraries, or a shorter region (e.g. CDS instead of the whole mRNA).",
          f(libraries), f(positions), f(max_libraries))
}

#' Arguments of compute_collection_table() from a megabrowser controller (worker side gets plain values)
#' @param ctrl controller list (mb_controller_shiny())
#' @param runs character or NULL
#' @return named list
#' @keywords internal
megabrowser_table_args <- function(ctrl, runs) {
  list(path = ctrl$table_path, lib_sizes = ctrl$lib_sizes, df = ctrl$dff, metadata_field = ctrl$metadata_field,
       normalization = ctrl$normalization, kmer = ctrl$kmer, min_count = ctrl$min_count, as_list = TRUE,
       subset = ctrl$subset, group_on_tx_tpm = ctrl$group_on_tx_tpm, split_by_frame = ctrl$frame,
       frame_phase = ctrl$frame_phase, ratio_interval = ctrl$ratio_interval, enrichment_term = ctrl$enrichment_term,
       clusters = ctrl$clusters, runs = runs)
}

#' Async table of the megabrowser module
#'
#' @param session module session
#' @param draw reactive draw counter (megabrowser_draw_gate())
#' @param controller,read_runs,drawn_subset,drawn_controls draw-time reactives (bindEvent(draw()))
#' @param metadata done-samples metadata
#' @param gene_label function() -> gene label for the notification
#' @return list of reactives: controller, read_runs, read_runs_key, drawn_subset, drawn_controls, table_all (fires on
#' every delivery), table_value (the same table, fires only for another table or an error), gate
#' @keywords internal
megabrowser_async_table <- function(session, draw, controller, read_runs, drawn_subset, drawn_controls, metadata,
                                    gene_label = function() "") {
  # the caller replaces its controller / read_runs / ... by the ones returned here: force the draw-time ones now
  force(draw); force(controller); force(read_runs); force(drawn_subset); force(drawn_controls); force(metadata); force(gene_label)
  shown <- shiny::reactiveVal(NULL)    # snapshot of the shown table: controller, runs, runs_key, subset, controls
  # its parts as separate reactiveVals (set together in deliver(); an unchanged part invalidates nothing, see below)
  parts <- c("controller", "runs", "runs_key", "drawn_subset", "drawn_controls")
  part <- lapply(stats::setNames(parts, parts), function(p) shiny::reactiveVal(NULL))
  has_shown <- shiny::reactiveVal(FALSE)
  # the table itself, set only when it is another table (request key) or an error: table_value() does not fire for a
  # repeated draw of the same table (table_all() does, with its counter, for the arrival line)
  value_rv <- shiny::reactiveVal(NULL)
  result <- shiny::reactiveVal(NULL)   # list(value) or list(error), with a counter so equal results still fire
  counter <- 0L
  cache <- tryCatch(session$cache, error = function(e) NULL)
  deliver <- function(snapshot, value = NULL, error = NULL) {
    counter <<- counter + 1L
    if (is.null(error)) {
      shown(snapshot)
      for (p in parts) part[[p]](snapshot[[p]])
      has_shown(TRUE)
      collection_mismatch_notify(value$run_mismatch)
      timer_line <- sprintf("Done: lib loading + Coverage calc (%s libraries, async): %s",
                            if (is.null(snapshot$runs)) "all" else length(snapshot$runs), snapshot$key)
      message(timer_line)
    }
    quiet <- megabrowser_async_quiet_error(error)
    last <- shiny::isolate(value_rv())
    if (!is.null(error) || is.null(last) || !is.null(last$error) || !identical(last$key, snapshot$key))
      value_rv(list(key = snapshot$key, value = value, error = quiet))
    result(list(value = value, error = quiet, n = counter))
  }
  gate <- rc_async_gate(session, fun = "compute_collection_table",
    on_done = function(request, value) deliver(request$snapshot, value = value),
    on_error = function(request, e) deliver(request$snapshot, error = e),
    describe = function(request) {
      n <- request$libraries
      list(text = sprintf("Drawing heatmap: %s, %s libraries", request$gene, format(n, big.mark = ",")),
           estimate_s = megabrowser_async_estimate_s(n, request$positions),
           timeout_text = sprintf("This heatmap took too long (%s libraries, region %s nt) and was stopped. Try a selection of libraries or a larger k-mer.",
                                  format(n, big.mark = ","), format(request$positions, big.mark = ",")))
    },
    cache_get = function(request) {
      if (is.null(cache)) return(NULL)
      v <- cache$get(request$key)
      if (cachem::is.key_missing(v)) NULL else v
    },
    cache_set = function(request, value) if (!is.null(cache)) cache$set(request$key, value),
    button = "go", busy_target = "workspace")

  # Clicks within RiboCrypt.async_click_ms (300) are coalesced (0.2-0.4 s of the app process per controller; a user
  # clicking Update plot repeatedly used to cost that for every click). Leading edge (shiny::throttle()): the first
  # click is sent at once, further clicks inside the window give one more request at its end (latest click wins).
  # Was a trailing debounce: every draw waited 300 ms before its controller was built.
  click_ms <- suppressWarnings(as.numeric(getOption("RiboCrypt.async_click_ms", 300)))
  draw_req <- if (isTRUE(click_ms > 0)) shiny::throttle(draw, click_ms) else draw
  shiny::observeEvent(draw_req(), {
    # the controller and the libraries decide the table; the selection / link controls only describe it (a req()
    # in them, e.g. no selection yet, must not stop the draw)
    optional <- function(r, what) tryCatch(r(), shiny.silent.error = function(e) {
      message("rc_async megabrowser: ", what, " not available at the draw (req)"); NULL })
    snap <- tryCatch(list(controller = controller(), runs = read_runs(), drawn_subset = optional(drawn_subset, "selection"),
                          drawn_controls = optional(drawn_controls, "link controls")), error = function(e) e)
    if (inherits(snap, "error")) {
      message("rc_async megabrowser request not sent: ", class(snap)[1], " ", conditionMessage(snap))
      if (inherits(snap, "shiny.silent.error")) return()
      return(deliver(shiny::isolate(shown()), error = snap))
    }
    ctrl <- snap$controller
    positions <- tryCatch(sum(BiocGenerics::width(ctrl$display_region)), error = function(e) NA_real_)
    libraries <- if (is.null(snap$runs)) tryCatch(nrow(ctrl$dff), error = function(e) NA_integer_) else length(snap$runs)
    guard <- megabrowser_size_guard(positions, libraries, ctrl$kmer)
    if (isTRUE(guard$refuse)) {
      msg <- megabrowser_size_refused_text(positions, libraries, guard$max_libraries)
      shiny::showNotification(msg, type = "error", duration = 15)
      return(deliver(shiny::isolate(shown()), error = simpleError(msg)))
    }
    if (isTRUE(guard$raised)) {
      shiny::showNotification(sprintf("Long region (%s nt x %s libraries): smoothing window raised from %s to %d nt to keep the heatmap fast.",
        format(positions, big.mark = ","), format(libraries, big.mark = ","), ctrl$kmer, guard$kmer), type = "message", duration = 10)
      ctrl$kmer <- guard$kmer
      ctrl$table_hash <- paste(ctrl$table_hash, "kmer_auto", guard$kmer, sep = "|_|")
      ctrl$table_plot_hash <- paste(ctrl$table_plot_hash, "kmer_auto", guard$kmer, sep = "|_|")
      snap$controller <- ctrl
    }
    snap$runs_key <- if (is.null(snap$runs)) "all" else rc_product_runs_digest(snap$runs)
    key <- rlang::hash(list("rc_mb_table_v1", ctrl$table_hash, snap$runs_key))
    snap$key <- key
    gate$submit(list(key = key, args = megabrowser_table_args(ctrl, snap$runs), data = list(metadata = metadata),
                     snapshot = snap, libraries = libraries, positions = positions,
                     gene = shiny::isolate(tryCatch(gene_label(), error = function(e) "")) %||% ""))
  }, ignoreInit = FALSE, ignoreNULL = TRUE)

  # One reactiveVal per part of the shown snapshot: a part whose value did not change (e.g. the same controller and
  # selection on a repeated click, only the link controls differ) invalidates nothing downstream, so the cached heatmap,
  # sidebar and top track are not re-sent (purge + newPlot) for an identical result.
  have <- function(p) shiny::reactive({ shiny::req(has_shown()); part[[p]]() })
  list(controller = have("controller"),
       read_runs = have("runs"),
       read_runs_key = have("runs_key"),
       drawn_subset = have("drawn_subset"),
       drawn_controls = have("drawn_controls"),
       table_all = shiny::reactive({
         r <- shiny::req(result())
         if (!is.null(r$error)) stop(r$error)
         r$value
       }),
       table_value = shiny::reactive({
         r <- shiny::req(value_rv())
         if (!is.null(r$error)) stop(r$error)
         r$value
       }),
       gate = gate)
}
