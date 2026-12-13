#' Export the exact profiles retained with the generated plot, not current inputs.
#' @noRd
browser_coverage_table <- function(plot, dynamic_mode = NULL) {
  snapshot <- attr(plot, "coverage_export")
  shiny::req(length(snapshot$profiles) > 0)
  profiles <- if (isTRUE(dynamic_mode %in% c("area", "lines")) && !is.null(snapshot$smooth_profiles)) snapshot$smooth_profiles else snapshot$profiles
  positions <- profiles[[1]]$position
  stopifnot(all(vapply(profiles, function(x) identical(x$position, positions), logical(1))))
  # observed counts: a display-only coverage transform keeps them in count_obs (coverage_transform.R)
  values <- lapply(profiles, function(x) if (!is.null(x$count_obs)) x$count_obs else x$count)
  labels <- snapshot$labels
  if (isTRUE(snapshot$summary)) {
    values <- c(list(Reduce(`+`, values)), rev(values))
    labels <- c("summary", rev(labels))
  }
  data.table::as.data.table(stats::setNames(c(list(positions), values), c("position", labels)))
}

#' @noRd
browser_coverage_filename <- function(controls) {
  tx <- names(controls$display_region)[1]
  if (!length(tx) || is.na(tx) || !nzchar(tx)) tx <- "region"
  paste0("RiboCrypt_", gsub("[^A-Za-z0-9_.-]", "_", tx), "_coverage.csv")
}

#' Register lazily: no coverage extraction or serialization during startup.
#' @noRd
browser_coverage_download <- function(output, controls, browser_plot, input = NULL) {
  output$download_coverage <- rc_download_handler(
    filename = function() browser_coverage_filename(controls()),
    contentType = "text/csv",
    content = function(file) {
      mode <- if (is.null(input)) NULL else input$dynamic_client_mode
      plot <- browser_plot()
      tab <- browser_coverage_table(plot, mode)
      m <- browser_coverage_manifest(controls(), names(tab)[-1], attr(plot, "coverage_export"), mode)
      # commented manifest (QA round 3, 09): region, coordinates, Runs behind each column, mapper, version
      rc_export_write_csv(tab, file, m$prov, extra = m$extra)
    }
  )
}

#' Manifest of the Tracks coverage table (QA round 3, 09)
#'
#' "# key: value" lines that make the CSV readable without the app: transcript / gene and genomic span, the
#' coordinate convention of `position`, the stable Run ids behind every column (a group name can be renamed),
#' mapper mode, value transform and the RiboCrypt version (rc_export_provenance()).
#' @param controls browser controls (mainPlotControls())
#' @param columns column names of the table after `position`
#' @param snapshot attr(plot, "coverage_export") or NULL
#' @param dynamic_mode client dynamic mode or NULL
#' @return list(prov = rc_export_provenance(), extra = named character)
#' @noRd
browser_coverage_manifest <- function(controls, columns, snapshot = NULL, dynamic_mode = NULL) {
  region <- controls$display_region
  tx <- names(region)[1]
  span <- tryCatch({
    r <- unlist(region[1], use.names = FALSE)
    sprintf("%s:%d-%d:%s (%d exon part%s)", as.character(GenomicRanges::seqnames(r))[1], min(BiocGenerics::start(r)),
            max(BiocGenerics::end(r)), as.character(BiocGenerics::strand(r))[1], length(r), if (length(r) == 1L) "" else "s")
  }, error = function(e) NA_character_)
  # Runs behind each column: selection groups, observatory library groups, or one library per column
  groups <- NULL
  routes <- controls$selection_routes
  if (is.list(routes) && length(routes$label) && length(routes$runs)) groups <- stats::setNames(routes$runs, routes$label)
  if (is.null(groups) && length(controls$library_selections)) groups <- controls$library_selections
  if (is.null(groups) && !is.null(controls$dff)) {
    runs <- tryCatch(as.character(ORFik::runIDs(controls$dff)), error = function(e) character())
    if (length(runs) == length(columns) - isTRUE(snapshot$summary)) groups <- as.list(runs)
  }
  data_cols <- setdiff(columns, if (isTRUE(snapshot$summary)) "summary")
  if (!is.null(groups)) {
    if (is.null(names(groups)) || !all(data_cols %in% names(groups))) {
      # same order as the tracks; the summary column (when shown) sums them, drawn in reverse
      if (length(groups) == length(data_cols)) names(groups) <- if (isTRUE(snapshot$summary)) rev(data_cols) else data_cols
    }
  }
  run_lines <- if (!is.null(groups)) vapply(data_cols, function(cl) {
    r <- groups[[cl]]
    if (is.null(r)) NA_character_ else paste(unique(as.character(r)), collapse = ";")
  }, character(1)) else character()
  names(run_lines) <- if (length(run_lines)) paste0("runs of column '", data_cols, "'") else character()
  mapper <- controls$mapper_mode %||% (if (!is.null(controls$reads_all)) "dual: unique mappers (tracks) + all mappers (area)")
  values <- paste0(if (isTRUE(controls$log_scale)) "log2 scale" else "linear counts",
                   if (isTRUE(dynamic_mode %in% c("area", "lines")) && !is.null(snapshot$smooth_profiles)) ", smoothed (k = 9)"
                   else if (!is.null(controls$kmerLength) && isTRUE(controls$kmerLength > 1)) paste0(", k-mer smoothing k = ", controls$kmerLength),
                   if (isTRUE(snapshot$summary)) "; column 'summary' = sum of the other columns" else "")
  extra <- c(transcript = tx %||% NA_character_, genomic_span = span,
             coordinates = paste("position = 1-based nucleotide index along the displayed region, 5' to 3' on its strand,",
                                 "spliced (introns removed), including any leader / trailer extension shown"),
             mapper = mapper %||% NA_character_, values = values, run_lines)
  collection <- if (!is.null(controls$dff)) tryCatch(ORFik::name(controls$dff), error = function(e) NULL)
  prov <- rc_export_provenance(page = "Tracks: coverage table", collection = collection,
                               sentence = "Coverage per position of the plotted tracks (P-sites for Ribo-seq libraries)",
                               n_libraries = if (length(run_lines)) length(unique(unlist(groups[data_cols]))))
  list(prov = prov, extra = extra)
}

#' Export buttons follow the state of the last redraw (QA6-07)
#'
#' After a failed redraw (error in the controller or the plot) the Settings > Export buttons are disabled
#' with a title saying why; a successful redraw enables them again. Reads the same (cached) plot reactive
#' as the plot output, so nothing is computed twice.
#' @param browser_plot reactive of the Tracks plot
#' @param ids export button ids (un-namespaced)
#' @noRd
browser_export_state_server <- function(session, browser_plot,
                                        ids = c("download_coverage", "download_plot_html")) {
  shiny::observe({
    ok <- tryCatch({ browser_plot(); TRUE }, error = function(e) FALSE)
    browser_exports_enable(session, ids, ok)
  }, priority = -10)
}

#' @noRd
browser_exports_enable <- function(session, ids, ok) {
  ok_titles <- c(download_coverage = "Displayed coverage values for the last generated plot",
                 download_plot_html = "Interactive HTML of the last generated plot")
  for (id in ids) {
    title <- if (!ok) "Unavailable: the last plot failed to draw. Fix the settings and press Update plot to export." else
      if (id %in% names(ok_titles)) ok_titles[[id]] else "Export of the last generated plot"
    shinyjs::toggleState(id, condition = ok)
    shinyjs::runjs(sprintf(
      "(function(){var e=document.getElementById(%s); if(e){e.title=%s; e.setAttribute('aria-disabled', %s);}})();",
      jsonlite::toJSON(session$ns(id), auto_unbox = TRUE), jsonlite::toJSON(title, auto_unbox = TRUE),
      jsonlite::toJSON(if (ok) "false" else "true", auto_unbox = TRUE)))
  }
  invisible(ok)
}
