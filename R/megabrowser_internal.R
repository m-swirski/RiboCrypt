compute_collection_table_shiny <- function(mainPlotControls,
                                           path = mainPlotControls()$table_path,
                                           lib_sizes = mainPlotControls()$lib_sizes,
                                           df = mainPlotControls()$dff,
                                           metadata_field = mainPlotControls()$metadata_field,
                                           normalization = mainPlotControls()$normalization,
                                           kmer = mainPlotControls()$kmer,
                                           min_count = mainPlotControls()$min_count,
                                           subset = mainPlotControls()$subset,
                                           group_on_tx_tpm = mainPlotControls()$group_on_tx_tpm,
                                           split_by_frame = mainPlotControls()$frame,
                                           frame_phase = mainPlotControls()$frame_phase,
                                           ratio_interval = mainPlotControls()$ratio_interval,
                                           enrichment_term = mainPlotControls()$enrichment_term,
                                           clusters = mainPlotControls()$clusters,
                                           metadata, runs = NULL) {
  if (is.null(metadata)) stop("Metadata not defined, no metabrowser allowed for now!")
  time_before <- Sys.time()
  cat("Starting loading + Profile + plot calc\n")
  dtable <- compute_collection_table(path, lib_sizes, df, metadata_field,
                                     normalization, kmer, metadata, min_count,
                                     as_list = TRUE, subset = subset,
                                     group_on_tx_tpm = group_on_tx_tpm,
                                     split_by_frame = split_by_frame,
                                     frame_phase = frame_phase,
                                     ratio_interval = ratio_interval,
                                     enrichment_term = enrichment_term,
                                     clusters = clusters, runs = runs)
  timer_done_nice_print(sprintf("Done: lib loading + Coverage calc (%s libraries): ",
                                if (is.null(runs)) "all" else length(runs)), time_before)
  return(dtable)
}

mb_controller_shiny <- function(input, df, gene_name_list, cds, tx) {
  click_plot_browser_allsamp_controller(input, df, gene_name_list, cds, tx)
}

mb_plot_object_shiny <- function(table_obj, input, templates = NULL) {
  get_meta_browser_plot(table_obj, isolate(input$heatmap_color),
                        isolate(input$color_mult),
                        isolate(input$plotType),
                        template = templates$megabrowser_heatmap_plotly)
}

mb_mid_plot_shiny <- function(plot_object, plotType) {
  req(plotType == "plotly")
  plot_object$x$source <- "mb_mid"
  plot_object <- plotly::event_register(plot_object, "plotly_click")
  plotly::event_register(plot_object, "plotly_relayout")
}

mb_mid_image_shiny <- function(plot_object, session, ns, rel_heights = c(0.15, 0.75, 0.10)) {
  w <- session$clientData[[paste0("output_", ns("mb_subplot_static"), "_width")]]
  h <- session$clientData[[paste0("output_", ns("mb_subplot_static"), "_height")]]
  if (is.null(w) || is.na(w)) w <- 900
  if (is.null(h) || is.na(h)) h <- 700
  rel_heights <- rel_heights / sum(rel_heights)
  mid_h <- h * rel_heights[2]
  mid_w <- w
  plotly_image_from_plot(function() {
    if (is(plot_object, "Heatmap")) {
      pad_px <- c(t = 0, r = 0, b = 0, l = 0)
      pad <- grid::unit(pad_px, "mm")
      ComplexHeatmap::draw(plot_object, padding = pad)
    } else {
      print(plot_object)
    }
  }, width = mid_w, height = mid_h, res = 96)
}

mb_static_subplot_shiny <- function(top_plot, mid_image, bottom_plot, rel_heights = c(0.15, 0.75, 0.10)) {
  rel_heights <- rel_heights / sum(rel_heights)
  p <- suppressWarnings(plotly::subplot(
    top_plot,
    mid_image,
    bottom_plot,
    nrows = 3,
    shareX = TRUE,
    heights = rel_heights,
    margin = 0.01,
    titleX = FALSE,
    titleY = FALSE
  ))
  p %>%
    plotly::layout(
      dragmode = FALSE,
      xaxis = list(fixedrange = TRUE),
      xaxis2 = list(fixedrange = TRUE),
      xaxis3 = list(fixedrange = TRUE),
      yaxis = list(fixedrange = TRUE),
      yaxis2 = list(fixedrange = TRUE),
      yaxis3 = list(fixedrange = TRUE)
    ) %>%
    plotly::config(
      scrollZoom = FALSE,
      modeBarButtonsToRemove = c(
        "zoom2d", "pan2d", "select2d", "lasso2d",
        "zoomIn2d", "zoomOut2d", "autoScale2d", "resetScale2d"
      )
    )
}

mb_read_axis_event <- function(ed, axes) {
  if (!is.list(ed) && !is.environment(ed)) {
    return(list(r0 = NULL, r1 = NULL, r = NULL, auto = FALSE))
  }
  nms <- names(ed)
  if (is.null(nms) || length(nms) == 0) {
    return(list(r0 = NULL, r1 = NULL, r = NULL, auto = FALSE))
  }

  for (ax in axes) {
    k0 <- paste0(ax, ".range[0]")
    k1 <- paste0(ax, ".range[1]")
    kr <- paste0(ax, ".range")
    ka <- paste0(ax, ".autorange")
    if (!is.null(ed[[k0]]) && !is.null(ed[[k1]])) {
      return(list(r0 = ed[[k0]], r1 = ed[[k1]], r = NULL, auto = FALSE))
    }
    if (!is.null(ed[[kr]]) && length(ed[[kr]]) == 2) {
      return(list(r0 = NULL, r1 = NULL, r = ed[[kr]], auto = FALSE))
    }
    if (isTRUE(ed[[ka]])) {
      return(list(r0 = NULL, r1 = NULL, r = NULL, auto = TRUE))
    }
  }
  list(r0 = NULL, r1 = NULL, r = NULL, auto = FALSE)
}

#' Build a megabrowser x-axis relayout from a Plotly relayout event.
#' @noRd
mb_x_relayout_from_event <- function(xed, x_reset_range = NULL) {
  if (!is.null(xed$r0) && !is.null(xed$r1)) {
    return(list("xaxis.range" = c(xed$r0, xed$r1), "xaxis.autorange" = FALSE))
  }
  if (!is.null(xed$r) && length(xed$r) == 2) {
    return(list("xaxis.range" = c(xed$r[[1]], xed$r[[2]]), "xaxis.autorange" = FALSE))
  }
  mb_x_autorange_relayout(xed, x_reset_range)
}

#' Convert x-axis autorange events to explicit reset ranges when available.
#' @noRd
mb_x_autorange_relayout <- function(xed, x_reset_range = NULL) {
  if (!isTRUE(xed$auto)) return(list())
  if (is.numeric(x_reset_range) && length(x_reset_range) == 2L &&
      all(is.finite(x_reset_range)) && x_reset_range[[2]] >= x_reset_range[[1]]) {
    return(list("xaxis.range" = unname(x_reset_range), "xaxis.autorange" = FALSE))
  }
  list("xaxis.autorange" = TRUE)
}

#' Megabrowser sidebar y-axis style shared by all relayout updates.
#' @noRd
mb_sidebar_yaxis_style <- function() {
  list(showticklabels = FALSE, ticks = "", showgrid = FALSE,
       zeroline = FALSE, title = NULL)
}

#' Normalize a y-axis event range for the reversed sidebar coordinate system.
#' @noRd
mb_sidebar_y_range <- function(y0_raw, y1_raw, y_max = NULL, y_reversed = TRUE) {
  if (y_reversed && !is.null(y_max)) {
    y0_raw <- (y_max + 1) - y0_raw
    y1_raw <- (y_max + 1) - y1_raw
  }
  sort(c(y0_raw, y1_raw), decreasing = TRUE)
}

#' Build a sidebar y-axis relayout from a Plotly relayout event.
#' @noRd
mb_y_relayout_from_event <- function(yed, y_max = NULL, y_reversed = TRUE) {
  if (!is.null(yed$r0) && !is.null(yed$r1)) {
    return(mb_sidebar_range_relayout(yed$r0, yed$r1, y_max, y_reversed))
  }
  if (!is.null(yed$r) && length(yed$r) == 2) {
    return(mb_sidebar_range_relayout(yed$r[[1]], yed$r[[2]], y_max, y_reversed))
  }
  if (isTRUE(yed$auto)) {
    if (!is.null(y_max)) return(mb_sidebar_range_relayout(0.5, y_max + 0.5, y_max, y_reversed))
    return(mb_sidebar_autorange_relayout())
  }
  NULL
}

#' Sidebar relayout for an explicit y-axis range.
#' @noRd
mb_sidebar_range_relayout <- function(y0, y1, y_max = NULL, y_reversed = TRUE) {
  yaxis <- c(
    list(range = mb_sidebar_y_range(y0, y1, y_max, y_reversed),
         autorange = FALSE),
    mb_sidebar_yaxis_style()
  )
  list(yaxis = yaxis)
}

#' Sidebar relayout for a y-axis reset.
#' @noRd
mb_sidebar_autorange_relayout <- function() {
  list(yaxis = c(list(autorange = "reversed"), mb_sidebar_yaxis_style()))
}

#' Apply one relayout payload to a plotly output id.
#' @noRd
mb_proxy_relayout <- function(output_id, session, relayout) {
  plotly::plotlyProxy(output_id, session) %>%
    plotly::plotlyProxyInvoke("relayout", relayout)
}

#' Synchronize top and bottom megabrowser x-axis peers.
#' @noRd
mb_sync_track_relayout <- function(session, relayout) {
  mb_proxy_relayout("mb_top_summary", session, relayout)
  mb_proxy_relayout("mb_bottom_gene", session, relayout)
}

sync_megabrowser_x_shiny <- function(ed, session, sync_tracks = TRUE, sync_sidebar = TRUE,
                                     y_max = NULL, y_reversed = TRUE,
                                     x_reset_range = NULL,
                                     x_axes = c("xaxis", "xaxis2", "xaxis3"),
                                     y_axes = c("yaxis", "yaxis2", "yaxis3")) {
  if (is.null(ed)) return(invisible(NULL))

  xed <- mb_read_axis_event(ed, x_axes)
  yed <- mb_read_axis_event(ed, y_axes)
  relayout <- mb_x_relayout_from_event(xed, x_reset_range)

  if (sync_tracks && length(relayout)) {
    mb_sync_track_relayout(session, relayout)
  }

  yrelayout <- mb_y_relayout_from_event(yed, y_max, y_reversed)
  if (sync_sidebar && !is.null(yrelayout)) {
    mb_proxy_relayout("d", session, yrelayout)
  }
  invisible(NULL)
}

megabrowser_full_x_range <- function(display_range = NULL, table = NULL) {
  if (isTRUE(attr(table, "collapsed_translons"))) return(c(0.5, nrow(table) + 0.5))
  if (!is.null(display_range)) {
    max_pos <- suppressWarnings(as.numeric(widthPerGroup(display_range, FALSE)))
    if (length(max_pos) > 1) max_pos <- max_pos[[1]]
    if (is.finite(max_pos) && max_pos >= 1) {
      return(c(1, max_pos))
    }
  }
  summary_cov <- attr(table, "summary_cov")
  if (is.data.frame(summary_cov) &&
      nrow(summary_cov) > 0 &&
      "position" %in% names(summary_cov)) {
    max_pos <- suppressWarnings(max(summary_cov$position, na.rm = TRUE))
    if (is.finite(max_pos) && max_pos >= 1) {
      return(c(1, max_pos))
    }
  }
  fallback_max <- if (is.null(table)) NA_real_ else suppressWarnings(nrow(table))
  if (is.finite(fallback_max) && fallback_max >= 1) {
    return(c(1, fallback_max))
  }
  c(1, 1)
}

get_meta_browser_plot <- function(table, color_theme, color_mult = 3,
                                  plotType = "plotly", template = NULL) {
  time_before <- Sys.time()
  cat("Creating metabrowser heatmap\n")

  colors <- megabrowser_heatmap_colors(color_theme, color_mult)
  if (plotType == "plotly") {
    plot <- megabrowser_plotly_heatmap(table, colors, template, color_mult)
  } else {
    plot <- megabrowser_complex_heatmap(table, colors, color_mult)
  }
  timer_done_nice_print("-- metabrowser heatmap done: ", time_before)
  return(plot)
}

#' Color palette for megabrowser heatmaps.
#' @noRd
megabrowser_heatmap_colors <- function(color_theme, color_mult = 3) {
  if (color_theme == "default (White-Blue)") {
    return(c("white", "lightblue", rep("blue", 4 + color_mult), "navy", "black"))
  }
  if (color_theme == "Matrix (black,green,red)") {
    return(c("#000000", "#2CFA1F", "yellow2", rep("#FF2400", color_mult)))
  }
  stop("Invalid color theme!")
}

#' Validate and return the saved megabrowser clustering attributes.
#' @noRd
megabrowser_row_clusters <- function(table) {
  km <- attr(table, "km")
  row_clusters <- attr(table, "row_order_list")
  stopifnot(!is.null(km), !is.null(row_clusters))
  list(km = km, row_clusters = row_clusters)
}

#' Matrix ordered to match the megabrowser sidebar ordering.
#' @noRd
megabrowser_ordered_matrix <- function(table) {
  clusters <- megabrowser_row_clusters(table)
  mat <- t(table)
  mat[rev(unlist(clusters$row_clusters, use.names = FALSE)), , drop = FALSE]
}

#' Binning ratio for a megabrowser heatmap table.
#' @noRd
megabrowser_table_ratio <- function(table) {
  ratio <- attr(table, "ratio")
  if (is.null(ratio) || !is.numeric(ratio) || length(ratio) != 1L ||
      !is.finite(ratio) || ratio < 1) return(1L)
  as.integer(ratio)
}

#' Plotly heatmap data derived from a megabrowser table.
#'
#' Rows (libraries) above `max_rows` are averaged in consecutive bins within each row cluster
#' (megabrowser_bin_heatmap_rows), so the overview sends about one row per screen pixel; colour
#' limits come from the full matrix, so the colours of a bin are those of its mean value.
#' @param max_rows integer, most rows sent to the client (megabrowser_heatmap_max_rows())
#' @noRd
megabrowser_plotly_heatmap_data <- function(table, color_mult = 3, max_rows = megabrowser_heatmap_max_rows()) {
  orders <- megabrowser_row_clusters(table)$row_clusters
  mat <- t(table)[unlist(orders, use.names = FALSE), , drop = FALSE]
  ratio <- megabrowser_table_ratio(table)
  scored <- isTRUE(attr(table, "translon_score"))
  frame_view <- isTRUE(attr(table, "split_by_frame"))
  encoded <- if (frame_view) megabrowser_frame_encode(mat, color_mult,
    if (scored) c(-1, 1) else NULL,
    if (isTRUE(attr(table, "collapsed_translons"))) NULL else attr(table, "frame_phase")) else NULL
  present <- attr(table, "frame_cell_present")
  if (frame_view && !isTRUE(attr(table, "collapsed_translons")) && length(present) == ncol(mat)) encoded[, !present] <- NA_real_
  labels <- if (isTRUE(attr(table, "collapsed_translons")))
    matrix(rep(attr(table, "translon_regions")$Labels, each = nrow(mat)), nrow = nrow(mat)) else NULL
  if (scored) labels[] <- paste(labels, "<br>Fold change:", signif(t(attr(table, "translon_fold_change"))[unlist(orders, use.names = FALSE), , drop = FALSE], 3))
  if (scored && frame_view) labels[] <- paste(labels, "<br>log2 fold change (clipped):", signif(mat, 3))
  data <- list(
    x = ((seq_len(ncol(mat)) - 1L) * ratio) + 1L,
    y = seq_len(nrow(mat)),
    z = if (frame_view) encoded else mat,
    zlim = megabrowser_finite_range(if (frame_view) encoded else mat),
    frame_view = frame_view,
    collapsed_translons = isTRUE(attr(table, "collapsed_translons")),
    translon_score = scored,
    customdata = if (scored) t(attr(table, "translon_density"))[unlist(orders, use.names = FALSE), , drop = FALSE] else if (frame_view) mat else NULL,
    text = labels,
    hovertemplate = if (scored && frame_view) "%{text}<br>Mean coverage: %{customdata}<extra></extra>" else
      if (scored) "%{text}<br>Mean coverage: %{customdata}<br>log2 fold change (colour, clipped): %{z}<extra></extra>" else
      if (isTRUE(attr(table, "collapsed_translons")) && frame_view) "%{text}<br>Mean phase coverage: %{customdata}<extra></extra>" else
      if (isTRUE(attr(table, "collapsed_translons"))) "%{text}<br>Mean coverage: %{z}<extra></extra>" else
      if (frame_view) "Display bin slot: %{x}<br>Library row: %{y}<br>Normalized log coverage: %{customdata}<extra></extra>" else NULL,
    x_range = megabrowser_full_x_range(table = table),
    y_range = c(0.5, nrow(mat) + 0.5),
    n_rows = nrow(mat),
    relative_cap = attr(table, "relative_log2"),
    relative_reference = attr(table, "relative_reference"),
    zscore_cap = megabrowser_zscore_cap(table, mat, frame_view || scored),
    normalization = attr(table, "normalization"),
    bin_nt = ratio
  )
  data <- megabrowser_bin_heatmap_rows(data, rep(seq_along(orders), lengths(orders)), max_rows)
  data$type <- megabrowser_heatmap_renderer(length(data$z), isTRUE(attr(table, "collapsed_clusters")))
  data
}

#' Most library rows sent to the client in one heatmap (option `RiboCrypt.megabrowser_max_rows`,
#' default 1000: about the pixel height of a tall heatmap on a high-density screen)
#' @noRd
megabrowser_heatmap_max_rows <- function() {
  as.integer(getOption("RiboCrypt.megabrowser_max_rows", 1000L))
}

#' Finite range of a matrix, NULL when it has no finite value
#' @noRd
megabrowser_finite_range <- function(z) {
  # min / max without the copy that range(na.rm = TRUE) makes of a matrix of millions of cells (same values)
  r <- if (is.numeric(z) && length(z) && !anyNA(z)) c(min(z), max(z)) else suppressWarnings(range(z, na.rm = TRUE))
  if (!all(is.finite(r))) r <- suppressWarnings(range(z, finite = TRUE))
  if (all(is.finite(r))) r else NULL
}

#' Average heatmap rows in bins within groups when there are more than `max_rows`
#'
#' Bins never span two groups (row clusters / subset groups), so group borders stay sharp. Each bin
#' is drawn at the mean index of its rows (y), so axis ranges, clicks (nearest library) and the
#' sidebar keep the full-resolution row coordinates. Labels take the bin's first row.
#' @param data list from megabrowser_plotly_heatmap_data() (z, customdata, text, y)
#' @param groups integer or factor, group of each row of data$z
#' @param max_rows integer
#' @return data with binned z / customdata / text / y and `rows_binned` (TRUE when binned)
#' @noRd
megabrowser_bin_heatmap_rows <- function(data, groups, max_rows) {
  data$rows_binned <- FALSE
  if (!is.finite(max_rows) || nrow(data$z) <= max_rows) return(data)
  bins <- libmatrix_row_bins(factor(groups, levels = unique(groups)), max_rows)
  data$z <- libmatrix_bin_rows(data$z, bins)
  if (is.matrix(data$customdata) && is.numeric(data$customdata)) data$customdata <- libmatrix_bin_rows(data$customdata, bins)
  if (is.matrix(data$text)) data$text <- data$text[!duplicated(bins), , drop = FALSE]
  data$y <- as.vector(libmatrix_bin_rows(as.numeric(data$y), bins))
  data$rows_binned <- TRUE
  data
}

#' Symmetric colour limit of a z-score heatmap (98th percentile of |z|), NULL for other modes
#' @noRd
megabrowser_zscore_cap <- function(table, mat, skip = FALSE) {
  if (skip || !identical(attr(table, "normalization"), "zscore") || !is.null(attr(table, "relative_log2"))) return(NULL)
  cap <- stats::quantile(abs(mat), 0.98, na.rm = TRUE, names = FALSE)
  if (!is.finite(cap) || cap <= 0) 1 else cap
}

#' Diverging colour scale (blue, white, red) for log2 values relative to a reference group.
#' @noRd
megabrowser_relative_colorscale <- function() {
  cbind(c(0, 0.5, 1), c("#2a78d6", "#ffffff", "#d1495b"))
}

#' Encode phase and intensity in one heatmap value while preserving raw values
#' separately for hover. Phase is relative to the displayed sequence start.
#' @noRd
megabrowser_frame_encode <- function(mat, color_mult = 3, fixed_limits = NULL, frame_phase = NULL) {
  # range(..., finite=TRUE) avoids materializing a second full matrix and a
  # separate vector of every finite cell for large library collections.
  limits <- if (is.null(fixed_limits)) suppressWarnings(range(mat, finite = TRUE)) else fixed_limits
  if (!all(is.finite(limits))) return(matrix(NA_real_, nrow(mat), ncol(mat)))
  if (is.null(fixed_limits) && limits[1] > 0) limits[1] <- 0
  span <- diff(limits)
  intensity <- if (span > 0) (mat - limits[1]) / span else mat * 0
  if (!is.null(fixed_limits)) intensity <- pmin(pmax(intensity, 0), 1)
  zoom <- if (length(color_mult) == 1L && is.finite(color_mult) && color_mult > 0) color_mult else 3
  intensity <- intensity ^ (1.5 / zoom) * (1 - 1e-7)
  if (is.null(frame_phase) || length(frame_phase) != ncol(mat)) frame_phase <- (seq_len(ncol(mat)) - 1L) %% 3L
  for (phase in 1:2) {
    columns <- which(frame_phase == phase)
    if (length(columns)) intensity[, columns] <- intensity[, columns, drop = FALSE] + phase
  }
  intensity[!is.finite(intensity)] <- NA_real_
  intensity
}

#' Discontinuous white-to-frame-colour bands in a single Plotly heatmap.
#' @noRd
megabrowser_frame_colorscale <- function() {
  eps <- 1e-7
  cbind(c(0, (1 - eps) / 3, 1 / 3, (2 - eps) / 3, 2 / 3, 1),
        c("#ffffff", "#e3524a", "#ffffff", "#3aa35b", "#ffffff", "#3f7fd6"))
}

#' Keep large matrices on WebGL; canvas avoids GL overhead for moderate views.
#' @noRd
megabrowser_heatmap_renderer <- function(cells, collapsed = FALSE) {
  if (collapsed || cells <= 2e6) "heatmap" else "heatmapgl"
}

#' Margins for the central megabrowser heatmap.
#' @noRd
megabrowser_heatmap_margins <- function() {
  margins <- margin_megabrowser()
  margins$t <- margins$b <- 8
  margins
}

#' Plotly layout for the central megabrowser heatmap.
#' @noRd
megabrowser_heatmap_layout <- function(heatmap_data) {
  yaxis <- list(range = heatmap_data$y_range, autorange = FALSE)
  if (isTRUE(heatmap_data$collapsed_translons)) yaxis$automargin <- FALSE
  if (heatmap_data$n_rows <= 20L) yaxis$dtick <- 1
  list(
    margin = if (isTRUE(heatmap_data$collapsed_translons)) megabrowser_translon_margins() else megabrowser_heatmap_margins(),
    xaxis = list(range = heatmap_data$x_range, autorange = FALSE,
                 showticklabels = FALSE, ticks = "", showgrid = FALSE,
                 zeroline = FALSE, showline = FALSE, title = "", automargin = FALSE),
    yaxis = yaxis,
    dragmode = "zoom"
  )
}

#' Reuse a plotly heatmap template with new megabrowser data.
#'
#' Data and attrs get the same trace fields, so plotly_build (renderPlotly) keeps them. Colour
#' limits are explicit (range of the full matrix), so binned rows keep the full-resolution colours.
#' @noRd
megabrowser_heatmap_from_template <- function(template, heatmap_data, colorscale) {
  plot <- template
  fields <- megabrowser_heatmap_trace_fields(heatmap_data, colorscale)
  for (name in names(fields)) {
    plot$x$data[[1]][[name]] <- fields[[name]]
    if (length(plot$x$attrs) >= 1) plot$x$attrs[[1]][[name]] <- fields[[name]]
  }
  plot$x$data[[1]][c("zauto", "autocolorscale")] <- NULL
  attr(plot$x, "TOJSON_FUNC") <- megabrowser_widget_json
  plot
}

#' Trace fields of the megabrowser heatmap (NULL values remove a template field)
#' @noRd
megabrowser_heatmap_trace_fields <- function(heatmap_data, colorscale) {
  binned <- isTRUE(heatmap_data$rows_binned)
  list(x = heatmap_data$x, y = if (binned) heatmap_data$y else NULL,
       y0 = if (binned) NULL else 1, dy = if (binned) NULL else 1,
       type = heatmap_data$type, z = heatmap_data$z, text = heatmap_data$text,
       hovertemplate = heatmap_data$hovertemplate, customdata = heatmap_data$customdata,
       colorscale = colorscale, zmin = heatmap_data$zlim[1], zmax = heatmap_data$zlim[2],
       meta = list(rc_mega_rows = heatmap_data$n_rows, rc_mega_binned = binned))
}

#' Widget JSON of the megabrowser heatmap: numeric matrices travel as base64 float32
#'
#' Same arguments as plotly's own JSON writer (to_JSON); z and customdata matrices of every trace
#' become a JavaScript expression that htmlwidgets evaluates in the browser (registered in
#' `evals`), about 10x smaller and faster than nested JSON arrays of 17-digit numbers. The R-side
#' build state (attrs, visdat, cur_data: a second copy of the matrix) is not sent; plotly.js never
#' reads it.
#' @param x htmlwidgets payload list(x, evals, jsHooks)
#' @noRd
megabrowser_widget_json <- function(x, ...) {
  x$x[c("attrs", "visdat", "cur_data")] <- NULL
  evals <- unclass(x$evals)
  by_reference <- rc_blob_route_active()
  for (i in seq_along(x$x$data)) for (field in c("z", "customdata")) {
    value <- x$x$data[[i]][[field]]
    if (!is.matrix(value) || !is.numeric(value)) next
    if (by_reference && length(value) * 4 >= rc_blob_min_bytes()) {
      # large matrix: the client fetches the bytes (gzip over HTTP) and restyles the trace (speed_blob_route.R)
      x$x$data[[i]]$meta$rc_blob[[field]] <- rc_matrix_ref(value)
      # placeholder z needs one number: plotly marks an all-null z invalid (trace invisible, calcdata without z)
      # and heatmapgl then throws "Cannot read properties of undefined (reading '0')" on the first draw
      # (Translons -> Heatmap jump, UI test 2026-12-02). zmin draws as the background colour.
      zmin <- suppressWarnings(as.numeric(x$x$data[[i]]$zmin))
      x$x$data[[i]][[field]] <- if (field == "z") list(list(if (length(zmin) == 1L && is.finite(zmin)) zmin else 0)) else NULL
      next
    }
    x$x$data[[i]][[field]] <- megabrowser_matrix_js(value)
    evals <- c(evals, sprintf("data.%d.%s", i - 1L, field))
  }
  x$evals <- I(as.character(evals))
  jsonlite::toJSON(x, digits = 50, auto_unbox = TRUE, force = TRUE, null = "null", na = "null",
                   time_format = "%Y-%m-%d %H:%M:%OS6", ...)
}

#' JavaScript expression rebuilding a numeric matrix in the browser
#'
#' Calls `window.rcMegaDecode` (inst/js/megabrowser_layout.js, loaded with the MegaBrowser tab).
#' @noRd
megabrowser_matrix_js <- function(m) {
  htmlwidgets::JS(sprintf("window.rcMegaDecode('%s',%d,%d)", megabrowser_matrix_base64(m), nrow(m), ncol(m)))
}

#' Numeric matrix as base64 of little-endian float32, row-major (NA / NaN stay NaN -> null in JS)
#' @noRd
megabrowser_matrix_base64 <- function(m) {
  # base64_enc wraps lines every 76 characters: a newline inside the JS string literal is a syntax error
  gsub("\n", "", jsonlite::base64_enc(writeBin(as.vector(t(m), mode = "double"), raw(), size = 4L, endian = "little")),
       fixed = TRUE)
}

#' Rows of the visible y range at full resolution (binned again only above `max_rows`)
#'
#' Answer to a y zoom on a binned overview (megabrowser_layout.js -> input$mb_zoom_rows): one
#' extra row on each side so the edges of the view are filled.
#' @param table display table (positions x libraries, row_order_list)
#' @param range list(y0, y1) in row coordinates
#' @return list(rows, cols, z (base64 float32), y, customdata (base64 or NULL), text) or NULL
#' @noRd
megabrowser_zoom_rows <- function(table, range, color_mult = 3, max_rows = megabrowser_heatmap_max_rows()) {
  y <- suppressWarnings(as.numeric(unlist(range[c("y0", "y1")], use.names = FALSE)))
  if (length(y) != 2L || !all(is.finite(y))) return(NULL)
  data <- megabrowser_plotly_heatmap_data(table, color_mult, max_rows = Inf)
  rows <- seq.int(max(1L, floor(min(y))), min(data$n_rows, ceiling(max(y))))
  if (!length(rows) || rows[1] > data$n_rows) return(NULL)
  groups <- rep(seq_along(attr(table, "row_order_list")), lengths(attr(table, "row_order_list")))[rows]
  data$z <- data$z[rows, , drop = FALSE]
  if (is.matrix(data$customdata)) data$customdata <- data$customdata[rows, , drop = FALSE]
  if (is.matrix(data$text)) data$text <- data$text[rows, , drop = FALSE]
  data$y <- rows
  data <- megabrowser_bin_heatmap_rows(data, groups, max_rows)
  list(rows = nrow(data$z), cols = ncol(data$z), z = megabrowser_matrix_base64(data$z), y = data$y,
       customdata = if (is.matrix(data$customdata) && is.numeric(data$customdata)) megabrowser_matrix_base64(data$customdata),
       text = data$text)
}

#' Serve full-resolution rows when the user zooms into a binned heatmap
#'
#' Call once in browser_allsamp_server(): listens to input$mb_zoom_rows (sent by
#' megabrowser_layout.js) and answers with the custom message "rc-mega-rows".
#' @param display_table reactive list(table, meta) of the drawn heatmap
#' @noRd
megabrowser_zoom_server <- function(input, session, display_table) {
  observeEvent(input$mb_zoom_rows, {
    rows <- megabrowser_zoom_rows(display_table()$table, input$mb_zoom_rows, isolate(input$color_mult))
    # overview = TRUE: the client could not fetch the matrix by reference (speed_blob_route.R) and asks for the
    # rows of the whole view over the websocket
    if (!is.null(rows)) session$sendCustomMessage("rc-mega-rows", c(
      list(id = session$ns("myPlotlyPlot"), overview = isTRUE(input$mb_zoom_rows$overview)), rows))
  })
}

#' Apply common layout and Plotly config to a megabrowser heatmap.
#' @noRd
megabrowser_configure_plotly_heatmap <- function(plot, heatmap_data) {
  if (isTRUE(heatmap_data$frame_view)) {
    # plotly_build may drop matrix customdata supplied through plot_ly; keep
    # the original values in both the built trace and its reusable attributes.
    if (!length(plot$x$data)) plot <- plotly::plotly_build(plot)
    plot$x$data[[1]]$colorscale <- megabrowser_frame_colorscale()
    plot$x$data[[1]]$zmin <- 0
    plot$x$data[[1]]$zmax <- 3
    plot$x$data[[1]]$zauto <- FALSE
    plot$x$data[[1]]$showscale <- FALSE
    plot$x$data[[1]]$customdata <- heatmap_data$customdata
    plot$x$data[[1]]$hoverinfo <- NULL
    if (length(plot$x$attrs)) {
      plot$x$attrs[[1]]$colorscale <- megabrowser_frame_colorscale()
      plot$x$attrs[[1]]$zmin <- 0
      plot$x$attrs[[1]]$zmax <- 3
      plot$x$attrs[[1]]$zauto <- FALSE
      plot$x$attrs[[1]]$showscale <- FALSE
      plot$x$attrs[[1]]$customdata <- heatmap_data$customdata
      plot$x$attrs[[1]]$hoverinfo <- NULL
    }
  }
  if (isTRUE(heatmap_data$translon_score) && !isTRUE(heatmap_data$frame_view)) plot <- plotly::style(plot, zmin = -1, zmax = 1, zmid = 0,
    showscale = TRUE, colorbar = list(title = list(text = "log2 FC", font = list(size = 10)),
      x = 1.01, xpad = 0, thickness = 14, tickfont = list(size = 10),
      tickvals = c(-1, 0, 1), ticktext = c("<= 0.5x", "1x", ">= 2x")))
  if (!is.null(heatmap_data$relative_cap) && !isTRUE(heatmap_data$frame_view)) {
    cap <- heatmap_data$relative_cap
    plot <- plotly::style(plot, colorscale = megabrowser_relative_colorscale(), zmin = -cap, zmax = cap, zmid = 0,
      hovertemplate = paste0("Position %{x}<br>Library row %{y}<br>log2 vs ", heatmap_data$relative_reference,
                             ": %{z:.2f}<extra></extra>"),
      showscale = TRUE, colorbar = list(title = list(text = paste("vs", heatmap_data$relative_reference), font = list(size = 10)),
        x = 1.01, xpad = 0, thickness = 14, tickfont = list(size = 10), tickvals = c(-cap, 0, cap),
        ticktext = c(sprintf("1/%.1f", 2^cap), "1", sprintf("%.1fx", 2^cap))))
  }
  if (!is.null(heatmap_data$zscore_cap)) {
    cap <- heatmap_data$zscore_cap
    plot <- plotly::style(plot, colorscale = megabrowser_relative_colorscale(), zmin = -cap, zmax = cap, zmid = 0,
      showscale = TRUE, colorbar = list(title = list(text = "z-score", font = list(size = 10)),
        x = 1.01, xpad = 0, thickness = 14, tickfont = list(size = 10)))
  }
  # Plain modes: a colour bar in the unit of the normalisation (megabrowser_value_scale.R)
  colorbar <- megabrowser_colorbar_spec(heatmap_data)
  if (!is.null(colorbar)) plot <- plotly::style(plot, showscale = TRUE,
    colorbar = c(colorbar, list(x = 1.01, xpad = 0, thickness = 14, tickfont = list(size = 10))))
  do.call(plotly::layout, c(list(plot), megabrowser_heatmap_layout(heatmap_data))) %>%
    plotly::config(doubleClick = FALSE)
}

#' Build the plotly megabrowser heatmap.
#' @noRd
megabrowser_plotly_heatmap <- function(table, colors, template = NULL, color_mult = 3,
                                       max_rows = megabrowser_heatmap_max_rows()) {
  heatmap_data <- megabrowser_plotly_heatmap_data(table, color_mult, max_rows)
  colorscale <- megabrowser_heatmap_colorscale(colors)
  if (!inherits(template, "plotly")) template <- megabrowserHeatmapPlotlyTemplate()
  plot <- megabrowser_heatmap_from_template(template, heatmap_data, colorscale)
  megabrowser_configure_plotly_heatmap(plot, heatmap_data)
}

#' ComplexHeatmap fallback for static megabrowser rendering.
#' @noRd
megabrowser_complex_heatmap <- function(table, colors, color_mult = 3) {
  clusters <- megabrowser_row_clusters(table)
  mat <- megabrowser_ordered_matrix(table)
  frame_view <- isTRUE(attr(table, "split_by_frame"))
  if (frame_view) {
    mat <- megabrowser_frame_encode(mat, color_mult, if (isTRUE(attr(table, "translon_score"))) c(-1, 1) else NULL,
      if (isTRUE(attr(table, "collapsed_translons"))) NULL else attr(table, "frame_phase"))
    palette <- megabrowser_frame_colorscale()
    colors <- circlize::colorRamp2(as.numeric(palette[, 1]) * 3, palette[, 2], space = "RGB")
  }
  cluster <- clusters$km$cluster[rev(unlist(clusters$row_clusters, use.names = FALSE))]
  cluster <- factor(cluster, levels = rev(sort(unique(cluster))))
  ComplexHeatmap::Heatmap(
    mat, show_row_dend = FALSE, cluster_columns = FALSE,
    cluster_rows = FALSE, use_raster = TRUE, raster_quality = 5,
    split = cluster, gap = unit(0.2, "mm"), col = if (!is.null(attr(table, "relative_log2")) && !frame_view)
      circlize::colorRamp2(attr(table, "relative_log2") * c(-1, 0, 1), megabrowser_relative_colorscale()[, 2], space = "RGB") else
      if (isTRUE(attr(table, "translon_score")) && !frame_view)
      circlize::colorRamp2(seq(-1, 1, length.out = length(colors)), colors, space = "RGB") else colors,
    show_row_names = FALSE, show_heatmap_legend = FALSE, row_title = NULL
  )
}

megabrowser_heatmap_colorscale <- function(colors) {
  rgb <- grDevices::col2rgb(colors)
  rgba <- grDevices::rgb(rgb[1, ], rgb[2, ], rgb[3, ], maxColorValue = 255)
  cbind(
    seq(0, 1, length.out = length(rgba)),
    rgba
  )
}

megabrowserHeatmapPlotlyTemplate <- function() {
  plotly::plotly_build(
    plotly::plot_ly(
      x = 1,
      y = 1,
      z = matrix(0, nrow = 1),
      type = "heatmapgl",
      showscale = FALSE,
      # "none", not "skip": no hover label, but plotly still emits plotly_click, which the
      # library click (open in the track browser) and the cell details need
      hoverinfo = "none"
    ) %>%
      plotly::layout(
        margin = margin_megabrowser(),
        xaxis = list(autorange = FALSE),
        yaxis = list(autorange = FALSE),
        dragmode = "zoom"
      )
  )
}

get_meta_browser_plot_full_shiny <- function(table, plot_object, controller, theme_template) {
  get_meta_browser_plot_full(table()$table,
                             plot_object(), controller()$id,
                             controller()$dff, controller()$summary_track,
                             controller()$display_annot,
                             region_type = controller()$region_type,
                             controller()$plotType, controller()$tx_annotation,
                             controller()$display_region,
                             controller()$annotation,
                             controller()$viewMode,
                             controller()$collapsed_introns_width,
                             theme_template
  )
}

renderMegabrowser <- function(plotType, ns,
                              height = "700px", width = "100%",
                              rel_heights = c(0.15, 0.75, 0.10)) {
  time_before <- Sys.time()
  # split container height by rel_heights
  rel_heights <- rel_heights / sum(rel_heights)
  h1 <- sprintf("calc(%s * %.6f)", height, rel_heights[1])
  h2 <- sprintf("calc(%s * %.6f)", height, rel_heights[2])
  h3 <- sprintf("calc(%s * %.6f)", height, rel_heights[3])

  if (plotType == "ggplot2") {
    tagList <- plotly::plotlyOutput(ns("mb_subplot_static"), height = sprintf("calc(%s * 1)", height), width = width) %>%
      shinycssloaders::withSpinner(color = "#0dc5c1")
  } else {
    top <- plotly::plotlyOutput(ns("mb_top_summary"), height = h1, width = width)
    middle <- plotly::plotlyOutput(ns("myPlotlyPlot"), height = h2, width = width)
    middle <- middle %>% shinycssloaders::withSpinner(color = "#0dc5c1")
    bottom <- plotly::plotlyOutput(ns("mb_bottom_gene"), height = h3, width = width)
    tagList <- tagList(div(class = "mega-summary-track", top),
                       div(class = "mega-heatmap-track", middle),
                       div(class = "mega-gene-track", bottom))
  }
  timer_done_nice_print("-- Mega browser 3 row plot done: ", time_before)
  return(tagList)
}

plotly_image_from_plot <- function(plot_fn, width, height, res = 96,
                                   bg = "transparent") {
  if (!requireNamespace("ragg", quietly = TRUE)) {
    stop("Package 'ragg' is required for plotly image rendering.")
  }
  if (!requireNamespace("base64enc", quietly = TRUE)) {
    stop("Package 'base64enc' is required for plotly image rendering.")
  }
  tmp <- tempfile(fileext = ".png")
  ragg::agg_png(filename = tmp, width = width, height = height,
                units = "px", res = res, background = bg)
  on.exit({
    if (file.exists(tmp)) unlink(tmp)
  }, add = TRUE)
  plot_fn()
  grDevices::dev.off()
  data_uri <- base64enc::dataURI(file = tmp, mime = "image/png")
  plotly::plot_ly(
    x = c(0, 1),
    y = c(0, 1),
    type = "scatter",
    mode = "markers",
    marker = list(opacity = 0),
    hoverinfo = "skip",
    showlegend = FALSE
  ) %>%
    plotly::layout(
      images = list(list(
        source = data_uri,
        xref = "paper", yref = "paper",
        x = 0, y = 1, sizex = 1, sizey = 1,
        sizing = "stretch", layer = "below"
      )),
      xaxis = list(visible = FALSE, range = c(0, 1), fixedrange = TRUE),
      yaxis = list(visible = FALSE, range = c(0, 1), fixedrange = TRUE),
      margin = list(l = 0, r = 0, t = 0, b = 0),
      paper_bgcolor = "rgba(0,0,0,0)",
      plot_bgcolor  = "rgba(0,0,0,0)"
    )
}

get_megabrowser_annotation_plot_shiny <- function(controller, templates = NULL, custom = list()) {
  p <- get_megabrowser_annotation_plot(controller()$id,
                             controller()$dff, controller()$summary_track,
                             controller()$display_annot,
                             region_type = controller()$region_type,
                             controller()$plotType, controller()$tx_annotation,
                             controller()$display_region,
                             controller()$annotation,
                             megabrowser_annotation_regions(controller(), custom),
                             controller()$viewMode,
                             controller()$collapsed_introns_width,
                             templates = templates
  )
  p$x$source <- "mb_bottom"
  p
}

megabrowser_annotation_regions <- function(controller, custom) {
  if (!length(custom)) return(controller$customRegions)
  mapped <- GenomicRanges::GRangesList(lapply(custom, function(region) {
    intervals <- region$ranges
    names(intervals) <- rep("1", length(intervals))
    unlist(ORFik::pmapFromTranscriptF(intervals, controller$display_region[1], removeEmpty = TRUE), use.names = FALSE)
  }))
  names(mapped) <- vapply(custom, `[[`, character(1), "labels")
  if (is.null(controller$customRegions)) mapped else c(controller$customRegions, mapped)
}

#' Full plot for allsamples browser
#'
#' @param id id of transcript
#' @param df ORFik experiment
#' @param summary logical, default TRUE (add top plot)
#' @param annotation logical, default TRUE (add bottom annotation track)
#' @param region_type character, "what is the coverage region?" Usually full mrna:
#' "mrna" or "leader+cds".
#' @param plotType = "plotly",
#' @param tx_annotation a GRangesList of tx annotation
#' @param display_region a GRangesList of display region
#' @param cds_annotation a GRangesList of cds annotation
#' @param custom_regions optional custom annotation regions to draw.
#' @param viewMode character, "tx" or "genomic"
#' @param collapse_intron_flank integer, if TRUE and viewMode genomic, collapse
#' introns to this max size.
#' @param templates optional plotly template bundle.
#' @return a cowplot grub
#' @importFrom cowplot plot_grid
get_megabrowser_annotation_plot <- function(id, df,
                                       summary = TRUE, annotation = TRUE,
                                       region_type,
                                       plotType = "plotly",
                                       tx_annotation, display_region,
                                       cds_annotation, custom_regions = NULL,
                                       viewMode,
                                       collapse_intron_flank,
                                       templates = NULL) {
  time_before <- Sys.time()
  res <- annotation_track_allsamples(df, id, display_region, cds_annotation,
                                     tx_annotation, custom_regions,
                                     viewMode, collapse_intron_flank,
                                     templates = templates)

  timer_done_nice_print("-- Mega browser annotation plot done: ", time_before)
  return(res)
}

add_alpha <- function(cols, alpha = 0.7) {
  rgb <- grDevices::col2rgb(cols)
  sprintf("rgba(%d,%d,%d,%.3f)",
          rgb[1, ], rgb[2, ], rgb[3, ], alpha)
}

profile_plotly_gl <- function(dt, frame_colors = frame_color_themes("R"),
                              bar_px = 6, alpha = 0.7,
                              template = covPanelColumnsGLPlotlyTemplate(bar_px = bar_px)) {
  # dt needs: position, count, frame
  stopifnot(is.data.table(dt) || is.data.frame(dt))
  dt <- as.data.table(dt)
  x_range <- range(dt$position, na.rm = TRUE)


  # ensure deterministic order
  dt[, frame := as.character(frame)]
  frame_colors <- add_alpha(frame_colors, alpha)

  p <- template
  frame_levels <- sort(unique(dt$frame))
  for (i in seq_along(frame_levels)) {
    fr <- frame_levels[[i]]
    d <- dt[frame == fr]
    if (nrow(d) == 0L) next

    tt <- paste0(
      "frame: ", fr,
      "<br>pos: ", d$position,
      "<br>count: ", d$count
    )
    seg <- track_vertical_segments(d$position, d$count, tt)

    col <- frame_colors[as.integer(fr) + 1L]
    if (is.null(col)) col <- "grey50"

    p$x$data[[i]]$x <- seg$x
    p$x$data[[i]]$y <- seg$y
    p$x$data[[i]]$text <- seg$text
    p$x$data[[i]]$name <- fr
    p$x$data[[i]]$legendgroup <- fr
    p$x$data[[i]]$line$color <- col
  }
  if (length(p$x$data) > length(frame_levels)) {
    p$x$data <- p$x$data[seq_along(frame_levels)]
  }

  p %>%
    layout(
      showlegend = FALSE,        # remove legend globally
      margin = margin_megabrowser(),
      paper_bgcolor = "rgba(0,0,0,0)",
      plot_bgcolor  = "rgba(0,0,0,0)",
      xaxis = list(
        range = x_range,
        autorange = FALSE,
        showticklabels = FALSE,
        ticks = "",
        showgrid = FALSE,
        zeroline = FALSE,
        title = NULL,
        fixedrange = FALSE
      ),
      yaxis = list(
        showticklabels = FALSE,
        ticks = "",
        showgrid = FALSE,
        zeroline = FALSE,
        title = NULL,
        fixedrange = TRUE
      )
    )
}

#' TRUE when a megabrowser summary coverage table cannot be plotted.
#' @noRd
mb_summary_track_is_empty <- function(mat) {
  is.null(mat) || nrow(mat) == 0L ||
    !all(c("position", "count") %in% names(mat)) ||
    !any(is.finite(mat$position)) ||
    !any(is.finite(mat$count))
}

#' Shared x-axis style for the megabrowser summary track.
#' @noRd
mb_summary_xaxis <- function(x_range) {
  list(range = x_range, autorange = FALSE, showticklabels = FALSE,
       ticks = "", showgrid = FALSE, zeroline = FALSE, title = NULL,
       fixedrange = FALSE)
}

#' Shared y-axis style for the megabrowser summary track.
#' @noRd
mb_summary_yaxis <- function() {
  list(showticklabels = FALSE, ticks = "", showgrid = FALSE,
       zeroline = FALSE, title = NULL, fixedrange = TRUE)
}

#' Shared layout for the megabrowser summary track.
#' @noRd
mb_summary_track_layout <- function(x_range) {
  list(
    showlegend = FALSE,
    hovermode = "closest",
    margin = margin_megabrowser(),
    paper_bgcolor = "rgba(0,0,0,0)",
    plot_bgcolor = "rgba(0,0,0,0)",
    xaxis = mb_summary_xaxis(x_range),
    yaxis = mb_summary_yaxis()
  )
}

#' Apply shared layout and source metadata to a summary track plot.
#' @noRd
mb_finalize_summary_track <- function(plot, x_range) {
  plot <- do.call(plotly::layout, c(list(plot), mb_summary_track_layout(x_range))) %>%
    plotly::config(doubleClick = FALSE)
  plot$x$layout$yaxis$title <- NULL
  plot$x$source <- "mb_top"
  plot
}

#' Empty summary track placeholder.
#' @noRd
mb_empty_summary_track <- function(template) {
  mb_finalize_summary_track(template, c(0, 1))
}

#' Summary track profile plot before shared layout and JS hooks.
#' @noRd
mb_summary_profile_plot <- function(mat, template) {
  createSinglePlot(
    profile = mat, withFrames = TRUE, frame_colors = "R", colors = NULL,
    ylabels = "summary", ylabels_full_name = "summary", lines = numeric(),
    type = "columns", lib_index = 1, total_libs = 1, flip_ylabel = FALSE,
    templates = list(cov_panel_columns_plotly = template)
  )
}

#' Non-empty summary track plot with column switching and line simplification.
#' @noRd
mb_nonempty_summary_track <- function(mat, template) {
  plot <- mb_summary_profile_plot(mat, template) %>%
    mb_finalize_summary_track(range(mat$position, na.rm = TRUE)) %>%
    addColumnsZoomSwitch() %>%
    lineDeSimplify()
  plot$x$layout$yaxis$title <- NULL
  plot$x$source <- "mb_top"
  plot
}

summary_track_allsamples <- function(mat, template = NULL) {
  time_before <- Sys.time()
  if (is.null(template)) template <- covPanelColumnsPlotlyTemplate()
  summary_plot <- if (mb_summary_track_is_empty(mat)) {
    mb_empty_summary_track(template)
  } else {
    mb_nonempty_summary_track(mat, template)
  }
  timer_done_nice_print("-- Mega browser summary track done: ", time_before)
  return(summary_plot)
}

annotation_track_allsamples <- function(df, id, display_range, annotation,
                                        tx_annotation, custom_regions = NULL,
                                        viewMode, collapse_intron_flank,
                                        templates = NULL) {
  annotation_list <- annotation_controller(
    df = df,
    display_range = display_range,
    annotation = annotation,
    leader_extension = 0,
    trailer_extension = 0,
    viewMode = viewMode
  )
  gene_model_panel <- createGeneModelPanel(annotation_list$display_range, annotation_list$annotation,
                                           tx_annotation = tx_annotation,
                                           custom_regions = custom_regions,
                                           viewMode = viewMode, collapse_intron_flank)
  return(geneModelPanelPlotly(
    gene_model_panel[[1]],
    template = templates$gene_model_panel_plotly
  ))
}

#' Enrichment term value, accepting the pre-2026-12-01 name "Other gene tpm bins"
#' @keywords internal
megabrowser_enrichment_term_value <- function(x) {
  if (identical(x, "Other gene tpm bins")) "Other gene expression bins" else x
}

validate_enrichment_term <- function(enrichment_term, clusters, ratio_interval, other_gene, metadata_field) {
  valid_enrichment_clusterings <- c(clusters != 1, isTruthy(ratio_interval), isTruthy(other_gene))
  enrichment_test_types <- c("Clusters", "Ratio bins", "Other gene expression bins")[valid_enrichment_clusterings]

  valid_enrichment_terms <- c(metadata_field, enrichment_test_types)
  shiny::validate(
    shiny::need(
      enrichment_term %in% valid_enrichment_terms,
      paste0(
        "Enrichment term is not valid. Valid options: ",
        paste(valid_enrichment_terms, collapse = ", ")
      )
    )
  )
  invisible(NULL)
}

#' Given ratio interval user input, format correctly
#' @param ratio_interval character or NULL, if defined character, will format it
#' @return a numeric interval, if input !isTruthy, returns NULL
#' @noRd
get_ratio_interval <- function(ratio_interval) {
  if (isTruthy(ratio_interval)) {
    split_ratio <- unlist(strsplit(ratio_interval, ";"))

    temp_interval <- strsplit(split_ratio, ":|-")
    single_input <- lengths(temp_interval) == 1
    if (any(lengths(temp_interval) > 2)) stop("Malformed sort in interval input!")
    if(any(single_input)) {
      temp_interval[which(single_input)] <- lapply(temp_interval[which(single_input)], function(x) rep(x, 2))
    }
    temp_interval <- as.numeric(unlist(temp_interval))

    if (anyNA(temp_interval)) stop("Malformed sort in interval input!")
    ratio_interval <- temp_interval
  } else ratio_interval <- NULL

  return(ratio_interval)
}
