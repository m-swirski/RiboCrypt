# Plot builders of the gene card, the library recommender and the translon usage panel
# (app v2 phase 3, builder F1). All are SVG plotly (phone safe, a few hundred marks).

#' Axis transform of a strip plot
#' @param scale "log" (log10(x + 1), ticks labelled in the original unit) or "linear"
#' @keywords internal
rc_strip_transform <- function(x, scale = "log") if (identical(scale, "log")) log10(pmax(x, 0) + 1) else x

#' Ticks of a log10(x + 1) axis
#' @param max_value largest untransformed value
#' @return list(tickvals, ticktext)
#' @keywords internal
rc_strip_log_ticks <- function(max_value) {
  top <- max(1, ceiling(log10(max(max_value, 1) + 1)))
  v <- c(0, 10^(0:top))
  if (top > 4) v <- c(0, 10^seq(0, top, by = 2))
  lab <- ifelse(v >= 1e6, paste0(v / 1e6, "M"), ifelse(v >= 1e3, paste0(v / 1e3, "k"), as.character(v)))
  list(tickvals = log10(v + 1), ticktext = lab)
}

#' Rows of a strip plot: selection groups first, then the groups of `stats`
#' @param stats gene_group_stats() in display order
#' @param selection NULL or list(stats) of the active selection
#' @param max_rows rows of `stats` shown
#' @param only_boxes keep only groups with a box (>= min studies)
#' @return data.table(row, group, kind = "selection" | "group", n_studies, n_libraries, median, q25,
#' q75, min, max, box)
#' @keywords internal
rc_strip_rows <- function(stats, selection = NULL, max_rows = 30L, only_boxes = TRUE) {
  g <- data.table::copy(stats)
  if (only_boxes) g <- g[box == TRUE]
  g <- utils::head(g, max_rows)
  g[, kind := "group"]
  if (!is.null(selection) && NROW(selection$stats)) {
    s <- data.table::copy(selection$stats)[, kind := "selection"]
    g <- rbind(s, g)
  }
  g[, row := seq_len(.N)]
  g[]
}

#' Horizontal box + strip plot over study medians
#'
#' One row per group. A dot = one study (the median of its libraries in the group). Groups with
#' at least 3 studies get a box (quartiles of the study medians) with a median line and whiskers
#' to the smallest and largest study; smaller groups show their dots only.
#' @param studies data.table(group, study, n_libraries, value) of the groups
#' @param rows rc_strip_rows()
#' @param selection NULL or list(studies) of the active selection (rows of kind "selection")
#' @param scale "log" (log10(value + 1)) or "linear"
#' @param x_title axis title (unit and normalisation)
#' @param value_label short name of the value in hovers ("CPM", "log2 ratio")
#' @param digits digits of hover values
#' @param row_colours NULL or named character group -> colour (default: one colour)
#' @param zero_line draw a reference line at 0 (ratios)
#' @param is_cellphone shorter labels, no mode bar
#' @param source plotly event source (click on a dot: customdata = "<kind>\\t<group>\\t<study>")
#' @return plotly htmlwidget
#' @keywords internal
rc_study_strip_plot <- function(studies, rows, selection = NULL, scale = "log", x_title = "", value_label = "value",
                                digits = 1L, row_colours = NULL, zero_line = FALSE, is_cellphone = FALSE,
                                source = NULL) {
  if (!nrow(rows)) return(rc_empty_plot("No group has enough studies to summarise."))
  q <- rc_study_strip_parts(studies, rows, selection, scale, x_title, value_label, digits, row_colours, zero_line, is_cellphone)
  p <- plotly::plot_ly(source = source, height = q$height)
  if (q$has_boxes) {
    p <- plotly::add_trace(p, type = "scatter", mode = "lines", x = q$whisk$x, y = q$whisk$y, hoverinfo = "skip", showlegend = FALSE,
                           line = list(color = "#8fa3a4", width = 1))
    p <- plotly::add_trace(p, type = "scatter", mode = "lines", x = q$med$x, y = q$med$y, hoverinfo = "skip", showlegend = FALSE,
                           line = list(color = q$col[["ink"]], width = 2))
  }
  p <- plotly::add_trace(p, type = "scatter", mode = "markers", x = q$pts_x, y = q$pts_y, showlegend = FALSE,
    customdata = q$pts_customdata, marker = q$pts_marker, text = q$pts_text, hoverinfo = "text")
  # one hover target per row with the group summary (at the right edge, outside the dots)
  p <- plotly::add_trace(p, type = "scatter", mode = "markers", x = q$sum_x, y = q$sum_y,
                         marker = list(size = 14, color = "rgba(0,0,0,0)"), text = q$sum_text, hoverinfo = "text", showlegend = FALSE)
  p <- plotly::layout(p, shapes = q$shapes, hovermode = "closest", dragmode = FALSE,
    xaxis = q$xaxis, yaxis = q$yaxis, margin = q$margin,
    paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
    hoverlabel = list(bgcolor = "#ffffff", bordercolor = q$col[["grid"]], font = list(color = q$col[["ink"]], size = 12)))
  if (!is.null(source)) p <- plotly::event_register(p, "plotly_click")
  plotly::config(p, displayModeBar = FALSE, responsive = TRUE)
}

#' Data of a study strip plot (rc_study_strip_plot(); the gene card's fast payload uses the same values)
#' @inheritParams rc_study_strip_plot
#' @return list of the trace arrays, shapes, axes, margin and height
#' @keywords internal
rc_study_strip_parts <- function(studies, rows, selection = NULL, scale = "log", x_title = "", value_label = "value",
                                 digits = 1L, row_colours = NULL, zero_line = FALSE, is_cellphone = FALSE) {
  col <- gene_card_colours()
  fmt <- function(v) formatC(v, format = "f", digits = digits, big.mark = ",")
  tf <- function(v) rc_strip_transform(v, scale)
  colour_of <- function(kind, group) ifelse(kind == "selection", col[["selection"]],
    if (is.null(row_colours)) col[["main"]] else ifelse(is.na(row_colours[group]), col[["main"]], row_colours[group]))
  rows <- data.table::copy(rows)
  rows[, colour := colour_of(kind, group)]
  pts <- rbind(
    if (!is.null(selection)) merge(data.table::copy(selection$studies)[, kind := "selection"], rows[kind == "selection", .(group, kind, row, colour)], by = c("group", "kind")),
    merge(data.table::copy(studies)[, kind := "group"], rows[kind == "group", .(group, kind, row, colour)], by = c("group", "kind")))
  set.seed(1L)
  data.table::setorder(pts, row, study)
  pts[, y := row + stats::runif(.N, -0.24, 0.24)]
  width <- if (is_cellphone) 16L else 34L
  short <- function(x) ifelse(nchar(x) > width, paste0(substr(x, 1L, width - 1L), "…"), x)
  ticktext <- sprintf("%s%s <span style='color:%s'>· %s</span>", ifelse(rows$kind == "selection", "<b>", ""),
                      paste0(htmltools::htmlEscape(short(rows$group)), ifelse(rows$kind == "selection", "</b>", "")), "#74888a",
                      if (is_cellphone) rows$n_studies else paste(rows$n_studies, ifelse(rows$n_studies == 1L, "study", "studies")))
  # phones: plain tick text and a fixed left margin (automargin measures the HTML source of the
  # label and leaves a third of a 400 px screen empty)
  phone_labels <- paste0(short(rows$group), " \u00b7 ", rows$n_studies)
  if (is_cellphone) ticktext <- phone_labels
  left <- if (is_cellphone) 12 + 5.6 * max(nchar(phone_labels)) else 8
  boxed <- rows[box == TRUE]
  shapes <- lapply(seq_len(nrow(boxed)), function(i) list(type = "rect", xref = "x", yref = "y", layer = "below",
    x0 = tf(boxed$q25[i]), x1 = tf(boxed$q75[i]), y0 = boxed$row[i] - 0.32, y1 = boxed$row[i] + 0.32,
    fillcolor = grDevices::adjustcolor(boxed$colour[i], alpha.f = 0.16), line = list(color = boxed$colour[i], width = 1)))
  if (zero_line) shapes <- c(shapes, list(list(type = "line", xref = "x", yref = "paper", x0 = 0, x1 = 0, y0 = 0, y1 = 1,
                                               layer = "below", line = list(color = "#74888a", width = 1, dash = "dot"))))
  n_sel <- sum(rows$kind == "selection")
  if (n_sel > 0L && n_sel < nrow(rows)) shapes <- c(shapes, list(list(type = "line", xref = "paper", yref = "y", x0 = 0, x1 = 1,
    y0 = n_sel + 0.5, y1 = n_sel + 0.5, line = list(color = col[["grid"]], width = 2))))
  seg <- function(x0, x1, y0, y1) list(x = as.vector(rbind(x0, x1, NA)), y = as.vector(rbind(y0, y1, NA)))
  whisk <- seg(c(tf(boxed$min), tf(boxed$q75)), c(tf(boxed$q25), tf(boxed$max)), rep(boxed$row, 2), rep(boxed$row, 2))
  med <- seg(tf(boxed$median), tf(boxed$median), boxed$row - 0.32, boxed$row + 0.32)
  summary_text <- sprintf("<b>%s</b><br>%s studies, %s libraries<br>median of study medians: %s%s", htmltools::htmlEscape(rows$group),
    rows$n_studies, format(rows$n_libraries, big.mark = ","), fmt(rows$median),
    ifelse(rows$box, sprintf("<br>quartiles: %s to %s", fmt(rows$q25), fmt(rows$q75)), "<br>fewer than 3 studies: no box"))
  xr <- range(c(tf(pts$value), if (zero_line) 0), na.rm = TRUE)
  pad <- max(diff(xr) * 0.04, 0.05)
  axis_x <- list(title = list(text = x_title, font = list(size = 12)), range = c(xr[1] - pad, xr[2] + pad), zeroline = FALSE,
                 gridcolor = col[["grid"]], fixedrange = TRUE, tickfont = list(size = 11))
  if (identical(scale, "log")) axis_x <- c(axis_x, rc_strip_log_ticks(max(pts$value, na.rm = TRUE)))
  list(col = col, height = 70L + 26L * nrow(rows), has_boxes = nrow(boxed) > 0L, whisk = whisk, med = med,
       pts_x = tf(pts$value), pts_y = pts$y, pts_customdata = paste(pts$kind, pts$group, pts$study, sep = "\t"),
       pts_marker = list(color = pts$colour, size = if (is_cellphone) 7 else 8, opacity = 0.85, line = list(color = "#ffffff", width = 1)),
       pts_text = sprintf("<b>%s</b><br>%s<br>%s (study median): %s<br>%s %s", htmltools::htmlEscape(pts$study), htmltools::htmlEscape(pts$group),
                          value_label, fmt(pts$value), pts$n_libraries, ifelse(pts$n_libraries == 1L, "library", "libraries")),
       sum_x = rep(xr[2] + pad * 0.6, nrow(rows)), sum_y = rows$row, sum_text = summary_text, shapes = shapes, xaxis = axis_x,
       yaxis = list(title = "", tickmode = "array", tickvals = rows$row, ticktext = ticktext, range = c(nrow(rows) + 0.6, 0.4),
                    showgrid = FALSE, zeroline = FALSE, fixedrange = TRUE, automargin = !is_cellphone, tickfont = list(size = if (is_cellphone) 10 else 12)),
       margin = list(l = left, r = 8, t = 8, b = 44))
}

#' Empty plot with a message
#' @keywords internal
rc_empty_plot <- function(message) {
  p <- plotly::layout(plotly::plot_ly(type = "scatter", mode = "markers", height = 120),
    xaxis = list(visible = FALSE), yaxis = list(visible = FALSE),
    paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
    annotations = list(list(text = message, x = 0.5, y = 0.5, xref = "paper", yref = "paper", showarrow = FALSE,
                            font = list(color = "#74888a", size = 13))))
  plotly::config(p, displayModeBar = FALSE)
}

#' Recommender dot plot: P-sites of the gene (x, log) against the library's frame-0 share (y)
#' @param tab library_recommender_table() of all candidate libraries (before the per-study cap)
#' @param chosen character, Runs of the ranked list (highlighted)
#' @param gene_label gene symbol for the axis title
#' @return plotly htmlwidget
#' @keywords internal
library_recommender_plot <- function(tab, chosen = character(), gene_label = "the gene", is_cellphone = FALSE, source = NULL) {
  col <- gene_card_colours()
  x <- tab[is.finite(frame0) & psites > 0]
  if (!nrow(x)) return(rc_empty_plot("No library has P-sites for this gene and a frame-0 share."))
  x[, picked := Run %in% chosen]
  hover <- function(d) sprintf("<b>%s</b><br>%s P-sites in the CDS (CPM %s)<br>frame 0: %.0f %%, grade %s<br>%s, %s<br>%s",
    d$Run, format(d$psites, big.mark = ","), gene_card_format_cpm(d$cpm), d$frame0, ifelse(is.na(d$grade), "not graded", d$grade),
    htmltools::htmlEscape(d$group), htmltools::htmlEscape(d$inhibitor), htmltools::htmlEscape(d$study))
  rest <- x[picked == FALSE]; top <- x[picked == TRUE]
  p <- plotly::plot_ly(source = source, height = if (is_cellphone) 300 else 360)
  p <- plotly::add_trace(p, type = "scatter", mode = "markers", x = rest$psites, y = rest$frame0, name = "other libraries",
    marker = list(color = col[["muted"]], size = 5, opacity = 0.45), text = hover(rest), hoverinfo = "text", customdata = rest$Run)
  p <- plotly::add_trace(p, type = "scatter", mode = "markers", x = top$psites, y = top$frame0, name = "ranked list",
    marker = list(color = col[["main"]], size = 9, line = list(color = "#ffffff", width = 1.5)), text = hover(top), hoverinfo = "text",
    customdata = top$Run)
  p <- plotly::layout(p, hovermode = "closest", dragmode = FALSE,
    xaxis = list(title = list(text = sprintf("P-sites in the CDS of %s (log scale)", gene_label), font = list(size = 12)), type = "log",
                 gridcolor = col[["grid"]], zeroline = FALSE, fixedrange = TRUE),
    yaxis = list(title = list(text = "Frame-0 share of the library (%)", font = list(size = 12)), gridcolor = col[["grid"]],
                 zeroline = FALSE, fixedrange = TRUE, automargin = TRUE),
    legend = list(orientation = "h", x = 0, y = 1.12),
    margin = list(l = 8, r = 8, t = 8, b = 44), paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
    hoverlabel = list(bgcolor = "#ffffff", bordercolor = col[["grid"]], font = list(color = col[["ink"]], size = 12)))
  plotly::config(p, displayModeBar = FALSE, responsive = TRUE)
}
