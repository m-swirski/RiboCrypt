# Read-length and offset explorer: plotly figures. Palette and layout helpers of the Codon atlas
# (R/codon_atlas_plots.R): blue = good / more, grey = neutral, orange = below expectation.

#' Value definitions of the heatmap: label, unit text, colour scale, z range
#' @keywords internal
readlength_explorer_values <- function() {
  blue <- c("#f3f6fb", "#b7d3f6", "#5598e7", "#1c5cab", "#0d366b")
  seq_scale <- unname(Map(function(p, c) list(p, c), seq(0, 1, length.out = length(blue)), blue))
  # frame-0 share: one third (no periodicity) is the neutral midpoint of a 0..1 axis
  f0 <- list(list(0, "#b8431a"), list(0.2, "#eb6834"), list(1 / 3, "#efeeeb"), list(0.5, "#b7d3f6"),
             list(0.65, "#5598e7"), list(0.8, "#1c5cab"), list(1, "#0d366b"))
  list(
    share = list(label = "Share of P-sites", title = "% of P-sites", scale = seq_scale, range = c(0, 60),
                 fmt = function(v) sprintf("%.1f %%", v)),
    frame0 = list(label = "Frame-0 share", title = "Frame-0 share", scale = f0, range = c(0, 1),
                  fmt = function(v) sprintf("%.2f", v)),
    offset = list(label = "P-site offset", title = "Offset (nt)", scale = NULL, range = c(8.5, 16.5),
                  fmt = function(v) sprintf("%.0f nt", v)))
}

#' Stepped colour scale of the offsets 9..16 (12, the common offset, is neutral grey)
#' @keywords internal
readlength_explorer_offset_scale <- function() {
  cols <- c(`9` = "#7a2a0e", `10` = "#b8431a", `11` = "#f0a184", `12` = "#dddcd7", `13` = "#9ec3f0", `14` = "#5598e7",
            `15` = "#1c5cab", `16` = "#0d366b")
  n <- length(cols)
  out <- list()
  for (i in seq_len(n)) out <- c(out, list(list((i - 1) / n, cols[[i]]), list(i / n, cols[[i]])))
  out
}

#' Unique row labels of the heatmap: the library (and its study), or the number of libraries and the first and last
#' @param binned readlength_explorer_bin()
#' @param rows readlength_explorer_rows() or NULL
#' @keywords internal
readlength_explorer_row_labels <- function(binned, rows = NULL) {
  lab <- vapply(seq_along(binned$runs), function(i) {
    r <- binned$runs[[i]]
    if (length(r) == 1L) {
      s <- if (!is.null(rows)) rows$study[match(r, rows$Run)] else NA
      paste0("<b>", r, "</b>", if (!is.na(s)) paste0(" · ", s))
    } else sprintf("<b>%d libraries</b> (%s … %s)", length(r), r[1], r[length(r)])
  }, character(1))
  paste0(lab, " · ", binned$group)
}

#' Heatmap libraries x read length
#'
#' @param binned readlength_explorer_bin()
#' @param value "share", "frame0" or "offset"
#' @param rows readlength_explorer_rows() (for the hover: study, grade)
#' @param is_phone logical
#' @param source plotly source of the click event
#' @return plotly object; y of a cell = its row label (readlength_explorer_row_labels())
#' @keywords internal
readlength_explorer_heatmap <- function(binned, value = "share", rows = NULL, is_phone = FALSE, source = "readlength") {
  def <- readlength_explorer_values()[[value]]
  z <- binned[[value]]
  n <- nrow(z); lengths <- colnames(z)
  if (identical(value, "offset")) z <- pmin(pmax(z, 9), 16)
  # row labels are the y categories (sent once per row, shown by the hover template); cells carry only their numbers
  who <- readlength_explorer_row_labels(binned, rows)
  fmt <- function(m, f) ifelse(is.na(m), "–", f(m))
  vals <- readlength_explorer_values()
  hover <- matrix(paste0(fmt(binned$share, vals$share$fmt), " of P-sites, frame 0 ", fmt(binned$frame0, vals$frame0$fmt),
                         ", offset ", fmt(binned$offset, vals$offset$fmt)), nrow = n)
  hover[is.na(binned$share)] <- "not used"
  colorbar <- list(title = list(text = def$title, font = list(size = 11), side = "top"), len = if (is_phone) 0.5 else 0.55, thickness = 12,
                   y = 1, yanchor = "top", outlinewidth = 0)
  if (is_phone) colorbar <- list(title = list(text = def$title, font = list(size = 11), side = "top"), orientation = "h", len = 0.9,
                                 thickness = 10, y = -0.01, yanchor = "top", x = 0.5, xanchor = "center", outlinewidth = 0)
  if (identical(value, "offset")) colorbar <- c(colorbar, list(tickvals = 9:16, ticktext = c("≤9", 10:15, "≥16")))
  p <- plotly::plot_ly(x = lengths, y = who, z = z, type = "heatmap", source = source,
                       colorscale = if (identical(value, "offset")) readlength_explorer_offset_scale() else def$scale,
                       zmin = def$range[1], zmax = def$range[2], text = hover,
                       hovertemplate = "%{y}<br>%{x} nt: %{text}<extra></extra>", colorbar = colorbar,
                       xgap = 1, ygap = if (n <= 80) 1 else 0, hoverongaps = FALSE)
  # groups: tick labels at the middle of each run of rows, separators between them
  runs <- rle(binned$group)
  ends <- cumsum(runs$lengths); starts <- ends - runs$lengths + 1L
  libs <- vapply(seq_along(ends), function(i) sum(binned$n[starts[i]:ends[i]]), numeric(1))
  show <- runs$lengths >= max(1, n * if (is_phone) 0.05 else 0.022) & length(ends) > 1L
  short <- function(x, w) ifelse(nchar(x) > w, paste0(substr(x, 1, w - 1), "…"), x)
  labels <- sprintf("%s (%s)", short(runs$values, if (is_phone) 14 else 26), format(libs, big.mark = ",", trim = TRUE))
  lines <- if (length(ends) > 1L && length(ends) <= 400L) lapply(utils::head(ends, -1L), function(e) list(
    type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = e - 0.5, y1 = e - 0.5, line = list(color = "#ffffff", width = if (n > 300) 1 else 2)))
  p <- plotly::layout(p,
    xaxis = list(title = "Read length (nt)", type = "category", side = "top", tickfont = list(size = if (is_phone) 9 else 11),
                 showgrid = FALSE, fixedrange = TRUE),
    yaxis = list(title = "", type = "category", categoryorder = "array", categoryarray = who, autorange = "reversed",
                 tickmode = "array", tickvals = ((starts + ends) / 2 - 1)[show],
                 ticktext = labels[show], tickfont = list(size = if (is_phone) 9 else 11), showgrid = FALSE, zeroline = FALSE,
                 automargin = TRUE),
    shapes = lines)
  p <- codon_atlas_finish(p, is_phone, "RC_read_lengths", margin = list(l = if (is_phone) 4 else 20, r = if (is_phone) 4 else 10, t = 56, b = if (is_phone) 56 else 16))
  plotly::event_register(p, "plotly_click")
}

#' Colours and labels of the verdicts
#' @keywords internal
readlength_explorer_verdicts <- function() {
  list(colors = c(trusted = "#1c5cab", mixed = "#8a8983", weak = "#eb6834", rare = "#c9c8c3"),
       labels = c(trusted = "Trusted", mixed = "Mixed", weak = "Weak periodicity", rare = "Rare"))
}

#' Summary per read length: share of P-sites (top) and frame-0 share with the spread over studies (bottom)
#' @param trust readlength_explorer_trust()
#' @param is_phone logical
#' @return plotly object
#' @keywords internal
readlength_explorer_trust_plot <- function(trust, is_phone = FALSE) {
  ink <- codon_atlas_ink()
  v <- readlength_explorer_verdicts()
  x <- as.character(trust$read_length)
  hover <- sprintf(paste0("<b>%s nt</b>: %s<br>%s libraries, %s studies<br>share of P-sites %.1f %% (studies 25-75 %%: %.1f-%.1f)",
                          "<br>frame-0 share %.2f (%.2f-%.2f)<br>frame 0 is the best frame in %.0f %% of the libraries",
                          "<br>offset %s nt in %.0f %% of the libraries"),
                   x, v$labels[trust$verdict], format(trust$n_libs, big.mark = ","), trust$n_studies, trust$share, trust$share_q25,
                   trust$share_q75, trust$frame0, trust$frame0_q25, trust$frame0_q75, 100 * trust$libs_frame0_best,
                   trust$offset, 100 * trust$offset_agree)
  top <- plotly::plot_ly(x = x, y = trust$share, type = "bar", marker = list(color = unname(v$colors[trust$verdict])),
                         error_y = list(type = "data", symmetric = FALSE, array = trust$share_q75 - trust$share,
                                        arrayminus = trust$share - trust$share_q25, color = ink$secondary, thickness = 1, width = 2),
                         text = hover, hoverinfo = "text", textposition = "none", showlegend = FALSE)
  top <- plotly::layout(top, yaxis = list(title = "% of P-sites", gridcolor = ink$grid, zeroline = FALSE, rangemode = "tozero"))
  bottom <- plotly::plot_ly(showlegend = FALSE)
  for (k in names(v$colors)) {
    d <- trust[trust$verdict == k]
    if (!nrow(d)) next
    bottom <- plotly::add_trace(bottom, x = as.character(d$read_length), y = d$frame0, type = "scatter", mode = "markers",
      marker = list(color = v$colors[[k]], size = 10, line = list(color = "#ffffff", width = 2)),
      error_y = list(type = "data", symmetric = FALSE, array = d$frame0_q75 - d$frame0, arrayminus = d$frame0 - d$frame0_q25,
                     color = v$colors[[k]], thickness = 2, width = 0),
      text = hover[trust$verdict == k], hoverinfo = "text", name = v$labels[[k]], showlegend = TRUE)
  }
  bottom <- plotly::layout(bottom,
    yaxis = list(title = "Frame-0 share", range = c(0.2, 0.9), gridcolor = ink$grid, zeroline = FALSE),
    shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = 1 / 3, y1 = 1 / 3,
                       line = list(color = ink$secondary, width = 1, dash = "dot"))),
    annotations = list(list(xref = "paper", x = 1, xanchor = "right", y = 1 / 3, yanchor = "top", text = "1/3: no periodicity",
                            showarrow = FALSE, font = list(size = 10, color = ink$secondary))))
  p <- plotly::subplot(top, bottom, nrows = 2, shareX = TRUE, heights = c(0.42, 0.58), titleY = TRUE, margin = 0.04)
  p <- plotly::layout(p, xaxis = list(title = "Read length (nt)", type = "category", categoryorder = "array", categoryarray = x),
                      bargap = 0.25, legend = list(orientation = "h", y = -0.22, x = 0, font = list(size = 11)))
  codon_atlas_finish(p, is_phone, "RC_read_length_trust", margin = list(l = 56, r = 12, t = 10, b = 70))
}
