# Stop codon and start codon pages: plotly figures (shared helpers have the prefix site_atlas_).
# Same visual system as the Codon atlas: study medians as dots, quartiles as thick and 5-95 % as thin lines,
# diverging blue - grey - orange for values relative to a reference, one blue ramp for magnitudes.

#' Sequential colour scale (one hue, light to dark)
#' @keywords internal
site_atlas_sequential <- function() {
  cols <- c("#f3f6fb", "#d5e4f8", "#9ec3f0", "#5598e7", "#1c5cab", "#0d366b")
  unname(Map(function(p, c) list(p, c), seq(0, 1, length.out = length(cols)), cols))
}

#' Text colour readable on a cell of a colour scale
#' @param v numeric values
#' @param zmin,zmax colour range
#' @param diverging logical
#' @keywords internal
site_atlas_cell_ink <- function(v, zmin, zmax, diverging) {
  x <- (v - zmin) / (zmax - zmin)
  dark <- if (diverging) abs(x - 0.5) > 0.3 else x > 0.6
  ifelse(is.finite(x) & dark, "#ffffff", "#1f1f1d")
}

#' Grid of classes (rows x columns) as an annotated heatmap
#'
#' @param summary site_atlas_summary() table (class, value, q25, q75, n_studies)
#' @param layout data.table(class, row, col): row and column label of each class (factor levels give the order)
#' @param title colour bar title
#' @param diverging logical: symmetric diverging scale around 0, else sequential from the minimum
#' @param digits value digits
#' @param unit text after the value in the cell and hover
#' @param xlab,ylab axis titles
#' @param is_phone logical
#' @param min_lim smallest symmetric colour limit of a diverging scale (values inside it stay pale)
#' @return plotly object
#' @keywords internal
site_atlas_grid_plot <- function(summary, layout, title = "", diverging = TRUE, digits = 2, unit = "", xlab = "", ylab = "",
                                 is_phone = FALSE, filename = "RC_site_atlas_grid", min_lim = 0.1) {
  d <- merge(layout, summary, by = "class", sort = FALSE)
  rows <- levels(droplevels(d$row)); cols <- levels(droplevels(d$col))
  mk <- function(col, fill = NA) {
    m <- matrix(fill, length(rows), length(cols), dimnames = list(rows, cols))
    m[cbind(match(d$row, rows), match(d$col, cols))] <- d[[col]]
    m
  }
  z <- mk("value")
  if (diverging) { lim <- max(codon_atlas_limit(z), min_lim); zmin <- -lim; zmax <- lim } else {
    r <- range(z[is.finite(z)], 0); if (!all(is.finite(r)) || diff(r) == 0) r <- c(0, 1)
    zmin <- min(r[1], 0); zmax <- r[2]
  }
  fmt <- function(v) ifelse(is.finite(v), sprintf(paste0(if (diverging) "%+." else "%.", digits, "f"), v), "n/a")
  hover <- matrix(sprintf("<b>%s</b><br>%s%s<br>studies 25-75 %%: %s to %s<br>%s studies, %s libraries",
                          d$label %||% d$class, fmt(d$value), unit, fmt(d$q25), fmt(d$q75), d$n_studies, format(d$n_libs, big.mark = ",")),
                  ncol = 1)
  hm <- matrix("", length(rows), length(cols)); hm[cbind(match(d$row, rows), match(d$col, cols))] <- hover
  p <- plotly::plot_ly(x = cols, y = rows, z = z, type = "heatmap", zmin = zmin, zmax = zmax,
                       colorscale = if (diverging) codon_atlas_colorscale() else site_atlas_sequential(),
                       text = hm, hoverinfo = "text", xgap = 3, ygap = 3,
                       colorbar = list(title = list(text = title, font = list(size = 11), side = "top"), thickness = 10, len = 0.9, outlinewidth = 0))
  ann <- lapply(seq_len(nrow(d)), function(i) list(
    x = as.character(d$col[i]), y = as.character(d$row[i]), text = paste0(fmt(d$value[i]), if (is.finite(d$value[i])) unit),
    showarrow = FALSE, font = list(size = if (is_phone) 12 else 14, color = site_atlas_cell_ink(d$value[i], zmin, zmax, diverging))))
  p <- plotly::layout(p, annotations = ann,
    xaxis = list(title = xlab, side = "top", type = "category", fixedrange = TRUE, showgrid = FALSE, ticks = ""),
    yaxis = list(title = ylab, type = "category", autorange = "reversed", fixedrange = TRUE, showgrid = FALSE, ticks = ""))
  codon_atlas_finish(p, is_phone, filename, margin = list(l = 62, r = 8, t = 54, b = 10))
}

#' Dot-and-range plot of classes: median over studies, quartiles (thick) and 5-95 \% (thin), groups side by side
#'
#' @param summaries named list (group -> site_atlas_summary() table)
#' @param classes data.table(class, label, block): display order, tick label and block (classes of one block sit
#'  together, separated by a gap, e.g. the stop codon)
#' @param axis value axis title
#' @param zero numeric or NULL: reference line
#' @param is_phone logical: classes on the y axis
#' @param colors named colours of the groups (default the group palette)
#' @return plotly object
#' @keywords internal
site_atlas_dot_plot <- function(summaries, classes, axis = "", zero = 0, is_phone = FALSE, colors = NULL, digits = 2, unit = "",
                                filename = "RC_site_atlas") {
  ink <- codon_atlas_ink()
  groups <- names(summaries)
  colors <- colors %||% codon_atlas_group_colors(groups)
  classes <- data.table::copy(classes)
  block_index <- match(classes$block, unique(classes$block))
  classes[, pos := seq_len(.N) + (block_index - 1) * 0.6]
  k <- length(groups)
  dodge <- if (k > 1L) seq(-0.28, 0.28, length.out = k) else 0
  horizontal <- is_phone
  p <- plotly::plot_ly()
  fmt <- function(v) ifelse(is.finite(v), sprintf(paste0("%.", digits, "f%s"), v, unit), "n/a")
  for (j in seq_along(groups)) {
    s <- summaries[[j]]
    s <- s[match(classes$class, s$class)]
    ok <- is.finite(s$value)
    if (!any(ok)) next
    at <- (classes$pos + dodge[j])[ok]; s <- s[ok]; lab <- classes$label[ok]
    seg <- function(lo, hi, width, alpha) {
      a <- as.numeric(rbind(at, at, NA)); v <- as.numeric(rbind(lo, hi, NA))
      plotly::add_trace(p, x = if (horizontal) v else a, y = if (horizontal) a else v, type = "scatter", mode = "lines",
                        line = list(color = grDevices::adjustcolor(colors[[groups[j]]], alpha), width = width), hoverinfo = "skip",
                        showlegend = FALSE, legendgroup = groups[j])
    }
    p <- seg(s$lo, s$hi, 1.5, 0.55)
    p <- seg(s$q25, s$q75, 4, 0.9)
    hover <- sprintf("<b>%s</b>%s<br>median %s<br>studies 25-75 %%: %s to %s<br>5-95 %%: %s to %s<br>%s studies, %s libraries", lab,
                     if (k > 1L) paste0(" · ", groups[j]) else "", fmt(s$value), fmt(s$q25), fmt(s$q75), fmt(s$lo), fmt(s$hi),
                     s$n_studies, format(s$n_libs, big.mark = ","))
    p <- plotly::add_trace(p, x = if (horizontal) s$value else at, y = if (horizontal) at else s$value, type = "scatter", mode = "markers",
                           marker = list(color = colors[[groups[j]]], size = 10, line = list(color = "#ffffff", width = 2)),
                           text = hover, hoverinfo = "text", name = groups[j], legendgroup = groups[j], showlegend = k > 1L)
  }
  cat_axis <- list(title = "", tickmode = "array", tickvals = classes$pos, ticktext = classes$label, showgrid = FALSE, zeroline = FALSE,
                   range = c(min(classes$pos) - 0.7, max(classes$pos) + 0.7), tickfont = list(size = if (is_phone) 11 else 12))
  val_axis <- list(title = axis, gridcolor = ink$grid, zeroline = FALSE)
  if (horizontal) cat_axis$autorange <- "reversed"
  shapes <- if (!is.null(zero)) list(c(list(type = "line", line = list(color = ink$secondary, width = 1, dash = "dot")),
    if (horizontal) list(x0 = zero, x1 = zero, yref = "paper", y0 = 0, y1 = 1) else list(y0 = zero, y1 = zero, xref = "paper", x0 = 0, x1 = 1)))
  p <- plotly::layout(p, xaxis = if (horizontal) val_axis else cat_axis, yaxis = if (horizontal) cat_axis else val_axis, shapes = shapes,
                      legend = list(orientation = "h", y = if (horizontal) -0.13 else -0.18, x = 0, font = list(size = 11)))
  codon_atlas_finish(p, is_phone, filename, margin = if (horizontal) list(l = 70, r = 12, t = 10, b = 70) else list(l = 60, r = 12, t = 10, b = 60))
}

#' Colours of the three stop codons (categorical, fixed)
#' @keywords internal
stop_atlas_stop_colors <- function() c(UAA = "#2a78d6", UAG = "#1baf7a", UGA = "#eb6834")

#' Metaprofile around the stop codon per stop codon (study medians, CDS level = 1, log axis)
#' @param profile stop_atlas_profile() table (set, position, value, q25, q75)
#' @param colors named colours by set
#' @param is_phone logical
#' @return plotly object
#' @keywords internal
stop_atlas_profile_plot <- function(profile, colors = stop_atlas_stop_colors(), is_phone = FALSE) {
  ink <- codon_atlas_ink()
  floor <- 0.003
  p <- plotly::plot_ly()
  for (s in unique(profile$set)) {
    d <- profile[set == s]
    col <- colors[[s]] %||% "#5d5c58"
    p <- plotly::add_trace(p, x = d$position, y = pmax(d$value, floor), type = "scatter", mode = "lines", name = s,
                           line = list(color = col, width = 2),
                           text = sprintf("<b>%s</b> position %+d (frame %d)<br>%.3f x CDS level<br>studies 25-75 %%: %.3f to %.3f", s, d$position,
                                          d$position %% 3L, d$value, d$q25, d$q75), hoverinfo = "text")
  }
  band <- function(x0, x1, text) list(
    shape = list(type = "rect", x0 = x0, x1 = x1, yref = "paper", y0 = 0, y1 = 1, fillcolor = "#efeeeb", opacity = 0.7, line = list(width = 0), layer = "below"),
    ann = list(x = (x0 + x1) / 2, yref = "paper", y = 1.0, yanchor = "bottom", text = text, showarrow = FALSE, font = list(size = 10, color = ink$secondary)))
  b <- list(band(-0.5, 2.5, "stop"), band(-3.5, -0.5, "P site"))
  p <- plotly::layout(p,
    xaxis = list(title = if (is_phone) "Position from the stop's first nt" else "P-site position relative to the first nt of the stop codon (nt)", zeroline = FALSE, gridcolor = ink$grid,
                 range = if (is_phone) c(-30, 45) else c(-60, 59)),
    yaxis = list(title = "P-sites relative to the CDS flank", type = "log", gridcolor = ink$grid, zeroline = FALSE, tickmode = "array",
                 tickvals = c(0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30), ticktext = c("0.003", "0.01", "0.03", "0.1", "0.3", "1", "3", "10", "30")),
    shapes = lapply(b, `[[`, "shape"), annotations = lapply(b, `[[`, "ann"),
    legend = list(orientation = "h", y = -0.2, x = 0), hovermode = "closest")
  codon_atlas_finish(p, is_phone, "RC_stop_profile", margin = list(l = 60, r = 12, t = 24, b = 60))
}

#' Species x class heatmap of the collection-wide consensus
#'
#' @param cons data.table(organism, class, value, n_studies) of one measure
#' @param classes data.table(class, label): column order
#' @param organism organism key to mark
#' @param title colour bar title
#' @param diverging logical
#' @param min_studies organisms with fewer studies are marked with an asterisk
#' @return plotly object
#' @keywords internal
site_atlas_species_plot <- function(cons, classes, organism = NULL, title = "", diverging = TRUE, is_phone = FALSE, min_studies = 3L,
                                    digits = 2, order_by = NULL) {
  orgs <- cons[, .(n = max(n_studies, na.rm = TRUE)), by = organism]
  key <- if (!is.null(order_by) && order_by %in% cons$class) cons[class == order_by, .(organism, k = value)] else cons[, .(k = mean(value, na.rm = TRUE)), by = organism]
  orgs <- merge(orgs, key, by = "organism", all.x = TRUE)[order(-k)]
  z <- matrix(NA_real_, nrow(orgs), nrow(classes), dimnames = list(orgs$organism, classes$class))
  i <- cbind(match(cons$organism, orgs$organism), match(cons$class, classes$class)); ok <- !is.na(i[, 1]) & !is.na(i[, 2])
  z[i[ok, , drop = FALSE]] <- cons$value[ok]
  ns <- z; ns[i[ok, , drop = FALSE]] <- cons$n_studies[ok]
  lab <- paste0(codon_atlas_org_label(orgs$organism), ifelse(orgs$n < min_studies, " *", ""))
  if (!is.null(organism)) lab[orgs$organism == organism] <- paste0("<b>", lab[orgs$organism == organism], "</b>")
  if (diverging) { lim <- codon_atlas_limit(z); zmin <- -lim; zmax <- lim } else { zmin <- 0; zmax <- unname(stats::quantile(z, 0.98, na.rm = TRUE)) }
  hover <- matrix(sprintf(paste0("<b>%s</b> · %s<br>%.", digits, "f<br>%s studies"), rep(codon_atlas_org_label(orgs$organism), ncol(z)),
                          rep(classes$label, each = nrow(z)), z, ns), nrow = nrow(z))
  p <- plotly::plot_ly(x = classes$label, y = lab, z = z, type = "heatmap", zmin = zmin, zmax = zmax,
                       colorscale = if (diverging) codon_atlas_colorscale() else site_atlas_sequential(), text = hover, hoverinfo = "text",
                       xgap = 2, ygap = 2, hoverongaps = FALSE,
                       colorbar = list(title = list(text = title, font = list(size = 11)), thickness = 10, len = 0.6, y = 1, yanchor = "top", outlinewidth = 0))
  p <- plotly::layout(p, xaxis = list(title = "", side = "top", type = "category", tickangle = if (is_phone || nrow(classes) > 8L) -90 else 0, fixedrange = TRUE,
                                      tickfont = list(size = if (is_phone) 9 else 11)),
                      yaxis = list(title = "", autorange = "reversed", type = "category", fixedrange = TRUE, tickfont = list(size = if (is_phone) 9 else 11),
                                   automargin = TRUE))
  codon_atlas_finish(p, is_phone, "RC_site_atlas_species", margin = list(l = 20, r = 8, t = if (is_phone || nrow(classes) > 8L) 70 else 44, b = 10))
}
