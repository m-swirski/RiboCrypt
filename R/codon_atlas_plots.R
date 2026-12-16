# Codon atlas (app v2 phase 3): plotly figures. All values are log2 relative dwell (0 = the average
# sense codon of the same library). One diverging scale everywhere: blue = shorter dwell, grey = average,
# orange-red = longer dwell. Phones get SVG traces, fixed axes (the page scrolls) and vertical layouts.

#' Diverging colour scale (two hues, neutral midpoint), as a plotly colorscale
#' @keywords internal
codon_atlas_colorscale <- function() {
  cols <- c("#0d366b", "#1c5cab", "#5598e7", "#b7d3f6", "#efeeeb", "#f6c3ae", "#eb6834", "#b8431a", "#7a2a0e")
  Map(function(p, c) list(p, c), seq(0, 1, length.out = length(cols)), cols) |> unname()
}

#' Colours for values on the diverging scale
#' @param v numeric
#' @param lim numeric(1), symmetric limit
#' @keywords internal
codon_atlas_value_colors <- function(v, lim) {
  cs <- codon_atlas_colorscale()
  ramp <- grDevices::colorRamp(vapply(cs, `[[`, character(1), 2), space = "rgb")
  x <- pmin(pmax((v + lim) / (2 * lim), 0), 1)
  out <- rep("#c9c8c3", length(v))
  ok <- is.finite(x)
  out[ok] <- grDevices::rgb(ramp(x[ok]), maxColorValue = 255)
  out
}

#' Categorical colours of groups (fixed order, at most eight; further groups are grey)
#' @param colours named colours of the selection groups (rc_subset_group_colours()) or NULL: groups
#' with a colour there use it
#' @keywords internal
codon_atlas_group_colors <- function(groups, colours = NULL) {
  pal <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")
  rc_group_colours_for(groups, colours, function(g) {
    out <- rep("#8a8983", length(g))
    i <- seq_len(min(length(g), length(pal)))
    out[i] <- pal[i]
    stats::setNames(out, g)
  })
}

#' Symmetric colour limit: the 98th percentile of |value|, at least 0.1, rounded up to 0.05
#' @keywords internal
codon_atlas_limit <- function(v) {
  v <- abs(v[is.finite(v)])
  if (!length(v)) return(0.5)
  ceiling(max(stats::quantile(v, 0.98), 0.1) / 0.05) * 0.05
}

codon_atlas_ink <- function() list(primary = "#1f1f1d", secondary = "#5d5c58", grid = "#e7e6e2", surface = "#ffffff")

#' Shared layout and config
#' @param p plotly object
#' @param is_phone logical: fixed axes and no drag so the page scrolls
#' @param filename download name
#' @keywords internal
codon_atlas_finish <- function(p, is_phone = FALSE, filename = "RC_codon_atlas", margin = NULL) {
  ink <- codon_atlas_ink()
  # plotly default font family and transparent backgrounds (layout contract of the app shell)
  p <- plotly::layout(p, font = list(size = if (is_phone) 11 else 13, color = ink$primary),
                      paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
                      hoverlabel = list(bgcolor = "#1f1f1d", bordercolor = "#1f1f1d", font = list(color = "#ffffff", size = 12)),
                      dragmode = if (is_phone) FALSE else "zoom",
                      margin = margin %||% list(l = 56, r = 16, t = 36, b = 48))
  p <- plotly::config(p, displaylogo = FALSE, displayModeBar = if (is_phone) FALSE else "hover",
                      modeBarButtonsToRemove = c("select2d", "lasso2d", "autoScale2d", "hoverCompareCartesian",
                                                 "hoverClosestCartesian", "toggleSpikelines"),
                      toImageButtonOptions = list(format = "svg", filename = filename))
  if (is_phone) {
    p <- plotly::plotly_build(p)
    for (a in grep("^[xy]axis", names(p$x$layout), value = TRUE)) p$x$layout[[a]]$fixedrange <- TRUE
  }
  p
}

codon_atlas_fmt <- function(v, digits = 2) ifelse(is.finite(v), sprintf(paste0("%+.", digits, "f"), v), "n/a")

#' Genetic-code grid: 16 rows (first base x third base) by 4 columns (second base), one panel per site
#'
#' @param summaries named list (site -> codon_atlas_summary()); one or three sites
#' @param code genetic code table (with stops)
#' @param is_phone logical: panels stacked
#' @param value_label colour bar title
#' @param lim symmetric colour limit or NULL (from the data)
#' @return plotly object
#' @keywords internal
codon_atlas_grid_plot <- function(summaries, code = codon_atlas_code(), is_phone = FALSE,
                                  value_label = "log2 relative dwell", lim = NULL, column = "value") {
  ink <- codon_atlas_ink()
  bases <- c("T", "C", "A", "G"); rna <- c("U", "C", "A", "G")
  sites <- names(summaries)
  lim <- lim %||% codon_atlas_limit(unlist(lapply(summaries, `[[`, column)))
  n <- length(sites)
  stacked <- is_phone || n == 1L
  row_of <- (match(code$first, bases) - 1L) * 4L + match(code$third, bases)
  col_of <- match(code$second, bases)
  panels <- lapply(seq_along(sites), function(k) {
    s <- summaries[[k]]
    v <- s[[column]][match(code$codon, s$codon)]
    z <- matrix(NA_real_, 16, 4); z[cbind(row_of, col_of)] <- v
    zs <- matrix(NA_real_, 16, 4); zs[cbind(row_of, col_of)] <- ifelse(code$stop, 0, NA_real_)
    txt <- matrix("", 16, 4)
    txt[cbind(row_of, col_of)] <- ifelse(code$stop, paste0(code$label, " <i>stop</i>"),
                                         paste0("<b>", code$label, "</b> ", code$aa, if (n == 1L && !is_phone) "  " else "<br>", codon_atlas_fmt(v)))
    hov <- matrix("", 16, 4)
    extra <- if (all(c("q25", "q75", "n_studies") %in% names(s))) {
      i <- match(code$codon, s$codon)
      sprintf("<br>middle half of studies %s to %s<br>%d studies, %d libraries", codon_atlas_fmt(s$q25[i]),
              codon_atlas_fmt(s$q75[i]), s$n_studies[i], s$n_libs[i])
    } else if ("fdr" %in% names(s)) {
      i <- match(code$codon, s$codon)
      ifelse(is.na(s$lo[i]), "", sprintf("<br>95%% interval %s to %s<br>FDR %s", codon_atlas_fmt(s$lo[i]),
                                         codon_atlas_fmt(s$hi[i]), formatC(s$fdr[i], format = "g", digits = 2)))
    } else ""
    hov[cbind(row_of, col_of)] <- ifelse(code$stop, paste0(code$label, ": stop codon (not in the model)"),
      paste0("<b>", code$label, "</b> ", code$aa, " in the ", sites[k], " site<br>", value_label, " ", codon_atlas_fmt(v, 3), extra))
    ax <- if (k == 1L) "" else as.character(k)
    list(
      list(type = "heatmap", z = zs, x = rna, y = seq_len(16), xaxis = paste0("x", ax), yaxis = paste0("y", ax),
           colorscale = list(list(0, "#f1f0ed"), list(1, "#f1f0ed")), showscale = FALSE, hoverinfo = "skip",
           xgap = 3, ygap = 3),
      list(type = "heatmap", z = z, x = rna, y = seq_len(16), xaxis = paste0("x", ax), yaxis = paste0("y", ax),
           text = txt, texttemplate = "%{text}", textfont = list(size = if (is_phone) 10 else if (n == 1L) 13 else 11),
           hovertext = hov, hoverinfo = "text", zmin = -lim, zmax = lim, colorscale = codon_atlas_colorscale(),
           xgap = 3, ygap = 3, showscale = k == 1L,
           colorbar = list(title = list(text = value_label, side = "right", font = list(size = 12)), thickness = 10,
                           len = if (stacked) 0.3 else 0.6, y = if (stacked) 1 else 0.5, yanchor = if (stacked) "top" else "middle",
                           outlinewidth = 0, tickfont = list(size = 11, color = ink$secondary))))
  })
  p <- suppressMessages(suppressWarnings(plotly::plotly_build(plotly::plot_ly())))  # traces are set below
  p$x$data <- unlist(panels, recursive = FALSE)
  gap <- 0.06
  layout <- list()
  ann <- list()
  for (k in seq_along(sites)) {
    ax <- if (k == 1L) "" else as.character(k)
    dom_x <- if (stacked) c(0.05, 1) else { w <- (1 - 0.04 - gap * (n - 1)) / n; x0 <- 0.04 + (k - 1) * (w + gap); c(x0, x0 + w) }
    dom_y <- if (stacked && n > 1L) { h <- (1 - 0.05 * (n - 1)) / n; y1 <- 1 - (k - 1) * (h + 0.05); c(y1 - h, y1) } else c(0, 1)
    layout[[paste0("xaxis", ax)]] <- list(domain = dom_x, anchor = paste0("y", ax), side = "top", type = "category",
                                          tickfont = list(size = 12, color = ink$secondary), showgrid = FALSE, zeroline = FALSE,
                                          ticks = "", fixedrange = TRUE, title = list(text = ""))
    layout[[paste0("yaxis", ax)]] <- list(domain = dom_y, anchor = paste0("x", ax), autorange = "reversed", tickmode = "array",
                                          tickvals = seq_len(16), ticktext = rep(rna, 4), side = "right",
                                          tickfont = list(size = 10, color = "#9a9993"), showgrid = FALSE, zeroline = FALSE,
                                          ticks = "", fixedrange = TRUE)
    for (b in 1:4) ann[[length(ann) + 1L]] <- list(
      text = paste0("<b>", rna[b], "</b>"), x = dom_x[1] - 0.012, xref = "paper", xanchor = "right",
      y = (b - 1) * 4 + 2.5, yref = paste0("y", ax), showarrow = FALSE, font = list(size = 14, color = ink$secondary))
    ann[[length(ann) + 1L]] <- list(
      text = paste0("<b>", sites[k], " site</b>"), x = mean(dom_x), xref = "paper", xanchor = "center",
      y = dom_y[2], yref = "paper", yanchor = "bottom", yshift = 22, showarrow = FALSE,
      font = list(size = 14, color = ink$primary))
  }
  p$x$layout <- utils::modifyList(p$x$layout, layout)
  p$x$layout$annotations <- ann
  codon_atlas_finish(p, is_phone, "RC_codon_atlas_code", margin = list(l = 34, r = 20, t = 64, b = 12))
}

#' Axis helpers: codons ordered by amino acid with group separators
#' @return list(order = code table, pos = positions, aa = data.table(aa, mid, from, to))
#' @keywords internal
codon_atlas_axis <- function(code = codon_atlas_code()) {
  x <- codon_atlas_column_order(code)
  x[, pos := seq_len(.N)]
  aa <- x[, .(mid = mean(pos), from = min(pos) - 0.5, to = max(pos) + 0.5), by = aa]
  list(order = x, aa = aa)
}

#' Amino acid bands and labels for a codon axis
#' @keywords internal
codon_atlas_axis_decor <- function(ax, horizontal = FALSE) {
  ink <- codon_atlas_ink()
  shapes <- lapply(which(seq_len(nrow(ax$aa)) %% 2L == 0L), function(i) {
    a <- ax$aa[i]
    if (horizontal) list(type = "rect", y0 = a$from, y1 = a$to, x0 = 0, x1 = 1, xref = "paper", yref = "y",
                         fillcolor = "#f6f5f2", line = list(width = 0), layer = "below")
    else list(type = "rect", x0 = a$from, x1 = a$to, y0 = 0, y1 = 1, yref = "paper", xref = "x",
              fillcolor = "#f6f5f2", line = list(width = 0), layer = "below")
  })
  ann <- lapply(seq_len(nrow(ax$aa)), function(i) {
    a <- ax$aa[i]
    if (horizontal) list(text = a$aa, y = a$mid, yref = "y", x = 1, xref = "paper", xanchor = "left", xshift = 4,
                         showarrow = FALSE, font = list(size = 11, color = ink$secondary))
    else list(text = a$aa, x = a$mid, xref = "x", y = 1, yref = "paper", yanchor = "bottom", showarrow = FALSE,
              font = list(size = 11, color = ink$secondary))
  })
  list(shapes = shapes, annotations = ann)
}

#' Codon axis definition (category positions as numbers so groups can be dodged)
#' @keywords internal
codon_atlas_codon_axis <- function(ax, horizontal = FALSE, is_phone = FALSE) {
  a <- list(tickmode = "array", tickvals = ax$order$pos, ticktext = ax$order$label, showgrid = FALSE, zeroline = FALSE,
            range = c(0.3, nrow(ax$order) + 0.7), tickfont = list(size = if (is_phone) 10 else 10.5, family = "ui-monospace, Menlo, Consolas, monospace"),
            title = list(text = ""), fixedrange = TRUE)
  if (horizontal) a$range <- rev(a$range) else a$tickangle <- -90
  a
}

codon_atlas_value_axis <- function(title, range = NULL) {
  ink <- codon_atlas_ink()
  list(title = list(text = title, font = list(size = 12, color = ink$secondary)), zeroline = TRUE, zerolinecolor = "#8a8983",
       zerolinewidth = 1, gridcolor = ink$grid, range = range, tickfont = list(color = ink$secondary))
}

#' Synonymous codons: per codon the study-balanced median with the spread over studies, by amino acid
#'
#' Thin line = 5 to 95 \% of studies, thick line = middle half, dot = median. Several groups are dodged.
#' @param summaries named list (group -> codon_atlas_summary()) for one site
#' @param site site name (title)
#' @param is_phone logical: horizontal layout
#' @return plotly object
#' @keywords internal
codon_atlas_synonymous_plot <- function(summaries, site = "A", code = codon_atlas_code(), is_phone = FALSE, colours = NULL) {
  ax <- codon_atlas_axis(code)
  groups <- names(summaries)
  cols <- if (length(groups) == 1L) stats::setNames("#1f1f1d", groups) else codon_atlas_group_colors(groups, colours)
  n <- length(groups)
  off <- if (n == 1L) 0 else seq(-0.3, 0.3, length.out = n)
  p <- plotly::plot_ly()
  seg <- function(pos, a, b) list(pos = as.numeric(rbind(pos, pos, NA)), val = as.numeric(rbind(a, b, NA)))
  for (k in seq_along(groups)) {
    s <- summaries[[k]]
    s <- s[match(ax$order$codon, codon)]
    pos <- ax$order$pos + off[k]
    w <- seg(pos, s$lo, s$hi); b <- seg(pos, s$q25, s$q75)
    xy <- function(pos, val) if (is_phone) list(x = val, y = pos) else list(x = pos, y = val)
    a <- xy(w$pos, w$val)
    p <- plotly::add_trace(p, x = a$x, y = a$y, type = "scatter", mode = "lines", line = list(color = cols[[k]], width = 1),
                           opacity = 0.45, hoverinfo = "skip", showlegend = FALSE, legendgroup = groups[k])
    a <- xy(b$pos, b$val)
    p <- plotly::add_trace(p, x = a$x, y = a$y, type = "scatter", mode = "lines", line = list(color = cols[[k]], width = if (n > 2L) 3 else 4),
                           opacity = 0.55, hoverinfo = "skip", showlegend = FALSE, legendgroup = groups[k])
    a <- xy(pos, s$value)
    hov <- sprintf("<b>%s</b> %s%s<br>median %s<br>middle half of studies %s to %s<br>%d studies, %d libraries", s$label, s$aa,
                   if (n > 1L) paste0(" · ", groups[k]) else "", codon_atlas_fmt(s$value, 3), codon_atlas_fmt(s$q25),
                   codon_atlas_fmt(s$q75), s$n_studies, s$n_libs)
    p <- plotly::add_trace(p, x = a$x, y = a$y, type = "scatter", mode = "markers", name = groups[k], legendgroup = groups[k],
                           marker = list(color = cols[[k]], size = if (n > 2L) 7 else 9, line = list(color = "#ffffff", width = 1.5)),
                           text = hov, hoverinfo = "text", showlegend = n > 1L)
  }
  dec <- codon_atlas_axis_decor(ax, horizontal = is_phone)
  title <- paste0("log2 relative dwell, ", site, " site")
  if (is_phone) {
    p <- plotly::layout(p, yaxis = codon_atlas_codon_axis(ax, TRUE, TRUE), xaxis = c(codon_atlas_value_axis(title), list(side = "top", fixedrange = TRUE)),
                        shapes = dec$shapes, annotations = dec$annotations,
                        legend = list(orientation = "h", y = 1.035, yanchor = "bottom", x = 0))
    return(codon_atlas_finish(p, TRUE, "RC_codon_atlas_synonymous", margin = list(l = 44, r = 40, t = 84, b = 16)))
  }
  p <- plotly::layout(p, xaxis = codon_atlas_codon_axis(ax), yaxis = codon_atlas_value_axis(title), shapes = dec$shapes,
                      annotations = dec$annotations, legend = list(orientation = "h", y = -0.16, x = 0))
  codon_atlas_finish(p, FALSE, "RC_codon_atlas_synonymous", margin = list(l = 60, r = 16, t = 34, b = 56))
}

#' Group comparison: difference per codon with its interval, sorted, flagged codons in colour
#'
#' @param res codon_atlas_compare() result
#' @param site site to draw
#' @param ref,cmp group names (axis title)
#' @param is_phone logical: horizontal layout
#' @return plotly object
#' @keywords internal
codon_atlas_compare_plot <- function(res, site = "A", ref = "reference", cmp = "comparison", is_phone = FALSE) {
  keep <- as.character(res$site) == site
  d <- res[keep]
  d <- d[order(-difference)]
  d[, pos := seq_len(.N)]
  has_ci <- any(is.finite(d$se))
  col <- ifelse(d$flag, ifelse(d$difference > 0, "#b8431a", "#1c5cab"), "#8a8983")
  hov <- sprintf("<b>%s</b> %s, %s site<br>difference %s%s", d$label, d$aa, site, codon_atlas_fmt(d$difference, 3),
                 if (has_ci) sprintf("<br>95%% interval %s to %s<br>FDR %s", codon_atlas_fmt(d$lo), codon_atlas_fmt(d$hi),
                                     formatC(d$fdr, format = "g", digits = 2)) else "<br>no interval (too few independent studies)")
  title <- paste0("log2 dwell difference (", cmp, " minus ", ref, "), ", site, " site")
  p <- plotly::plot_ly()
  val_axis <- codon_atlas_value_axis(title)
  cod_axis <- list(tickmode = "array", tickvals = d$pos, ticktext = paste0(d$label, " ", d$aa), showgrid = FALSE, zeroline = FALSE,
                   tickfont = list(size = 10, family = "ui-monospace, Menlo, Consolas, monospace"), title = list(text = ""),
                   fixedrange = TRUE)
  if (has_ci) {
    lines <- list(pos = as.numeric(rbind(d$pos, d$pos, NA)), val = as.numeric(rbind(d$lo, d$hi, NA)))
    for (f in c(FALSE, TRUE)) {
      i <- rep(d$flag == f, each = 3)
      if (!any(i)) next
      xx <- lines$pos[i]; yy <- lines$val[i]
      p <- plotly::add_trace(p, x = if (is_phone) yy else xx, y = if (is_phone) xx else yy, type = "scatter", mode = "lines",
                             line = list(color = if (f) "#5d5c58" else "#c9c8c3", width = 1.5), hoverinfo = "skip", showlegend = FALSE)
    }
  }
  p <- plotly::add_trace(p, x = if (is_phone) d$difference else d$pos, y = if (is_phone) d$pos else d$difference, type = "scatter",
                         mode = "markers", marker = list(color = col, size = 8, line = list(color = "#ffffff", width = 1.5)),
                         text = hov, hoverinfo = "text", showlegend = FALSE)
  if (is_phone) {
    cod_axis$range <- c(nrow(d) + 0.7, 0.3)
    p <- plotly::layout(p, yaxis = cod_axis, xaxis = c(val_axis, list(side = "top", fixedrange = TRUE)))
    return(codon_atlas_finish(p, TRUE, "RC_codon_atlas_compare", margin = list(l = 66, r = 12, t = 56, b = 12)))
  }
  cod_axis$tickangle <- -90; cod_axis$range <- c(0.3, nrow(d) + 0.7)
  p <- plotly::layout(p, xaxis = cod_axis, yaxis = val_axis)
  codon_atlas_finish(p, FALSE, "RC_codon_atlas_compare", margin = list(l = 60, r = 16, t = 16, b = 74))
}

#' Two organisms codon by codon (consensus values)
#'
#' @param cons consensus table
#' @param org_x,org_y organism keys
#' @param site site name
#' @param code genetic code of org_x (hover labels)
#' @param n_label number of codons labelled directly (largest distance from the diagonal)
#' @return plotly object
#' @keywords internal
codon_atlas_species_scatter <- function(cons, org_x, org_y, site = "A", code = codon_atlas_code(), is_phone = FALSE,
                                        n_label = 8L) {
  o <- codon_atlas_sites()[[site]]
  keep <- cons$window == "EPA" & cons$offset == o
  x <- cons[keep]
  a <- x[x$organism == org_x]; b <- x[x$organism == org_y]
  d <- merge(a[, .(codon, x = beta / log(2))], b[, .(codon, y = beta / log(2))], by = "codon")
  d <- merge(d, code[, .(codon, label, aa)], by = "codon")
  r <- stats::cor(d$x, d$y); rho <- stats::cor(d$x, d$y, method = "spearman")
  lim <- max(abs(c(d$x, d$y)), na.rm = TRUE) * 1.12
  far <- order(-abs(d$y - d$x))[seq_len(min(n_label, nrow(d)))]
  ink <- codon_atlas_ink()
  p <- plotly::plot_ly()
  p <- plotly::add_trace(p, x = c(-lim, lim), y = c(-lim, lim), type = "scatter", mode = "lines",
                         line = list(color = "#c9c8c3", width = 1, dash = "dot"), hoverinfo = "skip", showlegend = FALSE)
  p <- plotly::add_trace(p, x = d$x, y = d$y, type = "scatter", mode = "markers",
                         marker = list(color = "#2a78d6", size = 9, opacity = 0.9, line = list(color = "#ffffff", width = 1.5)),
                         text = sprintf("<b>%s</b> %s<br>%s %s<br>%s %s", d$label, d$aa, codon_atlas_org_label(org_x),
                                        codon_atlas_fmt(d$x, 3), codon_atlas_org_label(org_y), codon_atlas_fmt(d$y, 3)),
                         hoverinfo = "text", showlegend = FALSE)
  p <- plotly::add_trace(p, x = d$x[far], y = d$y[far], type = "scatter", mode = "text", text = d$label[far],
                         textposition = "top center", textfont = list(size = 11, color = ink$secondary), hoverinfo = "skip",
                         showlegend = FALSE)
  axis <- function(org) c(codon_atlas_value_axis(paste0(codon_atlas_org_label(org), ", log2 relative dwell"), c(-lim, lim)),
                          list(fixedrange = is_phone))
  ya <- axis(org_y); ya$scaleanchor <- "x"
  p <- plotly::layout(p, xaxis = axis(org_x), yaxis = ya,
                      annotations = list(list(text = sprintf(if (is_phone) "Pearson r = %.2f · Spearman %.2f · %s site" else "Pearson r = %.2f · Spearman = %.2f · 61 codons, %s site", r, rho, site),
                                              x = 0, xref = "paper", y = 1, yref = "paper", yanchor = "bottom", xanchor = "left",
                                              showarrow = FALSE, font = list(size = 12, color = ink$secondary))))
  codon_atlas_finish(p, is_phone, "RC_codon_atlas_species", margin = list(l = 60, r = 16, t = 34, b = 52))
}

#' Agreement of every organism with the reference organism (Pearson r over 61 codons), sorted
#'
#' Organisms with fewer than three studies are drawn hollow.
#' @param cor_table codon_atlas_species_cor()
#' @param selected organism key highlighted
#' @param source plotly event source (click selects the organism)
#' @return plotly object
#' @keywords internal
codon_atlas_species_rank_plot <- function(cor_table, selected = NULL, is_phone = FALSE, source = "codon_atlas_species") {
  d <- cor_table[order(r)]
  d[, pos := seq_len(.N)]
  ink <- codon_atlas_ink()
  col <- ifelse(d$organism %in% selected, "#eb6834", "#2a78d6")
  p <- plotly::plot_ly(source = source)
  p <- plotly::add_trace(p, x = as.numeric(rbind(0, d$r, NA)), y = as.numeric(rbind(d$pos, d$pos, NA)), type = "scatter",
                         mode = "lines", line = list(color = "#dddcd7", width = 1.5), hoverinfo = "skip", showlegend = FALSE)
  p <- plotly::add_trace(p, x = d$r, y = d$pos, type = "scatter", mode = "markers", customdata = d$organism,
                         marker = list(color = ifelse(d$few, "#ffffff", col), size = 10, line = list(color = col, width = 2)),
                         text = sprintf("<b>%s</b><br>Pearson r %.2f, Spearman %.2f<br>%d studies, %d libraries%s", d$label, d$r, d$rho,
                                        d$n_studies, d$n_libs, ifelse(d$few, "<br>fewer than 3 studies: uncertain", "")),
                         hoverinfo = "text", showlegend = FALSE)
  p <- plotly::layout(p, yaxis = list(tickmode = "array", tickvals = d$pos, ticktext = d$label, showgrid = FALSE, zeroline = FALSE,
                                      tickfont = list(size = 11), title = list(text = ""), fixedrange = TRUE,
                                      range = c(0.3, nrow(d) + 0.7)),
                      xaxis = c(codon_atlas_value_axis(if (is_phone) "Pearson r (61 codons)" else "Pearson r with this organism (61 codons)", c(min(-0.05, min(d$r) - 0.05), 1)),
                                list(fixedrange = TRUE)))
  p <- codon_atlas_finish(p, is_phone, "RC_codon_atlas_species_rank", margin = list(l = if (is_phone) 150 else 170, r = 12, t = 12, b = 48))
  plotly::event_register(p, "plotly_click")
}

#' Position profile: codons (rows, by amino acid) by position relative to the A site (columns)
#'
#' @param z matrix [codon x offset], log2
#' @return plotly object
#' @keywords internal
codon_atlas_position_plot <- function(z, code = codon_atlas_code(), is_phone = FALSE) {
  ax <- codon_atlas_axis(code)
  z <- z[ax$order$codon, , drop = FALSE]
  offs <- as.integer(colnames(z))
  site_name <- c(`-2` = "E", `-1` = "P", `0` = "A")
  xl <- ifelse(as.character(offs) %in% names(site_name), paste0("<b>", site_name[as.character(offs)], "</b>"),
               ifelse(offs > 0, paste0("+", offs), as.character(offs)))
  lim <- codon_atlas_limit(z)
  hov <- matrix(sprintf("<b>%s</b> %s at %s<br>log2 relative dwell %s", rep(ax$order$label, ncol(z)), rep(ax$order$aa, ncol(z)),
                        rep(ifelse(as.character(offs) %in% names(site_name), paste0("the ", site_name[as.character(offs)], " site"),
                                   paste0("codon ", ifelse(offs > 0, "+", ""), offs, " from the A site")), each = nrow(z)),
                        codon_atlas_fmt(z, 3)), nrow = nrow(z))
  spread <- matrixStats::colSds(z)
  ink <- codon_atlas_ink()
  p <- plotly::plot_ly()
  p <- plotly::add_trace(p, x = seq_along(offs), y = spread, type = "bar", marker = list(color = "#8a8983"),
                         text = sprintf("%s: SD over codons %.3f", gsub("</?b>", "", xl), spread), hoverinfo = "text",
                         textposition = "none", xaxis = "x", yaxis = "y2", showlegend = FALSE)
  p <- plotly::add_trace(p, x = seq_along(offs), y = ax$order$pos, z = z, type = "heatmap", text = hov, hoverinfo = "text",
                         zmin = -lim, zmax = lim, colorscale = codon_atlas_colorscale(), xgap = 1, ygap = 1,
                         colorbar = list(title = list(text = "log2 relative dwell", side = "right", font = list(size = 12)),
                                         thickness = 10, len = 0.5, outlinewidth = 0))
  dec <- codon_atlas_axis_decor(ax, horizontal = TRUE)
  p <- plotly::layout(p,
    xaxis = list(tickmode = "array", tickvals = seq_along(offs), ticktext = xl, side = "bottom", showgrid = FALSE, zeroline = FALSE,
                 title = list(text = "codon position relative to the A site (5' to 3')", font = list(size = 12, color = ink$secondary)),
                 fixedrange = TRUE),
    yaxis = list(domain = c(0, 0.86), tickmode = "array", tickvals = ax$order$pos, ticktext = ax$order$label, autorange = "reversed",
                 showgrid = FALSE, zeroline = FALSE, tickfont = list(size = 9.5, family = "ui-monospace, Menlo, Consolas, monospace"),
                 fixedrange = TRUE),
    yaxis2 = list(domain = c(0.9, 1), anchor = "x", title = list(text = "SD", font = list(size = 11, color = ink$secondary)),
                  gridcolor = ink$grid, zeroline = FALSE, tickfont = list(size = 10, color = ink$secondary), nticks = 3, fixedrange = TRUE),
    annotations = lapply(dec$annotations, function(a) { a$x <- 0; a$xanchor <- "right"; a$xshift <- -36; a }),
    bargap = 0.35)
  codon_atlas_finish(p, is_phone, "RC_codon_atlas_positions", margin = list(l = 78, r = 12, t = 16, b = 52))
}

#' One library against the collection: grey = middle 90 \% and middle half of the reference libraries,
#' blue = this library with +- 1.96 SE (gene-clustered)
#' @param lib codon_atlas_library() result
#' @param run Run id (hover)
#' @return plotly object
#' @keywords internal
codon_atlas_library_plot <- function(lib, run = "", site = "A", code = codon_atlas_code(), is_phone = FALSE) {
  ax <- codon_atlas_axis(code)
  s <- lib[match(ax$order$codon, codon)]
  pos <- ax$order$pos
  seg <- function(a, b) list(pos = as.numeric(rbind(pos, pos, NA)), val = as.numeric(rbind(a, b, NA)))
  xy <- function(pos, val) if (is_phone) list(x = val, y = pos) else list(x = pos, y = val)
  p <- plotly::plot_ly()
  a <- seg(s$q05, s$q95); b <- xy(a$pos, a$val)
  p <- plotly::add_trace(p, x = b$x, y = b$y, type = "scatter", mode = "lines", line = list(color = "#dddcd7", width = if (is_phone) 5 else 7),
                         hoverinfo = "skip", name = "collection, middle 90 %", showlegend = TRUE)
  a <- seg(s$q25, s$q75); b <- xy(a$pos, a$val)
  p <- plotly::add_trace(p, x = b$x, y = b$y, type = "scatter", mode = "lines", line = list(color = "#b3b2ac", width = if (is_phone) 5 else 7),
                         hoverinfo = "skip", name = "collection, middle half", showlegend = TRUE)
  a <- seg(s$lo, s$hi); b <- xy(a$pos, a$val)
  p <- plotly::add_trace(p, x = b$x, y = b$y, type = "scatter", mode = "lines", line = list(color = "#1c5cab", width = 1.5),
                         hoverinfo = "skip", showlegend = FALSE)
  b <- xy(pos, s$value)
  p <- plotly::add_trace(p, x = b$x, y = b$y, type = "scatter", mode = "markers", name = if (nzchar(run)) run else "this library",
                         marker = list(color = "#2a78d6", size = 8, line = list(color = "#ffffff", width = 1.5)),
                         text = sprintf("<b>%s</b> %s<br>%s %s (95%% interval %s to %s)<br>collection median %s", s$label, s$aa, run,
                                        codon_atlas_fmt(s$value, 3), codon_atlas_fmt(s$lo), codon_atlas_fmt(s$hi), codon_atlas_fmt(s$median)),
                         hoverinfo = "text", showlegend = TRUE)
  dec <- codon_atlas_axis_decor(ax, horizontal = is_phone)
  title <- paste0("log2 relative dwell, ", site, " site")
  if (is_phone) {
    p <- plotly::layout(p, yaxis = codon_atlas_codon_axis(ax, TRUE, TRUE), xaxis = c(codon_atlas_value_axis(title), list(side = "top", fixedrange = TRUE)),
                        shapes = dec$shapes, annotations = dec$annotations, legend = list(orientation = "h", y = 1.04, yanchor = "bottom", x = 0))
    return(codon_atlas_finish(p, TRUE, "RC_codon_atlas_library", margin = list(l = 44, r = 40, t = 80, b = 16)))
  }
  p <- plotly::layout(p, xaxis = codon_atlas_codon_axis(ax), yaxis = codon_atlas_value_axis(title), shapes = dec$shapes,
                      annotations = dec$annotations, legend = list(orientation = "h", y = -0.16, x = 0))
  codon_atlas_finish(p, FALSE, "RC_codon_atlas_library", margin = list(l = 60, r = 16, t = 34, b = 56))
}

#' Libraries (or studies) by codons heatmap with a group strip
#' @param hm codon_atlas_heatmap_matrix() result
#' @return plotly object
#' @keywords internal
codon_atlas_heatmap_plot <- function(hm, is_phone = FALSE, colours = NULL) {
  z <- hm$z; rows <- hm$rows; code <- hm$code
  lim <- codon_atlas_limit(z)
  groups <- levels(droplevels(rows$group))
  gcol <- codon_atlas_group_colors(groups, colours)
  ylab <- if (hm$unit == "study") paste0(rows$id, " (", rows$n, ")") else rows$id
  hov <- matrix(sprintf("<b>%s</b> %s<br>%s · %s<br>log2 relative dwell %s", rep(code$label, each = nrow(z)), rep(code$aa, each = nrow(z)),
                        rep(ylab, ncol(z)), rep(as.character(rows$group), ncol(z)), codon_atlas_fmt(z, 3)), nrow = nrow(z))
  p <- plotly::plot_ly()
  p <- plotly::add_trace(p, x = seq_len(ncol(z)), y = seq_len(nrow(z)), z = z, type = "heatmap", text = hov, hoverinfo = "text",
                         zmin = -lim, zmax = lim, colorscale = codon_atlas_colorscale(),
                         colorbar = list(title = list(text = "log2 relative dwell", side = "right", font = list(size = 12)), thickness = 10,
                                         len = 0.5, outlinewidth = 0))
  shapes <- list(); ann <- list()
  runs <- rle(as.character(rows$group)); end <- cumsum(runs$lengths); start <- end - runs$lengths + 1L
  for (i in seq_along(runs$values)) {
    if (length(groups) > 1L) shapes[[length(shapes) + 1L]] <- list(type = "rect", xref = "paper", x0 = -0.012, x1 = -0.004, yref = "y", y0 = start[i] - 0.5,
                                          y1 = end[i] + 0.5, fillcolor = gcol[[runs$values[i]]], line = list(width = 0))
    if (length(groups) > 1L) ann[[length(ann) + 1L]] <- list(
      text = sprintf("%s (%d)", runs$values[i], runs$lengths[i]), xref = "paper", x = -0.018, xanchor = "right", yref = "y",
      y = (start[i] + end[i]) / 2, showarrow = FALSE, font = list(size = 11, color = codon_atlas_ink()$secondary))
  }
  aa <- code[, .(pos = seq_len(.N), aa)][, .(mid = mean(pos)), by = aa]
  for (i in seq_len(nrow(aa))) ann[[length(ann) + 1L]] <- list(text = aa$aa[i], x = aa$mid[i], xref = "x", y = 1, yref = "paper",
                                                                yanchor = "bottom", showarrow = FALSE,
                                                                font = list(size = if (is_phone) 8 else 11, color = codon_atlas_ink()$secondary))
  show_rows <- nrow(z) <= 50L && length(groups) == 1L
  p <- plotly::layout(p,
    xaxis = list(tickmode = "array", tickvals = seq_len(ncol(z)), ticktext = code$label, tickangle = -90, showgrid = FALSE,
                 zeroline = FALSE, tickfont = list(size = if (is_phone) 7 else 10, family = "ui-monospace, Menlo, Consolas, monospace"),
                 fixedrange = TRUE),
    yaxis = list(autorange = "reversed", showgrid = FALSE, zeroline = FALSE, showticklabels = show_rows, tickmode = "array",
                 tickvals = seq_len(nrow(z)), ticktext = ylab, tickfont = list(size = 9), fixedrange = is_phone, ticks = ""),
    shapes = shapes, annotations = ann)
  left <- if (show_rows) 110 else if (length(groups) > 1L) min(40 + 7 * max(nchar(groups)), 190) else 24
  codon_atlas_finish(p, is_phone, "RC_codon_atlas_heatmap", margin = list(l = left, r = 12, t = 30, b = 52))
}
