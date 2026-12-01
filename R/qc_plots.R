# Plot builders of the QC section (app v2). Every library panel overlays its study (red) and its
# collection (grey) as median + 10-90 % band, so a library is read against its peers. Frame colours
# follow the browser (frame_color_themes("R")); grades use qc_grade_colours().

#' Colours of the QC plots
#' @keywords internal
qc_colours <- function() {
  c(library = "#2C7FB8", study = "#E7298A", collection = "#7F7F7F", raw = "#BDBDBD")
}

#' Metrics offered in the collection / study views (names = labels, values = columns)
#' @keywords internal
qc_metric_labels <- function() {
  c(`Frame-0 share (top length)` = "frame0_top", `Frame-0 share (all lengths)` = "frame0_all",
    `Unique CDS P-sites` = "psites_unique", `CDS P-sites (all mappers)` = "psites_all",
    `Top read length (nt)` = "top_length", `TIS peak` = "tis_peak_strength", `TTS peak` = "tts_peak_strength",
    `Mapped (% of input)` = "total mapped reads %", `Unique (% of input)` = "Uniquely mapped reads %",
    `Multi-mapped (% of input)` = "% of reads multimapped", `rRNA (% of reads)` = "rRNA_Pct",
    `Protein coding (% of reads)` = "ProteinCoding_Pct", `CDS (% of mRNA reads)` = "CDS_Pct_mRNA",
    `Soft clipped (% of reads)` = "Soft_Clipped_Reads_Pct", `Input reads` = "# of input reads",
    Year = "YEAR")
}

#' Metrics of a QC table that are present and numeric
#' @keywords internal
qc_available_metrics <- function(tab) {
  m <- qc_metric_labels()
  m[m %in% names(tab) & vapply(m, function(x) x %in% names(tab) && is.numeric(tab[[x]]) &&
                                 any(is.finite(tab[[x]])), logical(1))]
}

#' Count metrics drawn on a log axis
#' @keywords internal
qc_metric_is_count <- function(metric) metric %in% c("psites_unique", "psites_all", "# of input reads")

#' Common plotly finish: no logo, SVG download, compact margins
#' @keywords internal
qc_plotly_finish <- function(p, filename = "RC_qc", ...) {
  p <- plotly::layout(p, margin = list(l = 60, r = 20, t = 30, b = 50), font = list(size = 12),
                      legend = list(orientation = "h", y = -0.2), ...)
  plotly::config(p, displaylogo = FALSE, toImageButtonOptions = list(format = "svg", filename = filename))
}

#' Band trace pair (lower invisible line + upper filled to it) and the median line
#' @keywords internal
qc_add_band <- function(p, x, band, colour, name, shape = "linear") {
  if (is.null(band) || !nrow(band) || all(is.na(band$median))) return(p)
  fill <- grDevices::adjustcolor(colour, alpha.f = 0.18)
  p <- plotly::add_trace(p, x = x, y = band$lo, type = "scatter", mode = "lines", line = list(width = 0, shape = shape),
                         hoverinfo = "skip", showlegend = FALSE, legendgroup = name)
  p <- plotly::add_trace(p, x = x, y = band$hi, type = "scatter", mode = "lines", fill = "tonexty",
                         fillcolor = fill, line = list(width = 0, shape = shape), hoverinfo = "skip",
                         showlegend = FALSE, legendgroup = name)
  plotly::add_trace(p, x = x, y = band$median, type = "scatter", mode = "lines", name = name, legendgroup = name,
                    line = list(color = colour, width = 2, shape = shape),
                    text = sprintf("%s<br>median %.2f (10-90%%: %.2f-%.2f, n = %d)", name, band$median, band$lo,
                                   band$hi, band$n), hoverinfo = "text")
}

#' Band of a libraries x columns matrix aligned to a set of columns
#' @keywords internal
qc_matrix_band <- function(m, columns) {
  columns <- as.character(columns)
  if (is.null(m) || !nrow(m)) return(qc_peer_band(matrix(NA_real_, 1L, length(columns))))
  full <- matrix(NA_real_, nrow(m), length(columns), dimnames = list(rownames(m), columns))
  hit <- intersect(colnames(m), columns)
  full[, hit] <- m[, hit, drop = FALSE]
  qc_peer_band(full)
}

#' Frame usage per read length of one library (stacked frame shares), with peer frame-0 medians
#' @param lib data.table(read_length, psites, frame0, frame1, frame2, offset) of one library and mapper
#' @param study_band,collection_band qc_peer_band() of the frame-0 share (%) per lib$read_length
#' @param flags NULL or data.table(read_length, flag) (codon register calls)
#' @return plotly object
#' @keywords internal
qc_frame_length_plot <- function(lib, study_band = NULL, collection_band = NULL, flags = NULL) {
  cols <- frame_color_themes("R")
  lib <- lib[order(read_length)]
  x <- lib$read_length
  share <- 100 * as.matrix(lib[, .(frame0, frame1, frame2)]) / pmax(lib$psites, 1)
  p <- plotly::plot_ly()
  for (f in 0:2) {
    p <- plotly::add_trace(p, x = x, y = share[, f + 1L], type = "bar", name = c("Frame 0", "Frame +1", "Frame +2")[f + 1L],
                           marker = list(color = cols[f + 1L]),
                           text = sprintf("%s nt, frame %s: %.1f%%<br>%s P-sites at this length", x, f, share[, f + 1L],
                                          qc_format_count(lib$psites)),
                           hoverinfo = "text", textposition = "none")
  }
  add_marks <- function(p, band, colour, name, symbol) {
    if (is.null(band) || all(is.na(band$median))) return(p)
    plotly::add_trace(p, x = x, y = band$median, type = "scatter", mode = "markers", name = name,
                      marker = list(color = colour, symbol = symbol, size = 9, line = list(color = "white", width = 1)),
                      error_y = list(type = "data", symmetric = FALSE, array = band$hi - band$median,
                                     arrayminus = band$median - band$lo, color = colour, thickness = 1.5, width = 4),
                      text = sprintf("%s frame 0 at %s nt: median %.1f%% (10-90%%: %.1f-%.1f, n = %d)", name, x,
                                     band$median, band$lo, band$hi, band$n), hoverinfo = "text")
  }
  p <- add_marks(p, study_band, qc_colours()[["study"]], "Study frame 0", "diamond")
  p <- add_marks(p, collection_band, qc_colours()[["collection"]], "Collection frame 0", "line-ew-open")
  flag <- if (!is.null(flags)) flags$flag[match(x, flags$read_length)] else rep(NA_character_, length(x))
  mark <- ifelse(flag %in% "register_contradicted", "\u2715",
                 ifelse(flag %in% "register_weak", "~", ifelse(flag %in% "register_ok", "\u2713", "")))
  label <- ifelse(is.na(lib$offset), mark, paste0(lib$offset, mark))
  p <- plotly::layout(p, barmode = "stack",
                      xaxis = list(title = "Read length (nt)", dtick = 1),
                      yaxis = list(title = "% of P-sites at the length", range = c(0, 112)),
                      annotations = lapply(seq_along(x), function(i) list(
                        x = x[i], y = 104, text = label[i], showarrow = FALSE, font = list(size = 10),
                        hovertext = paste0("P-site offset ", lib$offset[i],
                                           if (!is.na(flag[i])) paste0("; ", sub("register_", "register ", flag[i]))))))
  qc_plotly_finish(p, "RC_qc_frames")
}

#' P-site share per read length of a library against its study and collection, raw lengths in grey
#' @param lib_share named numeric (names = read lengths), % of the library's P-sites
#' @param study_band,collection_band qc_peer_band() per read length of `lengths`
#' @param lengths integer, read lengths on the x axis (bands are aligned to them)
#' @param raw NULL or data.table(read_length, percent): all reads before the length filter
#' @return plotly object
#' @keywords internal
qc_length_share_plot <- function(lib_share, lengths, study_band = NULL, collection_band = NULL, raw = NULL) {
  p <- plotly::plot_ly()
  if (!is.null(raw) && nrow(raw)) {
    p <- plotly::add_trace(p, x = raw$read_length, y = raw$percent, type = "scatter", mode = "lines",
                           line = list(shape = "hvh", color = qc_colours()[["raw"]], width = 1.5, dash = "dot"),
                           name = "All reads (before length filter)",
                           text = sprintf("%s nt: %.2f%% of all reads", raw$read_length, raw$percent), hoverinfo = "text")
  }
  y <- unname(lib_share[as.character(lengths)])
  p <- plotly::add_trace(p, x = lengths, y = y, type = "bar", name = "This library (P-sites)",
                         marker = list(color = grDevices::adjustcolor(qc_colours()[["library"]], 0.85)),
                         text = sprintf("%s nt: %.2f%% of P-sites", lengths, y), hoverinfo = "text", textposition = "none")
  p <- qc_add_band(p, lengths, study_band, qc_colours()[["study"]], "Study", shape = "spline")
  p <- qc_add_band(p, lengths, collection_band, qc_colours()[["collection"]], "Collection", shape = "spline")
  p <- plotly::layout(p, xaxis = list(title = "Read length (nt)", dtick = 1), yaxis = list(title = "% of P-sites"),
                      bargap = 0.15)
  qc_plotly_finish(p, "RC_qc_read_lengths")
}

#' Metaprofile of one library around start or stop codons (columns by frame) with peer bands
#' @param lib numeric, % of window P-sites per position (names = positions)
#' @param study_band,collection_band qc_peer_band() aligned to the positions
#' @param anchor "TIS" or "TTS"
#' @return plotly object
#' @keywords internal
qc_profile_plot <- function(lib, study_band = NULL, collection_band = NULL, anchor = "TIS") {
  pos <- as.integer(names(lib))
  cols <- frame_color_themes("R")
  p <- plotly::plot_ly()
  p <- plotly::add_trace(p, x = pos, y = unname(lib), type = "bar", name = "This library",
                         marker = list(color = cols[(pos %% 3L) + 1L]),
                         text = sprintf("%+d nt (frame %d): %.2f%%", pos, pos %% 3L, lib), hoverinfo = "text",
                         textposition = "none")
  p <- qc_add_band(p, pos, study_band, qc_colours()[["study"]], "Study")
  p <- qc_add_band(p, pos, collection_band, qc_colours()[["collection"]], "Collection")
  what <- if (identical(anchor, "TTS")) "stop" else "start"
  p <- plotly::layout(p, bargap = 0, xaxis = list(title = sprintf("P-site position (nt from the %s codon)", what)),
                      yaxis = list(title = "% of window P-sites"),
                      shapes = list(list(type = "line", x0 = -0.5, x1 = -0.5, y0 = 0, y1 = 1, yref = "paper",
                                         line = list(color = "#444444", dash = "dot", width = 1))))
  qc_plotly_finish(p, paste0("RC_qc_", anchor))
}

#' Table for qc_compare_plot(): a library's values with study and collection bands
#' @param lib one-row data.table (library), @param study,collection data.tables of peers
#' @param columns named character (labels -> columns)
#' @param scale numeric multiplier (e.g. 100 for fractions shown in %)
#' @keywords internal
qc_compare_table <- function(lib, study, collection, columns, scale = 1) {
  columns <- columns[columns %in% names(lib)]
  if (!length(columns)) return(NULL)
  band <- function(tab, col) qc_peer_band(scale * as.numeric(tab[[col]]))
  data.table::rbindlist(lapply(seq_along(columns), function(i) {
    col <- columns[[i]]
    s <- band(study, col); cl <- band(collection, col)
    data.table::data.table(label = names(columns)[i], value = scale * as.numeric(lib[[col]][1]),
                           study_median = s$median, study_lo = s$lo, study_hi = s$hi,
                           coll_median = cl$median, coll_lo = cl$lo, coll_hi = cl$hi)
  }))
}

#' Dot plot of a library's values against its study and collection (median + 10-90 % bars)
#' @param tab qc_compare_table()
#' @param xtitle character
#' @return plotly object
#' @keywords internal
qc_compare_plot <- function(tab, xtitle = "%") {
  y <- factor(tab$label, levels = rev(tab$label))
  bar <- function(p, med, lo, hi, colour, name, offset) {
    plotly::add_trace(p, x = med, y = y, type = "scatter", mode = "markers", name = name,
                      marker = list(color = colour, size = 8, symbol = "line-ns-open", line = list(width = 2)),
                      error_x = list(type = "data", symmetric = FALSE, array = hi - med, arrayminus = med - lo,
                                     color = colour, thickness = 6, width = 0),
                      text = sprintf("%s %s: median %.2f (10-90%%: %.2f-%.2f)", name, tab$label, med, lo, hi),
                      hoverinfo = "text")
  }
  p <- plotly::plot_ly()
  p <- bar(p, tab$coll_median, tab$coll_lo, tab$coll_hi, grDevices::adjustcolor(qc_colours()[["collection"]], 0.5), "Collection")
  p <- bar(p, tab$study_median, tab$study_lo, tab$study_hi, grDevices::adjustcolor(qc_colours()[["study"]], 0.6), "Study")
  p <- plotly::add_trace(p, x = tab$value, y = y, type = "scatter", mode = "markers", name = "This library",
                         marker = list(color = qc_colours()[["library"]], size = 11, line = list(color = "white", width = 1.5)),
                         text = sprintf("%s: %.2f", tab$label, tab$value), hoverinfo = "text")
  p <- plotly::layout(p, xaxis = list(title = xtitle, zeroline = FALSE), yaxis = list(title = ""))
  qc_plotly_finish(p, "RC_qc_compare", margin = list(l = 130, r = 20, t = 20, b = 50))
}

#' Mapping funnel of a library: input -> mapped -> uniquely mapped (STAR, collapsed reads)
#' @param input,mapped,unique numeric counts
#' @return plotly object
#' @keywords internal
qc_funnel_plot <- function(input, mapped, unique) {
  v <- c(input, mapped, unique)
  lab <- c("Input reads", "Mapped", "Uniquely mapped")
  p <- plotly::plot_ly(type = "funnel", y = lab, x = v, textinfo = "value+percent initial",
                       texttemplate = "%{value:.3s} (%{percentInitial:.0%})",
                       marker = list(color = c("#9ECAE1", "#4292C6", qc_colours()[["library"]])),
                       connector = list(line = list(color = "#DDDDDD")), hoverinfo = "y+x+percent initial")
  p <- plotly::layout(p, yaxis = list(title = ""))
  qc_plotly_finish(p, "RC_qc_mapping", margin = list(l = 110, r = 20, t = 20, b = 20))
}

#' Heat strip of a study: libraries (rows) x read lengths (columns)
#' @param m numeric matrix (rows Runs, columns read lengths)
#' @param title character, colour bar title
#' @param zrange numeric(2) or NULL
#' @param colours list colourscale
#' @param labels character, row labels (default rownames)
#' @return plotly object
#' @keywords internal
qc_heat_strip_plot <- function(m, title, zrange = NULL, labels = rownames(m),
                               colours = list(c(0, "#F7FBFF"), c(0.5, "#6BAED6"), c(1, "#08306B"))) {
  hover <- matrix(sprintf("%s<br>%s nt: %.2f", rep(labels, ncol(m)), rep(colnames(m), each = nrow(m)), m),
                  nrow = nrow(m))
  p <- plotly::plot_ly(x = colnames(m), y = labels, z = m, type = "heatmap", colorscale = colours,
                       zmin = zrange[1], zmax = zrange[2], text = hover, hoverinfo = "text",
                       colorbar = list(title = title, len = 0.8), xgap = 1, ygap = 1)
  p <- plotly::layout(p, xaxis = list(title = "Read length (nt)", type = "category"),
                      yaxis = list(title = "", autorange = "reversed", tickfont = list(size = 9)))
  qc_plotly_finish(p, "RC_qc_strip")
}

#' Grades per group (stacked bars, most libraries first)
#' @param tab data.table with grade and the `by` column
#' @param by character, grouping column
#' @param top integer, groups kept (rest pooled as "Other")
#' @return plotly object
#' @keywords internal
qc_grade_bar_plot <- function(tab, by, top = 25L) {
  g <- as.character(tab[[by]])
  g[is.na(g) | !nzchar(g)] <- "NA"
  keep <- names(sort(table(g), decreasing = TRUE))[seq_len(min(top, data.table::uniqueN(g)))]
  g[!g %in% keep] <- "Other"
  counts <- data.table::data.table(group = g, grade = tab$grade)[, .N, by = .(group, grade)]
  order <- counts[, .(n = sum(N)), by = group][order(-n)]$group
  if (identical(by, "YEAR")) order <- sort(unique(counts$group))
  pal <- qc_grade_colours()
  p <- plotly::plot_ly()
  for (gr in names(pal)) {
    d <- counts[grade == gr]
    if (!nrow(d)) next
    p <- plotly::add_trace(p, x = d$group, y = d$N, type = "bar", name = gr, marker = list(color = pal[[gr]]),
                           text = sprintf("%s, grade %s: %d", d$group, gr, d$N), hoverinfo = "text",
                           textposition = "none")
  }
  p <- plotly::layout(p, barmode = "stack", xaxis = list(title = "", categoryorder = "array", categoryarray = order,
                                                         tickangle = -45), yaxis = list(title = "Libraries"))
  qc_plotly_finish(p, "RC_qc_grades")
}

#' Distribution of one metric, stacked by grade
#' @param tab data.table with grade and the metric column
#' @param metric character column
#' @param marks NULL or named numeric: vertical lines (e.g. the grade thresholds)
#' @return plotly object
#' @keywords internal
qc_histogram_plot <- function(tab, metric, marks = NULL) {
  v <- as.numeric(tab[[metric]])
  log_axis <- qc_metric_is_count(metric)
  if (log_axis) v <- log10(pmax(v, 1))
  pal <- qc_grade_colours()
  p <- plotly::plot_ly()
  for (gr in names(pal)) {
    i <- tab$grade == gr & is.finite(v)
    if (!any(i)) next
    p <- plotly::add_trace(p, x = v[i], type = "histogram", name = gr, marker = list(color = pal[[gr]]),
                           nbinsx = 60)
  }
  label <- names(qc_metric_labels())[match(metric, qc_metric_labels())]
  if (is.na(label)) label <- metric
  shapes <- lapply(names(marks), function(n) {
    x <- if (log_axis) log10(marks[[n]]) else marks[[n]]
    list(type = "line", x0 = x, x1 = x, y0 = 0, y1 = 1, yref = "paper", line = list(dash = "dash", color = "#444444"))
  })
  p <- plotly::layout(p, barmode = "stack", shapes = shapes,
                      xaxis = list(title = if (log_axis) paste0(label, " (log10)") else label),
                      yaxis = list(title = "Libraries"))
  qc_plotly_finish(p, "RC_qc_distribution")
}

#' Scatter of two QC metrics, one point per library (WebGL on desktop, SVG on phones), lasso-able
#' @param tab data.table(Run, study, ...)
#' @param x,y character metric columns
#' @param colour factor (one level per library)
#' @param palette named colours of the levels
#' @param is_cellphone logical
#' @param source plotly event source
#' @return plotly object
#' @keywords internal
qc_scatter_plot <- function(tab, x, y, colour, palette, is_cellphone = FALSE, source = "qc_scatter") {
  xv <- as.numeric(tab[[x]]); yv <- as.numeric(tab[[y]])
  ok <- is.finite(xv) & is.finite(yv)
  labels <- qc_metric_labels()
  lab <- function(m) { l <- names(labels)[match(m, labels)]; if (is.na(l)) m else l }
  hover <- sprintf("%s<br>%s<br>grade %s<br>%s: %.3g<br>%s: %.3g", tab$Run, tab$study, tab$grade,
                   lab(x), xv, lab(y), yv)[ok]
  p <- plotly::plot_ly(source = source)
  p <- plotly::add_trace(p, x = xv[ok], y = yv[ok], type = if (is_cellphone) "scatter" else "scattergl",
                         mode = "markers", customdata = tab$Run[ok], text = hover, hoverinfo = "text",
                         showlegend = FALSE, name = "libraries",
                         marker = list(color = unname(palette[as.character(colour[ok])]), size = if (is_cellphone) 6 else 5,
                                       opacity = 0.75))
  n <- table(droplevels(colour[ok]))
  legend <- lapply(names(n), function(l) list(type = "scatter", mode = "markers", x = list(NULL), y = list(NULL),
                                               hoverinfo = "skip", marker = list(color = palette[[l]], size = 8),
                                               name = paste0(l, " (", n[[l]], ")"), showlegend = TRUE))
  axis <- function(m) list(title = lab(m), zeroline = FALSE, type = if (qc_metric_is_count(m)) "log" else "linear")
  p <- plotly::layout(p, dragmode = if (is_cellphone) "pan" else "lasso", xaxis = axis(x), yaxis = axis(y),
                      legend = list(itemclick = FALSE, itemdoubleclick = FALSE, orientation = "h", y = -0.2),
                      title = list(text = paste0(sum(ok), " libraries"), font = list(size = 13)))
  p <- plotly::config(p, displaylogo = FALSE, toImageButtonOptions = list(format = "svg", filename = "RC_qc_scatter"))
  p <- plotly::plotly_build(plotly::event_register(p, "plotly_selected"))
  p$x$data <- c(p$x$data, legend)
  p$x$layout$showlegend <- length(legend) > 0L
  p
}
