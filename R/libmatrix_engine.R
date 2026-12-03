# Library-matrix engine (app v2): one representation shared by the single-locus megabrowser (mode 1)
# and the meta-loci level (mode 2). A library matrix is libraries (rows) x positions (columns) of
# P-sites, plus row metadata (Run, group factor in subset order) and column positions. Sources
# (one locus from the megafst collection; a locus set from stored motif tables or aggregated from
# the indexed collection coverage) produce raw counts; views consume the normalised, ordered matrix.
# The megabrowser keeps its positions x libraries table with attributes; it calls the
# `libraries_as = "cols"` forms of the group helpers so nothing is transposed or copied.

#' Library matrix from raw counts
#'
#' Libraries below `min_counts` (and empty ones) are dropped; rows are ordered by group and
#' within group by `order_by`; values are normalised per library.
#' @param counts numeric matrix, libraries (rows, named by Run) x positions (columns)
#' @param groups data.table(Run, group) (group a factor), e.g. from metalocus_groups()
#' @param positions integer, position of each column (default: column names)
#' @param normalise see libmatrix_normalise()
#' @param order_by see libmatrix_row_order()
#' @param min_counts numeric, minimum P-sites per library in the matrix
#' @param key character, cache key of the source (libmatrix_cache_key())
#' @param peak_at integer, positions of the expected P-site peak (order_by = "anchor"), see
#' metalocus_peak_positions()
#' @return list of class "rc_libmatrix": counts, values, groups (row order), positions, normalise,
#' n_low (libraries dropped by min_counts), key
#' @keywords internal
libmatrix <- function(counts, groups, positions = as.integer(colnames(counts)), normalise = "share",
                      order_by = "anchor", min_counts = 0, key = "", peak_at = 0:2) {
  stopifnot(is.matrix(counts), length(positions) == ncol(counts), all(rownames(counts) %in% groups$Run))
  colnames(counts) <- as.character(positions)
  deep <- rowSums(counts) >= max(min_counts, 1e-9)
  if (!any(deep)) stop("No library has at least ", min_counts, " P-sites in the window")
  counts <- counts[deep, , drop = FALSE]
  groups <- groups[match(rownames(counts), groups$Run)]
  o <- libmatrix_row_order(counts, groups$group, order_by, peak_at)
  counts <- counts[o, , drop = FALSE]
  structure(list(counts = counts, values = libmatrix_normalise(counts, normalise), groups = groups[o],
                 positions = as.integer(positions), normalise = normalise, n_low = sum(!deep), key = key),
            class = "rc_libmatrix")
}

#' Cache key of a library-matrix view: source + subset + view parameters
#' @param source character, identifies the counts (file + mtime, locus id, region-set hash)
#' @param subset rc_subset or NULL (all libraries)
#' @param ... view parameters (window, normalisation, order, ...)
#' @return character(1)
#' @keywords internal
libmatrix_cache_key <- function(source, subset = NULL, ...) {
  params <- vapply(list(...), function(x) paste(x, collapse = ","), character(1))
  paste(c(paste(source, collapse = ","), if (is.null(subset)) "All" else subset$hash, params), collapse = "|")
}

#' Normalise each library (row)
#' @param m numeric matrix, libraries x positions
#' @param method "share" (fraction of the library's P-sites in the window), "z" (row z-score)
#' or "raw" (P-sites)
#' @return numeric matrix of the same shape (rows without signal are 0)
#' @keywords internal
libmatrix_normalise <- function(m, method = c("share", "z", "raw")) {
  method <- match.arg(method)
  if (method == "raw") return(m)
  if (method == "share") {
    tot <- rowSums(m)
    return(m / ifelse(tot > 0, tot, 1))
  }
  mu <- rowMeans(m)
  s <- sqrt(rowSums((m - mu)^2) / pmax(ncol(m) - 1L, 1L))
  (m - mu) / ifelse(s > 0, s, 1)
}

#' Peak score per library: mean P-sites per nt at the peak positions relative to the window mean
#'
#' 1 = no peak, > 1 = enrichment. The denominator is the mean of the whole plotted window (peak
#' included), so the score depends on the window: compare scores only within one window. `at` is
#' where the P-site of the paused ribosome sits, which is not always the anchor codon (stop codons:
#' the codon before, see metalocus_peak_positions()).
#' @param m numeric matrix, libraries x positions (raw P-sites, positions as column names)
#' @param at integer, positions of the peak
#' @return named numeric (NA when the window does not cover `at`)
#' @keywords internal
libmatrix_peak_score <- function(m, at = 0:2) {
  use <- as.integer(colnames(m)) %in% at
  if (!any(use)) return(stats::setNames(rep(NA_real_, nrow(m)), rownames(m)))
  rowSums(m[, use, drop = FALSE]) / pmax(rowMeans(m) * sum(use), 1e-9)
}

#' Order libraries within groups
#' @param m numeric matrix, libraries x positions (raw P-sites)
#' @param groups factor, group of each row
#' @param by "anchor" (peak score, strongest first; falls back to depth when the window does not
#' cover the anchor) or "depth" (window total)
#' @param at integer, peak positions of the peak score
#' @return integer row order (groups in level order)
#' @keywords internal
libmatrix_row_order <- function(m, groups, by = c("anchor", "depth"), at = 0:2) {
  by <- match.arg(by)
  score <- if (by == "anchor" && any(as.integer(colnames(m)) %in% at)) libmatrix_peak_score(m, at) else rowSums(m)
  order(as.integer(groups), -score)
}

#' Share of signal inside a region per library, e.g. CDS share = CDS / (leader + CDS)
#' @param m numeric matrix of raw counts
#' @param inside,outside integer indices along positions
#' @param libraries_as "rows" (libraries x positions) or "cols" (positions x libraries)
#' @return named numeric, NA when a library has no signal in inside + outside
#' @keywords internal
libmatrix_region_share <- function(m, inside, outside, libraries_as = c("rows", "cols")) {
  if (match.arg(libraries_as) == "cols") {
    i <- colSums(m[inside, , drop = FALSE]); o <- colSums(m[outside, , drop = FALSE]); nm <- colnames(m)
  } else {
    i <- rowSums(m[, inside, drop = FALSE]); o <- rowSums(m[, outside, drop = FALSE]); nm <- rownames(m)
  }
  share <- i / (i + o)
  share[!is.finite(share)] <- NA_real_
  stats::setNames(as.numeric(share), nm)
}

#' Mean per group
#' @param m numeric matrix
#' @param groups factor (one per library) or a named list of library indices
#' @param libraries_as "rows" (libraries x positions; returns groups x positions) or "cols"
#' (positions x libraries; returns positions x groups)
#' @return numeric matrix, empty groups dropped
#' @keywords internal
libmatrix_group_means <- function(m, groups, libraries_as = c("rows", "cols")) {
  idx <- if (is.list(groups)) groups else split(seq_along(groups), groups)
  idx <- idx[lengths(idx) > 0L]
  if (match.arg(libraries_as) == "cols") {
    out <- vapply(idx, function(i) matrixStats::rowMeans2(m, cols = i), numeric(nrow(m)))
    return(matrix(out, nrow = nrow(m), dimnames = list(rownames(m), names(idx))))
  }
  out <- vapply(idx, function(i) matrixStats::colMeans2(m, rows = i), numeric(ncol(m)))
  t(matrix(out, nrow = ncol(m), dimnames = list(colnames(m), names(idx))))
}

#' log2 of each library's share profile relative to the mean share profile of a reference group
#'
#' share = counts / library total; value = log2((share + u) / (reference mean + u)), u = 1 / positions,
#' capped at the `cap_quantile` of |log2| (at least 0.1). Paper Fig. 2D colour.
#' @param x numeric matrix of raw counts
#' @param reference integer indices of the reference libraries
#' @param libraries_as "rows" or "cols" (see libmatrix_group_means())
#' @return numeric matrix of the same shape, attribute "cap"
#' @keywords internal
libmatrix_relative_log2 <- function(x, reference, libraries_as = c("rows", "cols"), cap_quantile = 0.98) {
  cols <- match.arg(libraries_as) == "cols"
  totals <- if (cols) colSums(x) else rowSums(x)
  totals <- ifelse(totals > 0, totals, 1)
  share <- if (cols) sweep(x, 2L, totals, "/") else x / totals
  u <- 1 / (if (cols) nrow(share) else ncol(share))
  if (cols) {
    z <- log2((share + u) / (matrixStats::rowMeans2(share, cols = reference) + u))
  } else {
    z <- log2(sweep(share + u, 2L, matrixStats::colMeans2(share, rows = reference) + u, "/"))
  }
  cap <- max(stats::quantile(abs(z), cap_quantile, names = FALSE), 0.1)
  z <- pmin(pmax(z, -cap), cap)
  attr(z, "cap") <- cap
  z
}

#' Frame share per group: per-library share of P-sites in frame 0/+1/+2 of the anchor, averaged
#' @param m numeric matrix, libraries x positions (raw P-sites, positions as column names)
#' @param groups factor, group of each row
#' @param region integer(2), positions used
#' @return data.table(group, frame, share, libraries) (libraries without P-sites in the region are
#' left out)
#' @keywords internal
libmatrix_frame_share <- function(m, groups, region) {
  pos <- as.integer(colnames(m))
  use <- pos >= region[1] & pos <= region[2]
  frame_indicator <- outer(pos[use] %% 3L, 0:2, "==") * 1
  per_frame <- m[, use, drop = FALSE] %*% frame_indicator
  tot <- rowSums(per_frame)
  ok <- tot > 0
  share <- per_frame[ok, , drop = FALSE] / tot[ok]
  g <- droplevels(groups[ok])
  means <- rowsum(share, as.integer(g), reorder = TRUE) / tabulate(as.integer(g), nlevels(g))
  data.table::data.table(group = factor(rep(levels(g), 3L), levels = levels(groups)),
                         frame = rep(0:2, each = nlevels(g)), share = as.vector(means),
                         libraries = rep(tabulate(as.integer(g), nlevels(g)), 3L))[order(group, frame)]
}

#' Merged profile per group (Fig. 2G): mean of the libraries' normalised profiles
#' @param m numeric matrix, libraries x positions (normalised, positions as column names)
#' @param groups factor, group of each row
#' @return data.table(group, position, frame, value, libraries)
#' @keywords internal
libmatrix_group_profile <- function(m, groups) {
  means <- libmatrix_group_means(m, groups)
  n <- tabulate(as.integer(groups), nlevels(groups))
  keep <- n > 0
  pos <- as.integer(colnames(m))
  data.table::data.table(
    group = factor(rep(levels(groups)[keep], times = ncol(m)), levels = levels(groups)),
    position = rep(pos, each = sum(keep)),
    frame = rep(pos %% 3L, each = sum(keep)),
    value = as.vector(means),
    libraries = rep(n[keep], times = ncol(m)))[order(group, position)]
}

#' Difference of two group profiles (A minus B), optionally within studies
#'
#' Pooled: mean profile of A minus mean profile of B. Within study: the difference is taken per
#' study that has libraries in both groups, then averaged over those studies (equal weight), so a
#' study effect cannot pose as a group effect.
#' @param m numeric matrix, libraries x positions (normalised)
#' @param groups factor, group of each row
#' @param a,b character, group names
#' @param study character, study of each row (NULL = pooled)
#' @return data.table(position, difference) with attribute "studies" (number of studies used,
#' NA when pooled)
#' @keywords internal
libmatrix_difference <- function(m, groups, a, b, study = NULL) {
  stopifnot(a %in% groups, b %in% groups)
  pos <- as.integer(colnames(m))
  if (is.null(study)) {
    d <- matrixStats::colMeans2(m, rows = which(groups == a)) - matrixStats::colMeans2(m, rows = which(groups == b))
    return(structure(data.table::data.table(position = pos, difference = d), studies = NA_integer_))
  }
  both <- intersect(study[groups == a], study[groups == b])
  both <- both[!is.na(both)]
  if (!length(both)) stop("No study has libraries in both '", a, "' and '", b, "'")
  per_study <- vapply(both, function(s) {
    matrixStats::colMeans2(m, rows = which(groups == a & study == s)) -
      matrixStats::colMeans2(m, rows = which(groups == b & study == s))
  }, numeric(ncol(m)))
  structure(data.table::data.table(position = pos, difference = rowMeans(matrix(per_study, nrow = ncol(m)))),
            studies = length(both))
}

#' Display rows for a heatmap of about `cap` rows
#' @param groups factor, group of each (ordered) row
#' @param cap integer, target number of display rows (exceeded by at most one row per small group)
#' @return integer, display row (bin) of each input row; consecutive rows of one group share a
#' bin, every group keeps at least one bin and bins never span two groups
#' @keywords internal
libmatrix_row_bins <- function(groups, cap) {
  n <- length(groups)
  if (n <= cap) return(seq_len(n))
  sizes <- tabulate(as.integer(groups), nlevels(groups))
  bins <- pmax(1L, floor(sizes / n * cap))
  bins <- pmin(bins, sizes)
  offset <- c(0L, cumsum(bins))[seq_along(bins)]
  out <- integer(n)
  for (g in which(sizes > 0)) {
    idx <- which(as.integer(groups) == g)
    out[idx] <- offset[g] + ceiling(seq_along(idx) * bins[g] / sizes[g])
  }
  out
}

#' Mean of rows per display bin
#' @param m numeric matrix (or vector, one value per row)
#' @param bins integer, bin of each row (from libmatrix_row_bins)
#' @return numeric matrix with one row per bin
#' @keywords internal
libmatrix_bin_rows <- function(m, bins) {
  if (!anyDuplicated(bins)) return(m)
  rowsum(m, bins, reorder = TRUE) / as.vector(table(bins))
}

#' Fixed group colours (control-like first group in dark grey, as in Fig. 2D)
#' @param colours named colours of the selection groups (rc_subset_group_colours()) or NULL: groups
#' with a colour there use it (the Select page's colours), the others the fixed palette
#' @keywords internal
libmatrix_group_colors <- function(groups, colours = NULL) {
  palette <- c("#52514e", "#d1495b", "#2a78d6", "#e09f3e", "#3aa35b", "#7b5ea7", "#00a3a3", "#a0522d",
               "#c71585", "#6b8e23")
  rc_group_colours_for(groups, colours, function(g) stats::setNames(rep_len(palette, length(g)), g))
}

#' Heatmap of libraries (rows, grouped) x positions, with an optional per-library side bar
#'
#' A plotly "heatmap" trace (one canvas image, neither SVG nodes nor WebGL), so phone safe; rows
#' beyond `cap` are averaged in consecutive bins within each group. The side bar (e.g. peak score)
#' is binned the same way and drawn as SVG bars sharing the y axis.
#' @param z numeric matrix, libraries x positions (already in display order)
#' @param groups factor, group of each row
#' @param colorscale,zlim plotly colour scale and range
#' @param cap integer, maximum display rows
#' @param side named numeric per row (NULL = no side bar), `side_title` its axis title
#' @param showscale logical, show the colour bar
#' @param row_label character, what a row is ("Libraries", "Loci")
#' @param source plotly event source id (row clicks)
#' @param plot_px approximate pixel height of the heatmap area (spacing of group labels)
#' @return plotly object; display row -> library rows mapping in attribute "row_bins"
#' @keywords internal
libmatrix_heatmap_plot <- function(z, groups, colorscale = "Viridis", zlim = range(z), cap = 1500L,
                                   side = NULL, side_title = "Score", showscale = TRUE,
                                   reversescale = FALSE, row_label = "Libraries", source = "libmatrix_heatmap",
                                   plot_px = 600) {
  bins <- libmatrix_row_bins(groups, cap)
  z <- libmatrix_bin_rows(z, bins)
  bin_group <- droplevels(groups[!duplicated(bins)])
  ends <- cumsum(tabulate(as.integer(bin_group), nlevels(bin_group)))
  starts <- c(0L, utils::head(ends, -1L))
  n_libs <- tabulate(as.integer(droplevels(groups)), nlevels(bin_group))
  shapes <- lapply(utils::head(ends, -1L), function(e) {
    list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = e + 0.5, y1 = e + 0.5,
         line = list(color = "white", width = 1))
  })
  shapes <- c(shapes, list(list(type = "line", x0 = 0, x1 = 0, yref = "paper", y0 = 0, y1 = 1,
                                line = list(color = "grey", width = 1, dash = "dash"))))
  ylab <- if (nrow(z) < length(groups)) sprintf("%s (%d, binned to %d rows)", row_label, length(groups), nrow(z)) else row_label
  # one tick per group at its centre; neighbouring small groups share one tick text (no overprinting):
  # a label is about 14 px tall in a plot area of about `plot_px` px
  ticks <- rc_declutter_axis_labels((starts + ends) / 2 + 0.5, sprintf("%s (%d)", levels(bin_group), n_libs),
                                    size = 14 * nrow(z) / plot_px, weight = ends - starts)
  yaxis <- list(title = ylab, autorange = "reversed", zeroline = FALSE, tickmode = "array",
                tickvals = ticks$pos, ticktext = ticks$label)
  heat <- plotly::plot_ly(x = as.integer(colnames(z)), y = seq_len(nrow(z)), z = signif(z, 4), type = "heatmap",
                          colorscale = colorscale, zmin = zlim[1], zmax = zlim[2], reversescale = reversescale,
                          showscale = showscale, source = source,
                          hovertemplate = "pos %{x} nt<br>row %{y}<br>value %{z:.4g}<extra></extra>") |>
    plotly::layout(xaxis = list(title = "Position from anchor (nt)", zeroline = FALSE), yaxis = yaxis,
                   shapes = shapes, margin = list(t = 10, b = 40))
  if (!is.null(side)) {
    s <- as.vector(libmatrix_bin_rows(matrix(side, ncol = 1), bins))
    bar <- plotly::plot_ly(x = s, y = seq_along(s), type = "bar", orientation = "h",
                           marker = list(color = "#535c65"), showlegend = FALSE,
                           hovertemplate = paste0("row %{y}<br>", side_title, " %{x:.3g}<extra></extra>"))
    heat <- plotly::subplot(heat, bar, widths = c(0.88, 0.12), shareY = TRUE, titleX = TRUE) |>
      plotly::layout(xaxis2 = list(title = side_title, zeroline = FALSE), yaxis = yaxis)
  }
  out <- plotly::config(heat, displaylogo = FALSE)
  # The matrix travels as float32 (base64, or by reference over HTTP in app sessions: speed_blob_route.R) instead of
  # JSON numbers: 3-10x smaller; the hover shows 4 significant digits, the precision of signif(z, 4) above.
  attr(out$x, "TOJSON_FUNC") <- megabrowser_widget_json
  attr(out, "row_bins") <- bins
  out
}

#' Group mean profiles side by side on one shared y axis, with an optional difference track
#' @param profiles data.table(position, group, value)
#' @param difference data.table(position, difference) from libmatrix_difference() or NULL
#' @param difference_label character, title of the difference track
#' @param ylab character, axis title
#' @param x_range numeric(2) or NULL
#' @return plotly object (SVG lines: few points, phone safe)
#' @keywords internal
libmatrix_overlay_plot <- function(profiles, difference = NULL, difference_label = "A - B",
                                   ylab = "Mean", x_range = NULL, source = "libmatrix_overlay", colours = NULL) {
  groups <- if (is.factor(profiles$group)) levels(droplevels(profiles$group)) else unique(profiles$group)
  colors <- libmatrix_group_colors(groups, colours)
  p <- plotly::plot_ly(source = source)
  for (g in groups) {
    d <- profiles[profiles$group == g]
    p <- plotly::add_trace(p, x = d$position, y = d$value, type = "scatter", mode = "lines", name = g,
                           line = list(color = colors[[g]], width = 1.5),
                           hovertemplate = paste0(g, "<br>Position %{x}<br>%{y:.4g}<extra></extra>"))
  }
  p <- plotly::layout(p, yaxis = list(title = ylab), xaxis = list(range = x_range, title = "Position"),
                      legend = list(orientation = "h", x = 0, y = 1.12, bgcolor = "rgba(0,0,0,0)"))
  if (!is.null(difference)) {
    d <- plotly::plot_ly(x = difference$position, y = difference$difference, type = "bar", name = difference_label,
                         marker = list(color = ifelse(difference$difference >= 0, "#d1495b", "#2a78d6")),
                         showlegend = FALSE, hovertemplate = "Position %{x}<br>%{y:.4g}<extra></extra>")
    d <- plotly::layout(d, yaxis = list(title = difference_label))
    p <- plotly::subplot(p, d, nrows = 2, heights = c(0.68, 0.32), shareX = TRUE, titleY = TRUE)
  }
  plotly::config(p, displaylogo = FALSE)
}

#' Merged profile per group coloured by frame (one small panel per group)
#' @param profile data.table from libmatrix_group_profile()
#' @param ylab character, y axis title
#' @param frame_colors character(3), colours of frame 0, +1, +2
#' @return plotly object (SVG bars)
#' @keywords internal
libmatrix_frame_profile_plot <- function(profile, ylab, frame_colors = frame_color_themes("R")) {
  groups <- levels(droplevels(profile$group))
  plots <- lapply(groups, function(g) {
    d <- profile[profile$group == g]
    p <- plotly::plot_ly()
    for (f in 0:2) {
      df <- d[d$frame == f]
      p <- plotly::add_bars(p, x = df$position, y = df$value, name = c("frame 0", "+1", "+2")[f + 1],
                            legendgroup = paste0("f", f), showlegend = g == groups[1],
                            marker = list(color = frame_colors[f + 1]),
                            hovertemplate = paste0(g, "<br>pos %{x} nt<br>%{y:.4g}<extra></extra>"))
    }
    plotly::layout(p, bargap = 0, barmode = "overlay",
                   annotations = list(list(text = sprintf("%s (%d)", g, d$libraries[1]), x = 0.01, y = 0.98,
                                           xref = "paper", yref = "paper", xanchor = "left", yanchor = "top",
                                           showarrow = FALSE, font = list(size = 11))),
                   yaxis = list(title = ylab))
  })
  plotly::subplot(plots, nrows = length(plots), shareX = TRUE, titleY = FALSE) |>
    plotly::layout(xaxis = list(title = "Position from anchor (nt)"), legend = list(orientation = "h")) |>
    plotly::config(displaylogo = FALSE)
}

#' Frame share per group as stacked horizontal bars
#' @param frame_share data.table from libmatrix_frame_share()
#' @param region integer(2), positions used (axis title)
#' @param frame_colors character(3)
#' @return plotly object (SVG bars)
#' @keywords internal
libmatrix_frame_share_plot <- function(frame_share, region, frame_colors = frame_color_themes("R")) {
  p <- plotly::plot_ly()
  labs <- sprintf("%s (%d)", frame_share$group, frame_share$libraries)
  for (f in 0:2) {
    d <- frame_share$frame == f
    p <- plotly::add_bars(p, y = labs[d], x = frame_share$share[d], orientation = "h",
                          name = c("frame 0", "+1", "+2")[f + 1], marker = list(color = frame_colors[f + 1]),
                          hovertemplate = "%{y}<br>%{x:.1%}<extra></extra>")
  }
  plotly::layout(p, barmode = "stack",
                 xaxis = list(title = sprintf("Mean share of P-sites, positions %d to %d", region[1], region[2]),
                              tickformat = ".0%", range = c(0, 1)),
                 yaxis = list(title = "", autorange = "reversed", categoryorder = "array", categoryarray = unique(labs)),
                 legend = list(orientation = "h")) |>
    plotly::config(displaylogo = FALSE)
}

#' Axis labels of row groups without overlap: neighbouring labels that would collide are merged
#'
#' Small groups between big ones (3 or 9 libraries next to 4,000) get label centres a few pixels apart,
#' so their texts print on top of each other (Meta-loci y ticks, Heatmap group labels). Labels are placed
#' greedily by `weight` (group size): a label that collides with an already placed one joins it. Joined
#' labels print as "chx (202) / frozen (9) / Other (3)" (`style = "join"`) or as the placed label plus
#' " +k" (`style = "count"`, for rotated labels whose length is their height); `hover` lists them all.
#' @param pos numeric, label centres (data units, e.g. rows)
#' @param labels character
#' @param size numeric, extent of each label along the axis (data units); two labels collide when their
#'  centres are closer than the mean of their sizes
#' @param weight numeric, placement priority (larger first; ties: first in order)
#' @param style "join" or "count"
#' @param max_chars integer, longest joined text ("join"; the rest as " +k")
#' @return data.frame(pos, label, hover, n) in position order, one row per printed label (n = labels in it)
#' @keywords internal
rc_declutter_axis_labels <- function(pos, labels, size, weight = rep(1, length(pos)), style = c("join", "count"),
                                     max_chars = 48L) {
  style <- match.arg(style)
  labels <- as.character(labels)
  n <- length(pos)
  if (!n) return(data.frame(pos = numeric(), label = character(), hover = character(), n = integer()))
  size <- rep_len(as.numeric(size), n)
  owner <- rep(NA_integer_, n)
  for (i in order(-weight, seq_len(n))) {
    placed <- which(!is.na(owner) & owner == seq_len(n))
    hit <- placed[abs(pos[placed] - pos[i]) < (size[placed] + size[i]) / 2]
    owner[i] <- if (length(hit)) hit[which.min(abs(pos[hit] - pos[i]))] else i
  }
  heads <- which(owner == seq_len(n))
  out <- lapply(heads, function(h) {
    m <- which(owner == h)
    m <- m[order(pos[m])]
    hover <- paste(labels[m], collapse = "<br>")
    text <- if (length(m) == 1L) labels[h] else if (style == "count") {
      sprintf("%s +%d", labels[h], length(m) - 1L)
    } else {
      txt <- labels[m[1]]; k <- 1L
      while (k < length(m) && nchar(txt) + 3L + nchar(labels[m[k + 1L]]) <= max_chars) { k <- k + 1L; txt <- paste(txt, labels[m[k]], sep = " / ") }
      if (k < length(m)) txt <- sprintf("%s +%d", txt, length(m) - k)
      txt
    }
    data.frame(pos = pos[h], label = text, hover = hover, n = length(m), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, out)
  out[order(out$pos), , drop = FALSE]
}
