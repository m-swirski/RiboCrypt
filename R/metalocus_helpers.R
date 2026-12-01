# Meta-loci level (app v2): libraries aligned on every sampled anchor (CDS start, stop, amino-acid
# motif) from the stored collection meta tables, grouped by the rc_subset groups (paper Fig. 2F/G).
# Input product (massiveNGSpipe::meta_motif_update): <collection>/meta_collection_tables/
#   meta_collection_table_<anchor>.fst: 2 * extension rows (positions -extension .. extension - 1
#   around the anchor nt), one column per Run = summed P-sites. The anchor nt is the first nt of the
#   start codon (TIS) and of the motif, but the last nt of the stop codon (TTS, ORFik::stopSites; CDS
#   ranges include the stop codon), so TTS positions are shifted by +2 here: position 0 is always the
#   first nt of the anchor codon and frame = position %% 3 is the reading frame of the anchor.
#   motif_params.rds: list(anchors, extension, max_ranges, ...).
# Single-experiment metaplots stay in metaplots.R / page_heatmap.R.

#' Stored motif tables of a collection
#' @param dir character, the collection's meta_collection_tables directory
#' @return named character of fst paths (names = anchors), TIS and TTS first
#' @keywords internal
metalocus_motif_files <- function(dir) {
  files <- list.files(dir, pattern = "^meta_collection_table_.+\\.fst$", full.names = TRUE)
  names(files) <- sub("^meta_collection_table_(.+)\\.fst$", "\\1", basename(files))
  files[order(match(names(files), c("TIS", "TTS")), names(files), na.last = TRUE)]
}

#' Readable motif labels for the selector
#' @param anchors character, anchor names ("TIS", "TTS", amino-acid strings such as "PP")
#' @return named character: names = labels, values = anchors (selectInput choices)
#' @keywords internal
metalocus_motif_choices <- function(anchors) {
  aa <- c(A = "Ala", R = "Arg", N = "Asn", D = "Asp", C = "Cys", Q = "Gln", E = "Glu", G = "Gly",
          H = "His", I = "Ile", L = "Leu", K = "Lys", M = "Met", F = "Phe", P = "Pro", S = "Ser",
          T = "Thr", W = "Trp", Y = "Tyr", V = "Val", `*` = "Stop")
  labels <- vapply(anchors, function(a) {
    if (a == "TIS") return("Start codons (TIS)")
    if (a == "TTS") return("Stop codons (TTS)")
    letters <- strsplit(a, "")[[1]]
    if (!all(letters %in% names(aa))) return(a)
    sprintf("%s motifs (%s)", paste(aa[letters], collapse = "-"), a)
  }, character(1))
  stats::setNames(anchors, labels)
}

#' Positions (nt from the first nt of the anchor codon) of a stored motif table
#' @param n_rows integer, rows of the table (2 * extension)
#' @param anchor character, motif name ("TTS" tables are anchored on the last stop codon nt)
#' @return integer, -extension .. extension - 1 (TTS: shifted by +2)
#' @keywords internal
metalocus_positions <- function(n_rows, anchor = "TIS") {
  seq.int(-(n_rows %/% 2L), length.out = n_rows) + if (identical(anchor, "TTS")) 2L else 0L
}

#' Library groups of a subset restricted to the libraries of a motif table
#' @param subset rc_subset or NULL (NULL = every library as one group "All")
#' @param runs character, Run columns of the motif table
#' @return data.table(Run, group) with group a factor in subset order; attribute
#' "missing" = subset Runs without a column in the table
#' @keywords internal
metalocus_groups <- function(subset, runs) {
  tab <- if (is.null(subset)) {
    data.table::data.table(Run = runs, group = "All")
  } else rc_subset_table(subset)
  levels <- unique(tab$group)
  missing <- tab$Run[!tab$Run %in% runs]
  tab <- tab[tab$Run %in% runs]
  tab[, group := factor(group, levels = levels[levels %in% group])]
  data.table::setattr(tab, "missing", missing)
  tab
}

#' Read the needed rows and columns of one motif table
#' @param file character, fst path
#' @param runs character, Run columns to read
#' @param window integer(2), first and last position (nt from the anchor codon)
#' @param anchor character, motif name (see metalocus_positions())
#' @return numeric matrix, libraries (rows, named by Run) x positions (columns, named)
#' @keywords internal
metalocus_read <- function(file, runs, window, anchor = "TIS") {
  meta <- fst::metadata_fst(file)
  pos <- metalocus_positions(meta$nrOfRows, anchor)
  window <- sort(pmin(pmax(as.integer(window), min(pos)), max(pos)))
  rows <- match(window, pos)
  runs <- intersect(runs, meta$columnNames)
  if (!length(runs)) stop("None of the selected libraries are in ", basename(file))
  tab <- fst::read_fst(file, columns = runs, from = rows[1], to = rows[2])
  m <- t(as.matrix(tab))
  storage.mode(m) <- "double"
  dimnames(m) <- list(runs, as.character(pos[rows[1]:rows[2]]))
  m
}

#' Normalise each library (row)
#' @param m numeric matrix, libraries x positions
#' @param method "share" (fraction of the library's P-sites in the window), "z" (row z-score)
#' or "raw" (P-sites)
#' @return numeric matrix of the same shape (rows without signal are 0)
#' @keywords internal
metalocus_normalise <- function(m, method = c("share", "z", "raw")) {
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

#' Order libraries within groups
#' @param m numeric matrix, libraries x positions (raw P-sites)
#' @param groups factor, group of each row
#' @param by "anchor" (P-sites at the anchor codon relative to the window mean, strongest
#' first; with a window not covering the anchor falls back to depth) or "depth" (window total)
#' @return integer row order (groups in level order)
#' @keywords internal
metalocus_row_order <- function(m, groups, by = c("anchor", "depth")) {
  by <- match.arg(by)
  pos <- as.integer(colnames(m))
  at <- pos %in% 0:2
  score <- if (by == "anchor" && any(at)) {
    rowSums(m[, at, drop = FALSE]) / pmax(rowMeans(m) * sum(at), 1e-9)
  } else rowSums(m)
  order(as.integer(groups), -score)
}

#' Display rows for a heatmap of about `cap` rows
#' @param groups factor, group of each (ordered) row
#' @param cap integer, target number of display rows (exceeded by at most one row per small group)
#' @return integer, display row (bin) of each input row; consecutive rows of one group share a
#' bin, every group keeps at least one bin and bins never span two groups
#' @keywords internal
metalocus_row_bins <- function(groups, cap) {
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
#' @param m numeric matrix
#' @param bins integer, bin of each row (from metalocus_row_bins)
#' @return numeric matrix with one row per bin
#' @keywords internal
metalocus_bin_rows <- function(m, bins) {
  if (!anyDuplicated(bins)) return(m)
  rowsum(m, bins, reorder = TRUE) / as.vector(table(bins))
}

#' Paper Fig. 2F colour value: brightness = P-sites per codon, lifted by frame excess
#'
#' Codon k covers positions 3k .. 3k + 2 from the anchor. Brightness is the codon's P-sites
#' scaled to the library's 99th percentile codon (sqrt); a nucleotide is lifted to full intensity
#' by its share above 1/3 of its codon (pseudocount 3, dead band 0.05), so frame periodicity is
#' bright only where it exists and frame-flat regions show no stripes.
#' @param m numeric matrix, libraries x positions (raw P-sites, positions as column names)
#' @return numeric matrix in [0, 1] of the same shape
#' @keywords internal
metalocus_codon_intensity <- function(m) {
  pos <- as.integer(colnames(m))
  codon <- match(pos %/% 3L, unique(pos %/% 3L))
  indicator <- matrix(0, length(pos), max(codon))
  indicator[cbind(seq_along(pos), codon)] <- 1
  codon_sum <- m %*% indicator
  ct <- codon_sum[, codon, drop = FALSE]
  k3 <- tabulate(codon)[codon]
  excess <- pmax((m + 3) / (ct + 3 * rep(k3, each = nrow(m))) - 1 / 3, 0) / (2 / 3)
  excess <- pmin(pmax(excess - 0.05, 0) * 3.5, 1)
  q99 <- matrixStats::rowQuantiles(codon_sum, probs = 0.99)
  bright <- pmin(sqrt(ct / pmax(q99, 1e-9)) * 1.6, 1)
  out <- bright * (0.25 + 0.75 * excess)
  dimnames(out) <- dimnames(m)
  out
}

#' Merged profile per group (Fig. 2G): mean of the libraries' normalised profiles
#' @param m numeric matrix, libraries x positions (normalised)
#' @param groups factor, group of each row
#' @return data.table(group, position, frame, value, libraries)
#' @keywords internal
metalocus_group_profile <- function(m, groups) {
  n <- tabulate(as.integer(groups), nlevels(groups))
  keep <- n > 0
  means <- rowsum(m, as.integer(groups), reorder = TRUE) / n[keep]
  pos <- as.integer(colnames(m))
  data.table::data.table(
    group = factor(rep(levels(groups)[keep], times = ncol(m)), levels = levels(groups)),
    position = rep(pos, each = sum(keep)),
    frame = rep(pos %% 3L, each = sum(keep)),
    value = as.vector(means),
    libraries = rep(n[keep], times = ncol(m)))[order(group, position)]
}

#' Default region for frame shares: the coding side of the anchor
#' @param anchor character, motif name
#' @param window integer(2), plotted window
#' @param flank integer, nt next to the anchor left out (initiation / termination peak)
#' @return integer(2) positions (inside the window)
#' @keywords internal
metalocus_frame_region <- function(anchor, window, flank = 15L) {
  region <- switch(anchor, TIS = c(flank, window[2]), TTS = c(window[1], -flank), window)
  if (region[1] > region[2]) region <- window
  as.integer(region)
}

#' Frame share per group: per-library share of P-sites in frame 0/+1/+2 of the anchor, averaged
#' @param m numeric matrix, libraries x positions (raw P-sites)
#' @param groups factor, group of each row
#' @param region integer(2), positions used
#' @return data.table(group, frame, share, libraries) (libraries without P-sites in the region are
#' left out)
#' @keywords internal
metalocus_frame_share <- function(m, groups, region) {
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

#' Everything one meta-loci view needs, from one motif table read
#' @param file character, motif table fst
#' @param groups data.table(Run, group) from metalocus_groups()
#' @param window integer(2), positions
#' @param normalise see metalocus_normalise()
#' @param order_by see metalocus_row_order()
#' @param anchor character, motif name (positions, frame region)
#' @param min_psites numeric, libraries with fewer P-sites in the window (and empty ones) are left out
#' @return list(counts, values, intensity, groups (row-ordered), profile, frame_share, region,
#' normalise, n_low = libraries left out by min_psites)
#' @keywords internal
metalocus_compute <- function(file, groups, window, normalise = "share", order_by = "anchor",
                              anchor = "TIS", min_psites = 0) {
  counts <- metalocus_read(file, groups$Run, window, anchor)
  deep <- rowSums(counts) >= max(min_psites, 1e-9)
  n_low <- sum(!deep)
  if (!any(deep)) stop("No library has at least ", min_psites, " P-sites in the window")
  counts <- counts[deep, , drop = FALSE]
  groups <- groups[match(rownames(counts), groups$Run)]
  o <- metalocus_row_order(counts, groups$group, order_by)
  counts <- counts[o, , drop = FALSE]
  groups <- groups[o]
  values <- metalocus_normalise(counts, normalise)
  region <- metalocus_frame_region(anchor, as.integer(range(as.integer(colnames(counts)))))
  list(counts = counts, values = values, intensity = metalocus_codon_intensity(counts),
       groups = groups, profile = metalocus_group_profile(values, groups$group),
       frame_share = metalocus_frame_share(counts, groups$group, region), region = region,
       normalise = normalise, n_low = n_low)
}

#' Wide download table of the plotted per-library values
#' @param res list from metalocus_compute()
#' @return data.table(Run, group, <position columns>)
#' @keywords internal
metalocus_library_table <- function(res) {
  cbind(data.table::data.table(Run = rownames(res$values), group = as.character(res$groups$group)),
        data.table::as.data.table(res$values))
}

#' Heatmap of libraries (rows, grouped) x positions
#'
#' Drawn as a plotly "heatmap" (one canvas image, not SVG nodes or WebGL), so it is safe on phones;
#' rows beyond `cap` are averaged in consecutive bins within each group.
#' @param res list from metalocus_compute()
#' @param mode "frame" (paper encoding, black to green) or "value" (normalised values)
#' @param cap integer, maximum display rows
#' @return plotly object
#' @keywords internal
metalocus_heatmap_plot <- function(res, mode = c("frame", "value"), cap = 1500L) {
  mode <- match.arg(mode)
  z <- if (mode == "frame") res$intensity else res$values
  groups <- res$groups$group
  bins <- metalocus_row_bins(groups, cap)
  z <- metalocus_bin_rows(z, bins)
  bin_group <- droplevels(groups[!duplicated(bins)])
  ends <- cumsum(tabulate(as.integer(bin_group), nlevels(bin_group)))
  starts <- c(0L, utils::head(ends, -1L))
  n_libs <- tabulate(as.integer(droplevels(groups)), nlevels(bin_group))
  diverging <- mode == "value" && res$normalise == "z"
  colorscale <- if (mode == "frame") list(c(0, "#0b0b0d"), c(1, "#39FF14")) else if (diverging) "RdBu" else "Viridis"
  zlim <- if (mode == "frame") c(0, 1) else if (diverging) c(-1, 1) * max(abs(stats::quantile(z, c(0.005, 0.995), names = FALSE))) else
    c(0, stats::quantile(z, 0.995, names = FALSE))
  shapes <- lapply(utils::head(ends, -1L), function(e) {
    list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = e + 0.5, y1 = e + 0.5,
         line = list(color = "white", width = 1))
  })
  shapes <- c(shapes, list(list(type = "line", x0 = 0, x1 = 0, yref = "paper", y0 = 0, y1 = 1,
                                line = list(color = "grey", width = 1, dash = "dash"))))
  ylab <- if (nrow(z) < length(groups)) sprintf("Libraries (%d, binned to %d rows)", length(groups), nrow(z)) else "Libraries"
  plotly::plot_ly(x = as.integer(colnames(z)), y = seq_len(nrow(z)), z = signif(z, 4), type = "heatmap",
                  colorscale = colorscale, zmin = zlim[1], zmax = zlim[2], reversescale = diverging,
                  showscale = mode == "value",
                  hovertemplate = "pos %{x} nt<br>row %{y}<br>value %{z}<extra></extra>") |>
    plotly::layout(xaxis = list(title = "Position from anchor (nt)", zeroline = FALSE),
                   yaxis = list(title = ylab, autorange = "reversed", zeroline = FALSE, tickmode = "array",
                                tickvals = (starts + ends) / 2 + 0.5,
                                ticktext = sprintf("%s (%d)", levels(bin_group), n_libs)),
                   shapes = shapes, margin = list(t = 10, b = 40)) |>
    plotly::config(displaylogo = FALSE)
}

#' Merged profile per group coloured by frame (one small panel per group)
#' @param profile data.table from metalocus_group_profile()
#' @param normalise character, normalisation (axis label)
#' @param frame_colors character(3), colours of frame 0, +1, +2
#' @return plotly object (SVG bars)
#' @keywords internal
metalocus_profile_plot <- function(profile, normalise, frame_colors = frame_color_themes("R")) {
  ylab <- c(share = "Mean share", z = "Mean z", raw = "Mean P-sites")[[normalise]]
  plots <- lapply(levels(droplevels(profile$group)), function(g) {
    d <- profile[profile$group == g]
    p <- plotly::plot_ly()
    for (f in 0:2) {
      df <- d[d$frame == f]
      p <- plotly::add_bars(p, x = df$position, y = df$value, name = c("frame 0", "+1", "+2")[f + 1],
                            legendgroup = paste0("f", f), showlegend = g == levels(droplevels(profile$group))[1],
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
#' @param frame_share data.table from metalocus_frame_share()
#' @param region integer(2), positions used (title)
#' @param frame_colors character(3)
#' @return plotly object (SVG bars)
#' @keywords internal
metalocus_frame_share_plot <- function(frame_share, region, frame_colors = frame_color_themes("R")) {
  p <- plotly::plot_ly()
  labs <- sprintf("%s (%d)", frame_share$group, frame_share$libraries)
  for (f in 0:2) {
    d <- frame_share$frame == f
    p <- plotly::add_bars(p, y = labs[d], x = frame_share$share[d], orientation = "h",
                          name = c("frame 0", "+1", "+2")[f + 1], marker = list(color = frame_colors[f + 1]),
                          hovertemplate = "%{y}<br>%{x:.1%}<extra></extra>")
  }
  plotly::layout(p, barmode = "stack",
                 xaxis = list(title = sprintf("Mean share of P-sites, positions %d to %d nt", region[1], region[2]),
                              tickformat = ".0%", range = c(0, 1)),
                 yaxis = list(title = "", autorange = "reversed", categoryorder = "array", categoryarray = unique(labs)),
                 legend = list(orientation = "h")) |>
    plotly::config(displaylogo = FALSE)
}
