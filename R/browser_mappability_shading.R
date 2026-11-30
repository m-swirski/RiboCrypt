# Mappability shading and unique + all mapper overlay for the browser coverage tracks.
#
# Shading (default off): light grey rectangles behind the coverage tracks where the fraction of
# uniquely mappable 28-mer P-site positions is below a threshold (default 0.5). Source per locus:
#   1. the compact mappability store (rc_mappability_v*, see mappability_strip.R), tracks tried in
#      order getOption("RiboCrypt.mappability_shading_track", c("exact", "le2mm"));
#   2. else the per-species bigWig <reference dir>/mapability/28mers_mappability.bw
#      (value = 1/N, N = 28-mer sites within <= 2 mismatches; unique = value 1), read for the
#      viewed window only;
#   3. else no shading (no error).
# Options: RiboCrypt.mappability_shading (default FALSE), RiboCrypt.mappability_shading_threshold
# (0.5), RiboCrypt.mappability_shading_track, RiboCrypt.mappability_shading_color.
#
# Unique + all mappers (default off): the coverage tracks show unique mappers as usual (frame
# coloured) and all mappers as a light grey filled area behind them, in the same track.

#' Default for the browser mappability shading switch (option, default FALSE).
#' @noRd
rc_mappability_shading_default <- function() {
  isTRUE(getOption("RiboCrypt.mappability_shading", FALSE))
}

#' Shading threshold: fraction of uniquely mappable P-site positions, clamped to 0..1.
#' @noRd
rc_mappability_shading_threshold <- function(threshold = getOption("RiboCrypt.mappability_shading_threshold", 0.5)) {
  value <- suppressWarnings(as.numeric(threshold)[1])
  if (!length(value) || !is.finite(value)) value <- 0.5
  min(max(value, 0), 1)
}

#' Per-x mappability from the 28-mer bigWig (value at k-mer start = 1/N, strand collapsed).
#'
#' P-site of a 28-nt read = start + 12 on the plus strand, leftmost base + 15 on the minus strand.
#' @param display GRanges, display region in display order (one strand, one chromosome)
#' @return data.table(x0, x1, frac, defined) per block, or NULL
#' @noRd
mappability_bigwig_blocks <- function(bigwig_path, display, max_blocks = 1500L) {
  if (!length(display)) return(NULL)
  bwf <- rtracklayer::BigWigFile(bigwig_path)
  sl <- GenomeInfoDb::seqlengths(GenomeInfoDb::seqinfo(bwf))
  chr <- as.character(seqnames(display))[1]
  ci <- mappability_chr_code(chr, names(sl))
  if (is.na(ci)) return(NULL)
  minus <- as.character(strand(display))[1] == "-"
  shift <- if (minus) 15L else 12L
  qs <- start(display) - shift
  qe <- end(display) - shift
  lo <- max(1L, min(qs)); hi <- min(sl[[ci]], max(qe))
  if (hi < lo) return(NULL)
  which <- GRanges(names(sl)[ci], IRanges(lo, hi))
  rl <- rtracklayer::import(bwf, which = which, as = "RleList")[[names(sl)[ci]]]
  if (is.null(rl)) return(NULL)
  n_rl <- length(rl)
  vals <- lapply(seq_along(display), function(i) {
    idx <- qs[i]:qe[i]
    ok <- idx >= 1L & idx <= n_rl
    v <- numeric(length(idx))
    if (any(ok)) v[ok] <- as.numeric(rl[idx[ok]])
    if (minus) rev(v) else v
  })
  v <- unlist(vals, use.names = FALSE)
  mappability_values_to_blocks(defined = v > 0, unique = v >= 1 - 1e-6, max_blocks = max_blocks)
}

#' Block summaries (fraction unique among defined positions) of per-x logical vectors.
#' @noRd
mappability_values_to_blocks <- function(defined, unique, max_blocks = 1500L) {
  L <- length(defined)
  if (!L) return(NULL)
  bs <- max(1L, as.integer(ceiling(L / max_blocks)))
  blk <- (seq_len(L) - 1L) %/% bs
  nb <- blk[L] + 1L
  def_b <- tabulate(blk[defined] + 1L, nbins = nb)
  uniq_b <- tabulate(blk[defined & unique] + 1L, nbins = nb)
  b <- which(def_b > 0L)
  if (!length(b)) return(NULL)
  x0 <- (b - 1L) * bs + 1L; x1 <- pmin(b * bs, L)
  data.table(x0 = as.integer(x0), x1 = as.integer(x1), frac = uniq_b[b] / def_b[b],
             defined = def_b[b] / (x1 - x0 + 1L))
}

#' Merge low-mappability blocks into display intervals (at most max_regions).
#'
#' Touching blocks merge; above max_regions the smallest gaps are closed first.
#' @return data.table(x0, x1)
#' @noRd
mappability_shading_merge <- function(low, max_regions = 200L) {
  empty <- data.table(x0 = integer(), x1 = integer())
  if (is.null(low) || !nrow(low)) return(empty)
  low <- low[order(low$x0)]
  n <- nrow(low)
  gaps <- if (n > 1L) low$x0[-1L] - low$x1[-n] - 1L else integer()
  brk <- gaps > 0L
  if (sum(brk) + 1L > max_regions) {
    keep <- max(0L, max_regions - 1L)
    brk <- rep(FALSE, length(gaps))
    if (keep > 0L) brk[order(-gaps)[seq_len(keep)]] <- TRUE
    brk <- brk & gaps > 0L
  }
  g <- cumsum(c(TRUE, brk))
  data.table(x0 = as.integer(tapply(low$x0, g, min)), x1 = as.integer(tapply(low$x1, g, max)))
}

#' Low-mappability display intervals for the viewed region.
#'
#' @param df ORFik experiment (organism / reference used to find the mappability source)
#' @param display_range GRangesList (one group) or GRanges, display region in display order
#' @return list(regions = data.table(x0, x1), source, threshold), or NULL when the species has
#'  no mappability data or the locus is not covered
#' @noRd
mappability_shading_regions <- function(df, display_range,
                                        threshold = rc_mappability_shading_threshold(),
                                        tracks = getOption("RiboCrypt.mappability_shading_track",
                                                           c("exact", "le2mm")),
                                        max_blocks = 1500L, max_regions = 200L) {
  display <- if (is(display_range, "GRangesList")) unlist(display_range, use.names = FALSE) else display_range
  if (is.null(display) || !length(display)) return(NULL)
  threshold <- rc_mappability_shading_threshold(threshold)
  blocks <- NULL; source <- NULL
  store <- tryCatch(mappability_store_open(mappability_store_dir(df)), error = function(e) NULL)
  if (!is.null(store)) {
    for (tr in intersect(tracks, names(store$meta$tracks))) {
      b <- tryCatch(mappability_track_blocks(store, tr, display, max_blocks), error = function(e) {
        warning("Mappability shading (", tr, "): ", conditionMessage(e)); NULL })
      if (!is.null(b) && nrow(b)) { blocks <- b; source <- tr; break }
    }
  }
  if (is.null(blocks)) {
    bw <- tryCatch(custom_seq_track_file(df, "mapability", "28mers_mappability\\.bw$"),
                   error = function(e) NULL)
    if (!is.null(bw)) {
      blocks <- tryCatch(mappability_bigwig_blocks(bw, display, max_blocks), error = function(e) {
        warning("Mappability shading (bigWig): ", conditionMessage(e)); NULL })
      source <- "bigwig"
    }
  }
  if (is.null(blocks) || !nrow(blocks)) return(NULL)
  low <- blocks[blocks$frac < threshold]
  list(regions = mappability_shading_merge(low, max_regions), source = source, threshold = threshold)
}

#' Plotly rectangle shapes for shaded intervals (behind traces, full track height).
#' @noRd
mappability_shading_shapes <- function(regions,
                                       color = getOption("RiboCrypt.mappability_shading_color",
                                                         "rgba(140,140,140,0.22)")) {
  if (is.null(regions) || !nrow(regions)) return(list())
  lapply(seq_len(nrow(regions)), function(i) list(
    type = "rect", xref = "x", yref = "y domain",
    x0 = regions$x0[i] - 0.5, x1 = regions$x1[i] + 0.5, y0 = 0, y1 = 1,
    fillcolor = color, line = list(width = 0), layer = "below",
    name = "rc_mappability_shading"))
}

#' Add shading shapes to every coverage track plot; plots unchanged when shading is NULL.
#' @noRd
mappability_shade_track_plots <- function(plots, shading) {
  if (is.null(shading) || is.null(shading$regions) || !nrow(shading$regions)) return(plots)
  shapes <- mappability_shading_shapes(shading$regions)
  lapply(plots, function(p) {
    p$x$layout$shapes <- c(p$x$layout$shapes, shapes)
    p
  })
}

#' Shading for a browser snapshot: NULL when off or unavailable.
#' @noRd
mappability_shading_controller <- function(enabled, df, display_range, threshold = rc_mappability_shading_threshold()) {
  if (!isTRUE(enabled)) return(NULL)
  print("- Loading mappability shading")
  tryCatch(mappability_shading_regions(df, display_range, threshold), error = function(e) {
    warning("Mappability shading: ", conditionMessage(e)); NULL })
}

#' Legend line for the shading switch (HTML).
#' @noRd
mappability_shading_legend_ui <- function(threshold = rc_mappability_shading_threshold()) {
  tags$div(class = "mappability-shading-legend", style = "font-size:12px;",
           tags$span(style = paste0("display:inline-block; width:12px; height:12px; margin-right:3px; ",
                                    "vertical-align:middle; border:1px solid #bbb; background:rgba(140,140,140,0.22);")),
           sprintf("Grey background: < %.0f%% of 28-mer P-site positions uniquely mappable (repeats, paralogs).",
                   100 * threshold))
}

# ---- unique + all mappers -----------------------------------------------------

#' All-mapper track paths matching unique-mapper paths; NULL entries where both are the same files.
#' @param dff ORFik experiment subset shown in the browser
#' @return list(unique = reads, all = reads_all) with reads_all NULL when no library has both
#' @noRd
browser_dual_mapper_reads <- function(dff) {
  dff_all <- dff
  uniqueMappers(dff_all) <- FALSE
  reads_all <- get_track_paths(dff_all)
  dff_unique <- dff
  uniqueMappers(dff_unique) <- TRUE
  reads_unique <- get_track_paths(dff_unique)
  same <- vapply(seq_along(reads_unique), function(i) {
    identical(unname(unlist(reads_unique[[i]])), unname(unlist(reads_all[[i]])))
  }, logical(1))
  reads_all[same] <- list(NULL)
  list(unique = reads_unique, all = if (all(same)) NULL else reads_all)
}

#' Per-position all-mapper totals (frames summed) for each library, NULL where not available.
#' @noRd
browser_dual_mapper_profiles <- function(display_range, reads_all, kmers, kmers_type,
                                         frames_subset, log_scale, BPPARAM = BiocParallel::SerialParam()) {
  if (is.null(reads_all)) return(NULL)
  has <- !vapply(reads_all, is.null, logical(1))
  out <- vector("list", length(reads_all))
  if (!any(has)) return(out)
  kmers <- rep(kmers, length.out = length(reads_all))[has]
  log_scale <- rep(log_scale, length.out = length(reads_all))[has]
  prof <- multiOmicsPlot_all_profiles(display_range, reads_all[has], kmers, kmers_type,
                                      "lines", frames_subset, FALSE, log_scale, BPPARAM)
  out[has] <- lapply(prof, function(p) {
    p <- data.table::as.data.table(p)
    p[, .(count = sum(as.numeric(count))), by = position][order(position)]
  })
  out
}

#' Downsample a per-position profile to at most max_points (bin maxima) for the overlay trace.
#' @noRd
browser_dual_mapper_points <- function(profile, max_points = 4000L) {
  x <- profile$position; y <- profile$count
  n <- length(x)
  if (n <= max_points) return(list(x = x, y = y))
  bs <- as.integer(ceiling(n / max_points))
  g <- (seq_len(n) - 1L) %/% bs
  list(x = as.numeric(tapply(x, g, min)), y = as.numeric(tapply(y, g, max)))
}

#' Add the all-mapper area (light grey, behind the frame traces) to each coverage track.
#'
#' y_scale "unique" (default, option RiboCrypt.dual_mapper_y): the y axis stays scaled to the
#' unique mappers, so all-mapper excess (repeat sinks) runs into the top of the track and the
#' unique profile stays readable; hover shows the all-mapper value. "all": the y axis is widened
#' to the all-mapper maximum.
#' @param plots track plots from multiOmicsPlot_all_track_plots
#' @param profiles_all list from browser_dual_mapper_profiles (one per library, NULL = skip)
#' @noRd
browser_add_dual_mapper_traces <- function(plots, profiles_all, summary_track = FALSE,
                                           frames_type = "lines",
                                           color = getOption("RiboCrypt.dual_mapper_color",
                                                             "rgba(120,120,120,0.30)"),
                                           y_scale = getOption("RiboCrypt.dual_mapper_y", "unique")) {
  scale_all <- identical(y_scale, "all")
  if (is.null(profiles_all) || identical(frames_type, "animate") || identical(frames_type, "heatmap")) return(plots)
  nlib <- length(profiles_all)
  total_libs <- nlib
  for (k in seq_len(nlib)) {
    prof <- profiles_all[[k]]
    if (is.null(prof) || !nrow(prof)) next
    i <- if (isTRUE(summary_track)) length(plots) - k + 1L else k
    if (i < 1L || i > length(plots)) next
    p <- plots[[i]]
    if (is.null(p$x$data) || length(p$x$layoutAttrs)) p <- suppressWarnings(plotly::plotly_build(p))
    pts <- browser_dual_mapper_points(prof)
    trace <- list(
      type = "scatter", mode = "lines", x = I(pts$x), y = I(pts$y), xaxis = "x", yaxis = "y",
      fill = "tozeroy", fillcolor = color, line = list(color = color, width = 0.5, shape = "hvh"),
      name = "All mappers", showlegend = FALSE, hoverinfo = "x+y",
      hovertemplate = "All mappers: %{y}<extra></extra>",
      meta = list(rc_dual = "all_mappers", rc_y_ignore = !scale_all))
    # first trace = drawn behind the unique-mapper frame traces
    p$x$data <- c(list(trace), p$x$data)
    yaxis <- p$x$layout$yaxis
    y_max <- max(c(0, pts$y), na.rm = TRUE)
    if (scale_all && !is.null(yaxis) && identical(yaxis$tickmode, "array") && length(yaxis$range) == 2L &&
        is.finite(y_max) && y_max * 1.08 > yaxis$range[2]) {
      integer_only <- all(abs(prof$count - round(prof$count)) < 1e-9)
      ticks <- browser_y_ticks(y_max, total_libs, integer_only = integer_only)
      yaxis$range <- ticks$range
      yaxis$tickvals <- ticks$values
      yaxis$ticktext <- ticks$text
      p$x$layout$yaxis <- yaxis
    }
    plots[[i]] <- p
  }
  plots
}

#' Cache-key part of the shading switch: NULL when off, so default hashes are unchanged.
#' @noRd
browser_mappability_shading_hash <- function(input) {
  if (!isTRUE(browser_input_or_default(input, "mappability_shading", FALSE))) return(NULL)
  paste0("mapshade:", rc_mappability_shading_threshold(), ":",
         paste(getOption("RiboCrypt.mappability_shading_track", c("exact", "le2mm")), collapse = ","))
}

#' Cache-key part of the unique + all mappers switch: NULL when off.
#' @noRd
browser_dual_mappers_hash <- function(input) {
  if (!isTRUE(browser_input_or_default(input, "dual_mappers", FALSE))) return(NULL)
  "dual_mappers"
}
