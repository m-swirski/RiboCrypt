# Megabrowser restricted to a user-defined library subset (rc_subset, app v2).
# The collection table is computed once for all libraries (cached on the controller hash);
# these helpers restrict it to the subset's runs and replace the k-means row groups by the
# subset's groups, so the sidebar, collapsed view, visible-group filter and enrichment
# statistics follow the user's groups (paper Fig. 2D, Methods "Megabrowser stratified by condition").

#' Fixed group colours (control-like first group in dark grey, as in Fig. 2D)
#' @keywords internal
megabrowser_group_colors <- function(groups) {
  palette <- c("#52514e", "#d1495b", "#2a78d6", "#e09f3e", "#3aa35b", "#7b5ea7", "#00a3a3", "#a0522d",
               "#c71585", "#6b8e23")
  stats::setNames(rep_len(palette, length(groups)), groups)
}

#' CDS start and end in display coordinates (1-based nt of the displayed region), or NULL
#' @param display_region GRangesList of length 1 (controller()$display_region)
#' @param cds GRangesList of CDS annotations (controller()$annotation)
#' @param id character, selected transcript; its CDS is used when present
#' @keywords internal
megabrowser_cds_bounds <- function(display_region, cds, id = NULL) {
  if (length(display_region) != 1L || !length(cds)) return(NULL)
  cds <- if (!is.null(id) && id %in% names(cds)) cds[id] else cds[1]
  if (!length(cds[[1]])) return(NULL)
  mapped <- tryCatch(suppressWarnings(ORFik::pmapToTranscriptF(cds, display_region)), error = function(e) NULL)
  if (is.null(mapped) || !length(mapped)) return(NULL)
  bounds <- c(min(BiocGenerics::start(unlist(mapped))), max(BiocGenerics::end(unlist(mapped))))
  if (anyNA(bounds) || bounds[1] < 1L || bounds[2] < bounds[1]) return(NULL)
  as.integer(bounds)
}

#' CDS share per library = CDS / (leader + CDS) raw signal (P-sites)
#'
#' Computed from raw collection counts, not from the normalized display table.
#' @param counts matrix of raw counts, one row per displayed nt, one column per library
#' @param bounds integer(2) CDS start / end in display nt (megabrowser_cds_bounds)
#' @return named numeric (libraries), NA when a library has no leader + CDS signal; NULL
#' when no leader is displayed
#' @keywords internal
megabrowser_cds_share <- function(counts, bounds) {
  if (is.null(bounds) || bounds[1] < 2L || bounds[2] > nrow(counts)) return(NULL)
  l <- colSums(counts[seq_len(bounds[1] - 1L), , drop = FALSE])
  c <- colSums(counts[bounds[1]:bounds[2], , drop = FALSE])
  share <- c / (l + c)
  share[!is.finite(share)] <- NA_real_
  stats::setNames(as.numeric(share), colnames(counts))
}

#' Raw counts (one row per displayed nt) of the subset's libraries
#' @keywords internal
megabrowser_subset_counts <- function(path, runs) as.matrix(load_collection(path, columns = runs))

#' Restrict a megabrowser table object to a subset and group its rows by the subset's groups
#'
#' @param table_obj list(table, metadata_field) from compute_collection_table(as_list = TRUE)
#' @param subset rc_subset
#' @param order_by "metadata" (current order inside a group) or "cds_share"
#' @param cds_share named numeric from megabrowser_cds_share, added as sidebar column CDS_share
#' @return table_obj with attributes row_order_list (named by group), km, clusters,
#' subset_groups, subset_missing (subset runs not in the table, e.g. below minimum counts)
#' @keywords internal
megabrowser_subset_table <- function(table_obj, subset, order_by = "metadata", cds_share = NULL) {
  tab <- table_obj$table
  membership <- rc_subset_table(subset)
  cols <- colnames(tab)[colnames(tab) %in% membership$Run]
  if (!length(cols)) stop("None of the subset's libraries pass the megabrowser filters for this region")
  group <- membership$group[match(cols, membership$Run)]
  present <- levels(group)[levels(group) %in% as.character(group)]
  out <- subset_collection_columns(tab, cols)
  share <- if (is.null(cds_share)) NULL else cds_share[cols]
  orders <- lapply(present, function(g) {
    idx <- which(group == g)
    if (identical(order_by, "cds_share") && !is.null(share)) idx[order(share[idx], na.last = TRUE)] else idx
  })
  names(orders) <- present
  attr(out, "row_order_list") <- orders
  attr(out, "km") <- list(cluster = match(as.character(group), present))
  attr(out, "clusters") <- length(present)
  attr(out, "subset_groups") <- present
  attr(out, "subset_missing") <- length(setdiff(membership$Run, cols))
  table_obj$table <- out
  table_obj$metadata_field <- megabrowser_subset_values(table_obj$metadata_field, cols, share)
  table_obj
}

#' Subset the ordering vector of compute_collection_table_grouping and its attributes
#' @keywords internal
megabrowser_subset_values <- function(values, runs, cds_share = NULL) {
  idx <- match(runs, names(values))
  out <- values[idx]
  attr(out, "xlab") <- attr(values, "xlab")
  other <- attr(values, "other_columns")
  if (!is.null(other)) {
    other <- other[match(runs, other$Run)]
    if (!is.null(cds_share)) other[, CDS_share := round(unname(cds_share[runs]), 3)]
    attr(out, "other_columns") <- other
  }
  ids <- attr(values, "runIDs")
  if (!is.null(ids)) attr(out, "runIDs") <- ids[match(runs, ids$Run)]
  out
}

#' Per-library display values relative to the mean of a reference group (log2)
#'
#' As Fig. 2D: each library's raw counts (`counts`, per nt, binned here like the table; otherwise the
#' back-transformed display values) are scaled to its total (share per bin), the colour is
#' log2((share + u) / (mean reference share + u)), u = 1 / bins, capped at the
#' `cap_quantile` of |log2|. Frame and collapsed-translon tables are returned unchanged.
#' @keywords internal
megabrowser_relative_to_reference <- function(table, reference, counts = NULL, cap_quantile = 0.98) {
  orders <- attr(table, "row_order_list")
  if (isTRUE(attr(table, "split_by_frame")) || isTRUE(attr(table, "collapsed_translons")) ||
      is.null(names(orders)) || !reference %in% names(orders)) return(table)
  if (!is.null(counts) && nrow(counts) != nrow(table)) counts <- multiSampleBinRows(counts, megabrowser_table_ratio(table))
  usable <- !is.null(counts) && nrow(counts) == nrow(table) && all(colnames(table) %in% colnames(counts))
  x <- if (usable) counts[, colnames(table), drop = FALSE] else expm1(as.matrix(table))
  totals <- colSums(x)
  share <- sweep(x, 2L, ifelse(totals > 0, totals, 1), "/")
  u <- 1 / nrow(share)
  reference_mean <- matrixStats::rowMeans2(share, cols = orders[[reference]])
  z <- log2((share + u) / (reference_mean + u))
  cap <- max(stats::quantile(abs(z), cap_quantile, names = FALSE), 0.1)
  z <- pmin(pmax(z, -cap), cap)
  out <- set_collection_user_attributes(z, collection_user_attributes(table))
  attr(out, "relative_log2") <- cap
  attr(out, "relative_reference") <- reference
  out
}

#' Mean display value per position and subset group (top track)
#' @return data.table(position, group, value)
#' @keywords internal
megabrowser_group_profiles <- function(table) {
  orders <- attr(table, "row_order_list")
  if (is.null(names(orders))) return(NULL)
  mat <- as.matrix(table)
  x <- ((seq_len(nrow(mat)) - 1L) * megabrowser_table_ratio(table)) + 1L
  data.table::rbindlist(lapply(names(orders), function(g) data.table::data.table(
    position = x, group = g, value = matrixStats::rowMeans2(mat, cols = orders[[g]]))))
}

#' Plotly top track with one mean line per subset group (SVG scatter: few points, phone safe)
#' @keywords internal
megabrowser_group_profile_plot <- function(profiles, x_range) {
  colors <- megabrowser_group_colors(unique(profiles$group))
  plot <- plotly::plot_ly(source = "mb_top")
  for (g in names(colors)) {
    d <- profiles[profiles$group == g]
    plot <- plotly::add_trace(plot, x = d$position, y = d$value, type = "scatter", mode = "lines",
                              name = g, line = list(color = colors[[g]], width = 1.5),
                              hovertemplate = paste0(g, "<br>Position %{x}<br>Mean %{y:.3f}<extra></extra>"))
  }
  plot <- mb_finalize_summary_track(plot, x_range)
  plotly::layout(plot, showlegend = TRUE,
                 legend = list(orientation = "h", x = 0, y = 1.15, font = list(size = 10), bgcolor = "rgba(0,0,0,0)"))
}

#' Median CDS share per group and two-sided Wilcoxon test against the reference group
#' @param share named numeric (megabrowser_cds_share), names = Run
#' @param groups named list of Run ids (display order)
#' @keywords internal
megabrowser_cds_share_stats <- function(share, groups, reference = names(groups)[1]) {
  values <- lapply(groups, function(runs) stats::na.omit(share[intersect(runs, names(share))]))
  ref <- values[[reference]]
  p <- vapply(names(values), function(g) {
    if (identical(g, reference) || length(values[[g]]) < 2L || length(ref) < 2L) return(NA_real_)
    suppressWarnings(stats::wilcox.test(values[[g]], ref)$p.value)
  }, numeric(1))
  data.frame(group = names(values), libraries = lengths(values),
             median_cds_share = vapply(values, function(v) if (length(v)) stats::median(v) else NA_real_, numeric(1)),
             p_vs_reference = signif(p, 3), reference = reference, row.names = NULL)
}

#' Box plot of the CDS share per group (SVG, one point per library)
#' @keywords internal
megabrowser_cds_share_plot <- function(share, groups) {
  d <- data.table::rbindlist(lapply(names(groups), function(g) {
    runs <- intersect(groups[[g]], names(share))
    data.table::data.table(Run = runs, group = g, share = share[runs])
  }))
  d[, group := factor(group, levels = names(groups))]
  colors <- megabrowser_group_colors(names(groups))
  plotly::plot_ly(d, x = ~group, y = ~share, color = ~group, colors = unname(colors), type = "box",
                  boxpoints = "all", jitter = 0.4, pointpos = 0, text = ~Run,
                  hovertemplate = "%{text}<br>CDS share %{y:.2f}<extra></extra>") |>
    plotly::layout(showlegend = FALSE, xaxis = list(title = ""),
                   yaxis = list(title = "CDS share of leader + CDS signal", range = c(0, 1)))
}
