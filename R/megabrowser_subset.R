# Megabrowser restricted to a user-defined library subset (rc_subset, app v2).
# The collection table is computed once for all libraries (cached on the controller hash);
# these helpers restrict it to the subset's runs and replace the k-means row groups by the
# subset's groups, so the sidebar, collapsed view, visible-group filter and enrichment
# statistics follow the user's groups (paper Fig. 2D, Methods "Megabrowser stratified by condition").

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
  libmatrix_region_share(counts, bounds[1]:bounds[2], seq_len(bounds[1] - 1L), libraries_as = "cols")
}

#' Raw counts (one row per displayed nt) of the subset's libraries
#' @keywords internal
megabrowser_subset_counts <- function(path, runs) as.matrix(load_collection(path, columns = runs))

#' Is the table of the view the shown table itself (no selection, no ranking)?
#' @param active_subset rc_subset or NULL
#' @param options rank options (megabrowser_rank_options())
#' @return logical(1)
#' @keywords internal
megabrowser_table_passthrough <- function(active_subset, options) is.null(active_subset) && is.null(options$rank_by)

#' Is the displayed table the table of the view with its metadata (nothing focused, collapsed or compared)?
#' @return logical(1)
#' @keywords internal
megabrowser_display_passthrough <- function(options, relative_reference, selected_groups, collapsed_clusters, collapsed_translons) {
  !collapsed_clusters && !collapsed_translons && !nzchar(relative_reference) && !isTRUE(options$fc) &&
    !length(selected_groups)
}

#' Libraries the megabrowser reads for a subset
#'
#' The subset's runs that are in the collection, sorted (one cache key per set); NULL (read every
#' library) without a subset or when none of its runs is in the collection (the full table is shown).
#' @param subset rc_subset or NULL
#' @param collection_runs character, runIDs of the collection experiment (NULL: unknown, keep all runs)
#' @return character or NULL
#' @keywords internal
megabrowser_read_runs <- function(subset, collection_runs) {
  if (is.null(subset)) return(NULL)
  runs <- unique(as.character(rc_subset_runs(subset)))
  if (!is.null(collection_runs)) runs <- intersect(runs, as.character(collection_runs))
  if (!length(runs)) return(NULL)
  sort(runs)
}

#' Restrict a megabrowser table object to a subset and group its rows by the subset's groups
#'
#' @param table_obj list(table, metadata_field) from compute_collection_table(as_list = TRUE)
#' @param subset rc_subset
#' @param order_by "metadata" (current order inside a group) or "cds_share"
#' @param cds_share named numeric from megabrowser_cds_share, added as sidebar column CDS_share
#' @return table_obj with attributes row_order_list (named by group), km, clusters,
#' subset_groups (present groups in the selection's display order), subset_colours (named by
#' group), subset_missing (subset runs not in the table, e.g. below minimum counts)
#'
#' Heatmap rows are drawn bottom-up (row_order_list[[1]] is the bottom block, the sidebar follows),
#' so row_order_list holds the groups in reverse display order: the selection's first group is the
#' top block, as in the Select page's group list. Groups without a library in the table are left out.
#' @keywords internal
megabrowser_subset_table <- function(table_obj, subset, order_by = "metadata", cds_share = NULL) {
  tab <- table_obj$table
  membership <- rc_subset_table(subset)
  cols <- colnames(tab)[colnames(tab) %in% membership$Run]
  if (!length(cols)) stop("None of the subset's libraries pass the megabrowser filters for this region")
  group <- membership$group[match(cols, membership$Run)]
  present <- levels(group)[levels(group) %in% as.character(group)]
  bottom_up <- rev(present)
  out <- subset_collection_columns(tab, cols)
  share <- if (is.null(cds_share)) NULL else cds_share[cols]
  orders <- lapply(bottom_up, function(g) {
    idx <- which(group == g)
    if (identical(order_by, "cds_share") && !is.null(share)) idx[order(share[idx], na.last = TRUE)] else idx
  })
  names(orders) <- bottom_up
  attr(out, "row_order_list") <- orders
  attr(out, "km") <- list(cluster = match(as.character(group), bottom_up))
  attr(out, "clusters") <- length(present)
  attr(out, "subset_groups") <- present
  attr(out, "subset_colours") <- rc_subset_group_colours(subset)[present]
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
  # Without raw counts the display values are back-transformed; z-scores are not proportional to
  # counts (and carry no log), so they cannot be turned into shares: keep the table unchanged.
  if (!usable && identical(attr(table, "normalization"), "zscore")) return(table)
  x <- if (usable) counts[, colnames(table), drop = FALSE] else expm1(as.matrix(table))
  z <- libmatrix_relative_log2(x, orders[[reference]], libraries_as = "cols", cap_quantile = cap_quantile)
  cap <- attr(z, "cap")
  attr(z, "cap") <- NULL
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
  display <- attr(table, "subset_groups")  # selection order (row_order_list is bottom-up)
  if (!is.null(display) && setequal(display, names(orders))) orders <- orders[display]
  means <- libmatrix_group_means(as.matrix(table), orders, libraries_as = "cols")
  data.table::data.table(position = ((seq_len(nrow(means)) - 1L) * megabrowser_table_ratio(table)) + 1L,
                         group = rep(colnames(means), each = nrow(means)), value = as.vector(means))
}

#' Plotly top track with one mean line per subset group (SVG scatter: few points, phone safe)
#' @param colours named group colours of the selection (rc_subset_group_colours()) or NULL
#' @keywords internal
megabrowser_group_profile_plot <- function(profiles, x_range, colours = NULL) {
  colors <- libmatrix_group_colors(unique(profiles$group), colours)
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

#' Median CDS share per group and its difference to the reference group, paired within study
#'
#' `difference_vs_reference` is the difference of library medians (descriptive). Libraries of one
#' study are not independent, so the test is made over studies: for each study with libraries in
#' both the group and the reference, the difference of the two medians; `study_difference` is the
#' median of these per-study differences, `p_vs_reference` a Wilcoxon signed-rank test over the
#' studies (only from 6 paired studies), corrected for the number of groups (Benjamini-Hochberg).
#' Without study ids or with fewer paired studies no P value is given.
#' @param share named numeric (megabrowser_cds_share), names = Run
#' @param groups named list of Run ids (display order)
#' @param study named character (Run -> study) or NULL
#' @return data.frame(group, libraries, median_cds_share, difference_vs_reference, paired_studies,
#' study_difference, p_vs_reference, p_adjusted_BH, reference)
#' @keywords internal
megabrowser_cds_share_stats <- function(share, groups, reference = names(groups)[1], study = NULL) {
  values <- lapply(groups, function(runs) stats::na.omit(share[intersect(runs, names(share))]))
  ref <- values[[reference]]
  paired <- lapply(names(values), function(g) {
    if (identical(g, reference) || is.null(study)) return(list(Paired_studies = if (is.null(study)) NA_integer_ else 0L, Study_difference = NA_real_, P = NA_real_))
    megabrowser_paired_study_test(as.numeric(values[[g]]), as.numeric(ref), study[names(values[[g]])], study[names(ref)])
  })
  p <- vapply(paired, `[[`, numeric(1), "P")
  med <- vapply(values, function(v) if (length(v)) stats::median(v) else NA_real_, numeric(1))
  difference <- med - med[[reference]]
  difference[names(values) == reference] <- NA_real_
  n_paired <- vapply(paired, function(x) as.integer(x$Paired_studies), integer(1))
  n_paired[names(values) == reference] <- NA_integer_
  data.frame(group = names(values), libraries = lengths(values), median_cds_share = med,
             difference_vs_reference = difference,
             paired_studies = n_paired,
             study_difference = vapply(paired, `[[`, numeric(1), "Study_difference"),
             p_vs_reference = signif(p, 3), p_adjusted_BH = signif(stats::p.adjust(p, "BH"), 3),
             reference = reference, row.names = NULL)
}

#' Box plot of the CDS share per group (SVG, one point per library)
#' @keywords internal
megabrowser_cds_share_plot <- function(share, groups, colours = NULL) {
  d <- data.table::rbindlist(lapply(names(groups), function(g) {
    runs <- intersect(groups[[g]], names(share))
    data.table::data.table(Run = runs, group = g, share = share[runs])
  }))
  d[, group := factor(group, levels = names(groups))]
  colors <- libmatrix_group_colors(names(groups), colours)
  plotly::plot_ly(d, x = ~group, y = ~share, color = ~group, colors = unname(colors), type = "box",
                  boxpoints = "all", jitter = 0.4, pointpos = 0, text = ~Run,
                  hovertemplate = "%{text}<br>CDS share %{y:.2f}<extra></extra>") |>
    plotly::layout(showlegend = FALSE, xaxis = list(title = ""),
                   yaxis = list(title = "CDS share of leader + CDS signal", range = c(0, 1)))
}

#' Frame share per subset group inside the CDS (frame 0 = CDS frame), from raw counts
#' @param counts matrix of raw counts, one row per displayed nt, one column per library
#' @param bounds integer(2) CDS start / end in display nt (megabrowser_cds_bounds)
#' @param groups named list of Run ids (display order)
#' @return data.table from libmatrix_frame_share() or NULL without a CDS
#' @keywords internal
megabrowser_group_frame_share <- function(counts, bounds, groups) {
  if (is.null(bounds) || bounds[2] > nrow(counts)) return(NULL)
  runs <- unlist(groups, use.names = FALSE)
  runs_in <- runs[runs %in% colnames(counts)]
  m <- t(counts[bounds[1]:bounds[2], runs_in, drop = FALSE])
  colnames(m) <- as.character(seq_len(ncol(m)) - 1L)
  group <- factor(rep(names(groups), lengths(groups)), levels = names(groups))[runs %in% colnames(counts)]
  libmatrix_frame_share(m, group, c(0L, ncol(m) - 1L))
}

#' Library (Run) of a click on the uncollapsed megabrowser heatmap, NULL for collapsed views
#' @param event plotly click event data (y = display row)
#' @param table display table (positions x libraries with row_order_list)
#' @keywords internal
megabrowser_clicked_library <- function(event, table) {
  if (isTRUE(attr(table, "collapsed_clusters")) || isTRUE(attr(table, "collapsed_translons"))) return(NULL)
  y <- suppressWarnings(as.numeric(event$y))
  if (length(y) != 1L || !is.finite(y)) return(NULL)
  orders <- unlist(attr(table, "row_order_list"), use.names = FALSE)
  stretch <- megabrowser_table_stretch(table)   # stretched rank axis: axis coordinate -> row
  if (!is.null(stretch)) y <- stretch$inverse(y)
  row <- floor(y + 0.5)
  if (row < 1L || row > length(orders)) return(NULL)
  colnames(table)[orders[row]]
}

#' Gene label and transcript of a single-locus request, resolved against the gene list
#' @param request rc_view_request (level single_locus)
#' @param gene_name_list data.table(value = transcript id, label = gene)
#' @return list(gene, tx) or NULL when the locus is not a known transcript / gene
#' @keywords internal
megabrowser_request_locus <- function(request, gene_name_list) {
  id <- request$locus$id
  hit <- match(id, gene_name_list$value)
  if (!is.na(hit)) return(list(gene = gene_name_list$label[hit], tx = id))
  hit <- match(id, gene_name_list$label)
  if (!is.na(hit)) return(list(gene = id, tx = gene_name_list$value[hit]))
  # a gene symbol ("ATF4", case-insensitive) or a bare gene id ("ENSG00000128272") of a link: as the gene search
  hit <- locus_resolve_gene(id, gene_name_list)
  if (!is.null(hit)) return(list(gene = hit$gene, tx = hit$tx))
  NULL
}

#' Megabrowser settings of the paper's Methods ("Megabrowser stratified by condition", Fig. 2D)
#'
#' 12-nt bins, leader + CDS displayed (so the minimum-count filter applies to leader + CDS),
#' libraries with >= 100 P-sites there, share of the displayed region per bin; the relative colour
#' (megabrowser_relative_to_reference) uses share per bin with pseudo-share 1 / number of bins and
#' caps at the 98th percentile of |log2|.
#' @return list(kmer, region_type, min_count, normalization, cap_quantile)
#' @keywords internal
megabrowser_paper_preset <- function() {
  list(kmer = 12L, region_type = "leader+cds", min_count = 100L, normalization = "region_share",
       cap_quantile = 0.98)
}

#' Minimum reads per library of a Heatmap share link (`min_reads=`), NULL when absent or invalid (QA-08)
#' @param r rc_view_request
#' @return numeric(1) >= 0 or NULL
#' @keywords internal
megabrowser_request_min_reads <- function(r) {
  v <- suppressWarnings(as.numeric(rc_view_request_setting(r, "min_reads")))
  if (length(v) == 1L && !is.na(v) && v >= 0) v else NULL
}

#' Share-link setting of the Heatmap's minimum reads per library: only a non-default value (UI default 100; QA-08)
#' @param min_count input value of the Heatmap
#' @param preset NULL or a megabrowser_share_preset() id
#' @return list(min_reads = ) or empty list
#' @keywords internal
megabrowser_share_settings <- function(min_count, preset = NULL) {
  out <- if (is.null(preset)) list() else list(preset = preset)  # QA7-F6-A: versioned paper preset id
  v <- suppressWarnings(as.numeric(min_count))
  if (length(v) != 1L || is.na(v) || v < 0 || v == 100) return(out)
  c(list(min_reads = format(v, scientific = FALSE, trim = TRUE)), out)
}
