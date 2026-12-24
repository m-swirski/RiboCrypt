allsamples_metadata_clustering <- function(table, enrichment_test_on = "Cluster",
                                           numeric_bins = 5, compute_stats = TRUE) {

  print("Starting metabrowser clustering info")
  time_before <- Sys.time()
  meta <- megabrowser_sample_metadata(table, enrichment_test_on, numeric_bins)
  enrich_dt <- if (compute_stats) allsamples_meta_stats(meta) else NULL
  timer_done_nice_print("-- metabrowser clustering info done: ", time_before)
  # Show it reversed
  meta <- meta[.N:1]
  meta[, index := .I]
  return(list(meta = meta, enrich_dt = enrich_dt))
}

allsamples_sidebar <- function(meta) {
  time_before <- Sys.time()
  gg <- allsamples_sidebar_ggproto(meta)
  columns_to_drop <- c("order", "index", "cluster", attr(meta, "xlab"))
  other_columns <- meta[, !(colnames(meta) %in% columns_to_drop), with = FALSE]
  plot_list <- lapply(other_columns, function(column) {
    if (is.numeric(column)) {
      ggplotly(gg + geom_line(aes(y = column, x = rev(index), fill = NULL)) +
                 coord_flip(), tooltip="text")
    } else {
      ggplotly(gg + geom_raster(aes(fill = column)), tooltip="text")
    }
  })

  res <- subplot(plot_list, nrows = 1) %>% plotly::config(displayModeBar = FALSE)
  timer_done_nice_print("-- metabrowser sidebar done: ", time_before)
  return(res)
}


allsamples_sidebar_plotly_full <- function(meta, templates = NULL, group_colours = NULL) {
  time_before <- Sys.time()

  stopifnot(is.data.table(meta))
  stopifnot(all(c("index", "grouping") %in% names(meta)))
  columns_to_drop <- c("Run","order", "index", "cluster", attr(meta, "xlab"))
  cols <- setdiff(names(meta), columns_to_drop)
  y <- meta[["index"]]

  plot_list <- vector("list", length(cols))
  names(plot_list) <- cols
  for (j in seq_along(cols)) {
    col <- cols[j]
    xj  <- meta[[col]]
    hover_text <- as.character(xj)  # hover text only
    if (is.numeric(xj)) {
      # thin track line; hover shows grouping
      if (inherits(templates$allsamples_sidebar_numeric_plotly, "plotly")) {
        plot_list[[j]] <- templates$allsamples_sidebar_numeric_plotly
        plot_list[[j]]$x$data[[1]]$x <- xj
        plot_list[[j]]$x$data[[1]]$y <- y
        plot_list[[j]]$x$data[[1]]$text <- hover_text
        if (length(plot_list[[j]]$x$attrs) >= 1) {
          plot_list[[j]]$x$attrs[[1]]$x <- xj
          plot_list[[j]]$x$attrs[[1]]$y <- y
          plot_list[[j]]$x$attrs[[1]]$text <- hover_text
        }
      } else {
        plot_list[[j]] <- plot_ly(
          x = xj, y = y,
          type = "scatter", mode = "lines",
          hoverinfo = "text", text = hover_text,
          line = list(width = 1), showlegend = FALSE,
          source = "mb_sidebar"
        ) %>%
          layout(
            margin = list(l = 0, r = 0, t = 0, b = 0),
            paper_bgcolor = "rgba(0,0,0,0)",
            plot_bgcolor  = "rgba(0,0,0,0)",
            xaxis = list(showticklabels = FALSE, ticks = "", showgrid = FALSE, zeroline = FALSE, title = NULL,
                         rangeslider = list(visible = FALSE)),
            yaxis = list(showticklabels = FALSE, ticks = "", showgrid = FALSE, zeroline = FALSE, title = NULL)
          )
      }
    } else {
      # categorical track as 1-col heatmap; hover shows grouping
      f <- factor(xj, exclude = NULL)
      z <- matrix(as.integer(f), ncol = 1)
      if (inherits(templates$allsamples_sidebar_categorical_plotly, "plotly")) {
        plot_list[[j]] <- templates$allsamples_sidebar_categorical_plotly
        plot_list[[j]]$x$data[[1]]$x <- 1
        plot_list[[j]]$x$data[[1]]$y <- y
        plot_list[[j]]$x$data[[1]]$z <- z
        plot_list[[j]]$x$data[[1]]$text <- matrix(hover_text, ncol = 1)
        plot_list[[j]]$x$data[[1]]$zmin <- NULL
        plot_list[[j]]$x$data[[1]]$zmax <- NULL
        plot_list[[j]]$x$data[[1]]$zauto <- NULL
        plot_list[[j]]$x$data[[1]]$autocolorscale <- NULL
        if (length(plot_list[[j]]$x$attrs) >= 1) {
          plot_list[[j]]$x$attrs[[1]]$x <- 1
          plot_list[[j]]$x$attrs[[1]]$y <- y
          plot_list[[j]]$x$attrs[[1]]$z <- z
          plot_list[[j]]$x$attrs[[1]]$text <- matrix(hover_text, ncol = 1)
          plot_list[[j]]$x$attrs[[1]]$zmin <- NULL
          plot_list[[j]]$x$attrs[[1]]$zmax <- NULL
          plot_list[[j]]$x$attrs[[1]]$zauto <- NULL
        }
      } else {
        plot_list[[j]] <- plot_ly(
          x = 1, y = y, z = z,
          type = "heatmap",
          showscale = FALSE,
          hoverinfo = "text",
          text = matrix(hover_text, ncol = 1),
          source = "mb_sidebar"
        ) %>%
          layout(
            margin = list(l = 0, r = 0, t = 0, b = 0),
            paper_bgcolor = "rgba(0,0,0,0)",
            plot_bgcolor  = "rgba(0,0,0,0)",
            xaxis = list(showticklabels = FALSE, ticks = "", showgrid = FALSE, zeroline = FALSE, title = NULL,
                         rangeslider = list(visible = FALSE)),
            yaxis = list(showticklabels = FALSE, ticks = "", showgrid = FALSE, zeroline = FALSE, title = NULL)
          )
      }
    }
  }
  did_clustering <- "cluster" %in% names(meta) && nrow(meta) > 0L
  subplot_widths <- NULL
  plot_margin <- list(t = 8, b = 8)
  dragmode <- NULL
  if (did_clustering) {
    parts <- allsamples_sidebar_cluster_parts(meta, group_colours)
    cluster_ann <- parts$annotations
    cluster_bars <- parts$shapes

    if (inherits(templates$allsamples_sidebar_cluster_label_plotly, "plotly")) {
      cluster_labels <- templates$allsamples_sidebar_cluster_label_plotly %>%
        plotly::layout(annotations = cluster_ann, shapes = cluster_bars)
    } else {
      cluster_labels <- plotly::plot_ly(
        source = "mb_sidebar",
        x = numeric(0),
        y = numeric(0),
        type = "scatter",
        mode = "markers",
        hoverinfo = "skip",
        showlegend = FALSE
      ) %>%
        plotly::layout(
          margin = list(l = 0, r = 0, t = 0, b = 0),
          paper_bgcolor = "rgba(0,0,0,0)",
          plot_bgcolor = "rgba(0,0,0,0)",
          xaxis = list(showticklabels = FALSE, ticks = "", showgrid = FALSE,
                       zeroline = FALSE, title = NULL, range = c(-1, 1)),
          yaxis = list(showticklabels = FALSE, ticks = "", showgrid = FALSE,
                       zeroline = FALSE, title = NULL),
          annotations = cluster_ann,
          shapes = cluster_bars,
          showlegend = FALSE
        )
    }


    plot_list <- c(list(cluster_labels), plot_list)
    subplot_widths <- c(0.06, rep((0.94 / length(cols)), length(cols)))
    plot_margin$l <- 30
    dragmode <- FALSE
  }
  timer_done_nice_print("-- metabrowser sidebar done: ", time_before)
  res <- subplot(
    plot_list,
    nrows = 1,
    shareY = TRUE,
    titleX = FALSE,
    titleY = FALSE,
    widths = subplot_widths
  ) %>%
    plotly::layout(
    margin = plot_margin,
    dragmode = dragmode,
    yaxis = list(
      autorange = FALSE,
      range = c(max(y) + 0.5, min(y) - 0.5),
      showticklabels = FALSE,
      ticks = "",
      showgrid = FALSE,
      zeroline = FALSE,
      title = NULL
    ),
    xaxis = list(
      showticklabels = FALSE,
      ticks = "",
      showgrid = FALSE,
      zeroline = FALSE,
      title = NULL
    )
  ) %>%
    plotly::config(displayModeBar = FALSE)
  plotly::event_register(res, "plotly_clickannotation")
}


# ---- fast sidebar: finished widget, data patched into a cached skeleton ------------------------------
# allsamples_sidebar_plotly_full() assembles ~14 template plots with plotly::subplot() and plotly renders (rebuilds) the
# result again on every output: ~190 ms server time for the 6.8k-row human heatmap, almost all of it spent on structure
# that only depends on the column types (trace order and colours, axis domains, colour scales), not on the data.
# The structure is built once per column signature with the full code path (on two rows) and stored as a finished widget
# (class rc_prebuilt_plotly: plotly_build() returns it unchanged); a call only patches the data of each trace and the
# row dependent layout (y range, group labels, group bars). Output is identical to the full path (tests).
.rc_sidebar_skeleton <- new.env(parent = emptyenv())

#' Group labels and colour bars of the sidebar's label column (shared by the full and the fast path)
#' @noRd
allsamples_sidebar_cluster_parts <- function(meta, group_colours) {
  centers <- meta[, .(y_center = (min(index) + max(index)) / 2), by = cluster][order(cluster)]
  centers[, cluster_idx := seq_len(.N)]
  centre_colour <- if (length(group_colours)) unname(group_colours[as.character(centers$cluster)]) else rep(NA_character_, nrow(centers))
  n_rows <- max(meta$index)
  block <- meta[, .(n = .N), by = cluster]
  weight <- block$n[match(centers$cluster, block$cluster)]
  placed <- rc_declutter_axis_labels(centers$y_center, as.character(centers$cluster),
                                     size = (nchar(as.character(centers$cluster)) * 7 + 6) * n_rows / 500,
                                     weight = weight, style = "count")
  head_idx <- match(placed$pos, centers$y_center)
  cluster_ann <- lapply(seq_len(nrow(placed)), function(k) {
    i <- head_idx[k]
    list(xref = "x", yref = "y", x = 0, y = centers$y_center[i], text = placed$label[k], hovertext = placed$hover[k],
         showarrow = FALSE, textangle = -90, xanchor = "right", yanchor = "middle",
         font = list(size = 12, color = if (is.na(centre_colour[i])) "black" else centre_colour[i]), captureevents = TRUE)
  })
  cluster_bars <- NULL
  if (any(!is.na(centre_colour))) {
    span <- meta[, .(y0 = min(index) - 0.5, y1 = max(index) + 0.5), by = cluster]
    bar_colour <- unname(group_colours[as.character(span$cluster)])
    keep <- which(!is.na(bar_colour))
    cluster_bars <- lapply(keep, function(i) list(
      type = "rect", xref = "x", yref = "y", x0 = 0.25, x1 = 0.85, y0 = span$y0[i], y1 = span$y1[i],
      fillcolor = bar_colour[i], line = list(width = 0), layer = "above"))
  }
  list(annotations = cluster_ann, shapes = cluster_bars)
}

#' @export
plotly_build.rc_prebuilt_plotly <- function(p, registerFrames = TRUE) {
  pending <- length(p$x$layoutAttrs) > 0L ||
    !all(vapply(p$x$attrs %||% list(), inherits, logical(1), what = "plotly_eval"))
  if (!pending) return(p)
  class(p) <- setdiff(class(p), "rc_prebuilt_plotly")   # a later layout() / add_trace() / style(): full build
  plotly::plotly_build(p, registerFrames = registerFrames)
}

#' Sidebar of the MegaBrowser heatmap (one track per metadata column, group labels left)
#' @param meta data.table of the displayed libraries (index, grouping, cluster, metadata columns)
#' @param templates shared plot templates (rc_parameter_setup); without them the full path runs
#' @param group_colours named colours of the selection groups
#' @return plotly widget; a finished one (class rc_prebuilt_plotly) on the fast path
#' @noRd
allsamples_sidebar_plotly <- function(meta, templates = NULL, group_colours = NULL) {
  stopifnot(is.data.table(meta))
  stopifnot(all(c("index", "grouping") %in% names(meta)))
  did_clustering <- "cluster" %in% names(meta) && nrow(meta) > 0L
  templated <- inherits(templates$allsamples_sidebar_numeric_plotly, "plotly") &&
    inherits(templates$allsamples_sidebar_categorical_plotly, "plotly") &&
    (!did_clustering || inherits(templates$allsamples_sidebar_cluster_label_plotly, "plotly"))
  if (!templated || nrow(meta) < 2L || !isTRUE(getOption("RiboCrypt.fast_sidebar", TRUE)))
    return(allsamples_sidebar_plotly_full(meta, templates, group_colours))
  time_before <- Sys.time()
  cols <- setdiff(names(meta), c("Run", "order", "index", "cluster", attr(meta, "xlab")))
  numeric_col <- vapply(cols, function(col) is.numeric(meta[[col]]), logical(1))
  key <- paste0(did_clustering, ":", paste0(ifelse(numeric_col, "n", "c"), collapse = ""))
  skeleton <- .rc_sidebar_skeleton[[key]]
  if (is.null(skeleton)) {
    small <- data.table::copy(meta[c(1L, nrow(meta))])
    data.table::set(small, j = "index", value = 1:2)
    if (did_clustering) data.table::set(small, j = "cluster", value = c(1, 2))
    data.table::setattr(small, "xlab", attr(meta, "xlab"))
    built <- plotly::plotly_build(allsamples_sidebar_plotly_full(small, templates, NULL))
    built$x[c("attrs", "visdat", "cur_data")] <- NULL
    class(built) <- c("rc_prebuilt_plotly", class(built))
    skeleton <- .rc_sidebar_skeleton[[key]] <- built
  }
  out <- skeleton
  y <- meta[["index"]]
  offset <- as.integer(did_clustering)
  for (j in seq_along(cols)) {
    xj <- meta[[cols[j]]]
    hover_text <- as.character(xj)
    trace <- out$x$data[[j + offset]]
    if (numeric_col[j]) {
      trace$x <- xj
      trace$y <- y
      trace$text <- hover_text
    } else {
      trace$y <- y
      trace$z <- matrix(as.integer(factor(xj, exclude = NULL)), ncol = 1)
      trace$text <- matrix(hover_text, ncol = 1)
    }
    out$x$data[[j + offset]] <- trace
  }
  out$x$layout$yaxis$range <- c(max(y) + 0.5, min(y) - 0.5)
  if (did_clustering) {
    parts <- allsamples_sidebar_cluster_parts(meta, group_colours)
    out$x$layout$annotations <- parts$annotations
    out$x$layout$shapes <- if (is.null(parts$shapes)) list() else parts$shapes  # the full path sends [] when no bars
  }
  timer_done_nice_print("-- metabrowser sidebar done: ", time_before)
  out
}


allsamples_sidebar_ggproto <- function(meta) {
  ggplot(meta, aes(y = rev(index), x = factor(1), fill = grouping)) +
    theme_void() +
    labs(x = NULL, y = NULL, title = NULL) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    theme(panel.background = element_rect(fill = "transparent", colour = NA),
          plot.background = element_rect(fill = "transparent", colour = NA),
          panel.grid = element_blank(),
          panel.border = element_blank(),
          plot.margin = unit(c(0, 0, 0, 0), "cm"),
          legend.position = "none")
}


#' Enrichment table of the Statistics tab
#'
#' With clusters: one row per metadata term x cluster with the study-aware statistic
#' (megabrowser_study_enrichment); rows with BH < 0.05 are highlighted, unsupported rows are grey.
#' Without clusters: library counts per term.
#' @keywords internal
allsamples_meta_stats_shiny <- function(dt) {
  cells <- attr(dt, "cells")
  if (is.null(cells)) return(rc_table(dt))
  show <- data.table::copy(cells)
  show[, Supported := ifelse(Supported, "yes", "no")]
  data.table::setnames(show, c("Libraries_term", "Studies_term", "Largest_study_pct", "Share_term_pct", "Share_other_pct", "Difference_pp"),
                       c("Libraries of term", "Studies of term", "Largest study (% of cell)", "Share, term (%)", "Share, other terms (%)", "Difference (pp)"))
  group <- attr(dt, "group_label") %||% "Cluster"
  data.table::setnames(show, "Cluster", group)
  pct <- c("Largest study (% of cell)", "Share, term (%)", "Share, other terms (%)", "Difference (pp)")
  for (col in intersect(pct, names(show))) data.table::set(show, j = col, value = round(show[[col]], 1))
  # highlight from the unrounded BH (rc_table rounds the shown value): hidden last column
  show[, bh_significant := as.integer(!is.na(BH) & BH < 0.05)]
  rc_table(show, filter = "top", page_length = 25L, digits = 2L,
           caption = megabrowser_enrichment_caption(group),
           options = list(order = list(list(10, "asc")),
                          columnDefs = list(list(targets = ncol(show) - 1L, visible = FALSE, searchable = FALSE)))) %>%
    DT::formatStyle("bh_significant", target = "row", backgroundColor = DT::styleEqual(1L, "#fff7d6")) %>%
    DT::formatStyle("Supported", target = "row", color = DT::styleEqual("no", "#9aa7a5"))
}

#' One-sentence method of the enrichment statistic (plot subtitle, table caption)
#' @keywords internal
megabrowser_enrichment_caption <- function(group = "Cluster") {
  n <- megabrowser_min_studies()
  sprintf(paste0("Unit = study: for each study, the share of its libraries of a term that fall in a %s. ",
                 "Difference = mean share over the term's studies minus mean share over studies of other terms (percentage points). ",
                 "P: Wilcoxon rank-sum over studies, BH over all tested cells; no P and grey when fewer than %d studies."),
          tolower(group), n)
}

allsamples_meta_stats <- function(meta, attr_xlab = attr(meta, "xlab"), attr_ylab = attr(meta, "ylab")) {
  time_before <- Sys.time()
  print("Starting metabrowser statistics")
  res <- copy(meta)
  if (!is.null(res$index)) res[, index := NULL]
  if ("grouping_numeric_bins" %in% colnames(res)) {
    res[, grouping := grouping_numeric_bins]
  }
  res[, grouping := as.character(grouping)]

  clustering_was_done <- !is.null(res$cluster)
  study_table <- cells <- NULL
  if (clustering_was_done) {
    concat_table <- table(res$grouping, res$cluster)
    run_ids <- attr(meta, "runIDs")
    study_table <- megabrowser_enrichment_studies(res, run_ids, concat_table)
    study <- if (!is.null(study_table)) as.character(run_ids$BioProject[match(res$Run, run_ids$Run)]) else NULL
    cluster <- if (is.factor(res$cluster)) factor(res$cluster, levels = colnames(concat_table)) else
      factor(as.character(res$cluster), levels = colnames(concat_table))
    cells <- megabrowser_study_enrichment(res$grouping, cluster, study, megabrowser_min_studies())
    res <- matrix(cells$Difference_pp[match(paste(rep(rownames(concat_table), ncol(concat_table)), rep(colnames(concat_table), each = nrow(concat_table)), sep = "\r"),
                                            paste(cells$Term, cells$Cluster, sep = "\r"))],
                  nrow(concat_table), ncol(concat_table), dimnames = dimnames(concat_table))
    res[is.na(res)] <- 0
    tooltipe <- "Difference (pp): "
  } else {
    concat_table <- table(res$grouping)
    res <- matrix(concat_table, ncol = 1)
    rownames(res) <- names(concat_table)
    colnames(res) <- "counts"
    tooltipe <- "Counts: "
  }
  res <- as.data.frame.matrix(res)
  attr(res, "xlab") <- attr_xlab
  attr(res, "ylab") <- attr_ylab
  attr(res, "tooltip") <- tooltipe
  attr(res, "concat_table") <- concat_table
  attr(res, "study_table") <- study_table
  attr(res, "cells") <- cells
  attr(res, "group_label") <- if (is.factor(meta$cluster)) "Group" else "Cluster"

  timer_done_nice_print("-- metabrowser statistics done: ", time_before)
  return(res)
}

#' Studies behind each cell of the enrichment table
#'
#' The enrichment counts libraries, and the libraries of one study are not independent (same
#' cells, protocol and batch), so a bar can rest on a single study. This counts the distinct
#' studies (BioProjects) per metadata term x cluster, shown next to the library counts.
#' @param res data.table with Run, grouping and cluster (as tabulated)
#' @param run_ids data.table(Run, BioProject) or NULL
#' @param concat_table the library count table (its dimnames give the layout)
#' @return integer table of the same shape, or NULL without study ids
#' @keywords internal
megabrowser_enrichment_studies <- function(res, run_ids, concat_table) {
  if (is.null(run_ids) || !all(c("Run", "BioProject") %in% names(run_ids)) || is.null(res$Run)) return(NULL)
  study <- as.character(run_ids$BioProject[match(res$Run, run_ids$Run)])
  if (all(is.na(study))) return(NULL)
  cells <- unique(data.frame(study = study, grouping = as.character(res$grouping), cluster = as.character(res$cluster))[!is.na(study), ])
  table(factor(cells$grouping, levels = rownames(concat_table)), factor(cells$cluster, levels = colnames(concat_table)))
}

#' Axis title of the enrichment bars: what the number is and what it counts
#' @keywords internal
megabrowser_enrichment_axis_title <- function(with_studies = TRUE)
  if (with_studies) "Share of a study's libraries in the cluster:<br>term minus other terms (percentage points)" else
    "Share of libraries in the cluster:<br>term minus other terms (pp; no study ids, no test)"

#' Bars of the cluster x metadata enrichment (study-aware effect size) or of library counts
#'
#' Enrichment view: one bar per term x cluster = difference in percentage points
#' (megabrowser_study_enrichment). Cluster colour when the cell is supported by enough studies,
#' grey otherwise; a black outline marks BH < 0.05. Hover: studies, libraries, largest-study share,
#' P and BH. There is no fixed significance line.
#' @param enrich data.frame from allsamples_meta_stats()
#' @keywords internal
allsamples_enrich_bar_plotly <- function(enrich) {
  stopifnot(!is.null(enrich))
  time_before <- Sys.time()

  enrich_dt <- data.table::as.data.table(enrich, keep.rownames = TRUE)
  enrich_dt <- suppressWarnings(data.table::melt(enrich_dt, id.vars = "rn"))
  enrich_dt[, variable := factor(as.character(variable), levels = unique(as.character(variable)))]
  enrich_dt[, N := as.data.table(attr(enrich, "concat_table"))$N]
  enrich_dt[, N_total := sum(N), by = rn]
  cells <- attr(enrich, "cells")
  did_enrichment_test <- all(as.character(enrich_dt$variable) != "counts")
  has_studies <- FALSE
  if (did_enrichment_test && !is.null(cells)) {
    hit <- match(paste(enrich_dt$rn, enrich_dt$variable, sep = "\r"), paste(cells$Term, cells$Cluster, sep = "\r"))
    for (column in c("Studies", "Studies_term", "Largest_study_pct", "Share_term_pct", "Share_other_pct", "P", "BH", "Supported"))
      data.table::set(enrich_dt, j = column, value = cells[[column]][hit])
    has_studies <- any(!is.na(enrich_dt$Studies_term))
  }
  enrich_dt <- enrich_dt[rn != "", ]
  tip_prefix <- attr(enrich, "tooltip")
  if (is.null(tip_prefix)) tip_prefix <- ""

  xlab_attr <- attr(enrich, "xlab")
  if (is.null(xlab_attr)) xlab_attr <- "Category"

  ylab_attr <- attr(enrich, "ylab")
  if (is.null(ylab_attr)) ylab_attr <- "Value"
  # "Enrichment" alone does not say what is plotted: name the statistic and its unit of counting.
  if (did_enrichment_test) ylab_attr <- megabrowser_enrichment_axis_title(has_studies)
  group_word <- attr(enrich, "group_label") %||% "Cluster"
  min_studies <- megabrowser_min_studies()

  enrich_dt[, tooltip_text := paste0(
    "Category : ", rn, "<br>",
    tip_prefix, round(value, 1), "<br>",
    if (did_enrichment_test) {
      paste0(group_word, ": ", as.character(variable), "<br>",
             "Samples: ", N, "/", N_total,
             if (has_studies) paste0(
               "<br>Studies: ", Studies, "/", Studies_term, ifelse(Studies_term < min_studies, sprintf(" (fewer than %d: not tested)", min_studies), ""),
               ifelse(is.na(Largest_study_pct), "", sprintf("<br>Largest study: %.0f %% of these samples", Largest_study_pct)),
               sprintf("<br>Mean share per study: %.1f %% vs %.1f %% (other terms)", Share_term_pct, Share_other_pct),
               ifelse(is.na(P), "", paste0("<br>P (Wilcoxon over studies): ", signif(P, 2), "; BH: ", signif(BH, 2)))) else
                 "<br>No study ids: descriptive only")
    } else {
      ""
    }
  )]

  if (did_enrichment_test) {
    levels_k <- levels(enrich_dt$variable)
    set2 <- c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3")
    palette <- stats::setNames(if (length(levels_k) <= 7L) set2[seq_along(levels_k)] else
      grDevices::colorRampPalette(set2[1:7])(length(levels_k)), levels_k)
    enrich_dt[, supported := if (has_studies) Supported %in% TRUE else FALSE]
    enrich_dt[, bar_line := ifelse(supported & !is.na(BH) & BH < 0.05, 2, 0)]
    p <- plotly::plot_ly(source = "mb_enrich")
    for (k in levels_k) {
      # two traces per cluster in one bar slot (offsetgroup): supported cells in the cluster colour
      # (legend entry), cells resting on too few studies in grey
      for (ok in c(TRUE, FALSE)) {
        d <- enrich_dt[variable == k & supported == ok]
        if (!nrow(d) && !ok) next
        # no supported cell in this cluster: keep its legend entry with an empty bar
        if (!nrow(d)) d <- enrich_dt[variable == k][1][, `:=`(value = 0, bar_line = 0, tooltip_text = "")]
        p <- plotly::add_trace(p, x = d$rn, y = d$value, type = "bar", name = k,
                               customdata = as.character(d$variable), text = d$tooltip_text, hoverinfo = "text",
                               textposition = "none", legendgroup = k, offsetgroup = k, showlegend = ok,
                               marker = list(color = if (ok) palette[[k]] else "#d0d0d0",
                                             line = list(color = "#000000", width = d$bar_line)))
      }
    }
    note <- if (has_studies) sprintf("Unit = study. Colour: at least %d studies; grey: fewer (not tested). Black outline: BH < 0.05 (Wilcoxon over studies, BH over all tested cells).", min_studies) else
      "No study ids for these libraries: pooled library shares, no test."
    p <- plotly::layout(p, annotations = list(list(text = note, xref = "paper", yref = "paper", x = 0, y = 1.08,
                                                   xanchor = "left", yanchor = "bottom", showarrow = FALSE,
                                                   font = list(size = 12, color = "#555555"))),
                        margin = list(t = 60))
  } else {
    p <- plotly::plot_ly(
      data = enrich_dt, x = ~rn, y = ~value, color = ~variable, customdata = ~as.character(variable),
      source = "mb_enrich", colors = "Set2", type = "bar", text = ~tooltip_text, hoverinfo = "text", textposition = "none")
  }
  p <- p %>%
    plotly::layout(
      barmode = "group",
      xaxis = list(
        title = xlab_attr,
        tickangle = 45,
        titlefont = list(size = if (did_enrichment_test) 20 else 30),
        tickfont  = list(size = 20),
        categoryorder = "array", categoryarray = unique(enrich_dt$rn)
      ),
      yaxis = list(
        title = ylab_attr,
        titlefont = list(size = if (did_enrichment_test) 16 else 30),
        tickfont  = list(size = 20),
        zeroline = TRUE
      ),
      legend = list(
        title = list(text = group_word, font = list(size = 22)),
        font  = list(size = 15)
      )
    )
  p <- suppressWarnings(plotly::plotly_build(p))
  timer_done_nice_print("-- metabrowser enrichment plot done: ", time_before)
  plotly::event_register(p, "plotly_click")
}


allsamples_meta_table <- function(meta_and_clusters) {
  res <- merge.data.table(attr(meta_and_clusters$meta, "runIDs"),
                          suppressWarnings(copy(meta_and_clusters$meta)[, c("index", "order") := NULL]),
                          by = "Run", sort = FALSE)
  if ("cluster" %in% names(res)) {
    res[, cluster := as.character(cluster)]
  }
  if ("Cluster" %in% names(res)) {
    res[, Cluster := as.character(Cluster)]
  }
  res
}
allsamplesSidebarNumericPlotlyTemplate <- function() {
  plotly::plot_ly(
    x = 1,
    y = 1,
    type = "scatter",
    mode = "lines",
    hoverinfo = "text",
    text = "",
    line = list(width = 1),
    showlegend = FALSE,
    source = "mb_sidebar"
  ) %>%
    plotly::layout(
      margin = list(l = 0, r = 0, t = 0, b = 0),
      paper_bgcolor = "rgba(0,0,0,0)",
      plot_bgcolor  = "rgba(0,0,0,0)",
      xaxis = list(
        showticklabels = FALSE,
        ticks = "",
        showgrid = FALSE,
        zeroline = FALSE,
        title = NULL,
        rangeslider = list(visible = FALSE)
      ),
      yaxis = list(
        showticklabels = FALSE,
        ticks = "",
        showgrid = FALSE,
        zeroline = FALSE,
        title = NULL
      )
    ) %>%
    plotly::plotly_build()
}

allsamplesSidebarCategoricalPlotlyTemplate <- function() {
  plotly::plot_ly(
    x = 1,
    y = 1:2,
    z = matrix(c(1, 2), ncol = 1),
    type = "heatmap",
    showscale = FALSE,
    hoverinfo = "text",
    text = matrix(c("", ""), ncol = 1),
    source = "mb_sidebar"
  ) %>%
    plotly::layout(
      margin = list(l = 0, r = 0, t = 0, b = 0),
      paper_bgcolor = "rgba(0,0,0,0)",
      plot_bgcolor  = "rgba(0,0,0,0)",
      xaxis = list(
        showticklabels = FALSE,
        ticks = "",
        showgrid = FALSE,
        zeroline = FALSE,
        title = NULL,
        rangeslider = list(visible = FALSE)
      ),
      yaxis = list(
        showticklabels = FALSE,
        ticks = "",
        showgrid = FALSE,
        zeroline = FALSE,
        title = NULL
      )
    ) %>%
    plotly::plotly_build()
}

allsamplesSidebarClusterLabelPlotlyTemplate <- function() {
  plotly::plot_ly(
    source = "mb_sidebar",
    x = numeric(0),
    y = numeric(0),
    type = "scatter",
    mode = "markers",
    hoverinfo = "skip",
    showlegend = FALSE
  ) %>%
    plotly::layout(
      margin = list(l = 0, r = 0, t = 0, b = 0),
      paper_bgcolor = "rgba(0,0,0,0)",
      plot_bgcolor = "rgba(0,0,0,0)",
      xaxis = list(
        showticklabels = FALSE,
        ticks = "",
        showgrid = FALSE,
        zeroline = FALSE,
        title = NULL,
        range = c(-1, 1)
      ),
      yaxis = list(
        showticklabels = FALSE,
        ticks = "",
        showgrid = FALSE,
        zeroline = FALSE,
        title = NULL
      ),
      showlegend = FALSE
    ) %>%
    plotly::plotly_build()
}
