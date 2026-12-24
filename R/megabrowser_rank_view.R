# Rank view of the megabrowser heatmap (Single locus > Heatmap > View options), 2026-12-09.
# General display options that together reproduce paper Fig. 6C (ATF4 footprints of every human
# library ranked by an ISR score; paper scripts 06h_fig6_atf4_heatmap_data.R / 06j_fig6_atf4_panel.R):
#  - rank libraries by a numeric metadata or score column (highest on top), split into percentile blocks,
#  - stretched percentile axis: every block gets the same height (breakpoints 50, 90: the top 10% of the
#    libraries get a third of the plot),
#  - fold change against anchors: each library is divided by its own signal in an anchor region, and the
#    colour is the log2 fold change over the per-position median of the reference libraries,
#  - metadata sidebar on the left or right; in the rank view it shows the score, one categorical
#    metadata column (the "Enrichment metadata" choice) and the running median of a region ratio.
# All options are off by default: without them every function here returns its input unchanged.

# ---- option parsing ----------------------------------------------------------------------------

#' Percentile breakpoints of the rank axis: "50,90" -> c(0.5, 0.9)
#' @param x character (numbers in percent separated by comma, semicolon or space) or numeric
#' @return numeric, sorted unique fractions inside (0, 1); numeric(0) for no breakpoint
#' @keywords internal
megabrowser_rank_breaks <- function(x) {
  if (is.null(x) || !length(x)) return(numeric())
  v <- suppressWarnings(as.numeric(unlist(strsplit(paste(x, collapse = ","), "[,; ]+"))))
  sort(unique(v[is.finite(v) & v > 0 & v < 100])) / 100
}

#' Position intervals: "27:282" -> list(c(27, 282)); "186:282;366:582" -> two intervals
#' @param x character, intervals "a:b" (or "a-b") separated by ";"
#' @param n integer, number of intervals required (NULL: any)
#' @return list of integer(2) (start <= end, start >= 1), or NULL when empty or malformed
#' @keywords internal
megabrowser_parse_intervals <- function(x, n = NULL) {
  if (is.null(x) || length(x) != 1L || is.na(x) || !nzchar(trimws(x))) return(NULL)
  parts <- strsplit(trimws(unlist(strsplit(x, ";"))), "[:-]")
  out <- lapply(parts, function(p) suppressWarnings(as.integer(round(as.numeric(trimws(p))))))
  ok <- vapply(out, function(p) length(p) == 2L && !anyNA(p) && p[1] >= 1L && p[2] >= p[1], logical(1))
  if (!length(out) || !all(ok) || (!is.null(n) && length(out) != n)) return(NULL)
  out
}

#' Percentile range of the reference libraries: "0-50" -> c(0, 0.5)
#' @return numeric(2) fractions (lo < hi) or NULL when empty or malformed
#' @keywords internal
megabrowser_parse_percent_range <- function(x) {
  if (is.null(x) || length(x) != 1L || is.na(x) || !nzchar(trimws(x))) return(NULL)
  v <- suppressWarnings(as.numeric(unlist(strsplit(trimws(x), "[:-]"))))
  if (length(v) != 2L || anyNA(v) || v[1] < 0 || v[2] > 100 || v[1] >= v[2]) return(NULL)
  v / 100
}

#' Problems with the View options text / number inputs (QA7 H09-H13)
#'
#' Every input that is ignored, clamped or out of range gets one message that names the value typed and
#' the value actually used, so the plot never silently differs from what the fields say.
#' @param input shiny input (or a list with the same names)
#' @param npos integer, number of positions of the displayed region (NULL: unknown, no bounds check)
#' @return character, one message per problem (empty when all inputs are valid or unused)
#' @keywords internal
megabrowser_rank_issues <- function(input, npos = NULL) {
  out <- character()
  txt <- function(x) if (is.null(x) || length(x) != 1L || is.na(x)) "" else trimws(as.character(x))
  ranked <- !is.null(input$rank_by) && length(input$rank_by) == 1L && nzchar(input$rank_by)
  fc <- isTRUE(input$anchor_fc)
  region <- if (is.null(npos)) "" else sprintf(" (region 1-%d)", as.integer(npos))
  interval <- function(id, label, used, why_ignored) {
    x <- txt(input[[id]])
    if (!nzchar(x)) return(NULL)
    v <- megabrowser_parse_intervals(x, 1L)
    if (is.null(v)) return(sprintf("%s '%s' is not an interval a:b with 1 <= a <= b: %s.", label, x, why_ignored))
    if (!is.null(npos) && v[[1]][2] > npos)
      return(sprintf("%s '%s' lies outside the displayed region%s: %s.", label, x, region, used))
    NULL
  }
  if (ranked) {
    out <- c(out, interval("view_window", "View window", "it is cut at the region end", "the whole region is used"))
    b <- txt(input$rank_breaks)
    if (nzchar(b)) {
      v <- suppressWarnings(as.numeric(unlist(strsplit(b, "[,; ]+"))))
      bad <- !is.finite(v) | v <= 0 | v >= 100
      if (any(bad) || anyDuplicated(v[!bad]) || is.unsorted(v[!bad])) {
        used <- megabrowser_rank_breaks(b) * 100
        out <- c(out, sprintf("Breakpoints '%s' must be ordered, unique percentiles inside 0-100: using %s.", b,
                              if (length(used)) paste(format(used, trim = TRUE), collapse = ",") else "none"))
      }
    }
  }
  if (fc) {
    a <- txt(input$anchor_region)
    if (nzchar(a)) {
      v <- megabrowser_parse_intervals(a, 1L)
      if (is.null(v)) out <- c(out, sprintf("Anchor region '%s' is not an interval a:b with 1 <= a <= b: no anchor is used (whole-region share).", a))
      else if (!is.null(npos) && v[[1]][2] > npos)
        out <- c(out, sprintf("Anchor region '%s' lies outside the displayed region%s: no anchor is used (whole-region share).", a, region))
    }
    r <- txt(input$anchor_rows)
    if (nzchar(r) && is.null(megabrowser_parse_percent_range(r)))
      out <- c(out, sprintf("Reference libraries '%s' must be percentiles a-b with 0 <= a < b <= 100: using all libraries (0-100).", r))
    clip <- suppressWarnings(as.numeric(input$anchor_clip))
    if (length(clip) == 1L && !is.na(clip) && (clip < 1.5 || clip > 64))
      out <- c(out, sprintf("Clip at fold %s is outside 1.5-64: using %s.", format(clip), format(min(max(clip, 1.5), 64))))
  }
  out
}

#' Anchor interval used by the fold change: NULL when it does not lie inside the region (QA7 H12)
#' @keywords internal
megabrowser_anchor_in_region <- function(anchor, npos) {
  if (is.null(anchor) || is.null(npos) || anchor[2] <= npos) anchor else NULL
}

#' Rank view options from the View options inputs
#'
#' @param input shiny input (or a list with the same names)
#' @return list(rank_by, breaks, stretch, fc, anchor, reference, clip, bin, smooth, ratio, window,
#' table_key, fc_key, side_key): rank_by NULL = ranking off, fc FALSE = fold change off. The keys are
#' "" when the respective part is off (cache keys of the default view stay as they were).
#' @keywords internal
megabrowser_rank_options <- function(input) {
  num <- function(x, default, lo, hi) {
    x <- suppressWarnings(as.numeric(x))
    if (length(x) != 1L || !is.finite(x)) default else min(max(x, lo), hi)
  }
  rank_by <- input$rank_by
  if (is.null(rank_by) || length(rank_by) != 1L || !nzchar(rank_by)) rank_by <- NULL
  stretch <- !is.null(rank_by) && isTRUE(input$rank_stretch)
  o <- list(rank_by = rank_by,
            breaks = if (is.null(rank_by)) numeric() else megabrowser_rank_breaks(input$rank_breaks),
            stretch = stretch,
            fc = isTRUE(input$anchor_fc),
            anchor = megabrowser_parse_intervals(input$anchor_region, 1L)[[1]],
            reference = megabrowser_parse_percent_range(input$anchor_rows) %||% c(0, 1),
            clip = num(input$anchor_clip, 4, 1.5, 64),
            bin = as.integer(num(input$anchor_bin, 1, 1, 300)),
            smooth = num(input$rank_smooth, 0, 0, 50) / 100,
            ratio = megabrowser_parse_intervals(input$rank_ratio, 2L),
            window = megabrowser_parse_intervals(input$view_window, 1L)[[1]])
  flat <- function(...) paste(vapply(list(...), function(v) paste(unlist(v), collapse = ","), ""), collapse = "/")
  # layout options (all off by default): ORF model lane on top, dark profile panel, x axis relative to an origin,
  # colour bar below, axis titles, statistics text
  origin <- trimws(as.character(input$x_origin %||% ""))
  origin <- if (length(origin) != 1L || !nzchar(origin)) NULL else if (tolower(origin) == "cds") "cds" else {
    v <- suppressWarnings(as.integer(round(as.numeric(origin)))); if (is.na(v)) NULL else v }
  o$layout <- list(model_top = isTRUE(input$model_top), model_regions = megabrowser_parse_regions(input$model_regions),
                   profile_dark = isTRUE(input$profile_dark), x_origin = origin, colorbar_below = isTRUE(input$colorbar_below),
                   axis_title = isTRUE(input$axis_title), stats = isTRUE(input$rank_stats))
  o$layout$below <- o$layout$model_top || !is.null(origin) || o$layout$colorbar_below   # the space under the heatmap is used
  o$layout_key <- if (!o$layout$below && !o$layout$profile_dark && !o$layout$axis_title && !o$layout$stats) "" else
    flat("layout", o$layout$model_top, names(o$layout$model_regions), o$layout$model_regions, o$layout$profile_dark, origin,
         o$layout$colorbar_below, o$layout$axis_title, o$layout$stats)
  o$window_key <- paste0(if (is.null(o$window)) "" else flat(o$window), o$layout_key)
  o$table_key <- if (is.null(rank_by)) "" else flat("rank", rank_by, o$breaks, o$stretch, o$window)
  o$fc_key <- if (!o$fc) "" else flat("fc", o$anchor, o$reference, o$clip, o$bin, o$smooth, o$window)
  o$side_key <- if (is.null(rank_by)) "" else flat("side", o$ratio, o$layout$stats)
  o
}

#' Key of everything the drawn view reads from the rank view options
#'
#' table_key (ranking, breaks, stretch, window), fc_key (fold change: anchor, reference rows, clip, bin, pooling,
#' window), side_key (region ratio, statistics) and window_key (view window + layout_key) cover every option that is
#' read while it is on; an option that is off is not read. Two option lists with the same key draw the same view.
#' (window_key holds the statistics switch also without ranking, where nothing reads it: not part of this key)
#' @param o list from megabrowser_rank_options()
#' @keywords internal
megabrowser_rank_options_key <- function(o) {
  # layout: as layout_key, without the statistics text (read only by the rank sidebar: side_key)
  l <- o$layout
  layout <- if (is.null(l) || (!isTRUE(l$below) && !isTRUE(l$profile_dark) && !isTRUE(l$axis_title))) "" else
    paste(deparse(l[setdiff(names(l), "stats")]), collapse = "")
  window <- if (is.null(o$window)) "" else paste(o$window, collapse = ",")
  paste(o$table_key %||% "", o$fc_key %||% "", o$side_key %||% "", window, layout, sep = "\r")
}

#' Update the "Enrichment metadata" box (server-side selectize) and remember its choices for this session
#' @param session module session; @param choices named character; @param selected character(1)
#' @keywords internal
megabrowser_update_enrichment <- function(session, choices, selected) {
  # (server-side selectize updates empty the box for a moment: callers skip an update that changes nothing)
  session$userData[[paste0("rc_mb_enrichment_choices:", session$ns("enrichment_metadata"))]] <- choices
  shiny::updateSelectizeInput(session, "enrichment_metadata", choices = choices, selected = selected, server = TRUE)
}

#' Were these choices the last ones sent to the "Enrichment metadata" box of this session?
#' @keywords internal
megabrowser_enrichment_choices_sent <- function(session, choices) {
  identical(session$userData[[paste0("rc_mb_enrichment_choices:", session$ns("enrichment_metadata"))]], choices)
}

#' Rank view options that change only when the drawn view changes
#'
#' The View options drawer has ~20 inputs. Editing one that is off (e.g. the fold-change clip while fold change is
#' off) used to invalidate the whole heatmap chain (table -> display_table -> plot_object -> heatmap, sidebar and top
#' track re-sent with purge + newPlot, ~0.7 MB and 1-2 s for all human libraries) although every cache key was
#' unchanged. The returned reactiveVal is set only when megabrowser_rank_options_key() changes.
#' @param options reactive returning megabrowser_rank_options()
#' @return reactiveVal (read it like a reactive)
#' @keywords internal
megabrowser_stable_rank_options <- function(options) {
  stable <- shiny::reactiveVal(shiny::isolate(options()))
  shiny::observe({
    o <- options()
    if (!identical(megabrowser_rank_options_key(o), megabrowser_rank_options_key(shiny::isolate(stable())))) stable(o)
  }, priority = 100)
  stable
}

# ---- per-library score columns --------------------------------------------------------------------

#' Display labels of known score columns (others are shown by their column name)
#' @keywords internal
megabrowser_score_label <- function(column) {
  known <- c(ISR_noATF4 = "ISR score", ISR_stressor = "Known stress", score_ISR = "ISR score (with ATF4)",
             score_TOP = "5'TOP score")
  if (is.null(column) || !length(column)) return("")
  if (column %in% names(known)) known[[column]] else gsub("_", " ", column)
}

#' Per-library columns of the collection's stored products
#'
#' `library_rank_scores.fst` (`<collection>/app_products/`, else `options(RiboCrypt.library_scores =)`:
#' a file, a directory or a vector named by collection; any columns, keyed by Run; built by
#' inst/scripts/build_library_rank_scores.R) and the numeric columns of the library metrics product.
#' Read once per file version.
#' @param df ORFik experiment of the collection
#' @return data.table(Run, ...) or NULL when the collection has no such product
#' @keywords internal
megabrowser_library_columns <- local({
  cache <- new.env(parent = emptyenv())
  function(df) {
    dir <- rc_collection_dir(df)
    name <- tryCatch(ORFik::name(df), error = function(e) NULL)
    if (is.null(name)) return(NULL)
    files <- c(rc_collection_product_path(dir, "library_rank_scores.fst", getOption("RiboCrypt.library_scores"), name),
               global_metrics_path(name, collection_dir = dir))
    if (!length(files)) return(NULL)
    key <- paste(files, file.mtime(files), collapse = "|")
    if (is.null(cache[[key]])) {
      out <- NULL
      for (f in files) {
        x <- tryCatch(fst::read_fst(f, as.data.table = TRUE), error = function(e) NULL)
        if (is.null(x) || !"Run" %in% names(x)) next
        x <- unique(x, by = "Run")
        if (is.null(out)) { out <- x; next }
        new <- setdiff(names(x), names(out))
        runs <- union(out$Run, x$Run)
        out <- out[match(runs, out$Run)][, Run := runs]
        for (column in new) data.table::set(out, j = column, value = x[[column]][match(runs, x$Run)])
      }
      cache[[key]] <- out
    }
    cache[[key]]
  }
})

#' Metadata with the collection's per-library product columns joined by Run
#' @param metadata data.table with a Run column
#' @param columns data.table(Run, ...) from megabrowser_library_columns() or NULL
#' @return metadata (unchanged when there is nothing to add), else a copy with the new columns
#' @keywords internal
megabrowser_metadata_plus <- function(metadata, columns) {
  if (is.null(metadata) || is.null(columns)) return(metadata)
  new <- setdiff(names(columns), names(metadata))
  if (!length(new)) return(metadata)
  out <- data.table::copy(metadata)
  hit <- match(out$Run, columns$Run)
  for (column in new) data.table::set(out, j = column, value = columns[[column]][hit])
  attr(out, "product_columns") <- new
  out
}

#' Columns a heatmap can be ranked by: numeric, with more than one value; product scores first
#' @param metadata data.table from megabrowser_metadata_plus()
#' @return named character (label = column)
#' @keywords internal
megabrowser_rank_choices <- function(metadata) {
  if (is.null(metadata)) return(character())
  numeric <- names(metadata)[vapply(metadata, function(v) is.numeric(v) && !all(is.na(v)), logical(1))]
  first <- intersect(c(attr(metadata, "product_columns"), "YEAR"), numeric)
  columns <- c(first, setdiff(numeric, first))
  stats::setNames(columns, vapply(columns, function(column) {
    label <- megabrowser_score_label(column)
    if (identical(label, gsub("_", " ", column))) column else sprintf("%s (%s)", label, column)
  }, ""))
}

# ---- ranking ----------------------------------------------------------------------------------

#' Rank the libraries of a megabrowser table by a score and group them into percentile blocks
#'
#' Rows of the heatmap are drawn bottom-up, so the table is ordered by ascending score: the highest
#' score is the top row. Libraries without a finite score are dropped. The blocks replace the k-means
#' clusters / selection groups (row_order_list), so the visible-group filter, the collapsed view and
#' the enrichment statistics work on the blocks.
#' @param table_obj list(table, metadata_field) from compute_collection_table(as_list = TRUE)
#' @param score named numeric (names = Run)
#' @param label character, name of the score
#' @param breaks numeric, percentile breakpoints as fractions (megabrowser_rank_breaks())
#' @param stretch logical, draw every block with the same height
#' @param keep character, Runs allowed (NULL: all), e.g. libraries with enough reads in the view window
#' @return table_obj with the ranked table (attributes row_order_list, km, clusters, subset_groups,
#' rank_view = list(label, column, breaks, stretch, dropped)) and the score as ordering vector
#' @keywords internal
megabrowser_rank_table <- function(table_obj, score, label = "Score", breaks = numeric(), stretch = FALSE,
                                   keep = NULL, column = label) {
  tab <- table_obj$table
  s <- unname(score[colnames(tab)])
  ok <- which(is.finite(s) & (if (is.null(keep)) TRUE else colnames(tab) %in% keep))
  if (length(ok) < 2L) stop("Fewer than two displayed libraries have a value of '", label, "'")
  o <- ok[order(s[ok], colnames(tab)[ok])]
  runs <- colnames(tab)[o]
  out <- subset_collection_columns(tab, runs)
  n <- length(runs)
  edges <- c(0, breaks, 1)
  block <- findInterval((seq_len(n) - 0.5) / n, breaks) + 1L
  names <- sprintf("%s-%s%%", format(100 * edges[-length(edges)], trim = TRUE), format(100 * edges[-1], trim = TRUE))
  orders <- split(seq_len(n), factor(names[block], levels = names))
  orders <- orders[lengths(orders) > 0L]
  attr(out, "row_order_list") <- orders
  attr(out, "km") <- list(cluster = match(names[block], names(orders)))
  attr(out, "clusters") <- length(orders)
  attr(out, "subset_groups") <- rev(names(orders))
  attr(out, "subset_colours") <- NULL
  attr(out, "rank_view") <- list(label = label, column = column, breaks = breaks, stretch = isTRUE(stretch),
                                 dropped = ncol(tab) - n)
  table_obj$table <- out
  old <- table_obj$metadata_field
  values <- megabrowser_subset_values(old, runs)
  other <- attr(values, "other_columns")
  if (!is.null(other) && !is.null(attr(old, "xlab")) && !attr(old, "xlab") %in% names(other)) {
    other <- data.table::copy(other)
    data.table::set(other, j = attr(old, "xlab"), value = unname(as.vector(values)))
  }
  ranked <- stats::setNames(s[o], runs)
  attr(ranked, "other_columns") <- other
  attr(ranked, "runIDs") <- attr(values, "runIDs")
  attr(ranked, "xlab") <- label
  table_obj$metadata_field <- ranked
  table_obj
}

#' Apply the rank view to a megabrowser table object (unchanged when ranking is off)
#' @param table_obj list(table, metadata_field)
#' @param options list from megabrowser_rank_options()
#' @param metadata data.table with Run and the rank column
#' @param counts raw counts (display nt x libraries) or NULL; with a view window, libraries need
#' `min_count` reads inside the window
#' @keywords internal
megabrowser_rank_apply <- function(table_obj, options, metadata, counts = NULL, min_count = 0) {
  if (is.null(options$rank_by)) return(table_obj)
  shiny::validate(shiny::need(options$rank_by %in% names(metadata),
                              paste0("Rank column '", options$rank_by, "' is not available for this collection.")))
  score <- stats::setNames(suppressWarnings(as.numeric(metadata[[options$rank_by]])), metadata$Run)
  keep <- NULL
  if (!is.null(counts) && !is.null(options$window) && isTRUE(min_count > 0)) {
    rows <- seq.int(min(options$window[1], nrow(counts)), min(options$window[2], nrow(counts)))
    keep <- colnames(counts)[colSums(counts[rows, , drop = FALSE]) >= min_count]
  }
  tryCatch(megabrowser_rank_table(table_obj, score, megabrowser_score_label(options$rank_by), options$breaks,
                                  options$stretch, keep, column = options$rank_by),
           error = function(e) shiny::validate(shiny::need(FALSE, conditionMessage(e))))
}

# ---- stretched percentile axis --------------------------------------------------------------------

#' Piecewise-linear row axis giving every block the same height
#'
#' Row coordinates stay in [0.5, n + 0.5] (n libraries), so axis ranges, zoom reset and the sidebar
#' keep their coordinates; inside, block b of `sizes[b]` rows covers n / k units.
#' @param sizes integer, rows per block, bottom-up
#' @return list(n, sizes, forward(row) -> y, inverse(y) -> row, borders = y of the inner block borders)
#' @keywords internal
megabrowser_stretch_map <- function(sizes) {
  sizes <- as.numeric(sizes)
  n <- sum(sizes); k <- length(sizes)
  rows <- 0.5 + c(0, cumsum(sizes)); ys <- 0.5 + (0:k) * n / k
  list(n = n, sizes = sizes,
       forward = function(row) stats::approx(rows, ys, row, rule = 2)$y,
       inverse = function(y) stats::approx(ys, rows, y, rule = 2)$y,
       borders = ys[-c(1L, k + 1L)])
}

#' Stretch map of a display table, NULL when its rows are drawn on the plain row axis
#' @keywords internal
megabrowser_table_stretch <- function(table) {
  view <- attr(table, "rank_view")
  sizes <- unname(lengths(attr(table, "row_order_list")))
  if (is.null(view) || !isTRUE(view$stretch) || length(sizes) < 2L || isTRUE(attr(table, "collapsed_clusters")) ||
      isTRUE(attr(table, "collapsed_translons"))) return(NULL)
  megabrowser_stretch_map(sizes)
}

#' Display bin of every row when a heatmap has more rows than the screen
#'
#' `equal = TRUE` (stretched axis): every block gets the same number of display rows, as it gets the
#' same height; else rows in proportion to the block size (libmatrix_row_bins()).
#' @param sizes integer, rows per block (bottom-up)
#' @param cap integer, most display rows
#' @return integer bin per row, or NULL when no binning is needed
#' @keywords internal
megabrowser_block_bins <- function(sizes, cap, equal = FALSE) {
  n <- sum(sizes)
  if (!is.finite(cap) || n <= cap) return(NULL)
  if (!equal) return(libmatrix_row_bins(factor(rep(seq_along(sizes), sizes), levels = seq_along(sizes)), cap))
  bins <- pmin(sizes, max(1L, floor(cap / length(sizes))))
  offset <- c(0L, cumsum(bins))[seq_along(bins)]
  unlist(lapply(seq_along(sizes), function(b) offset[b] + ceiling(seq_len(sizes[b]) * bins[b] / sizes[b])), use.names = FALSE)
}

#' Percentile ticks of the rank axis and the block borders
#' @param table display table with attribute rank_view
#' @return list(tickvals, ticktext, borders, title) in heatmap row coordinates, or NULL
#' @keywords internal
megabrowser_rank_axis <- function(table) {
  view <- attr(table, "rank_view")
  if (is.null(view) || isTRUE(attr(table, "collapsed_clusters")) || isTRUE(attr(table, "collapsed_translons"))) return(NULL)
  sizes <- unname(lengths(attr(table, "row_order_list")))
  n <- sum(sizes)
  full <- isTRUE(all.equal(cumsum(sizes)[-length(sizes)] / n, view$breaks, tolerance = 1.5 / n))
  if (!full && length(view$breaks)) {   # some blocks are hidden (visible-group filter): no percentile scale
    map <- megabrowser_table_stretch(table)
    return(list(tickvals = numeric(), ticktext = character(), borders = if (is.null(map)) 0.5 + cumsum(sizes)[-length(sizes)] else map$borders,
                title = view$label))
  }
  edges <- c(0, view$breaks, 1)
  ticks <- c(view$breaks, (edges[-1] + edges[-length(edges)]) / 2)
  if (edges[length(edges) - 1L] >= 0.5 || !length(view$breaks)) ticks <- c(ticks, 0.99)
  ticks <- sort(unique(round(ticks, 4)))
  map <- megabrowser_table_stretch(table)
  rows <- 0.5 + ticks * n
  list(tickvals = if (is.null(map)) rows else map$forward(rows), ticktext = format(100 * ticks, trim = TRUE),
       borders = if (is.null(map)) 0.5 + view$breaks * n else map$borders,
       title = paste(view$label, "percentile"))
}

# ---- fold change against anchors ------------------------------------------------------------------

#' Running mean of the rows of a matrix over k neighbouring rows (the window shrinks at the edges)
#' @keywords internal
megabrowser_run_rows <- function(m, k) {
  n <- nrow(m); h <- k %/% 2L
  cs <- rbind(0, apply(m, 2, cumsum))
  lo <- pmax(seq_len(n) - h, 1L); hi <- pmin(seq_len(n) + h, n)
  (cs[hi + 1L, , drop = FALSE] - cs[lo, , drop = FALSE]) / (hi - lo + 1L)
}

#' Running quantiles of a vector over k neighbours
#' @return matrix, one row per value, one column per probability
#' @keywords internal
megabrowser_run_quantiles <- function(v, k, probs = c(0.25, 0.5, 0.75)) {
  n <- length(v); h <- k %/% 2L
  t(vapply(seq_len(n), function(i) stats::quantile(v[max(1L, i - h):min(n, i + h)], probs, names = FALSE, na.rm = TRUE),
           numeric(length(probs))))
}

#' Anchor-normalised signal of every library, prepared for the fold-change colour
#'
#' Definition of paper Fig. 6C, from raw P-site counts:
#' 1. share of each library's reads per nt (reads of the view window, else of the displayed region);
#' 2. divided by the library's share in the anchor region (e.g. the leader: "leader normalisation");
#'    with `smooth` > 0 libraries are pooled over neighbouring ranks inside a block (running mean of
#'    the shares over the running mean of the anchor shares, window = `smooth` of the block's libraries,
#'    at least 5), so shallow libraries do not blow up;
#' 3. mean per nt in bins of `bin` nt (bins start at the view window);
#' 4. reference = per position the median of the reference rows (percentile range of the row order,
#'    0 = bottom row) as drawn (after averaging rows to the screen); pseudo-count = the `pseudo_q`
#'    quantile of the non-zero drawn cells of the view window.
#' The returned table holds step 3 (linear); megabrowser_anchor_fc_data() turns the drawn rows into
#' log2((value + pseudo) / (reference + pseudo)) clipped at +- log2(clip), so averaged rows show the
#' fold change of their mean. Frame-split and collapsed-translon tables are returned unchanged.
#' @param table display table (positions x libraries, row_order_list)
#' @param counts raw counts, one row per displayed nt, columns = Run
#' @param anchor integer(2) display nt of the anchor region, NULL = no anchor (share of the window)
#' @param reference numeric(2), percentile range (fractions) of the reference rows
#' @param bin integer, nt per position bin
#' @param smooth numeric, fraction of a block's libraries pooled (0 = none)
#' @param clip numeric, largest fold change shown (both directions)
#' @param window integer(2) display nt of the view window or NULL
#' @return table (bins x libraries, same columns and row attributes) with attributes ratio, x_values,
#' anchor_fc = list(ref, floor, clip, label) and anchor_profiles (mean profile of the top 5\% rows and
#' of the reference rows: data.table(position, group, value, in_window), over the whole region)
#' @keywords internal
megabrowser_anchor_fold_change <- function(table, counts, anchor = NULL, reference = c(0, 1), bin = 1L,
                                           smooth = 0, clip = 4, window = NULL, pseudo_q = 0.01,
                                           max_rows = megabrowser_heatmap_max_rows()) {
  orders <- attr(table, "row_order_list")
  if (isTRUE(attr(table, "split_by_frame")) || isTRUE(attr(table, "collapsed_translons")) || is.null(orders) ||
      is.null(counts) || !all(colnames(table) %in% colnames(counts))) return(table)
  ord <- unlist(orders, use.names = FALSE)
  m <- t(counts[, colnames(table)[ord], drop = FALSE])
  storage.mode(m) <- "double"
  n <- nrow(m); npos <- ncol(m); pos <- seq_len(npos)
  win <- if (is.null(window)) c(1L, npos) else c(min(window[1], npos), min(window[2], npos))
  in_window <- pos >= win[1] & pos <= win[2]
  total <- rowSums(m[, in_window, drop = FALSE])
  share <- m / ifelse(total > 0, total, NA_real_)
  share[!is.finite(share)] <- 0
  den <- rep(1, n)
  if (!is.null(anchor)) {
    anchor <- c(min(anchor[1], npos), min(anchor[2], npos))
    den <- rowSums(share[, anchor[1]:anchor[2], drop = FALSE])
  }
  sizes <- lengths(orders)
  block <- rep(seq_along(sizes), sizes)
  value <- matrix(NA_real_, n, npos)
  for (b in seq_along(sizes)) {
    ix <- which(block == b)
    if (smooth > 0 && length(ix) > 1L) {
      k <- max(5L, as.integer(round(smooth * length(ix)))); k <- k + (k %% 2L == 0L)
      value[ix, ] <- megabrowser_run_rows(share[ix, , drop = FALSE], k) / as.vector(megabrowser_run_rows(matrix(den[ix]), k))
    } else value[ix, ] <- share[ix, , drop = FALSE] / den[ix]
  }
  value[!is.finite(value)] <- NA_real_
  bin <- max(1L, as.integer(bin))
  g <- (pos - win[1]) %/% bin
  if (bin > 1L) value <- t(rowsum(t(value), g, reorder = TRUE, na.rm = FALSE) / as.vector(table(g)))
  x_values <- as.vector(tapply(pos, g, mean))
  bin_in_window <- as.vector(tapply(in_window, g, all))
  # reference row and pseudo-count from the rows as drawn in the overview
  stretch <- megabrowser_table_stretch(table)
  bins <- megabrowser_block_bins(sizes, max_rows, equal = !is.null(stretch))
  drawn <- if (is.null(bins)) value else libmatrix_bin_rows(value, bins)
  q <- (seq_len(n) - 0.5) / n
  if (!is.null(bins)) q <- as.vector(libmatrix_bin_rows(q, bins))
  ref_rows <- q >= reference[1] & (q < reference[2] | reference[2] >= 1)
  if (!any(ref_rows)) ref_rows[] <- TRUE
  ref <- apply(drawn[ref_rows, , drop = FALSE], 2, stats::median, na.rm = TRUE)
  cells <- drawn[, bin_in_window, drop = FALSE]
  floor <- suppressWarnings(stats::quantile(cells[is.finite(cells) & cells > 0], pseudo_q, names = FALSE))
  if (!is.finite(floor)) floor <- 1e-9
  out <- matrix(NA_real_, ncol(value), n, dimnames = list(NULL, colnames(table)))
  out[, ord] <- t(value)
  out <- set_collection_user_attributes(out, collection_user_attributes(table))
  attr(out, "ratio") <- bin
  attr(out, "x_values") <- x_values
  ref_label <- sprintf("%s-%s%%", format(100 * reference[1], trim = TRUE), format(100 * reference[2], trim = TRUE))
  attr(out, "anchor_fc") <- list(ref = ref, floor = floor, clip = clip, label = ref_label)
  # mean profiles per nt (3-nt running mean): top 5% of the rows and the reference rows
  qn <- (seq_len(n) - 0.5) / n
  groups <- list(top = which(seq_len(n) > n - ceiling(0.05 * n)),
                 ref = which(qn >= reference[1] & (qn < reference[2] | reference[2] >= 1)))
  names(groups) <- c("Top 5%", paste("Reference", ref_label))
  attr(out, "anchor_profiles") <- data.table::rbindlist(lapply(names(groups), function(name) {
    rows <- groups[[name]]
    # over the whole region like the heatmap cells (shares of the view window's reads): masked to the window, the
    # line kept the initial zoom after autoscale / double-click showed the full gene (t1210-rc-6c-profile)
    # (smoothed inside and outside the window separately: the window's line is unchanged by signal outside it)
    value <- colMeans(share[rows, , drop = FALSE]) / mean(den[rows])
    segment <- cumsum(c(TRUE, diff(in_window) != 0))
    value <- unlist(lapply(split(value, segment), function(v)
      if (length(v) < 3L) rep(NA_real_, length(v)) else as.numeric(stats::filter(v, rep(1 / 3, 3), sides = 2))), use.names = FALSE)
    data.table::data.table(position = pos, group = name, value = value, in_window = in_window)
  }))
  out
}

#' Fold-change specification of a display table (NULL: plain colours)
#' @keywords internal
megabrowser_table_anchor_fc <- function(table) {
  if (isTRUE(attr(table, "split_by_frame")) || isTRUE(attr(table, "collapsed_translons"))) return(NULL)
  attr(table, "anchor_fc")
}

#' Turn drawn rows of anchor-normalised signal into the clipped log2 fold change over the reference
#' @param data heatmap data (z = rows x position bins, linear)
#' @param fc list(ref, floor, clip, label) or NULL (data returned unchanged)
#' @keywords internal
megabrowser_anchor_fc_data <- function(data, fc) {
  if (is.null(fc) || !is.matrix(data$z) || ncol(data$z) != length(fc$ref)) return(data)
  limit <- log2(fc$clip)
  z <- log2((data$z + fc$floor) / (rep(fc$ref, each = nrow(data$z)) + fc$floor))
  data$z <- matrix(pmin(pmax(z, -limit), limit), nrow(z), ncol(z))
  data$zlim <- c(-limit, limit)
  data$anchor_fc <- fc[c("clip", "label")]
  data$hovertemplate <- paste0("Position %{x:.0f}<br>log2 fold change vs median of the ", fc$label,
                               " rows: %{z:.2f}<extra></extra>")
  data
}

#' Diverging colour scale of the fold change (paper Fig. 6C: loss blue, no change black, gain orange)
#' @keywords internal
megabrowser_anchor_fc_colorscale <- function() {
  colours <- c("#BDEBFF", "#2FA4E7", "#103A5C", "#08060F", "#6E2A12", "#E8752A", "#FFE08A")
  cbind(seq(0, 1, length.out = length(colours)), colours)
}

#' log2 P-site density ratio of two regions per library (pseudo-count 0.5 reads per region)
#' @param counts raw counts, display nt x libraries
#' @param a,b integer(2) display nt of numerator and denominator region
#' @return named numeric (Run)
#' @keywords internal
megabrowser_region_ratio <- function(counts, a, b) {
  clampi <- function(r) seq.int(min(r[1], nrow(counts)), min(r[2], nrow(counts)))
  ra <- clampi(a); rb <- clampi(b)
  log2((colSums(counts[ra, , drop = FALSE]) + 0.5) / length(ra)) - log2((colSums(counts[rb, , drop = FALSE]) + 0.5) / length(rb))
}

# ---- plots ------------------------------------------------------------------------------------

#' Set the first x range of a megabrowser plot to the view window (zoom reset shows the whole region)
#' @keywords internal
megabrowser_window_plot <- function(plot, window) {
  if (is.null(window) || !inherits(plot, "plotly")) return(plot)
  range <- c(window[1] - 0.5, window[2] + 0.5)
  plot <- plotly::layout(plot, xaxis = list(range = range, autorange = FALSE))   # wins over earlier layout() calls at build
  plot$x$layout$xaxis$range <- range
  plot$x$layout$xaxis$autorange <- FALSE
  plot
}

#' Top track of the fold-change view: mean anchor-normalised profile of the top rows and the reference rows
#' @param dark logical, the paper's panel: dark background, filled profiles, "Mean profile" header
#' @keywords internal
megabrowser_anchor_profile_plot <- function(profiles, x_range, dark = FALSE) {
  megabrowser_profile_window_yrange(megabrowser_anchor_profile_plot_full(profiles, x_range, dark), profiles)
}

#' y range of the top profile from the view window (the line covers the whole region)
#'
#' The profile is drawn over the whole region, like the heatmap, so autoscale / double-click show the full gene
#' Its y range stays that of the view window (the initial view): a peak outside it (e.g. at
#' the 5' end) is clipped instead of flattening the window's profile.
#' @param profiles data.table(position, group, value, in_window)
#' @keywords internal
megabrowser_profile_window_yrange <- function(plot, profiles) {
  if (!"in_window" %in% names(profiles) || all(profiles$in_window)) return(plot)
  top <- suppressWarnings(max(profiles$value[profiles$in_window & is.finite(profiles$value)]))
  if (!is.finite(top) || top <= 0) return(plot)
  plotly::layout(plot, yaxis = list(range = c(0, 1.08 * top), autorange = FALSE))
}

megabrowser_anchor_profile_plot_full <- function(profiles, x_range, dark = FALSE) {
  groups <- unique(profiles$group)
  if (!dark) return(megabrowser_group_profile_plot(profiles, x_range, stats::setNames(c("#E0A100", "#1E9BD7"), groups)))
  colours <- stats::setNames(c("#FFC53D", "#63D2FF"), groups); fills <- stats::setNames(c("rgba(255,197,61,0.22)", "rgba(99,210,255,0.22)"), groups)
  plot <- plotly::plot_ly(source = "mb_top")
  for (g in rev(groups)) {   # reference first, the top rows drawn over it
    d <- profiles[profiles$group == g & is.finite(profiles$value)]
    plot <- plotly::add_trace(plot, x = d$position, y = d$value, type = "scatter", mode = "lines", name = g, fill = "tozeroy",
                              fillcolor = fills[[g]], line = list(color = colours[[g]], width = 1.6),
                              hovertemplate = paste0(g, "<br>Position %{x}<br>Mean %{y:.3f}<extra></extra>"))
  }
  plot <- mb_finalize_summary_track(plot, x_range)
  plotly::layout(plot, showlegend = TRUE, plot_bgcolor = "#08060F",
                 legend = list(orientation = "h", x = 0.16, y = 1, yanchor = "top", font = list(size = 11, color = "#F2EDE4"),
                               bgcolor = "rgba(0,0,0,0)", traceorder = "reversed"),
                 annotations = list(list(text = "<b>Mean profile</b>", xref = "paper", yref = "paper", x = 0.012, y = 0.97,
                                         xanchor = "left", yanchor = "top", showarrow = FALSE, font = list(size = 12, color = "#ffffff"))))
}

# ---- layout options -------------------------------------------------------------------------------

#' Named regions of the ORF model lane: "uORF1=87:98;uORF2=186:365" -> list(uORF1 = c(87, 98), ...)
#' @return named list of integer(2) (display nt), empty list when empty or malformed
#' @keywords internal
megabrowser_parse_regions <- function(x) {
  if (is.null(x) || length(x) != 1L || is.na(x) || !nzchar(trimws(x))) return(list())
  parts <- strsplit(trimws(unlist(strsplit(x, ";"))), "=")
  out <- list()
  for (part in parts) {
    if (length(part) != 2L) return(list())
    range <- megabrowser_parse_intervals(part[2], 1L)
    if (is.null(range) || !nzchar(trimws(part[1]))) return(list())
    out[[trimws(part[1])]] <- range[[1]]
  }
  out
}

#' Boxes of the ORF model lane: the named regions and the CDS, with the reading frame relative to the CDS
#' @param regions named list of integer(2) (megabrowser_parse_regions())
#' @param cds integer(2) CDS start / end in display nt or NULL
#' @param cds_label character, label of the CDS box
#' @return data.table(name, start, end, frame, cds) and attribute guides (x of the dotted guides: start and end of
#' the last named region and the CDS start), or NULL when there is nothing to draw
#' @keywords internal
megabrowser_model_boxes <- function(regions, cds = NULL, cds_label = "CDS") {
  boxes <- data.table::rbindlist(c(
    lapply(names(regions), function(name) data.table::data.table(name = name, start = regions[[name]][1], end = regions[[name]][2], cds = FALSE)),
    if (!is.null(cds)) list(data.table::data.table(name = cds_label, start = cds[1], end = cds[2], cds = TRUE))))
  if (!nrow(boxes)) return(NULL)
  cds_start <- if (is.null(cds)) NA_integer_ else cds[1]   # (`cds` is also a column of boxes)
  data.table::set(boxes, j = "frame", value = if (is.na(cds_start)) 0L else as.integer((boxes$start - cds_start) %% 3L))
  last <- if (length(regions)) regions[[length(regions)]] else NULL
  attr(boxes, "guides") <- unique(c(if (!is.null(last)) last[1] - 0.5, if (!is.null(cds)) cds[1] - 0.5, if (!is.null(last)) last[2] + 0.5))
  boxes
}

#' Dotted vertical guides of the ORF model on a megabrowser plot
#' @keywords internal
megabrowser_guide_shapes <- function(guides, colour = "rgba(255,255,255,0.45)") {
  lapply(guides, function(x) list(type = "line", xref = "x", x0 = x, x1 = x, yref = "paper", y0 = 0, y1 = 1,
                                  line = list(color = colour, width = 1, dash = "dot"), layer = "above"))
}

#' Add the ORF model lane under the profile of the top track (paper Fig. 6C)
#'
#' The profile keeps the upper part of the plot; the lane holds the named regions (upper row) and the CDS (lower
#' row), coloured by reading frame relative to the CDS (0 red, 1 green, 2 blue), with labels and dotted guides.
#' @param plot plotly top track
#' @param boxes data.table from megabrowser_model_boxes()
#' @param x_range numeric(2), shown x range (labels are placed inside it)
#' @keywords internal
megabrowser_model_lane <- function(plot, boxes, x_range, lane = 0.38) {
  if (is.null(boxes) || !inherits(plot, "plotly")) return(plot)
  plot <- plotly::plotly_build(plot)
  frame_colours <- c("#E8564B", "#16A043", "#3F7FE0")
  rows <- ifelse(boxes$cds, 0.26, 0.74) * lane; half <- 0.20 * lane
  shapes <- c(list(list(type = "rect", xref = "paper", x0 = 0, x1 = 1, yref = "paper", y0 = 0, y1 = lane, fillcolor = "#08060F",
                        line = list(width = 0), layer = "below")),
    lapply(seq_len(nrow(boxes)), function(i) list(type = "rect", xref = "x", x0 = boxes$start[i] - 0.5, x1 = boxes$end[i] + 0.5,
      yref = "paper", y0 = rows[i] - half, y1 = rows[i] + half, fillcolor = frame_colours[boxes$frame[i] + 1L], line = list(width = 0), layer = "above")),
    megabrowser_guide_shapes(attr(boxes, "guides")))
  span <- diff(x_range)
  annotations <- lapply(seq_len(nrow(boxes)), function(i) {
    left <- max(boxes$start[i] - 0.5, x_range[1]); right <- min(boxes$end[i] + 0.5, x_range[2])
    inside <- (right - left) / span > 0.012 * nchar(boxes$name[i]) + 0.02
    list(text = paste0("<b>", boxes$name[i], "</b>"), xref = "x", yref = "paper", x = if (inside) left + 0.008 * span else right + 0.006 * span,
         y = rows[i], xanchor = "left", yanchor = "middle", showarrow = FALSE, font = list(size = 12, color = "#ffffff"))
  })
  cds_row <- which(boxes$cds)
  if (length(cds_row) && boxes$end[cds_row[1]] > x_range[2])   # the CDS continues beyond the view
    annotations <- c(annotations, list(list(text = "\u25B6", xref = "paper", yref = "paper", x = 0.998, y = rows[cds_row[1]], xanchor = "right",
                                            yanchor = "middle", showarrow = FALSE, font = list(size = 11, color = "#ffffff"))))
  plot$x$layout$yaxis$domain <- c(lane, 1)
  plot$x$layout$shapes <- c(plot$x$layout$shapes, shapes)
  plot$x$layout$annotations <- c(plot$x$layout$annotations, annotations)
  plot
}

#' Axis title of the rank axis of a score column
#' @keywords internal
megabrowser_rank_axis_title <- function(column, label = megabrowser_score_label(column)) {
  if (identical(column, "ISR_noATF4")) return("ISR-score percentile (score without ATF4)")
  paste(label, "percentile")
}

#' Layout options of the central heatmap: axis title, x axis relative to an origin, colour bar below, guides
#'
#' Ticks, titles and the colour bar are drawn in the space under the heatmap (the gene track is hidden then,
#' CSS class mega-paper-layout), outside the plot margins, so the rows stay aligned with the sidebar.
#' @param plot plotly heatmap
#' @param layout list (megabrowser_rank_options()$layout)
#' @param info list(libraries, studies, column, label, cds = integer(2) or NULL, gene, x_range, guides, margins)
#' @keywords internal
megabrowser_layout_mid <- function(plot, layout, info) {
  if (is.null(layout) || !inherits(plot, "plotly")) return(plot)
  if (!layout$below && !layout$axis_title) return(plot)
  plot <- plotly::plotly_build(plot)
  lay <- plot$x$layout
  lay$margin$l <- info$margins$l; lay$margin$r <- info$margins$r; lay$margin$autoexpand <- FALSE
  if (layout$axis_title && !is.null(info$column)) {
    lay$annotations <- c(lay$annotations, list(
      list(text = sprintf("%s libraries, %s studies", format(info$libraries, big.mark = ","), format(info$studies, big.mark = ",")),
           xref = "paper", yref = "paper", x = 0, xshift = -(info$margins$l - 12), y = 0.5, xanchor = "center", yanchor = "middle",
           textangle = -90, showarrow = FALSE, font = list(size = 14, color = "#111111")),
      list(text = megabrowser_rank_axis_title(info$column, info$label), xref = "paper", yref = "paper", x = 0, xshift = -(info$margins$l - 30),
           y = 0.5, xanchor = "center", yanchor = "middle", textangle = -90, showarrow = FALSE, font = list(size = 11, color = "#111111"))))
  }
  origin <- megabrowser_x_origin(layout, info)
  if (!is.null(origin)) {
    span <- diff(info$x_range); step <- if (span > 450) 200 else if (span > 150) 100 else 50
    rel <- seq(ceiling((info$x_range[1] - origin) / step) * step, info$x_range[2] - origin, by = step)
    lay$xaxis <- utils::modifyList(lay$xaxis, list(showticklabels = TRUE, tickmode = "array", tickvals = origin + rel,
      ticktext = ifelse(rel > 0, paste0("+", rel), sub("-", "\u2212", rel)), ticks = "outside", ticklen = 4, tickfont = list(size = 12),
      showline = TRUE, linecolor = "#111111", automargin = FALSE, title = ""))
    # the title is an annotation under the tick labels: an axis title is pushed back into the 8 px margin
    lay$annotations <- c(lay$annotations, list(list(
      text = if (!is.null(info$cds) && origin == info$cds[1]) sprintf("Position from the %s start codon (nt)", info$gene) else
        sprintf("Position relative to nt %d", origin),
      xref = "paper", yref = "paper", x = 0.5, y = -0.042, xanchor = "center", yanchor = "top", showarrow = FALSE,
      font = list(size = 13, color = "#111111"))))
  }
  if (layout$colorbar_below && length(plot$x$data) && !is.null(plot$x$data[[1]]$colorbar)) {
    bar <- plot$x$data[[1]]$colorbar
    # frame colouring gives a plain string title (other modes a list(text = ...)); `$` on a string errors
    title <- if (is.list(bar$title)) bar$title$text else bar$title
    bar$title <- list(text = if (is.null(title)) "" else gsub("<br>", " ", paste(title, collapse = " "), fixed = TRUE))
    plot$x$data[[1]]$colorbar <- utils::modifyList(bar, list(orientation = "h", x = 0.02, xanchor = "left", y = -0.05, yanchor = "top",
      len = 0.16, lenmode = "fraction", thickness = 10, ypad = 0, xpad = 0, title = list(side = "top", font = list(size = 11))))
  }
  if (layout$model_top && length(info$guides)) lay$shapes <- c(lay$shapes, megabrowser_guide_shapes(info$guides, "rgba(255,255,255,0.32)"))
  plot$x$layout <- lay
  plot
}

#' Origin of the relative x axis in display nt (NULL: plain positions)
#' @keywords internal
megabrowser_x_origin <- function(layout, info) {
  if (is.null(layout$x_origin)) return(NULL)
  if (identical(layout$x_origin, "cds")) return(if (is.null(info$cds)) NULL else info$cds[1])
  layout$x_origin
}

#' Margins shared by the heatmap and its top track under the layout options
#' @return list(l, r) in px
#' @keywords internal
megabrowser_layout_margins <- function(layout, rank_view = TRUE) {
  base <- margin_megabrowser()
  list(l = if (isTRUE(layout$axis_title) && rank_view) 66 else base$l, r = if (isTRUE(layout$colorbar_below)) 8 else base$r)
}

#' Layout options of the top track: margins of the heatmap, ORF model lane
#' @keywords internal
megabrowser_layout_top <- function(plot, layout, info, boxes = NULL) {
  if (is.null(layout) || !inherits(plot, "plotly") || (!layout$below && !layout$axis_title)) return(plot)
  plot <- plotly::plotly_build(plot)
  plot$x$layout$margin$l <- info$margins$l; plot$x$layout$margin$r <- info$margins$r
  if (layout$model_top) plot <- megabrowser_model_lane(plot, boxes, info$x_range)
  plot
}

#' Within-study association of a per-library ratio with the rank score (statistics text of paper Fig. 6C)
#'
#' Pooled: Spearman correlation of score and ratio after centring both within study. Per study (at least
#' `min_n` libraries): Spearman correlation; the number of studies with a negative one is reported.
#' @param score,ratio numeric, one value per library
#' @param study character, study of each library
#' @return list(rho, studies, negative) or NULL
#' @keywords internal
megabrowser_rank_stats <- function(score, ratio, study, min_n = 6L) {
  d <- data.table::data.table(score = as.numeric(score), ratio = as.numeric(ratio), study = as.character(study))
  d <- d[is.finite(score) & is.finite(ratio) & !is.na(study)]
  if (nrow(d) < 10L) return(NULL)
  d[, `:=`(n = .N, s = score - mean(score), r = ratio - mean(ratio)), by = study]
  per <- d[n >= min_n, .(rho = suppressWarnings(stats::cor(score, ratio, method = "spearman"))), by = study][!is.na(rho)]
  list(rho = suppressWarnings(stats::cor(d$s, d$r, method = "spearman")), studies = nrow(per), negative = sum(per$rho < 0))
}

#' Sidebar of the rank view
#'
#' Strips sharing the row axis of the heatmap (stretched when the heatmap is): the rank score (area),
#' optionally one categorical metadata column (a tick per library with a value, colour = level) and
#' the running median with interquartile band of a per-library ratio (window: 2\% of the libraries).
#' @param meta sidebar rows (Run, grouping = score, index: 1 = top row)
#' @param table display table of the heatmap (row axis)
#' @param strip named vector (Run) of a categorical column or NULL; `strip_label` its header
#' @param ratio named numeric (Run), log2 ratio, or NULL; `ratio_label` its header
#' @return plotly (source "mb_sidebar")
#' @keywords internal
megabrowser_rank_sidebar_plotly <- function(meta, table, strip = NULL, strip_label = "", ratio = NULL,
                                            ratio_label = "Region ratio", max_levels = 8L, stats = NULL) {
  view <- attr(table, "rank_view")
  n <- nrow(meta)
  map <- megabrowser_table_stretch(table)
  side <- function(index) if (is.null(map)) index else (n + 1) - map$forward(n + 1 - index)
  y <- side(meta$index)
  bg <- "#08060F"; ink <- "#F2EDE4"; gold <- "#FFC53D"
  axis_x <- function(...) utils::modifyList(list(showgrid = FALSE, zeroline = FALSE, title = NULL, tickfont = list(size = 10),
                                                 ticks = "outside", ticklen = 3, fixedrange = TRUE), list(...))
  panel <- function(p) plotly::layout(p, margin = list(l = 0, r = 0, t = 0, b = 0), plot_bgcolor = bg,
                                      paper_bgcolor = "rgba(0,0,0,0)")
  score <- meta$grouping
  top <- floor(max(score, na.rm = TRUE))
  p_score <- plotly::plot_ly(source = "mb_sidebar") %>%
    plotly::add_trace(x = score, y = y, type = "scatter", mode = "lines", fill = "tozerox", fillcolor = ink,
                      line = list(color = ink, width = 0.5), hoverinfo = "text", showlegend = FALSE,
                      text = paste0(meta$Run, "<br>", view$label, ": ", signif(score, 3))) %>%
    plotly::add_trace(x = c(0, 0), y = range(y) + c(-0.5, 0.5), type = "scatter", mode = "lines", hoverinfo = "skip",
                      line = list(color = "#B9B4C7", width = 0.6), showlegend = FALSE) %>%
    panel() %>%
    plotly::layout(xaxis = axis_x(tickvals = unique(c(0, top)), ticktext = unique(c("0", if (top > 0) paste0("+", top) else as.character(top)))))
  plots <- list(p_score); headers <- gsub(" ", "<br>", view$label); widths <- 8
  if (!is.null(strip)) {
    values <- strip[meta$Run]
    levels <- if (is.factor(values)) levels(droplevels(values)) else names(sort(table(as.character(values)[nzchar(as.character(values))]), decreasing = TRUE))
    values <- as.character(values)
    values[is.na(values) | !nzchar(values)] <- NA_character_
    if (length(levels) > max_levels) {
      values[!is.na(values) & !values %in% levels[seq_len(max_levels - 1L)]] <- "Other"
      levels <- c(levels[seq_len(max_levels - 1L)], "Other")
    }
    palette <- c("#35E0C0", "#FFD23F", "#FF5D73", "#B79CFF", "#63D2FF", "#FF9F45", "#9BE564", "#F78FB3")
    colours <- stats::setNames(palette[seq_along(levels)], levels)
    if ("Other" %in% levels) colours[["Other"]] <- "#8A8794"
    p_strip <- plotly::plot_ly(source = "mb_sidebar")
    for (level in levels) {
      rows <- which(values == level)
      if (!length(rows)) next
      p_strip <- plotly::add_trace(p_strip, x = rep(c(0.1, 0.9, NA), length(rows)), y = as.vector(rbind(y[rows], y[rows], NA)),
                                   type = "scatter", mode = "lines", name = level, legendgroup = level, showlegend = FALSE,
                                   line = list(color = colours[[level]], width = 1.3), hoverinfo = "text",
                                   text = rep(paste0(meta$Run[rows], "<br>", level), each = 3L))
      # legend key: a square (as in the paper), not a line; its point lies outside the fixed row axis
      p_strip <- plotly::add_trace(p_strip, x = 0.5, y = -1e6, type = "scatter", mode = "markers", name = level,
                                   legendgroup = level, showlegend = TRUE, hoverinfo = "skip",
                                   marker = list(symbol = "square", size = 10, color = colours[[level]]))
    }
    p_strip <- panel(p_strip) %>% plotly::layout(xaxis = axis_x(range = c(0, 1), showticklabels = FALSE, ticks = ""))
    plots <- c(plots, list(p_strip)); headers <- c(headers, gsub(" ", "<br>", strip_label)); widths <- c(widths, 4.6)
  }
  if (!is.null(ratio)) {
    v <- ratio[meta$Run]
    k <- max(21L, as.integer(round(0.02 * n)))
    q <- megabrowser_run_quantiles(v, k)
    lim <- c(floor(min(q[, 1], na.rm = TRUE)), ceiling(max(q[, 3], na.rm = TRUE)))
    ticks <- seq(lim[1], lim[2], by = if (diff(lim) > 4) 2 else 1)
    nice <- vapply(ticks, function(x) if (x >= 0) format(2^x, trim = TRUE) else paste0("1/", format(2^-x, trim = TRUE)), "")
    p_ratio <- plotly::plot_ly(source = "mb_sidebar") %>%
      plotly::add_trace(x = c(q[, 1], rev(q[, 3])), y = c(y, rev(y)), type = "scatter", mode = "lines", fill = "toself",
                        fillcolor = "rgba(255,197,61,0.30)", line = list(width = 0), hoverinfo = "skip", showlegend = FALSE) %>%
      plotly::add_trace(x = q[, 2], y = y, type = "scatter", mode = "lines", line = list(color = gold, width = 2),
                        hoverinfo = "text", showlegend = FALSE,
                        text = paste0("Running median: ", signif(2^q[, 2], 3), "<br>", meta$Run, ": ", signif(2^v, 3))) %>%
      panel() %>%
      plotly::layout(xaxis = axis_x(range = lim + c(-0.15, 0.15), tickvals = ticks, ticktext = nice))
    plots <- c(plots, list(p_ratio)); headers <- c(headers, ratio_label); widths <- c(widths, 16.5)
  }
  widths <- widths / sum(widths)
  gap <- if (length(plots) > 1L) 0.03 else 0
  p <- plotly::subplot(plots, nrows = 1, shareY = TRUE, titleX = FALSE, titleY = FALSE, widths = widths, margin = gap / 2)
  # centre of each strip in paper coordinates (subplot() spreads the widths over the gaps)
  right <- cumsum(widths); left <- right - widths
  borders <- if (is.null(map)) {
    sizes <- unname(lengths(attr(table, "row_order_list"))); (n + 1) - (0.5 + cumsum(sizes)[-length(sizes)])
  } else (n + 1) - map$borders
  shapes <- lapply(borders, function(b) list(type = "line", xref = "paper", x0 = 0, x1 = 1, yref = "y", y0 = b, y1 = b,
                                             line = list(color = "#ffffff", width = if (is.null(map)) 1 else 4), layer = "above"))
  annotations <- lapply(seq_along(headers), function(i) list(
    text = headers[i], xref = "paper", yref = "paper", x = (left[i] + right[i]) / 2, y = 1, xanchor = "center",
    yanchor = "bottom", showarrow = FALSE, align = "center", font = list(size = 11, color = "#253f47")))
  if (!is.null(stats)) annotations <- c(annotations, list(list(   # statistics text above the strip headers (beside the top track)
    text = sprintf("%s vs %s<br>Spearman \u03C1 = %s within studies<br>%d of %d studies negative", sub("<br>.*$", "", ratio_label), view$label,
                   sub("-", "\u2212", sprintf("%.2f", stats$rho)), stats$negative, stats$studies),
    xref = "paper", yref = "paper", x = 0, y = 1.2, xanchor = "left", yanchor = "top", showarrow = FALSE, align = "left",
    font = list(size = 12, color = "#111111"))))
  p <- plotly::layout(p, margin = list(l = 6, r = 6, t = 8, b = 8, autoexpand = FALSE), dragmode = FALSE, shapes = shapes,
                      annotations = annotations, hovermode = "closest", paper_bgcolor = "rgba(0,0,0,0)",
                      showlegend = !is.null(strip),
                      legend = list(orientation = "h", x = 0, y = -0.042, xanchor = "left", yanchor = "top", itemsizing = "constant",
                                    font = list(size = 10), bgcolor = "rgba(0,0,0,0)", tracegroupgap = 0, entrywidth = 0.48,
                                    entrywidthmode = "fraction"),
                      yaxis = list(autorange = FALSE, range = c(n + 0.5, 0.5), showticklabels = FALSE, ticks = "",
                                   showgrid = FALSE, zeroline = FALSE, title = NULL)) %>%
    plotly::config(displayModeBar = FALSE)
  p <- plotly::plotly_build(p)
  p$x$layout$shapes <- shapes   # set on the built plot: subplot() keeps its own (empty) shape list
  p$x$source <- "mb_sidebar"
  p
}

# ---- paper preset ---------------------------------------------------------------------------------

#' View options of paper Fig. 6C (human ATF4 by ISR score)
#'
#' Coordinates are nt of ENST00000674920 (leader + CDS display region; paper script
#' 06h_fig6_atf4_heatmap_data.R): view window 27-582 = 60 nt upstream of uORF1 to CDS start + 299;
#' anchor (leader normalisation) = window start to the nt before the CDS start (283); ratio = uORF2-only
#' part (186-282) over the CDS-only window after the uORF2 stop (366-582).
#' @return list(organism, gene, tx, settings = values of the Settings inputs (take effect on Plot),
#' view = values of the View options inputs)
#' @keywords internal
megabrowser_fig6c_preset <- function() {
  list(organism = "Homo sapiens", gene = "ATF4", tx = "ENST00000674920",
       # (the k-means clusters stay as they are: the default enrichment term "Clusters" needs more than one, and the
       # rank blocks replace them in the display)
       settings = list(region_type = "leader+cds", min_count = 100L, kmer = 1L, frame = FALSE),
       view = list(rank_by = "ISR_noATF4", rank_stretch = TRUE, rank_breaks = "50,90", anchor_fc = TRUE,
                   anchor_region = "27:282", anchor_rows = "0-50", anchor_clip = 4, anchor_bin = 3L, rank_smooth = 3,
                   rank_ratio = "186:282;366:582", view_window = "27:582", sidebar_right = TRUE, sidebar_width = 28,
                   enrichment_metadata = "ISR_stressor",
                   # layout: ORF model lane (uORF1, uORF2 of the transcript; the CDS comes from the annotation), dark
                   # profile panel, x axis from the start codon, colour bar below, axis title, statistics text
                   model_top = TRUE, model_regions = "uORF1=87:98;uORF2=186:365", profile_dark = TRUE, x_origin = "cds",
                   colorbar_below = TRUE, axis_title = TRUE, rank_stats = TRUE))
}

#' Defaults of the rank view controls (megabrowser_rank_controls()), the state a preset resets
#' @keywords internal
megabrowser_rank_view_defaults <- function() {
  list(rank_by = "", rank_stretch = FALSE, rank_breaks = "90", anchor_fc = FALSE, anchor_region = "",
       anchor_rows = "0-50", anchor_clip = 4, anchor_bin = 1, rank_smooth = 0, rank_ratio = "", view_window = "",
       sidebar_right = FALSE, sidebar_width = 8, model_top = FALSE, model_regions = "", profile_dark = FALSE,
       x_origin = "", colorbar_below = FALSE, axis_title = FALSE, rank_stats = FALSE)
}

#' Full control state of a paper preset (QA7-H04)
#'
#' Every preset sets the same controls: the ones it does not use are reset to their defaults, so a preset
#' gives the same state from a clean page and after another preset or hand edits (Fig. 2D after Fig. 6C
#' kept the ISR ranking, anchor fold change and 3-nt position bin).
#' @param preset "fig2d" (megabrowser_paper_preset()) or "fig6c" (megabrowser_fig6c_preset())
#' @param default_normalization the page's default normalization (first megabrowser normalization)
#' @return list(settings = Settings inputs, view = rank view inputs (megabrowser_rank_view_defaults() names))
#' @keywords internal
megabrowser_preset_state <- function(preset = c("fig2d", "fig6c"),
                                     default_normalization = unname(megabrowser_normalizations())[1]) {
  preset <- match.arg(preset)
  view <- megabrowser_rank_view_defaults()
  settings <- list(region_type = "leader+cds", min_count = 100L, kmer = 1L, frame = FALSE,
                   normalization = default_normalization, relative_reference = FALSE,
                   collapsed_clusters = FALSE, collapsed_translons = FALSE)
  if (preset == "fig2d") {
    p <- megabrowser_paper_preset()
    settings[c("region_type", "min_count", "kmer", "normalization")] <- list(p$region_type, p$min_count, p$kmer, p$normalization)
    settings$relative_reference <- TRUE
  } else {
    p <- megabrowser_fig6c_preset()
    settings <- utils::modifyList(settings, p$settings)
    view <- utils::modifyList(view, p$view[intersect(names(p$view), names(view))])
  }
  list(settings = settings, view = view)
}

#' Versioned preset ids of share links (`preset=`; QA7-F6-A): id -> megabrowser_preset_state() name
#' @keywords internal
megabrowser_share_preset_ids <- function() c(fig6c_v1 = "fig6c")

#' Share-link preset id of the current controls: the id whose full state the inputs equal, else NULL
#' @param values named list (or shiny input) of the megabrowser inputs
#' @return character(1) preset id or NULL
#' @keywords internal
megabrowser_share_preset <- function(values) {
  for (id in names(megabrowser_share_preset_ids())) {
    st <- megabrowser_preset_state(megabrowser_share_preset_ids()[[id]])
    want <- c(st$settings, st$view)
    same <- vapply(names(want), function(k) {
      v <- values[[k]]
      length(v) == 1L && !is.na(v) && identical(as.character(v), as.character(want[[k]]))
    }, logical(1))
    if (all(same)) return(id)
  }
  NULL
}

#' Preset state of a share link's `preset=` id, NULL for none or an unknown id
#' @param r rc_view_request or NULL
#' @keywords internal
megabrowser_request_preset <- function(r) {
  id <- rc_view_request_setting(r, "preset")
  if (is.null(id) || !id %in% names(megabrowser_share_preset_ids())) return(NULL)
  megabrowser_preset_state(megabrowser_share_preset_ids()[[id]])
}

#' Send a preset state (megabrowser_preset_state()) to the inputs
#' @keywords internal
megabrowser_apply_preset_state <- function(session, state) {
  values <- c(state$settings, state$view)
  for (id in names(values)) {
    v <- values[[id]]
    if (id == "kmer") updateSliderInput(session, id, value = v)
    else if (id %in% c("region_type", "normalization", "rank_by")) updateSelectizeInput(session, id, selected = v)
    else if (is.logical(v)) updateCheckboxInput(session, id, value = v)
    else if (is.numeric(v)) updateNumericInput(session, id, value = v)
    else updateTextInput(session, id, value = v)
  }
  invisible(values)
}

#' Success message of the Fig. 6C preset: which libraries it applies to (QA7-F6-B)
#'
#' The preset keeps the scope: with an active selection it ranks only that selection's libraries, the
#' paper figure ranks every human library (selection scope: all libraries).
#' @param selection rc_subset or NULL (no selection: the whole collection)
#' @return character(1)
#' @keywords internal
megabrowser_fig6c_scope_message <- function(selection) {
  if (is.null(selection)) return("Fig. 6C settings applied to all libraries of this collection: plotting ATF4 ranked by ISR score.")
  n <- length(unique(rc_subset_runs(selection)))
  label <- if (length(selection$label) == 1L && nzchar(selection$label)) sprintf(" '%s'", selection$label) else ""
  sprintf(paste("Fig. 6C settings applied to the current selection%s (%s libraries): plotting ATF4 ranked by ISR score.",
                "The paper figure ranks every human library: set the selection to all libraries for it."),
          label, format(n, big.mark = ","))
}

#' The rank view controls of the View options drawer
#' @keywords internal
megabrowser_rank_controls <- function(ns) {
  small_text <- function(id, label, value = "", placeholder = NULL, width = "150px")
    textInput(ns(id), label, value = value, placeholder = placeholder, width = width)
  small_num <- function(id, label, value, min, max, step = 1, width = "110px")
    numericInput(ns(id), label, value = value, min = min, max = max, step = step, width = width)
  tagList(
    div(class = "mega-view-controls mega-rank-controls",
      selectizeInput(ns("rank_by"), "Rank libraries by", choices = c("Off (clusters / metadata order)" = ""), width = "230px"),
      checkboxInput(ns("rank_stretch"), "Stretched percentile axis", FALSE),
      small_text("rank_breaks", "Breakpoints (%)", "90", "e.g. 90 or 50,90", "120px"),
      small_text("rank_ratio", "Sidebar ratio of regions (a:b;x:y)", "", "e.g. 186:282;366:582", "210px"),
      small_text("view_window", "View window (nt a:b; min. reads apply inside it)", "", "e.g. 27:582", "250px"),
      checkboxInput(ns("sidebar_right"), "Sidebar on the right", FALSE),
      small_num("sidebar_width", "Sidebar width (%)", 8, 4, 45)),
    div(class = "mega-view-controls mega-rank-controls",
      checkboxInput(ns("anchor_fc"), "Fold change against anchors", FALSE),
      small_text("anchor_region", "Anchor region (nt a:b)", "", "e.g. 27:282"),
      small_text("anchor_rows", "Reference libraries (percentile a-b)", "0-50", "e.g. 0-50", "210px"),
      small_num("anchor_clip", "Clip at fold", 4, 1.5, 64, 0.5),
      small_num("anchor_bin", "Position bin (nt)", 1, 1, 99),
      small_num("rank_smooth", "Pool neighbours (% of block)", 0, 0, 20, 0.5, "170px")),
    div(class = "mega-view-controls mega-rank-controls",
      checkboxInput(ns("model_top"), "ORF model lane on top", FALSE),
      small_text("model_regions", "ORF model regions (name=a:b;...)", "", "e.g. uORF1=87:98;uORF2=186:365", "250px"),
      checkboxInput(ns("profile_dark"), "Dark filled mean profile", FALSE),
      small_text("x_origin", "x axis relative to (nt or cds)", "", "e.g. cds or 283", "170px"),
      checkboxInput(ns("colorbar_below"), "Colour bar below", FALSE),
      checkboxInput(ns("axis_title"), "Rank axis title", FALSE),
      checkboxInput(ns("rank_stats"), "Ratio vs score statistics", FALSE)),
    uiOutput(ns("rank_issues")))
}

#' Header of the ratio strip: the paper's wording for the Fig. 6C regions, else the regions
#' @keywords internal
megabrowser_ratio_label <- function(regions, preset = megabrowser_fig6c_preset(), id = NULL) {
  if (is.null(regions)) return("")
  if (identical(id, preset$tx) && identical(regions, megabrowser_parse_intervals(preset$view$rank_ratio, 2L)))
    return("uORF2 / CDS<br>P-site density")
  sprintf("Ratio %d-%d /<br>%d-%d (density)", regions[[1]][1], regions[[1]][2], regions[[2]][1], regions[[2]][2])
}

#' Server side of the rank view controls: rank choices, sidebar side / width and the Fig. 6C preset
#' @param metadata_plus reactive, metadata with the collection's product columns
#' @param go_to_locus function(list(gene, tx)): select the isoform and plot
#' @param selection function returning the active rc_subset or NULL (the preset keeps it; QA7-F6-B)
#' @keywords internal
megabrowser_rank_server <- function(input, session, df, metadata_plus, controller, gene_name_list, id, go_to_locus,
                                    selection = function() NULL) {
  ns <- session$ns
  observe({
    choices <- megabrowser_rank_choices(metadata_plus())
    selected <- isolate(input$rank_by)
    updateSelectizeInput(session, "rank_by", choices = c("Off (clusters / metadata order)" = "", choices),
                         selected = if (isTRUE(selected %in% choices)) selected else "")
  })
  observeEvent(list(input$sidebar_right, input$sidebar_width), {
    width <- suppressWarnings(as.numeric(input$sidebar_width))
    if (length(width) != 1L || !is.finite(width)) width <- 8
    width <- min(max(width, 4), 45)
    shinyjs::toggleClass("workspace", "mega-sidebar-right", condition = isTRUE(input$sidebar_right))
    shinyjs::toggleClass("workspace", "mega-sidebar-custom", condition = width != 8)
    shinyjs::runjs(sprintf(paste0("(function(){var w=document.getElementById('%s');if(!w)return;",
      "w.style.setProperty('--mega-sidebar-width','%s%%');",
      "setTimeout(function(){window.dispatchEvent(new Event('resize'));},60);})();"), ns("workspace"), format(width)))
  }, ignoreInit = TRUE)
  observeEvent(input$fig6c_preset, {
    preset <- megabrowser_fig6c_preset()
    organism <- tryCatch(as.character(BiocGenerics::organism(df())), error = function(e) "")
    genes <- gene_name_list()
    hit <- match(preset$tx, genes$value)
    if (!identical(organism, preset$organism) || is.na(hit)) {
      showNotification(sprintf("The Fig. 6C preset shows %s %s (%s): select a %s collection with this transcript. The same options can be set by hand for any gene.",
                               preset$organism, preset$gene, preset$tx, preset$organism), type = "warning", duration = 10)
      return()
    }
    if (!preset$view$rank_by %in% names(metadata_plus())) {
      showNotification(paste0("The ISR score (column ", preset$view$rank_by, " of the library_rank_scores product) is not available for this collection."),
                       type = "warning", duration = 10)
      return()
    }
    v <- preset$view
    megabrowser_apply_preset_state(session, megabrowser_preset_state("fig6c"))
    enrich_choices <- c("Grouping" = "grouping", stats::setNames(names(metadata_plus()), names(metadata_plus())))
    # (a second press: the box already shows it; a server-side update would empty it for a moment, see below)
    if (v$enrichment_metadata %in% names(metadata_plus()) &&
        !(megabrowser_enrichment_choices_sent(session, enrich_choices) && identical(input$enrichment_metadata, v$enrichment_metadata)))
      megabrowser_update_enrichment(session, enrich_choices, v$enrichment_metadata)
    showNotification(megabrowser_fig6c_scope_message(selection()), type = "message", duration = 8)
    # the Settings values take effect on Plot: plot once they have reached the server (read-back of the draw-time
    # controls, as for a share link with this preset; was a fixed 700 ms wait)
    locus <- list(gene = genes$label[hit], tx = preset$tx)
    megabrowser_when_inputs(input, megabrowser_link_expected(megabrowser_preset_state("fig6c")),
                            function(ok, missing) go_to_locus(locus))
  })
  invisible(NULL)
}
