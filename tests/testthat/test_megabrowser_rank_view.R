# Rank view of the megabrowser heatmap (megabrowser_rank_view.R): ranking by a score, stretched percentile
# axis, fold change against anchors, sidebar side. All options default off.

rank_table_obj <- function(libraries = 40L, positions = 30L) {
  set.seed(2)
  runs <- paste0("SRR", seq_len(libraries))
  m <- matrix(runif(positions * libraries), positions, libraries, dimnames = list(NULL, runs))
  attr(m, "km") <- list(cluster = rep(1L, libraries))
  attr(m, "row_order_list") <- list(`1` = seq_len(libraries))
  values <- stats::setNames(rep("a", libraries), runs)
  attr(values, "xlab") <- "TISSUE"
  attr(values, "other_columns") <- data.table::data.table(Run = runs, CELL_LINE = "x")
  attr(values, "runIDs") <- data.table::data.table(Run = runs, BioProject = rep(c("P1", "P2"), length.out = libraries))
  list(table = m, metadata_field = values)
}
rank_counts <- function(obj, positions = nrow(obj$table)) {
  set.seed(3)
  runs <- colnames(obj$table)
  matrix(rpois(positions * length(runs), 20), positions, length(runs), dimnames = list(NULL, runs))
}

test_that("options are off by default and parse the text inputs", {
  off <- megabrowser_rank_options(list())
  expect_null(off$rank_by); expect_false(off$fc); expect_false(off$stretch)
  expect_identical(c(off$table_key, off$fc_key, off$side_key, off$window_key), rep("", 4))
  on <- megabrowser_rank_options(list(rank_by = "ISR_noATF4", rank_stretch = TRUE, rank_breaks = "90, 50", anchor_fc = TRUE,
    anchor_region = "27:282", anchor_rows = "0-50", anchor_clip = 4, anchor_bin = 3, rank_smooth = 3,
    rank_ratio = "186:282;366:582", view_window = "27:582"))
  expect_equal(on$breaks, c(0.5, 0.9)); expect_true(on$stretch)
  expect_identical(on$anchor, c(27L, 282L)); expect_equal(on$reference, c(0, 0.5)); expect_equal(on$smooth, 0.03)
  expect_identical(on$ratio, list(c(186L, 282L), c(366L, 582L))); expect_identical(on$window, c(27L, 582L))
  expect_true(all(nzchar(c(on$table_key, on$fc_key, on$side_key, on$window_key))))
  expect_equal(megabrowser_rank_breaks("90"), 0.9)
  expect_equal(megabrowser_rank_breaks(""), numeric())
  expect_equal(megabrowser_rank_breaks("0, 150, x"), numeric())
  expect_null(megabrowser_parse_intervals("5:2")); expect_null(megabrowser_parse_intervals("1:5", 2L))
  expect_null(megabrowser_parse_percent_range("60-40"))
  # the preset only sets these options
  preset <- megabrowser_fig6c_preset()
  expect_true(all(names(preset$view) %in% c(names(formals(function(rank_by, rank_stretch, rank_breaks, anchor_fc, anchor_region,
    anchor_rows, anchor_clip, anchor_bin, rank_smooth, rank_ratio, view_window, sidebar_right, sidebar_width, enrichment_metadata) NULL)))))
  expect_equal(megabrowser_rank_options(preset$view)$breaks, c(0.5, 0.9))
})

test_that("ranking is a no-op when off and orders libraries by score (highest on top) in percentile blocks", {
  obj <- rank_table_obj()
  expect_identical(megabrowser_rank_apply(obj, megabrowser_rank_options(list()), NULL), obj)
  runs <- colnames(obj$table)
  score <- stats::setNames(seq_along(runs) * 1.5, rev(runs))
  score[c("SRR3", "SRR7")] <- NA
  ranked <- megabrowser_rank_table(obj, score, "ISR score", c(0.5, 0.9), stretch = TRUE)
  tab <- ranked$table
  expect_identical(ncol(tab), 38L)
  expect_false(any(c("SRR3", "SRR7") %in% colnames(tab)))
  expect_false(is.unsorted(score[colnames(tab)]))           # row 1 = bottom = lowest score
  expect_identical(names(attr(tab, "row_order_list")), c("0-50%", "50-90%", "90-100%"))
  expect_equal(unname(lengths(attr(tab, "row_order_list"))), c(19L, 15L, 4L))
  expect_identical(unlist(attr(tab, "row_order_list"), use.names = FALSE), seq_len(38L))
  expect_identical(attr(tab, "subset_groups"), c("90-100%", "50-90%", "0-50%"))
  expect_identical(attr(tab, "rank_view")$dropped, 2L)
  expect_identical(as.vector(tab[, "SRR10"]), as.vector(obj$table[, "SRR10"]))   # values untouched
  expect_equal(as.vector(ranked$metadata_field), unname(score[colnames(tab)]))
  expect_identical(attr(ranked$metadata_field, "xlab"), "ISR score")
  expect_identical(attr(ranked$metadata_field, "other_columns")$Run, colnames(tab))
  # downstream sample metadata: blocks are the groups
  meta <- megabrowser_sample_metadata(ranked, "Clusters")
  expect_identical(levels(meta$cluster), c("90-100%", "50-90%", "0-50%"))
  expect_identical(as.character(meta$cluster[c(1, 38)]), c("0-50%", "90-100%"))
  expect_error(megabrowser_rank_table(obj, stats::setNames(c(1, NA), runs[1:2])), "Fewer than two")
  # a view window keeps the libraries with enough reads inside it
  counts <- rank_counts(obj); counts[5:10, "SRR1"] <- 0
  o <- megabrowser_rank_options(list(rank_by = "s", view_window = "5:10"))
  meta_tab <- data.table::data.table(Run = runs, s = seq_along(runs))
  kept <- megabrowser_rank_apply(obj, o, meta_tab, counts, min_count = 10)
  expect_false("SRR1" %in% colnames(kept$table)); expect_identical(ncol(kept$table), 39L)
})

test_that("the stretched axis gives every block the same height and maps back to rows", {
  map <- megabrowser_stretch_map(c(50, 40, 10))
  expect_equal(map$forward(c(0.5, 50.5, 90.5, 100.5)), 0.5 + c(0, 100 / 3, 200 / 3, 100))
  expect_equal(map$borders, 0.5 + c(100 / 3, 200 / 3))
  rows <- c(1, 25, 50, 51, 90, 91, 100)
  expect_equal(map$inverse(map$forward(rows)), rows)
  expect_true(all(diff(map$forward(1:100)) > 0))
  # the last 10% of the libraries get a third of the axis: 10 rows of height 100 / 30
  expect_equal(diff(map$forward(c(95, 96))), 100 / 30)
  expect_equal(diff(map$forward(c(10, 11))), 100 / 150)
  # default breakpoint 90: two blocks of equal height
  two <- megabrowser_stretch_map(c(90, 10))
  expect_equal(two$forward(90.5), 50.5)
  # display rows: equal numbers per block when stretched
  bins <- megabrowser_block_bins(c(500, 400, 100), 300, equal = TRUE)
  expect_identical(as.vector(table(findInterval(seq_along(bins), c(501, 901)))), c(500L, 400L, 100L))
  expect_identical(tapply(bins, rep(1:3, c(500, 400, 100)), function(b) length(unique(b)), simplify = TRUE) |> as.vector(), c(100L, 100L, 100L))
  expect_false(is.unsorted(bins))
  expect_null(megabrowser_block_bins(c(5, 5), 100, equal = TRUE))
})

test_that("heatmap data, click and zoom use the stretched axis only in the stretched rank view", {
  obj <- rank_table_obj()
  score <- stats::setNames(seq_len(40), colnames(obj$table))
  plain <- megabrowser_rank_table(obj, score, "S", c(0.5, 0.9), stretch = FALSE)$table
  d0 <- megabrowser_plotly_heatmap_data(plain, max_rows = 100L)
  expect_identical(d0$y, 1:40); expect_false(d0$stretched)
  expect_equal(d0$rank_axis$borders, c(20.5, 36.5))
  expect_equal(d0$rank_axis$tickvals, 0.5 + 40 * c(0.25, 0.5, 0.7, 0.9, 0.95, 0.99))
  expect_identical(d0$rank_axis$ticktext, c("25", "50", "70", "90", "95", "99"))
  tab <- megabrowser_rank_table(obj, score, "S", c(0.5, 0.9), stretch = TRUE)$table
  d <- megabrowser_plotly_heatmap_data(tab, max_rows = 100L)
  expect_true(d$stretched); expect_identical(d$type, "heatmap")
  map <- megabrowser_table_stretch(tab)
  expect_equal(d$y, map$forward(1:40))
  expect_equal(d$y_range, c(0.5, 40.5))
  expect_equal(d$rank_axis$borders, 0.5 + c(40 / 3, 80 / 3))
  expect_equal(d$rank_axis$tickvals[c(2, 4)], 0.5 + c(40 / 3, 80 / 3))   # 50% and 90% at the block borders
  tr <- plotly::plotly_build(megabrowser_plotly_heatmap(tab, c("white", "blue"), max_rows = 100L))$x
  expect_equal(as.vector(tr$data[[1]]$y), d$y); expect_null(tr$data[[1]]$y0)
  expect_identical(length(tr$layout$shapes), 2L)
  expect_equal(unlist(tr$layout$yaxis$ticktext), c("25", "50", "70", "90", "95", "99"))
  # a click in the top third is one of the 4 top libraries; on the plain axis it is the row itself
  expect_identical(megabrowser_clicked_library(list(y = 39), tab), colnames(tab)[40])
  expect_identical(megabrowser_clicked_library(list(y = 27.5), tab), colnames(tab)[37])
  expect_identical(megabrowser_clicked_library(list(y = 39), plain), colnames(plain)[39])
  # binned overview: equal display rows per block, zoom answers in axis coordinates
  db <- megabrowser_plotly_heatmap_data(tab, max_rows = 12L)
  expect_true(db$rows_binned); expect_identical(nrow(db$z), 12L)
  expect_equal(sum(db$y > 0.5 + 80 / 3), 4)
  z <- megabrowser_zoom_rows(tab, list(y0 = 0.5 + 80 / 3, y1 = 40.5), max_rows = 100L)
  expect_identical(z$rows, 5L)   # the 4 top rows and one extra row at the edge
  expect_equal(z$y, map$forward(36:40))
  # visible-group focus keeps a consistent axis for the remaining blocks
  meta <- megabrowser_sample_metadata(megabrowser_rank_table(obj, score, "S", c(0.5, 0.9), stretch = TRUE), "Clusters")
  focus <- megabrowser_focused_display(tab, meta, c("90-100%", "0-50%"))
  expect_equal(megabrowser_table_stretch(focus$table)$sizes, c(20, 4))
  expect_identical(megabrowser_rank_axis(focus$table)$tickvals, numeric())
})

test_that("fold change against anchors follows the paper definition", {
  obj <- rank_table_obj(libraries = 40L, positions = 30L)
  score <- stats::setNames(seq_len(40), colnames(obj$table))
  tab <- megabrowser_rank_table(obj, score, "S", c(0.5, 0.9), stretch = TRUE)$table
  counts <- rank_counts(obj)
  counts[21:30, 37:40] <- counts[21:30, 37:40] * 8L      # the 4 top libraries gain signal downstream of the anchor
  fc <- megabrowser_anchor_fold_change(tab, counts, anchor = c(1L, 10L), reference = c(0, 0.5), bin = 1L, clip = 4)
  expect_identical(dim(fc), c(30L, 40L)); expect_identical(colnames(fc), colnames(tab))
  # value = share per nt over the library's anchor share = counts / anchor counts
  expect_equal(as.vector(fc[, "SRR5"]), counts[, "SRR5"] / sum(counts[1:10, "SRR5"]))
  spec <- attr(fc, "anchor_fc")
  expect_equal(spec$ref, apply(t(fc)[1:20, ], 2, stats::median))   # median of the bottom-50% rows per position
  expect_equal(spec$floor, unname(stats::quantile(fc[fc > 0], 0.01)))
  expect_identical(spec$label, "0-50%"); expect_identical(attr(fc, "x_values"), as.numeric(1:30))
  d <- megabrowser_plotly_heatmap_data(fc, max_rows = 100L)
  expect_equal(d$zlim, c(-2, 2))
  expect_equal(d$z[5, 12], max(-2, min(2, log2((fc[12, 5] + spec$floor) / (spec$ref[12] + spec$floor)))))
  expect_gt(mean(d$z[37:40, 21:30]), 1.9)                 # 8-fold gain is clipped at 4-fold
  expect_lt(abs(mean(d$z[1:20, ])), 0.1)                  # a typical reference row is neutral
  expect_null(megabrowser_colorbar_spec(d))
  tr <- plotly::plotly_build(megabrowser_plotly_heatmap(fc, c("white", "blue"), max_rows = 100L))$x
  expect_equal(c(tr$data[[1]]$zmin, tr$data[[1]]$zmax), c(-2, 2))
  expect_identical(tr$layout$plot_bgcolor, "#08060F")
  expect_match(tr$data[[1]]$hovertemplate, "fold change")
  # position bins start at the view window; pooled neighbours; the anchor cancels the library depth
  b <- megabrowser_anchor_fold_change(tab, counts, anchor = c(4L, 10L), bin = 3L, window = c(4L, 30L), smooth = 0.5)
  expect_identical(nrow(b), 10L); expect_equal(attr(b, "x_values"), c(2, seq(5, 29, by = 3)))
  expect_identical(attr(b, "ratio"), 3L)
  deep <- counts; deep[, "SRR9"] <- deep[, "SRR9"] * 10L
  expect_equal(megabrowser_anchor_fold_change(tab, deep, anchor = c(1L, 10L))[, "SRR9"], fc[, "SRR9"])
  # binned rows show the fold change of their mean (not the mean of fold changes)
  db <- megabrowser_plotly_heatmap_data(fc, max_rows = 12L)
  spec12 <- attr(megabrowser_anchor_fold_change(tab, counts, anchor = c(1L, 10L), max_rows = 12L), "anchor_fc")
  expect_identical(dim(db$z), c(12L, 30L))
  profiles <- attr(fc, "anchor_profiles")
  expect_identical(unique(profiles$group), c("Top 5%", "Reference 0-50%"))
  # frame view tables are left alone
  framed <- tab; attr(framed, "split_by_frame") <- TRUE
  expect_identical(megabrowser_anchor_fold_change(framed, counts), framed)
  expect_equal(megabrowser_region_ratio(counts, c(1L, 10L), c(21L, 30L))[["SRR2"]],
               log2((sum(counts[1:10, "SRR2"]) + 0.5) / 10) - log2((sum(counts[21:30, "SRR2"]) + 0.5) / 10))
})

test_that("the rank sidebar shares the stretched row axis; the sidebar side is a view option", {
  obj <- rank_table_obj()
  score <- stats::setNames(seq_len(40) / 10 - 2, colnames(obj$table))
  ranked <- megabrowser_rank_table(obj, score, "ISR score", c(0.5, 0.9), stretch = TRUE)
  meta <- allsamples_metadata_clustering(ranked, "Clusters", compute_stats = FALSE)$meta
  strip <- stats::setNames(factor(rep(c(NA, "ER stress", NA, "Amino-acid starvation"), 10),
                                  levels = c("Amino-acid starvation", "ER stress")), colnames(obj$table))
  ratio <- megabrowser_region_ratio(rank_counts(obj), c(1L, 10L), c(21L, 30L))
  p <- plotly::plotly_build(megabrowser_rank_sidebar_plotly(meta, ranked$table, strip, "Known stress", ratio, "a / b"))$x
  expect_equal(unlist(p$layout$yaxis$range), c(40.5, 0.5))
  map <- megabrowser_table_stretch(ranked$table)
  expect_equal(as.vector(p$data[[1]]$y), 41 - map$forward(41 - meta$index))   # index 1 = top row of the heatmap
  expect_identical(vapply(p$layout$annotations, function(a) a$text, ""), c("ISR<br>score", "Known<br>stress", "a / b"))
  expect_true(all(c("Amino-acid starvation", "ER stress") %in% vapply(p$data, function(t) t$name %||% "", "")))
  expect_identical(length(p$layout$shapes), 2L)
  html <- as.character(megabrowser_view_controls(shiny::NS("mb")))
  for (id in c("mb-fig6c_preset", "mb-rank_by", "mb-rank_stretch", "mb-rank_breaks", "mb-anchor_fc", "mb-anchor_region",
               "mb-anchor_rows", "mb-sidebar_right", "mb-sidebar_width", "mb-view_window"))
    expect_true(grepl(paste0('id="', id, '"'), html, fixed = TRUE), info = id)
  # the preset button follows the Enrichment metadata box; the new checkboxes are unchecked
  expect_lt(regexpr("mb-enrichment_metadata", html), regexpr("mb-fig6c_preset", html))
  expect_lt(regexpr("mb-fig6c_preset", html), regexpr("mb-rank_by", html))
  expect_false(grepl('id="mb-(rank_stretch|anchor_fc|sidebar_right)"[^>]*checked', html))
  css <- as.character(megabrowser_layout_assets())
  expect_match(css, "mega-sidebar-right .mega-plot-sidebar {grid-column:2;}", fixed = TRUE)
  expect_match(css, ".mega-plot-grid {display:grid;grid-template-columns:8% 92%;", fixed = TRUE)   # default: left, 8%
})

test_that("product columns are joined to the metadata and offered for ranking", {
  metadata <- data.table::data.table(Run = c("A", "B", "C"), TISSUE = c("x", "y", "z"), YEAR = c(2019, 2020, 2021))
  expect_identical(megabrowser_metadata_plus(metadata, NULL), metadata)
  extra <- data.table::data.table(Run = c("C", "A"), ISR_noATF4 = c(0.5, -0.2), ISR_stressor = factor(c("ER stress", NA)))
  plus <- megabrowser_metadata_plus(metadata, extra)
  expect_equal(plus$ISR_noATF4, c(-0.2, NA, 0.5)); expect_identical(names(metadata), c("Run", "TISSUE", "YEAR"))
  choices <- megabrowser_rank_choices(plus)
  expect_identical(unname(choices), c("ISR_noATF4", "YEAR"))
  expect_identical(names(choices)[1], "ISR score (ISR_noATF4)")
})
