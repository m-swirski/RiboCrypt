# Selection-flow C: group colours carried by rc_subset and used by the Heatmap (MegaBrowser) and the levels.

test_that("rc_subset colours: default palette by display order, own colours, invalid ones dropped", {
  x <- rc_subset(list(b = c("r3", "r4"), a = "r1", c = "r5"), "Homo sapiens")
  expect_null(x$colours)
  expect_identical(rc_subset_group_colours(x), c(b = "#0072B2", a = "#E69F00", c = "#009E73"))  # display order, not name order
  expect_identical(rc_subset_group_colours(x), selection_tracks_colours(x, rc_subset_group_names(x)))  # same default as Tracks
  y <- rc_subset(list(b = c("r3", "r4"), a = "r1", c = "r5"), "Homo sapiens",
                 colours = c(a = "#FF0000", zz = "#00ff00", c = "red", b = NA))
  expect_identical(y$colours, c(a = "#ff0000"))                       # unknown group, non-hex and NA dropped
  expect_identical(rc_subset_group_colours(y), c(b = "#0072B2", a = "#ff0000", c = "#009E73"))
  expect_identical(x$hash, y$hash)                                    # colours never change the hash
  z <- rc_subset(list(b = "r3", a = "r1"), "Homo sapiens", colours = c("#000001", "#000002"))  # unnamed = display order
  expect_identical(z$colours, c(b = "#000001", a = "#000002"))
  w <- x; w$colors <- c(a = "#000003")                               # the alias Tracks also reads
  expect_identical(rc_subset_group_colours(w)[["a"]], "#000003")
  expect_null(rc_subset_group_colours(NULL))
  many <- rc_subset(stats::setNames(as.list(paste0("r", 1:10)), paste0("g", 1:10)), "Homo sapiens")
  expect_identical(rc_subset_group_colours(many), global_palette(paste0("g", 1:10)))  # global_palette by display order
})

test_that("colours are kept through restrict and JSON; old objects without the field work", {
  x <- rc_subset(list(ctrl = c("r1", "r2"), stress = c("r3", "r4"), gone = "r9"), "Homo sapiens",
                 colours = c(ctrl = "#111111", stress = "#222222", gone = "#333333"))
  r <- rc_subset_restrict(x, c("r1", "r3", "r4"))
  expect_identical(rc_subset_group_names(r), c("ctrl", "stress"))
  expect_identical(r$colours, c(ctrl = "#111111", stress = "#222222"))
  expect_identical(rc_subset_restrict(x, c("r1", "r2", "r3", "r4", "r9"))$colours, x$colours)
  back <- rc_subset_from_json(rc_subset_to_json(x))
  expect_identical(back$colours, x$colours)
  expect_identical(rc_subset_group_names(back), rc_subset_group_names(x))
  old <- unclass(x); old$colours <- NULL; old$order <- NULL; class(old) <- class(x)   # object saved before the field
  expect_identical(rc_subset_group_colours(old), c(ctrl = "#0072B2", gone = "#E69F00", stress = "#009E73"))
  expect_identical(rc_subset_restrict(old, c("r1", "r3"))$colours, NULL)
  expect_s3_class(rc_subset_from_json(sub(',"colours":\\{[^}]*\\}', "", rc_subset_to_json(x))), "rc_subset")  # old JSON
})

test_that("cache keys: order key ignores colours, display key sees order and colours", {
  a <- rc_subset(list(x = "r1", y = "r2"), "Homo sapiens")
  b <- rc_subset(list(y = "r2", x = "r1"), "Homo sapiens")
  ca <- rc_subset(list(x = "r1", y = "r2"), "Homo sapiens", colours = c(x = "#000000"))
  expect_identical(a$hash, b$hash)
  expect_false(identical(rc_subset_order_key(a), rc_subset_order_key(b)))
  expect_identical(rc_subset_order_key(a), rc_subset_order_key(ca))
  expect_false(identical(rc_subset_display_key(a), rc_subset_display_key(ca)))
  expect_identical(rc_subset_display_key(NULL), "All")
  expect_identical(rc_subset_order_key(NULL), "All")
})

test_that("Select page groups fill the subset colours and an import keeps them", {
  st <- rc_selgroups_add(rc_selgroups_add(rc_selgroups_empty(), c("r1", "r2"), "ctrl"), "r3", "stress")
  st <- rc_selgroups_recolour(st, "g2", "#123456")
  x <- rc_selgroups_to_subset(st, "Homo sapiens")
  expect_identical(rc_subset_group_colours(x), c(ctrl = "#2a78d6", stress = "#123456"))
  st2 <- rc_selgroups_from_subset(x)
  expect_identical(vapply(st2$groups, `[[`, "", "colour"), c("#2a78d6", "#123456"))
})

test_that("plot palettes take the selection colours where group names match", {
  col <- c(ctrl = "#111111", stress = "#222222")
  expect_identical(libmatrix_group_colors(c("ctrl", "stress")), c(ctrl = "#52514e", stress = "#d1495b"))  # unchanged default
  expect_identical(libmatrix_group_colors(c("stress", "Other"), col), c(stress = "#222222", Other = "#d1495b"))
  expect_identical(codon_atlas_group_colors(c("All selected libraries", "ctrl"), col)[["ctrl"]], "#111111")
  pal <- global_palette(c("ctrl", "Other", "stress"), col)
  expect_identical(unname(pal), c("#111111", "#BBBBBB", "#222222"))
  expect_identical(global_palette("All"), c(All = "#4D4D4D"))
})

test_that("global_groups (Global, Codon atlas) keep the selection's group order, not name order", {
  x <- rc_subset(list(zeta = c("r1", "r2"), alpha = "r3"), "Homo sapiens")
  g <- global_groups(x, c("r1", "r2", "r3"))
  expect_identical(levels(g$group), c("zeta", "alpha"))
  atlas <- list(libs = data.table::data.table(Run = c("r1", "r2", "r3"), study = "s", quality = "ok", elongation = TRUE))
  expect_identical(levels(codon_atlas_selection(atlas, x)$group), c("zeta", "alpha"))
})

test_that("QC 'Subset group' colouring uses the selection's order and colours", {
  x <- rc_subset(list(zeta = "r1", alpha = "r2"), "Homo sapiens", colours = c(alpha = "#abcdef"))
  out <- qc_group_colour(c("alpha", "Not in subset", "zeta", "alpha", "Not in subset", "Not in subset"), x)
  expect_identical(levels(out$f), c("zeta", "alpha", "Not in subset"))
  expect_identical(unname(out$pal), c("#0072B2", "#abcdef", "#BBBBBB"))
})

test_that("context bar chips carry the group colours", {
  x <- rc_subset(list(ctrl = "r1", stress = "r2"), "Homo sapiens", colours = c(stress = "#222222"))
  m <- rc_context_model(NULL, x)
  expect_identical(m$groups$colour, c("#0072B2", "#222222"))
  html <- as.character(rc_context_bar_content(m))
  expect_match(html, "rc-ctx-chip-dot.*#0072B2.*ctrl.*#222222.*stress")
  expect_false(grepl("rc-ctx-chip-dot", as.character(rc_context_bar_content(rc_context_model(NULL, NULL)))))
})

# ---- Heatmap (MegaBrowser) grouped by the selection ----
mb_sel_fixture <- function(n = 6L) {
  counts <- matrix(seq_len(4L * n), 4, dimnames = list(NULL, paste0("r", seq_len(n))))
  mat <- log(counts + 1)
  attr(mat, "row_order_list") <- list(seq_len(n))
  attr(mat, "km") <- list(cluster = rep(1L, n))
  attr(mat, "ratio") <- 1L
  values <- stats::setNames(rep("x", n), colnames(mat))
  attr(values, "xlab") <- "TISSUE"
  attr(values, "other_columns") <- data.table::data.table(Run = colnames(mat), CELL_LINE = "X")
  list(table = mat, metadata_field = values)
}

test_that("heatmap rows follow the selection: names, top-down order, single-library and empty groups", {
  tab <- mb_sel_fixture()
  x <- rc_subset(list(third = c("r5", "r6"), first = "r2", empty = "r99", second = c("r1", "r3")), "Homo sapiens",
                 colours = c(first = "#000001"))
  out <- megabrowser_subset_table(tab, rc_subset_restrict(x, colnames(tab$table)), "metadata")
  expect_identical(attr(out$table, "subset_groups"), c("third", "first", "second"))   # empty group dropped, order kept
  expect_identical(names(attr(out$table, "row_order_list")), c("second", "first", "third"))  # bottom-up rows
  expect_identical(attr(out$table, "subset_colours"), c(third = "#0072B2", first = "#000001", second = "#009E73"))
  # also without restricting first (the group that has no library in the table is left out)
  expect_identical(attr(megabrowser_subset_table(tab, x)$table, "subset_groups"), c("third", "first", "second"))
  grouped <- allsamples_metadata_clustering(out, "Clusters", compute_stats = FALSE)
  meta <- grouped$meta
  # sidebar is top-down: rows of "third" first, then the single library of "first", then "second"
  expect_identical(as.character(meta$cluster), c("third", "third", "first", "second", "second"))
  expect_identical(levels(meta$cluster), c("third", "first", "second"))
  # heatmap rows bottom-up = reverse of the sidebar
  heat_runs <- colnames(out$table)[unlist(attr(out$table, "row_order_list"))]
  expect_identical(rev(heat_runs), meta$Run)
  # sidebar: group labels in the group colour, a colour bar per group
  side <- plotly::plotly_build(allsamples_sidebar_plotly(meta, group_colours = attr(out$table, "subset_colours")))
  ann <- side$x$layout$annotations
  lab <- vapply(ann, function(a) as.character(a$text), "")
  expect_setequal(lab, c("third", "first", "second"))
  expect_identical(vapply(ann, function(a) a$font$color, "")[match(c("third", "first", "second"), lab)],
                   c("#0072B2", "#000001", "#009E73"))
  rects <- Filter(function(s) identical(s$type, "rect"), side$x$layout$shapes)
  expect_length(rects, 3L)
  first_bar <- rects[[which(vapply(rects, `[[`, "", "fillcolor") == "#000001")]]
  expect_equal(c(first_bar$y0, first_bar$y1), c(2.5, 3.5))           # the single library of "first" (sidebar row 3)
  # without colours: labels stay black and no bars (k-means / old behaviour)
  plain <- plotly::plotly_build(allsamples_sidebar_plotly(meta))
  expect_true(all(vapply(plain$x$layout$annotations, function(a) a$font$color, "") == "black"))
  expect_length(Filter(function(s) identical(s$type, "rect"), plain$x$layout$shapes), 0L)
  # top track: one line per group in the selection order and colours
  prof <- megabrowser_group_profiles(out$table)
  expect_identical(unique(prof$group), c("third", "first", "second"))
  p <- plotly::plotly_build(megabrowser_group_profile_plot(prof, c(1, 4), attr(out$table, "subset_colours")))
  expect_identical(vapply(p$x$data, `[[`, "", "name"), c("third", "first", "second"))
  expect_identical(vapply(p$x$data, function(t) t$line$color, ""), c("#0072B2", "#000001", "#009E73"))
  # the clicked row maps to the library drawn there
  expect_identical(megabrowser_clicked_library(list(y = 1), out$table), heat_runs[1])
})

test_that("a one-group selection and a one-library selection still draw", {
  tab <- mb_sel_fixture()
  one <- megabrowser_subset_table(tab, rc_subset(list(only = c("r1", "r2")), "Homo sapiens"))
  expect_identical(names(attr(one$table, "row_order_list")), "only")
  lib <- megabrowser_subset_table(tab, rc_subset(list(Library = "r4"), "Homo sapiens"))
  expect_identical(colnames(lib$table), "r4")
  data <- megabrowser_plotly_heatmap_data(lib$table)
  expect_identical(data$n_rows, 1L)
  meta <- allsamples_metadata_clustering(lib, "Clusters", compute_stats = FALSE)$meta
  expect_s3_class(allsamples_sidebar_plotly(meta, group_colours = c(Library = "#0072B2")), "plotly")
  share <- c(r1 = 0.2, r4 = 0.7)
  b <- plotly::plotly_build(megabrowser_cds_share_plot(share, list(a = "r4", b = "r1"), c(b = "#000002")))
  expect_s3_class(b, "plotly")
})

test_that("report-derived subsets keep the group colours", {
  md <- data.frame(Run = paste0("r", 1:6), BioProject = c("P1", "P1", "P2", "P2", "P3", "P3"))
  x <- rc_subset(list(a = c("r1", "r3", "r5"), b = c("r2", "r4", "r6")), "Homo sapiens", colours = c(a = "#010101", b = "#020202"))
  capped <- rc_subset_cap_per_study(x, md, 1L)
  expect_identical(capped$colours, x$colours)
})
