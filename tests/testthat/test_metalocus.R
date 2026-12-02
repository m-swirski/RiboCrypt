context("Meta-loci level")
library(RiboCrypt)

# toy motif table: 12 positions (-6 .. 5), 4 libraries; L1/L2 frame 0 periodic, L3 flat, L4 empty
metalocus_toy_dir <- function() {
  dir <- tempfile("metaloci")
  dir.create(dir)
  pos <- -6:5
  tab <- data.frame(L1 = ifelse(pos %% 3 == 0, 9, 1), L2 = ifelse(pos %% 3 == 0, 30, 0),
                    L3 = rep(2, 12), L4 = rep(0, 12))
  fst::write_fst(tab, file.path(dir, "meta_collection_table_TIS.fst"))
  fst::write_fst(tab, file.path(dir, "meta_collection_table_PP.fst"))
  fst::write_fst(tab, file.path(dir, "meta_collection_table_TTS.fst"))
  fst::write_fst(data.frame(Run = names(tab)), file.path(dir, "motif_manifest.fst"))
  dir
}

test_that("motif files and labels", {
  dir <- metalocus_toy_dir()
  f <- metalocus_motif_files(dir)
  expect_equal(names(f), c("TIS", "TTS", "PP"))
  ch <- metalocus_motif_choices(c("TIS", "TTS", "PP", "RP", "XYZ"))
  expect_equal(unname(ch), c("TIS", "TTS", "PP", "RP", "XYZ"))
  expect_equal(names(ch)[3:4], c("Pro-Pro motifs (PP)", "Arg-Pro motifs (RP)"))
  expect_equal(metalocus_positions(600)[c(1, 301, 600)], c(-300L, 0L, 299L))
})

test_that("groups from subset or all libraries", {
  runs <- c("L1", "L2", "L3", "L4")
  g <- metalocus_groups(NULL, runs)
  expect_equal(levels(g$group), "All")
  expect_equal(g$Run, runs)
  s <- rc_subset(list(b = c("L1", "L9"), a = c("L3")), "Homo sapiens")
  g <- metalocus_groups(s, runs)
  expect_equal(g$Run, c("L1", "L3")) # subset display order (b first, as given)
  expect_equal(levels(g$group), c("b", "a"))
  expect_equal(attr(g, "missing"), "L9")
})

test_that("read only the window rows and the requested columns", {
  dir <- metalocus_toy_dir()
  m <- metalocus_read(file.path(dir, "meta_collection_table_TIS.fst"), c("L2", "L1", "nope"), c(-3, 2))
  expect_equal(dim(m), c(2L, 6L))
  expect_equal(rownames(m), c("L2", "L1"))
  expect_equal(colnames(m), as.character(-3:2))
  expect_equal(unname(m["L2", ]), c(30, 0, 0, 30, 0, 0))
  m2 <- metalocus_read(file.path(dir, "meta_collection_table_TIS.fst"), "L1", c(-100, 100))
  expect_equal(colnames(m2), as.character(-6:5))
  expect_error(metalocus_read(file.path(dir, "meta_collection_table_TIS.fst"), "nope", c(-3, 2)))
  # TTS tables are anchored on the last stop codon nt: position 0 is moved to the first nt
  expect_equal(metalocus_positions(600, "TTS")[c(1, 299, 600)], c(-298L, 0L, 301L))
  m3 <- metalocus_read(file.path(dir, "meta_collection_table_TTS.fst"), "L2", c(-3, 2), "TTS")
  expect_equal(unname(m3[1, ]), c(0, 0, 30, 0, 0, 30)) # stored positions -5 .. 0
})

test_that("libraries below the P-site minimum are left out", {
  dir <- metalocus_toy_dir()
  groups <- metalocus_groups(NULL, c("L1", "L2", "L3", "L4"))
  res <- metalocus_compute(file.path(dir, "meta_collection_table_TIS.fst"), groups, c(-6, 5), min_psites = 30)
  expect_equal(sort(rownames(res$counts)), c("L1", "L2"))
  expect_equal(res$n_low, 2L)
  expect_error(metalocus_compute(file.path(dir, "meta_collection_table_TIS.fst"), groups, c(-6, 5), min_psites = 1e6))
})

test_that("normalisation", {
  m <- rbind(a = c(1, 3, 0, 0), b = c(0, 0, 0, 0))
  expect_equal(unname(rowSums(libmatrix_normalise(m, "share"))), c(1, 0))
  z <- libmatrix_normalise(m, "z")
  expect_equal(unname(z["a", ]), unname((m["a", ] - 1) / stats::sd(m["a", ])))
  expect_equal(unname(z["b", ]), rep(0, 4))
  expect_identical(libmatrix_normalise(m, "raw"), m)
})

test_that("row order, bins and binned means", {
  m <- rbind(x = c(1, 1, 1, 1), y = c(0, 9, 1, 1), z = c(5, 5, 5, 5))
  colnames(m) <- c("-1", "0", "1", "2")
  groups <- factor(c("g2", "g1", "g2"), levels = c("g1", "g2"))
  expect_equal(libmatrix_row_order(m, groups, "depth"), c(2L, 3L, 1L))
  expect_equal(libmatrix_row_order(m, groups, "anchor")[1], 2L)
  g <- factor(rep(c("a", "b"), c(90, 10)))
  b <- libmatrix_row_bins(g, 20)
  expect_equal(length(unique(b)), 20L)
  expect_true(max(libmatrix_row_bins(factor(rep(c("a", "b", "c"), c(97, 2, 1))), 10)) <= 12)
  expect_true(all(tapply(b, g, function(x) all(diff(x) >= 0))))
  expect_length(intersect(b[g == "a"], b[g == "b"]), 0)
  expect_equal(libmatrix_row_bins(g, 500), 1:100)
  expect_equal(unname(libmatrix_bin_rows(matrix(1:4, 4), c(1, 1, 2, 2))[, 1]), c(1.5, 3.5))
})

test_that("codon intensity is bright for periodic and dim for frame-flat signal", {
  dir <- metalocus_toy_dir()
  m <- metalocus_read(file.path(dir, "meta_collection_table_TIS.fst"), c("L1", "L3", "L4"), c(-6, 5))
  v <- metalocus_codon_intensity(m)
  expect_true(all(v >= 0 & v <= 1))
  expect_true(all(v["L1", as.character(c(-6, -3, 0, 3))] > v["L1", as.character(c(-5, -4, 1, 2))]))
  expect_equal(length(unique(round(v["L3", ], 8))), 1L)
  expect_true(all(v["L3", ] < 0.5))
  expect_equal(unname(v["L4", ]), rep(0, 12))
})

test_that("group profiles and frame shares", {
  dir <- metalocus_toy_dir()
  groups <- metalocus_groups(rc_subset(list(per = c("L1", "L2"), flat = c("L3", "L4")), "Homo sapiens"),
                             c("L1", "L2", "L3", "L4"))
  res <- metalocus_compute(file.path(dir, "meta_collection_table_TIS.fst"), groups, c(-6, 5), "share", "depth", "TIS")
  expect_equal(nrow(res$counts), 3L) # L4 has no P-sites: always left out
  expect_equal(res$n_low, 1L)
  expect_equal(res$region, c(-6L, 5L)) # TIS flank does not fit: whole window
  p <- res$profile
  expect_equal(sort(unique(as.character(p$group))), c("flat", "per"))
  expect_equal(p[group == "per", sum(value)], 1)
  expect_equal(p[group == "flat", unique(libraries)], 1L)
  fs <- res$frame_share
  expect_equal(fs[group == "per" & frame == 0, share], (36 / 44 + 1) / 2)
  expect_equal(fs[group == "flat", libraries][1], 1L)
  expect_equal(fs[group == "flat", share], rep(1 / 3, 3))
  tab <- metalocus_library_table(res)
  expect_equal(names(tab)[1:3], c("Run", "group", "-6"))
  expect_equal(nrow(tab), 3L)
})

test_that("frame region follows the coding side of the anchor", {
  expect_equal(metalocus_frame_region("TIS", c(-60L, 90L)), c(15L, 90L))
  expect_equal(metalocus_frame_region("TTS", c(-90L, 60L)), c(-90L, -15L))
  expect_equal(metalocus_frame_region("PP", c(-30L, 30L)), c(-30L, 30L))
  expect_equal(metalocus_frame_region("TIS", c(-60L, 9L)), c(-60L, 9L))
})

test_that("plot builders return plotly objects", {
  dir <- metalocus_toy_dir()
  groups <- metalocus_groups(NULL, c("L1", "L2", "L3", "L4"))
  res <- metalocus_compute(file.path(dir, "meta_collection_table_TIS.fst"), groups, c(-6, 5), "z", "anchor", "TIS")
  for (p in list(metalocus_heatmap_plot(res, "frame", cap = 2), metalocus_heatmap_plot(res, "value"),
                 libmatrix_frame_profile_plot(res$profile, metalocus_value_label(res$normalise)),
                 libmatrix_frame_share_plot(res$frame_share, res$region))) {
    expect_s3_class(p, "plotly")
    expect_silent(plotly::plotly_build(p))
  }
})
