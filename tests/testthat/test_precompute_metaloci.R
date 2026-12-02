context("Meta-loci precompute on the product contract")
library(RiboCrypt)

# Synthetic collection: <tmp>/all_samples-Toy/meta_collection_tables with three anchors of
# 60 positions x 9 libraries (whole-number P-sites, one empty library), staged products elsewhere.
pm_toy <- function(env = parent.frame()) {
  root <- tempfile("pm_metaloci")
  coll <- file.path(root, "all_samples-Toy")
  dir <- file.path(coll, "meta_collection_tables")
  dir.create(dir, recursive = TRUE)
  set.seed(42)
  runs <- paste0("SRR", 1:9)
  for (a in c("TIS", "TTS", "PP")) {
    tab <- as.data.frame(matrix(as.numeric(rpois(60 * 9, 40)), 60, 9, dimnames = list(NULL, runs)))
    tab$SRR9 <- 0
    fst::write_fst(tab, file.path(dir, sprintf("meta_collection_table_%s.fst", a)))
  }
  saveRDS(list(anchors = c("TIS", "TTS", "PP"), extension = 30), file.path(dir, "motif_params.rds"))
  stage <- file.path(root, "stage")
  # ratio 0: the toy tables are tiny, always read the product when it is a hit (rule tested below)
  withr::local_options(list(RiboCrypt.product_root = stage, RiboCrypt.product_root_first = FALSE,
                            RiboCrypt.metaloci_matrix_min_ratio = 0), .local_envir = env)
  withr::defer(unlink(root, recursive = TRUE), envir = env)
  list(coll = coll, dir = dir, stage = stage, runs = runs, files = metalocus_motif_files(dir))
}
pm_strip <- function(x) { attr(x, "rc_product") <- NULL; x }
pm_subsets <- function(runs) list(all = runs, some = runs[c(7, 2, 5)], one = runs[4], extra = c("nope", runs[3:1]))
pm_windows <- list(c(-6L, 11L), c(-30L, 29L), c(-100L, 100L), c(0L, 0L), c(12L, -9L))

test_that("registration is explicit and idempotent", {
  ids <- rc_register_metaloci_products()
  expect_equal(ids, c("metaloci_library_matrix", "metaloci_stored_loci"))
  p <- rc_products("metaloci_library_matrix")
  expect_true(p$keyed)
  expect_equal(p$scope, "collection")
  expect_equal(rc_product_file(p, "TIS"), "metaloci_library_matrix_TIS.fst")
})

test_that("without a product the reader is the live path (miss)", {
  toy <- pm_toy()
  for (a in names(toy$files)) for (w in pm_windows) {
    live <- metalocus_read(toy$files[[a]], toy$runs, w, a)
    got <- metalocus_counts_get(toy$coll, toy$files[[a]], a, toy$runs, w)
    expect_identical(pm_strip(got), live)
    info <- rc_product_info(got)
    expect_equal(info$source, "live")
    expect_equal(info$status, "miss")
  }
  expect_match(rc_product_label(rc_product_info(got)), "^computed live")
  # no collection directory at all
  got <- metalocus_counts_get(NULL, toy$files[["TIS"]], "TIS", toy$runs, c(-6L, 11L))
  expect_identical(pm_strip(got), metalocus_read(toy$files[["TIS"]], toy$runs, c(-6L, 11L), "TIS"))
})

test_that("precomputed matrix is identical to the live read for subsets, windows and anchors", {
  toy <- pm_toy()
  built <- metalocus_products_build(toy$coll, toy$stage)
  expect_equal(built$key, c("TIS", "TTS", "PP"))
  expect_true(all(file.exists(built$path)))
  expect_true(all(startsWith(built$path, file.path(toy$stage, "all_samples-Toy", "app_products"))))
  n <- 0L
  for (a in names(toy$files)) for (runs in pm_subsets(toy$runs)) for (w in pm_windows) {
    live <- metalocus_read(toy$files[[a]], runs, w, a)
    got <- metalocus_counts_get(toy$coll, toy$files[[a]], a, runs, w)
    expect_equal(rc_product_info(got)$source, "precomputed")
    expect_identical(pm_strip(got), live)
    n <- n + 1L
  }
  expect_equal(n, 3L * 4L * 5L)
  # TTS: position 0 is the first nt of the stop codon (stored row 29 of 60), also from the product
  got <- metalocus_counts_get(toy$coll, toy$files[["TTS"]], "TTS", "SRR2", c(0L, 2L))
  raw <- fst::read_fst(toy$files[["TTS"]], columns = "SRR2")$SRR2
  expect_equal(colnames(got), c("0", "1", "2"))
  expect_equal(unname(got[1, ]), raw[29:31])
  expect_match(rc_product_label(rc_product_info(got)), "^precomputed [0-9]{4}-")
  expect_s3_class(rc_product_badge(rc_product_info(got)), "shiny.tag")
  # same error as the live path when no library matches
  expect_error(metalocus_counts_get(toy$coll, toy$files[["TIS"]], "TIS", "nope", c(-3L, 2L)), "None of the selected libraries")
  expect_error(metalocus_read(toy$files[["TIS"]], "nope", c(-3L, 2L)), "None of the selected libraries")
})

test_that("metalocus_view() output is identical from precomputed and live counts", {
  toy <- pm_toy()
  metalocus_products_build(toy$coll, toy$stage)
  subset <- rc_subset(list(b = toy$runs[c(8, 1, 9)], a = toy$runs[c(3, 5, 6)]), "Homo sapiens")
  for (s in list(NULL, subset)) for (a in names(toy$files)) for (w in list(c(-6L, 11L), c(-30L, 29L))) {
    groups <- metalocus_groups(s, toy$runs)
    for (nm in c("share", "z", "raw")) for (ob in c("anchor", "depth")) for (mp in c(0, 500)) {
      live <- metalocus_view(metalocus_read(toy$files[[a]], groups$Run, w, a), groups, nm, ob, a, mp)
      pre_counts <- metalocus_counts_get(toy$coll, toy$files[[a]], a, groups$Run, w)
      expect_equal(rc_product_info(pre_counts)$source, "precomputed")
      expect_identical(metalocus_view(pre_counts, groups, nm, ob, a, mp), live)
    }
  }
  pre <- metalocus_view(metalocus_counts_get(toy$coll, toy$files[["TIS"]], "TIS", toy$runs, c(-6L, 11L)),
                        metalocus_groups(NULL, toy$runs))
  live <- metalocus_compute(toy$files[["TIS"]], metalocus_groups(NULL, toy$runs), c(-6L, 11L))
  expect_identical(pre$intensity, live$intensity)
  expect_identical(pre$peak, live$peak)
  expect_identical(pre$frame_share, live$frame_share)
})

test_that("a changed motif table makes the product stale: live values, still equal", {
  toy <- pm_toy()
  metalocus_products_build(toy$coll, toy$stage)
  file <- toy$files[["TIS"]]
  tab <- fst::read_fst(file)
  tab$SRR1 <- tab$SRR1 + 7
  tab$SRR10 <- 3
  fst::write_fst(tab, file)
  Sys.setFileTime(file, Sys.time() + 60)
  runs <- c("SRR10", "SRR1", "SRR4")
  got <- metalocus_counts_get(toy$coll, file, "TIS", runs, c(-6L, 11L))
  info <- rc_product_info(got)
  expect_equal(info$source, "live")
  expect_equal(info$status, "stale")
  expect_match(info$reason, "input file")
  expect_identical(pm_strip(got), metalocus_read(file, runs, c(-6L, 11L), "TIS"))
  expect_equal(rownames(got), runs)   # the new library is there: the old product was not used
  expect_match(rc_product_label(info), "stale")
  # the other anchors are still hits
  expect_equal(rc_product_info(metalocus_counts_get(toy$coll, toy$files[["PP"]], "PP", toy$runs, c(-6L, 11L)))$source, "precomputed")
  # rebuilt: hit again, with the new values
  metalocus_products_build(toy$coll, toy$stage, anchors = "TIS")
  got <- metalocus_counts_get(toy$coll, file, "TIS", runs, c(-6L, 11L))
  expect_equal(rc_product_info(got)$source, "precomputed")
  expect_identical(pm_strip(got), metalocus_read(file, runs, c(-6L, 11L), "TIS"))
})

test_that("version change, missing manifest and layout drift fall back to the live path", {
  toy <- pm_toy()
  built <- metalocus_products_build(toy$coll, toy$stage)
  file <- toy$files[["TIS"]]
  live <- metalocus_read(file, toy$runs, c(-6L, 11L), "TIS")
  path <- built$path[built$key == "TIS"]
  mpath <- rc_product_manifest_path(path, "metaloci_library_matrix", "TIS")
  man <- readRDS(mpath)

  # layout drift 1: a position column is gone
  full <- fst::read_fst(path)
  fst::write_fst(full[, setdiff(names(full), "r30")], path)
  got <- metalocus_counts_get(toy$coll, file, "TIS", toy$runs, c(-6L, 11L))
  expect_equal(rc_product_info(got)$source, "live")
  expect_equal(rc_product_info(got)$status, "schema")
  expect_match(rc_product_label(rc_product_info(got)), "old layout")
  expect_identical(pm_strip(got), live)
  # ... but a window that does not need the column is still served
  got <- metalocus_counts_get(toy$coll, file, "TIS", toy$runs, c(3L, 11L))
  expect_equal(rc_product_info(got)$source, "precomputed")
  expect_identical(pm_strip(got), metalocus_read(file, toy$runs, c(3L, 11L), "TIS"))
  # layout drift 2: a position column of the wrong type
  bad <- full; bad$r30 <- as.character(bad$r30)
  fst::write_fst(bad, path)
  got <- metalocus_counts_get(toy$coll, file, "TIS", toy$runs, c(-6L, 11L))
  expect_equal(rc_product_info(got)$status, "schema")
  expect_identical(pm_strip(got), live)
  # layout drift 3: no Run column
  fst::write_fst(full[, -1L], path)
  got <- metalocus_counts_get(toy$coll, file, "TIS", toy$runs, c(-6L, 11L))
  expect_equal(rc_product_info(got)$status, "schema")
  expect_identical(pm_strip(got), live)
  fst::write_fst(full, path)
  expect_equal(rc_product_info(metalocus_counts_get(toy$coll, file, "TIS", toy$runs, c(-6L, 11L)))$source, "precomputed")

  # version of the file older than the registry
  old <- man; old$version <- 0L
  saveRDS(old, mpath)
  got <- metalocus_counts_get(toy$coll, file, "TIS", toy$runs, c(-6L, 11L))
  expect_equal(rc_product_info(got)$status, "stale")
  expect_identical(pm_strip(got), live)
  # manifest without the position count
  odd <- man; odd$params <- NULL
  saveRDS(odd, mpath)
  got <- metalocus_counts_get(toy$coll, file, "TIS", toy$runs, c(-6L, 11L))
  expect_equal(rc_product_info(got)$source, "live")
  expect_identical(pm_strip(got), live)
  # no manifest (crashed build)
  unlink(mpath)
  got <- metalocus_counts_get(toy$coll, file, "TIS", toy$runs, c(-6L, 11L))
  expect_equal(rc_product_info(got)$status, "stale")
  expect_identical(pm_strip(got), live)
  # unreadable product file
  saveRDS(man, mpath)
  writeLines("not an fst file", path)
  got <- metalocus_counts_get(toy$coll, file, "TIS", toy$runs, c(-6L, 11L))
  expect_equal(rc_product_info(got)$source, "live")
  expect_identical(pm_strip(got), live)
})

test_that("the builder refuses Bio_data and the product is found in the collection directory too", {
  toy <- pm_toy()
  expect_error(metalocus_products_build(toy$coll, file.path(toy$stage, "Bio_data", "x")), "Bio_data")
  # built into <collection>/app_products (the published location): found without the staging option
  metalocus_products_build(toy$coll, dirname(toy$coll), anchors = "PP")
  withr::local_options(list(RiboCrypt.product_root = NULL))
  got <- metalocus_counts_get(toy$coll, toy$files[["PP"]], "PP", toy$runs[2:3], c(-6L, 11L))
  expect_equal(rc_product_info(got)$source, "precomputed")
  expect_identical(pm_strip(got), metalocus_read(toy$files[["PP"]], toy$runs[2:3], c(-6L, 11L), "PP"))
  expect_equal(rc_product_info(metalocus_counts_get(toy$coll, toy$files[["TIS"]], "TIS", toy$runs, c(-6L, 11L)))$status, "miss")
})

# Stored loci-as-rows: the indexed collection coverage is replaced by a deterministic fake
# (locus = start / 1000; 12 loci of 60 nt, locus 4 has a short table = "incomplete").
pm_fake_ranges <- function(calls = NULL) {
  function(path, grl, columns) {
    if (is.environment(calls)) calls$n <- calls$n + length(grl)
    lapply(seq_along(grl), function(i) {
      id <- BiocGenerics::start(grl[[i]])[1] %/% 1000L
      set.seed(id)
      all_runs <- paste0("SRR", 1:9)
      m <- matrix(as.numeric(rpois(60 * 9, 0.4)), 60, 9, dimnames = list(NULL, all_runs))
      if (id == 4L) m <- m[1:50, , drop = FALSE]
      data.table::as.data.table(m[, columns, drop = FALSE])
    })
  }
}
pm_toy_loci <- function(toy, n = 12L) {
  loci <- function(k) {
    w <- GenomicRanges::GRangesList(lapply(seq_len(n), function(i) {
      GenomicRanges::GRanges("chr1", IRanges::IRanges(1000L * (i + k), width = 60L), "+")
    }))
    names(w) <- paste0("ENST", seq_len(n) + k)
    w
  }
  qs2::qs_save(list(TIS = loci(0L), PP = loci(100L)), file.path(toy$dir, "motif_regions.qs"))
}

test_that("stored loci-as-rows: precomputed aggregate identical to metalocus_aggregate()", {
  testthat::skip_if_not_installed("qs2")
  toy <- pm_toy()
  pm_toy_loci(toy)
  calls <- new.env(); calls$n <- 0L
  testthat::local_mocked_bindings(load_collection_ranges = pm_fake_ranges(calls))
  index <- file.path(toy$coll, "collection_tables_indexed", "coverage_index.fst")
  subset <- rc_subset(list(b = toy$runs[c(8, 1, 9)], a = toy$runs[c(3, 5, 6)]), "Homo sapiens")
  live_of <- function(anchor, n, groups) metalocus_aggregate(metalocus_stored_loci(toy$dir, anchor, n), index, groups)

  # miss: live
  g_all <- metalocus_groups(NULL, toy$runs)
  got <- metalocus_stored_loci_get(toy$coll, toy$dir, "TIS", 5L, index, g_all)
  expect_equal(rc_product_info(got)$source, "live")
  expect_identical(pm_strip(got), live_of("TIS", 5L, g_all))

  built <- metalocus_products_build(toy$coll, toy$stage, loci = 8L, index = index)
  expect_equal(sum(built$product == "metaloci_stored_loci"), 2L)   # TTS has no stored loci
  calls$n <- 0L
  for (a in c("TIS", "PP")) for (s in list(NULL, subset)) for (n in c(1L, 3L, 5L, 8L)) {
    groups <- metalocus_groups(s, toy$runs)
    got <- metalocus_stored_loci_get(toy$coll, toy$dir, a, n, index, groups)
    expect_equal(rc_product_info(got)$source, "precomputed")
    expect_equal(calls$n, 0L)                       # no coverage read
    live <- live_of(a, n, groups); calls$n <- 0L
    expect_identical(pm_strip(got), live)
    expect_equal(got$incomplete, as.integer(a == "TIS" && n >= 4L))   # the short locus is left out
    # the loci-as-rows view built from it
    win <- got$positions >= -6 & got$positions <= 11
    got$loci <- got$loci[, win, , drop = FALSE]; live$loci <- live$loci[, win, , drop = FALSE]
    expect_identical(metalocus_loci_rows(got, NULL, "share"), metalocus_loci_rows(live, NULL, "share"))
  }
  # more loci than stored (and more exist): live, equal
  got <- metalocus_stored_loci_get(toy$coll, toy$dir, "TIS", 10L, index, g_all)
  expect_equal(rc_product_info(got)$source, "live")
  expect_match(rc_product_info(got)$reason, "needs 10 loci")
  expect_identical(pm_strip(got), live_of("TIS", 10L, g_all))
  # anchor without stored loci: NULL, as the live path
  expect_null(metalocus_stored_loci_get(toy$coll, toy$dir, "TTS", 5L, index, g_all))

  # all loci of the sample stored: any larger request is served
  metalocus_products_build(toy$coll, toy$stage, anchors = "TIS", loci = 2000L, index = index,
                           products = "metaloci_stored_loci")
  got <- metalocus_stored_loci_get(toy$coll, toy$dir, "TIS", 2000L, index, g_all)
  expect_equal(rc_product_info(got)$source, "precomputed")
  expect_identical(pm_strip(got), live_of("TIS", 2000L, g_all))

  # the locus sample changes: stale, live, equal
  pm_toy_loci(toy, n = 11L)
  Sys.setFileTime(file.path(toy$dir, "motif_regions.qs"), Sys.time() + 60)
  got <- metalocus_stored_loci_get(toy$coll, toy$dir, "TIS", 5L, index, g_all)
  expect_equal(rc_product_info(got)$status, "stale")
  expect_equal(rc_product_info(got)$source, "live")
  expect_identical(pm_strip(got), live_of("TIS", 5L, g_all))
})

test_that("Meta-loci page: stored source goes through the contract, same result with and without the product", {
  toy <- pm_toy()
  df <- ORFik::ORFik.template.experiment()
  df@resultFolder <- toy$coll
  skip_if_not(identical(ORFik::resFolder(df), toy$coll))
  # the template organism has no predicted translon table (metalocus_annotation_choices(character())
  # fails on zero types: reported to the lead, not part of this test)
  testthat::local_mocked_bindings(metalocus_annotation_choices = function(...) c(`Annotated CDS` = "CDS"))
  run_page <- function() {
    out <- NULL
    suppressWarnings(shiny::testServer(metalocus_server, args = list(subset = shiny::reactive(NULL), collection = shiny::reactive(df)), {
      session$setInputs(source = "stored", motif = "TTS", window = c(-6L, 11L), normalise = "share", order_by = "anchor",
                        min_psites = 100, heatmap_mode = "frame", anchor = "start", max_loci = 500)
      res <- result()
      out <<- list(result = res, summary = paste(as.character(output$summary$html), collapse = ""),
                   peaks = session$returned$metrics_out())
    }))  # warnings of the mock session and of plots that are not part of this test
    out
  }
  live <- run_page()
  expect_equal(live$result$product$source, "live")
  expect_match(live$summary, "8 libraries in 1 group")
  expect_match(live$summary, "computed live: no precomputed table")
  metalocus_products_build(toy$coll, toy$stage)
  pre <- run_page()
  expect_equal(pre$result$product$source, "precomputed")
  expect_match(pre$summary, "rc-product-precomputed")
  expect_match(pre$summary, "8 libraries in 1 group")
  strip <- function(r) { r$product <- NULL; r }
  expect_identical(strip(pre$result), strip(live$result))
  expect_identical(pre$peaks, live$peaks)
  groups <- metalocus_groups(NULL, toy$runs)
  expect_identical(strip(pre$result), metalocus_view(metalocus_read(toy$files[["TTS"]], toy$runs, c(-6L, 11L), "TTS"),
                                                     groups, "share", "anchor", "TTS", 100))
})

test_that("small subsets with wide windows are read directly (cheaper), same matrix, honest label", {
  toy <- pm_toy()
  metalocus_products_build(toy$coll, toy$stage)
  file <- toy$files[["TIS"]]
  withr::local_options(list(RiboCrypt.metaloci_matrix_min_ratio = 1))   # product when libraries >= positions
  wide <- metalocus_counts_get(toy$coll, file, "TIS", toy$runs, c(-30L, 29L))      # 9 libraries, 60 positions
  expect_equal(rc_product_info(wide)$source, "live")
  expect_equal(rc_product_info(wide)$status, "hit")
  expect_match(rc_product_label(rc_product_info(wide)), "computed live: small subset")
  expect_identical(pm_strip(wide), metalocus_read(file, toy$runs, c(-30L, 29L), "TIS"))
  narrow <- metalocus_counts_get(toy$coll, file, "TIS", toy$runs, c(0L, 5L))       # 9 libraries, 6 positions
  expect_equal(rc_product_info(narrow)$source, "precomputed")
  expect_identical(pm_strip(narrow), metalocus_read(file, toy$runs, c(0L, 5L), "TIS"))
  few <- metalocus_counts_get(toy$coll, file, "TIS", toy$runs[1:3], c(0L, 5L))     # 3 libraries, 6 positions
  expect_equal(rc_product_info(few)$source, "live")
  expect_identical(pm_strip(few), metalocus_read(file, toy$runs[1:3], c(0L, 5L), "TIS"))
})
