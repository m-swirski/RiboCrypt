test_that("evidence lists only the columns a table has", {
  row <- translon_prepare_table(data.table::data.table(type = "uORF", F1 = 8, F2 = 1, F3 = 1, ORFScores = 3.2,
                                                       coordinates = "1:1-9:+", library = "all_merged-X"))
  ev <- translon_evidence_items(row)
  expect_equal(ev$label, c("P-sites", "In-frame share", "ORF score", "Called from"))
  expect_equal(ev$value[2], "80%")
  expect_true(all(nzchar(ev$help)))
  expect_error(translon_evidence_items(rbind(row, row)))
})

test_that("TI support classes, ratio, flag and rank", {
  expect_equal(translon_ti_classify(c(60, 20, 2, 60, 30), c(2, 2, 0.1, 2, 2), c(100, 100, 100, 5, NA)),
               c("strong", "peak", "none", "low coverage", "low coverage"))
  expect_equal(translon_ti_ratio(10, 0), 100)
  expect_equal(translon_ti_flag(c("near-cognate", "ATG", "near-cognate", "other"), c("none", "none", "strong", "none")),
               c(TRUE, FALSE, FALSE, TRUE))
  expect_equal(translon_ti_rank(c(5, 20, 20, NA), c(1, 3, 9, 0)), c(3L, 2L, 1L, 4L))
  help <- translon_ti_help()
  for (s in c("Świrski", "0.45", "71%", "31%", "circular", "harringtonine")) expect_match(help, s, fixed = TRUE)
})

test_that("bigWig sums use overlap widths and absolute scores", {
  cov <- GenomicRanges::GRanges("1", IRanges::IRanges(c(1, 11), c(10, 20)), score = c(2, -1))
  q <- GenomicRanges::GRanges("1", IRanges::IRanges(c(9, 30, 1), c(12, 40, 20)))
  expect_equal(translon_ti_sum(cov, q), c(2 * 2 + 2 * 1, 0, 30))
  expect_equal(translon_ti_sum(GenomicRanges::GRanges(), q), c(0, 0, 0))
  rle <- IRanges::RleList(`1` = S4Vectors::Rle(c(rep(2, 10), rep(-1, 10))))
  expect_equal(translon_ti_sum_rle(rle, q), c(6, 0, 30))
  expect_equal(translon_ti_sum_rle(rle, GenomicRanges::GRanges("9", IRanges::IRanges(1, 2))), 0)
})

test_that("candidates share transcript and stop; regions use the leader when the start is in it", {
  x <- translon_prepare_table(data.table::data.table(
    ensembl_tx_name = c("T", "T", "T", "U"), type = "uORF",
    coordinates = c("1:100-130:+", "1:112-130:+", "1:100-160:+", "1:100-130:+")))
  stops <- translon_stop_keys(x$coordinates)
  expect_equal(stops[1:2], c("1:130:+", "1:130:+"))
  expect_equal(translon_stop_keys("1:100-130:-"), "1:100:-")
  expect_equal(translon_ti_candidates(x, 1L, stops), 1:2)
  expect_equal(translon_ti_candidates(x, 4L, stops), 4L)
  grl <- GenomicRanges::GRangesList(GenomicRanges::GRanges("1", IRanges::IRanges(100, 130), "+"),
                                    GenomicRanges::GRanges("1", IRanges::IRanges(300, 330), "+"))
  leaders <- GenomicRanges::GRangesList(T = GenomicRanges::GRanges("1", IRanges::IRanges(50, 200), "+"))
  tx <- GenomicRanges::GRangesList(T = GenomicRanges::GRanges("1", IRanges::IRanges(50, 900), "+"))
  reg <- translon_ti_regions(grl, leaders, tx, c("T", "T"))
  expect_equal(GenomicRanges::start(reg$start), c(100L, 300L)); expect_equal(GenomicRanges::width(reg$start), c(3L, 3L))
  expect_equal(GenomicRanges::end(reg$region[[1]]), 200L)   # start in the leader
  expect_equal(GenomicRanges::end(reg$region[[2]]), 900L)   # start outside: transcript
})

test_that("on-demand support from coverage; product join; track and product lookup", {
  starts <- GenomicRanges::GRanges("1", IRanges::IRanges(c(100, 120), width = 3), "+")
  regions <- GenomicRanges::GRangesList(GenomicRanges::GRanges("1", IRanges::IRanges(1, 200), "+"),
                                        GenomicRanges::GRanges("1", IRanges::IRanges(1, 200), "+"))
  v <- rep(1, 300); v[100:102] <- 20
  cov <- list(forward = IRanges::RleList(`1` = S4Vectors::Rle(v)), reverse = IRanges::RleList(`1` = S4Vectors::Rle(0, 300)))
  res <- translon_ti_support_compute(starts, regions, cov)
  expect_equal(res$ti_start, c(60, 3))
  expect_equal(res$ti_background, c(185 / 185, 242 / 185))
  expect_equal(res$ti_support, c("strong", "none"))
  dir <- withr::local_tempdir()
  merged <- file.path(dir, "all_merged-X"); bw <- file.path(paste0(merged, "_TI"), "bigwig")
  expect_null(translon_ti_track_files(merged, "X x", option = NULL))
  dir.create(bw, recursive = TRUE); file.create(file.path(bw, c("all_forward.bigWig", "all_reverse.bigWig")))
  expect_named(translon_ti_track_files(merged, "X x", option = NULL), c("forward", "reverse"))
  expect_null(translon_ti_track_files(file.path(dir, "other"), "X x", option = c(`Y y` = paste0(merged, "_TI"))))
  expect_named(translon_ti_track_files(NA, "X x", option = c(`X x` = paste0(merged, "_TI"))), c("forward", "reverse"))
  ref <- file.path(dir, "ref"); dir.create(file.path(ref, "predicted_translons"), recursive = TRUE)
  expect_null(translon_ti_product_path(ref, option = NULL))
  product <- data.table::data.table(ensembl_tx_name = c("T", "U"), coordinates = c("1:1-9:+", "1:5-9:+"),
                                    ti_start = c(9, 1), ti_ratio = c(20, 1), ti_support = c("strong", "none"))
  fst::write_fst(product, file.path(ref, "predicted_translons", "translon_ti_support.fst"))
  expect_match(translon_ti_product_path(ref, option = NULL), "translon_ti_support.fst$")
  rows <- data.table::data.table(ensembl_tx_name = c("U", "T", "Z"), coordinates = c("1:5-9:+", "1:1-9:+", "1:1-3:+"))
  j <- translon_ti_from_product(product, rows)
  expect_equal(j$ti_support, c("none", "strong", NA))
})

test_that("product columns join onto the table and feed the TI filter", {
  x <- translon_prepare_table(data.table::data.table(ensembl_tx_name = c("T", "T", "U"), type = "uORF",
    start_codons = c("CTG", "ATG", "CTG"), coordinates = c("1:1-9:+", "1:4-9:+", "2:1-9:+")))
  product <- data.table::data.table(ensembl_tx_name = c("T", "T"), coordinates = c("1:1-9:+", "1:4-9:+"),
                                    ti_ratio = c(1.234, 40), ti_support = c("none", "strong"), ti_rank = c(2L, 1L))
  y <- translon_add_ti_columns(x, product)
  expect_equal(y$ti_support, c("none", "strong", NA)); expect_equal(y$ti_ratio[1], 1.23)
  expect_equal(y$ti_rank, c(2L, 1L, NA)); expect_equal(y$near_cognate_without_ti, c(TRUE, FALSE, FALSE))
  expect_false("ti_support" %in% names(x))
  s <- translon_filter_spec(y)
  expect_equal(s$ti, c("none", "strong"))
  expect_equal(translon_apply_filters(y, list(ti = "strong"))$rc_row, 2L)
})
