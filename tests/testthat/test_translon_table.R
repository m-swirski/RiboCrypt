translon_test_table <- function() {
  data.table::data.table(
    ensembl_tx_name = c("TX1", "TX1", "TX1", "TX2", "TX3"),
    ensembl_gene_id = c("G1", "G1", "G1", "G2", "G3"),
    external_gene_name = c("ATF4", "ATF4", "ATF4", "", "XBP1"),
    type = c("uORF", "uORF", "dORF", "NTE", "weird"),
    length = c(9L, 6L, 30L, 3L, 12L),
    start_codons = c("ATG", "CTG", "ACG", "TTA", NA),
    F1 = c(10, 4, 0, 6, 1), F2 = c(0, 1, 0, 2, 1), F3 = c(0, 1, 0, 2, 1),
    ORFScores = c(5, 1, NA, 2, -1),
    coordinates = c("1:100-108:+", "1:103-108:+", "1:500-529:+", "2:50-61:-", "3:1-12:+"),
    sequence_AA = c("MAA*", "MA*", "MAAAAAAAA*", "MAAA*", "MAAA*"),
    biotype = c("protein_coding", "protein_coding", "protein_coding", "lncRNA", "protein_coding"))
}

test_that("classes keep the display order, labels and colours", {
  expect_equal(translon_class_order(c("dORF", "zz", "uORF", NA, "uORF", "aa")), c("uORF", "dORF", "aa", "zz"))
  expect_equal(translon_class_label(c("INTRONS", "ncORF", "new")), c("intron ORF", "ncRNA ORF", "new"))
  cols <- translon_class_colors(c("uORF", "other"))
  expect_named(cols, c("uORF", "other"))
  expect_true(all(grepl("^#", cols)))
  expect_true(all(names(translon_class_labels()) %in% names(translon_class_help())))
})

test_that("start codon classes", {
  expect_equal(translon_start_class(c("ATG", "ctg", "ACG", "TTA", NA, "")),
               c("ATG", "near-cognate", "near-cognate", "other", "unknown", "unknown"))
  expect_equal(translon_table_start_codons(data.table::data.table(sequence_DNA = "ctgAAA")), "CTG")
  expect_equal(translon_table_start_codons(data.table::data.table(sequence_AA = "M*")), NA_character_)
})

test_that("coordinates and derived columns", {
  p <- translon_parse_coordinates(c("1:100-108:+", "chrX:5-9:-", "bad"))
  expect_equal(p$start, c(100L, 5L, NA)); expect_equal(p$strand, c("+", "-", NA))
  dt <- translon_test_table()
  data.table::setattr(dt, "exp", "all_merged-Test")
  before <- data.table::copy(dt)
  x <- translon_prepare_table(dt)
  expect_identical(dt, before)
  expect_equal(attr(x, "exp"), "all_merged-Test")
  expect_equal(x$rc_psites, c(10, 6, 0, 10, 3))
  expect_equal(x$rc_frame_share[1:2], c(1, 4 / 6)); expect_true(is.na(x$rc_frame_share[3]))
  expect_equal(x$rc_length, c(12L, 9L, 30L, 15L, 15L))  # from the protein (NTE length = extension only in some tables)
  expect_equal(x$rc_start_class, c("ATG", "near-cognate", "near-cognate", "other", "unknown"))
  y <- translon_prepare_table(dt[, !"start_codons"], start_codons = c("ATG", "GTG", NA, NA, "ATG"))
  expect_equal(y$rc_start_codon, c("ATG", "GTG", NA, NA, "ATG"))
})

test_that("filter spec follows the columns of the table", {
  x <- translon_prepare_table(translon_test_table())
  s <- translon_filter_spec(x)
  expect_equal(s$classes, c("uORF", "NTE", "dORF", "weird"))
  expect_equal(as.integer(s$class_counts[["uORF"]]), 2L)
  expect_equal(s$biotypes, c("lncRNA", "protein_coding"))
  expect_length(s$methods, 0)
  expect_true("ORFScores" %in% names(s$scores)); expect_false("phyloCSF_score" %in% names(s$scores))
  minimal <- translon_prepare_table(translon_test_table()[, .(type, coordinates, F1, F2, F3)])
  s2 <- translon_filter_spec(minimal)
  expect_null(s2$length); expect_equal(s2$start_classes, "unknown"); expect_false(s2$has_ids)
})

test_that("filters combine", {
  x <- translon_prepare_table(translon_test_table())
  f <- translon_default_filters(translon_filter_spec(x))
  expect_equal(nrow(translon_apply_filters(x, f)), 5L)
  expect_equal(translon_apply_filters(x, modifyList(f, list(class = "uORF")))$rc_row, 1:2)
  expect_equal(translon_apply_filters(x, modifyList(f, list(start_class = "near-cognate")))$rc_row, 2:3)
  expect_equal(translon_apply_filters(x, modifyList(f, list(length = c(10, 20))))$rc_row, c(1L, 4L, 5L))
  expect_equal(translon_apply_filters(x, modifyList(f, list(score_column = "ORFScores", score_min = 2)))$rc_row, c(1L, 4L))
  expect_equal(translon_apply_filters(x, modifyList(f, list(biotype = "lncRNA")))$rc_row, 4L)
  expect_equal(translon_apply_filters(x, modifyList(f, list(search = "atf4")))$rc_row, 1:3)
  expect_equal(translon_apply_filters(x, modifyList(f, list(search = "3:1-")))$rc_row, 5L)
  expect_equal(nrow(translon_apply_filters(x, modifyList(f, list(structures = "pep1")))), 0L)  # no ID column
  expect_equal(translon_apply_filters(x, modifyList(f, list(method = "absent column")))$rc_row, 1:5)
})

test_that("CDS offsets and transcript starts", {
  expect_equal(translon_cds_offset(c(10L, 60L, 5L), c("A", "A", "B"), c(A = 50L)), c(-41L, 9L, NA))
  tx <- GenomicRanges::GRangesList(TX1 = GenomicRanges::GRanges("1", IRanges::IRanges(c(100, 200), c(149, 249)), "+"),
                                   TX2 = GenomicRanges::GRanges("2", IRanges::IRanges(c(200, 100), c(249, 149)), "-"))
  orfs <- GenomicRanges::GRangesList(GenomicRanges::GRanges("1", IRanges::IRanges(110, 130), "+"),
                                     GenomicRanges::GRanges("2", IRanges::IRanges(c(210), c(240)), "-"),
                                     GenomicRanges::GRanges("3", IRanges::IRanges(1, 9), "+"))
  expect_equal(translon_tx_starts(orfs, tx, c("TX1", "TX2", "TX9")), c(11L, 10L, NA))
})

test_that("plots build for full, filtered-empty and minimal tables; phones get SVG", {
  x <- translon_prepare_table(translon_test_table())
  for (p in list(translon_plot_classes(x), translon_plot_lengths(x), translon_plot_starts(x),
                 translon_plot_position(x, c(-50L, -20L, 300L, -5L, NA)), translon_plot_score_length(x),
                 translon_plot_classes(x[0]), translon_plot_position(x, rep(NA_integer_, 5)))) {
    expect_s3_class(plotly::plotly_build(p), "plotly")
  }
  big <- x[rep(1:5, 1000)]
  types <- function(p) unique(vapply(plotly::plotly_build(p)$x$data, `[[`, "", "type"))
  expect_equal(types(translon_plot_score_length(big)), "scattergl")
  expect_equal(types(translon_plot_score_length(big, is_cellphone = TRUE)), "scatter")
  n_phone <- sum(vapply(plotly::plotly_build(translon_plot_score_length(big, is_cellphone = TRUE, phone_max = 100))$x$data,
                        function(t) length(t$x), 1L))
  expect_lte(n_phone, 100)
  expect_equal(types(translon_plot_score_length(x)), "scatter")
  b <- plotly::plotly_build(translon_plot_starts(translon_prepare_table(translon_test_table()[, !"start_codons"])))
  expect_match(b$x$layout$annotations[[1]]$text, "no start codon")
})
