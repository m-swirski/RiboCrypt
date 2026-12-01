context("sequence flags: oligo-A runs (SSU artefact lane)")
library(RiboCrypt)

test_that("rc_oligoA_runs finds runs >= min_len, vectorised, 1-based", {
  r <- rc_oligoA_runs(c("CCAAAAAAAAGG", "AAAAAAA", "aaaaaaaaaaTAAAAAAAAA", ""))
  expect_equal(r$seq_id, c(1L, 3L, 3L))
  expect_equal(r$start, c(3L, 1L, 12L))
  expect_equal(r$end, c(10L, 10L, 20L))
  expect_equal(r$width, c(8L, 10L, 9L))
  expect_equal(nrow(rc_oligoA_runs("AAAAAAA")), 0L)
  expect_equal(nrow(rc_oligoA_runs("AAAAAAA", min_len = 7)), 1L)
  expect_equal(rc_oligoA_runs("GTTTTTTTTTTG", base = "T")$width, 10L)
  expect_equal(nrow(rc_oligoA_runs(character())), 0L)
  expect_equal(rc_oligoA_runs(Biostrings::DNAStringSet(c(a = "GAAAAAAAAG")))$start, 2L)
  expect_error(rc_oligoA_runs("A", min_len = 0))
})

test_that("SSU detection uses library types and names, case-sensitive", {
  expect_equal(rc_is_ssu_library(c("RFP", "SSU", "RNA", "40S")), c(FALSE, TRUE, FALSE, TRUE))
  expect_true(rc_is_ssu_library(names = "all_samples-Homo_sapiens_SSU"))
  expect_false(rc_is_ssu_library(names = "all_samples-Mycobacteroides_abscessus"))
  expect_false(rc_is_ssu_library(names = "all_merged-Homo_sapiens"))
  expect_equal(rc_is_ssu_library(c("RFP", "RFP"), c("x_SSU", "y")), c(TRUE, FALSE))
})

test_that("flag runs: sense only in transcript view, A and T runs in genomic view", {
  s <- Biostrings::DNAStringSet(paste0("CC", strrep("A", 9), "GG", strrep("T", 8), "C"))
  tx <- sequence_flag_runs(s, 8L, FALSE)
  expect_equal(tx$x0, 3L); expect_equal(tx$x1, 11L); expect_equal(tx$strand, "sense")
  gv <- sequence_flag_runs(s, 8L, TRUE)
  expect_equal(gv$strand, c("sense", "antisense"))
  expect_equal(gv$x0, c(3L, 14L))
  expect_equal(nrow(sequence_flag_runs("CCCC", 8L, TRUE)), 0L)
  many <- paste(rep(paste0(strrep("A", 8), "C"), 20), collapse = "")
  expect_equal(nrow(sequence_flag_runs(many, 8L, FALSE, max_runs = 5L)), 5L)
})

test_that("genomic positions follow strand and exon order of the display", {
  plus <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(100, 200), c(109, 209)), "+")
  expect_equal(sequence_flags_genomic_pos(c(1L, 10L, 11L, 20L, 21L), plus),
               c("chr1:100", "chr1:109", "chr1:200", "chr1:209", NA))
  minus <- GenomicRanges::GRanges("chr2", IRanges::IRanges(c(200, 100), c(209, 109)), "-")
  expect_equal(sequence_flags_genomic_pos(c(1L, 10L, 11L), minus), c("chr2:209", "chr2:200", "chr2:109"))
})

test_that("controller: auto on for SSU, setting overrides, hash only when active", {
  ssu <- data.frame(libtype = c("SSU", "SSU"))
  rfp <- data.frame(libtype = "RFP")
  local_mocked_bindings(libraryTypes = function(df, uniqueTypes = FALSE) df$libtype,
                        name = function(x) "exp", .package = "RiboCrypt")
  expect_true(sequence_flags_controller(list(), ssu)$active)
  expect_false(sequence_flags_controller(list(), rfp)$active)
  expect_true(sequence_flags_controller(list(sequence_flags = "on"), rfp)$active)
  expect_false(sequence_flags_controller(list(sequence_flags = "off"), ssu)$active)
  expect_false(sequence_flags_controller(list(sequence_flags = "bogus"), rfp)$active)
  expect_true(sequence_flags_controller(list(viewMode = TRUE), ssu)$both_strands)
  expect_null(sequence_flags_hash(list(), rfp))
  expect_equal(sequence_flags_hash(list(), ssu), "seqflags:8:FALSE")
  expect_false(identical(sequence_flags_hash(list(viewMode = TRUE), ssu), sequence_flags_hash(list(), ssu)))
})

test_that("panel and insert hook: lane with hover credit, nothing when off or no run", {
  display <- GenomicRanges::GRangesList(tx = GenomicRanges::GRanges("chr1", IRanges::IRanges(1001, 1040), "-"))
  seq <- Biostrings::DNAStringSet(paste0(strrep("C", 10), strrep("A", 12), strrep("G", 18)))
  on <- list(active = TRUE, min_len = 8L, both_strands = FALSE)
  panels <- sequence_flags_insert(list(phylo = 1), on, seq, display)
  expect_equal(names(panels), c("phylo", "sequence_flags"))
  tr <- panels$sequence_flags$x$data
  expect_length(tr, 1L)
  expect_equal(tr[[1]]$meta$rc_track, "sequence_flags")
  expect_match(tr[[1]]$hovertext[1], "Oligo-A run \\(12 nt\\)")
  expect_match(tr[[1]]$hovertext[1], "chr1:1,019-1,030 (-)", fixed = TRUE)
  expect_match(tr[[1]]$hovertext[1], "wirski")
  expect_identical(sequence_flags_insert(list(a = 1), list(active = FALSE), seq, display), list(a = 1))
  expect_identical(sequence_flags_insert(list(a = 1), on, Biostrings::DNAStringSet("CCCC"), display), list(a = 1))
})

test_that("shapes for the megabrowser map runs to bins", {
  runs <- data.table::data.table(x0 = c(3L, 25L), x1 = c(11L, 33L), width = 9L, strand = c("sense", "antisense"))
  sh <- sequence_flags_shapes(runs, kmer = 12L)
  expect_length(sh, 2L)
  expect_equal(c(sh[[1]]$x0, sh[[1]]$x1), c(0.5, 1.5))
  expect_equal(sh[[2]]$fillcolor, unname(sequence_flags_colors()["antisense"]))
  expect_length(sequence_flags_shapes(runs[0]), 0L)
})

test_that("megabrowser hook reads the region sequence only when active", {
  calls <- 0L
  local_mocked_bindings(findFa = function(df) "fa",
                        browser_tx_seqs_getSeq = function(fa, region) { calls <<- calls + 1L
                          Biostrings::DNAStringSet(paste0("CC", strrep("A", 10), "GG")) }, .package = "RiboCrypt")
  region <- GenomicRanges::GRangesList(tx = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 14), "+"))
  expect_length(sequence_flags_megabrowser_shapes(list(active = FALSE), NULL, region), 0L)
  expect_equal(calls, 0L)
  sh <- sequence_flags_megabrowser_shapes(list(active = TRUE, min_len = 8L, both_strands = FALSE), NULL, region)
  expect_equal(calls, 1L)
  expect_equal(c(sh[[1]]$x0, sh[[1]]$x1), c(2.5, 12.5))
})

test_that("setting UI has the three choices and the credit", {
  html <- as.character(sequence_flags_setting_ui(shiny::NS("b")))
  expect_match(html, "b-sequence_flags", fixed = TRUE)
  expect_match(html, "wirski")
  expect_equal(unname(sequence_flags_choices()), c("auto", "on", "off"))
})
