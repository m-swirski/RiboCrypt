# Synthetic QC products (no real or internal data): two studies, three Ribo-seq libraries + one RNA.
qc_products_fixture <- function() {
  dir <- tempfile("qc-products-")
  dir.create(file.path(dir, "pipeline", "cell_identity"), recursive = TRUE)
  runs <- c("SRRQ1", "SRRQ2", "SRRQ3", "SRRQ4")
  study_dirs <- file.path(dir, c("S1-x", "S1-x", "S2-x", "S2-x"), "aligned")
  for (d in unique(study_dirs)) dir.create(file.path(d, "ofst", "read_length_distribution"), recursive = TRUE)
  qc <- data.table::data.table(Run = runs, BioProject = c("PRJ1", "PRJ1", "PRJ2", "PRJ2"),
                               study = c("S1-x", "S1-x", "S2-x", "S2-x"), LIBRARYTYPE = c("RFP", "RFP", "RFP", "RNA"),
                               CELL_LINE = c("HeLa", "HeLa", "", ""), tis_peak_strength = c(3, 1.3, 2, NA),
                               `Uniquely mapped reads %` = c(80, 70, 60, 90), rRNA_Pct = c(5, 10, 20, 1),
                               `A3'` = c(0.2, 0.3, 0.25, 0.25))
  qc_file <- file.path(dir, "pipeline", "qc.csv")
  data.table::fwrite(qc, qc_file)
  frames <- data.table::rbindlist(lapply(c("all", "unique"), function(m) data.table::data.table(
    Run = rep(runs[1:3], each = 2), mapper = m, read_length = rep(28:29, 3),
    frame0 = c(7e5, 1e6, 2e5, 3e5, 1e4, 2e4), frame1 = c(1e5, 2e5, 1e5, 2e5, 1e4, 5e4),
    frame2 = c(1e5, 1e5, 1e5, 1e5, 1e4, 1e4), offset = -12L)))
  frames_file <- file.path(dir, "frames.fst")
  fst::write_fst(frames, frames_file)
  flags <- data.table::data.table(Run = runs[1:3], mapper = "all", codon_register_bad = c(FALSE, FALSE, TRUE),
                                  share_contradicted = c(0, 0, 0.5), share_ok = 1, contradicted_lengths = c("", "", "28:-12>-9"),
                                  tested = TRUE, psites = 1)
  fst::write_fst(flags, file.path(dir, "pipeline", "codon_register_flags.fst"))
  lengths <- data.table::data.table(Run = runs[1:3], mapper = "all", length = 28L, offset = -12L,
                                    flag = c("register_ok", "register_weak", "register_contradicted"),
                                    supported_offset = NA_integer_, psites = c(9e5, 4e5, 3e4))
  fst::write_fst(lengths, file.path(dir, "pipeline", "codon_register_lengths.fst"))
  data.table::fwrite(data.table::data.table(timestamp = "2026-10-12 16:22:00", exp = "S1-x",
                                            offsets = "all:WT_r1@28:-14->-15(37.2->49.0);unique:WT_r1@29:-12->-13",
                                            note = "test"), file.path(dir, "pipeline", "manual_reshift_log.csv"))
  data.table::fwrite(data.table::data.table(study = "PRJ1", label = "hela", signal = "*", reason = "synthetic note",
                                            accepted_by = "test", date = "2026-11-13"),
                     file.path(dir, "pipeline", "cell_identity", "accepted_flags.csv"))
  data.table::fwrite(data.table::data.table(read_length = 20:30, count = 1:11, percent = round(100 * (1:11) / 66, 2)),
                     file.path(study_dirs[1], "ofst", "read_length_distribution", "SRRQ1.csv"))
  list(dir = dir, qc_file = qc_file, frames_file = frames_file,
       runs = data.table::data.table(Run = runs, libtype = c("RFP", "RFP", "RFP", "RNA"), study_dir = study_dirs))
}

test_that("pipeline QC files come from options or sit next to the library QC table", {
  f <- qc_products_fixture()
  on.exit(unlink(f$dir, recursive = TRUE))
  withr::local_options(RiboCrypt.library_qc = f$qc_file, RiboCrypt.qc_register_flags = NULL)
  expect_equal(basename(qc_option_file("RiboCrypt.qc_register_flags", "codon_register_flags.fst")),
               "codon_register_flags.fst")
  expect_null(qc_option_file("RiboCrypt.qc_register_flags", "missing.fst"))
  withr::local_options(RiboCrypt.qc_register_flags = f$frames_file)
  expect_equal(qc_option_file("RiboCrypt.qc_register_flags", "codon_register_flags.fst"), f$frames_file)
  expect_null(qc_option_file("RiboCrypt.qc_digestion_unset_test")) # no default: only the option enables it
})

test_that("digestion calls are read only when the option is set", {
  f <- qc_products_fixture()
  on.exit(unlink(f$dir, recursive = TRUE))
  data.table::fwrite(data.table::data.table(Run = "SRRQ1", digestion_final = "enzymeX", evidence_type = "synthetic"),
                     file.path(f$dir, "current_test_organism.csv"))
  expect_null(qc_digestion("Test organism", option = NULL))
  d <- qc_digestion("Test organism", option = f$dir)
  expect_equal(d$digestion, "enzymeX")
  expect_null(qc_digestion("Other organism", option = f$dir))
})

test_that("length table prefers the collection frame table and falls back to register lengths", {
  f <- qc_products_fixture()
  on.exit(unlink(f$dir, recursive = TRUE))
  withr::local_options(RiboCrypt.library_qc = f$qc_file)
  frames <- qc_frames_table(NULL, option = f$frames_file)
  len <- qc_length_table(frames, qc_register_lengths(), f$runs$Run)
  expect_equal(attr(len, "source"), "frames")
  expect_equal(sort(unique(len$Run)), f$runs$Run[1:3])
  reg <- qc_length_table(NULL, qc_register_lengths(), f$runs$Run)
  expect_equal(attr(reg, "source"), "register")
  expect_true(all(is.na(reg$frame0)))
  expect_equal(attr(qc_length_table(NULL, NULL, "none"), "source"), "none")
})

test_that("length summary finds the top length, its frame-0 share and unique depth", {
  f <- qc_products_fixture()
  on.exit(unlink(f$dir, recursive = TRUE))
  len <- qc_length_table(qc_frames_table(NULL, option = f$frames_file), NULL, f$runs$Run)
  s <- qc_length_summary(len)
  q1 <- s[Run == "SRRQ1"]
  expect_equal(q1$top_length, 29L)
  expect_equal(q1$frame0_top, 1e6 / 1.3e6)
  expect_equal(q1$psites_unique, 2.2e6)
  expect_equal(s[Run == "SRRQ3"]$best_frame_top, 1L)
})

test_that("collection table joins QC, summary, register flags and grades", {
  f <- qc_products_fixture()
  on.exit(unlink(f$dir, recursive = TRUE))
  withr::local_options(RiboCrypt.library_qc = f$qc_file)
  len <- qc_length_table(qc_frames_table(NULL, option = f$frames_file), NULL, f$runs$Run)
  tab <- qc_collection_table(f$runs, qc_library_table(), len, qc_register_flags())
  expect_equal(nrow(tab), 4L)
  expect_true(tab[Run == "SRRQ3"]$register_bad)
  expect_equal(as.character(tab[Run == "SRRQ4"]$grade), "not graded")
  expect_equal(as.character(tab[Run == "SRRQ3"]$grade), "D")
  expect_match(tab[Run == "SRRQ3"]$reasons, "codon register flag")
})

test_that("reshift log is parsed into one row per library and length", {
  log <- data.table::data.table(timestamp = "t", exp = "S1-x",
                                offsets = "all:WT_r1@28:-14->-15(37.2->49.0);unique:WT_r1@29:-12->-13;garbage", note = "n")
  r <- qc_parse_reshift_log(log)
  expect_equal(nrow(r), 2L)
  expect_equal(r$offset_to, c(-15L, -13L))
  expect_equal(r$frame0_to[1], 49)
  expect_true(is.na(r$frame0_to[2]))
  expect_equal(nrow(qc_parse_reshift_log(NULL)), 0L)
})

test_that("cell identity notes match study and label, display only", {
  f <- qc_products_fixture()
  on.exit(unlink(f$dir, recursive = TRUE))
  withr::local_options(RiboCrypt.library_qc = f$qc_file)
  ci <- qc_cell_identity()
  expect_equal(qc_cell_identity_note(ci, "PRJ1", c("HeLa", NA)), "synthetic note")
  expect_length(qc_cell_identity_note(ci, "PRJ2", "HeLa"), 0L)
})

test_that("peer bands, share matrices and raw read lengths", {
  f <- qc_products_fixture()
  on.exit(unlink(f$dir, recursive = TRUE))
  b <- qc_peer_band(c(1:10, NA))
  expect_equal(b$median, 5.5); expect_equal(b$n, 10L)
  mb <- qc_peer_band(matrix(c(1, 2, 3, 4), 2))
  expect_equal(mb$median, c(1.5, 3.5))
  len <- qc_length_table(qc_frames_table(NULL, option = f$frames_file), NULL, f$runs$Run)
  share <- qc_length_share_matrix(len, "all")
  expect_equal(unname(rowSums(share)), rep(100, 3))
  f0 <- qc_frame0_matrix(len, "unique")
  expect_equal(unname(f0["SRRQ1", "28"]), 0.7 / 0.9)
  raw <- qc_read_lengths_raw(f$runs$study_dir[1], "SRRQ1")
  expect_equal(nrow(raw), 11L)
  expect_null(qc_read_lengths_raw(f$runs$study_dir[3], "SRRQ3"))
})

test_that("per-sample QC files are the fallback for a study without a collection frame table", {
  f <- qc_products_fixture()
  on.exit(unlink(f$dir, recursive = TRUE))
  d <- file.path(f$runs$study_dir[1], "QC_STATS", "per_sample_qc", "v2_complete_TIS_windows", "all")
  dir.create(d, recursive = TRUE)
  data.table::fwrite(data.table::data.table(fraction = "WT_r1", frame = c(0, 1, 2, 0, 1, 2), score = c(8, 1, 1, 5, 3, 2),
                                            length = rep(28:29, each = 3)), file.path(d, "SRRQ1_frames.csv"))
  dir.create(file.path(f$runs$study_dir[1], "pshifted"))
  st <- list(data.table::data.table(fraction = 28:29, offsets_start = c(-12L, -13L)))
  names(st) <- file.path(f$runs$study_dir[1], "ofst", "SRRQ1.ofst")
  saveRDS(st, file.path(f$runs$study_dir[1], "pshifted", "shifting_table.rds"))
  len <- qc_length_table(NULL, NULL, f$runs[1:2])
  expect_equal(attr(len, "source"), "per_sample")
  expect_equal(len[read_length == 29]$offset, -13L)
  expect_equal(len[read_length == 28]$frame0, 8)
  expect_null(qc_per_sample_lengths(f$runs, max_runs = 1L))
})

test_that("fastp report links are found only inside the study trim folder", {
  f <- qc_products_fixture()
  on.exit(unlink(f$dir, recursive = TRUE))
  trim <- file.path(dirname(f$runs$study_dir[1]), "trim")
  dir.create(trim)
  writeLines("<html></html>", file.path(trim, "report_SRRQ1.html"))
  hit <- qc_fastp_report_path(f$runs$study_dir[1], "SRRQ1")
  expect_equal(basename(hit$path), "report_SRRQ1.html")
  expect_null(qc_fastp_report_path(f$runs$study_dir[1], "SRRQ2"))
  expect_null(qc_fastp_report_path(f$runs$study_dir[3], "SRRQ3"))
})
