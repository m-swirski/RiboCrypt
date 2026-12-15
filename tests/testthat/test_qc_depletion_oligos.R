# Depletion oligos tab of the QC section (massiveNGSpipe::oligo_candidates_update tables in <collection>/QC/)
oligo_fixture_dir <- function() test_path("fixtures", "depletion_oligos")

test_that("depletion-oligo tables are read from a folder and are NULL when absent", {
  expect_null(qc_oligo_tables(NULL))
  expect_null(qc_oligo_tables(file.path(tempdir(), "no-such-oligo-dir")))
  empty <- tempfile("oligo-empty-"); dir.create(empty); on.exit(unlink(empty, recursive = TRUE))
  expect_null(qc_oligo_tables(empty))
  t <- qc_oligo_tables(oligo_fixture_dir())
  expect_type(t, "list")
  expect_equal(nrow(t$peaks), 5L)
  expect_true(all(c("oligo_antisense", "seed_start", "mean_share_pct") %in% names(t$peaks)))
  expect_equal(sort(unique(t$technical$kind)), c("adapter", "overrepresented_non_rRNA"))
  expect_type(t$by_library$Run, "character")
  expect_equal(t$manifest$collection, "all_samples-Homo_sapiens")
  expect_identical(qc_oligo_tables(oligo_fixture_dir()), t)  # cached
})

test_that("the folder is the collection's QC folder unless the option names a staged copy", {
  withr::local_options(RiboCrypt.depletion_oligos_dir = NULL)
  expect_null(qc_oligo_dir(NULL))
  withr::local_options(RiboCrypt.depletion_oligos_dir = "/x/oligos")
  expect_equal(qc_oligo_dir(NULL), "/x/oligos")
  withr::local_options(RiboCrypt.depletion_oligos_dir = c(`all_samples-Other` = "/x/other"))
  expect_null(qc_oligo_dir(NULL))
})

test_that("display tables have the key columns, percentages and compact phone variants", {
  t <- qc_oligo_tables(oligo_fixture_dir())
  p <- qc_oligo_peaks_display(t$peaks)
  expect_true(all(c("Rank", "rRNA", "Position", "45S position", "Oligo (antisense)", "GC %", "Mean share %",
                    "Libraries", "Studies") %in% names(p)))
  expect_equal(p$Position[1], paste0(t$peaks$seed_start[1], "-", t$peaks$seed_end[1]))
  expect_match(p$`45S position`[1], "^NR_146117\\.1:")
  expect_lt(ncol(qc_oligo_peaks_display(t$peaks, compact = TRUE)), ncol(p))
  tech <- qc_oligo_technical_display(t$technical)
  expect_true(all(c("Adapter", "Overrepresented (non-rRNA)") %in% tech$Kind))
  b <- qc_oligo_by_library_display(t$by_library)
  expect_true(all(c("Dimer %", "Too short %", "rRNA share (top N) %") %in% names(b)))
  i <- match("ERR5488925", b$Run)
  expect_equal(b$`rRNA share (top N) %`[i], 100 * t$by_library[Run == "ERR5488925"]$rRNA_share_topN)
  expect_null(qc_oligo_peaks_display(NULL))
  expect_null(qc_oligo_by_library_display(t$by_library[0]))
})

test_that("adapter grouping maps Runs to the adapter and leaves unknown Runs as NA", {
  t <- qc_oligo_tables(oligo_fixture_dir())
  expect_equal(qc_oligo_adapter_of(c("SRR28560293", "ERR5488925", "nope"), t), c("TCTCCCGGGGCT", "NA", "NA"))
  expect_equal(qc_oligo_adapter_of(c("a", "b"), NULL), c("NA", "NA"))
  expect_true("adapter" %in% rc_link_schema()$qc$qc_grade_by$choices)
})

test_that("the QC section has the Depletion oligos tab and links can open it", {
  html <- as.character(qc_explorer_ui("qc"))
  expect_match(html, "Depletion oligos", fixed = TRUE)
  expect_match(html, "qc-oligos-peaks", fixed = TRUE)
  expect_match(html, "qc-oligos-dl_by_library", fixed = TRUE)
  expect_match(html, qc_oligo_note(), fixed = TRUE)
  expect_match(html, 'value="adapter"', fixed = TRUE)
  expect_equal(qc_request_target(list(level = "qc", tab = "oligos"))$tab, "oligos")
})

test_that("module server renders the tables and downloads with a folder, and a note without one", {
  withr::local_options(RiboCrypt.depletion_oligos_dir = oligo_fixture_dir())
  shiny::testServer(qc_depletion_oligos_server, args = list(collection = shiny::reactive(NULL), is_phone = FALSE), {
    expect_false(is.null(session$returned()))
    expect_match(as.character(output$status$html), "all_samples-Homo_sapiens")
    expect_match(output$peaks, "Oligo (antisense)", fixed = TRUE)  # server-side DT: header only
    expect_match(output$technical, "Median dimer %", fixed = TRUE)
    expect_match(output$by_library, "rRNA share (top N) %", fixed = TRUE)
    f <- output$dl_peaks
    expect_equal(readLines(f), readLines(file.path(oligo_fixture_dir(), "oligo_rrna_peaks.csv")))
  })
  withr::local_options(RiboCrypt.depletion_oligos_dir = file.path(tempdir(), "no-such-oligo-dir"))
  shiny::testServer(qc_depletion_oligos_server, args = list(collection = shiny::reactive(NULL), is_phone = TRUE), {
    expect_null(session$returned())
    expect_match(as.character(output$status$html), "No depletion-oligo table for this collection yet.", fixed = TRUE)
  })
})
