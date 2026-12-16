# Shiny module of the QC section on a synthetic collection (ORFik template experiment + synthetic QC files).
qc_explorer_fixture <- function() {
  dir <- tempfile("qc-explorer-")
  dir.create(dir)
  template <- ORFik::ORFik.template.experiment(as.temp = TRUE)
  template[[ncol(template) + 1L]] <- ""
  template[4, ncol(template)] <- "Run"
  template[1, 2] <- "all_samples-Qc_test"
  template[5:nrow(template), ncol(template)] <- paste0("SRRT", seq_len(nrow(template) - 4L))
  ORFik::save.experiment(template, file.path(dir, "all_samples-Qc_test.csv"))
  df <- ORFik::read.experiment(file.path(dir, "all_samples-Qc_test.csv"), validate = FALSE, output.env = new.env())
  runs <- as.character(df$Run)
  rfp <- runs[df$libtype == "RFP"]
  qc <- data.table::data.table(Run = runs, BioProject = "PRJT", study = rep(c("ST1-x", "ST2-x"), length.out = length(runs)),
                               LIBRARYTYPE = as.character(df$libtype), tis_peak_strength = 2,
                               `# of input reads` = 1e6, `total mapped reads #` = 8e5, `Uniquely mapped reads #` = 6e5,
                               `total mapped reads %` = 80, `Uniquely mapped reads %` = 60, rRNA_Pct = 5,
                               ProteinCoding_Pct = 90, CDS_Pct_mRNA = 70, `A3'` = 0.25, `A5'` = 0.25, `C3'` = 0.25,
                               `C5'` = 0.25, `G3'` = 0.25, `G5'` = 0.25, `T3'` = 0.25, `T5'` = 0.25, YEAR = 2020L)
  qc_file <- file.path(dir, "qc.csv")
  data.table::fwrite(qc, qc_file)
  frames <- data.table::rbindlist(lapply(c("all", "unique"), function(m) data.table::data.table(
    Run = rep(rfp, each = 3), mapper = m, read_length = rep(28:30, length(rfp)),
    frame0 = rep(c(8e5, 1e6, 2e5), length(rfp)), frame1 = 1e5, frame2 = 1e5, offset = -12L)))
  frames_file <- file.path(dir, "frames.fst")
  fst::write_fst(frames, frames_file)
  list(df = df, dir = dir, qc_file = qc_file, frames_file = frames_file, rfp = rfp, runs = runs)
}

test_that("QC requests are read from rc_view_request-like lists", {
  expect_null(qc_request_target(NULL))
  expect_null(qc_request_target(list(level = "global")))
  expect_equal(qc_request_target(list(level = "qc", run = "SRR1"))$tab, "library")
  expect_equal(qc_request_target(list(level = "qc", study = "S1"))$tab, "study")
  expect_equal(qc_request_target(list(level = "qc"))$tab, "collection")
})

test_that("pickers, tiles and flags are built from the QC table", {
  tab <- data.table::data.table(Run = c("A", "B", "C"), study = c("S1", "S1", "S2"),
                                grade = factor(c("A", "D", "B"), levels = names(qc_grade_colours())))
  expect_equal(names(qc_library_choices(tab))[1], "A | S1 | A")
  expect_equal(unname(qc_study_choices(tab)), c("S1", "S2"))
  expect_match(as.character(qc_grade_tiles(tab$grade)), "33%")
  row <- data.table::data.table(register_bad = TRUE, register_lengths = "28:-12>-9", digestion = NA)
  fl <- qc_library_flags(row, data.table::data.table(timestamp = "2026-10-12 1", x = 1), "note")
  expect_length(fl, 3L)
  expect_match(fl[3], "label unchanged")
  expect_match(as.character(qc_source_links("PRJNA1", "SRR1", "GSE5-homo_sapiens")), "acc=GSE5")
})

test_that("QC explorer server renders library, study and collection views and emits a browser request", {
  f <- qc_explorer_fixture()
  on.exit(unlink(f$dir, recursive = TRUE))
  withr::local_options(RiboCrypt.library_qc = f$qc_file, RiboCrypt.qc_frames = f$frames_file,
                       RiboCrypt.qc_register_flags = NULL, RiboCrypt.qc_digestion = NULL)
  request <- shiny::reactiveVal(NULL)
  shiny::testServer(qc_explorer_server, args = list(
    subset = shiny::reactive(NULL), collection = shiny::reactive(f$df), metadata = NULL,
    browser_options = c(default_gene_meta = "GENEA"), request = request), {
    d <- data()
    expect_equal(d$source, "frames")
    expect_equal(sort(as.character(unique(d$table[LIBRARYTYPE != "RFP"]$grade))), "not graded")
    expect_true(all(d$table[Run %in% f$rfp]$grade %in% c("A", "B", "C")))
    session$setInputs(run = f$rfp[1], lib_mapper = "all", lib_anchor = "TIS")
    expect_match(as.character(output$library_card$html), f$rfp[1])
    expect_match(output$lib_frames, "Frame 0")
    expect_match(output$lib_lengths, "This library")
    expect_match(output$lib_funnel, "funnel")
    expect_match(output$lib_ends, "This library")
    session$setInputs(open_browser = 1)
    r <- session$returned$view_request()
    expect_true(is_rc_view_request(r))
    expect_equal(r$target, "browser")
    expect_equal(rc_subset_runs(r$subset), f$rfp[1])
    session$setInputs(study = "ST1-x")
    expect_match(output$study_frame_strip, "heatmap")
    csv <- data.table::fread(output$study_csv, integer64 = "double")
    expect_setequal(csv$Run, sdata()$table$Run)
    expect_true(all(csv$threshold_A.psites == qc_grade_thresholds()$A$psites))
    session$setInputs(scope = "all", grade_by = "YEAR", hist_metric = "frame0_top", x = "psites_unique",
                      y = "frame0_top", colour = "grade")
    expect_match(output$grade_bars, "bar")
    expect_match(output$scatter, "scattergl")
    expect_null(session$returned$subset_out())
    # Grades by Adapter (depletion-oligo product absent here): one "NA" group, grades unchanged
    grades_before <- data.table::copy(scoped()$grade)
    session$setInputs(grade_by = "adapter")
    expect_match(output$grade_bars, '"NA"', fixed = TRUE)
    expect_identical(scoped()$grade, grades_before)
  })
})

test_that("QC UI has the three tabs, the grade help and the gene periodicity panel", {
  html <- as.character(htmltools::renderTags(qc_explorer_ui("qc"))$html)
  for (x in c("Library", "Study", "Collection", "Periodicity at a gene", "How grades are defined", "qc-scatter"))
    expect_match(html, x, fixed = TRUE)
})

test_that("qc_prerender_outputs needs the app cache and the option", {
  shiny::shinyOptions(cache = NULL)
  expect_false(qc_prerender_outputs(NULL, "SRR1"))
  withr::with_options(list(RiboCrypt.qc_prerender_outputs = FALSE), {
    shiny::shinyOptions(cache = cachem::cache_mem())
    expect_false(qc_prerender_outputs(NULL, "SRR1"))
    shiny::shinyOptions(cache = NULL)
  })
})

test_that("QA 20 export retains all libraries and only the selected study's complete log", {
  tab <- data.table::data.table(Run = letters[1:3], study = "A", grade = c("A", "D", "not graded"),
                                psites_unique = c(1e6, 12, NA_real_), register_bad = c(FALSE, TRUE, NA))
  log <- qc_parse_reshift_log(data.table::data.table(timestamp = "2026-12-01", exp = c("A", "B"),
    offsets = c(paste(sprintf("all:WT@%d:-12->-13", 20:32), collapse = ";"), "all:other@28:-11->-12"), note = ""))
  out <- qc_study_export(tab, "A", log)
  expect_identical(out$Run, tab$Run)
  expect_identical(out$psites_unique, tab$psites_unique)
  expect_equal(out$threshold_D.psites, rep(qc_grade_thresholds()$D$psites, 3))
  expect_match(out$study_manual_offset_log[1], "WT @32 nt -12 -> -13")
  expect_false(any(grepl("other", out$study_manual_offset_log)))
  expect_false("study_manual_offset_log" %in% names(tab))
})