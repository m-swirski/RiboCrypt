reco_libs <- function() data.table::data.table(
  Run = paste0("SRR", 1:8), cds = c(100, 900, 900, 50, 500, 400, 0, 300), cpm = 1:8,
  study = c("S1", "S1", "S1", "S1", "S2", "S2", "S2", "S3"), group = "liver | HepG2",
  inhibitor = c("chx", "chx", "chx", "chx", "harr", "chx", "chx", "none stated"),
  grade = c("A", "A", "B", "A", "C", "A", "A", NA))

test_that("rank = P-sites in the CDS, ties by Run, grade and inhibitor filters, per-study cap", {
  libs <- reco_libs()
  all <- library_recommender_table(libs, min_grade = "any", per_study = 0)
  expect_equal(all$Run, c("SRR2", "SRR3", "SRR5", "SRR6", "SRR8", "SRR1", "SRR4"))  # ties stable by Run; 0 P-sites dropped
  expect_equal(all$rank, 1:7)
  b <- library_recommender_table(libs, min_grade = "B", per_study = 0)
  expect_false(any(c("SRR5", "SRR8") %in% b$Run))       # C and ungraded dropped
  expect_equal(library_recommender_table(libs, min_grade = "A", per_study = 0)$Run, c("SRR2", "SRR6", "SRR1", "SRR4"))
  capped <- library_recommender_table(libs, min_grade = "any", per_study = 2)
  expect_equal(capped$Run, c("SRR2", "SRR3", "SRR5", "SRR6", "SRR8"))
  expect_true(all(table(capped$study) <= 2))
  expect_equal(library_recommender_table(libs, min_grade = "any", per_study = 2, cap = FALSE)$Run, all$Run)
  expect_equal(library_recommender_table(libs, min_grade = "any", inhibitor = "harr")$Run, "SRR5")
  expect_equal(nrow(library_recommender_table(libs, min_grade = "any", inhibitor = c("any", "harr"), per_study = 0)), 7L)
  expect_equal(nrow(library_recommender_table(libs, min_grade = "any", min_psites = 450, per_study = 0)), 3L)
  m <- data.frame(Run = c("SRR3", "SRR2"), frame0 = c(55, 70), read_length_mode = c(28, 30), unique_pct = c(60, 61))
  with_metrics <- library_recommender_table(libs, m, min_grade = "any", per_study = 0)
  expect_equal(with_metrics$frame0[1:3], c(70, 55, NA))  # joined by Run, not by position
  expect_true(all(is.na(all$frame0)))
  expect_equal(names(all)[1:9], c("rank", "Run", "psites", "cpm", "frame0", "grade", "group", "inhibitor", "study"))
})

test_that("top N becomes an rc_subset named after the gene", {
  tab <- library_recommender_table(reco_libs(), min_grade = "any", per_study = 0)
  s <- library_recommender_subset(tab, 3, "ALB", "Homo sapiens")
  expect_true(is_rc_subset(s))
  expect_equal(s$label, "Best 3 for ALB")
  expect_equal(rc_subset_runs(s), c("SRR2", "SRR3", "SRR5"))
  expect_equal(library_recommender_subset(tab, 100, "ALB", "Homo sapiens")$label, "Best 7 for ALB")
  expect_null(library_recommender_subset(tab[0], 3, "ALB", "Homo sapiens"))
})

test_that("recommender plot highlights the ranked list (SVG), empty input gives a message plot", {
  tab <- library_recommender_table(reco_libs(), data.frame(Run = paste0("SRR", 1:8), frame0 = 50 + 1:8), min_grade = "any", cap = FALSE)
  p <- plotly::plotly_build(library_recommender_plot(tab, c("SRR2", "SRR3"), "ALB"))
  expect_equal(vapply(p$x$data, function(t) t$type, character(1)), c("scatter", "scatter"))
  expect_setequal(p$x$data[[2]]$customdata, c("SRR2", "SRR3"))
  expect_equal(length(p$x$data[[1]]$x), nrow(tab) - 2L)
  expect_equal(p$x$layout$xaxis$type, "log")
  expect_match(p$x$layout$xaxis$title$text, "ALB")
  expect_s3_class(library_recommender_plot(tab[0], character()), "plotly")
})

test_that("recommender server: filters, top N subset, open in Browser request", {
  libs <- shiny::reactiveVal(reco_libs())
  gene <- shiny::reactive(data.table::data.table(gene_id = "G1", symbol = "ALB", tx_name = "T1"))
  shiny::testServer(library_recommender_server, args = list(id = "reco", libs = libs, gene = gene,
                                                            organism = shiny::reactive("Homo sapiens")), {
    session$setInputs(min_grade = "any", inhibitor = "any", per_study = 2, top_n = 2)
    expect_equal(ranked()$Run, c("SRR2", "SRR3", "SRR5", "SRR6", "SRR8"))
    expect_match(output$summary, "5 libraries of 3 studies")
    session$setInputs(use_top = 1)
    s <- session$returned$subset_out()
    expect_equal(s$label, "Best 2 for ALB"); expect_equal(rc_subset_runs(s), c("SRR2", "SRR3"))
    session$setInputs(open_browser = 1)
    r <- session$returned$view_request()
    expect_equal(r$target, "browser"); expect_equal(r$locus$id, "T1"); expect_equal(rc_subset_runs(r$subset), "SRR2")
    session$setInputs(table_rows_selected = 3, open_browser = 2)
    expect_equal(rc_subset_runs(session$returned$view_request()$subset), "SRR5")
    session$setInputs(min_grade = "A", per_study = 0)
    expect_equal(ranked()$Run, c("SRR2", "SRR6", "SRR1", "SRR4"))
  })
})
