coverage_test_plot <- function(profiles, labels, summary = FALSE) {
  structure(list(), coverage_export = list(profiles = profiles, labels = labels, summary = summary))
}

test_that("exports retain transformed values, track names and summary ordering", {
  profiles <- list(data.table::data.table(position = 1:3, count = c(0, log2(3), 2)),
                   data.table::data.table(position = 1:3, count = c(0.5, 0, 1)))
  plot <- coverage_test_plot(profiles, c("Library A", "Group,B"))
  result <- browser_coverage_table(plot)
  expect_identical(names(result), c("position", "Library A", "Group,B"))
  expect_equal(result[[2]], profiles[[1]]$count)
  expect_equal(result[[3]], profiles[[2]]$count)
  summary <- browser_coverage_table(coverage_test_plot(profiles, c("A", "B"), TRUE))
  expect_identical(names(summary), c("position", "summary", "B", "A"))
  expect_equal(summary$summary, profiles[[1]]$count + profiles[[2]]$count)
  file <- tempfile(fileext = ".csv")
  on.exit(unlink(file))
  data.table::fwrite(result, file)
  expect_equal(data.table::fread(file), result)
})

test_that("the shared plot builder retains exactly its plotted profiles for both browsers", {
  captured <- NULL
  profiles <- list(data.table::data.table(position = 1:3, count = c(0, 1.5, 0)))
  testthat::local_mocked_bindings(
    multiOmicsPlot_all_profiles = function(...) profiles,
    multiOmicsPlot_all_track_plots = function(profiles, ...) {
      captured <<- profiles
      list()
    },
    multiOmicsPlot_complete_plot = function(...) plotly::plot_ly(),
    .package = "RiboCrypt"
  )
  for (observatory in c(FALSE, TRUE)) {
    controls <- list(reads = list("reads"), withFrames = TRUE, viewMode = FALSE,
                     frames_type = "lines", frame_colors = "R", kmerLength = 3,
                     is_cellphone = FALSE, log_scale = TRUE, summary_track = FALSE,
                     frames_subset = "red")
    result <- browser_track_panel_shiny(function() controls,
      list(display_range = GenomicRanges::GRangesList(tx = GenomicRanges::GRanges("1", IRanges::IRanges(1, 3))),
           annotation_layers = 1, ncustom = 0),
      session = list(ns = shiny::NS("browser")),
      ylabels = if (observatory) "Selected group" else "Library A",
      profiles = if (observatory) profiles else NULL)
    expect_identical(attr(result, "coverage_export")$profiles, captured)
    expect_equal(browser_coverage_table(result)[[2]], captured[[1]]$count)
    expect_equal(names(browser_coverage_table(result))[2],
                 if (observatory) "Selected group" else "Library A")
    expect_null(result$x$coverage_export)
  }
})

test_that("coverage downloads use the generated snapshot without startup extraction", {
  calls <- 0L
  controls <- list(display_region = list(`tx/1` = NULL))
  shiny::testServer(function(input, output, session) {
    plot <- shiny::eventReactive(input$go, {
      calls <<- calls + 1L
      coverage_test_plot(list(data.table::data.table(position = 1:2, count = c(0, input$count))), "group")
    })
    browser_coverage_download(output, function() controls, plot)
  }, {
    expect_equal(calls, 0L)
    session$setInputs(go = 1, count = 7)
    expect_equal(rc_export_read_csv(output$download_coverage)[, .(position, group)],
                 data.table::data.table(position = 1:2, group = c(0, 7)))
    expect_equal(calls, 1L)
    session$setInputs(count = 99)
    expect_equal(rc_export_read_csv(output$download_coverage)$group, c(0, 7))
    session$setInputs(go = 2)
    expect_equal(rc_export_read_csv(output$download_coverage)$group, c(0, 99))
  })
  expect_equal(browser_coverage_filename(controls), "RiboCrypt_tx_1_coverage.csv")
  expect_equal(browser_coverage_filename(list()), "RiboCrypt_region_coverage.csv")
})

test_that("QA3-09: the coverage CSV carries a manifest: transcript, coordinates, Runs per column, mapper, version", {
  region <- GenomicRanges::GRangesList(ENST01 = GenomicRanges::GRanges("1", IRanges::IRanges(c(10, 50), c(20, 60)), "+"))
  routes <- data.table::data.table(label = c("NewAfterEdit", "Other"), kind = "merged", runs = list(c("SRR1", "SRR2"), "SRR3"))
  controls <- list(display_region = region, selection_routes = routes, mapper_mode = "unique", log_scale = FALSE)
  plot <- coverage_test_plot(list(data.table::data.table(position = 1:2, count = c(0, 1)),
                                  data.table::data.table(position = 1:2, count = c(2, 3))), c("NewAfterEdit", "Other"))
  shiny::testServer(function(input, output, session) {
    browser_coverage_download(output, function() controls, shiny::reactive(plot))
  }, {
    tab <- rc_export_read_csv(output$download_coverage)
    prov <- attr(tab, "provenance")
    expect_identical(names(tab), c("position", "NewAfterEdit", "Other"))
    expect_equal(tab$Other, c(2, 3))
    expect_identical(prov[["transcript"]], "ENST01")
    expect_identical(prov[["genomic_span"]], "1:10-60:+ (2 exon parts)")
    expect_match(prov[["coordinates"]], "1-based nucleotide index along the displayed region", fixed = TRUE)
    expect_identical(prov[["runs of column 'NewAfterEdit'"]], "SRR1;SRR2")
    expect_identical(prov[["runs of column 'Other'"]], "SRR3")
    expect_identical(prov[["mapper"]], "unique")
    expect_match(prov[["source"]], "^RiboCrypt ")
  })
  # plain browser: one library per column, summary column first
  m <- browser_coverage_manifest(list(display_region = region, library_selections = list(A = "SRR9", B = "SRR8")),
                                 c("summary", "B", "A"), list(summary = TRUE))
  expect_identical(unname(m$extra[c("runs of column 'B'", "runs of column 'A'")]), c("SRR8", "SRR9"))
  expect_match(m$extra[["values"]], "sum of the other columns", fixed = TRUE)
})
