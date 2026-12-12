# QA 2026-12-12 round 3 #20: a malformed Tracks genomic region closed Settings and showed the
# backend error twice. One inline error under the field; the draw stops before Settings close.

test_that("genomic region problems are found from the text alone", {
  p <- RiboCrypt:::browser_genomic_region_problem
  expect_null(p(NULL)); expect_null(p("")); expect_null(p("chr22:1-100:+"))
  expect_null(p("chr1:5-10:+;chr1:20-30:-"))
  expect_match(p("chr22:1-100:?"), "is not chr:start-end:strand", fixed = TRUE)
  expect_match(p("chr22:1-100:?"), "Example: chr22:19000000-19001000:+", fixed = TRUE)
  expect_match(p("chr22:0-5"), "start at 1")
})

test_that("Tracks controller stops silently on a malformed region before closing Settings or reading data", {
  touched <- FALSE
  tx <- function() { touched <<- TRUE; stop("data read") }
  input <- list(genomic_region = "chr22:1-100:?", tx = "ENST1", gene = "ATF4", y_range = "", zoom_range = "")
  e <- tryCatch(shiny::isolate(RiboCrypt:::click_plot_browser_main_controller(input, tx, NULL, NULL, NULL, NULL)),
                error = function(e) e)
  expect_s3_class(e, "shiny.silent.error")
  expect_identical(conditionMessage(e), "")
  expect_false(touched)
  src <- paste(deparse(RiboCrypt:::click_plot_browser_main_controller), collapse = "\n")
  expect_lt(regexpr("browser_genomic_region_problem", src), regexpr("controller_init", src))
})

