# Every man/*.Rd must parse without warnings. An unescaped % in roxygen text
# (e.g. "100 % stacked") starts an Rd comment and breaks the rest of the file,
# which floods R CMD INSTALL with "unexpected section header" / "unknown macro"
# warnings. Write \% in roxygen comments.
test_that("all Rd files in man/ parse without warnings", {
  man_dir <- testthat::test_path("..", "..", "man")
  skip_if_not(dir.exists(man_dir), "man/ not available (installed tests)")
  rd_files <- list.files(man_dir, pattern = "\\.Rd$", full.names = TRUE)
  skip_if(length(rd_files) == 0, "no Rd files found")
  bad <- character()
  for (f in rd_files) {
    msgs <- character()
    withCallingHandlers(
      tools::parse_Rd(f),
      warning = function(w) {
        msgs <<- c(msgs, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    if (length(msgs)) bad <- c(bad, paste0(basename(f), ": ", msgs[1]))
  }
  expect(length(bad) == 0,
         paste0(length(bad), " Rd file(s) with parse warnings:\n",
                paste(head(bad, 20), collapse = "\n")))
})
