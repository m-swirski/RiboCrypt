# QA 2026-12-12 #14: the stop codon page CSV says which scale produced the values, the collection and the version.

test_that("stop codon CSV carries scale, collection and RiboCrypt version lines", {
  meta <- data.table::data.table(Run = c("SRR1", "SRR2", "SRR3"), BioProject = c("P1", "P1", "P2"))
  d <- data.table::data.table(measure = "pause", class = "TAA_A", value = -0.19091)
  write_read <- function(scale) {
    f <- tempfile(fileext = ".csv"); on.exit(unlink(f))
    prov <- RiboCrypt:::stop_atlas_csv_provenance("contexts", scale, scale, collection = "all_samples-Mus_musculus",
                                                  metadata = meta, runs = c("SRR1", "SRR2", "SRR3"))
    RiboCrypt:::rc_export_write_csv(d, f, prov)
    list(lines = readLines(f), tab = RiboCrypt:::rc_export_read_csv(f))
  }
  abs <- write_read("pause"); rel <- write_read("pause_rel")
  pa <- attr(abs$tab, "provenance"); pr <- attr(rel$tab, "provenance")
  expect_match(pa[["normalisation"]], "Absolute", fixed = TRUE)
  expect_match(pr[["normalisation"]], "Relative to the library's stops", fixed = TRUE)
  expect_identical(pa[["collection"]], "all_samples-Mus_musculus")
  expect_match(pa[["source"]], paste0("^RiboCrypt ", RiboCrypt:::rc_app_version()$version), fixed = FALSE)
  expect_identical(pa[["libraries"]], "3"); expect_identical(pa[["studies"]], "2")
  expect_true(all(startsWith(abs$lines[seq_along(pa)], "# ")))
  expect_equal(abs$tab$value, -0.19091)   # the table itself is unchanged under the header
  # the module writes through the provenance helper
  srv <- paste(deparse(RiboCrypt:::stop_atlas_server), collapse = " ")
  expect_true(grepl("rc_export_write_csv(d, file, stop_atlas_csv_provenance(", srv, fixed = TRUE))
  expect_match(RiboCrypt:::stop_atlas_csv_provenance("ranked", "pause_rel", "leak")$normalisation, "leakage", fixed = TRUE)
})
