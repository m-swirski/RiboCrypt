# QA round 2, item 14: Atlas in numbers "Methods text" is never blank (Country; Tissue of a species without collection)
cm_meta <- function() data.table::data.table(
  Run = sprintf("SRR%02d", 1:6), BioProject = c("P1", "P1", "P2", "P2", "P3", "P3"),
  ScientificName = c(rep("Homo sapiens", 4), rep("Methanosarcina acetivorans", 2)),
  YEAR = c(2019, 2019, 2020, 2020, 2021, 2021), LIBRARYTYPE = "RFP",
  TISSUE = c("kidney", "kidney", "liver", "liver", "", ""), CELL_LINE = "", INHIBITOR = "chx", FRACTION = "")

test_that("census Methods text dialogs have a body for Country and a species without collection", {
  shown <- list()
  testthat::local_mocked_bindings(showModal = function(ui, session = NULL) shown[[length(shown) + 1L]] <<- as.character(ui),
                                  .package = "shiny")
  shiny::testServer(census_server, args = list(metadata = cm_meta(), collections = "all_samples-Homo_sapiens"), {
    session$setInputs(species = "Methanosarcina acetivorans", by = "TISSUE")
    session$setInputs(`export_country-methods` = 1)
    session$setInputs(`export_labels-methods` = 1)
  })
  expect_length(shown, 2L)
  body <- vapply(shown, function(h) sub("(?s).*<textarea[^>]*>(.*?)</textarea>.*", "\\1", h, perl = TRUE), character(1))
  expect_true(all(nchar(trimws(body)) > 20L))
  expect_match(body[1], "per country", fixed = TRUE)
  expect_match(body[2], "Methanosarcina acetivorans", fixed = TRUE)
})

test_that("methods text falls back to the CSV provenance lines, NULL without provenance", {
  prov <- rc_export_provenance(page = "Atlas in numbers", sentence = "Counts per country.", organism = "3 species", n_libraries = 5L)
  expect_match(rc_export_methods_or_provenance(prov), "Counts per country.", fixed = TRUE)
  testthat::local_mocked_bindings(rc_export_methods_text = function(...) "")
  fb <- rc_export_methods_or_provenance(prov)
  expect_match(fb, "page: Atlas in numbers", fixed = TRUE)
  expect_match(fb, "content: Counts per country.", fixed = TRUE)
  expect_null(rc_export_methods_or_provenance(NULL))
})

# QA round 2, item 19: the label export is named, the inhibitor chart has its own, QC grade says it has none
test_that("census per-species charts name their exports; inhibitor CSV has the inhibitor counts", {
  html <- as.character(census_ui("census"))
  expect_match(html, "Download label counts", fixed = TRUE)
  expect_match(html, "census-export_inhibitor-csv", fixed = TRUE)
  expect_match(html, "Download inhibitor counts", fixed = TRUE)
  shiny::testServer(census_server, args = list(metadata = cm_meta(), collections = "all_samples-Homo_sapiens"), {
    session$setInputs(species = "Methanosarcina acetivorans", by = "TISSUE")   # rows from the sample sheet (no collection)
    tab <- rc_export_read_csv(output$`export_inhibitor-csv`)
    expect_true(all(c("libraries", "studies") %in% names(tab)))
    expect_identical(tab$label, "chx"); expect_identical(tab$libraries, 2L)
    expect_match(attr(tab, "provenance")[["content"]], "translation inhibitor", fixed = TRUE)
  })
})
