test_that("Predicted Translons keeps its experiment filter and module IDs", {
  experiments <- data.table::data.table(
    name = c("human_all_merged_l50", "mouse_all_merged", "Escherichia_coli_all_merged",
             "human_study", "human_all_merged_rna"),
    libtypes = c("RFP", "RFP", "RFP", "RFP", "RNA"), organism = "test")
  selected <- predicted_translons_experiments(experiments)
  expect_equal(selected$name, c("human_all_merged_l50", "mouse_all_merged"))
  tab <- predicted_translons_ui("predicted_translons", selected)
  expect_identical(tab$attribs$title, "Translons")
  html <- htmltools::renderTags(tab)$html
  expect_match(html, 'data-value="Predicted Translons"', fixed = TRUE)
  expect_match(html, 'id="predicted_translons-go"', fixed = TRUE)
  expect_match(html, 'id="predicted_translons-translon_table"', fixed = TRUE)
  metadata <- htmltools::renderTags(metadata_ui("metadata", experiments, experiments[0]))$html
  expect_false(grepl("predicted_translons", metadata, fixed = TRUE))
})

test_that("Data server registers Samples and Studies only (SRA search and UMAP removed)", {
  calls <- character()
  record <- function(id, ...) calls <<- c(calls, id)
  testthat::local_mocked_bindings(sample_info_server = record, study_info_server = record,
    predicted_translons_server = function(...) stop("Must initialize independently"),
    .package = "RiboCrypt")
  metadata_server("metadata", data.table::data.table(), data.frame(), data.table::data.table(),
                  c(search_on_init = "FALSE"))
  expect_equal(calls, c("sample_info", "study_info"))
  html <- htmltools::renderTags(metadata_ui("metadata", data.table::data.table(name = "x", organism = "y"),
                                            data.table::data.table(name = "x")))$html
  expect_match(html, "Data", fixed = TRUE)
  expect_false(grepl("SRA search|UMAP", html))
})

test_that("Translons Table loads the selected species on its first visit (no Load press needed)", {
  loaded <- character()
  testthat::local_mocked_bindings(load_data = function(name) { loaded <<- c(loaded, name); list(df = NULL) },
                                  .package = "RiboCrypt")
  all_exp <- data.table::data.table(name = c("all_merged-Homo_sapiens", "all_merged-Mus_musculus"),
                                    libtypes = "RFP", organism = c("Homo sapiens", "Mus musculus"))
  suppressWarnings(shiny::testServer(predicted_translons_server,   # mock-session request / plotly source notes
                    args = list(all_exp = all_exp, browser_options = c(default_experiment_translon = "all_merged-Homo_sapiens")), {
    session$setInputs(dff = "all_merged-Homo_sapiens", view = "atlas")
    expect_length(loaded, 0L)
    session$setInputs(view = "table")
    expect_identical(loaded, "all_merged-Homo_sapiens")
    session$setInputs(view = "atlas"); session$setInputs(view = "table")   # already loaded: no second load
    expect_identical(loaded, "all_merged-Homo_sapiens")
  }))
})
