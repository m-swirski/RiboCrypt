# Studies table (full test 2026-12-02): the CSV / Excel buttons must export every study, not the 15 rows
# of the current page, so the table is sent to the browser in full (client-side DataTable).

test_that("Studies table is client-side with all rows and export buttons", {
  all_exp <- data.table::data.table(name = sprintf("PRJNA%d-homo_sapiens", 1:40), organism = "Homo sapiens",
                                    author = "A", libtypes = "RFP", samples = 2L)
  shiny::testServer(study_info_server, args = list(all_exp = all_exp), {
    json <- paste(as.character(jsonlite::toJSON(output$metadata, auto_unbox = TRUE, force = TRUE)), collapse = "")
    expect_match(json, "PRJNA40-homo_sapiens", fixed = TRUE)   # row 40 is in the widget itself (page 3)
    expect_match(json, "extend[^a-z]{1,8}csv")
    expect_false(grepl("serverSide[^a-z]{1,8}true", json))
    expect_false(grepl("ajax", json, fixed = TRUE))
  })
})
