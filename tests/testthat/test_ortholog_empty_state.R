# Ortholog page empty state (QA round 2, item 11): "Choose a gene" only for empty input
test_that("empty gene asks to choose one, a prefilled gene says it is ready", {
  expect_match(ortholog_empty_text(NULL), "^Choose a gene")
  expect_match(ortholog_empty_text(""), "^Choose a gene")
  g <- data.table::data.table(gene_id = c("ENSG00000100219", "ENSG1"), symbol = c("XBP1", NA))
  expect_identical(ortholog_empty_text("ENSG00000100219", g), "XBP1 is ready. Click Update plot.")
  expect_identical(ortholog_empty_text("ENSG1", g), "ENSG1 is ready. Click Update plot.")
  expect_identical(ortholog_empty_text("ENSG2", NULL), "ENSG2 is ready. Click Update plot.")
  expect_match(paste(deparse(ortholog_server), collapse = " "), "ortholog_empty_text(input$gene", fixed = TRUE)
})
