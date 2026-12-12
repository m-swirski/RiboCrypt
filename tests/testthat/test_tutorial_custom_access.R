# QA round 2, item 12: the Translation page is collaborator-only; tutorial and nav item say so
test_that("tutorial marks Translation as custom access", {
  txt <- paste(readLines(tutorial_v2_file(), warn = FALSE), collapse = " ")
  expect_false(grepl("Differential expression and Translation are in", txt, fixed = TRUE))
  expect_match(txt, "Translation there is a collaborator page (custom access", fixed = TRUE)
})

test_that("Translation nav item is labelled custom access and keeps its tab value", {
  html <- as.character(shiny::navbarPage("x", shiny::navbarMenu("m", translation_ui("translation"))))
  expect_match(html, "Translation (custom access)", fixed = TRUE)
  expect_match(html, "data-value=\"Translation\"", fixed = TRUE)
})
