context("Design pass 2026-12-08: Tracks, Heatmap, Gene, Orthologs UI")
library(RiboCrypt)

test_that("Heatmap display options sit in a closed View options drawer; ids and JS classes are kept", {
  html <- as.character(RiboCrypt:::megabrowser_view_controls(shiny::NS("mb")))
  expect_match(html, "<details class=\"rc-advanced mega-view-advanced\"", fixed = TRUE)
  expect_false(grepl("<details[^>]* open", html))
  for (id in c("mb-collapsed_clusters", "mb-collapsed_translons", "mb-visible_groups", "mb-enrichment_metadata",
               "mb-heatmap_only", "mb-reset_view", "mb-region_score_legend", "mb-frame_legend", "mb-display_counts"))
    expect_match(html, paste0('id="', id, '"'), fixed = TRUE)
  for (cl in c("mega-sidebar-control", "mega-focus-control", "mega-height-control", "mega-reset-view"))
    expect_match(html, cl, fixed = TRUE)
  # legends and counts stay outside the drawer
  drawer_end <- regexpr("</details>", html, fixed = TRUE)
  expect_gt(regexpr('id="mb-display_counts"', html, fixed = TRUE), drawer_end)
})

test_that("Orthologs: power-user inputs in a drawer, empty state before the first view, download only with a view", {
  ui <- as.character(RiboCrypt:::ortholog_ui("ortholog"))
  for (id in c("ortholog-flank", "ortholog-retain_introns", "ortholog-frames", "ortholog-go", "ortholog-download"))
    expect_match(ui, paste0('id="', id, '"'), fixed = TRUE)
  expect_match(ui, "<details class=\"rc-advanced rc-ortholog-advanced\"", fixed = TRUE)
  expect_match(ui, 'data-display-if="output.has_view"', fixed = TRUE)
  src <- paste(deparse(RiboCrypt:::ortholog_server), collapse = " ")
  expect_true(grepl("rc_empty_state(", src, fixed = TRUE))
  expect_false(grepl("options(RiboCrypt.ortholog_table)", src, fixed = TRUE))
})

test_that("Gene card: friendly notices without file paths and an About CPM disclosure", {
  src <- paste(deparse(RiboCrypt:::gene_card_server), collapse = " ")
  expect_false(grepl("libSizes_gene_mrna.rds", src, fixed = TRUE))
  expect_true(grepl("rc_empty_state(", src, fixed = TRUE))
  ui <- as.character(RiboCrypt:::gene_card_ui("gene_card"))
  expect_match(ui, "About CPM", fixed = TRUE)
})

test_that("Tracks and Heatmap share the page-local toolbar CSS once", {
  css <- as.character(RiboCrypt:::rc_locus_toolbar_page_css())
  expect_match(css, "@media (max-width: 600px)", fixed = TRUE)
  expect_match(css, ".rc-colour-mode", fixed = TRUE)
})
