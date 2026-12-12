# User-facing method text describes the computation; people/papers appear only as "Based on:" references.
test_that("Translation 'move together' method text describes the algorithm, not a person", {
  legacy <- 'Versioned Cenik-style ILR regression / CLR reconstructed residuals; gene order and universe frozen'
  te <- RiboCrypt:::translation_te_method_text(legacy)
  expect_false(grepl("Cenik", te))
  expect_match(te, "centred log-ratios", fixed = TRUE)
  expect_match(te, "residual", fixed = TRUE)
  expect_false(grepl("custom TE definition", RiboCrypt:::translation_te_method_text("custom TE definition"), fixed = TRUE))  # stored definitions are ignored
  nb <- RiboCrypt:::translation_neighbour_method_text()
  expect_match(nb, "2 cov(x, y) / (var(x) + var(y))", fixed = TRUE)
  expect_match(nb, "TE_rho", fixed = TRUE); expect_match(nb, "RNA_rho", fixed = TRUE)
  expect_match(RiboCrypt:::translation_method_reference(), "^Based on: ")
})

test_that("neighbour score matches the documented formula", {
  set.seed(1); te <- matrix(rnorm(40), 10, 4, dimnames = list(paste0("g", 1:10), paste0("c", 1:4)))
  b <- list(TE = te, RNA = te, genes = data.frame(gene_id = rownames(te), symbol = rownames(te)))
  n <- RiboCrypt:::translation_neighbours(b, "g1", colnames(te), n = 9L)
  x <- te["g1", ]; y <- te[n$gene_id[1], ]
  expect_equal(n$TE_rho[1], 2 * stats::cov(x, y) / (stats::var(x) + stats::var(y)))
})

test_that("abbreviated explainability statuses show their full name in hovers", {
  meta <- list(status_levels = c("understood", "RGST"))
  expect_identical(RiboCrypt:::explain_status_display(c("RGST", "understood", NA), meta),
                   c("Reproducible gene-specific trend", "understood", NA))
})

test_that("no person-named method labels in package R sources", {
  root <- testthat::test_path("..", "..")
  files <- c(list.files(file.path(root, "R"), full.names = TRUE), file.path(root, "inst", "scripts", "prepare_translation_atlas.R"))
  files <- files[file.exists(files)]
  skip_if(!length(files), "package sources not available")
  txt <- unlist(lapply(files, readLines, warn = FALSE))
  expect_false(any(grepl("Cenik", txt, ignore.case = TRUE)))
})
