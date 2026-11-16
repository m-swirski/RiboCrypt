test_that("recipes round trip in a fragment and hashes reflect groups", {
  recipe <- list(exp = "human", split = "INHIBITOR", classes = "fig2_priority", min_libs = 2, filters = list(CELL_LINE = c("A", "B")))
  expect_equal(RiboCrypt:::explorer_recipe_from_hash(RiboCrypt:::explorer_recipe_hash(recipe)), recipe)
  a <- RiboCrypt:::explorer_dataset("Homo sapiens", "RFP", list(b = c("r2", "r1"), a = "r3"), recipe)
  b <- RiboCrypt:::explorer_dataset("Homo sapiens", "RFP", list(a = "r3", b = c("r1", "r2")), recipe)
  expect_identical(a$hash, b$hash)
  expect_false(identical(a$hash, RiboCrypt:::explorer_dataset("Homo sapiens", "RFP", list(a = "r3", b = "r1"), recipe)$hash))
  expect_error(RiboCrypt:::explorer_dataset("x", "RFP", list(a = "r", b = "r"), recipe))
})

test_that("priority and raw splits merge rare groups", {
  m <- data.frame(Run = paste0("r", 1:6), INHIBITOR = c("chx,ltm", "harr,chx", "none", NA, "weird", "weird"))
  g <- RiboCrypt:::explorer_groups(m, min_libs = 1)
  expect_equal(g$Lactimidomycin, "r1"); expect_equal(g$Harringtonine, "r2")
  expect_equal(g$`No drug / frozen`, "r3"); expect_equal(g$Unspecified, "r4")
  expect_equal(RiboCrypt:::explorer_groups(m, classes = "raw", min_libs = 2)$Other, paste0("r", 1:4))
})

test_that("human collection matches the paper Figure 2 classification", {
  collection <- path.expand("~/livemount/Bio_data/ORFik_experiments_local/all_samples-Homo_sapiens.csv")
  source <- path.expand("~/livemount/Bio_data/NGS_pipeline/metadata_done_samples.csv")
  skip_if_not(file.exists(collection) && file.exists(source), "Server human metadata unavailable")
  runs <- data.table::fread(collection, skip = 3, select = "Run")$Run
  m <- data.table::fread(source, select = c("Run", "INHIBITOR"))
  m <- as.data.frame(m[match(runs, m$Run), ])
  m$Run <- runs
  drug <- tolower(ifelse(is.na(m$INHIBITOR), "", m$INHIBITOR))
  expected <- ifelse(grepl("ltm|lactim", drug), "Lactimidomycin", ifelse(grepl("harr", drug), "Harringtonine", ifelse(grepl("chx", drug), "Cycloheximide", ifelse(grepl("frozen|none|no_drug", drug), "No drug / frozen", ifelse(drug == "" | grepl("not.?stated|unknown", drug), "Unspecified", "Other")))))
  actual <- RiboCrypt:::explorer_groups(m, min_libs = 1)
  expect_equal(actual, lapply(split(runs, expected), sort, method = "radix"))
})

test_that("unmatched and small classes share Other", {
  m <- data.frame(Run = paste0("r", 1:4), INHIBITOR = c("weird", "weird", "chx", "none"))
  g <- RiboCrypt:::explorer_groups(m, min_libs = 2)
  expect_named(g, "Other")
  expect_equal(g$Other, paste0("r", 1:4))
})
