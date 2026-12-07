test_that("compute_collection_table skips megafst libraries missing from metadata (pre-v2 hotfix)", {
  table <- data.table::data.table(A = c(1, 2, 3), B = c(4, 5, 6), C = c(7, 8, 9))
  df <- data.frame(Run = c("A", "B", "C"))
  metadata <- data.table::data.table(Run = c("A", "B"), BioProject = c("P1", "P1"), CONDITION = c("x", "y"))
  local_mocked_bindings(load_collection = function(path, ...) table, runIDs = function(df) df$Run)
  res <- expect_message(compute_collection_table("dummy", lib_sizes = NULL, df = df, metadata_field = "CONDITION",
                                                 normalization = "maxNormalized", kmer = 1, metadata = metadata, as_list = TRUE),
                        "not in the metadata")
  expect_setequal(colnames(res$table), c("A", "B"))
})
