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

test_that("load_collection skips requested libraries missing from the megafst (pre-v2 hotfix)", {
  d <- tempfile(); dir.create(d)
  page <- file.path(d, "coverage_1_part1_forward.fst")
  fst::write_fst(data.frame(A = 1:3, B = 4:6), page)
  index <- file.path(d, "coverage_index.fst")
  fst::write_fst(data.frame(file_forward = page, stringsAsFactors = FALSE), index)
  local_mocked_bindings(coverageByTranscriptFST = function(grl, path, columns) list(data.table::data.table(A = 1:3, B = 4:6)[, ..columns]),
                        rc_access_context = function() NULL, widthPerGroup = function(grl) 100)
  grl <- GenomicRanges::GRangesList(tx1 = GenomicRanges::GRanges("1", IRanges::IRanges(1, 3), "+"))
  res <- expect_message(load_collection(index, grl = grl, columns = c("A", "B", "NEW")), "not in the megafst")
  expect_equal(colnames(res), c("A", "B"))
  expect_error(suppressMessages(load_collection(index, grl = grl, columns = "NEW")), "None of the selected libraries")
})
