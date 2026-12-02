# Technical runs (several SRA Runs of one library) are summed before the models (de_method_20261202)
test_that("differential_collapse_runs sums Runs of one Experiment within a cell", {
  samples <- data.table::data.table(Run = c("r1", "r2", "r3", "r4", "r5", "r6"), modality = "ribo",
    CELL_LINE = "HeLa", TISSUE = "", CONDITION = c("a", "a", "a", "a", "b", "b"), GENE = "", TIMEPOINT = "",
    INHIBITOR = "", FRACTION = c("run1", "run2", "", "", "", ""), REPLICATE = c("1", "1", "2", "2", "1", "2"),
    BATCH = c("b1", "b2", "b1", "b2", "", ""))
  counts <- list(ribo = matrix(1:24, 4, dimnames = list(paste0("g", 1:4), samples$Run)))
  units <- data.table::data.table(Run = samples$Run, modality = "ribo", unit = c("X1", "X1", "X2", "X2", "X3", ""))
  x <- differential_collapse_runs(samples, counts, units)
  expect_identical(colnames(x$counts$ribo), c("X1", "X2", "r5", "r6"))
  expect_equal(unname(x$counts$ribo[, "X1"]), unname(counts$ribo[, "r1"] + counts$ribo[, "r2"]))
  expect_identical(x$samples$Run, c("X1", "X2", "r5", "r6"))
  expect_identical(x$samples$FRACTION[1], "")   # run tags dropped
  expect_identical(x$samples$BATCH[1:2], c("", ""))  # the run index is not a batch
  expect_identical(nrow(x$runs), 6L)
  # a single-run library loses its run tag too, so it shares the cell of the summed ones
  s2 <- data.table::copy(samples); s2$FRACTION[5] <- "run3"
  w <- differential_collapse_runs(s2, counts, units)
  expect_identical(w$samples$FRACTION, rep("", 4))
  # no Experiment information: unchanged
  y <- differential_collapse_runs(samples, counts, NULL)
  expect_identical(y$counts, counts)
  # one Experiment in two cells: not merged across cells
  units2 <- data.table::copy(units); units2$unit <- "S"
  z <- differential_collapse_runs(samples, counts, units2)
  expect_identical(sort(unique(z$samples$CONDITION)), c("a", "b"))
  expect_true(all(grepl("^S_", z$samples$Run)))
})

test_that("FDR modes: standard = default backend, conservative = limma", {
  m <- differential_fdr_modes()
  expect_identical(unname(m), c(differential_default_method(), "limma"))
  expect_true(all(m %in% differential_methods()))
  expect_identical(differential_params(method = "limma")$method, "limma")
  expect_identical(differential_params()$technical_runs, "summed per SRA Experiment within a cell")
})
