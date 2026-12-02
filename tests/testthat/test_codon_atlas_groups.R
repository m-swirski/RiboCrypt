test_that("codon atlas group runs are the runs of that group only", {
  sel <- data.table::data.table(Run = c("a", "b", "c", "d"), group = factor(c("g1", "g1", "g2", "g2")),
                                used = c(TRUE, TRUE, TRUE, FALSE))
  expect_identical(RiboCrypt:::codon_atlas_runs_of(sel, "g1"), c("a", "b"))
  expect_identical(RiboCrypt:::codon_atlas_runs_of(sel, "g2"), "c")
  expect_identical(RiboCrypt:::codon_atlas_runs_of(sel, "__all__"), c("a", "b", "c"))
  expect_identical(RiboCrypt:::codon_atlas_runs_of(sel, NULL), c("a", "b", "c"))
})
