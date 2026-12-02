test_that("rc_subset holds disjoint named groups and round-trips through JSON", {
  s <- rc_subset(list(control = c("SRR1", "SRR2"), stress = "SRR3"), "Homo sapiens", source = "manual", label = "t")
  expect_s3_class(s, "rc_subset")
  expect_s3_class(s, "explorer_dataset")
  expect_setequal(rc_subset_runs(s), c("SRR1", "SRR2", "SRR3"))
  expect_equal(nrow(rc_subset_table(s)), 3L)
  s2 <- rc_subset_from_json(rc_subset_to_json(s))
  expect_identical(s2$groups, s$groups)
  expect_identical(s2$hash, s$hash)
  expect_error(rc_subset(list(a = "SRR1", b = "SRR1"), "Homo sapiens"))
})

test_that("rc_subset_from_text parses user lists and drops unknown runs", {
  s <- rc_subset_from_text("Run,group\nSRR1,ctrl\nSRR2,ctrl\nSRR3,stress\nSRR9,stress\nSRR1,stress",
                           "Homo sapiens", known_runs = c("SRR1", "SRR2", "SRR3"))
  expect_identical(s$groups, list(ctrl = c("SRR1", "SRR2"), stress = "SRR3"))
  expect_identical(attr(s, "unknown"), "SRR9")
  one <- rc_subset_from_text(c("SRR1", "SRR2"), "Homo sapiens", label = "mine")
  expect_identical(names(one$groups), "mine")
})

test_that("rc_subset_from_metadata filters and splits", {
  meta <- data.frame(Run = paste0("SRR", 1:6), TISSUE = rep(c("kidney", "liver"), 3),
                     INHIBITOR = rep(c("chx", "ltm", "chx"), 2))
  s <- rc_subset_from_metadata(meta, "Homo sapiens", filters = list(TISSUE = "kidney"), split = "INHIBITOR")
  expect_setequal(rc_subset_runs(s), c("SRR1", "SRR3", "SRR5"))
  expect_setequal(names(s$groups), c("chx", "ltm"))
  all <- rc_subset_from_metadata(meta, "Homo sapiens", label = "All")
  expect_equal(lengths(all$groups), c(All = 6L))
})
