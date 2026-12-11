# Smart selection names (Håkon 2026-12-11): study / study-sub / most specific shared value (-sub) / fallback

smart_meta <- function() {
  data.frame(
    Run = paste0("R", 1:12),
    BioProject = c(rep("PRJA", 4), rep("PRJB", 4), rep("PRJC", 4)),
    CELL_LINE = c(rep("HEK293", 4), rep("HEK293", 2), "HEK293T", "HEK293T", rep("HeLa", 2), "", NA),
    TISSUE = c(rep("kidney", 8), rep("cervix", 2), "liver", "liver"),
    INHIBITOR = c(rep("chx", 10), "none", "none"),
    stringsAsFactors = FALSE)
}

test_that("one study: all of it -> study, part of it -> study-sub", {
  m <- smart_meta()
  expect_identical(rc_selection_smart_name(paste0("R", 1:4), m), "PRJA")
  expect_identical(rc_selection_smart_name(paste0("R", 1:2), m), "PRJA-sub")
})

test_that("many studies: the most specific shared value names the selection", {
  m <- smart_meta()
  # R1..R6 are all HEK293 libraries (6), all kidney (8): HEK293 is smaller -> HEK293 (complete set)
  expect_identical(rc_selection_smart_name(paste0("R", 1:6), m), "HEK293")
  # strict subset of HEK293 over two studies
  expect_identical(rc_selection_smart_name(paste0("R", c(1, 5)), m), "HEK293-sub")
  # HEK293 + HEK293T: cell line differs, tissue shared -> kidney-sub
  expect_identical(rc_selection_smart_name(paste0("R", c(1, 7)), m), "kidney-sub")
  # all kidney
  expect_identical(rc_selection_smart_name(paste0("R", 1:8), m), "kidney")
  # kidney + cervix: only the inhibitor is shared
  expect_identical(rc_selection_smart_name(paste0("R", c(1, 9)), m), "chx-sub")
})

test_that("empty and generic values never name a selection; fallback is empty", {
  m <- smart_meta()
  # R11 (cell line "") + R12 (NA) from PRJC + R1: no shared study / cell line / tissue / inhibitor
  expect_identical(rc_selection_smart_name(c("R1", "R11"), m), "")
  expect_identical(rc_selection_smart_name(c("R11", "R12", "R9"), m), "PRJC-sub")
  m$BioProject <- NULL
  expect_identical(rc_selection_smart_name(c("R11", "R12"), m), "liver")   # "none" inhibitor skipped, cell line empty
  expect_identical(rc_selection_smart_name(character(), m), "")
  expect_identical(rc_selection_smart_name("not_a_run", m), "")
  expect_identical(rc_selection_smart_name("R1", NULL), "")
})

test_that("name collisions get a number", {
  m <- smart_meta()
  sel <- paste0("R", c(1, 5))
  expect_identical(rc_selection_smart_name(sel, m, taken = "HEK293-sub"), "HEK293-sub2")
  expect_identical(rc_selection_smart_name(sel, m, taken = c("HEK293-sub", "HEK293-sub2")), "HEK293-sub3")
  expect_identical(rc_selection_smart_name(paste0("R", 1:4), m, taken = "PRJA"), "PRJA2")
})

test_that("group hint: lasso, box and table selections get the smart name, legend keeps its category", {
  m <- smart_meta(); none <- list(global = "", columns = c("", ""))
  st <- rc_selgroups_empty()
  lasso <- observatory_selection_hint(list(idx = list(0, 1), source = "lasso"), c("R1", "R5"), none, st,
                                      runs = c("R1", "R5"), metadata = m)
  expect_identical(lasso$name, "HEK293-sub"); expect_identical(lasso$source, "umap")
  # a Data Table row selection (no UMAP event) is not called "Lasso k"
  table_rows <- observatory_selection_hint(NULL, c("R1", "R2"), none, st, runs = c("R1", "R2"), metadata = m)
  expect_identical(table_rows$name, "PRJA-sub")
  tab <- observatory_selection_hint(NULL, NULL, list(global = "hek", columns = c("", "")), st,
                                    runs = paste0("R", 1:6), metadata = m)
  expect_identical(tab$name, "HEK293"); expect_identical(tab$source, "table")
  st <- rc_selgroups_add(st, c("R1", "R5"), "HEK293-sub")
  again <- observatory_selection_hint(list(idx = list(0, 1), source = "box"), c("R2", "R6"), none, st,
                                      runs = c("R2", "R6"), metadata = m)
  expect_identical(again$name, "HEK293-sub2")
  # nothing shared -> old fallback
  st2 <- rc_selgroups_empty()
  expect_identical(observatory_selection_hint(list(idx = list(0, 1), source = "lasso"), c("R1", "R11"), none, st2,
                                              runs = c("R1", "R11"), metadata = m)$name, "Lasso 1")
  legend <- observatory_selection_hint(list(idx = list(0, 1), source = "legend", label = "kidney", column = "Tissue"),
                                       c("R1", "R2"), none, st2, runs = c("R1", "R2"), metadata = m)
  expect_identical(legend$name, "kidney")
})

test_that("smart name is fast on a human-sized table (6.5k libraries)", {
  n <- 6500L
  m <- data.frame(Run = paste0("SRR", seq_len(n)), BioProject = paste0("PRJ", sample.int(650, n, TRUE)),
                  CELL_LINE = sample(c(paste0("CL", 1:240), ""), n, TRUE),
                  TISSUE = sample(paste0("T", 1:38), n, TRUE), Cell_type = sample(paste0("C", 1:50), n, TRUE),
                  Organ_system = sample(paste0("O", 1:12), n, TRUE), Cancer_type = sample(paste0("K", 1:30), n, TRUE),
                  INHIBITOR = sample(c("chx", "harr", "none"), n, TRUE), stringsAsFactors = FALSE)
  m$CELL_LINE[1:400] <- "HEK293"; m$TISSUE[1:400] <- "kidney"
  sel <- m$Run[seq(1, 400, by = 2)]
  t <- system.time(for (i in 1:20) nm <- rc_selection_smart_name(sel, m))[["elapsed"]] / 20
  expect_identical(nm, "HEK293-sub")
  expect_lt(t, 0.05)
})
