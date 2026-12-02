# Shared quality filter and inhibitor-mix warning (phase 3 F3.4)

qp_qc <- function() data.table::data.table(
  Run = paste0("R", 1:8), study = rep(c("P1", "P2"), each = 4), grade = c("A", "B", "C", "D", "D", "D", "not graded", "A"),
  register_bad = c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, NA, FALSE), best_frame_top = c(0L, 0L, 0L, 0L, 1L, 0L, NA, 0L),
  psites = c(5e6, 5e5, 2e5, 5e6, 5e6, 5e4, NA, 3e6), INHIBITOR = c("chx", "chx", "", "chx", "harr", "", "", "ltm"))

test_that("presets: standard removes the grade D reasons, strict keeps A / B, off keeps all", {
  q <- rc_quality_preset(NULL, qp_qc())
  expect_equal(q$table[keep == TRUE]$Run, c("R1", "R2", "R3", "R7", "R8"))
  expect_equal(q$table$why, c("ok", "ok", "ok", "register", "frame", "low_depth", "ok", "ok"))
  expect_equal(q$counts[["kept"]], 5L); expect_equal(q$counts[["studies"]], 2L)
  expect_equal(unname(q$counts[c("register", "frame", "low_depth", "grade", "unmeasured")]), c(1L, 1L, 1L, 0L, 1L))
  s <- rc_quality_preset(NULL, qp_qc(), "strict")
  expect_equal(s$table[keep == TRUE]$Run, c("R1", "R2", "R8"))
  expect_equal(s$counts[["grade"]], 2L)   # R3 (grade C) and R7 (not graded)
  o <- rc_quality_preset(NULL, qp_qc(), "off")
  expect_true(all(o$table$keep))
  expect_null(q$subset)                   # NULL subset stays "all libraries"
})

test_that("a subset is filtered group by group and libraries without QC rows are counted as missing", {
  sub <- rc_subset(list(a = c("R1", "R4", "R9"), b = c("R5", "R8")), "Homo sapiens")
  q <- rc_quality_preset(sub, qp_qc())
  expect_s3_class(q$subset, "rc_subset")
  expect_equal(q$subset$groups, list(a = "R1", b = "R8"))
  expect_equal(q$counts[["selected"]], 5L); expect_equal(q$counts[["missing"]], 1L); expect_equal(q$counts[["kept"]], 2L)
  expect_equal(as.character(q$table$group), c("a", "a", "b", "b"))
  none <- rc_quality_preset(rc_subset(list(a = "R4"), "Homo sapiens"), qp_qc())
  expect_null(none$subset); expect_equal(none$counts[["kept"]], 0L)
})

test_that("rule text and chips state the thresholds and the counts", {
  expect_match(rc_quality_rule_text(), "100 k CDS P-sites")
  expect_match(rc_quality_rule_text(rc_quality_rule("off")), "off")
  html <- as.character(rc_quality_chips(rc_quality_preset(NULL, qp_qc())$counts))
  expect_match(html, "<b>5</b>\\s+libraries from 2 studies used")
  expect_match(html, "excluded: P-site register flag"); expect_match(html, "excluded: low depth")
  expect_no_match(as.character(rc_quality_chips(rc_quality_preset(NULL, qp_qc())$counts, main = FALSE)), "studies used")
})

test_that("inhibitor classes and the elongation rule", {
  expect_equal(as.character(rc_inhibitor_class(c("chx", "", NA, "frozen", "harr", "chx_harr", "ltm", "lactim", "Retapamulin", "puro", "chx_chloram"))),
               c("chx", "none", "none", "none", "initiation", "initiation", "initiation", "initiation", "initiation", "other", "other"))
  expect_equal(rc_elongation_library(c("chx", "", "harr", "chx", "puro"), c("", "cyto", "", "mito", "")), c(TRUE, TRUE, FALSE, FALSE, FALSE))
})

test_that("inhibitor-mix warning: silent for one class, severe with initiation inhibitors, per group", {
  meta <- data.table::data.table(Run = paste0("R", 1:40), INHIBITOR = c(rep("chx", 20), rep("", 10), rep("harr", 10)))
  expect_null(rc_inhibitor_mix_warning(rc_subset(list(a = paste0("R", 1:20)), "Homo sapiens"), meta))
  w <- rc_inhibitor_mix_warning(rc_subset(list(a = paste0("R", 1:30)), "Homo sapiens"), meta)
  expect_false(w$severe); expect_match(w$text, "20 cycloheximide, 10 no drug")
  w2 <- rc_inhibitor_mix_warning(NULL, meta)
  expect_true(w2$severe); expect_match(w2$text, "Initiation-inhibitor libraries")
  # one stray library (below 5 % / 2 libraries) does not warn; groups are judged separately
  expect_null(rc_inhibitor_mix_warning(rc_subset(list(a = paste0("R", c(1:20, 21))), "Homo sapiens"), meta))
  w3 <- rc_inhibitor_mix_warning(rc_subset(list(clean = paste0("R", 1:20), mixed = paste0("R", 21:40)), "Homo sapiens"), meta)
  expect_match(w3$text, "mixed: "); expect_no_match(w3$text, "clean: ")
  expect_match(as.character(rc_inhibitor_mix_ui(w3)), "alert-warning")
  expect_null(rc_inhibitor_mix_ui(NULL)); expect_null(rc_inhibitor_mix_warning(NULL, NULL))
})
