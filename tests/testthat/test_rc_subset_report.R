# Selection report + fairness guard (R/rc_subset_report.R); toy metadata only
toy_meta <- function() {
  # studies P1-P4 hold both groups (2 + 2 libraries), P5 / P6 only one group
  m <- data.table::data.table(
    Run = sprintf("SRR%03d", 1:24),
    BioProject = c(rep(c("P1", "P2", "P3", "P4"), each = 4), rep("P5", 4), rep("P6", 4)),
    INHIBITOR = c(rep(c("chx", "chx", "frozen", "frozen"), 4), rep("chx", 4), rep("frozen", 4)),
    TISSUE = c(rep(c("kidney", "liver", "kidney", "liver"), 4), rep("kidney", 4), rep("liver", 4)),
    CELL_LINE = "HEK293", FRACTION = "", LIBRARYTYPE = "RFP", YEAR = rep(c(2019L, 2020L, 2021L), 8))
  m
}
toy_subset <- function(m, runs = m$Run) {
  m <- m[Run %in% runs]
  rc_subset(split(m$Run, m$INHIBITOR), "Homo sapiens", source = "metadata", label = "INHIBITOR split",
            recipe = list(split = "INHIBITOR"))
}

test_that("Cramer's V is 1 for an aligned and ~0 for a balanced covariate", {
  g <- rep(c("a", "b"), each = 50)
  expect_equal(rc_cramers_v(rep(c("x", "y"), each = 50), g), 1)
  expect_lt(rc_cramers_v(rep(c("x", "y"), 50), g), 0.05)
  expect_true(is.na(rc_cramers_v(rep("x", 100), g)))
  expect_true(is.na(rc_cramers_v(rep(c("x", "y"), 50), rep("a", 100))))
})

test_that("fairness verdicts: paired, partly, confounded, single", {
  m <- toy_meta()
  f <- rc_subset_fairness(toy_subset(m), m)
  expect_identical(f$level, "paired")
  expect_identical(f$n_shared_studies, 4L)
  expect_identical(f$n_paired_libraries, 16L)
  expect_match(f$text, "Paired: 4 shared studies")
  expect_true(any(f$lines$status == "ok" & grepl("4 studies contain both groups", f$lines$text)))
  expect_true(any(f$lines$status == "warn" & grepl("2 studies do not contain both groups", f$lines$text)))
  expect_false(any(grepl("p.?value|P =", f$lines$text, ignore.case = TRUE)))

  partly <- rc_subset_fairness(toy_subset(m, m[BioProject %in% c("P1", "P5", "P6"), Run]), m)
  expect_identical(partly$level, "partly")
  expect_identical(partly$n_shared_studies, 1L)

  conf <- rc_subset_fairness(toy_subset(m, m[BioProject %in% c("P5", "P6"), Run]), m)
  expect_identical(conf$level, "confounded")
  expect_identical(conf$n_shared_studies, 0L)
  expect_true(any(conf$lines$status == "bad"))
  # the tissue label is fully aligned with the groups there: V = 1 and reported
  expect_equal(conf$imbalance[field == "TISSUE", v], 1)
  expect_true(any(grepl("differ in: tissue \\(V = 1.00", conf$lines$text)))
  expect_false("INHIBITOR" %in% conf$imbalance$field)   # the split column is the contrast, not a covariate
  # balanced tissue in the paired case: small V, not reported
  expect_lt(f$imbalance[field == "TISSUE", v], 0.3)

  one <- rc_subset_fairness(rc_subset(m$Run[1:4], "Homo sapiens", label = "one"), m)
  expect_identical(one$level, "single")
  expect_true(any(grepl("one study", one$lines$text)))
})

test_that("a pair with >= 3 shared studies but few libraries in them is only partly paired", {
  m <- toy_meta()
  extra <- data.table::data.table(Run = sprintf("SRX%03d", 1:60), BioProject = "P7", INHIBITOR = "chx", TISSUE = "kidney",
                                  CELL_LINE = "HEK293", FRACTION = "", LIBRARYTYPE = "RFP", YEAR = 2020L)
  m2 <- rbind(m, extra)
  f <- rc_subset_fairness(toy_subset(m2), m2)
  expect_identical(f$level, "partly")
  expect_true(any(grepl("Only [0-9]+ % of the libraries", f$lines$text)))
})

test_that("three groups: verdict is the worst pair", {
  m <- toy_meta()
  m[BioProject == "P6", INHIBITOR := "harr"]
  x <- toy_subset(m)
  f <- rc_subset_fairness(x, m)
  expect_identical(nrow(f$pairs), 3L)
  expect_identical(f$level, "confounded")
  expect_identical(f$pairs[a == "chx" & b == "frozen", level], "paired")
})

test_that("composition counts libraries and studies per group and sums to 1", {
  m <- toy_meta()
  x <- toy_subset(m)
  grades <- data.frame(Run = m$Run, grade = rep(c("A", "B", "C", "D"), 6))
  rep <- rc_subset_report(x, m, grades)
  comp <- rep$composition
  expect_setequal(unique(comp$field), c("TISSUE", "CELL_LINE", "INHIBITOR", "FRACTION", "LIBRARYTYPE", "YEAR", "grade"))
  expect_equal(comp[, sum(share), by = .(field, group)]$V1, rep(1, 14))
  expect_identical(comp[field == "TISSUE" & group == "chx" & level == "kidney", n], 8L)
  expect_identical(comp[field == "TISSUE" & group == "chx" & level == "kidney", studies], 5L)
  expect_identical(as.character(comp[field == "FRACTION", unique(level)]), "(not stated)")
  expect_identical(rep$n_libraries, 24L); expect_identical(rep$n_studies, 6L)
  expect_identical(rep$groups$studies, c(5L, 5L))
  # studies x groups: shared studies first
  expect_identical(rep$studies$study[1:4], c("P1", "P2", "P3", "P4"))
  expect_identical(rep$studies[study == "P5", c(chx, frozen)], c(4L, 0L))
  # many labels fold into "Other"
  m2 <- data.table::copy(m)[, TISSUE := paste0("t", seq_len(.N))]
  c2 <- rc_subset_composition(toy_subset(m2), m2, top = 5L)
  expect_true("Other" %in% c2[field == "TISSUE", as.character(level)])
  expect_lte(length(unique(c2[field == "TISSUE", level])), 6L)
})

test_that("keep_paired drops exactly the unshared studies and returns an rc_subset", {
  m <- toy_meta()
  x <- toy_subset(m)
  p <- rc_subset_keep_paired(x, m)
  expect_true(is_rc_subset(p))
  expect_setequal(rc_subset_runs(p), m[BioProject %in% c("P1", "P2", "P3", "P4"), Run])
  expect_identical(p$label, "INHIBITOR split · paired studies")
  expect_identical(p$source, "metadata")
  expect_identical(rc_subset_fairness(p, m)$level, "paired")
  expect_null(rc_subset_keep_paired(toy_subset(m, m[BioProject %in% c("P5", "P6"), Run]), m))
  # round trip through the share-link JSON
  expect_setequal(rc_subset_runs(rc_subset_from_json(rc_subset_to_json(p))), rc_subset_runs(p))
})

test_that("QC gate drops C / D and keeps ungraded libraries", {
  m <- toy_meta()
  x <- toy_subset(m)
  grades <- data.frame(Run = m$Run[1:20], grade = rep(c("A", "B", "C", "D"), 5))
  q <- rc_subset_qc_gate(x, grades)
  expect_setequal(rc_subset_runs(q), c(m$Run[1:20][rep(c(TRUE, TRUE, FALSE, FALSE), 5)], m$Run[21:24]))
  expect_match(q$label, "QC A/B$")
  expect_error(rc_subset_qc_gate(x, NULL), "No QC grades")
})

test_that("cap per study is deterministic: the first n by Run per study and group", {
  m <- toy_meta()
  x <- toy_subset(m)
  cap <- rc_subset_cap_per_study(x, m, n = 1L)
  expect_identical(sort(cap$groups$chx), c("SRR001", "SRR005", "SRR009", "SRR013", "SRR017"))
  expect_identical(sort(cap$groups$frozen), c("SRR003", "SRR007", "SRR011", "SRR015", "SRR021"))
  expect_identical(rc_subset_runs(rc_subset_cap_per_study(x, m[sample(.N)], n = 1L)), rc_subset_runs(cap))
  expect_setequal(rc_subset_runs(rc_subset_cap_per_study(x, m, n = 6L)), m$Run)
})

test_that("badge and report UI render the verdict", {
  m <- toy_meta()
  x <- toy_subset(m)
  b <- as.character(rc_subset_fairness_badge(x, m))
  expect_match(b, "rc-fair-paired"); expect_match(b, "data-level=\"paired\"")
  expect_match(as.character(rc_subset_fairness_badge(NULL, m)), "rc-fair-single")
  expect_match(as.character(rc_subset_fairness_badge(toy_subset(m, m[BioProject %in% c("P5", "P6"), Run]), m)), "rc-fair-confounded")
  rep <- rc_subset_report(x, m)
  html <- as.character(rc_subset_composition_ui(rep$composition))
  expect_match(html, "rc-stack"); expect_match(html, "Tissue: kidney")
  expect_match(as.character(rc_subset_study_table_ui(rep$studies, c("chx", "frozen"))), "level=data&amp;study=P1")
})

test_that("report module: action buttons return a new subset", {
  m <- toy_meta()
  x <- toy_subset(m)
  grades <- data.frame(Run = m$Run, grade = rep(c("A", "B", "C", "D"), 6))
  shiny::testServer(rc_subset_report_server, args = list(subset = shiny::reactive(x), metadata = m,
                                                         grades = shiny::reactive(grades)), {
    expect_null(subset_out())
    session$setInputs(open = 1)
    session$setInputs(keep_paired = 1)
    expect_identical(length(rc_subset_runs(subset_out())), 16L)
    session$setInputs(qc_gate = 1)
    expect_identical(length(rc_subset_runs(subset_out())), 12L)
    session$setInputs(cap = 1)
    expect_true(is_rc_subset(subset_out()))
    expect_match(as.character(output$body$html), "Selection report")
  })
})

test_that("QA2-08: one shared study holding every library is not called 'Partly paired'", {
  m <- toy_meta()
  f <- rc_subset_fairness(toy_subset(m, c("SRR001", "SRR003")), m)   # one chx + one frozen library, both in P1
  expect_identical(f$level, "partly")
  expect_identical(f$text, "All libraries in 1 shared study; sample pairing not assessed")
  partly <- rc_subset_fairness(toy_subset(m, m[BioProject %in% c("P1", "P5", "P6"), Run]), m)
  expect_match(partly$text, "^Partly paired: 1 shared study")
})
