# Contrasts from the source design
samples <- function(...) data.table::rbindlist(list(...), fill = TRUE)
grp <- function(modality, prefix, n, ...) data.table::data.table(Run = sprintf("%s%d", prefix, seq_len(n)), modality = modality, ...)

test_that("knock-down against control: one contrast shared by RNA and Ribo, baseline spellings unified", {
  s <- samples(grp("ribo", "RB_ctrl", 2, CONDITION = "control", GENE = "", INHIBITOR = "chx"),
               grp("ribo", "RB_kd", 2, CONDITION = "KD", GENE = "ABC1", INHIBITOR = "chx"),
               grp("rna", "RN_ctrl", 2, CONDITION = "WT", GENE = ""),
               grp("rna", "RN_kd", 3, CONDITION = "KD", GENE = "ABC1"))
  d <- differential_contrasts(s)
  expect_identical(nrow(d$contrasts), 1L)
  expect_identical(d$contrasts$cmp, "KD ABC1")
  expect_identical(d$contrasts$ref, "control")
  expect_identical(d$contrasts$kind, "biological")
  n <- d$arms[, .N, by = .(modality, arm)]
  expect_identical(n[modality == "rna" & arm == "cmp", N], 3L)
  expect_setequal(d$arms[modality == "ribo" & arm == "ref", Run], c("RB_ctrl1", "RB_ctrl2"))
})

test_that("cells that differ in two factors are not compared; strata are kept", {
  s <- samples(grp("ribo", "a", 2, CELL_LINE = "HeLa", CONDITION = "control"), grp("ribo", "b", 2, CELL_LINE = "HeLa", CONDITION = "starved"),
               grp("ribo", "c", 2, CELL_LINE = "HEK293", CONDITION = "control"), grp("ribo", "d", 2, CELL_LINE = "HEK293", CONDITION = "starved"))
  d <- differential_contrasts(s)
  cond <- d$contrasts[factor == "CONDITION"]
  expect_identical(nrow(cond), 2L)
  expect_setequal(cond$stratum, c("HeLa", "HEK293"))
  expect_true(all(cond$ref == "control"))
  expect_identical(nrow(d$contrasts[factor == "CELL_LINE"]), 2L)
  expect_identical(nrow(d$contrasts), 4L)  # never HeLa control vs HEK293 starved
  for (id in d$contrasts$contrast_id) {
    a <- d$arms[contrast_id == id]
    expect_identical(length(intersect(a[arm == "cmp", Run], a[arm == "ref", Run])), 0L)
  }
})

test_that("time courses compare against the reference only; orientation by control, then time", {
  tp <- c("0h", "1h", "2h", "4h", "8h", "16h")
  s <- data.table::rbindlist(lapply(tp, function(t) grp("ribo", paste0("t", t, "_"), 2, TIMEPOINT = t)))
  d <- differential_contrasts(s)
  expect_identical(nrow(d$contrasts), 5L)
  expect_true(all(d$contrasts$ref == "0h"))
  expect_identical(differential_orient("2h", "10h"), c("10h", "2h"))
  expect_identical(differential_orient("DMSO", "torin"), c("torin", "DMSO"))
  expect_identical(differential_orient("b", "a"), c("b", "a"))
  expect_true(all(differential_is_control(c("", "WT", "untreated", "siCtrl", "DMSO", "mock"))))
  expect_false(any(differential_is_control(c("KD", "starved", "torin1", "controlled release"))))
})

test_that("protocol factors give single-modality contrasts and must match inside a biological contrast", {
  s <- samples(grp("ribo", "chx_c", 2, CONDITION = "control", INHIBITOR = "chx"), grp("ribo", "harr_c", 2, CONDITION = "control", INHIBITOR = "harr"),
               grp("ribo", "chx_t", 2, CONDITION = "treated", INHIBITOR = "chx"),
               grp("rna", "rna_c", 2, CONDITION = "control"), grp("rna", "rna_t", 2, CONDITION = "treated"))
  d <- differential_contrasts(s)
  bio <- d$contrasts[kind == "biological"]
  expect_identical(nrow(bio), 1L)
  # Ribo arms of the biological contrast: chx only (harringtonine has no treated arm)
  expect_setequal(d$arms[contrast_id == bio$contrast_id & modality == "ribo", Run], c("chx_c1", "chx_c2", "chx_t1", "chx_t2"))
  prot <- d$contrasts[kind == "protocol"]
  expect_identical(nrow(prot), 1L)
  expect_identical(unique(d$arms[contrast_id == prot$contrast_id, modality]), "ribo")
  expect_match(prot$label, "Ribo only")
})

test_that("no contrast without two cells; unreplicated arms are kept; the cap ranks replicated contrasts first", {
  expect_identical(nrow(differential_contrasts(grp("ribo", "a", 4, CONDITION = "x"))$contrasts), 0L)
  s <- samples(grp("ribo", "c", 2, CONDITION = "control"), grp("ribo", "one", 1, CONDITION = "drugA"), grp("ribo", "two", 2, CONDITION = "drugB"))
  d <- differential_contrasts(s)
  expect_identical(nrow(d$contrasts), 3L)
  expect_identical(d$contrasts$cmp[1], "drugB")  # replicated in both arms first
  capped <- differential_contrasts(s, max_contrasts = 1L)
  expect_identical(nrow(capped$contrasts), 1L)
  expect_identical(capped$dropped, 2L)
  expect_true(all(capped$arms$contrast_id == capped$contrasts$contrast_id))
})

test_that("modality mapping and experiment design fallback", {
  expect_identical(differential_modality_of(c("RFP", "RNA", "disome", "SSU", "CAGE")), c("ribo", "rna", "disome", "ssu", NA))
  s <- differential_samples(data.frame(Run = c("a", "a", "b"), modality = c("ribo", "ribo", "weird"), CONDITION = c(NA, NA, "x")))
  expect_identical(nrow(s), 1L)
  expect_identical(s$CONDITION, "control")
})
