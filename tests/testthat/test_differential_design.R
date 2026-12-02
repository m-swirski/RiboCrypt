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

# Design rules of 2026-12-02 (Håkon decisions 1, 2a-c, 3)
test_that("FRACTION rule table: agent, matched control and treatment parts; protocol tokens stay protocol", {
  r <- differential_fraction_rules()
  expect_setequal(r$rule, c("infection_agent", "matched_control", "treatment"))
  x <- differential_split_fraction(
    c("hiv1_rnasei", "rnasei", "siCTRL", "fasting_run1", "AL_run1", "Torin1_50nM", "cyto", "CamKIIa_RiboTag", "dmso", "Triton_0.1pct", "low_SARS2", "dmso_auto_1", "low_SARS2"),
    c("infected", "WT", "control", "starved", "control", "KO", "infected", "infected", "KO", "control", "control", "control", "infected"))
  expect_identical(x$pert_suffix, c("hiv1", "", "siCTRL", "", "", "", "", "", "", "", "low_SARS2", "", "low_SARS2"))
  expect_identical(x$treatment, c("", "", "", "fasting", "AL", "Torin1_50nM", "", "", "", "", "", "", ""))
  expect_identical(x$prot, c("rnasei", "rnasei", "", "run1", "run1", "", "cyto", "CamKIIa_RiboTag", "", "Triton_0.1pct", "", "auto_1", ""))
  expect_identical(x$rule, c("infection_agent", "", "matched_control", "treatment", "treatment", "treatment", "", "", "treatment", "", "matched_control", "treatment", "infection_agent"))
})

test_that("infected: the virus strain in FRACTION is part of the perturbation, shared by RNA and Ribo", {
  s <- samples(grp("ribo", "rm", 2, CONDITION = "WT", FRACTION = "mock"), grp("ribo", "r1", 2, CONDITION = "infected", FRACTION = "PR8"),
               grp("ribo", "r2", 2, CONDITION = "infected", FRACTION = "PR8deltaNS1"),
               grp("rna", "nm", 2, CONDITION = "WT", FRACTION = "mock"), grp("rna", "n1", 2, CONDITION = "infected", FRACTION = "PR8"))
  d <- differential_contrasts(s)
  c1 <- d$contrasts[cmp == "infected PR8" & ref == "control mock"]
  expect_identical(nrow(c1), 1L)
  expect_identical(c1$factor, "CONDITION")
  expect_setequal(unique(d$arms[contrast_id == c1$contrast_id, modality]), c("ribo", "rna"))
  expect_true(differential_is_control("control mock"))
  expect_identical(nrow(d$contrasts[cmp == "infected PR8deltaNS1" & ref == "infected PR8"]), 1L)
})

test_that("siCTRL is the matched control of the knock-down; the pure WT stays a separate control", {
  s <- samples(grp("ribo", "w", 2, CONDITION = "WT"), grp("ribo", "c", 2, CONDITION = "WT", FRACTION = "siCTRL"),
               grp("ribo", "k", 2, CONDITION = "KD", GENE = "UPF1"),
               grp("rna", "nc", 2, CONDITION = "WT", FRACTION = "siCTRL"), grp("rna", "nk", 2, CONDITION = "KD", GENE = "UPF1"))
  d <- differential_contrasts(s)
  te <- d$contrasts[cmp == "KD UPF1" & ref == "control siCTRL"]
  expect_identical(nrow(te), 1L)
  expect_setequal(unique(d$arms[contrast_id == te$contrast_id, modality]), c("ribo", "rna"))
})

test_that("treatment in FRACTION is its own factor in genotype x treatment designs; DMSO is the untreated level", {
  s <- data.table::rbindlist(lapply(c("ribo", "rna"), function(m) samples(
    grp(m, paste0(m, "wd"), 2, CONDITION = "WT", FRACTION = if (m == "ribo") "dmso" else ""),
    grp(m, paste0(m, "wt"), 2, CONDITION = "WT", FRACTION = "torin1"),
    grp(m, paste0(m, "kd"), 2, CONDITION = "KO", GENE = "LARP1", FRACTION = "dmso"),
    grp(m, paste0(m, "kt"), 2, CONDITION = "KO", GENE = "LARP1", FRACTION = "torin1"))), fill = TRUE)
  d <- differential_contrasts(s)
  bio <- d$contrasts[kind == "biological"]
  expect_setequal(bio$contrast_id, c("CONDITION:KO LARP1_vs_control@none", "CONDITION:KO LARP1_vs_control@torin1",
                                     "TREATMENT:torin1_vs_none@control", "TREATMENT:torin1_vs_none@KO LARP1"))
  for (id in bio$contrast_id) expect_setequal(unique(d$arms[contrast_id == id, modality]), c("ribo", "rna"))
})

test_that("a treatment that always goes with one perturbation is folded into it (aliased factors)", {
  s <- samples(grp("ribo", "a", 2, CONDITION = "WT", FRACTION = "AL_run1"), grp("ribo", "f", 2, CONDITION = "starved", FRACTION = "fasting_run1"),
               grp("rna", "na", 2, CONDITION = "WT", FRACTION = "AL"), grp("rna", "nf", 2, CONDITION = "starved", FRACTION = "fasting"))
  d <- differential_contrasts(s)
  b <- d$contrasts[kind == "biological"]
  expect_identical(b$cmp, "starved fasting"); expect_identical(b$ref, "control AL")
  expect_setequal(unique(d$arms[contrast_id == b$contrast_id, modality]), c("ribo", "rna"))
})

test_that("cell line and its tissue of origin are one factor (2c)", {
  s <- samples(grp("ribo", "a", 2, CELL_LINE = "HEK293", TISSUE = "kidney"), grp("ribo", "b", 2, CELL_LINE = "Huh7", TISSUE = "liver"),
               grp("rna", "c", 2, CELL_LINE = "HEK293", TISSUE = "kidney"), grp("rna", "d", 2, CELL_LINE = "Huh7", TISSUE = "liver"))
  d <- differential_contrasts(s)
  expect_identical(d$contrasts$contrast_id, "CELL_LINE:Huh7_vs_HEK293")
  expect_identical(d$samples$TISSUE[1], "kidney")  # sheet values kept
  # primary tissues without a cell line still give tissue contrasts
  t2 <- differential_contrasts(samples(grp("ribo", "l", 2, TISSUE = "liver"), grp("ribo", "h", 2, TISSUE = "heart")))
  expect_identical(t2$contrasts$factor, "TISSUE")
  # one cell line in two tissues (differentiation) keeps TISSUE as a factor
  t3 <- differential_contrasts(samples(grp("ribo", "x", 2, CELL_LINE = "iPSC1", TISSUE = "heart"), grp("ribo", "y", 2, CELL_LINE = "iPSC1", TISSUE = "embryonic")))
  expect_identical(t3$contrasts$factor, "TISSUE")
  # sorted cell types of one tissue against the whole tissue (CELL_LINE empty): CELL_LINE contrast
  t4 <- differential_contrasts(samples(grp("ribo", "w", 2, TISSUE = "testis"), grp("ribo", "s", 2, CELL_LINE = "spermatocytes", TISSUE = "testis"),
                                       grp("ribo", "r", 2, CELL_LINE = "round_spermatids", TISSUE = "testis")))
  expect_true(all(t4$contrasts$factor == "CELL_LINE"))
  expect_identical(nrow(t4$contrasts), 3L)
})

test_that("untreated controls without a time point are the reference at every time point (2a)", {
  s <- samples(grp("ribo", "u", 2, CONDITION = "WT"), grp("ribo", "i2", 2, CONDITION = "infected", TIMEPOINT = "2h"),
               grp("ribo", "i8", 2, CONDITION = "infected", TIMEPOINT = "8h"),
               grp("rna", "nu", 2, CONDITION = "WT"), grp("rna", "n2", 2, CONDITION = "infected", TIMEPOINT = "2h"))
  d <- differential_contrasts(s)
  cond <- d$contrasts[factor == "CONDITION"]
  expect_setequal(cond$contrast_id, c("CONDITION:infected_vs_control@2h", "CONDITION:infected_vs_control@8h"))
  expect_match(cond$note, "reference: control at baseline time")
  expect_setequal(unique(d$arms[contrast_id == "CONDITION:infected_vs_control@2h", modality]), c("ribo", "rna"))
  # WT at 0h works the same; a control at the same time is preferred (no baseline contrast then)
  s2 <- samples(grp("ribo", "z", 2, CONDITION = "WT", TIMEPOINT = "0h"), grp("ribo", "t", 2, CONDITION = "tunicamycin", TIMEPOINT = "2h"),
                grp("ribo", "c2", 2, CONDITION = "WT", TIMEPOINT = "2h"))
  d2 <- differential_contrasts(s2)
  expect_identical(d2$contrasts[factor == "CONDITION", note], "")
})

test_that("the reference is control / 0h, never alphabetical; times compare unit-aware (2b)", {
  expect_identical(differential_orient("30min", "2h"), c("2h", "30min"))
  expect_identical(differential_orient("1d", "6h"), c("1d", "6h"))
  expect_equal(differential_time_hours(c("30min", "2h", "1.5h", "6hpi", "2d", "e15", "ZT04", "x")), c(0.5, 2, 1.5, 6, 48, 360, 4, NA))
  tp <- c("1.5h", "3h", "6h", "12h", "18h", "24h", "30h")
  s <- data.table::rbindlist(c(lapply(tp, function(t) grp("rna", paste0("n", t), 2, CONDITION = "infected", TIMEPOINT = t)),
                               lapply(tp[-1], function(t) grp("ribo", paste0("r", t), 2, CONDITION = "infected", TIMEPOINT = t))))
  d <- differential_contrasts(s)
  tpc <- d$contrasts[factor == "TIMEPOINT"]
  expect_true(all(tpc$ref %in% c("1.5h", "3h")))  # earliest; 3h added because 1.5h has no Ribo
  expect_true(any(tpc$ref == "3h" & tpc$cmp == "30h"))
  expect_identical(differential_reference_level(c("b", "a", "untreated")), "untreated")
  expect_identical(differential_orient("uninduced", "induced"), c("induced", "uninduced"))
  expect_identical(differential_reference_level(c("12h", "2h", "1d")), "2h")
})

test_that("duplicate links: KEEP = FALSE re-uploads of a kept library in another study", {
  m <- data.table::data.table(Run = c("D1", "D2", "K1", "K2", "X1", "W1"), BioProject = c("A", "A", "B", "B", "A", "A"),
                              LIBRARYTYPE = "RFP", KEEP = c("FALSE", "FALSE", "TRUE", "TRUE", "FALSE", "FALSE"),
                              COMMENT = c("KEEP=FALSE: DUPLICATE: identical reads/alignments to K1 (B)", "duplicate of K2", "", "",
                                          "broken library", "duplicate of W2"), CONDITION = "WT")
  m$COMMENT[1] <- "KEEP=FALSE: DUPLICATE: identical reads/alignments to SRR1 (B)"; m$Run[3] <- "SRR1"
  m$COMMENT[2] <- "duplicate of SRR2"; m$Run[4] <- "SRR2"
  l <- differential_duplicate_links(m)
  expect_setequal(l$Run, c("D1", "D2"))
  expect_identical(l[Run == "D1", kept], "SRR1")
  expect_identical(unique(l$kept_bioproject), "B")
  # a duplicate inside the same study is not linked (it would count one library twice)
  m2 <- data.table::copy(m); m2[Run == "SRR1", BioProject := "A"]
  expect_false("D1" %in% differential_duplicate_links(m2)$Run)
  expect_identical(nrow(differential_duplicate_links(m[0])), 0L)
})
