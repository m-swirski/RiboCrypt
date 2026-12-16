# Codon atlas (phase 3): data layer, plots and module on a synthetic atlas (no server data).

ca_toy <- function(n_studies = 6L, per_group = 3L, effect = 0.6, seed = 1L, groups = c("ctrl", "drug")) {
  set.seed(seed)
  code <- codon_atlas_code()
  codons <- code[stop == FALSE, codon]
  libs <- data.table::CJ(study = paste0("PRJ", seq_len(n_studies)), group = groups, rep = seq_len(per_group))
  libs[, Run := sprintf("SRR%04d", .I)]
  base <- stats::setNames(stats::rnorm(61, 0, 0.3), codons)
  study_shift <- matrix(stats::rnorm(n_studies * 61, 0, 0.2), n_studies, 61, dimnames = list(unique(libs$study), codons))
  mk <- function() {
    m <- t(vapply(seq_len(nrow(libs)), function(i) {
      v <- base + study_shift[libs$study[i], ] + stats::rnorm(61, 0, 0.05)
      if (libs$group[i] == groups[2]) v["GAC"] <- v["GAC"] + effect * log(2)
      v - mean(v)
    }, numeric(61)))
    dimnames(m) <- list(libs$Run, codons); m
  }
  beta <- list(E = mk(), P = mk(), A = mk())
  se <- lapply(beta, function(m) { m[] <- 0.03; m })
  l <- data.table::data.table(Run = libs$Run, study = libs$study, genes = 5000L, cds_psites = 4000000L, heldout_EPA = 0.06,
                              median_se = 0.03, register = "ok", inhibitor = "", fraction = "", elongation = TRUE, quality = "ok")
  list(atlas = list(organism = "Homo sapiens", libs = l, beta = beta, se = se, code = code, source = "product", dir = NULL),
       design = libs)
}
ca_subset <- function(toy) rc_subset(split(toy$design$Run, toy$design$group), "Homo sapiens", source = "manual", label = "toy")

test_that("genetic code table is the standard code in grid order, CUG clade aware", {
  code <- codon_atlas_code()
  expect_equal(nrow(code), 64L)
  expect_equal(sum(code$stop), 3L)
  expect_setequal(code[stop == TRUE, codon], c("TAA", "TAG", "TGA"))
  expect_equal(code[codon == "ATG", aa], "Met")
  expect_equal(code[codon == "TGG", aa], "Trp")
  expect_equal(code[codon == "GAC", label], "GAC")
  expect_equal(code[codon == "TTT", label], "UUU")
  expect_equal(code[, .N, by = aa][aa == "Leu", N], 6L)
  expect_equal(as.character(Biostrings::translate(Biostrings::DNAStringSet(code$codon), no.init.codon = TRUE)), code$aa1)
  expect_equal(codon_atlas_code("Candida albicans")[codon == "CTG", aa], "Ser")
  expect_equal(codon_atlas_org_key("Homo sapiens"), "homo_sapiens")
  expect_equal(codon_atlas_org_label("mus_musculus"), "Mus musculus")
})

test_that("flagged, failed and low-depth libraries are excluded from every summary", {
  toy <- ca_toy()
  a <- toy$atlas
  a$libs[1, quality := "register"][2, quality := "fit"][3, quality := "low_depth"][4, elongation := FALSE]
  sel <- codon_atlas_selection(a, NULL)
  expect_equal(sel[used == FALSE, Run], a$libs$Run[1:4])
  n <- codon_atlas_selection_counts(sel, 40L)
  expect_equal(n[["used"]], nrow(a$libs) - 4L)
  expect_equal(unname(n[c("register", "fit", "low_depth", "not_elongation")]), c(1L, 1L, 1L, 1L))
  expect_true(codon_atlas_selection(a, NULL, elongation_only = FALSE)[Run == a$libs$Run[4], used])
  expect_false(codon_atlas_selection(a, NULL, elongation_only = FALSE)[Run == a$libs$Run[1], used])
  # a flagged library with absurd values does not move the summary
  a$beta$A[1, ] <- 50
  s1 <- codon_atlas_summary(a, sel[used == TRUE, Run], "A")
  expect_lt(max(abs(s1$value)), 5)
  hm <- codon_atlas_heatmap_matrix(a, sel, "A")
  expect_false(any(a$libs$Run[1:4] %in% rownames(hm$z)))
  expect_equal(codon_atlas_quality(c(1, 9, 1, 1), c("ok", "ok", "bad", "untested"), c(5000L, 5000L, 5000L, 200L)),
               c("ok", "fit", "register", "low_depth"))
  flags <- data.frame(Run = c("a", "b", "c"), mapper = "unique", codon_register_bad = c(FALSE, TRUE, TRUE), tested = c(TRUE, TRUE, FALSE))
  expect_equal(codon_atlas_register(c("a", "b", "c", "d"), flags), c("ok", "bad", "untested", "untested"))
})

test_that("summary is study-balanced: a large study does not dominate", {
  code <- codon_atlas_code(); codons <- code[stop == FALSE, codon]
  runs <- paste0("R", 1:12); study <- c(rep("big", 10), "s2", "s3")
  m <- matrix(0, 12, 61, dimnames = list(runs, codons)); m[1:10, "AAA"] <- log(2); m[11:12, "AAA"] <- -log(2)
  a <- list(libs = data.table::data.table(Run = runs, study = study, quality = "ok", elongation = TRUE),
            beta = list(A = m, P = m, E = m), se = list(A = m, P = m, E = m), code = code)
  s <- codon_atlas_summary(a, runs, "A")
  expect_equal(s[codon == "AAA", value], -1)        # median of study medians (1, -1, -1), log2
  expect_equal(s$n_studies[1], 3L); expect_equal(s$n_libs[1], 12L)
  expect_equal(dim(attr(s, "study")), c(3L, 61L))
  expect_equal(codon_atlas_summary(a, character(), "A")$n_libs[1], 0L)
})

test_that("comparison picks the design from the data and flags only the true effect", {
  toy <- ca_toy(n_studies = 6L, effect = 0.6)
  tab <- data.table::data.table(Run = toy$design$Run, group = toy$design$group, study = toy$design$study)
  res <- codon_atlas_compare(toy$atlas, tab, "ctrl", "drug")
  expect_equal(attr(res, "design"), "paired")
  expect_equal(nrow(res), 183L)
  hit <- res[codon == "GAC"]
  expect_true(all(hit$flag))
  expect_true(all(abs(hit$difference - 0.6) < 0.1))
  expect_true(all(hit$lo < 0.6 & hit$hi > 0.45))
  expect_lte(sum(res[codon != "GAC", flag]), 9L)   # the other codons shift by -effect/61 (sum to zero) at most
  expect_true(all(res$fdr >= res$p_value))
  expect_match(codon_atlas_design_text(res), "Paired by study: 6 studies")

  one <- ca_toy(n_studies = 1L, per_group = 4L)
  tab1 <- data.table::data.table(Run = one$design$Run, group = one$design$group, study = one$design$study)
  r1 <- codon_atlas_compare(one$atlas, tab1, "ctrl", "drug")
  expect_equal(attr(r1, "design"), "within")
  expect_true(r1[codon == "GAC" & site == "A", flag])
  expect_match(codon_atlas_design_text(r1), "libraries are the replicates")
  # the within design equals lm(y ~ group + study)
  two <- ca_toy(n_studies = 2L, per_group = 3L, seed = 3L)
  tab2 <- data.table::data.table(Run = two$design$Run, group = two$design$group, study = two$design$study)
  r2 <- codon_atlas_compare(two$atlas, tab2, "ctrl", "drug", sites = "A")
  y <- two$atlas$beta$A[tab2$Run, "AAA"] / log(2)
  fit <- summary(stats::lm(y ~ tab2$group + tab2$study))$coefficients
  expect_equal(r2[codon == "AAA", difference], fit[2, 1], tolerance = 1e-8)
  expect_equal(r2[codon == "AAA", se], fit[2, 2], tolerance = 1e-8)
  expect_equal(r2[codon == "AAA", p_value], fit[2, 4], tolerance = 1e-8)

  # groups in different studies: study means, Welch; equal to t.test on study means
  tabb <- data.table::copy(tab)[, study := paste(study, group)]
  ab <- toy$atlas; ab$libs <- data.table::copy(ab$libs)[, study := tabb$study[match(Run, tabb$Run)]]
  rb <- codon_atlas_compare(ab, tabb, "ctrl", "drug", sites = "A")
  expect_equal(attr(rb, "design"), "between")
  ym <- tapply(ab$beta$A[tabb$Run, "AAA"] / log(2), tabb$study, mean)
  tt <- stats::t.test(ym[grepl("drug", names(ym))], ym[grepl("ctrl", names(ym))])
  expect_equal(rb[codon == "AAA", p_value], tt$p.value, tolerance = 1e-8)
  expect_match(codon_atlas_design_text(rb), "confounded")

  # two unshared studies: no interval, no flag
  few <- tabb[study %in% c("PRJ1 ctrl", "PRJ2 drug")]
  rd <- codon_atlas_compare(ab, few, "ctrl", "drug")
  expect_equal(attr(rd, "design"), "descriptive")
  expect_true(all(is.na(rd$p_value))); expect_false(any(rd$flag))
  expect_match(codon_atlas_design_text(rd), "no test")
  expect_error(codon_atlas_compare(ab, few[group == "ctrl"], "ctrl", "drug"), "Both groups")
})

test_that("no false flags without an effect (libraries of a study are not independent)", {
  toy <- ca_toy(n_studies = 8L, per_group = 4L, effect = 0, seed = 11L)
  tab <- data.table::data.table(Run = toy$design$Run, group = toy$design$group, study = toy$design$study)
  # groups assigned by study: pooled libraries would give many false positives, study means do not
  half <- unique(tab$study)[1:4]
  tab[, group := ifelse(study %in% half, "ctrl", "drug")]
  res <- codon_atlas_compare(toy$atlas, tab, "ctrl", "drug")
  expect_equal(attr(res, "design"), "between")
  expect_lte(sum(res$flag), 2L)
  naive <- vapply(colnames(toy$atlas$beta$A), function(cd) stats::t.test(toy$atlas$beta$A[tab[group == "drug", Run], cd],
                                                                          toy$atlas$beta$A[tab[group == "ctrl", Run], cd])$p.value, numeric(1))
  expect_gt(sum(stats::p.adjust(naive, "BH") < 0.05), 10L)
})

test_that("library view, heatmap, positions and species helpers", {
  toy <- ca_toy(); a <- toy$atlas
  lib <- codon_atlas_library(a, a$libs$Run[1], "A")
  expect_equal(nrow(lib), 61L)
  expect_true(all(lib$lo < lib$value & lib$hi > lib$value))
  expect_equal(lib$hi - lib$value, rep(1.96 * 0.03 / log(2), 61), tolerance = 1e-8)
  expect_gt(attr(lib, "r"), 0.5)
  expect_true(attr(lib, "r_quantile") >= 0 && attr(lib, "r_quantile") <= 1)
  expect_null(codon_atlas_library(a, "nope", "A"))

  sel <- codon_atlas_selection(a, ca_subset(toy))
  expect_equal(levels(sel$group), c("ctrl", "drug"))
  hm <- codon_atlas_heatmap_matrix(a, sel, "A")
  expect_equal(hm$unit, "library"); expect_equal(dim(hm$z), c(nrow(a$libs), 61L))
  expect_equal(as.character(hm$rows$group), rep(c("ctrl", "drug"), each = 18))   # clustered inside groups
  hs <- codon_atlas_heatmap_matrix(a, sel, "A", max_rows = 10L)
  expect_equal(hs$unit, "study"); expect_equal(nrow(hs$z), 12L); expect_true(all(hs$rows$n == 3L))
  expect_equal(colnames(hm$z), codon_atlas_column_order(a$code)$codon)

  pos <- stats::setNames(lapply(-10:5, function(o) a$beta$A * (o == 0)), -10:5)
  z <- codon_atlas_position_matrix(pos, a$libs$Run, a$libs$study)
  expect_equal(dim(z), c(61L, 16L)); expect_true(all(z[, "-5"] == 0)); expect_gt(stats::sd(z[, "0"]), 0)
  expect_null(codon_atlas_position_matrix(NULL, "x", "y"))

  code <- a$code[stop == FALSE]
  cons <- data.table::rbindlist(lapply(c("homo_sapiens", "mus_musculus", "escherichia_coli"), function(o) {
    set.seed(5)
    b <- stats::rnorm(61)
    data.table::data.table(organism = o, window = "EPA", offset = rep(c(-2L, -1L, 0L), each = 61), codon = rep(code$codon, 3),
                           beta = if (o == "escherichia_coli") rep(rev(b), 3) else rep(b, 3) + (o == "mus_musculus") * 0.01 * seq_len(61),
                           q25 = 0, q75 = 0, n_studies = if (o == "escherichia_coli") 2L else 10L, n_libs = 20L)
  }))
  ct <- codon_atlas_species_cor(cons, "homo_sapiens", "A")
  expect_equal(ct$organism[1], "mus_musculus"); expect_gt(ct$r[1], 0.95)
  expect_equal(ct[organism == "escherichia_coli", few], TRUE)
  expect_null(codon_atlas_species_cor(cons, "nope", "A"))
  p <- plotly::plotly_build(codon_atlas_species_scatter(cons, "homo_sapiens", "mus_musculus", "A"))
  expect_equal(length(p$x$data[[2]]$x), 61L)
  expect_match(p$x$layout$annotations[[1]]$text, "Pearson r = 0.9")
  expect_s3_class(codon_atlas_species_rank_plot(ct, "mus_musculus"), "plotly")
})

test_that("product files round trip and the long fallback gives the same numbers with flags applied", {
  toy <- ca_toy(n_studies = 2L, per_group = 2L); a <- toy$atlas
  dir <- withr::local_tempdir()
  codons <- a$code[stop == FALSE, codon]
  wide <- data.table::rbindlist(lapply(names(codon_atlas_sites()), function(s) {
    se <- a$se[[s]]; colnames(se) <- paste0("se_", codons)
    data.table::data.table(Run = rownames(a$beta[[s]]), offset = codon_atlas_sites()[[s]], a$beta[[s]], se)
  }))
  fst::write_fst(wide, file.path(dir, "codon_atlas_epa_homo_sapiens.fst"))
  fst::write_fst(a$libs, file.path(dir, "codon_atlas_libs_homo_sapiens.fst"))
  expect_null(codon_atlas_dir("Mus musculus", NULL, dir))
  expect_equal(codon_atlas_dir("Homo sapiens", NULL, dir), dir)
  b <- codon_atlas_load("Homo sapiens", option = dir, long_option = NULL)
  expect_equal(b$source, "product")
  expect_equal(b$beta$A, a$beta$A[b$libs$Run, ]); expect_equal(b$se$P, a$se$P[b$libs$Run, ])
  expect_identical(codon_atlas_load("Homo sapiens", option = dir, long_option = NULL), b)   # cached
  # collection directory wins over the option
  coll <- withr::local_tempdir(); dir.create(file.path(coll, "app_products"))
  file.copy(list.files(dir, full.names = TRUE), file.path(coll, "app_products"))
  expect_equal(codon_atlas_dir("Homo sapiens", coll, NULL), file.path(coll, "app_products"))

  long <- data.table::rbindlist(lapply(names(codon_atlas_sites()), function(s) {
    data.table::data.table(Run = rep(rownames(a$beta[[s]]), 61), window = "EPA", offset = codon_atlas_sites()[[s]],
                           codon = rep(codons, each = nrow(a$libs)), beta = as.numeric(a$beta[[s]]), se = 0.03)
  }))
  f <- file.path(withr::local_tempdir(), "codon_dwell.fst"); fst::write_fst(long, f)
  ff <- file.path(dirname(f), "flags.fst")
  fst::write_fst(data.frame(Run = a$libs$Run[1:2], mapper = "unique", codon_register_bad = c(TRUE, FALSE), tested = TRUE), ff)
  md <- data.frame(Run = a$libs$Run, BioProject = a$libs$study, INHIBITOR = c("harr", rep("chx", nrow(a$libs) - 1L)), FRACTION = "")
  l <- codon_atlas_load("Homo sapiens", metadata = md, option = NULL, long_option = f, flags_path = ff)
  expect_equal(l$source, "long")
  expect_equal(l$beta$A[a$libs$Run, ], a$beta$A)
  expect_equal(l$libs[match(a$libs$Run[1:3], Run), quality], c("register", "ok", "ok"))
  expect_equal(l$libs[match(a$libs$Run[1:2], Run), elongation], c(FALSE, TRUE))
  expect_equal(l$libs$study, a$libs$study[match(l$libs$Run, a$libs$Run)])
  expect_null(codon_atlas_load("Homo sapiens", option = NULL, long_option = NULL))
})

test_that("plots build with the documented structure, phone variants use SVG and fixed axes", {
  toy <- ca_toy(); a <- toy$atlas
  sums <- stats::setNames(lapply(c("E", "P", "A"), function(s) codon_atlas_summary(a, a$libs$Run, s)), c("E", "P", "A"))
  for (phone in c(FALSE, TRUE)) {
    p <- plotly::plotly_build(codon_atlas_grid_plot(sums, a$code, phone))
    expect_equal(length(p$x$data), 6L)
    z <- p$x$data[[2]]$z
    expect_equal(dim(z), c(16L, 4L)); expect_equal(sum(is.na(z)), 3L)       # 61 sense codons, 3 stops blank
    expect_equal(z[1, 1], sums$E[codon == "TTT", value])                       # UUU top left
    expect_equal(z[16, 4], sums$E[codon == "GGG", value])
    expect_equal(sum(!is.na(p$x$data[[1]]$z)), 3L)                             # stops greyed in their own layer
    expect_equal(p$x$data[[2]]$zmin, -p$x$data[[2]]$zmax)                      # symmetric diverging scale
    expect_match(p$x$data[[2]]$text[12, 1], "AUG")
    expect_true(all(vapply(p$x$data, function(t) t$type, "") == "heatmap"))
    if (phone) expect_true(isTRUE(p$x$layout$xaxis$fixedrange) && isFALSE(p$x$layout$dragmode))
    s <- plotly::plotly_build(codon_atlas_synonymous_plot(list(ctrl = sums$A, drug = sums$P), "A", a$code, phone))
    expect_equal(length(s$x$data), 6L)
    expect_false(any(vapply(s$x$data, function(t) t$type, "") == "scattergl"))
    l <- plotly::plotly_build(codon_atlas_library_plot(codon_atlas_library(a, a$libs$Run[1]), a$libs$Run[1], "A", a$code, phone))
    expect_equal(length(l$x$data), 4L)
    hm <- plotly::plotly_build(codon_atlas_heatmap_plot(codon_atlas_heatmap_matrix(a, codon_atlas_selection(a, ca_subset(toy))), phone))
    expect_equal(dim(hm$x$data[[1]]$z), c(36L, 61L))
    tab <- data.table::data.table(Run = toy$design$Run, group = toy$design$group, study = toy$design$study)
    res <- codon_atlas_compare(a, tab, "ctrl", "drug")
    cp <- plotly::plotly_build(codon_atlas_compare_plot(res, "A", "ctrl", "drug", phone))
    pts <- cp$x$data[[length(cp$x$data)]]
    expect_equal(length(pts$marker$color), 61L)
    expect_equal(sum(pts$marker$color != "#8a8983"), sum(res[site == "A", flag]))
    g <- plotly::plotly_build(codon_atlas_grid_plot(split(res, res$site), a$code, phone, column = "difference"))
    expect_equal(g$x$data[[6]]$z[14, 3], res[site == "A" & codon == "GAC", difference])
  }
  pos <- matrix(stats::rnorm(61 * 16), 61, 16, dimnames = list(a$code[stop == FALSE, codon], -10:5))
  pp <- plotly::plotly_build(codon_atlas_position_plot(pos, a$code))
  expect_equal(pp$x$data[[1]]$type, "bar"); expect_equal(dim(pp$x$data[[2]]$z), c(61L, 16L))
  expect_equal(codon_atlas_limit(c(-0.01, 0.02)), 0.1)
  expect_equal(codon_atlas_value_colors(c(-9, 0, 9, NA), 1), c("#0D366B", "#EFEEEB", "#7A2A0E", "#c9c8c3"))
  expect_equal(unname(codon_atlas_group_colors(letters[1:10])[9:10]), c("#8a8983", "#8a8983"))
})

test_that("module server: subset groups, exclusion counts, comparison, library request, download table", {
  toy <- ca_toy(); a <- toy$atlas
  a$libs[1, quality := "register"]
  dir <- withr::local_tempdir()
  codons <- a$code[stop == FALSE, codon]
  wide <- data.table::rbindlist(lapply(names(codon_atlas_sites()), function(s) {
    se <- a$se[[s]]; colnames(se) <- paste0("se_", codons)
    data.table::data.table(Run = rownames(a$beta[[s]]), offset = codon_atlas_sites()[[s]], a$beta[[s]], se)
  }))
  fst::write_fst(wide, file.path(dir, "codon_atlas_epa_homo_sapiens.fst"))
  fst::write_fst(a$libs, file.path(dir, "codon_atlas_libs_homo_sapiens.fst"))
  withr::local_options(RiboCrypt.codon_atlas = dir, RiboCrypt.dwell_store = NULL)
  testthat::local_mocked_bindings(rc_collection_dir = function(df) NULL)
  local_mocked_bindings(organism = function(object) "Homo sapiens", .package = "BiocGenerics")
  local_mocked_bindings(name = function(x) "all_samples-Homo_sapiens", .package = "ORFik")
  sub <- shiny::reactiveVal(NULL); req <- shiny::reactiveVal(NULL)
  shiny::testServer(codon_atlas_server, args = list(subset = sub, collection = shiny::reactive("collection"), request = req), {
    session$setInputs(site = "A", group = "__all__", elongation_only = TRUE, all_sites = TRUE, by_group = TRUE, view = "code")
    expect_equal(groups(), "All")
    expect_equal(sum(selection()$used), 35L)
    expect_equal(names(code_summaries()), c("E", "P", "A"))
    expect_equal(code_summaries()$A$n_libs[1], 35L)
    expect_match(as.character(output$status$html), "35")
    expect_match(as.character(output$status$html), "P-site register flag")
    expect_equal(output$title, "Codon atlas · Homo sapiens")
    expect_equal(nrow(shown_table()), 183L)
    sub(ca_subset(toy)); session$flushReact()
    expect_equal(groups(), c("ctrl", "drug"))
    expect_equal(names(syn_summaries()), c("ctrl", "drug"))
    session$setInputs(ref = "ctrl", cmp = "drug", view = "compare")
    expect_equal(attr(comparison(), "design"), "paired")
    expect_true(comparison()[codon == "GAC" & site == "A", flag])
    expect_match(as.character(output$design$html), "Paired by study")
    expect_true(all(c("reference", "design", "fdr") %in% names(shown_table())))
    session$setInputs(group = "drug", view = "heatmap")
    expect_equal(nrow(heat()$z), 18L)
    req(rc_view_request("codon_atlas", run = a$libs$Run[1])); session$flushReact()
    expect_equal(pending_run(), a$libs$Run[1])
    session$setInputs(run = a$libs$Run[1], view = "library")
    expect_equal(nrow(library_data()), 61L)
    expect_match(as.character(output$library_card$html), "Excluded: P-site register flag")
    expect_equal(session$returned$current_view()$run, a$libs$Run[1])
    expect_equal(session$returned$current_view()$level, "codon_atlas")
    # QA-19: the "# view" URL of the CSV names site and run (P and A exports differ) and replays them
    session$setInputs(site = "P")
    url <- app_share_link_url(session$returned$current_view(), collection = "all_samples-Homo_sapiens")
    expect_match(url, paste0("run=", a$libs$Run[1]), fixed = TRUE); expect_match(url, "site=P", fixed = TRUE)
    expect_equal(app_share_link_parse(url)$request$settings$site, "P")
    session$setInputs(view = "synonymous")
    expect_equal(session$returned$current_view()$tab, "synonymous")
    expect_null(session$returned$current_view()$run)
  })
})

test_that("navigation: level, old tab redirects, share link and UI", {
  expect_true("codon_atlas" %in% rc_view_levels())
  expect_equal(rc_level_tabs()[["codon_atlas"]], "codon_atlas")
  expect_equal(rc_legacy_tab("Codon dwell time"), "codon_atlas")
  r <- rc_view_request_from_url(list(level = "codon_atlas", run = "SRR1"))
  expect_equal(r$run, "SRR1"); expect_equal(rc_view_request_tab(r), "codon_atlas")
  expect_match(app_share_link_url(r), "level=codon_atlas&run=SRR1", fixed = TRUE)
  html <- as.character(codon_atlas_ui("codon_atlas"))
  expect_match(html, 'data-value="codon_atlas"', fixed = TRUE)
  expect_match(html, "Log2 relative dwell time per codon", fixed = TRUE)
  for (v in c("Genetic code", "Synonymous codons", "Compare groups", "Species", "Positions", "Library", "Heatmap")) expect_match(html, v, fixed = TRUE)
  expect_false(grepl("dwell_ui", as.character(global_ui("global")), fixed = TRUE))
  expect_match(as.character(global_ui("global")), "codon_atlas", fixed = TRUE)
})

test_that("QA 2026-12-14 01/02: Species comparator round-trips through the link and the CSV view URL; header = plotted cohorts", {
  toy <- ca_toy(); a <- toy$atlas
  dir <- withr::local_tempdir()
  codons <- a$code[stop == FALSE, codon]
  wide <- data.table::rbindlist(lapply(names(codon_atlas_sites()), function(s) {
    se <- a$se[[s]]; colnames(se) <- paste0("se_", codons)
    data.table::data.table(Run = rownames(a$beta[[s]]), offset = codon_atlas_sites()[[s]], a$beta[[s]], se)
  }))
  fst::write_fst(wide, file.path(dir, "codon_atlas_epa_homo_sapiens.fst"))
  fst::write_fst(a$libs, file.path(dir, "codon_atlas_libs_homo_sapiens.fst"))
  # stored cross-species consensus: per organism its own cohort (human 3,920 / 466, yeast 1,841 / 148, mouse 900 / 60)
  orgs <- data.table::data.table(organism = c("homo_sapiens", "saccharomyces_cerevisiae", "mus_musculus"),
                                 n_libs = c(3920L, 1841L, 900L), n_studies = c(466L, 148L, 60L))
  set.seed(2)
  cons <- data.table::rbindlist(lapply(seq_len(nrow(orgs)), function(i) data.table::CJ(codon = codons, offset = unname(codon_atlas_sites()))[,
    `:=`(organism = orgs$organism[i], window = "EPA", beta = stats::rnorm(.N, 0, 0.3), n_libs = orgs$n_libs[i], n_studies = orgs$n_studies[i])][,
    `:=`(q25 = beta - 0.1, q75 = beta + 0.1)]))
  fst::write_fst(cons, file.path(dir, "codon_atlas_consensus.fst"))
  withr::local_options(RiboCrypt.codon_atlas = dir, RiboCrypt.dwell_store = NULL)
  testthat::local_mocked_bindings(rc_collection_dir = function(df) NULL)
  local_mocked_bindings(organism = function(object) "Homo sapiens", .package = "BiocGenerics")
  local_mocked_bindings(name = function(x) "all_samples-Homo_sapiens", .package = "ORFik")
  updates <- character()
  local_mocked_bindings(updateSelectInput = function(session, inputId, label = NULL, choices = NULL, selected = NULL)
    if (identical(inputId, "other")) updates <<- c(updates, selected), .package = "shiny")
  # 1) a fresh session opened from the link: the request is there before the Species selector renders
  sub <- shiny::reactiveVal(NULL)
  req <- shiny::reactiveVal(rc_view_request("codon_atlas", tab = "species", settings = list(site = "P", other_species = "saccharomyces_cerevisiae")))
  shiny::testServer(codon_atlas_server, args = list(subset = sub, collection = shiny::reactive("collection"), request = req), {
    session$setInputs(site = "P", group = "__all__", elongation_only = FALSE, all_sites = TRUE, by_group = TRUE, view = "species")
    expect_equal(pending_other(), "saccharomyces_cerevisiae")
    # the selector is rendered with the link's comparator, or (rendered first, as here) moved to it once it reports
    html <- as.character(output$species_ui$html)
    if (!grepl('<option value="saccharomyces_cerevisiae" selected>', html, fixed = TRUE)) {
      session$setInputs(other = "mus_musculus")
      expect_equal(utils::tail(updates, 1), "saccharomyces_cerevisiae")
    }
    session$setInputs(other = "saccharomyces_cerevisiae")
    expect_null(pending_other())
  })
  # 2) the selector already shows the default (Mus musculus) when the request arrives: it is moved
  req <- shiny::reactiveVal(NULL)
  shiny::testServer(codon_atlas_server, args = list(subset = sub, collection = shiny::reactive("collection"), request = req), {
    session$setInputs(site = "A", group = "__all__", elongation_only = FALSE, all_sites = TRUE, by_group = TRUE, view = "species",
                      other = "mus_musculus")
    req(rc_view_request("codon_atlas", tab = "species", settings = list(site = "P", other_species = "saccharomyces_cerevisiae")))
    session$flushReact()
    expect_equal(utils::tail(updates, 1), "saccharomyces_cerevisiae")
    session$setInputs(site = "P", other = "saccharomyces_cerevisiae")
    expect_null(pending_other())
    # serializers: Copy link and the CSV "# view" link both come from current_view()
    url <- app_share_link_url(session$returned$current_view(), collection = "all_samples-Homo_sapiens")
    expect_match(url, "other_species=saccharomyces_cerevisiae", fixed = TRUE)
    expect_match(url, "site=P", fixed = TRUE); expect_match(url, "tab=species", fixed = TRUE)
    back <- app_share_link_parse(url)$request
    expect_equal(rc_view_request_setting(back, "other_species"), "saccharomyces_cerevisiae")
    # an organism without a consensus is dropped, the selector stays
    n_up <- length(updates)
    req(rc_view_request("codon_atlas", tab = "species", settings = list(other_species = "danio_rerio"))); session$flushReact()
    expect_null(pending_other()); expect_length(updates, n_up)
    # other tabs do not carry the comparator
    session$setInputs(view = "code")
    expect_null(rc_view_request_setting(session$returned$current_view(), "other_species"))
    session$setInputs(view = "species")
    # 02: the export header names the two plotted cohorts, per organism, as in the exported rows
    tab <- shown_table()
    expect_setequal(unique(tab$organism), c("homo_sapiens", "saccharomyces_cerevisiae"))
    ex <- codon_atlas_species_export_counts(cons(), c(org_key(), input$other), site())
    expect_equal(ex[["homo_sapiens_libraries_in_model"]], "3,920")
    expect_equal(ex[["homo_sapiens_studies_in_model"]], "466")
    expect_equal(ex[["saccharomyces_cerevisiae_libraries_in_model"]], "1,841")
    expect_equal(ex[["saccharomyces_cerevisiae_studies_in_model"]], "148")
    expect_equal(unique(tab[organism == "homo_sapiens", n_libs]), 3920L)
    expect_equal(unique(tab[organism == "saccharomyces_cerevisiae", n_studies]), 148L)
    expect_false("libraries_in_model" %in% names(ex))   # not the page selection's totals (35 toy libraries here)
    head <- rc_export_csv_header(rc_export_provenance(page = "Codon atlas", collection = "all_samples-Homo_sapiens",
                                                      sentence = codon_atlas_export_sentence("species", "P"), extra = ex),
                                 link = url)
    expect_true(any(grepl("^# homo_sapiens_libraries_in_model: 3,920$", head)))
    expect_true(any(grepl("^# saccharomyces_cerevisiae_studies_in_model: 148$", head)))
    expect_true(any(grepl("^# species_compared: homo_sapiens vs saccharomyces_cerevisiae$", head)))
    expect_true(any(grepl("other_species=saccharomyces_cerevisiae", head, fixed = TRUE)))
  })
})

test_that("QA 2026-12-14 02: species export counts without a consensus, or for an organism without rows", {
  ex <- codon_atlas_species_export_counts(NULL, c("homo_sapiens", "danio_rerio"), "A")
  expect_equal(ex[["homo_sapiens_libraries_in_model"]], "n/a")
  expect_equal(ex[["species_compared"]], "homo_sapiens vs danio_rerio")
  expect_equal(codon_atlas_share_settings("P", "danio_rerio"), list(site = "P", other_species = "danio_rerio"))
  expect_equal(codon_atlas_share_settings("P", ""), list(site = "P"))
})

# product directory with the toy atlas and a three-organism consensus (QA 2026-12-14 16 / 17)
ca_product_dir <- function(a, orgs) {
  dir <- withr::local_tempdir(.local_envir = parent.frame())
  codons <- a$code[stop == FALSE, codon]
  wide <- data.table::rbindlist(lapply(names(codon_atlas_sites()), function(s) {
    se <- a$se[[s]]; colnames(se) <- paste0("se_", codons)
    data.table::data.table(Run = rownames(a$beta[[s]]), offset = codon_atlas_sites()[[s]], a$beta[[s]], se)
  }))
  fst::write_fst(wide, file.path(dir, "codon_atlas_epa_homo_sapiens.fst"))
  fst::write_fst(a$libs, file.path(dir, "codon_atlas_libs_homo_sapiens.fst"))
  set.seed(2)
  cons <- data.table::rbindlist(lapply(seq_len(nrow(orgs)), function(i) data.table::CJ(codon = codons, offset = unname(codon_atlas_sites()))[,
    `:=`(organism = orgs$organism[i], window = "EPA", beta = stats::rnorm(.N, 0, 0.3), n_libs = orgs$n_libs[i], n_studies = orgs$n_studies[i])][,
    `:=`(q25 = beta - 0.1, q75 = beta + 0.1)]))
  fst::write_fst(cons, file.path(dir, "codon_atlas_consensus.fst"))
  dir
}

test_that("QA 2026-12-14 16: Species disables the controls it ignores, shows both cohorts beside Compare with; other tabs re-enable", {
  toy <- ca_toy(); a <- toy$atlas
  orgs <- data.table::data.table(organism = c("homo_sapiens", "saccharomyces_cerevisiae", "mus_musculus"),
                                 n_libs = c(3920L, 1841L, 900L), n_studies = c(466L, 148L, 60L))
  dir <- ca_product_dir(a, orgs)
  withr::local_options(RiboCrypt.codon_atlas = dir, RiboCrypt.dwell_store = NULL)
  testthat::local_mocked_bindings(rc_collection_dir = function(df) NULL)
  local_mocked_bindings(organism = function(object) "Homo sapiens", .package = "BiocGenerics")
  local_mocked_bindings(name = function(x) "all_samples-Homo_sapiens", .package = "ORFik")
  state <- list()
  local_mocked_bindings(toggleState = function(id = NULL, condition, ...) state[[id]] <<- isTRUE(condition), .package = "shinyjs")
  flat <- function(x) gsub("\\s*\n\\s*", "", paste(as.character(x), collapse = ""))
  expect_equal(codon_atlas_controls_scope("code"), list(disabled = character(), note = ""))
  expect_setequal(codon_atlas_controls_scope("species")$disabled, c("group", "elongation_only"))
  shiny::testServer(codon_atlas_server, args = list(subset = shiny::reactiveVal(NULL), collection = shiny::reactive("collection"),
                                                   request = shiny::reactiveVal(NULL)), {
    session$setInputs(site = "P", group = "__all__", elongation_only = TRUE, all_sites = TRUE, by_group = TRUE, view = "code")
    expect_true(state$group); expect_true(state$elongation_only)
    expect_false(grepl("only the ribosome site applies", flat(output$controls_scope$html), fixed = TRUE))
    session$setInputs(view = "species", other = "saccharomyces_cerevisiae")
    expect_false(state$group); expect_false(state$elongation_only)
    expect_match(as.character(output$controls_scope$html), "only the ribosome site applies", fixed = TRUE)
    # both plotted cohorts beside Compare with, the same numbers as the CSV header and the exported rows
    html <- flat(output$species_cohorts$html)
    expect_match(html, "Homo sapiens</i>:<b>3,920</b>libraries from<b>466</b>studies", fixed = TRUE)
    expect_match(html, "Saccharomyces cerevisiae</i>:<b>1,841</b>libraries from<b>148</b>studies", fixed = TRUE)
    ex <- codon_atlas_species_export_counts(cons(), c(org_key(), input$other), site())
    co <- codon_atlas_species_cohorts(cons(), c(org_key(), input$other), site())
    expect_equal(co$libraries, unname(ex[c("homo_sapiens_libraries_in_model", "saccharomyces_cerevisiae_libraries_in_model")]))
    tab <- shown_table()
    expect_equal(format(unique(tab[organism == "saccharomyces_cerevisiae", n_libs]), big.mark = ","), co$libraries[2])
    # the elongation toggle does not change the plotted cohorts
    session$setInputs(elongation_only = FALSE)
    expect_equal(flat(output$species_cohorts$html), html)
    session$setInputs(other = "mus_musculus")
    expect_match(flat(output$species_cohorts$html), "Mus musculus</i>:<b>900</b>libraries from<b>60</b>studies", fixed = TRUE)
    # back on another tab the controls apply again
    session$setInputs(view = "synonymous")
    expect_true(state$group); expect_true(state$elongation_only)
  })
})

test_that("QA 2026-12-14 17: denominator chain catalog -> with fit -> used, no fit apart from QC exclusions (6,753 -> 4,610 -> 3,920)", {
  flat <- function(x) gsub("\\s*\n\\s*", " ", paste(as.character(x), collapse = ""))
  # reported snapshot: 6,753 catalog libraries, 4,610 with a fit, 3,920 used from 466 studies
  q <- c(rep("ok", 3920 + 240), rep("register", 200), rep("low_depth", 150), rep("fit", 100))
  sel <- data.table::data.table(Run = sprintf("SRR%05d", seq_along(q)), group = factor("All"),
                                study = c(sprintf("PRJ%03d", rep_len(seq_len(466), 3920)), rep("PRJ999", 690)), quality = q,
                                elongation = c(rep(TRUE, 3920), rep(FALSE, 240), rep(TRUE, 450)))
  sel[, used := quality == "ok" & elongation]
  catalog <- c(sel$Run, sprintf("ERR%05d", seq_len(6753 - 4610)))
  n <- codon_atlas_denominator_chain(sel, catalog)
  expect_equal(unname(n[c("catalog", "fitted", "used", "studies")]), c(6753L, 4610L, 3920L, 466L))
  expect_equal(n[["no_fit"]], 2143L); expect_equal(n[["outside"]], 0L); expect_equal(n[["excluded_qc"]], 450L)
  expect_equal(n[["catalog"]] - n[["no_fit"]], n[["fitted"]])
  expect_equal(n[["fitted"]] - n[["excluded_qc"]] - n[["not_elongation"]], n[["used"]])
  # the badge shows the chain and keeps "no fit available" apart from the named QC exclusions
  html <- flat(codon_atlas_status_ui(n, "Homo sapiens"))
  expect_match(html, "<b>6,753</b> libraries in the collection", fixed = TRUE)
  expect_match(html, "<b>4,610</b> with a dwell fit", fixed = TRUE)
  expect_match(html, "<b>3,920</b> used, from 466 studies", fixed = TRUE)
  expect_match(html, "<b>2,143</b> no fit available (not fitted or unknown)", fixed = TRUE)
  expect_match(html, "excluded by QC:", fixed = TRUE)
  expect_match(html, "<b>200</b> P-site register flag", fixed = TRUE)
  expect_match(html, "<b>240</b> left out: not elongating ribosomes", fixed = TRUE)
  expect_false(grepl("no fit available[^<]*register", html))
  # the CSV header carries the same chain; its "libraries" line is the catalog
  ex <- codon_atlas_export_counts(n, TRUE)
  expect_equal(unname(ex[c("libraries_in_catalog", "libraries_without_fit", "libraries_with_fit", "libraries_in_model", "studies_in_model")]),
               c("6,753", "2,143", "4,610", "3,920", "466"))
  head <- rc_export_csv_header(rc_export_provenance(page = "Codon atlas", collection = "all_samples-Homo_sapiens", n_libraries = 6753L,
                                                    sentence = codon_atlas_export_sentence("code", "A"), extra = ex))
  expect_true("# libraries: 6753" %in% head)
  expect_true("# libraries_without_fit: 2,143" %in% head)
  # unknown catalog: no catalog step, no "no fit" count; a subset size alone gives the step
  n0 <- codon_atlas_denominator_chain(sel)
  expect_true(is.na(n0[["catalog"]])); expect_true(is.na(n0[["no_fit"]]))
  expect_false("libraries_in_catalog" %in% names(codon_atlas_export_counts(n0, TRUE)))
  expect_false(grepl("libraries in the", flat(codon_atlas_status_ui(n0, "Homo sapiens")), fixed = TRUE))
  expect_equal(codon_atlas_denominator_chain(sel, n_subset = 5000L)[["no_fit"]], 390L)
  # fits of libraries outside the catalog are reported, not counted as catalog libraries
  n2 <- codon_atlas_denominator_chain(sel, catalog[-(1:10)])
  expect_equal(n2[["outside"]], 10L)
  expect_match(flat(codon_atlas_status_ui(n2, "Homo sapiens")), "outside the collection", fixed = TRUE)
})

test_that("QA 2026-12-14 17: module status shows the chain of the collection and of a subset", {
  toy <- ca_toy(); a <- toy$atlas
  a$libs[1, quality := "register"]
  orgs <- data.table::data.table(organism = "homo_sapiens", n_libs = 35L, n_studies = 6L)
  dir <- ca_product_dir(a, orgs)
  withr::local_options(RiboCrypt.codon_atlas = dir, RiboCrypt.dwell_store = NULL)
  testthat::local_mocked_bindings(rc_collection_dir = function(df) NULL,
                                  qc_collection_runs = function(df) data.table::data.table(Run = c(a$libs$Run, "SRRX1", "SRRX2")))
  local_mocked_bindings(organism = function(object) "Homo sapiens", .package = "BiocGenerics")
  local_mocked_bindings(name = function(x) "all_samples-Homo_sapiens", .package = "ORFik")
  flat <- function(x) gsub("\\s*\n\\s*", " ", paste(as.character(x), collapse = ""))
  sub <- shiny::reactiveVal(NULL)
  shiny::testServer(codon_atlas_server, args = list(subset = sub, collection = shiny::reactive("collection"), request = shiny::reactiveVal(NULL)), {
    session$setInputs(site = "A", group = "__all__", elongation_only = TRUE, all_sites = TRUE, by_group = TRUE, view = "code")
    html <- flat(output$status$html)
    expect_match(html, "<b>38</b> libraries in the collection", fixed = TRUE)
    expect_match(html, "<b>36</b> with a dwell fit", fixed = TRUE)
    expect_match(html, "<b>35</b> used, from 6 studies", fixed = TRUE)
    expect_match(html, "<b>2</b> no fit available", fixed = TRUE)
    expect_match(html, "<b>1</b> P-site register flag", fixed = TRUE)
    s <- ca_subset(toy); s$groups$ctrl <- c(s$groups$ctrl, "SRRX1"); sub(s); session$flushReact()
    html <- flat(output$status$html)
    expect_match(html, "<b>37</b> libraries in the subset", fixed = TRUE)
    expect_match(html, "<b>1</b> no fit available", fixed = TRUE)
  })
})
