# Stop codons and readthrough (phase 3 F3.2): estimators on a constructed product with known answers, module.

test_that("the 12 contexts, the class sets and the estimator text", {
  cls <- stop_atlas_classes()
  expect_equal(nrow(cls), 12L); expect_equal(cls$class[c(1, 12)], c("TAA_A", "TGA_T")); expect_equal(cls$label[10], "UGA C")
  sets <- stop_atlas_sets()
  expect_equal(length(sets), 20L); expect_equal(sets$TGA, paste0("TGA_", c("A", "C", "G", "T"))); expect_equal(length(sets$all), 12L)
  expect_equal(sets$N_C, c("TAA_C", "TAG_C", "TGA_C"))
  expect_match(stop_atlas_estimator_text(), "last sense codon"); expect_match(stop_atlas_estimator_text(), "in-frame excess", ignore.case = TRUE)
  expect_equal(site_atlas_position_columns(c(-3L, 0L, 5L)), c("pm3", "p0", "p5"))
})

test_that("product reader: needs the manifest at the right version; staging root layout", {
  root <- withr::local_tempdir()
  dir <- file.path(root, "all_samples-Homo_sapiens", "app_products")
  sa_toy_stop(dir)
  withr::local_options(RiboCrypt.site_atlas = root, RiboCrypt.product_root = NULL)
  a <- stop_atlas_read(NULL, "Homo sapiens", "all_samples-Homo_sapiens")
  expect_equal(a$source, "product"); expect_equal(length(a$runs), 12L); expect_equal(dim(a$prof), c(12L, 12L, 120L))
  expect_equal(unname(a$n_g[1, 1]), 100); expect_equal(unname(a$raw$flank[1, 1]), 40000)
  expect_null(stop_atlas_read(NULL, "Mus musculus", "all_samples-Homo_sapiens"))
  old <- file.path(root, "old", "app_products"); sa_toy_stop(old, version = site_atlas_version() - 1L)
  expect_null(stop_atlas_read(NULL, "Homo sapiens", "old"))
  file.remove(file.path(dir, ".stop_atlas.manifest.rds"))
  expect_null(site_atlas_dir("stop_atlas", "Homo sapiens", NULL, "all_samples-Homo_sapiens"))
})

test_that("pause and leakage reproduce the constructed values", {
  dir <- withr::local_tempdir(); design <- sa_toy_stop(dir)
  withr::local_options(RiboCrypt.site_atlas = dir, RiboCrypt.product_root = NULL)
  a <- stop_atlas_read(NULL, "Homo sapiens", "x")
  v <- stop_atlas_values(a)
  ctrl <- design[group == "ctrl"]$Run[1]; drug <- design[group == "drug"]$Run[1]
  expect_equal(unname(v$pause[ctrl, c("TAA_A", "TAG_C", "TGA_C", "TAA", "TGA")]), c(2, 2.25, 2.5, 2, 2.5), tolerance = 1e-3)
  expect_equal(unname(v$pause[drug, "TGA"] - v$pause[ctrl, "TGA"]), 0.3, tolerance = 1e-3)
  # relative pause removes the library-wide shift of the "drug" group
  expect_equal(unname(v$pause_rel[drug, "TGA_C"]), unname(v$pause_rel[ctrl, "TGA_C"]), tolerance = 1e-3)
  expect_equal(unname(v$pause_rel[ctrl, "all"]), 0)
  expect_equal(unname(v$leak[ctrl, c("TAA_A", "TGA_C", "TAA")]), c(1, 3, 1))
  expect_equal(unname(v$leak[ctrl, "TGA"]), 1.5)            # three contexts at 1 %, one at 3 %, equal gene numbers
  expect_equal(unname(v$trailer[ctrl, "TAA_A"]), 100 * 27.2 / 800)
  expect_equal(unname(v$depth[ctrl]), 12 * 40000)
  # depth rules: too few genes -> no pause; too little expected in-frame excess -> no leakage
  expect_true(all(is.na(stop_atlas_values(a, min_genes = 101)$pause[, "TAA_A"])))
  expect_false(is.na(stop_atlas_values(a, min_genes = 101)$pause[1, "TAA"]))
  expect_true(all(is.na(stop_atlas_values(a, min_expected = 1e5)$leak)))
})

test_that("study is the unit: summaries, paired contrast, profile", {
  dir <- withr::local_tempdir(); design <- sa_toy_stop(dir)
  withr::local_options(RiboCrypt.site_atlas = dir, RiboCrypt.product_root = NULL)
  a <- stop_atlas_read(NULL, "Homo sapiens", "x"); v <- stop_atlas_values(a)
  s <- stop_atlas_summary(v, "pause", design[, .(Run, study)])
  expect_equal(s[class == "TGA"]$n_studies, 3L); expect_equal(s[class == "TGA"]$n_libs, 12L)
  expect_equal(s[class == "TGA"]$value, 2.65, tolerance = 1e-3)   # study median of 2.5, 2.5, 2.8, 2.8
  d <- site_atlas_contrast(attr(s, "study"), "TGA", "TAA")
  expect_equal(d$n, 3L); expect_equal(d$n_higher, 3L); expect_equal(d$median, 0.5, tolerance = 1e-3)
  expect_equal(site_atlas_contrast(attr(s, "study"), "TGA", "nope")$n, 0L)
  l <- stop_atlas_summary(v, "leak", design[, .(Run, study)], stop_atlas_classes()$class)
  expect_equal(l$class[which.max(l$value)], "TGA_C"); expect_equal(nrow(l), 12L)
  expect_equal(stop_atlas_summary(v, "leak", design[0, .(Run, study)])$n_libs[1], 0L)
  p <- stop_atlas_profile(a, design[, .(Run, study)], list(UGA = stop_atlas_sets()$TGA, UAA = stop_atlas_sets()$TAA))
  expect_equal(p[set == "UAA" & position == -30]$value, 1)             # CDS level
  expect_equal(p[set == "UAA" & position == -3]$value, 3 * mean(2^c(2, 2.3)), tolerance = 1e-6)
  expect_equal(p[set == "UGA" & position == 10]$value, 0.015)
  # a summary ignores non-finite values and reports how many studies carry a value
  m <- matrix(c(1, 2, NA, 4, -Inf, 6), ncol = 1, dimnames = list(NULL, "x"))
  x <- site_atlas_summary(m, c("a", "a", "b", "b", "c", "c"))
  expect_equal(x$value, 4); expect_equal(x$n_studies, 3L); expect_equal(x$n_libs, 4L)
})

test_that("selection: quality filter, atlas depth and protocol exclusions are counted", {
  design <- sa_toy_design(); design[, inhibitor := c("harr", "puro", rep("chx", 10))]
  meta <- data.table::data.table(Run = design$Run, INHIBITOR = design$inhibitor, FRACTION = c(rep("", 11), "mito"))
  q <- rc_quality_preset(NULL, sa_toy_qc(design, register_bad = design$Run[3]))
  depth <- stats::setNames(c(rep(1e5, 3), 100, rep(1e5, 8)), design$Run)
  sel <- site_atlas_selection(design$Run, depth, q, meta, "elongation")
  expect_equal(sel$why, c("protocol", "protocol", "register", "low_depth", rep("ok", 7), "protocol"))
  n <- site_atlas_selection_counts(sel, 14L)
  expect_equal(unname(n[c("kept", "register", "low_depth", "protocol", "missing")]), c(7L, 1L, 1L, 3L, 2L))
  expect_equal(sum(site_atlas_selection(design$Run, depth, q, meta, "initiation")$used), 1L)
  expect_equal(sum(site_atlas_selection(design$Run, depth, q, meta, "all")$used), 10L)
})

test_that("gene table: tested and supporting studies, candidates", {
  dir <- withr::local_tempdir(); sa_toy_stop(dir)
  withr::local_options(RiboCrypt.site_atlas = dir, RiboCrypt.product_root = NULL)
  a <- stop_atlas_read(NULL, "Homo sapiens", "x")
  expect_equal(unname(stop_atlas_study_excess(a)), rep(0.4, 4))
  g <- stop_atlas_gene_table(a)
  expect_equal(g$gene, c("RT1", "HALF", "FLAT"))           # LOW: expected in-frame excess 20 < 30, not tested
  expect_equal(g$studies_tested, c(4L, 4L, 4L)); expect_equal(g$studies_supporting, c(4L, 2L, 0L))
  expect_equal(g$candidate, c(TRUE, FALSE, FALSE))
  expect_equal(g[gene == "RT1"]$leak_median, 100 * 35 / 300); expect_equal(g[gene == "RT1"]$inframe_share, 0.8)
  expect_equal(g[gene == "FLAT"]$leak_median, 0)
  expect_equal(stop_atlas_gene_table(a, min_studies = 2L)$candidate, c(TRUE, TRUE, FALSE))
  expect_null(stop_atlas_gene_table(list(source = "metaprofile")))
})

test_that("fallback: stored stop-codon metaprofile gives one pooled class with the same formulas", {
  dir <- withr::local_tempdir(); mdir <- file.path(dir, "meta_collection_tables"); dir.create(mdir)
  pos <- metalocus_positions(600L, "TTS")
  col <- function(peak) { x <- ifelse(pos < 0, ifelse(pos %% 3 == 0, 6, 2), 0.1); x[pos %in% c(-3, -2, -1)] <- c(peak, 0, 0); x }
  fst::write_fst(data.frame(A = col(80), B = col(160)), file.path(mdir, "meta_collection_table_TTS.fst"))
  a <- stop_atlas_from_metaprofile(dir, "Homo sapiens")
  expect_equal(a$source, "metaprofile"); expect_equal(a$classes$class, "all")
  v <- stop_atlas_values(a, min_genes = 1, min_expected = 1)
  # flank: 120 nt, 400 P-sites -> 10 per codon; pseudo-count of half a P-site
  expect_equal(unname(v$pause[, "all"]), log2(c(80.5, 160.5) / 10.5))
  expect_equal(colnames(v$pause), "all")
  expect_identical(stop_atlas_load(dir, "Homo sapiens", "none")$source, "metaprofile")
  expect_null(stop_atlas_load(withr::local_tempdir(), "Homo sapiens", "none"))
})

test_that("plots build: grid, dot plot, profile, species", {
  dir <- withr::local_tempdir(); design <- sa_toy_stop(dir)
  withr::local_options(RiboCrypt.site_atlas = dir, RiboCrypt.product_root = NULL)
  a <- stop_atlas_read(NULL, "Homo sapiens", "x"); v <- stop_atlas_values(a); cls <- a$classes
  s <- stop_atlas_summary(v, "pause_rel", design[, .(Run, study)], cls$class)
  lay <- data.table::data.table(class = cls$class, row = factor(cls$stop_label, unique(cls$stop_label)), col = factor(cls$n4_label, unique(cls$n4_label)), label = cls$label)
  p <- plotly::plotly_build(site_atlas_grid_plot(s, lay, diverging = TRUE))
  expect_equal(dim(p$x$data[[1]]$z), c(3L, 4L)); expect_equal(length(p$x$layout$annotations), 12L)
  expect_equal(rownames(p$x$data[[1]]$z) %||% p$x$data[[1]]$y, c("UAA", "UAG", "UGA"))
  by_group <- lapply(split(design, design$group), function(d) stop_atlas_summary(v, "pause", d[, .(Run, study)], cls$class))
  for (phone in c(FALSE, TRUE)) {
    p <- plotly::plotly_build(site_atlas_dot_plot(by_group, data.table::data.table(class = cls$class, label = cls$label, block = cls$stop), is_phone = phone))
    expect_equal(sum(vapply(p$x$data, function(t) identical(t$mode, "markers"), logical(1))), 2L)
  }
  prof <- stop_atlas_profile(a, design[, .(Run, study)], split(cls$class, cls$stop_label))
  expect_equal(length(plotly::plotly_build(stop_atlas_profile_plot(prof))$x$data), 3L)
  cons <- data.table::rbindlist(lapply(c("homo_sapiens", "mus_musculus"), function(o) data.table::data.table(organism = o, s)))
  p <- plotly::plotly_build(site_atlas_species_plot(cons, lay[, .(class, label)], "homo_sapiens", order_by = "TGA_C"))
  expect_equal(dim(p$x$data[[1]]$z), c(2L, 12L))
  expect_equal(site_atlas_cell_ink(c(0, 0.9, NA), -1, 1, TRUE), c("#1f1f1d", "#ffffff", "#1f1f1d"))
})

test_that("consensus builder writes study medians per organism for both atlases", {
  root <- withr::local_tempdir()
  design <- sa_toy_design(); design[, inhibitor := rep(c("chx", "harr"), 6)]
  sa_toy_stop(file.path(root, "all_samples-Homo_sapiens", "app_products"), design = design)
  sa_toy_tis(file.path(root, "all_samples-Homo_sapiens", "app_products"), design = design)
  meta <- data.table::data.table(Run = design$Run, INHIBITOR = design$inhibitor, FRACTION = "", BioProject = design$study)
  withr::local_options(RiboCrypt.site_atlas = root, RiboCrypt.product_root = NULL)
  tab <- site_atlas_consensus_build(root, meta)
  expect_true(file.exists(file.path(root, "site_atlas_consensus.fst")))
  expect_setequal(unique(tab$measure), c("pause_rel", "pause", "leak", "trailer", "peak_elongation", "peak_initiation"))
  s <- site_atlas_consensus("stop")
  expect_equal(s[measure == "leak" & class == "TGA_C"]$value, 3); expect_equal(s[measure == "leak" & class == "TGA_C"]$n_studies, 3L)
  expect_equal(unique(s$organism), "homo_sapiens")
  t <- site_atlas_consensus("tis")
  expect_equal(t[measure == "peak_elongation" & class == "leader_CTG"]$value, 1, tolerance = 0.01)
  expect_equal(t[measure == "peak_initiation" & class == "leader_CTG"]$value, 3, tolerance = 0.01)
  expect_equal(t[measure == "peak_initiation" & class == "leader_CTG"]$n_libs, 6L)
})

test_that("module server: chips, headline, views, groups, gene jump", {
  root <- withr::local_tempdir()
  design <- sa_toy_design(); design[, inhibitor := c("harr", "harr", rep("chx", 10))]
  sa_toy_stop(file.path(root, "all_samples-Homo_sapiens", "app_products"), design = design)
  withr::local_options(RiboCrypt.site_atlas = root, RiboCrypt.product_root = NULL)
  meta <- data.table::data.table(Run = design$Run, INHIBITOR = design$inhibitor, FRACTION = "")
  testthat::local_mocked_bindings(rc_collection_dir = function(df) NULL,
                                  rc_quality_table = function(collection) sa_toy_qc(design, register_bad = design$Run[3]))
  local_mocked_bindings(organism = function(object) "Homo sapiens", .package = "BiocGenerics")
  local_mocked_bindings(name = function(x) "all_samples-Homo_sapiens", .package = "ORFik")
  sub <- shiny::reactiveVal(NULL)
  shiny::testServer(stop_atlas_server, args = list(subset = sub, collection = shiny::reactive("collection"), metadata = meta), {
    session$setInputs(group = "__all__", pause_scale = "pause_rel", quality = "standard", elongation_only = TRUE, measure = "pause",
                      by_group = TRUE, view = "contexts")
    expect_equal(output$title, "Stop codons and readthrough · Homo sapiens")
    expect_equal(sum(selection()$used), 9L)
    html <- as.character(output$status$html)
    expect_match(html, "<b>9</b>\\s+libraries from 3 studies used"); expect_match(html, "P-site register flag")
    expect_match(html, "not elongating ribosomes")
    head <- as.character(output$headline$html)
    expect_match(head, "UGA pauses more in 3 of 3 studies"); expect_match(head, "UGA C"); expect_match(head, "in-frame leakage 3.00 %")
    expect_equal(nrow(shown_table()), 36L)
    session$setInputs(view = "ranked")
    expect_equal(names(ranked_summaries()), "All selected libraries")
    session$setInputs(elongation_only = FALSE)
    expect_equal(sum(selection()$used), 11L)
    expect_match(as.character(output$status$html), "Inhibitor mix")
    sub(rc_subset(split(design$Run, design$group), "Homo sapiens")); session$flushReact()
    expect_equal(groups(), c("ctrl", "drug"))
    expect_equal(names(ranked_summaries()), c("ctrl", "drug"))
    expect_equal(ranked_summaries()$drug[class == "TGA_C"]$value - ranked_summaries()$ctrl[class == "TGA_C"]$value, 0, tolerance = 1e-3)
    session$setInputs(pause_scale = "pause")
    expect_equal(ranked_summaries()$drug[class == "TGA_C"]$value - ranked_summaries()$ctrl[class == "TGA_C"]$value, 0.3, tolerance = 1e-3)
    session$setInputs(view = "genes", candidates_only = TRUE)
    expect_equal(gene_shown()$gene, "RT1")
    expect_match(as.character(output$genes_ui$html), "1 genes are readthrough candidates out of 3")
    session$setInputs(gene_table_rows_selected = 1L, open_gene = 1L)
    r <- view_request()
    expect_s3_class(r, "rc_view_request"); expect_equal(r$level, "single_locus"); expect_equal(r$locus$id, "ENST1")
    expect_equal(current_view <- session$returned$current_view()$level, "stop_atlas")
    # scope + exclusions (QA 2026-12-20)
    expect_match(as.character(output$scope$html), "Genes: whole human collection \\(selection not applied\\)")
    expect_match(as.character(output$genes_ui$html), "selection not applied")
    session$setInputs(view = "ranked")
    expect_match(as.character(output$scope$html), "Ranked: \\d+/12 selected libraries usable")
    ex <- exclusions()
    expect_equal(nrow(ex), 12L - attr(ex, "n_eligible")); expect_equal(attr(ex, "n_selected"), 12L)
    expect_match(as.character(output$exclusions_ui$html), "12 selected")
    # QA-13: the Absolute pause scale (set above) is in the share link
    expect_match(app_share_link_url(session$returned$current_view()), "scale=absolute", fixed = TRUE)
  })
})

test_that("the pages are levels with tabs of their own", {
  expect_true(all(c("stop_atlas", "tis_atlas") %in% rc_view_levels()))
  expect_equal(rc_view_request_tab(rc_view_request("stop_atlas")), "stop_atlas")
  expect_equal(rc_view_request_tab(rc_view_request("tis_atlas")), "tis_atlas")
  expect_match(as.character(stop_atlas_ui("stop_atlas")), "sa-estimator")
  expect_equal(stop_atlas_ui("stop_atlas")$attribs$`data-value`, "stop_atlas")
})

test_that("scope: selection tabs state usable/selected, Species and Genes state collection-wide (QA 2026-12-20)", {
  s <- stop_atlas_view_scope("contexts", 16L, 0L, "Homo sapiens")
  expect_equal(s$kind, "selection"); expect_equal(s$badge, "Contexts: 0/16 selected libraries usable")
  expect_match(s$export, "0 of 16 selected libraries usable")
  g <- stop_atlas_view_scope("genes", 16L, 0L, "Homo sapiens")
  expect_equal(g$kind, "collection"); expect_equal(g$badge, "Genes: whole human collection (selection not applied)")
  expect_equal(g$export, "collection-wide, selection not applied"); expect_equal(g$tag, "collection-wide")
  expect_false(grepl("selected libraries", g$badge))
  expect_equal(stop_atlas_view_scope("genes", 3L, 3L, "Danio rerio")$badge, "Genes: whole Danio rerio collection (selection not applied)")
  expect_equal(stop_atlas_view_scope("species")$kind, "collection")
  expect_equal(stop_atlas_view_scope("ranked", 5L, 4L)$badge, "Ranked: 4/5 selected libraries usable")
})

test_that("QC exclusions reconcile: 16 selected, 16 register-flag exclusions, 0 eligible", {
  runs <- sprintf("SRR%d", 1:16)
  sel <- data.table::data.table(Run = runs, group = rep(c("HSP70", "HSP70_PELO", "PELO", "Unspecified"), each = 4L), study = "PRJNA727298",
                                inhibitor = "chx", why = "register", used = FALSE)
  x <- stop_atlas_exclusions(sel, runs)
  expect_equal(nrow(x), 16L); expect_true(all(x$reason == "register")); expect_true(all(x$reason_text == "P-site register flag"))
  expect_equal(attr(x, "n_selected"), 16L); expect_equal(attr(x, "n_eligible"), 0L)
  expect_equal(stop_atlas_exclusion_summary(x), "16 selected, 16 excluded (P-site register flag 16), 0 eligible")
  # mixed: used, protocol, and a selected library absent from the atlas
  sel2 <- data.table::data.table(Run = c("a", "b", "c"), group = "g", study = c("s1", "s1", "s2"), inhibitor = "chx",
                                 why = c("ok", "protocol", "low_depth"), used = c(TRUE, FALSE, FALSE))
  y <- stop_atlas_exclusions(sel2, c("a", "b", "c", "d"))
  expect_equal(sort(y$Run), c("b", "c", "d")); expect_equal(y[Run == "d"]$reason, "missing")
  expect_equal(attr(y, "n_selected"), 4L); expect_equal(attr(y, "n_eligible"), 1L)
  expect_equal(nrow(stop_atlas_exclusions(sel2[used == TRUE])), 0L)
  expect_match(stop_atlas_exclusion_summary(stop_atlas_exclusions(sel2[used == TRUE])), "0 excluded \\(none\\), 1 eligible")
})

test_that("CSV provenance of a collection-wide tab does not list the selection", {
  design <- sa_toy_design()
  sub <- rc_subset(split(design$Run, design$group), "Homo sapiens")
  coll <- stop_atlas_csv_provenance("genes", "pause_rel", "pause_rel", NULL, NULL, NULL, NULL)
  expect_match(coll$normalisation, "collection-wide")
  expect_null(coll$n_libraries); expect_null(coll$groups)
  f <- withr::local_tempfile(fileext = ".csv")
  rc_export_write_csv(data.table::data.table(gene = "A"), f, coll, extra = c(scope = stop_atlas_view_scope("genes")$export))
  expect_true(any(grepl("^# scope: collection-wide, selection not applied", readLines(f))))
})
