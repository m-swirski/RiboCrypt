# Differential "Across studies": stored contrast blocks of several studies and collections (no model fit)

meta_fixture <- function(root = withr::local_tempdir(.local_envir = parent.frame())) {
  genes <- c("RPS3", "RPL5", "EEF2", "ACTB", "GAPDH", "ATF4", "MYC", "TP53")
  block <- function(cid, lfc, se = 0.2, sym = genes) data.table::data.table(
    contrast_id = cid, measure = "ribo", id = paste0("tx", seq_along(sym)), gene = sym, mean = 100, lfc = lfc, se = se,
    shrunk = lfc, stat = lfc / se, pvalue = 0.01, padj = 0.05, class = NA_character_)
  write <- function(org, study, blocks, labels) {
    dir <- file.path(root, paste0("all_samples-", org), "app_products")
    dir.create(file.path(dir, "differential"), recursive = TRUE, showWarnings = FALSE)
    res <- data.table::rbindlist(blocks)
    fst::write_fst(res, file.path(dir, "differential", paste0(study, ".results.fst")))
    res[, row := .I]
    idx <- res[, list(row_from = min(row), row_to = max(row), n_genes = .N), by = list(contrast_id, measure)]
    cbind(data.table::data.table(study = study, kind = "modality", factor = "CONDITION", stratum = "", n_cmp = 2L, n_ref = 3L, tested = TRUE), idx, labels)
  }
  top <- c(-2, -1.8, -1.6, 0, 0.1, 0.4, -0.1, 0.2)
  hs <- rbind(
    write("Homo_sapiens", "PRJNA1-homo_sapiens", list(block("CONDITION:torin_vs_control", top), block("CONDITION:control_vs_rapa", -top / 4, se = NA_real_)),
          data.table::data.table(cmp = c("torin", "control"), ref = c("control", "rapa"), label = c("torin vs control (condition)", "control vs rapa (condition)"))),
    write("Homo_sapiens", "PRJNA2-homo_sapiens", list(block("CONDITION:starved_vs_control", rev(top)), block("CONDITION:torin_vs_control", top - 0.2, se = 0.1)),
          data.table::data.table(cmp = c("starved", "torin"), ref = "control", label = c("starved vs control (condition)", "torin vs control (condition)"))))
  mm <- write("Mus_musculus", "GSE9-mus_musculus", list(block("CONDITION:torin_vs_control", top + 0.3, sym = c("Rps3", "Rpl5", "Eef2", "Actb", "Gapdh", "Atf4", "Myc", "Trp53"))),
              data.table::data.table(cmp = "torin", ref = "control", label = "torin vs control (condition)"))
  fst::write_fst(hs, file.path(root, "all_samples-Homo_sapiens", "app_products", "differential_catalog.fst"))
  fst::write_fst(mm, file.path(root, "all_samples-Mus_musculus", "app_products", "differential_catalog.fst"))
  dir.create(file.path(root, "all_samples-Danio_rerio", "app_products"), recursive = TRUE)  # no catalog: not offered
  list(root = root, hs = file.path(root, "all_samples-Homo_sapiens"), top = top)
}
top_set <- function() names(differential_gene_sets())[1]

test_that("collections with a stored catalog are found, the shown one first", {
  withr::local_options(list(RiboCrypt.product_root = NULL))
  fx <- meta_fixture()
  dirs <- differential_meta_collections(file.path(fx$root, "all_samples-Mus_musculus"))
  expect_identical(names(dirs), c("Mus musculus", "Homo sapiens"))
  expect_identical(names(differential_meta_collections(fx$hs, others = FALSE)), "Homo sapiens")
  expect_length(differential_meta_collections(NULL), 0L)
})

test_that("catalog, search and labels", {
  withr::local_options(list(RiboCrypt.product_root = NULL))
  fx <- meta_fixture()
  cat <- differential_meta_catalog(differential_meta_collections(fx$hs))
  expect_identical(nrow(cat), 5L)
  expect_false(anyDuplicated(cat$uid) > 0L)
  expect_identical(nrow(differential_meta_catalog(differential_meta_collections(fx$hs), "te")), 0L)
  hit <- differential_meta_search(cat, "Torin control")
  expect_identical(nrow(hit), 3L)
  expect_setequal(hit$species, c("Homo sapiens", "Mus musculus"))
  expect_identical(nrow(differential_meta_search(cat, "torin prjna2")), 1L)
  expect_identical(nrow(differential_meta_search(cat, "  ")), 0L)
  expect_identical(nrow(differential_meta_search(cat, "nothing_like_this")), 0L)
  rapa <- differential_meta_search(cat, "rapa")
  expect_identical(differential_meta_labels(rapa), "PRJNA1 · control vs rapa")
  expect_identical(differential_meta_labels(cbind(rapa, flip = TRUE)), "PRJNA1 · rapa vs control")
  expect_identical(differential_meta_labels(cat[0]), character())
})

test_that("blocks are read per contrast, flipped on request, and summarised per contrast", {
  withr::local_options(list(RiboCrypt.product_root = NULL))
  fx <- meta_fixture()
  cat <- differential_meta_catalog(differential_meta_collections(fx$hs))
  pick <- rbind(differential_meta_search(cat, "torin"), differential_meta_search(cat, "rapa"))
  pick[, flip := cmp == "control"]
  long <- differential_meta_read(pick)
  expect_identical(nrow(long), 32L)
  expect_length(attr(long, "missing"), 0L)
  expect_true(all(long$gene == toupper(long$gene)))            # mouse symbols match the human ones
  expect_true("TRP53" %in% long$gene)
  rapa <- long[grepl("control_vs_rapa", uid)]
  expect_equal(rapa$lfc[match("RPS3", rapa$gene)], -0.5)       # stored control vs rapa = +0.5, reversed
  set <- differential_meta_in_set(long$gene, top_set())
  expect_identical(sort(unique(long$gene[set])), c("EEF2", "RPL5", "RPS3"))
  expect_identical(differential_meta_in_set(c("ATF4", "MYC"), "custom", "atf4, tp53"), c(TRUE, FALSE))
  expect_identical(differential_meta_in_set(c("ATF4", "MYC"), ""), c(FALSE, FALSE))
  f <- differential_meta_forest(long, set)
  expect_identical(nrow(f), 4L)
  one <- f[grepl("PRJNA1-homo_sapiens | CONDITION:torin", uid, fixed = TRUE)]
  expect_equal(one$set_median, -1.8); expect_equal(one$set_q25, -1.9); expect_equal(one$n_set, 3L)
  expect_equal(one$other_median, 0.1); expect_equal(one$n_other, 5L); expect_equal(one$share_below, 1)
  tab <- differential_meta_forest_table(pick, f)
  expect_identical(tab$species, rep(c("Homo sapiens", "Mus musculus"), c(3L, 1L)))
  expect_false(is.unsorted(tab$set_median[1:3]))
  fl <- tab[flipped == TRUE]
  expect_identical(c(fl$n_cmp, fl$n_ref), c(3L, 2L))            # arm sizes swap with the direction
  expect_identical(fl$contrast, "rapa vs control")
  # a catalog that does not match the results file is reported, not read
  bad <- data.table::copy(pick[1])[, contrast_id := "CONDITION:other"]
  expect_identical(attr(differential_meta_read(bad), "missing"), bad$uid)
  expect_identical(nrow(differential_meta_read(pick[0])), 0L)
})

test_that("per-gene mean: inverse-variance weights, one vote per study, sign share", {
  long <- data.table::data.table(
    uid = c("a", "b", "c", "a", "b", "c", "a"), species = "Homo sapiens", study = c("s1", "s1", "s2", "s1", "s1", "s2", "s1"),
    gene = c("G1", "G1", "G1", "G2", "G2", "G2", "G3"), id = "tx", mean = 10,
    lfc = c(-1, -3, -2, 1, 1, -1, 0.5), se = c(1, 1, 0.5, 1, NA, 1, NA), padj = NA_real_)
  g <- differential_meta_genes(long)
  g1 <- g[gene == "G1"]
  # study s1: mean of -1 and -3 (equal weights) = -2 with weight 1; s2: -2 with weight 4
  expect_equal(g1$mean_lfc, -2); expect_equal(g1$se, sqrt(1 / 5)); expect_identical(g1$n_studies, 2L)
  expect_identical(g1$n_contrasts, 3L); expect_equal(g1$sign_share, 1); expect_equal(g1$z, -2 / sqrt(1 / 5))
  g2 <- g[gene == "G2"]                                          # the contrast without se takes the median weight
  expect_equal(g2$mean_lfc, 0); expect_true(is.na(g2$se)); expect_equal(c(g2$min_lfc, g2$max_lfc), c(-1, 1))
  g3 <- g[gene == "G3"]
  expect_equal(g3$mean_lfc, 0.5); expect_identical(g3$n_studies, 1L)
  expect_setequal(differential_meta_genes(long, min_studies = 2L)$gene, c("G1", "G2"))
  expect_identical(nrow(differential_meta_genes(long[0])), 0L)
})

test_that("plots are built from the tables", {
  withr::local_options(list(RiboCrypt.product_root = NULL))
  fx <- meta_fixture()
  cat <- differential_meta_catalog(differential_meta_collections(fx$hs))
  pick <- differential_meta_search(cat, "torin")
  long <- differential_meta_read(pick)
  tab <- differential_meta_forest_table(pick, differential_meta_forest(long, differential_meta_in_set(long$gene, top_set())))
  p <- plotly::plotly_build(differential_meta_plot_forest(tab, "5'TOP"))
  expect_length(p$x$data, 2L)
  expect_identical(p$x$data[[2]]$name, "5'TOP")
  expect_match(p$x$layout$title$text, "3 contrasts, 3 studies, 2 species", fixed = TRUE)
  expect_match(as.character(p$x$data[[2]]$y[1]), "[n = 2/3]", fixed = TRUE)
  expect_length(plotly::plotly_build(differential_meta_plot_forest(tab, ""))$x$data, 1L)
  pc <- plotly::plotly_build(differential_meta_plot_forest(tab, "5'TOP", compact = TRUE))  # phone: short labels
  expect_true(all(nchar(unlist(pc$x$layout$yaxis$ticktext)) <= 31L))
  expect_false(any(grepl("[n = ", unlist(pc$x$layout$yaxis$ticktext), fixed = TRUE)))
  expect_match(pc$x$data[[2]]$text[1], "[n = ", fixed = TRUE)                               # details stay in the hover
  tab2 <- rbind(tab, tab[1][, uid := "dup"])                                                 # same short label twice
  y2 <- unlist(plotly::plotly_build(differential_meta_plot_forest(tab2, "5'TOP", compact = TRUE))$x$layout$yaxis$ticktext)
  expect_false(anyDuplicated(y2) > 0); expect_false(any(grepl("\\.1$", y2)))
  g <- differential_meta_genes(long)
  pg <- plotly::plotly_build(differential_meta_plot_genes(g, differential_meta_in_set(g$gene, top_set()), "5'TOP"))
  expect_length(pg$x$data, 2L)
  expect_length(pg$x$data[[2]]$x, 3L)
})

test_that("the tab is added to the Differential page without changing the others", {
  html <- as.character(differential_ui("de"))
  for (tab in c("Genes", "Samples and model", "Across studies", "Method")) expect_match(html, sprintf('data-value="%s"', tab), fixed = TRUE)
  expect_lt(regexpr('data-value="Samples and model"', html, fixed = TRUE), regexpr('data-value="Across studies"', html, fixed = TRUE))
  for (id in c("de-plot", "de-table", "de-meta-search", "de-meta-forest", "de-meta-gene_table", "de-meta-csv_genes", "de-meta-csv_contrasts"))
    expect_match(html, sprintf('id="%s"', id), fixed = TRUE)
  expect_match(html, "no model is fitted", fixed = TRUE)
})

test_that("server: search, tick, update; other species on and off", {
  withr::local_options(list(RiboCrypt.product_root = NULL))
  fx <- meta_fixture()
  shiny::testServer(differential_meta_server, args = list(collection_dir = shiny::reactive(fx$hs)), {
    session$setInputs(others = TRUE, measure = "ribo", gene_set = top_set(), gene_list = "", search = "torin")
    session$elapse(500)
    expect_identical(nrow(matches()), 3L)
    session$setInputs(pick = matches()$uid, flip = character(), run = 1)
    expect_identical(nrow(forest()), 3L)
    expect_true(all(forest()$set_median < forest()$other_median))
    g <- genes()
    expect_setequal(g$gene[g$in_set], c("RPS3", "RPL5", "EEF2"))
    expect_true(all(g$n_studies[!g$gene %in% c("TP53", "TRP53")] == 3L))
    session$setInputs(others = FALSE); session$elapse(500)
    expect_identical(nrow(matches()), 2L)
  })
})

test_that("single gene intervals use stored SE and never substitute gene quartiles", {
  d <- data.table::data.table(uid = c("a", "a", "b"), gene = c("RPL3", "ATF4", "RPL3"),
                              lfc = c(2, 1, -1), se = c(.25, .1, NA_real_))
  hit <- differential_meta_in_set(d$gene, "gene", " rpl3 ")
  f <- differential_meta_forest(d, hit, single = TRUE)
  expect_equal(nrow(f), 2L)
  expect_type(f$lower, "double")
  expect_equal(f$set_median, c(2, -1))
  expect_equal(f$lower, c(2 - qnorm(.975) * .25, NA))
  expect_equal(f$upper, c(2 + qnorm(.975) * .25, NA))
  expect_true(all(is.na(differential_meta_forest(d, hit)$lower)))
  big <- data.table::data.table(uid = "z", lfc = as.numeric(1:10), se = 0.1)
  ci <- differential_meta_forest(big, rep(TRUE, 10))
  expect_equal(c(ci$lower, ci$upper), c(2, 9))
  expect_equal(c(ci$set_q25, ci$set_q75), c(3.25, 7.75))
})

test_that("preset directions, study cells, absent products and bad offsets are handled", {
  withr::local_options(list(RiboCrypt.product_root = NULL))
  fx <- meta_fixture()
  rows <- differential_meta_catalog(differential_meta_collections(paste0(fx$hs, "/")))
  meta <- data.table::data.table(study = rows$study[c(1, 3, 5)], CELL_LINE = c("PC3", "A", ""), TISSUE = c("", "", "liver"))
  d <- differential_meta_annotate(rows, meta)
  expect_equal(d$cell, c("PC3", "PC3", "A", "A", "liver"))
  expect_equal(nrow(differential_meta_search(d, "pc3 torin")), 1L)
  expect_false("flip" %in% names(rows))
  m <- data.table::copy(rows[5])
  m[, `:=`(study = "PRJNA704316-mus_musculus", contrast_id = "CONDITION:WT_vehicle_vs_WT_torin1")]
  mouse <- differential_meta_annotate(m, NULL)
  expect_true(mouse$flip)
  expect_equal(mouse$cell, "Neuro2a")
  expect_equal(mouse$drug, "Torin 1")
  m[, measure := "rna"]                                   # the preset (ids, orientation) holds for every measure
  rna <- differential_meta_annotate(m, NULL)
  expect_true(rna$flip); expect_equal(rna$drug, "Torin 1")
  expect_equal(nrow(differential_meta_annotate(rows[0], NULL)), 0L)
  bad <- data.table::copy(rows[1:3])
  bad[, row_to := c(7L, 17L, 0L)]
  empty <- differential_meta_read(bad)
  expect_equal(attr(empty, "missing"), bad$uid)
  expect_equal(nrow(differential_meta_forest_table(bad, differential_meta_forest(empty, logical()))), 0L)
})

test_that("single-gene server freezes selection, direction and measure with the plot", {
  withr::local_options(list(RiboCrypt.product_root = NULL))
  fx <- meta_fixture()
  shiny::testServer(differential_meta_server, args = list(collection_dir = shiny::reactive(fx$hs)), {
    session$setInputs(others = TRUE, measure = "ribo", gene_set = "gene", gene = "rps3", search = "torin")
    ids <- matches()$uid
    session$setInputs(pick = ids, flip = ids[1], run = 1)
    t <- forest()
    expect_identical(t$n_set, rep(1L, 3L))
    expect_true(all(grepl("no manifest", t$stored)))
    expect_match(output$status$html, "stale or unverified")
    expect_true(length(output$forest) > 0L)
    expect_equal(t[(flipped), set_median], 2)
    expect_equal(t[(flipped), lower], 2 - .2 * qnorm(.975))
    p <- plotly::plotly_build(differential_meta_plot_forest(t, "RPS3", interval = "gene"))
    expect_match(p$x$layout$title$text, "95% CI", fixed = TRUE)
    expect_equal(as.numeric(p$x$data[[2]]$error_x$array), qnorm(.975) * ifelse(t$study == "PRJNA2", .1, .2))
    session$setInputs(search = "rapa")
    expect_true(all(ids %in% shown()$uid))
    session$setInputs(measure = "rna", gene = "GAPDH")
    expect_identical(request()$measure, "ribo")
    expect_identical(request()$name, "RPS3")
    expect_identical(forest(), t)
  })
})
