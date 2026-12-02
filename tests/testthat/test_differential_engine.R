# Differential statistics: a simulated study with known effects is recovered; ORFik::DTEG.analysis
# gives the same answer on the same counts; effect-only arms have no p-values.
# This file runs the DESeq2 backend (comparison with ORFik's DESeq2 pipeline); the default backend
# (edger4) has its own file, test_differential_default.R.
skip_if_not_installed("DESeq2")
withr::local_options(list(RiboCrypt.differential_method = "deseq2"))

# Negative binomial counts for RNA and Ribo of two conditions with planted effects:
# genes 1-60 RNA changes and Ribo follows (forwarded), 61-120 Ribo only (translation), 121-180 RNA
# only (buffered), rest unchanged.
sim_study <- function(n_genes = 1500, reps = 3, seed = 1) {
  set.seed(seed)
  base <- 2^stats::runif(n_genes, 5, 11)
  rna_lfc <- numeric(n_genes); te_lfc <- numeric(n_genes)
  sgn <- function(n) sample(c(-1, 1), n, replace = TRUE)
  rna_lfc[1:60] <- 2 * sgn(60); te_lfc[61:120] <- 2 * sgn(60)
  rna_lfc[121:180] <- 2 * sgn(60); te_lfc[121:180] <- -rna_lfc[121:180]
  draw <- function(mu, depth) matrix(stats::rnbinom(n_genes * reps, mu = rep(mu, reps) * rep(depth, each = n_genes), size = 20), n_genes)
  depth <- c(1, 0.6, 1.5, 0.8, 1.2, 1)[seq_len(reps)]
  ids <- sprintf("gene%04d", seq_len(n_genes))
  mk <- function(mu, tag) { m <- draw(mu, depth); storage.mode(m) <- "integer"; dimnames(m) <- list(ids, sprintf("%s%d", tag, seq_len(reps))); m }
  counts <- list(rna = cbind(mk(base, "rna_ctrl"), mk(base * 2^rna_lfc, "rna_trt")),
                 ribo = cbind(mk(base * 0.5, "ribo_ctrl"), mk(base * 0.5 * 2^(rna_lfc + te_lfc), "ribo_trt")))
  samples <- data.table::data.table(Run = c(colnames(counts$rna), colnames(counts$ribo)), modality = rep(c("rna", "ribo"), each = 2 * reps),
                                    CONDITION = rep(rep(c("control", "treated"), each = reps), 2))
  list(counts = counts, samples = samples, rna_lfc = rna_lfc, te_lfc = te_lfc, ids = ids)
}

test_that("known RNA, Ribo and interaction (TE) effects are recovered with FDR control", {
  sim <- sim_study()
  out <- differential_study_compute(sim$samples, sim$counts, study = "sim")
  idx <- out$index
  expect_setequal(idx$measure, c("rna", "ribo", "te"))
  expect_true(all(idx$tested))
  expect_identical(idx[measure == "te", shrink], "none (interaction)")
  expect_true(all(grepl("^deseq2", idx$fit_type)))
  w <- data.table::dcast(out$results, id ~ measure, value.var = c("lfc", "padj", "se"))
  w <- w[match(sim$ids, id)]
  # 88% of the genes have no effect (pure estimation noise), so the overall correlation is bounded
  expect_gt(stats::cor(w$lfc_rna, sim$rna_lfc), 0.85)
  expect_gt(stats::cor(w$lfc_te, sim$te_lfc), 0.75)
  expect_gt(stats::cor(w$lfc_ribo, sim$rna_lfc + sim$te_lfc), 0.85)
  hit <- sim$te_lfc != 0
  expect_gt(stats::cor(w$lfc_te[hit], sim$te_lfc[hit]), 0.97)
  expect_lt(stats::median(abs(w$lfc_te - sim$te_lfc), na.rm = TRUE), 0.4)
  # unbiased interaction estimate
  expect_lt(abs(mean(w$lfc_te[61:120] * sign(sim$te_lfc[61:120])) - 2), 0.15)
  truth_te <- sim$te_lfc != 0
  called <- !is.na(w$padj_te) & w$padj_te < 0.05
  expect_gt(mean(called[truth_te]), 0.9)             # power
  # observed FDR at nominal 5%: the Wald test with 3 replicates is slightly liberal (4-12% over six
  # seeds, phase3/leadC/scratch/fdr.R), so the bound is 15%
  expect_lt(sum(called & !truth_te) / max(sum(called), 1), 0.15)
  # standard errors are honest: z of null genes about N(0, 1)
  z <- (w$lfc_te / w$se_te)[!truth_te]
  expect_lt(abs(stats::mad(z, na.rm = TRUE) - 1), 0.25)
  expect_lt(abs(idx[measure == "te", stat_scale] - 1), 0.5)
  # regulation classes
  cls <- out$results[measure == "te"][match(sim$ids, id), class]
  expect_gt(mean(cls[1:60] == "Forwarded"), 0.9)
  expect_gt(mean(cls[61:120] == "Translation"), 0.9)
  expect_gt(mean(cls[121:180] == "Buffered"), 0.9)
  expect_gt(mean(cls[181:1500] == "No change"), 0.93)
  # index row ranges address the blocks
  r <- idx[measure == "ribo"]
  expect_true(all(out$results[r$row_from:r$row_to, measure] == "ribo"))
  expect_identical(nrow(out$results), max(idx$row_to))
  # sanity outputs
  expect_identical(nrow(out$qc$samples), 12L)
  expect_true(all(out$qc$samples$in_model))
  expect_true(all(c("rna", "ribo", "te") %in% names(out$qc$dispersion)))
  expect_equal(dim(out$qc$cor$rna), c(6L, 6L))
  expect_identical(rc_product_schema_check(out$index, rc_products(differential_product_id("differential_index"))$schema), "")
  expect_identical(rc_product_schema_check(out$results, rc_products(differential_product_id("differential_results"))$schema), "")
  expect_identical(rc_product_schema_check(out$qc, rc_products(differential_product_id("differential_qc"))$schema), "")
})

test_that("size factors are estimated per assay and correct for depth", {
  sim <- sim_study(n_genes = 800)
  sf <- differential_size_factors(sim$counts$rna)
  expect_equal(unname(sf[1:3] / sf[1]), c(1, 0.6, 1.5), tolerance = 0.08)
  expect_identical(names(sf), colnames(sim$counts$rna))
  one <- differential_size_factors(sim$counts$rna[, 1, drop = FALSE])
  expect_equal(unname(one), 1)
})

test_that("the TE interaction equals ORFik::DTEG.analysis on the same counts", {
  skip_if_not_installed("ORFik")
  sim <- sim_study(n_genes = 1000, seed = 3)
  se <- function(m, libtype) SummarizedExperiment::SummarizedExperiment(
    list(counts = sim$counts[[m]]),
    colData = S4Vectors::DataFrame(libtype = libtype, condition = factor(rep(c("control", "treated"), each = 3)),
                                   row.names = colnames(sim$counts[[m]])))
  ns <- asNamespace("ORFik")
  designs <- suppressMessages(ns$DTEG_design("condition", "condition", FALSE))
  rfp <- se("ribo", "RFP"); rna <- se("rna", "RNA")
  both <- SummarizedExperiment::SummarizedExperiment(list(counts = cbind(sim$counts$ribo, sim$counts$rna)),
            colData = rbind(SummarizedExperiment::colData(rfp), SummarizedExperiment::colData(rna)))
  SummarizedExperiment::colData(both)$libtype <- factor(SummarizedExperiment::colData(both)$libtype, levels = c("RNA", "RFP"))
  fit <- function(x, d) suppressMessages(ns$DEG_DESeq(x, d, "", "parametric"))
  orfik <- suppressMessages(utils::capture.output(
    res <- ns$DTEG_model_results(fit(rna, designs$main.design), fit(rfp, designs$main.design), fit(both, designs$te.design),
                                 "condition", list(c("treated", "control")), p.value = 0.05, complex.categories = TRUE)))
  ours <- differential_study_compute(sim$samples, sim$counts, study = "sim")
  w <- data.table::dcast(ours$results, id ~ measure, value.var = c("lfc", "padj"))
  cls <- ours$results[measure == "te", .(id, class)]
  m <- merge(merge(w, cls, by = "id"), res[, .(id, o_rna = rna.lfc, o_rfp = rfp.lfc, o_te = te.lfc, o_te_padj = te.padj, o_class = as.character(Regulation))], by = "id")
  # same estimand; the size factors (per assay here, joint in ORFik) and the dispersion trend differ slightly
  expect_gt(stats::cor(m$lfc_te, m$o_te), 0.99)
  expect_lt(stats::median(abs(m$lfc_te - m$o_te)), 0.06)
  expect_gt(stats::cor(m$lfc_rna, m$o_rna, use = "complete.obs"), 0.9)   # ORFik reports "normal"-shrunken RNA / Ribo LFCs
  sig_o <- !is.na(m$o_te_padj) & m$o_te_padj < 0.05; sig_u <- !is.na(m$padj_te) & m$padj_te < 0.05
  expect_gt(sum(sig_o & sig_u) / sum(sig_o | sig_u), 0.9)
  # classes agree after mapping our names to ORFik's
  mapped <- differential_regulation_orfik(m$class, ribo_sig = !is.na(m$padj_ribo) & m$padj_ribo < 0.05)
  expect_gt(mean(mapped == m$o_class), 0.95)
})

test_that("regulation classes follow the deltaTE definitions", {
  cls <- differential_regulation(rna_padj = c(.9, .001, .001, .001, .001, .9, .9, .9, NA, .001),
                                 ribo_padj = c(.001, .001, .001, .9, .9, .001, .9, .9, NA, .001),
                                 te_padj = c(.001, .9, .001, .001, .9, .9, .001, .9, NA, .001),
                                 rna_lfc = c(0, 1, 1, 1, 1, 0, 0, 0, NA, 1), te_lfc = c(1, 0, 1, -1, 0, 0, 1, 0, NA, -1))
  expect_identical(cls, c("Translation", "Forwarded", "Intensified", "Buffered", "mRNA only", "Ribo only", "TE only", "No change",
                          "Not tested", "Buffered"))
  expect_true(all(cls %in% differential_regulation_levels()))
  expect_identical(differential_regulation_orfik(cls[1:5]), c("Translation", "Forwarded", "mRNA abundance", "Buffering", "Expression"))
  expect_identical(nrow(differential_class_style()), length(differential_regulation_levels()))
})

test_that("arms without replicates: effect sizes only, no p-values, no classes", {
  sim <- sim_study(n_genes = 600, reps = 3)
  keep <- c("rna_ctrl1", "rna_trt1", "ribo_ctrl1", "ribo_trt1", "ribo_trt2")
  out <- differential_study_compute(sim$samples[Run %in% keep], lapply(sim$counts, function(m) m[, colnames(m) %in% keep, drop = FALSE]), study = "sim")
  expect_false(any(out$index$tested))
  expect_true(all(grepl("no replicates", out$index$design)))
  expect_true(all(is.na(out$results$pvalue)) && all(is.na(out$results$padj)) && all(is.na(out$results$class)))
  w <- data.table::dcast(out$results, id ~ measure, value.var = "lfc")
  expect_equal(w$te, w$ribo - w$rna)
  expect_gt(stats::cor(w[match(sim$ids, id), rna], sim$rna_lfc, use = "complete.obs"), 0.8)
  p <- differential_plot_1d(differential_wide(out$results[measure == "rna"]), "rna", "volcano")  # falls back to an MA view
  expect_match(p$x$layoutAttrs[[1]]$title$text %||% plotly::plotly_build(p)$x$layout$title$text, "effect sizes only")
})

test_that("a batch term is used when the design allows it, and custom group contrasts block on study", {
  sim <- sim_study(n_genes = 600, reps = 4, seed = 5)
  rna <- sim$counts$rna
  group <- rep(c("ctrl", "trt"), each = 4); batch <- rep(c("a", "b"), 4)
  fit <- differential_fit(rna, group, batch)
  expect_true(fit$batch)
  expect_match(fit$design, "batch")
  res <- differential_test(fit, c(trt = 1, ctrl = -1))
  expect_gt(stats::cor(res$lfc[match(sim$ids, res$id)], sim$rna_lfc, use = "complete.obs"), 0.95)
  expect_true(all(c("id", "mean", "lfc", "se", "shrunk", "stat", "pvalue", "padj") %in% names(res)))
  confounded <- differential_fit(rna, group, group)  # batch == group: dropped
  expect_false(confounded$batch)
  expect_null(differential_fit(rna[, c(1, 5)], c("ctrl", "trt")))
  tab <- data.table::data.table(Run = colnames(rna), group = group, study = batch)
  cu <- differential_custom(rna, tab, "ctrl", "trt", within_study = TRUE)
  expect_true(cu$tested)
  expect_match(cu$design, "study")
  expect_identical(c(cu$n_cmp, cu$n_ref), c(4L, 4L))
  expect_error(differential_custom(rna, tab, "ctrl", "ctrl"), "different groups")
})

test_that("plots build for every view, desktop and phone", {
  sim <- sim_study(n_genes = 500)
  out <- differential_study_compute(sim$samples, sim$counts, study = "sim")
  w <- differential_wide(out$results)
  expect_true(all(c("v_rna", "v_ribo", "v_te", "class") %in% names(w)))
  types <- function(p) unique(vapply(plotly::plotly_build(p)$x$data, function(t) t$type, character(1)))
  expect_true("scattergl" %in% types(differential_plot_1d(w, "te", "volcano", label_ids = w$id[1:3])))
  expect_identical(types(differential_plot_1d(w, "te", "ma", is_cellphone = TRUE)), "scatter")
  p2 <- plotly::plotly_build(differential_plot_2d(w, "rna", "ribo", label_ids = w$id[1:2], set_ids = w$id[5:9], title = "t"))
  names2 <- vapply(p2$x$data, function(t) t$name %||% "", character(1))
  expect_true(any(grepl("^Forwarded", names2)) && any(grepl("^Translation", names2)) && any(grepl("^Gene set \\(5\\)", names2)))
  expect_identical(length(p2$x$layout$shapes), 3L)  # x = 0, y = 0, y = x
  expect_true("scatter3d" %in% types(differential_plot_3d(w, "rna", "ribo", "te")))
  phone3d <- plotly::plotly_build(differential_plot_3d(w, "rna", "ribo", "te", is_cellphone = TRUE))
  expect_identical(phone3d$x$data[[1]]$type, "scatter")   # phone fallback: 2D, z as colour
  expect_false(is.null(differential_plot_pca(out$qc$samples, out$qc$pca_var)))
  expect_false(is.null(differential_plot_cor(out$qc$cor$rna, out$qc$samples)))
  expect_false(is.null(differential_plot_dispersion(out$qc$dispersion$rna)))
  expect_false(is.null(differential_plot_libsizes(out$qc$samples)))
  tab <- differential_table(w, c("rna", "ribo", "te"))
  expect_true(all(c("gene", "id", "rna_log2FC", "te_FDR", "regulation") %in% names(tab)))
  best <- pmin(tab$rna_FDR, tab$ribo_FDR, tab$te_FDR, na.rm = TRUE)
  expect_false(is.unsorted(best[is.finite(best)]))  # sorted by the smallest FDR of the shown measures
})

test_that("study products round-trip through the contract; a changed count table makes them stale and the fallback answers", {
  sim <- sim_study(n_genes = 400)
  out <- differential_study_compute(sim$samples, sim$counts, study = "simstudy")
  root <- withr::local_tempdir()
  coll <- file.path(root, "all_samples-Test"); dir.create(coll)
  input <- file.path(root, "countTable.qs"); writeLines("v1", input)
  od <- file.path(coll, "app_products")
  for (p in c("results", "qc", "index")) rc_product_write(differential_product_id(paste0("differential_", p)), out[[p]], od, key = "simstudy", inputs = input,
                                                         params = differential_params())
  withr::local_options(list(RiboCrypt.product_root = NULL, RiboCrypt.product_cache_mb = runif(1, 100, 200)))
  st <- differential_study_get(coll, "simstudy")
  expect_identical(rc_product_info(st$index)$source, "precomputed")
  cid <- st$index$contrast_id[1]
  te <- st$results(cid, "te")
  expect_equal(te$lfc, out$results[measure == "te", lfc])
  expect_identical(unique(st$results(cid, c("rna", "ribo"))$measure), c("rna", "ribo"))
  expect_identical(names(st$qc()$dispersion), names(out$qc$dispersion))
  # another backend is another product: its own files, and stale by its parameters if copied over
  did <- differential_product_id("differential_index")
  expect_identical(did, "differential_index_deseq2")
  expect_identical(rc_product_status(did, coll, "simstudy", params = differential_params())$status, "hit")
  expect_identical(rc_product_status("differential_index", coll, "simstudy")$status, "miss")
  other <- differential_params(); other$method <- "edger"
  expect_identical(rc_product_status(did, coll, "simstudy", params = other)$reason, "parameters changed")
  # the count table changes (re-shift, re-trim): stale -> the live path is asked (here it fails: no experiment)
  writeLines(c("v2", "longer"), input)
  expect_identical(rc_product_status(did, coll, "simstudy")$status, "stale")
  expect_error(differential_study_get(coll, "simstudy", exp_dir = root, available = character()), "No experiment found")
  expect_false(differential_live_cost(500L)$ok)
  expect_true(differential_live_cost(12L)$ok)
})

test_that("picker helpers", {
  sim <- sim_study(n_genes = 300)
  idx <- differential_study_compute(sim$samples, sim$counts, study = "PRJNA1-homo_sapiens")$index
  ch <- differential_study_choices(c("PRJNA1-homo_sapiens", "PRJNA2-homo_sapiens"), idx)
  expect_identical(unname(ch), c("PRJNA1-homo_sapiens", "PRJNA2-homo_sapiens"))
  expect_match(names(ch)[1], "PRJNA1 \\| RNA \\+ Ribo \\| 1 contrast")
  expect_match(names(ch)[2], "not precomputed")
  cc <- differential_contrast_choices(idx)
  expect_match(names(cc), "treated vs control \\(condition\\) \\| RNA \\+ Ribo \\| n 3 vs 3")
  expect_identical(differential_default_measures(c("rna", "ribo", "te"), "2d"), c("rna", "ribo"))
  expect_identical(differential_default_measures(c("rna", "ribo", "te"), "volcano"), "te")
  expect_identical(differential_default_measures(c("rna", "ribo", "disome", "te"), "3d"), c("rna", "ribo", "disome"))
  expect_identical(differential_default_measures("ribo", "2d"), "ribo")
  sets <- differential_gene_sets()
  expect_true(all(sets[[1]](c("RPL3", "RPS27A", "EEF1A1"))) && !sets[[1]]("ACTB"))
  expect_identical(names(global_split_groups(c("a", "b", "c", "d"), data.frame(Run = c("a", "b", "c", "d"), INHIBITOR = c("chx", "chx", "harr", "")), "INHIBITOR")),
                   c("chx", "harr"))
})
