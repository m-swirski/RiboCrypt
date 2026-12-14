# The default differential backend: edgeR >= 4 quasi-likelihood F test ("edger4").
# Default and product identity, recovery of planted effects, calibration at 2-3 replicates incl.
# the TE interaction (the reason for the default, phase3/leadC/DE_METHOD.md), sanity panel, cost.
skip_if_not_installed("edgeR", "4.0.0")
skip_if_not_installed("DESeq2")  # size factors (median of ratios)

# RNA + Ribo x control / treated; 10% of the genes with a main effect, 10% with a TE effect;
# gene-wise NB dispersion with scatter around a trend (the survey's generator, smaller)
default_sim <- function(n, genes = 3000L, seed = 1L, null = FALSE) {
  set.seed(seed)
  ids <- sprintf("G%05d", seq_len(genes)); base <- 2^stats::rnorm(genes, 7, 2)
  main <- numeric(genes); inter <- numeric(genes)
  lab <- sample(rep(c("main", "inter", rep("null", 8)), length.out = genes))
  if (!null) { main[lab == "main"] <- stats::rnorm(sum(lab == "main"), 0, 1.5); inter[lab == "inter"] <- stats::rnorm(sum(lab == "inter"), 0, 1.5) }
  cells <- data.frame(assay = rep(c("rna", "ribo"), each = 2L * n), cond = rep(rep(c("control", "treated"), each = n), 2L))
  cells$Run <- paste(cells$assay, cells$cond, seq_len(nrow(cells)), sep = "_")
  depth <- stats::runif(nrow(cells), 0.5, 2)
  mu <- vapply(seq_len(nrow(cells)), function(j) base * (if (cells$assay[j] == "ribo") 0.4 else 1) * depth[j] *
                 2^((cells$cond[j] == "treated") * (main + (cells$assay[j] == "ribo") * inter)), numeric(genes))
  disp <- (0.03 + 3 / pmax(rowMeans(mu), 1)) * exp(stats::rnorm(genes, 0, 0.5))
  y <- matrix(stats::rnbinom(length(mu), mu = mu, size = 1 / disp), nrow = genes, dimnames = list(ids, cells$Run))
  storage.mode(y) <- "integer"
  rna <- cells$assay == "rna"
  list(counts = list(rna = y[, rna], ribo = y[, !rna]),
       samples = data.table::data.table(Run = cells$Run, modality = cells$assay, CONDITION = cells$cond),
       main = stats::setNames(main, ids), inter = stats::setNames(inter, ids))
}

test_that("edger4 is the default backend and decides the product identity", {
  withr::local_options(list(RiboCrypt.differential_method = NULL))
  expect_identical(differential_method(), "edger4")
  expect_identical(differential_default_method(), "edger4")
  expect_identical(differential_methods()[1], "edger4")
  expect_true("edger4" %in% differential_backends_available())
  expect_identical(differential_params()$method, "edger4")
  expect_identical(unname(differential_versions()[["method"]]), "edger4")
  expect_true("edgeR" %in% names(differential_versions()))
  # the default's products keep the plain ids and files; every other backend has its own
  expect_identical(differential_product_id("differential_index"), "differential_index")
  expect_identical(rc_products("differential_index")$file, "differential/%s.index.fst")
  expect_identical(differential_product_id("differential_index", "deseq2"), "differential_index_deseq2")
  expect_identical(rc_products("differential_index_deseq2")$file, "differential_deseq2/%s.index.fst")
  expect_identical(rc_products("differential_catalog_deseq2")$file, "differential_catalog_deseq2.fst")
  withr::with_options(list(RiboCrypt.differential_method = "deseq2"), {
    expect_identical(differential_method(), "deseq2")
    expect_identical(differential_product_id("differential_results"), "differential_results_deseq2")
  })
  withr::with_options(list(RiboCrypt.differential_method = "nope"), expect_error(differential_method(), "Unknown differential backend"))
})

test_that("a whole study with the default backend: planted effects recovered, tables and sanity outputs complete", {
  withr::local_options(list(RiboCrypt.differential_method = NULL))
  sim <- default_sim(4L, seed = 11L)
  out <- differential_study_compute(sim$samples, sim$counts, study = "sim")
  idx <- out$index
  expect_setequal(idx$measure, c("rna", "ribo", "te"))
  expect_true(all(idx$tested))
  expect_true(all(idx$fit_type == "edger4:edger4"))
  expect_identical(idx[measure == "te", shrink], "none (interaction)")
  w <- data.table::dcast(out$results, id ~ measure, value.var = c("lfc", "padj", "pvalue", "shrunk", "se", "stat"))
  w <- w[match(names(sim$main), id)]
  ok <- !is.na(w$lfc_te)
  truth_te <- sim$inter[ok] != 0; truth_rna <- sim$main[ok] != 0
  expect_gt(stats::cor(w$lfc_rna[ok][truth_rna], sim$main[ok][truth_rna]), 0.9)
  expect_gt(stats::cor(w$lfc_te[ok][truth_te], sim$inter[ok][truth_te]), 0.85)
  # unbiased interaction: slope of estimate on truth about 1
  expect_lt(abs(stats::coef(stats::lm(w$lfc_te[ok][truth_te] ~ sim$inter[ok][truth_te]))[[2]] - 1), 0.1)
  called <- function(p) !is.na(p) & p < 0.05
  expect_gt(mean(called(w$padj_rna[ok])[truth_rna]), 0.4)
  expect_gt(mean(called(w$padj_te[ok])[truth_te]), 0.3)
  expect_lt(sum(called(w$padj_rna[ok]) & !truth_rna) / max(1, sum(called(w$padj_rna[ok]))), 0.1)
  expect_lt(sum(called(w$padj_te[ok]) & !truth_te) / max(1, sum(called(w$padj_te[ok]))), 0.1)
  # statistic, standard error and p-value belong together; padj is BH over the tested genes
  rna <- out$results[measure == "rna"]
  expect_true(all(sign(rna$stat[rna$stat != 0]) == sign(rna$lfc[rna$stat != 0])))
  expect_equal(rna$padj, stats::p.adjust(rna$pvalue, "BH"))
  expect_false(anyNA(rna$padj))
  expect_true(all(is.na(out$results[measure == "te", shrunk])))  # the interaction is never shrunken
  skip_if_not_installed("ashr")
  # displayed (shrunken) fold change: same sign, never larger, closer to the truth over all genes
  s <- rna[match(names(sim$main), id)]; k <- !is.na(s$lfc)
  expect_true(all(abs(s$shrunk[k]) <= abs(s$lfc[k]) + 1e-8))
  expect_lt(sqrt(mean((s$shrunk[k] - sim$main[k])^2)), sqrt(mean((s$lfc[k] - sim$main[k])^2)))
  # regulation classes come from the unshrunken tests
  expect_true(all(out$results[measure == "te", class] %in% differential_regulation_levels()))
  # sanity outputs for this backend
  expect_setequal(names(out$qc$dispersion), c("rna", "ribo", "te"))
  d <- out$qc$dispersion$rna
  expect_identical(unique(d$kind), "ql")
  expect_true(all(c("mean", "gene_median", "gene_q10", "gene_q90", "trend", "final_median", "n", "nb_dispersion", "df_prior") %in% names(d)))
  expect_true(all(is.finite(d$trend)) && all(d$final_median > 0) && is.finite(d$nb_dispersion[1]) && d$nb_dispersion[1] > 0)
  p <- plotly::plotly_build(differential_plot_dispersion(d))
  expect_match(paste(unlist(p$x$layout$yaxis$title), collapse = " "), "QL dispersion")
  expect_true(any(vapply(p$x$data, function(t) identical(t$name, "used by the test (squeezed), median"), logical(1))))
  expect_match(differential_dispersion_note(d, "edger4"), "Residual deviance / degrees of freedom", fixed = TRUE)
  expect_identical(out$qc$params$method, "edger4")
  expect_identical(out$qc$params$versions[["method"]], "edger4")
  for (pr in c("index", "results", "qc")) expect_identical(rc_product_schema_check(out[[pr]], rc_products(paste0("differential_", pr))$schema), "")
})

test_that("calibration with 2 and 3 replicates: FDR held for the main effect and the TE interaction, nothing called under a global null", {
  withr::local_options(list(RiboCrypt.differential_method = NULL))
  run <- function(sim) {
    rna <- sim$counts$rna; ribo <- sim$counts$ribo
    cond <- function(m) sub("^[a-z]+_([a-z]+)_.*", "\\1", colnames(m))
    main <- differential_test(differential_fit(rna, cond(rna)), c(treated = 1, control = -1), shrink = FALSE)
    fit <- differential_fit_ratio(ribo, rna, cond(ribo), cond(rna), differential_size_factors(ribo), differential_size_factors(rna))
    te <- differential_test(fit, stats::setNames(c(1, -1, -1, 1), c("num\rtreated", "num\rcontrol", "den\rtreated", "den\rcontrol")), shrink = FALSE)
    list(main = main, te = te)
  }
  tally <- function(tab, truth) {
    truth <- truth[tab$id] != 0; called <- tab$padj < 0.05
    c(calls = sum(called), false = sum(called & !truth), null_p05 = mean(tab$pvalue[!truth] < 0.05))
  }
  for (n in c(2L, 3L)) {
    res <- lapply(1:3, function(seed) { sim <- default_sim(n, seed = 20L + seed); r <- run(sim); rbind(main = tally(r$main, sim$main), te = tally(r$te, sim$inter)) })
    tot <- Reduce(`+`, res)
    # pooled over three seeds: true FDR at nominal 5% (DESeq2 Wald: 9-23% in the same design)
    expect_gt(tot["main", "calls"], 100)
    expect_lt(tot["main", "false"] / tot["main", "calls"], 0.09)
    expect_lt(tot["te", "false"] / max(1, tot["te", "calls"]), 0.09)
    # null p-values: nominal size
    expect_lt(abs(tot["main", "null_p05"] / 3 - 0.05), 0.02)
    expect_lt(abs(tot["te", "null_p05"] / 3 - 0.05), 0.02)
    # no true effect anywhere: (almost) nothing may pass FDR 5%
    r0 <- run(default_sim(n, seed = 40L + n, null = TRUE))
    expect_lte(sum(r0$main$padj < 0.05), 2L)
    expect_lte(sum(r0$te$padj < 0.05), 2L)
  }
})

test_that("a DESeq2 product is never served as edger4: own files, and stale by parameters when put in the default's place", {
  withr::local_options(list(RiboCrypt.differential_method = NULL, RiboCrypt.product_root = NULL, RiboCrypt.product_cache_mb = runif(1, 100, 200)))
  sim <- default_sim(3L, genes = 600L, seed = 3L)
  root <- withr::local_tempdir()
  coll <- file.path(root, "all_samples-Test"); dir.create(coll)
  od <- file.path(coll, "app_products")
  input <- file.path(root, "countTable.qs"); writeLines("v1", input)
  d2 <- withr::with_options(list(RiboCrypt.differential_method = "deseq2"), {
    out <- differential_study_compute(sim$samples, sim$counts, study = "s1")
    for (p in c("results", "qc", "index")) rc_product_write(differential_product_id(paste0("differential_", p)), out[[p]], od, key = "s1",
                                                           inputs = input, params = differential_params())
    list(out = out, params = differential_params())
  })
  expect_true(file.exists(file.path(od, "differential_deseq2", "s1.index.fst")))
  expect_false(dir.exists(file.path(od, "differential")))
  # the app on its default backend does not see it
  expect_identical(rc_product_status("differential_index", coll, "s1", params = differential_params())$status, "miss")
  # ... and the DESeq2 option gets its precomputed hit
  withr::with_options(list(RiboCrypt.differential_method = "deseq2"), {
    st <- differential_study_get(coll, "s1")
    expect_identical(rc_product_info(st$index)$source, "precomputed")
    expect_true(all(grepl("^deseq2", st$index$fit_type)))
  })
  # a DESeq2 table written under the default's id (the staged layout before the switch): stale, not served
  for (p in c("results", "qc", "index")) rc_product_write(paste0("differential_", p), d2$out[[p]], od, key = "s1", inputs = input, params = d2$params)
  st <- rc_product_status("differential_index", coll, "s1", params = differential_params())
  expect_identical(c(st$status, st$reason), c("stale", "parameters changed"))
  expect_error(differential_study_get(coll, "s1", exp_dir = root, available = character()), "No experiment found")  # live path asked
  # the edger4 build replaces it: hit, edger4 rows
  out <- differential_study_compute(sim$samples, sim$counts, study = "s1")
  for (p in c("results", "qc", "index")) rc_product_write(paste0("differential_", p), out[[p]], od, key = "s1", inputs = input, params = differential_params())
  got <- differential_study_get(coll, "s1")
  expect_identical(rc_product_info(got$index)$source, "precomputed")
  expect_true(all(got$index$fit_type == "edger4:edger4"))
  expect_identical(differential_index_method(got$index), "edger4")
  badge <- as.character(rc_product_badge(got$index, prefix = paste0(differential_method_info(differential_index_method(got$index))$short, " · ")))
  expect_match(badge, "edgeR QL · precomputed", fixed = TRUE)
  # the two backends agree on direction for the genes both call
  m <- merge(out$results[measure == "rna", .(id, lfc, padj)], d2$out$results[measure == "rna", .(id, lfc2 = lfc, padj2 = padj)], by = "id")
  both <- m[padj < 0.05 & padj2 < 0.05]
  expect_gt(nrow(both), 10L)
  expect_true(all(sign(both$lfc) == sign(both$lfc2)))
})

test_that("live cost is calibrated per backend", {
  withr::local_options(list(RiboCrypt.differential_method = NULL))
  ed <- differential_live_cost(40L); de <- differential_live_cost(40L, method = "deseq2")
  expect_true(ed$ok && de$ok)
  expect_lt(ed$seconds, de$seconds)
  # measured on six human studies (DE_METHOD.md 2.1): 8 libraries 5.5-6.5 s, 180 libraries 150 s (edger4); 18-37 s and 436 s (deseq2)
  expect_lt(abs(differential_live_cost(8L)$seconds - 6), 4)
  expect_lt(abs(differential_live_cost(180L, limit = 500L)$seconds - 150) / 150, 0.2)
  expect_lt(abs(differential_live_cost(180L, limit = 500L, method = "deseq2")$seconds - 436) / 436, 0.2)
  expect_match(ed$message, "about [0-9]+ s")
  expect_false(differential_live_cost(500L)$ok)
  expect_setequal(rownames(differential_live_cost_coef()), differential_methods())
})

test_that("custom contrast of selection groups: blocked on study when possible, flagged when confounded", {
  withr::local_options(list(RiboCrypt.differential_method = NULL))
  sim <- default_sim(4L, genes = 600L, seed = 5L)
  rna <- sim$counts$rna
  group <- rep(c("ctrl", "trt"), each = 4)
  paired <- data.table::data.table(Run = colnames(rna), group = group, study = rep(c("a", "b"), 4))
  cu <- differential_custom(rna, paired, "ctrl", "trt", within_study = TRUE)
  expect_true(cu$tested); expect_false(cu$confounded)
  expect_match(cu$design, "study"); expect_identical(cu$method, "edger4")
  split <- data.table::data.table(Run = colnames(rna), group = group, study = rep(c("a", "b"), each = 4))
  expect_error(differential_custom(rna, split, "ctrl", "trt", within_study = TRUE), "Both groups need libraries")
  ac <- differential_custom(rna, split, "ctrl", "trt", within_study = FALSE)
  # QA 2026-12-14 13: no shared study = fully confounded: effect sizes only, no inference
  expect_false(ac$tested); expect_true(ac$confounded)
  expect_true(all(is.na(ac$table$pvalue))); expect_true(all(is.na(ac$table$padj)))
  expect_match(ac$design, "fully confounded"); expect_match(ac$note, "confounded")
  expect_identical(ac$n_studies, 2L)
  # a replicated, estimable design with shared studies keeps its test in the across-study mode
  pa <- differential_custom(rna, paired, "ctrl", "trt", within_study = FALSE)
  expect_true(pa$tested); expect_false(pa$confounded); expect_true(any(is.finite(pa$table$padj)))
})
