# Simulated negative binomial counts with planted main effects (condition, in both assays) and
# planted interaction effects (condition x assay = "TE"): every installed backend must recover them.
backend_sim <- function(genes = 1200L, reps = 4L, dispersion = 0.05, batch = FALSE, seed = 1L) {
  set.seed(seed)
  ids <- sprintf("G%04d", seq_len(genes))
  base <- 2^stats::runif(genes, 5, 11)
  main <- numeric(genes); inter <- numeric(genes)
  i_main <- seq(1L, genes, by = 8L); i_int <- seq(4L, genes, by = 8L)
  main[i_main] <- stats::rnorm(length(i_main), 0, 1.5)
  inter[i_int] <- stats::rnorm(length(i_int), 0, 1.5)
  cells <- data.frame(assay = rep(c("rna", "ribo"), each = 2L * reps), cond = rep(rep(c("ctrl", "trt"), each = reps), 2L),
                      rep = rep(seq_len(reps), 4L))
  cells$run <- paste(cells$assay, cells$cond, cells$rep, sep = "_")
  depth <- stats::runif(nrow(cells), 0.6, 1.6)
  batch_fx <- if (batch) stats::rnorm(genes, 0, 0.7) else numeric(genes)
  mu <- vapply(seq_len(nrow(cells)), function(j) {
    lfc <- (cells$cond[j] == "trt") * (main + (cells$assay[j] == "ribo") * inter) + (cells$rep[j] %% 2L == 0L) * batch_fx
    base * (if (cells$assay[j] == "ribo") 0.5 else 1) * 2^lfc * depth[j]
  }, numeric(genes))
  counts <- matrix(stats::rnbinom(length(mu), mu = mu, size = 1 / dispersion), nrow = genes, dimnames = list(ids, cells$run))
  storage.mode(counts) <- "integer"
  list(counts = counts, cells = cells, main = stats::setNames(main, ids), inter = stats::setNames(inter, ids))
}

backend_check <- function(tab, truth, min_power = 0.5, max_fdp = 0.15) {
  truth <- truth[tab$id]
  planted <- truth != 0
  expect_true(all(c("id", "mean", "lfc", "se", "shrunk", "stat", "pvalue", "padj") %in% names(tab)))
  expect_gt(stats::cor(tab$lfc[planted], truth[planted]), 0.9)
  strong <- planted & abs(truth) > 1
  expect_gt(mean(sign(tab$lfc[strong]) == sign(truth[strong])), 0.97)
  called <- !is.na(tab$padj) & tab$padj < 0.05
  expect_lt(sum(called & !planted) / max(1L, sum(called)), max_fdp)
  expect_gt(sum(called & planted) / sum(planted), min_power)
  # the statistic carries the sign of the effect and the implied standard error is positive
  ok <- is.finite(tab$stat) & tab$stat != 0
  expect_true(all(sign(tab$stat[ok]) == sign(tab$lfc[ok])))
  expect_true(all(tab$se[is.finite(tab$se)] > 0))
  # null p-values are roughly uniform
  expect_gt(stats::ks.test(tab$pvalue[!planted & is.finite(tab$pvalue)], "punif")$p.value, 1e-4)
}

backends_to_test <- c("deseq2", "edger", "edger4", "limma", "glmgampoi", "deseq2_gp")

test_that("backends are registered through the engine interface", {
  for (b in backends_to_test) {
    expect_true(is.function(get0(paste0("differential_backend_fit_", b), mode = "function")), info = b)
    expect_true(is.function(get0(paste0("differential_backend_test_", b), mode = "function")), info = b)
  }
  expect_true(all(differential_backends_available() %in% backends_to_test))
  withr::local_options(RiboCrypt.differential_method = "no_such_backend")
  expect_error(differential_method(), "Unknown differential backend")
})

test_that("contrast weights are matched to the coefficients by name", {
  expect_equal(differential_backend_weights(c(b = 1, a = -1), c("a", "b", "c")), c(-1, 1, 0))
  expect_equal(differential_backend_weights(c(1, -1), c("a", "b")), c(1, -1))
  expect_error(differential_backend_weights(c(z = 1), c("a", "b")), "not model coefficients")
})

test_that("effective library sizes are proportional to the size factors", {
  counts <- matrix(c(10L, 20L, 30L, 40L, 50L, 60L), 2)
  lib <- differential_backend_lib_size(counts, c(0.5, 1, 2))
  expect_equal(lib / lib[2], c(0.5, 1, 2))
  expect_equal(exp(mean(log(lib))), exp(mean(log(colSums(counts)))))
})

for (backend in backends_to_test) local({
  b <- backend
  test_that(paste0(b, ": main effects of a single-modality model are recovered"), {
    skip_if_not(b %in% differential_backends_available(), paste("packages of backend", b, "not installed"))
    sim <- backend_sim(seed = 11L)
    rna <- sim$cells$assay == "rna"
    fit <- differential_fit(sim$counts[, rna], sim$cells$cond[rna], method = b)
    expect_equal(fit$method, b)
    expect_false(fit$batch)
    tab <- differential_test(fit, c(trt = 1, ctrl = -1))
    backend_check(tab, sim$main)
    expect_true(all(is.finite(tab$mean)))
    if (requireNamespace("ashr", quietly = TRUE)) {
      ok <- is.finite(tab$shrunk) & is.finite(tab$lfc)
      expect_gt(sum(ok), 1000L)
      expect_true(all(abs(tab$shrunk[ok]) <= abs(tab$lfc[ok]) + 1e-6))
      expect_gt(stats::cor(tab$shrunk[ok], tab$lfc[ok]), 0.9)
    }
    # the reverse contrast flips the sign and keeps the p-values
    rev <- differential_test(fit, c(trt = -1, ctrl = 1), shrink = FALSE)
    expect_equal(rev$lfc, -tab$lfc, tolerance = 1e-6)
    expect_equal(rev$pvalue, tab$pvalue, tolerance = 1e-6)
    expect_true(all(is.na(rev$shrunk)))
  })

  test_that(paste0(b, ": a batch term enters the model and removes the batch effect"), {
    skip_if_not(b %in% differential_backends_available(), paste("packages of backend", b, "not installed"))
    sim <- backend_sim(seed = 12L, batch = TRUE)
    rna <- sim$cells$assay == "rna"
    batch <- ifelse(sim$cells$rep[rna] %% 2L == 0L, "b", "a")
    fit <- differential_fit(sim$counts[, rna], sim$cells$cond[rna], batch = batch, method = b)
    expect_true(fit$batch)
    expect_match(fit$design, "batch")
    backend_check(differential_test(fit, c(trt = 1, ctrl = -1), shrink = FALSE), sim$main, min_power = 0.4)
  })

  test_that(paste0(b, ": interaction effects of the pooled ratio model are recovered"), {
    skip_if_not(b %in% differential_backends_available(), paste("packages of backend", b, "not installed"))
    withr::local_options(RiboCrypt.differential_method = b)
    sim <- backend_sim(seed = 13L)
    rna <- sim$cells$assay == "rna"
    num <- sim$counts[, !rna]; den <- sim$counts[, rna]
    fit <- differential_fit_ratio(num, den, sim$cells$cond[!rna], sim$cells$cond[rna],
                                  differential_size_factors(num), differential_size_factors(den))
    expect_equal(fit$method, b)
    w <- stats::setNames(c(1, -1, -1, 1), c("num\rtrt", "num\rctrl", "den\rtrt", "den\rctrl"))
    tab <- differential_test(fit, w, shrink = FALSE)
    backend_check(tab, sim$inter, min_power = 0.4)
    # genes with a main effect only are not called as interactions
    main_only <- tab$id %in% names(sim$main)[sim$main != 0]
    expect_lt(mean(tab$padj[main_only] < 0.05, na.rm = TRUE), 0.1)
    # the numerator contrast inside the pooled model follows main + interaction
    num_tab <- differential_test(fit, c("num\rtrt" = 1, "num\rctrl" = -1), shrink = FALSE)
    truth <- (sim$main + sim$inter)[num_tab$id]
    expect_gt(stats::cor(num_tab$lfc[truth != 0], truth[truth != 0]), 0.9)
  })
})

test_that("a cell of zeros gives a finite, capped fold change in every backend", {
  sim <- backend_sim(genes = 300L, seed = 16L)
  rna <- sim$cells$assay == "rna"
  counts <- sim$counts[, rna]
  counts[1:5, sim$cells$cond[rna] == "trt"] <- 0L
  for (b in intersect(backends_to_test, differential_backends_available())) {
    tab <- differential_test(differential_fit(counts, sim$cells$cond[rna], method = b), c(trt = 1, ctrl = -1), shrink = FALSE)
    z <- tab[match(rownames(counts)[1:5], id)]
    expect_true(all(is.finite(z$lfc) & z$lfc < -3 & abs(z$lfc) < 50), info = b)
    expect_true(all(is.finite(tab$pvalue)), info = b)
  }
})

test_that("backends agree with each other on the same data", {
  avail <- intersect(backends_to_test, differential_backends_available())
  skip_if(length(avail) < 2L, "fewer than two backends installed")
  sim <- backend_sim(seed = 14L)
  rna <- sim$cells$assay == "rna"
  lfc <- vapply(avail, function(b) {
    fit <- differential_fit(sim$counts[, rna], sim$cells$cond[rna], method = b)
    differential_test(fit, c(trt = 1, ctrl = -1), shrink = FALSE)$lfc
  }, numeric(nrow(sim$counts)))
  expect_gt(min(stats::cor(lfc, use = "pairwise.complete.obs")), 0.98)
})

test_that("a study runs end to end with a non-default backend", {
  skip_if_not("edger" %in% differential_backends_available(), "edgeR not installed")
  withr::local_options(RiboCrypt.differential_method = "edger")
  sim <- backend_sim(genes = 400L, reps = 3L, seed = 15L)
  rna <- sim$cells$assay == "rna"
  samples <- data.table::data.table(Run = sim$cells$run, modality = sim$cells$assay, CONDITION = sim$cells$cond,
                                    CELL_LINE = "HEK293", REPLICATE = as.character(sim$cells$rep))
  out <- differential_study_compute(samples, list(rna = sim$counts[, rna], ribo = sim$counts[, !rna]), study = "sim")
  expect_setequal(out$index$measure, c("rna", "ribo", "te"))
  expect_true(all(out$index$tested))
  expect_true(all(grepl("^edger", out$index$fit_type)))
  expect_equal(out$qc$params$method, "edger")
  te <- out$results[measure == "te"]
  truth <- sim$inter[te$id]
  sign_fix <- if (out$index$cmp[1] == "ctrl") -1 else 1
  expect_gt(stats::cor(sign_fix * te$lfc[truth != 0], truth[truth != 0]), 0.85)
  expect_true(all(!is.na(te$class)))
})
