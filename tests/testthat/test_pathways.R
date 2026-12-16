# Pathways page (R/pathways_data.R, R/pathways_module.R) on synthetic products in the massiveNGSpipe layout.

pw_toy_scores <- function(n_study = 4L, per = 6L) {
  set.seed(3)
  n <- n_study * per
  s <- data.table::data.table(Run = sprintf("SRR%04d", seq_len(n)), study = rep(paste0("PRJ", seq_len(n_study)), each = per),
                              libtype = "RFP", cds_reads = 1e6, elongation = TRUE, low_depth = FALSE, eligible = TRUE, fig6_set = TRUE,
                              n_study = per)
  for (m in c("RP", "ISR")) for (t in c("abs", "rel", "ctr", "fig6")) data.table::set(s, j = paste0(t, "_", m), value = stats::rnorm(n))
  s[, rel_ISR := seq_len(.N) / .N]          # ISR rel = rank order, easy to check
  s[]
}

pw_toy_atlas <- function() {
  sp <- c("Homo sapiens", "Mus musculus", "Escherichia coli")
  a <- data.table::CJ(sp = sp, module = c("RP", "ISR"), sorted = FALSE)
  a[, `:=`(clade = c(Homo = "Mammals", Mus = "Mammals", Escherichia = "Bacteria")[sub(" .*", "", sp)],
           label = ifelse(module == "RP", "Ribosomal proteins", "ISR (ATF4 targets)"),
           group = ifelse(module == "RP", "Translation machinery", "Stress response"),
           state = c("significant", "significant", "significant", "underpowered", "significant", "absent"),
           evaluated = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE), coverage = c(1, 1, 0.9, 0.8, 0.2, NA), n_genes = c(80L, 8L, 78L, 7L, 26L, NA),
           n_st = c(100L, 50L, 60L, 2L, 20L, NA), excess = c(0.3, 0.5, 0.25, 0.01, 0.25, NA), p_emp = c(0.001, 0.001, 0.001, 0.4, 0.001, NA),
           null_sd = 0.01, power = NA_real_, libs = 100L, studies = 10L, absent_reason = c(NA, NA, NA, NA, NA, "no eIF2 kinases"))]
  a[]
}

pw_toy_root <- function(env = parent.frame()) {
  root <- withr::local_tempdir(.local_envir = env)
  d <- file.path(root, "collections", "all_samples-Homo_sapiens", "app_products"); dir.create(d, recursive = TRUE)
  fst::write_fst(pw_toy_scores(), file.path(d, "library_geneset_scores.fst"))
  fst::write_fst(data.frame(sp = "Homo sapiens", module = c("RP", "ISR"), label = c("Ribosomal proteins", "ISR (ATF4 targets)"),
                            null_mean = 0.01, evaluated = TRUE), file.path(d, "pathway_coupling.fst"))
  fst::write_fst(data.frame(sp = "Homo sapiens", module = "ISR", gene = c("g1", "g2"), symbol = c("ATF4", "DDIT3"), hgene = c("g1", "g2"),
                            identity = 100, type = "self", mean_log2cpm = 5, r_loo = c(0.2, 0.4)), file.path(d, "pathway_members.fst"))
  fst::write_fst(data.frame(gene = c("g1", "g2", "g3", "g4"), symbol = c("ATF4", "DDIT3", "ASNS", "TRIB3"), mean_log2cpm = 4,
                            r_ISR = c(0.2, 0.4, 0.5, 0.1), r_RP = 0), file.path(d, "pathway_gene_coupling.fst"))
  fst::write_fst(data.frame(sp = "Homo sapiens", study = c("PRJ1", "PRJ2"), n = 6L, module = "ISR", k = 2L, rho_bar = c(0.1, 0.3)),
                 file.path(d, "pathway_per_study.fst"))
  fst::write_fst(data.frame(sp = "Homo sapiens", libs = 24L, studies = 4L, pass = TRUE), file.path(d, "pathway_filter.fst"))
  fst::write_fst(pw_toy_atlas(), file.path(root, "pathway_atlas.fst"))
  root
}

test_that("products are found in the staging layout and loaded", {
  root <- pw_toy_root()
  p <- pathways_load(NULL, "all_samples-Homo_sapiens", root = root)
  expect_equal(nrow(p$scores), 24L)
  expect_identical(pathways_score_modules(p$scores), c("RP", "ISR"))
  expect_null(pathways_load(NULL, "all_samples-Mus_musculus", root = root))
  expect_identical(pathways_atlas_file(NULL, root = root, option = NULL), file.path(root, "pathway_atlas.fst"))
})

test_that("rules: percent thresholds, AND, scope, elongation filter", {
  s <- pw_toy_scores()
  r <- pathways_rule_apply(s, list(list(module = "ISR", type = "rel", op = "top", value = 25)))
  expect_equal(sum(r$match), 6L)
  expect_true(all(r[(match), Run] %in% utils::tail(s$Run, 6)))
  r2 <- pathways_rule_apply(s, list(list(module = "ISR", type = "rel", op = "above", value = 0.5),
                                    list(module = "ISR", type = "rel", op = "below", value = 0.75)))
  expect_equal(r2[(match), Run], s[rel_ISR > 0.5 & rel_ISR < 0.75, Run])
  r3 <- pathways_rule_apply(s, list(list(module = "ISR", type = "rel", op = "top", value = 50)), scope = s$Run[1:12])
  expect_equal(nrow(r3), 12L); expect_equal(sum(r3$match), 6L)
  s2 <- data.table::copy(s)[1, elongation := FALSE]
  expect_equal(nrow(pathways_rule_apply(s2, list(list(module = "ISR", type = "rel", op = "top", value = 10)))), 23L)
  expect_error(pathways_rule_apply(s, list(list(module = "XYZ", type = "rel", op = "top", value = 10))), "Unknown score")
})

test_that("rule groups: within-study mode keeps only studies with both sides", {
  s <- pw_toy_scores()
  r <- pathways_rule_apply(s, list(list(module = "ISR", type = "rel", op = "top", value = 25)))   # all in PRJ4
  expect_identical(names(pathways_rule_groups(r, "match", "x")), "x")
  g2 <- pathways_rule_groups(r, "match_rest", "x")
  expect_identical(names(g2), c("x", "Other libraries")); expect_equal(lengths(g2), c(x = 6L, `Other libraries` = 18L))
  expect_length(pathways_rule_groups(r, "within_study", "x"), 0L)   # PRJ4 has no "other" library
  r$match[c(1, 2, 7, 8)] <- TRUE; r$match[19:24] <- FALSE
  g3 <- pathways_rule_groups(r, "within_study", "x")
  expect_equal(unname(lengths(g3)), c(4L, 8L))
  pv <- pathways_rule_preview(r, data.frame(Run = s$Run, CONDITION = rep(c("stress", "ctrl", "ctrl"), 8)))
  expect_equal(pv$n, 4L); expect_equal(pv$studies, 2L)
})

test_that("compare: per-study difference of medians, between-study fallback", {
  s <- pw_toy_scores()
  g <- data.table::data.table(Run = s$Run, group = factor(rep(c("a", "b"), 12)))
  s[, rel_RP := ifelse(g$group == "b", 1, 0)]
  res <- pathways_compare(s, g, "a", "b", "rel")
  expect_equal(res[module == "RP", diff], 1)
  expect_equal(res[module == "RP", n_studies], 4L)
  expect_false(res[module == "RP", between])
  g2 <- data.table::data.table(Run = s$Run, group = factor(ifelse(s$study %in% c("PRJ1", "PRJ2"), "a", "b")))
  res2 <- pathways_compare(s, g2, "a", "b", "rel")
  expect_true(all(res2$between)); expect_true(all(res2$n_studies == 0L))
  expect_s3_class(pathways_compare_plot(res, c(RP = "Ribosomal proteins", ISR = "ISR"), "a", "b"), "plotly")
  expect_s3_class(pathways_group_plot(s, g, "RP"), "plotly")
})

test_that("atlas grid: columns in Fig. 6 order, species in tree order, plot builds with click keys", {
  a <- pw_toy_atlas()
  g <- pathways_atlas_grid(a)
  expect_identical(g$modules$module, c("RP", "ISR"))
  expect_identical(g$species[1], "Homo sapiens")
  expect_identical(utils::tail(g$species, 1), "Escherichia coli")
  # every species has its own row (top = first species); regression: `sp` inside a[...] is the column
  expect_equal(g$cells[, data.table::uniqueN(y), by = sp]$V1, rep(1L, 3))
  expect_equal(g$cells[sp == "Homo sapiens", unique(y)], 3L)
  expect_equal(g$cells[sp == "Escherichia coli", unique(y)], 1L)
  expect_identical(pathways_relabel(c("ER_UPR", "RP"), c("ER chaperones / UPR", "Ribosomal proteins")), c("ER stress (UPR)", "Ribosomal proteins"))
  p <- plotly::plotly_build(pathways_atlas_plot(a, active = "Homo sapiens"))
  cds <- unlist(lapply(p$x$data, `[[`, "customdata"))
  expect_true("Homo sapiens|ISR" %in% cds)
  expect_true(any(vapply(p$x$data, function(t) identical(t$marker$symbol, "line-ew-open"), logical(1))))
})

test_that("cell detail ranks members and lists coupled non-members", {
  root <- pw_toy_root()
  p <- pathways_load(NULL, "all_samples-Homo_sapiens", root = root)
  d <- pathways_cell_detail(p, "ISR")
  expect_identical(d$members$symbol, c("DDIT3", "ATF4"))
  expect_identical(d$partners$symbol[1], "ASNS")
  expect_equal(d$studies$study[1], "PRJ2")
})

test_that("pathway is a subset source", {
  x <- rc_subset(list(a = "SRR1"), "Homo sapiens", source = "pathway")
  expect_identical(x$source, "pathway")
  expect_identical(rc_subset_source_label("pathway"), "Pathway rule")
  expect_true("pathways" %in% rc_experimental_features())
})

test_that("server: locked without unlock (no data read); unlocked builds a subset from a rule", {
  root <- pw_toy_root()
  withr::local_options(RiboCrypt.pathways = root)
  local_mocked_bindings(rc_collection_dir = function(df) NULL)
  fake <- structure(list(), class = "pw_fake")
  local_mocked_bindings(organism = function(object) "Homo sapiens", .package = "BiocGenerics")
  local_mocked_bindings(name = function(x) "all_samples-Homo_sapiens", .package = "ORFik")
  reads <- 0L
  real_read <- pathways_read
  local_mocked_bindings(pathways_read = function(path) { reads <<- reads + 1L; real_read(path) })
  # dummy unlock state (never a real code): configured, nothing unlocked
  unlocked <- shiny::reactiveVal(character())
  shiny::testServer(pathways_server, args = list(collection = shiny::reactive(fake)), {
    ud <- session$userData; assign("rc_experimental", list(configured = TRUE, unlocked = unlocked), envir = ud)
    session$flushReact()
    expect_false(isTRUE(enabled()))
    lock <- paste(as.character(output$status$html))
    expect_match(lock, "Pathways is an experimental feature", fixed = TRUE)
    expect_match(lock, "unlock it with the collaborator access code on Home", fixed = TRUE)
    expect_false(grepl("Fig|paper|unpublished", lock))
    expect_error(prod()); expect_error(atlas())                # req() stops: nothing loaded
    expect_identical(reads, 0L)
    # unlock in this session only (feature list as after a correct code)
    unlocked(rc_experimental_features())
    session$flushReact()
    expect_true(enabled())
    session$setInputs(mod1 = "ISR", type1 = "rel", op1 = "top", val1 = 25, use2 = FALSE, use3 = FALSE,
                      scope = "all", mode = "match_rest", elong = TRUE)
    session$elapse(500)
    expect_gt(reads, 0L)
    expect_equal(sum(rule()$match), 6L)
    session$setInputs(apply = 1)
    out <- session$returned$subset_out()
    expect_s3_class(out, "rc_subset")
    expect_identical(out$source, "pathway")
    expect_match(rc_subset_describe(out), "^Pathway rule: ISR")
    expect_equal(unname(lengths(out$groups[out$order])), c(6L, 18L))
  })
})

test_that("pathways_enabled has no public override", {
  withr::local_options(RiboCrypt.pathways_public = TRUE)
  expect_false(pathways_enabled(NULL))
})

test_that("a version-1 library_geneset_scores file (score_TOP / score_ISR only) is not a pathway product", {
  root <- withr::local_tempdir()
  d <- file.path(root, "all_samples-Homo_sapiens", "app_products"); dir.create(d, recursive = TRUE)
  fst::write_fst(data.frame(Run = c("a", "b"), score_TOP = 1:2, score_ISR = 2:1), file.path(d, "library_geneset_scores.fst"))
  expect_null(pathways_load(file.path(root, "all_samples-Homo_sapiens"), "all_samples-Homo_sapiens", root = NULL))
  expect_identical(pathways_score_types()[[1]], "rel")
})

test_that("pathways_module_labels is a named vector when no modules are loaded", {
  l <- RiboCrypt:::pathways_module_labels(NULL)
  expect_identical(length(l), 0L)
  expect_false(is.null(names(l)))
  expect_silent(stats::setNames(names(l), unname(l)))
})
