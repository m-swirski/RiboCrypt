# Differential tab: static UI contract (workflow spec T13, naming contract) and summary helpers
test_that("the Differential tab holds the study-contrast module and no Welch gene button", {
  html <- as.character(global_ui("global"))
  expect_match(html, 'data-value="Library metrics"', fixed = TRUE)
  expect_match(html, 'data-value="Differential"', fixed = TRUE)
  expect_match(html, 'id="global-de-plot"', fixed = TRUE)
  expect_match(html, 'id="global-groups_ui"', fixed = TRUE)
  expect_false(grepl("global-run_genes", html, fixed = TRUE))
  expect_false(grepl("Welch", html, fixed = TRUE))
  # naming contract: Update plot, Selection groups, Download
  expect_match(html, "Update plot", fixed = TRUE)
  expect_match(html, "Selection groups", fixed = TRUE)
  expect_false(grepl("Subset groups", html, fixed = TRUE))
  # views and the options drawer
  for (v in c("volcano", "ma", "2d", "3d")) expect_match(html, sprintf('value="%s"', v), fixed = TRUE)
  expect_match(html, "rc-page-settings", fixed = TRUE)
  expect_match(html, "Samples and model", fixed = TRUE)
})

test_that("the old Differential expression entry redirects to the Global page", {
  expect_identical(rc_legacy_tab("Differential expression"), "global")
  expect_identical(rc_legacy_tab("DEG"), "global")
})

test_that("summary line states arms, tests and missing replicates, per backend", {
  rows <- data.table::data.table(measure = c("rna", "te", "disome"), kind = c("modality", "ratio", "modality"), n_cmp = c(3L, 3L, 1L), n_ref = c(3L, 2L, 2L),
                                 tested = c(TRUE, TRUE, FALSE), n_genes = c(12000L, 9000L, 8000L), n_sig = c(250L, 40L, NA), design = "~0 + group",
                                 batch = FALSE, fit_type = "edger4:edger4", stat_scale = c(1.02, 1.9, NA), note = c("", "", "no replicates"))
  txt <- as.character(shiny::tagList(differential_summary_tags(rows)))
  expect_match(txt, "3 vs 3 libraries", fixed = TRUE)
  expect_match(txt, "250 of 12,000 genes at FDR 5%", fixed = TRUE)
  expect_match(txt, "no replicates: effect sizes only, no p-values", fixed = TRUE)
  expect_match(txt, "Test statistic scale of TE is 1.90", fixed = TRUE)
  expect_match(txt, "Model: edgeR QL, quasi-likelihood F test; design ~0 + group", fixed = TRUE)
  expect_match(txt, "interaction tests", fixed = TRUE)
  expect_false(grepl("Wald", txt, fixed = TRUE))
  # default backend with few replicates: the caution is about power, not about the FDR (DE_METHOD.md)
  expect_match(txt, "2 replicates in the smaller group: the FDR of this test held in simulations", fixed = TRUE)
  expect_match(txt, "ratio (TE) changes", fixed = TRUE)
  expect_false(grepl("optimistic", txt, fixed = TRUE))
  note <- differential_small_n_note(rows[measure == "rna"])
  expect_identical(note$attribs$`data-kind`, "power")
  expect_match(as.character(note), "3 replicates in the smaller group", fixed = TRUE)
  expect_null(differential_small_n_note(data.table::copy(rows)[, `:=`(n_cmp = 5L, n_ref = 6L)]))
  # the DESeq2 backend keeps its own caution (optimistic Wald test), also in the summary line
  d2 <- data.table::copy(rows)[, fit_type := "deseq2:parametric"]
  txt2 <- as.character(shiny::tagList(differential_summary_tags(d2)))
  expect_match(txt2, "Model: DESeq2 Wald, Wald test; design ~0 + group", fixed = TRUE)
  expect_match(txt2, "Fewer than 4 replicates per group: the DESeq2 interaction (ratio) test is optimistic", fixed = TRUE)
  expect_identical(differential_small_n_note(d2[measure == "rna"])$attribs$`data-kind`, "fdr")
  expect_match(as.character(differential_small_n_note(d2[measure == "rna"])), "the DESeq2 Wald test is optimistic", fixed = TRUE)
  # a contrast without a model names no backend
  expect_match(as.character(shiny::tagList(differential_summary_tags(data.table::copy(rows[measure == "disome"])[, `:=`(fit_type = "none", design = "none (no replicates: effect sizes only, no p-values)")]))),
               "No model (no replicates", fixed = TRUE)
})

test_that("the Method tab describes the active backend", {
  ed <- as.character(differential_method_text("edger4"))
  expect_match(ed, "quasi-likelihood F test", fixed = TRUE)
  expect_match(ed, "glmQLFit(robust = TRUE, legacy = FALSE)", fixed = TRUE)
  expect_match(ed, "Benjamini-Hochberg FDR over the genes passing the count filter", fixed = TRUE)
  expect_match(ed, "prior count of 0.125", fixed = TRUE)
  expect_match(ed, "batch", fixed = TRUE)
  expect_match(ed, "~ 0 + assay:group", fixed = TRUE)
  expect_match(ed, "never shrunken", fixed = TRUE)
  expect_false(grepl("independent filtering|local dispersion trend", ed))
  de <- as.character(differential_method_text("deseq2"))
  expect_match(de, "Wald test", fixed = TRUE)
  expect_match(de, "independent filtering", fixed = TRUE)
  expect_match(de, "optimistic", fixed = TRUE)
  # no claim beyond the evidence: the permutation result is stated with its exceptions, and the replicate caveat is there
  expect_match(ed, "5 and 853 genes", fixed = TRUE)
  expect_match(ed, "replicates that are not comparable", fixed = TRUE)
  expect_false(grepl(" [,.;)]", gsub("<[^>]+>", "", ed)))   # no space before punctuation
  # the page shows the default's text
  expect_match(as.character(differential_ui("de")), "edgeR (version 4) quasi-likelihood", fixed = TRUE)
  for (m in differential_methods()) expect_true(all(nzchar(unlist(differential_method_info(m)))))
})

test_that("selection groups that share no study: explained, across-study model offered with its caveat", {
  tab <- data.table::data.table(Run = sprintf("R%d", 1:8), group = rep(c("a", "b"), each = 4), study = rep(c("S1", "S2"), each = 4))
  st <- differential_pair_state(tab, "a", "b", within = TRUE)
  expect_identical(st$mode, "blocked")
  expect_identical(c(st$n_shared, st$n_within, st$n_ref, st$n_cmp), c(0L, 0L, 4L, 4L))
  ui <- as.character(differential_pair_state_ui(st, shiny::NS("x")))
  expect_match(ui, "No study holds both groups", fixed = TRUE)
  expect_match(ui, 'id="x-g_across"', fixed = TRUE)
  expect_match(ui, "Compare across studies (~ group)", fixed = TRUE)
  expect_match(ui, "confounded", fixed = TRUE)
  expect_match(ui, "not independent replicates", fixed = TRUE)
  ac <- differential_pair_state(tab, "a", "b", within = TRUE, across = TRUE)
  expect_identical(ac$mode, "across"); expect_true(ac$forced)
  expect_match(as.character(differential_pair_state_ui(ac, shiny::NS("x"))), "Back to the within-study model", fixed = TRUE)
  # groups inside shared studies: the within-study model, no offer
  tab2 <- data.table::copy(tab)[, study := rep(c("S1", "S2"), 4)]
  w <- differential_pair_state(tab2, "a", "b", within = TRUE)
  expect_identical(c(w$mode, w$n_shared, w$n_within), c("within", "2", "8"))
  expect_false(grepl("g_across", as.character(differential_pair_state_ui(w, shiny::NS("x"))), fixed = TRUE))
  expect_identical(differential_pair_state(tab2, "a", "b", within = FALSE)$mode, "across")
  expect_identical(differential_custom_note(list(confounded = TRUE, note = "study could not be used"), ac),
                   "across studies, ~ group: group and study confounded, p-values not reliable")
})

test_that("a clicked gene is written in the gene-box value format of the context bar", {
  values <- data.table::data.table(tx = c("ENST1", "ENST2", "ENST3"), gene_id = c("ENSG00000128272", "ENSG00000000002", NA),
                                   symbol = c("ATF4", NA, "X"))
  v <- differential_gene_value("ENST1", "ATF4", values)
  expect_identical(v, "ATF4-ENSG00000128272")
  expect_identical(rc_context_gene_label(v), "ATF4")
  expect_identical(differential_gene_value("ENST2", "ENSG00000000002", values), "ENSG00000000002")  # no symbol: bare gene id
  expect_identical(differential_gene_value("ENST3", "X", values), "ENST3")                            # no gene id: transcript
  expect_identical(differential_gene_value("ENST9", "Y", values), "ENST9")
  expect_identical(differential_gene_value("ENST1", "ATF4", values[0]), "ENST1")
})

test_that("the Differential views carry the Download menu and the fairness badge slot", {
  html <- as.character(differential_ui("global-de"))
  expect_match(html, 'id="global-de-export-csv"', fixed = TRUE)
  expect_match(html, 'id="global-de-export_qc-csv"', fixed = TRUE)
  expect_match(html, 'id="global-de-disp_note"', fixed = TRUE)
})

test_that("badge of a live custom contrast and of a precomputed table", {
  live <- as.character(rc_product_badge(list(id = "differential_custom", source = "live", status = "custom", reason = "custom contrast",
                                             built_at = NA, path = NA, seconds = NA_real_)))
  expect_match(live, "computed live: custom contrast", fixed = TRUE)
  pre <- as.character(rc_product_badge(list(id = "differential_index", key = "s", source = "precomputed", status = "hit", reason = "",
                                            built_at = "2026-12-01 23:59:00 UTC", path = "x", seconds = 0.01)))
  expect_match(pre, "precomputed 2026-12-01", fixed = TRUE)
})

test_that("study select update always carries a value (no client error when there are no studies)", {
  expect_identical(differential_selected_one(NULL, character()), "")
  expect_identical(differential_selected_one("x", character()), "")
  expect_identical(differential_selected_one(NULL, c(`Study A` = "a", `Study B` = "b")), "a")
  expect_identical(differential_selected_one("b", c(`Study A` = "a", `Study B` = "b")), "b")
  expect_identical(differential_selected_one("zz", list(Group = c("a", "b"))), "a")
})
