context("app search box: classify, resolve, suggest")
library(RiboCrypt)

genes <- data.table::data.table(
  value = c("ENST00000337304", "ENST00000396680", "ENST00000216037", "ENST00000000001"),
  label = c("ATF4-ENSG00000128272", "ATF4-ENSG00000128272", "XBP1-ENSG00000100219", "ENSG00000999999"))
meta <- data.table::data.table(Run = c("SRR1049093", "SRR5090936"), study_accession = c("PRJNA231536", "GSE91068"),
                               BioProject = c("PRJNA231536", "PRJNA356775"),
                               ScientificName = "Saccharomyces cerevisiae")
new_levels <- function() all(c("translons", "qc", "data") %in% rc_view_levels())

test_that("classifier recognises Runs, studies, translons, Ensembl ids and symbols", {
  expect_equal(app_search_classify(" srr1049093 ")[c("type", "value")], list(type = "run", value = "SRR1049093"))
  expect_equal(app_search_classify("ERR12345")$type, "run")
  expect_equal(app_search_classify("gse91068")$kind, "geo")
  expect_equal(app_search_classify("PRJNA231536")$kind, "bioproject")
  expect_equal(app_search_classify("PRJEB1234")$kind, "bioproject")
  expect_equal(app_search_classify("SRP033885")$kind, "sra")
  expect_equal(app_search_classify("TC123")$type, "translon")
  expect_equal(app_search_classify("t42")$value, "T42")
  expect_equal(app_search_classify("ENSG00000128272.12")[c("type", "value")], list(type = "ensembl", value = "ENSG00000128272"))
  expect_equal(app_search_classify("ENSMUST00000012345")$type, "ensembl")
  expect_equal(app_search_classify("ATF4")$type, "gene")
  expect_equal(app_search_classify("YAL001C")$type, "gene")
  expect_equal(app_search_classify("")$type, "empty")
  expect_equal(app_search_classify(NULL)$type, "empty")
  expect_equal(app_search_classify("<script>")$type, "invalid")
})

test_that("gene matches: exact symbol / gene id / transcript first, one row per gene", {
  m <- app_search_gene_matches("atf4", genes)
  expect_equal(nrow(m), 1L); expect_true(m$exact); expect_equal(m$value, "ENST00000337304")
  expect_equal(app_search_gene_matches("ENSG00000100219", genes)$value, "ENST00000216037")
  expect_equal(app_search_gene_matches("ENST00000396680.3", genes)$label, "ATF4-ENSG00000128272")
  expect_equal(app_search_gene_matches("ENSG00000999999", genes)$symbol, "")
  p <- app_search_gene_matches("XB", genes); expect_false(p$exact)
  expect_equal(nrow(app_search_gene_matches("A", genes)), 0L)  # one letter: no prefix search
  expect_equal(nrow(app_search_gene_matches("ATF4", NULL)), 0L)
  prepared <- app_search_gene_table(genes)
  expect_identical(app_search_gene_table(prepared), prepared)
  expect_equal(app_search_gene_matches("atf4", prepared)$value, "ENST00000337304")
  expect_equal(colnames(app_search_gene_matches("atf4", prepared)), c("value", "label", "symbol", "gene_id", "exact"))
})

test_that("gene query opens the gene card at the gene's first transcript (phase 4), off switch: track view", {
  res <- app_search_request("ATF4", genes, meta, "Homo sapiens")
  expect_s3_class(res$request, "rc_view_request")
  expect_equal(res$request$level, "gene_card")
  expect_equal(res$request$locus$id, "ENST00000337304")
  expect_identical(rc_view_request_tab(res$request), "gene_card")
  withr::with_options(list(RiboCrypt.search_gene_target = "single_locus"), {
    res2 <- app_search_request("ATF4", genes, meta, "Homo sapiens")
    expect_equal(res2$request$level, "single_locus"); expect_equal(res2$request$target, "browser")
    expect_equal(app_search_type_info("gene")$target, "Single locus")
  })
  expect_match(app_search_request("NOPE1", genes, meta, "Homo sapiens")$message, "not found in Homo sapiens")
  expect_match(app_search_request("XB", genes)$message, "not found")  # prefix only: no jump
  expect_match(app_search_request("ATF4", NULL)$message, "Open a collection")
  expect_null(app_search_request("", genes)$request)
  expect_match(app_search_request("a b", genes)$message, "Not a gene")
})

test_that("Run, study and translon queries become QC / Data / Translons requests", {
  skip_if_not(new_levels(), "rc_view_request levels translons / qc / data not wired yet (integrator patch)")
  r <- app_search_request("srr1049093", genes, meta)$request
  expect_equal(r$level, "qc"); expect_equal(r$run, "SRR1049093"); expect_equal(r$organism, "Saccharomyces cerevisiae")
  s <- app_search_request("GSE91068", genes, meta)$request
  expect_equal(s$level, "data"); expect_equal(s$study, "GSE91068")
  expect_equal(app_search_request("PRJNA356775", genes, meta)$request$study, "PRJNA356775")
  expect_equal(app_search_request("PRJNA999", genes, meta, experiments = "PRJNA999-homo_sapiens")$request$level, "data")
  t <- app_search_request("TC12", genes, meta, "Homo sapiens")$request
  expect_equal(t$level, "translons"); expect_equal(t$translon, "TC12"); expect_equal(t$organism, "Homo sapiens")
})

test_that("unknown Runs and studies give a message, not a request", {
  expect_match(app_search_request("SRR0000001", genes, meta)$message, "not in this app")
  expect_match(app_search_request("GSE1", genes, meta)$message, "not in this app")
})

test_that("suggestions: genes by prefix, Runs and studies from metadata", {
  s <- app_search_suggestions("AT", genes, meta)
  expect_equal(s$type, "gene"); expect_equal(s$label, "ATF4 (ENSG00000128272)")
  expect_equal(app_search_suggestions("SRR50", genes, meta)$value, "SRR5090936")
  st <- app_search_suggestions("PRJNA", genes, meta)
  expect_setequal(st$value, c("PRJNA231536", "PRJNA356775"))
  expect_equal(app_search_suggestions("TC9", genes, meta)$type, "translon")
  expect_equal(nrow(app_search_suggestions("A", genes, meta)), 0L)
  expect_equal(nrow(app_search_suggestions("<<", genes, meta)), 0L)
})

test_that("UI and server: submit emits the request; suggestions carry type badges and target pages", {
  html <- as.character(app_search_ui("search"))
  expect_match(html, "search-query", fixed = TRUE)
  expect_match(html, "search-submit", fixed = TRUE)
  expect_match(html, 'placeholder="Gene, translon, study or Run"', fixed = TRUE)
  shiny::testServer(app_search_server, args = list(all_exp = data.table::data.table(name = "x"), metadata = meta,
                                                  gene_index = shiny::reactive(genes)), {
    session$setInputs(submit = "XBP1")
    r <- session$returned$view_request()
    expect_equal(r$locus$id, "ENST00000216037")
    session$setInputs(submit = list(q = "ENST00000337304", inst = "home", n = 1))
    expect_equal(session$returned$view_request()$locus$id, "ENST00000337304")
    expect_null(session$returned$miss())
    session$setInputs(typed = list(q = "AT", inst = "bar", n = 2))
    it <- session$returned$suggestions()
    expect_length(it, 1L)
    expect_equal(it[[1]][c("type", "badge", "target", "label")],
                 list(type = "gene", badge = "Gene", target = "Gene card", label = "ATF4 (ENSG00000128272)"))
  })
})

test_that("a miss gives inline help with examples and no request (phase 3, T7)", {
  m <- app_search_miss("nonsense123", "Gene 'nonsense123' not found in Homo sapiens.")
  expect_equal(m$text, "Nothing found for 'nonsense123'.")
  expect_true(all(c("ATF4", "pep1", "PRJNA727298", "SRR14421803") %in% m$examples))
  shiny::testServer(app_search_server, args = list(all_exp = data.table::data.table(name = "x"), metadata = meta,
                                                  gene_index = shiny::reactive(genes)), {
    session$setInputs(submit = list(q = "nonsense123", inst = "bar", n = 1))
    expect_null(session$returned$view_request())
    expect_match(session$returned$miss()$text, "Nothing found for 'nonsense123'")
    expect_match(session$returned$miss()$reason, "not found")
    # a Run miss is reported as a Run miss, not as a gene miss
    session$setInputs(submit = list(q = "SRR0000001", inst = "bar", n = 2))
    expect_match(session$returned$miss()$reason, "Run SRR0000001 is not in this app")
    session$setInputs(submit = list(q = "XBP1", inst = "bar", n = 3))
    expect_null(session$returned$miss())
  })
})

test_that("type badges and targets for every result type", {
  info <- app_search_type_info()
  expect_equal(info$badge, c("Gene", "Translon", "Study", "Run"))
  expect_equal(info$target, c("Gene card", "Translons", "Data", "QC"))
  it <- app_search_suggestion_items(app_search_suggestions("SRR50", genes, meta))
  expect_equal(it[[1]]$badge, "Run"); expect_equal(it[[1]]$label, "SRR5090936"); expect_equal(it[[1]]$target, "QC")
  expect_equal(app_search_suggestion_items(app_search_suggestions("PRJNA", genes, meta))[[1]]$badge, "Study")
  expect_equal(app_search_suggestion_items(app_search_suggestions("pep1", genes, meta))[[1]]$badge, "Translon")
  expect_length(app_search_suggestion_items(NULL), 0L)
})

test_that("client: select on focus, clear after a jump, '/' focus, Esc clear, one shared implementation", {
  js <- app_search_js()
  expect_match(js, "q.select()", fixed = TRUE)
  expect_match(js, "m.kind === 'done'", fixed = TRUE)
  expect_match(js, "e.key !== '/'", fixed = TRUE)
  expect_match(js, "e.key === 'Escape') { q.value = ''", fixed = TRUE)
  expect_match(js, "if (window.rcAppSearch) return;", fixed = TRUE)
  # two placements, one module: different DOM ids, same Shiny inputs
  bar <- as.character(app_search_ui("app_search")); home <- as.character(app_search_ui("app_search", instance = "home"))
  expect_match(bar, 'id="app_search-query"', fixed = TRUE)
  expect_match(home, 'id="app_search-query_home"', fixed = TRUE)
  expect_false(grepl('id="app_search-query"', home, fixed = TRUE))
  for (h in c(bar, home)) expect_match(h, '"submit":"app_search-submit"', fixed = TRUE)
})

test_that("app_search_gene_table is built once per gene list and process (app-level memo), same value as the direct build", {
  rc_app_memo_clear("search_genes")
  n <- 3000L
  gi <- data.table::data.table(value = paste0("ENST", seq_len(n), ".1"), label = paste0("G", seq_len(n), "-ENSG", seq_len(n)))
  a <- app_search_gene_table(gi)
  expect_identical(a, app_search_gene_table_build(gi))
  expect_length(get("search_genes", envir = .rc_app_memo), 1L)
  expect_identical(app_search_gene_table(data.table::copy(gi)), a)   # equal content: same entry
  expect_length(get("search_genes", envir = .rc_app_memo), 1L)
  gi2 <- data.table::copy(gi); gi2$label[1] <- "X-ENSG1"
  expect_identical(app_search_gene_table(gi2)$symbol[1], "X")
  expect_length(get("search_genes", envir = .rc_app_memo), 2L)
  rc_app_memo_clear("search_genes")
})
