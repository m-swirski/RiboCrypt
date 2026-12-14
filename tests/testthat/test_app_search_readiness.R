# QA 2026-12-14 #15: the search box states its scope and index readiness; a query typed or submitted while the
# collection's gene index is loading waits for it (no premature "not found"), Run search covers all species.

meta <- data.table::data.table(Run = c("SRR14421803", "SRR1", "ERR2812352"),
                               BioProject = c("PRJNA727298", "PRJNA1", "PRJEB1"),
                               ScientificName = c("Homo sapiens", "Homo sapiens", "Mus musculus"))
gene_tab <- data.table::data.table(value = c("ENST00000337304", "ENST00000216037"),
                                label = c("ATF4-ENSG00000128272", "XBP1-ENSG00000100219"))

test_that("scope text names run/study species coverage and the gene collection", {
  sc <- RiboCrypt:::app_search_scope(meta, "Homo sapiens", genes_ready = TRUE)
  expect_true(sc$runs_ready)
  expect_match(sc$text, "Runs and studies: all 2 species (3 runs)", fixed = TRUE)
  expect_match(sc$text, "Genes: Homo sapiens", fixed = TRUE)
  expect_match(RiboCrypt:::app_search_scope(meta, "Homo sapiens", FALSE)$genes, "(loading)", fixed = TRUE)
  expect_match(RiboCrypt:::app_search_scope(meta, NULL, FALSE)$genes, "^open a collection")
  expect_false(RiboCrypt:::app_search_scope(NULL)$runs_ready)
  # loading text only for gene queries while the gene index loads; never for Runs (metadata is held from start)
  loading <- RiboCrypt:::app_search_scope(meta, "Homo sapiens", FALSE)
  expect_equal(RiboCrypt:::app_search_loading_text("ATF4", loading), "Loading gene index (scope: Homo sapiens)…")
  expect_null(RiboCrypt:::app_search_loading_text("SRR14421803", loading))
  expect_null(RiboCrypt:::app_search_loading_text("ERR28", loading))  # partial accession (classified as gene-like)
  expect_null(RiboCrypt:::app_search_loading_text("ATF4", sc))
  expect_null(RiboCrypt:::app_search_loading_text("ATF4", RiboCrypt:::app_search_scope(meta, NULL, FALSE)))
})

test_that("server: ready message with scope; Run resolves across species while genes load; gene query waits", {
  gi <- shiny::reactiveVal(NULL)
  shiny::testServer(RiboCrypt:::app_search_server,
                    args = list(all_exp = data.table::data.table(name = "x"), metadata = meta, gene_index = gi,
                                collection = shiny::reactive("all_samples-Homo_sapiens")), {
    session$flushReact()
    expect_equal(session$returned$last_reply()$kind, "ready")
    expect_match(session$returned$last_reply()$scope, "Genes: Homo sapiens (loading)", fixed = TRUE)
    # a Run (other species) while the gene list is still loading: suggestion + QC request at once
    session$setInputs(typed = list(q = "ERR28", inst = "bar", n = 1))
    expect_equal(session$returned$suggestions()[[1]]$value, "ERR2812352")
    expect_equal(session$returned$suggestions()[[1]]$target, "QC")
    last <- session$returned$last_reply()
    expect_equal(last$kind, "suggest")
    expect_match(last$scope, "all 2 species", fixed = TRUE)
    session$setInputs(submit = list(q = "SRR14421803", inst = "bar", n = 2))
    expect_equal(session$returned$view_request()$run, "SRR14421803")
    # gene query while loading: status row, no miss
    session$setInputs(submit = list(q = "XBP1", inst = "home", n = 3))
    expect_null(session$returned$miss())
    last <- session$returned$last_reply()
    expect_equal(last$kind, "loading")
    expect_match(last$text, "Loading gene index (scope: Homo sapiens)", fixed = TRUE)
    expect_equal(session$returned$pending()$q, "XBP1")
    # index arrives: the waiting submit is resolved
    gi(gene_tab); session$flushReact()
    expect_null(session$returned$pending())
    expect_equal(session$returned$view_request()$locus$id, "ENST00000216037")
    expect_equal(session$returned$last_reply()$kind, "done")
  })
})

test_that("server: a typed gene query waiting for the index gets its suggestions when it arrives", {
  gi <- shiny::reactiveVal(NULL)
  shiny::testServer(RiboCrypt:::app_search_server,
                    args = list(all_exp = data.table::data.table(name = "x"), metadata = meta, gene_index = gi,
                                collection = shiny::reactive("all_samples-Homo_sapiens")), {
    session$setInputs(typed = list(q = "AT", inst = "bar", n = 1))
    expect_length(session$returned$suggestions(), 0L)
    expect_equal(session$returned$pending()$kind, "typed")
    gi(gene_tab); session$flushReact()
    expect_equal(session$returned$suggestions()[[1]]$label, "ATF4 (ENSG00000128272)")
  })
})

test_that("client: loading status before the server's first answer, re-send on ready, scope row, keyboard items", {
  js <- RiboCrypt:::app_search_js()
  expect_match(js, "Loading run index (scope: all species)", fixed = TRUE)
  expect_match(js, "m.kind === 'ready'", fixed = TRUE)
  expect_match(js, "m.kind === 'loading'", fixed = TRUE)
  expect_match(js, "rc-search-scope", fixed = TRUE)
  # status / scope rows are not .dropdown-item buttons: ArrowDown still lands on the first result
  expect_match(js, "querySelector('.dropdown-item')", fixed = TRUE)
  expect_false(grepl("class=\\\"dropdown-item rc-search-loading", js, fixed = TRUE))
  expect_match(js, "rc-search-loading dropdown-item-text", fixed = TRUE)
})
