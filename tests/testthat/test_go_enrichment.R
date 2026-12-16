# GO enrichment panel of the Differential page (go_enrichment_data.R, go_enrichment_module.R)

go_toy_root <- function(collection = "all_samples-Homo_sapiens", study = "PRJTOY-homo_sapiens") {
  root <- withr::local_tempdir(.local_envir = parent.frame())
  d <- file.path(root, collection, "app_products", "go_enrichment"); dir.create(d, recursive = TRUE)
  cid <- "CONDITION:drug_vs_control@none"
  groups <- data.table::data.table(contrast_id = cid,
    axis = c("rna", "rna", "rna", "ribo", "ribo", "ribo", "te", "te", "te", "class", "rot_forwarded"),
    group = c("up", "down", "ranked", "up", "down", "ranked", "up", "down", "ranked", "Translation up", "ranked"),
    analysis = c("ora", "ora", "rank", "ora", "ora", "rank", "ora", "ora", "rank", "ora", "rank"),
    n_group = c(300L, 280L, 9000L, 250L, 240L, 8000L, 120L, 3L, 8000L, 90L, 8000L),
    n_universe = c(9000L, 9000L, 9000L, 8000L, 8000L, 8000L, 8000L, 8000L, 8000L, 8000L, 8000L),
    tested = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE), n_tests = 5000L, id_matched = 0.99,
    min_replicates = 2L, n_sig_terms = c(3L, 2L, 1L, 2L, 1L, 1L, 3L, 0L, 1L, 2L, 1L), n_clusters = 1L)
  row <- function(axis, group, analysis, term, name, padj, rep = TRUE, cluster = 1L, genes = "G1,G2,G3", direction = NA_character_)
    data.table::data.table(contrast_id = cid, axis = axis, group = group, analysis = analysis, ontology = "BP", term_id = term,
                           name = name, set_size = 50L, n_hits = 12L, n_group = 120L, n_universe = 8000L, expected = 3, fold = 4,
                           mean_stat = NA_real_, t = if (analysis == "rank") 3.5 else NA_real_, direction = direction, pvalue = padj / 10,
                           p_hyper = padj / 20, padj = padj, q_contrast = padj * 2, rho = NA_real_, cluster = cluster,
                           representative = rep, genes = genes)
  res <- data.table::rbindlist(list(
    row("te", "up", "ora", "GO:0000001", "cytoplasmic translation", 1e-8, genes = "RPL3,RPL4,RPS6"),
    row("te", "up", "ora", "GO:0000002", "ribosome biogenesis", 1e-6, rep = FALSE, genes = "RPL3,RPL4,NOP56"),
    row("te", "up", "ora", "GO:0000003", "mitochondrial translation", 1e-4, cluster = 2L, genes = "MRPL1,MRPL2,MRPS5"),
    row("rna", "up", "ora", "GO:0000004", "response to unfolded protein", 1e-5, cluster = 3L, genes = "ATF4,DDIT3,HSPA5"),
    row("rna", "down", "ora", "GO:0000005", "cell cycle", 0.1, cluster = 4L, genes = "CDK1,CCNB1,PLK1"),
    row("ribo", "up", "ora", "GO:0000001", "cytoplasmic translation", 1e-3, genes = "RPL3,RPL4,RPS6"),
    row("te", "ranked", "rank", "GO:0000001", "cytoplasmic translation", 1e-4, genes = "RPL3,RPL4,RPS6", direction = "Up"),
    row("class", "Translation up", "ora", "GO:0000006", "tRNA aminoacylation", 1e-3, cluster = 5L, genes = "AARS1,CARS1,DARS1"),
    row("rot_forwarded", "ranked", "rank", "GO:0000007", "extracellular matrix", 1e-3, cluster = 6L, genes = "COL1A1,COL1A2,FN1",
        direction = "Down")))
  fst::write_fst(groups, file.path(d, paste0(study, ".go_groups.fst")))
  fst::write_fst(res, file.path(d, paste0(study, ".go.fst")))
  root
}

go_fake_session_state <- function(session, unlocked) {
  assign("rc_experimental", list(configured = TRUE, unlocked = unlocked), envir = session$userData)
}

test_that("go_enrichment is public (Håkon 2026-12-16): no experimental unlock", {
  expect_false("go_enrichment" %in% rc_experimental_features())
  expect_true(go_enrichment_enabled(NULL))
})

test_that("missing or unreadable products: NULL, never an error", {
  root <- withr::local_tempdir()
  expect_null(go_enrichment_load(file.path(root, "all_samples-Nothing_here"), "PRJNONE-nothing_here", root = NULL))
  d <- file.path(root, "all_samples-Broken_x", "app_products", "go_enrichment"); dir.create(d, recursive = TRUE)
  writeLines("not an fst file", file.path(d, "PRJBAD-broken_x.go_groups.fst"))
  expect_error(go_enrichment_load(file.path(root, "all_samples-Broken_x"), "PRJBAD-broken_x", root = NULL))  # the module catches this
  expect_null(go_enrichment_store_source(NULL, "Nothing here", option = NULL))
})

test_that("group labels, default group (TE up, Ribo-only: Ribo up) and default heatmap columns", {
  root <- go_toy_root()
  p <- go_enrichment_load(file.path(root, "all_samples-Homo_sapiens"), "PRJTOY-homo_sapiens", root = NULL)
  expect_false(is.null(p))
  cid <- "CONDITION:drug_vs_control@none"
  idx <- data.table::data.table(contrast_id = cid, measure = c("rna", "ribo", "te"), n_genes = c(10000L, 9000L, 8500L))
  g <- go_enrichment_groups(p$groups, cid, idx)
  expect_identical(g$column[1:7], go_enrichment_default_columns())
  expect_identical(go_enrichment_default_group(g), "te|up|ora")
  expect_match(g[key == "te|up|ora", label], "^TE up: 120 of 8,000 annotated tested genes")
  expect_match(g[key == "te|down|ora", label], "not tested")
  expect_equal(g[key == "te|up|ora", n_tested], 8500)
  ch <- go_enrichment_group_choices(g)
  expect_identical(names(ch), c("Single measure", "Regulation classes", "Ranked tests"))
  # Ribo-only study: no TE groups
  expect_identical(go_enrichment_default_group(g[!axis %in% c("te", "class")]), "ribo|up|ora")
  expect_identical(go_enrichment_default_columns(), c("RNA up", "RNA down", "Ribo up", "Ribo down", "TE up", "TE down", "TE ranked"))
  expect_identical(go_enrichment_columns(g, FALSE), go_enrichment_default_columns())
  all <- go_enrichment_columns(g, TRUE)
  expect_true(all(c("Translation (TE up)", "RNA ranked", "RNA+Ribo rotated ranked") %in% all))
  expect_identical(all[1:7], go_enrichment_default_columns())
})

test_that("dot data collapses clusters; heatmap default vs all groups", {
  root <- go_toy_root()
  p <- go_enrichment_load(file.path(root, "all_samples-Homo_sapiens"), "PRJTOY-homo_sapiens", root = NULL)
  cid <- "CONDITION:drug_vs_control@none"
  d <- go_enrichment_dot_data(p$results, cid, "te|up|ora")
  expect_equal(nrow(d), 2L)
  expect_true(any(grepl("+1 similar", d$label, fixed = TRUE)))
  expect_identical(d$term_id[nrow(d)], "GO:0000001")     # strongest term on top (last category)
  expect_equal(nrow(go_enrichment_dot_data(p$results, cid, "te|up|ora", collapse = FALSE)), 3L)
  expect_equal(nrow(go_enrichment_dot_data(p$results, cid, "te|down|ora")), 0L)
  h <- go_enrichment_heatmap_data(p$results, cid)
  expect_identical(h$columns, go_enrichment_default_columns())
  expect_false("GO:0000006" %in% h$term_id)              # class group only behind the toggle
  expect_true(all(h$z[, "RNA down"] <= 0 | is.na(h$z[, "RNA down"])))
  expect_gt(h$z["GO:0000001" == h$term_id, "TE up"], 0)
  h2 <- go_enrichment_heatmap_data(p$results, cid, go_enrichment_columns(go_enrichment_groups(p$groups, cid), TRUE))
  expect_true(all(c("GO:0000006", "GO:0000007") %in% h2$term_id))
  expect_lt(h2$z[h2$term_id == "GO:0000007", "RNA+Ribo rotated ranked"], 0)   # set shifted down
  expect_s3_class(go_enrichment_plot_heatmap(h), "plotly")
  expect_s3_class(go_enrichment_plot_dot(d), "plotly")
  expect_s3_class(go_enrichment_plot_dot(d[0]), "plotly")
  one <- plotly::plotly_build(go_enrichment_plot_dot(d[1]))$x$data   # one term: colour stays an array (else plotly ignores the scale)
  expect_true(any(vapply(one, function(t) identical(t$mode, "markers") && inherits(t$marker$color, "AsIs"), logical(1))))
  expect_s3_class(go_enrichment_plot_heatmap(NULL), "plotly")
})

test_that("links: g:Profiler / STRING built, hidden for local collections", {
  l <- go_enrichment_links(c("ATF4", "DDIT3", ""), "hsapiens", "9606")
  expect_match(l[["gprofiler"]], "^https://biit.cs.ut.ee/gprofiler/gost\\?organism=hsapiens&query=ATF4%0ADDIT3")
  expect_match(l[["string"]], "species=9606$")
  expect_true(is.na(go_enrichment_links("ATF4", NA, NA)[["string"]]))
  expect_identical(go_enrichment_gprofiler_organism("Saccharomyces cerevisiae"), "scerevisiae")
  expect_identical(go_enrichment_taxid(c(`organism folder` = "homo_sapiens (taxid 9606)")), "9606")
  expect_identical(go_enrichment_taxid(NULL, "Mus musculus"), "10090")
  expect_true(go_enrichment_is_local("local_pipeline_x"))
  expect_false(go_enrichment_is_local("all_samples-Homo_sapiens"))
  long <- data.table::data.table(measure = c("te", "te", "rna", "ribo", "te"), id = c("t1", "t2", "t1", "t1", "t3"),
                                 gene = c("A", "B", "A", "A", "C"), lfc = c(1, -1, -0.5, 0.5, 2), padj = c(0.01, 0.01, 0.5, 0.5, 0.2),
                                 class = c("Translation", "Translation", NA, NA, NA))
  expect_identical(go_enrichment_group_genes(long, "te", "up"), "A")
  expect_identical(go_enrichment_group_genes(long, "te", "down"), "B")
  expect_identical(go_enrichment_group_genes(long, "class", "Translation up"), "A")
})

test_that("footer names sources, versions, % annotated, test and correction unit", {
  src <- c(`organism folder` = "homo_sapiens (taxid 9606)", `UniProt-GOA reference proteome` = "UP000005640.tsv.gz (UniProt REST stream 2026-12-16)",
           `NCBI gene2go + gene_info` = "2026-12-13 / 2026-12-15 (ftp)", `GO ontology` = "releases/2026-07-26",
           genes = "20446, annotated: 19718 (96.4%)", `annotation file` = "Homo_sapiens.GRCh38.108_ensembl.gtf")
  row <- data.table::data.table(analysis = "ora", n_universe = 8000L, n_tested = 10000, id_matched = 1)
  f <- go_enrichment_footer_text(src, row)
  for (x in c("GO releases/2026-07-26", "UP000005640", "2026-12-13", "19718 (96.4%) of 20446", "80% of 10,000 tested genes",
              "over-representation", "Benjamini-Hochberg per contrast x axis x group x ontology"))
    expect_true(grepl(x, f, fixed = TRUE), info = x)
  expect_match(go_enrichment_footer_text(NULL, row[, analysis := "rank"]), "CAMERA")
  tmp <- withr::local_tempdir()
  dir.create(file.path(tmp, "homo_sapiens"))
  writeLines(c("organism folder: homo_sapiens (taxid 9606)", "GO ontology: releases/2026-07-26"), file.path(tmp, "homo_sapiens", "SOURCE.txt"))
  s <- go_enrichment_store_source(NULL, "Homo sapiens", option = tmp)
  expect_identical(s[["GO ontology"]], "releases/2026-07-26")
})

go_server_args <- function(cid = "CONDITION:drug_vs_control@none", name = "all_samples-Homo_sapiens", results = shiny::reactive(NULL)) {
  list(collection = shiny::reactive(structure(list(), class = "go_fake")), study = shiny::reactive("PRJTOY-homo_sapiens"),
       contrast = shiny::reactive(cid), results = results)
}

go_mock_collection <- function(name = "all_samples-Homo_sapiens", root, env = parent.frame()) {
  local_mocked_bindings(rc_collection_dir = function(df) file.path(root, name), .env = env)
  local_mocked_bindings(organism = function(object) "Homo sapiens", .package = "BiocGenerics", .env = env)
  local_mocked_bindings(name = function(x) name, refFolder = function(x) stop("no reference"), .package = "ORFik", .env = env)
}

test_that("server: public in a locked session (unlock configured, nothing unlocked); default group TE up, toggle, table download", {
  root <- go_toy_root()
  withr::local_options(RiboCrypt.go_enrichment = NULL, RiboCrypt.product_root = NULL, RiboCrypt.go_store = NULL)
  go_mock_collection(root = root)
  unlocked <- shiny::reactiveVal(character())   # dummy unlock state (never a real code): nothing unlocked
  long <- data.table::data.table(measure = "te", id = "t1", gene = "RPL3", lfc = 1, padj = 0.01, class = NA_character_)
  shiny::testServer(go_enrichment_server, args = go_server_args(results = shiny::reactive(function(c, m) long)), {
    go_fake_session_state(session, unlocked)
    session$flushReact()
    expect_true(enabled())
    expect_false(grepl("Custom access", paste(as.character(output$status$html), collapse = ""), fixed = TRUE))
    expect_true(isTRUE(ready()))
    expect_identical(go_enrichment_default_group(groups()), "te|up|ora")
    session$setInputs(group = "te|up|ora", all_terms = FALSE, all_groups = FALSE)
    expect_identical(row()$key, "te|up|ora")
    expect_equal(nrow(dot()), 2L)
    expect_true(nzchar(output$dot))
    expect_true(nzchar(output$heatmap))
    # links shown for a public collection
    expect_match(paste(as.character(output$links$html)), "gprofiler")
    session$setInputs(all_terms = TRUE)
    expect_equal(nrow(dot()), 3L)
    session$setInputs(all_groups = TRUE)
    expect_true(nzchar(output$heatmap))
    expect_equal(nrow(table()), 9L)
    f <- output$download_all
    expect_equal(nrow(data.table::fread(f)), 9L)
    f2 <- output$download
    expect_equal(nrow(data.table::fread(f2)), 9L)
    expect_match(output$footer, "Benjamini-Hochberg")
  })
})

test_that("server: a species without products (or with an unreadable one) shows an empty state, no error", {
  root <- withr::local_tempdir()
  withr::local_options(RiboCrypt.go_enrichment = NULL, RiboCrypt.product_root = NULL, RiboCrypt.go_store = NULL)
  go_mock_collection(root = root)
  shiny::testServer(go_enrichment_server, args = go_server_args(), {
    session$flushReact()
    expect_null(prod())
    expect_false(isTRUE(ready()))
    expect_match(paste(as.character(output$status$html)), "No GO enrichment product for PRJTOY yet", fixed = TRUE)
  })
  d <- file.path(root, "all_samples-Homo_sapiens", "app_products", "go_enrichment"); dir.create(d, recursive = TRUE)
  writeLines("not an fst file", file.path(d, "PRJTOY-homo_sapiens.go_groups.fst"))
  shiny::testServer(go_enrichment_server, args = go_server_args(), {
    session$flushReact()
    expect_null(prod())
    expect_match(paste(as.character(output$status$html)), "No GO enrichment product", fixed = TRUE)
  })
})

test_that("server: links hidden for a local collection", {
  root <- go_toy_root(collection = "local_pipeline_toy")
  withr::local_options(RiboCrypt.go_enrichment = NULL, RiboCrypt.product_root = NULL, RiboCrypt.go_store = NULL)
  go_mock_collection(name = "local_pipeline_toy", root = root)
  long <- data.table::data.table(measure = "te", id = "t1", gene = "RPL3", lfc = 1, padj = 0.01, class = NA_character_)
  shiny::testServer(go_enrichment_server, args = go_server_args(results = shiny::reactive(function(c, m) long)), {
    session$setInputs(group = "te|up|ora")
    expect_true(isTRUE(ready()))
    expect_null(output$links$html %||% NULL)
    expect_false(any(grepl("gprofiler|string-db", as.character(unlist(output$links)), ignore.case = TRUE)))
  })
})

test_that("staged products of the GO build are read through options(RiboCrypt.go_enrichment)", {
  staging <- path.expand("~/shared_workspace/open_workspace/claude-megafst/go_enrichment_20261216/staging")
  f <- file.path(staging, "all_samples-Homo_sapiens", "app_products", "go_enrichment", "PRJNA381596-homo_sapiens.go_groups.fst")
  skip_if_not(file.exists(f), "staged GO products not available")
  withr::local_options(RiboCrypt.go_enrichment = staging)
  p <- go_enrichment_load("/nonexistent/all_samples-Homo_sapiens", "PRJNA381596-homo_sapiens")
  expect_false(is.null(p))
  cid <- p$groups$contrast_id[1]
  g <- go_enrichment_groups(p$groups, cid)
  expect_identical(go_enrichment_default_group(g), "te|up|ora")
  d <- go_enrichment_dot_data(p$results, cid, "te|up|ora")
  expect_gt(nrow(d), 0L); expect_lte(nrow(d), 15L)
  h <- go_enrichment_heatmap_data(p$results, cid)
  expect_identical(h$columns, go_enrichment_default_columns())
  expect_gt(length(h$term_id), 3L)
})
