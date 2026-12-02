# Row 2 context bar: species : selection chips (short description) + current gene.

test_that("subset descriptions are short and say how the selection was made", {
  x <- rc_subset(list(HeLa = c("SRR1", "SRR2"), HEK293 = "SRR3"), "Homo sapiens", source = "metadata",
                 recipe = list(filters = list(INHIBITOR = c("CHX", "none")), split = "CELL_LINE"))
  expect_identical(rc_subset_describe(x), "Metadata filter: INHIBITOR = CHX, none; split by CELL_LINE")
  u <- rc_subset_from_selections(list(A = c("SRR1", "SRR2"), B = "SRR3"), "Homo sapiens")
  expect_identical(rc_subset_describe(u), "UMAP selection")
  l <- rc_subset(c("SRR1"), "Homo sapiens", source = "manual", recipe = list(level = "global"))
  expect_identical(rc_subset_describe(l), "Manual selection: lasso on global")
})

test_that("bar model: species, chips in display order, overflow, no selection", {
  x <- rc_subset(stats::setNames(as.list(paste0("SRR", 1:6)), paste0("G", 6:1)), "Mus musculus")
  m <- rc_context_model(NULL, x, max_groups = 4L)
  expect_identical(m$groups$name, paste0("G", 6:3))
  expect_identical(m$more, 2L)
  expect_true(is.na(m$species))
  html <- as.character(rc_context_bar_content(m))
  expect_match(html, "No species selected", fixed = TRUE)
  expect_match(html, "+2 more", fixed = TRUE)
  m0 <- rc_context_model(NULL, NULL)
  expect_identical(m0$groups$name, "All libraries")
  expect_match(m0$description, "Select", fixed = TRUE)
})

test_that("gene labels and gene tabs", {
  expect_identical(rc_context_gene_label("ATF4-ENSG00000128272"), "ATF4")
  expect_identical(rc_context_gene_label("Actb-ENSMUSG00000029580"), "Actb")
  expect_identical(rc_context_gene_label("EFM5-YGR001"), "EFM5")
  expect_null(rc_context_gene_label(""))
  expect_true(all(c("browser", "MegaBrowser") %in% rc_context_gene_tabs()))
  expect_false("home" %in% rc_context_gene_tabs())
})

test_that("server: chips follow v2 state, gene follows the page gene inputs, Edit opens Select", {
  shiny::testServer(function(input, output, session) {
    v2 <- rc_app_v2_state()
    rc_context_bar_server(input, output, session, v2)
  }, {
    v2$subset(rc_subset(list(A = c("SRR1", "SRR2")), "Homo sapiens"))
    session$flushReact()
    expect_match(output$rc_ctx_selection$html, "rc-ctx-chip-n\">2<", fixed = TRUE)
    session$setInputs(`browser_allsamp-gene` = "ATF4-ENSG00000128272")
    expect_identical(v2$gene()$label, "ATF4")
    expect_match(output$rc_ctx_gene$html, "ATF4", fixed = TRUE)
    # P1: only the gene box of the page that is shown counts (hidden pages get their default gene at start) ...
    session$setInputs(navbarID = "gene_card")
    v2$gene(list(id = "ALB-ENSG00000163631", label = "ALB", input = "gene_card-gene"))
    session$setInputs(`browser-gene` = "ATF4-ENSG00000128272")
    expect_identical(v2$gene()$label, "ALB")
    expect_match(output$rc_ctx_gene$html, "ALB", fixed = TRUE)
    # ... and is read again when its tab is shown
    session$setInputs(navbarID = "browser")
    expect_identical(v2$gene()$label, "ATF4")
    session$setInputs(`browser-gene` = "GAPDH-ENSG00000111640")
    expect_identical(v2$gene()$input, "browser-gene")
    expect_identical(v2$gene()$label, "GAPDH")
  })
})

test_that("the gene card shows the gene chip but its box (bare gene ids) is not read by the bar (P1)", {
  expect_true("gene_card" %in% rc_context_gene_tabs())
  expect_false("gene_card-gene" %in% rc_context_gene_inputs())
  expect_match(rc_context_bar_js(), "gene_card", fixed = TRUE)
})

test_that("the app header holds the bar and the search box moved into it", {
  b <- paste(deparse(body(RiboCrypt_app)), collapse = "\n")
  expect_match(b, "header = rc_context_bar_ui(app_search_ui(\"app_search\")", fixed = TRUE)
  expect_false(grepl("nav_item(app_search_ui", b, fixed = TRUE))
})

test_that("navbar menus open above the sticky bar and stale menus are closed (P1)", {
  css <- as.character(rc_header_styling())
  z <- function(rule) as.integer(sub(".*z-index: *([0-9]+).*", "\\1", regmatches(css, regexpr(rule, css))))
  bar <- z("\\.rc-context-bar \\{[^}]*z-index: *[0-9]+")
  expect_gt(z("\\.navbar \\{ position: relative; z-index: *[0-9]+"), bar)
  expect_gt(z("\\.navbar \\.dropdown-menu \\{ z-index: *[0-9]+"), bar)
  js <- rc_context_bar_js()
  expect_match(js, "dropdown-menu.show", fixed = TRUE)
  expect_match(js, "shown.bs.tab", fixed = TRUE)
})

test_that("a gene box with a bare gene id (Ortholog) gives the symbol from the app gene list (P1)", {
  idx <- data.table::data.table(value = c("ENST1", "ENST2", "ENST3"), label = c("XBP1-ENSG00000100219", "XBP1-ENSG00000100219", "ATF4-ENSG00000128272"))
  expect_identical(rc_context_gene_value("ENSG00000100219", idx), list(id = "XBP1-ENSG00000100219", label = "XBP1"))
  expect_identical(rc_context_gene_value("ATF4-ENSG00000128272", idx), list(id = "ATF4-ENSG00000128272", label = "ATF4"))
  expect_identical(rc_context_gene_value("ENSMUSG00000020484", idx)$label, "ENSMUSG00000020484")   # other species: the id as it is
  expect_identical(rc_context_gene_value("ENSG00000100219", NULL)$label, "ENSG00000100219")
  expect_null(rc_context_gene_value("", idx))
  expect_null(rc_context_gene_value("all", idx))   # Motif metaplot: all genes is not a gene
  shiny::testServer(function(input, output, session) {
    v2 <- rc_app_v2_state()
    rc_context_bar_server(input, output, session, v2, gene_index = shiny::reactive(idx))
  }, {
    session$setInputs(navbarID = "ortholog")
    session$setInputs(`ortholog-gene` = "ENSG00000100219")
    expect_identical(v2$gene()$label, "XBP1"); expect_identical(v2$gene()$id, "XBP1-ENSG00000100219")
  })
})
