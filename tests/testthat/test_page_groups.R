# Phase 4: Single locus (Tracks | Heatmap) and Meta-loci (3 views) as views of one page; removed legacy pages
library(testthat)

test_that("page groups: every view belongs to one group, the first view is the navbar entry", {
  g <- rc_page_groups()
  expect_setequal(names(g), c("locus", "metaloci"))
  expect_identical(unname(g$locus$views), c("browser", "MegaBrowser"))
  expect_identical(unname(g$metaloci$views), c("metalocus", "stop_atlas", "tis_atlas"))
  views <- unlist(lapply(g, function(x) unname(x$views)))
  expect_false(anyDuplicated(views) > 0)
  for (x in g) expect_setequal(names(x$help), unname(x$views))
  expect_identical(rc_page_group_of("MegaBrowser"), "locus")
  expect_identical(rc_page_group_of("tis_atlas"), "metaloci")
  expect_null(rc_page_group_of("global"))
  expect_null(rc_page_group_of(NULL))
})

test_that("group switch marks the current view and links every view by tab value", {
  html <- as.character(rc_page_group_switch_ui("locus", "MegaBrowser"))
  expect_match(html, 'data-rc-tab="browser"', fixed = TRUE)
  expect_match(html, 'class="rc-pg-item active"[^>]*data-rc-tab="MegaBrowser"')
  expect_match(html, "Plot mode", fixed = TRUE)
  tab <- shiny::tabPanel("Tracks", value = "browser", shiny::div("body"))
  m <- rc_page_group_member(tab, "locus")
  expect_identical(m$attribs$title, "Tracks / Heatmap")  # the entry inside the "Single locus" menu (Håkon 2026-12-08)
  expect_identical(m$attribs[["data-value"]], "browser")  # label only: the tab value stays
  expect_identical(rc_page_groups()$locus$label, "Single locus")
  mm <- rc_page_group_member(shiny::tabPanel("Landmarks", value = "metalocus"), "metaloci")
  expect_identical(mm$attribs$title, "Meta-loci")  # groups without an entry label keep the page label
  expect_match(as.character(m$children[[1]]), "rc-pg-bar", fixed = TRUE)
  m2 <- rc_page_group_member(shiny::tabPanel("Heatmap", value = "MegaBrowser"), "locus")
  expect_identical(m2$attribs$title, "Heatmap")
  withr::with_options(list(RiboCrypt.page_groups = FALSE), {
    expect_identical(rc_page_group_member(tab, "locus"), tab)
    expect_null(rc_page_group_assets())
  })
})

test_that("assets hide the non-entry views in the navbar and know each view's entry", {
  html <- paste(as.character(rc_page_group_assets()), collapse = "\n")
  for (v in c("MegaBrowser", "stop_atlas", "tis_atlas"))
    expect_match(html, sprintf('#navbarID a[data-value="%s"]', v), fixed = TRUE)
  expect_false(grepl('[data-value="browser"]', html, fixed = TRUE))
  expect_match(html, '"tis_atlas":"metalocus"', fixed = TRUE)
  expect_match(html, '"MegaBrowser":"browser"', fixed = TRUE)
})

test_that("mode switch keeps the locus: Heatmap gets a request, Tracks follows, same locus does nothing", {
  atf4 <- list(gene = "ATF4-ENSG00000128272", tx = "ENST00000337304")
  expect_identical(rc_locus_mode_sync_action("browser", "MegaBrowser", atf4), "request")
  expect_identical(rc_locus_mode_sync_action("MegaBrowser", "browser", atf4), "follow")
  expect_identical(rc_locus_mode_sync_action("MegaBrowser", "browser", atf4, target = atf4, drawn = TRUE), "none")
  # same inputs but nothing drawn yet: draw it
  expect_identical(rc_locus_mode_sync_action("MegaBrowser", "browser", atf4, target = atf4, drawn = FALSE), "follow")
  expect_identical(rc_locus_mode_sync_action("browser", "global", atf4), "none")
  expect_identical(rc_locus_mode_sync_action("global", "browser", atf4), "none")
  expect_identical(rc_locus_mode_sync_action("browser", "MegaBrowser", NULL), "none")
})

test_that("locus of a mode is read from its gene / isoform inputs", {
  input <- list(`browser-gene` = "ATF4-ENSG00000128272", `browser-tx` = "ENST00000337304", `browser_allsamp-gene` = "")
  expect_identical(rc_locus_mode_locus(input, "browser"), list(gene = "ATF4-ENSG00000128272", tx = "ENST00000337304"))
  expect_null(rc_locus_mode_locus(input, "MegaBrowser"))
})

test_that("gene resolution across annotations (label, transcript, bare gene id, symbol)", {
  idx <- data.table::data.table(value = c("ENST00000337304", "ENST00000404241", "ENST00000216037"),
                                label = c("ATF4-ENSG00000128272", "ATF4-ENSG00000128272", "XBP1-ENSG00000100219"))
  expect_identical(locus_resolve_gene(list(id = "ATF4-ENSG00000128272"), idx)$tx, "ENST00000337304")
  expect_identical(locus_resolve_gene(list(id = "ATF4-ENSG00000128272", tx = "ENST00000404241"), idx)$tx, "ENST00000404241")
  expect_identical(locus_resolve_gene("ENST00000216037", idx)$gene, "XBP1-ENSG00000100219")
  expect_identical(locus_resolve_gene("ENSG00000100219", idx)$gene, "XBP1-ENSG00000100219")
  expect_identical(locus_resolve_gene("atf4", idx)$gene, "ATF4-ENSG00000128272")
  expect_null(locus_resolve_gene("NOPE", idx))
  expect_true(locus_valid("ATF4-ENSG00000128272", "ENST00000404241", idx))
  expect_false(locus_valid("ATF4-ENSG00000128272", "ENST00000216037", idx))
})

test_that("removed legacy pages and the Showcase tab redirect somewhere sensible", {
  expect_identical(rc_legacy_tab("Motif metaplot"), "metalocus")
  expect_identical(rc_legacy_tab("Codon dwell time"), "codon_atlas")
  expect_identical(rc_legacy_tab("showcase"), "tutorial")
  expect_identical(rc_legacy_tab("locus"), "browser")
  expect_identical(rc_legacy_tab(getPageFromURL(url = "#Motif%20metaplot")), "metalocus")
  for (gone in c("heatmap_ui", "heatmap_server", "codon_ui", "codon_server", "DEG_ui", "DEG_server", "analysis_server"))
    expect_false(exists(gone, envir = asNamespace("RiboCrypt"), inherits = FALSE), info = gone)
  expect_identical(names(analysis_ui("Analysis", NULL, c(), NULL, NULL)), "translation")
  expect_false(any(c("Motif metaplot", "Codon dwell time") %in% names(rc_context_gene_inputs())))
})

test_that("Showcase is a section of the Tutorial; the tutorial's Showcase link scrolls in the page", {
  html <- as.character(tutorial_ui("tutorial", showcase = showcase_section_ui("showcase")))
  expect_match(html, 'id="rc-showcase"', fixed = TRUE)
  expect_match(html, 'id="showcase-cards"', fixed = TRUE)
  expect_match(html, "rc-showcase", fixed = TRUE)
  expect_false(grepl("rc-showcase", as.character(tutorial_ui("tutorial")), fixed = TRUE))
  t <- tutorial_v2_html()
  expect_false(grepl('href="#showcase"', t, fixed = TRUE))
  expect_match(t, 'data-rc-scroll="showcase"', fixed = TRUE)
})

test_that("the page's Copy link row joins the switch row; phone labels are short", {
  tab <- rc_with_share_link(shiny::tabPanel("Meta-loci", value = "metalocus", shiny::div("body")), "share_meta_loci")
  m <- rc_page_group_member(tab, "metaloci")
  expect_length(m$children, 2L)  # bar (with the share row) + body
  html <- as.character(m$children[[1]])
  expect_match(html, "rc-pg-bar", fixed = TRUE)
  expect_match(html, "rc-share-row", fixed = TRUE)
  expect_match(html, '<span class="rc-pg-short">Stop codons</span>', fixed = TRUE)
})
