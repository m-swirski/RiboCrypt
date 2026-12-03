# Phase 3 polish (P1): menu labels, folded phone navbar, landing page, species picker, Copy link button, Export menus

app_body <- function() paste(deparse(body(RiboCrypt_app), width.cutoff = 500L), collapse = "\n")

test_that("menu labels follow the naming contract; tab values (old links) are unchanged", {
  tab_of <- function(ui) { h <- as.character(ui); list(value = sub('.*data-value="([^"]*)".*', "\\1", h), html = h) }
  opts <- c(default_experiment = "e", default_gene = "g", default_experiment_meta = "e", default_gene_meta = "g")
  tracks <- browser_ui_shared("browser", opts, title = "Tracks", value = "browser")
  expect_identical(tracks$attribs$title, "Tracks")
  expect_identical(tracks$attribs[["data-value"]], "browser")
  # the helper keeps title = value when no value is given (Select > Browse)
  expect_identical(browser_ui_shared("x", opts, title = "Browse")$attribs[["data-value"]], "Browse")
  b <- paste(deparse(body(browser_ui), width.cutoff = 500L), collapse = "\n")
  expect_match(b, 'title = "Tracks"', fixed = TRUE); expect_match(b, 'value = "browser"', fixed = TRUE)
  m <- paste(deparse(body(browser_allsamp_ui), width.cutoff = 500L), collapse = "\n")
  expect_match(m, 'title = "Heatmap", value = "MegaBrowser", icon = icon("table-cells")', fixed = TRUE)
  g <- gene_card_ui("gene_card")
  expect_identical(g$attribs$title, "Gene"); expect_identical(g$attribs[["data-value"]], "gene_card")
  o <- ortholog_ui("ortholog")
  expect_identical(o$attribs[["data-value"]], "ortholog"); expect_match(paste(unlist(o$attribs), collapse = " "), "code-branch", fixed = TRUE)
  # every level still maps to an existing tab value
  expect_identical(rc_level_tabs()[["single_locus"]], "MegaBrowser")
  # Select > Browse removed (2026-12-03): track requests open Single locus > Tracks
  expect_identical(rc_view_request_tab(rc_view_request("single_locus", locus = "x", target = "browser")), "browser")
})

test_that("phones: the navbar folds into a toggle and closes after a choice; the bar is compact", {
  expect_match(app_body(), "collapsible = TRUE", fixed = TRUE)
  js <- rc_context_bar_js()
  expect_match(js, "navbar-collapse.show", fixed = TRUE)
  expect_match(js, "bootstrap.Collapse", fixed = TRUE)
  css <- as.character(rc_header_styling())
  expect_match(css, "@media (max-width: 768px)", fixed = TRUE)
  expect_match(css, ".navbar .navbar-brand img { height: 40px; }", fixed = TRUE)
})

test_that("landing: only the bare address goes to Home", {
  expect_true(rc_landing_is_root("", ""))
  expect_true(rc_landing_is_root("?", "#"))
  expect_true(rc_landing_is_root(NULL, NULL))
  expect_false(rc_landing_is_root("", "#browser"))
  expect_false(rc_landing_is_root("?dff=all_merged-Homo_sapiens&gene=ATF4", ""))
  expect_false(rc_landing_is_root("?level=qc", ""))
  expect_false(rc_landing_is_root("?collection=all_samples-Homo_sapiens", ""))
  js <- as.character(htmltools::renderTags(rc_landing_script(TRUE))$head)
  expect_match(js, "#home", fixed = TRUE); expect_match(js, "replaceState", fixed = TRUE)
  expect_match(js, "l.hash.replace(/^#/, '') === '' && l.search.replace(/^\\?/, '') === ''", fixed = TRUE)
  expect_null(rc_landing_script(FALSE))   # no Home page: nothing changes
  expect_match(app_body(), "rc_landing_script(home_enabled)", fixed = TRUE)
  expect_identical(formals(RiboCrypt_app)$init_tab_focus, "browser")  # static default tab: classic links unchanged
})

test_that("Select: species names in the collection picker, value unchanged; filter link is a button", {
  expect_identical(rc_collection_species_label(c("all_samples-Homo_sapiens", "all_samples-Saccharomyces_cerevisiae", "PRJNA1-homo_sapiens")),
                   c("Homo sapiens", "Saccharomyces cerevisiae", "PRJNA1-homo_sapiens"))
  r <- rc_collection_select_render(c("all_samples-Homo_sapiens", "all_samples-Mus_musculus"), c(5386L, 4303L))
  expect_s3_class(r, "AsIs")
  expect_match(r, '"all_samples-Homo_sapiens":5386', fixed = TRUE)
  expect_match(r, "replace(/^all_samples-/, '')", fixed = TRUE)
  expect_match(rc_collection_select_render("a", NULL), "var counts = {}", fixed = TRUE)
  sel <- as.character(experiment_input_select("all_samples-Homo_sapiens", shiny::NS("s"), c(default_experiment_meta = "all_samples-Homo_sapiens"),
                                              "default_experiment_meta", label = "Species", render = r))
  expect_match(sel, 'value="all_samples-Homo_sapiens" selected', fixed = TRUE)
  expect_match(sel, "render", fixed = TRUE)
  expect_false(grepl("render", as.character(experiment_input_select("e", shiny::NS("s"), c(default_experiment = "e"))), fixed = TRUE))
  link <- as.character(rc_selection_copy_link("m-recipe_link"))
  expect_match(link, "<button", fixed = TRUE); expect_match(link, "Copy link", fixed = TRUE)
  expect_match(link, 'class="visually-hidden"', fixed = TRUE)
  expect_match(link, 'id="m-recipe_link"', fixed = TRUE)
  expect_match(link, "navigator.clipboard", fixed = TRUE)
  expect_false(grepl("Copy link: ", as.character(rc_selection_panel_ui("p", shiny::div())), fixed = TRUE))
})

test_that("Export menu (label Download) on the gene card and the codon atlas", {
  expect_match(as.character(rc_export_ui("x")), "Download", fixed = TRUE)
  g <- as.character(gene_card_ui("gene_card"))
  expect_match(g, 'id="gene_card-export-csv"', fixed = TRUE); expect_match(g, 'id="gene_card-export-png"', fixed = TRUE)
  ca <- as.character(codon_atlas_ui("codon_atlas"))
  expect_match(ca, 'id="codon_atlas-export-csv"', fixed = TRUE); expect_match(ca, 'id="codon_atlas-export-methods"', fixed = TRUE)
  expect_false(grepl("Download the shown table (csv)", ca, fixed = TRUE))   # one download control per page
})
