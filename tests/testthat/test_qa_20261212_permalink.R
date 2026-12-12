context("QA 2026-12-12: share links capture the effective view")
library(RiboCrypt)

# Current views of the levels inside a test session (same wiring as rc_share_link_servers())
qa_views_server <- function(input, output, session) {
  st <- rc_app_v2_state()
  session$userData$state <- st
  session$userData$views <- rc_level_current_views(input, st)
}

test_that("view settings round-trip through the share link and unknown ones are refused", {
  r <- rc_view_request("global", tab = "Differential",
                       settings = list(dstudy = "GSE275336", dcontrast = "KD_4EHP_vs_control", dview = "2d", dmeasures = "rna,disome"))
  url <- app_share_link_url(r, collection = "all_samples-Homo_sapiens")
  expect_match(url, "dstudy=GSE275336", fixed = TRUE)
  expect_match(url, "dmeasures=rna%2Cdisome", fixed = TRUE)
  back <- app_share_link_parse(url)$request
  expect_equal(back$settings, r$settings)
  expect_equal(rc_view_request_setting(back, "dcontrast"), "KD_4EHP_vs_control")
  expect_null(rc_view_request_setting(back, "scale"))
  expect_error(rc_view_request("global", settings = list(bogus = "x")), "Unknown view settings")
  # no settings: the request is unchanged (old links and tests)
  expect_null(rc_view_request("global")$settings)
  expect_null(rc_view_request("global", settings = list(scale = ""))$settings)
})

test_that("QA-02: the Differential link names study, contrast, plot and measures", {
  expect_equal(rc_differential_share_settings("study", "GSE1", "c1", "2d", "rna", "disome", "ribo"),
               list(dstudy = "GSE1", dcontrast = "c1", dview = "2d", dmeasures = "rna,disome"))
  expect_equal(rc_differential_share_settings("study", "GSE1", "c1", "volcano", "rna")$dmeasures, "rna")
  expect_equal(rc_differential_share_settings("groups", "GSE1", "c1", "2d", "rna"), list())
  expect_equal(differential_url_measures("rna,disome"), c("rna", "disome"))
  expect_null(differential_url_measures(NULL))
  shiny::testServer(qa_views_server, {
    session$setInputs(`global-tabs` = "Differential", `global-de-source` = "study", `global-de-study` = "GSE275336",
                      `global-de-contrast` = "KD_4EHP", `global-de-view` = "2d", `global-de-mx` = "rna", `global-de-my` = "disome")
    r <- session$userData$views$global()
    expect_equal(r$tab, "Differential")
    q <- rc_view_request_to_query(r)
    expect_equal(unname(q[c("dstudy", "dcontrast", "dview", "dmeasures")]), c("GSE275336", "KD_4EHP", "2d", "rna,disome"))
    session$setInputs(`global-tabs` = "Library metrics")
    expect_null(session$userData$views$global()$settings)
  })
})

test_that("QA-08: the Heatmap link keeps a non-default minimum reads per library", {
  expect_equal(megabrowser_share_settings(1000), list(min_reads = "1000"))
  expect_equal(megabrowser_share_settings(100), list())
  expect_equal(megabrowser_share_settings(NULL), list())
  r <- rc_view_request("single_locus", locus = "ENST1", settings = megabrowser_share_settings(1000))
  back <- app_share_link_parse(app_share_link_url(r))$request
  expect_identical(megabrowser_request_min_reads(back), 1000)
  expect_null(megabrowser_request_min_reads(rc_view_request("single_locus", locus = "ENST1")))
  shiny::testServer(qa_views_server, {
    session$setInputs(`browser_allsamp-tx` = "ENST1", `browser_allsamp-min_count` = 1000)
    expect_match(app_share_link_url(session$userData$views$single_locus()), "min_reads=1000", fixed = TRUE)
  })
})

test_that("QA-13: the stop codon link keeps the Absolute pause scale", {
  expect_equal(stop_atlas_share_settings("pause"), list(scale = "absolute"))
  expect_equal(stop_atlas_share_settings("pause_rel"), list())
  r <- app_share_link_parse(app_share_link_url(rc_view_request("stop_atlas", settings = stop_atlas_share_settings("pause"))))$request
  expect_equal(stop_atlas_request_scale(r), "pause")
  expect_equal(stop_atlas_request_scale(rc_view_request("stop_atlas", settings = list(scale = "relative"))), "pause_rel")
  expect_null(stop_atlas_request_scale(rc_view_request("stop_atlas")))
  expect_null(stop_atlas_request_scale(rc_view_request("tis_atlas", settings = list(scale = "absolute"))))
  # module wiring: test_stop_atlas.R (module server test)
  # the app's Copy link reads the module's view once the page was opened
  shiny::testServer(qa_views_server, {
    st <- session$userData$state
    expect_null(session$userData$views$stop_atlas()$settings)
    st$views$stop_atlas <- rc_view_request("stop_atlas", settings = list(scale = "absolute"))
    expect_equal(session$userData$views$stop_atlas()$settings$scale, "absolute")
  })
})

test_that("QA-18: the Meta-loci link names the open chart and replay selects it", {
  shiny::testServer(qa_views_server, {
    session$setInputs(`metalocus-source` = "stored", `metalocus-motif` = "TTS", `metalocus-tabs` = "Merged per group")
    r <- session$userData$views$meta_loci()
    expect_equal(r$tab, "Merged per group")
    back <- app_share_link_parse(app_share_link_url(r))$request
    expect_equal(back$tab, "Merged per group"); expect_equal(back$locus_set$id, "TTS")
    expect_equal(rc_view_request_apply_tab(back, session), "metalocus-tabs")
    session$setInputs(`metalocus-tabs` = "Libraries")
    expect_null(session$userData$views$meta_loci()$tab)
  })
})

test_that("QA-12: a QC Read lengths link opens Read lengths, without the Library tab's run", {
  shiny::testServer(qa_views_server, {
    session$setInputs(`qc-tabs` = "library", `qc-run` = "ERR2812352")
    expect_equal(session$userData$views$qc()$run, "ERR2812352")
    session$setInputs(`qc-tabs` = "readlengths")
    r <- session$userData$views$qc()
    expect_null(r$run); expect_equal(r$tab, "readlengths")
    back <- app_share_link_parse(app_share_link_url(r, collection = "all_samples-Homo_sapiens"))$request
    expect_equal(qc_request_target(back)$tab, "readlengths")
  })
  expect_equal(qc_request_target(rc_view_request("qc", run = "SRR1"))$tab, "library")
  expect_equal(qc_request_target(rc_view_request("qc"))$tab, "collection")
})

test_that("QA-11: a translon Card without pep ID is shared by its coordinates and reopens", {
  coords <- "2L:66603-66612:+;2L:66676-66686:+"
  x <- data.table::data.table(ID = c("", "PEP1"), coordinates = c(coords, "2L:1-9:+"), gene = c("dbr", "g2"))
  expect_equal(translon_share_id(x[1]), coords)
  expect_equal(translon_share_id(x[2]), "PEP1")
  expect_null(translon_share_id(NULL))
  r <- rc_view_request("translons", organism = "Drosophila melanogaster", translon = translon_share_id(x[1]))
  back <- app_share_link_parse(app_share_link_url(r))$request
  expect_equal(back$translon, coords)
  expect_equal(translon_request_row(x, back$translon)$gene, "dbr")
  # a table without an ID column is still addressed by coordinates
  expect_equal(translon_request_row(x[, !"ID"], coords)$gene, "dbr")
  expect_null(translon_request_row(x, NA_character_))
})

test_that("QA-19: codon atlas site travels in the request", {
  expect_equal(codon_atlas_share_settings("P"), list(site = "P"))
  expect_equal(codon_atlas_share_settings(NULL), list())
  r <- rc_view_request("codon_atlas", run = "ERR2812352", settings = codon_atlas_share_settings("P"))
  expect_match(app_share_link_url(r, collection = "all_samples-Homo_sapiens"),
               "level=codon_atlas&run=ERR2812352&site=P&collection=all_samples-Homo_sapiens", fixed = TRUE)
})

test_that("QA-05/06/07: the header names a plot-local Tracks subset next to the selection", {
  liver <- rc_subset(list(liver = paste0("SRR", 1:3)), "Homo sapiens", label = "liver")
  sel <- rc_subset(list(liver = paste0("SRR", 1:3), brain = paste0("SRR", 4:5)), "Homo sapiens", label = "liver + brain")
  # 05: link replay, no selection in the header
  m <- rc_context_model(NULL, NULL, shown = liver)
  expect_equal(m$local$n, 3L)
  expect_match(m$description, "Plot shows 'liver' (3 libraries), not the selection. Selection: No selection", fixed = TRUE)
  html <- as.character(rc_context_bar_content(m))
  expect_match(html, "rc-ctx-chip-local"); expect_match(html, "Plot: liver")
  # 06: QC -> Tracks single run while liver + brain is selected
  run <- rc_subset(list(ERR2812352 = "ERR2812352"), "Homo sapiens", label = "ERR2812352")
  expect_match(rc_context_model(NULL, sel, shown = run)$description, "Plot shows 'ERR2812352' (1 library)", fixed = TRUE)
  # the plot shows the selection: no local chip
  expect_null(rc_context_model(NULL, sel, shown = sel)$local)
  expect_null(rc_context_model(NULL, sel)$local)
  # 07: another species is named
  yeast <- rc_subset(list(SRR1049093 = "SRR1049093"), "Saccharomyces cerevisiae", label = "SRR1049093")
  expect_equal(rc_context_local_scope(yeast, NULL, "Homo sapiens")$organism, "Saccharomyces cerevisiae")
  expect_null(rc_context_local_scope(run, NULL, "Homo sapiens")$organism)
  # 07: the address bar names the locus drawn and the run's species
  r <- rc_view_request("single_locus", yeast, locus = "ATF4-ENSG00000128272", target = "browser")
  q <- browser_request_shown_query(r, "YEL009C")
  expect_match(q, "locus=YEL009C", fixed = TRUE)
  expect_match(q, "collection=all_samples-Saccharomyces_cerevisiae", fixed = TRUE)
  expect_false(grepl("ATF4", q))
  expect_equal(app_share_link_parse(q)$request$subset$groups, yeast$groups)
  expect_null(browser_request_shown_query(r, ""))
})

test_that("QA-05/06: Tracks publishes the subset it draws to the app state", {
  shown <- shiny::reactiveVal(NULL); sel <- shiny::reactiveVal(NULL); req <- shiny::reactiveVal(NULL)
  liver <- rc_subset(list(liver = c("SRR1", "SRR2")), "Homo sapiens", label = "liver")
  shiny::testServer(function(input, output, session) {
    browser_selection_server(input, session, list(subset = sel, collection = shiny::reactive(NULL), request = req, shown = shown),
                             df = shiny::reactive(NULL), all_exp = NULL, gene_name_list = shiny::reactive(NULL), rv = shiny::reactiveValues())
  }, {
    sel(liver); session$flushReact()
    expect_identical(shown()$hash, liver$hash)
  })
})
