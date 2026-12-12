# QA round 3 (2026-12-12, live report on d2a44bc)

test_that("QA3-01: result permalinks without a subset say scope=all and block the saved-selection restore", {
  r <- rc_view_request("codon_atlas", NULL, tab = "positions")
  url <- app_share_link_url(r, collection = "all_samples-Homo_sapiens", explicit_scope = TRUE)
  expect_match(url, "scope=all", fixed = TRUE)
  q <- shiny::parseQueryString(sub("^[^?]*\\?", "", url))
  expect_true(rc_select_restore_url_has_selection(q))
  expect_false(rc_select_restore_allowed(0L, url_selection = rc_select_restore_url_has_selection(q), first = TRUE))
  # the CSV "# view" / methods link is a result link too
  prov <- rc_export_provenance(page = "Codon atlas", collection = "all_samples-Homo_sapiens", request = r)
  expect_match(rc_export_link(prov)$url, "scope=all", fixed = TRUE)
  # a link with a subset carries the subset, not scope
  s <- rc_subset(list(A = c("SRR1", "SRR2")), organism = "Homo sapiens", label = "A")
  rs <- rc_view_request("codon_atlas", s)
  expect_false(grepl("scope=", app_share_link_url(rs, explicit_scope = TRUE), fixed = TRUE))
  # address-bar URLs (ordinary entry) stay resumable
  expect_false(grepl("scope=", app_share_link_url(r, collection = "x"), fixed = TRUE))
  # the link still opens the same view
  back <- app_share_link_parse(url)
  expect_identical(back$request$tab, "positions")
  expect_null(back$request$subset)
})

test_that("QA3-02: Positions exports describe the A-anchored joint model, whatever the site selector says", {
  sp <- codon_atlas_export_sentence("positions", "P"); sa <- codon_atlas_export_sentence("positions", "A")
  expect_identical(sp, sa)
  expect_match(sp, "relative to the A site", fixed = TRUE)
  expect_false(grepl("ribosome P site", sp, fixed = TRUE))
  expect_match(codon_atlas_export_sentence("code", "P"), "ribosome P site", fixed = TRUE)
  expect_identical(codon_atlas_export_filename("Homo sapiens", "positions", "P"),
                   codon_atlas_export_filename("Homo sapiens", "positions", "A"))
  expect_identical(codon_atlas_export_filename("Homo sapiens", "code", "P"), "RC_codon_atlas_homo_sapiens_code_P")
})

test_that("QA3-03: the codon CSV header separates the model n (eligibility, exclusions) from the scope totals", {
  sel <- data.table::data.table(Run = paste0("R", 1:6), group = factor("all"), study = c("S1", "S1", "S2", "S3", "S3", "S4"),
                                quality = c("ok", "ok", "ok", "register", "low_depth", "ok"),
                                elongation = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE))
  sel[, used := quality == "ok" & elongation]
  ex <- codon_atlas_export_counts(codon_atlas_selection_counts(sel), TRUE)
  expect_identical(ex[["libraries_in_model"]], "3")
  expect_identical(ex[["studies_in_model"]], "2")
  expect_match(ex[["excluded"]], "1 P-site register flag", fixed = TRUE)
  expect_match(ex[["excluded"]], "1 not elongating", fixed = TRUE)
  expect_match(ex[["eligibility"]], "elongating ribosomes only", fixed = TRUE)
  prov <- rc_export_provenance(page = "Codon atlas", collection = "all_samples-Homo_sapiens", n_libraries = 6753L, n_studies = 665L,
                               sentence = codon_atlas_export_sentence("positions", "A"), extra = ex)
  head <- rc_export_csv_header(prov)
  expect_true("# libraries: 6753" %in% head)
  expect_true("# libraries_in_model: 3" %in% head)
  expect_true("# studies_in_model: 2" %in% head)
  f <- tempfile(fileext = ".csv")
  rc_export_write_csv(data.frame(codon = "AAA", position = 0L), f, prov)
  p <- attr(rc_export_read_csv(f), "provenance")
  expect_identical(p[["libraries_in_model"]], "3")
  expect_match(rc_export_methods_text(prov), "libraries in model: 3", fixed = TRUE)
})

test_that("QA3-17: no export without a result (Compare groups with fewer than two groups)", {
  expect_false(codon_atlas_export_available("compare", 1L))
  expect_true(codon_atlas_export_available("compare", 2L))
  expect_true(codon_atlas_export_available("code", 0L))
  shiny::testServer(rc_export_server, args = list(data = shiny::reactive(data.frame(a = 1)),
                                                  available = shiny::reactive(FALSE)), {
    session$setInputs(methods = 1)
    expect_null(last())
    f <- output$csv
    expect_false(any(grepl("^a$", readLines(f))))
  })
})

test_that("QA3-05: Copy link never shows the link of the previous view after the view changed", {
  v <- shiny::reactiveVal(rc_view_request("codon_atlas", NULL, run = "SRR14421803", settings = list(site = "P")))
  shiny::testServer(app_share_link_server, args = list(request = v, collection = shiny::reactive("all_samples-Homo_sapiens")), {
    session$setInputs(copy = 1)
    expect_match(last(), "run=SRR14421803", fixed = TRUE)
    v(rc_view_request("codon_atlas", NULL, tab = "positions")); session$flushReact()
    expect_null(last())
    session$setInputs(copy = 2)
    expect_match(last(), "tab=positions", fixed = TRUE)
    expect_false(grepl("run=", last(), fixed = TRUE))
    expect_match(last(), "scope=all", fixed = TRUE)
  })
})

test_that("QA3-19: Codon atlas hides the previous selection's counts while they are recomputed", {
  html <- as.character(codon_atlas_ui("codon_atlas"))
  expect_match(html, 'class="shiny-html-output ca-status" id="codon_atlas-status"', fixed = TRUE)
  expect_match(html, ".ca-status.recalculating>*{visibility:hidden}", fixed = TRUE)
})

test_that("QA3-07: QC Read lengths links carry the metric, grouping and sort", {
  st <- readlength_share_settings("offset", "study", "main_length")
  expect_identical(st, list(rl_value = "offset", rl_group = "study"))
  expect_length(readlength_share_settings("share", "selection", "main_length"), 0L)
  expect_identical(readlength_share_settings("bogus", NULL, "depth"), list(rl_sort = "depth"))
  r <- rc_view_request("qc", tab = "readlengths", settings = st)
  url <- app_share_link_url(r, collection = "all_samples-Homo_sapiens")
  expect_match(url, "tab=readlengths", fixed = TRUE)
  expect_match(url, "rl_value=offset", fixed = TRUE); expect_match(url, "rl_group=study", fixed = TRUE)
  back <- app_share_link_parse(url)$request
  expect_identical(rc_view_request_setting(back, "rl_value"), "offset")
  expect_identical(rc_view_request_setting(back, "rl_group"), "study")
  # the level's current view reads the module inputs
  input <- list(`qc-tabs` = "readlengths", `qc-readlengths-value` = "frame0", `qc-readlengths-group_by` = "study",
                `qc-readlengths-sort_by` = "depth")
  state <- list(subset = shiny::reactiveVal(NULL), request = shiny::reactiveVal(NULL), views = list())
  v <- shiny::isolate(rc_level_current_views(input, state)$qc())
  expect_identical(v$settings, list(rl_value = "frame0", rl_group = "study", rl_sort = "depth"))
  # the module applies them on arrival
  expect_match(paste(deparse(body(readlength_explorer_server)), collapse = "\n"), "rl_value", fixed = TRUE)
})
