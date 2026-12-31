# Nightly QA 2026-12-31: the link of a live contrast of selection groups, and the model text without replicates.
test_that("the link of a live contrast carries source, pair, within-study flag and plot", {
  s <- rc_differential_share_settings("groups", "GSE1", "c1", "ma", "ribo", ref = "High TIS", cmp = "PRJNA727298-sub", within = TRUE)
  expect_equal(s, list(dsource = "groups", dref = "High TIS", dcmp = "PRJNA727298-sub", dwithin = "1", dview = "ma", dmeasures = "ribo"))
  r <- rc_view_request("global", tab = "Differential", settings = s)
  back <- app_share_link_parse(app_share_link_url(r))$request
  for (k in names(s)) expect_identical(rc_view_request_setting(back, k), s[[k]])
  expect_equal(rc_differential_share_settings("groups", NULL, NULL, within = FALSE)$dwithin, "0")
  expect_equal(rc_differential_share_settings("atlas", "GSE1", "c1", "ma", "ribo", ref = "a"), list())
  expect_equal(rc_differential_share_settings("study", "GSE1", "c1", "ma", "ribo", ref = "a", cmp = "b", within = TRUE),
               list(dstudy = "GSE1", dcontrast = "c1", dview = "ma", dmeasures = "ribo"))
})

test_that("the pair of a link is restored when the selection has it", {
  g <- c("a", "b", "c")
  expect_equal(global_pair_choice(g), list(ref = "a", cmp = "b"))
  expect_equal(global_pair_choice(g, "b", "a"), list(ref = "b", cmp = "a"))
  expect_equal(global_pair_choice(g, "x", "a"), list(ref = "b", cmp = "a"))
  expect_equal(global_pair_choice(g, "c", "c"), list(ref = "c", cmp = "a"))
})

test_that("the page names a model only for two groups with replicates", {
  tab <- function(n_ref, n_cmp, study_cmp = "S1") data.table::data.table(Run = paste0("r", seq_len(n_ref + n_cmp)),
    group = rep(c("a", "b"), c(n_ref, n_cmp)), study = c(rep("S1", n_ref), rep(study_cmp, n_cmp)))
  one <- differential_pair_state(tab(5, 1), "a", "b")
  expect_false(one$testable)
  expect_false(grepl("edgeR", differential_live_text(one, "edgeR QL")))
  html <- as.character(differential_pair_state_ui(one, shiny::NS("x")))
  expect_match(html, "No model: 1 vs 5 libraries in the 1 study", fixed = TRUE); expect_false(grepl("Model ~", html, fixed = TRUE))
  two <- differential_pair_state(tab(5, 2), "a", "b")
  expect_true(two$testable); expect_match(differential_live_text(two, "edgeR QL"), "edgeR QL, computed live", fixed = TRUE)
  expect_match(as.character(differential_pair_state_ui(two, shiny::NS("x"))), "Model ~ study + group", fixed = TRUE)
  expect_false(differential_pair_state(tab(5, 5, "S2"), "a", "b", within = FALSE)$testable)  # confounded: effect sizes only
  # the text follows the engine
  counts <- matrix(stats::rpois(600, 50), 100, 6, dimnames = list(paste0("g", 1:100), paste0("r", 1:6)))
  expect_false(differential_custom(counts, tab(5, 1), "a", "b")$tested)
})

test_that("the summary that ends the pending state is never display:none while pending (Shiny would suspend it)", {
  ui <- as.character(htmltools::renderTags(differential_ui("de"))$head)
  ui <- paste(ui, as.character(differential_ui("de")))
  rule <- regmatches(ui, regexpr("rc-result-pending .rc-diff-summary[^{}]*shiny-html-output\\{[^}]*\\}", ui))
  expect_length(rule, 1L)
  expect_false(grepl("display", rule, fixed = TRUE)); expect_match(rule, "visibility:hidden", fixed = TRUE)
})

test_that("opening the link of a live contrast selects the source and the plot", {
  sent <- function(query) {
    got <- list()
    ses <- shiny::MockShinySession$new()
    ses$userData$rc_url_query <- query
    ses$sendInputMessage <- function(inputId, message) got[[sub("^.*-", "", inputId)]] <<- if (is.null(message$value)) message$selected else message$value
    try(shiny::testServer(differential_server, session = ses, args = list(subset = shiny::reactive(NULL), collection = shiny::reactive(shiny::req(FALSE)),
      metadata = data.table::data.table(Run = "r1", study = "S1"), te_atlas_dir = NULL), session$flushReact()), silent = TRUE)
    got
  }
  testthat::local_mocked_bindings(rc_session_is_cellphone = function(session) FALSE)
  live <- sent(list(dsource = "groups", dview = "ma"))
  expect_identical(live$source, "groups"); expect_identical(live$view, "ma")
  expect_null(sent(list(dview = "ma"))$source)
})

test_that("opening the link of a live contrast draws its two groups and its within-study choice", {
  runs <- sprintf("SRR%03d", 1:6)
  testthat::local_mocked_bindings(
    global_metrics_load = function(df, qc) data.table::data.table(Run = runs, frame0 = 0.5),
    global_metrics_key = function(df, qc = NULL) list("test", nrow(df)), global_metrics_path = function(...) "x.fst",
    differential_server = function(id, ...) list(view_request = shiny::reactive(NULL), gene = shiny::reactive(NULL)),
    rc_session_is_cellphone = function(session) FALSE)
  testthat::local_mocked_bindings(event_data = function(...) NULL, .package = "plotly")
  coll <- methods::new("experiment", experiment = "all_samples-Test_species", organism = "Test species",
                       resultFolder = withr::local_tempdir(), listData = list(libtype = rep("RFP", 6), Run = runs), nrows = 6L)
  page <- function(query) {
    ses <- shiny::MockShinySession$new(); ses$userData$rc_url_query <- query; html <- NULL
    shiny::testServer(global_server, session = ses, args = list(collection = shiny::reactive(coll),
      subset = shiny::reactive(rc_subset(list(a = runs[1:2], b = runs[3:4], c = runs[5:6]), "Test species")),
      metadata = data.frame(Run = runs, BioProject = "S1")), html <<- as.character(output$groups_ui$html))
    html
  }
  chosen <- function(html) sub('.*value="([^"]*)" selected.*', "\\1", regmatches(html, gregexpr('<option value="[^"]*" selected', html))[[1]])
  link <- page(list(dsource = "groups", dref = "c", dcmp = "b", dwithin = "0"))
  expect_identical(chosen(link), c("c", "b")); expect_false(grepl('checked="checked"', link, fixed = TRUE))
  plain <- page(list())
  expect_identical(chosen(plain), c("a", "b")); expect_true(grepl('checked="checked"', plain, fixed = TRUE))
})
