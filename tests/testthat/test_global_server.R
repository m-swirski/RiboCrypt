# Server logic of the Global / differential page (global_server(), R/page_global.R) with shiny::testServer: metric
# selects, reference / comparison groups, the in-place split, the lasso hand-off and the subset it returns.
# Products and the differential sub-module are mocked: the page logic is tested, not the metric computation
# (test_global_metrics.R) or the DE engine (test_differential_*.R). No browser, no collection on disk, < 2 s.

global_fixture <- function(env = parent.frame()) {
  runs <- sprintf("SRR%03d", 1:8)
  metrics <- data.table::data.table(Run = runs, pause_TTS = seq(0.1, 0.8, by = 0.1), pause_PP = rev(seq(1, 8)),
                                    frame0 = c(0.6, 0.7, 0.5, 0.65, 0.8, 0.55, 0.6, 0.75))
  meta <- data.frame(Run = runs, BioProject = rep(c("PRJ1", "PRJ2"), each = 4),
                     INHIBITOR = rep(c("chx", "none"), 4), TISSUE = "liver", CELL_LINE = NA_character_)
  coll <- methods::new("experiment", experiment = "all_samples-Test_species", organism = "Test species",
                       resultFolder = withr::local_tempdir(.local_envir = env),
                       listData = list(libtype = rep("RFP", 8), Run = runs), nrows = 8L)
  testthat::local_mocked_bindings(
    global_metrics_load = function(df, qc) metrics,
    global_metrics_key = function(df, qc = NULL) list("test", nrow(df)),
    global_metrics_path = function(...) "products/library_metrics.fst",  # product present: no live-compute note
    differential_server = function(id, ...) list(view_request = shiny::reactive(NULL), gene = shiny::reactive(NULL)),
    rc_session_is_cellphone = function(session) FALSE,  # MockShinySession has no user agent
    .package = "RiboCrypt", .env = env)
  notes <- new.env(parent = emptyenv()); notes$text <- character()
  testthat::local_mocked_bindings(event_data = function(...) NULL, .package = "plotly", .env = env)  # no lasso drawn
  testthat::local_mocked_bindings(showNotification = function(ui, ...) { notes$text <- c(notes$text, as.character(ui)); "id" },
                                  .package = "shiny", .env = env)
  list(runs = runs, meta = meta, coll = coll, notes = notes)
}

two_groups <- function(fx) rc_subset(list(treated = fx$runs[1:4], control = fx$runs[5:8]), "Test species")

test_that("with two groups: metric selects are filled, values carry group and study, comparison excludes the reference", {
  fx <- global_fixture()
  s <- shiny::reactiveVal(two_groups(fx))
  shiny::testServer(global_server, args = list(subset = s, collection = shiny::reactive(fx$coll), metadata = fx$meta), {
    session$setInputs(colour = "group", x = "pause_TTS", y = "pause_PP")
    v <- values()
    expect_setequal(v$Run, fx$runs)
    expect_identical(levels(v$group), c("treated", "control"))
    expect_identical(sort(unique(v$study)), c("PRJ1", "PRJ2"))
    expect_identical(group_names(), c("treated", "control"))
    expect_true(all(c("pause_TTS", "pause_PP", "frame0") %in% metric_names()))
    session$setInputs(ref = "control")
    expect_identical(setdiff(group_names(), input$ref), "treated")  # what the cmp select is updated to
    session$setInputs(cmp = "treated", within = FALSE)
    d <- metric_diff()
    expect_true(all(c("metric", "median_ref", "median_cmp", "difference") %in% names(d)))
    expect_equal(d$difference[d$metric == "pause_TTS"],
                 stats::median(c(0.1, 0.2, 0.3, 0.4)) - stats::median(c(0.5, 0.6, 0.7, 0.8)))
  })
})

test_that("no selection: one 'All' group, the split-by card offers metadata columns, a one-value column is refused", {
  fx <- global_fixture()
  shiny::testServer(global_server, args = list(subset = shiny::reactive(NULL), collection = shiny::reactive(fx$coll),
                                               metadata = fx$meta), {
    expect_identical(group_names(), "All")
    expect_true(all(c("INHIBITOR", "TISSUE", "BioProject") %in% split_columns()))
    session$setInputs(split_by = "TISSUE")                 # every library is liver
    expect_match(fx$notes$text, "TISSUE has one value", all = FALSE)
    expect_null(subset_out())
    session$setInputs(split_by = "INHIBITOR")
    out <- subset_out()
    expect_true(is_rc_subset(out))
    expect_setequal(rc_subset_group_names(out), c("chx", "none"))
    expect_setequal(rc_subset_table(out)$Run, fx$runs)
    expect_identical(out$recipe$split_by, "INHIBITOR")
    expect_identical(session$returned$subset_out(), out)   # the page hands the split to the app
  })
})

test_that("lasso: nothing lassoed -> a hint and no subset; libraries outside the selection are dropped", {
  fx <- global_fixture()
  s <- shiny::reactiveVal(two_groups(fx))
  # the lasso arrives as a (mock) input, so the module's lasso reactive is invalidated like with the real plotly event
  testthat::local_mocked_bindings(event_data = function(event, source, ...) {
    runs <- shiny::getDefaultReactiveDomain()$input$mock_lasso
    if (length(runs)) list(customdata = as.list(runs))
  }, .package = "plotly")
  shiny::testServer(global_server, args = list(subset = s, collection = shiny::reactive(fx$coll), metadata = fx$meta), {
    session$setInputs(send_lasso = 1)
    expect_match(fx$notes$text, "Draw a lasso", all = FALSE)
    expect_null(subset_out())
    session$setInputs(mock_lasso = c("SRR001", "SRR006", "SRR999"))
    expect_identical(output$lasso_info, "3 libraries selected")
    session$setInputs(send_lasso = 2)
    out <- subset_out()
    expect_setequal(rc_subset_table(out)$Run, c("SRR001", "SRR006"))
    expect_identical(out$source, "manual")
    expect_identical(out$recipe$level, "global")
  })
})

test_that("a selection with no library in the collection is a validation message, not an error", {
  fx <- global_fixture()
  s <- shiny::reactiveVal(rc_subset(list(a = "SRR900", b = "SRR901"), "Test species"))
  shiny::testServer(global_server, args = list(subset = s, collection = shiny::reactive(fx$coll), metadata = fx$meta), {
    expect_error(values(), "No library of the subset is in this collection", class = "shiny.silent.error")
  })
})

test_that("QA 12: the two-group prompt shows only for the live groups source; the setup stays on demand", {
  fx <- global_fixture()
  shiny::testServer(global_server, args = list(subset = shiny::reactive(NULL), collection = shiny::reactive(fx$coll),
                                               metadata = fx$meta), {
    session$setInputs(`de-source` = "study")              # a ready study contrast: no prompt
    html <- as.character(output$groups_ui$html)
    expect_false(grepl("Comparisons need two groups", html, fixed = TRUE))
    expect_match(html, "<details", fixed = TRUE)            # the group setup, collapsed
    expect_match(html, "set up groups", fixed = TRUE)
    expect_match(html, 'id="proxy1-split_by"|split_by')
    session$setInputs(`de-source` = "groups")             # live groups without a split: the setup card
    html <- as.character(output$groups_ui$html)
    expect_match(html, "Comparisons need two groups", fixed = TRUE)
    expect_false(grepl("<details", html, fixed = TRUE))
    session$setInputs(split_by = "INHIBITOR")
    expect_setequal(rc_subset_group_names(subset_out()), c("chx", "none"))
  })
  s <- shiny::reactiveVal(two_groups(fx))
  shiny::testServer(global_server, args = list(subset = s, collection = shiny::reactive(fx$coll), metadata = fx$meta), {
    session$setInputs(`de-source` = "groups")             # split groups: the reference / comparison selects
    html <- as.character(output$groups_ui$html)
    expect_false(grepl("Comparisons need two groups", html, fixed = TRUE))
    expect_match(html, "Reference group", fixed = TRUE)
  })
})
