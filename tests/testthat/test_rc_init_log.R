# Init log and pre-render level (rc_init_log.R, prerender_pages.R)
item_options <- unique(unlist(RiboCrypt:::rc_prerender_items()$options))
clean <- function(env = parent.frame()) {
  old <- options(c(stats::setNames(vector("list", length(item_options)), item_options), list(RiboCrypt.prerender = NULL)))
  RiboCrypt:::rc_init_log_reset()
  withr::defer({ options(old); RiboCrypt:::rc_init_log_reset() }, envir = env)
}

# deferred items run one per event-loop turn (rc_init_defer()): turn the loop until it is empty
run_deferred <- function(secs = 2) {
  t0 <- Sys.time()
  repeat {
    later::run_now(0.05)
    if (later::loop_empty() || as.numeric(difftime(Sys.time(), t0, units = "secs")) > secs) break
  }
}

test_that("the three line types and the done line are formatted like 'Atlas in numbers pre-rendered (4.1 s)'", {
  expect_identical(rc_init_log_line("Atlas in numbers", "done", 4.06), "Atlas in numbers pre-rendered (4.1 s)")
  expect_identical(rc_init_log_line("Parameter setup", "done", 5.14, verb = "loaded"), "Parameter setup loaded (5.1 s)")
  expect_identical(rc_init_log_line("QC library page", "skipped"), "QC library page skipped (lazy)")
  expect_identical(rc_init_log_line("QC library page", "unavailable", detail = "no library QC table"),
                   "QC library page not available: no library QC table")
  expect_identical(rc_init_log_line("Gene card", "failed", 0.1, "boom\n  second line"), "Gene card failed: boom second line")
  expect_identical(rc_init_log_line("Select page modules", "session", verb = "prewarmed"), "Select page modules prewarmed per session")
  expect_error(rc_init_log_line("x", "other"), "Unknown init log status")
})

test_that("level resolution: argument check, option, per-item option wins over the level", {
  clean()
  expect_identical(rc_prerender_level(), "default")
  expect_error(rc_prerender_check("fast"), "must be one of")
  expect_error(rc_prerender_check(c("none", "all")), "must be one of")
  withr::with_options(list(RiboCrypt.prerender = "none"), expect_identical(rc_prerender_level(), "none"))
  withr::with_options(list(RiboCrypt.prerender = "everything"), expect_error(rc_prerender_level(), "must be one of"))
  items <- rc_prerender_items()
  expect_false(anyDuplicated(items$item) > 0)
  expect_true(all(items$when %in% c("start", "deferred", "session", "page")))
  expect_true(all(items$all) && !any(items$none))         # "all" = every item, "none" = no item
  expect_true(all(c("census", "qc", "translon_atlas", "translon_table", "gene_card") %in% items[default == TRUE]$item))
  expect_true(all(c("qc_collection", "translon_atlas_views") %in% items[default == FALSE]$item))
  expect_true(rc_prerender_on("qc", "default"))
  expect_false(rc_prerender_on("qc_collection", "default"))
  expect_true(rc_prerender_on("qc_collection", "all"))
  # explicit item option wins in both directions
  withr::with_options(list(RiboCrypt.census_prerender = FALSE), expect_false(rc_prerender_on("census", "all")))
  withr::with_options(list(RiboCrypt.census_prerender = TRUE), expect_true(rc_prerender_on("census", "none")))
  withr::with_options(list(ribocrypt.translon_preload = FALSE), {
    expect_false(rc_prerender_on("translon_table", "default"))
    expect_false(rc_prerender_on("translon_atlas", "default"))   # the old option still covers the atlas ...
    withr::with_options(list(RiboCrypt.translon_atlas_prerender = TRUE), expect_true(rc_prerender_on("translon_atlas", "default")))  # ... unless its own is set
  })
  withr::with_options(list(ribocrypt.observatory_plotly_preload = "none"), expect_false(rc_prerender_on("plotly", "all")))
  expect_error(rc_prerender_on("no_such_item"), "Unknown pre-render item")
  # the level of the running app wins over the option
  withr::with_options(list(RiboCrypt.prerender = "all"), {
    suppressMessages(rc_init_log_start("none"))
    expect_identical(rc_prerender_level(), "none")
  })
})

test_that("'none' turns every item off: process items, per-session prewarms, Plotly and Home preload", {
  clean()
  suppressMessages(rc_init_log_start("none"))
  items <- rc_prerender_items()
  expect_false(any(vapply(items$item, rc_prerender_on, NA)))
  expect_null(rc_observatory_prewarm_delay())
  expect_null(rc_megabrowser_prewarm_delay())
  expect_null(rc_gene_card_prewarm_delay())
  expect_null(rc_translon_module_prewarm_delay())
  expect_null(gene_card_prerender_ui())
  expect_identical(rc_plotly_preload_mode(), "none")
  expect_null(rc_observatory_plotly_preload(TRUE, "FALSE"))
  ran <- FALSE
  for (i in items[when %in% c("start", "deferred")]$item) suppressMessages(rc_init_step(item = i, expr = ran <- TRUE))
  suppressMessages(rc_init_log_passive())
  expect_false(ran)
  tab <- rc_init_log_table()
  expect_setequal(tab$id, items$item)
  expect_true(all(tab$status == "skipped"))
  total <- suppressMessages(rc_init_log_finish())
  expect_identical(total, sprintf("RiboCrypt init: 0 items pre-rendered, %d lazy, 0 not available; total 0.0 s", nrow(items)))
  # a set item option still wins under "none"
  withr::with_options(list(ribocrypt.gene_card_prewarm = 5, ribocrypt.observatory_plotly_preload = "session"), {
    expect_equal(rc_gene_card_prewarm_delay(), 5)
    expect_identical(rc_plotly_preload_mode(), "session")
  })
})

test_that("'default' keeps the earlier delays and Plotly mode; 'all' turns every item on", {
  clean()
  expect_equal(rc_observatory_prewarm_delay(), 1)
  expect_equal(rc_megabrowser_prewarm_delay(), 0.25)
  expect_equal(rc_gene_card_prewarm_delay(), 3)
  expect_equal(rc_translon_module_prewarm_delay(), 2)
  expect_identical(rc_plotly_preload_mode(), "session_cached")
  withr::with_options(list(ribocrypt.observatory_prewarm = FALSE), expect_null(rc_observatory_prewarm_delay()))
  withr::with_options(list(ribocrypt.translon_module_prewarm = 0.5), expect_equal(rc_translon_module_prewarm_delay(), 0.5))
  suppressMessages(rc_init_log_start("all"))
  expect_true(all(vapply(rc_prerender_items()$item, rc_prerender_on, NA)))
})

test_that("steps: done / skipped / not available / failed are logged, errors are caught, records are kept", {
  clean()
  expect_message(rc_init_log_start("default"), "RiboCrypt init \\(prerender = \"default\"\\)")
  expect_message(v <- rc_init_step("Thing", { Sys.sleep(0.05); 42 }), "^Thing pre-rendered \\(0\\.[01] s\\)")
  expect_identical(v, 42)
  expect_message(v <- rc_init_step("Broken", stop("boom")), "^Broken failed: boom")
  expect_null(v)
  expect_message(rc_init_step("Missing", rc_init_unavailable("product file missing")), "^Missing not available: product file missing")
  expect_message(rc_init_step("Given", stop("not run"), unavailable = "no metadata"), "^Given not available: no metadata")
  expect_message(rc_init_step("Off", stop("not run"), enabled = FALSE), "^Off skipped \\(lazy\\)")
  expect_message(rc_init_step(item = "qc", expr = 1), "^QC library page pre-rendered")
  withr::with_options(list(RiboCrypt.qc_prerender = FALSE),
                      expect_message(rc_init_step(item = "qc", expr = stop("not run")), "^QC library page skipped \\(lazy\\)"))
  expect_error(suppressMessages(rc_init_step("Critical", stop("must stop"), critical = TRUE)), "must stop")
  tab <- rc_init_log_table()
  expect_identical(names(tab)[1:4], c("item", "status", "seconds", "detail"))
  expect_identical(tab$status, c("done", "failed", "unavailable", "unavailable", "skipped", "done", "skipped"))
  expect_identical(tab$item[1:2], c("Thing", "Broken"))
  expect_identical(tab[item == "Broken"]$detail, "boom")
  expect_true(tab$seconds[1] >= 0.04 && is.na(tab[item == "Off"]$seconds))
  expect_identical(tab$id, c(NA, NA, NA, NA, NA, "qc", "qc"))
})

test_that("a step's time excludes the steps inside it; the total sums the steps", {
  clean()
  suppressMessages({
    rc_init_log_start("default")
    rc_init_step("Outer", { Sys.sleep(0.05); rc_init_step("Inner", Sys.sleep(0.2)); 1 })
  })
  tab <- rc_init_log_table()
  expect_identical(tab$item, c("Inner", "Outer"))
  expect_true(tab$seconds[1] >= 0.19 && tab$seconds[2] < 0.15)
  expect_equal(sum(tab$seconds), 0.25, tolerance = 0.3)
})

test_that("total line: printed once, after the last deferred item, with the counts per status", {
  clean()
  suppressMessages(rc_init_log_start("default"))
  suppressMessages({
    rc_init_step("Parameter setup", 1, verb = "loaded")            # set-up step: not counted as an item
    rc_init_step(item = "translon_table", expr = 1)
    rc_init_step(item = "gene_card", expr = stop("no lib sizes"))
    rc_init_step(item = "qc_collection", expr = 1)                   # off at "default"
    rc_init_step(item = "census", expr = 1, unavailable = "no metadata", defer = TRUE)
    rc_init_log_passive()
  })
  ran <- FALSE
  suppressMessages(rc_init_step(item = "qc", expr = { ran <- TRUE; Sys.sleep(0.05) }, defer = TRUE))
  expect_null(suppressMessages(rc_init_log_finish()))                # a deferred item is pending: no total yet
  expect_false(ran)
  msgs <- testthat::capture_messages(run_deferred(2))
  expect_true(ran)
  expect_match(msgs[1], "^QC library page pre-rendered \\(0\\.[01] s\\)")
  expect_match(msgs[2], paste0("^RiboCrypt init: 3 items pre-rendered, 4 prewarmed per session, 1 lazy, 1 not available, ",
                               "1 failed; total 0\\.[0-9] s"))
  expect_length(msgs, 2L)
  expect_null(rc_init_log_total())                                   # printed once
  total <- rc_init_log_total(force = TRUE)
  expect_match(total, "^RiboCrypt init: 3 items")
})

test_that("a deferred item of a replaced app does not run or count in the new app's log", {
  clean()
  ran <- FALSE
  suppressMessages({ rc_init_log_start("default"); rc_init_step("Old", ran <- TRUE, defer = TRUE) })
  suppressMessages(rc_init_log_start("default"))
  run_deferred(1)
  expect_false(ran)
  expect_equal(nrow(rc_init_log_table()), 0L)
  total <- suppressMessages(rc_init_log_finish())
  expect_match(total, "0 items pre-rendered")
})

test_that("quiet log (apps built per session under access control) keeps the records without printing", {
  clean()
  expect_silent(rc_init_log_start("default", quiet = TRUE))
  expect_silent(rc_init_step("Thing", 1))
  expect_silent(rc_init_log_finish())
  expect_equal(nrow(rc_init_log_table()), 1L)
})

test_that("session line is one concise line and can be turned off", {
  clean()
  expect_message(rc_session_log(Sys.time() - 1.24), "^Session 1: server built \\(1\\.[23] s\\)")
  expect_message(rc_session_log(Sys.time()), "^Session 2: server built")
  withr::with_options(list(RiboCrypt.session_log = FALSE), expect_silent(rc_session_log(Sys.time())))
})

test_that("rc_app_prerender: 'none' runs nothing; missing inputs are 'not available'; errors do not stop the start", {
  clean()
  all_exp <- data.table::data.table(name = "all_merged-Homo_sapiens", organism = "Homo sapiens")
  none <- data.table::data.table(name = character(), organism = character())
  suppressMessages(rc_init_log_start("none"))
  suppressMessages(rc_app_prerender(all_exp, none, NULL, c(default_experiment = "all_merged-Homo_sapiens")))
  tab <- rc_init_log_table()
  expect_true(nrow(tab) >= 7L && all(tab$status == "skipped"))
  run_deferred(0.5)
  expect_equal(nrow(rc_init_log_table()), nrow(tab))             # nothing was deferred

  suppressMessages(rc_init_log_start("default"))
  testthat::local_mocked_bindings(
    rc_translon_preload = function(...) stop("reference directory missing"),
    rc_translon_atlas_prerender = function(...) rc_init_unavailable("no translon tables"),
    translon_request_experiment = function(...) NULL,
    ortholog_species_index_read = function(...) NULL)
  suppressMessages({
    rc_app_prerender(all_exp, none, NULL, c(default_experiment = "all_merged-Homo_sapiens"))
    rc_init_log_finish()
  })
  msgs <- testthat::capture_messages(run_deferred(2))
  tab <- rc_init_log_table()
  status <- stats::setNames(tab$status, tab$id)
  expect_identical(status[["translon_table"]], "failed")
  expect_identical(tab[id == "translon_table"]$detail, "reference directory missing")
  expect_identical(status[["gene_card"]], "unavailable")
  expect_identical(tab[id == "gene_card"]$detail, "no collection in the app")
  expect_identical(status[["census"]], "unavailable")
  expect_identical(tab[id == "census"]$detail, "no metadata")
  expect_identical(status[["translon_atlas"]], "unavailable")
  expect_identical(status[["qc"]], "unavailable")
  expect_identical(status[["translon_orthologs"]], "unavailable")
  expect_identical(status[["qc_collection"]], "skipped")
  expect_identical(status[["ortholog_index"]], "unavailable")        # no index file in the test setup
  expect_match(msgs[length(msgs)], "^RiboCrypt init: 0 items pre-rendered, 2 lazy, 6 not available, 1 failed; total")
})

test_that("RiboCrypt_app checks the prerender argument before anything else", {
  expect_error(RiboCrypt_app(all_exp = NULL, prerender = "some"), "must be one of")
  expect_identical(eval(formals(RiboCrypt_app)$prerender), getOption("RiboCrypt.prerender", "default"))
})

test_that("deferred items run in order, one per event-loop turn, so a waiting callback runs between two items", {
  clean()
  suppressMessages(rc_init_log_start("default"))
  order <- character()
  suppressMessages({
    rc_init_step("A", { order <- c(order, "A"); later::later(function() order <<- c(order, "request"), 0) }, defer = TRUE)
    rc_init_step("B", order <- c(order, "B"), defer = TRUE)
    rc_init_step("C", order <- c(order, "C"), defer = TRUE)
  })
  suppressMessages(run_deferred(2))
  expect_identical(order, c("A", "request", "B", "C"))
  expect_true(later::loop_empty())
})

test_that("rc_app_prerender: deferred items are queued shortest first; translon table and gene card after Listening", {
  items <- rc_prerender_items()
  expect_identical(items[item %in% c("translon_table", "gene_card")]$when, c("deferred", "deferred"))
  clean()
  suppressMessages(rc_init_log_start("all"))
  seen <- character()
  testthat::local_mocked_bindings(
    rc_translon_atlas_prerender = function(all_exp, browser_options, views = "default") seen <<- c(seen, paste0("atlas_", views)),
    qc_prerender_steps = function(collection, tabs = "library") rc_init_steps(function() seen <<- c(seen, paste0("qc_", tabs[1]))),
    translon_request_experiment = function(...) { seen <<- c(seen, "orthologs"); NULL },
    census_prerender_steps = function(...) rc_init_steps(function() seen <<- c(seen, "census")),
    rc_translon_preload = function(...) { seen <<- c(seen, "translon_table"); 1 },
    rc_gene_card_preload = function(...) { seen <<- c(seen, "gene_card"); 1 })
  all_exp <- data.table::data.table(name = "all_merged-Homo_sapiens", organism = "Homo sapiens")
  meta <- data.table::data.table(name = "all_samples-Homo_sapiens", organism = "Homo sapiens")
  suppressMessages({
    rc_app_prerender(all_exp, meta, data.table::data.table(Run = "x"), c(default_experiment = "all_merged-Homo_sapiens",
                                                                         default_experiment_meta = "all_samples-Homo_sapiens"))
    expect_length(seen, 0L)  # nothing before "Listening"
    run_deferred(3)
  })
  expect_identical(seen, c("atlas_default", "atlas_extra", "qc_library", "qc_collection", "orthologs", "census",
                           "translon_table", "gene_card"))
})

test_that("an item with steps runs one step per queue turn, before the next item, and logs one line", {
  clean()
  suppressMessages(rc_init_log_start("default"))
  order <- character()
  suppressMessages({
    rc_init_step("S", defer = TRUE, steps = rc_init_steps(
      function() { order <<- c(order, "s1"); later::later(function() order <<- c(order, "request"), 0); NULL },
      function() { order <<- c(order, "s2"); rc_init_steps(function() { order <<- c(order, "s2b"); NULL }) },
      function() { rc_init_note("note"); order <<- c(order, "s3"); NULL }))
    rc_init_step("T", order <- c(order, "T"), defer = TRUE)
  })
  suppressMessages(run_deferred(2))
  expect_identical(order, c("s1", "request", "s2", "s2b", "s3", "T"))
  tab <- rc_init_log_table()
  expect_identical(tab[item == "S"]$status, "done")
  expect_identical(tab[item == "S"]$detail, "note")
  expect_identical(nrow(tab[item == "S"]), 1L)
})

test_that("an unavailable or failing step ends its item; not deferred, the steps run in one go", {
  clean()
  suppressMessages(rc_init_log_start("default"))
  ran <- character()
  suppressMessages({
    rc_init_step("U", defer = TRUE, steps = list(function() rc_init_unavailable("nothing"), function() ran <<- c(ran, "U2")))
    rc_init_step("F", defer = TRUE, steps = list(function() stop("boom"), function() ran <<- c(ran, "F2")))
  })
  suppressMessages(run_deferred(2))
  expect_length(ran, 0L)
  tab <- rc_init_log_table()
  expect_identical(tab[item == "U"]$status, "unavailable")
  expect_identical(tab[item == "F"]$detail, "boom")
  v <- suppressMessages(rc_init_step("N", steps = list(function() ran <<- c(ran, "N1"),
                                                       function() rc_init_steps(function() { ran <<- c(ran, "N2"); 7 }))))
  expect_identical(ran, c("N1", "N2"))
  expect_identical(v, 7)
})
