# The Translation page is private: the tab may be visible, but a locked session gets no data
# from any of its outputs or downloads (dummy codes only).

gate_dummy <- "test-unlock-value"

translation_gate_dir <- function() {
  # a readable dataset index, so a leak would show up as rendered data
  d <- tempfile("translation-gate-"); dir.create(d)
  data.table::fwrite(data.frame(species = "Secretus specius", directory = d), file.path(d, "datasets.csv"))
  d
}

test_that("Translation is a registered experimental feature", {
  expect_true("translation" %in% rc_experimental_features())
})

test_that("the static tab carries only a server-rendered placeholder", {
  html <- as.character(translation_ui("translation"))
  expect_match(html, 'id="translation-gate"', fixed = TRUE)
  expect_false(grepl("translation-species|translation-differential|translation-download|What changed",
                     html))
})

test_that("locked session: notice only, no data outputs, no file reads", {
  withr::local_options(RiboCrypt.experimental_unlock = NULL, RiboCrypt.experimental_unlock_file = NULL)
  d <- translation_gate_dir()
  v <- experimental_unlock_setup(gate_dummy)
  reads <- 0L
  local_mocked_bindings(translation_cached_read = function(path) { reads <<- reads + 1L; stop("read") },
                        translation_read_json = function(path) { reads <<- reads + 1L; stop("read") },
                        translation_tier_calibration = function(dir) { reads <<- reads + 1L; stop("read") },
                        translation_go_source_date = function(snapshot) { reads <<- reads + 1L; stop("read") })
  shiny::testServer(function(input, output, session) {
    experimental_session_init(session, v, now = function() 1e6)
    translation_server("translation", c(translation_data_dir = d))
  }, {
    session$flushReact()
    gate <- paste(unlist(output$`translation-gate`), collapse = " ")
    expect_match(gate, "Custom access only", fixed = TRUE)
    expect_false(grepl("Secretus", gate, fixed = TRUE))
    for (o in c("overview_summary", "overview_qc", "overview_coverage", "overview_exclusions", "status",
                "pairs", "differential", "differential_table", "neighbours", "candidates", "members",
                "download", "methods_card", "precomputed_list", "fit_status", "fit_gate", "about"))
      expect_error(output[[paste0("translation-", o)]], info = o)
    # forcing inputs from the client changes nothing
    session$setInputs(`translation-species` = "Secretus specius", `translation-fit` = 1)
    # About tab (release facts, GO snapshot, calibration): nothing for a locked session either
    session$setInputs(`translation-mode` = "about", `translation-to_about` = 1)
    session$flushReact()
    expect_error(output$`translation-about`); expect_error(output$`translation-methods_card`)
    session$flushReact()
    expect_identical(reads, 0L)
    expect_identical(experimental_try_unlock(session, "wrong"), "wrong")
    session$flushReact()
    expect_match(paste(unlist(output$`translation-gate`), collapse = " "), "Custom access only", fixed = TRUE)
  })
  assign("wrong", numeric(), envir = .rc_experimental_env)
})

test_that("unlocked session: full page without reload", {
  withr::local_options(RiboCrypt.experimental_unlock = NULL, RiboCrypt.experimental_unlock_file = NULL)
  d <- translation_gate_dir()
  v <- experimental_unlock_setup(gate_dummy)
  shiny::testServer(function(input, output, session) {
    experimental_session_init(session, v, now = function() 1e6)
    translation_server("translation", c(translation_data_dir = d))
  }, {
    session$flushReact()
    expect_identical(experimental_try_unlock(session, gate_dummy), "unlocked")
    session$flushReact()
    gate <- paste(unlist(output$`translation-gate`), collapse = " ")
    expect_false(grepl("Custom access only", gate, fixed = TRUE))
    expect_match(gate, 'id="translation-species"', fixed = TRUE)
    session$flushReact()   # the data server starts after the body flush (outside a reactive context)
    msg <- tryCatch({output$`translation-status`; ""}, error = function(e) conditionMessage(e))
    expect_false(grepl("hasn't been defined", msg, fixed = TRUE))
  })
  assign("wrong", numeric(), envir = .rc_experimental_env)
})

test_that("the unlock box sits on Home (discreet disclosure), not in the browser settings", {
  old <- .rc_experimental_env$unlock_on_home; oldc <- .rc_experimental_env$configured
  on.exit({assign("unlock_on_home", old, envir = .rc_experimental_env)
           assign("configured", oldc, envir = .rc_experimental_env)})
  assign("configured", TRUE, envir = .rc_experimental_env)
  html <- as.character(experimental_unlock_ui(shiny::NS(NULL), configured = TRUE, variant = "home"))
  expect_match(html, "<details class=\"rc-unlock\"", fixed = TRUE)
  expect_match(html, 'id="experimental_unlock_code" type="password"', fixed = TRUE)
  expect_false(grepl(gate_dummy, html, fixed = TRUE))
  expect_null(experimental_unlock_ui(shiny::NS(NULL), configured = FALSE, variant = "home"))
  assign("unlock_on_home", TRUE, envir = .rc_experimental_env)
  s <- as.character(experimental_settings_ui(shiny::NS("browser")))
  expect_false(grepl("experimental_unlock_code", s, fixed = TRUE))
  expect_match(as.character(rc_locked_page_ui()), "Home page", fixed = TRUE)
  assign("unlock_on_home", FALSE, envir = .rc_experimental_env)
  expect_match(as.character(experimental_settings_ui(shiny::NS("browser"), unlock = TRUE)),
               "browser-experimental_unlock_code", fixed = TRUE)
})

test_that("Home unlock (root session) reveals the Translation page without reload", {
  withr::local_options(RiboCrypt.experimental_unlock = NULL, RiboCrypt.experimental_unlock_file = NULL)
  d <- translation_gate_dir()
  v <- experimental_unlock_setup(gate_dummy)
  shiny::testServer(function(input, output, session) {
    experimental_session_init(session, v, now = function() 1e6)
    experimental_unlock_server(input, output, session, settings = FALSE)
    translation_server("translation", c(translation_data_dir = d))
  }, {
    session$flushReact()
    expect_match(paste(unlist(output$`translation-gate`), collapse = " "), "Custom access only", fixed = TRUE)
    session$setInputs(experimental_unlock_code = gate_dummy, experimental_unlock_go = 1)
    expect_match(output$experimental_unlock_status, "^Unlocked:")
    gate <- paste(unlist(output$`translation-gate`), collapse = " ")
    expect_match(gate, 'id="translation-species"', fixed = TRUE)
  })
  assign("wrong", numeric(), envir = .rc_experimental_env)
})

test_that("the Translation body renders while its tab is hidden (unlock on Home, species update not lost)", {
  calls <- list()
  local_mocked_bindings(outputOptions = function(x, name, ...) { calls[[length(calls) + 1L]] <<- c(list(name = name), list(...)); invisible() },
                        .package = "shiny")
  shiny::testServer(function(input, output, session) translation_server("translation", c(translation_data_dir = tempdir())), {
    session$flushReact()
  })
  gate <- Filter(function(x) identical(x$name, "gate"), calls)
  expect_length(gate, 1L)
  expect_false(gate[[1]]$suspendWhenHidden)
})

test_that("locked session: Gene and Functions tab outputs serve no data and no product is read", {
  withr::local_options(RiboCrypt.experimental_unlock = NULL, RiboCrypt.experimental_unlock_file = NULL)
  d <- translation_gate_dir()
  src <- testthat::test_path("fixtures", "translation_functions")
  file.copy(file.path(src, translation_functions_files()), d)
  v <- experimental_unlock_setup(gate_dummy)
  reads <- 0L
  local_mocked_bindings(translation_cached_read = function(path) { reads <<- reads + 1L; stop("read") },
                        translation_functions_read = function(dir) { reads <<- reads + 1L; stop("read") })
  local_mocked_bindings(read_fst = function(...) { reads <<- reads + 1L; stop("read") }, .package = "fst")
  shiny::testServer(function(input, output, session) {
    experimental_session_init(session, v, now = function() 1e6)
    translation_server("translation", c(translation_data_dir = d))
  }, {
    session$flushReact()
    for (m in c("gene", "functions", "Gene")) {
      session$setInputs(`translation-species` = "Secretus specius", `translation-mode` = m,
                        `translation-gene` = "ENSG00000128272", `translation-pathway` = "GO:0006520",
                        `translation-gene_functions_rows_selected` = 1L, `translation-fn_novel_only` = FALSE,
                        `translation-fn_view` = "all_novel", `translation-an_tier` = "exploratory",
                        `translation-all_novel_rows_selected` = 1L, `translation-benchmark_term` = "GO:0006520")
      session$flushReact()
      for (o in c("gene_view", "gene_header", "gene_tiles", "gene_functions", "gene_term_detail_frame",
                  "gene_term_detail", "gene_partners", "gene_contexts", "gene_contexts_text",
                  "functions_controls", "candidates", "members_frame", "members", "term_performance",
                  "functions_download", "gene_contrasts_frame", "gene_contrasts",
                  "all_novel", "all_novel_summary", "all_novel_download"))
        expect_error(output[[paste0("translation-", o)]], info = paste(m, o))
    }
    expect_match(paste(unlist(output$`translation-gate`), collapse = " "), "Custom access only", fixed = TRUE)
    expect_identical(reads, 0L)
  })
  assign("wrong", numeric(), envir = .rc_experimental_env)
})

test_that("locked session: agent review reports are never read or shown", {
  withr::local_options(RiboCrypt.experimental_unlock = NULL, RiboCrypt.experimental_unlock_file = NULL)
  d <- translation_gate_dir()
  src <- testthat::test_path("fixtures", "translation_functions")
  file.copy(file.path(src, translation_functions_files()), d)
  rep_dir <- tempfile("translation-gate-reports"); dir.create(rep_dir)
  file.copy(testthat::test_path("fixtures", "translation_reports", "reports_current.csv"), rep_dir)
  v <- experimental_unlock_setup(gate_dummy)
  reads <- 0L; shown <- 0L
  local_mocked_bindings(translation_reports_read = function(dir) { reads <<- reads + 1L; stop("read") },
                        translation_functions_read = function(dir) { reads <<- reads + 1L; stop("read") })
  local_mocked_bindings(read_fst = function(...) { reads <<- reads + 1L; stop("read") }, .package = "fst")
  local_mocked_bindings(read.csv = function(...) { reads <<- reads + 1L; stop("read") }, .package = "utils")
  local_mocked_bindings(showModal = function(...) { shown <<- shown + 1L; invisible() }, .package = "shiny")
  shiny::testServer(function(input, output, session) {
    experimental_session_init(session, v, now = function() 1e6)
    translation_server("translation", c(translation_data_dir = d, translation_reports_dir = rep_dir))
  }, {
    session$flushReact()
    session$setInputs(`translation-species` = "Secretus specius", `translation-mode` = "functions",
                      `translation-fn_view` = "all_novel", `translation-an_tier` = "robust")
    session$setInputs(`translation-report_open` = "ENSG00000999999|GO:0006520", `translation-an_preset_robust` = 1,
                      `translation-an_preset_unannotated` = 1)
    session$flushReact()
    for (o in c("all_novel", "all_novel_summary", "all_novel_download"))
      expect_error(output[[paste0("translation-", o)]], info = o)
    gate <- paste(unlist(output$`translation-gate`), collapse = " ")
    expect_match(gate, "Custom access only", fixed = TRUE)
    expect_false(grepl("Toy conclusion|likely", gate))
    expect_identical(reads, 0L)
    expect_identical(shown, 0L)
  })
  # no static route or resource path exposes the reports directory
  expect_false(any(grepl("reports", names(shiny::resourcePaths()), fixed = TRUE)))
  assign("wrong", numeric(), envir = .rc_experimental_env)
})
