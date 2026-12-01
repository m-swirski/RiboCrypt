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
  local_mocked_bindings(translation_cached_read = function(path) { reads <<- reads + 1L; stop("read") })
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
                "download"))
      expect_error(output[[paste0("translation-", o)]], info = o)
    # forcing inputs from the client changes nothing
    session$setInputs(`translation-species` = "Secretus specius", `translation-fit` = 1)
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
  })
  assign("wrong", numeric(), envir = .rc_experimental_env)
})
