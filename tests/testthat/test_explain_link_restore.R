# QA round 4 (2026-12-12) 01/02: explainability view in links (layer ids) and restore after unlock.
dummy <- "test-unlock-value"   # dummy unlock value (never the real one)

unlocked_session <- function(unlocked = TRUE) {
  s <- shiny::MockShinySession$new()
  RiboCrypt:::experimental_session_init(s, RiboCrypt:::experimental_unlock_setup(dummy))
  if (unlocked) s$userData$rc_experimental$unlocked(RiboCrypt:::rc_experimental_features())
  s
}

test_that("QA4-02: link encodes the layer selection with stable ids (all-on, defaults, two-track preset)", {
  all_on <- RiboCrypt:::explain_layer_ids()
  expect_equal(all_on, c("status", "expected", "residual", "plddt", "features", "translons", "paraloc", "exons"))
  presets <- list(all_on, RiboCrypt:::explain_layer_defaults(), c("plddt", "status"), character())
  base <- list(dff = "exp", gene = "G", tx = "TX1", explain_mode = TRUE)
  urls <- shiny::isolate(vapply(presets, function(l) {
    inp <- c(base, list(explain_layers = l))
    paste(RiboCrypt:::explain_url_params(inp, enabled = TRUE), collapse = "&")
  }, character(1)))
  expect_equal(length(unique(urls)), length(presets))  # each view distinguishable
  expect_match(urls[3], "explain_layers=status,plddt", fixed = TRUE)  # canonical order
  expect_match(urls[4], "explain_layers=none", fixed = TRUE)
  # round trip through the query parser
  for (i in seq_along(presets)) {
    q <- shiny::parseQueryString(paste0("?", urls[i]))
    expect_setequal(RiboCrypt:::explain_url_request(q)$layers, presets[[i]])
  }
  # old links (explain_mode only) open the defaults; unknown ids are dropped
  expect_equal(RiboCrypt:::explain_url_request(list(explain_mode = "TRUE"))$layers,
               RiboCrypt:::explain_layer_defaults())
  expect_equal(RiboCrypt:::explain_layers_decode("plddt,evil,exons"), c("plddt", "exons"))
  expect_null(RiboCrypt:::explain_url_request(list(gene = "G")))
  # locked: nothing explain-related in the link; never a code
  expect_null(shiny::isolate(RiboCrypt:::explain_url_params(c(base, list(explain_layers = all_on)), enabled = FALSE)))
  s <- unlocked_session()
  inp <- c(base, list(explain_layers = all_on, experimental_unlock_code = dummy))
  url <- shiny::withReactiveDomain(s, shiny::isolate(RiboCrypt:::make_url_from_inputs_parameters(inp)))
  expect_match(url, "explain_layers=status,expected,residual,plddt,features,translons,paraloc,exons", fixed = TRUE)
  expect_false(grepl(dummy, url, fixed = TRUE))
  expect_false(grepl("unlock", url, fixed = TRUE))
})

pending_module <- function(id, request) {
  shiny::moduleServer(id, function(input, output, session) {
    RiboCrypt:::experimental_session_init(session, RiboCrypt:::experimental_unlock_setup(dummy))
    session$userData$updates <- list()
    pend <- RiboCrypt:::explain_pending_request_server(input, session, request)
    session$userData$pending <- pend
  })
}

test_that("QA4-01: a link's explainability view waits for unlock with a notice, then is restored", {
  req <- RiboCrypt:::explain_url_request(list(explain_mode = "TRUE", explain_layers = "plddt,status"))
  rec <- new.env(); rec$cb <- list(); rec$notes <- character()
  testthat::local_mocked_bindings(
    updateCheckboxInput = function(session, inputId, label = NULL, value = NULL) rec$cb[[inputId]] <- value,
    updateCheckboxGroupInput = function(session, inputId, label = NULL, choices = NULL, selected = NULL, ...)
      rec$cb[[inputId]] <- selected,
    showNotification = function(ui, ...) rec$notes <- c(rec$notes, as.character(ui)),
    removeNotification = function(id, session) rec$removed <- id,
    .package = "shiny")
  shiny::testServer(pending_module, args = list(request = req), {
    session$flushReact()
    # locked: still pending, nothing restored
    expect_false(is.null(session$userData$pending()))
    expect_false(RiboCrypt:::experimental_feature_enabled(session, "explain"))
    expect_length(rec$cb, 0)
    expect_true(any(grepl("Unlock to see the explainability tracks", rec$notes, fixed = TRUE)))
    # unlock (as the Home box does) -> pending consumed in the next flush
    session$userData$rc_experimental$unlocked(RiboCrypt:::rc_experimental_features())
    session$flushReact()
    expect_null(session$userData$pending())
    session$flushReact()  # onFlushed callbacks
    expect_true(isTRUE(rec$cb$explain_mode))
    expect_equal(rec$cb$explain_layers, c("status", "plddt"))
    expect_equal(rec$removed, "rc_explain_pending")
  })
  expect_match(RiboCrypt:::explain_pending_notice_text(), "Unlock to see the explainability tracks", fixed = TRUE)
  expect_false(grepl(dummy, RiboCrypt:::explain_pending_notice_text(), fixed = TRUE))
})

