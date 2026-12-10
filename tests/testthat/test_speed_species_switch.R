# Speed round 3 (t1210-rc-speed-r3): Tracks species switch. The isoform select gets its choices inline
# (no server-side ajax refill that waits behind other observers), same choices and selection as before.

fake_select_session <- function() {
  sent <- new.env()
  sent$msgs <- list()
  s <- list(
    ns = function(x) x,
    sendInputMessage = function(inputId, message) sent$msgs[[length(sent$msgs) + 1L]] <- list(id = inputId, message = message),
    registerDataObj = function(name, data, filter) "session/x/dataobj/tx",
    sent = sent
  )
  class(s) <- "ShinySession"
  s
}

test_that("isoform select is client-side for gene-sized lists, server-side only above 1000", {
  expect_false(RiboCrypt:::tx_select_server_side(character()))
  expect_false(RiboCrypt:::tx_select_server_side(paste0("ENST", 1:1000)))
  expect_true(RiboCrypt:::tx_select_server_side(paste0("ENST", 1:1001)))
})

test_that("tx_update_select_isolated sends the isoforms inline with the selection", {
  gl <- data.table::data.table(value = c("ENST1", "ENST2", "ENST3"), label = c("G1", "G1", "G2"))
  s <- fake_select_session()
  shiny::withReactiveDomain(s, suppressMessages(capture.output(
    RiboCrypt:::tx_update_select_isolated("G1", gl, selected = "ENST2", page = "browser"))))
  m <- s$sent$msgs
  expect_length(m, 1L)
  expect_identical(m[[1]]$id, "tx")
  expect_null(m[[1]]$message$url)  # no ajax refill
  expect_identical(m[[1]]$message$value, "ENST2")
  expect_match(as.character(m[[1]]$message$options), "ENST1", fixed = TRUE)
  expect_match(as.character(m[[1]]$message$options), "ENST2", fixed = TRUE)
  expect_false(grepl("ENST3", as.character(m[[1]]$message$options), fixed = TRUE))
})

test_that("the input$gene observer does not resend an isoform the client already has", {
  src <- paste(deparse(body(RiboCrypt:::study_and_gene_observers)), collapse = "\n")
  expect_match(src, "req(!identical(isolate(input$tx), selected_tx))", fixed = TRUE)
})

test_that("server-side selectize updates show the value before the choices arrive (JS)", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  withr::local_envvar(RIBOCRYPT_SERVER_VALUE_JS = system.file("js", "selectize_server_value.js", package = "RiboCrypt"))
  result <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "selectize-server-value.cjs"))), stdout = TRUE, stderr = TRUE))
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
})

test_that("the server-value script is in the app head", {
  tag <- as.character(rc_selectize_server_value_script())
  expect_match(tag, "shiny:updateinput", fixed = TRUE)
  expect_match(tag, "_rcProvisional", fixed = TRUE)
})

test_that("rc_prewarm_after_flush runs the function after the flush, isolated, in the session", {
  shiny::testServer(function(input, output, session) {}, {
    hit <- new.env(); hit$n <- 0L; hit$domain <- NULL
    rv <- shiny::reactiveVal(1)
    RiboCrypt:::rc_prewarm_after_flush(session, function() { hit$n <- hit$n + 1L; hit$domain <- shiny::getDefaultReactiveDomain(); rv() })
    expect_identical(hit$n, 0L)  # not before the flush
    session$flushReact()
    later::run_now(1)
    expect_identical(hit$n, 1L)
    expect_false(is.null(hit$domain))
    RiboCrypt:::rc_prewarm_after_flush(session, function() stop("ignored"))
    session$flushReact()
    expect_no_error(later::run_now(1))
  })
  expect_null(RiboCrypt:::rc_prewarm_after_flush(NULL, function() 1))
})
