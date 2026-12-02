# Track browser (Single locus > Tracks): draw on arrival, "Copy link", no dead outputs (phase 5 fixes)

test_that("arrival draw waits for a visible page, a pending draw and settled inputs", {
  ready <- RiboCrypt:::rc_browser_arrival_ready
  expect_true(ready(TRUE, TRUE, "ATF4", "ENST1", "RFP"))
  expect_false(ready(FALSE, TRUE, "ATF4", "ENST1", "RFP"))   # page hidden
  expect_false(ready(TRUE, FALSE, "ATF4", "ENST1", "RFP"))   # already drawn
  expect_false(ready(TRUE, TRUE, "", "ENST1", "RFP"))        # gene select refilled
  expect_false(ready(TRUE, TRUE, "ATF4", NULL, "RFP"))       # isoform not set yet
  expect_false(ready(TRUE, TRUE, "ATF4", "ENST1", character()))  # no libraries yet
  # Home "Open in Tracks": wait until the requested experiment is the page's experiment
  expect_false(ready(TRUE, TRUE, "ATF4", "ENST1", "RFP", "all_merged-Homo_sapiens", "all_merged-Mus_musculus"))
  expect_true(ready(TRUE, TRUE, "ATF4", "ENST1", c("RFP", "RNA"), "all_merged-Mus_musculus", "all_merged-Mus_musculus"))
  expect_true(ready(TRUE, TRUE, "ATF4", "ENST1", "RFP", "all_merged-Homo_sapiens", NULL))
})

test_that("arrival draw is owed unless the link says go=FALSE", {
  initial <- RiboCrypt:::rc_browser_arrival_initial
  expect_true(initial(NULL))
  expect_true(initial("TRUE"))
  expect_true(initial("garbage"))
  expect_false(initial("FALSE"))
  expect_false(initial("false"))
})

test_that("arrival server presses Update plot once on first visit, and again after Open in Tracks", {
  sent <- list()
  kickoff <- shiny::reactiveVal(FALSE)
  rv <- shiny::reactiveValues(exp = "all_merged-Homo_sapiens")
  vis <- shiny::reactiveVal(FALSE)
  pending <- NULL
  shiny::testServer(function(input, output, session) {
    session$sendCustomMessage <- function(type, message) sent[[length(sent) + 1L]] <<- list(type = type, message = message)
    pending <<- RiboCrypt:::rc_browser_arrival_server(input, session, kickoff, rv, visible = shiny::reactive(vis()))
  }, {
    session$setInputs(gene = "ATF4", tx = "ENST1", library = "RFP", dff = "all_merged-Homo_sapiens")
    session$elapse(400)
    expect_length(sent, 0L)  # page hidden (plot_on_start = FALSE): nothing drawn
    vis(TRUE)                # first arrival
    session$flushReact()
    session$elapse(400)
    expect_length(sent, 1L)
    expect_equal(sent[[1]]$type, "rc-click-when-ready")
    expect_equal(sent[[1]]$message$button, session$ns("go"))
    expect_equal(sent[[1]]$message$select, session$ns("tx"))
    expect_false(shiny::isolate(pending()))
    # later input changes do not draw by themselves
    session$setInputs(gene = "GAPDH", tx = "ENST2")
    session$elapse(400)
    expect_length(sent, 1L)
    # Home "Open in Tracks": another page sets the experiment while Tracks is hidden
    vis(FALSE); session$flushReact()
    rv$exp <- "all_merged-Mus_musculus"; session$flushReact()
    vis(TRUE); session$flushReact(); session$elapse(400)
    expect_length(sent, 1L)  # the page still shows the old experiment: wait
    session$setInputs(dff = "all_merged-Mus_musculus", gene = "Atf4", tx = "ENSMUST1", library = "RFP")
    session$elapse(400)
    expect_length(sent, 2L)
    # a user click (or a draw) settles it: no further presses
    session$setInputs(go = 1); session$elapse(400)
    expect_length(sent, 2L)
  })
})

test_that("a plot_on_start draw (kickoff) or a user click cancels the arrival draw", {
  sent <- list()
  kickoff <- shiny::reactiveVal(FALSE)
  rv <- shiny::reactiveValues(exp = NULL)
  shiny::testServer(function(input, output, session) {
    session$sendCustomMessage <- function(type, message) sent[[length(sent) + 1L]] <<- list(type = type, message = message)
    RiboCrypt:::rc_browser_arrival_server(input, session, kickoff, rv, visible = shiny::reactive(TRUE))
  }, {
    kickoff(TRUE)
    session$flushReact()
    session$setInputs(gene = "ATF4", tx = "ENST1", library = "RFP", dff = "x")
    session$elapse(400)
    expect_length(sent, 0L)
  })
})

test_that("Tracks page has a visible Copy link that round-trips the browser state", {
  html <- as.character(RiboCrypt:::rc_browser_share_row(shiny::NS("browser")))
  expect_match(html, "browser-share-copy", fixed = TRUE)
  expect_match(html, "Copy link", fixed = TRUE)
  expect_match(html, "rc-share-row", fixed = TRUE)
  sent <- list()
  link <- NULL
  shiny::testServer(function(input, output, session) {
    session$sendCustomMessage <- function(type, message) sent[[length(sent) + 1L]] <<- list(type = type, message = message)
    link <<- RiboCrypt:::app_share_link_server("share", url = shiny::reactive(
      paste0("http://h/?", RiboCrypt:::make_url_from_inputs_parameters(input, settings = ""), "#browser")))
  }, {
    session$setInputs(dff = "all_merged-Homo_sapiens", gene = "ATF4", tx = "ENST00000337304", library = c("RFP", "RNA"),
                      viewMode = TRUE, collapsed_introns = FALSE, `share-copy` = 1)
    expect_match(link(), "dff=all_merged-Homo_sapiens&gene=ATF4&tx=ENST00000337304&library=RFP,RNA", fixed = TRUE)
    expect_match(link(), "viewMode=TRUE", fixed = TRUE)
    expect_match(link(), "go=TRUE#browser", fixed = TRUE)
    expect_equal(sent[[1]]$type, "ribocrypt-copy-url")
    q <- shiny::parseQueryString(sub("#.*$", "", sub("^[^?]*\\?", "", link())))
    expect_equal(q$gene, "ATF4"); expect_equal(q$tx, "ENST00000337304"); expect_equal(q$library, "RFP,RNA")
  })
})

test_that("share url helper refuses an empty link", {
  sent <- list()
  link <- NULL
  shiny::testServer(function(input, output, session) {
    session$sendCustomMessage <- function(type, message) sent[[length(sent) + 1L]] <<- list(type = type, message = message)
    link <<- RiboCrypt:::app_share_link_server("share", url = shiny::reactive(shiny::req(FALSE)))
  }, {
    session$setInputs(`share-copy` = 1)
    expect_null(link())
    expect_length(sent, 0L)
  })
})

test_that("browser UI has no dead aux output 'e' and the Copy link row comes first", {
  ui <- RiboCrypt:::browser_ui_shared("browser", c(default_gene = "", default_isoform = ""),
                                      include_browser_sources = FALSE, include_library_controls = FALSE)
  html <- as.character(ui)
  expect_false(grepl('id="browser-e"', html, fixed = TRUE))
  expect_match(html, 'id="browser-c"', fixed = TRUE)
})

test_that("Copy link inputs do not enter the plot cache key", {
  input <- shiny::reactiveValues(gene = "G", tx = "T", `share-copy` = 3, `share-copy_result` = list(ok = TRUE),
                                 clip_button = 1)
  res <- shiny::isolate(RiboCrypt:::input_to_list(input, list(userAgent = "x", is_cellphone = FALSE)))
  expect_false(any(startsWith(names(res), "share-")))
  expect_false("clip_button" %in% names(res))
})

test_that("leaving a page that is not a locus mode does not fail the session (navbar observer)", {
  input <- list(`browser-gene` = "ATF4", `browser-tx` = "ENST1")
  expect_null(RiboCrypt:::rc_locus_mode_locus(input, "Observatory"))
  expect_null(RiboCrypt:::rc_locus_mode_locus(input, "home"))
  expect_null(RiboCrypt:::rc_locus_mode_locus(input, NULL))
  expect_identical(RiboCrypt:::rc_locus_mode_locus(input, "browser"), list(gene = "ATF4", tx = "ENST1"))
})
