# App v2 phase 3 speed budget: start-up work shared by sessions, non-blocking Plotly, prewarm, request steps.

test_that("rc_app_memo computes once per key and drops the least recently used entry", {
  rc_app_memo_clear("t")
  n <- 0L
  f <- function(k) rc_app_memo(k, { n <<- n + 1L; paste0("v", k) }, store = "t", max_n = 2L)
  expect_identical(f("a"), "va"); expect_identical(f("a"), "va")
  expect_equal(n, 1L)
  f("b"); f("a"); f("c")          # b is the least recently used -> dropped
  expect_equal(n, 3L)
  f("a"); expect_equal(n, 3L)
  f("b"); expect_equal(n, 4L)
  rc_app_memo_clear("t")
  f("a"); expect_equal(n, 5L)
})

test_that("home catalog is computed once per catalog and metadata, with the values of the direct call", {
  rc_app_memo_clear("home")
  all_exp <- data.table::data.table(name = c("all_samples-Homo_sapiens", "all_merged-Homo_sapiens", "PRJ1-mus_musculus"),
                                    organism = c("Homo sapiens", "Homo sapiens", "Mus musculus"))
  meta <- data.table::data.table(ScientificName = c("Homo sapiens", "Homo sapiens", "Mus musculus"),
                                 Run = c("SRR1", "SRR2", "SRR3"), BioProject = c("P1", "P1", "P2"))
  a <- rc_home_data_cached(all_exp, meta, "all_samples-Homo_sapiens")
  expect_identical(a$catalog, rc_home_catalog(all_exp, meta, "all_samples-Homo_sapiens"))
  expect_identical(a$totals, rc_home_counts(meta, total = TRUE, species = a$catalog$name))
  expect_length(get("home", envir = .rc_app_memo), 1L)
  rc_home_data_cached(all_exp, meta, "all_samples-Homo_sapiens")
  expect_length(get("home", envir = .rc_app_memo), 1L)
  # a session with filtered metadata (access control) gets its own entry and its own counts
  b <- rc_home_data_cached(all_exp, meta[Run != "SRR2"], "all_samples-Homo_sapiens")
  expect_length(get("home", envir = .rc_app_memo), 2L)
  expect_equal(b$catalog$libraries[b$catalog$name == "Homo sapiens"], 1L)
  expect_equal(a$catalog$libraries[a$catalog$name == "Homo sapiens"], 2L)
  expect_identical(rc_home_data_cached(all_exp, NULL)$catalog, rc_home_catalog(all_exp, NULL))
})

test_that("the page with Home is cached unless the option is off", {
  old <- options(RiboCrypt.static_ui_cache = NULL); on.exit(options(old), add = TRUE)
  expect_true(rc_static_ui_cache_enabled())
  options(RiboCrypt.static_ui_cache = FALSE)
  expect_false(rc_static_ui_cache_enabled())
  # a page with the Home selectize inputs renders identically from the cache (dependencies registered once)
  ui <- htmltools::tagList(shiny::selectizeInput("home_species", NULL, c("", "Homo sapiens")),
                           shiny::selectizeInput("home_experiment", NULL, choices = NULL))
  renders <- 0L
  app <- shiny::shinyApp(ui, function(input, output, session) {})
  handler <- app$httpHandler
  app$httpHandler <- function(req) { renders <<- renders + 1L; handler(req) }
  app <- cache_static_app_ui(app)
  req <- list(REQUEST_METHOD = "GET", PATH_INFO = "/", QUERY_STRING = "")
  first <- app$httpHandler(req)
  expect_identical(app$httpHandler(req), first)
  expect_equal(renders, 1L)
  expect_match(first$content, "selectize", fixed = TRUE)
})

test_that("Plotly is preloaded with a deferred script by default", {
  old <- options(ribocrypt.observatory_plotly_preload = NULL); on.exit(options(old), add = TRUE)
  deps <- rc_observatory_plotly_preload(TRUE, FALSE)
  plain <- plotly::plot_ly()$dependencies
  expect_identical(vapply(deps, `[[`, "", "name"), vapply(plain, `[[`, "", "name"))
  main <- Filter(function(d) d$name == "plotly-main", deps)[[1]]
  expect_identical(main$script, list(list(src = "plotly-latest.min.js", defer = NA)))
  html <- as.character(htmltools::renderDependencies(list(main), srcType = "file"))
  expect_match(html, "plotly-latest.min.js\" defer></script>", fixed = TRUE)
  # every other dependency is untouched; the page registers plotly-main once, so the first plot does not load it again
  expect_identical(Filter(function(d) d$name != "plotly-main", deps), Filter(function(d) d$name != "plotly-main", plain))
  app <- shiny::shinyApp(htmltools::tagList(deps, plotly::plotlyOutput("p")), function(input, output, session) {})
  page <- app$httpHandler(list(REQUEST_METHOD = "GET", PATH_INFO = "/", QUERY_STRING = ""))$content
  expect_match(page, paste0("plotly-main[", main$version, "]"), fixed = TRUE)
  expect_equal(lengths(regmatches(page, gregexpr("plotly-latest.min.js", page, fixed = TRUE))), 1L)
  expect_match(page, "plotly-latest.min.js\" defer", fixed = TRUE)
})

test_that("prewarm waits while the session opened on a computing page", {
  starts <- 0L
  server <- function(input, output, session) {
    on_first_tab(input, "Observatory", function() starts <<- starts + 1L, prewarm = 0)
  }
  old <- options(ribocrypt.prewarm_retry = 0.05); on.exit(options(old), add = TRUE)
  run_later <- function() for (i in 1:20) { later::run_now(0.02); Sys.sleep(0.01) }
  shiny::testServer(server, {
    session$setInputs(navbarID = "MegaBrowser")
    run_later()
    expect_equal(starts, 0L)                    # busy tab: both attempts skipped
    session$setInputs(navbarID = "Observatory")
    expect_equal(starts, 1L)                    # still built on the first visit
  })
  starts <- 0L
  shiny::testServer(server, {
    session$setInputs(navbarID = "home")
    run_later()
    expect_equal(starts, 1L)                    # idle landing page: prewarmed
    session$setInputs(navbarID = "Observatory")
    expect_equal(starts, 1L)
  })
  expect_true(all(c("MegaBrowser", "qc") %in% rc_prewarm_busy_tabs()))
  expect_false(any(c("home", "browser", "Observatory") %in% rc_prewarm_busy_tabs()))
})

test_that("a pending MegaBrowser request plots when its isoform is selected and re-applies it when overwritten", {
  p <- list(gene = "ATF4-ENSG1", tx = "ENST2", until = Sys.time() + 15)
  expect_identical(megabrowser_pending_locus_step(NULL, "ATF4-ENSG1", "ENST2"), "none")
  expect_identical(megabrowser_pending_locus_step(p, "ATF4-ENSG1", "ENST2"), "plot")
  expect_identical(megabrowser_pending_locus_step(p, "ATF4-ENSG1", "ENST1"), "apply")   # default isoform set by the gene observer
  expect_identical(megabrowser_pending_locus_step(p, "ATF4-ENSG1", ""), "wait")        # selectize update in flight
  expect_identical(megabrowser_pending_locus_step(p, "ATF4-ENSG1", NULL), "wait")
  expect_identical(megabrowser_pending_locus_step(p, "OTHER", "ENST1"), "wait")        # gene not selected yet
  expect_identical(megabrowser_pending_locus_step(p, "ATF4-ENSG1", "ENST1", now = p$until + 1), "expired")
  expect_gte(megabrowser_request_settle_ms(), 0)
})
