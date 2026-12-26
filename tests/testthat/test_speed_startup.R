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

test_that("Plotly by default ('session_cached') is loaded by each session from the cached versioned URL", {
  old <- options(ribocrypt.observatory_plotly_preload = NULL); on.exit(options(old), add = TRUE)
  expect_identical(rc_plotly_preload_mode(), "session_cached")
})

test_that("'session': downloaded by the page, run by the session through Shiny's message queue", {
  old <- options(ribocrypt.observatory_plotly_preload = "session"); on.exit(options(old), add = TRUE)
  expect_identical(rc_plotly_preload_mode(), "session")
  link <- rc_observatory_plotly_preload(TRUE, FALSE)
  main <- rc_plotly_main_dependency()
  expect_identical(link$name, "link")
  expect_identical(link$attribs$rel, "preload")
  expect_identical(link$attribs$as, "script")
  # the URL Shiny builds for the dependency, so the session's load is served from the preload
  expect_identical(link$attribs$href, paste0(main$name, "-", main$version, "/", main$script))
  app <- shiny::shinyApp(htmltools::tagList(link, plotly::plotlyOutput("p")), function(input, output, session) {})
  page <- app$httpHandler(list(REQUEST_METHOD = "GET", PATH_INFO = "/", QUERY_STRING = ""))$content
  expect_false(grepl("<script[^>]*plotly-latest.min.js", page))     # not run by the page
  expect_false(grepl(paste0("plotly-main[", main$version, "]"), page, fixed = TRUE))  # not registered: the session loads it
  sent <- list()
  session <- shiny::MockShinySession$new()
  session$sendInsertUI <- function(selector, multiple, where, content) sent[[length(sent) + 1L]] <<- list(selector = selector, where = where, content = content)
  expect_true(rc_plotly_session_load(session))
  expect_length(sent, 1L)
  expect_identical(sent[[1]]$selector, "head")
  expect_identical(vapply(sent[[1]]$content$deps, `[[`, "", "name"), "plotly-main")
  expect_false(rc_plotly_session_load(session, enabled = FALSE))
  options(ribocrypt.observatory_plotly_preload = "defer")
  expect_false(rc_plotly_session_load(session))
  expect_length(sent, 1L)
  options(ribocrypt.observatory_plotly_preload = "nonsense")
  expect_error(rc_plotly_preload_mode(), "Invalid")
})

test_that("Plotly can be preloaded with a deferred script", {
  old <- options(ribocrypt.observatory_plotly_preload = "defer"); on.exit(options(old), add = TRUE)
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

test_that("Plotly can be loaded from a content-versioned static URL cached for a year ('cached')", {
  old <- options(ribocrypt.observatory_plotly_preload = "cached"); on.exit(options(old), add = TRUE)
  asset <- rc_plotly_cached_asset()
  main <- rc_plotly_main_dependency()
  hash <- substr(unname(tools::md5sum(file.path(asset$dir, asset$script))), 1L, 10L)
  expect_identical(asset$prefix, paste0("rc-plotly-", main$version, "-", hash))  # file content in the URL
  expect_identical(asset$headers[["Cache-Control"]], "public, max-age=31536000, immutable")
  deps <- rc_observatory_plotly_preload(TRUE, FALSE)
  plain <- plotly::plot_ly()$dependencies
  expect_identical(vapply(deps, `[[`, "", "name"), vapply(plain, `[[`, "", "name"))
  expect_identical(Filter(function(d) d$name != "plotly-main", deps), Filter(function(d) d$name != "plotly-main", plain))
  cached <- Filter(function(d) d$name == "plotly-main", deps)[[1]]
  expect_identical(cached$version, main$version)  # same registration, so the first plot does not load it again
  app <- rc_static_asset_route(shiny::shinyApp(htmltools::tagList(deps, plotly::plotlyOutput("p")),
                                               function(input, output, session) {}))
  page <- app$httpHandler(list(REQUEST_METHOD = "GET", PATH_INFO = "/", QUERY_STRING = ""))$content
  expect_match(page, paste0("<script src=\"", asset$prefix, "/", asset$script, "\" defer></script>"), fixed = TRUE)
  expect_match(page, paste0("plotly-main[", main$version, "]"), fixed = TRUE)
  expect_equal(lengths(regmatches(page, gregexpr("plotly-latest.min.js", page, fixed = TRUE))), 1L)
  # served (here from R: no httpuv server in tests) with the long Cache-Control
  res <- app$httpHandler(list(REQUEST_METHOD = "GET", PATH_INFO = paste0("/", asset$prefix, "/", asset$script), QUERY_STRING = ""))
  expect_equal(res$status, 200L)
  expect_identical(res$headers[["Cache-Control"]], "public, max-age=31536000, immutable")
  expect_match(res$headers[["Content-Type"]], "javascript", fixed = TRUE)
  expect_identical(res$body, readBin(asset$file, "raw", file.size(asset$file)))
  # other modes keep the app's handler unchanged
  options(ribocrypt.observatory_plotly_preload = "session")
  plain_app <- shiny::shinyApp(htmltools::tagList(), function(input, output, session) {})
  expect_identical(rc_static_asset_route(plain_app)$httpHandler, plain_app$httpHandler)
})

test_that("'session_cached': each session loads Plotly from the content-versioned cached URL", {
  old <- options(ribocrypt.observatory_plotly_preload = "session_cached"); on.exit(options(old), add = TRUE)
  asset <- rc_plotly_cached_asset()
  link <- rc_observatory_plotly_preload(TRUE, FALSE)
  expect_identical(link$attribs$rel, "preload")
  expect_identical(link$attribs$href, paste0(asset$prefix, "/", asset$script))
  sent <- list()
  session <- shiny::MockShinySession$new()
  session$sendInsertUI <- function(selector, multiple, where, content) sent[[length(sent) + 1L]] <<- content
  expect_true(rc_plotly_session_load(session))
  dep <- sent[[1]]$deps[[1]]
  expect_identical(dep$name, "plotly-main")
  expect_identical(dep$version, rc_plotly_main_dependency()$version)
  expect_identical(dep$src$href, asset$prefix)  # same URL as the preload, served with the long Cache-Control
  app <- rc_static_asset_route(shiny::shinyApp(htmltools::tagList(link), function(input, output, session) {}))
  res <- app$httpHandler(list(REQUEST_METHOD = "GET", PATH_INFO = paste0("/", asset$prefix, "/", asset$script), QUERY_STRING = ""))
  expect_identical(res$headers[["Cache-Control"]], "public, max-age=31536000, immutable")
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

test_that("translon table with links has the columns and links of the direct render path", {
  dt <- data.table::data.table(ID = c("pep1", "pep2"), external_gene_name = c("ATF4", "GCN4"), ensembl_gene_id = c("ENSG1", "ENSG2"),
                               ensembl_tx_name = c("ENST1", "ENST2"), coordinates = c("chr1:1-30:+", "chr2:5-40:-"), type = c("uORF", "dORF"))
  data.table::setattr(dt, "exp", "all_merged-Homo_sapiens")
  with_links <- translon_table_with_links(dt, "https://ribocrypt.org")
  expect_identical(names(with_links)[1:2], c("link", "ID"))
  expect_setequal(names(with_links), c("link", names(dt)))
  expect_match(with_links$link[2], "^<a href=.*target=\"_blank\">pep2</a>$")  # the ID, not a row number (QA 2026-12-26)
  expect_match(with_links$link[1], "all_merged-Homo_sapiens", fixed = TRUE)
  session <- list(ns = shiny::NS("t"), clientData = list(url_protocol = "https:", url_hostname = "ribocrypt.org", url_port = "", url_pathname = "/"))
  host <- getHostFromURL(session)
  direct <- render_translon_datatable(dt, session, selection = "single")
  cached <- render_translon_datatable(translon_table_with_links(dt, host), session, add_links = FALSE, selection = "single")
  expect_identical(direct$x$data, cached$x$data)
  expect_identical(direct$x$options$columnDefs, cached$x$options$columnDefs)
  no_id <- translon_table_with_links(dt[, !"ID"], "https://ribocrypt.org")
  expect_identical(no_id$ID, c("", ""))
})

test_that("memo entries of access-controlled sessions are separate from public ones", {
  expect_identical(rc_access_memo_scope(), "public")
  session <- shiny::MockShinySession$new()
  session$userData$ribocrypt_access <- list(catalog = data.frame(experiment = "a"))
  scope <- shiny::withReactiveDomain(session, rc_access_memo_scope())
  expect_false(identical(scope, "public"))
  session$userData$ribocrypt_access <- list(catalog = data.frame(experiment = "b"))
  expect_false(identical(shiny::withReactiveDomain(session, rc_access_memo_scope()), scope))
})

test_that("the page embeds the Home message the session would send, and home.js draws it once", {
  rc_app_memo_clear("home")
  all_exp <- data.table::data.table(name = c("all_samples-Homo_sapiens", "PRJ1-mus_musculus"), organism = c("Homo sapiens", "Mus musculus"))
  meta <- data.table::data.table(ScientificName = c("Homo sapiens", "Homo sapiens", "Mus musculus"),
                                 Run = c("SRR1", "SRR2", "SRR3"), BioProject = c("P1", "P1", "P2"))
  expect_null(rc_home_preload_ui(FALSE, all_exp, meta))
  tag <- rc_home_preload_ui(TRUE, all_exp, meta, "all_samples-Homo_sapiens")
  expect_identical(tag$attribs$id, "rc-home-preload")
  expect_identical(tag$attribs$type, "application/json")
  embedded <- jsonlite::fromJSON(as.character(tag$children[[1]]), simplifyVector = FALSE)
  data <- rc_home_data_cached(all_exp, meta, "all_samples-Homo_sapiens")
  sent <- rc_home_message(data, phone = FALSE)
  expect_identical(unlist(embedded$catalog$name), data$catalog$name)
  expect_identical(unlist(embedded$catalog$libraries), data$catalog$libraries)
  expect_identical(embedded$totals, lapply(sent$totals, as.integer))
  expect_null(embedded$phone)                                 # set in the browser from the user agent
  expect_identical(sent$phone, FALSE)
  expect_identical(embedded$catalog$collection[[2]], NULL)    # NA -> null, as in the session message
  expect_false(grepl("</", as.character(tag$children[[1]]), fixed = TRUE))
  js <- paste(readLines(system.file("home", "home.js", package = "RiboCrypt")), collapse = "\n")
  expect_match(js, "getElementById('rc-home-preload')", fixed = TRUE)
  expect_match(js, "receive.sig === sig", fixed = TRUE)       # same data from the session: no redraw
  expect_match(js, "Android|iPhone|iPad|iPod", fixed = TRUE)  # the server's phone rule
})

test_that("the page script opens the tab the server would switch to (hash tabs and level requests)", {
  tag <- rc_early_tab_script()
  expect_identical(tag$name, "script")
  js <- as.character(tag$children[[1]])
  expect_match(js, "#navbarID a[data-value]", fixed = TRUE)
  expect_match(js, "bootstrap.Tab.getOrCreateInstance", fixed = TRUE)
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  queries <- c("level=single_locus&target=browser&locus=ENST1", "level=single_locus&target=megabrowser&locus=ENST1&collection=x",
               "level=single_locus&locus=ENST1", "level=single_locus&target=ortholog&locus=ENSG1",
               "level=meta_loci&locus_set=stored%3ATIS", "level=global", "level=translons&organism=Homo%20sapiens&translon=pep1",
               "level=qc&run=SRR1", "level=qc&study=PRJ1", "level=data&run=SRR1", "level=data&study=PRJ1", "level=data",
               "level=data&run=SRR1&study=PRJ1", "motif=TIS", "level=select",
               # old Select > Browse links and the mode alias open Single locus > Tracks
               "level=select&tab=Browse", "level=select&tab=Browse&locus=ENST1", "level=select&view=browser&locus=ENST1",
               "level=single_locus&mode=tracks&locus=ENST1", "level=single_locus&mode=heatmap&target=browser&locus=ENST1", "dff=all_merged-Homo_sapiens&gene=ATF4&go=TRUE", "")
  expected <- vapply(queries, function(q) {
    r <- suppressWarnings(rc_view_request_from_url(shiny::parseQueryString(q)))
    if (is.null(r)) "null" else rc_view_request_tab(r)
  }, character(1), USE.NAMES = FALSE)
  script <- sprintf("const t = require(%s); console.log(JSON.stringify(%s.map(q => String(t.tabForQuery('?' + q)))));",
                    jsonlite::toJSON(system.file("js", "early_tab.js", package = "RiboCrypt"), auto_unbox = TRUE),
                    jsonlite::toJSON(queries))
  got <- jsonlite::fromJSON(system2(node, c("-e", shQuote(script)), stdout = TRUE))
  expect_identical(got, expected)
  hashes <- sprintf("const t = require(%s); console.log(JSON.stringify(['#home', '#Samples', '#Predicted%%20Translons', '#MegaBrowser?motif=TIS', '', '#'].map(h => String(t.tabForHash(h)))));",
                    jsonlite::toJSON(system.file("js", "early_tab.js", package = "RiboCrypt"), auto_unbox = TRUE))
  expect_identical(jsonlite::fromJSON(system2(node, c("-e", shQuote(hashes)), stdout = TRUE)),
                   c("home", "Samples", "Predicted Translons", "null", "null", "null"))
})

test_that("megabrowser_request_start: same gene only selects the isoform, same locus plots at once", {
  locus <- list(gene = "ATF4-ENSG00000128272", tx = "ENST00000337304")
  expect_identical(RiboCrypt:::megabrowser_request_start(NULL, NULL, locus), "gene")  # module starting
  expect_identical(RiboCrypt:::megabrowser_request_start("", "", locus), "gene")
  expect_identical(RiboCrypt:::megabrowser_request_start("GAPDH-ENSG00000111640", "ENST00000337304", locus), "gene")
  expect_identical(RiboCrypt:::megabrowser_request_start("ATF4-ENSG00000128272", "ENST00000674920", locus), "tx")
  expect_identical(RiboCrypt:::megabrowser_request_start("ATF4-ENSG00000128272", "", locus), "tx")
  expect_identical(RiboCrypt:::megabrowser_request_start("ATF4-ENSG00000128272", "ENST00000337304", locus), "plot")
})

test_that("on_first_tab prewarm_on: modules are built after a visit to the trigger tab, before their own tab", {
  skip_if_not_installed("later")
  built <- 0L
  shiny::testServer(function(input, output, session) {
    RiboCrypt:::on_first_tab(input, "MegaBrowser", function() built <<- built + 1L,
                             prewarm = 0, session = session, prewarm_on = "tutorial")
  }, {
    session$setInputs(navbarID = "home")
    later::run_now(0.2)
    expect_identical(built, 0L)          # not prewarmed outside the trigger tab
    session$setInputs(navbarID = "tutorial")
    for (i in 1:5) later::run_now(0.1)
    expect_identical(built, 1L)          # prewarmed on the Tutorial
    session$setInputs(navbarID = "MegaBrowser")
    expect_identical(built, 1L)          # built once
  })
})
