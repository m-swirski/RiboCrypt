# QA report 2027-01-01: the Read lengths link lost the selection; a highlight made while the page starts was lost.

rl_fixture <- function() {
  one <- function(i, l, n, f0, m) data.table::data.table(Run = paste0("SRR", 100 + i), mapper = m, read_length = l, psites = n * i,
    frame0 = n * i * f0, frame1 = n * i * (1 - f0) / 2, frame2 = n * i * (1 - f0) / 2, offset = -(12L + (i == 5L) + (m == "unique")))
  len <- data.table::rbindlist(unlist(unlist(lapply(1:8, function(i) lapply(c("all", "unique"), function(m)
    list(one(i, 28L, 600 + i, 0.7, m), one(i, 29L, 300, 0.6, m), one(i, 30L, 100, 0.5, m)))), recursive = FALSE), recursive = FALSE))
  qc <- data.table::data.table(Run = paste0("SRR", 101:108), study = paste0("P", rep(1:4, each = 2)),
    grade = c("A", "B", "A", "B", "A", "A", "C", "B"), INHIBITOR = "chx", register_bad = FALSE, best_frame_top = 0L,
    psites_unique = 1e6, psites_all = 1e6)
  list(lengths = len, table = qc, organism = "Homo sapiens", key = "k", source = "frames")
}

test_that("Read lengths link: a session without the sender's groups shows the same runs, groups, metric, order and filter", {
  d <- rl_fixture(); all_runs <- d$table$Run
  pinned <- list(breast = c("SRR105", "SRR102", "SRR107"), liver = c("SRR104", "SRR101"))
  s <- rc_subset(pinned, "Homo sapiens", label = "two tissues")
  shown <- function(subset, inputs, request = NULL) {
    out <- NULL; sent <- list()
    note <- function(session, inputId, ..., selected = NULL) sent[[inputId]] <<- selected
    local_mocked_bindings(updateSelectInput = note, updateRadioButtons = note, .package = "shiny")
    local_mocked_bindings(updateRadioGroupButtons = note, .package = "shinyWidgets")
    shiny::testServer(readlength_explorer_server, args = list(data = shiny::reactive(d), subset = shiny::reactive(subset),
                                                              request = shiny::reactive(request), max_rows = 100L), {
      do.call(session$setInputs, inputs)
      b <- binned()
      rows_of <- stats::setNames(lapply(b$runs, as.character), NULL)
      out <<- list(runs = rows_of, group = as.character(b$group), offset = unname(b$offset), share = unname(b$share),
                   status = as.character(output$status$html))
    })
    list(out = out, sent = sent)
  }
  defaults <- list(value = "share", group_by = "selection", sort_by = "main_length", mapper = "all", quality = "off")
  chosen <- list(value = "offset", group_by = "selection", sort_by = "depth", mapper = "unique", quality = "strict")
  sender <- shown(s, chosen)$out
  expect_identical(unlist(sender$runs), c("SRR105", "SRR102", "SRR104", "SRR101"))   # by depth in each group; grade C is filtered

  state <- list(subset = shiny::reactiveVal(s), request = shiny::reactiveVal(NULL), views = list())
  input <- c(list(`qc-tabs` = "readlengths"), stats::setNames(chosen, paste0("qc-readlengths-", names(chosen))))
  v <- shiny::isolate(rc_level_current_views(input, state)$qc())
  url <- app_share_link_url(v, base = "https://ribocrypt.org", collection = "all_samples-Homo_sapiens", explicit_scope = TRUE)
  expect_match(url, "[?&]subset=")
  expect_false(grepl("scope=all", url, fixed = TRUE))
  # the same encoding as the Collection tab
  col <- shiny::isolate(rc_level_current_views(list(`qc-tabs` = "collection", `qc-scope` = "subset"), state)$qc())
  expect_identical(rc_view_request_to_query(v)[["subset"]], rc_view_request_to_query(col)[["subset"]])

  back <- app_share_link_parse(url, known_runs = all_runs)$request
  expect_identical(qc_request_target(back)$tab, "readlengths")
  expect_identical(lapply(back$subset$groups, function(x) sort(as.character(x))), lapply(pinned, sort))
  expect_identical(rc_subset_group_names(back$subset), c("breast", "liver"))
  # the recipient's controls start at the defaults; what the link sets is what the module sends to them
  sent <- shown(back$subset, defaults, back)$sent
  applied <- utils::modifyList(defaults, sent)
  expect_identical(applied[names(chosen)], chosen)
  expect_identical(shown(back$subset, applied, back)$out, sender)
})

test_that("Read lengths link without a selection says all libraries; defaults stay out of the link", {
  state <- list(subset = shiny::reactiveVal(NULL), request = shiny::reactiveVal(NULL), views = list())
  v <- shiny::isolate(rc_level_current_views(list(`qc-tabs` = "readlengths", `qc-readlengths-value` = "share",
    `qc-readlengths-mapper` = "all", `qc-readlengths-quality` = "off"), state)$qc())
  expect_null(v$subset); expect_null(v$settings)
  expect_match(app_share_link_url(v, collection = "c", explicit_scope = TRUE), "scope=all", fixed = TRUE)
  expect_identical(readlength_share_choices()$quality, c("off", setdiff(unname(rc_quality_choices()), "off")))
})

test_that("the UMAP renderer keeps a highlight made before the server confirmed the map", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  withr::local_envvar(RIBOCRYPT_UMAP_CANVAS_JS = system.file("js", "umap_canvas.js", package = "RiboCrypt"))
  result <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "umap-early-highlight.cjs"))), stdout = TRUE, stderr = TRUE))
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
})

test_that("New group while the saved groups are restored: made once, after them, from the highlighted libraries", {
  runs <- paste0("SRR", 1:6)
  sel <- shiny::reactiveVal(NULL); is_ready <- shiny::reactiveVal(FALSE)
  args <- list(known_runs = shiny::reactive(runs), organism = shiny::reactive("Homo sapiens"), selection = shiny::reactive(sel()),
               ready = shiny::reactive(is_ready()))
  shiny::testServer(rc_selgroups_server, args = args, {
    r <- session$getReturned()
    expect_match(output$current, "Loading your last selection", fixed = TRUE)
    session$setInputs(new_name = "", add = 1)
    expect_length(r$state()$groups, 0L)                        # nothing is made from an unknown highlight
    r$state(rc_selgroups_add(rc_selgroups_empty(), c("SRR5", "SRR6"), "saved")); session$flushReact()
    sel(c("SRR1", "SRR2")); session$flushReact()
    expect_identical(rc_selgroups_names(r$state()), "saved")
    is_ready(TRUE); session$flushReact()
    expect_length(r$state()$groups, 2L)
    expect_identical(r$state()$groups[[1]]$runs, c("SRR5", "SRR6"))
    expect_identical(r$state()$groups[[2]]$runs, c("SRR1", "SRR2"))
    is_ready(FALSE); session$flushReact(); is_ready(TRUE); session$flushReact()
    expect_length(r$state()$groups, 2L)                        # one click, one group
  })
  # the browser never answers: the wait ends, the highlight is used
  sel(c("SRR3", "SRR4")); is_ready(FALSE)
  shiny::testServer(rc_selgroups_server, args = c(args, max_wait = 2), {
    r <- session$getReturned()
    session$setInputs(new_name = "mine", add = 1)
    expect_length(r$state()$groups, 0L)
    Sys.sleep(2.1); session$elapse(2500)
    expect_identical(rc_selgroups_names(r$state()), "mine")
    expect_identical(r$state()$groups[[1]]$runs, c("SRR3", "SRR4"))
  })
})

test_that("pending highlight: until the selection message with its nonce was applied", {
  expect_false(rc_umap_view_is_pending(NULL))
  expect_true(rc_umap_view_is_pending(list(n = 429, nonce = 1), 0))
  expect_false(rc_umap_view_is_pending(list(n = 429, nonce = 1), 1))
  expect_false(rc_umap_view_is_pending(list(n = 0, nonce = 2, dropped = TRUE), 0))
})
