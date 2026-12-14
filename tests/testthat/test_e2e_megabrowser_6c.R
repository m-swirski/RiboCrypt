# End-to-end browser tests of the MegaBrowser (Single locus > Heatmap) and paper Fig. 6C (ATF4 footprints of every human
# library ranked by ISR score). Browser tier: they start the real app from this checkout on the server data and click
# its controls in headless Chromium (Playwright), so they run only with RC_BROWSER_TESTS=1
# (`Rscript tools/run_tests.R --tier browser`, or `--browser` to add them to another tier); otherwise every test skips.
#
# Pieces: browser/run_app_e2e.R starts the app (human + yeast collections only), browser/megabrowser_e2e.cjs clicks and
# records the state after each step (traces of the heatmap / profile / gene-model / sidebar plots, row and library
# counts, inputs, Shiny errors, notifications, JS errors); the assertions are here.
# Environment: RC_E2E_NODE_MODULES (dir with @playwright/test), RC_E2E_BROWSERS (PLAYWRIGHT_BROWSERS_PATH),
# RC_E2E_URL (use an already running app instead of starting one), RC_E2E_BUDGET_OWNER (resource_budget.py group for
# the app's memory claim, default "hakon"; "" = no claim), RC_E2E_OUT (directory for logs, JSON and screenshots).
# Runtime about 3-4 min (app start ~35 s, ~8 GB RSS).

e2e <- new.env()
e2e_tester <- "~/shared_workspace/open_workspace/claude-megafst/ribocrypt_ui_tester"

e2e_skip <- function() {
  skip_if_not(identical(Sys.getenv("RC_BROWSER_TESTS"), "1"), "browser tier: set RC_BROWSER_TESTS=1 (tools/run_tests.R --tier browser)")
  skip_on_cran()
  skip_if_not(nzchar(Sys.which("node")), "node not installed")
  skip_if_not(requireNamespace("processx", quietly = TRUE), "processx not installed")
  e2e$modules <- path.expand(Sys.getenv("RC_E2E_NODE_MODULES", file.path(e2e_tester, "node_modules")))
  e2e$browsers <- path.expand(Sys.getenv("RC_E2E_BROWSERS", file.path(e2e_tester, "browsers")))
  skip_if_not(dir.exists(file.path(e2e$modules, "@playwright", "test")), "@playwright/test not found (RC_E2E_NODE_MODULES)")
  skip_if_not(file.exists(path.expand("~/livemount/Bio_data/NGS_pipeline/metadata_done_samples_extended.csv")), "server data not on this machine")
}

e2e_pkg <- function() {
  p <- Sys.getenv("RC_E2E_PKG")
  if (nzchar(p)) return(normalizePath(p))
  normalizePath(test_path("..", ".."))
}

# Start the app once per file (first test that needs it); stopped with its whole process tree when the file ends.
e2e_app <- function() {
  if (!is.null(e2e$url)) return(e2e$url)
  if (nzchar(Sys.getenv("RC_E2E_URL"))) return(e2e$url <- Sys.getenv("RC_E2E_URL"))
  e2e$out <- Sys.getenv("RC_E2E_OUT", file.path(tempdir(), "rc_e2e"))
  dir.create(e2e$out, recursive = TRUE, showWarnings = FALSE)
  port <- httpuv::randomPort(min = 20000, max = 40000)
  e2e$log <- file.path(e2e$out, sprintf("app_%d.log", port))
  cmd <- c("Rscript", test_path("browser", "run_app_e2e.R"))
  owner <- Sys.getenv("RC_E2E_BUDGET_OWNER", "hakon")
  budget <- path.expand("~/shared_workspace/open_workspace/agent_mail/resources/resource_budget.py")
  if (nzchar(owner) && file.exists(budget))  # memory claim for the app (~8 GB RSS with the human collection)
    cmd <- c("python3", budget, "run", "--owner", owner, "--agent", "rc-e2e-tests", "--mem", "15", "--cpus", "2",
             "--hours", "1", "--note", "RiboCrypt browser tests (test_e2e_megabrowser_6c.R)", "--", cmd)
  e2e$proc <- processx::process$new(cmd[1], cmd[-1], stdout = e2e$log, stderr = "2>&1", cleanup_tree = TRUE,
                                    env = c("current", RC_E2E_PORT = port, RC_E2E_PKG = e2e_pkg()))
  withr::defer({ if (e2e$proc$is_alive()) e2e$proc$kill_tree() }, envir = testthat::teardown_env())
  deadline <- Sys.time() + 600
  repeat {
    log <- if (file.exists(e2e$log)) readLines(e2e$log, warn = FALSE) else character()
    if (any(grepl("Listening on", log))) break
    if (!e2e$proc$is_alive() || any(grepl("Execution halted|refused", log)) || Sys.time() > deadline) {
      e2e$failed <- paste(tail(log, 15), collapse = "\n")
      stop("RiboCrypt app did not start (log ", e2e$log, "):\n", e2e$failed)
    }
    Sys.sleep(2)
  }
  e2e$url <- sprintf("http://127.0.0.1:%d/", port)
}

# Run driver scenarios; returns the step rows (list). App-log errors written during the run are attached.
e2e_run <- function(scenarios) {
  url <- e2e_app()
  out <- file.path(e2e$out %||% tempdir(), paste0(paste(scenarios, collapse = "_"), ".json"))
  log_from <- if (!is.null(e2e$log) && file.exists(e2e$log)) length(readLines(e2e$log, warn = FALSE)) else 0L
  shots <- file.path(e2e$out %||% tempdir(), "shots"); dir.create(shots, showWarnings = FALSE, recursive = TRUE)
  res <- processx::run("node", c(test_path("browser", "megabrowser_e2e.cjs"), url, out, paste(scenarios, collapse = ",")),
                       env = c("current", NODE_PATH = e2e$modules, PLAYWRIGHT_BROWSERS_PATH = e2e$browsers, RC_E2E_SHOTS = shots),
                       error_on_status = FALSE, timeout = 900)
  expect_equal(res$status, 0L, info = paste("driver:", substr(res$stderr, 1, 2000)))
  rows <- jsonlite::fromJSON(out, simplifyVector = FALSE)
  app_errors <- character()
  if (!is.null(e2e$log) && file.exists(e2e$log)) {
    log <- readLines(e2e$log, warn = FALSE)
    new <- log[seq_along(log) > log_from]
    app_errors <- grep("^Error|Warning: Error in|Execution halted|^\\s*Error in ", new, value = TRUE)
  }
  attr(rows, "app_errors") <- app_errors
  attr(rows, "stderr") <- res$stderr
  rows
}

`%||%` <- function(a, b) if (is.null(a)) b else a
e2e_step <- function(rows, scenario, step) {
  hit <- Filter(function(r) identical(r$scenario, scenario) && identical(r$step, step), rows)
  if (length(hit) != 1L) stop("no step '", step, "' in scenario ", scenario)
  hit[[1]]
}
e2e_counts <- function(s) {  # "5,712 libraries | 5 rows | 1,338 positions" -> c(libraries, rows, positions|regions)
  num <- function(re) { m <- regmatches(s$counts, regexec(re, s$counts))[[1]]; if (length(m) < 2) NA_real_ else as.numeric(gsub(",", "", m[2])) }
  c(libraries = num("([0-9,]+)( of [0-9,]+)? librar"), rows = num("([0-9,]+) rows?\\b"),
    positions = num("([0-9,]+) positions"), regions = num("([0-9,]+) regions"))
}
e2e_heatmap <- function(s) Filter(function(t) identical(t$type, "heatmap"), s$mid)
e2e_names <- function(traces) unlist(lapply(traces, function(t) t$name))
e2e_text <- function(traces) unlist(lapply(traces, function(t) unlist(t$text)))

# Every step: the driver action worked, no Shiny / JS / app-log error, session connected; after the first Plot also the
# heatmap drawn and visible with as many rows as the row count says.
e2e_expect_clean <- function(rows) {
  for (r in rows) {
    what <- paste0(r$scenario, " / ", r$step)
    expect_false(isTRUE(r$skipped), info = paste(what, "skipped after an earlier failure"))
    if (isTRUE(r$skipped)) next
    expect_null(r$error, info = what)
    s <- r$state
    expect_length(unlist(r$js_errors), 0)
    expect_length(unlist(s$shiny_errors), 0)
    expect_length(unlist(s$output_errors), 0)
    types <- vapply(s$notifications, function(n) n$type, "")
    expect_false(any(types == "error"), info = paste(what, ":", paste(vapply(s$notifications, function(n) n$text, ""), collapse = " | ")))
    expect_false(isTRUE(s$disconnected), info = what)
    if (identical(r$step, "open")) next   # no plot before the first Plot (plot_on_start = FALSE; a warm cache may draw one)
    expect_true(isTRUE(s$mid_visible), info = paste(what, ": heatmap not visible"))
    h <- e2e_heatmap(s)
    expect_length(h, 1)
    if (length(h)) expect_equal(h[[1]]$rows, unname(e2e_counts(s)["rows"]), info = paste(what, ":", s$counts))
  }
  expect_length(attr(rows, "app_errors"), 0)
  if (length(attr(rows, "app_errors"))) message("app log errors:\n", paste(attr(rows, "app_errors"), collapse = "\n"))
}

test_that("Fig. 6C: human ATF4 heatmap renders, the paper preset ranks every library by ISR score", {
  e2e_skip()
  rows <- e2e_run("human_6c")
  e2e_expect_clean(rows)
  plotted <- e2e_step(rows, "human_6c", "plot ATF4")$state
  expect_identical(plotted$inputs$dff, "all_samples-Homo_sapiens")
  expect_match(plotted$inputs$gene, "^ATF4")
  n <- e2e_counts(plotted)
  expect_gt(n[["libraries"]], 3000)                      # ~5.7k human libraries with >= 100 reads on ATF4
  expect_equal(n[["rows"]], n[["libraries"]])            # one row per library (k-means order, not collapsed)
  expect_gt(n[["positions"]], 1000)                      # leader + CDS of ENST00000674920
  expect_true(length(plotted$top) > 0 && length(plotted$bottom) > 0)
  expect_true("ENST00000674920" %in% e2e_text(plotted$bottom))

  preset <- e2e_step(rows, "human_6c", "paper preset 6C")$state
  expect_identical(preset$inputs$tx, "ENST00000674920")
  expect_identical(preset$inputs$rank_by, "ISR_noATF4")
  expect_true(isTRUE(preset$inputs$anchor_fc))
  expect_identical(preset$inputs$view_window, "27:582")
  p <- e2e_counts(preset)
  # min. 100 reads inside the 27:582 window: fewer libraries than the plain plot (paper: 4,578 human libraries)
  expect_gt(p[["libraries"]], 3000)
  expect_lte(p[["libraries"]], n[["libraries"]])
  expect_equal(p[["rows"]], p[["libraries"]])
  message(sprintf("Fig. 6C: %s libraries ranked by ISR score (plain ATF4 plot: %s)", p[["libraries"]], n[["libraries"]]))
  expect_true(all(c("Reference 0-50%", "Top 5%") %in% e2e_names(preset$top)))      # anchor fold-change profiles
  expect_true(any(grepl("stress|starvation", e2e_names(preset$side), ignore.case = TRUE)))  # known-stress sidebar
})

test_that("Collapsed clusters: one row per k-means cluster, back to one row per library, follows K", {
  e2e_skip()
  rows <- e2e_run("human_clusters")
  e2e_expect_clean(rows)
  st <- function(step) e2e_counts(e2e_step(rows, "human_clusters", step)$state)
  full <- st("plot ATF4")
  on <- st("collapse clusters on")
  expect_equal(on[["rows"]], 5)                           # K-means clusters slider default
  expect_equal(on[["libraries"]], full[["libraries"]])    # still counts every library
  expect_equal(on[["positions"]], full[["positions"]])
  expect_equal(st("collapse clusters off")[["rows"]], full[["rows"]])
  k3 <- e2e_step(rows, "human_clusters", "k-means 3 + plot")$state
  expect_equal(k3$inputs$clusters, 3)
  expect_equal(e2e_counts(k3)[["rows"]], full[["rows"]])
  expect_equal(st("collapse clusters on (k = 3)")[["rows"]], 3)
  side <- e2e_step(rows, "human_clusters", "collapse clusters on")$state$side
  expect_true(all(vapply(Filter(function(t) identical(t$type, "heatmap"), side), function(t) t$n, 1) == 5))  # sidebar follows
})

test_that("Translons on, collapse translons on / off (alone and with collapsed clusters)", {
  e2e_skip()
  rows <- e2e_run("human_translons")
  e2e_expect_clean(rows)
  st <- function(step) e2e_step(rows, "human_translons", step)$state
  on <- st("translons on + plot")
  expect_true(isTRUE(on$inputs$add_translon))
  expect_true(any(grepl("^T[0-9]+$", e2e_text(on$bottom))))   # predicted translons in the gene-model track
  base_positions <- e2e_counts(on)[["positions"]]
  col <- st("collapse translons on")
  cc <- e2e_counts(col)
  expect_gt(cc[["regions"]], 1)                                # one column per translon region
  expect_true(is.na(cc[["positions"]]))
  expect_equal(cc[["rows"]], cc[["libraries"]])
  expect_true(any(vapply(col$bottom, function(t) identical(t$type, "bar"), TRUE)))   # translon annotation track
  expect_true(any(grepl("uORF|CDS", e2e_text(col$bottom))))
  expect_equal(length(e2e_text(col$bottom)), cc[["regions"]])
  both <- e2e_counts(st("collapse translons + clusters"))
  expect_equal(both[["rows"]], 5)
  expect_equal(both[["regions"]], cc[["regions"]])
  expect_equal(e2e_counts(st("collapse clusters off"))[["rows"]], cc[["rows"]])
  off <- st("collapse translons off")
  expect_equal(e2e_counts(off)[["positions"]], base_positions)
  expect_true(any(grepl("^T[0-9]+$", e2e_text(off$bottom))))
})

test_that("Combinations: yeast GCN4 normalisations, regions, frames, ordering, summary track; Fig. 6C preset + collapse + cpm", {
  e2e_skip()
  rows <- e2e_run(c("yeast_combos", "human_6c_combo"))
  e2e_expect_clean(rows)
  y <- function(step) e2e_step(rows, "yeast_combos", step)$state
  first <- y("yeast GCN4 plot")
  expect_identical(first$inputs$dff, "all_samples-Saccharomyces_cerevisiae")
  expect_match(first$inputs$gene, "^GCN4")
  expect_gt(e2e_counts(first)[["libraries"]], 100)
  for (norm in c("cpm", "zscore", "region_share", "none")) {
    s <- y(paste("normalization", norm))
    expect_identical(s$inputs$normalization, norm)
    expect_equal(e2e_counts(s)[c("libraries", "positions")], e2e_counts(first)[c("libraries", "positions")])
  }
  cds <- y("region cds")
  expect_identical(cds$inputs$region_type, "cds")
  expect_lt(e2e_counts(cds)[["positions"]], e2e_counts(first)[["positions"]])   # cds is shorter than leader+cds
  mrna <- y("region mrna + split frames")
  expect_identical(mrna$inputs$region_type, "mrna")
  expect_true(isTRUE(mrna$inputs$frame))
  expect_gte(e2e_counts(mrna)[["positions"]], e2e_counts(cds)[["positions"]])
  expect_equal(e2e_counts(y("collapse clusters (frames)"))[["rows"]], 5)
  ord <- y("order by INHIBITOR only + plot")
  expect_identical(unlist(ord$inputs$metadata), "INHIBITOR")
  expect_false(isTRUE(ord$inputs$collapsed_clusters))
  sm <- y("summary track + frames off + plot")
  expect_true(isTRUE(sm$inputs$summary_track))
  expect_false(isTRUE(sm$inputs$frame))

  h <- function(step) e2e_step(rows, "human_6c_combo", step)$state
  preset <- e2e_counts(h("paper preset 6C"))
  blocks <- h("preset + collapse clusters")
  expect_identical(blocks$inputs$rank_by, "ISR_noATF4")
  expect_equal(e2e_counts(blocks)[["rows"]], 3)        # rank blocks 0-50 / 50-90 / 90-100 % (breakpoints "50,90")
  expect_equal(e2e_counts(h("preset + collapse clusters off"))[["rows"]], preset[["rows"]])
  cpm <- h("preset + normalization cpm + plot")
  expect_identical(cpm$inputs$normalization, "cpm")
  expect_identical(cpm$inputs$rank_by, "ISR_noATF4")
  expect_equal(e2e_counts(cpm)[["libraries"]], preset[["libraries"]])
})

test_that("Daily QA 2026-12-14 D1: Heatmap 'Meta-loci of this set' navigates (in flight, settled, expanded, link, twice)", {
  e2e_skip()
  sc <- c("human_6c_handoff", "human_6c_handoff_settled", "human_6c_handoff_expanded", "human_6c_link_handoff", "human_6c_handoff_twice")
  rows <- e2e_run(sc)
  for (r in rows) {
    what <- paste0(r$scenario, " / ", r$step)
    expect_false(isTRUE(r$skipped), info = what)
    expect_null(r$error, info = what)
    expect_length(unlist(r$js_errors), 0)
    expect_false(isTRUE(r$state$disconnected), info = what)
  }
  last <- c(human_6c_handoff = "collapse, Meta-loci at once (redraw in flight)", human_6c_handoff_settled = "Meta-loci after the collapsed render",
            human_6c_handoff_expanded = "Meta-loci after expanding", human_6c_link_handoff = "collapse, Copy link + Meta-loci at \"3 rows\"",
            human_6c_handoff_twice = "Meta-loci (second, same set)")
  for (s in names(last)) {
    st <- e2e_step(rows, s, last[[s]])$state
    expect_identical(st$nav, "metalocus", info = s)                                  # routed, not only acknowledged
    expect_match(st$metaloci_text, "4,5[0-9][0-9] libraries in 1 group", info = s)  # the plotted cohort, not 6,7xx
    sent <- Filter(function(n) grepl("^Sent the 4,5[0-9][0-9] libraries plotted", n$text), st$notifications)
    expect_true(length(sent) >= 1L, info = paste(s, ": acknowledgement after routing"))
  }
  message("D1: handoff button disabled 150 ms after collapsing: ",
          e2e_step(rows, "human_6c_handoff", last[["human_6c_handoff"]])$state$disabled_during_redraw)
})
