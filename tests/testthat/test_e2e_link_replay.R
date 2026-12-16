# End-to-end link replay (link audit 2026-12-16): build a view in the UI, Copy link, open the link in a NEW browser
# context (fresh profile, new Shiny session) and compare the applied state and a result signature (counts, positions,
# rows). Browser tier only (RC_BROWSER_TESTS=1: `Rscript tools/run_tests.R --tier browser`); otherwise every test skips.
# Driver: browser/link_replay_e2e.cjs (records, never asserts). App: RC_E2E_URL (an already running app), else
# browser/run_app_e2e.R from this checkout with RC_E2E_ORGANISMS (collections, default human + yeast) and RC_E2E_MERGED
# (extra merged-only species for Orthologs, default mouse + rat). Runtime ~5-8 min (app start ~40 s, ~8 GB RSS).

lr <- new.env()
lr_tester <- "~/shared_workspace/open_workspace/claude-megafst/ribocrypt_ui_tester"

lr_skip <- function() {
  skip_if_not(identical(Sys.getenv("RC_BROWSER_TESTS"), "1"), "browser tier: set RC_BROWSER_TESTS=1 (tools/run_tests.R --tier browser)")
  skip_on_cran()
  skip_if_not(nzchar(Sys.which("node")), "node not installed")
  skip_if_not(requireNamespace("processx", quietly = TRUE), "processx not installed")
  lr$modules <- path.expand(Sys.getenv("RC_E2E_NODE_MODULES", file.path(lr_tester, "node_modules")))
  lr$browsers <- path.expand(Sys.getenv("RC_E2E_BROWSERS", file.path(lr_tester, "browsers")))
  skip_if_not(dir.exists(file.path(lr$modules, "@playwright", "test")), "@playwright/test not found (RC_E2E_NODE_MODULES)")
  skip_if_not(file.exists(path.expand("~/livemount/Bio_data/NGS_pipeline/metadata_done_samples_extended.csv")), "server data not on this machine")
}

lr_app <- function() {
  if (!is.null(lr$url)) return(lr$url)
  lr$out <- Sys.getenv("RC_E2E_OUT", file.path(tempdir(), "rc_e2e_links"))
  dir.create(lr$out, recursive = TRUE, showWarnings = FALSE)
  if (nzchar(Sys.getenv("RC_E2E_URL"))) return(lr$url <- Sys.getenv("RC_E2E_URL"))
  port <- httpuv::randomPort(min = 20000, max = 40000)
  lr$log <- file.path(lr$out, sprintf("app_%d.log", port))
  cmd <- c("Rscript", test_path("browser", "run_app_e2e.R"))
  owner <- Sys.getenv("RC_E2E_BUDGET_OWNER", "hakon")
  budget <- path.expand("~/shared_workspace/open_workspace/agent_mail/resources/resource_budget.py")
  if (nzchar(owner) && file.exists(budget))
    cmd <- c("python3", budget, "run", "--owner", owner, "--agent", "rc-e2e-tests", "--mem", "15", "--cpus", "2",
             "--hours", "1", "--note", "RiboCrypt browser tests (test_e2e_link_replay.R)", "--", cmd)
  pkg <- if (nzchar(Sys.getenv("RC_E2E_PKG"))) normalizePath(Sys.getenv("RC_E2E_PKG")) else normalizePath(test_path("..", ".."))
  lr$proc <- processx::process$new(cmd[1], cmd[-1], stdout = lr$log, stderr = "2>&1", cleanup_tree = TRUE,
                                   env = c("current", RC_E2E_PORT = port, RC_E2E_PKG = pkg,
                                           RC_E2E_MERGED = Sys.getenv("RC_E2E_MERGED", "Mus_musculus,Rattus_norvegicus")))
  withr::defer({ if (lr$proc$is_alive()) lr$proc$kill_tree() }, envir = testthat::teardown_env())
  deadline <- Sys.time() + 600
  repeat {
    log <- if (file.exists(lr$log)) readLines(lr$log, warn = FALSE) else character()
    if (any(grepl("Listening on", log))) break
    if (!lr$proc$is_alive() || any(grepl("Execution halted|refused", log)) || Sys.time() > deadline)
      stop("RiboCrypt app did not start (log ", lr$log, "):\n", paste(tail(log, 15), collapse = "\n"))
    Sys.sleep(2)
  }
  lr$url <- sprintf("http://127.0.0.1:%d/", port)
}

# All scenarios run once (one driver call); each test reads its rows
lr_rows <- function() {
  if (!is.null(lr$rows)) return(lr$rows)
  url <- lr_app()
  scen <- Sys.getenv("RC_E2E_LINK_SCENARIOS", "heatmap_genomic,metaloci_side,translons_search,ortholog_empty,census_mouse,study_dialog")
  out <- file.path(lr$out, "link_replay.json")
  shots <- file.path(lr$out, "shots"); dir.create(shots, showWarnings = FALSE, recursive = TRUE)
  res <- processx::run("node", c(test_path("browser", "link_replay_e2e.cjs"), url, out, scen),
                       env = c("current", NODE_PATH = lr$modules, PLAYWRIGHT_BROWSERS_PATH = lr$browsers, RC_E2E_SHOTS = shots),
                       error_on_status = FALSE, timeout = 2400)
  if (res$status != 0L) message("driver: ", substr(res$stderr, 1, 2000))
  lr$rows <- jsonlite::fromJSON(out, simplifyVector = FALSE)
}
lr_get <- function(scenario, phase) {
  hit <- Filter(function(r) identical(r$scenario, scenario) && identical(r$phase, phase), lr_rows())
  if (length(hit) != 1L) stop("no row ", scenario, " / ", phase)
  hit[[1]]
}
# a phase ran, without errors, a lost session, or a "did not apply" warning
lr_clean <- function(r) {
  what <- paste(r$scenario, r$phase)
  expect_false(isTRUE(r$skipped), info = what)
  expect_null(r$error, info = what)
  s <- r$state
  expect_length(unlist(s$shiny_errors), 0)
  expect_length(unlist(s$output_errors), 0)
  expect_length(unlist(r$js_errors), 0)
  expect_false(isTRUE(s$disconnected), info = what)
  txt <- vapply(s$notifications, function(n) n$text, "")
  expect_false(any(grepl("did not apply|not available here", txt)), info = paste(what, ":", paste(txt, collapse = " | ")))
  expect_false(any(vapply(s$notifications, function(n) identical(n$type, "error"), TRUE)), info = what)
}
lr_num <- function(x, re) { m <- regmatches(x, regexec(re, x))[[1]]; if (length(m) < 2) NA_real_ else as.numeric(gsub(",", "", m[2])) }
lr_counts <- function(s) c(libraries = lr_num(s, "([0-9,]+)( of [0-9,]+)? librar"), rows = lr_num(s, "([0-9,]+) rows?\\b"),
                           positions = lr_num(s, "([0-9,]+) positions"))
lr_in <- function(st, id) st$inputs[[id]]

test_that("Heatmap: Genomic view + Collapse introns replay with the same 16 libraries, 2 rows and positions", {
  lr_skip()
  g <- lr_get("heatmap_genomic", "generate"); r <- lr_get("heatmap_genomic", "replay")
  lr_clean(g); lr_clean(r)
  expect_match(g$link, "hv=", fixed = TRUE)
  gc <- lr_counts(g$state$counts); rc <- lr_counts(r$state$counts); pc <- lr_counts(g$state$plain$counts)
  expect_equal(unname(gc[c("libraries", "rows")]), c(16, 2))
  expect_false(isTRUE(pc[["positions"]] == gc[["positions"]]))     # the toggles change the positions (audit: 149 -> 162)
  expect_true(isTRUE(lr_in(r$state, "browser_allsamp-viewMode"))); expect_true(isTRUE(lr_in(r$state, "browser_allsamp-collapsed_introns")))
  expect_equal(rc, gc)
  message(sprintf("Heatmap replay: %s (plain %s)", r$state$counts, g$state$plain$counts))
})

test_that("Meta-loci: Groups side by side, window and normalisation replay on the same 16 libraries / 2 groups", {
  lr_skip()
  g <- lr_get("metaloci_side", "generate"); r <- lr_get("metaloci_side", "replay")
  lr_clean(g); lr_clean(r)
  expect_identical(lr_in(g$state, "metalocus-tabs"), "Groups side by side")
  for (id in c("metalocus-tabs", "metalocus-normalise", "metalocus-motif", "metalocus-group_a", "metalocus-group_b"))
    expect_identical(lr_in(r$state, id), lr_in(g$state, id), info = id)
  expect_equal(unlist(lr_in(r$state, "metalocus-window")), c(-90, 120))
  expect_identical(sub("\\..*$", "", r$state$summary), sub("\\..*$", "", g$state$summary))   # "16 libraries in 2 group(s)"
  expect_match(g$state$summary, "16 libraries in 2 group", fixed = TRUE)
  expect_identical(r$state$overlay_traces, g$state$overlay_traces)
})

test_that("Translons: ATF4 table search and sort replay to the same rows", {
  lr_skip()
  g <- lr_get("translons_search", "generate"); r <- lr_get("translons_search", "replay")
  lr_clean(g); lr_clean(r)
  expect_identical(g$state$search_box, "ATF4")
  expect_match(g$state$info, "(of ", fixed = TRUE)
  expect_identical(r$state$search_box, "ATF4")
  expect_identical(r$state$info, g$state$info)
  expect_identical(r$state$sorted_header, g$state$sorted_header)
  expect_identical(r$state$first_ids, g$state$first_ids)
})

test_that("Orthologs: an explicitly empty comparator list replays empty (no fallback to mouse / rat)", {
  lr_skip()
  g <- lr_get("ortholog_empty", "generate"); r <- lr_get("ortholog_empty", "replay")
  lr_clean(g); lr_clean(r)
  expect_gt(length(unlist(g$state$before$inputs[["ortholog-targets"]])), 0)        # the default comparison had species
  expect_length(unlist(lr_in(g$state, "ortholog-targets")), 0)
  expect_match(g$link, "ov=", fixed = TRUE)
  expect_length(unlist(lr_in(r$state, "ortholog-targets")), 0)
  for (id in c("ortholog-ref_organism", "ortholog-gene", "ortholog-ref_tx")) expect_identical(lr_in(r$state, id), lr_in(g$state, id), info = id)
  expect_identical(r$state$species_in_plot, g$state$species_in_plot)
  expect_identical(r$state$summary_rows, g$state$summary_rows)
})

test_that("Atlas in numbers: the mouse / Fraction facet replays with the same counts", {
  lr_skip()
  g <- lr_get("census_mouse", "generate"); r <- lr_get("census_mouse", "replay")
  lr_clean(g); lr_clean(r)
  expect_match(g$link, "census_species=Mus%20musculus&census_by=FRACTION", fixed = TRUE)
  expect_identical(lr_in(r$state, "census-species"), "Mus musculus")
  expect_identical(lr_in(r$state, "census-by"), "FRACTION")
  expect_identical(r$state$note, g$state$note)
  expect_identical(r$state$label_title, g$state$label_title)
})

test_that("Studies: Copy study link reopens the PRJNA727298 card with its libraries", {
  lr_skip()
  g <- lr_get("study_dialog", "generate"); r <- lr_get("study_dialog", "replay")
  lr_clean(g); lr_clean(r)
  expect_match(g$link, "level=data&study=PRJNA727298", fixed = TRUE)
  expect_identical(r$state$title, "PRJNA727298")
  expect_identical(r$state$libraries, g$state$libraries)
  expect_identical(r$state$organism, g$state$organism)
})
