# Optional extra browser track from a runtime-registered provider (mock providers only).

mock_provider <- function(rows = NULL, supports = NULL, fail = FALSE) {
  list(label = "Mock track", version = "m1", supports = supports,
       track = function(runs, display, organism, tx_id) {
         if (fail) stop("mock failure")
         rows
       })
}

# No test in this file may pick up a provider installed at the default location of the machine.
local({
  old <- options(RiboCrypt.track_provider_key = file.path(tempdir(), "no_such_key_file"))
  withr::defer(options(old), teardown_env())
})

reset_provider_cache <- function() {
  env <- RiboCrypt:::.rc_track_ext_env
  rm(list = ls(env), envir = env)
}

test_that("the feature is registered and gated like the other experimental features", {
  expect_true("track_ext1" %in% RiboCrypt:::rc_experimental_features())
  expect_false(RiboCrypt:::experimental_feature_enabled(NULL, "track_ext1"))
})

test_that("providers resolve from an object, an R file or a package name; bad ones are ignored", {
  reset_provider_cache()
  expect_null(RiboCrypt:::track_ext_resolve(NULL))
  p <- RiboCrypt:::track_ext_resolve(mock_provider())
  expect_equal(p$label, "Mock track")
  expect_warning(expect_null(RiboCrypt:::track_ext_resolve(list(label = "x"))), "invalid provider")
  expect_null(RiboCrypt:::track_ext_resolve("rcNoSuchPackage123"))
  expect_null(RiboCrypt:::track_ext_resolve(file.path(tempdir(), "missing_provider.R")))
  f <- tempfile(fileext = ".R")
  writeLines("rc_track_provider <- function() list(label = 'File track', track = function(...) NULL)", f)
  p <- RiboCrypt:::track_ext_resolve(f)
  expect_equal(p$label, "File track")
  expect_equal(p$version, "1")
  # resolved once per option value
  expect_identical(RiboCrypt:::track_ext_provider(f)$label, "File track")
  expect_null(RiboCrypt:::track_ext_provider(NULL))
  unlink(f)
  reset_provider_cache()
})

test_that("controller is off when locked, switched off, unsupported or without runs", {
  input <- list(track_ext1 = TRUE)
  prov <- mock_provider()
  expect_false(RiboCrypt:::track_ext_controller(input, NULL, "R1", "TX1", enabled = FALSE, provider = prov)$active)
  expect_false(RiboCrypt:::track_ext_controller(input, NULL, "R1", "TX1", enabled = TRUE, provider = NULL)$active)
  expect_false(RiboCrypt:::track_ext_controller(list(track_ext1 = FALSE), NULL, "R1", "TX1",
                                                enabled = TRUE, provider = prov)$active)
  expect_false(RiboCrypt:::track_ext_controller(input, NULL, "R1", "TX1", enabled = TRUE,
                                                provider = mock_provider(supports = function(o) FALSE))$active)
  expect_false(RiboCrypt:::track_ext_controller(input, NULL, c(NA, ""), "TX1", enabled = TRUE, provider = prov)$active)
  ct <- RiboCrypt:::track_ext_controller(input, NULL, c("R2", "R1", "R2"), "TX1", enabled = TRUE, provider = prov)
  expect_true(ct$active)
  expect_equal(ct$runs, c("R1", "R2"))
  expect_equal(ct$label, "Mock track")
  expect_false(any(vapply(ct, is.function, logical(1))))  # cache-safe snapshot
})

test_that("hash separates off, library sets, transcripts and provider versions", {
  base <- list(active = TRUE, runs = c("R1", "R2"), organism = "Homo sapiens", tx_id = "TX1", version = "m1")
  h <- RiboCrypt:::track_ext_hash(base)
  expect_equal(RiboCrypt:::track_ext_hash(list(active = FALSE)), "off")
  expect_false(h == RiboCrypt:::track_ext_hash(modifyList(base, list(runs = "R1"))))
  expect_false(h == RiboCrypt:::track_ext_hash(modifyList(base, list(tx_id = "TX2"))))
  expect_false(h == RiboCrypt:::track_ext_hash(modifyList(base, list(version = "m2"))))
  expect_equal(h, RiboCrypt:::track_ext_hash(base))
})

test_that("genomic intervals map to display x on both strands and across segments", {
  plus <- GenomicRanges::GRanges("1", IRanges::IRanges(c(101, 201), c(110, 210)), "+")
  x <- data.frame(start = c(101, 205, 150, 209), end = c(101, 206, 150, 220),
                  value = c(2, 3, 9, 1), series = c("0", "1", "0", "1"))
  tv <- RiboCrypt:::track_ext_display_values(x, plus)
  expect_equal(tv$L, 20L)
  expect_equal(names(tv$values), c("0", "1"))
  expect_equal(tv$values[["0"]][1], 2)
  expect_equal(sum(tv$values[["0"]]), 2)            # 150 is outside the display
  expect_equal(which(tv$values[["1"]] != 0), c(15L, 16L, 19L, 20L))
  minus <- GenomicRanges::GRanges("1", IRanges::IRanges(c(201, 101), c(210, 110)), "-")
  tv <- RiboCrypt:::track_ext_display_values(data.frame(start = 210, end = 210, value = 5), minus)
  expect_equal(names(tv$values), "track")
  expect_equal(which(tv$values$track != 0), 1L)
  tv <- RiboCrypt:::track_ext_display_values(data.frame(start = 101, end = 101, value = 5), minus)
  expect_equal(which(tv$values$track != 0), 20L)
  expect_null(RiboCrypt:::track_ext_display_values(NULL, plus))
  expect_null(RiboCrypt:::track_ext_display_values(data.frame(start = 1, end = 2, value = 1), plus))
})

test_that("traces are columns for short displays and bin sums for long ones", {
  v <- c(0, 2, 0, 3)
  xy <- RiboCrypt:::track_ext_trace_xy(v)
  expect_equal(xy$mode, "columns")
  expect_equal(xy$x, c(2, 2, NA, 4, 4, NA))
  expect_equal(xy$y, c(0, 2, NA, 0, 3, NA))
  long <- rep(1, 10000)
  xy <- RiboCrypt:::track_ext_trace_xy(long, max_columns = 3000L, max_points = 2000L)
  expect_equal(xy$mode, "line")
  expect_equal(xy$bin, 5L)
  expect_equal(sum(xy$y), 10000)
  expect_equal(length(xy$x), 2000L)
})

test_that("series colours follow the frame theme for frame series", {
  cols <- RiboCrypt:::track_ext_series_colors(c("0", "1", "2"), "Color_blind")
  expect_equal(unname(cols), RiboCrypt:::frame_color_themes("Color_blind"))
  expect_equal(length(RiboCrypt:::track_ext_series_colors(c("a", "b"), NULL)), 2L)
})

test_that("panel uses SVG on phones, WebGL only for large desktop traces", {
  dr <- GenomicRanges::GRangesList(TX1 = GenomicRanges::GRanges("1", IRanges::IRanges(1, 3000), "+"))
  tv <- list(L = 3000L, values = list(`0` = rep(1, 3000)))  # 9000 column points
  p <- RiboCrypt:::track_ext_panel(tv, dr, "Mock track", is_cellphone = FALSE)
  expect_equal(p$x$data[[1]]$type, "scattergl")
  expect_equal(p$x$data[[1]]$meta$rc_track, "track_ext")
  p <- RiboCrypt:::track_ext_panel(tv, dr, "Mock track", is_cellphone = TRUE)
  expect_equal(p$x$data[[1]]$type, "scatter")
  small <- list(L = 30L, values = list(`0` = c(rep(0, 29), 4)))
  p <- RiboCrypt:::track_ext_panel(small, dr, "Mock track")
  expect_equal(p$x$data[[1]]$type, "scatter")
  expect_equal(p$x$layout$yaxis$range, c(0, 4.2))
  expect_null(RiboCrypt:::track_ext_panel(list(L = 3L, values = list(a = c(0, 0, 0))), dr, "x"))
})

test_that("track panel end to end with a mock provider; provider errors give no panel", {
  reset_provider_cache()
  dr <- GenomicRanges::GRangesList(TX1 = GenomicRanges::GRanges("1", IRanges::IRanges(101, 130), "+"))
  ct <- list(active = TRUE, runs = "R1", organism = "Homo sapiens", tx_id = "TX1", label = "Mock track")
  rows <- data.frame(start = c(103, 110), end = c(103, 110), value = c(1, 2), series = c("0", "1"))
  p <- RiboCrypt:::track_ext_track_panel(ct, dr, provider = mock_provider(rows))
  expect_length(p$x$data, 2L)
  expect_null(RiboCrypt:::track_ext_track_panel(list(active = FALSE), dr, provider = mock_provider(rows)))
  reset_provider_cache()
  expect_warning(expect_null(RiboCrypt:::track_ext_track_panel(ct, dr, provider = mock_provider(fail = TRUE))),
                 "mock failure")
  panels <- RiboCrypt:::custom_panels_to_plotly(list(track_ext = p))
  expect_identical(panels$track_ext, p)
})

test_that("settings row appears only with a provider", {
  expect_null(RiboCrypt:::track_ext_settings_ui(identity, provider = NULL))
  ui <- as.character(RiboCrypt:::track_ext_settings_ui(identity, provider = mock_provider()))
  expect_true(grepl("track_ext1", ui, fixed = TRUE))
  expect_true(grepl("Mock track", ui, fixed = TRUE))
})

test_that("provider results are cached per view; errors are not cached; size is bounded", {
  reset_provider_cache()
  calls <- 0L
  prov <- list(label = "Mock", version = "m1", track = function(runs, display, organism, tx_id) {
    calls <<- calls + 1L
    data.frame(start = 1, end = 1, value = length(runs))
  })
  d1 <- GenomicRanges::GRanges("1", IRanges::IRanges(1, 10), "+")
  d2 <- GenomicRanges::GRanges("1", IRanges::IRanges(5, 20), "+")
  ct <- list(active = TRUE, runs = c("R1", "R2"), organism = "Homo sapiens", tx_id = "TX1", version = "m1")
  a <- RiboCrypt:::track_ext_cached_track(prov, ct, d1)
  b <- RiboCrypt:::track_ext_cached_track(prov, ct, d1)
  expect_identical(a, b)
  expect_equal(calls, 1L)
  RiboCrypt:::track_ext_cached_track(prov, ct, d2)                      # other display
  RiboCrypt:::track_ext_cached_track(prov, modifyList(ct, list(runs = "R1")), d1)  # other library set
  expect_equal(calls, 3L)
  expect_equal(RiboCrypt:::track_ext_cached_track(prov, modifyList(ct, list(runs = "R1")), d1)$value, 1)
  expect_equal(calls, 3L)
  # bounded: oldest entries drop
  RiboCrypt:::track_ext_cached_track(prov, modifyList(ct, list(tx_id = "TX9")), d1, max_n = 2L)
  expect_length(RiboCrypt:::.rc_track_ext_env$memo, 2L)
  # NULL results are cached, errors are not
  n0 <- 0L
  nul <- list(label = "N", version = "n1", track = function(...) { n0 <<- n0 + 1L; NULL })
  ctn <- modifyList(ct, list(version = "n1"))
  expect_null(RiboCrypt:::track_ext_cached_track(nul, ctn, d1))
  expect_null(RiboCrypt:::track_ext_cached_track(nul, ctn, d1))
  expect_equal(n0, 1L)
  bad <- list(label = "B", version = "b1", track = function(...) { n0 <<- n0 + 1L; stop("boom") })
  ctb <- modifyList(ct, list(version = "b1"))
  expect_warning(RiboCrypt:::track_ext_cached_track(bad, ctb, d1), "boom")
  expect_warning(RiboCrypt:::track_ext_cached_track(bad, ctb, d1), "boom")
  expect_equal(n0, 3L)
  # disabled cache
  RiboCrypt:::track_ext_cached_track(prov, modifyList(ct, list(tx_id = "TX5")), d1, max_n = 0L)
  RiboCrypt:::track_ext_cached_track(prov, modifyList(ct, list(tx_id = "TX5")), d1, max_n = 0L)
  expect_equal(calls, 6L)
  reset_provider_cache()
})

plan_sum <- function(plan, data, all_runs) {
  # evaluate a plan on per-run values: groups/all are sums of their members
  if (!nrow(plan)) return(0)
  members <- attr(data, "members")
  val <- function(u, k) switch(k, all = sum(data[all_runs]), group = sum(data[names(members)[members %in% u]]),
                               run = data[[u]])
  sum(mapply(function(u, k, s) s * val(u, k), plan$unit, plan$kind, plan$sign))
}

test_that("pool plan reproduces the subset sum with the fewest reads", {
  runs <- sprintf("R%02d", 1:20)
  members <- stats::setNames(c(rep("G1", 8), rep("G2", 6), rep(NA, 6)), runs)
  data <- stats::setNames(2^(seq_along(runs) - 1), runs)   # unique sums: any wrong plan shows
  attr(data, "members") <- members
  check <- function(sel, has_all = TRUE) {
    p <- RiboCrypt:::track_ext_pool_plan(sel, members, has_all)
    expect_equal(plan_sum(p, data, runs), sum(data[intersect(sel, runs)]))
    p
  }
  p <- check(runs); expect_equal(nrow(p), 1L); expect_equal(p$kind, "all")          # everything: 1 read
  p <- check(runs[1:8]); expect_equal(nrow(p), 1L); expect_equal(p$unit, "G1")      # one whole group
  p <- check(runs[2:8]); expect_equal(nrow(p), 2L)                                   # group minus one
  expect_equal(sort(p$sign), c(-1, 1))
  p <- check(runs[-c(3, 15)]); expect_equal(nrow(p), 3L)                             # all minus two
  p <- check(runs[c(1, 9, 15)]); expect_equal(nrow(p), 3L); expect_true(all(p$kind == "run"))
  p <- check(runs[1:8], has_all = FALSE); expect_equal(p$unit, "G1")
  p <- check(runs[-1], has_all = FALSE); expect_false("all" %in% p$kind)
  expect_equal(plan_sum(check(runs[1:14]), data, runs), sum(data[1:14]))
  expect_equal(nrow(check(character())), 0L)
  # selected runs outside the pools are read alone
  p <- RiboCrypt:::track_ext_pool_plan(c(runs, "X1"), members)
  expect_equal(p$unit, c("all", "X1"))
  p <- RiboCrypt:::track_ext_pool_plan("X1", character())
  expect_equal(p$unit, "X1")
  # many random subsets
  set.seed(1)
  for (i in 1:50) {
    sel <- runs[stats::runif(20) < stats::runif(1)]
    p <- check(sel)
    expect_lte(nrow(p), length(sel) + 1L)
  }
})

test_that("testServer: a locked session never resolves the provider, renders its switch or reads its data", {
  reset_provider_cache()
  dummy_code <- "test-unlock-value"
  marks <- tempfile("provider_marks_")
  dir.create(marks)
  f <- tempfile(fileext = ".R")
  # the file provider leaves a mark when it is created and when its track is read
  writeLines(c(
    sprintf("rc_track_provider <- function() { file.create(file.path('%s', 'init'))", marks),
    "  list(label = 'Counting track', version = 'c1', track = function(runs, display, organism, tx_id) {",
    sprintf("    file.create(file.path('%s', 'track')); NULL }) }", marks)), f)
  withr::local_options(RiboCrypt.experimental_unlock = NULL, RiboCrypt.experimental_unlock_file = NULL,
                       RiboCrypt.track_provider = f)
  assign("wrong", numeric(), envir = RiboCrypt:::.rc_experimental_env)
  v <- RiboCrypt:::experimental_unlock_setup(dummy_code)
  mod <- function(id) shiny::moduleServer(id, function(input, output, session) {
    RiboCrypt:::experimental_session_init(session, v)
    RiboCrypt:::experimental_unlock_server(input, output, session)
  })
  display <- GenomicRanges::GRanges("1", IRanges::IRanges(100, 200), "+")
  shiny::testServer(mod, {
    # a forged switch input from a locked browser changes nothing
    session$setInputs(track_ext1 = TRUE)
    expect_error(output$track_ext_settings)
    ct <- RiboCrypt:::track_ext_controller(input, NULL, "R1", "TX1")
    expect_false(ct$active)
    expect_identical(RiboCrypt:::track_ext_hash(ct), "off")
    expect_null(RiboCrypt:::track_ext_track_panel(ct, display))
    expect_false(file.exists(file.path(marks, "init")))
    expect_false(file.exists(file.path(marks, "track")))
    # a wrong code keeps it locked
    session$setInputs(experimental_unlock_code = "wrong-value", experimental_unlock_go = 1)
    expect_false(RiboCrypt:::track_ext_controller(input, NULL, "R1", "TX1")$active)
    expect_false(file.exists(file.path(marks, "init")))
    # after the right code the switch renders and the data path opens
    assign("wrong", numeric(), envir = RiboCrypt:::.rc_experimental_env)
    session$userData$rc_experimental$attempts$wrong <- numeric()
    session$setInputs(experimental_unlock_code = dummy_code, experimental_unlock_go = 2)
    expect_true(RiboCrypt:::experimental_feature_enabled(session, "track_ext1"))
    expect_match(paste(unlist(output$track_ext_settings), collapse = ""), "Counting track")
    ct <- RiboCrypt:::track_ext_controller(input, NULL, "R1", "TX1")
    expect_true(ct$active)
    expect_true(file.exists(file.path(marks, "init")))
    expect_null(RiboCrypt:::track_ext_track_panel(ct, display))
    expect_true(file.exists(file.path(marks, "track")))
  })
  unlink(c(f, marks), recursive = TRUE)
  reset_provider_cache()
})

test_that("default location: used only with both provider file and key file; option wins; FALSE turns it off", {
  reset_provider_cache()
  root <- tempfile("data_root_"); dir.create(file.path(root, "private_tracks"), recursive = TRUE)
  f <- file.path(root, "private_tracks", "provider.R")
  key <- tempfile("dummy_key_")
  writeLines("rc_track_provider <- function() list(label = basename(provider_dir), track = function(...) NULL)", f)
  withr::local_options(RiboCrypt.track_provider = NULL, RiboCrypt.track_provider_default = f,
                       RiboCrypt.track_provider_key = key)
  expect_null(RiboCrypt:::track_ext_default_spec())            # no key file: inert
  expect_null(RiboCrypt:::track_ext_provider())
  writeBin(as.raw(1:32), key); Sys.chmod(key, "0600")
  expect_identical(RiboCrypt:::track_ext_default_spec(), f)
  expect_identical(RiboCrypt:::track_ext_provider()$label, "private_tracks")   # provider_dir is defined
  unlink(f)
  expect_null(RiboCrypt:::track_ext_default_spec())            # no provider file: inert
  writeLines("rc_track_provider <- function() list(label = 'Other', track = function(...) NULL)", f)
  other <- tempfile(fileext = ".R")
  writeLines("rc_track_provider <- function() list(label = 'Option', track = function(...) NULL)", other)
  withr::local_options(RiboCrypt.track_provider = other)
  expect_identical(RiboCrypt:::track_ext_spec(), other)
  withr::local_options(RiboCrypt.track_provider = FALSE)
  expect_null(RiboCrypt:::track_ext_spec())
  expect_null(RiboCrypt:::track_ext_provider())
  # without the override the file is looked up under the data root (parent of the processed data folder)
  withr::local_options(RiboCrypt.track_provider = NULL, RiboCrypt.track_provider_default = NULL)
  r <- RiboCrypt:::track_ext_data_root()
  expect_true(is.null(r) || (is.character(r) && length(r) == 1L))
  unlink(c(root, key, other), recursive = TRUE)
  reset_provider_cache()
})

test_that("testServer: default-location provider is not resolved or read in a locked session", {
  reset_provider_cache()
  dummy_code <- "test-unlock-value"
  marks <- tempfile("provider_marks_"); dir.create(marks)
  root <- tempfile("data_root_"); dir.create(file.path(root, "private_tracks"), recursive = TRUE)
  f <- file.path(root, "private_tracks", "provider.R")
  writeLines(c(
    sprintf("rc_track_provider <- function() { file.create(file.path('%s', 'init'))", marks),
    "  list(label = 'Counting track', version = 'c1', track = function(runs, display, organism, tx_id) {",
    sprintf("    file.create(file.path('%s', 'track')); NULL }) }", marks)), f)
  key <- tempfile("dummy_key_"); writeBin(as.raw(1:32), key)
  withr::local_options(RiboCrypt.experimental_unlock = NULL, RiboCrypt.experimental_unlock_file = NULL,
                       RiboCrypt.track_provider = NULL, RiboCrypt.track_provider_default = f,
                       RiboCrypt.track_provider_key = key)
  assign("wrong", numeric(), envir = RiboCrypt:::.rc_experimental_env)
  v <- RiboCrypt:::experimental_unlock_setup(dummy_code)
  mod <- function(id) shiny::moduleServer(id, function(input, output, session) {
    RiboCrypt:::experimental_session_init(session, v)
    RiboCrypt:::experimental_unlock_server(input, output, session)
  })
  display <- GenomicRanges::GRanges("1", IRanges::IRanges(100, 200), "+")
  shiny::testServer(mod, {
    session$setInputs(track_ext1 = TRUE)
    expect_error(output$track_ext_settings)
    expect_false(RiboCrypt:::track_ext_controller(input, NULL, "R1", "TX1")$active)
    expect_false(file.exists(file.path(marks, "init")))
    expect_false(file.exists(file.path(marks, "track")))
    session$userData$rc_experimental$attempts$wrong <- numeric()
    session$setInputs(experimental_unlock_code = dummy_code, experimental_unlock_go = 1)
    expect_true(RiboCrypt:::experimental_feature_enabled(session, "track_ext1"))
    ct <- RiboCrypt:::track_ext_controller(input, NULL, "R1", "TX1")
    expect_true(ct$active)
    expect_true(file.exists(file.path(marks, "init")))
    expect_null(RiboCrypt:::track_ext_track_panel(ct, display))
    expect_true(file.exists(file.path(marks, "track")))
  })
  unlink(c(root, key, marks), recursive = TRUE)
  reset_provider_cache()
})

# Merged libraries (all_merged-*): the browser draws the precomputed merged track; the extra track is told so.
mock_merged_exp <- function(paths = c("/d/all_merged-Homo_sapiens/all.ofst", "/d/all_merged-Homo_sapiens_RNA/all.ofst"),
                            name = "all_merged-Homo_sapiens_modalities") {
  methods::new("experiment", experiment = name, organism = "Homo sapiens",
               listData = list(libtype = rep("RFP", length(paths)), stage = "", rep = "", condition = "",
                               fraction = "", filepath = paths))
}
merged_provider <- function() {
  calls <- new.env()
  list(label = "Mock track", version = "m1", calls = calls,
       track = function(runs, display, organism, tx_id, merged = list()) {
         calls$last <- list(runs = runs, merged = merged)
         data.frame(start = 1, end = 1, value = 1)
       })
}

test_that("sources: merged libraries of an experiment, observatory 'All merged' group, selection routes", {
  src <- RiboCrypt:::track_ext_sources(mock_merged_exp())
  expect_equal(src$runs, character())
  expect_equal(names(src$merged), c("all_merged-Homo_sapiens", "all_merged-Homo_sapiens_RNA"))
  expect_equal(src$merged[[1]], character())
  groups <- list(`All merged` = c("R1", "R2", "R3"), `B` = c("R2", "R9"))
  src <- RiboCrypt:::track_ext_sources(mock_merged_exp(), groups = groups)
  expect_equal(names(src$merged), "all_merged-Homo_sapiens")
  expect_equal(src$merged[[1]], c("R1", "R2", "R3"))
  expect_equal(src$runs, c("R2", "R9"))
  routes <- data.frame(route = c("merged", "fst"), experiment = c("all_merged-Homo_sapiens", NA), library = c(1L, NA))
  routes$runs <- list(c("R1", "R2"), c("R5"))
  src <- RiboCrypt:::track_ext_sources(NULL, routes = routes,
                                       merged_path = function(e, l) file.path("/d", e, "all.ofst"))
  expect_equal(src$merged, list(`all_merged-Homo_sapiens` = c("R1", "R2")))
  expect_equal(src$runs, "R5")
})

test_that("controller: a merged experiment is active for providers taking merged libraries (Update plot redraws)", {
  input_on <- list(track_ext1 = TRUE); input_off <- list(track_ext1 = FALSE)
  src <- RiboCrypt:::track_ext_sources(mock_merged_exp())
  prov <- merged_provider()
  on <- RiboCrypt:::track_ext_controller(input_on, mock_merged_exp(), src$runs, "TX1", enabled = TRUE,
                                         provider = prov, merged = src$merged)
  off <- RiboCrypt:::track_ext_controller(input_off, mock_merged_exp(), src$runs, "TX1", enabled = TRUE,
                                          provider = prov, merged = src$merged)
  expect_true(on$active)
  expect_false(off$active)
  # the plot cache keys (hash_bottom / hash_browser get this part) differ, so toggling redraws on the same gene
  expect_false(RiboCrypt:::track_ext_hash(on) == RiboCrypt:::track_ext_hash(off))
  one <- on; one$merged <- list(`all_merged-Homo_sapiens` = character())
  expect_false(RiboCrypt:::track_ext_hash(on) == RiboCrypt:::track_ext_hash(one))
  # old 4-argument providers: merged libraries without known runs give no panel (as before), known runs are passed on
  old <- mock_provider()
  expect_false(RiboCrypt:::track_ext_controller(input_on, mock_merged_exp(), character(), "TX1", enabled = TRUE,
                                                provider = old, merged = src$merged)$active)
  ct <- RiboCrypt:::track_ext_controller(input_on, mock_merged_exp(), "R9", "TX1", enabled = TRUE, provider = old,
                                         merged = list(`all_merged-Homo_sapiens` = c("R1", "R2")))
  expect_equal(ct$runs, c("R1", "R2", "R9"))
  expect_equal(ct$merged, list())
})

test_that("the provider gets the merged libraries; cache entries are separate", {
  reset_provider_cache()
  prov <- merged_provider()
  dr <- GenomicRanges::GRanges("1", IRanges::IRanges(1, 30), "+")
  ct <- RiboCrypt:::track_ext_controller(list(track_ext1 = TRUE), mock_merged_exp(), character(), "TX1",
                                         enabled = TRUE, provider = prov,
                                         merged = list(`all_merged-Homo_sapiens` = character()))
  RiboCrypt:::track_ext_cached_track(prov, ct, dr)
  expect_equal(prov$calls$last$merged, list(`all_merged-Homo_sapiens` = character()))
  ct2 <- RiboCrypt:::track_ext_controller(list(track_ext1 = TRUE), mock_merged_exp(), "R1", "TX1",
                                          enabled = TRUE, provider = prov)
  RiboCrypt:::track_ext_cached_track(prov, ct2, dr)
  expect_equal(prov$calls$last$runs, "R1")
  expect_equal(prov$calls$last$merged, list())
  reset_provider_cache()
})

test_that("controller cache key holds the provider identity only when switched on and unlocked", {
  reset_provider_cache()
  old <- options(RiboCrypt.track_provider = mock_provider())
  on.exit({ options(old); reset_provider_cache() })
  expect_equal(RiboCrypt:::track_ext_cache_key(list(track_ext1 = TRUE), enabled = FALSE), "")
  expect_equal(RiboCrypt:::track_ext_cache_key(list(track_ext1 = FALSE), enabled = TRUE), "")
  expect_null(RiboCrypt:::.rc_track_ext_env$spec)  # nothing resolved so far
  k <- RiboCrypt:::track_ext_cache_key(list(track_ext1 = TRUE), enabled = TRUE)
  expect_match(k, "m1$")
  options(RiboCrypt.track_provider = modifyList(mock_provider(), list(version = "m2")))
  expect_false(k == RiboCrypt:::track_ext_cache_key(list(track_ext1 = TRUE), enabled = TRUE))
})
