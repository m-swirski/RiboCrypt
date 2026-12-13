# Optional display transform of coverage tracks (dummy providers and dummy unlock values only).

library(data.table)

# Dummy transform: doubles the first position of every 3 nt, sums matrix columns.
dummy_provider <- function(fail = FALSE, supports = NULL, bad_length = FALSE, note = NULL) {
  seen <- new.env()
  list(label = "Dummy", version = "d1", supports = supports, seen = seen,
       note = if (!is.null(note)) function(context) note,
       transform = function(x, context) {
         seen$context <- context
         seen$x <- x
         if (fail) stop("dummy failure")
         v <- if (is.matrix(x)) rowSums(x) else as.numeric(x)
         if (bad_length) return(v[-1])
         v * rep_len(c(2, 1, 1), length(v))
       })
}

reset_transform_cache <- function() {
  env <- RiboCrypt:::.rc_cov_transform_env
  rm(list = ls(env), envir = env)
}

active_tc <- function() list(active = TRUE, version = "d1", label = "Dummy", organism = "Homo sapiens",
                             experiment = "EXP", mapper = "all", tx_id = "TX1", tx = NULL, cds = NULL,
                             reference = NA_character_, note = NULL)

toy_region <- function(n = 30L) {
  GenomicRanges::GRangesList(TX1 = GenomicRanges::GRanges("chr1", IRanges::IRanges(101, 100 + n), "+"))
}

test_that("the feature is registered and gated like the other experimental features", {
  expect_true("cov_transform" %in% RiboCrypt:::rc_experimental_features())
  expect_false(RiboCrypt:::experimental_feature_enabled(NULL, "cov_transform"))
})

test_that("controller is off when locked, switched off, unconfigured or unsupported; snapshot is cache safe", {
  reset_transform_cache()
  prov <- dummy_provider()
  input <- list(cov_transform = TRUE)
  expect_false(RiboCrypt:::cov_transform_controller(input, NULL, "TX1", enabled = FALSE, provider = prov)$active)
  expect_false(RiboCrypt:::cov_transform_controller(list(cov_transform = FALSE), NULL, "TX1",
                                                    enabled = TRUE, provider = prov)$active)
  withr::local_options(RiboCrypt.coverage_transform = NULL, RiboCrypt.private_bundle_config = NULL)
  expect_false(RiboCrypt:::cov_transform_controller(input, NULL, "TX1", enabled = TRUE)$active)
  expect_false(RiboCrypt:::cov_transform_controller(input, NULL, "TX1", enabled = TRUE,
    provider = dummy_provider(supports = function(o) FALSE))$active)
  tc <- RiboCrypt:::cov_transform_controller(input, NULL, "TX1", enabled = TRUE, provider = prov, mapper = "unique")
  expect_true(tc$active)
  expect_equal(tc$version, "d1")
  expect_equal(tc$mapper, "unique")
  expect_false(any(vapply(tc, is.function, logical(1))))
  # locked: the configured provider is never resolved
  withr::local_options(RiboCrypt.coverage_transform = list(transform = function(x, context) stop("must not run")))
  reset_transform_cache()
  expect_false(RiboCrypt:::cov_transform_controller(input, NULL, "TX1", enabled = FALSE)$active)
  expect_null(RiboCrypt:::.rc_cov_transform_env$id)
})

test_that("hash separates off, on and provider versions", {
  expect_equal(RiboCrypt:::cov_transform_hash(list(active = FALSE)), "off")
  h1 <- RiboCrypt:::cov_transform_hash(active_tc())
  tc2 <- active_tc(); tc2$version <- "d2"
  expect_false(identical(h1, "off"))
  expect_false(identical(h1, RiboCrypt:::cov_transform_hash(tc2)))
})

test_that("providers resolve from an object or an R file; bad ones are ignored", {
  expect_null(RiboCrypt:::cov_transform_resolve(NULL))
  expect_equal(RiboCrypt:::cov_transform_resolve(dummy_provider())$version, "d1")
  expect_warning(expect_null(RiboCrypt:::cov_transform_resolve(list(label = "x"))), "invalid provider")
  expect_null(RiboCrypt:::cov_transform_resolve("rcNoSuchPackage123"))
  f <- tempfile(fileext = ".R")
  writeLines("rc_coverage_transform <- function() list(transform = function(x, context) x)", f)
  p <- RiboCrypt:::cov_transform_resolve(f)
  expect_equal(p$version, "1")
  expect_equal(p$label, "Coverage transform")
  unlink(f)
})

test_that("encrypted bundle: round trip, label without decryption, wrong key refused", {
  reset_transform_cache()
  dir <- tempfile("bundle"); dir.create(dir)
  key <- openssl::rand_bytes(32)
  kf <- file.path(dir, "k"); writeBin(key, kf)
  bf <- file.path(dir, "b.bin")
  RiboCrypt:::rc_bundle_write(list(coverage_transform = dummy_provider()), bf, key)
  expect_false(length(grepRaw("Dummy", readBin(bf, "raw", file.size(bf)), fixed = TRUE)) > 0)  # not plain text
  cfg <- file.path(dir, "config")
  writeLines(c(paste("bundle:", bf), paste("key:", kf), "label: Shown label"), cfg)
  withr::local_options(RiboCrypt.coverage_transform = NULL, RiboCrypt.private_bundle_config = cfg)
  expect_true(RiboCrypt:::cov_transform_configured())
  expect_equal(RiboCrypt:::cov_transform_label(), "Shown label")
  expect_null(RiboCrypt:::.rc_cov_transform_env$id)  # nothing decrypted yet
  p <- RiboCrypt:::cov_transform_provider()
  expect_equal(p$version, "d1")
  expect_equal(p$label, "Shown label")
  # wrong key: warning, no provider
  reset_transform_cache()
  writeBin(openssl::rand_bytes(32), kf)
  expect_warning(expect_null(RiboCrypt:::cov_transform_provider()), "could not open")
  # missing files: not configured
  withr::local_options(RiboCrypt.private_bundle_config = file.path(dir, "nope"))
  expect_false(RiboCrypt:::cov_transform_configured())
  reset_transform_cache()
  unlink(dir, recursive = TRUE)
})

test_that("apply: transformed values, context, failures keep observed counts", {
  reset_transform_cache()
  prov <- dummy_provider()
  tc <- active_tc()
  y <- RiboCrypt:::cov_transform_apply(c(1, 1, 1, 2, 2, 2), tc, toy_region(6), "R1", provider = prov)
  expect_equal(y, c(2, 1, 1, 4, 2, 2))
  expect_equal(prov$seen$context$runs, "R1")
  expect_equal(prov$seen$context$kind, "library")
  expect_equal(prov$seen$context$tx_id, "TX1")
  expect_null(RiboCrypt:::cov_transform_apply(1:3, list(active = FALSE), toy_region(3), "R1", provider = prov))
  expect_warning(expect_null(RiboCrypt:::cov_transform_apply(1:3, tc, toy_region(3), "R1",
                                                             provider = dummy_provider(fail = TRUE))), "dummy failure")
  expect_null(RiboCrypt:::cov_transform_apply(1:3, tc, toy_region(3), "R1", provider = dummy_provider(bad_length = TRUE)))
  # matrix input: provider sees per-library columns
  m <- matrix(1, 6, 2, dimnames = list(NULL, c("R1", "R2")))
  y <- RiboCrypt:::cov_transform_apply(m, tc, toy_region(6), colnames(m), kind = "collection", provider = prov)
  expect_equal(y, c(4, 2, 2, 4, 2, 2))
  expect_true(is.matrix(prov$seen$x))
  expect_equal(prov$seen$context$kind, "collection")
})

test_that("profiles keep observed counts in count_obs through smoothing, frames and log scale", {
  reset_transform_cache()
  prov <- dummy_provider()
  withr::local_options(RiboCrypt.coverage_transform = prov, RiboCrypt.private_bundle_config = NULL)
  region <- toy_region(30)
  reads <- GenomicRanges::GRanges("chr1", IRanges::IRanges(101:130, width = 1), "+", score = 1)
  fun <- RiboCrypt:::cov_transform_track_functions(active_tc(), "R1", TRUE)[[1]]
  p0 <- RiboCrypt:::getProfileWrapper(region, reads, TRUE, kmers = 1)
  p1 <- RiboCrypt:::getProfileWrapper(region, reads, TRUE, kmers = 1, transform = fun)
  expect_false("count_obs" %in% names(p0))
  expect_equal(p1$count_obs, as.numeric(p0$count))
  expect_equal(p1$count, as.numeric(p0$count) * rep_len(c(2, 1, 1), 30))
  # smoothing and log scale apply to both
  p2 <- RiboCrypt:::getProfileWrapper(region, reads, TRUE, kmers = 3, log_scale = TRUE, transform = fun)
  p3 <- RiboCrypt:::getProfileWrapper(region, reads, TRUE, kmers = 3, log_scale = TRUE)
  expect_equal(nrow(p2), nrow(p3))
  expect_equal(p2$count_obs, p3$count)
  # frame subset zeroes both
  p4 <- RiboCrypt:::getProfileWrapper(region, reads, TRUE, kmers = 1, frames_subset = "red", transform = fun)
  expect_true(all(p4$count_obs[p4$count == 0] == 0))
  # export and explain read observed counts
  obs <- RiboCrypt:::cov_transform_observed(list(p1))[[1]]
  expect_equal(obs$count, as.numeric(p0$count))
  expect_false("count_obs" %in% names(obs))
  expect_true("count_obs" %in% names(p1))  # the original is not modified
  plot <- structure(list(), coverage_export = list(profiles = list(p1), labels = "lib1", summary = FALSE))
  tab <- RiboCrypt:::browser_coverage_table(plot)
  expect_equal(tab$lib1, as.numeric(p0$count))
  # tracks without frame colours are never transformed
  expect_null(RiboCrypt:::cov_transform_track_functions(active_tc(), "R1", FALSE)[[1]])
  expect_null(RiboCrypt:::cov_transform_track_functions(list(active = FALSE), "R1", TRUE))
})

test_that("collection groups: transformed group tracks with observed sums alongside", {
  reset_transform_cache()
  prov <- dummy_provider()
  withr::local_options(RiboCrypt.coverage_transform = prov, RiboCrypt.private_bundle_config = NULL)
  m <- matrix(c(rep(1, 9), rep(2, 9), rep(3, 9)), 9, 3, dimnames = list(NULL, c("R1", "R2", "R3")))
  tm <- RiboCrypt:::cov_transform_group_matrix(m, list(1:2, 3L), active_tc(), toy_region(9))
  expect_equal(tm$observed[, 1], rep(3, 9))
  expect_equal(tm$transformed[, 1], rep(3, 9) * rep_len(c(2, 1, 1), 9))
  expect_equal(prov$seen$context$runs, "R3")
  profiles <- RiboCrypt:::build_collection_profiles(list(1L, 2L), tm$transformed, 1L, observed = tm$observed)
  expect_equal(profiles[[2]]$count_obs, rep(3, 9))
  expect_equal(profiles[[2]]$count, rep(3, 9) * rep_len(c(2, 1, 1), 9))
  # unchanged without the transform
  plain <- RiboCrypt:::build_collection_profiles(list(1:2), m, 1L)
  expect_false("count_obs" %in% names(plain[[1]]))
})

test_that("note and status line only when active", {
  prov <- dummy_provider(note = "shown observed")
  expect_null(RiboCrypt:::cov_transform_note(list(active = FALSE), "R1", provider = prov))
  expect_equal(RiboCrypt:::cov_transform_note(active_tc(), "R1", provider = prov), "shown observed")
  expect_null(RiboCrypt:::cov_transform_note(active_tc(), "R1", provider = dummy_provider()))
  tc <- active_tc(); tc$note <- "shown observed"
  expect_match(as.character(RiboCrypt:::cov_transform_status_ui(tc)), "Dummy: shown observed")
  expect_null(RiboCrypt:::cov_transform_status_ui(list(active = FALSE)))
})

test_that("testServer: the settings switch renders only for unlocked sessions with a provider", {
  dummy_code <- "test-unlock-value"
  withr::local_options(RiboCrypt.experimental_unlock = NULL, RiboCrypt.experimental_unlock_file = NULL,
                       RiboCrypt.coverage_transform = dummy_provider(), RiboCrypt.private_bundle_config = NULL)
  assign("wrong", numeric(), envir = RiboCrypt:::.rc_experimental_env)
  v <- RiboCrypt:::experimental_unlock_setup(dummy_code)
  mod <- function(id) shiny::moduleServer(id, function(input, output, session) {
    RiboCrypt:::experimental_session_init(session, v)
    RiboCrypt:::experimental_unlock_server(input, output, session)
  })
  shiny::testServer(mod, {
    expect_error(output$cov_transform_settings)  # locked: nothing rendered
    session$setInputs(experimental_unlock_code = dummy_code, experimental_unlock_go = 1)
    expect_true(RiboCrypt:::experimental_feature_enabled(session, "cov_transform"))
    expect_match(paste(unlist(output$cov_transform_settings), collapse = ""), "Dummy")
  })
})
