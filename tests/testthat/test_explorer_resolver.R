test_that("resolver sums exact requested groups and caches by locus and dataset", {
  calls <- 0L
  local_mocked_bindings(
    rc_access_context = function() NULL,
    load_collection = function(path, grl, columns) {
      calls <<- calls + 1L
      x <- matrix(c(1, 2, 3, 4, 5, 6), nrow = 2, dimnames = list(NULL, c("a", "b", "c")))
      x[, columns, drop = FALSE]
    }, .package = "RiboCrypt")
  d <- RiboCrypt:::explorer_dataset("human", "RFP", list(x = c("a", "b"), y = "c"), list())
  cache <- new.env(parent = emptyenv())
  f <- RiboCrypt:::explorer_resolve_coverage
  ans <- f(d, "locus", "index", c("a", "b", "c"), cache = cache)
  expect_equal(ans$x, c(4, 6)); expect_equal(ans$y, c(5, 6))
  f(d, "locus", "index", c("a", "b", "c"), cache = cache)
  expect_equal(calls, 1L)
  f(d, "other", "index", c("a", "b", "c"), cache = cache)
  expect_equal(calls, 2L)
  expect_error(f(d, "locus", "index", "a"), "unavailable")
})

test_that("release parity and performance budgets hold", {
  path <- Sys.getenv("RIBOCRYPT_EXPLORER_FIXTURE")
  skip_if(!nzchar(path) || !file.exists(path), "Explorer release benchmark fixture absent")
  x <- readRDS(path)
  skip_if(!file.exists(x$collection_path), "Indexed collection absent")
  skip_if(!length(x$sources) || any(!vapply(x$sources, function(s) file.exists(s$path), logical(1))), "Release track absent")
  f <- RiboCrypt:::explorer_resolve_coverage
  expect_true(any(vapply(x$sources, function(s) identical(s$type, "master") && setequal(s$runs, x$all_runs), logical(1))))
  expect_equal(length(x$all$groups), 1L); expect_equal(length(x$ten$groups), 10L)
  for (gene in c("ACTB", "GAPDH", "EEF2")) {
    expect_false(is.null(x$loci[[gene]]))
    pooled <- f(x$all, x$loci[[gene]], x$collection_path, x$all_runs, x$sources)[[1]]
    summed <- f(x$all, x$loci[[gene]], x$collection_path, x$all_runs)[[1]]
    expect_equal(length(pooled), length(summed))
    expect_lte(sum(abs(pooled - summed)), sum(abs(summed)) * 0.00005)
  }
  t1 <- system.time(f(x$all, x$loci$ACTB, x$collection_path, x$all_runs, x$sources))[["elapsed"]]
  t10 <- system.time(f(x$ten, x$loci$ACTB, x$collection_path, x$all_runs, x$sources))[["elapsed"]]
  message(sprintf("Explorer elapsed: all %.3fs; ten groups %.3fs", t1, t10))
  expect_lt(t1, 0.3); expect_lt(t10, 1)
})
