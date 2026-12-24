test_that("rc_bytecompile_chunk compiles closures in place with identical results, source and environment", {
  ns <- new.env()
  assign("f_sq", function(x, y = 2) { s <- 0; for (i in seq_len(x)) s <- s + i^y; s }, envir = ns)
  assign("not_fn", 1:3, envir = ns)
  f_before <- get("f_sq", ns)
  is_compiled <- function(f) { out <- try(utils::capture.output(compiler::disassemble(f)), silent = TRUE); !inherits(out, "try-error") }
  expect_false(is_compiled(f_before))
  n <- RiboCrypt:::rc_bytecompile_chunk(c("f_sq", "not_fn", "missing_name"), ns = ns)
  expect_identical(as.integer(n), 1L)
  expect_identical(as.integer(RiboCrypt:::rc_bytecompile_chunk("f_sq", ns = ns)), 0L)  # already compiled: skipped
  g <- function() 1; assign("g", g, envir = ns)
  expect_identical(as.integer(RiboCrypt:::rc_bytecompile_chunk("g", ns = ns, yield = function() TRUE)), 0L)  # yields first
  f_after <- get("f_sq", ns)
  expect_true(is_compiled(f_after))
  expect_identical(f_after(10, 3), f_before(10, 3))
  expect_identical(formals(f_after), formals(f_before))
  expect_identical(body(f_after), body(f_before))
  expect_identical(environment(f_after), environment(f_before))
  expect_identical(get("not_fn", ns), 1:3)
})

test_that("rc_bytecompile_names lists package closures, hot paths first", {
  nm <- RiboCrypt:::rc_bytecompile_names()
  expect_true(length(nm) > 100)
  expect_true("summary_track_allsamples" %in% nm)
  expect_lt(match("summary_track_allsamples", nm), length(nm) / 2)
  expect_false(anyDuplicated(nm) > 0)
})

test_that("rc_bytecompile_run is a no-op unless the package was loaded by pkgload", {
  testthat::local_mocked_bindings(dev_meta = function(...) NULL, .package = "pkgload")
  expect_identical(RiboCrypt:::rc_bytecompile_run(), 0L)
  expect_null(RiboCrypt:::.rc_init_queue$bytecompile_running)
})
