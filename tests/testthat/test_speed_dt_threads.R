# Speed round 4: data.table threads of the app process (options(RiboCrypt.dt_threads))

test_that("rc_dt_threads_setup sets the thread count and leaves data.table alone on NULL / 0 / NA", {
  old <- data.table::getDTthreads()
  withr::defer(data.table::setDTthreads(old))
  expect_identical(RiboCrypt:::rc_dt_threads_setup(1L), 1L)
  expect_identical(data.table::getDTthreads(), 1L)
  data.table::setDTthreads(old)
  expect_null(RiboCrypt:::rc_dt_threads_setup(0))
  expect_null(RiboCrypt:::rc_dt_threads_setup(NA))
  expect_null(RiboCrypt:::rc_dt_threads_setup(NULL))
  expect_identical(data.table::getDTthreads(), old)
})

test_that("the option drives the default and the app applies it at build", {
  old <- data.table::getDTthreads()
  withr::defer(data.table::setDTthreads(old))
  withr::local_options(RiboCrypt.dt_threads = 1L)
  RiboCrypt:::rc_dt_threads_setup()
  expect_identical(data.table::getDTthreads(), 1L)
  expect_true(is.integer(RiboCrypt:::rc_dt_threads_default()) && RiboCrypt:::rc_dt_threads_default() >= 1L)
  src <- paste(deparse(body(RiboCrypt::RiboCrypt_app)), collapse = "\n")
  expect_match(src, "rc_dt_threads_setup()", fixed = TRUE)
})
