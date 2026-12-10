# Speed round 3: deferred start-up pre-renders wait while a visitor's session is busy (rc_init_queue_wait()).

local_queue_state <- function(env = parent.frame()) {
  q <- RiboCrypt:::.rc_init_queue
  old <- list(activity = q$activity, waiting_since = q$waiting_since)
  withr::defer({ q$activity <- old$activity; q$waiting_since <- old$waiting_since }, envir = env)
  q
}

test_that("no activity or a quiet session: the next item runs now", {
  q <- local_queue_state()
  q$activity <- NULL; q$waiting_since <- NULL
  expect_identical(RiboCrypt:::rc_init_queue_wait(), 0)
  q$activity <- Sys.time() - 5
  withr::local_options(RiboCrypt.deferred_quiet = 2)
  expect_identical(RiboCrypt:::rc_init_queue_wait(), 0)
})

test_that("a session that flushed just now postpones the next item until it is quiet", {
  q <- local_queue_state()
  withr::local_options(RiboCrypt.deferred_quiet = 2, RiboCrypt.deferred_max_wait = 30)
  now <- Sys.time(); q$waiting_since <- NULL
  q$activity <- now - 0.5
  w <- RiboCrypt:::rc_init_queue_wait(now)
  expect_equal(w, 1.5, tolerance = 1e-6)
  RiboCrypt:::rc_init_note_activity()
  expect_gt(RiboCrypt:::rc_init_queue_wait(), 1.9)
})

test_that("the postponement is capped (a constantly busy server still pre-renders)", {
  q <- local_queue_state()
  withr::local_options(RiboCrypt.deferred_quiet = 2, RiboCrypt.deferred_max_wait = 30)
  now <- Sys.time()
  q$activity <- now; q$waiting_since <- now - 31
  expect_identical(RiboCrypt:::rc_init_queue_wait(now), 0)
  expect_null(q$waiting_since)
})

test_that("RiboCrypt.deferred_quiet = 0 restores the old order", {
  q <- local_queue_state()
  withr::local_options(RiboCrypt.deferred_quiet = 0)
  q$activity <- Sys.time()
  expect_identical(RiboCrypt:::rc_init_queue_wait(), 0)
})

test_that("the queue reschedules itself instead of running an item while a visitor is served", {
  q <- local_queue_state()
  withr::local_options(RiboCrypt.deferred_quiet = 0.3, RiboCrypt.deferred_max_wait = 30)
  old_items <- q$items; old_sched <- q$scheduled
  withr::defer({ q$items <- old_items; q$scheduled <- old_sched })
  ran <- new.env(); ran$n <- 0L
  q$items <- list(function() ran$n <- ran$n + 1L); q$scheduled <- TRUE; q$waiting_since <- NULL
  RiboCrypt:::rc_init_note_activity()
  RiboCrypt:::rc_init_run_queue()
  expect_identical(ran$n, 0L)
  Sys.sleep(0.4)
  later::run_now(1)
  expect_identical(ran$n, 1L)
})

test_that("the app server notes activity at session start and on every flush", {
  src <- paste(deparse(body(RiboCrypt::RiboCrypt_app)), collapse = "\n")
  expect_match(src, "session$onFlushed(rc_init_note_activity, once = FALSE)", fixed = TRUE)
})

test_that("every HTTP request of the app notes activity (the page request arrives before the session)", {
  q <- local_queue_state()
  app <- list(httpHandler = function(req) list(status = 200L, body = "ok"))
  wrapped <- RiboCrypt:::rc_activity_route(app)
  q$activity <- NULL
  res <- wrapped$httpHandler(list(REQUEST_METHOD = "GET", PATH_INFO = "/"))
  expect_identical(res$body, "ok")
  expect_false(is.null(q$activity))
  src <- paste(deparse(body(RiboCrypt::RiboCrypt_app)), collapse = "\n")
  expect_match(src, "app <- rc_activity_route(app)", fixed = TRUE)
})
