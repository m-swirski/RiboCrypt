# Speed round 3: deferred start-up pre-renders wait while a visitor's session is busy (rc_init_queue_wait()).

local_queue_state <- function(env = parent.frame()) {
  q <- RiboCrypt:::.rc_init_queue
  old <- list(activity = q$activity, waiting_since = q$waiting_since, pages = q$pages, landing = q$landing)
  q$pages <- NULL; q$landing <- NULL
  withr::defer({ q$activity <- old$activity; q$waiting_since <- old$waiting_since
                 q$pages <- old$pages; q$landing <- old$landing }, envir = env)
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

# Load-time round (a13, 2026-12-24): visitors that are arriving (page served, scripts loading, no session yet)
# or landing (session started, landing tab not rendered yet) hold the queue too.

mock_gate_session <- function(token = "tok1") {
  s <- new.env(); s$token <- token; s$ended <- list()
  s$onSessionEnded <- function(fn) s$ended <- c(s$ended, list(fn))
  s
}

test_that("a served page holds the queue until a session starts (or page_wait passes)", {
  q <- local_queue_state()
  withr::local_options(RiboCrypt.deferred_quiet = 2, RiboCrypt.deferred_page_wait = 10, RiboCrypt.deferred_max_wait = 30)
  q$activity <- Sys.time() - 5; q$waiting_since <- NULL
  now <- RiboCrypt:::rc_init_now()
  RiboCrypt:::rc_init_note_page(now - 3)
  expect_gt(RiboCrypt:::rc_init_visitor_wait(now), 6.9)
  expect_gt(RiboCrypt:::rc_init_queue_wait(), 0)
  RiboCrypt:::rc_init_session_start(NULL)  # the visitor's session started
  expect_identical(RiboCrypt:::rc_init_visitor_wait(now), 0)
  RiboCrypt:::rc_init_note_page(now - 11)  # a page whose browser never connected
  expect_identical(RiboCrypt:::rc_init_visitor_wait(now), 0)
  expect_length(q$pages, 0L)
})

test_that("a landing session holds the queue until its first-render gate opened + grace", {
  q <- local_queue_state()
  withr::local_options(RiboCrypt.deferred_landing_max = 15, RiboCrypt.deferred_landing_grace = 3)
  gate <- new.env(); gate$open <- FALSE; gate$waiters <- list()
  s <- mock_gate_session()
  now <- RiboCrypt:::rc_init_now()
  RiboCrypt:::rc_init_session_start(s, gate, now = now)
  expect_gt(RiboCrypt:::rc_init_visitor_wait(now + 1), 13.9)
  expect_identical(RiboCrypt:::rc_init_visitor_wait(now + 16), 0)  # landing_max: a client without the gate script
  RiboCrypt:::rc_init_session_start(s, gate, now = RiboCrypt:::rc_init_now())
  RiboCrypt:::rc_first_render_open(gate)  # landed now: grace left
  w <- RiboCrypt:::rc_init_visitor_wait()
  expect_gt(w, 2); expect_lte(w, 3)
  expect_identical(RiboCrypt:::rc_init_visitor_wait(RiboCrypt:::rc_init_now() + 3.1), 0)
  expect_length(ls(q$landing), 0L)
})

test_that("an ended session no longer holds the queue", {
  q <- local_queue_state()
  gate <- new.env(); gate$open <- FALSE; gate$waiters <- list()
  s <- mock_gate_session("tok2")
  RiboCrypt:::rc_init_session_start(s, gate)
  expect_gt(RiboCrypt:::rc_init_visitor_wait(), 0)
  for (f in s$ended) f()
  expect_identical(RiboCrypt:::rc_init_visitor_wait(), 0)
})

test_that("only a GET of the page notes a page; the server tracks its session", {
  q <- local_queue_state()
  app <- list(httpHandler = function(req) list(status = 200L, body = "ok"))
  wrapped <- RiboCrypt:::rc_activity_route(app)
  wrapped$httpHandler(list(REQUEST_METHOD = "GET", PATH_INFO = "/session/abc/dataobj/x"))
  expect_length(q$pages, 0L)
  wrapped$httpHandler(list(REQUEST_METHOD = "GET", PATH_INFO = "/"))
  expect_length(q$pages, 1L)
  src <- gsub("\\s+", "", paste(deparse(body(RiboCrypt::RiboCrypt_app)), collapse = ""))
  expect_match(src, "rc_init_session_start(session,rc_first_render_gate(input,session))", fixed = TRUE)
})

test_that("an async heatmap in flight holds the queue (its result is assembled by this process)", {
  q <- local_queue_state()
  a <- RiboCrypt:::.rc_async
  old <- a$tasks; withr::defer(a$tasks <- old)
  a$tasks <- list(t1 = list(ip = "x", token = "s", t0 = Sys.time()))
  expect_gt(RiboCrypt:::rc_init_visitor_wait(), 0)
  a$tasks <- list(t1 = list(ip = "x", token = "s", t0 = Sys.time() - 120))  # stale: ignored
  expect_identical(RiboCrypt:::rc_init_visitor_wait(), 0)
  a$tasks <- list()
  expect_identical(RiboCrypt:::rc_init_visitor_wait(), 0)
})
