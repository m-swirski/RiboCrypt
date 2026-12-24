# Speed round 3: deferred start-up pre-renders wait while a visitor's session is busy (rc_init_queue_wait()).

local_queue_state <- function(env = parent.frame()) {
  q <- RiboCrypt:::.rc_init_queue
  old <- list(activity = q$activity, waiting_since = q$waiting_since, pages = q$pages, landing = q$landing,
              visitor_start = q$visitor_start, capped = q$capped)
  q$pages <- NULL; q$landing <- NULL; q$visitor_start <- NULL; q$capped <- NULL
  withr::defer({ q$activity <- old$activity; q$waiting_since <- old$waiting_since
                 q$pages <- old$pages; q$landing <- old$landing
                 q$visitor_start <- old$visitor_start; q$capped <- old$capped }, envir = env)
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
  old_items <- q$items; withr::defer(q$items <- old_items)
  q$items <- list(function() NULL)  # pages are noted only while start-up items are queued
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

test_that("review5 fix 2: no page notes after init; old page notes are pruned when a page is added", {
  q <- local_queue_state()
  withr::local_options(RiboCrypt.deferred_page_wait = 10)
  old_items <- q$items; withr::defer(q$items <- old_items)
  app <- list(httpHandler = function(req) list(status = 200L, body = "ok"))
  wrapped <- RiboCrypt:::rc_activity_route(app)
  q$items <- list()
  for (i in 1:50) wrapped$httpHandler(list(REQUEST_METHOD = "GET", PATH_INFO = "/"))
  expect_length(q$pages, 0L)  # queue empty (init done): an uptime monitor adds nothing
  now <- RiboCrypt:::rc_init_now()
  q$pages <- c(now - 30, now - 20, now - 5)
  RiboCrypt:::rc_init_note_page(now)
  expect_equal(q$pages, c(now - 5, now))
})

test_that("review5 fix 1: a visitor that never leaves cannot postpone init past the global deadline", {
  q <- local_queue_state()
  withr::local_options(RiboCrypt.deferred_landing_max = 1e6, RiboCrypt.init_visitor_wait_total_s = 0.4)
  gate <- new.env(); gate$open <- FALSE; gate$waiters <- list()
  RiboCrypt:::rc_init_session_start(mock_gate_session("never"), gate)  # never lands, never ends
  expect_gt(RiboCrypt:::rc_init_visitor_wait(), 0)          # starts the deadline clock
  Sys.sleep(0.5)
  expect_identical(RiboCrypt:::rc_init_visitor_wait(), 0)   # past the deadline
  expect_gt(RiboCrypt:::rc_init_visitor_wait(deadline = FALSE), 0)  # the compile loop's view keeps waiting
})

test_that("review5 fix 1: the max_wait cap holds per item: after it, the item's remaining steps run unpostponed", {
  q <- local_queue_state()
  withr::local_options(RiboCrypt.deferred_quiet = 2, RiboCrypt.deferred_max_wait = 0.3,
                       RiboCrypt.deferred_landing_max = 1e6, RiboCrypt.init_visitor_wait_total_s = 1e6)
  old_items <- q$items; old_sched <- q$scheduled
  withr::defer({ q$items <- old_items; q$scheduled <- old_sched })
  gate <- new.env(); gate$open <- FALSE; gate$waiters <- list()
  RiboCrypt:::rc_init_session_start(mock_gate_session("forever"), gate)  # a visitor that never leaves
  ran <- new.env(); ran$t <- numeric()
  st <- new.env(); st$forced <- FALSE; st$first_wait <- NULL
  step <- function(i) structure(function() {
    ran$t <- c(ran$t, RiboCrypt:::rc_init_now())
    if (i < 4L) RiboCrypt:::rc_init_defer(step(i + 1L), front = TRUE)
  }, rc_item_state = st)
  q$waiting_since <- NULL; q$items <- list(step(1L)); q$scheduled <- TRUE
  t0 <- RiboCrypt:::rc_init_now()
  later::later(RiboCrypt:::rc_init_run_queue, 0)
  while (length(ran$t) < 4L && RiboCrypt:::rc_init_now() - t0 < 5) later::run_now(0.05)
  expect_length(ran$t, 4L)
  expect_true(isTRUE(st$forced))
  expect_lt(max(ran$t) - min(ran$t), 0.25)  # steps 2-4 were not postponed again (per step: 3 x 0.3 s)
  expect_lt(max(ran$t) - t0, 1.5)
})

test_that("review5 fix 3: the compile loop's wait leaves the queue's cap state alone and has no cap", {
  q <- local_queue_state()
  withr::local_options(RiboCrypt.deferred_quiet = 2, RiboCrypt.deferred_max_wait = 30)
  now <- Sys.time()
  q$activity <- now; q$waiting_since <- now - 31  # the queue's cap is due
  expect_gt(RiboCrypt:::rc_bytecompile_wait(now), 1.9)  # still waits: no cap here
  expect_identical(q$waiting_since, now - 31)            # and did not consume the queue's cap
  expect_null(q$capped)
  q$activity <- now - 5
  expect_identical(RiboCrypt:::rc_bytecompile_wait(now), 0)
})
