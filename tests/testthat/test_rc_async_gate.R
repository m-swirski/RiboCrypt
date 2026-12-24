# Async task gate (rc_async_task.R): "latest request wins", caps, cancel on session end, sync fallback.
# A fake backend replaces mirai: each submit returns a promise the test settles by hand.

fake_backend <- function() {
  jobs <- list()
  env <- environment()
  list(
    jobs = function() jobs,
    submit = function(fun, args, refs, inline, hashes, timeout_s) {
      i <- length(jobs) + 1L
      job <- new.env()
      job$fun <- fun; job$args <- args; job$refs <- refs; job$inline <- inline; job$state <- "running"
      job$promise <- promises::promise(function(resolve, reject) { job$resolve <- resolve; job$reject <- reject })
      jobs[[i]] <<- job
      list(promise = job$promise, cancel = function() {
        if (identical(job$state, "running")) { job$state <- "cancelled"; job$reject(simpleError("20 | Operation canceled")) }
      })
    },
    finish = function(i, value) {
      job <- jobs[[i]]
      if (!identical(job$state, "running")) return(invisible(FALSE))
      job$state <- "done"
      job$resolve(list(value = value, pid = NA_integer_, rss_gb = NA_real_, seconds = 0))
      invisible(TRUE)
    },
    fail = function(i, cond) { job <- jobs[[i]]; job$state <- "done"; job$resolve(list(value = structure(list(condition = cond), class = "rc_async_error"))) },
    timeout = function(i) { job <- jobs[[i]]; job$state <- "timeout"; job$reject(simpleError("5 | Timed out")) },
    stop = function(pids = integer()) NULL)
}

settle <- function(session, n = 5) for (k in seq_len(n)) { later::run_now(0); session$flushReact() }

gate_module <- function(id = "mb", cache_env = new.env(), fun = "f") {
  function(input, output, session) {
    done <- shiny::reactiveVal(list())
    errors <- shiny::reactiveVal(list())
    gate <- rc_async_gate(session, fun = fun,
      on_done = function(request, value) done(c(shiny::isolate(done()), list(list(key = request$key, value = value)))),
      on_error = function(request, e) errors(c(shiny::isolate(errors()), list(list(key = request$key, msg = conditionMessage(e))))),
      cache_get = function(request) cache_env[[request$key]],
      cache_set = function(request, value) assign(request$key, value, envir = cache_env),
      button = "go", busy_target = "workspace")
    session$userData$gate <- gate
    session$userData$done <- done
    session$userData$errors <- errors
  }
}

with_fake_pool <- function(code, opts = list()) {
  old <- options(c(list(RiboCrypt.async_heatmap = TRUE, RiboCrypt.async_queue_cap = 6, RiboCrypt.async_ip_cap = 2), opts))
  on.exit({ options(old); rc_async_pool_stop() }, add = TRUE)
  fb <- fake_backend()
  rc_async_pool_start(backend = fb)
  .rc_async$n <- 2L
  code(fb)
}

test_that("identical request is ignored while it runs; the result is delivered once", {
  skip_if_not_installed("promises")
  with_fake_pool(function(fb) {
    shiny::testServer(gate_module(), {
      g <- session$userData$gate
      expect_equal(g$submit(list(key = "A", args = list())), "started")
      expect_equal(g$submit(list(key = "A", args = list())), "ignored")
      expect_equal(length(fb$jobs()), 1L)
      fb$finish(1, "tableA"); settle(session)
      expect_equal(length(session$userData$done()), 1L)
      expect_equal(session$userData$done()[[1]]$value, "tableA")
      expect_equal(g$status(), "idle")
      expect_equal(length(.rc_async$tasks), 0L)
    })
  })
})

test_that("a new request cancels the running one, replaces the pending one, and only the latest is drawn", {
  skip_if_not_installed("promises")
  with_fake_pool(function(fb) {
    shiny::testServer(gate_module(), {
      g <- session$userData$gate
      g$submit(list(key = "A", args = list()))
      expect_equal(g$submit(list(key = "B", args = list())), "pending")
      expect_equal(fb$jobs()[[1]]$state, "cancelled")
      expect_equal(g$submit(list(key = "C", args = list())), "pending")  # replaces B
      settle(session)
      # A settled as cancelled -> C (not B) starts
      expect_equal(length(fb$jobs()), 2L)
      expect_equal(g$state$running$request$key, "C")
      expect_null(g$state$pending)
      fb$finish(2, "tableC"); settle(session)
      keys <- vapply(session$userData$done(), `[[`, "", "key")
      expect_equal(keys, "C")
      expect_equal(length(session$userData$errors()), 0L)  # the cancelled task is silent
    })
  })
})

test_that("a stale result (finished just as it was replaced) is dropped but cached", {
  skip_if_not_installed("promises")
  cache <- new.env()
  with_fake_pool(function(fb) {
    shiny::testServer(gate_module(cache_env = cache), {
      g <- session$userData$gate
      g$submit(list(key = "A", args = list()))
      # the worker finished A, but the promise callbacks have not run yet when B is requested
      fb$finish(1, "tableA")
      g$submit(list(key = "B", args = list()))
      settle(session)
      expect_equal(length(session$userData$done()), 0L)
      expect_equal(cache[["A"]], "tableA")
      expect_equal(g$state$running$request$key, "B")
      fb$finish(2, "tableB"); settle(session)
      expect_equal(vapply(session$userData$done(), `[[`, "", "key"), "B")
    })
  })
})

test_that("a cached request is delivered without a worker", {
  skip_if_not_installed("promises")
  cache <- new.env(); cache[["A"]] <- "cachedA"
  with_fake_pool(function(fb) {
    shiny::testServer(gate_module(cache_env = cache), {
      g <- session$userData$gate
      expect_equal(g$submit(list(key = "A", args = list())), "cache")
      expect_equal(length(fb$jobs()), 0L)
      expect_equal(session$userData$done()[[1]]$value, "cachedA")
    })
  })
})

test_that("session end cancels the running task and drops the pending one", {
  skip_if_not_installed("promises")
  with_fake_pool(function(fb) {
    shiny::testServer(gate_module(), {
      g <- session$userData$gate
      g$submit(list(key = "A", args = list()))
      g$submit(list(key = "B", args = list()))
      session$close()
      settle(session)
      expect_equal(fb$jobs()[[1]]$state, "cancelled")
      expect_equal(length(fb$jobs()), 1L)  # B never started
      expect_equal(length(.rc_async$tasks), 0L)
    })
  })
})

test_that("errors and timeouts reach on_error; the queue cap refuses with 'Server busy'", {
  skip_if_not_installed("promises")
  with_fake_pool(function(fb) {
    shiny::testServer(gate_module(), {
      g <- session$userData$gate
      g$submit(list(key = "A", args = list()))
      fb$fail(1, simpleError("No libraries meet the threshold")); settle(session)
      expect_match(session$userData$errors()[[1]]$msg, "threshold")
      g$submit(list(key = "B", args = list()))
      fb$timeout(2); settle(session)
      expect_match(session$userData$errors()[[2]]$msg, "too long")
      # fill the app-level registry: 2 running + 6 waiting from other clients
      for (k in 1:8) rc_async_task_add(paste0("10.0.0.", k), "other")
      g$submit(list(key = "C", args = list()))
      expect_match(session$userData$errors()[[3]]$msg, "Server busy")
      expect_equal(length(fb$jobs()), 2L)
      expect_equal(g$status(), "idle")
    })
  }, opts = list(RiboCrypt.async_ip_cap = 50))
})

test_that("per-IP cap refuses a third task of the same client", {
  skip_if_not_installed("promises")
  with_fake_pool(function(fb) {
    shiny::testServer(gate_module(), {
      ip <- rc_async_client_ip(session)
      rc_async_task_add(ip, "tab1"); rc_async_task_add(ip, "tab2")
      session$userData$gate$submit(list(key = "A", args = list()))
      expect_match(session$userData$errors()[[1]]$msg, "already have 2")
      expect_equal(length(fb$jobs()), 0L)
    })
  })
})

test_that("queue position and notification text", {
  .rc_async$tasks <- list(); .rc_async$n <- 2L
  on.exit(rc_async_pool_stop())
  ids <- vapply(1:4, function(k) rc_async_task_add("ip", "s"), "")
  expect_equal(vapply(ids, rc_async_queue_position, 1L, USE.NAMES = FALSE), c(0L, 0L, 1L, 2L))
  expect_equal(rc_ordinal(1), "1st"); expect_equal(rc_ordinal(2), "2nd"); expect_equal(rc_ordinal(3), "3rd")
  expect_equal(rc_ordinal(11), "11th"); expect_equal(rc_ordinal(22), "22nd")
  html <- as.character(rc_async_note_ui("Drawing heatmap: ATF4, 4,380 libraries", 8, 0, 2L, "x"))
  expect_match(html, "Queued: 2nd in line")
  html <- as.character(rc_async_note_ui("Drawing heatmap: ATF4, 4,380 libraries", 8, 3, 0L, "x"))
  expect_match(html, "about 8 s"); expect_match(html, "animation-delay:-3s")
})

test_that("async default: on when the option is unset; FALSE or a missing mirai give the synchronous path", {
  rc_async_pool_stop()
  old <- options(RiboCrypt.async_heatmap = NULL, RiboCrypt.async_workers = NULL); on.exit(options(old))
  expect_true(rc_async_options()$enabled)       # unset = on (Håkon 2026-12-16)
  expect_identical(rc_async_options()$workers, 2L)
  expect_false(rc_async_enabled())               # no pool started yet: synchronous
  # pool packages missing: no pool start, plain button, synchronous path, silently
  local_mocked_bindings(rc_async_installed = function() FALSE)
  expect_null(rc_async_app_onstart(data.frame()))
  expect_false(grepl("bslib-task-button", as.character(megabrowser_draw_button("x-go"))))
  expect_false(rc_async_enabled())
  # an explicit FALSE turns it off whatever is installed
  local_mocked_bindings(rc_async_installed = function() TRUE)
  options(RiboCrypt.async_heatmap = FALSE)
  expect_false(rc_async_options()$enabled)
  expect_null(rc_async_app_onstart(data.frame()))
  expect_false(rc_async_enabled())
  expect_false(grepl("bslib-task-button", as.character(megabrowser_draw_button("x-go"))))
  # default / TRUE with the packages: the onStart hook starts the pool, the button is a task button
  options(RiboCrypt.async_heatmap = NULL)
  expect_true(is.function(rc_async_app_onstart(data.frame())))
  options(RiboCrypt.async_heatmap = TRUE)
  expect_true(is.function(rc_async_app_onstart(data.frame())))
  expect_false(rc_async_enabled())  # no pool started
  expect_s3_class(megabrowser_draw_button("x-go"), "shiny.tag.list")
  expect_match(as.character(megabrowser_draw_button("x-go")), "bslib-task-button", fixed = TRUE)
})

test_that("size guard raises the k-mer of large heatmaps and refuses huge reads", {
  # phase 0 cases (6,753 human libraries)
  atf4 <- megabrowser_size_guard(1338, 6753, 1, max_cells = 2.5e7, max_read_cells = 1e9)
  expect_false(atf4$raised); expect_false(atf4$refuse)
  expect_false(megabrowser_size_guard(3465, 6753, 1, max_cells = 2.5e7, max_read_cells = 1e9)$raised)  # SAMD11 mRNA
  g <- megabrowser_size_guard(22039, 6753, 1, max_cells = 2.5e7, max_read_cells = 1e9)
  expect_true(g$raised); expect_equal(g$kmer, 6L); expect_false(g$refuse)
  ttn <- megabrowser_size_guard(109224, 6753, 1, max_cells = 2.5e7, max_read_cells = 1e9)
  expect_equal(ttn$kmer, 20L); expect_false(ttn$refuse)
  big <- megabrowser_size_guard(347561, 6753, 1, max_cells = 2.5e7, max_read_cells = 1e9)
  expect_true(big$refuse); expect_equal(big$max_libraries, 2877L)
  expect_match(megabrowser_size_refused_text(347561, 6753, 2877), "at most 2,877 libraries")
  expect_false(megabrowser_size_guard(22039, 6753, 10, max_cells = 2.5e7, max_read_cells = 1e9)$raised)
  expect_false(megabrowser_size_guard(NA, 6753, 1)$raised)
})

test_that("worker run: data by reference, missing data marker, errors keep their class", {
  store <- new.env(); assign(".rc_async_data", store, envir = globalenv())
  on.exit(rm(".rc_async_data", envir = globalenv()))
  assign("h1", 5, envir = store)
  r <- rc_async_worker_run("rc_ordinal", list(), refs = list(k = "h1"))
  expect_equal(r$value, "5th")
  expect_s3_class(rc_async_worker_run("rc_ordinal", list(), refs = list(k = "nope")), "rc_async_need_data")
  r <- rc_async_worker_run("rc_ordinal", list(), inline = list(k = 2), hashes = list(k = "h2"))
  expect_equal(r$value, "2nd"); expect_equal(get("h2", store), 2)
  r <- rc_async_worker_run("rc_ordinal", list(k = "x"))   # an error in the worker comes back as a value
  expect_s3_class(r$value, "rc_async_error")
  e <- rc_async_unwrap(list(value = structure(list(condition = structure(class = c("rc_min_count_empty", "error", "condition"),
    list(message = "x", call = NULL, min_count = 100))), class = "rc_async_error")))
  expect_false(e$ok); expect_s3_class(e$error, "rc_min_count_empty")
  expect_equal(rc_async_failure(simpleError("5 | Timed out"))$kind, "timeout")
  expect_equal(rc_async_failure(simpleError("20 | Operation canceled"))$kind, "cancelled")
})

test_that("worker run: garbage is collected only above the RSS threshold (rc_loadtime a5)", {
  calls <- 0L
  local_mocked_bindings(gc = function(...) { calls <<- calls + 1L; invisible(NULL) }, .package = "base")
  rss <- rc_async_rss_gb()
  skip_if_not(is.finite(rss))
  r <- rc_async_worker_run("rc_ordinal", list(k = 3), gc = rss + 100)   # below the threshold: no collection
  expect_equal(r$value, "3rd"); expect_equal(calls, 0L); expect_true(is.finite(r$rss_gb))
  r <- rc_async_worker_run("rc_ordinal", list(k = 3), gc = 0)           # above it: collected, RSS read afterwards
  expect_equal(calls, 1L)
  rc_async_worker_run("rc_ordinal", list(k = 3), gc = TRUE); expect_equal(calls, 2L)
  rc_async_worker_run("rc_ordinal", list(k = 3), gc = FALSE); expect_equal(calls, 2L)
  withr::local_options(RiboCrypt.async_max_rss_gb = 6, RiboCrypt.async_gc_above_gb = NULL)
  expect_equal(rc_async_options()$gc_above_gb, 2)                      # default 2 GB
  withr::local_options(RiboCrypt.async_gc_above_gb = 50)                # never above the watchdog limit
  expect_equal(rc_async_options()$gc_above_gb, 6)
  withr::local_options(RiboCrypt.async_max_rss_gb = 1, RiboCrypt.async_gc_above_gb = NULL)
  expect_equal(rc_async_options()$gc_above_gb, 1)                      # default clamped to a lower limit
})

test_that("a failed async table becomes a validation error (no session crash) with its message", {
  e <- megabrowser_async_quiet_error(simpleError("This heatmap took too long"))
  expect_s3_class(e, "shiny.silent.error"); expect_s3_class(e, "rc_async_failed"); expect_s3_class(e, "simpleError")
  expect_equal(conditionMessage(e), "This heatmap took too long")
  v <- megabrowser_min_count_empty_condition(10)
  expect_identical(megabrowser_async_quiet_error(v), v)
  expect_null(megabrowser_async_quiet_error(NULL))
})

test_that("a gate whose pool stopped computes in the app process", {
  skip_if_not_installed("promises")
  with_fake_pool(function(fb) {
    shiny::testServer(gate_module(fun = "rc_ordinal"), {
      .rc_async$backend <- NULL   # e.g. the readiness probe failed after the module was built
      g <- session$userData$gate
      g$submit(list(key = "A", args = list(k = 4)))
      settle(session)
      expect_equal(session$userData$done()[[1]]$value, "4th")
      expect_equal(length(fb$jobs()), 0L)
      expect_false(exists(".rc_async_data", envir = globalenv(), inherits = FALSE))
    })
  })
})
