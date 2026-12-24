# Async computations in a worker pool (async heatmap plan 2026-12-16, phase 1)
#
# ribocrypt.org is one R process: a slow computation (a heatmap table of a long transcript in all
# libraries, 10-40 s) froze every session. Heavy, pure computations now run in a small pool of persistent
# mirai daemons; the session and the app stay responsive, and only the drawing of the result (plotly
# build + JSON) happens in the main process.
#
# Pieces:
# - pool (process level): rc_async_pool_start() / rc_async_pool_stop(), N = options(RiboCrypt.async_workers, 2)
#   daemons of the compute profile "ribocrypt". Large constant inputs (the done-samples metadata) are sent once
#   per daemon (rc_async_register_data(), sent again lazily to a daemon that lacks them).
# - gate (session level): rc_async_gate(), one per module. "Latest request wins": an identical request is
#   ignored, a different one replaces the single pending slot and cancels the running task, a result whose key
#   is no longer the latest is dropped. App-level caps: waiting queue (RiboCrypt.async_queue_cap, 6) and tasks
#   per client IP (RiboCrypt.async_ip_cap, 2); timeout (RiboCrypt.async_timeout_s, 120); daemon RSS limit
#   (RiboCrypt.async_max_rss_gb, 8) checked after every task; the daemon runs a full gc() after a task only when its
#   RSS is above RiboCrypt.async_gc_above_gb (default 2, clamped to the RSS limit), and grows its vector heap once at
#   start (RiboCrypt.async_worker_heap_mb, 1500, 0 = off). The session's running task is cancelled when the
#   session ends. Size guard of the heatmap: RiboCrypt.async_max_cells (2.5e7 cells / kmer, else the k-mer is raised)
#   and RiboCrypt.async_max_read_cells (1e9 cells read, else refused); see megabrowser_size_guard().
# - UI: one bottom-right notification per gate (text, estimate bar, queue position, Cancel), the draw button
#   shows its busy label while a task runs (and stays clickable: a new click replaces the request), and the
#   page gets the class rc-async-drawing (dims the old result, shows .rc-when-drawing notes).
# Switch: options(RiboCrypt.async_heatmap), default TRUE (Håkon 2026-12-16; unset = on, 2 workers). FALSE, mirai /
# nanonext / promises not installed or a pool that failed to start = the synchronous path, unchanged.
#
# Phase 2 (Meta-loci, QC/Global, Differential, Tracks heatmap): create a gate with the worker function name
# (a function of the RiboCrypt namespace taking plain arguments), a describe() function for the notification and
# an on_done() / on_error() pair; see the megabrowser heatmap (megabrowser_async_table()) for the pattern.

.rc_async <- new.env(parent = emptyenv())
.rc_async$state <- "off"          # off | starting | ready | failed
.rc_async$tasks <- list()          # in-flight tasks (dispatched, not settled), submit order: id -> list(session, ip, t0)
.rc_async$seq <- 0L
.rc_async$data <- list()           # registered constant inputs: name -> list(hash, value)
.rc_async$pids <- integer()
.rc_async$profile <- "ribocrypt"

#' Async options with their defaults
#' @return list
#' @keywords internal
rc_async_options <- function() {
  num <- function(name, default) {
    v <- suppressWarnings(as.numeric(getOption(name, default)))
    if (length(v) != 1L || is.na(v)) default else v
  }
  list(enabled = isTRUE(getOption("RiboCrypt.async_heatmap", TRUE)),
       workers = max(1L, as.integer(num("RiboCrypt.async_workers", 2))),
       queue_cap = max(0L, as.integer(num("RiboCrypt.async_queue_cap", 6))),
       ip_cap = max(1L, as.integer(num("RiboCrypt.async_ip_cap", 2))),
       timeout_s = num("RiboCrypt.async_timeout_s", 120),
       max_rss_gb = num("RiboCrypt.async_max_rss_gb", 8),
       # a daemon collects garbage after a task only above this RSS (a full gc() of the daemon heap took ~1 s
       # after an ATF4 x 5,774 library table, on the path of every result; rc_loadtime 2026-12-24 a5)
       # default 2 GB (review3 2026-12-24: max_rss_gb / 2 = 4 GB let 2 idle daemons hold ~+6 GB of garbage per app;
       # 2 GB keeps the ~1 s saving on ATF4-size tables, which leave the daemon at 1.2-2.7 GB, and bounds it at ~+2 GB)
       gc_above_gb = min(num("RiboCrypt.async_gc_above_gb", 2),
                         num("RiboCrypt.async_max_rss_gb", 8)),  # never above the limit: the decision stays that of a gc'd daemon
       worker_cache_mb = num("RiboCrypt.async_worker_cache_mb", 256),
       max_cells = num("RiboCrypt.async_max_cells", 2.5e7),
       max_read_cells = num("RiboCrypt.async_max_read_cells", 1e9))
}

#' Are the packages of the worker pool installed (mirai, nanonext, promises)?
#' @return logical(1)
#' @keywords internal
rc_async_installed <- function() {
  all(vapply(c("mirai", "nanonext", "promises"), requireNamespace, logical(1), quietly = TRUE))
}

#' Is the async path on (option not FALSE, mirai installed, pool started)?
#'
#' A gate created while the pool is still starting uses it as soon as it is ready; a failed or missing pool
#' falls back to the synchronous path.
#' @return logical(1)
#' @keywords internal
rc_async_enabled <- function() {
  isTRUE(rc_async_options()$enabled) && !is.null(.rc_async$backend) && .rc_async$state %in% c("starting", "ready")
}

#' Start the daemon pool (once per process)
#'
#' @param n integer, number of daemons
#' @param backend NULL (mirai) or a backend list (tests): list(submit = function(fun, args, data, timeout_s)
#'  -> list(promise, cancel), stop = function(), recycle = function(pid))
#' @return invisible state ("ready", "starting", "failed" or "off")
#' @keywords internal
rc_async_pool_start <- function(n = rc_async_options()$workers, backend = NULL) {
  if (!is.null(backend)) {
    .rc_async$backend <- backend
    .rc_async$state <- "ready"
    return(invisible(.rc_async$state))
  }
  if (!isTRUE(rc_async_options()$enabled)) return(invisible("off"))
  if (.rc_async$state %in% c("starting", "ready")) return(invisible(.rc_async$state))
  if (!requireNamespace("mirai", quietly = TRUE) || !requireNamespace("promises", quietly = TRUE)) {
    message("RiboCrypt async: package 'mirai' (or 'promises') is not installed; heatmaps are drawn synchronously.")
    .rc_async$state <- "failed"
    return(invisible("failed"))
  }
  ok <- tryCatch({
    # daemons are new Rscript processes: they need the library paths of this process (staged libraries in dev)
    libs <- c(.libPaths(), strsplit(Sys.getenv("R_LIBS"), .Platform$path.sep, fixed = TRUE)[[1]])
    Sys.setenv(R_LIBS = paste(unique(libs[nzchar(libs)]), collapse = .Platform$path.sep))
    mirai::daemons(0, .compute = .rc_async$profile)
    mirai::daemons(n, dispatcher = TRUE, .compute = .rc_async$profile)
    .rc_async$n <- n
    .rc_async$backend <- rc_async_mirai_backend()
    # (do.call: everywhere() quotes its expression; the language object itself must be passed)
    init_map <- do.call(mirai::everywhere, list(.expr = rc_async_worker_init_expr(), .args = list(init = rc_async_worker_init_args()),
                                                .compute = .rc_async$profile))
    promises::then(promises::as.promise(init_map), onFulfilled = function(pids) {
      .rc_async$pids <- union(.rc_async$pids, suppressWarnings(as.integer(unlist(pids))))
    }, onRejected = function(e) message("RiboCrypt async: worker start-up failed: ", conditionMessage(e)))
    # readiness probe: a daemon that cannot start (package missing, ...) would leave tasks waiting forever
    probe <- mirai::mirai(Sys.getpid(), .timeout = 180000, .compute = .rc_async$profile)
    promises::then(promises::as.promise(probe), onFulfilled = function(pid) {
      if (identical(.rc_async$state, "starting")) .rc_async$state <- "ready"
      message(sprintf("RiboCrypt async: workers ready (first daemon pid %s).", pid))
    }, onRejected = function(e) {
      message("RiboCrypt async: workers did not answer (", conditionMessage(e), "); heatmaps are drawn synchronously.")
      rc_async_pool_stop()
      .rc_async$state <- "failed"
    })
    TRUE
  }, error = function(e) {
    message("RiboCrypt async: worker pool failed to start (", conditionMessage(e), "); heatmaps are drawn synchronously.")
    try(mirai::daemons(0, .compute = .rc_async$profile), silent = TRUE)
    .rc_async$backend <- NULL
    FALSE
  })
  .rc_async$state <- if (ok) "starting" else "failed"
  if (ok) message(sprintf("RiboCrypt async: %d heatmap workers starting (compute profile '%s').", n, .rc_async$profile))
  invisible(.rc_async$state)
}

#' Stop the pool (app stop): daemons exit, in-flight tasks are dropped
#' @keywords internal
rc_async_pool_stop <- function() {
  b <- .rc_async$backend
  pids <- .rc_async$pids
  .rc_async$backend <- NULL
  .rc_async$tasks <- list()
  .rc_async$data <- list()
  .rc_async$pids <- integer()
  .rc_async$state <- "off"
  if (!is.null(b) && is.function(b$stop)) try(b$stop(pids), silent = TRUE)
  invisible(NULL)
}

#' shinyApp(onStart = ) of RiboCrypt_app(): start the pool, register the metadata, stop the pool with the app
#' @param metadata done-samples metadata (sent once per daemon)
#' @return function or NULL (async off)
#' @keywords internal
rc_async_app_onstart <- function(metadata = NULL) {
  if (!isTRUE(rc_async_options()$enabled)) return(NULL)
  # default on: without the pool packages the app stays on the synchronous path silently (an explicit
  # options(RiboCrypt.async_heatmap = TRUE) still logs why, in rc_async_pool_start())
  if (is.null(getOption("RiboCrypt.async_heatmap")) && !rc_async_installed()) return(NULL)
  function() {
    rc_async_pool_start()
    if (!is.null(metadata) && rc_async_enabled()) rc_async_register_data("metadata", metadata)
    shiny::onStop(rc_async_pool_stop)
  }
}

#' Worker start: arguments (development checkout or installed package, threads, cache size)
#' @keywords internal
rc_async_worker_init_args <- function() {
  dev <- ""
  if (isNamespaceLoaded("pkgload") && isTRUE(tryCatch(pkgload::is_dev_package("RiboCrypt"), error = function(e) FALSE)))
    dev <- tryCatch(pkgload::pkg_path(find.package("RiboCrypt")), error = function(e) "")
  heap_mb <- suppressWarnings(as.numeric(getOption("RiboCrypt.async_worker_heap_mb", 1500)))
  list(dev = dev, cache_mb = rc_async_options()$worker_cache_mb, libs = .libPaths(),
       heap_mb = if (length(heap_mb) == 1L && is.finite(heap_mb)) heap_mb else 0)
}

#' Worker start expression (run by everywhere() at start and before the first task of a replaced daemon)
#' @keywords internal
rc_async_worker_init_expr <- function() {
  quote({
    if (!isNamespaceLoaded("RiboCrypt")) {
      .libPaths(unique(c(init$libs, .libPaths())))
      if (nzchar(init$dev)) suppressMessages(pkgload::load_all(init$dev, quiet = TRUE, export_all = FALSE))
      else suppressMessages(library(RiboCrypt))
    }
    options(RiboCrypt.collection_cache_mb = init$cache_mb, RiboCrypt.async_heatmap = FALSE)
    data.table::setDTthreads(2)
    if (requireNamespace("fst", quietly = TRUE)) fst::threads_fst(2)
    if (!exists(".rc_async_data", envir = globalenv(), inherits = FALSE))
      assign(".rc_async_data", new.env(parent = emptyenv()), envir = globalenv())
    # Grow the vector heap once (allocate, free, collect): a fresh daemon starts with R's small GC trigger,
    # so its first heatmap tables (hundreds of MB) ran many full collections over the whole loaded
    # namespace heap (4 s of a 6.7 s first ATF4 table, 2026-12-24 perf/lt-a4-heap). RSS returns after gc().
    # Guarded: an allocation that fails (memory pressure, container limit) must not fail the worker init,
    # or .rc_async_ready stays FALSE and every later task re-runs the init and fails the same way (review3).
    if (isTRUE(init$heap_mb > 0)) try(local({ x <- numeric(init$heap_mb * 131072); rm(x); invisible(gc()) }), silent = TRUE)
    assign(".rc_async_ready", TRUE, envir = globalenv())
    if (nzchar(Sys.getenv("RIBOCRYPT_PERF_WRAP"))) RiboCrypt:::rc_perf_wrap_env()  # opt-in perf trace (speed_perf_trace.R)
    Sys.getpid()
  })
}

#' Register a constant input (e.g. the metadata) on every daemon, by hash
#' @param name character, argument name of the worker function
#' @param value the object
#' @keywords internal
rc_async_register_data <- function(name, value) {
  h <- rlang::hash(value)
  .rc_async$data[[name]] <- list(hash = h, value = value)
  b <- .rc_async$backend
  if (!is.null(b) && is.function(b$register)) try(b$register(name, h, value), silent = TRUE)
  invisible(h)
}

#' Data references of a task: registered objects go by hash (sent once per daemon), others inline
#' @param data named list of objects the worker function gets as arguments
#' @return list(refs = name -> hash, inline = name -> object)
#' @keywords internal
rc_async_data_refs <- function(data) {
  refs <- list(); inline <- list()
  for (nm in names(data)) {
    reg <- .rc_async$data[[nm]]
    if (!is.null(reg) && identical(reg$value, data[[nm]])) refs[[nm]] <- reg$hash else inline[[nm]] <- data[[nm]]
  }
  list(refs = refs, inline = inline)
}

#' Run one task in a daemon (called by the mirai expression)
#'
#' @param fun character, function of the RiboCrypt namespace
#' @param args list of arguments
#' @param refs named list name -> hash of registered data (looked up in the daemon's store)
#' @param inline named list of data sent with the task (stored by hash for the next task)
#' @param hashes named list name -> hash of the inline data
#' @param gc logical or numeric: TRUE collects garbage after every task, FALSE never, a number (GB) only when the
#'  resident memory is above it (daemons: the RSS watchdog reads the memory afterwards; below the threshold, which is
#'  below the watchdog limit, a collection cannot change its decision, so the ~1 s full gc() is skipped there)
#' @return list(value or error, pid, rss_gb, seconds) or a "rc_async_need_data" marker
#' @keywords internal
rc_async_worker_run <- function(fun, args, refs = list(), inline = list(), hashes = list(), gc = TRUE) {
  store <- get0(".rc_async_data", envir = globalenv(), inherits = FALSE)
  if (is.null(store)) {
    store <- new.env(parent = emptyenv())
    if (length(hashes)) assign(".rc_async_data", store, envir = globalenv())
  }
  for (nm in names(inline)) {
    if (!is.null(hashes[[nm]])) assign(hashes[[nm]], inline[[nm]], envir = store)
    args[[nm]] <- inline[[nm]]
  }
  missing <- character()
  for (nm in names(refs)) {
    v <- get0(refs[[nm]], envir = store, inherits = FALSE)
    if (is.null(v)) missing <- c(missing, nm) else args[[nm]] <- v
  }
  if (length(missing)) return(structure(list(missing = missing, pid = Sys.getpid()), class = "rc_async_need_data"))
  t0 <- Sys.time()
  f <- get(fun, envir = asNamespace("RiboCrypt"), mode = "function")
  value <- tryCatch(do.call(f, args), error = function(e) {
    e$call <- NULL
    structure(list(condition = e), class = "rc_async_error")
  })
  seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  rss_gb <- rc_async_rss_gb()
  if (isTRUE(gc) || (is.numeric(gc) && length(gc) == 1L && (!is.finite(rss_gb) || !is.finite(gc) || rss_gb > gc))) {
    gc(verbose = FALSE)
    rss_gb <- rc_async_rss_gb()
  }
  list(value = value, pid = Sys.getpid(), rss_gb = rss_gb, seconds = seconds)
}

#' Resident memory of a process in GB (Linux /proc; NA elsewhere)
#' @param pid integer, default this process
#' @keywords internal
rc_async_rss_gb <- function(pid = Sys.getpid()) {
  f <- sprintf("/proc/%d/status", as.integer(pid))
  if (!file.exists(f)) return(NA_real_)
  l <- tryCatch(grep("^VmRSS:", readLines(f, warn = FALSE), value = TRUE), error = function(e) character())
  if (!length(l)) return(NA_real_)
  as.numeric(gsub("[^0-9]", "", l)) / 1024^2
}

#' The mirai backend: submit / cancel / register / recycle / stop
#' @keywords internal
rc_async_mirai_backend <- function() {
  profile <- .rc_async$profile
  init <- rc_async_worker_init_args()
  init_expr <- rc_async_worker_init_expr()
  list(
    submit = function(fun, args, refs, inline, hashes, timeout_s) {
      m <- mirai::mirai({
        if (!exists(".rc_async_ready", envir = globalenv(), inherits = FALSE)) eval(init_expr)
        RiboCrypt:::rc_async_worker_run(fun, args, refs, inline, hashes, gc = gc_above_gb)
      }, fun = fun, args = args, refs = refs, inline = inline, hashes = hashes, init = init, init_expr = init_expr,
      gc_above_gb = rc_async_options()$gc_above_gb,
      .timeout = if (is.finite(timeout_s) && timeout_s > 0) timeout_s * 1000, .compute = profile)
      list(promise = promises::as.promise(m), cancel = function() mirai::stop_mirai(m))
    },
    register = function(name, hash, value) {
      mirai::everywhere({
        if (!exists(".rc_async_data", envir = globalenv(), inherits = FALSE))
          assign(".rc_async_data", new.env(parent = emptyenv()), envir = globalenv())
        assign(hash, value, envir = get(".rc_async_data", envir = globalenv()))
      }, .args = list(hash = hash, value = value), .compute = profile)
    },
    recycle = function(pid) {
      # a daemon over the memory limit is replaced; the dispatcher sends queued tasks to the new one
      tools::pskill(pid, tools::SIGTERM)
      mirai::launch_local(1L, .compute = profile)
    },
    stop = function(pids = integer()) {
      mirai::daemons(0, .compute = profile)
      # daemons exit when the connection closes; make sure none is left (e.g. one busy in a long task)
      deadline <- Sys.time() + 5
      alive <- function() pids[file.exists(sprintf("/proc/%d", pids))]
      while (length(alive()) && Sys.time() < deadline) Sys.sleep(0.2)
      for (pid in alive()) tools::pskill(pid, tools::SIGKILL)
    },
    describe = function() tryCatch(mirai::info(.compute = profile), error = function(e) NULL)
  )
}

# ---- app-level task registry (caps, queue position) ----------------------------------------------------

#' Client IP of a session (first X-Forwarded-For address from nginx, else the socket address)
#' @keywords internal
rc_async_client_ip <- function(session) {
  req <- tryCatch(suppressWarnings(session$request), error = function(e) NULL)
  if (is.null(req)) return("unknown")
  fwd <- req$HTTP_X_FORWARDED_FOR
  if (is.character(fwd) && length(fwd) && nzchar(fwd[1])) return(trimws(strsplit(fwd[1], ",", fixed = TRUE)[[1]][1]))
  req$REMOTE_ADDR %||% "unknown"
}

#' Can a new task be dispatched? Checks the global waiting queue and the per-IP cap
#' @param ip character(1)
#' @param opts rc_async_options()
#' @return NULL (yes) or the message to show
#' @keywords internal
rc_async_admit <- function(ip, opts = rc_async_options()) {
  tasks <- .rc_async$tasks
  n <- .rc_async$n %||% opts$workers
  waiting <- max(0L, length(tasks) - n)
  if (length(tasks) >= n && waiting >= opts$queue_cap)
    return(sprintf("Server busy: %d heatmaps are being drawn, please try again in a moment.", length(tasks)))
  same_ip <- sum(vapply(tasks, function(t) identical(t$ip, ip), logical(1)))
  if (same_ip >= opts$ip_cap)
    return(sprintf("You already have %d heatmaps being drawn (other tabs or windows). Please wait until one is done.", same_ip))
  NULL
}

#' Add / remove a task in the registry
#' @keywords internal
rc_async_task_add <- function(ip, token) {
  .rc_async$seq <- .rc_async$seq + 1L
  id <- paste0("t", .rc_async$seq)
  .rc_async$tasks[[id]] <- list(ip = ip, token = token, t0 = Sys.time())
  id
}
#' @rdname rc_async_task_add
#' @keywords internal
rc_async_task_remove <- function(id) {
  if (!is.null(id)) .rc_async$tasks[[id]] <- NULL
  invisible(NULL)
}

#' Queue position of a task: 0 = running (one of the first N), k = k-th in line
#' @keywords internal
rc_async_queue_position <- function(id) {
  i <- match(id, names(.rc_async$tasks))
  if (is.na(i)) return(0L)
  max(0L, i - (.rc_async$n %||% rc_async_options()$workers))
}

#' "1st", "2nd", "3rd", "4th" ...
#' @keywords internal
rc_ordinal <- function(k) {
  suffix <- if (k %% 100 %in% 11:13) "th" else switch(as.character(k %% 10), "1" = "st", "2" = "nd", "3" = "rd", "th")
  paste0(k, suffix)
}

#' After a task: replace a daemon whose memory grew above the limit
#' @keywords internal
rc_async_watchdog <- function(pid, rss_gb, opts = rc_async_options()) {
  if (length(pid) != 1L || is.na(pid) || !is.finite(rss_gb %||% NA_real_)) return(invisible(FALSE))
  .rc_async$pids <- union(.rc_async$pids, pid)
  if (rss_gb <= opts$max_rss_gb) return(invisible(FALSE))
  b <- .rc_async$backend
  message(sprintf("RiboCrypt async: worker %d uses %.1f GB (limit %.1f GB): replaced.", pid, rss_gb, opts$max_rss_gb))
  if (!is.null(b) && is.function(b$recycle)) try(b$recycle(pid), silent = TRUE)
  .rc_async$pids <- setdiff(.rc_async$pids, pid)
  invisible(TRUE)
}

# ---- session-level gate ----------------------------------------------------------------------------------

#' Per-module gate of async tasks ("latest request wins")
#'
#' @param session module session
#' @param fun character, worker function (RiboCrypt namespace)
#' @param on_done function(request, value): called with the result of the latest request
#' @param on_error function(request, condition): called when the latest request failed (not for cancelled ones)
#' @param describe function(request) -> list(text, estimate_s): notification text and rough duration
#' @param cache_get function(request) -> value or NULL: a hit is delivered right away (no worker)
#' @param cache_set function(request, value): store a finished result
#' @param button character, id (in the module) of the draw button: shows its busy label while a task runs
#' @param busy_target character, id (in the module) of the element that gets the class rc-async-drawing
#' @return list(submit(request), cancel(), status = reactive("idle" | "queued" | "running"), task = ExtendedTask)
#'  A request is a list(key = character(1), args = list(...), data = named list of registered objects, ...).
#' @keywords internal
rc_async_gate <- function(session, fun, on_done, on_error, describe = function(request) list(text = "Computing", estimate_s = 10),
                          cache_get = function(request) NULL, cache_set = function(request, value) NULL,
                          button = NULL, busy_target = NULL) {
  ns <- session$ns
  g <- new.env(parent = emptyenv())
  g$running <- NULL   # environment(request, handle, task_id, cancelled, t0)
  g$pending <- NULL
  g$latest <- NULL
  g$ended <- FALSE
  status <- shiny::reactiveVal("idle")
  note_id <- ns("rc_async_note")
  ip <- rc_async_client_ip(session)

  ui_state <- function(busy) {
    if (g$ended) return()
    try(session$sendCustomMessage("rc-async-state", list(
      busy = isTRUE(busy), button = if (!is.null(button)) ns(button), target = if (!is.null(busy_target)) ns(busy_target))),
      silent = TRUE)
  }
  note <- function(request, position = 0L) {
    if (g$ended) return()
    d <- tryCatch(describe(request), error = function(e) list(text = "Computing", estimate_s = 10))
    elapsed <- if (!is.null(g$running$t0) && position == 0L) as.numeric(difftime(Sys.time(), g$running$t0, units = "secs")) else 0
    try(shiny::showNotification(rc_async_note_ui(d$text, d$estimate_s, elapsed, position, ns("rc_async_cancel")),
                                id = note_id, duration = NULL, closeButton = FALSE, session = session), silent = TRUE)
  }
  note_off <- function() if (!g$ended) try(shiny::removeNotification(note_id, session = session), silent = TRUE)
  message_user <- function(text, type = "warning") if (!g$ended)
    try(shiny::showNotification(text, type = type, duration = 10, session = session), silent = TRUE)

  finish <- function(run) {
    rc_async_task_remove(run$task_id)
    if (identical(g$running, run)) g$running <- NULL
    if (!is.null(g$running)) return(invisible())  # (not expected: one dispatch at a time)
    nxt <- g$pending
    g$pending <- NULL
    if (!is.null(nxt) && !g$ended) {
      start(nxt)
    } else {
      status("idle"); note_off(); ui_state(FALSE)
    }
  }

  settle <- function(run, result) {
    # result: list(ok = TRUE, value) or list(ok = FALSE, error = condition, kind = "cancelled" | "timeout" | "error")
    req <- run$request
    if (isTRUE(result$ok)) {
      if (!is.null(result$pid)) rc_async_watchdog(result$pid, result$rss_gb)
      # also a cancelled / stale result that finished: another request (or user) may want it
      try(cache_set(req, result$value), silent = TRUE)
    }
    # stale-result guard: cancelled, session gone, or no longer the latest request of this gate
    latest <- identical(req$key, g$latest)
    rc_async_log("settle", session, req$key, sprintf("task=%s %s %s", run$task_id,
      if (isTRUE(result$ok)) "ok" else result$kind %||% "error",
      if (isTRUE(run$cancelled) || g$ended || !latest) "dropped" else "delivered"))
    if (isTRUE(run$cancelled) || g$ended) return(invisible())
    if (isTRUE(result$ok)) {
      if (latest) shiny::withReactiveDomain(session, on_done(req, result$value))
    } else if (latest) {
      if (identical(result$kind, "timeout")) {
        d <- tryCatch(describe(req), error = function(e) list())
        msg <- d$timeout_text %||% sprintf("This took too long (more than %d s) and was stopped.", as.integer(rc_async_options()$timeout_s))
        message_user(msg, "error")
        shiny::withReactiveDomain(session, on_error(req, simpleError(msg)))
      } else if (!identical(result$kind, "cancelled")) {
        shiny::withReactiveDomain(session, on_error(req, result$error))
      }
    }
    invisible()
  }

  # the ExtendedTask runs one dispatch at a time; the gate never invokes it while it runs (one pending slot)
  task <- shiny::ExtendedTask$new(function(run) {
    p <- tryCatch(run$handle$promise, error = function(e) promises::promise_reject(e))
    p <- promises::then(p, onFulfilled = function(res) rc_async_unwrap(res), onRejected = function(e) rc_async_failure(e))
    done <- promises::then(p, onFulfilled = function(result) {
      if (isTRUE(result$ok) && inherits(result$value, "rc_async_need_data")) {
        # a replaced daemon without the registered data: send it once with the task
        if (!g$ended && !isTRUE(run$cancelled) && is.null(g$pending)) {
          rc_async_task_remove(run$task_id)
          g$running <- NULL
          start(run$request, inline_all = TRUE)
        } else finish(run)
        return(invisible(NULL))
      }
      tryCatch(settle(run, result), error = function(e) message("RiboCrypt async: result handler failed: ", conditionMessage(e)))
      finish(run)
      invisible(NULL)
    })
    # The ExtendedTask settles only while its session lives: after the session ended its status is a destroyed
    # reactive ("Unhandled promise error ... session has been destroyed"); the bookkeeping above still runs.
    promises::promise(function(resolve, reject) {
      promises::then(done, onFulfilled = function(x) if (!g$ended) resolve(NULL),
                     onRejected = function(e) if (!g$ended) resolve(NULL))
    })
  })

  start <- function(request, inline_all = FALSE) {
    opts <- rc_async_options()
    refused <- rc_async_admit(ip, opts)
    if (!is.null(refused)) {
      message_user(refused, "warning")
      shiny::withReactiveDomain(session, on_error(request, structure(class = c("rc_async_refused", "error", "condition"),
                                                                     list(message = refused, call = NULL))))
      status("idle"); note_off(); ui_state(FALSE)
      return(invisible(FALSE))
    }
    data <- request$data %||% list()
    refs <- if (inline_all) list(refs = list(), inline = data) else rc_async_data_refs(data)
    hashes <- lapply(refs$inline, function(x) NULL)
    for (nm in names(refs$inline)) if (!is.null(.rc_async$data[[nm]])) hashes[[nm]] <- .rc_async$data[[nm]]$hash
    handle <- if (is.null(.rc_async$backend)) {
      # the pool stopped after this gate was created (workers did not start): compute here, as without async
      rc_async_log("local", session, request$key, "pool not available: computed in the app process")
      res <- rc_async_worker_run(fun, request$args, inline = data, gc = FALSE)
      list(promise = promises::promise_resolve(res), cancel = function() NULL)
    } else tryCatch(.rc_async$backend$submit(fun, request$args, refs$refs, refs$inline, hashes, opts$timeout_s),
                    error = function(e) list(promise = promises::promise_reject(e), cancel = function() NULL))
    task_id <- rc_async_task_add(ip, session$token)
    run <- new.env(parent = emptyenv())  # an environment: the cancelled flag set later is seen by the task's handlers
    run$request <- request; run$handle <- handle; run$task_id <- task_id; run$cancelled <- FALSE; run$t0 <- Sys.time()
    g$running <- run
    g$shown_pos <- NULL
    status("running")
    ui_state(TRUE)
    note(request, rc_async_queue_position(task_id))
    rc_async_log("dispatch", session, request$key, sprintf("task=%s inflight=%d", task_id, length(.rc_async$tasks)))
    task$invoke(g$running)
    invisible(TRUE)
  }

  cancel_running <- function() {
    r <- g$running
    if (is.null(r) || isTRUE(r$cancelled)) return(invisible())
    r$cancelled <- TRUE
    try(r$handle$cancel(), silent = TRUE)
    invisible()
  }

  submit0 <- function(request) {
    stopifnot(is.character(request$key), length(request$key) == 1L)
    if (g$ended) return(invisible("ended"))
    if (!is.null(g$running) && !isTRUE(g$running$cancelled) && identical(g$running$request$key, request$key)) {
      g$latest <- request$key
      g$pending <- NULL
      return(invisible("ignored"))
    }
    if (!is.null(g$pending) && identical(g$pending$key, request$key)) return(invisible("ignored"))
    g$latest <- request$key
    hit <- tryCatch(cache_get(request), error = function(e) NULL)
    if (!is.null(hit)) {
      g$pending <- NULL
      cancel_running()
      on_done(request, hit)
      return(invisible("cache"))
    }
    if (!is.null(g$running)) {
      g$pending <- request
      cancel_running()
      return(invisible("pending"))
    }
    start(request)
    invisible("started")
  }

  submit <- function(request) {
    r <- submit0(request)
    rc_async_log("submit", session, request$key, r)
    r
  }

  cancel <- function() {
    rc_async_log("cancel", session, g$latest %||% "", "user")
    g$pending <- NULL
    g$latest <- NULL
    cancel_running()
    note_off(); ui_state(FALSE)
    invisible()
  }

  # queue position / elapsed bar refresh while waiting in line
  shiny::observe({
    if (!identical(status(), "running") || is.null(g$running)) return()
    shiny::invalidateLater(1000)
    pos <- rc_async_queue_position(g$running$task_id)
    if (!identical(pos, g$shown_pos)) {
      if (pos == 0L && isTRUE(g$shown_pos > 0L)) g$running$t0 <- Sys.time()  # left the queue: the bar starts now
      g$shown_pos <- pos
      note(g$running$request, pos)
    }
  })
  shiny::observeEvent(session$input$rc_async_cancel, cancel(), ignoreInit = TRUE)
  session$onSessionEnded(function() {
    g$ended <- TRUE
    g$pending <- NULL
    cancel_running()
  })
  list(submit = submit, cancel = cancel, status = status, task = task, state = g)
}

#' One log line per gate event (options(RiboCrypt.async_log = FALSE) switches it off)
#' @keywords internal
rc_async_log <- function(event, session, key, detail = "") {
  if (isFALSE(getOption("RiboCrypt.async_log", TRUE))) return(invisible())
  token <- tryCatch(substr(session$token, 1, 6), error = function(e) "?")
  message(sprintf("rc_async %s %s session=%s key=%s %s", format(Sys.time(), "%H:%M:%OS3"), event, token,
                  substr(key %||% "", 1, 10), detail))
}

#' Settled value of a backend promise -> list(ok, value, pid, rss_gb) / list(ok = FALSE, error, kind)
#' @keywords internal
rc_async_unwrap <- function(res) {
  if (inherits(res, "rc_async_need_data")) return(list(ok = TRUE, value = res))
  if (is.list(res) && inherits(res$value, "rc_async_error"))
    return(list(ok = FALSE, error = res$value$condition, kind = "error"))
  if (is.list(res) && "value" %in% names(res)) return(list(ok = TRUE, value = res$value, pid = res$pid, rss_gb = res$rss_gb))
  list(ok = TRUE, value = res)
}

#' A rejected backend promise -> list(ok = FALSE, error, kind): mirai errorValue 5 = timeout, 20 = cancelled
#' @keywords internal
rc_async_failure <- function(e) {
  msg <- conditionMessage(e)
  kind <- if (grepl("timed out|errorValue 5\\b|^5 \\|", msg, ignore.case = TRUE)) "timeout" else
    if (grepl("cancel|errorValue 20\\b|^20 \\|", msg, ignore.case = TRUE)) "cancelled" else "error"
  list(ok = FALSE, error = e, kind = kind)
}

#' Bottom-right notification of a running / queued task
#' @param text character, what is computed ("Drawing heatmap: ATF4, 4,380 libraries")
#' @param estimate_s numeric, rough duration (the bar fills over it, to 95 \%)
#' @param elapsed_s numeric, seconds already running (the bar resumes there)
#' @param position integer, 0 = running, k = k-th in line
#' @param cancel_id character, input id of the Cancel link
#' @keywords internal
rc_async_note_ui <- function(text, estimate_s = 10, elapsed_s = 0, position = 0L, cancel_id = NULL) {
  est <- max(1, round(as.numeric(estimate_s %||% 10)))
  tagList(rc_async_css(),
    tags$div(class = "rc-async-note", role = "status",
      tags$div(class = "rc-async-text", text, if (position == 0L) sprintf(" (about %d s)", est)),
      if (position > 0L) tags$div(class = "rc-async-queue", sprintf("Queued: %s in line", rc_ordinal(position))) else
        tags$div(class = "rc-async-bar", tags$div(class = "rc-async-bar-fill",
          style = sprintf("animation-duration:%ss; animation-delay:-%ss;", est, round(max(0, elapsed_s), 1)))),
      if (!is.null(cancel_id)) shiny::actionLink(cancel_id, "Cancel", class = "rc-async-cancel")))
}

#' CSS + JS of the async state (notification bar, dimmed result, busy button that stays clickable)
#' @keywords internal
rc_async_css <- function() {
  htmltools::singleton(tags$head(
    tags$style(HTML(
      ".rc-async-note { min-width: 240px; }
       .rc-async-bar { height: 6px; background: var(--rc-border,#e2ebe8); border-radius: 3px; overflow: hidden; margin: 6px 0 4px 0; }
       .rc-async-bar-fill { height: 100%; width: 95%; background: var(--rc-accent,#218477); transform-origin: left;
         animation-name: rc-async-fill; animation-timing-function: ease-out; animation-fill-mode: both; }
       @keyframes rc-async-fill { from { transform: scaleX(0.02); } to { transform: scaleX(1); } }
       .rc-async-queue { font-size: .9rem; color: var(--rc-muted,#74888a); margin: 4px 0; }
       .rc-async-cancel { font-size: .85rem; }
       .rc-async-drawing .js-plotly-plot, .rc-async-drawing .plotly { opacity: .45; transition: opacity .3s; }
       html.rc-async-drawing .rc-when-drawing { display: block; }")),
    tags$script(HTML(rc_async_js()))))
}

#' Client side of rc-async-state: html class, dimmed target, busy label on the (clickable) task button
#' @keywords internal
rc_async_js <- function() {
  "(function(){ if (window.rcAsyncBound) return; window.rcAsyncBound = true;
    var busy = {}, count = 0;
    function apply(id){ var b = document.getElementById(id); if (!b) return;
      var sw = b.querySelector('bslib-switch-inline'); var on = !!busy[id];
      if (on) { if (sw && sw.case !== 'busy') sw.case = 'busy'; if (b.disabled) b.disabled = false; }
      else if (sw && sw.case !== 'ready') { sw.case = 'ready'; b.disabled = false; } }
    function watch(id){ var b = document.getElementById(id); if (!b || b.rcAsyncWatched) return; b.rcAsyncWatched = true;
      var sw = b.querySelector('bslib-switch-inline');
      var mo = new MutationObserver(function(){ if (busy[id]) apply(id); });
      mo.observe(b, {attributes: true, attributeFilter: ['disabled']});
      if (sw) mo.observe(sw, {attributes: true, attributeFilter: ['case']}); }
    function reg(){ if (!window.Shiny || !Shiny.addCustomMessageHandler) return setTimeout(reg, 100);
      Shiny.addCustomMessageHandler('rc-async-state', function(m){
        if (m.button) { busy[m.button] = !!m.busy; watch(m.button); apply(m.button); }
        if (m.target) { var t = document.getElementById(m.target); if (t) t.classList.toggle('rc-async-drawing', !!m.busy); }
        var any = false; for (var k in busy) if (busy[k]) any = true;
        document.documentElement.classList.toggle('rc-async-drawing', any || (!m.button && !!m.busy));
        document.documentElement.classList.toggle('rc-drawing', any); }); }
    reg(); })();"
}
