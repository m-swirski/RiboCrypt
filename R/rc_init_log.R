# App init log and pre-render level (2026-12-08).
#
# What the app pre-renders / preloads at process start and in idle time is decided in ONE table
# (rc_prerender_items()) by the pre-render level, `options(RiboCrypt.prerender = "default" | "none" | "all")`
# or `RiboCrypt_app(prerender =)`; the older per-item options (RiboCrypt.census_prerender,
# ribocrypt.translon_preload, ...) stay as overrides: an explicitly set item option wins over the level.
# Every start-up item reports one line, in the style of "Atlas in numbers pre-rendered (4.1 s)":
#   <item> <verb> (x.x s)            done (verb: pre-rendered, loaded, built, ...)
#   <item> skipped (lazy)            turned off by the level or its option: computed on the first visit
#   <item> not available: <reason>   nothing to pre-render (no metadata, product missing, ...)
#   <item> failed: <message>         error (caught: the app starts, the page computes on its first visit)
# and a total line when the last (deferred) item is done. The records are kept for tests and a future
# status page: rc_init_log_table().

.rc_init <- new.env(parent = emptyenv())

#' Pre-render levels of the app
#' @return character: "default", "none", "all"
#' @keywords internal
rc_prerender_levels <- function() c("default", "none", "all")

#' Validate a pre-render setting
#'
#' Either a level, one of rc_prerender_levels() (unambiguous prefixes are not accepted), or per-item switches on
#' top of a level: a named logical vector or list whose names are items of rc_prerender_items() (alias
#' "ortholog" / "orthologs" = "translon_orthologs") and optionally "level", e.g.
#' `options(RiboCrypt.prerender = c(ortholog = FALSE))` (level "default", ortholog table off) or
#' `list(level = "all", census = FALSE)`. A switch wins over the item's older option and over the level.
#' @param level character(1) level, or named logical vector / list of switches
#' @return the level, character(1); switches in attribute "items" (named logical)
#' @keywords internal
rc_prerender_check <- function(level) {
  if (!is.null(names(level)) && length(level) && !(length(level) == 1L && identical(names(level), "level"))) {
    x <- as.list(level)
    lvl <- if (is.null(x[["level"]])) "default" else as.character(x[["level"]])
    x[["level"]] <- NULL
    keys <- names(x)
    alias <- c(ortholog = "translon_orthologs", orthologs = "translon_orthologs")
    keys <- ifelse(keys %in% names(alias), alias[keys], keys)
    known <- rc_prerender_items()$item
    bad <- setdiff(keys, known)
    if (length(bad) || any(!nzchar(keys)))
      stop("Unknown pre-render item(s) in prerender / option RiboCrypt.prerender: ",
           paste0('"', bad, '"', collapse = ", "), ". Items: ", paste(known, collapse = ", "), call. = FALSE)
    vals <- vapply(x, function(v) {
      v <- if (is.character(v)) toupper(v) else v
      if (isTRUE(v) || identical(v, "TRUE")) TRUE else if (isFALSE(v) || identical(v, "FALSE") || identical(v, "NONE")) FALSE else
        stop("pre-render switches must be TRUE or FALSE", call. = FALSE)
    }, logical(1))
    out <- rc_prerender_check(lvl)
    attr(out, "items") <- stats::setNames(vals, keys)
    return(out)
  }
  if (!is.null(names(level))) level <- unname(level)
  if (!is.character(level) || length(level) != 1L || is.na(level) || !level %in% rc_prerender_levels())
    stop("prerender (option RiboCrypt.prerender) must be one of: ",
         paste0('"', rc_prerender_levels(), '"', collapse = ", "),
         ", or named item switches such as c(ortholog = FALSE)", call. = FALSE)
  level
}

#' Active pre-render level: the level of the running app (RiboCrypt_app(prerender =)), else
#' `options(RiboCrypt.prerender)`, else "default"
#' @return character(1)
#' @keywords internal
rc_prerender_level <- function() rc_prerender_check(.rc_init$level %||% getOption("RiboCrypt.prerender", "default"))

#' Start-up items and the pre-render level that turns each on (the one level -> item table)
#'
#' `when`: "start" = while the app is built (before "Listening"); "deferred" = once per process when the
#' event loop starts (later::later, after "Listening"); "session" = in idle time of every session after its
#' first page flush (module servers; delay in the item's option); "page" = by the browser with the page.
#' `options`: per-item override options, the first one that is set wins over the level (FALSE or "none" = off,
#' anything else = on).
#' @return data.table(item, label, verb, when, options (list), default, none, all)
#' @keywords internal
rc_prerender_items <- function() {
  row <- function(item, label, when, options, default, all = TRUE, verb = "pre-rendered")
    data.table::data.table(item = item, label = label, verb = verb, when = when, options = list(options),
                           none = FALSE, default = default, all = all)
  data.table::rbindlist(list(
    row("home", "Home atlas data", "start", "RiboCrypt.home_preload", TRUE, verb = "embedded in the page"),
    row("collection_leaders", "Default collection leaders", "start", "RiboCrypt.leaders_preload", TRUE, verb = "loaded"),
    row("plotly", "Plotly library", "page", "ribocrypt.observatory_plotly_preload", TRUE, verb = "preloaded with the page"),
    row("page", "Page HTML (first visitor)", "deferred", "RiboCrypt.page_prerender", TRUE),
    row("bytecompile", "Byte-compiled package (hot paths now, the rest in idle time)", "deferred", "RiboCrypt.bytecompile", TRUE,
        verb = "compiled"),
    row("translon_table", "Translons table (default species)", "deferred", "ribocrypt.translon_preload", TRUE),
    row("gene_card", "Gene card (default gene)", "deferred", "ribocrypt.gene_card_preload", TRUE),
    row("census", "Atlas in numbers", "deferred", "RiboCrypt.census_prerender", TRUE),
    row("translon_atlas", "Translons atlas", "deferred", c("RiboCrypt.translon_atlas_prerender", "ribocrypt.translon_preload"), TRUE),
    row("qc", "QC library page", "deferred", "RiboCrypt.qc_prerender", TRUE),
    row("translon_orthologs", "Ortholog table (Translon card conservation, Orthologs page)", "deferred",
        c("RiboCrypt.ortholog_prerender", "ribocrypt.translon_preload"), TRUE, verb = "loaded"),
    row("ortholog_index", "All-species ortholog index (Orthologs page)", "deferred", "RiboCrypt.ortholog_index_prerender", TRUE,
        verb = "loaded"),
    row("qc_collection", "QC collection and study tabs", "deferred", "RiboCrypt.qc_collection_prerender", FALSE),
    row("translon_atlas_views", "Translons atlas (counts and phone figures)", "deferred", "RiboCrypt.translon_atlas_views_prerender", FALSE),
    row("prewarm_observatory", "Select page modules", "session", "ribocrypt.observatory_prewarm", TRUE, verb = "prewarmed"),
    row("prewarm_gene_card", "Gene card module", "session", "ribocrypt.gene_card_prewarm", TRUE, verb = "prewarmed"),
    row("prewarm_translons", "Translons modules", "session", "ribocrypt.translon_module_prewarm", TRUE, verb = "prewarmed"),
    row("prewarm_megabrowser", "Heatmap (MegaBrowser) module after a Tutorial visit", "session", "ribocrypt.megabrowser_prewarm", TRUE, verb = "prewarmed")))
}

#' Is a start-up item on? (its explicitly set option, else the pre-render level)
#' @param item character(1), `item` of rc_prerender_items()
#' @param level pre-render level
#' @return logical(1)
#' @keywords internal
rc_prerender_on <- function(item, level = rc_prerender_level()) {
  items <- rc_prerender_items()
  i <- match(item, items$item)
  if (is.na(i)) stop("Unknown pre-render item: ", item)
  level <- rc_prerender_check(level)
  switches <- attr(level, "items")
  if (item %in% names(switches)) return(isTRUE(switches[[item]]))
  for (o in items$options[[i]]) {
    v <- getOption(o)
    if (!is.null(v)) return(!(isFALSE(v) || identical(v, "none")))
  }
  isTRUE(items[[rc_prerender_check(level)]][i])
}

#' Delay (s) of a per-session idle prewarm, or NULL when it is off (level or option)
#' @param item item of rc_prerender_items() (when = "session")
#' @param option the item's option: FALSE = off, a number = delay in seconds
#' @param default default delay
#' @return numeric(1) or NULL
#' @keywords internal
rc_prewarm_delay <- function(item, option, default) {
  if (!rc_prerender_on(item)) return(NULL)
  delay <- getOption(option, default)
  if (is.null(delay) || isTRUE(delay)) delay <- default
  as.numeric(delay)
}

# ---- log ------------------------------------------------------------------------------------------

rc_init_now <- function() proc.time()[["elapsed"]]

#' Start the init log of an app (clears the records of an earlier app in this process)
#' @param level pre-render level of the app
#' @param quiet logical, keep the records but print nothing (apps built per session under access control)
#' @return the level (invisibly)
#' @keywords internal
rc_init_log_start <- function(level = getOption("RiboCrypt.prerender", "default"), quiet = FALSE) {
  level <- rc_prerender_check(level)
  generation <- (.rc_init$generation %||% 0L) + 1L  # deferred items of a replaced app are dropped
  rm(list = ls(.rc_init, all.names = TRUE), envir = .rc_init)
  .rc_init$generation <- generation
  .rc_init$level <- level
  .rc_init$quiet <- isTRUE(quiet)
  .rc_init$records <- list()
  .rc_init$spent <- 0       # seconds of finished steps (a step's time excludes the steps inside it)
  .rc_init$pending <- 0L    # deferred items not finished yet
  .rc_init$built <- FALSE   # TRUE once the app object is built (rc_init_log_finish())
  .rc_init$total <- NULL
  sw <- attr(level, "items")
  sw_text <- if (length(sw)) paste0(", ", paste0(names(sw), " = ", sw, collapse = ", ")) else ""
  if (!.rc_init$quiet) message("RiboCrypt init (prerender = \"", level, "\"", sw_text, "), ", format(Sys.time(), "%Y-%m-%d %H:%M"))
  invisible(level)
}

#' Forget the app's level and records (tests)
#' @keywords internal
rc_init_log_reset <- function() {
  generation <- (.rc_init$generation %||% 0L) + 1L
  rm(list = ls(.rc_init, all.names = TRUE), envir = .rc_init)
  .rc_init$generation <- generation
  invisible(NULL)
}

#' One line of the init log
#' @param label item name as shown
#' @param status "done", "session", "skipped", "unavailable" or "failed"
#' @param seconds numeric (done) or NA
#' @param detail reason (unavailable), error message (failed), note (session) or ""
#' @param verb what was done ("pre-rendered", "loaded", "built", ...)
#' @return character(1)
#' @keywords internal
rc_init_log_line <- function(label, status, seconds = NA_real_, detail = "", verb = "pre-rendered") {
  one <- function(x) gsub("\\s+", " ", trimws(paste(x, collapse = " ")))
  switch(status,
    done = if (is.na(seconds)) paste0(label, " ", verb, if (nzchar(one(detail))) paste0(" (", one(detail), ")"))
           else sprintf("%s %s (%.1f s%s)", label, verb, seconds, if (nzchar(one(detail))) paste0("; ", one(detail)) else ""),
    session = paste0(label, " ", verb, " per session", if (nzchar(detail)) paste0(" (", one(detail), ")")),
    skipped = paste(label, "skipped (lazy)"),
    unavailable = paste0(label, " not available: ", one(detail)),
    failed = paste0(label, " failed: ", one(detail)),
    stop("Unknown init log status: ", status))
}

#' Add a record to the init log and print its line
#' @inheritParams rc_init_log_line
#' @param item item key of rc_prerender_items(), or NA for set-up steps that no level turns off
#' @return the line (invisibly)
#' @keywords internal
rc_init_log_add <- function(label, status, seconds = NA_real_, detail = "", verb = "pre-rendered", item = NA_character_) {
  line <- rc_init_log_line(label, status, seconds, detail, verb)
  if (is.null(.rc_init$records)) .rc_init$records <- list()
  .rc_init$records[[length(.rc_init$records) + 1L]] <- data.table::data.table(
    item = label, status = status, seconds = as.numeric(seconds), detail = as.character(detail),
    id = as.character(item), verb = verb)
  if (!isTRUE(.rc_init$quiet)) message(line)
  invisible(line)
}

#' Records of the init log
#' @return data.table(item, status ("done", "session", "skipped", "unavailable", "failed"), seconds, detail,
#'  id (item of rc_prerender_items() or NA for set-up steps), verb), one row per logged item in log order
#' @keywords internal
rc_init_log_table <- function() {
  if (!length(.rc_init$records)) return(data.table::data.table(item = character(), status = character(), seconds = numeric(),
                                                               detail = character(), id = character(), verb = character()))
  data.table::rbindlist(.rc_init$records)
}

#' Add a note to the line of the running init step ("<item> loaded (x s; <note>)")
#' @param note character(1), e.g. "precomputed" or "not precomputed: run build_ortholog_table_product()"
#' @keywords internal
rc_init_note <- function(note) {
  .rc_init$note <- as.character(note)
  invisible(NULL)
}

#' Signal from inside an init step that there is nothing to pre-render
#' @param reason character(1), shown as "<item> not available: <reason>"
#' @keywords internal
rc_init_unavailable <- function(reason) {
  stop(structure(class = c("rc_init_unavailable", "error", "condition"), list(message = as.character(reason), call = NULL)))
}

#' Clock of an init step: seconds since `mark` without the time of the steps that ran inside
#' @param mark NULL (start a clock) or the value of an earlier call
#' @return a mark (list) or numeric(1) seconds; the seconds are added to the log's spent time
#' @keywords internal
rc_init_clock <- function(mark = NULL) {
  spent <- .rc_init$spent %||% 0
  if (is.null(mark)) return(list(t = rc_init_now(), spent = spent))
  own <- max(0, (rc_init_now() - mark$t) - (spent - mark$spent))
  .rc_init$spent <- spent + own
  own
}

#' Run one start-up item and log it
#'
#' @param label item name as shown in the log
#' @param expr the work (evaluated at most once; not evaluated when the item is off or not available)
#' @param item item key of rc_prerender_items() (its level / option decides `enabled`, its label and verb are
#'  the defaults), or NULL for a set-up step
#' @param verb verb of the "done" line
#' @param enabled logical, FALSE logs "skipped (lazy)"
#' @param unavailable NULL, or a reason: logs "not available: <reason>" (checked after `enabled`)
#' @param defer logical, run when the event loop starts (later::later, after "Listening") instead of now
#' @param critical logical, let errors through (set-up steps the app cannot start without); otherwise an
#'  error is logged as "failed" and NULL is returned
#' @param steps NULL, or (instead of `expr`) a list of functions run in order, sharing state through their
#'  environment. Deferred, each one runs in its own queue turn (a visitor's request is served between two
#'  of them, rc_init_run_queue()); the item logs one line after the last one. A step may return
#'  rc_init_steps(...) to add steps right after itself. The first unavailable / failed step ends the item.
#' @return the value of `expr` (invisibly), NULL when skipped, not available, failed or deferred
#' @keywords internal
rc_init_step <- function(label = NULL, expr, item = NULL, verb = NULL, enabled = NULL, unavailable = NULL,
                         defer = FALSE, critical = FALSE, steps = NULL) {
  if (!is.null(item)) {
    items <- rc_prerender_items()
    i <- match(item, items$item)
    if (is.na(i)) stop("Unknown pre-render item: ", item)
    row <- items[i]
    label <- label %||% row$label; verb <- verb %||% row$verb
    if (is.null(enabled)) enabled <- rc_prerender_on(item)
  }
  verb <- verb %||% "pre-rendered"; key <- item %||% NA_character_
  if (isFALSE(enabled)) { rc_init_log_add(label, "skipped", verb = verb, item = key); return(invisible(NULL)) }
  if (!is.null(unavailable)) { rc_init_log_add(label, "unavailable", detail = unavailable, verb = verb, item = key); return(invisible(NULL)) }
  run <- function() {
    mark <- rc_init_clock()
    saved_note <- .rc_init$note; .rc_init$note <- NULL  # rc_init_note() of this step (nested steps keep theirs)
    on.exit(.rc_init$note <- saved_note)
    if (critical) {
      value <- expr
      rc_init_log_add(label, "done", rc_init_clock(mark), detail = .rc_init$note %||% "", verb = verb, item = key)
      return(invisible(value))
    }
    out <- tryCatch(list(value = expr),
      rc_init_unavailable = function(e) list(status = "unavailable", detail = conditionMessage(e)),
      error = function(e) list(status = "failed", detail = conditionMessage(e)))
    seconds <- rc_init_clock(mark)
    if (is.null(out$status)) rc_init_log_add(label, "done", seconds, detail = .rc_init$note %||% "", verb = verb, item = key)
    else rc_init_log_add(label, out$status, seconds, out$detail, verb = verb, item = key)
    invisible(out$value)
  }
  if (!is.null(steps) && !isTRUE(defer)) delayedAssign("expr", rc_init_run_steps(steps))
  if (!isTRUE(defer)) return(run())
  .rc_init$pending <- (.rc_init$pending %||% 0L) + 1L
  generation <- .rc_init$generation
  if (!is.null(steps)) {
    # one queue turn per step; the clock and the note add up over the turns
    acc <- new.env(parent = emptyenv()); acc$seconds <- 0; acc$note <- NULL
    # per-item postponement state (rc_init_run_queue()): the max_wait cap holds for the item, not for each step
    item_state <- new.env(parent = emptyenv()); item_state$forced <- FALSE; item_state$first_wait <- NULL
    turn <- function(i) structure(turn_fn(i), rc_item_state = item_state)
    turn_fn <- function(i) function() {
      if (!identical(generation, .rc_init$generation)) return(invisible(NULL))
      mark <- rc_init_clock()
      saved_note <- .rc_init$note; .rc_init$note <- acc$note
      out <- tryCatch({
        more <- if (i <= length(steps)) steps[[i]]()
        if (inherits(more, "rc_init_steps")) steps <<- append(steps, unclass(more), after = i)
        NULL
      }, rc_init_unavailable = function(e) list(status = "unavailable", detail = conditionMessage(e)),
         error = function(e) list(status = "failed", detail = conditionMessage(e)))
      acc$note <- .rc_init$note; .rc_init$note <- saved_note
      acc$seconds <- acc$seconds + rc_init_clock(mark)
      if (is.null(out) && i < length(steps)) {
        rc_init_defer(turn(i + 1L), front = TRUE)  # next step of this item before the other items
        return(invisible(NULL))
      }
      if (is.null(out)) rc_init_log_add(label, "done", acc$seconds, detail = acc$note %||% "", verb = verb, item = key)
      else rc_init_log_add(label, out$status, acc$seconds, out$detail, verb = verb, item = key)
      .rc_init$pending <- max(0L, (.rc_init$pending %||% 1L) - 1L)
      rc_init_log_total()
      invisible(NULL)
    }
    rc_init_defer(turn(1L))
    return(invisible(NULL))
  }
  rc_init_defer(function() {
    if (!identical(generation, .rc_init$generation)) return(invisible(NULL))  # another app was built since
    run()
    .rc_init$pending <- max(0L, (.rc_init$pending %||% 1L) - 1L)
    rc_init_log_total()
  })
  invisible(NULL)
}

#' Steps of a start-up item (rc_init_step(steps =)): a list of functions; a step returning this adds them after itself
#' @param ... functions, or one list of functions
#' @return list of class "rc_init_steps"
#' @keywords internal
rc_init_steps <- function(...) {
  x <- list(...)
  if (length(x) == 1L && is.list(x[[1L]]) && !is.function(x[[1L]])) x <- x[[1L]]
  structure(unname(x), class = "rc_init_steps")
}

#' Run the steps of a start-up item in one go (not deferred, or outside the app): steps added by a step run too
#' @param steps list of functions (rc_init_steps())
#' @return the value of the last step, invisibly
#' @keywords internal
rc_init_run_steps <- function(steps) {
  steps <- unclass(steps); i <- 1L; value <- NULL
  while (i <= length(steps)) {
    value <- steps[[i]]()
    if (inherits(value, "rc_init_steps")) { steps <- append(steps, unclass(value), after = i); value <- NULL }
    i <- i + 1L
  }
  invisible(value)
}

# Queue of deferred start-up items, shared by all apps of the process (an item of a replaced app returns
# at once: generation check in rc_init_step()).
.rc_init_queue <- new.env(parent = emptyenv())

#' Run a function after "Listening", one queued item per event-loop turn
#'
#' Items run in the order they were queued. The next item is scheduled only when the previous one has
#' finished, with a small delay (`options(RiboCrypt.deferred_yield = 0.01)` seconds): a request that
#' arrived meanwhile (page, websocket, session start) is served between two items instead of after all of
#' them. With delay 0, later::run_now() runs the next item before the waiting request.
#' @param fn function()
#' @param front logical, run before the queued items (the next step of the item that is running)
#' @return invisible(NULL)
#' @keywords internal
rc_init_defer <- function(fn, front = FALSE) {
  .rc_init_queue$items <- if (isTRUE(front)) c(list(fn), .rc_init_queue$items) else c(.rc_init_queue$items, list(fn))
  if (!isTRUE(.rc_init_queue$scheduled)) {
    .rc_init_queue$scheduled <- TRUE
    later::later(rc_init_run_queue, delay = 0)
  }
  invisible(NULL)
}

#' Note user activity for the deferred start-up queue (session start, every session flush)
#'
#' While a visitor's session is busy (it flushed within the last `options(RiboCrypt.deferred_quiet = 2)`
#' seconds), the queue waits before starting its next item, so a visitor who arrives right after
#' "Listening" is served before the remaining pre-renders (each item still runs to its end once started).
#' An item is postponed at most `options(RiboCrypt.deferred_max_wait = 30)` seconds in total.
#' @return invisible(NULL)
#' @keywords internal
rc_init_note_activity <- function() {
  .rc_init_queue$activity <- Sys.time()
  invisible(NULL)
}

#' Note activity on every HTTP request of the app (page, assets, selectize choices, blobs)
#'
#' A visitor's page request arrives before its session: from then on the deferred start-up queue waits for a
#' quiet moment (rc_init_queue_wait()), so the event loop is free for the visitor's asset requests and session.
#' @param app shiny app object
#' @return the app with a wrapped httpHandler
#' @keywords internal
rc_activity_route <- function(app) {
  handler <- app$httpHandler
  app$httpHandler <- function(req) {
    rc_init_note_activity()
    # only while start-up items are queued (review5 fix 2: after init a crawler / uptime monitor grew the list)
    if (identical(req$REQUEST_METHOD, "GET") && (req$PATH_INFO %||% "/") %in% c("/", "") && length(.rc_init_queue$items))
      rc_init_note_page()
    handler(req)
  }
  app
}

#' Note a page request ("/"): the deferred start-up queue waits until a session of this visitor has started
#'
#' Between the page response and the websocket the browser loads and runs the scripts (Plotly, Shiny; 1-3 s),
#' with no request reaching R (static assets are served by httpuv's own thread). A pre-render started in that gap
#' delayed the visitor's session start and so the first click. A noted page is dropped when a session starts
#' (rc_init_session_start()) or after `options(RiboCrypt.deferred_page_wait = 10)` seconds.
#' @param now rc_init_now()
#' @return invisible(NULL)
#' @keywords internal
rc_init_note_page <- function(now = rc_init_now()) {
  page_wait <- suppressWarnings(as.numeric(getOption("RiboCrypt.deferred_page_wait", 10)))
  pages <- .rc_init_queue$pages
  if (length(pages) && length(page_wait) == 1L && !is.na(page_wait)) pages <- pages[now - pages < page_wait]  # prune by age
  .rc_init_queue$pages <- c(pages, now)
  invisible(NULL)
}

#' Track a new session for the deferred start-up queue: the queue waits while it lands
#'
#' The session is "landing" from its start until its first-render gate opens (rc_first_render_gate(): the landing
#' tab has rendered and the client was idle for 0.5 s), at most `options(RiboCrypt.deferred_landing_max = 15)`
#' seconds, and for `options(RiboCrypt.deferred_landing_grace = 3)` seconds after that (the visitor's first
#' click usually comes within seconds of the landing page). It also drops the oldest noted page request.
#' @param session shiny session (NULL: only the page is dropped)
#' @param gate rc_first_render_gate() of the session, or NULL
#' @param now rc_init_now()
#' @return invisible(NULL)
#' @keywords internal
rc_init_session_start <- function(session = NULL, gate = NULL, now = rc_init_now()) {
  if (length(.rc_init_queue$pages)) .rc_init_queue$pages <- .rc_init_queue$pages[-1L]
  if (is.null(session)) return(invisible(NULL))
  token <- session$token %||% paste0("s", now)
  if (is.null(.rc_init_queue$landing)) .rc_init_queue$landing <- new.env(parent = emptyenv())
  land <- .rc_init_queue$landing
  assign(token, c(start = now, landed = NA_real_), envir = land)
  if (!is.null(gate)) {
    landed <- function() if (exists(token, envir = land, inherits = FALSE))
      assign(token, c(start = now, landed = rc_init_now()), envir = land)
    if (isTRUE(gate$open)) landed() else gate$waiters <- c(gate$waiters, list(landed))
  }
  if (is.function(session$onSessionEnded))
    session$onSessionEnded(function() if (exists(token, envir = land, inherits = FALSE)) rm(list = token, envir = land))
  invisible(NULL)
}

#' Seconds the deferred queue should wait for visitors that are arriving (page served, no session yet),
#' landing (rc_init_session_start()) or waiting for an async heatmap (in flight < 60 s); 0 when none
#' @param now rc_init_now()
#' @return numeric(1)
#' @keywords internal
rc_init_visitor_wait <- function(now = rc_init_now(), deadline = TRUE) {
  num <- function(name, default) {
    v <- suppressWarnings(as.numeric(getOption(name, default)))
    if (length(v) != 1L || is.na(v) || v < 0) 0 else v
  }
  page_wait <- num("RiboCrypt.deferred_page_wait", 10)
  # Global deadline (review5 fix 1): visitor waits stop RiboCrypt.init_visitor_wait_total_s (120) seconds after the
  # deferred queue first asked, so a visitor stream (or one that never leaves) cannot postpone the whole init for long.
  # The clock is reset when the queue runs empty. deadline = FALSE: no deadline (a11's idle compile loop).
  if (isTRUE(deadline)) {
    if (is.null(.rc_init_queue$visitor_start)) .rc_init_queue$visitor_start <- now
    total <- suppressWarnings(as.numeric(getOption("RiboCrypt.init_visitor_wait_total_s", 120)))
    if (length(total) == 1L && !is.na(total) && now - .rc_init_queue$visitor_start >= total) return(0)
  }
  landing_max <- num("RiboCrypt.deferred_landing_max", 15)
  grace <- num("RiboCrypt.deferred_landing_grace", 3)
  wait <- 0
  pages <- .rc_init_queue$pages
  if (length(pages)) {
    pages <- pages[now - pages < page_wait]
    .rc_init_queue$pages <- pages
    if (length(pages)) wait <- max(wait, min(pages) + page_wait - now)
  }
  # a heatmap computed by the async workers (rc_async_task.R): its result is assembled and sent by this process,
  # so a pre-render started while it is in flight delays the drawn heatmap (tasks older than 60 s are
  # ignored here; the queue's max_wait caps every postponement anyway)
  tasks <- .rc_async$tasks
  if (length(tasks)) {
    t0 <- vapply(tasks, function(x) as.numeric(x$t0 %||% NA), numeric(1))
    if (any(!is.na(t0) & as.numeric(Sys.time()) - t0 < max(60, page_wait))) wait <- max(wait, 0.25)
  }
  land <- .rc_init_queue$landing
  if (!is.null(land)) for (token in ls(land, all.names = TRUE)) {
    s <- get(token, envir = land, inherits = FALSE)
    left <- if (is.na(s[["landed"]])) s[["start"]] + landing_max - now else s[["landed"]] + grace - now
    if (left > 0) wait <- max(wait, left)
    else if (!is.na(s[["landed"]]) || now - s[["start"]] >= landing_max) rm(list = token, envir = land)
  }
  wait
}

#' Seconds the deferred queue should still wait for a quiet moment (0 = run the next item now)
#' @param now Sys.time()
#' @return numeric(1)
#' @keywords internal
rc_init_queue_wait <- function(now = Sys.time()) {
  quiet <- suppressWarnings(as.numeric(getOption("RiboCrypt.deferred_quiet", 2)))
  max_wait <- suppressWarnings(as.numeric(getOption("RiboCrypt.deferred_max_wait", 30)))
  if (length(quiet) != 1L || is.na(quiet) || quiet <= 0) return(0)
  # visitors arriving or landing (rc_init_note_page(), rc_init_session_start()), then the quiet rule
  visitors <- rc_init_visitor_wait()
  last <- .rc_init_queue$activity
  since <- if (is.null(last)) Inf else as.numeric(difftime(now, last, units = "secs"))
  if (since >= quiet && visitors <= 0) { .rc_init_queue$waiting_since <- NULL; return(0) }
  if (is.null(.rc_init_queue$waiting_since)) .rc_init_queue$waiting_since <- now
  if (!is.na(max_wait) && as.numeric(difftime(now, .rc_init_queue$waiting_since, units = "secs")) >= max_wait) {
    .rc_init_queue$waiting_since <- NULL
    .rc_init_queue$capped <- TRUE  # a forced turn (rc_init_run_queue(): the item's remaining steps run unpostponed)
    return(0)
  }
  max(quiet - since, visitors)
}

rc_init_run_queue <- function() {
  items <- .rc_init_queue$items
  if (!length(items)) { .rc_init_queue$scheduled <- FALSE; .rc_init_queue$visitor_start <- NULL; return(invisible(NULL)) }
  # A step of an item (rc_init_step(steps =)) shares its item's postponement state: once the item was postponed for
  # RiboCrypt.deferred_max_wait in total (or a turn of it was forced by the cap), its remaining steps run without
  # visitor / quiet waits (one turn each, so a request is still served between two steps). review5 fix 1.
  st <- attr(items[[1L]], "rc_item_state")
  if (!is.null(st) && isTRUE(st$forced)) {
    wait <- 0
  } else {
    .rc_init_queue$capped <- FALSE
    wait <- rc_init_queue_wait()
    if (!is.null(st)) {
      max_wait <- suppressWarnings(as.numeric(getOption("RiboCrypt.deferred_max_wait", 30)))
      if (wait > 0 && is.null(st$first_wait)) st$first_wait <- rc_init_now()
      if (wait > 0 && length(max_wait) == 1L && !is.na(max_wait) && rc_init_now() - st$first_wait >= max_wait) wait <- 0
      if (wait <= 0 && (isTRUE(.rc_init_queue$capped) || !is.null(st$first_wait) &&
                        rc_init_now() - st$first_wait >= max_wait)) st$forced <- TRUE
    }
  }
  if (wait > 0) {  # a visitor is being served: look again shortly (the queue stays scheduled)
    later::later(rc_init_run_queue, delay = min(wait, 0.25))
    return(invisible(NULL))
  }
  .rc_init_queue$items <- items[-1L]
  on.exit({
    if (length(.rc_init_queue$items)) {
      later::later(rc_init_run_queue, delay = as.numeric(getOption("RiboCrypt.deferred_yield", 0.01)))
    } else { .rc_init_queue$scheduled <- FALSE; .rc_init_queue$visitor_start <- NULL }  # next init: a new deadline
  })
  items[[1L]]()
  invisible(NULL)
}

#' Log the items that are not run by the process: per-session idle prewarms and the page's Plotly preload
#' @param details named character, note per item (e.g. the delay), shown in brackets
#' @param items item keys (default: all "session" and "page" items)
#' @return invisible(NULL)
#' @keywords internal
rc_init_log_passive <- function(details = character(), items = NULL) {
  tab <- rc_prerender_items()
  tab <- tab[if (is.null(items)) which(tab$when %in% c("session", "page")) else match(items, tab$item)]
  for (i in seq_len(nrow(tab))) {
    on <- rc_prerender_on(tab$item[i])
    detail <- if (tab$item[i] %in% names(details)) details[[tab$item[i]]] else ""
    if (identical(tab$when[i], "page")) {
      rc_init_log_add(tab$label[i], if (on) "done" else "skipped", detail = detail, item = tab$item[i],
                      verb = paste0(tab$verb[i], if (on && nzchar(detail)) paste0(" (", detail, ")")))
    } else rc_init_log_add(tab$label[i], if (on) "session" else "skipped", detail = detail, verb = tab$verb[i], item = tab$item[i])
  }
  invisible(NULL)
}

#' The app object is built: print the total line now, or when the last deferred item is done
#' @return invisible(NULL)
#' @keywords internal
rc_init_log_finish <- function() {
  .rc_init$built <- TRUE
  rc_init_log_total()
}

#' Total line of the init log (printed once, when the app is built and no deferred item is pending)
#' @param force logical, return the line now whatever is pending, without printing it
#' @return the line (invisibly), or NULL while items are pending
#' @keywords internal
rc_init_log_total <- function(force = FALSE) {
  if (!force && (!isTRUE(.rc_init$built) || (.rc_init$pending %||% 0L) > 0L || !is.null(.rc_init$total))) return(invisible(NULL))
  tab <- rc_init_log_table()
  n <- function(s, items_only = TRUE) sum(tab$status %in% s & (!items_only | !is.na(tab$id)))
  line <- sprintf("RiboCrypt init: %d items pre-rendered%s, %d lazy, %d not available%s; total %.1f s",
                  n("done"), if (n("session")) sprintf(", %d prewarmed per session", n("session")) else "",
                  n("skipped"), n("unavailable"),
                  if (n("failed", FALSE)) sprintf(", %d failed", n("failed", FALSE)) else "",
                  sum(tab$seconds, na.rm = TRUE))
  if (force) return(invisible(line))
  .rc_init$total <- line
  if (!isTRUE(.rc_init$quiet)) message(line)
  invisible(line)
}

#' One line per session start (replaces "Server startup / Pre server modules / Server this / Server total")
#' @param t0 Sys.time() at the start of the session's server function
#' @return invisible(NULL); `options(RiboCrypt.session_log = FALSE)` turns the line off
#' @keywords internal
rc_session_log <- function(t0) {
  if (isFALSE(getOption("RiboCrypt.session_log", TRUE))) return(invisible(NULL))
  .rc_init$sessions <- (.rc_init$sessions %||% 0L) + 1L
  message(sprintf("Session %d: server built (%.1f s)", .rc_init$sessions, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  invisible(NULL)
}
