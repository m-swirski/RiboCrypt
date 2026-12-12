#' Initialize a group of server modules on its first visible tab.
#'
#' The callback runs in the session domain and is isolated from later input
#' changes. Modules retain their observers and state when the user leaves a tab.
#' `prewarm` (s) builds them in the background before the first visit: after the first page flush, or,
#' with `prewarm_on` (tab values), only after the session first opens one of those tabs.
#' @noRd
on_first_tab <- function(input, tabs, initialize, prewarm = NULL,
                         session = shiny::getDefaultReactiveDomain(), prewarm_on = NULL) {
  force(tabs)
  force(initialize)
  done <- FALSE
  run <- function() {
    if (done) return(invisible())
    done <<- TRUE
    initialize()
  }
  observer <- shiny::observeEvent(input$navbarID, {
    if (!input$navbarID %in% tabs) return()
    run()
    observer$destroy()
  }, ignoreInit = FALSE, priority = -1)
  # Optional idle prewarm: build the module servers `prewarm` seconds after the first page flush, so the first visit
  # to the tab does not pay for creating them (~0.2-0.3 s for Observatory). Hidden outputs stay suspended until shown.
  # A session that starts on a page with its own first computation (rc_prewarm_busy_tabs(): MegaBrowser table,
  # QC, ...) is not interrupted 1 s after the flush: the prewarm is tried again `prewarm_retry` s later (once more
  # at most; after that the modules are built on the first visit as without prewarm).
  if (!is.null(prewarm) && !is.null(session)) {
    attempt <- function(left) {
      if (done || session$isClosed()) return()
      tab <- shiny::isolate(input$navbarID)
      if (length(tab) == 1L && tab %in% rc_prewarm_busy_tabs() && !any(tabs %in% tab)) {
        if (left > 0L) later::later(function() attempt(left - 1L), delay = getOption("ribocrypt.prewarm_retry", 8))
        return()
      }
      shiny::withReactiveDomain(session, shiny::isolate(run()))
      observer$destroy()
    }
    if (is.null(prewarm_on)) {
      # Not before the landing tab has rendered (rc_first_render_gate(): a deep link straight to Tracks draws its
      # plot first), and not earlier than `prewarm` s after the first flush (as before the gate)
      gate <- session$userData$rc_first_render_gate
      if (is.null(gate)) session$onFlushed(function() later::later(function() attempt(1L), delay = prewarm), once = TRUE)
      else rc_after_first_render(gate, function() attempt(1L), delay = prewarm, session = session)
    } else {
      # prewarm only in sessions that open one of `prewarm_on` (e.g. the Tutorial, whose showcase cards open
      # the MegaBrowser), `prewarm` s after that visit
      # (this runs inside another module's prewarm, outside a flush: look at the current tab at once)
      if (isTRUE(shiny::isolate(input$navbarID) %in% prewarm_on)) {
        later::later(function() attempt(1L), delay = prewarm)
      } else {
        trigger <- shiny::observeEvent(input$navbarID, {
          if (!isTRUE(input$navbarID %in% prewarm_on)) return()
          trigger$destroy()
          later::later(function() attempt(1L), delay = prewarm)
        }, ignoreInit = TRUE, priority = -2)
      }
    }
  }
  invisible(observer)
}

#' Per-session "first render done" gate
#'
#' The client (inst/js/first_render_gate.js) reports `input$rc_first_render` once the tab the visitor landed on has
#' rendered (Shiny idle, no visible output recalculating, visible Plotly outputs drawn, for 0.5 s; at most 15 s after
#' the session started). Idle work for hidden pages waits for it (rc_after_first_render(), used by on_first_tab()
#' prewarms), so a deep link (e.g. straight to Single locus > Tracks, with or without a gene) gets the server for its
#' own outputs first. Without the client script the gate stays closed and the prewarms do not run (pages are then
#' built on their first visit, as with prewarm off).
#' @param input,session shiny
#' @return the gate (environment), also stored in `session$userData$rc_first_render_gate`
#' @keywords internal
rc_first_render_gate <- function(input, session = shiny::getDefaultReactiveDomain()) {
  gate <- new.env(parent = emptyenv())
  gate$open <- FALSE; gate$flushed <- NULL; gate$opened <- NULL; gate$waiters <- list(); gate$client <- NULL
  session$onFlushed(function() gate$flushed <- rc_init_now(), once = TRUE)
  shiny::observeEvent(input$rc_first_render, {
    gate$client <- input$rc_first_render
    rc_first_render_open(gate)
  }, once = TRUE)
  session$userData$rc_first_render_gate <- gate
  gate
}

#' Open a first-render gate and run what waits for it
#' @param gate rc_first_render_gate()
#' @return invisible(NULL)
#' @keywords internal
rc_first_render_open <- function(gate) {
  if (isTRUE(gate$open)) return(invisible(NULL))
  gate$open <- TRUE; gate$opened <- rc_init_now()
  waiters <- gate$waiters; gate$waiters <- list()
  for (f in waiters) f()
  invisible(NULL)
}

#' Run `fn` after the landing tab's first render and not earlier than `delay` s after the first flush
#'
#' Registered before the gate opens: runs at max(first flush + delay, gate open + `yield`). Registered after it
#' opened (e.g. a module built in idle time registers its own prewarm): `delay` s after the next flush, as
#' on_first_tab() did without the gate.
#' @param gate rc_first_render_gate()
#' @param fn function()
#' @param delay seconds
#' @param yield seconds between the gate opening and `fn` (lets the client's next messages through first)
#' @param session shiny session
#' @return invisible(NULL)
#' @keywords internal
rc_after_first_render <- function(gate, fn, delay = 0, yield = 0.1, session = shiny::getDefaultReactiveDomain()) {
  if (isTRUE(gate$open)) {
    session$onFlushed(function() later::later(fn, delay = delay), once = TRUE)
    return(invisible(NULL))
  }
  gate$waiters <- c(gate$waiters, list(function() {
    left <- if (is.null(gate$flushed)) delay else gate$flushed + delay - rc_init_now()
    later::later(fn, delay = max(left, yield))
  }))
  invisible(NULL)
}

#' Script of the first-render gate (inst/js/first_render_gate.js)
#' @return script tag
#' @keywords internal
rc_first_render_script <- function() {
  shiny::tags$script(shiny::HTML(paste(readLines(system.file("js", "first_render_gate.js", package = "RiboCrypt"), warn = FALSE),
                                       collapse = "\n")))
}

#' Render the cached page once, as a plain GET of "/" would (deferred start-up item "page")
#'
#' Only for an app whose page is cached (cache_static_app_ui()): the response is kept and served to the first
#' visitor, who otherwise waits for the page rendering (~1.3-2 s on the human app).
#' @param app shiny app object from RiboCrypt_app()
#' @return invisible(TRUE)
#' @keywords internal
rc_page_prerender <- function(app) {
  if (is.null(app) || !isTRUE(attr(app, "rc_page_cached"))) rc_init_unavailable("page cache off (access control or option)")
  req <- list2env(list(REQUEST_METHOD = "GET", PATH_INFO = "/", QUERY_STRING = "", SCRIPT_NAME = "",
                       SERVER_NAME = "127.0.0.1", SERVER_PORT = "80", HTTP_HOST = "127.0.0.1",
                       HTTP_ACCEPT = "text/html", HTTP_USER_AGENT = "RiboCrypt page pre-render",
                       HEADERS = list(), rook.input = NULL, rook.url_scheme = "http"))
  res <- app$httpHandler(req)
  if (is.null(res) || !isTRUE(res$status == 200L)) rc_init_unavailable("the page handler did not answer 200")
  invisible(TRUE)
}

#' Delay (s) after the first Tutorial visit before the MegaBrowser module is prepared in the background (its
#' showcase cards open the MegaBrowser: module start + first input round trips, ~0.5-0.7 s of the click to
#' heatmap time), or NULL to disable: `options(ribocrypt.megabrowser_prewarm = FALSE)`.
#' @noRd
rc_megabrowser_prewarm_delay <- function() rc_prewarm_delay("prewarm_megabrowser", "ribocrypt.megabrowser_prewarm", 0.25)

#' Delay (s) after the first page flush before collection pages are prepared in the background, or NULL to disable.
#' @noRd
rc_observatory_prewarm_delay <- function() rc_prewarm_delay("prewarm_observatory", "ribocrypt.observatory_prewarm", 1)

#' Load the normal Plotly dependencies before an automatic startup plot arrives.
#' @noRd
plotly_startup_dependencies <- function(plot_on_start) {
  if (!isTRUE(as.logical(plot_on_start))) return(NULL)
  plotly::plot_ly()$dependencies
}

# Prime Plotly for Observatory. "defer" (default) downloads the library with the page and runs it
# after the HTML is parsed (before DOMContentLoaded, so before Shiny starts): the first paint does
# not wait for the 3.5 MB script (~0.7 s earlier), the first plot finds it loaded as with "eager".
# "eager" blocks the page on it; "prefetch" only downloads it; "none" loads it with the first plot.
rc_observatory_plotly_preload <- function(enabled, plot_on_start) {
  if (!isTRUE(enabled) || isTRUE(as.logical(plot_on_start))) return(NULL)
  mode <- rc_plotly_preload_mode()
  if (identical(mode, "none")) return(NULL)
  if (identical(mode, "session")) return(rc_plotly_preload_link("preload"))
  if (identical(mode, "session_cached")) return(rc_plotly_cached_preload_link())
  if (identical(mode, "eager")) return(plotly::plot_ly()$dependencies)
  if (identical(mode, "defer")) return(rc_plotly_deferred_dependencies())
  if (identical(mode, "cached")) return(rc_plotly_cached_dependencies())
  if (!identical(mode, "prefetch")) stop("Invalid ribocrypt.observatory_plotly_preload option")
  rc_plotly_preload_link("prefetch")
}

#' Cache the rendered shell of this app's request-independent, static UI.
#'
#' Keep Shiny's complete response, including dependency/singleton registration.
#' Query requests (including bookmarks/showcase) and non-UI requests bypass it.
#' This must not be used for a request-dependent UI function.
#' @noRd
# App URL parameters (?go=FALSE, ?dff=..&gene=.., obs_state) are read in the browser and leave the static page HTML
# unchanged; Shiny's own bookmark-restore and showcase parameters change the page and always render it.
rc_ui_query_cacheable <- function(query) {
  if (!nzchar(query)) return(TRUE)
  if (!identical(shiny::getShinyOption("bookmarkStore", default = "disable"), "disable")) return(FALSE)
  keys <- sub("=.*$", "", strsplit(sub("^\\?", "", query), "&", fixed = TRUE)[[1]])
  !any(keys %in% c("_state_id_", "_inputs_", "_values_", "showcase"))
}

cache_static_app_ui <- function(app) {
  handler <- app$httpHandler
  cached <- NULL
  attr(app, "rc_page_cached") <- TRUE
  app$httpHandler <- function(req) {
    # The UI is a static tag list, so its HTML does not depend on the query string (?go=FALSE, ?dff=..&gene=.. are
    # read in the browser); only Shiny bookmarking makes the page URL-dependent.
    plain <- identical(req$REQUEST_METHOD, "GET") && identical(req$PATH_INFO, "/") &&
      rc_ui_query_cacheable(req$QUERY_STRING %||% "")
    if (!plain) return(handler(req))
    if (!is.null(cached)) return(cached)
    response <- handler(req)
    if (!is.null(response) && isTRUE(response$status == 200L)) cached <<- response
    response
  }
  app
}

#' Is the rendered app page cached across requests?
#'
#' `options(RiboCrypt.static_ui_cache = FALSE)` renders the page for every request again (the
#' behaviour with Home before app v2 phase 3; ~1.4 s per page load).
#' @return logical(1)
#' @noRd
rc_static_ui_cache_enabled <- function() !isFALSE(getOption("RiboCrypt.static_ui_cache", TRUE))

#' Plotly's dependencies with the main library script marked `defer`
#' @return list of htmlDependency (as plotly::plot_ly()$dependencies)
#' @noRd
rc_plotly_deferred_dependencies <- function() {
  deps <- plotly::plot_ly()$dependencies
  lapply(deps, function(dep) {
    if (identical(dep$name, "plotly-main") && is.character(dep$script))
      dep$script <- lapply(dep$script, function(src) list(src = src, defer = NA))
    dep
  })
}

#' Plotly's main library as a static file under a content-versioned URL (option value "cached")
#'
#' The URL holds Plotly's version and the start of the file's MD5 (`rc-plotly-<version>-<md5>/`), so it changes
#' whenever the file changes and can be cached by browsers for a year (`Cache-Control: immutable`, served by
#' rc_static_asset_route()): a returning visitor runs Plotly from the browser cache without any request.
#' @return list(prefix, dir, file, script, version, headers) or NULL when Plotly's script cannot be located
#' @noRd
rc_plotly_cached_asset <- local({
  memo <- NULL
  function() {
    dep <- rc_plotly_main_dependency()
    if (is.null(dep)) return(NULL)
    dir <- system.file(dep$src$file, package = dep$package)
    file <- file.path(dir, dep$script)
    key <- paste(file, file.mtime(file), file.size(file))
    if (!is.null(memo) && identical(memo$key, key)) return(memo)
    hash <- substr(unname(tools::md5sum(file)), 1L, 10L)
    memo <<- list(key = key, prefix = paste0("rc-plotly-", dep$version, "-", hash), dir = dir, file = file,
                  script = dep$script, version = dep$version,
                  headers = list(`Cache-Control` = "public, max-age=31536000, immutable"))
    memo
  }
})

#' Plotly's dependencies with the main library from its content-versioned static URL, marked `defer`
#'
#' As rc_plotly_deferred_dependencies(), but the script is fetched from rc_plotly_cached_asset()'s URL, which
#' rc_static_asset_route() serves with a one-year immutable Cache-Control. The page registers "plotly-main" at
#' Plotly's version, so the first plot does not load the library again.
#' @return list of htmlDependency
#' @noRd
rc_plotly_cached_dependencies <- function() {
  asset <- rc_plotly_cached_asset()
  if (is.null(asset)) return(rc_plotly_deferred_dependencies())
  # the URL resolves in every app that renders this page (also the access gateway's child UI);
  # rc_static_asset_route() replaces it with the same directory plus the Cache-Control header
  shiny::addResourcePath(asset$prefix, asset$dir)
  lapply(plotly::plot_ly()$dependencies, function(dep) {
    if (!identical(dep$name, "plotly-main")) return(dep)
    rc_plotly_cached_main_dependency(asset, defer = TRUE)
  })
}

#' "plotly-main" dependency pointing at the content-versioned static URL
#' @param asset rc_plotly_cached_asset()
#' @param defer logical, mark the script `defer` (page) or not (session insert)
#' @noRd
rc_plotly_cached_main_dependency <- function(asset = rc_plotly_cached_asset(), defer = FALSE) {
  script <- if (defer) list(src = asset$script, defer = NA) else asset$script
  htmltools::htmlDependency("plotly-main", asset$version, src = c(href = asset$prefix), script = script)
}

#' `<link rel="preload">` for Plotly at its content-versioned static URL ("session_cached" preload mode)
#' @noRd
rc_plotly_cached_preload_link <- function() {
  asset <- rc_plotly_cached_asset()
  if (is.null(asset)) return(rc_plotly_preload_link("preload"))
  shiny::addResourcePath(asset$prefix, asset$dir)
  shiny::tags$link(rel = "preload", as = "script", href = paste0(asset$prefix, "/", asset$script))
}

#' Serve content-versioned static assets with a long Cache-Control (Plotly in "cached" preload mode)
#'
#' On its first request the app registers the asset directory as an httpuv static path with the
#' Cache-Control header, so later requests are answered by httpuv's own thread (with Last-Modified / 304)
#' and never wait for the R process. Until then (or when no httpuv server is reachable, as in tests) the
#' file is answered from R with the same headers.
#' @param app a shiny app object
#' @return the app with a wrapped httpHandler
#' @noRd
rc_static_asset_route <- function(app) {
  if (!rc_plotly_preload_mode() %in% c("cached", "session_cached")) return(app)
  asset <- rc_plotly_cached_asset()
  if (is.null(asset)) return(app)
  handler <- app$httpHandler
  registered <- FALSE
  route <- paste0("/", asset$prefix, "/", asset$script)
  body <- NULL
  app$httpHandler <- function(req) {
    if (!registered) {
      server <- tryCatch(shiny::getShinyOption("server", default = NULL), error = function(e) NULL)
      if (!is.null(server) && is.function(server$setStaticPath)) {
        ok <- tryCatch({
          server$setStaticPath(.list = stats::setNames(list(httpuv::staticPath(asset$dir, headers = asset$headers)),
                                                       asset$prefix))
          TRUE
        }, error = function(e) FALSE)
        registered <<- ok
      }
    }
    if (!identical(req$REQUEST_METHOD, "GET") || !identical(req$PATH_INFO, route)) return(handler(req))
    if (is.null(body)) body <<- readBin(asset$file, "raw", file.size(asset$file))
    list(status = 200L, headers = c(list(`Content-Type` = "application/javascript; charset=utf-8"), asset$headers),
         body = body)
  }
  app
}

#' Tabs whose first display computes for seconds: background prewarming of other pages waits while one is open
#' @return character, navbar tab values
#' @noRd
rc_prewarm_busy_tabs <- function() c("MegaBrowser", "metalocus", "global", "ortholog", "qc", "Predicted Translons")

#' Script that opens the tab of the URL hash while the page loads (inst/js/early_tab.js)
#' @return script tag
#' @noRd
rc_early_tab_script <- function() {
  shiny::tags$script(shiny::HTML(paste(readLines(system.file("js", "early_tab.js", package = "RiboCrypt"), warn = FALSE),
                                       collapse = "\n")))
}

#' Single-choice selectize boxes: typing replaces the current value (inst/js/selectize_type_replace.js)
#'
#' One document-level script for every single selectize input of the app (gene, species, transcript, ...):
#' the first typed character clears the shown value so it starts a new search; leaving without a choice
#' restores it. Opt out with class "rc-no-type-replace" on a parent.
#' @return a script tag
#' @keywords internal
rc_selectize_type_replace_script <- function() {
  shiny::tags$script(shiny::HTML(paste(readLines(system.file("js", "selectize_type_replace.js", package = "RiboCrypt"),
                                                 warn = FALSE), collapse = "\n")))
}

#' Server-side selectize updates show their value at once (inst/js/selectize_server_value.js)
#'
#' updateSelectizeInput(server = TRUE) clears the box until an HTTP request for the choices returns; that
#' request waits for every observer of the R process. The script selects the new value right away as a
#' provisional option (relabelled when the choices arrive). Same final value and choices.
#' @return a script tag
#' @keywords internal
rc_selectize_server_value_script <- function() {
  shiny::tags$script(shiny::HTML(paste(readLines(system.file("js", "selectize_server_value.js", package = "RiboCrypt"),
                                                 warn = FALSE), collapse = "\n")))
}

#' How Plotly is primed (option `ribocrypt.observatory_plotly_preload`)
#'
#' "session_cached" (default since t1203-7, 2026-12-03): the page only downloads the library (`<link rel="preload">`);
#' each session loads it through Shiny's own message queue right after it connects (rc_plotly_session_load()), from
#' a static file under a content-versioned URL (rc_plotly_cached_asset(): `rc-plotly-<version>-<md5>/`) served with
#' `Cache-Control: public, max-age=31536000, immutable`. Shiny handles messages in order, so the first plot waits for
#' the library; neither the first paint nor DOMContentLoaded / the Shiny connection wait for the 3.5 MB script
#' (~0.9 s earlier than "defer" on desktop, ~3 s on a phone), and a returning browser runs it from its cache without
#' even a revalidation request.
#' "session": as "session_cached" from Plotly's plain dependency URL (`plotly-main-<version>/`, Last-Modified only).
#' "cached": the content-versioned cached URL as a `defer` script in the page (runs before DOMContentLoaded).
#' "defer": plain URL, script in the page, run before DOMContentLoaded. "eager": blocking script. "prefetch":
#' low-priority download only. "none": loaded with the first plot.
#' @return character(1)
#' @noRd
rc_plotly_preload_mode <- function() {
  # pre-render level "none": no preload unless the option is set (rc_prerender_items())
  mode <- getOption("ribocrypt.observatory_plotly_preload", if (rc_prerender_on("plotly")) "session_cached" else "none")
  if (!is.character(mode) || length(mode) != 1L || !mode %in% c("cached", "session_cached", "session", "defer", "eager", "prefetch", "none"))
    stop("Invalid ribocrypt.observatory_plotly_preload option")
  mode
}

#' Plotly's main library dependency (NULL when it cannot be located)
#' @noRd
rc_plotly_main_dependency <- function() {
  match <- Filter(function(x) identical(x$name, "plotly-main"), plotly::plot_ly()$dependencies)
  if (length(match) != 1L) return(NULL)
  dep <- match[[1L]]
  if (length(dep$script) != 1L || is.null(dep$package)) return(NULL)
  dir <- system.file(dep$src$file, package = dep$package)
  if (!nzchar(dir) || !file.exists(file.path(dir, dep$script))) return(NULL)
  dep
}

#' `<link rel=...>` that downloads Plotly without running it (same URL Shiny uses for the dependency)
#' @param rel "preload" or "prefetch"
#' @noRd
rc_plotly_preload_link <- function(rel = "preload") {
  dep <- rc_plotly_main_dependency()
  if (is.null(dep)) return(NULL)
  prefix <- paste0(dep$name, "-", as.character(dep$version))
  shiny::addResourcePath(prefix, system.file(dep$src$file, package = dep$package))
  shiny::tags$link(rel = rel, as = "script", href = paste0(prefix, "/", dep$script))
}

#' Load Plotly in a session that just connected ("session" preload mode)
#'
#' Sent before the first flush as an insertUI message that carries only the dependency: Shiny loads and
#' registers the script and handles later messages (the first plot) after it.
#' @param session shiny session
#' @param enabled logical, are there pages that plot (collections available)
#' @return TRUE when the message was sent
#' @noRd
rc_plotly_session_load <- function(session = shiny::getDefaultReactiveDomain(), enabled = TRUE) {
  mode <- rc_plotly_preload_mode()
  if (!isTRUE(enabled) || is.null(session) || !mode %in% c("session", "session_cached")) return(invisible(FALSE))
  dep <- if (identical(mode, "session_cached") && !is.null(rc_plotly_cached_asset())) rc_plotly_cached_main_dependency() else
    rc_plotly_main_dependency()
  if (is.null(dep)) return(invisible(FALSE))
  shiny::insertUI("head", "beforeEnd", ui = htmltools::tagList(dep), immediate = TRUE, session = session)
  invisible(TRUE)
}

#' One app-wide "no WebGL" notice instead of plotly's overlay on every graph (inst/js/no_webgl_notice.js)
#'
#' plotly.js covers each graph whose WebGL context fails with a grey "WebGL is not supported by your browser"
#' overlay (div.no-webgl): a Tracks view showed several, more after each redraw (QA 2026-12-12 #20). The script
#' hides those overlays (axes and SVG parts stay visible) and shows one dismissible capability notice.
#' @return a script tag
#' @keywords internal
rc_no_webgl_notice_script <- function() {
  shiny::tags$script(shiny::HTML(paste(readLines(system.file("js", "no_webgl_notice.js", package = "RiboCrypt"), warn = FALSE),
                                       collapse = "\n")))
}
