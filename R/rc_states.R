# Empty, loading, dropped-data and error states with one look (app v2 phase 3, workflow T1; SPECS 2.5).
# Cards use Lead A's tokens (--rc-ink, --rc-muted, --rc-accent, --rc-surface, --rc-border, --rc-radius).

#' CSS of the state helpers (included once per page by each helper)
#' @keywords internal
rc_states_css <- function() {
  htmltools::singleton(tags$head(tags$style(HTML(
    ".rc-empty { display:flex; gap:14px; align-items:flex-start; padding:18px 20px; margin:10px 0; max-width:720px;
       background:var(--rc-surface,#f6faf8); border:1px solid var(--rc-border,#e2ebe8); border-radius:var(--rc-radius,14px);
       color:var(--rc-ink,#253f47); }
     .rc-empty-icon { font-size:1.5rem; color:var(--rc-accent,#218477); line-height:1.2; }
     .rc-empty-text { margin:0 0 6px 0; font-size:1rem; }
     .rc-empty-actions { display:flex; gap:10px; flex-wrap:wrap; align-items:center; }
     .rc-empty-example { font-size:.92rem; color:var(--rc-muted,#74888a); }
     .rc-note { color:var(--rc-muted,#74888a); font-size:.9rem; margin:4px 0 8px 0; }
     .rc-note .fa, .rc-note svg { margin-right:6px; }
     .rc-when-busy { display:none; } html.shiny-busy .rc-when-busy { display:block; }
     .rc-when-drawing { display:none; } html.shiny-busy.rc-drawing .rc-when-drawing { display:block; }
     html.rc-async-drawing .rc-when-drawing { display:block; }
     .rc-error { background:#fdf3f2; border-color:#f0c9c5; }
     .rc-error .rc-empty-icon { color:#b3402f; }
     .rc-error details { font-size:.85rem; color:var(--rc-muted,#74888a); margin-top:6px; }
     .rc-error pre { white-space:pre-wrap; margin:4px 0 0 0; font-size:.8rem; }")),
    # .rc-when-drawing: a note shown while a draw is running, not on every busy moment (a zoom, hover or
    # relayout also makes the server busy for a moment: the note above the heatmap then showed and hid
    # on every zoom and moved the heatmap up and down, Håkon 2026-12-09). A click on a draw button
    # (id ending in -go or -rc_draw, or any button with the attribute data-rc-draw; also programmatic clicks) marks the page as drawing until the
    # server is idle again. With async draws (rc_async_task.R) the server is idle while a task runs: the
    # task status drives html.rc-async-drawing (and rc-drawing) instead.
    tags$script(HTML(rc_drawing_js()))))
}

#' JS of the drawing marker (html.rc-drawing between a draw click and the next idle server)
#' @keywords internal
rc_drawing_js <- function() {
  "(function(){ if (window.rcDrawingBound) return; window.rcDrawingBound = true;
    var root = document.documentElement, busySeen = false;
    document.addEventListener('click', function(e){
      var b = e.target && e.target.closest ? e.target.closest('[id$=\"-go\"],[id$=\"-rc_draw\"],[data-rc-draw]') : null;
      if (!b) return; busySeen = false; root.classList.add('rc-drawing');
    }, true);
    function bind(){ if (!window.jQuery) return setTimeout(bind, 100);
      jQuery(document).on('shiny:busy', function(){ if (root.classList.contains('rc-drawing')) busySeen = true; });
      jQuery(document).on('shiny:idle', function(){ if (busySeen && !root.classList.contains('rc-async-drawing')) { busySeen = false; root.classList.remove('rc-drawing'); } }); }
    bind(); })();"
}

#' Empty state: a card with an icon, one sentence, at most one primary button and one example
#'
#' @param text character, the sentence ("No library chosen. Search a Run above.")
#' @param icon Font Awesome icon name
#' @param button NULL or a tag (an actionButton; it gets the primary style when it has none)
#' @param example NULL, a tag, or list(label, href, text = "Example:") for a link that opens a working view
#' @param id optional element id
#' @return tag (class "rc-card rc-empty")
#' @keywords internal
rc_empty_state <- function(text, icon = "circle-info", button = NULL, example = NULL, id = NULL) {
  if (is.list(example) && !inherits(example, "shiny.tag") && !is.null(example$href)) {
    example <- tags$span(class = "rc-empty-example", example$text %||% "Example:", " ",
                         tags$a(href = example$href, example$label %||% example$href))
  }
  tagList(rc_states_css(),
    tags$div(id = id, class = "rc-card rc-empty", role = "status",
      tags$div(class = "rc-empty-icon", `aria-hidden` = "true", shiny::icon(icon)),
      tags$div(tags$p(class = "rc-empty-text", text),
               if (!is.null(button) || !is.null(example)) tags$div(class = "rc-empty-actions", button, example))))
}

#' Loading note: what is being computed and about how long (shown next to a spinner, page not dimmed)
#' @param text character, e.g. "Reading 5,224 libraries at SAMD11 (about 20 s the first time, 2 s afterwards)."
#' @keywords internal
rc_loading_note <- function(text) {
  tagList(rc_states_css(), tags$p(class = "rc-note rc-loading-note", role = "status", shiny::icon("hourglass-half"), text))
}

#' Text of the dropped-data line (pure)
#' @param shown,total integer, libraries (or rows) shown and available
#' @param reason character, why the others are not shown ("have fewer than 10 reads at this locus")
#' @param unit character, plural noun
#' @return character(1), "" when nothing was dropped
#' @keywords internal
rc_dropped_text <- function(shown, total, reason = NULL, unit = "libraries") {
  if (!length(shown) || !length(total) || is.na(shown) || is.na(total) || total <= shown) return("")
  f <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
  paste0(f(shown), " of ", f(total), " ", unit, " shown",
         if (!is.null(reason) && nzchar(reason)) paste0("; ", f(total - shown), " ", reason), ".")
}

#' Dropped-data line under a plot ("158 of 220 libraries shown; 62 have fewer than 10 reads at this locus.")
#' @inheritParams rc_dropped_text
#' @return tag or NULL when nothing was dropped
#' @keywords internal
rc_dropped_note <- function(shown, total, reason = NULL, unit = "libraries") {
  text <- rc_dropped_text(shown, total, reason, unit)
  if (!nzchar(text)) return(NULL)
  tagList(rc_states_css(), tags$p(class = "rc-note rc-dropped-note", text))
}

#' Error state: a red card in place of a plot, no raw R text in view (details behind a disclosure)
#' @param details NULL or character / condition: technical message for the disclosure
#' @param text character, the sentence shown
#' @keywords internal
rc_error_state <- function(details = NULL,
                           text = "This plot failed. Try 'Update plot'; if it repeats, copy the link and report it.") {
  if (inherits(details, "condition")) details <- conditionMessage(details)
  tagList(rc_states_css(),
    tags$div(class = "rc-card rc-empty rc-error", role = "alert",
      tags$div(class = "rc-empty-icon", `aria-hidden` = "true", shiny::icon("triangle-exclamation")),
      tags$div(tags$p(class = "rc-empty-text", text),
               if (length(details) && any(nzchar(details)))
                 tags$details(tags$summary("Details"), tags$pre(paste(details, collapse = "\n"))))))
}

#' Example library of the QC page: what QC > Library shows before the user picks a Run
#'
#' The first choice is a library of the active selection; without a selection, the library whose
#' frame-0 share is the median of the graded libraries (a typical library, not the best or worst).
#' Off: `options(RiboCrypt.qc_example_library = FALSE)` (the page then opens with no library).
#' @param table QC table of the collection (Run, optional grade, frame0_top)
#' @param subset rc_subset or NULL
#' @return character(1) Run, or NULL (switched off / empty table)
#' @keywords internal
rc_qc_example_run <- function(table, subset = NULL) {
  if (!isTRUE(getOption("RiboCrypt.qc_example_library", TRUE)) || is.null(table) || !nrow(table)) return(NULL)
  runs <- as.character(table$Run)
  if (!is.null(subset)) {
    hit <- intersect(rc_subset_runs(subset), runs)
    if (length(hit)) return(hit[1])
  }
  f <- if ("frame0_top" %in% names(table)) suppressWarnings(as.numeric(table$frame0_top)) else rep(NA_real_, length(runs))
  ok <- which(is.finite(f))
  if (!length(ok)) return(runs[1])
  runs[ok[which.min(abs(f[ok] - stats::median(f[ok])))]]
}

#' Line under the QC library select while the example library is shown
#' @keywords internal
rc_qc_example_note <- function() {
  tagList(rc_states_css(), tags$p(class = "rc-note rc-qc-example", shiny::icon("circle-info"),
    "Example library. Search a Run or study, or click a library anywhere in the app."))
}

#' Notice for a link the app cannot open (pure)
#'
#' @param query named list (shiny::getQueryString())
#' @param home logical, the app has a Home page
#' @return NULL (the link is fine or has no `level`) or list(text, tab = tab to open or NULL)
#' @keywords internal
rc_bad_link_notice <- function(query, home = TRUE) {
  level <- query[["level"]]
  if (!is.character(level) || length(level) != 1L || !nzchar(level)) return(NULL)
  where <- if (isTRUE(home)) " Showing Home." else ""
  tab <- if (isTRUE(home)) "home" else NULL
  if (!level %in% rc_view_levels())
    return(list(text = paste0("This link is not valid here (level '", substr(level, 1L, 30L), "').", where), tab = tab))
  r <- suppressWarnings(rc_view_request_from_query(as.list(query)))
  # a cut-off link is the usual case: the level still opens, without the selection
  sel <- query[["subset"]]
  if (is.null(r) && is.character(sel) && length(sel) == 1L && nzchar(sel) &&
      inherits(try(rc_link_subset_read(sel), silent = TRUE), "try-error"))
    return(list(text = paste("The library selection of this link is damaged (the link may have been cut off), so it could not be",
                             "restored: the page shows all libraries, not the link's selection."), tab = NULL, stay = TRUE))
  if (is.null(r)) return(list(text = paste0("This link is incomplete or damaged (level '", level, "').", where), tab = tab))
  NULL
}

#' Show the bad-link notice once at session start and open the nearest valid page
#' @param input,session root session
#' @param home logical, the app has a Home page
#' @keywords internal
rc_bad_link_server <- function(input, session, home = TRUE) {
  notice <- rc_bad_link_notice(shiny::isolate(shiny::getQueryString(session)), home)
  if (is.null(notice)) return(invisible(NULL))
  shiny::observeEvent(input$navbarID, {
    shiny::showNotification(notice$text, type = "warning", duration = if (isTRUE(notice$stay)) NULL else 8, session = session)
    if (!is.null(notice$tab)) rc_switch_tab(session, notice$tab)
  }, once = TRUE)
  invisible(notice)
}

#' A reactive that follows another one flush later
#'
#' The first value passes at once; on a later change it is first NULL (outputs that need it clear in that flush) and takes the new value
#' after the flush, so a slow read that depends on it starts only after the cleared state reached the browser.
#' Used to clear a page's cards on a species change instead of showing the old species' numbers while the
#' new ones load (QA 2026-12-12 #15).
#' @param session shiny session (module session is fine)
#' @param value reactive
#' @return reactiveVal (read it as a reactive)
#' @keywords internal
rc_after_flush <- function(session, value) {
  out <- shiny::reactiveVal(NULL)
  shiny::observeEvent(value(), {
    v <- value()
    if (is.null(shiny::isolate(out()))) return(out(v))  # first value: nothing old to clear
    out(NULL)
    session$onFlushed(function() {
      if (isTRUE(tryCatch(session$isClosed(), error = function(e) TRUE))) return()
      try(shiny::withReactiveDomain(session, shiny::isolate(if (identical(value(), v)) out(v))), silent = TRUE)
    }, once = TRUE)
  }, ignoreNULL = TRUE, priority = 100)
  out
}
