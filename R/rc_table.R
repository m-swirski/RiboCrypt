# One table style and one set of fast defaults for every table in the app (app v2 tables, 2026-12-02).
# DataTables (DT) stays the engine: the app's row-click, filter-sync and proxy code (rc_open_in.R,
# observatory selector, translon callbacks, replaceData / updateSearch) is built on it and it is already
# installed everywhere RiboCrypt runs. What changes: server-side paging by default, numbers rounded in R
# (smaller JSON, no client formatters), deferred rendering, a lean control row, and one CSS skin
# (rc_table_css()) that uses the app theme tokens (--rc-ink, --rc-muted, --rc-accent, --rc-border).

#' Round a numeric vector for display: 2 decimals for |x| >= 1, `digits` significant digits below
#' @param x numeric
#' @param digits integer(1), significant digits for |x| < 1
#' @return numeric, same length
#' @keywords internal
rc_table_round <- function(x, digits = 3L) {
  if (!is.double(x)) return(x)
  big <- !is.na(x) & abs(x) >= 1
  x[big] <- round(x[big], 2)
  x[!big] <- signif(x[!big], digits)
  x
}

#' Approximate width in px of text in the table font
#'
#' Per-character advance widths of a sans-serif font (em), so a column plan can be made in R from the full table
#' (the browser only ever holds the current page).
#' @param x character
#' @param size font size in px
#' @return numeric, same length (NA counts as empty)
#' @keywords internal
rc_table_text_px <- function(x, size = 13) {
  x <- iconv(enc2utf8(as.character(x)), "UTF-8", "UTF-8", sub = "?")   # an invalid byte must not stop the table
  x[is.na(x)] <- ""
  n <- nchar(x, "chars")
  count <- function(set) n - nchar(gsub(set, "", x, perl = TRUE), "chars")
  narrow <- count("[ijlI|.,:;'!()\\[\\] /-]"); wide <- count("[A-HJ-Z_%&@#+=<>]"); extra <- count("[mwMW]")
  size * (0.57 * n - 0.25 * narrow + 0.11 * wide + 0.25 * extra)
}

#' Column plan of a table: one width per column, for header, filter row and body
#'
#' DataTables sizes the columns from the rows of the current page, so sorting, paging or filtering moved every
#' column (nightly QA 2026-12-31). A plan is made once from the full table: the width of a column holds its header
#' (with the sort arrows), its filter box and 95\% of its values, at most `max_px`; longer values end in an
#' ellipsis and show in full on hover. The pinned columns get their left offset from the same widths, so
#' header, filter box and cells of a pinned column always stand on top of each other.
#' @param data data.frame shown in the table
#' @param pinned integer(1), number of leading columns that stay in view while scrolling sideways
#' @param max_px,min_px widths in px; `min_num_px`: minimum of a number column (its filter shows "min ... max")
#' @return list(widths = named integer (px), pinned, left = integer offsets of the pinned columns)
#' @keywords internal
rc_table_column_plan <- function(data, pinned = 0L, max_px = 240L, min_px = 84L, min_num_px = 132L) {
  pinned <- min(as.integer(pinned), length(data))
  widths <- vapply(seq_along(data), function(j) {
    v <- data[[j]]; nm <- names(data)[j]
    num <- is.numeric(v)
    v <- unique(as.character(v)[!is.na(v)])
    body <- if (length(v)) stats::quantile(rc_table_text_px(v), 0.95, names = FALSE, type = 1) +
      if (j <= pinned) 46 else 22 else 0   # a pinned id is also readable whole in its filter box (clear icon included)
    head <- rc_table_text_px(nm, 12) * 1.08 + 36
    as.integer(ceiling(max(head, min(max(body, if (num) min_num_px else min_px), max_px))))
  }, integer(1))
  names(widths) <- names(data)
  list(widths = widths, pinned = pinned, left = utils::head(c(0L, cumsum(unname(widths))), pinned))
}

#' CSS of a column plan for one table
#' @param plan rc_table_column_plan()
#' @param id character(1), output id of the table
#' @return character(1)
#' @keywords internal
rc_table_column_plan_css <- function(plan, id) {
  cell <- function(k, part) sprintf('[id="%s"] .dataTables_scroll table.dataTable > %s > tr > :nth-child(%s):not(.dataTables_empty)', id, part, k)
  w <- unname(plan$widths)
  widths <- sprintf("%s, %s { box-sizing: border-box; width: %dpx !important; min-width: %dpx; max-width: %dpx; }",
                    cell(seq_along(w), "thead"), cell(seq_along(w), "tbody"), w, w, w)
  k <- seq_len(plan$pinned)
  pins <- if (length(k)) c(
    sprintf("%s { position: sticky; left: %dpx; z-index: 3; }", cell(k, "thead"), plan$left),
    sprintf("%s { position: sticky; left: %dpx; z-index: 2; }", cell(k, "tbody"), plan$left),
    # a filter box reached with the keyboard stops beside the pinned columns, not under them
    sprintf('[id="%s"] .dataTables_scrollHead, [id="%s"] .dataTables_scrollBody { scroll-padding-left: %dpx; }', id, id, sum(w[k])))
  # on a phone three pinned columns are wider than the table: only the first one stays pinned there
  phone <- if (length(k) > 1L) sprintf("@media (max-width: 767px) { %s, %s { position: static; } [id=\"%s\"] .dataTables_scrollHead, [id=\"%s\"] .dataTables_scrollBody { scroll-padding-left: %dpx; } }",
    cell("n+2", "thead"), cell("n+2", "tbody"), id, id, w[1])
  paste(c(widths, pins, phone), collapse = "\n")
}

#' App table: DT::datatable with the RiboCrypt defaults and skin
#'
#' Small tables (<= page_length rows) drop the search box and pager. Numeric columns are right-aligned
#' in tabular figures; doubles are rounded in R by rc_table_round() (digits = NULL keeps them). Extra
#' DataTables options in `options` override the defaults; `columnDefs` are appended to the helper's.
#' @param data data.frame / data.table
#' @param filter "none" or "top" (per-column filters)
#' @param selection DT selection ("none", "single", "multiple" or a list)
#' @param page_length rows per page
#' @param export TRUE adds CSV / Excel buttons (subject to rc_access_export_buttons()), or a list of
#'  DataTables button definitions
#' @param digits significant digits for doubles below 1 (NULL: no rounding)
#' @param escape passed to DT::datatable (FALSE for HTML link columns)
#' @param options extra DataTables options (override the defaults)
#' @param extensions extra DT extensions
#' @param callback DT::JS callback or NULL
#' @param column_plan NULL (columns sized by the browser from the current page) or rc_table_column_plan():
#'  fixed widths and pinned leading columns
#' @param id character(1), output id of the table (needed with `column_plan`)
#' @param ... passed to DT::datatable (e.g. colnames)
#' @return a DT htmlwidget
#' @keywords internal
rc_table <- function(data, filter = c("none", "top"), selection = "none", page_length = 15L,
                     export = FALSE, digits = 3L, escape = TRUE, options = list(),
                     extensions = character(), callback = NULL, column_plan = NULL, id = NULL, ...) {
  filter <- match.arg(filter)
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  if (!is.null(digits)) for (j in which(vapply(data, is.double, logical(1)))) data[[j]] <- rc_table_round(data[[j]], digits)
  numeric_targets <- unname(which(vapply(data, is.numeric, logical(1)))) - 1L
  small <- nrow(data) <= page_length && filter == "none"
  buttons <- if (isTRUE(export)) list(
    list(extend = "csv", text = "CSV", exportOptions = list(columns = ":visible")),
    list(extend = "excel", text = "Excel", exportOptions = list(columns = ":visible"))
  ) else if (is.list(export)) export else list()
  if (length(buttons)) buttons <- rc_access_export_buttons(buttons)
  if (length(buttons)) extensions <- union(extensions, "Buttons")
  top <- paste(c(if (length(buttons)) "B", if (!small) "f"), collapse = "")
  dom <- paste0(if (nzchar(top)) sprintf("<'rc-dt-top'%s>", top), "rt",
                if (!small) "<'rc-dt-bottom'ip>")
  defaults <- list(
    dom = dom, pageLength = as.integer(page_length), lengthChange = FALSE, scrollX = TRUE,
    autoWidth = FALSE, deferRender = TRUE, processing = FALSE, searchDelay = 350,
    pagingType = "simple_numbers", paging = !small, info = !small,
    language = list(search = "", searchPlaceholder = "Search", info = "_START_–_END_ of _TOTAL_",
                    infoEmpty = "No rows", infoFiltered = "(of _MAX_)", zeroRecords = "No matching rows",
                    paginate = list(previous = "‹", `next` = "›")),
    columnDefs = if (length(numeric_targets)) list(list(targets = numeric_targets, className = "dt-right rc-num")) else list()
  )
  if (length(buttons)) defaults$buttons <- buttons
  if (!is.null(column_plan)) {
    stopifnot(is.character(id), length(id) == 1L)
    # in place before the first draw, so the table is never shown with other widths
    defaults$preDrawCallback <- DT::JS(sprintf("function(settings) { rcTableScroll.columnPlan(%s, %s); }",
      jsonlite::toJSON(id, auto_unbox = TRUE), jsonlite::toJSON(rc_table_column_plan_css(column_plan, id), auto_unbox = TRUE)))
    if (column_plan$pinned > 0L) defaults$columnDefs <- c(defaults$columnDefs,
      list(list(targets = seq_len(column_plan$pinned) - 1L, className = "rc-pinned")))
  }
  user_defs <- options$columnDefs
  options$columnDefs <- NULL
  opts <- utils::modifyList(defaults, options)
  opts$columnDefs <- c(defaults$columnDefs, user_defs)
  args <- list(data, rownames = FALSE, filter = filter, selection = selection, escape = escape,
               class = "rc-table compact hover stripe nowrap", width = "100%",
               extensions = extensions, options = opts, ...)
  if (!is.null(callback)) args$callback <- callback
  do.call(DT::datatable, args)
}

#' Server-side filter of rc_render_table(): fast global search, DT's own filter for the rest
#'
#' DT's default global search runs a case-insensitive grep over every column for every keystroke
#' (3.3 s on a 60,000 x 30 table). Here the searchable columns of a row are joined once into one
#' lower-case string with HTML tags removed (cached by table content), and each search term is one
#' fixed grepl over that vector (~20 ms). Same semantics as DT's smart search: every whitespace-
#' separated term must occur in some column. Regex searches, column filters, ordering and paging
#' go through DT's filter on the matching rows; row indices are mapped back to the full table.
#' @param data data.frame held by DT for this output
#' @param params DataTables request parameters
#' @return list as DT's dataTablesFilter
#' @keywords internal
rc_table_filter <- function(data, params) {
  dt_filter <- utils::getFromNamespace("dataTablesFilter", "DT")
  s <- params$search
  value <- if (is.null(s$value)) "" else httpuv::decodeURIComponent(s$value)
  if (!nzchar(trimws(value)) || !identical(s$regex, "false") || length(params$columns) != ncol(data)) {
    return(dt_filter(data, params))
  }
  searchable <- vapply(params$columns, function(col) identical(col$searchable, "true"), logical(1))
  names_req <- vapply(params$columns, function(col) as.character(col$name %||% ""), character(1))
  cols <- if (all(nzchar(names_req)) && all(names_req %in% names(data))) match(names_req[searchable], names(data)) else which(searchable)
  hay <- rc_table_haystack(data, cols)
  terms <- if (identical(s$smart, "false")) value else strsplit(trimws(value), "\\s+")[[1]]
  case_insensitive <- !identical(s$caseInsensitive, "false")
  keep <- rep(TRUE, nrow(data))
  for (term in terms) {
    if (case_insensitive) term <- tolower(term)
    keep <- keep & grepl(term, if (case_insensitive) hay$lower else hay$raw, fixed = TRUE)
  }
  idx <- which(keep)
  params$search$value <- ""
  r <- dt_filter(data[idx, , drop = FALSE], params)
  r$recordsTotal <- nrow(data)
  r$DT_rows_all <- idx[r$DT_rows_all]
  r$DT_rows_current <- idx[unlist(r$DT_rows_current)]
  r
}

rc_table_cache <- new.env(parent = emptyenv())

#' Row search strings of a table (cached by table content and columns, last 6 tables)
#' @keywords internal
rc_table_haystack <- function(data, cols) {
  # content key (xxhash of the table, ~50 ms for 60,000 x 30): sessions showing the same table share the
  # strings, and a re-rendered table never gets another table's strings (an address key could be reused)
  key <- paste(rlang::hash(data), paste(cols, collapse = ","))
  hit <- rc_table_cache[[key]]
  if (!is.null(hit)) return(hit)
  parts <- lapply(cols, function(j) {
    x <- data[[j]]
    x <- if (is.factor(x)) as.character(x) else as.character(x)
    x[is.na(x)] <- ""
    if (any(grepl("<", x, fixed = TRUE))) x <- gsub("<[^>]*>", "", x, perl = TRUE)
    x
  })
  raw <- if (length(parts)) do.call(paste, c(parts, sep = "\t")) else character(nrow(data))
  hit <- list(raw = raw, lower = tolower(raw))
  keys <- setdiff(ls(rc_table_cache), ".order")
  order <- c(setdiff(rc_table_cache$.order, key), key)
  if (length(order) > 6L) { rm(list = intersect(order[1], keys), envir = rc_table_cache); order <- order[-1] }
  rc_table_cache$.order <- order
  assign(key, hit, envir = rc_table_cache)
  hit
}

#' renderDT with server-side processing and the fast search filter by default
#' @param expr expression returning a datatable (rc_table())
#' @param server TRUE: rows are paged / searched in R (only the visible page is sent)
#' @param funcFilter server-side filter (default rc_table_filter())
#' @param ... passed to DT::renderDT
#' @param env,quoted as in shiny render functions
#' @keywords internal
rc_render_table <- function(expr, server = TRUE, funcFilter = rc_table_filter, ..., env = parent.frame(), quoted = FALSE) {
  if (!quoted) expr <- substitute(expr)
  DT::renderDT(expr, server = server, env = env, quoted = TRUE, funcFilter = funcFilter, ...)
}

#' Table output that scrolls horizontally inside its own box (no page overflow on phones)
#'
#' The class goes on the output element itself, not on a wrapper div: shinycssloaders::withSpinner()
#' finds its spinner and 400px placeholder as siblings of the output, so a wrapper left them
#' visible above every spinner-wrapped table.
#' @param id output id
#' @param ... passed to DT::DTOutput
#' @keywords internal
rc_table_output <- function(id, ...) {
  out <- DT::DTOutput(id, width = "100%", ...) # a tagList holding the output tag
  out[[1]] <- shiny::tagAppendAttributes(out[[1]], class = "rc-table-wrap")
  out
}

#' Script that keeps the horizontal scroll of all DataTables (included once in the page head)
#'
#' Opening a number or factor column filter no longer moves the table to its left end; see
#' inst/js/rc_table_scroll.js. Works together with the overflow rules of rc_table_css().
#' @keywords internal
rc_table_scroll_script <- function() {
  shiny::tags$script(shiny::HTML(fetchJS("rc_table_scroll.js")))
}

#' Shared CSS of all DataTables in the app (included once in the page head)
#' @keywords internal
rc_table_css <- function() {
  shiny::tags$style(shiny::HTML("
  /* app v2 tables: one skin for every DataTable (rc_table.R) */
  .rc-table-wrap { max-width: 100%; min-width: 0; }
  .dataTables_wrapper { font-size: 13px; color: var(--rc-ink, #253f47); max-width: 100%; }
  .dataTables_wrapper .dataTables_scroll { border: 1px solid var(--rc-border, #e2ebe8); border-radius: 10px; overflow: hidden; }
  .dataTables_wrapper .dataTables_scrollBody { border-bottom: 0 !important; -webkit-overflow-scrolling: touch; }
  /* DT sets overflow: visible on these while a column filter is open, which resets their scroll offset
     (inst/js/rc_table_scroll.js floats the filter popup instead) */
  .dataTables_wrapper .dataTables_scroll, .dataTables_wrapper .dataTables_scrollHead, .dataTables_wrapper .dataTables_scrollFoot { overflow: hidden !important; }
  .dataTables_wrapper .dataTables_scrollBody { overflow: auto !important; }
  .dataTables_wrapper table.dataTable { margin: 0 !important; border-collapse: collapse !important; width: 100%;
    --bs-table-striped-bg: rgba(33,132,119,.035); --bs-table-hover-bg: rgba(33,132,119,.08);
    --bs-table-active-bg: rgba(33,132,119,.14); --bs-table-border-color: var(--rc-border, #e2ebe8); }
  .dataTables_wrapper table.dataTable thead th, .dataTables_wrapper table.dataTable thead td {
    background: var(--rc-surface, #f6faf8); color: #4e6668; font-weight: 600; font-size: 12px;
    padding: 7px 10px !important; border-bottom: 1px solid var(--rc-border, #e2ebe8) !important; border-top: 0 !important;
    white-space: nowrap; vertical-align: bottom; text-transform: none; letter-spacing: 0; }
  .dataTables_wrapper table.dataTable thead tr:nth-child(2) td { padding: 4px 6px !important; background: #fff; vertical-align: top; }
  .dataTables_wrapper table.dataTable thead tr:nth-child(2) input, .dataTables_wrapper table.dataTable thead tr:nth-child(2) .form-control {
    height: 26px; min-height: 26px; font-size: 12px; padding: 2px 8px; border-radius: 6px; border: 1px solid var(--rc-border, #e2ebe8); box-shadow: none; }
  /* clear icon of a filter box: inside the box at its right end. Without a position it wrapped below the box, where the open
     slider popup covered it and took the click; the filter row also grew by its height */
  .dataTables_wrapper table.dataTable thead tr:nth-child(2) .has-feedback {
    position: relative; z-index: 0 !important; margin-bottom: 0 !important; } /* DT writes z-index 25 on it: it would lie over the pinned boxes */
  .dataTables_wrapper table.dataTable thead tr:nth-child(2) .has-feedback .form-control { padding-right: 22px; }
  .dataTables_wrapper table.dataTable thead tr:nth-child(2) .has-feedback .form-control::-webkit-search-cancel-button { display: none; }
  .dataTables_wrapper table.dataTable thead tr:nth-child(2) .form-control-feedback {
    position: absolute; top: 0; right: 2px; width: 20px; height: 26px; line-height: 26px; text-align: center; cursor: pointer; z-index: 2; }
  .dataTables_wrapper table.dataTable tbody td { padding: 5px 10px !important; border-top: 1px solid #edf2f0 !important; border-bottom: 0 !important;
    vertical-align: middle; max-width: 30em; overflow: hidden; text-overflow: ellipsis; line-height: 1.35; }
  .dataTables_wrapper table.dataTable tbody tr:first-child td { border-top: 0 !important; }
  /* sortable headers keep room for the sort arrows */
  .dataTables_wrapper table.dataTable thead tr:first-child th.sorting, .dataTables_wrapper table.dataTable thead tr:first-child th.sorting_asc,
  .dataTables_wrapper table.dataTable thead tr:first-child th.sorting_desc { padding-right: 24px !important; }
  /* scrollX: the hidden sizing copy of the header inside the body must stay zero height; DataTables copies an open
     filter popup with it, and that copy must not lie over the real filter boxes */
  .dataTables_wrapper .dataTables_scrollBody .dataTables_sizing, .dataTables_wrapper .dataTables_scrollBody .dataTables_sizing * { visibility: hidden !important; }
  .dataTables_wrapper .dataTables_scrollBody > table > thead > tr > th, .dataTables_wrapper .dataTables_scrollBody > table > thead > tr > td {
    padding-top: 0 !important; padding-bottom: 0 !important; border-top: 0 !important; border-bottom: 0 !important; height: 0 !important;
    line-height: 0 !important; background: transparent !important; }
  .dataTables_wrapper .dataTables_scrollBody > table > thead input, .dataTables_wrapper .dataTables_scrollBody > table > thead .form-control {
    height: 0 !important; min-height: 0 !important; padding: 0 !important; border: 0 !important; }
  .dataTables_wrapper table.dataTable.stripe tbody tr:nth-child(even) > *,
  .dataTables_wrapper table.dataTable.table-striped > tbody > tr:nth-of-type(odd) > * { box-shadow: none; }
  .dataTables_wrapper table.dataTable tbody tr:nth-child(even) > * { background-color: rgba(33,132,119,.03); }
  .dataTables_wrapper table.dataTable tbody tr:hover > * { background-color: rgba(33,132,119,.08) !important; box-shadow: none !important; }
  .dataTables_wrapper table.dataTable tbody tr.selected > *, .dataTables_wrapper table.dataTable tbody tr.selected:hover > * {
    background-color: rgba(33,132,119,.17) !important; box-shadow: inset 3px 0 0 0 var(--rc-accent, #218477) !important; color: inherit !important; }
  .dataTables_wrapper table.dataTable tbody tr.selected > * + * { box-shadow: none !important; }
  .dataTables_wrapper table.dataTable tbody tr.selected a { color: #14574e !important; }
  /* pinned columns (rc_table_column_plan()): the row tint is painted over an opaque ground, else scrolled cells show through */
  .dataTables_wrapper table.dataTable tbody tr:nth-child(even) { --rc-row-tint: rgba(33,132,119,.03); }
  .dataTables_wrapper table.dataTable tbody tr:hover { --rc-row-tint: rgba(33,132,119,.08); }
  .dataTables_wrapper table.dataTable tbody tr.selected, .dataTables_wrapper table.dataTable tbody tr.selected:hover { --rc-row-tint: rgba(33,132,119,.17); }
  .dataTables_wrapper table.dataTable tbody tr > .rc-pinned, .dataTables_wrapper table.dataTable tbody tr:hover > .rc-pinned,
  .dataTables_wrapper table.dataTable tbody tr.selected > .rc-pinned, .dataTables_wrapper table.dataTable tbody tr.selected:hover > .rc-pinned {
    background-color: #fff !important; background-image: linear-gradient(var(--rc-row-tint, transparent), var(--rc-row-tint, transparent)) !important; }
  .dataTables_wrapper td.rc-num, .dataTables_wrapper td.dt-right { font-variant-numeric: tabular-nums; font-feature-settings: 'tnum'; }
  .dataTables_wrapper table.dataTable thead th.rc-num { text-align: right; }
  .dataTables_wrapper table.dataTable a { color: var(--rc-accent, #218477); text-decoration: none; font-weight: 500; }
  .dataTables_wrapper table.dataTable a:hover { text-decoration: underline; }
  .dataTables_wrapper table.dataTable thead .sorting:before, .dataTables_wrapper table.dataTable thead .sorting:after,
  .dataTables_wrapper table.dataTable thead .dt-orderable-asc span.dt-column-order, .dataTables_wrapper table.dataTable thead .dt-ordering-asc span.dt-column-order { opacity: .35; }
  .rc-dt-top { display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 8px; margin-bottom: 8px; }
  .rc-dt-top .dataTables_filter { margin-left: auto; }
  .rc-dt-top .dataTables_filter label { margin: 0; width: 100%; }
  .dataTables_wrapper .dataTables_filter input { margin: 0 !important; height: 32px; min-width: 220px; padding: 4px 12px 4px 30px;
    border: 1px solid var(--rc-border, #e2ebe8); border-radius: 999px; font-size: 13px; background: #fff
    url(\"data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' width='14' height='14' fill='none' stroke='%2374888a' stroke-width='2' viewBox='0 0 24 24'%3E%3Ccircle cx='11' cy='11' r='7'/%3E%3Cpath d='m20 20-3.5-3.5'/%3E%3C/svg%3E\")
    no-repeat 11px center; box-shadow: none; }
  .dataTables_wrapper .dataTables_filter input:focus { outline: none; border-color: var(--rc-accent, #218477); box-shadow: 0 0 0 3px rgba(33,132,119,.12); }
  .dataTables_wrapper .dt-buttons { display: flex; gap: 6px; flex-wrap: wrap; }
  .dataTables_wrapper .dt-buttons .btn, .dataTables_wrapper .dt-buttons .dt-button { font-size: 12px; padding: 3px 12px; border-radius: 999px !important;
    background: #fff !important; color: var(--rc-ink, #253f47) !important; border: 1px solid var(--rc-border, #e2ebe8) !important; box-shadow: none !important; margin: 0 !important; }
  .dataTables_wrapper .dt-buttons .btn:hover, .dataTables_wrapper .dt-buttons .dt-button:hover { border-color: var(--rc-accent, #218477) !important; color: var(--rc-accent, #218477) !important; }
  .rc-dt-bottom { display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 6px 12px; margin-top: 8px; }
  .dataTables_wrapper .dataTables_info { padding: 0 !important; font-size: 12px; color: var(--rc-muted, #74888a); font-variant-numeric: tabular-nums; }
  .dataTables_wrapper .dataTables_paginate { padding: 0 !important; }
  .dataTables_wrapper .pagination { margin: 0; gap: 2px; flex-wrap: wrap; }
  .dataTables_wrapper .pagination .page-link { border: 0; border-radius: 6px !important; padding: 2px 9px; font-size: 12px; line-height: 20px;
    color: var(--rc-ink, #253f47); background: transparent; box-shadow: none; font-variant-numeric: tabular-nums; }
  .dataTables_wrapper .pagination .page-item.active .page-link { background: var(--rc-accent, #218477); color: #fff; }
  .dataTables_wrapper .pagination .page-item.disabled .page-link { color: #b6c3c1; }
  .dataTables_wrapper .pagination .page-link:hover { background: rgba(33,132,119,.1); }
  .dataTables_wrapper .dataTables_processing { border-radius: 10px; box-shadow: 0 6px 24px rgba(30,71,67,.12); }
  @media (max-width: 768px) {
    .rc-dt-top .dataTables_filter { flex: 1 1 100%; }
    .dataTables_wrapper .dataTables_filter, .dataTables_wrapper .dataTables_filter label { display: block; width: 100%; }
    .dataTables_wrapper .dataTables_filter input { min-width: 0; width: 100% !important; }
    .dataTables_wrapper table.dataTable tbody td { max-width: 16em; }
    .rc-dt-bottom { justify-content: center; }
  }
  "))
}
