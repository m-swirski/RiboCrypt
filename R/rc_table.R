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
#' @param ... passed to DT::datatable (e.g. colnames)
#' @return a DT htmlwidget
#' @keywords internal
rc_table <- function(data, filter = c("none", "top"), selection = "none", page_length = 15L,
                     export = FALSE, digits = 3L, escape = TRUE, options = list(),
                     extensions = character(), callback = NULL, ...) {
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

#' renderDT with server-side processing by default
#' @param expr expression returning a datatable (rc_table())
#' @param server TRUE: rows are paged / searched in R (only the visible page is sent)
#' @param ... passed to DT::renderDT
#' @param env,quoted as in shiny render functions
#' @keywords internal
rc_render_table <- function(expr, server = TRUE, ..., env = parent.frame(), quoted = FALSE) {
  if (!quoted) expr <- substitute(expr)
  DT::renderDT(expr, server = server, env = env, quoted = TRUE, ...)
}

#' Table output that scrolls horizontally inside its own box (no page overflow on phones)
#' @param id output id
#' @param ... passed to DT::DTOutput
#' @keywords internal
rc_table_output <- function(id, ...) {
  shiny::div(class = "rc-table-wrap", DT::DTOutput(id, width = "100%", ...))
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
  .dataTables_wrapper table.dataTable tbody td { padding: 5px 10px !important; border-top: 1px solid #edf2f0 !important; border-bottom: 0 !important;
    vertical-align: middle; max-width: 30em; overflow: hidden; text-overflow: ellipsis; line-height: 1.35; }
  .dataTables_wrapper table.dataTable tbody tr:first-child td { border-top: 0 !important; }
  .dataTables_wrapper table.dataTable.stripe tbody tr:nth-child(even) > *,
  .dataTables_wrapper table.dataTable.table-striped > tbody > tr:nth-of-type(odd) > * { box-shadow: none; }
  .dataTables_wrapper table.dataTable tbody tr:nth-child(even) > * { background-color: rgba(33,132,119,.03); }
  .dataTables_wrapper table.dataTable tbody tr:hover > * { background-color: rgba(33,132,119,.08) !important; box-shadow: none !important; }
  .dataTables_wrapper table.dataTable tbody tr.selected > *, .dataTables_wrapper table.dataTable tbody tr.selected:hover > * {
    background-color: rgba(33,132,119,.17) !important; box-shadow: inset 3px 0 0 0 var(--rc-accent, #218477) !important; color: inherit !important; }
  .dataTables_wrapper table.dataTable tbody tr.selected > * + * { box-shadow: none !important; }
  .dataTables_wrapper table.dataTable tbody tr.selected a { color: #14574e !important; }
  .dataTables_wrapper td.rc-num, .dataTables_wrapper td.dt-right { font-variant-numeric: tabular-nums;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, 'Liberation Mono', monospace; font-size: 12px; }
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
    .dataTables_wrapper .dataTables_filter input { min-width: 0; width: 100%; }
    .dataTables_wrapper table.dataTable tbody td { max-width: 16em; }
    .rc-dt-bottom { justify-content: center; }
  }
  "))
}
