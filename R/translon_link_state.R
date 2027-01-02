# Translons Table link state (link audit 2026-12-16, 1c): the table's own search box, column filters and sort, and the
# sidebar filters, travel with Copy link, so the link reopens the rows that were shown (ATF4: 7 of 42,736), not the
# full table. Keys (rc_view_request settings): tsearch (search box text), tcols (packed JSON column name -> filter),
# torder ("column:asc|desc", comma separated), tside (packed JSON of the sidebar filters that differ from the
# defaults), tsimple ("TRUE": Simplified columns). Columns are named, not numbered, so a link survives a column added
# to the table; a named column the table no longer has is reported.

#' Link settings of the Translons table state (DataTables search, column filters, order)
#' @param search character(1), input$<table>_search
#' @param search_columns character, input$<table>_search_columns (one per column, "" = no filter)
#' @param order NULL or list of list(column index (0-based), "asc" / "desc") (input$<table>_order)
#' @param columns character, the table's column names in display order
#' @return named list (tsearch, tcols, torder), empty for the default table
#' @keywords internal
translon_table_share_settings <- function(search, search_columns, order, columns) {
  out <- list()
  s <- trimws(as.character(unlist(search %||% "")))[1]
  if (!is.na(s) && nzchar(s)) out$tsearch <- s
  sc <- as.character(unlist(search_columns %||% character()))
  if (length(sc) && length(sc) <= length(columns)) {
    keep <- !is.na(sc) & nzchar(trimws(sc))
    if (any(keep)) out$tcols <- rc_url_pack(as.character(jsonlite::toJSON(
      list(v = rc_link_schema_version(), s = as.list(stats::setNames(sc[keep], columns[which(keep)]))), auto_unbox = TRUE)))
  }
  o <- translon_order_pairs(order)
  o <- o[o$i >= 0L & o$i < length(columns), , drop = FALSE]
  if (nrow(o)) out$torder <- paste(paste(columns[o$i + 1L], o$dir, sep = ":"), collapse = ",")
  out
}

#' Order of a DataTable as a data.frame (i = 0-based column, dir = "asc" / "desc")
#' @keywords internal
translon_order_pairs <- function(order) {
  empty <- data.frame(i = integer(), dir = character())
  if (is.null(order) || !length(order)) return(empty)
  if (is.matrix(order)) order <- lapply(seq_len(nrow(order)), function(k) as.list(order[k, ]))
  if (is.atomic(order)) order <- list(as.list(order))
  rows <- lapply(order, function(p) {
    p <- unlist(p)
    if (length(p) < 2L) return(NULL)
    i <- suppressWarnings(as.integer(p[[1]])); d <- tolower(as.character(p[[2]]))
    if (is.na(i) || !d %in% c("asc", "desc")) return(NULL)
    data.frame(i = i, dir = d)
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) empty else do.call(rbind, rows)
}

#' DataTables state a link asks for
#' @param r rc_view_request
#' @param columns character, the table's column names in display order
#' @return NULL when the link carries no table state, else list(global, columns (one per column), order (list of
#'  list(0-based index, dir)), missing = column names of the link the table does not have)
#' @keywords internal
translon_table_link_state <- function(r, columns) {
  g <- rc_view_request_setting(r, "tsearch")
  tc <- rc_view_request_setting(r, "tcols")
  to <- rc_view_request_setting(r, "torder")
  if (is.null(g) && is.null(tc) && is.null(to)) return(NULL)
  missing <- character()
  cols <- rep("", length(columns))
  if (!is.null(tc)) {
    f <- tryCatch(jsonlite::parse_json(rc_url_unpack(tc), simplifyVector = FALSE)$s, error = function(e) NULL)
    for (n in names(f)) {
      i <- match(n, columns)
      if (is.na(i)) missing <- c(missing, n) else cols[i] <- as.character(f[[n]])
    }
  }
  order <- list()
  if (!is.null(to)) for (p in strsplit(to, ",", fixed = TRUE)[[1]]) {
    parts <- regmatches(p, regexpr(":(asc|desc)$", p), invert = TRUE)[[1]]
    dir <- sub("^:", "", regmatches(p, regexpr(":(asc|desc)$", p)))
    if (!length(dir)) next
    i <- match(parts[1], columns)
    if (is.na(i)) missing <- c(missing, parts[1]) else order[[length(order) + 1L]] <- list(i - 1L, dir)
  }
  list(global = g %||% "", columns = cols, order = order, missing = unique(missing))
}

#' Default values of the Translons sidebar filters (translon_filter_spec())
#' @keywords internal
translon_sidebar_defaults <- function(spec) {
  list(class = spec$classes, start_class = spec$start_classes,
       length = if (!is.null(spec$length)) c(floor(spec$length[1] / 3), ceiling(spec$length[2] / 3)),
       score_column = if (length(spec$scores)) names(spec$scores)[1], score_min = NULL, biotype = NULL, method = NULL,
       localisation = NULL, ti = NULL, structures = FALSE, search = "")
}

#' Link settings of the Translons sidebar filters and the Simplified columns switch
#' @param inp named list of the sidebar inputs (class, start_class, length, score_column, score_min, biotype, method,
#'  localisation, ti, structures, search) and simplified
#' @param spec translon_filter_spec()
#' @return named list (tside packed, tsimple), empty when every filter is at its default
#' @keywords internal
translon_sidebar_share_settings <- function(inp, spec) {
  d <- translon_sidebar_defaults(spec)
  norm <- function(v) {
    if (is.null(v) || !length(v) || (length(v) == 1L && is.na(v))) return(NULL)
    if (is.character(v) && length(v) == 1L && !nzchar(trimws(v))) return(NULL)
    if (isFALSE(v)) return(NULL)
    v
  }
  diff <- list()
  for (k in names(d)) {
    v <- norm(inp[[k]]); dv <- norm(d[[k]])
    if (is.null(v) && is.null(dv)) next
    # a filter input that is not there yet (sidebar not drawn) is not a difference
    if (is.null(inp[[k]]) && k %in% c("class", "start_class", "length", "score_column")) next
    same <- !is.null(v) && !is.null(dv) && length(v) == length(dv) &&
      (if (is.numeric(dv)) isTRUE(all.equal(as.numeric(v), as.numeric(dv))) else setequal(as.character(v), as.character(dv)))
    if (!same) diff[[k]] <- if (is.null(v)) list() else v
  }
  out <- list()
  if (length(diff)) out$tside <- rc_url_pack(as.character(jsonlite::toJSON(list(v = rc_link_schema_version(), s = diff),
                                                                            auto_unbox = FALSE, digits = NA)))
  if (isTRUE(inp$simplified)) out$tsimple <- "TRUE"
  out
}

#' Sidebar filter values a link asks for: the defaults with the link's differences (the link wins as a whole)
#' @param r rc_view_request
#' @param spec translon_filter_spec()
#' @return NULL when the link carries no sidebar state, else named list of input values (incl. simplified)
#' @keywords internal
translon_sidebar_link_state <- function(r, spec) {
  side <- rc_view_request_setting(r, "tside")
  simple <- rc_view_request_setting(r, "tsimple")
  if (is.null(side) && is.null(simple)) return(NULL)
  d <- translon_sidebar_defaults(spec)
  over <- if (!is.null(side)) tryCatch(jsonlite::parse_json(rc_url_unpack(side), simplifyVector = TRUE)$s, error = function(e) NULL)
  for (k in intersect(names(over), names(d))) {
    v <- over[[k]]
    d[k] <- list(if (is.list(v) && !length(v)) NULL else v)
  }
  d$simplified <- identical(simple, "TRUE")
  d
}

#' Warning of a Translons link whose table state did not all apply
#' @param what character, labels of the parts that did not apply
#' @keywords internal
translon_link_mismatch_message <- function(what) {
  paste0("This link's ", paste(what, collapse = ", "), " did not apply: the table shows other rows than the link's.")
}
