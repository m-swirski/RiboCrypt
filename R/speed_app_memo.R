# App-level memoisation of session-independent start-up work (app v2 phase 3, speed budget).
# Every Shiny session used to recompute these in its server function; one R process serves all
# sessions, so the time is paid by every page load and blocks the other users meanwhile.

.rc_app_memo <- new.env(parent = emptyenv())

#' Small app-level memo (process-wide, least recently used entries dropped)
#'
#' @param key character(1), cache key (include everything the value depends on)
#' @param value expression evaluated when the key is not stored
#' @param store character(1), name of the store (one LRU list per store)
#' @param max_n integer, most entries kept per store
#' @return the stored or computed value
#' @keywords internal
rc_app_memo <- function(key, value, store = "default", max_n = 16L) {
  entries <- .rc_app_memo[[store]]
  if (is.null(entries)) entries <- list()
  if (!is.null(entries[[key]])) {
    hit <- entries[[key]]
    entries[[key]] <- NULL; entries[[key]] <- hit        # most recently used last
    .rc_app_memo[[store]] <- entries
    return(hit$value)
  }
  out <- force(value)
  entries[[key]] <- list(value = out)
  if (length(entries) > max_n) entries <- utils::tail(entries, max_n)
  .rc_app_memo[[store]] <- entries
  out
}

#' Empty the app-level memo (tests; after data changed under a running app)
#' @param store character or NULL (all stores)
#' @keywords internal
rc_app_memo_clear <- function(store = NULL) {
  if (is.null(store)) store <- ls(.rc_app_memo)
  rm(list = intersect(store, ls(.rc_app_memo)), envir = .rc_app_memo)
  invisible(NULL)
}

#' Home page species catalog and totals, computed once per catalog / metadata
#'
#' The key holds the experiment names and organisms, the collections and the metadata columns the
#' counts use, so sessions with a filtered catalog (access control) get their own entry.
#' @inheritParams rc_home_catalog
#' @return list(catalog = rc_home_catalog(), totals = rc_home_counts(total = TRUE))
#' @keywords internal
rc_home_data_cached <- function(all_exp, metadata, collections = all_exp$name) {
  cols <- intersect(c("ScientificName", "Run", "BioProject", "study_accession"), names(metadata))
  key <- rlang::hash(list(all_exp$name, all_exp$organism, collections,
                          if (!is.null(metadata)) lapply(cols, function(col) metadata[[col]]),
                          getOption("RiboCrypt.species_info", TRUE), getOption("RiboCrypt.species_info_dir")))
  rc_app_memo(key, {
    catalog <- rc_home_catalog(all_exp, metadata, collections)
    list(catalog = catalog, totals = rc_home_counts(metadata, total = TRUE, species = catalog$name))
  }, store = "home", max_n = 8L)
}

#' Key part that separates memo entries of access-controlled sessions
#'
#' Without access control all sessions see the same data ("public"). With it, the entry is tied to
#' the session's access context, so nothing computed for one permission set is served to another.
#' @return character(1)
#' @keywords internal
rc_access_memo_scope <- function() {
  context <- rc_access_context()
  if (is.null(context)) "public" else rlang::hash(context$catalog)
}

#' Home catalog embedded in the page, so the atlas is drawn before the session starts
#'
#' The same list rc_home_server() sends as message "rc-home-atlas" (catalog, totals; the phone flag is
#' set in the browser). Only for apps without access control (their catalog is per user).
#' @param home_enabled logical, is the Home page shown
#' @inheritParams rc_home_catalog
#' @return script tag (type application/json, id rc-home-preload) or NULL
#' @keywords internal
rc_home_preload_ui <- function(home_enabled, all_exp, metadata, collections = all_exp$name) {
  if (!isTRUE(home_enabled) || !is.null(rc_access_context())) return(NULL)
  # pre-render level "none" / options(RiboCrypt.home_preload = FALSE): the session sends the catalog (rc_home_server())
  rc_init_step(item = "home", expr = {
    data <- rc_home_data_cached(all_exp, metadata, collections)
    json <- jsonlite::toJSON(rc_home_message(data), dataframe = "columns", null = "null", na = "null",
                             auto_unbox = TRUE, digits = NA)
    shiny::tags$script(type = "application/json", id = "rc-home-preload",
                       shiny::HTML(gsub("</", "<\\/", json, fixed = TRUE)))
  }, critical = TRUE)
}

#' Home message (catalog and totals) from rc_home_data_cached()
#' @param data list(catalog, totals)
#' @param phone logical or NULL (NULL: left to the client)
#' @return list(catalog, phone, totals)
#' @keywords internal
rc_home_message <- function(data, phone = NULL) {
  catalog <- data$catalog; totals <- data$totals
  msg <- list(catalog = catalog, phone = phone,
              totals = list(libraries = sum(catalog$libraries), studies = if (nrow(totals)) totals$studies[1] else 0L,
                            species = sum(catalog$libraries > 0)))
  if (is.null(phone)) msg$phone <- NULL
  msg
}
