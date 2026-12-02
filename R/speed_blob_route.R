# Binary matrices over HTTP instead of base64 inside the websocket message (app v2 phase 3, speed budget).
#
# A megabrowser heatmap of all human libraries is a 998 x 1,938 float32 matrix: 7.7 MB of bytes,
# 10.3 MB as base64 inside the widget JSON, which the browser has to receive in one websocket frame,
# parse as a string literal and decode. The same bytes fetched as an HTTP response are gzip-encoded
# once (zlib; coverage matrices are ~70 % zeros: ~1.7 MB) and arrive as an ArrayBuffer. The widget JSON
# then only carries a reference (meta.rc_blob); megabrowser_layout.js fetches it and restyles the trace.
#
# The store is app-level (all sessions, like the bindCache holding the widget JSON that references
# it). Keys are content hashes salted per R process, so a URL cannot be guessed from a matrix of
# another dataset. If a blob was evicted while a cached widget still references it, the client asks
# the session for the rows over the websocket (existing zoom path, message "rc-mega-rows").

.rc_blob <- new.env(parent = emptyenv())

#' App-level store of binary payloads (`options(RiboCrypt.blob_cache_mb = 256)`)
#' @return cachem cache
#' @keywords internal
rc_blob_store <- function() {
  if (is.null(.rc_blob$store)) {
    mb <- suppressWarnings(as.numeric(getOption("RiboCrypt.blob_cache_mb", 256)))
    if (length(mb) != 1L || is.na(mb) || mb <= 0) mb <- 256
    .rc_blob$store <- cachem::cache_mem(max_size = mb * 1024^2)
    .rc_blob$salt <- paste(sample(c(letters, 0:9), 24, replace = TRUE), collapse = "")
  }
  .rc_blob$store
}

#' Numeric matrix as little-endian float32 bytes, row-major (NA / NaN stay NaN)
#' @param m numeric matrix
#' @return raw
#' @keywords internal
rc_matrix_float32 <- function(m) writeBin(as.vector(t(m), mode = "double"), raw(), size = 4L, endian = "little")

#' Store a numeric matrix for the HTTP route and return its reference
#'
#' @param m numeric matrix
#' @param gzip logical, store compressed bytes: memCompress(type = "gzip") writes a zlib stream, which
#'   is HTTP's `Content-Encoding: deflate` (browsers decode it; it is not the gzip file format)
#' @return list(url = "rc-blob/<key>", rows, cols, dtype = "f4") for the client (megabrowser_layout.js)
#' @keywords internal
rc_matrix_ref <- function(m, gzip = TRUE) {
  stopifnot(is.matrix(m), is.numeric(m))
  store <- rc_blob_store()
  bytes <- rc_matrix_float32(m)
  key <- rlang::hash(list(.rc_blob$salt, dim(m), bytes))
  if (!store$exists(key))
    store$set(key, list(bytes = if (gzip) memCompress(bytes, "gzip") else bytes, gzip = gzip))
  list(url = paste0("rc-blob/", key), rows = nrow(m), cols = ncol(m), dtype = "f4")
}

#' HTTP response for a blob request path, or NULL when the path is not a blob path
#' @param path character(1), request PATH_INFO
#' @return list(status, content_type, content, headers) or NULL
#' @keywords internal
rc_blob_response <- function(path) {
  if (!is.character(path) || length(path) != 1L || !startsWith(path, "/rc-blob/")) return(NULL)
  key <- substring(path, nchar("/rc-blob/") + 1L)
  miss <- shiny::httpResponse(404L, "text/plain", "blob not available")
  if (!grepl("^[a-z0-9]{8,64}$", key)) return(miss)
  hit <- rc_blob_store()$get(key)
  if (cachem::is.key_missing(hit)) return(miss)
  headers <- list("Cache-Control" = "private, max-age=3600")
  if (isTRUE(hit$gzip)) headers[["Content-Encoding"]] <- "deflate"
  shiny::httpResponse(200L, "application/octet-stream", hit$bytes, headers)
}

#' Add the blob route to a Shiny app (GET <app>/rc-blob/<key>)
#' @param app shiny app object
#' @return app with the route in front of its page handler
#' @keywords internal
rc_blob_route <- function(app) {
  handler <- app$httpHandler
  app$httpHandler <- function(req) {
    if (identical(req$REQUEST_METHOD, "GET")) {
      response <- rc_blob_response(req$PATH_INFO)
      if (!is.null(response)) return(response)
    }
    handler(req)
  }
  .rc_blob$route <- TRUE   # this R process serves the route (the app object is created once per process)
  app
}

#' Can this render reference blobs? (the process serves the route, real session, no access control, option on)
#'
#' Authenticated sessions (access control) keep the inline payload: their data must not be
#' reachable by URL alone. `options(RiboCrypt.blob_route = FALSE)` switches the route off.
#' @param session shiny session or NULL
#' @return logical(1)
#' @keywords internal
rc_blob_route_active <- function(session = shiny::getDefaultReactiveDomain()) {
  !isFALSE(getOption("RiboCrypt.blob_route", TRUE)) &&
    isTRUE(.rc_blob$route) &&
    inherits(session, c("ShinySession", "session_proxy")) && !inherits(session, "MockShinySession") &&
    is.null(rc_access_context())
}

#' Smallest matrix (bytes as float32) sent by reference; smaller ones stay inline in the widget
#' @keywords internal
rc_blob_min_bytes <- function() as.numeric(getOption("RiboCrypt.blob_min_bytes", 256 * 1024))
