# App-level cache of collection coverage reads (app v2 phase 3, speed budget).
#
# load_collection() reads positions x libraries of one locus from the indexed fst collection: 0.3-1.8 s for
# a short human gene with all 5,224 libraries, per session and per page (track browser of the collection,
# megabrowser table, subset counts, translon scores). The default locus is requested by almost every
# session, so the table is kept per (file, file time, ranges, columns) in a size-limited store shared by
# the sessions of the process.

.rc_collection_cache <- new.env(parent = emptyenv())

#' Store of collection reads (`options(RiboCrypt.collection_cache_mb = 512)`; 0 switches it off)
#' @return cachem cache or NULL when disabled
#' @keywords internal
collection_read_store <- function() {
  mb <- suppressWarnings(as.numeric(getOption("RiboCrypt.collection_cache_mb", 512)))
  if (length(mb) != 1L || is.na(mb) || mb <= 0) return(NULL)
  if (is.null(.rc_collection_cache$store) || !identical(.rc_collection_cache$mb, mb)) {
    .rc_collection_cache$store <- cachem::cache_mem(max_size = mb * 1024^2, max_age = 3600)
    .rc_collection_cache$mb <- mb
  }
  .rc_collection_cache$store
}

#' Cache key of a collection read: file, its modification time, ranges and columns
#' @inheritParams load_collection
#' @return character(1)
#' @keywords internal
collection_read_key <- function(path, grl, columns) {
  ranges <- if (is.null(grl)) NULL else {
    gr <- unlist(grl, use.names = FALSE)
    list(names(grl), lengths(grl), as.character(GenomicRanges::seqnames(gr)), BiocGenerics::start(gr),
         BiocGenerics::end(gr), as.character(BiocGenerics::strand(gr)))
  }
  # the same libraries in another order are the same read (callers differ in order: metadata order, sorted runs,
  # selection order); collection_read_cached() puts the columns in the requested order
  if (!is.null(columns) && !anyDuplicated(columns)) columns <- sort(as.character(columns), method = "radix")
  rlang::hash(list(as.character(path), as.numeric(file.mtime(path)), ranges, columns))
}

#' load_collection_read() through the app-level store
#'
#' Returns a copy, so a caller that changes the table by reference cannot change the stored one.
#' @inheritParams load_collection
#' @param copy logical, FALSE returns the stored table itself (only for callers that never change it,
#'  e.g. as.matrix() right away)
#' @return data.table positions x libraries
#' @keywords internal
collection_read_cached <- function(path, grl = attr(path, "range"), columns = NULL, copy = TRUE) {
  store <- collection_read_store()
  if (is.null(store)) return(load_collection_read(path, grl, columns))
  key <- collection_read_key(path, grl, columns)
  hit <- store$get(key)
  if (!cachem::is.key_missing(hit)) return(collection_read_in_order(hit, columns, copy))
  table <- load_collection_read(path, grl, columns)
  store$set(key, table)
  if (copy) data.table::copy(table) else table
}

#' A stored read with its columns in the order the caller asked for (same table as an uncached read)
#' @param table stored data.table (never changed)
#' @param columns requested columns or NULL
#' @param copy logical, see collection_read_cached()
#' @return data.table
#' @keywords internal
collection_read_in_order <- function(table, columns, copy = TRUE) {
  reorder <- !is.null(columns) && !anyDuplicated(columns) && !identical(names(table), as.character(columns)) &&
    setequal(names(table), columns)
  if (reorder) return(data.table::setcolorder(data.table::copy(table), as.character(columns)))
  if (copy) data.table::copy(table) else table
}
