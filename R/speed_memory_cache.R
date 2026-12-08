# Process-wide in-memory cache with one size budget and least-recently-used eviction (app v2 phase 5).
#
# The per-file caches of the app (QC tables, codon / stop / TIS atlas tables, translon summaries,
# differential tables, count matrices, mappability indices) were plain environments that only grew:
# a tester process reached 29 GB. They now share this store: every entry is sized once with
# object.size() when it is inserted, the total is kept under `options(RiboCrypt.memory_cache_mb = 4096)`
# by dropping the least recently used entries (of any store), and gc() runs after a large eviction.
# The cachem stores (bindCache: RiboCrypt.app_cache_mb, collection reads: RiboCrypt.collection_cache_mb,
# blobs: RiboCrypt.blob_cache_mb) keep their own limits.

.rc_mem <- new.env(parent = emptyenv())
.rc_mem$values <- new.env(parent = emptyenv())
.rc_mem$size <- stats::setNames(numeric(), character())   # bytes per entry, names = "<store>\r<key>"
.rc_mem$used <- stats::setNames(numeric(), character())   # last-use tick per entry
.rc_mem$tick <- 0

#' Budget of the shared memory cache in bytes (`options(RiboCrypt.memory_cache_mb = 4096)`)
#' @return numeric(1); 0 switches the cache off
#' @keywords internal
rc_mem_budget <- function() {
  mb <- suppressWarnings(as.numeric(getOption("RiboCrypt.memory_cache_mb", 4096)))
  if (length(mb) != 1L || is.na(mb) || mb < 0) mb <- 4096
  mb * 1024^2
}

rc_mem_id <- function(store, key) paste0(store, "\r", key)

#' Get a value of the shared memory cache
#' @param store character(1), cache name (e.g. "qc")
#' @param key character(1), key within the store
#' @return the value, or NULL when not stored
#' @keywords internal
rc_mem_get <- function(store, key) {
  id <- rc_mem_id(store, key)
  value <- .rc_mem$values[[id]]
  if (!is.null(value)) {
    .rc_mem$tick <- .rc_mem$tick + 1
    .rc_mem$used[id] <- .rc_mem$tick
  }
  value
}

#' Is a key stored in the shared memory cache
#' @inheritParams rc_mem_get
#' @return logical(1)
#' @keywords internal
rc_mem_has <- function(store, key) exists(rc_mem_id(store, key), envir = .rc_mem$values, inherits = FALSE)

#' Store a value in the shared memory cache
#'
#' The value is sized once (object.size); least recently used entries are dropped until the total
#' fits the budget. A value larger than the whole budget is returned without being stored.
#' NULL values are not stored (NULL means "missing" for rc_mem_get()).
#' @inheritParams rc_mem_get
#' @param value the object
#' @param max_n integer or NULL, most entries kept in this store (oldest of the store dropped first)
#' @param bytes NULL (object.size), a number, or function(value) returning the size (NULL/NA = object.size):
#'  object.size() of a table with millions of strings takes ~1 s
#' @return value (invisibly)
#' @keywords internal
rc_mem_set <- function(store, key, value, max_n = NULL, bytes = NULL) {
  if (is.null(value)) return(invisible(value))
  id <- rc_mem_id(store, key)
  rc_mem_remove_ids(id, collect = FALSE)
  budget <- rc_mem_budget()
  if (is.function(bytes)) bytes <- bytes(value)
  bytes <- if (is.numeric(bytes) && length(bytes) == 1L && !is.na(bytes)) as.numeric(bytes) else as.numeric(utils::object.size(value))
  if (bytes > budget) return(invisible(value))
  evicted <- 0
  if (!is.null(max_n)) {
    ids <- as.character(names(.rc_mem$used))
    mine <- ids[startsWith(ids, paste0(store, "\r"))]
    if (length(mine) >= max_n) {
      drop <- mine[order(.rc_mem$used[mine])][seq_len(length(mine) - max_n + 1L)]
      evicted <- evicted + rc_mem_remove_ids(drop, collect = FALSE)
    }
  }
  over <- sum(.rc_mem$size) + bytes - budget
  if (over > 0) {
    ord <- names(.rc_mem$used)[order(.rc_mem$used)]
    drop <- ord[seq_len(which(cumsum(.rc_mem$size[ord]) >= over)[1])]
    evicted <- evicted + rc_mem_remove_ids(drop, collect = FALSE)
  }
  assign(id, value, envir = .rc_mem$values)
  .rc_mem$tick <- .rc_mem$tick + 1
  .rc_mem$size[id] <- bytes
  .rc_mem$used[id] <- .rc_mem$tick
  if (evicted > 256 * 1024^2) gc(verbose = FALSE)
  invisible(value)
}

#' Value of the shared memory cache, computed and stored when missing
#' @inheritParams rc_mem_set
#' @param compute function() returning the value
#' @return the value
#' @keywords internal
rc_mem_cached <- function(store, key, compute, max_n = NULL, bytes = NULL) {
  hit <- rc_mem_get(store, key)
  if (!is.null(hit)) return(hit)
  rc_mem_set(store, key, compute(), max_n = max_n, bytes = bytes)
}

rc_mem_remove_ids <- function(ids, collect = TRUE) {
  ids <- intersect(ids, names(.rc_mem$size))
  if (!length(ids)) return(0)
  bytes <- sum(.rc_mem$size[ids])
  rm(list = intersect(ids, ls(.rc_mem$values, all.names = TRUE)), envir = .rc_mem$values)
  keep <- !(names(.rc_mem$size) %in% ids)
  .rc_mem$size <- .rc_mem$size[keep]
  .rc_mem$used <- .rc_mem$used[keep]
  if (collect && bytes > 256 * 1024^2) gc(verbose = FALSE)
  bytes
}

#' Empty the shared memory cache (one store or all)
#' @param store character or NULL (all stores)
#' @keywords internal
rc_mem_clear <- function(store = NULL) {
  ids <- names(.rc_mem$size)
  if (!is.null(store)) ids <- ids[sub("\r.*$", "", ids) %in% store]
  rc_mem_remove_ids(ids)
  invisible(NULL)
}

#' Entries of the shared memory cache
#' @return data.table(store, key, mb, used), most recently used first
#' @keywords internal
rc_mem_info <- function() {
  ids <- names(.rc_mem$size)
  out <- data.table::data.table(store = sub("\r.*$", "", ids), mb = unname(.rc_mem$size) / 1024^2,
                                used = unname(.rc_mem$used[ids]))
  out[, key := sub("^[^\r]*\r", "", ids)]
  data.table::setcolorder(out, c("store", "key"))
  out[order(-used)]
}

#' loadRegion() with the whole region kept in the shared memory cache (speed 2026-12-02)
#'
#' The MegaBrowser controller read the leaders file of the collection (all transcripts, readRDS of ~18 MB
#' in memory for human) on every plot of a new locus: 0.2 s warm file cache, ~1 s cold. The whole region is
#' now read once per process (key: optimized annotation file + modification time) and subset per locus
#' like ORFik::loadRegion() does.
#' @param df ORFik experiment
#' @param part character(1), region (e.g. "leaders")
#' @param names.keep character, transcripts to keep (NULL: all)
#' @return GRangesList, identical to loadRegion(df, part, names.keep = names.keep)
#' @keywords internal
rc_load_region_cached <- function(df, part, names.keep = NULL) {
  path <- tryCatch(ORFik:::optimized_txdb_path(df, stop.error = FALSE), error = function(e) NULL)
  files <- if (is.null(path)) character() else paste0(path, "_", ORFik:::regionAliasMapSubset(part), c(".qs", ".rds"))
  files <- files[file.exists(files)]
  if (!length(files)) return(loadRegion(df, part = part, names.keep = names.keep))
  key <- paste(files[1], as.numeric(file.mtime(files[1])), part, sep = "|")
  region <- rc_mem_get("region", key)
  if (is.null(region)) region <- rc_mem_set("region", key, loadRegion(df, part = part), max_n = 4L)
  ORFik:::subsetRegion(region, names.keep, part)
}
