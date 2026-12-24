# Bounded memory caches for per-click file reads of the Browser (Tracks) page (rc_loadtime a6, 2026-12-24).
#
# Coverage of a bigwig for one region, the genome-wide uORF region and the translon prediction files were
# read again on every Update-plot click, also when only a display setting changed. They now live in the shared
# memory cache (rc_mem_*, budget options(RiboCrypt.memory_cache_mb)). Keys contain file path, modification time
# and size, so a changed file is never served from an old entry; values are returned as copies when the caller
# may modify them by reference (data.table).

#' Identity of files for a cache key: path, mtime and size ("missing" for absent files)
#' @param files character, file paths
#' @return character(1)
#' @keywords internal
rc_file_signature <- function(files) {
  info <- suppressWarnings(file.info(files, extra_cols = FALSE))
  paste(files, as.numeric(info$mtime), info$size, sep = ":", collapse = ";")
}

#' Cache key of a region (GRangesList) for a coverage read
#' @param grl GRangesList
#' @return character(1)
#' @keywords internal
rc_region_signature <- function(grl) {
  u <- unlist(grl, use.names = FALSE)
  digest::digest(list(names(grl), lengths(grl), as.character(GenomicRanges::seqnames(u)), GenomicRanges::start(u),
                      GenomicRanges::end(u), as.character(GenomicRanges::strand(u))), algo = "xxhash64")
}

#' coveragePerTiling() of bigwig / covRle files with the result kept in the shared memory cache
#'
#' Only for file paths (character): the key is files (path + mtime + size), region, withFrames and is.sorted.
#' Anything else (GRanges, GAlignments, covRle objects) is computed directly. The table is returned as a copy,
#' because callers modify it by reference.
#' @param grl GRangesList, the region
#' @param footprints character (file paths) or any other input of coveragePerTiling()
#' @param withFrames logical
#' @param compute function() doing the actual coveragePerTiling() call
#' @return data.table, identical to compute()
#' @keywords internal
rc_coverage_cached <- function(grl, footprints, withFrames, compute) {
  if (!is.character(footprints) || !length(footprints) || anyNA(footprints) || !all(file.exists(footprints)) ||
      rc_mem_budget() <= 0) return(compute())
  key <- paste(rc_file_signature(footprints), rc_region_signature(grl), withFrames, sep = "|")
  hit <- rc_mem_get("coverage_region", key)
  if (is.null(hit)) hit <- rc_mem_set("coverage_region", key, compute(), max_n = 16L)
  data.table::copy(hit)
}

#' Cached read of a region file of the translon predictions (rds / qs), key = path + mtime + size
#' @param path character(1)
#' @return the object of read_RDSQS(path)
#' @keywords internal
rc_translon_file_cached <- function(path) {
  rc_mem_cached("translon_file", rc_file_signature(path), function() read_RDSQS(path), max_n = 4L)
}

#' loadRegion(df, "uorf", names.keep) with the genome-wide region and the per-request result kept in memory
#'
#' The whole uORF region (82 MB for human) is read once per process (own store "uorf_whole", one entry, so it never
#' evicts the leaders / mappability entries of the "region" store) and subset like rc_load_region_cached() does
#' (0.2 s per new gene instead of 0.8-1.2 s); the subset per request is cached too.
#' Key: optimized annotation file of the uorf region (path + mtime + size), part and names.keep.
#' Falls back to a direct read when the files cannot be located.
#' @param df ORFik experiment
#' @param names.keep character or NULL (all)
#' @return GRangesList, identical to loadRegion(df, "uorf", names.keep = names.keep)
#' @keywords internal
rc_uorf_region_cached <- function(df, names.keep = NULL) {
  path <- tryCatch(ORFik:::optimized_txdb_path(df, stop.error = FALSE), error = function(e) NULL)
  files <- if (is.null(path)) character() else paste0(path, "_", ORFik:::regionAliasMapSubset("uorf"), c(".qs", ".rds"))
  files <- files[file.exists(files)]
  load <- function() if (is.null(names.keep)) loadRegion(df, "uorf") else loadRegion(df, "uorf", names.keep = names.keep)
  if (!length(files) || rc_mem_budget() <= 0) return(load())
  sig <- rc_file_signature(files[1])
  key <- paste(sig, digest::digest(names.keep, algo = "xxhash64"), sep = "|")
  rc_mem_cached("uorf_region", key, function() {
    whole <- rc_mem_get("uorf_whole", sig)
    if (is.null(whole)) whole <- rc_mem_set("uorf_whole", sig, loadRegion(df, "uorf"), max_n = 1L)
    ORFik:::subsetRegion(whole, names.keep, "uorf")
  }, max_n = 8L)
}
