# Product contract, part 3: content fingerprints of shared table inputs (Håkon 2026-12-10).
#
# Some product inputs are large shared tables that the pipeline rewrites all the time (FINAL_LIST.csv,
# metadata_done_samples_extended(_qc).csv, next_round_manual.csv), while a product uses only a few
# rows and columns of them (the KEEP rows of one study, the QC columns of the collection Runs). With
# size + mtime alone every rewrite made every product stale, and the app fell back to live compute.
#
# A builder may therefore record, per such input, a fingerprint of the part it used:
#   list(path, key_col, keys, cols)  ->  digest of the rows with key_col %in% keys over cols
# stored in the manifest as `content` (a list of entries, several per path allowed). The freshness
# check is then:
#   1. size and mtime unchanged                          -> fresh, nothing is read (fast path)
#   2. changed, and every entry of that path has the same fingerprint now -> still fresh
#   3. otherwise stale.
# Step 2 reads the table once per (path, size, mtime) and process (memory cache); each fingerprint is
# cached by (path, size, mtime, key column, columns, keys digest), so a rewrite costs one read of
# the needed columns, then a few ms per product.
#
# The digest is computed exactly as massiveNGSpipe's collection_product_content_digest() (same
# manifest field, same algorithm; a golden value in both test suites keeps them equal): columns read
# as character, rows of the keys, columns in sorted order, rows sorted, NA as "\001NA", xxhash64.

.rc_content <- new.env(parent = emptyenv())

#' Content spec of one table input of a product
#' @param path character(1), the input file (csv/tsv read with fread, or fst)
#' @param key_col character(1), column selecting the rows the product used (e.g. "Run")
#' @param keys character, values of key_col the product used
#' @param cols character, columns the product used (key_col is always added)
#' @return list(path, key_col, cols, keys, keys_digest)
#' @keywords internal
rc_product_content_spec <- function(path, key_col, keys, cols) {
  keys <- sort(unique(as.character(keys)))
  list(path = path.expand(as.character(path)), key_col = key_col, cols = sort(unique(c(key_col, as.character(cols)))),
       keys = keys, keys_digest = digest::digest(keys, algo = "xxhash64"))
}

# Read the given columns of a table input as character (missing columns are left out)
rc_product_content_table <- function(path, cols) {
  if (grepl("\\.fst$", path)) {
    have <- fst::metadata_fst(path)$columnNames
    x <- fst::read_fst(path, columns = intersect(cols, have), as.data.table = TRUE)
    for (j in names(x)) data.table::set(x, j = j, value = as.character(x[[j]]))
    return(x)
  }
  have <- names(data.table::fread(path, nrows = 0L, showProgress = FALSE))
  sel <- intersect(cols, have)
  if (!length(sel)) return(data.table::data.table())
  data.table::fread(path, select = sel, colClasses = "character", showProgress = FALSE)
}

#' Fingerprint of the rows `key_col \%in\% keys` over `cols` of a table (already read)
#' @keywords internal
rc_product_content_digest_of <- function(tab, key_col, keys, cols) {
  if (!key_col %in% names(tab)) return("no key column")
  use <- intersect(sort(unique(c(key_col, cols))), names(tab))
  x <- tab[tab[[key_col]] %in% keys, use, with = FALSE]
  data.table::setorderv(x, use, na.last = TRUE)
  digest::digest(list(use, lapply(x, function(v) { v[is.na(v)] <- "\001NA"; v })), algo = "xxhash64")
}

#' Fingerprint of a table input (uncached)
#' @param path,key_col,keys,cols see rc_product_content_spec()
#' @return character(1), NA when the file is missing
#' @keywords internal
rc_product_content_digest <- function(path, key_col, keys, cols) {
  path <- path.expand(path)
  if (!file.exists(path)) return(NA_character_)
  cols <- sort(unique(c(key_col, cols)))
  rc_product_content_digest_of(rc_product_content_table(path, cols), key_col, as.character(keys), cols)
}

# Cached fingerprint of one manifest entry, read from `local` (the path as this container sees it)
# with the current signature `sig` ("size|mtime").
rc_product_content_current <- function(entry, local, sig) {
  dkey <- paste(local, sig, entry$key_col, paste(entry$cols, collapse = ","), entry$keys_digest, sep = "\r")
  hit <- get0(dkey, envir = .rc_content$digests, inherits = FALSE)
  if (!is.null(hit)) return(hit)
  tab <- .rc_content$tables[[local]]
  if (is.null(tab) || !identical(tab$sig, sig) || !all(entry$cols %in% tab$cols)) {
    cols <- if (!is.null(tab) && identical(tab$sig, sig)) union(tab$cols, entry$cols) else entry$cols
    tab <- list(sig = sig, cols = cols, tab = rc_product_content_table(local, cols))
    .rc_content$tables[[local]] <- tab
  }
  d <- rc_product_content_digest_of(tab$tab, entry$key_col, entry$keys, entry$cols)
  if (length(.rc_content$digests) > 20000L) .rc_content$digests <- new.env(hash = TRUE, parent = emptyenv())
  assign(dkey, d, envir = .rc_content$digests)
  d
}

#' Record the fingerprints of content specs (builder side)
#' @param content list of rc_product_content_spec() (or of lists with path, key_col, keys, cols)
#' @return the same list with `digest` added to each entry
#' @keywords internal
rc_product_content_record <- function(content) {
  lapply(content, function(e) {
    if (is.null(e$keys_digest)) e <- rc_product_content_spec(e$path, e$key_col, e$keys, e$cols)
    e$digest <- rc_product_content_digest(e$path, e$key_col, e$keys, e$cols)
    e
  })
}

#' Which changed inputs have unchanged content?
#'
#' @param content list, the manifest's `content` entries (NULL = none)
#' @param paths character, manifest spellings of the changed input files
#' @param local character, the same files as this container sees them
#' @param now data.table(size, mtime) of `local` (NA size = missing)
#' @return logical per path: TRUE when every content entry of that path still has its fingerprint
#' @keywords internal
rc_product_content_unchanged <- function(content, paths, local = paths, now) {
  if (!length(content) || !length(paths)) return(rep(FALSE, length(paths)))
  epaths <- vapply(content, function(e) path.expand(as.character(e$path)), character(1))
  vapply(seq_along(paths), function(i) {
    if (is.na(now$size[i])) return(FALSE)
    es <- content[epaths == path.expand(paths[i])]
    if (!length(es)) return(FALSE)
    sig <- paste(now$size[i], now$mtime[i], sep = "|")
    all(vapply(es, function(e) {
      if (is.null(e$digest) || is.na(e$digest)) return(FALSE)
      identical(tryCatch(rc_product_content_current(e, local[i], sig), error = function(err) NA_character_), e$digest)
    }, logical(1)))
  }, logical(1))
}

#' Add content fingerprints to an existing manifest
#'
#' Only for inputs whose size and mtime are still the ones recorded at the build, so the content
#' read now is the content the build used; other specs are skipped (reported).
#' @param manifest character(1), manifest file
#' @param content list of rc_product_content_spec()
#' @param allow_bio_data logical, needed to write a manifest under Bio_data
#' @return character, paths of the specs skipped (input changed since the build or not an input)
#' @keywords internal
rc_product_content_backfill <- function(manifest, content, allow_bio_data = FALSE) {
  if (rc_product_is_bio_data(manifest) && !isTRUE(allow_bio_data)) stop("Refusing to write a manifest under Bio_data without allow_bio_data = TRUE")
  man <- readRDS(manifest)
  inp <- man$inputs
  paths <- vapply(content, function(e) path.expand(as.character(e$path)), character(1))
  local <- rc_product_local_paths(paths)
  now <- rc_product_input_sig(local)
  ok <- vapply(seq_along(paths), function(i) {
    j <- match(paths[i], path.expand(inp$path))
    k <- match(local[i], now$path)
    !is.na(j) && !is.na(k) && !is.na(now$size[k]) && now$size[k] == inp$size[j] && abs(now$mtime[k] - inp$mtime[j]) < 1.5
  }, logical(1))
  if (any(ok)) {
    rec <- rc_product_content_record(lapply(which(ok), function(i) { e <- content[[i]]; e$path <- local[i]; e }))
    for (i in seq_along(rec)) rec[[i]]$path <- paths[which(ok)[i]]
    keep <- Filter(function(e) !path.expand(e$path) %in% paths[ok], man$content)
    man$content <- c(keep, rec)
    after <- rc_product_input_sig(local[ok])
    before <- now[match(after$path, now$path)]
    if (!identical(after$size, before$size) || !identical(after$mtime, before$mtime))
      stop("An input changed during the backfill: nothing written")
    tmp <- paste0(manifest, ".tmp-", Sys.getpid())
    saveRDS(man, tmp)
    file.rename(tmp, manifest)
  }
  unique(paths[!ok])
}

#' Clear the content fingerprint caches (tests, benchmarks)
#' @keywords internal
rc_product_content_reset <- function() {
  .rc_content$tables <- list()
  .rc_content$digests <- new.env(hash = TRUE, parent = emptyenv())
  invisible()
}
rc_product_content_reset()
