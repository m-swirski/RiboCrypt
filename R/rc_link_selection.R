# Library selections in share links (2027-01-02). The query key is always subset=, in one of three forms:
#   <gzip+base64url JSON>   small selections, and every link made before this file (rc_view_request.R)
#   r1.<base64url>          compact form: the run accessions themselves, sorted, as differences, deflated. It names
#                           the runs, not positions in a collection, so it needs no server state, never expires and
#                           cannot open other libraries after a collection was rebuilt
#   s1.<32 hex>             stored form: key of a small file in the link store, only for a selection whose compact form
#                           is longer than the link limit. Off unless options(RiboCrypt.link_store = <folder>) is set
# Without a store such a selection travels as subset_hash= (fingerprint only), and the copier is warned.

#' Limits of selections in links
#'
#' json: longest JSON form still written (longer: compact form); link: longest compact form put in a URL; read: longest
#' value read from a URL or a stored file (deflate expands at most ~1,000 times, so this also bounds the memory of a
#' hostile link); runs: most libraries of a link.
#' @return named integer
#' @keywords internal
rc_link_limits <- function() c(json = 1000L, link = 6000L, read = 60000L, runs = 200000L)

#' Base 128 numbers (low 7 bits first, high bit = more bytes follow), and back
#' @param v numeric, whole numbers from 0 to 2^53
#' @return raw; rc_varint_read(): numeric
#' @keywords internal
rc_varint <- function(v) {
  v <- as.numeric(v)
  if (!length(v)) return(raw(0))
  n <- rep(1L, length(v))
  for (k in 1:7) n <- n + (v >= 128^k)
  i <- rep(seq_along(v), n)
  j <- sequence(n) - 1L
  as.raw((v[i] %/% 128^j) %% 128 + ifelse(j < n[i] - 1L, 128, 0))
}

#' @rdname rc_varint
#' @param bytes raw
#' @keywords internal
rc_varint_read <- function(bytes) {
  if (!length(bytes)) return(numeric(0))
  b <- as.integer(bytes)
  end <- b < 128L
  if (!end[length(end)]) stop("truncated number")
  i <- c(0L, cumsum(end)[-length(end)]) + 1L
  first <- which(!duplicated(i))
  j <- seq_along(b) - first[i]
  if (any(j > 7L)) stop("number out of range")
  as.numeric(rowsum((b %% 128L) * 128^j, i, reorder = FALSE))
}

#' base64url without padding
#' @keywords internal
rc_b64url <- function(x) gsub("=+$", "", chartr("+/", "-_", gsub("\n", "", jsonlite::base64_enc(x), fixed = TRUE)))

#' @keywords internal
rc_b64url_read <- function(x) {
  if (!grepl("^[A-Za-z0-9_-]+$", x)) stop("not base64url")
  jsonlite::base64_dec(paste0(chartr("-_", "+/", x), strrep("=", (4L - nchar(x) %% 4L) %% 4L)))
}

#' Compact form of a selection
#'
#' Layout before base64url: 8 bytes checksum (xxhash64 of the rest), then deflated: length of the header, header (JSON:
#' o organism, m modality, l label, g groups in display order, c colours, p accession prefixes, n runs per prefix, x ids
#' that are no accession), differences of the sorted accession numbers of each prefix, and with several groups the
#' group number of every run.
#' @param x rc_subset
#' @return character(1) starting with "r1.", or NULL when the selection cannot be written exactly
#' @keywords internal
rc_subset_to_compact <- function(x) {
  out <- tryCatch({
    g <- rc_subset_group_names(x)
    run <- unlist(x$groups[g], use.names = FALSE)
    group <- rep(seq_along(g) - 1L, lengths(x$groups[g]))
    # leading zeros belong to the prefix (SRR057511: "SRR0" + 57511)
    acc <- grepl("^[A-Z]{1,10}0{0,5}[1-9][0-9]{0,14}$", run)
    prefix <- ifelse(acc, sub("[1-9][0-9]*$", "", run), "")
    number <- rep(0, length(run))
    number[acc] <- as.numeric(substring(run[acc], nchar(prefix[acc]) + 1L))
    o <- order(!acc, prefix, number, run, method = "radix")
    run <- run[o]; group <- group[o]; prefix <- prefix[o]; number <- number[o]; acc <- acc[o]
    p <- unique(prefix[acc])
    start <- !duplicated(prefix[acc])
    d <- number[acc]
    if (length(d)) d <- ifelse(start, d, d - c(0, d[-length(d)]))
    head <- list(o = x$organism, m = x$modality, l = x$label, g = I(g),
                 c = if (length(x$colours)) as.list(x$colours), p = I(p),
                 n = I(as.integer(table(factor(prefix[acc], levels = p)))), x = I(run[!acc]))
    head <- charToRaw(enc2utf8(as.character(jsonlite::toJSON(head[!vapply(head, is.null, logical(1))], auto_unbox = TRUE))))
    body <- memCompress(c(rc_varint(length(head)), head, rc_varint(d), if (length(g) > 1L) rc_varint(group)), "gzip")
    paste0("r1.", rc_b64url(c(rc_link_checksum(body), body)))
  }, error = function(e) NULL)
  # written only when it reads back as the same groups and runs
  back <- if (!is.null(out)) tryCatch(rc_subset_from_compact(out), error = function(e) NULL)
  same <- !is.null(back) && identical(lapply(back$groups, enc2utf8), lapply(x$groups, enc2utf8)) &&
    identical(enc2utf8(names(back$groups)), enc2utf8(names(x$groups))) && identical(back$organism, x$organism)
  if (same) out else NULL
}

#' @keywords internal
rc_link_checksum <- function(bytes) {
  h <- digest::digest(bytes, algo = "xxhash64", serialize = FALSE)
  as.raw(strtoi(substring(h, seq(1L, 15L, 2L), seq(2L, 16L, 2L)), 16L))
}

#' Read the compact form; an error for anything that is not exactly what rc_subset_to_compact() wrote
#' @param text character(1)
#' @param known_runs character or NULL, runs outside it are dropped
#' @return rc_subset
#' @keywords internal
rc_subset_from_compact <- function(text, known_runs = NULL) {
  lim <- rc_link_limits()
  if (!is.character(text) || length(text) != 1L || is.na(text) || nchar(text) > lim[["read"]] || !startsWith(text, "r1."))
    stop("Not a library selection")
  raw <- rc_b64url_read(substring(text, 4L))
  if (length(raw) < 10L || !identical(raw[1:8], rc_link_checksum(raw[-(1:8)]))) stop("The library selection is damaged")
  b <- memDecompress(raw[-(1:8)], "gzip")
  k <- which(as.integer(b[seq_len(min(8L, length(b)))]) < 128L)[1]
  if (is.na(k)) stop("The library selection is damaged")
  n_head <- rc_varint_read(b[seq_len(k)])
  if (n_head < 2 || k + n_head > length(b)) stop("The library selection is damaged")
  txt <- rawToChar(b[k + seq_len(n_head)])
  Encoding(txt) <- "UTF-8"
  h <- jsonlite::parse_json(txt, simplifyVector = FALSE)
  chr <- function(v) as.character(unlist(v, use.names = FALSE))
  g <- chr(h$g); p <- chr(h$p); n <- as.numeric(unlist(h$n)); extra <- chr(h$x)
  if (length(n) != length(p) || anyNA(n) || any(n < 1 | n != floor(n)) || anyDuplicated(p) || !all(grepl("^[A-Z]{1,10}0{0,5}$", p)) ||
      !length(g) || sum(n) + length(extra) > lim[["runs"]]) stop("The library selection is damaged")
  v <- rc_varint_read(b[-seq_len(k + n_head)])
  total <- sum(n) + length(extra)
  if (length(v) != sum(n) + if (length(g) > 1L) total else 0) stop("The library selection is damaged")
  number <- unlist(lapply(split(v[seq_len(sum(n))], rep(seq_along(p), n)), cumsum), use.names = FALSE)
  run <- c(if (length(p)) paste0(rep(p, n), format(number, scientific = FALSE, trim = TRUE)), extra)
  group <- if (length(g) > 1L) v[sum(n) + seq_len(total)] + 1 else rep(1, total)
  if (any(group > length(g))) stop("The library selection is damaged")
  groups <- stats::setNames(lapply(split(run, factor(group, levels = seq_along(g))), as.character), g)
  if (!is.null(known_runs)) groups <- lapply(groups, intersect, known_runs)
  rc_subset(groups, chr(h$o)[1], source = "saved", label = chr(h$l)[1], modality = chr(h$m)[1],
            colours = if (length(h$c)) unlist(h$c))
}

# --------------------------------------------------------------------------------------------------- link store

#' Folder and limits of the link store
#'
#' The folder is set by the operator and is never created here. It has to lie outside the app's own files, on storage
#' that all containers of the app share; then a redeploy changes nothing. Files name run ids, so they stay right when
#' a collection is rebuilt, and deleting any of them is safe: the link then says that its selection is gone.
#' @return NULL when the store is off (option not set, or no such folder), else list(dir, days, max_files)
#' @keywords internal
rc_link_store <- function() {
  dir <- getOption("RiboCrypt.link_store")
  if (!is.character(dir) || length(dir) != 1L || is.na(dir) || !nzchar(dir) || !dir.exists(dir)) return(NULL)
  num <- function(name, default) {
    v <- suppressWarnings(as.numeric(getOption(name, default)))
    if (length(v) == 1L && is.finite(v) && v >= 1) v else default
  }
  list(dir = dir, days = num("RiboCrypt.link_store_days", 365), max_files = num("RiboCrypt.link_store_max_files", 5000))
}

#' Key of a stored selection (content hash: the same selection gives the same link)
#' @keywords internal
rc_link_store_key <- function(text) substr(digest::digest(text, algo = "sha256", serialize = FALSE), 1L, 32L)

#' File of a key; an error for anything that is not a key, so a link can never name another file
#' @keywords internal
rc_link_store_file <- function(store, key) {
  if (!is.character(key) || length(key) != 1L || is.na(key) || !grepl("\\A[0-9a-f]{32}\\z", key, perl = TRUE))
    stop("Not a stored selection")
  file.path(store$dir, paste0(key, ".rcsel"))
}

#' Write a selection to the store
#'
#' Only public archive runs (SRR / ERR / DRR) are stored: a selection with any other id is not. Files not opened for
#' store$days are deleted here; a store that is still full refuses new selections (stored links keep working).
#' @param text character(1), rc_subset_to_compact()
#' @param runs character, its runs
#' @param store rc_link_store()
#' @param write logical, FALSE: only return the key of a selection that is stored already
#' @return character(1) key, or NULL when it is not stored
#' @keywords internal
rc_link_store_put <- function(text, runs, store = rc_link_store(), write = TRUE) {
  if (is.null(store) || is.null(text) || nchar(text) > rc_link_limits()[["read"]]) return(NULL)
  if (!all(grepl("^[SED]RR[0-9]+$", runs))) return(NULL)
  tryCatch({
    key <- rc_link_store_key(text)
    path <- rc_link_store_file(store, key)
    if (identical(rc_link_store_get(key, store), text)) return(key)
    if (!isTRUE(write)) return(NULL)
    files <- list.files(store$dir, pattern = "^([0-9a-f]{32}\\.rcsel|\\.rcsel_tmp.*)$", full.names = TRUE, all.files = TRUE)
    age <- as.numeric(difftime(Sys.time(), file.mtime(files), units = "days"))
    old <- !is.na(age) & age > ifelse(grepl("\\.rcsel$", files), store$days, 1)
    unlink(files[old])
    if (sum(!old) >= store$max_files) {
      warning("The link store is full (", sum(!old), " files in ", store$dir, "): selection not stored", call. = FALSE)
      return(NULL)
    }
    tmp <- tempfile(".rcsel_tmp", tmpdir = store$dir)
    on.exit(unlink(tmp), add = TRUE)
    cat(text, file = tmp)
    Sys.chmod(tmp, "0644", use_umask = FALSE)
    if (!file.rename(tmp, path) || !identical(rc_link_store_get(key, store), text)) return(NULL)
    key
  }, error = function(e) NULL, warning = function(w) { message("Link store: ", conditionMessage(w)); NULL })
}

#' Read a stored selection
#' @param key character(1)
#' @return character(1), the compact form whose hash is the key, or NULL (no store, no such file, changed content)
#' @keywords internal
rc_link_store_get <- function(key, store = rc_link_store()) {
  if (is.null(store)) return(NULL)
  path <- rc_link_store_file(store, key)
  tryCatch({
    size <- file.size(path)
    if (is.na(size) || size > rc_link_limits()[["read"]]) return(NULL)
    text <- readChar(path, size, useBytes = TRUE)
    if (!identical(rc_link_store_key(text), key)) return(NULL)
    Sys.setFileTime(path, Sys.time())  # expiry counts from the last opening
    text
  }, error = function(e) NULL, warning = function(w) NULL)
}

# ------------------------------------------------------------------------------------------------ query value

#' Query parameter of a selection: c(subset = <value>), or c(subset_hash = <hash>) when it fits nowhere
#' @param x rc_subset
#' @param max_chars integer, longest value put in the URL
#' @param store logical, TRUE only when a user copies a link: a selection above max_chars may be written to the link
#'  store. FALSE (address bar, exports): the key of an already stored selection is used, nothing is written.
#' @return named character(1)
#' @keywords internal
rc_link_subset_param <- function(x, max_chars = rc_link_limits()[["link"]], store = FALSE) {
  json <- rc_url_pack(rc_subset_to_json(x))
  if (nchar(json) <= min(max_chars, rc_link_limits()[["json"]])) return(c(subset = json))
  compact <- rc_subset_to_compact(x)
  best <- if (!is.null(compact) && nchar(compact) < nchar(json)) compact else json
  if (nchar(best) <= max_chars) return(c(subset = best))
  key <- rc_link_store_put(compact, rc_subset_runs(x), write = store)
  if (!is.null(key)) c(subset = paste0("s1.", key)) else c(subset_hash = x$hash)
}

#' Selection of a subset= value
#' @param value character(1)
#' @param known_runs character or NULL
#' @return rc_subset; NULL when a stored selection is not on this server; an error for damaged input
#' @keywords internal
rc_link_subset_read <- function(value, known_runs = NULL) {
  if (nchar(value) > rc_link_limits()[["read"]]) stop("The library selection is too long")
  if (startsWith(value, "s1.")) {
    key <- substring(value, 4L)
    rc_link_store_file(list(dir = ""), key)  # a malformed key is a damaged link, also without a store
    value <- rc_link_store_get(key)
    if (is.null(value)) return(NULL)
  }
  if (startsWith(value, "r1.")) return(rc_subset_from_compact(value, known_runs))
  rc_subset_from_json(rc_url_unpack(value), known_runs)
}

#' What the copier of a link has to know about its selection
#' @param url character(1), the copied link
#' @return NULL, or list(text, type) for shiny::showNotification()
#' @keywords internal
rc_link_copy_note <- function(url) {
  if (grepl("[?&]subset_hash=", url)) return(list(type = "warning", text = paste(
    "This selection is too large for a link: the link carries only its fingerprint, and a recipient opens all",
    "libraries instead. Share the selection's library list (Select > export) with the link.")))
  if (grepl("[?&]subset=s1\\.", url)) return(list(type = "message", text = sprintf(paste(
    "This selection is too large for the link itself, so its library list is stored on this server. The link works",
    "until it has not been opened for %s days."), format(rc_link_store()$days %||% 365))))
  NULL
}

#' Compare a link's selection with the libraries that exist here
#'
#' A collection changes with each release. Libraries of the link that are gone are named, never replaced; when none is
#' left the request has no selection and the notice says that all libraries are shown.
#' @param r rc_view_request
#' @param runs character, libraries here (NULL / empty: not known, nothing is checked)
#' @return list(request, notice = character(1) or NULL)
#' @keywords internal
rc_link_check_runs <- function(r, runs) {
  if (!is_rc_view_request(r) || is.null(r$subset) || !length(runs)) return(list(request = r, notice = NULL))
  all <- rc_subset_runs(r$subset)
  gone <- setdiff(all, as.character(runs))
  if (!length(gone)) return(list(request = r, notice = NULL))
  fmt <- function(n) format(n, big.mark = ",")
  names <- paste0(paste(utils::head(gone, 5L), collapse = ", "), if (length(gone) > 5L) ", ...")
  kept <- rc_subset_restrict(r$subset, runs)
  r["subset"] <- list(kept)
  list(request = r, notice = if (is.null(kept)) sprintf(paste(
    "None of the %s libraries of this link is in this collection (%s), so its selection could not be restored: the page",
    "shows all libraries of the collection, not the link's selection."), fmt(length(all)), names) else sprintf(paste(
    "%s of the %s libraries of this link %s not in this collection any more (%s). The page shows the other %s."),
    fmt(length(gone)), fmt(length(all)), if (length(gone) == 1L) "is" else "are", names, fmt(length(all) - length(gone))))
}
#' Check a link's selection once against the collection it opens
#'
#' The app metadata can list a library that the collection does not have. When the link's collection is loaded, libraries
#' missing there are named too; when none is left the selection is cleared, with the notice.
#' @param state rc_app_v2_state()
#' @param r rc_view_request of the link, or NULL
#' @param collection character(1) or NULL, collection named in the link
#' @keywords internal
rc_link_collection_check_server <- function(state, r, collection = NULL) {
  if (!is_rc_view_request(r) || is.null(r$subset)) return(invisible(NULL))
  if (is.null(collection)) collection <- paste0("all_samples-", gsub(" ", "_", r$subset$organism))
  done <- shiny::observe({
    df <- state$collection()
    shiny::req(!is.null(df), identical(tryCatch(name(df), error = function(e) NULL), collection))
    done$destroy()
    checked <- rc_link_check_runs(r, tryCatch(as.character(runIDs(df)), error = function(e) NULL))
    if (is.null(checked$notice)) return()
    if (is.null(checked$request$subset) && identical(shiny::isolate(state$subset())$hash, r$subset$hash)) {
      state$subset(NULL)
      state$subset_back(NULL)
    }
    shiny::showNotification(checked$notice, type = "warning", duration = NULL)
  })
  invisible(done)
}
