# rc_view_request: navigation between the app v2 levels. Any module returns one (reactive) to ask
# the app server to switch tab and prefill inputs: e.g. a library clicked in the megabrowser ->
# track browser, a locus row in meta-loci -> single-locus megabrowser with the same subset, the
# megabrowser's "meta-loci of this locus' set" -> meta-loci. Requests are serialisable in the URL;
# old megabrowser URLs that carry `motif=` are read as a meta-loci request.

#' Levels a request can target
#' @keywords internal
rc_view_levels <- function() c("single_locus", "meta_loci", "global", "translons", "qc", "data", "codon_atlas", "gene_card")

#' Single-value fields of a request that address a page directly (search box, share links)
#' @keywords internal
rc_view_request_fields <- function() c("run", "study", "translon", "organism")

#' Sources of a meta-loci locus set
#' @keywords internal
rc_locus_set_sources <- function() c("stored", "annotation", "codon", "upload")

#' Create a view request
#' @param level one of rc_view_levels()
#' @param subset rc_subset or NULL (all libraries)
#' @param locus NULL, a character id (transcript, gene or "chr:start-end:strand") or
#' list(id, gene); level "gene_card": the gene (symbol or gene id), optional
#' @param locus_set NULL or list(source = one of rc_locus_set_sources(), id = set id
#' ("TIS", "uORF", "CCA,CCG", ...), anchor = "start" / "stop" (optional), regions = character lines
#' of an uploaded region list (optional))
#' @param target single-locus view: "megabrowser" (default), "browser" (track browser) or "ortholog"
#' (Ortholog view of the locus' gene)
#' @param run,study,translon,organism NULL or one string: QC -> Library (run) / Study (study),
#' Data -> Studies (study), Translons -> card (translon id, organism)
#' @return object of class "rc_view_request"
#' @keywords internal
rc_view_request <- function(level, subset = NULL, locus = NULL, locus_set = NULL,
                            target = if (identical(level, "single_locus")) "megabrowser" else NULL,
                            run = NULL, study = NULL, translon = NULL, organism = NULL) {
  level <- match.arg(level, rc_view_levels())
  fields <- list(run = run, study = study, translon = translon, organism = organism)
  for (f in names(fields)) if (!is.null(fields[[f]]) && (!is.character(fields[[f]]) || length(fields[[f]]) != 1L ||
                                                       is.na(fields[[f]]) || !nzchar(fields[[f]]))) stop(f, " must be one non-empty string")
  if (!is.null(subset) && !is_rc_subset(subset)) stop("subset must be an rc_subset or NULL")
  if (is.character(locus)) locus <- list(id = locus)
  if (!is.null(locus) && (!is.list(locus) || !is.character(locus$id) || length(locus$id) != 1L ||
                          is.na(locus$id) || !nzchar(locus$id))) stop("locus needs one non-empty id")
  if (!is.null(locus_set)) {
    if (!is.list(locus_set) || length(locus_set$source) != 1L ||
        !locus_set$source %in% rc_locus_set_sources()) stop("locus_set$source must be one of ",
                                                            paste(rc_locus_set_sources(), collapse = ", "))
    if (!identical(locus_set$source, "upload") && (!is.character(locus_set$id) || length(locus_set$id) != 1L ||
                                                   !nzchar(locus_set$id))) stop("locus_set needs an id")
    if (identical(locus_set$source, "upload") && !length(locus_set$regions)) stop("An uploaded locus set needs regions")
    if (!is.null(locus_set$anchor)) locus_set$anchor <- match.arg(locus_set$anchor, c("start", "stop"))
  }
  if (level == "single_locus") {
    if (is.null(locus)) stop("A single-locus request needs a locus")
    target <- match.arg(target, c("megabrowser", "browser", "ortholog"))
  }
  if (level == "meta_loci" && is.null(locus_set)) stop("A meta-loci request needs a locus_set")
  structure(c(list(level = level, subset = subset, locus = locus, locus_set = locus_set, target = target),
              fields[!vapply(fields, is.null, logical(1))]), class = "rc_view_request")
}

#' @keywords internal
is_rc_view_request <- function(x) inherits(x, "rc_view_request")

#' URL-safe base64 of gzip-compressed text, and back
#' @keywords internal
rc_url_pack <- function(text) {
  b64 <- jsonlite::base64_enc(memCompress(charToRaw(enc2utf8(text)), "gzip"))
  gsub("=+$", "", chartr("+/", "-_", gsub("\n", "", b64)))
}

#' @keywords internal
rc_url_unpack <- function(x) {
  b64 <- chartr("-_", "+/", x)
  b64 <- paste0(b64, strrep("=", (4L - nchar(b64) %% 4L) %% 4L))
  rawToChar(memDecompress(jsonlite::base64_dec(b64), "gzip"))
}

#' Query parameters of a request
#'
#' The subset travels as packed JSON when the packed text is at most `max_subset_chars`, else
#' only its hash (`subset_hash`; the app resolves it from the session's subsets).
#' @param x rc_view_request
#' @param max_subset_chars integer
#' @return named character
#' @keywords internal
rc_view_request_to_query <- function(x, max_subset_chars = 4000L) {
  stopifnot(is_rc_view_request(x))
  q <- c(level = x$level)
  if (!is.null(x$target)) q["target"] <- x$target
  if (!is.null(x$locus)) q["locus"] <- x$locus$id
  for (f in rc_view_request_fields()) if (!is.null(x[[f]])) q[f] <- x[[f]]
  if (!is.null(x$locus_set)) {
    s <- x$locus_set
    if (identical(s$source, "upload")) {
      q["locus_set"] <- paste0("upload:", rc_url_pack(paste(s$regions, collapse = "\n")))
    } else q["locus_set"] <- paste(s$source, s$id, sep = ":")
    if (!is.null(s$anchor)) q["anchor"] <- s$anchor
  }
  if (!is.null(x$subset)) {
    packed <- rc_url_pack(rc_subset_to_json(x$subset))
    if (nchar(packed) <= max_subset_chars) q["subset"] <- packed else q["subset_hash"] <- x$subset$hash
  }
  q
}

#' Query string ("?level=...&...") of a request
#' @keywords internal
rc_view_request_url <- function(x, ...) {
  q <- rc_view_request_to_query(x, ...)
  paste0("?", paste(names(q), vapply(q, utils::URLencode, character(1), reserved = TRUE), sep = "=", collapse = "&"))
}

#' Read a request from parsed query parameters (shiny::parseQueryString / getQueryString)
#'
#' Old megabrowser URLs with `motif=<anchor>` become a meta-loci request on that stored motif
#' table. Invalid requests return NULL with a warning, so a bad link never breaks the app.
#' @param query named list of character
#' @param known_runs character, Runs of the collection (subset runs outside it are dropped)
#' @param subsets named list of rc_subset by hash (resolves `subset_hash`)
#' @return rc_view_request or NULL
#' @keywords internal
rc_view_request_from_query <- function(query, known_runs = NULL, subsets = list()) {
  get <- function(tag) {
    v <- query[[tag]]
    if (is.null(v) || !nzchar(v[1])) NULL else as.character(v[1])
  }
  tryCatch({
    subset <- if (!is.null(get("subset"))) {
      rc_subset_from_json(rc_url_unpack(get("subset")), known_runs)
    } else if (!is.null(get("subset_hash"))) subsets[[get("subset_hash")]] else NULL
    if (is.null(get("level")) && !is.null(get("motif"))) {
      rc_view_request("meta_loci", subset, locus_set = list(source = "stored", id = get("motif")))
    } else if (is.null(get("level"))) {
      NULL
    } else {
      locus_set <- NULL
      if (!is.null(get("locus_set"))) {
        parts <- regmatches(get("locus_set"), regexpr(":", get("locus_set")), invert = TRUE)[[1]]
        locus_set <- if (parts[1] == "upload") {
          list(source = "upload", id = "upload", regions = strsplit(rc_url_unpack(parts[2]), "\n", fixed = TRUE)[[1]])
        } else list(source = parts[1], id = parts[2])
        locus_set$anchor <- get("anchor")
      }
      rc_view_request(get("level"), subset, locus = get("locus"), locus_set = locus_set,
                      target = get("target") %||% if (identical(get("level"), "single_locus")) "megabrowser",
                      run = get("run"), study = get("study"), translon = get("translon"),
                      organism = get("organism"))
    }
  }, error = function(e) {
    warning("Ignoring invalid view request in URL: ", conditionMessage(e), call. = FALSE)
    NULL
  })
}

#' @export
print.rc_view_request <- function(x, ...) {
  cat("RiboCrypt view request: ", x$level, if (!is.null(x$target)) paste0(" (", x$target, ")"),
      if (!is.null(x$locus)) paste0(", locus ", x$locus$id),
      if (!is.null(x$locus_set)) paste0(", locus set ", x$locus_set$source, ":", x$locus_set$id),
      unlist(lapply(rc_view_request_fields(), function(f) if (!is.null(x[[f]])) paste0(", ", f, " ", x[[f]]))),
      ", subset ", if (is.null(x$subset)) "All" else x$subset$label, "\n", sep = "")
  invisible(x)
}
