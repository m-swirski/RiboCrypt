# rc_view_request: navigation between the app v2 levels. Any module returns one (reactive) to ask
# the app server to switch tab and prefill inputs: e.g. a library clicked in the megabrowser ->
# track browser, a locus row in meta-loci -> single-locus megabrowser with the same subset, the
# megabrowser's "meta-loci of this locus' set" -> meta-loci. Requests are serialisable in the URL;
# old megabrowser URLs that carry `motif=` are read as a meta-loci request.

#' Levels a request can target
#' @keywords internal
rc_view_levels <- function() c("single_locus", "meta_loci", "global", "translons", "qc", "data", "codon_atlas", "gene_card", "select",
                              "stop_atlas", "tis_atlas")

#' Single-value fields of a request that address a page directly (search box, share links)
#' @keywords internal
rc_view_request_fields <- function() c("run", "study", "translon", "organism")

#' View fields of the phase 3 URL grammar (SPECS 2.6): isoform (transcript when `locus` is a gene),
#' region ("start-end" in transcript coordinates, a highlight), tab (sub-tab of the page), from (level
#' the user came from: back-link)
#' @keywords internal
rc_view_request_view_fields <- function() c("isoform", "region", "tab", "from")

#' Page settings a share link carries (QA 2026-12-12: the link captures the effective view, not only
#' the page): Differential study / contrast / plot / measures (dstudy, dcontrast, dview, dmeasures; read
#' at start by differential_server()), its live contrast of selection groups (dsource = "groups", dref, dcmp, dwithin; read by
#' global_server()), Heatmap minimum reads per library (min_reads), Stop codons pause
#' scale (scale), Codon atlas ribosome site (site) and Species comparator (other_species, QA 2026-12-14 01), Gene card Best libraries Top N (top_n). Each is one
#' query key of the same name.
#' @keywords internal
#' QC Read lengths metric / grouping / sort / reads / quality filter (rl_value, rl_group, rl_sort, rl_reads, rl_quality).
#' Heatmap paper preset id (preset, e.g. fig6c_v1; QA7-F6-A) and Heatmap view overrides (hv, packed; 2026-12-13).
#' The settings of rc_link_schema() (app_link_state.R) are added at the end.
rc_view_request_setting_fields <- function() c("dstudy", "dcontrast", "dview", "dmeasures",
                                               "dsource", "dref", "dcmp", "dwithin", "min_reads", "scale", "site", "other_species", "top_n",
                                               "rl_value", "rl_group", "rl_sort", "rl_reads", "rl_quality", "preset", "hv",
                                               # link audit 2026-12-16: Translons table (translon_link_state.R), Ortholog
                                               # comparison (ov, packed)
                                               "tsearch", "tcols", "torder", "tside", "tsimple", "ov",
                                               rc_link_schema_keys())

#' Setting of a request (rc_view_request_setting_fields()), NULL when the request has none
#' @param r rc_view_request or NULL
#' @param key character(1)
#' @keywords internal
rc_view_request_setting <- function(r, key) {
  if (!is_rc_view_request(r)) return(NULL)
  v <- r$settings[[key]]
  if (is.character(v) && length(v) == 1L && !is.na(v) && nzchar(v)) v else NULL
}

#' Plot modes of Single locus (user-facing names) and the `target` they stand for
#' @return named character, mode -> target
#' @keywords internal
rc_view_modes <- function() c(tracks = "browser", heatmap = "megabrowser", ortholog = "ortholog")

#' Target of a `mode=` / `target=` URL value (mode is an alias of target; unknown values are returned as they are)
#' @param x character(1) or NULL
#' @keywords internal
rc_view_mode_target <- function(x) {
  if (is.null(x)) return(NULL)
  m <- rc_view_modes()
  if (tolower(x) %in% names(m)) unname(m[[tolower(x)]]) else x
}

#' Mode name of a target ("browser" -> "tracks")
#' @keywords internal
rc_view_target_mode <- function(target) {
  m <- rc_view_modes()
  if (is.null(target) || !target %in% m) return(NULL)
  names(m)[match(target, m)]
}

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
#' @param isoform,region,tab,from NULL or one string (rc_view_request_view_fields()): transcript of the
#' locus' gene; "start-end" highlight in transcript coordinates; sub-tab of the target page; level the
#' user came from (one of rc_view_levels(), shown as a back-link)
#' @param settings NULL or named list / character of page settings (names in
#' rc_view_request_setting_fields(); empty values are dropped)
#' @return object of class "rc_view_request"
#' @keywords internal
rc_view_request <- function(level, subset = NULL, locus = NULL, locus_set = NULL,
                            target = if (identical(level, "single_locus")) "megabrowser" else NULL,
                            run = NULL, study = NULL, translon = NULL, organism = NULL,
                            isoform = NULL, region = NULL, tab = NULL, from = NULL, settings = NULL) {
  level <- match.arg(level, rc_view_levels())
  settings <- rc_view_request_clean_settings(settings)
  fields <- list(run = run, study = study, translon = translon, organism = organism,
                 isoform = isoform, region = region, tab = tab, from = from)
  for (f in names(fields)) if (!is.null(fields[[f]]) && (!is.character(fields[[f]]) || length(fields[[f]]) != 1L ||
                                                       is.na(fields[[f]]) || !nzchar(fields[[f]]))) stop(f, " must be one non-empty string")
  if (!is.null(region) && !grepl("^[0-9]+-[0-9]+$", region)) stop("region must be '<start>-<end>'")
  if (!is.null(from) && !from %in% rc_view_levels()) stop("from must be one of ", paste(rc_view_levels(), collapse = ", "))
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
    target <- match.arg(rc_view_mode_target(target), c("megabrowser", "browser", "ortholog"))
  }
  if (level == "meta_loci" && is.null(locus_set)) stop("A meta-loci request needs a locus_set")
  structure(c(list(level = level, subset = subset, locus = locus, locus_set = locus_set, target = target),
              fields[!vapply(fields, is.null, logical(1))], if (length(settings)) list(settings = settings)),
            class = "rc_view_request")
}

#' Known, non-empty single-string settings of a request (named list, possibly empty)
#' @keywords internal
rc_view_request_clean_settings <- function(settings) {
  if (is.null(settings) || !length(settings)) return(list())
  settings <- as.list(settings)
  if (is.null(names(settings)) || any(!nzchar(names(settings)))) stop("settings must be named")
  unknown <- setdiff(names(settings), rc_view_request_setting_fields())
  if (length(unknown)) stop("Unknown view settings: ", paste(unknown, collapse = ", "))
  ok <- vapply(settings, function(v) length(v) == 1L && !is.na(v) && nzchar(as.character(v)), logical(1))
  lapply(settings[ok], as.character)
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
  rawToChar(rc_link_inflate(jsonlite::base64_dec(b64)))
}

#' Query parameters of a request
#'
#' The subset travels in `subset` (rc_link_subset_param(): JSON, compact or stored form), or, when it is longer than
#' `max_subset_chars` and not stored, as its hash only (`subset_hash`; the app resolves it from the session's subsets).
#' @param x rc_view_request
#' @param max_subset_chars integer
#' @param store logical, TRUE when a user copies the link: a larger subset may be written to the link store
#' @return named character
#' @keywords internal
rc_view_request_to_query <- function(x, max_subset_chars = rc_link_limits()[["link"]], store = FALSE) {
  stopifnot(is_rc_view_request(x))
  q <- c(level = x$level)
  if (!is.null(x$target)) q["target"] <- x$target
  if (!is.null(x$locus)) q["locus"] <- x$locus$id
  for (f in c(rc_view_request_fields(), rc_view_request_view_fields())) if (!is.null(x[[f]])) q[f] <- x[[f]]
  for (f in names(x$settings)) q[f] <- x$settings[[f]]
  if (!is.null(x$locus_set)) {
    s <- x$locus_set
    if (identical(s$source, "upload")) {
      q["locus_set"] <- paste0("upload:", rc_url_pack(paste(s$regions, collapse = "\n")))
    } else q["locus_set"] <- paste(s$source, s$id, sep = ":")
    if (!is.null(s$anchor)) q["anchor"] <- s$anchor
  }
  if (!is.null(x$subset)) {
    rest <- sum(nchar(names(q)) + 2L + nchar(vapply(q, utils::URLencode, character(1), reserved = TRUE, repeated = TRUE)))
    p <- rc_link_subset_param(x$subset, min(max_subset_chars, rc_link_limits()[["url"]] - rest), store)
    q[names(p)] <- p
  }
  q
}

#' Query string ("?level=...&...") of a request
#' @keywords internal
rc_view_request_url <- function(x, ...) {
  q <- rc_view_request_to_query(x, ...)
  paste0("?", paste(names(q), vapply(q, utils::URLencode, character(1), reserved = TRUE, repeated = TRUE), sep = "=", collapse = "&"))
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
      rc_link_subset_read(get("subset"), known_runs)
    } else if (!is.null(get("subset_hash"))) subsets[[get("subset_hash")]] else NULL
    # link audit 2026-12-16 (P1): a hash-only subset that this app cannot resolve is marked, so the page says the link's
    # selection was not restored instead of silently showing all libraries
    unresolved <- if (is.null(subset) && !is.null(get("subset_hash")) && is.null(get("subset"))) get("subset_hash")
    if (is.null(subset) && !is.null(get("subset"))) unresolved <- get("subset")  # stored selection that is gone
    mark <- function(r) { if (!is.null(r) && !is.null(unresolved)) attr(r, "subset_unresolved") <- unresolved; r }
    mark(if (is.null(get("level")) && !is.null(get("motif"))) {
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
      # Old links to the removed Select > Browse sub-page (?level=select&tab=Browse, &view=browser):
      # Single locus > Tracks with the locus when the link has one, else Tracks with the selection only
      level <- get("level")
      tab <- get("tab")
      if (identical(level, "select") && (rc_is_legacy_browse_tab(tab) || rc_is_legacy_browse_tab(get("view")))) {
        if (!is.null(get("locus"))) {
          level <- "single_locus"
          query[["target"]] <- "browser"
          query[["mode"]] <- NULL
          tab <- NULL
        } else tab <- "browser"
      }
      # mode=tracks|heatmap|ortholog is the user-facing alias of target=browser|megabrowser|ortholog
      rc_view_request(level, subset, locus = get("locus"), locus_set = locus_set,
                      target = get("mode") %||% get("target") %||% if (identical(level, "single_locus")) "megabrowser",
                      run = get("run"), study = get("study"), translon = get("translon"),
                      organism = get("organism"), isoform = get("isoform"), region = get("region"),
                      tab = tab, from = get("from"),
                      settings = Filter(Negate(is.null), stats::setNames(lapply(rc_view_request_setting_fields(), get),
                                                                         rc_view_request_setting_fields())))
    })
  }, error = function(e) {
    warning("Ignoring invalid view request in URL: ", conditionMessage(e), call. = FALSE)
    NULL
  })
}

#' Notice of a link whose library selection could not be restored (hash-only or expired stored subset)
#' @param r rc_view_request or NULL
#' @return character(1) or NULL
#' @keywords internal
rc_view_request_subset_notice <- function(r) {
  h <- attr(r, "subset_unresolved")
  if (is.null(h)) return(NULL)
  if (startsWith(h, "s1.")) return(paste(
    "The library selection of this link was stored on the server and is not there any more (not opened for a long time, or",
    "removed), so it could not be restored: the page shows all libraries of the collection, not the link's selection.",
    "Ask the sender for a new link."))
  paste("This link's library selection was too large to travel in the link and is not stored on this server, so it",
        "could not be restored: the page shows all libraries of the collection, not the link's selection.")
}

#' @export
print.rc_view_request <- function(x, ...) {
  cat("RiboCrypt view request: ", x$level, if (!is.null(x$target)) paste0(" (", x$target, ")"),
      if (!is.null(x$locus)) paste0(", locus ", x$locus$id),
      if (!is.null(x$locus_set)) paste0(", locus set ", x$locus_set$source, ":", x$locus_set$id),
      unlist(lapply(c(rc_view_request_fields(), rc_view_request_view_fields()), function(f) if (!is.null(x[[f]])) paste0(", ", f, " ", x[[f]]))),
      unlist(lapply(names(x$settings), function(f) paste0(", ", f, " ", x$settings[[f]]))),
      ", subset ", if (is.null(x$subset)) "All" else x$subset$label, "\n", sep = "")
  invisible(x)
}

#' Locus of a request for the pages: with `isoform`, the transcript is the locus the page opens
#' (pages resolve transcript ids; the gene stays in `locus$gene`)
#' @param r rc_view_request
#' @return rc_view_request
#' @keywords internal
rc_view_request_resolve_isoform <- function(r) {
  if (!is_rc_view_request(r) || is.null(r$isoform) || is.null(r$locus)) return(r)
  if (!identical(r$locus$id, r$isoform)) r$locus <- list(id = r$isoform, gene = r$locus$gene %||% r$locus$id)
  r
}

#' Sub-tab inputs of the pages, by level (`tab=` of the URL grammar selects one of their tabs)
#' @return named character, level -> tabset input id
#' @keywords internal
rc_view_subtab_inputs <- function() {
  c(global = "global-tabs", qc = "qc-tabs", meta_loci = "metalocus-tabs", translons = "predicted_translons-view",
    gene_card = "gene_card-view")
}

#' Select the sub-tab a request names (`tab=`)
#' @param r rc_view_request
#' @param session root shiny session
#' @return the tabset input id (invisible) or NULL when the request names no tab / the level has no tabs
#' @keywords internal
rc_view_request_apply_tab <- function(r, session = shiny::getDefaultReactiveDomain()) {
  if (!is_rc_view_request(r) || is.null(r$tab)) return(invisible(NULL))
  id <- rc_view_subtab_inputs()[r$level]
  if (is.na(id)) return(invisible(NULL))
  tryCatch(shiny::updateTabsetPanel(session, unname(id), selected = r$tab), error = function(e) NULL)
  invisible(unname(id))
}

#' Collection named in a URL as `org=<Genus species>` (alias of collection=all_samples-<Genus_species>)
#' @param query named list
#' @param collections character, collection names
#' @return character(1) or NULL
#' @keywords internal
rc_url_org_collection <- function(query, collections) {
  x <- query[["org"]]
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) return(NULL)
  cand <- paste0("all_samples-", gsub("[ +]", "_", trimws(x)))
  hit <- match(tolower(cand), tolower(collections))
  if (is.na(hit)) NULL else collections[hit]
}

#' Send a view request from a module's reactiveVal, also when it equals the previous one
#'
#' A reactiveVal ignores a value identical to the one it holds, so a second click that hands off the same view (the
#' same Heatmap set to Meta-loci after going back; daily QA 2026-12-14 D1) changed nothing and never navigated. Setting
#' NULL first invalidates the readers; they run once, after the observer, and read the request.
#' @param rv shiny::reactiveVal holding rc_view_request or NULL
#' @param r rc_view_request
#' @return r, invisibly
#' @keywords internal
rc_emit_view_request <- function(rv, r) {
  rv(NULL)
  rv(r)
  invisible(r)
}
