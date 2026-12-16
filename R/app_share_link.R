# "Copy link" for the app v2 levels: the current rc_view_request (level, locus / locus set, target,
# page fields such as run / study / translon) plus the active subset recipe and the collection are
# written to a URL query; opening the URL restores the view through rc_view_request_from_url() at
# app start. The same format is used by the tutorial links (relative, "?level=...", so they work on
# any host). Format:
#   ?level=<single_locus|meta_loci|global|translons|qc|data|select>
#    [&target=browser|megabrowser|ortholog | &mode=tracks|heatmap|ortholog (alias, read only)]
#    [&locus=<transcript / gene>] [&isoform=<transcript>] [&region=<start>-<end>]
#    [&locus_set=<source>:<id>] [&anchor=start|stop]
#    [&run=<Run>] [&study=<accession>] [&translon=<id>] [&organism=<Genus species>]
#    [&tab=<page sub-tab>] [&from=<level the user came from>]
#    [&subset=<gzip+base64url rc_subset JSON> | &subset_hash=<hash> | &scope=all (result link without a subset)]
#    [&collection=<experiment name> | &org=<Genus species> (alias, read only)]
# Old forms that keep working (tests in test_app_share_link.R): "?level=...&target=...", "#MegaBrowser?motif=",
# old tab hashes (rc_legacy_tab_redirects()), "#Observatory?explorer_recipe=", "#Observatory?obs_state=",
# and the classic browser API "?dff=&gene=&tx=&go=" (check_url_for_basic_parameters()).

#' Query parameters of a share link
#'
#' @param request rc_view_request
#' @param collection character, name of the active collection (e.g. "all_samples-Homo_sapiens") or NULL
#' @param max_subset_chars integer, larger packed subsets travel as their hash only
#' @param explicit_scope logical, TRUE for result permalinks (Copy link, CSV "# view", methods): a view
#'  without a subset gets `scope=all`, so opening it never applies the recipient's saved selection
#'  (QA round 3, 01). Address-bar URLs keep FALSE: an ordinary entry may resume the last selection.
#' @return named character
#' @keywords internal
app_share_link_query <- function(request, collection = NULL, max_subset_chars = 4000L, explicit_scope = FALSE) {
  q <- rc_view_request_to_query(request, max_subset_chars = max_subset_chars)
  if (isTRUE(explicit_scope) && !any(c("subset", "subset_hash") %in% names(q))) q["scope"] <- "all"
  if (length(collection) == 1L && !is.na(collection) && nzchar(collection)) q["collection"] <- collection
  q
}

#' Share link of a view
#'
#' @inheritParams app_share_link_query
#' @param base character, URL before the query ("" = relative link, as in the tutorial)
#' @return character URL
#' @keywords internal
app_share_link_url <- function(request, base = "", collection = NULL, max_subset_chars = 4000L, explicit_scope = FALSE) {
  q <- app_share_link_query(request, collection, max_subset_chars, explicit_scope = explicit_scope)
  paste0(sub("[?#].*$", "", base), "?",
         paste(names(q), vapply(q, utils::URLencode, character(1), reserved = TRUE, repeated = TRUE), sep = "=", collapse = "&"))
}

#' Read a share link
#'
#' @param url character, a full or relative URL ("?level=..."), query in the search part or in the
#'  hash ("#tab?level=...")
#' @param known_runs character or NULL, Runs of the collection (subset runs outside it are dropped)
#' @return list(request = rc_view_request or NULL, collection = character or NULL)
#' @keywords internal
app_share_link_parse <- function(url, known_runs = NULL) {
  url <- as.character(url)[1]
  hash <- if (grepl("#", url, fixed = TRUE)) sub("^[^#]*", "", url) else NULL
  search <- sub("#.*$", "", url)
  query <- if (grepl("?", search, fixed = TRUE)) shiny::parseQueryString(sub("^[^?]*\\?", "", search)) else list()
  if (!is.null(hash) && grepl("?", hash, fixed = TRUE)) {
    from_hash <- shiny::parseQueryString(sub("^[^?]*\\?", "", hash))
    query[names(from_hash)] <- from_hash
  }
  collection <- query$collection
  list(request = rc_view_request_from_url(query, NULL, known_runs),
       collection = if (length(collection) && nzchar(collection[1])) collection[1] else NULL)
}

#' "Copy link" button
#' @param id module id
#' @param label character
#' @keywords internal
app_share_link_ui <- function(id, label = "Copy link") {
  ns <- shiny::NS(id)
  tags$div(class = "rc-share-link d-inline-block",
           clipboard_copy_handler(),
           shiny::actionButton(ns("copy"), label, icon = shiny::icon("link"),
                               class = "btn btn-outline-primary btn-sm",
                               title = "Copy a link that reopens this view (level, locus and subset)"),
           shiny::uiOutput(ns("link"), inline = TRUE))
}

#' "Copy link" server
#'
#' @param id module id
#' @param request reactive returning the view to share (rc_view_request) or NULL
#' @param collection reactive returning the active collection (ORFik experiment or its name) or NULL
#' @param url NULL, or a reactive returning the finished link (pages whose state is not an
#'  rc_view_request, e.g. the classic track browser: "?dff=&gene=&tx=&library=&go=TRUE#browser")
#' @param note NULL, or a reactive returning a message shown with every copy (e.g. which parts of
#'  the view the link does not carry); NULL / "" shows nothing
#' @return reactive with the last copied URL (NULL before the first click)
#' @keywords internal
app_share_link_server <- function(id, request = shiny::reactive(NULL), collection = shiny::reactive(NULL),
                                  url = NULL, note = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    last <- shiny::reactiveVal(NULL)
    preview <- shiny::reactiveVal(NULL)
    # QA round 3, 05: the visible link belongs to the view it was copied from; a new view (tab, run, site) removes it
    # at once, so a stale link of the previous view is never shown next to the current one
    copied_for <- NULL
    if (is.null(url)) shiny::observeEvent(request(), {
      if (!is.null(last()) && !identical(request(), copied_for)) last(NULL)
    }, ignoreNULL = FALSE)
    shiny::observeEvent(input$copy, {
      if (!is.null(url)) {
        url <- tryCatch(url(), error = function(e) NULL)
        if (!(is.character(url) && length(url) == 1L && nzchar(url))) {
          shiny::showNotification("Nothing to share yet: open a view first.", type = "warning", duration = 3)
          return()
        }
      } else {
      r <- request()
      if (!is_rc_view_request(r)) {
        shiny::showNotification("Nothing to share yet: open a view first.", type = "warning", duration = 3)
        return()
      }
      col <- collection()
      if (!is.null(col) && !is.character(col)) col <- name(col)
      url <- app_share_link_url(r, base = getHostFromURL(session), collection = col, explicit_scope = TRUE)
      copied_for <<- r
      preview(tryCatch(rc_share_preview(r), error = function(e) NULL))
      # link audit 2026-12-16 (P1): a selection too large for the link travels as its hash only, which no fresh visitor
      # can resolve: say so at copy time
      if (grepl("[?&]subset_hash=", url)) shiny::showNotification(paste(
        "This selection is too large for a link: the link carries only its fingerprint, and a recipient opens all",
        "libraries instead. Share the selection's library list (Select > export) with the link."), type = "warning", duration = 12)
      }
      last(url)
      msg <- if (!is.null(note)) tryCatch(note(), error = function(e) NULL)
      if (is.character(msg) && length(msg) == 1L && nzchar(msg)) {
        shiny::showNotification(msg, type = "warning", duration = 8)
      }
      session$sendCustomMessage("ribocrypt-copy-url",
                                list(text = url, resultInputId = session$ns("copy_result")))
    })
    shiny::observeEvent(input$copy_result, {
      ok <- isTRUE(input$copy_result$ok)
      p <- shiny::isolate(preview())
      shiny::showNotification(if (ok) paste0("Link copied", if (length(p) && nzchar(p)) paste0(": ", p)) else
                                "Copy blocked by the browser: select the link next to the button",
                              type = if (ok) "message" else "warning", duration = 3)
    })
    # The link stays visible (selectable) for browsers that block the clipboard (phones, http).
    output$link <- shiny::renderUI({
      shiny::req(last())
      tags$input(type = "text", readonly = NA, value = last(), title = shiny::isolate(preview()) %||% "",
                 class = "form-control form-control-sm d-inline-block ms-1",
                 style = "width:16em; font-size:11px;", onclick = "this.select();", `aria-label` = "Share link")
    })
    last
  })
}

#' Short preview of what a share link reopens (link audit 2026-12-16, item 4)
#'
#' E.g. "Heatmap · ENST00000674920 · 16 libraries · 2 groups · genomic, introns collapsed". Shown with "Link copied"
#' and as the tooltip of the link field, so the copier sees what the recipient gets.
#' @param r rc_view_request
#' @return character(1) or NULL
#' @keywords internal
rc_share_preview <- function(r) {
  if (!is_rc_view_request(r)) return(NULL)
  fmt <- function(n) format(n, big.mark = ",")
  page <- if (identical(r$level, "single_locus")) c(megabrowser = "Heatmap", browser = "Tracks", ortholog = "Orthologs")[[r$target]] else
    c(meta_loci = "Meta-loci", global = "Global", translons = "Translons", qc = "QC", data = "Studies", codon_atlas = "Codon atlas",
      gene_card = "Gene card", select = "Select", stop_atlas = "Stop codons", tis_atlas = "Start codons", census = "Atlas in numbers")[[r$level]]
  parts <- c(page, r$organism, r$locus$id, if (!is.null(r$locus_set)) paste0(r$locus_set$source, ":", r$locus_set$id %||% ""),
             r$study, r$run, r$translon, r$tab)
  if (!is.null(r$subset)) {
    g <- rc_subset_group_names(r$subset)
    parts <- c(parts, paste(fmt(length(unique(rc_subset_runs(r$subset)))), "libraries"),
               paste(length(g), if (length(g) == 1L) "group" else "groups"))
  } else if (!is.null(attr(r, "subset_unresolved"))) parts <- c(parts, "selection not restorable")
  st <- r$settings
  if (identical(r$target, "megabrowser")) {
    d <- tryCatch(megabrowser_link_decode(r), error = function(e) NULL)
    if (!is.null(d)) {
      s <- d$settings
      parts <- c(parts, paste(c(if (isTRUE(s$viewMode)) "genomic" else "transcript",
                                if (isTRUE(s$collapsed_introns)) "introns collapsed",
                                if (isTRUE(s$collapsed_clusters)) "clusters collapsed"), collapse = ", "))
    }
    if (!is.null(st$preset)) parts <- c(parts, paste("preset", st$preset))
  }
  if (identical(r$target, "ortholog")) {
    w <- tryCatch(ortholog_link_decode(r), error = function(e) NULL)
    if (!is.null(w)) parts <- c(parts, if (length(w$targets)) paste("vs", paste(w$targets, collapse = ", ")) else "no comparators")
  }
  if (!is.null(st$tsearch)) parts <- c(parts, sprintf("search \"%s\"", st$tsearch))
  if (!is.null(st$torder)) parts <- c(parts, paste("sorted", st$torder))
  if (!is.null(st$census_by)) parts <- c(parts, paste("by", tolower(st$census_by)))
  if (!is.null(st$ml_window)) parts <- c(parts, paste("window", st$ml_window))
  parts <- parts[!is.na(parts) & nzchar(parts)]
  paste(parts, collapse = " · ")
}
