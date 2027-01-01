# App v2 wiring: one shared rc_subset for the three levels, the level chooser and rc_view_request
# navigation between tabs (PLAN.md, 2026-12-01). The app server keeps the state in
# rc_app_v2_state(); modules only read `subset` and return `subset_out` / `view_request`.

#' Navbar tab values of the app v2 levels (existing tab values are kept for old URLs)
#' @keywords internal
rc_level_tabs <- function() c(single_locus = "MegaBrowser", meta_loci = "metalocus", global = "global",
                              translons = "Predicted Translons", qc = "qc", data = "Studies",
                              codon_atlas = "codon_atlas", gene_card = "gene_card", select = "Observatory",
                              stop_atlas = "stop_atlas", tis_atlas = "tis_atlas")

#' Navbar tab opened by the level chooser of Select ("Single locus", "Meta-loci", ...)
#'
#' "Single locus" opens Tracks (one track per selection group; Håkon 2026-12-03), the other levels their tab.
#' @param level character(1), a name of rc_level_tabs()
#' @keywords internal
rc_level_chooser_tab <- function(level) {
  if (identical(level, "single_locus")) return("browser")
  rc_level_tabs()[[level]]
}

#' Navbar tab of a view request
#' @param r rc_view_request
#' @return character tab value
#' @keywords internal
rc_view_request_tab <- function(r) {
  stopifnot(is_rc_view_request(r))
  # Single locus > Tracks is the one track browser (the Select > Browse sub-page is removed, 2026-12-03)
  if (identical(r$level, "single_locus") && identical(r$target, "browser")) return("browser")
  if (identical(r$level, "single_locus") && identical(r$target, "ortholog")) return("ortholog")
  if (identical(r$level, "data") && !is.null(r$run) && is.null(r$study)) return("Samples")
  if (identical(r$level, "select")) return(if (rc_is_legacy_browse_tab(r$tab)) "browser" else "Observatory")
  rc_level_tabs()[[r$level]]
}

#' Is a `tab=` value of a Select request the removed Browse sub-page ("Browse", "browser", "tracks")
#' @param tab character(1) or NULL
#' @keywords internal
rc_is_legacy_browse_tab <- function(tab) {
  is.character(tab) && length(tab) == 1L && !is.na(tab) && tolower(tab) %in% c("browse", "browser", "tracks")
}

#' Old tab values / hashes and where they go now (app v2 phase 2 removals)
#'
#' Pages that were removed or replaced keep working as links: the old navbar value (also as a URL
#' hash, e.g. "#SRA search") opens the page that replaced it. Applied by reactive_url() to the hash
#' at start and on every hash change. Unchanged tab values ("browser", "MegaBrowser",
#' "Predicted Translons", "Samples", "Studies", "tutorial", ...) are not listed.
#' @return named character, old value -> new tab value
#' @keywords internal
rc_legacy_tab_redirects <- function() {
  c(`SRA search` = "Studies", sra_search = "Studies",
    UMAP = "Observatory", umap = "Observatory",
    `FastQ report` = "qc", FastQ_report = "qc", fastq = "qc",
    `Frame bias` = "qc", quality = "qc", QC = "qc",
    `QC / metadata` = "Studies", metadata = "Studies", Metadata = "Studies",
    Translons = "Predicted Translons", predicted_translons = "Predicted Translons",
    `Differential expression` = "global", DEG = "global",
    Tutorial = "tutorial", Select = "Observatory", Home = "home",
    # phase 3: the per-experiment codon page is replaced by the Codon atlas
    `Codon dwell time` = "codon_atlas", codon = "codon_atlas", Codon = "codon_atlas", `Codon atlas` = "codon_atlas",
    # phase 4: Motif metaplot (single experiment) removed -> Meta-loci; Showcase is a section of the Tutorial;
    # "locus" (single-locus page in the design) -> its first mode
    `Motif metaplot` = "metalocus", motif_metaplot = "metalocus", heatmap_motif = "metalocus",
    showcase = "tutorial", Showcase = "tutorial", locus = "browser", `Single locus` = "browser")
}

#' Redirect an old tab value (rc_legacy_tab_redirects()); other values are returned unchanged
#' @param tab character(1) or NULL
#' @return character(1) or NULL
#' @keywords internal
rc_legacy_tab <- function(tab) {
  if (!is.character(tab) || length(tab) != 1L || is.na(tab)) return(tab)
  map <- rc_legacy_tab_redirects()
  if (tab %in% names(map)) unname(map[[tab]]) else tab
}

#' Collection named in the URL (`collection=`, share links), if it is one of the app's collections
#' @param query named list (shiny::getQueryString())
#' @param collections character, collection names (all_exp_meta$name)
#' @return character(1) or NULL
#' @keywords internal
rc_url_collection <- function(query, collections) {
  x <- query[["collection"]]
  if (is.character(x) && length(x) == 1L && x %in% collections) x else rc_url_org_collection(query, collections)
}

#' Read a view request from the page URL
#'
#' Looks at the query string and at the query part of the hash ("#MegaBrowser?motif=TIS"), so old
#' megabrowser links with a motif open the Meta-loci page. Other URLs give NULL.
#' @param query named list (shiny::getQueryString())
#' @param hash character, session$clientData$url_hash
#' @param known_runs character or NULL
#' @return rc_view_request or NULL
#' @keywords internal
rc_view_request_from_url <- function(query = list(), hash = NULL, known_runs = NULL) {
  q <- rc_url_query_with_hash(query, hash)
  if (is.null(q$level) && is.null(q$motif)) return(NULL)
  rc_view_request_from_query(q, known_runs)
}

#' Query of the page URL with the query part of the hash ("#tab?level=...") merged in (hash wins)
#' @keywords internal
rc_url_query_with_hash <- function(query = list(), hash = NULL) {
  q <- as.list(query)
  if (is.character(hash) && length(hash) == 1L && grepl("?", hash, fixed = TRUE)) {
    from_hash <- shiny::parseQueryString(sub("^[^?]*\\?", "", hash))
    q[names(from_hash)] <- from_hash
  }
  q
}

#' Page of a `level=` link that names no complete request
#'
#' A level link without the fields its request needs (e.g. `?level=single_locus&target=megabrowser`
#' without `locus=`) still opens the level's page, which then draws its default view (default gene),
#' instead of leaving the app on Home. Used only when rc_view_request_from_url() gives NULL.
#' @param query named list (shiny::getQueryString()); hash character or NULL
#' @return list(tab = navbar value, subtab = list(id, selected) or NULL) or NULL (no / unknown level)
#' @keywords internal
rc_url_level_fallback <- function(query = list(), hash = NULL) {
  q <- rc_url_query_with_hash(query, hash)
  one <- function(x) if (is.character(x) && length(x) >= 1L && !is.na(x[1]) && nzchar(x[1])) x[1] else NULL
  level <- one(q$level)
  if (is.null(level) || !level %in% names(rc_level_tabs())) return(NULL)
  tab <- if (identical(level, "single_locus")) {
    target <- rc_view_mode_target(one(q$mode) %||% one(q$target) %||% "megabrowser")
    switch(target, browser = "browser", ortholog = "ortholog", "MegaBrowser")
  } else if (identical(level, "select") && rc_is_legacy_browse_tab(one(q$tab))) "browser" else rc_level_tabs()[[level]]
  sub_id <- rc_view_subtab_inputs()[level]
  subtab <- if (!is.null(one(q$tab)) && !is.na(sub_id)) list(id = unname(sub_id), selected = one(q$tab))
  list(tab = tab, subtab = subtab)
}

#' Shared app v2 state (one per session)
#'
#' subset: active rc_subset of all levels (NULL = all libraries); collection: ORFik experiment of the
#' active collection; subset_back: subsets sent back to the selector; clusters: megabrowser k-means
#' clusters offered to the selector; request: last rc_view_request; metrics: per-library metrics
#' sent to the Global level; collection_request: list(name, n) asking the Observatory to open a
#' collection and draw its UMAP (Home species click, `collection=` in the URL); views: current view
#' (rc_view_request) of modules that return `current_view`, by level (share links).
#' @keywords internal
rc_app_v2_state <- function() {
  list(subset = shiny::reactiveVal(NULL), collection = shiny::reactiveVal(NULL),
       subset_back = shiny::reactiveVal(NULL), clusters = shiny::reactiveVal(NULL),
       request = shiny::reactiveVal(NULL), metrics = shiny::reactiveVal(NULL),
       collection_request = shiny::reactiveVal(NULL), views = shiny::reactiveValues(),
       gene = shiny::reactiveVal(NULL),  # gene: NULL or list(id, label, input), rc_context_bar.R
       species = shiny::reactiveVal(NULL),  # species: organism shared by all pages (species_pairing.R)
       species_pending = new.env(),  # species_pending$collection / $tracks: list(org, time) of follower switches in flight
       tracks_subset = shiny::reactiveVal(NULL),  # QA-05/06/07: subset Single locus > Tracks draws (context bar)
       origin = shiny::reactiveVal(NULL))  # origin: NULL or list(tab, label): page a jump came from (rc_back_link.R)
}

#' Apply a view request: share its subset, remember it for the target module and switch tab
#' @param state rc_app_v2_state()
#' @param r rc_view_request or NULL
#' @param session shiny session
#' @keywords internal
rc_apply_view_request <- function(state, r, session = shiny::getDefaultReactiveDomain()) {
  if (!is_rc_view_request(r)) return(invisible(NULL))
  r <- rc_view_request_resolve_isoform(r)  # phase 3 T5: isoform= names the transcript the page opens
  # A track-browser request carries a one-off subset (the clicked library); it does not replace the
  # active subset of the levels.
  if (!is.null(r$subset) && !identical(r$target, "browser")) {
    state$subset(r$subset)
    state$subset_back(r$subset)
  }
  # a QC request for a library of another organism (search box) opens that organism's collection
  switched_from <- NULL
  if (identical(r$level, "qc") && !is.null(r$organism)) {
    active <- tryCatch(as.character(BiocGenerics::organism(shiny::isolate(state$collection()))), error = function(e) NULL)
    if (!identical(active, r$organism) && !is.null(state$collection_request)) {
      switched_from <- active
      # the shared species moves at once (header, Tracks) and marks the collection switch as in flight, so a
      # late event of the old species (a held or still loading collection) cannot undo it (QA 2026-12-12 #03)
      if (!is.null(state$species)) rc_species_set(state, r$organism, pending_collection = TRUE)
      n <- (shiny::isolate(state$collection_request())$n %||% 0L) + 1L
      state$collection_request(list(name = paste0("all_samples-", gsub(" ", "_", r$organism)), n = n))
    }
  }
  rc_back_link_note(state, r, session, switched_from = switched_from)  # phase 3 T6: remember the page the jump came from
  state$request(r)
  rc_history_note_request(state, r, session)  # phase 3 T3/T5: the address bar holds the view's link
  rc_switch_tab(session, rc_view_request_tab(r))
  rc_view_request_apply_tab(r, session)  # phase 3 T5: tab= selects the page's sub-tab
  invisible(r)
}

#' Switch the navbar tab
#' @keywords internal
rc_switch_tab <- function(session, tab) shiny::updateNavbarPage(session, "navbarID", selected = tab)

#' Connect a module's outputs (subset_out, view_request, metrics_out) to the shared state
#' @param state rc_app_v2_state()
#' @param out list returned by a level module
#' @param subset_to "subset_back" (activated in the selector) or "clusters" (offered as a source)
#' @param level character or NULL, key in state$views for the module's `current_view` (share links)
#' @keywords internal
rc_connect_level <- function(state, out, subset_to = "subset_back",
                             session = shiny::getDefaultReactiveDomain(), level = NULL) {
  if (is.null(out)) return(invisible(NULL))
  if (!is.null(level) && shiny::is.reactive(out$current_view) && !is.null(state$views))
    shiny::observe(state$views[[level]] <- out$current_view())
  if (shiny::is.reactive(out$subset_out)) shiny::observe({
    x <- out$subset_out()
    if (identical(subset_to, "clusters")) { state$clusters(x); return() }
    if (is.null(x)) return()
    state$subset_back(x)  # the selector shows the "Subset replaced" notification (rc_subset_replaced_text)
  })
  if (shiny::is.reactive(out$view_request)) shiny::observe({
    r <- out$view_request()
    if (!is.null(r)) rc_apply_view_request(state, r, session)
  })
  if (shiny::is.reactive(out$metrics_out)) shiny::observe(state$metrics(out$metrics_out()))
  invisible(NULL)
}

#' Is a user agent a phone or tablet (Android|iPhone|iPad|iPod; the one phone rule of the app)
#' @param user_agent character or NULL
#' @return logical(1)
#' @keywords internal
rc_is_cellphone_ua <- function(user_agent) {
  isTRUE(grepl("Android|iPhone|iPad|iPod", paste(as.character(user_agent), collapse = " "), ignore.case = TRUE))
}

#' Is the session's user agent (HTTP request header) a phone or tablet
#' @param session shiny session
#' @keywords internal
rc_session_is_cellphone <- function(session) rc_is_cellphone_ua(session$request$HTTP_USER_AGENT)

#' Ask the Observatory (Select) to open a collection and show its UMAP
#' @param state rc_app_v2_state()
#' @param collection character(1) collection name (all_samples-<Organism>)
#' @param session shiny session
#' @param switch_tab logical, FALSE: open the collection without leaving the current page (species pairing)
#' @keywords internal
rc_request_collection <- function(state, collection, session = shiny::getDefaultReactiveDomain(), switch_tab = TRUE) {
  n <- (shiny::isolate(state$collection_request())$n %||% 0L) + 1L
  state$collection_request(list(name = collection, n = n))
  if (switch_tab) rc_switch_tab(session, "Observatory")
  invisible(collection)
}

#' data.table threads of the app process (`options(RiboCrypt.dt_threads)`)
#'
#' Applied once when the app is built (data.table::setDTthreads, process-wide). data.table's own default is half
#' the cores (24 on a 48-core server). Measured in an app process on a 48-core server under load ~29/48
#' (2026-12-10): human ATF4-region heatmap (6761 libraries, caches cleared, 3 rounds) 1 thread 2.97 s,
#' 2: 3.09 s, 4: 3.29 s, 8: 4.30 s (one 9.0 s), 24: 3.70 s (2.9-10.9 s); gene-index sort 0.11 s at 1-2 threads vs
#' 0.30 s at 24; Tracks / gene card / species switch within noise. Default 2: as fast as 1 on this host, keeps
#' some parallel sorting where cores are free, and avoids the stalls of 24 OpenMP threads on a shared host.
#' NULL / NA / 0 leaves data.table's setting untouched. The live container may have other cores and load.
#' @param n integer threads, default `getOption("RiboCrypt.dt_threads", 2)`
#' @return invisibly the thread count now in use, or NULL when untouched
#' @keywords internal
rc_dt_threads_setup <- function(n = getOption("RiboCrypt.dt_threads", rc_dt_threads_default())) {
  n <- suppressWarnings(as.integer(n))
  if (length(n) != 1L || is.na(n) || n <= 0L) return(invisible(NULL))
  data.table::setDTthreads(n)
  invisible(data.table::getDTthreads())
}

#' Default data.table thread count of the app process (see rc_dt_threads_setup())
#' @keywords internal
rc_dt_threads_default <- function() RC_DT_THREADS_DEFAULT

RC_DT_THREADS_DEFAULT <- 2L

#' App-level Shiny cache for bindCache (shared by sessions)
#'
#' Size from `options(RiboCrypt.app_cache_mb)` (default 1024 MB). Shiny's 200 MB default evicted the
#' megabrowser table (~48 MB, several keys) and heatmap of one human gene, so warm sessions recomputed
#' them (SPEED_PHASE2.md: ATF4 heatmap, second session 5.6 s -> 1.5 s with 1 GB).
#' @keywords internal
rc_app_cache_setup <- function(mb = getOption("RiboCrypt.app_cache_mb", 1024)) {
  mb <- suppressWarnings(as.numeric(mb))
  if (length(mb) != 1L || is.na(mb) || mb <= 0) return(invisible(NULL))
  shiny::shinyOptions(cache = cachem::cache_mem(max_size = mb * 1024^2))
  invisible(mb)
}

#' Add a "Copy link" button (app_share_link_ui) at the top of a level's tab
#' @param tab tabPanel / nav_panel of a level
#' @param id share link module id
#' @return the tab with the button in its first row
#' @keywords internal
rc_with_share_link <- function(tab, id, label = "Copy link") {
  # phase 3 T8: "?" of the page next to "Copy link" (popover with the tutorial section; rc_onboarding.R)
  help <- rc_help_sections()[id]
  btn <- shiny::div(class = "rc-share-row", style = "display:flex; justify-content:flex-end; align-items:center; margin:4px 0;",
                    app_share_link_ui(id, label = label), if (!is.na(help)) rc_help_button(unname(help)))
  tab$children <- c(list(btn), tab$children)
  tab
}

#' Locus set of the Meta-loci inputs as an rc_view_request locus_set (NULL for uploads)
#' @param source,motif,class,codons,anchor input values of the meta-loci module
#' @keywords internal
rc_metalocus_input_locus_set <- function(source, motif = NULL, class = NULL, codons = NULL, anchor = NULL) {
  ok <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  id <- switch(source %||% "", stored = motif, annotation = class, codon = codons, NULL)
  if (!ok(id)) return(NULL)
  s <- list(source = source, id = id)
  if (source %in% c("annotation", "codon") && ok(anchor)) s$anchor <- anchor
  s
}

#' Share-link settings of the Meta-loci page (link audit 2026-12-16, 1b)
#'
#' The schema settings (rc_link_capture("meta_loci")); group A / B only while they are a comparison (two groups chosen),
#' the maximum loci only for on-demand locus sets (stored tables read every locus).
#' @param input app input (or named list)
#' @keywords internal
rc_metalocus_share_settings <- function(input) {
  out <- rc_link_capture("meta_loci", input)
  if (identical(input[["metalocus-source"]], "stored")) out$ml_max <- NULL
  out
}

#' Share-link settings of the Differential tab
#'
#' Live contrasts of selection groups carry the source and the pair (nightly QA 2026-12-31: their link opened the
#' study contrasts instead); the groups themselves are the subset of the link.
#' @param source,study,contrast,view,mx,my,mz input values of differential_server()
#' @param ref,cmp,within input values of global_server(): reference group, comparison group, within study
#' @return named list (dstudy, dcontrast, dview, dmeasures; groups: dsource, dref, dcmp, dwithin, dview, dmeasures), empty
#' for other sources (the private atlas is never named in a link)
#' @keywords internal
rc_differential_share_settings <- function(source, study, contrast, view = NULL, mx = NULL, my = NULL, mz = NULL,
                                           ref = NULL, cmp = NULL, within = NULL) {
  ok <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  source <- source %||% "study"
  groups <- identical(source, "groups")
  if (!groups && (!identical(source, "study") || !ok(study))) return(list())
  view <- if (ok(view)) view else NULL
  m <- switch(view %||% "volcano", `2d` = list(mx, my), `3d` = list(mx, my, mz), list(mx))
  m <- unlist(Filter(ok, m))
  s <- if (groups) list(dsource = "groups", dref = if (ok(ref)) ref, dcmp = if (ok(cmp)) cmp,
                        dwithin = if (!is.null(within)) if (isTRUE(within)) "1" else "0") else
    list(dstudy = study, dcontrast = if (ok(contrast)) contrast)
  s <- c(s, list(dview = view, dmeasures = if (length(m)) paste(m, collapse = ",")))
  Filter(Negate(is.null), s)
}

#' Current view of each level for its "Copy link" button
#'
#' Read from the levels' inputs (namespaced ids) and the shared subset; modules that return
#' `current_view` (Translons) are read from state$views.
#' @param input app input
#' @param state rc_app_v2_state()
#' @return named list of reactives (rc_view_request or NULL): single_locus, meta_loci, global, select, tracks, translons, qc
#' @keywords internal
rc_level_current_views <- function(input, state) {
  ok <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  list(
    single_locus = shiny::reactive({
      # QA7-F6-A: the Heatmap's own view once it has plotted (committed transcript + paper preset id)
      committed <- if (!is.null(state$views)) state$views[["single_locus_megabrowser"]]
      if (is_rc_view_request(committed)) return(committed)
      tx <- input[["browser_allsamp-tx"]]
      if (ok(tx)) rc_view_request("single_locus", state$subset(), locus = tx, target = "megabrowser",
                                  settings = megabrowser_share_settings(input[["browser_allsamp-min_count"]]))  # QA-08
    }),
    meta_loci = shiny::reactive({
      s <- rc_metalocus_input_locus_set(input[["metalocus-source"]], input[["metalocus-motif"]],
                                        input[["metalocus-class"]], input[["metalocus-codons"]],
                                        input[["metalocus-anchor"]])
      # QA-18: the open chart (Merged per group, ...) is the tab= of the link (default Libraries left out)
      tab <- input[["metalocus-tabs"]]
      # link audit 2026-12-16 (1b): window, normalisation, colour, minimum, order, groups A / B travel too
      if (!is.null(s)) rc_view_request("meta_loci", state$subset(), locus_set = s,
                                       tab = if (ok(tab) && !identical(tab, "Libraries")) tab,
                                       settings = rc_metalocus_share_settings(input))
    }),
    # QA-02: the Differential tab's study, contrast, plot and measures travel with the link
    global = shiny::reactive({
      de <- identical(input[["global-tabs"]], "Differential")
      rc_view_request("global", state$subset(), tab = if (de) "Differential",
                      settings = if (de) rc_differential_share_settings(
                        input[["global-de-source"]], input[["global-de-study"]], input[["global-de-contrast"]],
                        input[["global-de-view"]], input[["global-de-mx"]], input[["global-de-my"]], input[["global-de-mz"]],
                        input[["global-ref"]], input[["global-cmp"]], input[["global-within"]]))
    }),
    # phase 3 T5: Select (collection + selection) and Single locus > Tracks (gene, isoform, and the
    # library / selection it shows: the subset of the last track request, else the active subset)
    select = shiny::reactive(rc_view_request("select", state$subset())),
    tracks = shiny::reactive({
      tx <- input[["browser-tx"]]
      last <- state$request()
      sub <- if (is_rc_view_request(last) && identical(last$target, "browser") && !is.null(last$subset)) last$subset else state$subset()
      if (ok(tx)) rc_view_request("single_locus", sub, locus = tx, target = "browser")
    }),
    translons = shiny::reactive(state$views$translons %||% rc_view_request("translons")),
    # link audit 2026-12-16: the drawn Ortholog comparison (NULL before the first plot: "Nothing to share yet")
    ortholog = shiny::reactive(state$views$ortholog),
    codon_atlas = shiny::reactive(state$views$codon_atlas %||% rc_view_request("codon_atlas", state$subset())),
    # the modules' current views (QA-13: with the stop codon pause scale) once the page was opened
    stop_atlas = shiny::reactive(state$views$stop_atlas %||% rc_view_request("stop_atlas", state$subset())),
    tis_atlas = shiny::reactive(state$views$tis_atlas %||% rc_view_request("tis_atlas", state$subset())),
    gene_card = shiny::reactive(state$views$gene_card %||% rc_view_request("gene_card", state$subset())),
    qc = shiny::reactive({
      if (identical(input[["qc-tabs"]], "study") && ok(input[["qc-study"]])) return(rc_view_request("qc", study = input[["qc-study"]]))
      # link state (app_link_state.R): the tab's chart settings travel with the link (QA 2026-12-13 03)
      # nightly QA 2026-12-24: with "Active subset" the subset travels too (the link carried qc_scope=subset but no libraries)
      if (identical(input[["qc-tabs"]], "collection")) return(rc_view_request("qc",
        if (identical(input[["qc-scope"]], "subset")) state$subset(), settings = rc_link_capture("qc", input, "collection")))
      # QA-12: Read lengths is its own tab; the run of the Library tab is shared only from that tab
      # the tab always shows the active selection (it has no scope switch), so its link always carries it; without a
      # selection the link says scope=all (QA 2027-01-01: 429 libraries reopened as the whole collection)
      if (identical(input[["qc-tabs"]], "readlengths")) return(rc_view_request("qc", state$subset(), tab = "readlengths",
        settings = readlength_share_settings(input[["qc-readlengths-value"]], input[["qc-readlengths-group_by"]],
                                             input[["qc-readlengths-sort_by"]], input[["qc-readlengths-mapper"]],
                                             input[["qc-readlengths-quality"]])))  # QA round 3, 07
      if (identical(input[["qc-tabs"]], "oligos")) return(rc_view_request("qc", tab = "oligos"))  # Depletion oligos tab
      if (ok(input[["qc-run"]])) rc_view_request("qc", run = input[["qc-run"]], settings = rc_link_capture("qc", input, "library")) else rc_view_request("qc")
    }))
}

#' Servers of the levels' "Copy link" buttons (ids share_<level>, see rc_with_share_link())
#' @param input app input
#' @param state rc_app_v2_state()
#' @keywords internal
rc_share_link_servers <- function(input, state) {
  views <- rc_level_current_views(input, state)
  coll <- shiny::reactive({
    col <- state$collection()
    if (is.null(col)) NULL else name(col)
  })
  for (lv in names(views)) local({
    v <- views[[lv]]
    # the megabrowser keeps its own collection select
    col <- if (lv == "single_locus") shiny::reactive(input[["browser_allsamp-dff"]] %||% coll()) else coll
    app_share_link_server(paste0("share_", lv), request = v, collection = col)
  })
  invisible(views)
}
