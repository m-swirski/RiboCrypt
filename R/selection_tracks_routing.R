# Selection -> Single locus > Tracks: explicit data routing per selection group (workstream A, Selection flow)
#
# The app's selection (v2$subset, an rc_subset: named groups of Run ids in display order) is drawn in
# Tracks as one track per group. Each group is read from the cheapest source that holds EXACTLY its runs:
#
# | group                                                        | route  | source                                |
# |--------------------------------------------------------------|--------|---------------------------------------|
# | NULL subset (no selection) or group = all runs of collection | merged | all_merged-<organism> (bigwig/covRle) |
# | group = runs of a merged library with a runs manifest        | merged | that experiment + library             |
# | anything else (lasso, box, metadata split, upload, 1 library)| fst    | collection fst, runs summed per group |
# | any group in an authenticated session (rc_access_context())  | fst    | per-run access checks apply           |
#
# Runs manifests (exact membership, written by the merge scripts):
# - <processed>/<exp>/group_manifest.csv (release_tools/group_merge.R; columns group, file_label, Run):
#   library <file_label>.ofst = the runs of that file_label (a study pool is used only when every run of
#   the study is in the group, so the list is exact).
# - <processed>/<exp>/merge_manifest.csv (columns Run, included): the single library = included runs.
# Not manifests: all_merged-*/merge_input_files.csv lists per-study pooled FILES (not runs) and
# ultraperiodic_manifest.csv keeps only some read lengths per run (not the sum of the runs): both never
# route a group. all_merged-<organism> is used by rule (group = all runs), as Tracks does today.
# Both sources hold raw P-site counts (all mappers), so merged and fst tracks are on the same scale
# (spot check: selectflow A_spotcheck/; the all-runs merged track differs from the fst sum by the run
# membership of the two builds, 0.3-5 %).

#' Default group colours (same qualitative palette as the other levels, global_palette())
#' @param groups character, group names in display order
#' @return named character of hex colours
#' @keywords internal
selection_tracks_palette <- function(groups) {
  if (!length(groups)) return(stats::setNames(character(), character()))
  global_palette(groups)
}

#' Colours of a subset's groups: x$colours (named or in display order) if present, else the default palette
#' @keywords internal
selection_tracks_colours <- function(x, groups) {
  pal <- selection_tracks_palette(groups)
  col <- if (is.null(x)) NULL else x$colours %||% x$colors
  if (is.null(col) || !length(col)) return(pal)
  col <- unlist(col)
  if (!is.null(names(col)) && any(names(col) %in% groups)) {
    hit <- intersect(groups, names(col)[!is.na(col) & nzchar(col)])
    pal[hit] <- as.character(col[hit])
  } else if (length(col) >= length(groups)) {
    pal[] <- as.character(col[seq_along(groups)])
  }
  pal
}

#' Read the runs manifest of a merged experiment directory
#' @param dir experiment directory (processed_data/<name>)
#' @return data.table(file_label, Run) or NULL (no manifest that lists runs)
#' @keywords internal
selection_tracks_read_manifest <- function(dir) {
  gm <- file.path(dir, "group_manifest.csv")
  mm <- file.path(dir, "merge_manifest.csv")
  if (file.exists(gm)) {
    m <- data.table::fread(gm, colClasses = "character")
    if (!all(c("Run") %in% names(m))) return(NULL)
    label <- if ("file_label" %in% names(m)) m$file_label else m$group
    return(unique(data.table::data.table(file_label = label, Run = m$Run)))
  }
  if (file.exists(mm)) {
    m <- data.table::fread(mm, colClasses = "character")
    if (!"Run" %in% names(m)) return(NULL)
    if ("included" %in% names(m)) m <- m[toupper(included) %in% c("TRUE", "T", "1")]
    return(unique(data.table::data.table(file_label = NA_character_, Run = m$Run)))
  }
  NULL
}

#' Merged libraries a selection group can be routed to
#'
#' @param collection ORFik experiment of the collection (all_samples-<organism>)
#' @param all_exp data.table of the app's experiments (name, organism) or NULL
#' @param processed_root folder holding the merged experiment folders (default: parent of the collection's
#'  results folder)
#' @return data.table(experiment, library (integer row of the experiment), label, kind ("all" | "manifest"),
#'  runs (list column; NULL for kind "all" = all runs of the collection), mtime)
#' @keywords internal
selection_tracks_merged_candidates <- function(collection, all_exp = NULL,
                                               processed_root = dirname(ORFik::resFolder(collection))) {
  empty <- data.table::data.table(experiment = character(), library = integer(), label = character(),
                                  kind = character(), runs = list(), mtime = numeric())
  coll_name <- ORFik::name(collection)
  org <- as.character(BiocGenerics::organism(collection))
  names_known <- if (is.null(all_exp)) character() else as.character(all_exp$name)
  out <- list()
  all_name <- sub("^all_samples-", "all_merged-", coll_name)
  if (!identical(all_name, coll_name) && (is.null(all_exp) || all_name %in% names_known)) {
    out[[length(out) + 1L]] <- data.table::data.table(experiment = all_name, library = 1L, label = "All merged",
                                                      kind = "all", runs = list(NULL), mtime = NA_real_)
  }
  if (!is.null(all_exp) && length(processed_root) == 1L && dir.exists(processed_root)) {
    cand <- all_exp[as.character(all_exp$organism) %in% org & !startsWith(as.character(all_exp$name), "all_samples-") &
                      as.character(all_exp$name) != all_name, ]
    for (nm in as.character(cand$name)) {
      dir <- file.path(processed_root, nm)
      files <- file.path(dir, c("group_manifest.csv", "merge_manifest.csv"))
      if (!any(file.exists(files))) next
      key <- paste(nm, paste(file.mtime(files[file.exists(files)]), collapse = ","))
      entry <- selection_tracks_manifest_cache(key, function() {
        man <- selection_tracks_read_manifest(dir)
        if (is.null(man) || !nrow(man)) return(NULL)
        e <- tryCatch(ORFik::read.experiment(nm, validate = FALSE), error = function(e) NULL)
        if (is.null(e) || !nrow(e)) return(NULL)
        lib_labels <- sub("\\.(ofst|bam|bed|wig|bigWig|qs|covqs)$", "", basename(as.character(e$filepath)))
        if (all(is.na(man$file_label))) {
          if (nrow(e) != 1L) return(NULL)
          return(data.table::data.table(experiment = nm, library = 1L, label = nm, kind = "manifest",
                                        runs = list(sort(unique(man$Run))), mtime = max(file.mtime(files), na.rm = TRUE)))
        }
        per <- split(man$Run, man$file_label)
        lib <- match(names(per), lib_labels)
        keep <- !is.na(lib)
        if (!any(keep)) return(NULL)
        data.table::data.table(experiment = nm, library = lib[keep], label = names(per)[keep], kind = "manifest",
                               runs = lapply(per[keep], function(r) sort(unique(r))),
                               mtime = max(file.mtime(files), na.rm = TRUE))
      })
      if (!is.null(entry)) out[[length(out) + 1L]] <- entry
    }
  }
  if (!length(out)) return(empty)
  data.table::rbindlist(out, use.names = TRUE)
}

#' Process cache of parsed manifests (key includes the manifest mtimes)
#' @keywords internal
selection_tracks_manifest_cache <- local({
  store <- new.env(parent = emptyenv())
  function(key, compute) {
    if (exists(key, envir = store, inherits = FALSE)) return(get(key, envir = store))
    value <- compute()
    assign(key, value, envir = store)
    value
  }
})

#' Route every selection group to a merged library or to the collection fst
#'
#' @param subset rc_subset or NULL (NULL = all runs of the collection as one group "All")
#' @param collection ORFik experiment of the collection, or a list(name, runs, organism) (tests)
#' @param candidates data.table from selection_tracks_merged_candidates()
#' @param collection_runs character, runs of the collection (default: collection$Run)
#' @param access_context rc_access_context(): non-NULL (authenticated session) routes every group to the fst
#' @return data.table, one row per non-empty group in display order: group, label, runs (list), n_runs,
#'  route ("merged" | "fst"), experiment, library (merged source; NA for fst), collection (fst source;
#'  NA for merged), colour. Attribute "subset_hash" (NULL subset: "none").
#' @keywords internal
selection_tracks_routes <- function(subset, collection, candidates = NULL,
                                    collection_runs = NULL, access_context = rc_access_context()) {
  coll_name <- if (is.list(collection) && !is(collection, "experiment")) collection$name else ORFik::name(collection)
  if (is.null(collection_runs)) {
    collection_runs <- if (is.list(collection) && !is(collection, "experiment")) collection$runs else as.character(collection$Run)
  }
  collection_runs <- unique(as.character(collection_runs))
  organism <- if (is.list(collection) && !is(collection, "experiment")) collection$organism else
    as.character(BiocGenerics::organism(collection))
  # Authenticated sessions (rc_access_context()): pooled tracks never stand in for per-run authorization
  # (as explorer_resolve_coverage()), so every group is read from the fst with its column checks.
  if (!is.null(access_context)) candidates <- NULL
  if (is.null(candidates)) candidates <- data.table::data.table(experiment = character(), library = integer(),
                                                                label = character(), kind = character(), runs = list())
  x <- if (is.null(subset)) NULL else rc_subset_restrict(subset, collection_runs)
  if (!is.null(subset) && is.null(x)) {
    out <- selection_tracks_empty_routes()
    attr(out, "subset_hash") <- subset$hash
    return(out)
  }
  groups <- if (is.null(x)) list(All = collection_runs) else x$groups[rc_subset_group_names(x)]
  colours <- selection_tracks_colours(subset, names(groups))
  all_row <- candidates[candidates$kind == "all", ]
  man <- candidates[candidates$kind == "manifest", ]
  if (nrow(man) && "mtime" %in% names(man)) man <- man[order(-man$mtime), ]
  rows <- lapply(seq_along(groups), function(i) {
    g <- names(groups)[i]
    runs <- groups[[i]]
    route <- "fst"; experiment <- NA_character_; library <- NA_integer_
    if (nrow(all_row) && setequal(runs, collection_runs)) {
      route <- "merged"; experiment <- all_row$experiment[1]; library <- as.integer(all_row$library[1])
    } else if (nrow(man)) {
      hit <- which(vapply(man$runs, function(r) length(r) == length(runs) && setequal(r, runs), logical(1)))
      if (length(hit)) {
        route <- "merged"; experiment <- man$experiment[hit[1]]; library <- as.integer(man$library[hit[1]])
      }
    }
    data.table::data.table(group = g, label = g, runs = list(runs), n_runs = length(runs), route = route,
                           experiment = experiment, library = library,
                           collection = if (route == "fst") coll_name else NA_character_,
                           colour = unname(colours[[g]]))
  })
  out <- data.table::rbindlist(rows)
  attr(out, "subset_hash") <- if (is.null(subset)) "none" else subset$hash
  attr(out, "organism") <- organism
  out
}

#' @keywords internal
selection_tracks_empty_routes <- function() {
  data.table::data.table(group = character(), label = character(), runs = list(), n_runs = integer(),
                         route = character(), experiment = character(), library = integer(),
                         collection = character(), colour = character())
}

#' Cache key part of a routing table: subset hash, names, order, colours and the route of each group
#' @param routes table from selection_tracks_routes() or NULL
#' @return character(1); "" for NULL (no selection: the key of the default view is unchanged)
#' @keywords internal
selection_tracks_hash <- function(routes) {
  if (is.null(routes)) return("")
  paste(c(attr(routes, "subset_hash") %||% "",
          paste(routes$group, routes$route, routes$experiment, routes$library, routes$colour, routes$n_runs, sep = "~")),
        collapse = "|selgrp|")
}

#' One-line description of the routing (status line under the toolbar)
#' @param routes table from selection_tracks_routes() or NULL
#' @param label selection label or NULL
#' @param available NULL (unknown: nothing added) or character, Run columns of the collection fst
#'  (selection_tracks_fst_columns_cached()); with it, the runs of fst groups the fst lacks are counted
#'  ("; 162 of 5,386 selected runs not in the collection coverage, left out")
#' @keywords internal
selection_tracks_status <- function(routes, label = NULL, available = NULL) {
  if (is.null(routes) || !nrow(routes)) return("")
  n_m <- sum(routes$route == "merged"); n_f <- sum(routes$route == "fst")
  src <- c(if (n_m) sprintf("%d precomputed merged", n_m), if (n_f) sprintf("%d summed from libraries", n_f))
  out <- sprintf("Selection%s: %d group%s (%s)", if (length(label) && nzchar(label)) paste0(" '", label, "'") else "",
                 nrow(routes), if (nrow(routes) == 1L) "" else "s", paste(src, collapse = ", "))
  if (n_f && !is.null(available)) {
    runs <- unique(as.character(unlist(routes$runs[routes$route == "fst"], use.names = FALSE)))
    n_missing <- sum(!runs %in% available)
    if (n_missing) out <- paste0(out, sprintf("; %s of %s selected runs not in the collection coverage, left out",
                                              format(n_missing, big.mark = ","), format(length(runs), big.mark = ",")))
  }
  out
}

.selection_tracks_fst_columns_store <- new.env(parent = emptyenv())

#' selection_tracks_fst_columns() cached per collection path (one fst metadata read per process and
#' path; the entry is renewed when the index file changes)
#' @param collection_path path of coverage_index.fst (or another collection path: NULL)
#' @param reader function(path) -> character or NULL (tests)
#' @return character or NULL
#' @keywords internal
selection_tracks_fst_columns_cached <- function(collection_path, reader = selection_tracks_fst_columns) {
  if (!is.character(collection_path) || length(collection_path) != 1L || is.na(collection_path)) return(NULL)
  key <- unname(collection_path)
  stamp <- tryCatch(as.numeric(file.mtime(key)), error = function(e) NA_real_)
  hit <- .selection_tracks_fst_columns_store[[key]]
  if (!is.null(hit) && identical(hit$stamp, stamp)) return(hit$columns)
  columns <- tryCatch(reader(key), error = function(e) NULL)
  assign(key, list(stamp = stamp, columns = columns), envir = .selection_tracks_fst_columns_store)
  columns
}

#' Coverage index path of a collection experiment (no transcript needed), NULL if it has none
#' @keywords internal
selection_tracks_index_path <- function(collection) {
  tryCatch(file.path(collection_dir_from_exp(collection), "coverage_index.fst"), error = function(e) NULL)
}

#' Coverage per group over a locus, following the routes
#'
#' @param routes table from selection_tracks_routes()
#' @param locus GRangesList(1), the displayed region (with extensions)
#' @param collection_path coverage index path of the collection (collection_path_from_exp())
#' @param merged_paths function(experiment, library) -> track path(s) of a merged library (default:
#'  get_track_paths() of the experiment, all mappers)
#' @return numeric matrix positions x groups (column names = group labels); attribute "fst_missing":
#'  runs of fst groups that the collection fst does not hold (dropped)
#' @keywords internal
selection_tracks_coverage <- function(routes, locus, collection_path,
                                      merged_paths = selection_tracks_merged_path) {
  stopifnot(nrow(routes) > 0)
  width <- sum(BiocGenerics::width(unlist(locus)))
  mat <- matrix(0, nrow = width, ncol = nrow(routes), dimnames = list(NULL, routes$label))
  for (i in which(routes$route == "merged")) {
    path <- merged_paths(routes$experiment[i], routes$library[i])
    mat[, i] <- as.numeric(ORFik::coveragePerTiling(locus, path, as.data.table = TRUE)$count)
  }
  missing <- character()
  fst_rows <- which(routes$route == "fst")
  if (length(fst_rows)) {
    needed <- unique(unlist(routes$runs[fst_rows], use.names = FALSE))
    available <- selection_tracks_fst_columns(collection_path)
    if (!is.null(available)) {
      missing <- setdiff(needed, available)
      needed <- intersect(needed, available)
    }
    if (length(needed)) {
      reads <- load_collection(collection_path, grl = locus, columns = needed)
      reads <- as.matrix(reads)
      for (i in fst_rows) {
        cols <- intersect(routes$runs[[i]], colnames(reads))
        if (length(cols)) mat[, i] <- matrixStats::rowSums2(reads, cols = match(cols, colnames(reads)), na.rm = TRUE)
      }
    }
  }
  attr(mat, "fst_missing") <- missing
  mat
}

#' Track path of a merged library (all mappers, bigwig / covRle fast path as in Tracks)
#' @keywords internal
selection_tracks_merged_path <- function(experiment, library) {
  e <- selection_tracks_experiment(experiment)
  get_track_paths(e[library, ])[[1]]
}

#' Read an experiment once per process
#' @keywords internal
selection_tracks_experiment <- local({
  store <- new.env(parent = emptyenv())
  function(name) {
    if (!exists(name, envir = store, inherits = FALSE)) {
      assign(name, ORFik::read.experiment(name, validate = FALSE), envir = store)
    }
    get(name, envir = store)
  }
})

#' Run columns held by a collection fst (NULL if not an indexed collection)
#' @keywords internal
selection_tracks_fst_columns <- function(collection_path) {
  if (!identical(basename(collection_path), "coverage_index.fst")) return(NULL)
  idx <- tryCatch(fst::read_fst(collection_path, columns = "file_forward", from = 1, to = 1), error = function(e) NULL)
  if (is.null(idx) || !nrow(idx)) return(NULL)
  page <- file.path(dirname(collection_path), basename(idx$file_forward[1]))
  if (!file.exists(page)) return(NULL)
  fst::metadata_fst(page)$columnNames
}

#' Tracks controller data for a selection (positions x groups -> one profile per group)
#'
#' @param input browser module input (extendLeaders / extendTrailers, log_scale, frames_subset)
#' @param routes table from selection_tracks_routes()
#' @param display_region GRangesList(1)
#' @param collection ORFik experiment of the collection
#' @param selected_tx transcript id
#' @param tx reactive of the browser's transcript annotation
#' @param kmer smoothing window
#' @return list(dff, reads, profiles, library_selections, routes, fst_missing)
#' @keywords internal
selection_tracks_controller_data <- function(input, routes, display_region, collection, selected_tx, tx, kmer) {
  path <- collection_path_from_exp(collection, selected_tx, grl_all = tx())
  locus <- display_region
  if (is.numeric(input$extendLeaders) && length(input$extendLeaders) == 1L && input$extendLeaders != 0)
    locus <- ORFik::extendLeaders(locus, input$extendLeaders)
  if (is.numeric(input$extendTrailers) && length(input$extendTrailers) == 1L && input$extendTrailers != 0)
    locus <- ORFik::extendTrailers(locus, input$extendTrailers)
  mat <- selection_tracks_coverage(routes, locus, path)
  profiles <- build_collection_profiles(as.list(seq_len(ncol(mat))), mat, kmer)
  if (isTRUE(input$log_scale)) profiles <- lapply(profiles, function(p) p[, count := log2(count + 1)])
  frames_subset <- input$frames_subset
  if (length(frames_subset) && !any(c("", "all") %in% frames_subset)) {
    keep <- which(c("red", "green", "blue") %in% frames_subset)  # template frames are 1, 2, 3
    profiles <- lapply(profiles, function(p) p[!(as.integer(as.character(frame)) %in% keep), count := 0])
  }
  names(profiles) <- routes$label
  list(dff = collection, reads = mat, profiles = profiles,
       library_selections = stats::setNames(routes$runs, routes$label), routes = routes,
       fst_missing = attr(mat, "fst_missing"))
}

#' Track panel of the Tracks page: per selection group (fst profiles) or today's per-library panel
#' @keywords internal
browser_plot_for_controls <- function(mainPlotControls, bottom_panel, session, templates = NULL) {
  controls <- mainPlotControls()
  routes <- controls$selection_routes
  if (is.null(routes) || !nrow(routes)) {
    return(browser_track_panel_shiny(mainPlotControls, bottom_panel, session, templates = templates))
  }
  browser_track_panel_shiny(mainPlotControls, bottom_panel, session,
                            ylabels = routes$label, profiles = controls$profiles, use_fst = TRUE,
                            selected_libraries = controls$library_selections,
                            colors = routes$colour, templates = templates)
}

#' Collection experiment of an organism for the Tracks selection
#'
#' The app's active collection when it is of that organism, else all_samples-<Organism> if the app lists it.
#' @param organism character(1)
#' @param active ORFik experiment or NULL (v2$collection())
#' @param all_exp data.table of the app's experiments
#' @return ORFik experiment or NULL
#' @keywords internal
selection_tracks_collection <- function(organism, active = NULL, all_exp = NULL) {
  if (!is.character(organism) || length(organism) != 1L || is.na(organism)) return(NULL)
  if (!is.null(active) && identical(as.character(BiocGenerics::organism(active)), organism)) return(active)
  nm <- paste0("all_samples-", gsub(" ", "_", organism))
  if (!is.null(all_exp) && !nm %in% all_exp$name) return(NULL)
  tryCatch(selection_tracks_experiment(nm), error = function(e) NULL)
}

#' Selection state of the Tracks page
#'
#' Keeps the subset Tracks draws: the app's selection (`selection$subset`, v2$subset), or the one-off subset of
#' a track view request (`selection$request`: level "single_locus", target "browser"; e.g. a library clicked
#' in the Heatmap). A request without a subset keeps the active selection. Resolves the subset to a routing
#' table (selection_tracks_routes()) when the subset's organism matches the experiment open in Tracks, and
#' applies the request's locus (gene / isoform) and draws.
#' @param selection NULL (no app v2 state: Tracks as before) or list(subset, collection, request) of reactives
#' @return list(active = reactive(NULL | list(routes, collection, label)), subset = reactive(rc_subset Tracks
#'  draws, or NULL), connect_arrival = function(pending))
#' @keywords internal
browser_selection_server <- function(input, session, selection, df, all_exp, gene_name_list, rv, id = "browser") {
  arrival <- new.env(parent = emptyenv())
  connect_arrival <- function(pending) arrival$pending <- pending
  if (is.null(selection)) {
    return(list(active = shiny::reactive(NULL), subset = shiny::reactive(NULL), connect_arrival = connect_arrival))
  }
  track_subset <- shiny::reactiveVal(NULL)
  shiny::observeEvent(selection$subset(), track_subset(selection$subset()), ignoreNULL = FALSE)
  active <- shiny::reactive({
    x <- track_subset()
    if (is.null(x) || isFALSE(input$use_selection)) return(NULL)
    org_now <- selection_tracks_df_organism(df())
    if (!identical(org_now, x$organism)) return(NULL)
    coll <- selection_tracks_collection(x$organism, shiny::isolate(selection$collection()), all_exp)
    if (is.null(coll)) return(NULL)
    routes <- selection_tracks_routes(x, coll, selection_tracks_merged_candidates(coll, all_exp))
    if (!nrow(routes)) return(NULL)
    list(routes = routes, collection = coll, label = x$label)
  })
  session$output$selection_status <- shiny::renderUI({
    x <- track_subset()
    if (is.null(x)) return(NULL)
    a <- active()
    org_now <- selection_tracks_df_organism(df())
    msg <- if (isFALSE(input$use_selection)) {
      sprintf("Selection '%s' is not drawn (settings > Data): showing the experiment's libraries.", x$label)
    } else if (!identical(org_now, x$organism)) {
      sprintf("Selection '%s' is for %s: choose an experiment of that species to draw it.", x$label, x$organism)
    } else if (is.null(a)) {
      sprintf("Selection '%s': no collection with its libraries is available.", x$label)
    } else {
      # runs of fst groups the collection fst lacks (cached column list per collection; only with a selection)
      available <- if (any(a$routes$route == "fst")) selection_tracks_fst_columns_cached(selection_tracks_index_path(a$collection))
      selection_tracks_status(a$routes, x$label, available)
    }
    shiny::div(class = "rc-selection-status", style = "font-size: 0.85em; color: #555; margin: 2px 0 0 4px;",
               shiny::icon("layer-group"), " ", msg)
  })
  # a new selection while Tracks is hidden is drawn when the page is shown (rc_browser_arrival_server())
  shiny::observeEvent(track_subset(), {
    if (!is.null(arrival$pending)) arrival$pending(TRUE)
  }, ignoreInit = TRUE, ignoreNULL = FALSE)

  # View requests for the track browser (moved from the Select > Browse page): locus + one-off subset
  if (!is.null(selection$request)) {
    root <- tryCatch(session$rootScope(), error = function(e) NULL)
    index <- function() {
      g <- tryCatch(shiny::isolate(gene_name_list()), error = function(e) NULL)
      if (is.null(g)) NULL else data.table::data.table(value = as.character(g[[1]]), label = as.character(g[[2]]))
    }
    waiting <- shiny::reactiveVal(NULL)
    follower <- if (!is.null(root)) locus_follower(root$input, root, id, gene_index = index, on_synced = function()
      root$sendCustomMessage("rc-click-when-ready", list(button = paste0(id, "-go"), select = paste0(id, "-tx"))))
    apply_locus <- function(r) {
      hit <- browser_request_locus(r, index())
      if (is.null(hit)) return(FALSE)
      if (!is.null(arrival$pending)) arrival$pending(FALSE)
      if (!is.null(follower)) follower$push(hit$gene, hit$tx)
      TRUE
    }
    shiny::observeEvent(selection$request(), {
      r <- selection$request()
      shiny::req(browser_request_is_tracks(r))
      if (!is.null(r$subset)) track_subset(r$subset)
      org <- r$subset$organism %||% r$organism
      org_now <- selection_tracks_df_organism(shiny::isolate(df()))
      if (!is.null(org) && !identical(org, org_now)) {
        merged <- paste0("all_merged-", gsub(" ", "_", org))
        if (merged %in% all_exp$name) {
          waiting(c(r, list(until = Sys.time() + 20)))
          rv$exp <- merged
          return()
        }
      }
      if (!apply_locus(r)) {
        shiny::showNotification(paste("Locus not found in the experiment open in Tracks:", r$locus$id), type = "warning")
      }
    })
    # after a species switch the gene list changes: apply the waiting request then
    shiny::observeEvent(gene_name_list(), {
      w <- waiting()
      shiny::req(w)
      if (Sys.time() > w$until) return(waiting(NULL))
      if (apply_locus(w)) waiting(NULL)
    }, ignoreInit = TRUE)
  }
  list(active = active, subset = shiny::reactive(track_subset()), connect_arrival = connect_arrival)
}

#' Is this a request for the track browser (single locus, target "browser")?
#' @keywords internal
browser_request_is_tracks <- function(r) {
  is_rc_view_request(r) && identical(r$level, "single_locus") && identical(r$target, "browser") && !is.null(r$locus)
}

#' Gene and transcript of a request in a gene index (data.table(value = tx, label = gene)); NULL if absent
#' @keywords internal
browser_request_locus <- function(r, index) {
  if (is.null(index) || is.null(r$locus$id)) return(NULL)
  hit <- megabrowser_request_locus(r, index)
  if (is.null(hit) && !is.null(r$locus$gene)) {
    hit <- megabrowser_request_locus(list(locus = list(id = r$locus$gene)), index)
  }
  hit
}

#' Organism of the experiment open in Tracks (NULL if unknown)
#' @keywords internal
selection_tracks_df_organism <- function(df) {
  tryCatch(as.character(BiocGenerics::organism(df)), error = function(e) NULL)
}
