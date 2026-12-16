# Selection -> Single locus > Tracks: explicit data routing per selection group (workstream A, Selection flow)
#
# The app's selection (v2$subset, an rc_subset: named groups of Run ids in display order) is drawn in
# Tracks as one track per group. Each group is read from the cheapest source that holds EXACTLY its runs:
#
# | group                                                        | route  | source                                |
# |--------------------------------------------------------------|--------|---------------------------------------|
# | NULL subset (no selection) or group with every selectable run | merged | all_merged-<organism> (bigwig/covRle) |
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
# route a group. all_merged-<organism> is used by rule, as Tracks does today without a selection:
#
# Rule "all" (D2, 2026-12-03): a group routes to all_merged-<organism> when it holds every SELECTABLE run,
# the `universe` = runs of the collection that Select can offer (collection runs that are in the app metadata
# and, when known, in the collection fst). Reason: Select only knows the collection runs that are in the app
# metadata (human 2026-12-03: 5,224 of the 5,386 runs of the collection CSV), so "All libraries" can never
# equal all collection runs, and no fst sum can draw more than the universe. The merged track is the
# precomputed sum of the collection's study pools; the runs it holds beyond the group (collection runs that
# are not selectable) are counted in the routing table (`merged_extra`) and named in the status line.
# Normalisation: Tracks draws raw P-site counts (all mappers) on both paths (merged bigwig / covRle and fst
# columns), smoothed and log-scaled by the same code (selection_tracks_controller_data()).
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
#' @param universe NULL or character, the selectable runs (selection_tracks_universe()); NULL = all
#'  collection runs. A group holding all of them routes to the all_merged library.
#' @return data.table, one row per non-empty group in display order: group, label, runs (list), n_runs,
#'  n_selected (runs of the group as made in Select, before the disjoint assignment), route ("merged" |
#'  "fst"), experiment, library (merged source; NA for fst), collection (fst source; NA for merged),
#'  merged_extra (merged groups of the all_merged track: collection runs it holds that the group lacks),
#'  colour. Attributes "subset_hash" (NULL subset: "none") and "emptied" (named character: groups of the
#'  subset recipe that the disjoint assignment emptied, with the reason).
#' @keywords internal
selection_tracks_routes <- function(subset, collection, candidates = NULL,
                                    collection_runs = NULL, access_context = rc_access_context(),
                                    universe = NULL) {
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
  universe <- if (is.null(universe)) collection_runs else intersect(collection_runs, as.character(universe))
  if (!length(universe)) universe <- collection_runs
  groups <- if (is.null(x)) list(All = collection_runs) else x$groups[rc_subset_group_names(x)]
  colours <- selection_tracks_colours(subset, names(groups))
  selected_sizes <- if (is.null(subset)) NULL else subset$recipe$selected_sizes
  all_row <- candidates[candidates$kind == "all", ]
  man <- candidates[candidates$kind == "manifest", ]
  if (nrow(man) && "mtime" %in% names(man)) man <- man[order(-man$mtime), ]
  rows <- lapply(seq_along(groups), function(i) {
    g <- names(groups)[i]
    runs <- groups[[i]]
    route <- "fst"; experiment <- NA_character_; library <- NA_integer_; extra <- NA_integer_
    if (nrow(all_row) && all(universe %in% runs)) {
      route <- "merged"; experiment <- all_row$experiment[1]; library <- as.integer(all_row$library[1])
      extra <- length(setdiff(collection_runs, runs))
    } else if (nrow(man)) {
      hit <- which(vapply(man$runs, function(r) length(r) == length(runs) && setequal(r, runs), logical(1)))
      if (length(hit)) {
        route <- "merged"; experiment <- man$experiment[hit[1]]; library <- as.integer(man$library[hit[1]])
      }
    }
    n_sel <- suppressWarnings(as.integer(selected_sizes[[g]] %||% NA_integer_))
    if (!length(n_sel) || is.na(n_sel) || n_sel < length(runs)) n_sel <- length(runs)
    data.table::data.table(group = g, label = g, runs = list(runs), n_runs = length(runs), n_selected = n_sel,
                           route = route, experiment = experiment, library = library,
                           collection = if (route == "fst") coll_name else NA_character_,
                           merged_extra = extra, colour = unname(colours[[g]]))
  })
  out <- data.table::rbindlist(rows)
  attr(out, "subset_hash") <- if (is.null(subset)) "none" else subset$hash
  attr(out, "organism") <- organism
  attr(out, "emptied") <- selection_tracks_emptied(subset, names(groups))
  out
}

#' Groups of a subset that are not drawn, with the reason
#'
#' Select makes groups disjoint (a library in several groups counts for the smallest one,
#' rc_selgroups_assignment()); a group whose libraries are all in smaller groups is emptied and dropped
#' from the subset. rc_selgroups_to_subset() records those in `recipe$emptied_groups`.
#' @param subset rc_subset or NULL
#' @param drawn character, groups that are drawn
#' @return named character (group -> reason), possibly empty
#' @keywords internal
selection_tracks_emptied <- function(subset, drawn = character()) {
  e <- if (is.null(subset)) NULL else subset$recipe$emptied_groups
  if (!length(e)) return(stats::setNames(character(), character()))
  e <- unlist(e)
  if (is.null(names(e))) e <- stats::setNames(rep("all its libraries are in smaller groups", length(e)), e)
  e[!names(e) %in% drawn]
}

#' Selectable runs of a collection: what Select can put in a group
#'
#' Collection runs that are in the app metadata (Select's libraries table: RFP rows) and, when the column
#' list of the collection fst is known, held by the fst. Missing inputs are skipped.
#' @param collection_runs character
#' @param known_runs NULL or character (app metadata runs)
#' @param fst_columns NULL or character (selection_tracks_fst_columns_cached())
#' @return character
#' @keywords internal
selection_tracks_universe <- function(collection_runs, known_runs = NULL, fst_columns = NULL) {
  u <- unique(as.character(collection_runs))
  if (length(known_runs)) { k <- intersect(u, as.character(known_runs)); if (length(k)) u <- k }
  if (length(fst_columns)) { k <- intersect(u, as.character(fst_columns)); if (length(k)) u <- k }
  u
}

#' @keywords internal
selection_tracks_empty_routes <- function() {
  data.table::data.table(group = character(), label = character(), runs = list(), n_runs = integer(),
                         n_selected = integer(), route = character(), experiment = character(), library = integer(),
                         collection = character(), merged_extra = integer(), colour = character())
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
#'
#' Names the source of every group ("precomputed merged track" or "summed from N libraries") with its
#' used / selected runs: selected = libraries of the group as made in Select, used = runs that are drawn
#' (after the disjoint assignment and, for fst groups, held by the collection fst). A group that draws
#' less than `1 - threshold` of its selected runs is marked with a warning sign and the reasons. Groups
#' emptied by the disjoint assignment are named as not drawn.
#' @param routes table from selection_tracks_routes() or NULL
#' @param label selection label or NULL
#' @param available NULL (unknown: nothing added) or character, Run columns of the collection fst
#'  (selection_tracks_fst_columns_cached()); with it, the runs of fst groups the fst lacks are counted
#'  ("; 162 of 5,386 selected runs not in the collection coverage, left out")
#' @param threshold share of missing selected runs above which a group gets a warning (default 5 \%)
#' @param mappers selection_tracks_mapper_mode(): with "unique" / "dual" every group says which mappers it shows
#'  (merged groups: unique; fst groups: all mappers, the collection fst has no unique-mapper table); with fst
#'  groups the line starts with a warning that those groups show all mappers only
#' @keywords internal
selection_tracks_status <- function(routes, label = NULL, available = NULL, threshold = 0.05, mappers = "all") {
  if (is.null(routes) || !nrow(routes)) return("")
  fmt <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
  n_m <- sum(routes$route == "merged"); n_f <- sum(routes$route == "fst")
  src <- c(if (n_m) sprintf("%d precomputed merged", n_m), if (n_f) sprintf("%d summed from libraries", n_f))
  out <- sprintf("Selection%s: %d group%s (%s)", if (length(label) && nzchar(label)) paste0(" '", label, "'") else "",
                 nrow(routes), if (nrow(routes) == 1L) "" else "s", paste(src, collapse = ", "))
  n_sel <- if ("n_selected" %in% names(routes)) routes$n_selected else routes$n_runs
  n_sel[is.na(n_sel)] <- routes$n_runs[is.na(n_sel)]
  extra <- if ("merged_extra" %in% names(routes)) routes$merged_extra else rep(NA_integer_, nrow(routes))
  parts <- vapply(seq_len(nrow(routes)), function(i) {
    runs <- routes$runs[[i]]
    no_cov <- if (routes$route[i] == "fst" && !is.null(available)) sum(!runs %in% available) else 0L
    used <- routes$n_runs[i] - no_cov
    shared <- max(0L, n_sel[i] - routes$n_runs[i])
    source <- if (routes$route[i] == "merged") "precomputed merged track" else
      sprintf("summed from %s %s", fmt(used), if (used == 1L) "library" else "libraries")
    mapper_note <- if (mappers %in% c("unique", "dual")) {
      if (routes$route[i] == "merged") (if (mappers == "dual") "unique mappers, all mappers in grey" else "unique mappers") else
        "unique not available for summed groups, shown as all mappers"
    }
    why <- c(mapper_note, if (shared) sprintf("%s counted in smaller groups", fmt(shared)),
             if (no_cov) sprintf("%s without coverage in the collection fst", fmt(no_cov)),
             if (!is.na(extra[i]) && extra[i] > 0L)
               sprintf("the merged track also holds runs outside this group (at least %s)", fmt(extra[i])))
    warn <- n_sel[i] > 0L && used < (1 - threshold) * n_sel[i]
    sprintf("%s%s: %s (%s / %s runs%s)", if (warn) "\u26a0 " else "", routes$label[i], source, fmt(used), fmt(n_sel[i]),
            if (length(why)) paste0("; ", paste(why, collapse = "; ")) else "")
  }, character(1))
  out <- paste0(out, ". ", paste(parts, collapse = " | "))
  # Unique mappers asked for but some groups are summed from the collection fst (all mappers only): say so
  # first and as a warning, the switch is not silently ignored (Håkon 2026-12-13)
  if (n_f && mappers %in% c("unique", "dual")) {
    out <- paste0("\u26a0 Selection tracks: all mappers only for ",
                  if (n_m) sprintf("%d of %d groups", n_f, nrow(routes)) else if (n_f == 1L) "the group" else "every group",
                  " (no unique-mapper collection; unique mappers are drawn for precomputed merged groups such as all ",
                  "libraries, or with 'Draw the active selection' off). ", out)
  }
  emptied <- attr(routes, "emptied")
  if (length(emptied)) out <- paste0(out, ". Not drawn: ", paste(sprintf("'%s' (%s)", names(emptied), emptied), collapse = ", "))
  if (n_f && !is.null(available)) {
    runs <- unique(as.character(unlist(routes$runs[routes$route == "fst"], use.names = FALSE)))
    n_missing <- sum(!runs %in% available)
    if (n_missing) out <- paste0(out, sprintf("; %s of %s selected runs not in the collection coverage, left out",
                                              fmt(n_missing), fmt(length(runs))))
  }
  out
}

#' Status line of the Tracks page without a selection: which source the default view draws
#' @param experiment name of the experiment open in Tracks (or NULL)
#' @return character(1)
#' @keywords internal
selection_tracks_default_status <- function(experiment) {
  experiment <- as.character(experiment %||% "")[1]
  if (is.na(experiment) || !nzchar(experiment)) return("")
  if (startsWith(experiment, "all_merged-")) {
    return(sprintf("No selection: All libraries from the precomputed merged track (%s). Make groups in Select to draw them here.", experiment))
  }
  sprintf("No selection: the libraries of experiment %s (each library as stored; no selection groups).", experiment)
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
#' @param merged_paths function(experiment, library, unique) -> track path(s) of a merged library (default:
#'  get_track_paths() of the experiment: bigwig / covRle of all or of unique mappers)
#' @param unique logical, unique mappers for merged groups (the masters have unique tracks). The collection
#'  fst holds all mappers only: fst groups stay all mappers (selection_tracks_status() says so per group).
#' @return numeric matrix positions x groups (column names = group labels); attribute "fst_missing":
#'  runs of fst groups that the collection fst does not hold (dropped)
#' @keywords internal
selection_tracks_coverage <- function(routes, locus, collection_path,
                                      merged_paths = selection_tracks_merged_path, unique = FALSE,
                                      cov_transform = list(active = FALSE)) {
  stopifnot(nrow(routes) > 0)
  width <- sum(BiocGenerics::width(unlist(locus)))
  mat <- matrix(0, nrow = width, ncol = nrow(routes), dimnames = list(NULL, routes$label))
  # optional coverage transform (coverage_transform.R): transformed groups in mat, observed sums kept aside
  transform_on <- isTRUE(cov_transform$active)
  observed <- if (transform_on) mat else NULL
  mapper <- if (isTRUE(unique)) "unique" else "all"
  for (i in which(routes$route == "merged")) {
    path <- merged_paths(routes$experiment[i], routes$library[i], unique = isTRUE(unique))
    mat[, i] <- as.numeric(ORFik::coveragePerTiling(locus, path, as.data.table = TRUE)$count)
    if (transform_on) {
      observed[, i] <- mat[, i]
      y <- cov_transform_apply(mat[, i], utils::modifyList(cov_transform, list(experiment = routes$experiment[i])),
                               locus, routes$runs[[i]], kind = "merged", mapper = mapper)
      if (!is.null(y)) mat[, i] <- y
    }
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
        if (transform_on && length(cols)) {
          observed[, i] <- mat[, i]
          sub <- if (identical(cols, colnames(reads))) reads else reads[, match(cols, colnames(reads)), drop = FALSE]
          if (anyNA(sub)) sub[is.na(sub)] <- 0
          y <- cov_transform_apply(sub, cov_transform, locus, cols, kind = "collection")
          if (!is.null(y)) mat[, i] <- y
        }
      }
    }
  }
  attr(mat, "fst_missing") <- missing
  if (transform_on) attr(mat, "observed") <- observed
  mat
}

#' Track path of a merged library (bigwig / covRle fast path as in Tracks; all or unique mappers)
#' @param unique logical, unique-mapper tracks (<exp>/unique_mappers/bigwig, as Tracks without a selection)
#' @keywords internal
selection_tracks_merged_path <- function(experiment, library, unique = FALSE) {
  e <- selection_tracks_experiment(experiment)[library, ]
  if (isTRUE(unique)) ORFik::uniqueMappers(e) <- TRUE
  get_track_paths(e)[[1]]
}

#' Colour mode of selection-group tracks: "frame" (reading-frame colours, default) or "group" (group colour)
#' @keywords internal
selection_tracks_colour_mode <- function(x) if (identical(as.character(x)[1], "group")) "group" else "frame"

#' Mapper mode of the Tracks settings: "all", "unique" (Unique mappers only) or "dual" (unique tracks with
#' the all-mapper area behind them)
#' @keywords internal
selection_tracks_mapper_mode <- function(unique_align = FALSE, dual_mappers = FALSE) {
  if (isTRUE(dual_mappers)) "dual" else if (isTRUE(unique_align)) "unique" else "all"
}

#' Mapper switches are one mode: which switch to turn off when one is turned on (QA 2026-12-12 #10)
#'
#' "Unique mappers only" (unique_align) and "Unique + all mappers (both)" (dual_mappers) exclude each other:
#' turning one on turns the other off.
#' @param changed "unique_align" or "dual_mappers", the switch the user just changed
#' @param unique_align,dual_mappers current values
#' @return the input id to set FALSE, or NULL
#' @keywords internal
browser_mapper_switch_off <- function(changed, unique_align, dual_mappers) {
  if (!isTRUE(unique_align) || !isTRUE(dual_mappers)) return(NULL)
  if (identical(changed, "unique_align")) "dual_mappers" else "unique_align"
}

#' URL / restore values of the two mapper switches: one mode, dual wins over unique (as
#' selection_tracks_mapper_mode()); old links with both TRUE restore as dual only
#' @param unique_align,dual_mappers values (logical or "TRUE"/"FALSE" strings, NULL = absent)
#' @return list(unique_align, dual_mappers) of logical(1)
#' @keywords internal
browser_mapper_switch_values <- function(unique_align = FALSE, dual_mappers = FALSE) {
  mode <- selection_tracks_mapper_mode(isTRUE(as.logical(unique_align[1])), isTRUE(as.logical(dual_mappers[1])))
  list(unique_align = identical(mode, "unique"), dual_mappers = identical(mode, "dual"))
}

#' Keep the two mapper switches of a Tracks page exclusive (observers; module session)
#' @keywords internal
browser_mapper_switch_observers <- function(input, session) {
  for (id in c("unique_align", "dual_mappers")) local({
    changed <- id
    shiny::observeEvent(input[[changed]], {
      off <- browser_mapper_switch_off(changed, input$unique_align, input$dual_mappers)
      if (!is.null(off)) shiny::updateCheckboxInput(session, off, value = FALSE)
    }, ignoreInit = TRUE)
  })
  invisible(NULL)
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
#' @return list(dff, reads, profiles, library_selections, routes, fst_missing, reads_all (dual mode: all-mapper
#'  merged paths per group, NULL for fst groups; else NULL), mapper_mode)
#' @keywords internal
selection_tracks_controller_data <- function(input, routes, display_region, collection, selected_tx, tx, kmer,
                                             cov_transform = list(active = FALSE)) {
  count_obs <- NULL
  path <- collection_path_from_exp(collection, selected_tx, grl_all = tx())
  locus <- browser_extend_display_range(display_region, input$extendLeaders,
                                        input$extendTrailers, collection)
  mode <- selection_tracks_mapper_mode(input$unique_align, input$dual_mappers)
  mat <- selection_tracks_coverage(routes, locus, path, unique = mode != "all", cov_transform = cov_transform)
  # dual mode: the all-mapper merged track as the grey area behind each merged group (fst groups: none)
  reads_all <- if (mode == "dual") lapply(seq_len(nrow(routes)), function(i)
    if (routes$route[i] == "merged") selection_tracks_merged_path(routes$experiment[i], routes$library[i]) else NULL)
  if (!is.null(reads_all) && all(vapply(reads_all, is.null, logical(1)))) reads_all <- NULL
  observed <- attr(mat, "observed")
  profiles <- build_collection_profiles(as.list(seq_len(ncol(mat))), mat, kmer, observed = observed)
  has_obs <- !is.null(observed)
  if (isTRUE(input$log_scale)) profiles <- lapply(profiles, function(p) {
    if (has_obs) p[, count_obs := log2(count_obs + 1)]
    p[, count := log2(count + 1)]
  })
  frames_subset <- input$frames_subset
  if (length(frames_subset) && !any(c("", "all") %in% frames_subset)) {
    keep <- which(c("red", "green", "blue") %in% frames_subset)  # template frames are 1, 2, 3
    profiles <- lapply(profiles, function(p) {
      if (has_obs) p[!(as.integer(as.character(frame)) %in% keep), count_obs := 0]
      p[!(as.integer(as.character(frame)) %in% keep), count := 0]
    })
  }
  names(profiles) <- routes$label
  list(dff = collection, reads = mat, profiles = profiles,
       library_selections = stats::setNames(routes$runs, routes$label), routes = routes,
       fst_missing = attr(mat, "fst_missing"), reads_all = reads_all, mapper_mode = mode)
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
#' @param selection NULL (no app v2 state: Tracks as before) or list(subset, collection, request, shown (optional
#'  reactiveVal that receives the subset drawn)) of reactives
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
  # QA-05/06/07: the subset drawn is published (selection$shown, v2$tracks_subset) so the header can say
  # when Tracks shows a one-off subset (link replay, QC / Samples -> Tracks) instead of the selection
  if (shiny::is.reactive(selection$shown)) shiny::observe(selection$shown(track_subset()))
  active <- shiny::reactive({
    x <- track_subset()
    if (is.null(x) || isFALSE(input$use_selection)) return(NULL)
    org_now <- selection_tracks_df_organism(df())
    if (!identical(org_now, x$organism)) return(NULL)
    coll <- selection_tracks_collection(x$organism, shiny::isolate(selection$collection()), all_exp)
    if (is.null(coll)) return(NULL)
    # selectable runs (what Select offers): collection runs in the app metadata and in the collection fst
    coll_runs <- if (is.list(coll) && !methods::is(coll, "experiment")) coll$runs else as.character(coll$Run)
    known <- if (is.function(selection$known_runs)) selection$known_runs(x$organism) else NULL
    universe <- selection_tracks_universe(coll_runs, known,
                                          selection_tracks_fst_columns_cached(selection_tracks_index_path(coll)))
    routes <- selection_tracks_routes(x, coll, selection_tracks_merged_candidates(coll, all_exp), universe = universe)
    if (!nrow(routes)) return(NULL)
    list(routes = routes, collection = coll, label = x$label)
  })
  session$output$selection_status <- shiny::renderUI({
    x <- track_subset()
    status_div <- function(msg, warn = FALSE) shiny::div(
      class = paste("rc-selection-status", if (warn) "rc-selection-status-warn"),
      style = sprintf("font-size: 0.85em; color: %s; margin: 2px 0 0 4px;", if (warn) "#8a4b00" else "#555"),
      shiny::icon("layer-group"), " ", msg)
    shinyjs::toggle("colour_mode_wrap", condition = !is.null(x) && !is.null(active()))
    if (is.null(x)) {
      # default view: name its source (no file read: the 0.3 s first screen stays as it was)
      msg <- selection_tracks_default_status(tryCatch(ORFik::name(df()), error = function(e) NULL))
      return(if (nzchar(msg)) status_div(msg))
    }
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
      # mapper settings apply on "Update plot": the line follows the drawn plot, not the unpressed switch
      input$go
      selection_tracks_status(a$routes, x$label, available,
                              mappers = shiny::isolate(selection_tracks_mapper_mode(input$unique_align, input$dual_mappers)))
    }
    status_div(msg, warn = grepl("\u26a0", msg, fixed = TRUE))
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
    url_fix <- shiny::reactiveVal(NULL)
    shiny::observeEvent(gene_name_list(), {
      w <- waiting()
      shiny::req(w)
      if (Sys.time() > w$until) return(waiting(NULL))
      if (apply_locus(w)) return(waiting(NULL))
      # QA-07: the locus is not in the new species (Tracks draws its default gene): the address bar
      # must name the locus drawn, not the one of the request
      if (is.null(url_fix())) {
        shiny::showNotification(sprintf("%s is not in %s: Tracks shows its default gene.", w$locus$gene %||% w$locus$id,
                                        w$subset$organism %||% w$organism %||% "this species"), type = "warning", duration = 8)
        url_fix(w)
      }
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$tx, {
      w <- url_fix()
      shiny::req(w, nzchar(input$tx %||% ""), !is.null(root))
      url_fix(NULL)
      q <- browser_request_shown_query(w, input$tx)
      if (!is.null(q)) shiny::updateQueryString(rc_history_entry("browser", q), mode = "replace", session = root)
    })
  }
  list(active = active, subset = shiny::reactive(track_subset()), connect_arrival = connect_arrival)
}

#' Share-link query of a track request with the locus Tracks actually draws (QA-07)
#'
#' A cross-species request (e.g. Samples -> Tracks of a yeast run while the app gene is human ATF4) draws
#' the new species' default gene; the address bar then names that gene and the request's species collection.
#' @param r rc_view_request (single locus, target browser)
#' @param tx character(1), transcript drawn
#' @return character(1) query ("?level=...") or NULL
#' @keywords internal
browser_request_shown_query <- function(r, tx) {
  if (!is_rc_view_request(r) || !is.character(tx) || length(tx) != 1L || is.na(tx) || !nzchar(tx)) return(NULL)
  org <- r$subset$organism %||% r$organism
  shown <- tryCatch(rc_view_request("single_locus", r$subset, locus = tx, target = "browser", organism = r$organism),
                    error = function(e) NULL)
  if (is.null(shown)) return(NULL)
  col <- if (is.character(org) && length(org) == 1L && nzchar(org)) paste0("all_samples-", gsub(" ", "_", org))
  sub("^[^?]*", "", app_share_link_url(shown, "", collection = col))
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

#' Runs of the app metadata (what Select lists: RFP rows, intersected later with the collection), cached
#'
#' Select's libraries table is the metadata rows whose Run is in the collection (create_observatory_module()),
#' so no species filter is applied here: the collection intersection does it.
#' @param metadata data.frame of the app metadata (Run, optional LIBRARYTYPE) or NULL
#' @return function(organism) -> character or NULL (organism unused; kept for the call contract)
#' @keywords internal
selection_tracks_known_runs_fn <- function(metadata) {
  if (!is.data.frame(metadata) || !"Run" %in% names(metadata)) return(function(organism = NULL) NULL)
  store <- new.env(parent = emptyenv())
  function(organism = NULL) {
    if (is.null(store$runs)) {
      keep <- if ("LIBRARYTYPE" %in% names(metadata)) as.character(metadata$LIBRARYTYPE) %in% library_type_list else
        rep(TRUE, nrow(metadata))
      store$runs <- unique(as.character(metadata$Run[keep]))
    }
    store$runs
  }
}
