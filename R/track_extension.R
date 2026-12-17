# Optional extra browser track from a runtime-registered provider.
#
# RiboCrypt ships no track data or loader here: a provider is resolved at run time
# from the option `RiboCrypt.track_provider` and used only by sessions unlocked
# for the experimental feature "track_ext1" (see experimental_features.R).
# When switched on, the provider's values replace the coverage of the browser's library tracks
# (same panels, frame colours, display mode and smoothing; track_ext_replacement()); a track the
# provider has no data for keeps its observed coverage and says so in its label.
#
# The option may hold
#  - a provider object (list, see below),
#  - the name of an installed package exporting `rc_track_provider()`, or
#  - the path to an R file defining `rc_track_provider()`.
# Without the option, a provider file at the default data location is used when it exists
# together with its key file (track_ext_default_spec()); otherwise nothing changes.
# A provider file is sourced with `provider_dir` (its own directory) defined, so it can find
# data stored next to it.
#
# Provider contract (plain list):
#  - label:    character(1), short panel and settings label.
#  - version:  character(1), data version (part of the plot cache keys).
#  - supports: optional function(organism) -> logical(1).
#  - track:    function(runs, display, organism, tx_id) returning NULL or a data.frame
#              with genomic intervals `start`, `end` (1-based, inclusive), numeric
#              `value` and optional character `series` (one line / colour per series).
#              `display` is the display region as GRanges in display order (one strand).
#              A track function with an argument `merged` (or `...`) is also given the merged
#              libraries of the view: a named list, names = merged track id (the folder of the
#              merged library, e.g. "all_merged-Homo_sapiens"), values = the runs it holds when
#              known (character(0) for a merged experiment opened in Tracks). As the browser uses
#              the precomputed merged track for "all libraries", a provider can serve such a view
#              from its own precomputed data instead of summing libraries. `runs` then holds only
#              the runs outside these merged libraries.
#
# Speed: provider results are kept in a small process-wide cache (track_ext_cached_track), so a
# view that only changes display settings never calls the provider again. Providers whose data are
# additive over libraries (sums) can precompute pools (all libraries, large groups) and use
# track_ext_pool_plan() to read the fewest pools / libraries for any library subset.

#' Feature id of the provider track in rc_experimental_features().
#' @keywords internal
#' @noRd
track_ext_feature <- function() "track_ext1"

.rc_track_ext_env <- new.env(parent = emptyenv())

#' Validate a provider object; returns it or NULL with a warning.
#' @keywords internal
#' @noRd
track_ext_validate_provider <- function(provider) {
  ok <- is.list(provider) && is.function(provider$track) &&
    is.character(provider$label) && length(provider$label) == 1L && nzchar(provider$label) &&
    (is.null(provider$supports) || is.function(provider$supports))
  if (!ok) {
    warning("RiboCrypt.track_provider: invalid provider (needs label and track())", call. = FALSE)
    return(NULL)
  }
  if (is.null(provider$version)) provider$version <- "1"
  provider
}

#' Resolve the option value into a provider (NULL when absent or unusable).
#' @keywords internal
#' @noRd
track_ext_resolve <- function(spec) {
  if (is.null(spec)) return(NULL)
  if (is.list(spec)) return(track_ext_validate_provider(spec))
  if (!is.character(spec) || length(spec) != 1L || is.na(spec) || !nzchar(spec)) return(NULL)
  factory <- NULL
  if (grepl("\\.[Rr]$", spec)) {
    path <- path.expand(spec)
    if (!file.exists(path)) return(NULL)
    env <- new.env(parent = globalenv())
    assign("provider_dir", dirname(normalizePath(path)), envir = env)
    ok <- tryCatch({ sys.source(path, envir = env); TRUE }, error = function(e) {
      warning("RiboCrypt.track_provider: could not load provider file", call. = FALSE); FALSE })
    if (ok && exists("rc_track_provider", envir = env, inherits = FALSE)) factory <- env$rc_track_provider
  } else if (requireNamespace(spec, quietly = TRUE)) {
    factory <- tryCatch(getExportedValue(spec, "rc_track_provider"), error = function(e) NULL)
  }
  if (!is.function(factory)) return(NULL)
  provider <- tryCatch(factory(), error = function(e) {
    warning("RiboCrypt.track_provider: provider failed to initialise", call. = FALSE); NULL })
  if (is.null(provider)) return(NULL)
  track_ext_validate_provider(provider)
}

#' Data root of the app: parent of ORFik's processed data folder (NULL when unknown).
#' @keywords internal
#' @noRd
track_ext_data_root <- function() {
  bam <- tryCatch(ORFik::config()[["bam"]], error = function(e) NULL)
  if (!is.character(bam) || length(bam) != 1L || is.na(bam) || !nzchar(bam)) return(NULL)
  dirname(path.expand(sub("/+$", "", bam)))
}

#' Default provider location, used when `RiboCrypt.track_provider` is unset.
#'
#' `<data root>/private_tracks/provider.R` (option `RiboCrypt.track_provider_default` overrides the
#' file), used only when the key file (option `RiboCrypt.track_provider_key`, default
#' `~/.sealed_keys/private_tracks.key`) also exists. Otherwise NULL: the feature stays inert.
#' @keywords internal
#' @noRd
track_ext_default_spec <- function() {
  file <- getOption("RiboCrypt.track_provider_default", NULL)
  if (is.null(file)) {
    root <- track_ext_data_root()
    if (is.null(root)) return(NULL)
    file <- file.path(root, "private_tracks", "provider.R")
  }
  key <- getOption("RiboCrypt.track_provider_key", "~/.sealed_keys/private_tracks.key")
  if (!is.character(file) || length(file) != 1L || !file.exists(path.expand(file))) return(NULL)
  if (!is.character(key) || length(key) != 1L || !file.exists(path.expand(key))) return(NULL)
  file
}

#' Provider spec: the option, else the default location (see track_ext_default_spec()).
#' Set `options(RiboCrypt.track_provider = FALSE)` to turn the default off.
#' @keywords internal
#' @noRd
track_ext_spec <- function() {
  spec <- getOption("RiboCrypt.track_provider", NULL)
  if (isFALSE(spec)) return(NULL)
  if (is.null(spec)) spec <- track_ext_default_spec()
  spec
}

#' The configured provider, resolved once per option value.
#' @keywords internal
#' @noRd
track_ext_provider <- function(spec = track_ext_spec()) {
  if (is.null(spec)) return(NULL)
  if (!identical(.rc_track_ext_env$spec, spec)) {
    .rc_track_ext_env$provider <- track_ext_resolve(spec)
    .rc_track_ext_env$spec <- spec
  }
  .rc_track_ext_env$provider
}

#' Does the provider support the organism? (TRUE when it does not say.)
#' @keywords internal
#' @noRd
track_ext_supports <- function(provider, organism) {
  if (is.null(provider)) return(FALSE)
  if (is.null(provider$supports)) return(TRUE)
  isTRUE(tryCatch(provider$supports(organism), error = function(e) FALSE))
}

#' Does the provider's track() take merged libraries (argument `merged` or `...`)?
#' @keywords internal
#' @noRd
track_ext_takes_merged <- function(provider) {
  f <- tryCatch(names(formals(provider$track)), error = function(e) NULL)
  any(c("merged", "...") %in% f)
}

#' Runs and merged libraries shown in the browser view (input of track_ext_controller()).
#'
#' Mirrors how the browser itself uses precomputed merged tracks:
#'  - selection groups (`routes`, selection_tracks_routes()): a group routed to a merged library is that merged
#'    library (with the group's runs), other groups add their runs;
#'  - observatory groups: the group holding every library ("All merged",
#'    rename_all_merged_library_selections()) is the organism's merged track all_merged-<organism>;
#'  - otherwise the experiment's libraries: libraries without a run id (merged tracks) are named by their folder.
#' @param dff ORFik experiment of the view
#' @param groups named list of Run ids (observatory groups) or NULL
#' @param routes selection routes table or NULL
#' @param merged_path function(experiment, library) -> file path of a merged library (selection routes)
#' @return list(runs = character, merged = named list of character)
#' @keywords internal
#' @noRd
track_ext_sources <- function(dff, groups = NULL, routes = NULL, merged_path = selection_tracks_merged_path) {
  merged <- list(); runs <- character()
  add_merged <- function(id, r) {
    if (is.na(id) || !nzchar(id)) return(FALSE)
    merged[[id]] <<- sort(unique(c(merged[[id]], as.character(r))))
    TRUE
  }
  org <- tryCatch(as.character(organism(dff)), error = function(e) NA_character_)
  if (NROW(routes)) {
    for (i in seq_len(nrow(routes))) {
      r <- as.character(unlist(routes$runs[[i]]))
      id <- if (identical(routes$route[i], "merged")) tryCatch(
        basename(dirname(merged_path(routes$experiment[i], routes$library[i]))), error = function(e) NA_character_) else NA_character_
      if (!add_merged(id, r)) runs <- c(runs, r)
    }
  } else if (!is.null(groups)) {
    is_all <- names(groups) %in% "All merged"
    all_id <- if (!is.na(org)) paste0("all_merged-", gsub(" ", "_", org)) else NA_character_
    for (i in which(is_all)) if (!add_merged(all_id, groups[[i]])) runs <- c(runs, groups[[i]])
    runs <- c(runs, unlist(groups[!is_all], use.names = FALSE))
  } else if (!is.null(dff) && NROW(dff)) {
    ids <- tryCatch(as.character(runIDs(dff)), error = function(e) rep(NA_character_, NROW(dff)))
    no_run <- is.na(ids) | !nzchar(ids)
    for (p in unique(as.character(dff$filepath[no_run]))) add_merged(basename(dirname(p)), character())
    runs <- ids[!no_run]
  }
  list(runs = as.character(runs), merged = merged)
}

#' Is the track switched on in an unlocked session? (does not resolve the provider)
#' @keywords internal
#' @noRd
track_ext_wanted <- function(input, enabled = experimental_feature_enabled(feature = track_ext_feature())) {
  isTRUE(enabled) && isTRUE(browser_input_or_default(input, track_ext_feature(), FALSE))
}

#' Controller cache-key part: "" unless switched on in an unlocked session, then the provider identity
#' (option value and data version), so a changed provider never reuses a cached controller snapshot.
#' @keywords internal
#' @noRd
track_ext_cache_key <- function(input, enabled = experimental_feature_enabled(feature = track_ext_feature())) {
  if (!track_ext_wanted(input, enabled)) return("")
  provider <- track_ext_provider()
  paste("ext", digest::digest(.rc_track_ext_env$spec, algo = "xxhash64"), provider$version %||% "none", sep = ":")
}

#' Controller snapshot (plain list, cache safe).
#' @param runs character, Run ids of the displayed libraries.
#' @param merged named list, merged libraries of the view (see track_ext_sources()); used only when the
#'  provider takes them.
#' @keywords internal
#' @noRd
track_ext_controller <- function(input, dff, runs, tx_id,
                                 enabled = experimental_feature_enabled(feature = track_ext_feature()),
                                 provider = track_ext_provider(), merged = list()) {
  off <- list(active = FALSE)
  if (!isTRUE(enabled) || is.null(provider)) return(off)
  if (!isTRUE(browser_input_or_default(input, track_ext_feature(), FALSE))) return(off)
  org <- tryCatch(organism(dff), error = function(e) NA_character_)
  clean <- function(x) sort(unique(as.character(x[!is.na(x) & nzchar(x)])))
  runs <- clean(runs)
  merged <- if (length(merged) && track_ext_takes_merged(provider)) {
    merged <- merged[!is.na(names(merged)) & nzchar(names(merged))]
    lapply(merged[order(names(merged))], clean)
  } else {
    # a provider without merged support gets the runs merged groups hold (when known)
    runs <- clean(c(runs, unlist(merged, use.names = FALSE)))
    list()
  }
  if (!track_ext_supports(provider, org) || (!length(runs) && !length(merged))) return(off)
  list(active = TRUE, runs = runs, merged = merged, organism = org, tx_id = as.character(tx_id)[1],
       label = provider$label, version = provider$version)
}

#' Cache-key part of the provider track ("off" when inactive).
#' @keywords internal
#' @noRd
track_ext_hash <- function(track_ext) {
  if (!isTRUE(track_ext$active)) return("off")
  key <- paste(track_ext$version, track_ext$organism, track_ext$tx_id,
               digest::digest(track_ext$runs, algo = "xxhash64"), sep = ":")
  if (length(track_ext$merged)) key <- paste(key, digest::digest(track_ext$merged, algo = "xxhash64"), sep = ":m:")
  key
}

#' Map provider intervals to per-x values on the display.
#'
#' Overlapping intervals of one series are summed; positions outside the display drop.
#' @param x data.frame(start, end, value[, series]) in genomic coordinates
#' @param display GRanges, display region in display order (one strand)
#' @return list(L, values = named list of numeric(L) per series) or NULL
#' @keywords internal
#' @noRd
track_ext_display_values <- function(x, display) {
  if (is.null(x) || !NROW(x) || !length(display)) return(NULL)
  stopifnot(all(c("start", "end", "value") %in% names(x)))
  series <- if (is.null(x$series)) rep("track", nrow(x)) else as.character(x$series)
  keep <- is.finite(x$value) & !is.na(x$start) & !is.na(x$end)
  x <- x[keep, , drop = FALSE]; series <- series[keep]
  L <- sum(width(display))
  m <- mappability_genomic_to_x(x$start, x$end, display)
  if (!nrow(m)) return(NULL)
  single_nt <- all(m$x0 == m$x1)  # single-nt rows (the usual case): no difference array needed
  values <- lapply(stats::setNames(nm = sort(unique(series))), function(s) {
    k <- series[m$id] == s
    w <- x$value[m$id[k]]
    if (single_nt) return(tabulate_weighted(m$x0[k], w, L))
    # difference array: each mapped interval adds its value on x0..x1
    d <- tabulate_weighted(m$x0[k], w, L + 1L) - tabulate_weighted(m$x1[k] + 1L, w, L + 1L)
    cumsum(d)[seq_len(L)]
  })
  list(L = L, values = values)
}

#' Weighted tabulate (sum of w per bin 1..n).
#' @keywords internal
#' @noRd
tabulate_weighted <- function(bin, w, n) {
  out <- numeric(n)
  if (!length(bin)) return(out)
  if (!anyDuplicated(bin)) {
    out[bin] <- w
    return(out)
  }
  s <- rowsum(w, bin)
  out[as.integer(rownames(s))] <- s[, 1]
  out
}

#' Snapshot that makes the provider's values replace the coverage of the browser tracks.
#'
#' Plain list (cache safe) handed to the data paths in place of the coverage transform snapshot
#' (coverage_transform.R dispatches on `source`): every track of the view (library, merged library,
#' selection or observatory group) asks the provider for its own runs / merged library, and tracks the
#' provider has no data for keep their observed coverage.
#' @param track_ext result of track_ext_controller()
#' @keywords internal
#' @noRd
track_ext_replacement <- function(track_ext, provider = track_ext_provider()) {
  if (!isTRUE(track_ext$active) || is.null(provider)) return(list(active = FALSE))
  utils::modifyList(track_ext, list(source = "track_ext", takes_merged = track_ext_takes_merged(provider),
                                    note = "shown in place of the observed coverage"))
}

#' Is this transform snapshot the provider track replacement?
#' @keywords internal
#' @noRd
track_ext_is_replacement <- function(tc) isTRUE(tc$active) && identical(tc$source, "track_ext")

#' Add the observatory group holding every library ("All merged") as the organism's merged track.
#' @param groups named list of Run ids (after rename_all_merged_library_selections())
#' @keywords internal
#' @noRd
track_ext_add_groups <- function(tc, groups) {
  if (!track_ext_is_replacement(tc) || !isTRUE(tc$takes_merged) || !length(groups)) return(tc)
  is_all <- names(groups) %in% "All merged"
  org <- as.character(tc$organism)[1]
  if (!any(is_all) || is.na(org) || !nzchar(org)) return(tc)
  id <- paste0("all_merged-", gsub(" ", "_", org))
  runs <- as.character(unlist(groups[is_all], use.names = FALSE))
  tc$merged[[id]] <- sort(unique(runs[!is.na(runs) & nzchar(runs)]))
  tc
}

#' Provider values of one browser track, per position of `region`.
#'
#' A track is a set of runs, or a merged library: given by `merged_id`, or found as the merged
#' library of the view (tc$merged) holding exactly these runs. Providers without merged support get
#' the runs only.
#' @param tc snapshot from track_ext_replacement()
#' @param region GRangesList(1) or GRanges, the positions of the track in display order
#' @return numeric(sum(width(region))) (series summed; positions without provider rows are 0), or NULL
#'  when the provider has no data for the track (the caller keeps the observed coverage)
#' @keywords internal
#' @noRd
track_ext_values <- function(tc, region, runs = character(), merged_id = NULL, provider = track_ext_provider()) {
  if (!track_ext_is_replacement(tc) || is.null(provider)) return(NULL)
  clean <- function(x) sort(unique(as.character(x[!is.na(x) & nzchar(x)])))
  runs <- clean(runs)
  merged <- list()
  if (isTRUE(tc$takes_merged)) {
    if (length(merged_id) == 1L && !is.na(merged_id) && nzchar(merged_id)) {
      merged <- stats::setNames(list(clean(c(tc$merged[[merged_id]], runs))), merged_id)
      runs <- character()
    } else if (length(runs) && length(tc$merged)) {
      hit <- names(tc$merged)[vapply(tc$merged, function(m) identical(clean(m), runs), logical(1))]
      if (length(hit)) {
        merged <- stats::setNames(list(runs), hit[1])
        runs <- character()
      }
    }
  }
  if (!length(runs) && !length(merged)) return(NULL)
  display <- if (is(region, "GRangesList")) unlist(region, use.names = FALSE) else region
  view <- list(active = TRUE, version = tc$version, organism = tc$organism, tx_id = tc$tx_id,
               runs = runs, merged = merged)
  x <- track_ext_cached_track(provider, view, display)
  if (is.null(x)) return(NULL)
  L <- sum(width(display))
  tv <- tryCatch(track_ext_display_values(x, display), error = function(e) {
    warning("Extra track: unusable provider rows (", conditionMessage(e), ")", call. = FALSE)
    FALSE
  })
  if (isFALSE(tv)) return(NULL)
  if (is.null(tv)) return(numeric(L))
  y <- Reduce(`+`, tv$values)
  y[!is.finite(y)] <- 0
  y
}

#' Per-track replacement closures for the single-library browser path (one per library of `dff`).
#'
#' Libraries without a run id (merged tracks) are named by their folder, as in track_ext_sources().
#' @return list of function(x, region) (NULL result = keep the observed coverage), or NULL when inactive
#' @keywords internal
#' @noRd
track_ext_track_functions <- function(tc, dff) {
  if (!track_ext_is_replacement(tc) || is.null(dff) || !NROW(dff)) return(NULL)
  ids <- tryCatch(as.character(runIDs(dff)), error = function(e) rep(NA_character_, NROW(dff)))
  paths <- as.character(dff$filepath)
  lapply(seq_len(NROW(dff)), function(k) {
    run <- ids[k]
    merged_id <- if (is.na(run) || !nzchar(run)) basename(dirname(paths[k])) else NULL
    function(x, region) {
      y <- track_ext_values(tc, region, if (is.null(merged_id)) run else character(), merged_id)
      if (is.null(y) || length(y) != NROW(x)) NULL else y
    }
  })
}

#' Track labels with a note on tracks that show observed coverage (no provider data).
#'
#' A track shows provider values when its profile keeps the observed counts aside (`count_obs`).
#' @return list(ylabels, ylabels_full_name)
#' @keywords internal
#' @noRd
track_ext_track_labels <- function(profiles, ylabels, ylabels_full_name, note = " (observed)") {
  n <- length(profiles)
  if (!n || length(ylabels) != n || length(ylabels_full_name) != n) {
    return(list(ylabels = ylabels, ylabels_full_name = ylabels_full_name))
  }
  observed <- !vapply(profiles, function(p) "count_obs" %in% names(p), logical(1))
  ylabels <- as.character(ylabels); ylabels_full_name <- as.character(ylabels_full_name)
  ylabels[observed] <- paste0(ylabels[observed], note)
  ylabels_full_name[observed] <- paste0(ylabels_full_name[observed], note)
  list(ylabels = ylabels, ylabels_full_name = ylabels_full_name)
}

#' Provider rows for a view, from a process-wide LRU cache.
#'
#' Keyed by the controller hash (provider version, organism, transcript, library set) and the
#' display region, so all sessions share results; provider errors are not cached.
#' Size: option `RiboCrypt.track_ext_cache_n` (entries, default 64; 0 disables).
#' @keywords internal
#' @noRd
track_ext_cached_track <- function(provider, track_ext, display,
                                   max_n = getOption("RiboCrypt.track_ext_cache_n", 64L)) {
  key <- paste(track_ext_hash(track_ext), digest::digest(as.character(display), algo = "xxhash64"))
  memo <- .rc_track_ext_env$memo
  if (is.null(memo) || !identical(.rc_track_ext_env$memo_spec, .rc_track_ext_env$spec)) memo <- list()
  if (!is.null(hit <- memo[[key]])) {
    .rc_track_ext_env$memo <- c(memo[key], memo[names(memo) != key])  # most recent first
    return(hit$value)
  }
  failed <- FALSE
  value <- tryCatch(if (length(track_ext$merged)) {
    provider$track(track_ext$runs, display, track_ext$organism, track_ext$tx_id, merged = track_ext$merged)
  } else provider$track(track_ext$runs, display, track_ext$organism, track_ext$tx_id),
                    error = function(e) {
                      warning("Extra track: ", conditionMessage(e), call. = FALSE)
                      failed <<- TRUE
                      NULL
                    })
  if (!failed && max_n > 0) {
    memo <- c(stats::setNames(list(list(value = value)), key), memo)
    .rc_track_ext_env$memo <- memo[seq_len(min(length(memo), max_n))]
    .rc_track_ext_env$memo_spec <- .rc_track_ext_env$spec
  }
  value
}

#' Fewest reads to sum an additive track over a library subset.
#'
#' For providers whose per-library data are sums: given precomputed pools (one over all
#' available libraries, optionally one per group), the sum over `selected` is either built up
#' (whole groups inside the subset + single libraries) or taken down from the all-pool
#' (all - groups / libraries outside the subset). Per group the cheaper of
#' "pool - missing members" and "members one by one" is used; the cheaper side wins.
#' @param selected character, Run ids to sum.
#' @param members named character: names = Run ids in the all-pool, values = group id of a
#'  pooled group or NA (library read alone).
#' @param has_all logical, is there a pool over all `members`?
#' @return data.frame(unit, kind = "all" | "group" | "run", sign = +1 / -1), one row per read;
#'  selected runs outside `members` are added as single libraries.
#' @keywords internal
#' @noRd
track_ext_pool_plan <- function(selected, members, has_all = TRUE) {
  selected <- unique(as.character(selected))
  extra <- setdiff(selected, names(members))
  inside <- names(members) %in% selected
  group <- unname(members)
  plan_side <- function(take, sign) {
    out <- list(data.frame(unit = character(), kind = character(), sign = numeric()))
    single <- is.na(group)
    if (any(take & single)) out[[2]] <- data.frame(unit = names(members)[take & single], kind = "run", sign = sign)
    for (g in unique(group[!single & take])) {
      m <- !single & group == g
      n_take <- sum(take & m); n_miss <- sum(!take & m)
      if (1L + n_miss < n_take) {
        out[[length(out) + 1L]] <- data.frame(unit = c(g, names(members)[m & !take]), kind = c("group", rep("run", n_miss)),
                                              sign = c(sign, rep(-sign, n_miss)))
      } else {
        out[[length(out) + 1L]] <- data.frame(unit = names(members)[m & take], kind = "run", sign = sign)
      }
    }
    do.call(rbind, out)
  }
  up <- plan_side(inside, 1)
  if (isTRUE(has_all) && length(members)) {
    down <- rbind(data.frame(unit = "all", kind = "all", sign = 1), plan_side(!inside, -1))
    if (nrow(down) < nrow(up)) up <- down
  }
  if (length(extra)) up <- rbind(up, data.frame(unit = extra, kind = "run", sign = 1))
  rownames(up) <- NULL
  up
}

#' Settings row of the provider track (NULL when no provider is configured).
#' @keywords internal
#' @noRd
track_ext_settings_ui <- function(ns, provider = track_ext_provider()) {
  if (is.null(provider)) return(NULL)
  fluidRow(column(4, checkboxInput(ns(track_ext_feature()), provider$label, FALSE)))
}
