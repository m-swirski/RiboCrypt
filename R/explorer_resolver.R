# Sources must describe the exact runs in a release. Never infer membership from
# a track name or group size. In authenticated sessions pooled tracks are disabled:
# their provenance cannot substitute for per-run authorization.
explorer_resolve_coverage <- function(dataset, locus, collection_path, all_runs,
                                      sources = list(), cache = NULL) {
  explorer_validate_dataset(dataset)
  runs <- unique(unlist(dataset$groups, use.names = FALSE))
  if (!length(runs) || any(!runs %in% all_runs)) stop("Dataset contains unavailable runs")
  context <- rc_access_context()
  if (!is.null(context) && any(!runs %in% context$runs)) stop("Library access denied.")
  key <- digest::digest(list(dataset$organism, dataset$modality, dataset$hash,
                             locus, collection_path, all_runs, sources, context), algo = "xxhash64")
  if (!is.null(cache) && exists(key, envir = cache, inherits = FALSE)) return(get(key, envir = cache))
  result <- vector("list", length(dataset$groups)); names(result) <- names(dataset$groups)
  pending <- names(result)
  if (is.null(context)) for (name in names(result)) {
    group <- dataset$groups[[name]]
    eligible <- Filter(function(x) is.list(x) && !is.null(x$runs) && !anyDuplicated(x$runs) &&
      setequal(group, x$runs) && is.character(x$path) && length(x$path) == 1L && file.exists(x$path) &&
      (identical(x$type, "group") || (identical(x$type, "master") && setequal(group, all_runs))), sources)
    if (length(eligible)) {
      source <- eligible[[which.max(vapply(eligible, function(x) identical(x$type, "master"), logical(1)))]]
      cov <- ORFik::coveragePerTiling(locus, source$path, as.data.table = TRUE)
      result[[name]] <- as.numeric(cov$count)
      pending <- setdiff(pending, name)
    }
  }
  if (length(pending)) {
    needed <- unique(unlist(dataset$groups[pending], use.names = FALSE))
    reads <- load_collection(collection_path, grl = locus, columns = needed)
    if (!all(needed %in% colnames(reads))) stop("Collection is missing requested runs")
    mat <- as.matrix(reads)
    for (name in pending) result[[name]] <- rowSums(mat[, dataset$groups[[name]], drop = FALSE])
  }
  if (!is.null(cache)) assign(key, result, envir = cache)
  result
}

explorer_browser_controller_data <- function(input, selected_tx, display_region, experiment_df, tx, dataset, cache, kmer,
                                             cov_transform = list(active = FALSE)) {
  path <- collection_path_from_exp(experiment_df, selected_tx, grl_all = tx())
  locus <- browser_extend_display_range(display_region, input$extendLeaders,
                                        input$extendTrailers, experiment_df)
  groups <- explorer_resolve_coverage(dataset, locus, path, as.character(experiment_df$Run), cache = cache)
  mat <- do.call(cbind, groups)
  observed <- NULL
  cov_transform <- track_ext_add_groups(cov_transform, dataset$groups)  # extra track: "All merged" = merged track
  if (isTRUE(cov_transform$active)) {
    # per-library columns are needed for the transform: read them for the groups (pooled tracks are sums)
    runs <- unique(unlist(dataset$groups, use.names = FALSE))
    reads <- tryCatch(as.matrix(load_collection(path, grl = locus, columns = runs)), error = function(e) NULL)
    if (!is.null(reads) && all(runs %in% colnames(reads))) {
      tm <- cov_transform_group_matrix(reads, lapply(dataset$groups, match, table = colnames(reads)),
                                       cov_transform, locus)
      observed <- mat
      mat <- tm$transformed
      colnames(mat) <- names(groups)
    }
  }
  profiles <- build_collection_profiles(as.list(seq_along(groups)), mat, kmer, observed = observed)
  list(dff = experiment_df, reads = mat, profiles = profiles,
       library_selections = dataset$groups, hash_suffix = dataset$hash)
}
