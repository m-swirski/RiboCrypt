# Optional display transform of coverage tracks from a runtime-registered provider.
#
# RiboCrypt ships no transform here: a provider is resolved at run time and used only by sessions
# unlocked for the experimental feature "cov_transform" (see experimental_features.R) that switch it on
# in the browser settings. Without a provider nothing changes.
#
# Where the provider comes from (first match):
#  - option `RiboCrypt.coverage_transform`: a provider object (list, see below), the name of an
#    installed package exporting `rc_coverage_transform()`, or the path to an R file defining it;
#  - option `RiboCrypt.private_bundle_config`: path to a small DCF file (keep it chmod 600) with fields
#      bundle: path to an encrypted plugin bundle (AES-256-GCM: 12-byte IV followed by the ciphertext
#              and tag, as written by openssl::aes_gcm_encrypt; plaintext = base::serialize() of a list),
#      key:    path to the 32-byte key file (chmod 600),
#      label:  optional, the settings label;
#    the bundle's element `coverage_transform` is the provider. The bundle is decrypted only when an
#    unlocked session first switches the transform on, never at start-up or for locked sessions.
#
# Provider contract (plain list):
#  - label:     optional character(1), settings label (the config label wins).
#  - version:   character(1), part of the plot cache keys.
#  - supports:  optional function(organism) -> logical(1).
#  - transform: function(x, context) -> numeric vector of length NROW(x). `x` is a numeric vector (one
#               track) or a matrix (positions x libraries, colnames = library ids; the result is the
#               group's single track). `context` is a plain list: organism, experiment, runs, kind
#               ("library", "merged" or "collection"), mapper ("all" / "unique"), region (GRangesList(1),
#               the positions of x in order), tx_id, annotation = list(tx, cds) (GRangesList, genomic),
#               reference (genome fasta path).
#  - note:      optional function(context) -> character(1) or NULL, a short status line for the view.
#
# Observed counts are kept next to the transformed ones (profile column `count_obs`): the coverage
# export and explain mode always use observed counts. Heatmaps and the megabrowser never transform.

#' Feature id of the coverage transform in rc_experimental_features().
#' @keywords internal
#' @noRd
cov_transform_feature <- function() "cov_transform"

.rc_cov_transform_env <- new.env(parent = emptyenv())

#' Validate a provider object; returns it or NULL with a warning.
#' @keywords internal
#' @noRd
cov_transform_validate_provider <- function(provider) {
  ok <- is.list(provider) && is.function(provider$transform) &&
    (is.null(provider$supports) || is.function(provider$supports)) &&
    (is.null(provider$note) || is.function(provider$note))
  if (!ok) {
    warning("RiboCrypt coverage transform: invalid provider (needs transform())", call. = FALSE)
    return(NULL)
  }
  if (is.null(provider$version)) provider$version <- "1"
  if (is.null(provider$label) || !is.character(provider$label) || !nzchar(provider$label[1])) {
    provider$label <- "Coverage transform"
  }
  provider
}

#' Resolve an option value (object, package name or R file) into a provider (NULL when unusable).
#' @keywords internal
#' @noRd
cov_transform_resolve <- function(spec) {
  if (is.null(spec)) return(NULL)
  if (is.list(spec)) return(cov_transform_validate_provider(spec))
  if (!is.character(spec) || length(spec) != 1L || is.na(spec) || !nzchar(spec)) return(NULL)
  factory <- NULL
  if (grepl("\\.[Rr]$", spec)) {
    path <- path.expand(spec)
    if (!file.exists(path)) return(NULL)
    env <- new.env(parent = globalenv())
    ok <- tryCatch({ sys.source(path, envir = env); TRUE }, error = function(e) {
      warning("RiboCrypt coverage transform: could not load provider file", call. = FALSE); FALSE })
    if (ok && exists("rc_coverage_transform", envir = env, inherits = FALSE)) factory <- env$rc_coverage_transform
  } else if (requireNamespace(spec, quietly = TRUE)) {
    factory <- tryCatch(getExportedValue(spec, "rc_coverage_transform"), error = function(e) NULL)
  }
  if (!is.function(factory)) return(NULL)
  provider <- tryCatch(factory(), error = function(e) {
    warning("RiboCrypt coverage transform: provider failed to initialise", call. = FALSE); NULL })
  if (is.null(provider)) return(NULL)
  cov_transform_validate_provider(provider)
}

#' Read a plugin bundle config (DCF: bundle, key, label). NULL when absent or incomplete.
#' @keywords internal
#' @noRd
rc_bundle_config_read <- function(path = getOption("RiboCrypt.private_bundle_config", NULL)) {
  if (is.null(path) || !is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) return(NULL)
  path <- path.expand(path)
  if (!file.exists(path)) return(NULL)
  d <- tryCatch(read.dcf(path, all = TRUE), error = function(e) NULL)
  if (is.null(d) || !nrow(d) || !all(c("bundle", "key") %in% names(d))) return(NULL)
  cfg <- list(bundle = path.expand(trimws(d$bundle[1])), key = path.expand(trimws(d$key[1])),
              label = if ("label" %in% names(d)) trimws(d$label[1]) else NA_character_)
  if (!file.exists(cfg$bundle) || !file.exists(cfg$key)) return(NULL)
  cfg
}

#' Write an encrypted plugin bundle (see the file header for the format).
#' @param object list to store (e.g. list(coverage_transform = provider))
#' @param path output file; key: raw(32)
#' @keywords internal
#' @noRd
rc_bundle_write <- function(object, path, key) {
  stopifnot(is.raw(key), length(key) == 32L)
  e <- openssl::aes_gcm_encrypt(serialize(object, NULL), key)
  tmp <- paste0(path, ".tmp", Sys.getpid())
  con <- file(tmp, "wb"); writeBin(c(attr(e, "iv"), as.raw(e)), con); close(con)
  Sys.chmod(tmp, "0640")
  stopifnot(file.rename(tmp, path))
  invisible(path)
}

#' Decrypt and unserialize a plugin bundle (errors on a wrong key or a modified file).
#' @keywords internal
#' @noRd
rc_bundle_read <- function(path, key_path) {
  key <- readBin(key_path, "raw", 33L)
  if (length(key) != 32L) stop("plugin bundle key must be 32 bytes", call. = FALSE)
  b <- readBin(path, "raw", file.size(path))
  if (length(b) < 29L) stop("plugin bundle is too short", call. = FALSE)
  unserialize(openssl::aes_gcm_decrypt(b[-(1:12)], key, iv = b[1:12]))
}

#' Is a provider configured? (no decryption; used to decide whether to offer the switch)
#' @keywords internal
#' @noRd
cov_transform_configured <- function() {
  !is.null(getOption("RiboCrypt.coverage_transform", NULL)) || !is.null(rc_bundle_config_read())
}

#' Settings label of the configured provider (no decryption).
#' @keywords internal
#' @noRd
cov_transform_label <- function() {
  spec <- getOption("RiboCrypt.coverage_transform", NULL)
  if (is.list(spec) && is.character(spec$label) && nzchar(spec$label[1])) return(spec$label[1])
  cfg <- if (is.null(spec)) rc_bundle_config_read() else NULL
  if (!is.null(cfg) && !is.na(cfg$label) && nzchar(cfg$label)) return(cfg$label)
  "Coverage transform"
}

#' The configured provider, resolved (and for bundles decrypted) once per configuration.
#' Call only for unlocked sessions that switched the transform on.
#' @keywords internal
#' @noRd
cov_transform_provider <- function(spec = getOption("RiboCrypt.coverage_transform", NULL),
                                   bundle_config = getOption("RiboCrypt.private_bundle_config", NULL)) {
  id <- list(spec, bundle_config)
  if (identical(.rc_cov_transform_env$id, id)) return(.rc_cov_transform_env$provider)
  provider <- if (!is.null(spec)) cov_transform_resolve(spec) else {
    cfg <- rc_bundle_config_read(bundle_config)
    if (is.null(cfg)) NULL else {
      bundle <- tryCatch(rc_bundle_read(cfg$bundle, cfg$key), error = function(e) {
        warning("RiboCrypt coverage transform: could not open the plugin bundle", call. = FALSE); NULL })
      p <- if (is.list(bundle)) cov_transform_validate_provider(bundle$coverage_transform) else NULL
      if (!is.null(p) && !is.na(cfg$label) && nzchar(cfg$label)) p$label <- cfg$label
      p
    }
  }
  .rc_cov_transform_env$provider <- provider
  .rc_cov_transform_env$id <- id
  provider
}

#' Does the provider support the organism? (TRUE when it does not say.)
#' @keywords internal
#' @noRd
cov_transform_supports <- function(provider, organism) {
  if (is.null(provider)) return(FALSE)
  if (is.null(provider$supports)) return(TRUE)
  isTRUE(tryCatch(provider$supports(organism), error = function(e) FALSE))
}

#' Controller snapshot (plain list, cache safe; no functions).
#'
#' Active only when the session is unlocked for the feature, the settings switch is on and a provider
#' is configured and supports the organism. The provider is loaded only in that case.
#' @param tx GRangesList, the shown transcript; cds GRangesList, its CDS (may be empty)
#' @keywords internal
#' @noRd
cov_transform_controller <- function(input, dff, tx_id, tx = NULL, cds = NULL, mapper = "all",
                                     enabled = experimental_feature_enabled(feature = cov_transform_feature()),
                                     provider = NULL) {
  off <- list(active = FALSE)
  if (!isTRUE(enabled)) return(off)
  if (!isTRUE(browser_input_or_default(input, cov_transform_feature(), FALSE))) return(off)
  if (is.null(provider)) provider <- cov_transform_provider()
  if (is.null(provider)) return(off)
  org <- tryCatch(as.character(organism(dff)), error = function(e) NA_character_)
  if (!cov_transform_supports(provider, org)) return(off)
  exp_name <- tryCatch(as.character(name(dff)), error = function(e) NA_character_)
  reference <- tryCatch(as.character(dff@fafile), error = function(e) NA_character_)
  tc <- list(active = TRUE, version = as.character(provider$version)[1], label = provider$label,
             organism = org, experiment = exp_name, mapper = mapper, tx_id = as.character(tx_id)[1],
             tx = tx, cds = cds, reference = reference, note = NULL)
  tc
}

#' Context list handed to the provider.
#' @keywords internal
#' @noRd
cov_transform_context <- function(tc, region, runs, kind = "library", mapper = tc$mapper) {
  list(organism = tc$organism, experiment = tc$experiment, runs = as.character(runs), kind = kind,
       mapper = mapper, region = region, tx_id = tc$tx_id,
       annotation = list(tx = tc$tx, cds = tc$cds), reference = tc$reference)
}

#' Status line of the view from the provider (NULL when none or inactive).
#' @keywords internal
#' @noRd
cov_transform_note <- function(tc, runs, kind = "library", provider = cov_transform_provider()) {
  if (identical(tc$source, "track_ext")) return(tc$note)  # extra track replacement (track_extension.R)
  if (!isTRUE(tc$active) || is.null(provider) || is.null(provider$note)) return(NULL)
  ctx <- cov_transform_context(tc, NULL, runs, kind)
  x <- tryCatch(provider$note(ctx), error = function(e) NULL)
  if (!is.character(x) || !length(x) || is.na(x[1]) || !nzchar(x[1])) return(NULL)
  x[1]
}

#' Cache-key part of the transform ("off" when inactive).
#' @keywords internal
#' @noRd
cov_transform_hash <- function(tc) {
  if (!isTRUE(tc$active)) return("off")
  if (identical(tc$source, "track_ext")) return(paste("ext", track_ext_hash(tc), sep = ":"))
  paste("on", tc$version, tc$organism, tc$mapper, sep = ":")
}

#' Apply the provider to one track (vector) or one group (matrix); NULL on failure or bad output
#' (the caller then keeps the observed counts).
#' @keywords internal
#' @noRd
cov_transform_apply <- function(x, tc, region, runs, kind = "library", mapper = tc$mapper,
                                provider = cov_transform_provider()) {
  if (track_ext_is_replacement(tc)) {  # extra track values replace the coverage (track_extension.R)
    y <- track_ext_values(tc, region, runs)
    return(if (is.null(y) || length(y) != NROW(x)) NULL else y)
  }
  if (!isTRUE(tc$active) || is.null(provider)) return(NULL)
  n <- NROW(x)
  if (!n) return(NULL)
  ctx <- cov_transform_context(tc, region, runs, kind, mapper)
  y <- tryCatch(provider$transform(x, ctx), error = function(e) {
    warning("Coverage transform: ", conditionMessage(e), call. = FALSE)
    NULL
  })
  if (!is.numeric(y) || length(y) != n) return(NULL)
  y <- as.numeric(y)
  y[!is.finite(y)] <- 0
  y
}

#' Per-track transform closures for the single-library browser path.
#' @param runs character, library id per track; with_frames logical per track (only frame-coloured
#'  tracks are transformed)
#' @return list of function(x, region) or NULL per track; NULL when inactive
#' @keywords internal
#' @noRd
cov_transform_track_functions <- function(tc, runs, with_frames) {
  if (!isTRUE(tc$active) || !length(runs)) return(NULL)
  with_frames <- rep_len(as.logical(with_frames), length(runs))
  lapply(seq_along(runs), function(k) {
    if (!isTRUE(with_frames[k])) return(NULL)
    run <- runs[k]
    function(x, region) cov_transform_apply(x, tc, region, run, kind = "library")
  })
}

#' Replace a profile's counts by transformed values, keeping the observed ones in `count_obs`.
#' @param profile data.table from coveragePerTiling(withFrames = TRUE) (modified by reference)
#' @param fun function(x, region) or NULL
#' @keywords internal
#' @noRd
cov_transform_profile <- function(profile, fun, region) {
  count <- count_obs <- NULL
  if (!is.function(fun) || !nrow(profile)) return(profile)
  obs <- as.numeric(profile$count)
  y <- fun(obs, region)
  if (is.null(y)) return(profile)
  profile[, count_obs := obs]
  profile[, count := y]
  profile
}

#' Profiles with observed counts (count_obs) in `count`, for exports and explain mode.
#' @keywords internal
#' @noRd
cov_transform_observed <- function(profiles) {
  count <- count_obs <- NULL
  if (!length(profiles)) return(profiles)
  lapply(profiles, function(p) {
    if (!data.table::is.data.table(p) || !"count_obs" %in% names(p)) return(p)
    q <- data.table::copy(p)
    q[, count := count_obs]
    q[, count_obs := NULL]
    q
  })
}

#' Transform library groups of a positions x libraries matrix.
#' @param reads_mat numeric matrix, colnames = library ids
#' @param selection_indices list of column indices per group
#' @return list(transformed, observed) positions x groups matrices; groups the provider cannot
#'  transform keep their observed sums
#' @keywords internal
#' @noRd
cov_transform_group_matrix <- function(reads_mat, selection_indices, tc, region, kind = "collection") {
  observed <- vapply(selection_indices, function(idx) matrixStats::rowSums2(reads_mat, cols = idx, na.rm = TRUE),
                     numeric(nrow(reads_mat)))
  observed <- matrix(observed, nrow = nrow(reads_mat))
  transformed <- observed
  for (g in seq_along(selection_indices)) {
    idx <- selection_indices[[g]]
    sub <- if (length(idx) == ncol(reads_mat) && all(idx == seq_len(ncol(reads_mat)))) reads_mat else
      reads_mat[, idx, drop = FALSE]
    if (anyNA(sub)) sub[is.na(sub)] <- 0
    y <- cov_transform_apply(sub, tc, region, colnames(reads_mat)[idx], kind = kind)
    if (!is.null(y)) transformed[, g] <- y
  }
  list(transformed = transformed, observed = observed)
}

#' Settings row (NULL when no provider is configured).
#' @keywords internal
#' @noRd
cov_transform_settings_ui <- function(ns, configured = cov_transform_configured()) {
  if (!isTRUE(configured)) return(NULL)
  fluidRow(column(6, checkboxInput(ns(cov_transform_feature()), cov_transform_label(), FALSE)))
}

#' Status line under the browser toolbar (NULL when inactive or without a note).
#' @keywords internal
#' @noRd
cov_transform_status_ui <- function(tc) {
  if (!isTRUE(tc$active) || is.null(tc$note)) return(NULL)
  shiny::div(class = "rc-cov-transform-status", style = "font-size: 0.85em; color: #555; margin: 2px 0 0 4px;",
             shiny::icon("circle-info"), paste0(" ", tc$label, ": ", tc$note))
}
