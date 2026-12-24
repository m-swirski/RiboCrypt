getRiboProfile <- function(grl, footprints, kmers = 1, kmers_type = "mean",
                           extended_range = NULL, transform = NULL) {
  count <- NULL; genes <- NULL # Avoid data.table warning
  not_coverage <- is(footprints, "GenomicRanges") |
    is(footprints, "GAlignments") | is(footprints, "GAlignmentPairs")
  if (kmers == 1) {
    footprints <- rc_coverage_cached(grl, footprints, TRUE, function() coveragePerTiling(
                                    grl,
                                    if(not_coverage){
                                      subsetByOverlaps(footprints, grl)}
                                    else {footprints},
                                    as.data.table = TRUE,
                                    withFrames=TRUE, is.sorted = TRUE))
    footprints <- cov_transform_profile(footprints, transform, grl)
    footprints[, frame := as.factor(frame)]
  } else{
    if (is.null(extended_range)) {
      extended_range <- grl %>% extendLeaders(kmers * 3) %>% extendTrailers(kmers * 3)
    }
    footprints <- rc_coverage_cached(extended_range, footprints, TRUE, function() coveragePerTiling(
                                    extended_range,
                                    if(not_coverage) {
                                      subsetByOverlaps(footprints, grl)}
                                    else {footprints},
                                    as.data.table = TRUE, withFrames=TRUE, is.sorted = TRUE))
    footprints <- cov_transform_profile(footprints, transform, extended_range)
    footprints[, frame := as.factor(frame)]
    footprints[, genes := as.factor(genes)]

    footprints <- smoothenSingleSampCoverage(footprints, kmers)
  }
  return(footprints)
}

smoothenSingleSampCoverage <- function(dt, kmer, kmers_type = "mean") {
  count_obs <- NULL
  dt[, count := as.numeric(count)]
  dt[,count := get(paste("froll", kmers_type, sep = ""))(count, kmer, fill = 0, align = "center"), by = list(genes, frame)]
  if ("count_obs" %in% names(dt)) {
    dt[, count_obs := get(paste("froll", kmers_type, sep = ""))(count_obs, kmer, fill = 0, align = "center"), by = list(genes, frame)]
  }
  dt <- dt[(kmer*3 + 1):(nrow(dt) - kmer*3)]
  dt[, position := 1:nrow(dt)]
  return(dt)
}

smoothenMultiSampCoverage <- function(dt, kmer, kmers_type = "mean", split_by_frame = FALSE) {
  count_obs <- NULL
  dt[, count := as.numeric(count)]
  roll_fun <- get(paste("froll", kmers_type, sep = ""))
  has_obs <- "count_obs" %in% names(dt)  # observed counts kept next to transformed ones
  if (split_by_frame) {
    if (!("frame" %in% colnames(dt))) {
      dt[, frame := rep(seq(0, 2), length.out = nrow(dt))]
    }
    if (has_obs) dt[, count_obs := roll_fun(as.numeric(count_obs), kmer, fill = 0, align = "center"), by = .(library, frame)]
    return(dt[,count := roll_fun(count, kmer, fill = 0, align = "center"), by = .(library, frame)])
  }
  if (has_obs) dt[, count_obs := roll_fun(as.numeric(count_obs), kmer, fill = 0, align = "center"), by = library]
  return(dt[,count := roll_fun(count, kmer, fill = 0, align = "center"), by = library])
}

multiSampleBinRows <- function(mat, ratio = 9, split_by_frame = FALSE, frame_phase = NULL) {
  if (nrow(mat) <= ratio) return(mat)
  if (!is.matrix(mat)) mat <- as.matrix(mat)
  if (isTRUE(split_by_frame)) {
    # Bin consecutive codons, retaining a separate row for each phase.
    codons <- ceiling(ratio / 3)
    pos <- seq_len(nrow(mat)) - 1L
    if (!is.null(frame_phase)) {
      groups <- (pos %/% (3L * codons)) * 3L + frame_phase + 1L
      sums <- rowsum(mat, groups, reorder = TRUE)
      out <- matrix(0, (max(pos) %/% (3L * codons) + 1L) * 3L, ncol(mat),
                    dimnames = list(NULL, colnames(mat)))
      out[as.integer(rownames(sums)), ] <- sums
      attr(out, "frame_cell_present") <- tabulate(groups, nbins = nrow(out)) > 0L
      return(out)
    }
    groups <- (pos %/% (3L * codons)) * 3L + (pos %% 3L) + 1L
    return(rowsum(mat, group = groups, reorder = TRUE))
  }
  # Aggregate sum
  k <- (seq_len(nrow(mat)) - 1L) %/% ratio + 1L
  return(rowsum(mat, group = k, reorder = FALSE))
}

#' Get coverage profile
#'
#' @param grl a GRangesList
#' @param reads GRanges
#' @param kmers 1
#' @param kmers_type "mean"
#' @return data.table of coverage
#' @importFrom dplyr `%>%`
#' @keywords internal
getCoverageProfile <- function(grl, reads, kmers = 1, kmers_type = "mean",
                               extended_range = NULL) {
  not_coverage <- is(reads, "GenomicRanges") |
    is(reads, "GAlignments") | is(reads, "GAlignmentPairs")
  if (kmers == 1) {
    coverage <- rc_coverage_cached(grl, reads, FALSE, function() coveragePerTiling(
                                  grl,
                                  if(not_coverage) {
                                    subsetByOverlaps(reads, grl)}
                                  else {reads},
      as.data.table = TRUE, is.sorted = TRUE))
  } else {
    count <- NULL; genes <- NULL # Avoid data.table warning
    if (is.null(extended_range)) {
      extended_range <- grl %>% extendLeaders(kmers * 3) %>% extendTrailers(kmers * 3)
    }
    coverage <- rc_coverage_cached(extended_range, reads, FALSE, function() coveragePerTiling(
                                  extended_range,
                                  if(not_coverage) {
                                    subsetByOverlaps(reads, grl)}
                                  else {reads},
                                  as.data.table = TRUE, is.sorted = TRUE))
    coverage$count <- as.numeric(coverage$count)
    coverage$genes <- as.factor(coverage$genes)
    coverage <- coverage[,count := get(paste("froll",kmers_type, sep = ""))(count, kmers, fill = 0, align = "center"), by = genes]
    coverage <- coverage[(kmers*3 + 1):(nrow(coverage) - kmers*3)]
    coverage[, position := seq.int(nrow(coverage))]
  }
  return(coverage)
}

getProfileWrapper <- function(display_range, reads, withFrames, kmers = 1, log_scale = FALSE,
                              kmers_type = "mean", type = "lines", frames_subset = "all",
                              extended_range = NULL, transform = NULL) {
  count_obs <- NULL
  if (withFrames) {
    profile <- getRiboProfile(display_range, reads, kmers, kmers_type = kmers_type,
                              extended_range = extended_range, transform = transform)
    if (all(frames_subset != "all")) {
      color_options <- c("red", "green", "blue")
      frame_to_use <- which(color_options %in% frames_subset) - 1
      profile <- profile[!(frame %in% frame_to_use), count := 0]
      if ("count_obs" %in% names(profile)) profile[!(frame %in% frame_to_use), count_obs := 0]
    }
  } else {
    profile <- getCoverageProfile(display_range, reads, kmers, kmers_type = kmers_type,
                                  extended_range = extended_range)
  }
  if (log_scale) {
    profile[, count := log2(count + 1)]
    if ("count_obs" %in% names(profile)) profile[, count_obs := log2(count_obs + 1)]
  }
  return(profile)
}


getProfileAnimate <- function(display_range, reads, withFrames, kmers = 1, kmers_type = "mean") {
  if (withFrames) {
    profile <- getRiboProfile(display_range, reads, kmers, kmers_type = kmers_type)

  } else {
    not_coverage <- is(reads, "GenomicRanges") |
      is(reads, "GAlignments") | is(reads, "GAlignmentPairs")
    profile <- coveragePerTiling(display_range, if(not_coverage) {
      subsetByOverlaps(reads, display_range)}
      else {reads}, as.data.table = TRUE)
  }
  profile
}
