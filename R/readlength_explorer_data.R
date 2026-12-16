# Read-length and offset explorer (app v2 phase 3, QC > Read lengths): data layer.
#
# Source: the collection frame table (QC_STATS/frames_per_library_length.fst, read by qc_frames_table(); one row
# per Run x mapper x read length with P-site frame counts after shifting and the P-site offset used) or, for
# collections without it, whatever qc_collection_data() found. Nothing is computed from reads.
# Three matrices [library x read length]: share of the library's P-sites (%), frame-0 share of the length, and
# the P-site offset used (nt from the 5' end, positive).

#' Read lengths shown: lengths holding at least `min_share` \% of the P-sites in at least 0.5 \% of the libraries
#' (at least one library)
#' @keywords internal
readlength_explorer_lengths <- function(len, min_share = 1, min_lib_share = 0.005) {
  if (!nrow(len)) return(integer())
  tot <- len[, .(read_length, share = 100 * psites / max(sum(psites), 1)), by = Run]
  n <- tot[share >= min_share, .N, by = read_length]
  sort(n[N >= max(1, ceiling(min_lib_share * data.table::uniqueN(len$Run)))]$read_length)
}

#' Matrices of the explorer
#'
#' @param len data.table(Run, mapper, read_length, psites, frame0, frame1, frame2, offset) (qc_length_table())
#' @param mapper "all" or "unique"
#' @param runs character or NULL: libraries (rows, in this order); default all of `len`
#' @return list(share, frame0, offset, psites, best0 (1 = frame 0 is the best frame) = matrices [Run x read length],
#'  depth = P-sites per Run)
#' @keywords internal
readlength_explorer_matrices <- function(len, mapper = "all", runs = NULL) {
  mapper_type <- mapper
  sel <- len[len$mapper == mapper_type]
  if (!is.null(runs)) sel <- sel[Run %in% runs]
  if (is.null(runs)) runs <- unique(sel$Run) else runs <- runs[runs %in% sel$Run]
  lengths <- sort(unique(sel$read_length))
  blank <- matrix(NA_real_, length(runs), length(lengths), dimnames = list(runs, lengths))
  if (!length(runs)) return(list(share = blank, frame0 = blank, offset = blank, psites = blank, best0 = blank, depth = numeric()))
  i <- cbind(match(sel$Run, runs), match(sel$read_length, lengths))
  ps <- blank; ps[i] <- sel$psites
  f0 <- blank; f0[i] <- ifelse(sel$psites > 0, sel$frame0 / sel$psites, NA_real_)
  off <- blank; off[i] <- abs(sel$offset)
  b0 <- blank; b0[i] <- as.numeric(sel$frame0 >= pmax(sel$frame1, sel$frame2))
  depth <- rowSums(ps, na.rm = TRUE)
  share <- 100 * ps / pmax(depth, 1)
  list(share = share, frame0 = f0, offset = off, psites = ps, best0 = b0, depth = depth)
}

#' Row table of the explorer: one row per library with its group, sort keys and annotations
#'
#' @param mats readlength_explorer_matrices()
#' @param qc data.table(Run, study, grade, INHIBITOR, ...) (QC table of the collection)
#' @param groups data.table(Run, group) of the selection, or NULL
#' @return data.table(Run, study, inhibitor, grade, selection, depth, main_length, frame0_main, main_offset)
#' @keywords internal
readlength_explorer_rows <- function(mats, qc, groups = NULL) {
  runs <- rownames(mats$share)
  q <- qc[match(runs, qc$Run)]
  top <- if (length(runs)) max.col(replace(mats$psites, is.na(mats$psites), -1), ties.method = "first") else integer()
  pick <- function(m) if (length(runs)) m[cbind(seq_along(runs), top)] else numeric()
  chr <- function(x, empty) { x <- as.character(x); x[is.na(x) | !nzchar(x)] <- empty; x }
  out <- data.table::data.table(
    Run = runs, study = chr(q$study, "unknown"),
    inhibitor = as.character(rc_inhibitor_class(q$INHIBITOR)),
    inhibitor_label = chr(q$INHIBITOR, "none"),
    grade = chr(q$grade, "not graded"),
    selection = if (is.null(groups)) "All" else chr(groups$group[match(runs, groups$Run)], "Not in selection"),
    depth = unname(mats$depth),
    main_length = as.integer(colnames(mats$share))[top],
    frame0_main = pick(mats$frame0), main_offset = pick(mats$offset))
  out
}

#' Order of the rows: by group, then by the sort key inside each group
#'
#' @param rows readlength_explorer_rows()
#' @param group_by "selection", "study", "inhibitor", "grade" or "none"
#' @param sort_by "main_length", "frame0_main", "depth" or "study"
#' @param group_levels optional order of the groups (e.g. the selection's group order)
#' @return list(order = integer row order, group = character per ordered row)
#' @keywords internal
readlength_explorer_order <- function(rows, group_by = "selection", sort_by = "main_length", group_levels = NULL) {
  g <- if (identical(group_by, "none")) rep("All", nrow(rows)) else as.character(rows[[group_by]])
  lev <- group_levels %||% if (identical(group_by, "inhibitor")) levels(rc_inhibitor_class("")) else
    names(sort(table(g), decreasing = TRUE))
  lev <- unique(c(intersect(lev, g), setdiff(unique(g), lev)))
  key <- switch(sort_by,
    main_length = order(match(g, lev), rows$main_length, -rows$frame0_main, rows$study, rows$Run),
    frame0_main = order(match(g, lev), -rows$frame0_main, rows$Run),
    depth = order(match(g, lev), -rows$depth, rows$Run),
    study = order(match(g, lev), rows$study, rows$main_length, rows$Run),
    stop("unknown sort key"))
  list(order = key, group = g[key], levels = lev)
}

#' Bin ordered rows so that at most `max_rows` rows are drawn (never across groups)
#'
#' Above `max_rows` libraries a heatmap row stands for `k` neighbouring libraries of the same group: share = mean,
#' frame-0 share = P-site-weighted mean, offset = the most common offset (ties: the smaller). With `k` = 1 the
#' matrices are returned in the given order.
#' @param mats readlength_explorer_matrices()
#' @param ord readlength_explorer_order()
#' @param max_rows integer
#' @return list(share, frame0, offset (matrices [row x length]), group, n (libraries per row), runs (list of Runs
#'  per row), k)
#' @keywords internal
readlength_explorer_bin <- function(mats, ord, max_rows = 600L) {
  o <- ord$order; g <- ord$group
  n <- length(o)
  k <- max(1L, ceiling(n / max_rows))
  runs <- rownames(mats$share)[o]
  if (k == 1L) {
    return(list(share = mats$share[o, , drop = FALSE], frame0 = mats$frame0[o, , drop = FALSE],
                offset = mats$offset[o, , drop = FALSE], group = g, n = rep(1L, n), runs = as.list(runs), k = 1L))
  }
  within <- stats::ave(seq_len(n), g, FUN = seq_along)
  bin <- paste(match(g, unique(g)), (within - 1L) %/% k)
  bin <- match(bin, unique(bin))
  nb <- max(bin)
  size <- tabulate(bin, nb)
  ps <- mats$psites[o, , drop = FALSE]; ps0 <- replace(ps, is.na(ps), 0)
  sh <- mats$share[o, , drop = FALSE]
  f0 <- mats$frame0[o, , drop = FALSE]
  used <- rowsum(1 * !is.na(ps), bin, reorder = TRUE)
  share <- rowsum(replace(sh, is.na(sh), 0), bin, reorder = TRUE) / size
  share[used == 0] <- NA
  frame0 <- rowsum(replace(f0 * ps, is.na(f0 * ps), 0), bin, reorder = TRUE) / rowsum(ps0 * !is.na(f0), bin, reorder = TRUE)
  frame0[!is.finite(frame0)] <- NA
  off <- mats$offset[o, , drop = FALSE]
  offset <- matrix(NA_real_, nb, ncol(off))
  best_n <- matrix(0, nb, ncol(off))
  for (v in sort(unique(off[!is.na(off)]), decreasing = TRUE)) {
    cnt <- rowsum(1 * (!is.na(off) & off == v), bin, reorder = TRUE)
    take <- cnt >= best_n & cnt > 0
    offset[take] <- v
    best_n <- pmax(best_n, cnt)
  }
  dimnames(share) <- dimnames(frame0) <- dimnames(offset) <- list(NULL, colnames(sh))
  list(share = share, frame0 = frame0, offset = offset, group = g[!duplicated(bin)], n = size,
       runs = unname(split(runs, bin)), k = k)
}

#' Which read lengths can be trusted in a selection: one row per read length, the study as the unit
#'
#' Per study the median over its libraries; over studies the median and quartiles. `libs_frame0_best` = share of
#' the libraries using the length in which frame 0 is the best frame; `offset_agree` = share of those libraries
#' with the most common offset. Verdict: "trusted" (study-median frame-0 share >= `good` and frame 0 best in at
#' least 80 \% of the libraries), "weak" (frame-0 share < `weak` or frame 0 best in under half), else "mixed";
#' lengths used by fewer than `min_libs` libraries are "rare".
#' @param mats readlength_explorer_matrices() (rows = the libraries to summarise)
#' @param study character per row
#' @param good,weak frame-0 share thresholds (the QC grade B threshold and one third + margin)
#' @return data.table(read_length, n_libs, n_studies, share, share_q25, share_q75, frame0, frame0_q25, frame0_q75,
#'  libs_frame0_best, offset, offset_agree, verdict)
#' @keywords internal
readlength_explorer_trust <- function(mats, study, good = qc_grade_thresholds()$B$frame0_top, weak = 0.40, min_libs = 3L) {
  lengths <- as.integer(colnames(mats$share))
  if (!length(lengths) || !nrow(mats$share)) return(data.table::data.table())
  study <- as.character(study)
  med_by_study <- function(m) {
    idx <- split(seq_len(nrow(m)), study)
    t(vapply(idx, function(i) matrixStats::colMedians(m[i, , drop = FALSE], na.rm = TRUE), numeric(ncol(m))))
  }
  q <- function(m) matrixStats::colQuantiles(m, probs = c(0.25, 0.5, 0.75), na.rm = TRUE, drop = FALSE)
  sh <- q(med_by_study(replace(mats$share, is.na(mats$share), 0)))
  f0s <- med_by_study(mats$frame0)
  f0 <- q(f0s)
  used <- !is.na(mats$psites) & mats$psites > 0
  n_libs <- colSums(used)
  best <- vapply(seq_along(lengths), function(j) {
    u <- used[, j]; if (!any(u)) return(NA_real_)
    mean(mats$best0[u, j] == 1, na.rm = TRUE)
  }, numeric(1))
  off <- lapply(seq_along(lengths), function(j) {
    v <- mats$offset[used[, j], j]; v <- v[!is.na(v)]
    if (!length(v)) return(c(NA_real_, NA_real_))
    t <- table(v); c(as.numeric(names(t)[which.max(t)]), max(t) / length(v))
  })
  out <- data.table::data.table(
    read_length = lengths, n_libs = as.integer(n_libs), n_studies = as.integer(colSums(!is.na(f0s))),
    share = sh[, 2], share_q25 = sh[, 1], share_q75 = sh[, 3],
    frame0 = f0[, 2], frame0_q25 = f0[, 1], frame0_q75 = f0[, 3], libs_frame0_best = best,
    offset = vapply(off, `[`, numeric(1), 1L), offset_agree = vapply(off, `[`, numeric(1), 2L))
  out[, verdict := data.table::fifelse(n_libs < min_libs, "rare",
                   data.table::fifelse(!is.na(frame0) & frame0 >= good & libs_frame0_best >= 0.8, "trusted",
                   data.table::fifelse(is.na(frame0) | frame0 < weak | libs_frame0_best < 0.5, "weak", "mixed")))]
  out[]
}
