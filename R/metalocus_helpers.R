# Meta-loci level (app v2): libraries aligned on every sampled anchor (CDS start, stop, amino-acid
# motif) from the stored collection meta tables, grouped by the rc_subset groups (paper Fig. 2F/G).
# Input product (massiveNGSpipe::meta_motif_update): <collection>/meta_collection_tables/
#   meta_collection_table_<anchor>.fst: 2 * extension rows (positions -extension .. extension - 1
#   around the anchor nt), one column per Run = summed P-sites. The anchor nt is the first nt of the
#   start codon (TIS) and of the motif, but the last nt of the stop codon (TTS, ORFik::stopSites; CDS
#   ranges include the stop codon), so TTS positions are shifted by +2 here: position 0 is always the
#   first nt of the anchor codon and frame = position %% 3 is the reading frame of the anchor.
#   motif_params.rds: list(anchors, extension, max_ranges, ...).
# Single-experiment metaplots stay in metaplots.R / page_heatmap.R.

#' Stored motif tables of a collection
#' @param dir character, the collection's meta_collection_tables directory
#' @return named character of fst paths (names = anchors), TIS and TTS first
#' @keywords internal
metalocus_motif_files <- function(dir) {
  files <- list.files(dir, pattern = "^meta_collection_table_.+\\.fst$", full.names = TRUE)
  names(files) <- sub("^meta_collection_table_(.+)\\.fst$", "\\1", basename(files))
  files[order(match(names(files), c("TIS", "TTS")), names(files), na.last = TRUE)]
}

#' Readable motif labels for the selector
#' @param anchors character, anchor names ("TIS", "TTS", amino-acid strings such as "PP")
#' @return named character: names = labels, values = anchors (selectInput choices)
#' @keywords internal
metalocus_motif_choices <- function(anchors) {
  aa <- c(A = "Ala", R = "Arg", N = "Asn", D = "Asp", C = "Cys", Q = "Gln", E = "Glu", G = "Gly",
          H = "His", I = "Ile", L = "Leu", K = "Lys", M = "Met", F = "Phe", P = "Pro", S = "Ser",
          T = "Thr", W = "Trp", Y = "Tyr", V = "Val", `*` = "Stop")
  labels <- vapply(anchors, function(a) {
    if (a == "TIS") return("Start codons (TIS)")
    if (a == "TTS") return("Stop codons (TTS)")
    letters <- strsplit(a, "")[[1]]
    if (!all(letters %in% names(aa))) return(a)
    sprintf("%s motifs (%s)", paste(aa[letters], collapse = "-"), a)
  }, character(1))
  stats::setNames(anchors, labels)
}

#' Positions (nt from the first nt of the anchor codon) of a stored motif table
#' @param n_rows integer, rows of the table (2 * extension)
#' @param anchor character, motif name ("TTS" tables are anchored on the last stop codon nt)
#' @return integer, -extension .. extension - 1 (TTS: shifted by +2)
#' @keywords internal
metalocus_positions <- function(n_rows, anchor = "TIS") {
  seq.int(-(n_rows %/% 2L), length.out = n_rows) + if (identical(anchor, "TTS")) 2L else 0L
}

#' Library groups of a subset restricted to the libraries of a motif table
#' @param subset rc_subset or NULL (NULL = every library as one group "All")
#' @param runs character, Run columns of the motif table
#' @return data.table(Run, group) with group a factor in subset order; attribute
#' "missing" = subset Runs without a column in the table
#' @keywords internal
metalocus_groups <- function(subset, runs) {
  tab <- if (is.null(subset)) {
    data.table::data.table(Run = runs, group = "All")
  } else rc_subset_table(subset)
  levels <- unique(tab$group)
  missing <- tab$Run[!tab$Run %in% runs]
  tab <- tab[tab$Run %in% runs]
  tab[, group := factor(group, levels = levels[levels %in% group])]
  data.table::setattr(tab, "missing", missing)
  tab
}

#' Paper Fig. 2F colour value: brightness = P-sites per codon, lifted by frame excess
#'
#' Codon k covers positions 3k .. 3k + 2 from the anchor. Brightness is the codon's P-sites
#' scaled to the library's 99th percentile codon (sqrt); a nucleotide is lifted to full intensity
#' by its share above 1/3 of its codon (pseudocount 3, dead band 0.05), so frame periodicity is
#' bright only where it exists and frame-flat regions show no stripes.
#' @param m numeric matrix, libraries x positions (raw P-sites, positions as column names)
#' @return numeric matrix in [0, 1] of the same shape
#' @keywords internal
metalocus_codon_intensity <- function(m) {
  pos <- as.integer(colnames(m))
  codon <- match(pos %/% 3L, unique(pos %/% 3L))
  indicator <- matrix(0, length(pos), max(codon))
  indicator[cbind(seq_along(pos), codon)] <- 1
  codon_sum <- m %*% indicator
  ct <- codon_sum[, codon, drop = FALSE]
  k3 <- tabulate(codon)[codon]
  excess <- pmax((m + 3) / (ct + 3 * rep(k3, each = nrow(m))) - 1 / 3, 0) / (2 / 3)
  excess <- pmin(pmax(excess - 0.05, 0) * 3.5, 1)
  q99 <- matrixStats::rowQuantiles(codon_sum, probs = 0.99)
  bright <- pmin(sqrt(ct / pmax(q99, 1e-9)) * 1.6, 1)
  out <- bright * (0.25 + 0.75 * excess)
  dimnames(out) <- dimnames(m)
  out
}

#' Default region for frame shares: the coding side of the anchor
#' @param anchor character, motif name
#' @param window integer(2), plotted window
#' @param flank integer, nt next to the anchor left out (initiation / termination peak)
#' @return integer(2) positions (inside the window)
#' @keywords internal
metalocus_frame_region <- function(anchor, window, flank = 15L) {
  region <- switch(anchor, TIS = c(flank, window[2]), TTS = c(window[1], -flank), window)
  if (region[1] > region[2]) region <- window
  as.integer(region)
}

#' Positions of the expected P-site peak of an anchor (nt from the first nt of the anchor codon)
#'
#' Start codons: the initiating ribosome has the start codon in its P-site (0..2). Stop codons: the
#' terminating ribosome has the stop codon in its A-site, so its P-site is on the last sense codon
#' (-3..-1; human collection: 11.3x the mean at -3, 0.3-1.7x on the stop codon itself). Amino-acid
#' motifs (stored tables such as "PP"): all codons of the motif (0..3k-1), as the Pro-Pro pause of
#' the Global level. Anything else: the anchor codon.
#' @param anchor character, "TIS", "TTS" or a motif name
#' @return integer positions
#' @keywords internal
metalocus_peak_positions <- function(anchor = "TIS") {
  if (identical(anchor, "TTS")) return(-3:-1)
  if (length(anchor) == 1L && !is.na(anchor) && !anchor %in% c("TIS", "TTS") &&
      grepl("^[ACDEFGHIKLMNPQRSTVWY*]{2,}$", anchor)) return(seq.int(0L, 3L * nchar(anchor) - 1L))
  0:2
}

#' Axis title of the peak score: says which positions are scored against what
#' @param at integer positions (metalocus_peak_positions())
#' @return character(1)
#' @keywords internal
metalocus_peak_label <- function(at = 0:2) {
  sprintf("Peak score<br>(nt %d to %d / window mean)", min(at), max(at))
}

#' Everything one meta-loci view needs, from a raw library x position count matrix (any source)
#' @param counts numeric matrix, libraries (rows, named by Run) x positions (columns named by
#' position from the anchor codon)
#' @param groups data.table(Run, group) from metalocus_groups()
#' @param normalise see libmatrix_normalise()
#' @param order_by see libmatrix_row_order()
#' @param anchor character, anchor name (frame region)
#' @param min_psites numeric, libraries with fewer P-sites in the window (and empty ones) are left out
#' @param key character, cache key of the source
#' @return rc_libmatrix (libmatrix()) plus intensity, profile, frame_share, region, peak (named
#' peak score per library) and peak_at (positions scored, metalocus_peak_positions())
#' @keywords internal
metalocus_view <- function(counts, groups, normalise = "share", order_by = "anchor", anchor = "TIS",
                           min_psites = 0, key = "") {
  peak_at <- metalocus_peak_positions(anchor)
  res <- libmatrix(counts, groups, normalise = normalise, order_by = order_by, min_counts = min_psites, key = key,
                   peak_at = peak_at)
  res$region <- metalocus_frame_region(anchor, range(res$positions))
  res$intensity <- metalocus_codon_intensity(res$counts)
  res$profile <- libmatrix_group_profile(res$values, res$groups$group)
  res$frame_share <- libmatrix_frame_share(res$counts, res$groups$group, res$region)
  res$peak_at <- peak_at
  res$peak <- libmatrix_peak_score(res$counts, peak_at)
  res
}

#' Meta-loci view from a stored motif table (reads only the window rows and subset columns)
#' @param file character, motif table fst
#' @inheritParams metalocus_view
#' @param window integer(2), positions
#' @return see metalocus_view()
#' @keywords internal
metalocus_compute <- function(file, groups, window, normalise = "share", order_by = "anchor",
                              anchor = "TIS", min_psites = 0) {
  metalocus_view(metalocus_read(file, groups$Run, window, anchor), groups, normalise, order_by, anchor,
                 min_psites, key = libmatrix_cache_key(c(file, file.mtime(file)), NULL, window))
}

#' Wide download table of the plotted per-library values
#' @param res list from metalocus_compute()
#' @return data.table(Run, group, <position columns>)
#' @keywords internal
metalocus_library_table <- function(res) {
  cbind(data.table::data.table(Run = rownames(res$values), group = as.character(res$groups$group)),
        data.table::as.data.table(res$values))
}

#' Heatmap of libraries (rows, grouped) x positions with the peak score side bar
#' @param res list from metalocus_view()
#' @param mode "frame" (paper encoding, black to green) or "value" (normalised values)
#' @param cap integer, maximum display rows (rows beyond are averaged within group)
#' @return plotly object
#' @keywords internal
metalocus_heatmap_plot <- function(res, mode = c("frame", "value"), cap = 1500L) {
  mode <- match.arg(mode)
  z <- if (mode == "frame") res$intensity else res$values
  diverging <- mode == "value" && res$normalise == "z"
  colorscale <- if (mode == "frame") list(c(0, "#0b0b0d"), c(1, "#39FF14")) else if (diverging) "RdBu" else "Viridis"
  zlim <- if (mode == "frame") c(0, 1) else if (diverging) c(-1, 1) * max(abs(stats::quantile(z, c(0.005, 0.995), names = FALSE))) else
    c(0, stats::quantile(z, 0.995, names = FALSE))
  side <- if (all(is.na(res$peak))) NULL else res$peak
  libmatrix_heatmap_plot(z, res$groups$group, colorscale, zlim, cap, side = side,
                         side_title = metalocus_peak_label(res$peak_at %||% 0:2), showscale = mode == "value", reversescale = diverging, source = "metalocus_heatmap")
}

#' Axis label of a normalisation
#' @keywords internal
metalocus_value_label <- function(normalise) {
  c(share = "Mean share", z = "Mean z", raw = "Mean P-sites")[[normalise]]
}
