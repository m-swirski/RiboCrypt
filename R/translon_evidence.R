# Translon evidence (app v2, Translons -> card): the evidence columns of one translon, and
# start-site support from translation-initiation (TI) libraries, after Michał Świrski's note (a)
# (H011, 2026-12-01): rank / flag near-cognate starts by the TI-track signal at the start codon.
#
# TI measure (H011 definition): TI P-sites on the start codon (+0..+2, summed) divided by the mean
# TI P-sites per nt over the background region (the transcript's 5' leader when the start lies in
# it, else the transcript's exons), excluding +-6 nt around the start. "strong" = ratio >= 15 and
# >= 3 reads, "peak" = ratio >= 5 and >= 3 reads, "none" otherwise, "low coverage" when the
# background region has < 20 TI reads. Sources: the optional product translon_ti_support.fst,
# else on demand from the organism's TI merged track (<all_merged-Org>_TI/bigwig).

#' Evidence rows of one translon (only columns the table has)
#' @param row one-row data.table from translon_prepare_table
#' @return data.table(label, value, help)
#' @keywords internal
translon_evidence_items <- function(row) {
  stopifnot(nrow(row) == 1L)
  has <- function(col) col %in% names(row) && length(row[[col]]) == 1L && !is.na(row[[col]])
  num <- function(v, digits = 2) formatC(v, format = "f", digits = digits, big.mark = ",")
  items <- list(
    if (has("rc_psites")) c("P-sites", num(row$rc_psites, 0), "P-sites in the translon in the merged track of all libraries (F1 + F2 + F3)"),
    if (has("rc_frame_share")) c("In-frame share", sprintf("%.0f%%", 100 * row$rc_frame_share), "Share of the translon's P-sites in its own reading frame (F1 / P-sites); 33% = no frame preference"),
    if (has("ORFScores")) c("ORF score", num(row$ORFScores), "ORFik ORFscore: frame-1 enrichment over frames 2 and 3 (log2 scale, > 0 = in-frame)"),
    if (has("frame_bias")) c("Frame bias", num(row$frame_bias), "Frame bias of the P-sites as stored by the translon caller"),
    if (has("up.ORFScores")) c("ORF score upstream", num(row$up.ORFScores), "ORF score of the window upstream of the start (low = the signal starts at the start codon)"),
    if (has("down.ORFScores")) c("ORF score downstream", num(row$down.ORFScores), "ORF score of the window after the stop (low = the signal ends at the stop codon)"),
    if (has("mapability_score")) c("Mappability", sprintf("%.0f%%", 100 * row$mapability_score), "Share of the translon that is uniquely mappable"),
    if (has("phyloCSF_score")) c("PhyloCSF", num(row$phyloCSF_score), "PhyloCSF coding-conservation score (> 0 = codon substitutions look coding)"),
    if (has("phyloP_score")) c("PhyloP", num(row$phyloP_score), "Mean phyloP nucleotide conservation"),
    if (has("loc_prediction")) c("Localisation", sprintf("%s%s", row$loc_prediction, if (has("loc_prediction_score")) sprintf(" (%.2f)", row$loc_prediction_score) else ""),
                                  "Predicted subcellular localisation of the peptide (score 0-1)"),
    if (has("primary_isoform_method")) c("Primary isoform", row$primary_isoform_method, "How the transcript was chosen as the gene's primary isoform (tier tables, 2026-11-30)"),
    if (has("library")) c("Called from", row$library, "Merged track the translon was called from"))
  items <- items[!vapply(items, is.null, logical(1))]
  if (!length(items)) return(data.table::data.table(label = character(), value = character(), help = character()))
  data.table::data.table(label = vapply(items, `[`, "", 1), value = vapply(items, `[`, "", 2), help = vapply(items, `[`, "", 3))
}

#' Help text of the start-site support (numbers and caveat from M. Świrski's H011)
#' @keywords internal
translon_ti_help <- function() {
  paste("Start-site support (after M. Świrski): P-sites of translation-initiation libraries",
        "(harringtonine / lactimidomycin) on the start codon, relative to the mean per nt over the 5' leader",
        "(or the transcript when the start is not in the leader), +-6 nt around the start excluded.",
        "Strong = ratio >= 15 and >= 3 reads; peak = ratio >= 5 and >= 3 reads; low coverage = < 20 TI reads in the background region.",
        "Human uORF calls: the odds ratio of a strong TI peak (called vs uncalled starts) is 0.45 for CTG relative to ATG;",
        "In ORFs with several called starts, a called ATG is the best-TI start 71% of the time, a called CTG 31% of the time.",
        "Caveat: the called set is partly circular (the calls come from a merged track that includes the TI libraries, and",
        "callers already prefer ATG and TI-like peaks), and initiation inhibitors may capture near-cognate initiation less well.")
}

#' Classify TI support
#' @param start_reads numeric, TI P-sites on the start codon
#' @param background numeric, mean TI P-sites per nt over the background region
#' @param background_reads numeric, TI reads in the background region
#' @return character: "strong", "peak", "none", "low coverage"
#' @keywords internal
translon_ti_classify <- function(start_reads, background, background_reads, strong = 15, peak = 5,
                                 min_reads = 3, min_background_reads = 20) {
  ratio <- translon_ti_ratio(start_reads, background)
  out <- ifelse(start_reads >= min_reads & ratio >= strong, "strong",
                ifelse(start_reads >= min_reads & ratio >= peak, "peak", "none"))
  out[is.na(background_reads) | background_reads < min_background_reads] <- "low coverage"
  out
}

#' TI ratio (start reads / background per nt; background 0 -> pseudo 1 / 10 nt)
#' @keywords internal
translon_ti_ratio <- function(start_reads, background) start_reads / pmax(background, 0.1)

#' Flag: near-cognate start without TI support
#' @keywords internal
translon_ti_flag <- function(start_class, ti_support) {
  start_class %in% c("near-cognate", "other") & ti_support %in% "none"
}

#' Sum of bigWig scores over query ranges (score * overlap width)
#' @param cov GRanges with `score` (bigWig import, constant score per interval)
#' @param query GRanges
#' @return numeric, one sum per query range
#' @keywords internal
translon_ti_sum <- function(cov, query) {
  out <- numeric(length(query))
  if (!length(cov) || !length(query)) return(out)
  hits <- GenomicRanges::findOverlaps(query, cov, ignore.strand = TRUE)
  if (!length(hits)) return(out)
  q <- query[S4Vectors::queryHits(hits)]
  s <- cov[S4Vectors::subjectHits(hits)]
  w <- pmax(0L, pmin(GenomicRanges::end(q), GenomicRanges::end(s)) - pmax(GenomicRanges::start(q), GenomicRanges::start(s)) + 1L)
  sums <- tapply(abs(s$score) * w, S4Vectors::queryHits(hits), sum)
  out[as.integer(names(sums))] <- sums
  out
}

#' Candidate starts of a translon: rows of the same transcript that share its stop codon
#' @param x output of translon_prepare_table
#' @param i integer, row of x (not rc_row)
#' @param stops character, stop key per row of x (translon_stop_keys), or NULL: computed only for the rows
#'  of the translon's transcript (same result; parsing all 60,784 coordinates of the human table took ~0.8 s
#'  per card)
#' @return integer rows of x (i included)
#' @keywords internal
translon_ti_candidates <- function(x, i, stops = NULL) {
  tx <- if ("ensembl_tx_name" %in% names(x)) x$ensembl_tx_name else rep("", nrow(x))
  if (!is.null(stops)) return(which(tx == tx[i] & stops == stops[i] & !is.na(stops)))
  same <- which(tx == tx[i])
  if (!length(same)) return(integer())
  stops <- translon_stop_keys(x$coordinates[same])
  own <- translon_stop_keys(x$coordinates[i])
  same[which(stops == own & !is.na(stops))]
}

#' Stop key per translon: "seqnames:stop:strand" from the coordinates column
#' @keywords internal
translon_stop_keys <- function(coordinates) {
  p <- translon_parse_coordinates(coordinates)
  ifelse(is.na(p$start), NA_character_,
         paste(p$seqnames, ifelse(p$strand == "-", p$start, p$end), p$strand, sep = ":"))
}

#' TI track files of an organism: options(RiboCrypt.translon_ti_track = directory with
#' bigwig/all_{forward,reverse}.bigWig, optionally named by organism), else the sibling
#' `<merged experiment directory>_TI`
#' @param merged_dir character, resFolder of all_merged-<Organism>
#' @param organism character
#' @return named character (forward, reverse) or NULL
#' @keywords internal
translon_ti_track_files <- function(merged_dir, organism = NULL, option = getOption("RiboCrypt.translon_ti_track")) {
  dirs <- character()
  if (is.character(option) && length(option)) {
    if (!is.null(names(option))) option <- option[names(option) %in% c(organism, gsub(" ", "_", organism))]
    dirs <- c(dirs, unname(option))
  }
  if (length(merged_dir) == 1L && !is.na(merged_dir)) dirs <- c(dirs, paste0(sub("/+$", "", merged_dir), "_TI"))
  for (d in path.expand(dirs)) {
    f <- c(forward = file.path(d, "bigwig", "all_forward.bigWig"), reverse = file.path(d, "bigwig", "all_reverse.bigWig"))
    if (all(file.exists(f))) return(f)
  }
  NULL
}

#' Path of the optional TI support product: options(RiboCrypt.translon_ti_support = file / directory,
#' optionally named by organism), else `<reference>/predicted_translons/translon_ti_support.fst`
#' @keywords internal
translon_ti_product_path <- function(ref_dir, organism = NULL, option = getOption("RiboCrypt.translon_ti_support")) {
  file <- "translon_ti_support.fst"
  if (is.character(option) && length(option)) {
    if (!is.null(names(option))) option <- option[names(option) %in% c(organism, gsub(" ", "_", organism))]
    for (p in path.expand(unname(option))) {
      if (dir.exists(p)) p <- file.path(p, file)
      if (file.exists(p)) return(p)
    }
  }
  p <- file.path(ref_dir, "predicted_translons", file)
  if (length(ref_dir) == 1L && file.exists(p)) p else NULL
}

#' Start codon (3 nt, genomic) and background region of translons
#' @param grl GRangesList of the translons (ranges .rds), in transcript order
#' @param leaders GRangesList of 5' leaders by transcript
#' @param tx GRangesList of transcript exons by transcript
#' @param tx_ids character, transcript of each translon
#' @return list(start = GRanges (one per translon), region = GRangesList background per translon)
#' @keywords internal
translon_ti_regions <- function(grl, leaders, tx, tx_ids) {
  # a start codon split over an exon junction keeps its first piece (enough to place the peak)
  starts <- unlist(ORFik::firstExonPerGroup(ORFik::startCodons(grl, is.sorted = TRUE)), use.names = FALSE)
  names(starts) <- NULL
  first <- GenomicRanges::resize(starts, 1L, fix = "start")
  n <- length(grl)
  li <- match(tx_ids, names(leaders))
  ti <- match(tx_ids, names(tx))
  # start inside its own transcript's leader (pairwise overlap)
  in_leader <- rep(FALSE, n)
  has_le <- which(!is.na(li))
  if (length(has_le)) {
    le <- leaders[li[has_le]]
    flat <- unlist(le, use.names = FALSE)
    owner <- rep(has_le, lengths(le))
    hits <- GenomicRanges::findOverlaps(first, flat, ignore.strand = TRUE)
    hits <- hits[S4Vectors::queryHits(hits) == owner[S4Vectors::subjectHits(hits)]]
    in_leader[unique(S4Vectors::queryHits(hits))] <- TRUE
  }
  region <- grl
  S4Vectors::mcols(region) <- NULL
  names(region) <- NULL
  use_tx <- !in_leader & !is.na(ti)
  if (any(use_tx)) region[use_tx] <- unname(tx[ti[use_tx]])
  if (any(in_leader)) region[in_leader] <- unname(leaders[li[in_leader]])
  list(start = starts, region = region)
}

#' TI support of translon starts from a TI bigWig pair
#' @param starts GRanges, 3-nt start codon per translon (translon_ti_regions()$start)
#' @param regions GRangesList, background region per translon
#' @param files output of translon_ti_track_files (each translon reads its window from the bigWig),
#' or list(forward = RleList, reverse = RleList) of whole-genome coverage (builder script)
#' @return data.table(ti_start, ti_background, ti_background_reads, ti_ratio, ti_support)
#' @keywords internal
translon_ti_support_compute <- function(starts, regions, files, flank = 6L) {
  n <- length(starts)
  regions <- GenomicRanges::reduce(regions)
  excl <- translon_ti_exclusion(regions, GenomicRanges::resize(starts, 3L + 2L * flank, fix = "center"))
  reg_sum <- translon_ti_group_sums(regions, files)
  excl_sum <- translon_ti_group_sums(excl, files)
  start_sum <- translon_ti_group_sums(unname(S4Vectors::splitAsList(starts, seq_along(starts))), files)
  bg_width <- sum(GenomicRanges::width(regions)) - sum(GenomicRanges::width(excl))
  res <- data.table::data.table(ti_start = start_sum, ti_background = ifelse(bg_width > 0, (reg_sum - excl_sum) / bg_width, NA_real_),
                                ti_background_reads = reg_sum - excl_sum)
  res[, ti_ratio := translon_ti_ratio(ti_start, ti_background)]
  res[, ti_support := translon_ti_classify(ti_start, ti_background, ti_background_reads)]
  res[]
}

#' Part of each background region inside the window around its start (element-wise)
#' @param regions GRangesList (reduced), one per translon
#' @param win GRanges, one window per translon
#' @return GRangesList of the same length (empty elements allowed)
#' @keywords internal
translon_ti_exclusion <- function(regions, win) {
  flat <- unlist(regions, use.names = FALSE)
  group <- rep(seq_along(regions), lengths(regions))
  w <- win[group]
  s <- pmax(GenomicRanges::start(flat), GenomicRanges::start(w))
  e <- pmin(GenomicRanges::end(flat), GenomicRanges::end(w))
  ok <- e >= s & as.character(GenomicRanges::seqnames(flat)) == as.character(GenomicRanges::seqnames(w))
  out <- GenomicRanges::GRanges(GenomicRanges::seqnames(flat)[ok], IRanges::IRanges(s[ok], e[ok]),
                                GenomicRanges::strand(flat)[ok])
  unname(S4Vectors::splitAsList(out, factor(group[ok], levels = seq_along(regions))))
}

#' Strand-specific TI sum per element of a GRangesList
#' @param grl GRangesList
#' @param files bigWig pair (character) or list of RleList (forward, reverse)
#' @return numeric, one sum per element
#' @keywords internal
translon_ti_group_sums <- function(grl, files) {
  out <- numeric(length(grl))
  gr <- unlist(grl, use.names = FALSE)
  if (!length(gr)) return(out)
  group <- rep(seq_along(grl), lengths(grl))
  sums <- numeric(length(gr))
  minus <- as.character(GenomicRanges::strand(gr)) == "-"
  for (m in c(FALSE, TRUE)) {
    k <- which(minus == m)
    if (!length(k)) next
    src <- if (m) files[["reverse"]] else files[["forward"]]
    q <- gr[k]
    sums[k] <- if (is.character(src)) {
      which <- GenomicRanges::reduce(GenomicRanges::GRanges(GenomicRanges::seqnames(q), IRanges::ranges(q)))
      cov <- tryCatch(rtracklayer::import(src, which = which), error = function(e) GenomicRanges::GRanges())
      translon_ti_sum(cov, q)
    } else translon_ti_sum_rle(src, q)
  }
  agg <- rowsum(sums, group)
  out[as.integer(rownames(agg))] <- agg[, 1]
  out
}

#' Sum of an RleList coverage per range (absolute values; outside the coverage counts 0)
#' @return numeric, one sum per range
#' @keywords internal
translon_ti_sum_rle <- function(cov, gr) {
  out <- numeric(length(gr))
  chr <- as.character(GenomicRanges::seqnames(gr))
  for (c in intersect(unique(chr), names(cov))) {
    k <- which(chr == c)
    r <- abs(cov[[c]])
    s <- pmin(GenomicRanges::start(gr)[k], length(r) + 1L)
    e <- pmin(GenomicRanges::end(gr)[k], length(r))
    ok <- e >= s
    if (any(ok)) out[k[ok]] <- IRanges::viewSums(IRanges::Views(r, s[ok], e[ok]))
  }
  out
}

#' Rank candidate starts by TI support (ratio, then reads); rank 1 = best supported
#' @keywords internal
translon_ti_rank <- function(ti_ratio, ti_start) {
  o <- order(-ti_ratio, -ti_start, na.last = TRUE)
  r <- integer(length(o)); r[o] <- seq_along(o)
  r
}

#' Keys that join the TI product to a translon table
#' @keywords internal
translon_ti_key <- function(coordinates, tx) paste(tx, coordinates, sep = "|")

#' TI support of rows from the product table
#' @param product data.table (translon_ti_support.fst: ensembl_tx_name, coordinates, ti_* columns)
#' @param x translon rows (translon_prepare_table)
#' @return data.table of ti_* columns in the order of x (NA when the product has no row)
#' @keywords internal
translon_ti_from_product <- function(product, x) {
  tx <- if ("ensembl_tx_name" %in% names(x)) x$ensembl_tx_name else ""
  hit <- match(translon_ti_key(x$coordinates, tx), translon_ti_key(product$coordinates, product$ensembl_tx_name))
  cols <- intersect(c("ti_start", "ti_background", "ti_background_reads", "ti_ratio", "ti_support"), names(product))
  product[hit, cols, with = FALSE]
}

#' Add the TI support columns of the product to a table: `ti_support`, `ti_ratio`, `ti_rank`
#' (1 = best-supported start among the translons sharing the stop) and `near_cognate_without_ti`
#' @param x output of translon_prepare_table
#' @param product data.table (translon_ti_support.fst)
#' @keywords internal
translon_add_ti_columns <- function(x, product) {
  x <- data.table::copy(x)
  j <- translon_ti_from_product(product, x)
  x[, `:=`(ti_support = j$ti_support, ti_ratio = round(j$ti_ratio, 2))]
  if ("ti_rank" %in% names(product)) {
    tx <- if ("ensembl_tx_name" %in% names(x)) x$ensembl_tx_name else ""
    hit <- match(translon_ti_key(x$coordinates, tx), translon_ti_key(product$coordinates, product$ensembl_tx_name))
    x[, ti_rank := product$ti_rank[hit]]
  }
  x[, near_cognate_without_ti := translon_ti_flag(rc_start_class, ti_support)]
  x[]
}
