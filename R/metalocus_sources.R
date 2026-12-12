# Meta-loci sources (app v2, mode 2): each produces a library x position count matrix aggregated over
# a SET of loci, for the subset's libraries only.
#  (a) stored motif tables (TIS, TTS, PP, ...): precomputed sums over all libraries, read directly;
#  (b) annotation classes anchored at the start or stop codon: annotated CDS and the predicted
#      translon classes (uORF, dORF, ncORF, ...) of the reference's predicted_translons table;
#  (c) codon motif sets: in-frame codons of a sample of annotated CDSs;
#  (d) user-uploaded region lists (BED, chr:start-end:strand, transcript:start-end, gene / transcript ids).
# (b)-(d) become equal-width windows around their anchor nt and are summed from the indexed
# collection coverage (collection_tables_indexed/coverage_index.fst), capped on loci x libraries with
# a time estimate shown before running. The same pass keeps per-locus sums per group (loci-as-rows view).

#' Stored motif tables of a collection experiment, named by anchor
#' @param df ORFik experiment (the all_samples collection)
#' @keywords internal
meta_motif_files <- function(df) metalocus_motif_files(file.path(resFolder(df), "meta_collection_tables"))

#' Read the needed rows and columns of one stored motif table
#' @param file character, fst path
#' @param runs character, Run columns to read
#' @param window integer(2), first and last position (nt from the anchor codon)
#' @param anchor character, motif name (see metalocus_positions())
#' @return numeric matrix, libraries (rows, named by Run) x positions (columns, named)
#' @keywords internal
metalocus_read <- function(file, runs, window, anchor = "TIS") {
  meta <- fst::metadata_fst(file)
  pos <- metalocus_positions(meta$nrOfRows, anchor)
  window <- sort(pmin(pmax(as.integer(window), min(pos)), max(pos)))
  rows <- match(window, pos)
  runs <- intersect(runs, meta$columnNames)
  if (!length(runs)) stop("None of the selected libraries are in ", basename(file))
  tab <- fst::read_fst(file, columns = runs, from = rows[1], to = rows[2])
  m <- t(as.matrix(tab))
  storage.mode(m) <- "double"
  dimnames(m) <- list(runs, as.character(pos[rows[1]:rows[2]]))
  m
}

#' Loci (600-nt windows) behind a stored motif table, for the loci-as-rows view
#' @param dir character, meta_collection_tables directory
#' @param anchor character, motif name
#' @param max_loci integer, first loci of the stored (already random) sample
#' @return GRangesList of windows (names = transcript ids) with attribute "positions"; NULL when
#' the region file is missing
#' @keywords internal
metalocus_stored_loci <- function(dir, anchor, max_loci) {
  file <- file.path(dir, "motif_regions.qs")
  if (!file.exists(file)) return(NULL)
  regions <- read_RDSQS(file)[[anchor]]
  if (is.null(regions)) return(NULL)
  regions <- regions[seq_len(min(length(regions), max_loci))]
  attr(regions, "positions") <- metalocus_positions(sum(BiocGenerics::width(regions[[1]])), anchor)
  regions
}

#' Annotation classes offered as locus sets
#' @param translon_types character, `type` values of the predicted translon table
#' @return named character (labels -> ids): "CDS" and one entry per translon type
#' @keywords internal
metalocus_annotation_choices <- function(translon_types = character()) {
  types <- sort(unique(translon_types[!is.na(translon_types) & nzchar(translon_types)]))
  # no translon table for the organism: only the CDS class (paste() on character(0) is length 1)
  if (!length(types)) return(c(`Annotated CDS` = "CDS"))
  c(`Annotated CDS` = "CDS", stats::setNames(types, paste("Predicted translons:", types)))
}

#' Predicted translon table of a collection's reference (public RiboCrypt translons)
#' @param df ORFik experiment
#' @return list(types = character `type` per translon, ranges = path of the GRangesList), NULL if absent
#' @keywords internal
metalocus_translon_files <- function(df) {
  dir <- file.path(dirname(df@fafile), "predicted_translons")
  table <- file.path(dir, "predicted_translons_with_sequence.fst")
  ranges <- file.path(dir, "predicted_translons_with_sequence_ranges.rds")
  if (!file.exists(table) || !file.exists(ranges)) return(NULL)
  list(table = table, ranges = ranges)
}

#' ORFs of one annotation class
#' @param df ORFik experiment
#' @param class "CDS" or a predicted translon type
#' @param cds GRangesList of annotated CDS (default loaded from df)
#' @return GRangesList named by transcript id
#' @keywords internal
metalocus_class_orfs <- function(df, class, cds = loadRegion(df, "cds")) {
  if (identical(class, "CDS")) return(cds)
  files <- metalocus_translon_files(df)
  if (is.null(files)) stop("No predicted translon table for this organism")
  types <- fst::read_fst(files$table, columns = "type")$type
  ranges <- read_RDSQS(files$ranges)
  if (length(ranges) != length(types)) stop("Predicted translon table and ranges differ in length")
  ranges[types == class]
}

#' Deterministic, evenly spread choice of at most n of n_total items (no RNG state touched)
#' @keywords internal
metalocus_sample <- function(n_total, n) {
  if (n_total <= n) return(seq_len(n_total))
  unique(as.integer(round(seq(1, n_total, length.out = n))))
}

#' Equal-width windows around anchor nucleotides, spliced along their transcripts
#' @param points GRanges of anchor nucleotides, names = transcript ids
#' @param tx GRangesList of transcripts
#' @param window integer(2), first and last position relative to the anchor nt (e.g. c(-60, 90))
#' @return GRangesList of windows (only those fully inside their transcript), names = transcript
#' ids, attribute "positions" and "dropped" (windows cut by transcript ends or without transcript)
#' @keywords internal
metalocus_windows <- function(points, tx, window) {
  ok <- names(points) %in% names(tx)
  w <- ORFik::windowPerGroup(points[ok], tx, upstream = -window[1], downstream = window[2])
  full <- ORFik::widthPerGroup(w, FALSE) == diff(window) + 1L
  out <- w[full]
  attr(out, "positions") <- seq.int(window[1], window[2])
  attr(out, "dropped") <- sum(!ok) + sum(!full)
  out
}

#' Anchor nucleotides of ORFs: first nt of the start codon or of the stop codon
#' @param orfs GRangesList (stop codon included, as ORFik CDS ranges)
#' @param anchor "start" or "stop"
#' @return GRanges, names = transcript ids
#' @keywords internal
metalocus_anchor_points <- function(orfs, anchor = c("start", "stop")) {
  anchor <- match.arg(anchor)
  if (anchor == "start") return(ORFik::startSites(orfs, asGR = TRUE, keep.names = TRUE, is.sorted = TRUE))
  ORFik::startSites(ORFik::stopCodons(orfs, is.sorted = TRUE), asGR = TRUE, keep.names = TRUE, is.sorted = TRUE)
}

#' In-frame codon hits in a sample of CDSs, as anchor nucleotides (first nt of the codon)
#' @param cds GRangesList of the sampled CDSs
#' @param seqs character (or DNAStringSet) CDS sequences, same order
#' @param codons character, codons (any of them is a hit), e.g. c("CCA", "CCG")
#' @return GRanges of anchor nt, names = transcript ids (first and last codon excluded)
#' @keywords internal
metalocus_codon_points <- function(cds, seqs, codons) {
  codons <- toupper(gsub("U", "T", trimws(codons)))
  if (!length(codons) || !all(grepl("^[ACGT]{3}$", codons))) stop("Codons must be 3-letter DNA/RNA codons")
  seqs <- as.character(seqs)
  hits <- lapply(seqs, function(s) {
    n <- nchar(s) %/% 3L
    if (n < 3L) return(integer())
    starts <- seq.int(4L, by = 3L, length.out = n - 2L)
    starts[substring(s, starts, starts + 2L) %in% codons]
  })
  if (!sum(lengths(hits))) return(GenomicRanges::GRanges())
  idx <- rep(seq_along(hits), lengths(hits))
  pts <- ORFik::pmapFromTranscriptF(IRanges::IRanges(unlist(hits), width = 1L), cds[idx], removeEmpty = TRUE)
  pts <- unlist(pts, use.names = FALSE)
  names(pts) <- names(cds)[idx]
  pts
}

#' Parse an uploaded region list
#'
#' One region per line: BED (chrom, 0-based start, end, optional name, score, strand; strand
#' required), "chr:start-end:strand" (1-based genomic), "<transcript>:start-end" (no strand: 1-based
#' transcript coordinates) or a bare gene symbol / gene id / transcript id (anchored on its CDS). Comment
#' (#, track, browser) and empty lines are skipped.
#' @param text character, file content or lines
#' @param max_lines integer, refuse longer lists
#' @return data.table(line, input, kind, seqname, start, end, strand); invalid lines in attribute
#' "invalid" (data.table(line, input, reason))
#' @keywords internal
metalocus_parse_regions <- function(text, max_lines = 50000L) {
  lines <- trimws(unlist(strsplit(paste(text, collapse = "\n"), "\r?\n")))
  keep <- nzchar(lines) & !grepl("^(#|track|browser)", lines)
  line_no <- which(keep)
  lines <- lines[keep]
  if (length(lines) > max_lines) stop("At most ", max_lines, " regions per upload")
  out <- data.table::data.table(line = line_no, input = lines, kind = NA_character_, seqname = NA_character_,
                                start = NA_integer_, end = NA_integer_, strand = "*")
  reason <- rep(NA_character_, length(lines))
  fields <- strsplit(lines, "[\t ]+")
  bed <- lengths(fields) >= 3L & vapply(fields, function(f) length(f) >= 3L &&
                                          all(grepl("^[0-9]+$", f[2:3])), logical(1))
  if (any(bed)) {
    f <- fields[bed]
    out[bed, `:=`(kind = "genomic", seqname = vapply(f, `[`, "", 1L),
                  start = as.integer(vapply(f, `[`, "", 2L)) + 1L, end = as.integer(vapply(f, `[`, "", 3L)),
                  strand = vapply(f, function(x) if (length(x) >= 6L && x[6] %in% c("+", "-")) x[6] else "*", ""))]
  }
  rx <- "^([^:\t ]+):([0-9,]+)-([0-9,]+)(:([+-]))?$"
  colon <- !bed & grepl(rx, lines)
  if (any(colon)) {
    m <- regmatches(lines[colon], regexec(rx, lines[colon]))
    num <- function(i) as.integer(gsub(",", "", vapply(m, `[`, "", i)))
    given <- vapply(m, `[`, "", 6L)
    out[colon, `:=`(kind = ifelse(nzchar(given), "genomic", "transcript"), seqname = vapply(m, `[`, "", 2L),
                    start = num(3L), end = num(4L), strand = ifelse(nzchar(given), given, "+"))]
  }
  id <- !bed & !colon & grepl("^[A-Za-z0-9._-]+$", lines)
  out[id, `:=`(kind = "id", seqname = lines[id])]
  reason[is.na(out$kind)] <- "unrecognised format"
  bad_range <- !is.na(out$start) & (out$start < 1L | out$end < out$start)
  reason[bad_range] <- "invalid range"
  reason[out$kind %in% "genomic" & out$strand == "*" & is.na(reason)] <- "strand needed (+ or -)"
  invalid <- !is.na(reason)
  res <- out[!invalid]
  attr(res, "invalid") <- data.table::data.table(line = out$line[invalid], input = out$input[invalid],
                                                 reason = reason[invalid])
  res
}

#' Anchor nucleotides of parsed regions
#'
#' Genomic and transcript regions are anchored on their 5' end ("start") or 3' end ("stop");
#' ids are resolved to an annotated CDS (transcript id directly, gene id / symbol via
#' `gene_name_list`, first coding isoform) and anchored on its start or stop codon.
#' @param regions data.table from metalocus_parse_regions()
#' @param tx,cds GRangesList of transcripts and CDSs
#' @param gene_name_list data.table(value = transcript id, label = "<symbol>-<gene id>" or symbol) or NULL
#' @param anchor "start" or "stop"
#' @return list(points = GRanges (names = transcript id or "genomic"), genomic = logical per point
#' (windows not spliced), unresolved = data.table(line, input, reason))
#' @keywords internal
metalocus_region_points <- function(regions, tx, cds, gene_name_list = NULL, anchor = c("start", "stop")) {
  anchor <- match.arg(anchor)
  unresolved <- list()
  pts <- list()
  g <- regions[kind == "genomic"]
  if (nrow(g)) {
    pos <- ifelse(xor(anchor == "start", g$strand == "-"), g$start, g$end)
    pts$genomic <- GenomicRanges::GRanges(g$seqname, IRanges::IRanges(pos, width = 1L), g$strand)
    names(pts$genomic) <- rep("genomic", nrow(g))
  }
  t <- regions[kind == "transcript"]
  if (nrow(t)) {
    known <- t$seqname %in% names(tx)
    unresolved$tx <- t[!known, .(line, input, reason = "unknown transcript")]
    t <- t[known]
    if (nrow(t)) {
      p <- if (anchor == "start") t$start else t$end
      inside <- p <= ORFik::widthPerGroup(tx[t$seqname], FALSE)
      unresolved$tx_range <- t[!inside, .(line, input, reason = "beyond transcript end")]
      t <- t[inside]; p <- p[inside]
      if (nrow(t)) {
        mapped <- unlist(ORFik::pmapFromTranscriptF(IRanges::IRanges(p, width = 1L), tx[t$seqname], removeEmpty = TRUE),
                         use.names = FALSE)
        names(mapped) <- t$seqname
        pts$transcript <- mapped
      }
    }
  }
  i <- regions[kind == "id"]
  if (nrow(i)) {
    tx_id <- ifelse(i$seqname %in% names(cds), i$seqname, NA_character_)
    if (!is.null(gene_name_list)) {
      gl <- data.table::as.data.table(gene_name_list)[value %in% names(cds)]
      # app gene labels are "<symbol>-<gene id>": match the full label, the symbol and the gene id
      gl[, `:=`(symbol = sub("-ENS[A-Z]*G[0-9.]+$", "", label), gene_id_part = sub("^.*-(ENS[A-Z]*G[0-9.]+)$", "\\1", label))]
      cols <- c("label", "symbol", "gene_id_part")
      for (col in cols) {
        hit <- is.na(tx_id) & i$seqname %in% gl[[col]]
        tx_id[hit] <- gl$value[match(i$seqname[hit], gl[[col]])]
      }
    }
    unresolved$id <- i[is.na(tx_id), .(line, input, reason = "no coding transcript found")]
    tx_id <- tx_id[!is.na(tx_id)]
    if (length(tx_id)) pts$id <- metalocus_anchor_points(cds[tx_id], anchor)
  }
  points <- if (length(pts)) unlist(GenomicRanges::GRangesList(unname(pts)), use.names = FALSE) else GenomicRanges::GRanges()
  names(points) <- unlist(lapply(pts, names), use.names = FALSE)
  list(points = points, genomic = names(points) == "genomic",
       unresolved = data.table::rbindlist(unresolved, use.names = TRUE))
}

#' Windows for anchor points: spliced along the transcript, or plain genomic for genomic regions
#' @inheritParams metalocus_windows
#' @param genomic logical per point, plain genomic window
#' @keywords internal
metalocus_point_windows <- function(points, tx, window, genomic = rep(FALSE, length(points))) {
  spliced <- metalocus_windows(points[!genomic], tx, window)
  g <- points[genomic]
  if (!length(g)) return(spliced)
  minus <- as.character(BiocGenerics::strand(g)) == "-"
  s <- BiocGenerics::start(g)
  plain <- GenomicRanges::GRanges(GenomicRanges::seqnames(g),
                                  IRanges::IRanges(ifelse(minus, s - window[2], s + window[1]), width = diff(window) + 1L),
                                  BiocGenerics::strand(g))
  plain <- plain[BiocGenerics::start(plain) >= 1L]
  names(plain) <- paste0(GenomicRanges::seqnames(plain), ":", BiocGenerics::start(plain), "-",
                         BiocGenerics::end(plain), ":", BiocGenerics::strand(plain))
  out <- c(spliced, split(plain, seq_along(plain)))
  names(out) <- c(names(spliced), names(plain))
  attr(out, "positions") <- seq.int(window[1], window[2])
  attr(out, "dropped") <- attr(spliced, "dropped") + length(g) - length(plain)
  out
}

#' Cost check before aggregating loci from the indexed coverage
#'
#' Rates measured on the human collection (2026-12-01, shared storage): cached pages 1.1e-4 to
#' 1.7e-4 s per locus x library (200 x 300 in 10.4 s), first read of uncached pages ~3e-3 s
#' (67 x 249 in 50 s; 200 x 300 in 6.5 min). The message shows both ends.
#' @param n_loci,n_libraries integer
#' @param cap numeric, maximum loci x libraries (option RiboCrypt.metaloci_cap)
#' @param rates numeric(2), seconds per locus x library with cached and uncached pages
#' @return list(ok, units, seconds (range), message)
#' @keywords internal
metalocus_cost <- function(n_loci, n_libraries, cap = getOption("RiboCrypt.metaloci_cap", 5e4),
                           rates = c(1.7e-4, 3e-3)) {
  units <- as.numeric(n_loci) * n_libraries
  seconds <- units * rates
  ok <- n_loci > 0 && n_libraries > 0 && units <= cap
  msg <- if (!n_loci) "No loci to aggregate" else if (!n_libraries) "No libraries selected" else
    sprintf("%s loci x %s libraries = %s (cap %s); about %s s (cached) to %s s (first read)%s",
            format(n_loci, big.mark = ","), format(n_libraries, big.mark = ","), format(units, big.mark = ","),
            format(cap, big.mark = ","), signif(seconds[1], 2), signif(seconds[2], 2),
            if (units > cap) ": too large, reduce the loci or the subset" else "")
  list(ok = ok, units = units, seconds = seconds, message = msg)
}

#' Sum the indexed collection coverage over a set of equal-width loci
#'
#' One pass over the loci (in chunks): per library the sum over loci (meta-locus matrix) and per
#' locus the sum over the libraries of each group (loci-as-rows view).
#' @param windows GRangesList of equal-width windows with attribute "positions"
#' @param index character, collection_tables_indexed/coverage_index.fst
#' @param groups data.table(Run, group) of the libraries to read
#' @param chunk integer, loci per read
#' @return list(counts = libraries x positions, loci = array loci x positions x groups,
#' locus_ids, positions)
#' @keywords internal
metalocus_aggregate <- function(windows, index, groups, chunk = 100L) {
  positions <- attr(windows, "positions")
  runs <- groups$Run
  width <- length(positions)
  g <- droplevels(groups$group)
  indicator <- outer(as.integer(g), seq_len(nlevels(g)), "==") * 1
  acc <- matrix(0, width, length(runs))
  per_locus <- array(0, c(length(windows), width, nlevels(g)))
  complete <- logical(length(windows))
  for (start in seq.int(1L, length(windows), by = chunk)) {
    ids <- start:min(start + chunk - 1L, length(windows))
    tabs <- load_collection_ranges(index, windows[ids], columns = runs)
    for (k in seq_along(ids)) {
      m <- as.matrix(tabs[[k]])
      if (nrow(m) != width) next
      m <- m[, runs, drop = FALSE]
      acc <- acc + m
      per_locus[ids[k], , ] <- m %*% indicator
      complete[ids[k]] <- TRUE
    }
  }
  counts <- t(acc)
  dimnames(counts) <- list(runs, as.character(positions))
  per_locus <- per_locus[complete, , , drop = FALSE]
  dimnames(per_locus) <- list(names(windows)[complete], as.character(positions), levels(g))
  list(counts = counts, loci = per_locus, locus_ids = names(windows)[complete], positions = positions,
       incomplete = sum(!complete))
}

#' Loci-as-rows matrix for one group (or all), sorted by peak score
#' @param agg list from metalocus_aggregate()
#' @param group character group name or NULL (sum of all groups)
#' @param normalise see libmatrix_normalise()
#' @param at integer, peak positions of the peak score (metalocus_peak_positions())
#' @return list(values = loci x positions (sorted), score = named peak score, counts = raw)
#' @keywords internal
metalocus_loci_rows <- function(agg, group = NULL, normalise = "share", at = 0:2) {
  m <- if (is.null(group)) apply(agg$loci, c(1, 2), sum) else agg$loci[, , group]
  m <- matrix(m, nrow = dim(agg$loci)[1], dimnames = dimnames(agg$loci)[1:2])
  m <- m[rowSums(m) > 0, , drop = FALSE]
  if (!nrow(m)) stop("No locus has P-sites in the selected libraries")
  score <- libmatrix_peak_score(m, at)
  if (all(is.na(score))) score <- rowSums(m)
  o <- order(-score)
  list(values = libmatrix_normalise(m[o, , drop = FALSE], normalise), score = score[o], counts = m[o, , drop = FALSE])
}

#' Was any upload line given? (pure; an empty upload gets its own message, QA 2026-12-12 r3 #12)
#' @param lines character, file lines and pasted text
#' @keywords internal
metalocus_upload_given <- function(lines) {
  lines <- unlist(strsplit(as.character(lines %||% character()), "\n"))
  any(nzchar(trimws(lines)))
}
