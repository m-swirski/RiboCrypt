# Motif row of the ortholog view (Håkon 2026-12-11): small boxes over the reference codon axis, like the
# arrest-peptide box of the paper (Fig. 2E, XBP1u). Two sources:
#   - built-in: inst/motifs/known_motifs.csv, a short list of well-established conserved motifs (arrest peptides)
#     with their literature source; shown automatically when the reference gene has one;
#   - custom: a text area modelled on the browser's custom annotation track (R/custom_annotation_track.R), one motif
#     per line: "start-end label [#RRGGBB]" in reference codons, or "PEPTIDE label [#RRGGBB]" (found in the
#     reference protein); an optional "@codon" marks one codon (e.g. the pause site).

#' Default colour of motif boxes (the paper's arrest-peptide yellow)
#' @noRd
ortholog_motif_default_color <- function() "#f2c94c"

#' Built-in motif table
#'
#' Columns: motif_id, organism, gene_symbol ("|"-separated aliases, case-insensitive), peptide (one-letter amino
#' acids of the motif in that organism), start_aa, end_aa, marker_aa (codon of the stall / pause site, P site; NA if
#' none), marker_label, label, color, pmids, note.
#' @param path csv file
#' @return data.table
#' @keywords internal
ortholog_known_motifs <- function(path = system.file("motifs", "known_motifs.csv", package = "RiboCrypt")) {
  empty <- data.table::data.table(motif_id = character(), organism = character(), gene_symbol = character(),
                                  peptide = character(), start_aa = integer(), end_aa = integer(), marker_aa = integer(),
                                  marker_label = character(), label = character(), color = character(),
                                  pmids = character(), note = character())
  if (!nzchar(path) || !file.exists(path)) return(empty)
  rc_mem_cached("ortholog_motifs", digest::digest(list(path, file.mtime(path)), algo = "xxhash64"), function() {
    d <- data.table::fread(path, colClasses = list(character = c("motif_id", "organism", "gene_symbol", "peptide",
                                                               "marker_label", "label", "color", "pmids", "note")))
    for (k in c("start_aa", "end_aa", "marker_aa")) data.table::set(d, j = k, value = as.integer(d[[k]]))
    d
  }, max_n = 4L)
}

#' Start (residue) of a peptide in a protein: exact match first, else the best match with at most
#' max_mismatch_frac of the residues different (orthologs, other isoforms); NA when absent
#' @param peptide,protein character(1)
#' @param max_mismatch_frac numeric, allowed fraction of mismatches (0 = exact only)
#' @return integer(1)
#' @keywords internal
ortholog_find_peptide <- function(peptide, protein, max_mismatch_frac = 0.25) {
  peptide <- toupper(gsub("[^A-Za-z*]", "", as.character(peptide %||% "")))
  protein <- toupper(as.character(protein %||% ""))
  if (!nzchar(peptide) || !nzchar(protein) || nchar(peptide) > nchar(protein)) return(NA_integer_)
  hit <- regexpr(peptide, protein, fixed = TRUE)
  if (hit > 0L) return(as.integer(hit))
  k <- floor(max_mismatch_frac * nchar(peptide))
  if (k < 1L) return(NA_integer_)
  m <- Biostrings::matchPattern(Biostrings::AAString(peptide), Biostrings::AAString(protein), max.mismatch = k)
  if (!length(m)) return(NA_integer_)
  mm <- Biostrings::nmismatch(Biostrings::AAString(peptide), m)
  as.integer(BiocGenerics::start(m)[which.min(mm)])
}

#' Parse the custom motif text area
#'
#' One motif per line: "start-end label [#RRGGBB]" (reference codons; also "start..end", "start:end"; a single
#' "codon label" is a one-codon box) or "PEPTIDE label [#RRGGBB]" (at least 3 amino acids, upper case, found in
#' the reference protein). "@codon" anywhere in the label marks that codon (e.g. "236-261 arrest peptide @260").
#' Lines starting with "#" are comments.
#' @param text character
#' @return list(motifs = data.table(row, start, end, peptide, marker, label, color), bad = rejected lines)
#' @keywords internal
ortholog_motif_parse <- function(text) {
  empty <- data.table::data.table(row = integer(), start = integer(), end = integer(), peptide = character(),
                                  marker = integer(), label = character(), color = character())
  if (is.null(text) || !length(text) || all(is.na(text))) return(list(motifs = empty, bad = character()))
  lines <- trimws(unlist(strsplit(paste(text[!is.na(text)], collapse = "\n"), "\r?\n")))
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  bad <- character()
  if (length(lines) > custom_annot_max_rows()) {
    bad <- sprintf("rows after %d ignored", custom_annot_max_rows())
    lines <- lines[seq_len(custom_annot_max_rows())]
  }
  rows <- list()
  for (i in seq_along(lines)) {
    l <- gsub("(?<=\\d),(?=\\d)", "", lines[i], perl = TRUE)
    rng <- regmatches(l, regexec("^(-?[0-9]+)([[:space:]]*(\\.\\.|-|:)[[:space:]]*(-?[0-9]+))?([[:space:]]+(.*))?$", l))[[1]]
    pep <- regmatches(l, regexec("^([ACDEFGHIKLMNPQRSTVWY]{3,})([[:space:]]+(.*))?$", l))[[1]]
    if (length(rng) >= 2L) {
      s <- suppressWarnings(as.numeric(rng[2])); e <- if (nzchar(rng[5])) suppressWarnings(as.numeric(rng[5])) else s
      if (!is.finite(s) || !is.finite(e) || e < s || abs(s) > 1e6 || abs(e) > 1e6) { bad <- c(bad, lines[i]); next }
      peptide <- NA_character_; rest <- rng[7]
    } else if (length(pep) >= 2L) {
      s <- NA_real_; e <- NA_real_; peptide <- pep[2]; rest <- pep[4]
    } else { bad <- c(bad, lines[i]); next }
    label <- trimws(rest %||% "")
    marker <- NA_integer_
    mk <- regmatches(label, regexec("@(-?[0-9]+)", label))[[1]]
    if (length(mk) == 2L) { marker <- as.integer(mk[2]); label <- trimws(sub("@-?[0-9]+", "", label)) }
    color <- ortholog_motif_default_color()
    cm <- regmatches(label, regexec("^(.*?)[[:space:]]*(#[0-9A-Fa-f]{6})$", label))[[1]]
    if (length(cm) == 3L) { label <- trimws(cm[2]); color <- cm[3] }
    rows[[length(rows) + 1L]] <- data.table::data.table(row = i, start = as.integer(s), end = as.integer(e),
      peptide = peptide, marker = marker, label = label, color = color)
  }
  list(motifs = if (length(rows)) data.table::rbindlist(rows) else empty, bad = bad)
}

#' Motifs of the reference locus on the reference codon axis
#'
#' @param ref reference locus (list with organism, symbol, tx_id, protein)
#' @param custom ortholog_motif_parse()$motifs or NULL
#' @param builtin logical, add the built-in motifs of the reference gene
#' @param known ortholog_known_motifs() table
#' @param other_loci named list of the other isoforms of the gene (ortholog_gene_loci()); a built-in motif that is
#'  not on the reference isoform is reported with the isoforms that have it
#' @return data.table(start, end, marker, marker_label, label, color, source, hover) with attribute "missing"
#'  (character: one note per built-in motif of the gene that is not on this isoform)
#' @keywords internal
ortholog_motifs_resolve <- function(ref, custom = NULL, builtin = TRUE, known = ortholog_known_motifs(),
                                    other_loci = NULL) {
  out <- list(); missing <- character()
  protein <- ref$protein %||% ""
  n_codons <- ref$n_codons %||% nchar(protein)
  if (isTRUE(builtin) && nrow(known) && length(ref$symbol) && !is.na(ref$symbol)) {
    sym <- toupper(ref$symbol)
    hit <- vapply(strsplit(toupper(known$gene_symbol), "|", fixed = TRUE), function(a) sym %in% trimws(a), logical(1))
    for (i in which(hit)) {
      k <- known[i]
      start <- if (nzchar(k$peptide)) ortholog_find_peptide(k$peptide, protein) else NA_integer_
      # no peptide match: the published coordinates, on the organism they were published for
      if (is.na(start) && !nzchar(k$peptide) && identical(k$organism, ref$organism) && !is.na(k$start_aa)) start <- k$start_aa
      len <- if (nzchar(k$peptide)) nchar(k$peptide) else k$end_aa - k$start_aa + 1L
      if (is.na(start) || is.na(len)) {
        have <- names(Filter(function(l) !is.na(ortholog_find_peptide(k$peptide, l$protein %||% "")), other_loci %||% list()))
        missing <- c(missing, sprintf("%s: not on %s%s", k$label, ref$tx_id %||% "this isoform",
                                      if (length(have)) paste0(" (on ", paste(utils::head(have, 3), collapse = ", "), ")") else ""))
        next
      }
      marker <- if (!is.na(k$marker_aa) && !is.na(k$start_aa)) start + (k$marker_aa - k$start_aa) else NA_integer_
      # the marker residue in this protein's numbering ("pause, P site M260" in human, "M255" in mouse)
      marker_label <- if (is.na(marker)) "" else sprintf("%s %s%d", k$marker_label %||% "marked codon", substr(protein, marker, marker), marker)
      out[[length(out) + 1L]] <- data.table::data.table(start = start, end = start + len - 1L, marker = marker,
        marker_label = marker_label, label = k$label, color = if (nzchar(k$color)) k$color else ortholog_motif_default_color(),
        source = "built-in", hover = sprintf("%s<br>codons %d-%d of %s<br>%s<br>PMID %s", k$label, start, start + len - 1L,
                                             ref$tx_id %||% "", k$note, gsub("|", ", ", k$pmids, fixed = TRUE)))
    }
  }
  if (!is.null(custom) && nrow(custom)) {
    for (i in seq_len(nrow(custom))) {
      m <- custom[i]
      start <- m$start; end <- m$end
      if (!is.na(m$peptide)) {
        start <- ortholog_find_peptide(m$peptide, protein, max_mismatch_frac = 0)
        if (is.na(start)) { missing <- c(missing, sprintf("%s: peptide %s not in %s", if (nzchar(m$label)) m$label else "custom motif",
                                                          m$peptide, ref$tx_id %||% "the reference")); next }
        end <- start + nchar(m$peptide) - 1L
      }
      out[[length(out) + 1L]] <- data.table::data.table(start = start, end = end, marker = m$marker,
        marker_label = if (!is.na(m$marker)) sprintf("codon %d", m$marker) else "", label = m$label, color = m$color,
        source = "custom", hover = sprintf("%s<br>codons %d-%d (custom)", if (nzchar(m$label)) m$label else "custom motif", start, end))
    }
  }
  res <- if (length(out)) data.table::rbindlist(out) else
    data.table::data.table(start = integer(), end = integer(), marker = integer(), marker_label = character(),
                           label = character(), color = character(), source = character(), hover = character())
  attr(res, "missing") <- missing
  res
}

#' Lanes of overlapping motif boxes (greedy: a box goes to the first lane where it fits)
#' @keywords internal
ortholog_motif_lanes <- function(start, end) {
  lane <- integer(length(start)); ends <- numeric()
  for (i in order(start, -end)) {
    free <- which(ends < start[i])
    l <- if (length(free)) free[1] else length(ends) + 1L
    ends[l] <- end[i]; lane[i] <- l
  }
  lane
}

#' Plotly panel of the motif row
#' @param motifs ortholog_motifs_resolve() table (at least one row; its "missing" notes are shown by the page)
#' @param xs numeric, the reference axis (columns of the heatmaps)
#' @return list(panel, lanes)
#' @keywords internal
ortholog_motif_panel <- function(motifs, xs, is_cellphone = FALSE) {
  ink <- "#253f47"
  p <- plotly::plot_ly()
  lanes <- 1L
  if (nrow(motifs)) {
    lane <- ortholog_motif_lanes(motifs$start, motifs$end)
    lanes <- max(lane)
    for (i in seq_len(nrow(motifs))) {
      m <- motifs[i]; y0 <- lane[i] - 0.7; y1 <- lane[i] - 0.22   # y axis reversed: the marker sits above
      x0 <- m$start - 0.5; x1 <- m$end + 0.5
      p <- plotly::add_trace(p, x = c(x0, x1, x1, x0, x0), y = c(y0, y0, y1, y1, y0), type = "scatter", mode = "lines",
                             fill = "toself", fillcolor = m$color, line = list(color = "black", width = 0.8),
                             hoveron = "fills", text = m$hover, hoverinfo = "text", showlegend = FALSE,
                             meta = list(rc_ortholog = "motif"))
      # the label left of the box (paper style); a box near the axis start takes it on its right
      left <- (m$start - min(xs)) > 0.12 * length(xs)
      p <- plotly::add_trace(p, x = if (left) x0 - 1 else x1 + 1, y = (y0 + y1) / 2, type = "scatter", mode = "text",
                             text = m$label, textposition = if (left) "middle left" else "middle right",
                             textfont = list(size = if (is_cellphone) 10 else 11, color = ink), hoverinfo = "skip", showlegend = FALSE)
      if (!is.na(m$marker)) {
        p <- plotly::add_trace(p, x = m$marker, y = lane[i] - 0.86, type = "scatter", mode = "markers",
                               marker = list(symbol = "triangle-down", size = 8, color = "#b03a2e"),
                               text = sprintf("%s<br>codon %d", if (nzchar(m$marker_label)) m$marker_label else "marked codon", m$marker),
                               hoverinfo = "text", showlegend = FALSE)
      }
    }
  }
  p <- plotly::layout(p, yaxis = list(range = c(lanes, 0), showgrid = FALSE, zeroline = FALSE, ticks = "",
                                      tickvals = (seq_len(lanes) - 0.5)[1], ticktext = "Motifs",
                                      tickfont = list(size = if (is_cellphone) 10 else 11, color = ink), fixedrange = TRUE))
  list(panel = p, lanes = lanes)
}

#' Note under the ortholog plot: built-in motifs of the gene that are not on the reference isoform, custom peptides
#' not found (attribute "missing" of ortholog_motifs_resolve())
#' @keywords internal
ortholog_motif_note <- function(motifs) {
  missing <- attr(motifs, "missing")
  if (!length(missing)) return(NULL)
  shiny::tags$p(class = "rc-ortholog-motif-note", shiny::icon("circle-info"),
                paste0(paste(missing, collapse = "; "), ". Choose that isoform under Reference isoform to see the box."))
}
