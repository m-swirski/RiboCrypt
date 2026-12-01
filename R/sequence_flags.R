# Sequence flag lane: thin browser lane that marks oligo-A runs (>= 8 A in a row) of the displayed
# sequence. Michał Świrski (note b, 2026-12-01): small-subunit (SSU / 40S) coverage drops that sit
# on oligo-A runs are a capture artefact (117x enrichment of drops at A >= 8, SSU specific), so they
# must not be read as scanning or initiation events. The lane is drawn from the sequence the
# browser already holds (bottom_panel$target_seq, display order), so it costs no extra reads.
# Transcript view: runs on the transcript (sense) strand. Genomic view: runs on the displayed strand
# (A runs) and on the opposite strand (T runs on the displayed strand), drawn lighter.
# Setting "Oligo-A runs" (input sequence_flags): Auto (default: on when a displayed library is SSU),
# Show, Hide.

#' Oligo-A runs (or runs of another base) in sequences
#'
#' @param seq character vector, DNAString or DNAStringSet
#' @param min_len integer, minimum run length (default 8)
#' @param base single character, the repeated base (default "A")
#' @return data.table(seq_id, start, end, width), 1-based positions within each sequence,
#'  ordered by seq_id and start
#' @keywords internal
rc_oligoA_runs <- function(seq, min_len = 8L, base = "A") {
  min_len <- as.integer(min_len)[1]
  stopifnot(!is.na(min_len), min_len >= 1L, is.character(base), nchar(base) == 1L)
  seq <- toupper(as.character(seq))
  empty <- data.table(seq_id = integer(), start = integer(), end = integer(), width = integer())
  if (!length(seq)) return(empty)
  m <- gregexpr(sprintf("%s{%d,}", toupper(base), min_len), seq, perl = TRUE)
  starts <- lapply(m, function(x) if (x[1] == -1L) integer() else as.integer(x))
  widths <- lapply(m, function(x) if (x[1] == -1L) integer() else attr(x, "match.length"))
  n <- lengths(starts)
  if (!sum(n)) return(empty)
  start <- unlist(starts, use.names = FALSE)
  width <- as.integer(unlist(widths, use.names = FALSE))
  data.table(seq_id = rep.int(seq_along(seq), n), start = start, end = start + width - 1L, width = width)
}

#' Is a library small-subunit (SSU / 40S) profiling
#'
#' Case-sensitive on purpose ("abscessus" contains "ssu").
#' @param libtypes character, library types (ORFik libraryTypes / LIBRARYTYPE: "SSU")
#' @param names character, experiment or library names (e.g. "all_samples-Homo_sapiens_SSU")
#' @return logical, one per element of the longer input
#' @keywords internal
rc_is_ssu_library <- function(libtypes = character(), names = character()) {
  lt <- grepl("^(SSU|40S)", as.character(libtypes))
  nm <- grepl("(^|[_ -])(SSU|40S)($|[_ -])", as.character(names))
  if (!length(lt)) return(nm)
  if (!length(nm)) return(lt)
  lt | nm
}

#' Choices of the "Oligo-A runs" browser setting
#' @keywords internal
sequence_flags_choices <- function() c(Auto = "auto", Show = "on", Hide = "off")

#' Flag lane colours (displayed strand / opposite strand): amber, the warning hue of the app,
#' distinct from the frame colours and the exon strip neutrals.
#' @keywords internal
sequence_flags_colors <- function() c(sense = "#d98e04", antisense = "#f2cf8a")

#' Help text of the flag lane (credit: Michał Świrski)
#' @keywords internal
sequence_flags_help_text <- function() {
  paste("Oligo-A runs (8 or more A in a row on the transcript). Small-subunit (SSU / 40S) coverage",
        "drops on these runs are a capture artefact (117x enriched, SSU specific), not a scanning or",
        "initiation event. Shown automatically when an SSU library is displayed.",
        "Observation: Michał Świrski.")
}

#' Flag lane state (plain list, cache safe)
#'
#' @param input browser module input (sequence_flags, viewMode)
#' @param dff ORFik experiment of the displayed libraries
#' @param min_len integer, minimum run length (option RiboCrypt.oligoA_min_len, default 8)
#' @return list(active, mode, ssu, min_len, both_strands)
#' @keywords internal
sequence_flags_controller <- function(input, dff,
                                      min_len = getOption("RiboCrypt.oligoA_min_len", 8L)) {
  mode <- as.character(browser_input_or_default(input, "sequence_flags", "auto"))[1]
  if (!mode %in% sequence_flags_choices()) mode <- "auto"
  ssu <- if (mode == "auto" && !is.null(dff) && nrow(dff) > 0) {
    any(rc_is_ssu_library(libraryTypes(dff, uniqueTypes = FALSE), name(dff)))
  } else FALSE
  list(active = mode == "on" || (mode == "auto" && ssu), mode = mode, ssu = ssu,
       min_len = as.integer(min_len),
       both_strands = isTRUE(browser_input_or_default(input, "viewMode", FALSE)))
}

#' Cache-key part of the flag lane: NULL when off
#' @keywords internal
sequence_flags_hash <- function(input, dff) {
  s <- sequence_flags_controller(input, dff)
  if (!isTRUE(s$active)) return(NULL)
  paste0("seqflags:", s$min_len, ":", s$both_strands)
}

#' Flagged runs on the display axis
#'
#' @param target_seq DNAStringSet / character, displayed sequence in display order (concatenated)
#' @param min_len integer
#' @param both_strands logical, also T runs (oligo-A on the opposite strand)
#' @param max_runs integer, cap (longest runs kept)
#' @return data.table(x0, x1, width, strand ("sense" / "antisense"))
#' @keywords internal
sequence_flag_runs <- function(target_seq, min_len = 8L, both_strands = FALSE, max_runs = 5000L) {
  s <- paste(as.character(target_seq), collapse = "")
  bases <- c(sense = "A", antisense = if (isTRUE(both_strands)) "T")
  runs <- rbindlist(lapply(names(bases), function(k) {
    r <- rc_oligoA_runs(s, min_len, bases[[k]])
    data.table(x0 = r$start, x1 = r$end, width = r$width, strand = rep(k, nrow(r)))
  }))
  if (!nrow(runs)) return(data.table(x0 = integer(), x1 = integer(), width = integer(), strand = character()))
  if (nrow(runs) > max_runs) runs <- runs[order(-width)][seq_len(max_runs)]
  runs[order(x0)]
}

#' Genomic coordinates of display positions
#'
#' @param x integer, display positions (1-based, display order)
#' @param display GRanges, display region in display order
#' @return character "chr:pos" per x (NA outside the display)
#' @keywords internal
sequence_flags_genomic_pos <- function(x, display) {
  w <- width(display)
  cw <- cumsum(w)
  i <- findInterval(x - 1L, cw) + 1L
  ok <- x >= 1L & i <= length(display)
  out <- rep(NA_character_, length(x))
  if (!any(ok)) return(out)
  off <- x[ok] - (cw - w)[i[ok]] - 1L
  minus <- as.character(strand(display))[i[ok]] == "-"
  pos <- ifelse(minus, end(display)[i[ok]] - off, start(display)[i[ok]] + off)
  out[ok] <- paste0(as.character(seqnames(display))[i[ok]], ":", format(pos, big.mark = ",", trim = TRUE))
  out
}

#' Plotly panel of the flag lane (plain-list traces on the browser x axis)
#' @param runs sequence_flag_runs() output (non-empty)
#' @param display_range GRangesList (one group) or GRanges, display region in display order
#' @keywords internal
sequence_flags_panel <- function(runs, display_range) {
  display <- if (is(display_range, "GRangesList")) unlist(display_range, use.names = FALSE) else display_range
  L <- sum(width(display))
  # short runs stay visible in long views: at least 1/300 of the view wide (hover gives the real span)
  min_w <- max(1, L / 300)
  mid <- (runs$x0 + runs$x1) / 2
  w <- pmax(runs$x1 - runs$x0 + 1, min_w)
  dt <- data.table(x0 = mid - w / 2 + 0.5, x1 = mid + w / 2 - 0.5)
  g0 <- sequence_flags_genomic_pos(runs$x0, display)
  g1 <- sequence_flags_genomic_pos(runs$x1, display)
  # genomic order (low-high) with the display strand
  minus <- as.character(strand(display))[1] == "-"
  span <- paste0(if (minus) g1 else g0, "-", sub("^.*:", "", if (minus) g0 else g1),
                 " (", as.character(strand(display))[1], ")")
  base <- ifelse(runs$strand == "sense", "A", "T")
  hover <- sprintf(paste0("<b>Oligo-%s run (%d nt)</b>%s<br>%s<br>",
                          "SSU coverage drops on oligo-A runs are a capture<br>",
                          "artefact (117x enriched, SSU specific), not a<br>",
                          "scanning or initiation event (M. Świrski)"),
                   base, runs$width,
                   ifelse(runs$strand == "sense", "", " = oligo-A on the opposite strand"), span)
  y <- ifelse(runs$strand == "sense", 0.7, 0.4)
  bottom <- ifelse(runs$strand == "sense", 0.15, 0.3)
  traces <- explain_bar_traces(dt, runs$strand, sequence_flags_colors(), y, bottom, hover)
  for (k in seq_along(traces)) traces[[k]]$meta <- list(rc_track = "sequence_flags")
  explain_panel(traces, display_range, "A≥8", c(0, 1))
}

#' Flag lane panel for the controller state, NULL when off or no run in view
#' @param flags sequence_flags_controller() output
#' @param target_seq displayed sequence (bottom_panel$target_seq)
#' @param display_range display region
#' @keywords internal
sequence_flags_track_panel <- function(flags, target_seq, display_range) {
  if (!isTRUE(flags$active) || is.null(target_seq) || !length(target_seq)) return(NULL)
  runs <- sequence_flag_runs(target_seq, flags$min_len, flags$both_strands)
  if (!nrow(runs)) return(NULL)
  sequence_flags_panel(runs, display_range)
}

#' Add the flag lane to the custom bottom panels (after the sequence-level tracks)
#'
#' The single browser hook: bottom_panel_shiny() calls this once.
#' @return panels with element "sequence_flags" appended when there is a lane
#' @keywords internal
sequence_flags_insert <- function(panels, flags, target_seq, display_range) {
  lane <- sequence_flags_track_panel(flags, target_seq, display_range)
  if (is.null(lane)) return(panels)
  c(panels, list(sequence_flags = lane))
}

#' Plotly shapes marking flagged runs on another plot (megabrowser gene track / heatmap)
#'
#' @param runs sequence_flag_runs() output
#' @param kmer integer, bin width of the target plot's x axis (x = bin index when > 1)
#' @param y0,y1 numeric, vertical extent in paper coordinates
#' @return list of plotly shapes (layer below)
#' @keywords internal
sequence_flags_shapes <- function(runs, kmer = 1L, y0 = 0, y1 = 1) {
  if (is.null(runs) || !nrow(runs)) return(list())
  cols <- sequence_flags_colors()
  k <- max(1L, as.integer(kmer))
  x0 <- if (k > 1L) ceiling(runs$x0 / k) else runs$x0
  x1 <- if (k > 1L) ceiling(runs$x1 / k) else runs$x1
  lapply(seq_len(nrow(runs)), function(i) list(
    type = "rect", xref = "x", yref = "paper", x0 = x0[i] - 0.5, x1 = x1[i] + 0.5, y0 = y0, y1 = y1,
    fillcolor = unname(cols[runs$strand[i]]), opacity = 0.35, line = list(width = 0), layer = "below"))
}

#' Flag shapes for the megabrowser gene track (nt display coordinates, like the browser)
#'
#' The single megabrowser hook: add the result to the layout shapes of the gene track plot.
#' @param flags sequence_flags_controller() output
#' @param dff ORFik experiment (its genome fasta gives the sequence)
#' @param display_region GRangesList (one group), the megabrowser display region
#' @return list of plotly shapes (empty when off or no run)
#' @keywords internal
sequence_flags_megabrowser_shapes <- function(flags, dff, display_region) {
  if (!isTRUE(flags$active) || !length(display_region)) return(list())
  target_seq <- browser_tx_seqs_getSeq(findFa(dff), display_region)
  sequence_flags_shapes(sequence_flag_runs(target_seq, flags$min_len, flags$both_strands))
}

#' Browser setting of the flag lane (select + help)
#' @param ns namespace function of the browser module
#' @keywords internal
sequence_flags_setting_ui <- function(ns) {
  tags$div(class = "sequence-flags-setting",
           selectInput(ns("sequence_flags"), "Oligo-A runs (SSU artefact)",
                       choices = sequence_flags_choices(), selected = "auto", width = "100%"),
           tags$div(style = "font-size:12px; color:#555; margin-top:-8px;",
                    tags$span(style = paste0("display:inline-block; width:12px; height:12px; margin-right:4px;",
                                             "vertical-align:middle; background:", sequence_flags_colors()[["sense"]], ";")),
                    sequence_flags_help_text()))
}
