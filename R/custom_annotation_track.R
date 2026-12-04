# Custom annotation track: user-defined regions with labels drawn as a thin lane below the browser
# (e.g. "frame 0 ORF" / "+1 ORF" / arrest peptide for a frame-shift figure made inside RiboCrypt).
# Off by default (input custom_annot). One region per line of the text area custom_annot_regions:
#   "start-end label" (also "start..end", "start:end" or "start end"; thousands commas allowed),
#   optional trailing colour "#RRGGBB". Coordinates (input custom_annot_coords):
#   - "tx": 1-based nt on the selected transcript (spliced, 1 = first nt of the transcript)
#   - "cds": nt relative to the CDS start of the selected transcript (1 = A of the start codon,
#     -1 = nt before it), negative values written as e.g. "-30--1"
#   - "genomic": chromosome coordinates, optional "chr:" prefix (must be the displayed chromosome)
# Invalid rows are skipped (the controller shows one notification listing them).

#' Default colour of custom annotation regions (ochre; distinct from frame colours and exon strip).
#' @noRd
custom_annot_default_color <- function() "#8c6d31"

#' Maximum number of custom annotation rows parsed.
#' @noRd
custom_annot_max_rows <- function() 50L

#' Parse the custom annotation text area.
#'
#' @param text character, lines "start-end label [#RRGGBB]"
#' @param coords "tx", "cds" or "genomic"
#' @return list(regions = data.table(row, chr, start, end, label, color), bad = character of rejected lines)
#' @noRd
custom_annot_parse <- function(text, coords = "tx") {
  empty <- data.table(row = integer(), chr = character(), start = integer(), end = integer(),
                      label = character(), color = character())
  if (is.null(text) || !length(text) || all(is.na(text))) return(list(regions = empty, bad = character()))
  lines <- trimws(unlist(strsplit(paste(text[!is.na(text)], collapse = "\n"), "\r?\n")))
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  if (!length(lines)) return(list(regions = empty, bad = character()))
  bad <- character()
  if (length(lines) > custom_annot_max_rows()) {
    bad <- c(bad, sprintf("rows after %d ignored", custom_annot_max_rows()))
    lines <- lines[seq_len(custom_annot_max_rows())]
  }
  rows <- list()
  for (i in seq_along(lines)) {
    l <- gsub("(?<=\\d),(?=\\d)", "", lines[i], perl = TRUE)
    chr <- NA_character_
    if (coords == "genomic") {
      # "chr:start-end": a prefix only when a full range follows (numeric chromosomes allowed)
      m <- regmatches(l, regexec("^([^:[:space:]]+):([0-9]+[[:space:]]*(\\.\\.|-|[[:space:]])[[:space:]]*[0-9]+([[:space:]].*)?)$", l))[[1]]
      if (length(m) >= 3L) { chr <- m[2]; l <- trimws(m[3]) }
    }
    m <- regmatches(l, regexec("^(-?[0-9]+)[[:space:]]*(\\.\\.|-|:|[[:space:]])[[:space:]]*(-?[0-9]+)([[:space:]]+(.*))?$", l))[[1]]
    if (length(m) < 4L) { bad <- c(bad, lines[i]); next }
    s <- suppressWarnings(as.numeric(m[2])); e <- suppressWarnings(as.numeric(m[4]))
    if (!is.finite(s) || !is.finite(e) || abs(s) > 3e9 || abs(e) > 3e9 || e < s ||
        (coords != "cds" && s < 1)) {
      bad <- c(bad, lines[i]); next
    }
    label <- trimws(if (length(m) >= 6L) m[6] else "")
    color <- custom_annot_default_color()
    cm <- regmatches(label, regexec("^(.*?)[[:space:]]*(#[0-9A-Fa-f]{6})$", label))[[1]]
    if (length(cm) == 3L) { label <- trimws(cm[2]); color <- cm[3] }
    rows[[length(rows) + 1L]] <- data.table(row = i, chr = chr, start = as.integer(s), end = as.integer(e),
                                            label = label, color = color)
  }
  regions <- if (length(rows)) rbindlist(rows) else empty
  list(regions = regions, bad = bad)
}

#' Transcript coordinate (1-based, spliced) of the CDS start of a transcript, NA when unknown.
#' @noRd
custom_annot_cds_start_tx <- function(tx_exons, cds_exons) {
  if (!length(tx_exons) || !length(cds_exons)) return(NA_integer_)
  minus <- as.character(strand(tx_exons))[1] == "-"
  g <- if (minus) max(end(cds_exons)) else min(start(cds_exons))
  ex <- exon_strip_tx_order(tx_exons)
  w <- width(ex); before <- cumsum(c(0L, w[-length(w)]))
  hit <- which(start(ex) <= g & end(ex) >= g)
  if (!length(hit)) return(NA_integer_)
  hit <- hit[1]
  as.integer(before[hit] + if (minus) end(ex)[hit] - g + 1L else g - start(ex)[hit] + 1L)
}

#' Custom annotation controller (plain list, cache safe).
#'
#' @param input shiny input (custom_annot, custom_annot_coords, custom_annot_regions, tx)
#' @param tx_grl GRangesList of transcripts, cds_grl GRangesList of CDSs
#' @param notify logical, show a notification for skipped rows
#' @noRd
custom_annot_controller <- function(input, tx_grl, cds_grl = NULL, notify = TRUE) {
  if (!isTRUE(browser_input_or_default(input, "custom_annot", FALSE))) return(list(active = FALSE))
  coords <- browser_input_or_default(input, "custom_annot_coords", "tx")
  if (!coords %in% c("tx", "cds", "genomic")) coords <- "tx"
  parsed <- custom_annot_parse(browser_input_or_default(input, "custom_annot_regions", ""), coords)
  bad <- parsed$bad
  id <- shiny::isolate(input$tx)
  tx_exons <- NULL; cds_start <- NA_integer_
  if (coords != "genomic") {
    if (length(id) && id[1] %in% names(tx_grl)) {
      tx_exons <- tx_grl[[id[1]]]
      if (coords == "cds") {
        cds_start <- if (!is.null(cds_grl) && id[1] %in% names(cds_grl)) {
          custom_annot_cds_start_tx(tx_exons, cds_grl[[id[1]]])
        } else NA_integer_
        if (is.na(cds_start) && nrow(parsed$regions)) {
          bad <- c(bad, "selected transcript has no CDS (use transcript or genomic coordinates)")
          parsed$regions <- parsed$regions[0]
        }
      }
    } else if (nrow(parsed$regions)) {
      bad <- c(bad, "no transcript selected")
      parsed$regions <- parsed$regions[0]
    }
  }
  if (notify && length(bad)) {
    msg <- paste0("Custom annotation: ignored ", length(bad), " invalid row(s): ",
                  paste(utils::head(bad, 5L), collapse = "; "), if (length(bad) > 5L) "; ..." else "")
    try(shiny::showNotification(msg, type = "warning", duration = 8), silent = TRUE)
  }
  if (!nrow(parsed$regions)) return(list(active = FALSE, bad = bad))
  list(active = TRUE, coords = coords, regions = parsed$regions, tx_exons = tx_exons,
       cds_start = cds_start, bad = bad)
}

#' Map custom annotation regions to display coordinates (x0, x1), dropping regions out of view.
#' @noRd
custom_annot_data <- function(ca, display_range) {
  display <- if (is(display_range, "GRangesList")) unlist(display_range, use.names = FALSE) else display_range
  r <- ca$regions
  if (is.null(r) || !nrow(r) || !length(display)) return(NULL)
  out <- list()
  if (ca$coords %in% c("tx", "cds")) {
    ex <- exon_strip_tx_order(ca$tx_exons)
    if (!length(ex)) return(NULL)
    s <- r$start; e <- r$end
    if (ca$coords == "cds") {
      s <- ifelse(s >= 1L, ca$cds_start + s - 1L, ca$cds_start + s)
      e <- ifelse(e >= 1L, ca$cds_start + e - 1L, ca$cds_start + e)
    }
    map <- explain_tx_display_map(ex, display)
    if (!nrow(map)) return(NULL)
    for (i in seq_len(nrow(r))) {
      p <- explain_map_ranges(max(1L, s[i]), max(1L, e[i]), map)
      if (nrow(p) && e[i] >= 1L) out[[length(out) + 1L]] <- data.table(i = i, x0 = min(p$x0), x1 = max(p$x1))
    }
  } else {
    chr0 <- as.character(seqnames(display))[1]
    str0 <- as.character(strand(display))[1]
    for (i in seq_len(nrow(r))) {
      if (!is.na(r$chr[i]) && !identical(r$chr[i], chr0)) next
      gr <- GRanges(chr0, IRanges(r$start[i], r$end[i]), strand = str0)
      map <- explain_tx_display_map(gr, display)
      if (!nrow(map)) next
      p <- explain_map_ranges(1L, r$end[i] - r$start[i] + 1L, map)
      if (nrow(p)) out[[length(out) + 1L]] <- data.table(i = i, x0 = min(p$x0), x1 = max(p$x1))
    }
  }
  if (!length(out)) return(NULL)
  dt <- rbindlist(out)
  dt <- cbind(dt, r[dt$i, .(start, end, label, color, chr)])
  # greedy lanes: overlapping regions go to separate lanes
  dt <- dt[order(x0, x1)]
  lane_end <- numeric()
  dt$lane <- 0L
  for (k in seq_len(nrow(dt))) {
    free <- which(lane_end < dt$x0[k])
    ln <- if (length(free)) free[1] else length(lane_end) + 1L
    lane_end[ln] <- dt$x1[k]
    dt$lane[k] <- ln
  }
  list(regions = dt, n_lanes = max(dt$lane), coords = ca$coords)
}

#' Plotly panel of the custom annotation lane(s).
#' @noRd
custom_annot_panel <- function(cd, display_range) {
  dt <- cd$regions
  nl <- cd$n_lanes
  base <- nl - dt$lane + 0.15
  unit <- switch(cd$coords, tx = "transcript nt", cds = "nt from CDS start", genomic = "genomic")
  hover <- sprintf("%s<br>%s %s-%s", ifelse(nzchar(dt$label), dt$label, "(no label)"), unit,
                   format(dt$start, big.mark = ",", trim = TRUE), format(dt$end, big.mark = ",", trim = TRUE))
  key <- as.character(seq_len(nrow(dt)))
  cols <- stats::setNames(dt$color, key)
  traces <- explain_bar_traces(dt, key, cols, rep(0.7, nrow(dt)), base, hover)
  for (k in seq_along(traces)) traces[[k]]$meta <- list(rc_track = "custom_annotation")
  lab <- dt[nzchar(label)]
  if (nrow(lab)) {
    L <- sum(width(if (is(display_range, "GRangesList")) unlist(display_range, use.names = FALSE) else display_range))
    # label inside the block when it fits (~ L / 120 nt per character), else to its right
    inside <- (lab$x1 - lab$x0 + 1) >= nchar(lab$label) * max(1, L / 120)
    y <- nl - lab$lane + 0.5
    if (any(inside)) traces[[length(traces) + 1L]] <- list(
      type = "scatter", mode = "text", x = I((lab$x0[inside] + lab$x1[inside]) / 2), y = I(y[inside]),
      text = I(lab$label[inside]), textfont = list(size = 10, color = "#ffffff"), hoverinfo = "skip",
      showlegend = FALSE, xaxis = "x", yaxis = "y", name = "custom label",
      meta = list(rc_track = "custom_annotation_labels"))
    if (any(!inside)) traces[[length(traces) + 1L]] <- list(
      type = "scatter", mode = "text", x = I(lab$x1[!inside] + 0.5), y = I(y[!inside]),
      text = I(paste0(" ", lab$label[!inside])), textposition = "middle right",
      textfont = list(size = 10, color = "#1f1f1f"), hoverinfo = "skip",
      showlegend = FALSE, xaxis = "x", yaxis = "y", name = "custom label",
      meta = list(rc_track = "custom_annotation_labels"))
  }
  explain_panel(traces, display_range, "Custom", c(0, nl))
}

#' Custom annotation panel for the controller state, NULL when off / nothing in view.
#' @noRd
custom_annot_track_panel <- function(ca, display_range) {
  if (!isTRUE(ca$active)) return(NULL)
  cd <- tryCatch(custom_annot_data(ca, display_range), error = function(e) NULL)
  if (is.null(cd)) return(NULL)
  custom_annot_panel(cd, display_range)
}

#' Cache key part of the custom annotation inputs ("" when off).
#' @noRd
custom_annot_hash <- function(input) {
  if (!isTRUE(browser_input_or_default(input, "custom_annot", FALSE))) return("")
  paste("custom_annot", browser_input_or_default(input, "custom_annot_coords", "tx"),
        paste(browser_input_or_default(input, "custom_annot_regions", ""), collapse = "\n"), sep = "|ca|")
}

#' Settings UI of the custom annotation track.
#' @noRd
custom_annot_setting_ui <- function(ns) {
  tagList(
    checkboxInput(ns("custom_annot"), "Custom annotation track (own regions + labels)", FALSE),
    conditionalPanel(sprintf("input['%s'] == true", ns("custom_annot")),
      radioButtons(ns("custom_annot_coords"), "Coordinates",
                   choices = c("Transcript (nt)" = "tx", "From CDS start (1 = A of ATG)" = "cds",
                               "Genomic" = "genomic"), selected = "tx", inline = TRUE),
      textAreaInput(ns("custom_annot_regions"), "Regions, one per line: start-end label [#RRGGBB]",
                    value = "", rows = 4,
                    placeholder = "1-828 frame 0 ORF\n829-1872 +1 ORF #1a9e3f\n790-828 arrest peptide"),
      tags$small("Applied on Update plot; invalid rows are skipped with a warning.")))
}
