# Select a rendering strategy from the visible span, in nucleotide coordinates.
#' @noRd
browser_dynamic_style <- function(span) {
  if (length(span) != 1L || !is.finite(span) || span <= 0) return(list(type = "columns", kmer = 1L))
  if (span > 10000) return(list(type = "lines", kmer = 9L))
  if (span > 500) return(list(type = "area", kmer = 9L))
  list(type = "columns", kmer = 1L)
}

#' @noRd
browser_dynamic_context <- function(input) {
  paste(vapply(c("go", "tx", "genomic_region", "zoom_range", "viewMode", "extendLeaders", "extendTrailers", "collapsed_introns", "collapsed_introns_width"),
    function(nm) paste(input[[nm]] %||% "", collapse = ":"), character(1)), collapse = "|:|")
}

#' @noRd
browser_dynamic_settings <- function(input, display_region, zoom_range, df = NULL) {
  active <- identical(input$display_mode %||% "manual", "dynamic")
  if (!active) return(list(active = FALSE, type = input$frames_type, kmer = input$kmer, range = NULL, context = NULL))
  context <- browser_dynamic_context(input)
  display_range <- browser_extend_display_range(display_region, input$extendLeaders,
                                               input$extendTrailers, df)
  display_length <- as.numeric(widthPerGroup(display_range, FALSE))[1L]
  if (!is.finite(display_length) || display_length <= 0) display_length <- 1
  range <- if (length(zoom_range) == 2L && all(is.finite(zoom_range))) zoom_range else c(1, display_length)
  event <- input$dynamic_view
  if (is.list(event) && identical(event$context, context)) {
    candidate <- suppressWarnings(as.numeric(unlist(event$range)))
    if (length(candidate) == 2L && all(is.finite(candidate)) && candidate[2L] > candidate[1L]) range <- candidate
  }
  style <- browser_dynamic_style(diff(range) + 1)
  list(active = TRUE, type = style$type, kmer = style$kmer, range = range, context = context)
}

#' Numbers as a JSON array string with 7 significant digits
#'
#' The widget writer prints doubles with 15-17 digits (digits = 50): a smoothed count of 13.2222222222 costs 18
#' characters, `13.2222` 7. The hover and the axis show far fewer digits. Used for the large dynamic-display
#' sidecar (up to 1.8 MB for a 100 kb transcript).
#' @param x numeric
#' @return character(1), e.g. "[13.2222,0,null]" (`null` for NA); inst/js/browser_dynamic_client.js JSON.parse()s it
#' @noRd
rc_json_numbers <- function(x) {
  x <- as.numeric(x)
  txt <- as.character(signif(x, 7))
  txt[!is.finite(x)] <- "null"
  paste0("[", paste(txt, collapse = ","), "]")
}

#' Draw the Tracks plot in its dynamic / local-y state at once?
#'
#' TRUE marks the dynamic display and local y zoom render hooks with `rc_predraw`: inst/js/browser_plotly_react.js
#' runs them on the figure before Plotly draws it, so the plot is drawn once instead of draw + raw-to-smoothed
#' restyle + y relayout (same final figure). `options(RiboCrypt.tracks_predraw = FALSE)` turns it off.
#' @return logical(1)
#' @noRd
browser_tracks_predraw <- function() !isFALSE(getOption("RiboCrypt.tracks_predraw", TRUE))

# Compact sidecar: x coordinates and raw counts already exist in column traces.
#' @noRd
browser_dynamic_client_config <- function(raw, smooth, frame_colors, input_id, status_id) {
  if (length(raw) != length(smooth)) return(NULL)
  tracks <- vector("list", length(raw))
  for (i in seq_along(raw)) {
    levels <- track_frame_levels(raw[[i]])
    colors <- track_frame_colors(levels, frame_colors)
    fills <- track_frame_colors(levels, frame_colors, with_alpha = TRUE)
    if (!identical(levels, track_frame_levels(smooth[[i]]))) return(NULL)
    frames <- vector("list", length(levels))
    names(frames) <- levels
    for (level in levels) {
      r <- raw[[i]][as.character(frame) == level]
      s <- smooth[[i]][as.character(frame) == level]
      if (!identical(r$position, s$position)) return(NULL)
      frames[[level]] <- list(y = rc_json_numbers(s$count), color = unname(colors[[level]]),
                             fill = grDevices::adjustcolor(fills[[level]], alpha.f = track_area_fill_alpha()))
    }
    tracks[[i]] <- frames
  }
  list(tracks = tracks, input_id = input_id, status_id = status_id,
       simplify = isTRUE(getOption("RiboCrypt.browser_simplify", TRUE)),
       rc_predraw = browser_tracks_predraw())
}

# Load the padded RFP coverage once, then derive the exact k=1 and k=9
# versions. The 27 nt padding is a multiple of three, preserving frame phase.
# The caller uses the raw profile alone if complete padding is unavailable.
#' @noRd
browser_dynamic_dual_profiles <- function(display_range, reads, frames_subset, log_scale, transforms = NULL) {
  count_obs <- NULL
  extended <- extendTrailers(extendLeaders(display_range, 27L), 27L)
  original_length <- as.numeric(widthPerGroup(display_range, FALSE))[1L]
  padded_length <- as.numeric(widthPerGroup(extended, FALSE))[1L]
  if (!is.finite(original_length) || !is.finite(padded_length) || padded_length != original_length + 54L) return(NULL)
  transforms <- if (length(transforms)) rep_len(transforms, length(reads)) else vector("list", length(reads))
  per_track <- lapply(seq_along(reads), function(k) {
    read <- reads[[k]]
    padded <- getRiboProfile(extended, read, kmers = 1L, transform = transforms[[k]])
    if (nrow(padded) != padded_length) return(NULL)
    raw <- data.table::copy(padded[seq.int(28L, 27L + original_length)])
    raw[, position := seq_len(.N)]
    smooth <- data.table::copy(padded)
    smooth[, genes := as.factor(genes)]
    smooth <- smoothenSingleSampCoverage(smooth, 9L)
    if (all(frames_subset != "all")) {
      use <- which(c("red", "green", "blue") %in% frames_subset) - 1L
      raw[!(frame %in% use), count := 0]
      smooth[!(frame %in% use), count := 0]
      if ("count_obs" %in% names(raw)) {
        raw[!(frame %in% use), count_obs := 0]
        smooth[!(frame %in% use), count_obs := 0]
      }
    }
    if (isTRUE(log_scale)) {
      raw[, count := log2(count + 1)]
      smooth[, count := log2(count + 1)]
      if ("count_obs" %in% names(raw)) {
        raw[, count_obs := log2(count_obs + 1)]
        smooth[, count_obs := log2(count_obs + 1)]
      }
    }
    list(raw = raw, smooth = smooth)
  })
  if (any(vapply(per_track, is.null, logical(1)))) return(NULL)
  list(raw = lapply(per_track, `[[`, "raw"), smooth = lapply(per_track, `[[`, "smooth"))
}

#' @noRd
browser_dynamic_client_supported <- function(active, with_frames, summary_track) {
  isTRUE(active) && length(with_frames) > 0L && !anyNA(with_frames) &&
    all(with_frames) && !isTRUE(summary_track)
}
