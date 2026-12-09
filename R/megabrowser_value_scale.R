# What a megabrowser heatmap colour means (statistics review 2026-12-01): unit and normalisation of
# the displayed value, and a colour bar whose ticks are in that unit instead of log(x + 1).

#' Unit of the megabrowser display value
#'
#' Every mode is per library (row of the heatmap) and per position bin; all but the z-score are
#' drawn as log(x + 1).
#' @param normalization character, megabrowser_normalizations() value
#' @param bin_nt integer, nucleotides per position bin (1 = per nt)
#' @return character(1), e.g. "Share of library maximum, per nt"
#' @keywords internal
megabrowser_value_label <- function(normalization, bin_nt = 1L) {
  normalization <- megabrowser_normalization_value(normalization)
  what <- c(max = "Share of library maximum", region_share = "Per million of the displayed region",
            cpm = "CPM (per million of the library's mRNA P-sites)", zscore = "z-score over positions",
            none = "P-sites")[[normalization]]
  bin_nt <- as.integer(bin_nt)
  paste0(what, if (isTRUE(bin_nt > 1L)) sprintf(", per %d-nt bin", bin_nt) else ", per nt")
}

#' Tick values of a log(x + 1) colour scale, in the unit of x
#' @param zmax numeric, upper colour limit (log(x + 1) scale)
#' @param normalization character
#' @return list(tickvals = positions on the colour scale, ticktext = labels in the unit of x)
#' @keywords internal
megabrowser_colorbar_ticks <- function(zmax, normalization) {
  top <- expm1(zmax)
  if (identical(normalization, "max")) {
    v <- c(0, 0.1, 0.25, 0.5, 1)
    text <- c("0", "10 %", "25 %", "50 %", "100 %")
  } else {
    v <- if (top < 10) c(0, 1, 2, 5) else c(0, 10^seq(0, floor(log10(top))))
    text <- ifelse(v >= 1e6, paste0(v / 1e6, " M"), ifelse(v >= 1e3, paste0(v / 1e3, " k"), as.character(v)))
  }
  keep <- log1p(v) <= zmax * (1 + 1e-8)
  list(tickvals = log1p(v[keep]), ticktext = text[keep])
}

#' Colour bar of a plain megabrowser heatmap (max, region share, CPM, raw counts)
#'
#' NULL for the views that have their own colour bar or encoding (frames, translon scores, relative
#' to a reference group, z-score) and when `options(RiboCrypt.megabrowser_colorbar = FALSE)`.
#' @param heatmap_data list from megabrowser_plotly_heatmap_data()
#' @return list(title, tickvals, ticktext) for plotly's colorbar, or NULL
#' @keywords internal
megabrowser_colorbar_spec <- function(heatmap_data) {
  normalization <- heatmap_data$normalization
  if (!isTRUE(getOption("RiboCrypt.megabrowser_colorbar", TRUE)) || is.null(normalization) ||
      identical(normalization, "zscore") || isTRUE(heatmap_data$frame_view) || isTRUE(heatmap_data$translon_score) ||
      isTRUE(heatmap_data$collapsed_translons) || !is.null(heatmap_data$relative_cap) || !is.null(heatmap_data$anchor_fc) ||
      !is.null(heatmap_data$zscore_cap) || length(heatmap_data$zlim) != 2L || !isTRUE(heatmap_data$zlim[2] > 0)) return(NULL)
  bin_nt <- heatmap_data$bin_nt %||% 1L
  title <- c(max = "Share of<br>library max", region_share = "Per million<br>of region", cpm = "CPM",
             none = "P-sites")[[normalization]]
  title <- paste0(title, if (isTRUE(bin_nt > 1L)) sprintf("<br>per %d nt", as.integer(bin_nt)) else "<br>per nt", "<br>(log scale)")
  c(list(title = list(text = title, font = list(size = 10))), megabrowser_colorbar_ticks(heatmap_data$zlim[2], normalization))
}
