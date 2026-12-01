# Colours of the app v2 pages (phase 2 clean-up: one place). The theme is rc_theme()
# (rc_app_header_theme.R); frame colours are frame_color_themes() (annotation_plots.R, shared by the
# browser, megabrowser and QC); clade colours come from the home tree file (inst/home/atlas_tree.json)
# so the Home tree and the translon atlas use the same hues.

#' Clade colours of the home atlas tree (paper Fig. 1A / 4F legend)
#'
#' Read once from inst/home/atlas_tree.json (groups: name, colour); clades the tree does not use
#' (Viruses, Other) are grey.
#' @return named character
#' @keywords internal
rc_clade_colours <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      f <- system.file("home", "atlas_tree.json", package = "RiboCrypt")
      g <- if (nzchar(f)) jsonlite::fromJSON(f)$groups else NULL
      cols <- if (is.data.frame(g)) stats::setNames(toupper(g$colour), g$name) else character()
      cache <<- c(cols[names(cols) != "mixed"], Viruses = "#B0B0B0", Other = "#B0B0B0")
    }
    cache
  }
})

#' Clade colours of the translon atlas (same as the home tree)
#' @keywords internal
translon_clade_colors <- function() rc_clade_colours()

#' Colours of the QC plots
#' @keywords internal
qc_colours <- function() {
  c(library = "#2C7FB8", study = "#E7298A", collection = "#7F7F7F", raw = "#BDBDBD")
}

#' Grade levels and their colours
#' @keywords internal
qc_grade_colours <- function() {
  c(A = "#1A9850", B = "#91CF60", C = "#FDAE61", D = "#D73027", `not graded` = "#BDBDBD")
}

#' Colours of the translon classes (Okabe-Ito based, as the paper figures)
#' @param types character, class values present (unknown classes get grey shades)
#' @keywords internal
translon_class_colors <- function(types = names(translon_class_labels())) {
  base <- c(uORF = "#D55E00", uoORF = "#E69F00", NTE = "#CC79A7", CTE = "#882255",
            doORF = "#56B4E9", dORF = "#0072B2", INTRONS = "#009E73", ncORF = "#8C8C8C")
  types <- unique(as.character(types))
  extra <- setdiff(types, names(base))
  out <- c(base, stats::setNames(grDevices::gray.colors(max(1L, length(extra)), 0.35, 0.75)[seq_along(extra)], extra))
  out[types]
}

#' Flag lane colours (displayed strand / opposite strand): amber, the warning hue of the app,
#' distinct from the frame colours and the exon strip neutrals.
#' @keywords internal
sequence_flags_colors <- function() c(sense = "#d98e04", antisense = "#f2cf8a")
