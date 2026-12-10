# Ortholog view: plot when the selectors are ready (app v2 phase 3, speed budget).

#' Species compared by default in the Ortholog view
#' @param organisms character, organisms with merged tracks
#' @param reference character(1), reference organism
#' @param avail NULL or ortholog_available_species() table: when none of the preferred species is among
#'  `organisms`, the two with most merged RFP reads on the ortholog are the default
#' @return character, at most two of `options(RiboCrypt.ortholog_default_species)` other than the reference
#' @keywords internal
ortholog_default_targets <- function(organisms, reference, avail = NULL) {
  others <- setdiff(organisms, reference)
  preferred <- getOption("RiboCrypt.ortholog_default_species",
                         c("Homo sapiens", "Mus musculus", "Rattus norvegicus"))
  out <- utils::head(intersect(preferred, others), 2)
  if (!length(out) && !is.null(avail) && nrow(avail)) {
    a <- avail[organism %in% others]
    out <- utils::head(a[order(-data.table::fcoalesce(rfp, -1), organism)]$organism, 2)
  }
  out
}

#' Can a wanted Ortholog plot be drawn now?
#'
#' A requested gene must be the selected one. Before the first plot of the session the default
#' comparison species must have arrived from the client (the plot would otherwise be drawn with the
#' reference alone); afterwards the user's choice of species counts, also an empty one.
#' @param wanted_gene character(1), NA / NULL when no particular gene was requested
#' @param gene current gene input
#' @param targets current species input
#' @param first_done logical, a plot was drawn in this session
#' @param default_targets character, ortholog_default_targets()
#' @return logical(1)
#' @keywords internal
ortholog_plot_ready <- function(wanted_gene, gene, targets, first_done, default_targets) {
  if (length(wanted_gene) == 1L && !is.na(wanted_gene) && !identical(gene, wanted_gene)) return(FALSE)
  if (!isTRUE(first_done) && length(default_targets) && !all(default_targets %in% targets)) return(FALSE)
  TRUE
}
