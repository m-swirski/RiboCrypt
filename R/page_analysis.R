#' Analysis tabs (single-experiment pages)
#'
#' Only Translation is left. The legacy single-experiment pages were removed: Differential expression
#' (phase 3; Global > Differential), Codon dwell time (phase 3; Codon atlas) and, in phase 4, Motif
#' metaplot (Meta-loci); together with the hidden Codon / DEG servers they read whole experiments per
#' press (9-30 GB). Old links redirect (rc_legacy_tab_redirects()).
#' @return named list of tabPanels: translation
#' @noRd
analysis_ui <- function(id, all_exp, browser_options, libs, metadata,
                        label = "Analysis") {
  list(translation = translation_ui("translation"))
}
