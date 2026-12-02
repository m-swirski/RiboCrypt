# MegaBrowser view requests without fixed waits (app v2 phase 3, speed budget).

#' Next step for a pending MegaBrowser locus request
#'
#' A request (share link, search box, translon card) selects a gene and then an isoform; the gene
#' observer resets the isoform after the gene round trip. Instead of waiting a fixed 0.4 + 0.9 s,
#' the page reacts to the gene / isoform inputs.
#' @param pending list(gene, tx, until = POSIXct) or NULL
#' @param gene,tx current values of the gene and isoform inputs
#' @param now POSIXct
#' @return "none" (nothing pending), "expired", "plot" (the requested isoform is selected),
#'   "apply" (gene selected with another isoform: select the requested isoform) or "wait"
#' @keywords internal
megabrowser_pending_locus_step <- function(pending, gene, tx, now = Sys.time()) {
  if (is.null(pending)) return("none")
  if (!is.null(pending$until) && now > pending$until) return("expired")
  if (identical(tx, pending$tx)) return("plot")
  # an empty isoform is the transient state of a server-side selectize update: wait for its value
  if (is.null(tx) || !nzchar(tx[1])) return("wait")
  if (identical(gene, pending$gene)) return("apply")
  "wait"
}

#' Time (ms) the requested isoform must stay selected before the MegaBrowser plots it
#' (`options(RiboCrypt.megabrowser_request_settle_ms = 150)`)
#' @keywords internal
megabrowser_request_settle_ms <- function() as.numeric(getOption("RiboCrypt.megabrowser_request_settle_ms", 150))

#' First step of a MegaBrowser locus request (speed 2026-12-02)
#'
#' A request for the gene already selected (e.g. a showcase card for the default gene ATF4 in a session
#' whose MegaBrowser is built) only selects the isoform: updating the gene select as well emptied it, the
#' gene observer then reset the isoform, and the request re-applied it (3-4 extra round trips). A request
#' for the locus already shown plots at once instead of after the 0.9 s fallback.
#' @param gene,tx current values of the gene and isoform inputs (NULL while the module starts)
#' @param locus list(gene, tx), the requested locus
#' @return "plot" (gene and isoform selected), "tx" (gene selected, select the isoform) or "gene"
#' @keywords internal
megabrowser_request_start <- function(gene, tx, locus) {
  ok <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  if (!ok(gene) || !identical(gene, locus$gene)) return("gene")
  if (ok(tx) && identical(tx, locus$tx)) "plot" else "tx"
}
