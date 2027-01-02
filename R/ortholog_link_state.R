# Ortholog comparison link (link audit 2026-12-16, share gap 4): "Copy comparison link" carries the drawn comparison:
# reference organism (organism=), gene (locus=), reference isoform (isoform=) and, packed in ov=, the comparator species
# list (always written, also when empty: an empty list is a choice, not "use the defaults"), the ortholog isoform of
# each comparator, the tracks and the settings that change the signal or the output (flank, retained introns, frame
# colours, motifs, read filter). Old gene-only links (?level=single_locus&target=ortholog&locus=XBP1) open as before.

#' Defaults of the Ortholog settings a comparison link leaves out
#' @param min_rfp_default numeric, the page's read filter default (option RiboCrypt.ortholog_min_rfp)
#' @keywords internal
ortholog_link_defaults <- function(min_rfp_default = getOption("RiboCrypt.ortholog_min_rfp", 1000)) {
  list(modalities = getOption("RiboCrypt.ortholog_modalities", "RFP"), flank = 20L, retain = 0L, frames = FALSE,
       known_motifs = TRUE, motifs = "", min_rfp = as.numeric(min_rfp_default), only_orthologs = TRUE)
}

#' Share request of a drawn Ortholog comparison
#' @param drawn list(ref_organism, gene, ref_tx, targets, tx (named: comparator -> isoform), modalities, flank, retain,
#'  frames, known_motifs, motifs, min_rfp, only_orthologs): the controls of the drawn plot
#' @param min_rfp_default numeric
#' @return rc_view_request (single_locus, target ortholog) or NULL without a gene
#' @keywords internal
ortholog_link_request <- function(drawn, min_rfp_default = getOption("RiboCrypt.ortholog_min_rfp", 1000)) {
  ok <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  if (is.null(drawn) || !ok(drawn$gene)) return(NULL)
  d <- ortholog_link_defaults(min_rfp_default)
  s <- list(targets = I(as.character(drawn$targets %||% character(0))))
  tx <- drawn$tx[!is.na(drawn$tx)]
  if (length(tx)) s$tx <- as.list(tx)
  for (k in names(d)) {
    v <- drawn[[k]]
    if (is.null(v)) next
    same <- if (is.numeric(d[[k]])) isTRUE(all.equal(as.numeric(v), as.numeric(d[[k]]))) else
      if (is.logical(d[[k]])) identical(isTRUE(v), d[[k]]) else setequal(as.character(v), as.character(d[[k]]))
    if (!same) s[[k]] <- if (k == "modalities") I(as.character(v)) else v
  }
  ov <- rc_url_pack(as.character(jsonlite::toJSON(list(v = rc_link_schema_version(), s = s), auto_unbox = TRUE, digits = NA)))
  rc_view_request("single_locus", locus = drawn$gene, isoform = if (ok(drawn$ref_tx)) drawn$ref_tx,
                  organism = if (ok(drawn$ref_organism)) drawn$ref_organism, target = "ortholog", settings = list(ov = ov))
}

#' Comparison a link asks for
#' @param r rc_view_request
#' @return NULL for a link without ov= (gene-only), else list(targets = character (possibly empty), tx = named list,
#'  ref_organism, ref_tx, and the settings of ortholog_link_defaults() with the link's values)
#' @keywords internal
ortholog_link_decode <- function(r, min_rfp_default = getOption("RiboCrypt.ortholog_min_rfp", 1000)) {
  ov <- rc_view_request_setting(r, "ov")
  if (is.null(ov)) return(NULL)
  s <- tryCatch(jsonlite::parse_json(rc_url_unpack(ov), simplifyVector = FALSE)$s, error = function(e) NULL)
  if (is.null(s)) return(NULL)
  out <- ortholog_link_defaults(min_rfp_default)
  for (k in intersect(names(s), names(out))) {
    v <- s[[k]]
    out[[k]] <- if (k == "modalities") as.character(unlist(v)) else if (is.integer(out[[k]])) as.integer(v) else
      if (is.numeric(out[[k]])) as.numeric(v) else if (is.logical(out[[k]])) isTRUE(v) else as.character(v)
  }
  out$targets <- as.character(unlist(s$targets))
  out$tx <- if (length(s$tx)) lapply(s$tx, as.character) else list()
  out$ref_organism <- r$organism
  out$ref_tx <- r$isoform
  out
}

#' Warning when a drawn Ortholog comparison differs from the link's (NULL when it is the link's)
#' @param want ortholog_link_decode()
#' @param got the drawn controls (as for ortholog_link_request())
#' @return character(1) or NULL
#' @keywords internal
ortholog_link_mismatch <- function(want, got) {
  if (is.null(want)) return(NULL)
  parts <- character()
  if (!is.null(want$ref_organism) && !identical(want$ref_organism, got$ref_organism)) parts <- c(parts, paste("reference", want$ref_organism))
  if (!is.null(want$ref_tx) && !identical(want$ref_tx, got$ref_tx)) parts <- c(parts, paste("reference isoform", want$ref_tx))
  lost <- setdiff(want$targets, got$targets); extra <- setdiff(got$targets, want$targets)
  if (length(lost)) parts <- c(parts, paste("comparators", paste(lost, collapse = ", ")))
  if (length(extra)) parts <- c(parts, paste("no comparators", paste(extra, collapse = ", ")))
  for (o in intersect(names(want$tx), names(got$tx))) if (!identical(want$tx[[o]], got$tx[[o]]))
    parts <- c(parts, sprintf("%s isoform %s", o, want$tx[[o]]))
  if (!length(parts)) return(NULL)
  paste0("This link's ", paste(parts, collapse = "; "), " did not apply: the comparison shown differs from the link's.")
}
