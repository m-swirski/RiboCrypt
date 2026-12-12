#' Empty-state text of the Ortholog page before the first plot
#'
#' "Choose a gene" only for empty input; a prefilled gene (default XBP1, tutorial links, requests) says it is
#' ready and asks for Update plot (QA round 2, item 11).
#' @param gene character, selected gene id (input$gene) or NULL / ""
#' @param genes data.table with gene_id, symbol of the reference species or NULL
#' @return character(1)
#' @keywords internal
ortholog_empty_text <- function(gene, genes = NULL) {
  gene <- as.character(gene %||% "")[1]
  if (is.na(gene) || !nzchar(gene)) return(
    "Choose a gene on the left: its tracks are drawn next to its orthologs in the species under 'Compare with'.")
  sym <- if (!is.null(genes) && all(c("gene_id", "symbol") %in% names(genes)))
    as.character(genes$symbol[match(gene, genes$gene_id)]) else NA_character_
  label <- if (length(sym) == 1L && !is.na(sym) && nzchar(sym)) sym else gene
  paste0(label, " is ready. Click Update plot.")
}
