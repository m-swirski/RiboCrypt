# Single locus (WIP builder S, ca860b3; reused in phase 4): resolve the app gene in a gene index and drive a
# hosted module's gene / isoform selects to a locus with the pending-locus mechanism of the MegaBrowser
# (megabrowser_pending_locus_step()), so no isoform is dropped when the gene select resets it.

#' Is (gene, tx) a locus of the gene index
#' @param gene gene label, tx transcript id, index data.table(value, label) or NULL
#' @keywords internal
locus_valid <- function(gene, tx, index) {
  ok <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  if (!ok(gene) || !ok(tx) || is.null(index)) return(FALSE)
  any(index$label == gene & index$value == tx)
}

#' Resolve the app's gene (v2$gene) in a gene index
#'
#' Pages write different ids: "SYMBOL-geneid" (browser, megabrowser, gene card), a transcript id
#' (Differential, links), a bare gene id (Ortholog) or a symbol (search). The first isoform is used unless
#' the gene carries a transcript of this gene (`tx`).
#' @param gene NULL or list(id, label, tx)
#' @param index data.table(value = transcript id, label = "SYMBOL-geneid") or NULL
#' @return NULL (not in this annotation) or list(gene = label, tx, explicit_tx = tx named by the gene or NULL)
#' @keywords internal
locus_resolve_gene <- function(gene, index) {
  id <- if (is.list(gene)) gene$id else gene
  if (!is.character(id) || length(id) != 1L || is.na(id) || !nzchar(id) || is.null(index) || !nrow(index)) return(NULL)
  label <- as.character(index$label); value <- as.character(index$value)
  explicit <- NULL
  i <- match(id, label)
  if (is.na(i)) { i <- match(id, value); if (!is.na(i)) explicit <- id }
  if (is.na(i)) i <- which(endsWith(label, paste0("-", id)))[1]
  if (is.na(i)) i <- match(toupper(id), toupper(sub("-[^-]*$", "", label)))
  if (is.na(i)) return(NULL)
  g <- label[i]
  tx <- if (is.list(gene)) gene$tx else NULL
  if (is.character(tx) && length(tx) == 1L && any(label == g & value == tx)) explicit <- tx
  list(gene = g, tx = explicit %||% value[match(g, label)], explicit_tx = explicit)
}

#' Key of what a pane shows (the locus; the selection track view adds its libraries)
#' @keywords internal
locus_draw_key <- function(target, pane, tracks_key = NULL) {
  paste(target$gene %||% "", target$tx %||% "", if (identical(pane, "selection")) tracks_key %||% "", sep = "|")
}

#' Drive a hosted module's gene / isoform selects to a locus, then call back
#'
#' push(gene, tx): nothing to change -> `on_synced()` at once; else the gene (or isoform) select is
#' updated and the request stays pending: the module's gene observer resets the isoform after the gene
#' round trip, the pending isoform is re-applied when it is overwritten, and `on_synced()` runs once
#' the requested isoform has stayed selected for megabrowser_request_settle_ms().
#' @param input root input; session root session; module namespace of the hosted module
#' @param gene_index function returning data.table(value, label) of the module's annotation
#' @param on_synced function called when the module shows the pushed locus
#' @return list(push = function(gene, tx) -> logical (FALSE: gene not in this annotation), pending = reactiveVal,
#'  in_sync = function(gene, tx))
#' @keywords internal
locus_follower <- function(input, session, module, gene_index, on_synced) {
  scope <- session$makeScope(module)
  gid <- paste0(module, "-gene"); tid <- paste0(module, "-tx")
  pending <- shiny::reactiveVal(NULL)
  in_sync <- function(gene, tx) identical(shiny::isolate(input[[gid]]), gene) && identical(shiny::isolate(input[[tid]]), tx)
  select_tx <- function(gene, tx, idx) shiny::withReactiveDomain(scope,
    tx_update_select_isolated(gene, idx, selected = tx, page = module))
  push <- function(gene, tx) {
    idx <- shiny::isolate(gene_index())
    if (is.null(idx) || !gene %in% idx$label) return(FALSE)
    if (!any(idx$label == gene & idx$value == tx)) tx <- idx$value[match(gene, idx$label)]
    if (in_sync(gene, tx)) { pending(NULL); on_synced(); return(TRUE) }
    pending(list(gene = gene, tx = tx, until = Sys.time() + 15))
    if (!identical(shiny::isolate(input[[gid]]), gene)) {
      shiny::withReactiveDomain(scope, gene_update_select_internal(idx, selected = gene))
    } else select_tx(gene, tx, idx)
    TRUE
  }
  shiny::observeEvent(list(input[[gid]], input[[tid]]), {
    p <- pending()
    shiny::req(p)
    step <- megabrowser_pending_locus_step(p, input[[gid]], input[[tid]])
    if (step == "expired") return(pending(NULL))
    if (step == "apply") select_tx(p$gene, p$tx, shiny::isolate(gene_index()))
    if (step == "plot") shinyjs::delay(megabrowser_request_settle_ms(), shiny::isolate({
      now <- pending()
      if (!is.null(now) && identical(now$tx, p$tx) && identical(input[[tid]], p$tx)) { pending(NULL); on_synced() }
    }))
  }, ignoreInit = TRUE)
  list(push = push, pending = pending, in_sync = in_sync)
}

