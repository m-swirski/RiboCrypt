# Agent review reports of Translation function predictions (All novel view, "Report" column).
# Reports are keyed by gene and term ("gene_id|GO_ID"; "gene_id|*" = a gene-level report), so they are
# independent of the release and live in a sibling directory of the release root:
#   <translation root>/reports/reports_current.fst (optional, preferred) or reports_current.csv
# where <translation root> is the parent of translation_data_dir (".../RiboCrypt_translation/current").
# Private like every Translation product: read only from translation_data_server(), i.e. after the
# session unlocked 'translation'. No static file serving and no download of report text.

translation_report_columns <- function() c('report_key', 'gene_id', 'symbol', 'GO_ID', 'term', 'tier',
  'release_reviewed', 'status_in_release', 'analysed_at_utc', 'reviewer', 'review_mode', 'verdict', 'confidence',
  'conclusion', 'key_evidence', 'experiment', 'expected_if_true', 'caveats', 'evidence_path')

translation_report_verdicts <- function() c(likely = 'likely', possible = 'possible', unlikely = 'unlikely',
                                            artefact = 'artefact')

#' Directory of the Translation review reports
#'
#' Order: browser_options['translation_reports_dir'], option RiboCrypt.translation_reports_dir,
#' env RIBOCRYPT_TRANSLATION_REPORTS_DIR, else "reports" next to the configured translation_data_dir
#' (the unresolved path, so the sibling of the `current` alias).
#' @keywords internal
translation_reports_dir <- function(browser_options = NULL) {
  d <- translation_option(browser_options, 'translation_reports_dir',
                          getOption('RiboCrypt.translation_reports_dir', Sys.getenv('RIBOCRYPT_TRANSLATION_REPORTS_DIR', '')))
  if (nzchar(d %||% '')) return(path.expand(d))
  data_dir <- translation_data_dir(browser_options)
  if (!nzchar(data_dir)) return('')
  file.path(dirname(sub('/+$', '', data_dir)), 'reports')
}

.translation_reports_cache <- new.env(parent = emptyenv())

#' Read the current reports table (NULL when none is published)
#' @keywords internal
translation_reports_read <- function(dir) {
  if (is.null(dir) || length(dir) != 1L || is.na(dir) || !nzchar(dir) || !dir.exists(dir)) return(NULL)
  fst_path <- file.path(dir, 'reports_current.fst'); csv_path <- file.path(dir, 'reports_current.csv')
  path <- if (file.exists(fst_path) && requireNamespace('fst', quietly = TRUE)) fst_path else if (file.exists(csv_path)) csv_path else return(NULL)
  real <- normalizePath(path, mustWork = TRUE)  # follows the reports_current -> versioned file symlink
  info <- file.info(real); cache_key <- paste(real, info$size, as.numeric(info$mtime), sep = '|')
  if (exists(cache_key, .translation_reports_cache, inherits = FALSE)) return(get(cache_key, .translation_reports_cache, inherits = FALSE))
  # A broken reports file must not break the predictions table: warn and show "not yet reviewed".
  r <- tryCatch(translation_reports_clean(if (grepl('\\.fst$', real)) data.table::setDT(fst::read_fst(real)) else
    # read.csv: RFC 4180 quoting ("" inside quoted text, as fwrite writes it); report tables are small
    utils::read.csv(real, colClasses = 'character', na.strings = character(), encoding = 'UTF-8', check.names = FALSE)),
    error = function(e) { warning('Translation reports not read: ', conditionMessage(e), call. = FALSE); NULL })
  if (is.null(r)) return(NULL)
  rm(list = ls(.translation_reports_cache), envir = .translation_reports_cache)
  assign(cache_key, r, .translation_reports_cache)
  r
}

# Character columns, missing schema columns added empty, unusable rows dropped, one row per key (last wins).
translation_reports_clean <- function(r) {
  r <- data.table::as.data.table(r)
  miss <- setdiff(translation_report_columns(), names(r))
  if ('report_key' %in% miss) stop('Translation reports table lacks the report_key column.', call. = FALSE)
  for (m in miss) data.table::set(r, j = m, value = rep('', nrow(r)))
  for (m in names(r)) data.table::set(r, j = m, value = { v <- as.character(r[[m]]); v[is.na(v)] <- ''; trimws(v) })
  r <- r[nzchar(report_key)]
  r[, verdict := tolower(verdict)]
  r <- r[!duplicated(report_key, fromLast = TRUE)]
  r[]
}

#' Report row of each prediction row: exact "gene_id|GO_ID", else gene-level "gene_id|*", else NA.
#' The matched report shows as "not yet reviewed" when its verdict is "not_reviewed" (or unknown); an exact
#' row with that verdict is still the match (it does not fall back to the gene-level report).
#' @return integer index into reports (NA = not yet reviewed)
#' @keywords internal
translation_reports_match <- function(z, reports) {
  n <- nrow(z)
  if (is.null(reports) || !nrow(reports) || !n) return(rep(NA_integer_, n))
  gene <- as.character(z$gene_id); term <- as.character(z$GO_ID)
  i <- match(paste(gene, term, sep = '|'), reports$report_key)
  g <- match(paste(gene, '*', sep = '|'), reports$report_key)
  i[is.na(i)] <- g[is.na(i)]
  i[!is.na(i) & !reports$verdict[i] %in% translation_report_verdicts()] <- NA_integer_
  i
}

translation_report_verdict_label <- function(verdict, confidence = '') {
  v <- ifelse(verdict %in% translation_report_verdicts(), verdict, 'not yet reviewed')
  ifelse(nzchar(confidence %||% '') & v != 'not yet reviewed', paste0(v, ' (', confidence, ')'), v)
}

#' Report column: verdict chip + button (html) or the verdict text (CSV)
#' @param ns_input namespaced input id the button sets to the report key
#' @keywords internal
translation_reports_column <- function(z, reports, html = TRUE, ns_input = 'report_open') {
  i <- translation_reports_match(z, reports)
  has <- !is.na(i)
  out <- rep('not yet reviewed', nrow(z))
  none <- '<span class="text-muted translation-report-none">not yet reviewed</span>'
  if (!any(has)) return(if (isTRUE(html)) rep(none, nrow(z)) else out)
  r <- reports[i[has]]
  lab <- translation_report_verdict_label(r$verdict, r$confidence)
  if (!isTRUE(html)) { out[has] <- lab; return(out) }
  esc <- function(x) htmltools::htmlEscape(x, attribute = TRUE)
  out[!has] <- none
  # The leading verdict word keeps sorting and the table search meaningful; the click must not select the row
  # (DT selects rows on mousedown, so both events stop here).
  out[has] <- sprintf(paste0('<button type="button" class="btn btn-xs translation-report-btn verdict-%s" title="Open the review" ',
    'onmousedown="event.stopPropagation();" onclick="event.stopPropagation();Shiny.setInputValue(\'%s\',this.dataset.key,{priority:\'event\'});" data-key="%s">%s &#9656;</button>'),
    esc(r$verdict), esc(ns_input), esc(r$report_key), esc(lab))
  out
}

translation_report_css <- function() shiny::tags$style(paste(
  '.translation-report-btn{border-radius:10px;padding:1px 8px;font-size:12px;white-space:nowrap;border:1px solid transparent;}',
  '.translation-report-btn.verdict-likely{background:#d1e7dd;color:#0f5132;border-color:#a3cfbb;}',
  '.translation-report-btn.verdict-possible{background:#fff3cd;color:#664d03;border-color:#ffe69c;}',
  '.translation-report-btn.verdict-unlikely{background:#e2e3e5;color:#41464b;border-color:#c4c8cb;}',
  '.translation-report-btn.verdict-artefact{background:#f8d7da;color:#842029;border-color:#f1aeb5;}',
  '.translation-report-none{font-size:12px;}',
  '.translation-report-modal dt{margin-top:10px;font-weight:600;}',
  '.translation-report-modal dd{margin-left:0;}',
  '.translation-report-modal ul{padding-left:18px;margin-bottom:0;}',
  '.translation-report-modal code{overflow-wrap:anywhere;word-break:break-all;white-space:normal;}',
  '.translation-report-modal .meta{font-size:12px;color:var(--bs-secondary-color,#6c757d);overflow-wrap:anywhere;}',
  '@media (max-width:576px){.modal-dialog.modal-lg{margin:6px;max-width:none;}.translation-report-modal{font-size:14px;}}'))

#' Modal of one report
#' @keywords internal
translation_report_modal <- function(r) {
  val <- function(x) if (length(x) == 1L && nzchar(x)) x else '-'
  bullets <- trimws(strsplit(r$key_evidence, '\\s*\u2022\\s*')[[1]]); bullets <- bullets[nzchar(bullets)]
  item <- function(label, body) shiny::tagList(shiny::tags$dt(label), shiny::tags$dd(body))
  title <- paste0(val(r$symbol), ' \u00b7 ', if (identical(r$GO_ID, '*')) 'all predicted terms of the gene' else paste0(val(r$term), ' (', r$GO_ID, ')'))
  mode <- if (identical(r$review_mode, 'automated_triage')) 'automated triage (rule-based, not individually judged)' else
    if (identical(r$review_mode, 'llm_review')) 'agent review (individually judged)' else val(r$review_mode)
  shiny::modalDialog(title = title, size = 'l', easyClose = TRUE, footer = shiny::modalButton('Close'),
    shiny::div(class = 'translation-report-modal',
      translation_report_css(),
      shiny::p(shiny::span(class = paste0('btn btn-xs translation-report-btn verdict-', r$verdict),
                           translation_report_verdict_label(r$verdict, r$confidence)),
               ' ', shiny::span(class = 'meta', sprintf('%s \u00b7 reviewed %s UTC by %s \u00b7 tier at review: %s \u00b7 %s',
                 mode, val(r$analysed_at_utc), val(r$reviewer), val(r$tier), val(r$release_reviewed)))),
      if (identical(r$status_in_release, 'dropped')) shiny::p(class = 'text-warning', 'This prediction is not in the newer release.'),
      shiny::tags$dl(
        item('Conclusion', val(r$conclusion)),
        item('Key evidence', if (length(bullets)) shiny::tags$ul(lapply(bullets, shiny::tags$li)) else '-'),
        item('Simplest experiment to validate or invalidate', val(r$experiment)),
        item('Expected result', val(r$expected_if_true)),
        item('Caveats', val(r$caveats)),
        item('Evidence (server path)', shiny::tags$code(val(r$evidence_path)))),
      shiny::p(class = 'meta', style = 'margin-top:12px;',
        'Reports are agent reviews of stored predictions; TE co-variation is a hypothesis generator, not proof of function.')))
}
