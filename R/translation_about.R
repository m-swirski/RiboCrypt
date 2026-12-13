# About tab of the Translation page: release facts, a short pipeline graphic and the tier calibration.
# Every number comes from the release files (release.json, function_manifest.json, dataset.rds,
# overview.rds, tier_calibration.csv), so a new release updates the tab; a missing field shows '-'.
# Read only from translation_data_server(), i.e. after the session unlocked 'translation'.

translation_about_value <- function(x, digits = NULL) {
  if (is.null(x) || !length(x)) return('-')
  x <- unlist(x)[1]
  if (is.na(x) || !nzchar(as.character(x))) return('-')
  if (is.numeric(x)) return(format(round(x, digits %||% 0), big.mark = ',', scientific = FALSE, trim = TRUE))
  as.character(x)
}

translation_about_date <- function(x) {
  x <- translation_about_value(x)
  if (identical(x, '-')) return(x)
  d <- regmatches(x, regexpr('[0-9]{4}-[0-9]{2}-[0-9]{2}', x))
  if (length(d)) d else x
}

translation_read_json <- function(path) {
  if (is.null(path) || length(path) != 1L || !file.exists(path)) return(NULL)
  tryCatch(jsonlite::read_json(path), error = function(e) NULL)
}

# Source date of the GO data in an annotation package snapshot such as 'org.Hs.eg.db 3.22.0'; only
# when the installed package has exactly that version (otherwise the date would describe another snapshot).
.translation_go_date_cache <- new.env(parent = emptyenv())
translation_go_source_date <- function(snapshot) {
  s <- strsplit(trimws(translation_about_value(snapshot)), '[[:space:]]+')[[1]]
  if (length(s) != 2L || !grepl('^[A-Za-z0-9.]+\\.db$', s[1])) return(NULL)
  key <- paste(s, collapse = ' ')
  if (exists(key, .translation_go_date_cache, inherits = FALSE)) return(get(key, .translation_go_date_cache))
  out <- tryCatch({
    if (!requireNamespace(s[1], quietly = TRUE) || as.character(utils::packageVersion(s[1])) != s[2]) NULL else {
      info <- getExportedValue(s[1], paste0(sub('\\.db$', '', s[1]), '_dbInfo'))()
      d <- info$value[info$name == 'GOSOURCEDATE']
      if (length(d) && !is.na(d[1]) && nzchar(d[1])) d[1] else NULL
    }
  }, error = function(e) NULL)
  assign(key, out, .translation_go_date_cache)
  out
}

# Tile facts (label, value, sub) from the release files; pure, so it is tested without the app.
translation_about_facts <- function(release = NULL, manifest = NULL, header = NULL, counts = NULL,
                                    release_dir = NULL, go_date = NULL) {
  v <- translation_about_value
  g <- function(x, ...) { for (k in c(...)) { if (!is.list(x) || is.null(x[[k]])) return(NULL); x <- x[[k]] }; x }
  cnt <- function(k) if (!is.null(counts) && k %in% names(counts)) counts[[k]] else NULL
  go <- g(release, 'go_snapshot') %||% g(manifest, 'go_snapshot')
  files <- g(manifest, 'files')
  tested <- if (is.data.frame(files)) files$rows[files$file %in% 'function_terms.fst'] else
    unlist(lapply(files, function(f) if (is.list(f) && identical(f$file, 'function_terms.fst')) f$rows))
  built <- list(g(release, 'statistics_build', 'build_utc'), g(release, 'function_build', 'build_utc'), g(release, 'prepared_UTC'),
                g(manifest, 'statistics', 'build_utc'), g(manifest, 'build_utc'))
  built <- unlist(lapply(built, translation_about_date)); built <- built[built != '-']
  checks <- g(release, 'TE_checks_passed')
  validated <- g(release, 'validation', 'validation')
  header <- if (is.list(header)) header else NULL
  release <- if (is.list(release)) release else NULL
  manifest <- if (is.list(manifest)) manifest else NULL
  tile <- function(label, value, sub = NULL) list(label = label, value = value, sub = sub)
  list(
    tile('Species', v(header$species)),
    tile('Genes', v(header$genes %||% cnt('genes'))),
    tile('Contexts', v(header$contexts %||% cnt('contexts')), 'cell types and tissues'),
    tile('Matched pairs', v(cnt('atlas_pairs') %||% header$pairs), 'Ribo-seq / RNA-seq libraries'),
    tile('Studies', v(cnt('studies'))),
    tile('GO snapshot', v(go), if (!is.null(go_date)) paste('GO data', v(go_date))),
    tile('GO terms scored', v(g(manifest, 'n_terms_scored', 'predictable')),
         if (length(tested)) paste('of', v(tested), 'tested')),
    tile('Analysis date', translation_about_date(release$source_created), 'TE atlas run'),
    tile('Release', v(if (length(release_dir)) basename(release_dir)),
         if (length(built)) paste('built', max(built))),
    tile('Release checks', if (is.null(checks)) '-' else paste(v(checks), 'passed'),
         if (!is.null(validated)) paste('validation', v(validated))))
}

translation_about_steps <- function() data.frame(
  icon = c('layer-group', 'scale-balanced', 'circle-nodes', 'bullseye', 'ranking-star'),
  title = c('Matched pairs', 'TE per pair', 'Co-variation', 'GO prediction', 'Evidence tiers'),
  text = c('Ribo-seq and RNA-seq gene counts of each matched library pair.',
           'Ribo log-ratios regressed on RNA log-ratios; the residual is TE.',
           'TE profiles across contexts compared gene by gene (proportionality).',
           'Genes ranked by co-variation with term members; terms kept at held-out AUROC > 0.8; random-set null gives q.',
           'Primary, TE-specific, Robust; checked against later GO annotations.'),
  stringsAsFactors = FALSE)

translation_about_tier_short <- function() c(
  robust = 'TE-specific under every alternative TE definition',
  te_specific = 'Primary, and not suggested by RNA co-expression',
  primary = 'Top 1% of non-members, coherent with the term',
  exploratory = 'Top 5% of non-members, no coherence filter')

translation_about_tier_table <- function(calibration = NULL, tier_counts = NULL) {
  short <- translation_about_tier_short(); tiers <- names(short)
  hd <- function(long, brief) shiny::tagList(shiny::span(class = 'hd-long', long), shiny::span(class = 'hd-short', brief))
  pct <- function(x) if (is.null(x) || !length(x) || is.na(x)) '-' else sprintf('%.2f%%', 100 * x)
  fold <- function(x) if (is.null(x) || !length(x) || is.na(x)) '-' else sprintf('%.0f×', x)
  rows <- lapply(tiers, function(t) {
    r <- if (!is.null(calibration) && nrow(calibration)) calibration[calibration$tier %in% t, , drop = FALSE] else NULL
    has <- !is.null(r) && nrow(r) > 0L
    shiny::tags$tr(
      shiny::tags$td(shiny::span(class = paste0('translation-about-tier tier-', t), translation_function_tier_label(t)),
        shiny::div(class = 'translation-about-meaning-inline', short[[t]])),
      shiny::tags$td(class = 'translation-about-meaning', short[[t]]),
      shiny::tags$td(class = 'text-end', translation_about_value(tier_counts[[t]])),
      shiny::tags$td(class = 'text-end', if (has) pct(r$hit_rate[1]) else '-'),
      shiny::tags$td(class = 'text-end', if (has) fold(r$fold_over_baseline[1]) else '-'))
  })
  base <- if (!is.null(calibration) && nrow(calibration) && 'baseline_rate' %in% names(calibration))
    stats::na.omit(calibration$baseline_rate)[1] else NA
  shiny::tagList(
    shiny::div(class = 'table-responsive', shiny::tags$table(class = 'table table-sm translation-about-table',
      shiny::tags$thead(shiny::tags$tr(shiny::tags$th('Tier'), shiny::tags$th(class = 'translation-about-meaning', 'Meaning'),
        shiny::tags$th(class = 'text-end', hd('Novel predictions', 'Novel')), shiny::tags$th(class = 'text-end', hd('Later annotated', 'Later')),
        shiny::tags$th(class = 'text-end', hd('Fold over baseline', 'Fold')))),
      shiny::tags$tbody(rows))),
    shiny::p(class = 'translation-about-note', paste0(
      'Calibration: predictions made with older GO labels, checked against the current snapshot',
      if (!is.na(base)) sprintf(' (baseline: random gene-term pairs, %.3f%%)', 100 * base), '. Ranks are hypotheses, not probabilities.')))
}

translation_about_css <- function() shiny::tags$style(paste(
  '.translation-about{max-width:1100px;}',
  '.translation-about h5{margin:18px 0 8px;font-weight:600;}',
  '.translation-about-tiles{display:grid;grid-template-columns:repeat(auto-fill,minmax(150px,1fr));grid-auto-flow:row dense;gap:10px;}',
  '.translation-about-tile{border:1px solid var(--bs-border-color,#dee2e6);border-radius:8px;padding:10px 12px;background:var(--bs-body-bg,#fff);}',
  '.translation-about-tile .lab{font-size:11px;text-transform:uppercase;letter-spacing:.04em;color:var(--bs-secondary-color,#6c757d);}',
  '.translation-about-tile .val{font-size:18px;font-weight:600;color:var(--bs-primary,#218477);overflow-wrap:anywhere;line-height:1.25;}',
  '.translation-about-tile .sub{font-size:11px;color:var(--bs-secondary-color,#6c757d);}',
  '.translation-about-steps{display:flex;gap:6px;}',
  '.translation-about-step{flex:1 1 0;position:relative;border-top:3px solid var(--bs-primary,#218477);background:var(--bs-tertiary-bg,#f6f8f8);border-radius:6px;padding:10px 10px 8px;font-size:12.5px;}',
  '.translation-about-step .num{display:inline-flex;align-items:center;justify-content:center;width:22px;height:22px;border-radius:50%;background:var(--bs-primary,#218477);color:#fff;font-size:12px;font-weight:600;margin-right:6px;}',
  '.translation-about-step .ttl{font-weight:600;font-size:13.5px;}',
  '.translation-about-step .ico{float:right;color:var(--bs-primary,#218477);opacity:.55;}',
  '.translation-about-step p{margin:6px 0 0;color:var(--bs-body-color,#333);}',
  '.translation-about-arrow{flex:0 0 auto;align-self:center;color:var(--bs-primary,#218477);font-size:14px;}',
  '.translation-about-meaning-inline{display:none;font-size:11.5px;margin-top:3px;white-space:normal;}',
  '.translation-about-tile.wide{grid-column:span 2;}',
  '.translation-about-table .hd-short{display:none;}',
  '@media (max-width:767px){.translation-about-steps{flex-direction:column;gap:4px;}',
  '.translation-about-arrow{transform:rotate(90deg);}',
  '.translation-about-meaning{display:none;}.translation-about-meaning-inline{display:block;}',
  '.translation-about-table .hd-long{display:none;}.translation-about-table .hd-short{display:inline;}}',
  '.translation-about-table{font-size:12.5px;margin-bottom:4px;}',
  '.translation-about-tier{display:inline-block;padding:1px 8px;border-radius:10px;font-weight:600;font-size:11.5px;white-space:nowrap;background:#e6f2f0;color:#17645a;}',
  '.translation-about-tier.tier-robust{background:#218477;color:#fff;}',
  '.translation-about-tier.tier-te_specific{background:#7dbdb3;color:#0f3f39;}',
  '.translation-about-tier.tier-exploratory{background:#eef0f1;color:#5b7280;}',
  '.translation-about-note{font-size:11.5px;color:var(--bs-secondary-color,#6c757d);}',
  '.translation-about-footer{margin-top:14px;padding:8px 12px;border-left:3px solid var(--bs-primary,#218477);background:var(--bs-tertiary-bg,#f6f8f8);font-size:13px;}',
  NULL))

# The About panel: tiles, pipeline, tier table, contact line and the collapsed full method text.
translation_about_ui <- function(facts, calibration = NULL, tier_counts = NULL, methods = NULL) {
  tiles <- lapply(facts, function(f) shiny::div(class = if (nchar(f$value) > 16) 'translation-about-tile wide' else 'translation-about-tile',
    shiny::div(class = 'lab', f$label), shiny::div(class = 'val', f$value),
    if (!is.null(f$sub)) shiny::div(class = 'sub', f$sub)))
  st <- translation_about_steps()
  steps <- lapply(seq_len(nrow(st)), function(i) shiny::tagList(
    if (i > 1L) shiny::span(class = 'translation-about-arrow', shiny::icon('chevron-right')),
    shiny::div(class = 'translation-about-step',
      shiny::span(class = 'ico', shiny::icon(st$icon[i])), shiny::span(class = 'num', i), shiny::span(class = 'ttl', st$title[i]),
      shiny::p(st$text[i]))))
  shiny::div(class = 'translation-about', translation_about_css(),
    shiny::h5('This release'), shiny::div(class = 'translation-about-tiles', tiles),
    shiny::h5('How the analysis works'), shiny::div(class = 'translation-about-steps', steps),
    shiny::h5('Evidence tiers'), translation_about_tier_table(calibration, tier_counts),
    shiny::div(class = 'translation-about-footer', shiny::icon('envelope'),
      ' Questions or full method details: contact the RiboCrypt team.'),
    methods)
}
