# Shared look of the phase 3 feature pages (selection report, study card, atlas in numbers,
# showcase, export menu). Uses Lead A's CSS tokens (--rc-ink, --rc-muted, --rc-accent, --rc-surface,
# --rc-border, --rc-radius; rc_app_header_theme.R) with fallbacks, so the pages also render in an
# app without the context bar. Included once per page (htmltools::singleton).

#' Categorical colours of the feature pages (fixed order, never cycled; the 9th level folds into "Other")
#' @return character(8) hex
#' @keywords internal
rc_cat_colours <- function() c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")

#' Neutral colours: "Other" and "not stated" levels
#' @keywords internal
rc_neutral_colours <- function() c(Other = "#9aa7a8", `(not stated)` = "#d5dcdc")

#' "n libraries · k studies": the replication unit (study) is shown next to every library count
#' @param n,k integer (k NA / NULL: libraries only)
#' @return character
#' @keywords internal
rc_n_label <- function(n, k = NULL) {
  fmt <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
  lib <- paste(fmt(n), ifelse(n == 1L, "library", "libraries"))
  if (is.null(k)) return(lib)
  ifelse(is.na(k), lib, paste0(lib, " · ", fmt(k), ifelse(k == 1L, " study", " studies")))
}

#' Stylesheet of the feature pages
#' @keywords internal
rc_pages_style <- function() {
  htmltools::singleton(shiny::tags$style(shiny::HTML("
  .rc-page { max-width: 1320px; margin: 0 auto 48px auto; padding: 0 4px; color: var(--rc-ink, #253f47); }
  .rc-page h2.rc-page-title { font-size: 24px; font-weight: 650; margin: 10px 0 2px 0; letter-spacing: -.01em; }
  .rc-page .rc-page-sub { color: var(--rc-muted, #74888a); font-size: 14px; margin: 0 0 14px 0; max-width: 78ch; }
  .rc-card { background: #fff; border: 1px solid var(--rc-border, #e2ebe8); border-radius: var(--rc-radius, 14px);
    padding: 16px 18px; box-shadow: 0 6px 24px rgba(30,71,67,.06); margin-bottom: 16px; min-width: 0; }
  .rc-card-title { font-size: 12px; text-transform: uppercase; letter-spacing: .08em; font-weight: 650;
    color: var(--rc-accent, #218477); margin: 0 0 8px 0; }
  .rc-card-head { display: flex; flex-wrap: wrap; gap: 8px 12px; align-items: baseline; justify-content: space-between; }
  .rc-card-note { color: var(--rc-muted, #74888a); font-size: 12.5px; margin: 6px 0 0 0; }
  .rc-grid { display: grid; gap: 16px; grid-template-columns: repeat(12, minmax(0, 1fr)); align-items: start; }
  .rc-page .js-plotly-plot, .rc-page .plotly.html-widget { max-width: 100%; }
  .rc-grid > .rc-card { margin-bottom: 0; }
  .rc-col-4 { grid-column: span 4; } .rc-col-5 { grid-column: span 5; } .rc-col-6 { grid-column: span 6; }
  .rc-col-7 { grid-column: span 7; } .rc-col-8 { grid-column: span 8; } .rc-col-12 { grid-column: span 12; }
  @media (max-width: 900px) { .rc-grid > [class*='rc-col-'] { grid-column: span 12; } }
  /* stat tiles */
  .rc-tiles { display: grid; grid-template-columns: repeat(auto-fit, minmax(128px, 1fr)); gap: 10px; margin-bottom: 16px; }
  .rc-tile { background: var(--rc-surface, #f6faf8); border: 1px solid var(--rc-border, #e2ebe8);
    border-radius: var(--rc-radius, 14px); padding: 10px 14px; min-width: 0; }
  .rc-tile-value { font-size: 26px; font-weight: 650; line-height: 1.15; font-variant-numeric: tabular-nums; }
  .rc-tile-label { font-size: 12.5px; color: var(--rc-muted, #74888a); }
  /* chips and badges */
  .rc-chip { display: inline-flex; align-items: center; gap: 6px; padding: 2px 10px; border-radius: 999px;
    border: 1px solid var(--rc-border, #e2ebe8); background: var(--rc-surface, #f6faf8); font-size: 12.5px;
    white-space: nowrap; color: var(--rc-ink, #253f47); text-decoration: none; }
  a.rc-chip:hover { border-color: var(--rc-accent, #218477); color: var(--rc-accent, #218477); }
  .rc-swatch { display: inline-block; width: 10px; height: 10px; border-radius: 3px; flex: 0 0 auto; }
  .rc-fair-badge { display: inline-flex; align-items: center; gap: 6px; padding: 2px 10px; border-radius: 999px;
    font-size: 12.5px; font-weight: 600; border: 1px solid; white-space: nowrap; cursor: help; }
  .rc-fair-paired { color: #17643a; background: #e8f6ee; border-color: #b9e2c9; }
  .rc-fair-partly { color: #8a5a00; background: #fff5e0; border-color: #f3d79b; }
  .rc-fair-confounded { color: #9b1c1c; background: #fdecec; border-color: #f3bcbc; }
  .rc-fair-single { color: var(--rc-muted, #74888a); background: var(--rc-surface, #f6faf8); border-color: var(--rc-border, #e2ebe8); }
  /* selection report */
  .rc-verdict { list-style: none; padding: 0; margin: 0; }
  .rc-verdict li { display: flex; gap: 10px; align-items: flex-start; padding: 6px 0; font-size: 14px; }
  .rc-verdict .rc-v-icon { flex: 0 0 22px; height: 22px; border-radius: 50%; display: inline-flex; align-items: center;
    justify-content: center; font-size: 12px; font-weight: 700; color: #fff; margin-top: 1px; }
  .rc-v-ok .rc-v-icon { background: #1a9850; } .rc-v-warn .rc-v-icon { background: #e08a00; }
  .rc-v-bad .rc-v-icon { background: #d73027; } .rc-v-info .rc-v-icon { background: #8fa3a5; }
  .rc-comp { display: grid; grid-template-columns: minmax(84px, 120px) minmax(0, 1fr); gap: 4px 12px; align-items: center; }
  .rc-comp-field { grid-column: 1 / -1; font-weight: 650; font-size: 13px; margin-top: 12px; }
  .rc-comp-group { font-size: 12.5px; color: var(--rc-muted, #74888a); overflow: hidden; text-overflow: ellipsis;
    white-space: nowrap; text-align: right; }
  .rc-stack { display: flex; height: 18px; gap: 2px; min-width: 0; }
  .rc-stack > span { display: block; height: 100%; min-width: 2px; border-radius: 3px; }
  .rc-legend { grid-column: 1 / -1; display: flex; flex-wrap: wrap; gap: 4px 12px; font-size: 12px;
    color: var(--rc-muted, #74888a); }
  .rc-legend span.rc-leg { display: inline-flex; align-items: center; gap: 5px; }
  .rc-actions { display: flex; flex-wrap: wrap; gap: 8px; align-items: center; }
  /* small HTML tables only: rc_table_output() DataTables carry the same class and must show their pager */
  .rc-table-wrap:not(.datatables) { max-width: 100%; overflow-x: auto; max-height: 320px; overflow-y: auto; }
  table.rc-table { width: 100%; border-collapse: collapse; font-size: 13px; font-variant-numeric: tabular-nums; }
  table.rc-table th { position: sticky; top: 0; background: #fff; text-align: left; font-weight: 650; font-size: 12px;
    color: var(--rc-muted, #74888a); border-bottom: 1px solid var(--rc-border, #e2ebe8); padding: 5px 10px 5px 0; white-space: nowrap; }
  table.rc-table td { padding: 4px 10px 4px 0; border-bottom: 1px solid #f0f4f3; white-space: nowrap; }
  table.rc-table td.rc-num, table.rc-table th.rc-num { text-align: right; }
  table.rc-table td.rc-zero { color: #b8c4c4; }
  table.rc-table td.rc-warn-cell { color: #8a5a00; background: #fff8ea; }
  /* study card */
  .rc-study-head h3 { font-size: 20px; font-weight: 650; margin: 0; }
  .rc-study-head .rc-study-meta { color: var(--rc-muted, #74888a); font-size: 14px; }
  .rc-strip { display: flex; flex-wrap: wrap; gap: 3px; }
  .rc-strip a, .rc-strip span.rc-sq { width: 16px; height: 16px; border-radius: 4px; display: block; cursor: pointer; }
  .rc-strip a:hover { outline: 2px solid var(--rc-ink, #253f47); outline-offset: 1px; }
  .rc-study-sections { display: grid; gap: 14px 28px; grid-template-columns: minmax(0, 3fr) minmax(0, 2fr); margin-top: 12px; }
  @media (max-width: 900px) { .rc-study-sections { grid-template-columns: minmax(0, 1fr); } }
  .rc-inline-select { display: inline-flex; align-items: center; gap: 6px; flex-wrap: wrap; }
  .rc-inline-select .form-group { margin: 0; width: auto; }
  .rc-inline-select select { width: auto !important; display: inline-block; padding: 3px 34px 3px 10px !important; font-size: 13px; height: auto; }
  /* showcase */
  .rc-showcase-grid { display: grid; gap: 16px; grid-template-columns: repeat(auto-fill, minmax(290px, 1fr)); }
  .rc-show-card { display: flex; flex-direction: column; margin: 0; }
  .rc-show-card h3 { font-size: 17px; font-weight: 650; margin: 0 0 6px 0; }
  .rc-show-card p { font-size: 13.5px; margin: 0 0 6px 0; }
  .rc-show-card .rc-show-k { font-size: 11px; text-transform: uppercase; letter-spacing: .07em; color: var(--rc-muted, #74888a);
    font-weight: 650; margin-right: 4px; }
  .rc-show-foot { margin-top: auto; padding-top: 8px; display: flex; flex-wrap: wrap; gap: 6px 10px; align-items: center;
    justify-content: space-between; font-size: 12.5px; color: var(--rc-muted, #74888a); }
  .rc-show-foot .btn { white-space: nowrap; }
  /* export menu */
  .rc-export { display: inline-block; position: relative; }
  .rc-export .dropdown-menu { font-size: 13.5px; min-width: 210px; }
  .rc-export .dropdown-item small { color: var(--rc-muted, #74888a); display: block; font-size: 11.5px; }
  .rc-methods-text { width: 100%; min-height: 150px; font-size: 13.5px; line-height: 1.5; border: 1px solid var(--rc-border, #e2ebe8);
    border-radius: 10px; padding: 10px 12px; background: var(--rc-surface, #f6faf8); color: var(--rc-ink, #253f47); }
  pre.rc-methods-code { font-size: 12.5px; background: #f4f6f6; border-radius: 10px; padding: 10px 12px; white-space: pre-wrap; }
  @media (max-width: 600px) {
    .rc-card { padding: 12px 12px; } .rc-tile-value { font-size: 21px; }
    .rc-comp { grid-template-columns: minmax(0, 1fr); } .rc-comp-group { text-align: left; }
    .modal-dialog.modal-xl { margin: 6px; }
  }
  ")))
}
