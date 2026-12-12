#' Compact, display-only controls for MegaBrowser.
#'
#' Design pass 2026-12-08: the display options live in a closed "View options" drawer
#' (rc_advanced_drawer(), opens itself when a restored value differs from its default); the plot
#' legends and the library / row counts stay visible under it. Ids and classes read by
#' megabrowser_layout.js are unchanged.
#' @noRd
megabrowser_view_controls <- function(ns) {
  div(class = "mega-view-toolbar",
    rc_advanced_drawer(class = "mega-view-advanced", label = "View options",
      # no auto-open defaults: none of these is restored from a link, the checkboxes would be read as "on" by
      # rc_advanced.js and enrichment_metadata is briefly empty while its choices arrive
      defaults = list(),
      div(class = "mega-view-controls",
        checkboxInput(ns("collapsed_clusters"), "Collapsed clusters", FALSE),
        checkboxInput(ns("collapsed_translons"), "Collapse translons", FALSE),
        selectizeInput(ns("visible_groups"), "Visible groups", choices = NULL, multiple = TRUE,
                       options = list(placeholder = "All groups")),
        selectizeInput(ns("enrichment_metadata"), "Enrichment metadata", choices = c("Grouping" = "grouping")),
        # rank view preset (megabrowser_rank_view.R): sets the options below to the paper's Fig. 6C
        actionButton(ns("fig6c_preset"), "Paper preset (Fig. 6C)", icon = icon("book"),
                     class = "btn-sm btn-outline-secondary mega-fig6c-preset",
                     title = megabrowser_fig6c_tooltip())),
      megabrowser_rank_controls(ns),
      div(class = "mega-layout-controls mega-display-controls",
        tags$label(class = "mega-display-option", tags$input(type = "checkbox", checked = "checked",
          class = "mega-sidebar-control"), " Metadata sidebar"),
        tags$label(class = "mega-display-option", tags$input(id = ns("heatmap_only"), type = "checkbox",
          class = "mega-focus-control"), " Heatmap only"),
        tags$label(class = "mega-height-option", "Plot height",
          tags$input(type = "range", class = "mega-height-control", min = 400, max = 1200,
                     step = 100, value = 700, `aria-label` = "Plot height")),
        tags$button(id = ns("reset_view"), type = "button", class = "btn btn-sm btn-outline-secondary mega-reset-view",
                    title = "Reset zoom", `aria-label` = "Reset zoom", icon("expand"), " Reset zoom"))),
    megabrowser_subset_controls(ns),
    div(class = "mega-layout-controls mega-plot-info",
      uiOutput(ns("region_score_legend"), inline = TRUE, class = "mega-region-legend"),
      uiOutput(ns("frame_legend"), inline = TRUE, class = "mega-frame-legend"),
      tags$span(class = "mega-support-key", title = "Below the configured supporting-library or per-library coverage-sum threshold.", "x Low support"),
      textOutput(ns("display_counts"), inline = TRUE)))
}

#' Distinguish focused libraries from displayed mean rows.
#' @noRd
megabrowser_display_counts <- function(original, display) {
  total <- ncol(original)
  visible <- if (isTRUE(attr(display$table, "collapsed_clusters"))) sum(display$meta$libraries) else ncol(display$table)
  count <- format(visible, big.mark = ",")
  if (visible != total) count <- paste(count, "of", format(total, big.mark = ","))
  if (isTRUE(attr(display$table, "collapsed_translons")) &&
      isTRUE(attr(display$table, "split_by_frame"))) {
    regions <- attr(display$table, "translon_regions")
    return(sprintf("%s libraries | %s %s | %s regions (%s phase cells)", count,
      format(ncol(display$table), big.mark = ","), if (ncol(display$table) == 1L) "row" else "rows",
      format(length(unique(regions$Parent_region)), big.mark = ","), format(nrow(display$table), big.mark = ",")))
  }
  sprintf("%s libraries | %s %s | %s %s", count,
          format(ncol(display$table), big.mark = ","), if (ncol(display$table) == 1L) "row" else "rows",
          format(if (isTRUE(attr(display$table, "collapsed_translons"))) nrow(display$table) else nrow(original), big.mark = ","),
          if (isTRUE(attr(display$table, "collapsed_translons"))) "regions" else "positions")
}

#' Scoped responsive MegaBrowser layout and client-only view preferences.
#' @noRd
megabrowser_layout_assets <- function() {
  tagList(tags$style(HTML(paste(
    ".mega-workspace {--mega-height:700px;}",
    ".mega-view-controls,.mega-layout-controls {display:flex;align-items:center;gap:20px;flex-wrap:wrap;padding:6px 0;}",
    ".mega-view-controls .form-group {margin:0;}",
    ".mega-view-controls .shiny-input-container {width:auto;}",
    ".mega-view-controls > .shiny-input-container:nth-child(3) {width:320px;max-width:100%;}",
    ".mega-view-controls .checkbox {margin:0;}",
    ".mega-view-controls > .shiny-input-container:last-child,.mega-view-controls > .shiny-input-container:nth-child(4) {width:240px;max-width:100%;}",
    # rank view (megabrowser_rank_view.R): compact option rows, sidebar on the right / of custom width
    ".mega-rank-controls {gap:14px;align-items:flex-end;padding:2px 0;}",
    ".mega-rank-controls > .shiny-input-container,.mega-rank-controls > .shiny-input-container:last-child,.mega-rank-controls > .shiny-input-container:nth-child(3),.mega-rank-controls > .shiny-input-container:nth-child(4) {width:auto;}",
    ".mega-rank-controls label,.mega-rank-controls .checkbox span {font-weight:normal;font-size:12px;margin-bottom:1px;}",
    ".mega-rank-controls .selectize-input {min-height:30px;padding:3px 8px;font-size:13px;}",
    ".mega-rank-controls .form-control {height:30px;padding:2px 6px;}",
    ".mega-workspace.mega-sidebar-custom .mega-plot-grid {grid-template-columns:var(--mega-sidebar-width,8%) calc(100% - var(--mega-sidebar-width,8%));}",
    ".mega-workspace.mega-sidebar-right .mega-plot-grid {grid-template-columns:calc(100% - var(--mega-sidebar-width,8%)) var(--mega-sidebar-width,8%);}",
    ".mega-workspace.mega-sidebar-right .mega-plot-sidebar {grid-column:2;}",
    ".mega-workspace.mega-sidebar-right .mega-plot-main {grid-column:1;}",
    ".mega-workspace.mega-hide-sidebar.mega-sidebar-right .mega-plot-grid {grid-template-columns:100% 0;}",
    ".mega-workspace.mega-hide-sidebar.mega-sidebar-custom .mega-plot-grid {grid-template-columns:0 100%;}",
    ".mega-workspace.mega-hide-sidebar.mega-sidebar-custom.mega-sidebar-right .mega-plot-grid {grid-template-columns:100% 0;}",
    # rank sidebar: strip headers, tick labels and the legend are drawn outside the 8 px plot margins
    ".mega-workspace.mega-rank-sidebar .mega-plot-sidebar .main-svg {overflow:visible;}",
    # layout options: x ticks, x title and the colour bar use the space of the gene track under the heatmap
    ".mega-workspace.mega-paper-layout .mega-gene-track {display:none;}",
    ".mega-workspace.mega-paper-layout .mega-heatmap-track .main-svg {overflow:visible;}",
    ".mega-view-toolbar {margin:2px 0 4px;}",
    "details.mega-view-advanced > .rc-advanced-body {display:block;padding:4px 0 6px;}",
    ".mega-plot-info {padding:2px 0;min-height:0;}",
    # validate(need()) messages read as a next-step note, not as a red error (real errors stay red)
    ".mega-workspace .shiny-output-error-validation {color:var(--rc-ink,#253f47);background:var(--rc-surface,#f6faf8);",
    "border:1px solid var(--rc-border,#e2ebe8);border-left:4px solid var(--rc-accent,#218477);border-radius:10px;",
    "padding:14px 18px;margin:10px 0;max-width:720px;font-size:15px;height:auto!important;min-height:0!important;}",
    ".mega-workspace .shiny-output-error-validation::before {content:none;}",
    ".mega-display-option,.mega-height-option {font-weight:normal;margin:0;}",
    ".mega-height-option {display:flex;align-items:center;gap:10px;}",
    ".mega-height-control {width:120px!important;}",
    ".mega-region-legend {display:none;font-size:12px;align-items:center;gap:12px;}",
    ".mega-frame-score .mega-region-legend {display:flex;}",
    ".mega-support-key {display:none;font-size:12px;color:#666666;}.mega-region-support .mega-support-key {display:inline;}",
    ".mega-region-legend span {display:inline-flex;align-items:center;gap:4px;white-space:nowrap;}",
    ".mega-region-legend i {display:inline-block;width:12px;height:12px;border:1px solid #777;}",
    "@media(max-width:767px){.mega-translon-score .mega-region-legend {display:flex;}.mega-translon-score [id$='-myPlotlyPlot'] .colorbar {display:none;}}",
    ".mega-layout-controls .shiny-text-output {font-size:13px;color:#535c65;margin-left:auto;}",
    ".mega-focus-heatmap .mega-plot-grid {grid-template-rows:0 100% 0;}",
    ".mega-focus-heatmap .mega-summary-track,.mega-focus-heatmap .mega-gene-track {display:none;}",
    ".mega-focus-heatmap [id$='-myPlotlyPlot'] {height:var(--mega-height)!important;}",
    ".mega-plot-grid {display:grid;grid-template-columns:8% 92%;grid-template-rows:15% 75% 10%;height:var(--mega-height);width:100%;gap:0;}",
    ".mega-plot-sidebar {grid-column:1;grid-row:2;overflow:visible;}",
    ".mega-plot-main {grid-column:2;grid-row:1 / span 3;min-width:0;}",
    ".mega-workspace.mega-hide-sidebar .mega-plot-grid {grid-template-columns:0 100%;}",
    ".mega-workspace.mega-hide-sidebar .mega-plot-sidebar {display:none;}",
    ".mega-workspace .selectize-input {min-height:36px;height:auto;}",
    ".mega-workspace .selectize-input .item {overflow-wrap:anywhere;white-space:normal;}",
    "@media(max-width:767px){.mega-view-controls,.mega-layout-controls {gap:12px;}.mega-view-controls > .shiny-input-container:nth-child(3),.mega-view-controls > .shiny-input-container:last-child {margin-left:0;width:100%;}.mega-height-control {width:100px!important;}.mega-layout-controls .shiny-text-output {margin-left:0;}}"
  ))), tags$script(HTML(fetchJS("megabrowser_layout.js"))))
}

#' Controls shown only while a library subset (rc_subset) is active.
#' @noRd
megabrowser_subset_controls <- function(ns) {
  conditionalPanel("output.subset_active", ns = ns, div(class = "mega-view-controls mega-subset-controls",
    textOutput(ns("subset_label"), inline = TRUE),
    selectInput(ns("subset_order"), "Order within group", c("Metadata order" = "metadata", "CDS share" = "cds_share")),
    selectInput(ns("reference_group"), "Reference group", choices = NULL),
    checkboxInput(ns("relative_reference"), "Colour relative to reference (log2)", FALSE),
    actionButton(ns("paper_preset"), "Paper preset (Fig. 2D)", icon = icon("book"),
                 title = paste("12-nt bins, leader + CDS region, libraries with >= 100 P-sites in it,",
                               "share of region, colour relative to the reference group (cap: 98th percentile of |log2|)"))))
}

#' Tooltip of the Fig. 6C preset: it applies to the current selection (QA7-F6-B)
#' @noRd
megabrowser_fig6c_tooltip <- function() {
  paste("Apply the Fig. 6C settings to the current selection: ATF4 footprints ranked by ISR score, stretched",
        "percentile axis (50, 90), fold change against the leader anchor and the bottom-50% libraries, sidebar on",
        "the right (ISR score, known stress, uORF2 / CDS). The selection is kept; the paper figure ranks every",
        "human library (selection: all libraries).")
}
