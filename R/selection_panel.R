# "Selection" panel of the Select page (app v2 phase 3, workflow spec T12): the sources that make groups
# (metadata, megabrowser clusters, pasted / uploaded Runs, saved files), the groups themselves and the
# "Open in" buttons. It is the UI of rc_subset_builder_server(groups = <rc_selgroups_server()>): same input
# ids as rc_subset_builder_ui(), which stays for callers without selection groups.

#' Columns behind the quick filter buttons (first existing column is used)
#' @keywords internal
rc_selection_quick_columns <- function() {
  list(tissue = c("TISSUE", "tissue"), cell_line = c("CELL_LINE", "cell_line"), inhibitor = c("INHIBITOR", "inhibitors"))
}

#' Name of a metadata recipe: "liver", "TISSUE: liver, kidney", "TISSUE: liver by INHIBITOR", "By INHIBITOR"
#' @param recipe list(filters, split, ...) from rc_subset_metadata_recipe()
#' @keywords internal
rc_selection_recipe_name <- function(recipe) {
  f <- recipe$filters[lengths(recipe$filters) > 0L]
  parts <- vapply(names(f), function(column) {
    v <- as.character(unlist(f[[column]]))
    if (length(f) == 1L && length(v) == 1L) return(v)
    paste0(column, ": ", paste(utils::head(v, 3L), collapse = ", "), if (length(v) > 3L) sprintf(" +%d", length(v) - 3L) else "")
  }, character(1))
  name <- paste(parts, collapse = "; ")
  split <- recipe$split
  if (is.character(split) && length(split) == 1L && nzchar(split))
    name <- if (nzchar(name)) paste(name, "by", split) else paste("By", split)
  if (nzchar(name)) substr(name, 1L, 60L) else "All libraries"
}

#' Selection panel UI
#' @param id module id of rc_subset_builder_server()
#' @param groups_ui UI of the selection groups (rc_selgroups_ui())
#' @keywords internal
rc_selection_panel_ui <- function(id, groups_ui) {
  ns <- shiny::NS(id)
  tab <- function(title, ...) shiny::tabPanel(title, shiny::div(class = "rc-selection-tab", ...))
  quick <- function(key, label) shiny::actionButton(ns(paste0("quick_", key)), label, class = "btn-outline-secondary btn-sm")
  shiny::div(class = "rc-selection-panel rc-card",
    shiny::tags$script(shiny::HTML("if (window.Shiny && !window.rcSelectionFocus) { window.rcSelectionFocus = true;
      Shiny.addCustomMessageHandler('rcSelectionFocus', function(m) { setTimeout(function() {
        var e = document.getElementById(m.id); if (e && e.selectize) e.selectize.focus(); }, 150); }); }")),
    shiny::div(class = "rc-selection-head",
      shiny::tags$b("Selection"),
      shiny::tags$small(class = "text-muted", " the libraries every analysis page uses, as one or more groups.")),
    shiny::div(class = "rc-selection-quick", shiny::tags$small("Filter by"),
      quick("tissue", "Tissue"), quick("cell_line", "Cell line"), quick("inhibitor", "Inhibitor")),
    shiny::tabsetPanel(
      id = ns("source"),
      tab("Metadata",
          shiny::fluidRow(
            shiny::column(4, shiny::selectInput(ns("filter_column"), "Filter column", choices = c("None" = ""))),
            shiny::column(8, shiny::selectizeInput(ns("filter_values"), "Keep values", choices = NULL, multiple = TRUE, width = "100%"))),
          shiny::fluidRow(
            shiny::column(4, shiny::selectInput(ns("split"), "Split into groups by", choices = c("No split" = "none"))),
            # class recoding and the group size floor are power-user options (design 2026-12-04): same inputs and
            # defaults; the drawer opens by itself when a recipe link sets other values
            shiny::column(8, rc_advanced_drawer(class = "rc-selection-advanced", label = "Advanced grouping",
              defaults = stats::setNames(list(rc_subset_class_choices()[[1]], 5), ns(c("classes", "min_libs"))),
              shiny::selectInput(ns("classes"), "Group classes", rc_subset_class_choices(), width = "260px"),
              shiny::numericInput(ns("min_libs"), "Min. libraries", 5, min = 1, step = 1, width = "120px")))),
          shiny::div(class = "rc-selection-actions",
            shiny::actionButton(ns("use_metadata"), "Use as selection", class = "btn-primary btn-sm",
                                title = "Replace the groups with the result of this filter / split"),
            shiny::actionButton(ns("add_metadata"), "Add as groups", class = "btn-outline-secondary btn-sm",
                                title = "Keep the existing groups and add these")),
          rc_scroll_x(shiny::tableOutput(ns("metadata_preview"))),
          rc_selection_copy_link(ns("recipe_link"))),
      tab("Clusters",
          shiny::textOutput(ns("cluster_status")),
          shiny::actionButton(ns("use_clusters"), "Use as selection", class = "btn-primary btn-sm")),
      tab("Paste / upload",
          shiny::textAreaInput(ns("paste"), "Run ids, one per line; optional second column = group",
                               placeholder = "SRR1234567,control\nSRR1234568,stress", rows = 4, width = "100%"),
          shiny::actionButton(ns("use_paste"), "Use as selection", class = "btn-primary btn-sm"),
          shiny::fileInput(ns("upload"), "or upload a .csv / .tsv / .txt list or a saved .json selection",
                           accept = c(".csv", ".tsv", ".txt", ".json"))),
      tab("Save",
          shiny::tags$p("Download the selection and upload it later (Paste / upload)."),
          shiny::downloadButton(ns("download_json"), "Selection (JSON)", class = "btn-outline-secondary btn-sm"),
          shiny::downloadButton(ns("download_csv"), "Run / group table (CSV)", class = "btn-outline-secondary btn-sm"))),
    groups_ui,
    shiny::uiOutput(ns("levels")))
}

#' Compact "Copy link" button of the metadata filter (the link text is kept in a visually hidden
#' text output, so it stays computed; app_share_link_ui() can replace this)
#' @param output_id namespaced id of the text output that holds the link
#' @keywords internal
rc_selection_copy_link <- function(output_id) {
  js <- paste0(
    "var b=this,o=document.getElementById('", output_id, "'),t=o?o.textContent.trim():'';",
    "var done=function(ok){var s=b.querySelector('span');var old=s.textContent;s.textContent=ok?'Link copied':'Copy blocked: '+t;",
    "setTimeout(function(){s.textContent=old;},ok?1500:8000);};if(!t){done(false);return;}",
    "if(navigator.clipboard&&window.isSecureContext){navigator.clipboard.writeText(t).then(function(){done(true);},function(){done(false);});}",
    "else{var a=document.createElement('textarea');a.value=t;a.style.position='fixed';a.style.opacity='0';document.body.appendChild(a);a.select();",
    "var ok=false;try{ok=document.execCommand('copy');}catch(e){}document.body.removeChild(a);done(ok);}")
  shiny::div(class = "rc-selection-link",
    shiny::tags$button(type = "button", class = "btn btn-outline-primary btn-sm rc-copy-recipe", onclick = js,
                       title = "Copy a link that reopens Select with this filter and split", shiny::icon("link"), shiny::tags$span("Copy link")),
    shiny::tags$span(class = "visually-hidden", `aria-hidden` = "true", shiny::textOutput(output_id, inline = TRUE)))
}
