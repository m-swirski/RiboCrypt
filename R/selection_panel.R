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

# ---- Simple default view (Select simplification, 2026-12-08, design: SELECT_DESIGN.md) ----------------------------
# The default Select page is one card: status line, "Compare" (one field, Group A, optional Group B), the primary
# "Open in Single locus" button and one template. Everything else (rc_selection_panel_ui()) sits in "Advanced".

#' Fields of the Compare row: label -> first existing metadata column (Tissue, Cell line, Inhibitor)
#' @param columns character, column names of the collection's library table
#' @return named character (label -> column); empty when the collection has none of them
#' @keywords internal
rc_simple_fields <- function(columns) {
  labels <- c(tissue = "Tissue", cell_line = "Cell line", inhibitor = "Inhibitor")
  quick <- rc_selection_quick_columns()
  hit <- lapply(quick, function(candidates) intersect(candidates, columns)[1])
  keep <- !vapply(hit, is.na, logical(1))
  stats::setNames(as.character(unlist(hit[keep], use.names = FALSE)), unname(labels[names(quick)[keep]]))
}

#' Values of one field, most libraries first, labelled "kidney (1,129)"
#' @param metadata data.frame of the collection's libraries
#' @param column column name
#' @return named character (label -> value); empty for an unknown column or one without annotation
#' @keywords internal
rc_simple_values <- function(metadata, column) {
  column <- as.character(column %||% "")[1]
  if (is.na(column) || !nzchar(column) || !column %in% names(metadata)) return(stats::setNames(character(), character()))
  v <- as.character(metadata[[column]])
  v <- v[!is.na(v) & nzchar(trimws(v))]
  if (!length(v)) return(stats::setNames(character(), character()))
  n <- table(v)
  n <- n[order(-as.integer(n), names(n))]
  stats::setNames(names(n), sprintf("%s (%s)", names(n), format(as.integer(n), big.mark = ",", trim = TRUE)))
}

#' Selection of the Compare row: Group A, or Group A and Group B, of one field (at most 2 groups, A first)
#' @param metadata data.frame of the collection's libraries (Run + `column`)
#' @param organism scientific name
#' @param column metadata column
#' @param a,b values ("" / NULL = not set; only `b` set = one group)
#' @return rc_subset, or NULL when no value is set or no library matches
#' @keywords internal
rc_simple_subset <- function(metadata, organism, column, a = NULL, b = NULL) {
  clean <- function(x) { x <- as.character(x %||% "")[1]; if (is.na(x)) "" else x }
  column <- clean(column)
  values <- unique(c(clean(a), clean(b)))
  values <- values[nzchar(values)]
  if (!length(values) || !nzchar(column) || !column %in% names(metadata)) return(NULL)
  field <- as.character(metadata[[column]])
  groups <- lapply(values, function(v) as.character(metadata$Run)[!is.na(field) & field == v])
  names(groups) <- values
  groups <- groups[lengths(groups) > 0L]
  if (!length(groups)) return(NULL)
  rc_subset(groups, organism, source = "metadata", label = paste(names(groups), collapse = " vs "),
            recipe = list(filters = stats::setNames(list(names(groups)), column),
                          split = if (length(groups) > 1L) column, min_libs = 1L, classes = "raw"))
}

#' Status line of the simple view: what every page will use
#' @param groups data.frame(name, colour, libraries) of the selection groups (rc_selgroups_table())
#' @param n_all libraries of the collection
#' @param n_highlight highlighted libraries that are not a group yet
#' @param n_union distinct libraries of all groups
#' @param max_listed groups listed by name (more: a count)
#' @return list(kind = "all" | "highlight" | "groups", text, groups (listed rows or NULL))
#' @keywords internal
rc_simple_status <- function(groups = NULL, n_all = 0L, n_highlight = 0L, n_union = NULL, max_listed = 4L) {
  num <- function(x) format(x, big.mark = ",", trim = TRUE)
  k <- if (is.null(groups)) 0L else nrow(groups)
  if (k == 0L && n_highlight > 0L) return(list(kind = "highlight", groups = NULL,
    text = sprintf("%s %s highlighted on the map", num(n_highlight), if (n_highlight == 1L) "library" else "libraries")))
  if (k == 0L) return(list(kind = "all", text = sprintf("All %s libraries", num(n_all)), groups = NULL))
  if (k > max_listed) return(list(kind = "groups", groups = NULL,
    text = sprintf("%d groups, %s libraries (edit in Advanced)", k, num(n_union %||% sum(groups$libraries)))))
  list(kind = "groups", text = if (k == 1L) "1 group:" else sprintf("%d groups:", k), groups = groups)
}

#' The simple card of the Select page
#' @param id module id of rc_subset_builder_server()
#' @param top,bottom UI above the status line (restore notice) and below the level buttons (the one template)
#' @keywords internal
rc_selection_simple_ui <- function(id, top = NULL, bottom = NULL) {
  ns <- shiny::NS(id)
  # the empty value is the placeholder ("all libraries" / "none"): choosing it again removes that group
  pick <- function(input_id, label, placeholder) shiny::selectizeInput(ns(input_id), label, width = "100%",
    choices = stats::setNames("", placeholder), options = list(placeholder = placeholder))
  shiny::div(class = "rc-simple rc-card",
    top,
    shiny::uiOutput(ns("simple_status"), class = "rc-simple-status rc-select-basic-only"),
    shiny::div(class = "rc-simple-compare rc-select-basic-only",
      shiny::div(class = "rc-simple-title",
        title = "Pick one value to look at only those libraries, or two values to compare them. More than 2 groups, other fields and Run lists: Advanced.",
        shiny::tags$b("Compare"), shiny::tags$small(class = "text-muted", " optional"),
        shiny::tags$span(class = "rc-simple-help", `aria-hidden` = "true", "?")),
      shiny::div(class = "rc-simple-row",
        shiny::div(class = "rc-simple-field", shiny::selectInput(ns("simple_field"), "By", choices = c("Tissue" = "TISSUE"), width = "100%", selectize = FALSE)),
        shiny::div(class = "rc-simple-value", pick("simple_a", "Group A", "all libraries")),
        shiny::div(class = "rc-simple-vs", "vs"),
        shiny::div(class = "rc-simple-value", pick("simple_b", "Group B", "none")))),
    shiny::uiOutput(ns("levels")),
    if (!is.null(bottom)) shiny::div(class = "rc-select-basic-only", bottom))
}

#' Selection panel UI ("Advanced" of the Select page): the sources that make groups, as tabs
#' @param id module id of rc_subset_builder_server()
#' @param groups_ui UI of the selection groups (rc_selgroups_ui()); NULL when rc_selection_groups_card() is placed
#' elsewhere on the page (Select: next to the map)
#' @param templates,map UI of the "Templates" and "Map" tabs (NULL = no such tab)
#' @keywords internal
rc_selection_panel_ui <- function(id, groups_ui, templates = NULL, map = NULL) {
  ns <- shiny::NS(id)
  tab <- function(title, ..., value = title, icon = NULL) shiny::tabPanel(title, value = value, icon = if (!is.null(icon)) shiny::icon(icon), shiny::div(class = "rc-selection-tab", ...))
  quick <- function(key, label) shiny::actionButton(ns(paste0("quick_", key)), label, class = "btn-outline-secondary btn-sm")
  tabs <- list(
      if (!is.null(templates)) tab("Templates", templates, icon = "wand-magic-sparkles"),
      tab("Filter", value = "Metadata", icon = "filter",
          shiny::div(class = "rc-selection-quick", shiny::tags$small("Filter by"),
            quick("tissue", "Tissue"), quick("cell_line", "Cell line"), quick("inhibitor", "Inhibitor")),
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
      tab("Run list", value = "Paste / upload", icon = "paste",
          shiny::textAreaInput(ns("paste"), "Run ids, one per line; optional second column = group",
                               placeholder = "SRR1234567,control\nSRR1234568,stress", rows = 4, width = "100%"),
          shiny::actionButton(ns("use_paste"), "Use as selection", class = "btn-primary btn-sm"),
          shiny::uiOutput(ns("import_report")),
          shiny::fileInput(ns("upload"), "or upload a .csv / .tsv / .txt list or a saved .json selection",
                           accept = c(".csv", ".tsv", ".txt", ".json"))),
      tab("Clusters", value = "Clusters", icon = "circle-nodes",
          shiny::textOutput(ns("cluster_status")),
          shiny::actionButton(ns("use_clusters"), "Use as selection", class = "btn-primary btn-sm")),
      tab("Save", icon = "floppy-disk",
          shiny::tags$p("Download the selection and upload it later (Run list)."),
          shiny::downloadButton(ns("download_json"), "Selection (JSON)", class = "btn-outline-secondary btn-sm"),
          shiny::downloadButton(ns("download_csv"), "Run / group table (CSV)", class = "btn-outline-secondary btn-sm")),
      if (!is.null(map)) tab("Map", map, icon = "map"))
  tabs <- tabs[!vapply(tabs, is.null, logical(1))]
  shiny::div(class = "rc-selection-panel",
    shiny::tags$script(shiny::HTML("if (window.Shiny && !window.rcSelectionFocus) { window.rcSelectionFocus = true;
      Shiny.addCustomMessageHandler('rcSelectionFocus', function(m) { setTimeout(function() {
        var e = document.getElementById(m.id); if (e && e.selectize) e.selectize.focus(); }, 150); }); }")),
    shiny::div(class = "rc-selection-sources rc-card",
      shiny::div(class = "rc-selection-head", shiny::tags$b("Make groups from"),
        shiny::tags$small(class = "text-muted", " a template, a metadata filter, a Run list or heatmap clusters; or highlight libraries on the map / in the table and press \"New group\".")),
      do.call(shiny::tabsetPanel, c(list(id = ns("source"), selected = "Metadata"), tabs))),
    if (!is.null(groups_ui)) rc_selection_groups_card(id, groups_ui))
}

#' "Groups" card of the Select page: new group from the highlight, the group list, set operations
#' @param id module id of rc_subset_builder_server()
#' @param groups_ui UI of the selection groups (rc_selgroups_ui())
#' @param tools UI at the right of the card title (Select, Advanced: the "Make groups" dropdown,
#' rc_selection_builder_dropdown())
#' @keywords internal
rc_selection_groups_card <- function(id, groups_ui, tools = NULL, open_slot = FALSE) {
  ns <- shiny::NS(id)
  shiny::div(class = "rc-selection-groups rc-card",
    shiny::div(class = "rc-selection-head rc-select-adv-head",
      shiny::div(class = "rc-select-adv-title", shiny::tags$b("Groups"),
        shiny::tags$small(class = "text-muted", " the libraries every analysis page uses.")),
      tools),
    groups_ui,
    shiny::tags$small(class = "text-muted rc-level-coverage", shiny::textOutput(ns("level_coverage"), inline = TRUE)),
    # Select page, Advanced (Håkon 2026-12-11): the simple card (restore notice, "Open in Single locus", "Other views")
    # moves in here (inst/js/rc_select_simple.js), so Advanced shows one card instead of two
    if (isTRUE(open_slot)) shiny::div(class = "rc-select-adv-open-slot"))
}

#' "Make groups" dropdown of the Select page (Advanced, 2026-12-10): the group sources of rc_selection_panel_ui()
#' (templates, metadata filter, Run list, clusters, save, map options) in a panel that opens over the page
#'
#' A <details> element: the inputs stay in the page (bound, readable by the server, URL settings and share links)
#' while the panel is closed. inst/js/rc_select_simple.js closes it on Escape / a click outside and tells Shiny
#' that the outputs inside became visible.
#' @param id module id of rc_subset_builder_server()
#' @param templates,map UI of the "Templates" and "Map" tabs (NULL = no such tab)
#' @param builder_id id of the <details> element
#' @keywords internal
rc_selection_builder_dropdown <- function(id, templates = NULL, map = NULL, builder_id = NULL) {
  shiny::tags$details(class = "rc-select-adv-builder", id = builder_id,
    shiny::tags$summary(class = "btn btn-outline-primary btn-sm rc-select-adv-builder-toggle",
      title = "Make groups from a template, a metadata filter, a Run list or heatmap clusters",
      shiny::icon("wand-magic-sparkles"), shiny::tags$span("Make groups"),
      shiny::tags$span(class = "rc-select-adv-caret", `aria-hidden` = "true")),
    shiny::div(class = "rc-select-adv-builder-menu", role = "group", `aria-label` = "Make groups",
      shiny::tags$button(type = "button", class = "btn-close rc-select-adv-builder-close", `aria-label` = "Close"),
      rc_selection_panel_ui(id, groups_ui = NULL, templates = templates, map = map)))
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
