# App v2 phase 3: the context bar (row 2 under the navbar, every tab except Home).
#
#   [species]  :  [group · n] [group · n] ... [Edit] [Report]        [gene: ATF4]  [search box]
#
# It shows the one active selection that all levels read (v2$collection + v2$subset, rc_subset.R)
# and the current gene (v2$gene), and holds the app search box (gene / translon / study / Run),
# which is the app's gene box: a gene opens the single-locus page. Layout contract for page
# bodies: phase3/COORD.md (Lead A).

#' Gene inputs of the pages, by tab value: the bar shows the gene last chosen on any of them
#' @noRd
rc_context_gene_inputs <- function() {
  c(browser = "browser-gene", MegaBrowser = "browser_allsamp-gene", ortholog = "ortholog-gene")
}

#' Tabs whose page shows one gene (the bar shows the gene chip there). The gene card is one of them but is
#' not in rc_context_gene_inputs(): its box holds a bare gene id, so the page writes `v2$gene` itself
#' (symbol label) and follows it (gene_card_server(gene = v2$gene)).
#' @noRd
rc_context_gene_tabs <- function() c(names(rc_context_gene_inputs()), "gene_card")

#' Label of a gene input value ("ATF4-ENSG00000128272" -> "ATF4")
#' @noRd
rc_context_gene_label <- function(x) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) return(NULL)
  sub("-(ENS[A-Z]*G|FBgn|WBGene|Y[A-P][LR])[0-9A-Za-z.]*$", "", x)
}

#' Shared gene value of a gene box value
#'
#' Gene boxes hold "SYMBOL-geneid" (browser, megabrowser) or a bare gene id (Ortholog): the bare id
#' is looked up in the app gene list, so the bar shows the symbol.
#' @param x character(1) input value
#' @param gene_index data.table(value, label = "SYMBOL-geneid") or NULL
#' @return list(id, label) or NULL
#' @noRd
rc_context_gene_value <- function(x, gene_index = NULL) {
  label <- rc_context_gene_label(x)
  if (is.null(label) || tolower(label) %in% c("all", "none")) return(NULL)  # "all" = no single gene (Motif metaplot)
  if (identical(label, x) && !is.null(gene_index) && length(gene_index$label)) {
    labels <- unique(as.character(gene_index$label))
    hit <- labels[endsWith(labels, paste0("-", x))]
    if (length(hit)) return(list(id = hit[1], label = rc_context_gene_label(hit[1])))
  }
  list(id = x, label = label)
}

#' Source of a subset in words
#' @noRd
rc_subset_source_label <- function(source) {
  labels <- c(metadata = "Metadata filter", umap = "UMAP selection", cluster = "Clusters", saved = "Saved subset",
              upload = "Uploaded list", manual = "Manual selection", all = "All libraries", pathway = "Pathway rule")
  if (is.null(source) || !source %in% names(labels)) "Selection" else unname(labels[[source]])
}

#' One-line description of how a subset was made (bar tooltip)
#' @param x rc_subset
#' @return character(1)
#' @noRd
rc_subset_describe <- function(x) {
  r <- x$recipe
  parts <- character()
  if (length(r$filters)) {
    f <- r$filters[lengths(r$filters) > 0L]
    if (length(f)) parts <- c(parts, paste(vapply(names(f), function(n) {
      v <- as.character(unlist(f[[n]]))
      paste0(n, " = ", paste(utils::head(v, 3L), collapse = ", "), if (length(v) > 3L) paste0(" +", length(v) - 3L))
    }, character(1)), collapse = "; "))
  }
  if (is.character(r$split) && length(r$split) == 1L && nzchar(r$split)) parts <- c(parts, paste("split by", r$split))
  if (is.character(r$level) && length(r$level) == 1L) parts <- c(parts, paste("lasso on", r$level))
  if (is.character(r$rule) && length(r$rule) == 1L && nzchar(r$rule)) parts <- c(parts, r$rule)  # Pathways > Select by pathway
  if (is.numeric(r$n_input)) parts <- c(parts, paste(r$n_input, "lines uploaded"))
  paste0(rc_subset_source_label(x$source), if (length(parts)) paste0(": ", paste(parts, collapse = "; ")) else "")
}

#' Display model of the bar (pure; tested)
#' @param collection ORFik experiment or NULL
#' @param subset rc_subset or NULL
#' @param max_groups groups shown as chips; the rest are summarised as "+k more"
#' @return list(species, collection, total, groups = data.frame(name, n, description), more, description)
#' @noRd
rc_context_model <- function(collection, subset, max_groups = 4L, shown = NULL) {
  species <- if (is.null(collection)) NA_character_ else
    tryCatch(as.character(BiocGenerics::organism(collection)), error = function(e) NA_character_)
  total <- if (is.null(collection)) NA_integer_ else tryCatch(nrow(collection), error = function(e) NA_integer_)
  if (is.null(subset)) {
    groups <- data.frame(name = "All libraries", n = total, stringsAsFactors = FALSE)
    description <- "No selection yet: every library of the collection. Make one in Select."
  } else {
    g <- rc_subset_group_names(subset)
    groups <- data.frame(name = g, n = lengths(subset$groups[g]), stringsAsFactors = FALSE)
    description <- rc_subset_describe(subset)
    # selection groups of the Select page carry one short description each (R/selection_groups.R)
    own <- subset$recipe$group_descriptions
    groups$description <- vapply(g, function(x) if (is.list(own) && is.character(own[[x]]) && nzchar(own[[x]])) own[[x]] else description, character(1))
    groups$colour <- unname(rc_subset_group_colours(subset)[g])  # the Select page's group colours
  }
  more <- max(0L, nrow(groups) - max_groups)
  local <- rc_context_local_scope(shown, subset, species)
  if (!is.null(local)) description <- paste0(local$text, " Selection: ", description)
  list(species = species, collection = if (is.null(collection)) NA_character_ else ORFik::name(collection),
       total = total, groups = utils::head(groups, max_groups), more = more, description = description,
       label = if (is.null(subset)) "All" else subset$label, local = local)
}

#' Plot-local scope of the page shown (QA-05/06/07)
#'
#' Single locus > Tracks can draw a one-off subset (a shared link's subset, a run opened from QC or Samples,
#' possibly of another species) that is not the active selection. The header then says what the plot shows
#' next to the selection instead of only the selection.
#' @param shown rc_subset the page draws, or NULL
#' @param subset active rc_subset or NULL
#' @param species character(1), species of the header (NA when none)
#' @return NULL (the plot shows the selection) or list(label, n, organism, text)
#' @noRd
rc_context_local_scope <- function(shown, subset, species = NA_character_) {
  if (!is_rc_subset(shown)) return(NULL)
  if (is_rc_subset(subset) && identical(shown$hash, subset$hash)) return(NULL)
  n <- length(unique(unlist(shown$groups, use.names = FALSE)))
  other <- is.character(shown$organism) && length(shown$organism) == 1L && !is.na(shown$organism) &&
    is.character(species) && length(species) == 1L && !is.na(species) && !identical(shown$organism, species)
  label <- shown$label %||% "subset"
  list(label = label, n = n, organism = if (other) shown$organism,
       text = sprintf("Plot shows '%s' (%s %s%s), not the selection.", label, format(n, big.mark = ","),
                      if (n == 1L) "library" else "libraries", if (other) paste0(", ", shown$organism) else ""))
}

#' Bar HTML from the model
#' @noRd
rc_context_bar_content <- function(m) {
  chip <- function(name, n, title, cls = "", colour = NULL) tags$span(class = paste("rc-ctx-chip", cls), title = title,
    if (!is.null(colour) && !is.na(colour)) tags$span(class = "rc-ctx-chip-dot", `aria-hidden` = "true",
      style = sprintf("display:inline-block;flex:none;width:8px;height:8px;border-radius:50%%;background:%s;", colour)),
    tags$span(class = "rc-ctx-chip-name", name), if (!is.na(n)) tags$span(class = "rc-ctx-chip-n", format(n, big.mark = ",")))
  species <- if (is.na(m$species)) tags$span(class = "rc-ctx-species rc-ctx-empty", "No species selected") else
    tags$span(class = "rc-ctx-species", title = paste("Collection:", m$collection), tags$em(m$species))
  tagList(
    species,
    tags$span(class = "rc-ctx-sep", ":"),
    tags$span(class = "rc-ctx-groups", `aria-label` = "Active selection",
      lapply(seq_len(nrow(m$groups)), function(i) chip(m$groups$name[i], m$groups$n[i], m$groups$description[i] %||% m$description,
                                                       colour = if (nrow(m$groups) > 1L) m$groups$colour[i])),
      if (m$more > 0L) tags$span(class = "rc-ctx-chip rc-ctx-more", title = m$description, paste0("+", m$more, " more"))),
    # QA-05/06/07: the plot shows a one-off subset, not the selection
    if (!is.null(m$local)) tags$span(class = "rc-ctx-local", role = "status",
      chip(paste0("Plot: ", m$local$label, if (!is.null(m$local$organism)) paste0(" (", m$local$organism, ")")),
           m$local$n, m$local$text, cls = "rc-ctx-chip-local")),
    tags$span(class = "rc-ctx-desc", m$description))
}

#' Context bar UI (navbarPage(header = ...)); `search` is the app search box, `report` the selection
#' report link (rc_subset_report_button_ui(link = TRUE)) shown after "Edit"
#' @noRd
rc_context_bar_ui <- function(search = NULL, report = NULL) {
  tags$div(id = "rc-context-bar", class = "rc-context-bar", role = "region", `aria-label` = "Active selection",
    tags$div(class = "rc-ctx-left", shiny::uiOutput("rc_ctx_selection", inline = TRUE),
      shiny::actionLink("rc_ctx_edit", tagList(shiny::icon("sliders"), "Edit"), class = "rc-ctx-edit",
                        title = "Change the species or selection (Select)"),
      report),
    tags$div(class = "rc-ctx-right",
      shiny::uiOutput("rc_ctx_gene", inline = TRUE),
      search),
    tags$script(HTML(rc_context_bar_js())))
}

#' Client: tag <body> with the active tab (CSS hides the bar on Home, the gene chip on gene-free tabs)
#' @noRd
rc_context_bar_js <- function() {
  sprintf("(function(){
  var geneTabs = %s;
  function mark(v){ if(!v) return; document.body.setAttribute('data-rc-tab', v);
    document.body.classList.toggle('rc-tab-gene', geneTabs.indexOf(v) >= 0); }
  // the active tab, never a menu toggle: Bootstrap also marks the toggle of the open item's menu ('Single locus') active
  function current(){ var a = document.querySelector('#navbarID .dropdown-item.active[data-value], #navbarID .nav-link.active[data-value]:not(.dropdown-toggle)');
    return a ? a.getAttribute('data-value') : null; }
  document.addEventListener('shown.bs.tab', function(e){ var v = e.target && e.target.getAttribute('data-value');
    if (v && e.target.closest('#navbarID') && !e.target.classList.contains('dropdown-toggle')) mark(v); });
  document.addEventListener('DOMContentLoaded', function(){ mark(current()); });
  $(document).on('shiny:inputchanged', function(e){ if (e.name === 'navbarID') mark(e.value); });
  // A tab shown from the server or the URL (?level=, #tab) leaves its navbar menu open (Bootstrap's Tab adds 'show'
  // to the menu of a dropdown item): close every menu whose toggle was not opened by the user.
  function closeMenus(){ document.querySelectorAll('#navbarID .dropdown-menu.show').forEach(function(m){
    var t = m.parentElement && m.parentElement.querySelector('.dropdown-toggle');
    if (!t || !t.classList.contains('show')) { m.classList.remove('show'); if (m.parentElement) m.parentElement.setAttribute('aria-expanded', 'false'); } }); }
  document.addEventListener('shown.bs.tab', function(e){ if (e.target && e.target.closest('#navbarID')) setTimeout(closeMenus, 0); });
  document.addEventListener('DOMContentLoaded', function(){ setTimeout(closeMenus, 0); });
  // narrow screens: the folded navbar menu closes after a tab was chosen (by touch or from the server)
  document.addEventListener('shown.bs.tab', function(e){ if (!(e.target && e.target.closest('#navbarID'))) return;
    var c = document.querySelector('.navbar .navbar-collapse.show');
    if (c && window.bootstrap && bootstrap.Collapse) bootstrap.Collapse.getOrCreateInstance(c, {toggle: false}).hide(); });
  // The sticky bar must not hide what is scrolled into view (focus, anchors, scrollIntoView): its height is the
  // page's scroll padding (CSS var --rc-ctx-h, rc_header_styling()), kept current while the bar wraps or hides.
  function barHeight(){ var b = document.getElementById('rc-context-bar');
    document.documentElement.style.setProperty('--rc-ctx-h', (b ? b.offsetHeight : 0) + 'px'); }
  document.addEventListener('DOMContentLoaded', function(){ barHeight(); var b = document.getElementById('rc-context-bar');
    if (b && window.ResizeObserver) new ResizeObserver(barHeight).observe(b); });
  document.addEventListener('shown.bs.tab', function(){ setTimeout(barHeight, 0); });
  // open a share link of the app (study card: Heatmap of another species)
  $(document).on('shiny:connected', function(){ Shiny.addCustomMessageHandler('rc-navigate', function(url){
    if (typeof url === 'string' && /^[?#]/.test(url)) window.location.assign(window.location.pathname + url); }); });
})();", jsonlite::toJSON(rc_context_gene_tabs()))
}

#' Context bar server
#' @param input,output,session root session
#' @param v2 rc_app_v2_state() (collection, subset, gene)
#' @param gene_index reactive app gene list (value, label) or NULL: symbols for gene boxes that hold bare gene ids
#' @noRd
rc_context_bar_server <- function(input, output, session, v2, gene_index = NULL) {
  selection_sent <- rc_output_memory()
  output$rc_ctx_selection <- shiny::renderUI({
    rc_output_begin(selection_sent)
    # QA-05/06/07: on Tracks, the subset it draws (when it is not the selection)
    shown <- if (identical(input$navbarID, "browser") && shiny::is.reactive(v2$tracks_subset)) v2$tracks_subset()
    rc_output_changed(selection_sent, rc_context_bar_content(rc_context_model(v2$collection(), v2$subset(), shown = shown)))
  })
  # The gene of the gene page the user is on: its gene box when it changes, and again when the tab is shown.
  # Gene boxes of pages that are not shown are not read: they get their default gene while the app starts, which
  # would replace the gene of a link (#gene_card?gene=ALB) or of the page the user is on.
  inputs <- rc_context_gene_inputs()
  take <- function(id) {
    index <- if (shiny::is.reactive(gene_index)) tryCatch(shiny::isolate(gene_index()), error = function(e) NULL) else NULL
    g <- rc_context_gene_value(input[[id]], index)
    if (!is.null(g) && !identical(shiny::isolate(v2$gene())$id, g$id)) v2$gene(list(id = g$id, label = g$label, input = id))
  }
  shown_input <- function() {
    tab <- input$navbarID
    if (is.character(tab) && length(tab) == 1L && tab %in% names(inputs)) inputs[[tab]] else NULL
  }
  for (inp in inputs) local({
    id <- inp
    shiny::observeEvent(input[[id]], if (is.null(input$navbarID) || identical(shown_input(), id)) take(id), ignoreInit = TRUE)
  })
  shiny::observeEvent(input$navbarID, if (!is.null(shown_input())) take(shown_input()))
  gene_sent <- rc_output_memory()
  output$rc_ctx_gene <- shiny::renderUI({
    rc_output_begin(gene_sent)
    g <- v2$gene()
    rc_output_changed(gene_sent, if (is.null(g)) NULL else
      tags$span(class = "rc-ctx-gene", title = paste("Current gene:", g$id), shiny::icon("dna"), tags$strong(g$label)))
  })
  shiny::observeEvent(input$rc_ctx_edit, rc_switch_tab(session, "Observatory"))
  invisible(NULL)
}

#' Page settings drawer (contract item 4): a gear button that opens a panel with page options.
#' @param id namespaced id of the drawer
#' @param ... controls
#' @param title drawer title
#' @noRd
rc_page_settings <- function(id, ..., title = "Settings") {
  tags$details(class = "rc-page-settings", id = id,
    tags$summary(class = "rc-page-settings-toggle", title = title, shiny::icon("gear"), tags$span(title)),
    tags$div(class = "rc-page-settings-body", ...))
}
