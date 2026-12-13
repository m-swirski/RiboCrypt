# App v2 phase 4 (Håkon 2026-12-02): pages that are views of ONE page.
#
#   Single locus = Tracks (track browser, tab "browser") | Heatmap (MegaBrowser, tab "MegaBrowser")
#   Meta-loci    = Coverage meta-loci ("metalocus") | Stop codons ("stop_atlas") | Start codons ("tis_atlas")
#
# Each view keeps its own tab value, module, inputs and cache keys (old links, view requests, tests and
# on_first_tab() are unchanged). What changes for the user: the navbar has ONE entry per group (its
# other views are hidden there), and every view starts with the same segmented switch "Plot mode" /
# "View", so the views read as modes of one page. The entry opens the view used last (per browser tab).
# Single locus keeps one locus across its modes: switching mode shows the same gene and isoform
# (rc_locus_mode_sync_server()). Design: phase3/A_shell/SINGLE_LOCUS_DESIGN.md (steps 1-2 and the shell of 4).
# Off switch: options(RiboCrypt.page_groups = FALSE) restores the separate navbar entries.

#' Are page groups on (`options(RiboCrypt.page_groups = FALSE)` restores the separate navbar entries)
#' @keywords internal
rc_page_groups_enabled <- function() isTRUE(getOption("RiboCrypt.page_groups", TRUE))

#' Pages shown as views of one page
#'
#' @return named list (group id) of list(label, entry (label of the navbar entry when it differs from the page
#'  label), switch_label, views = named character (view label -> tab value; the first is the navbar entry),
#'  help = named character (tab value -> one line))
#' @keywords internal
rc_page_groups <- function() {
  list(
    # entry: the item inside the "Single locus" menu is named after its two plot modes (Håkon 2026-12-08)
    locus = list(label = "Single locus", entry = "Tracks / Heatmap", switch_label = "Plot mode",
                 views = c(Tracks = "browser", Heatmap = "MegaBrowser"),
                 icons = c("chart-line", "table-cells"),
                 help = c(browser = "One coverage track per selection group (or per library of one experiment when no selection is active), with sequence, ORFs and annotation tracks",
                          MegaBrowser = "Every library of the selection as a row (libraries x positions), mean profile per group on top")),
    metaloci = list(label = "Meta-loci", switch_label = "View",
                    views = c(`Coverage around landmarks` = "metalocus", `Stop codons and readthrough` = "stop_atlas",
                              `Start codons` = "tis_atlas"),
                    icons = c("align-center", "hand", "play"),
                    short = c("Landmarks", "Stop codons", "Start codons"),  # phone labels
                    help = c(metalocus = "Many loci aligned on one anchor (TIS, TTS, motifs, uORFs, your regions), averaged per library",
                             stop_atlas = "Stop codon x +4 context: termination, readthrough and the 3' UTR signal per library",
                             tis_atlas = "AUG and near-cognate start codons; initiation-inhibitor libraries kept apart")))
}

#' Group of a tab value
#' @param tab character(1)
#' @return group id or NULL
#' @keywords internal
rc_page_group_of <- function(tab) {
  if (!is.character(tab) || length(tab) != 1L || is.na(tab)) return(NULL)
  for (g in names(rc_page_groups())) if (tab %in% rc_page_groups()[[g]]$views) return(g)
  NULL
}

#' Segmented switch between the views of a group (links to the hidden navbar entries)
#' @param group group id
#' @param current tab value of the view this switch is placed in
#' @keywords internal
rc_page_group_switch_ui <- function(group, current) {
  g <- rc_page_groups()[[group]]
  views <- g$views
  items <- lapply(seq_along(views), function(i) {
    tab <- unname(views[i])
    active <- identical(tab, current)
    tags$a(href = "#", class = paste("rc-pg-item", if (active) "active"), role = "tab",
           `aria-selected` = if (active) "true" else "false", `data-rc-tab` = tab, title = g$help[[tab]],
           if (!is.null(g$icons)) shiny::icon(g$icons[i]),
           tags$span(class = if (!is.null(g$short)) "rc-pg-long", names(views)[i]),
           if (!is.null(g$short)) tags$span(class = "rc-pg-short", g$short[i]))
  })
  tags$div(class = "rc-pg-bar", `data-rc-group` = group,
    tags$span(class = "rc-pg-label", g$switch_label),
    tags$div(class = "rc-pg", role = "tablist", `aria-label` = paste(g$label, g$switch_label), items),
    tags$span(class = "rc-pg-help", g$help[[current]]))
}

#' Put the group switch on top of a view's tabPanel
#' @param tab tabPanel of the view
#' @param group group id
#' @param lead_title navbar title of the group's entry (first view only)
#' @return the tabPanel
#' @keywords internal
rc_page_group_member <- function(tab, group) {
  if (!rc_page_groups_enabled()) return(tab)
  value <- tab$attribs[["data-value"]]
  g <- rc_page_groups()[[group]]
  bar <- rc_page_group_switch_ui(group, value)
  # the page's "Copy link" / "?" row (rc_with_share_link()) joins the switch row, right-aligned
  first <- if (length(tab$children)) tab$children[[1]] else NULL
  if (inherits(first, "shiny.tag") && grepl("rc-share-row", first$attribs$class %||% "", fixed = TRUE)) {
    first$attribs$style <- "display:flex; align-items:center; gap:6px; margin-left:auto;"
    bar$children <- c(bar$children, list(first))
    tab$children <- tab$children[-1]
  }
  tab$children <- c(list(bar), tab$children)
  if (identical(value, unname(g$views[1]))) tab$attribs$title <- g$entry %||% g$label  # the navbar entry names the page
  tab
}

#' CSS and JS of the group switches (once per page)
#' @keywords internal
rc_page_group_assets <- function() {
  if (!rc_page_groups_enabled()) return(NULL)
  groups <- rc_page_groups()
  hidden <- unlist(lapply(groups, function(g) unname(g$views[-1])))
  lead <- unlist(unname(lapply(groups, function(g) stats::setNames(rep(unname(g$views[1]), length(g$views)), g$views))))
  css <- paste0(paste(c(sprintf('#navbarID a[data-value="%s"]', hidden), sprintf('#navbarID li:has(> a[data-value="%s"])', hidden)),
                      collapse = ", "), " { display:none !important; }
  .rc-pg-bar { display:flex; align-items:center; gap:8px 14px; flex-wrap:wrap; margin:2px 0 8px; }
  .rc-pg-label { font-size:.78rem; text-transform:uppercase; letter-spacing:.04em; color:var(--rc-muted,#5d6f75); font-weight:600; }
  .rc-pg { display:inline-flex; border:1px solid var(--rc-border,#cfdcd8); border-radius:999px; background:var(--rc-surface,#f3f7f6);
    padding:3px; gap:2px; flex-wrap:wrap; }
  .rc-pg-item { display:inline-flex; align-items:center; gap:7px; padding:6px 16px; border-radius:999px; text-decoration:none !important;
    color:var(--rc-ink,#253f47); font-weight:600; font-size:.93rem; min-height:36px; white-space:nowrap; }
  .rc-pg-item:hover { background:rgba(33,132,119,.10); color:var(--rc-ink,#253f47); }
  .rc-pg-item.active { background:var(--rc-accent,#218477); color:#fff; box-shadow:0 1px 3px rgba(0,0,0,.18); }
  .rc-pg-item:focus-visible { outline:2px solid var(--rc-accent,#218477); outline-offset:2px; }
  .rc-pg-help { color:var(--rc-muted,#5d6f75); font-size:.86rem; min-width:0; flex:1 1 260px; }
  .rc-pg-short { display:none; }
  @media (max-width: 640px) {
    .rc-pg { display:flex; width:100%; }
    .rc-pg-item { flex:1 1 0; justify-content:center; padding:8px 6px; min-height:42px; white-space:normal; text-align:center; font-size:.86rem; }
    .rc-pg-help { display:none; }
    .rc-pg-long { display:none; } .rc-pg-short { display:inline; }
    .rc-pg-bar .rc-share-row { margin-left:auto; }
  }")
  js <- sprintf("(function(){
  var lead = %s;
  function key(tab){ return 'rc-pg-last-' + lead[tab]; }
  function store(tab, value){ try { window.sessionStorage.setItem(key(tab), value); } catch (e) {} }
  function last(tab){ try { return window.sessionStorage.getItem(key(tab)); } catch (e) { return null; } }
  function link(tab){ return document.querySelector('#navbarID a[data-value=\"' + tab + '\"]'); }
  function show(tab){ var a = link(tab); if (!a) return;
    if (window.bootstrap && window.bootstrap.Tab) window.bootstrap.Tab.getOrCreateInstance(a).show();
    else if (window.jQuery && window.jQuery.fn.tab) window.jQuery(a).tab('show'); }
  window.rcPageGroupShow = show;
  // window, capture phase: Bootstrap 5 handles tab clicks with a delegated CAPTURE listener on document, which
  // would show the entry's own view before a document listener could redirect it
  window.addEventListener('click', function(e){
    var item = e.target.closest && e.target.closest('.rc-pg-item');
    if (item) { e.preventDefault(); show(item.getAttribute('data-rc-tab')); return; }
    // the navbar entry of a group opens the view used last
    var a = e.target.closest && e.target.closest('#navbarID a[data-value]');
    if (!a) return;
    var tab = a.getAttribute('data-value');
    if (!lead[tab] || lead[tab] !== tab) return;
    var to = last(tab);
    if (to && to !== tab && link(to)) { e.preventDefault(); e.stopPropagation(); show(to);
      var menu = a.closest('.dropdown-menu'); if (menu) menu.classList.remove('show'); }
  }, true);
  document.addEventListener('shown.bs.tab', function(e){
    var tab = e.target && e.target.getAttribute('data-value');
    if (!tab || !lead[tab] || !e.target.closest('#navbarID')) return;
    store(tab, tab);
    var lt = link(lead[tab]);  // the visible entry stays marked while another view of its page is shown
    document.querySelectorAll('#navbarID .rc-pg-lead-active').forEach(function(x){ x.classList.remove('rc-pg-lead-active'); });
    if (lt && lt !== e.target) lt.classList.add('rc-pg-lead-active');
  });
  document.addEventListener('shown.bs.tab', function(e){
    var tab = e.target && e.target.getAttribute('data-value');
    if (tab && e.target.closest('#navbarID') && !lead[tab])
      document.querySelectorAll('#navbarID .rc-pg-lead-active').forEach(function(x){ x.classList.remove('rc-pg-lead-active'); });
  });
}());", jsonlite::toJSON(as.list(lead), auto_unbox = TRUE))
  tagList(tags$style(HTML(paste0(css, "\n#navbarID .dropdown-item.rc-pg-lead-active { background:var(--rc-accent-soft,rgba(33,132,119,.12)); font-weight:600; }"))),
          tags$script(HTML(js)))
}

#' Locus shown by a single-locus mode (its gene and isoform inputs)
#' @param input root input
#' @param tab "browser" or "MegaBrowser"
#' @return list(gene, tx) or NULL
#' @keywords internal
rc_locus_mode_locus <- function(input, tab) {
  modules <- c(browser = "browser", MegaBrowser = "browser_allsamp")
  if (!(is.character(tab) && length(tab) == 1L && tab %in% names(modules))) return(NULL)  # other tabs show no locus
  ns <- modules[[tab]]
  gene <- input[[paste0(ns, "-gene")]]; tx <- input[[paste0(ns, "-tx")]]
  ok <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  if (!ok(gene) || !ok(tx)) return(NULL)
  list(gene = gene, tx = tx)
}

#' What a mode switch has to do to show the same locus (pure; tested)
#'
#' @param from,to tab values ("browser", "MegaBrowser")
#' @param shown locus of the mode left (list(gene, tx)) or NULL
#' @param target locus the new mode shows now, or NULL
#' @param drawn the new mode has drawn a plot already
#' @return "none" (same locus, or nothing to carry), "request" (Heatmap: a view request at the locus) or
#'  "follow" (Tracks: select the gene / isoform in the track browser and draw)
#' @keywords internal
rc_locus_mode_sync_action <- function(from, to, shown, target = NULL, drawn = FALSE) {
  modes <- unname(rc_page_groups()$locus$views)
  if (!(from %in% modes) || !(to %in% modes) || identical(from, to) || is.null(shown)) return("none")
  if (!is.null(target) && identical(target$tx, shown$tx) && identical(target$gene, shown$gene) && isTRUE(drawn)) return("none")
  if (identical(to, "MegaBrowser")) "request" else "follow"
}

#' Single locus: one locus across its plot modes
#'
#' When the user switches mode (Tracks <-> Heatmap), the new mode shows the gene and isoform of the mode
#' left. Heatmap: a select-only view request (attribute draw = FALSE: gene / isoform set, no draw until
#' Update plot).
#' Tracks: the track browser's gene / isoform selects are set (locus_follower()) and "Update plot" is
#' pressed once the isoform has settled. A gene that the open experiment of Tracks does not annotate is
#' reported, not guessed.
#' @param input,session root session
#' @param v2 rc_app_v2_state()
#' @param browser_genes reactive gene list of the track browser's experiment (value = tx, label = gene)
#' @keywords internal
rc_locus_mode_sync_server <- function(input, session, v2, browser_genes) {
  if (!rc_page_groups_enabled()) return(invisible(NULL))
  previous <- NULL
  drawn <- new.env(parent = emptyenv())
  shiny::observeEvent(input[["browser-go"]], drawn$browser <- TRUE, ignoreInit = TRUE)
  shiny::observeEvent(input[["browser_allsamp-go"]], drawn$MegaBrowser <- TRUE, ignoreInit = TRUE)
  index <- function() {
    g <- tryCatch(shiny::isolate(browser_genes()), error = function(e) NULL)
    if (is.null(g)) NULL else data.table::data.table(value = as.character(g[[1]]), label = as.character(g[[2]]))
  }
  follower <- locus_follower(input, session, "browser", gene_index = index, on_synced = function()
    session$sendCustomMessage("rc-click-when-ready", list(button = "browser-go", select = "browser-tx")))
  shiny::observeEvent(input$navbarID, {
    to <- input$navbarID
    from <- previous
    previous <<- to
    if (is.null(from)) return()
    shown <- rc_locus_mode_locus(input, from)
    target <- if (to %in% unname(rc_page_groups()$locus$views)) rc_locus_mode_locus(input, to)
    action <- rc_locus_mode_sync_action(from, to, shown, target, isTRUE(drawn[[to]]))
    if (identical(action, "request")) {
      r <- rc_view_request("single_locus", v2$subset(), locus = list(id = shown$tx, gene = shown$gene), target = "megabrowser")
      # select the locus only: a mode switch is no request to draw (Håkon 2026-12-13, press Update plot)
      v2$request(structure(r, nonce = stats::runif(1), draw = FALSE))
    } else if (identical(action, "follow")) {
      hit <- locus_resolve_gene(list(id = shown$gene, tx = shown$tx), index())
      if (is.null(hit)) {
        shiny::showNotification(paste0(rc_context_gene_label(shown$gene) %||% shown$gene,
          " is not annotated in the experiment open in Tracks: choose an experiment of that species in the settings."),
          type = "warning", duration = 8)
      } else follower$push(hit$gene, hit$tx)
    }
  }, ignoreInit = FALSE, priority = -2)
  invisible(NULL)
}

#' Navbar entries of the Meta-loci page
#'
#' Page groups on: three top-level tabs, of which only "Meta-loci" shows in the navbar; the stop and start
#' codon atlases are its other views (switch on top of each). Off: the phase 3 "Meta-loci" menu.
#' @return list of tabPanels / navbarMenu (spliced into navbarPage with `!!!`)
#' @keywords internal
rc_metaloci_tabs <- function() {
  ml <- rc_with_share_link(metalocus_ui("metalocus", label = "Meta-loci"), "share_meta_loci")
  sa <- rc_with_share_link(stop_atlas_ui("stop_atlas"), "share_stop_atlas")  # phase 3 F3
  ta <- rc_with_share_link(tis_atlas_ui("tis_atlas"), "share_tis_atlas")    # phase 3 F3
  if (!rc_page_groups_enabled()) return(list(shiny::navbarMenu("Meta-loci", icon = shiny::icon("align-center"), ml, sa, ta)))
  lapply(list(ml, sa, ta), rc_page_group_member, group = "metaloci")
}
