# "Open in ..." jumps and table row actions (app v2 phase 3, workflow T4).
#
# One helper for every jump button (same labels, order and icons everywhere: SPECS 2.4 / 2.7) and one
# row-click handler for tables: a click on a row of a registered table (rc_row_action_tables()) opens a
# small modal titled with the row's id ("SRR14421803 · HEK293 · PRJNA727298") and the jump buttons.
# The click is caught on the client (delegated handler, no change to the table code); the server part
# runs once in the app server (rc_row_actions_server(), started by rc_flow_server()).

#' Jump targets: label, icon and order
#' @return data.frame(target, label, icon)
#' @keywords internal
rc_open_in_targets <- function() {
  data.frame(
    target = c("select", "tracks", "heatmap", "ortholog", "meta_loci", "global", "translons", "qc", "data"),
    label = c("Open in Select", "Open in Tracks", "Open in Heatmap", "Open in Ortholog", "Open in Meta-loci",
              "Open in Global", "Open in Translons", "Open in QC", "Open in Data"),
    icon = c("filter", "chart-line", "table-cells", "code-branch", "align-center", "globe", "list",
             "clipboard-check", "layer-group"), stringsAsFactors = FALSE)
}

#' Button group of jumps
#'
#' @param ns namespace function of the module (`identity` at app level)
#' @param targets character, subset of rc_open_in_targets()$target (shown in the fixed order)
#' @param size "sm" or "md"
#' @param labels named character, labels that replace the default of a target (e.g. c(select = "Select this study"))
#' @return tag; button ids are ns("open_in_<target>")
#' @keywords internal
rc_open_in_ui <- function(ns = identity, targets, size = "sm", labels = NULL) {
  all <- rc_open_in_targets()
  stopifnot(all(targets %in% all$target))
  keep <- all[all$target %in% targets, , drop = FALSE]
  if (length(labels)) keep$label[match(names(labels), keep$target)] <- unname(labels)
  tags$div(class = "rc-open-in d-flex flex-wrap gap-2", role = "group", `aria-label` = "Open in another page",
    lapply(seq_len(nrow(keep)), function(i) shiny::actionButton(
      ns(paste0("open_in_", keep$target[i])), keep$label[i], icon = shiny::icon(keep$icon[i]),
      class = paste("btn btn-outline-secondary", if (identical(size, "sm")) "btn-sm"))))
}

#' View request of a jump
#'
#' @param target one of rc_open_in_targets()$target
#' @param run,study,translon character(1) or NULL: the thing the row / page is about
#' @param runs character or NULL: libraries that become the selection (a study, filtered rows)
#' @param organism character(1) or NULL (needed for a selection)
#' @param locus character(1) or NULL: transcript / gene label for Tracks, Heatmap and Ortholog
#' @param label character(1), name of the selection made from `runs` (default: study, run or "Selection")
#' @param from level the jump starts from (optional, back-link of shared links)
#' @return rc_view_request
#' @keywords internal
rc_open_in_request <- function(target, run = NULL, study = NULL, runs = NULL, organism = NULL, locus = NULL,
                               translon = NULL, label = NULL, from = NULL) {
  target <- match.arg(target, rc_open_in_targets()$target)
  if (is.null(runs) && !is.null(run)) runs <- run
  name <- label %||% study %||% run %||% "Selection"
  subset <- if (length(runs) && !target %in% c("qc", "data", "translons", "ortholog")) {
    if (is.null(organism)) stop("A selection needs its organism")
    rc_subset(stats::setNames(list(runs), if (length(runs) == 1L && is.null(study) && is.null(label)) "Library" else name),
              organism, source = "manual", label = name)
  }
  need_locus <- function() if (is.null(locus)) stop("No gene to open: choose a gene first")
  switch(target,
    select = rc_view_request("select", subset, from = from),
    tracks = { need_locus(); rc_view_request("single_locus", subset, locus = locus, target = "browser", from = from) },
    heatmap = { need_locus(); rc_view_request("single_locus", subset, locus = locus, target = "megabrowser", from = from) },
    ortholog = { need_locus(); rc_view_request("single_locus", NULL, locus = locus, target = "ortholog", from = from) },
    meta_loci = rc_view_request("meta_loci", subset, locus_set = list(source = "stored", id = "TIS"), from = from),
    global = rc_view_request("global", subset, from = from),
    translons = rc_view_request("translons", translon = translon, organism = organism, from = from),
    qc = rc_view_request("qc", run = if (is.null(study)) run, study = study, organism = organism, from = from),
    data = rc_view_request("data", run = if (is.null(study)) run, study = study, from = from))
}

#' Tables with row actions: DT output id -> row type and the header(s) of the id column
#'
#' Tables that do not exist on a page are ignored. `gene` tables may come from other builders
#' (Global > Differential gene table): add their output id here.
#' @return named list of list(type = "library" / "study" / "gene", key = character)
#' @keywords internal
rc_row_action_tables <- function() {
  list(`sample_info-sample_info` = list(type = "library", key = c("Sample", "Run")),
       `study_info-metadata` = list(type = "study", key = "name"),
       `global-table` = list(type = "library", key = "Run"),
       `global-gene_table` = list(type = "gene", key = c("gene", "Gene", "gene_id", "symbol", "label", "tx")))
}

#' Client: a click on a row of a registered table sends its cells (header -> text) to input$rc_row_action
#' @keywords internal
rc_row_actions_js <- function(tables = rc_row_action_tables()) {
  sprintf("(function(){
  if (window.rcRowActions) return; window.rcRowActions = true;
  var cfg = %s;
  function text(v){ var d = document.createElement('div'); d.innerHTML = v == null ? '' : String(v); return (d.textContent || '').trim(); }
  jQuery(document).on('click', '.datatables table.dataTable tbody tr', function(e){
    if (jQuery(e.target).closest('a,button,input,select,label,.dtsb-searchBuilder').length) return;
    var holder = jQuery(this).closest('.datatables'), id = holder.attr('id');
    if (!id || !cfg[id] || !jQuery.fn.dataTable) return;
    var api = jQuery(this).closest('table').DataTable(), data = api.row(this).data();
    if (!data) return;
    var heads = api.columns().header().toArray().map(function(h){ return (h.textContent || '').trim(); }), cells = {};
    for (var i = 0; i < heads.length && i < 80; i++) if (heads[i] && !(heads[i] in cells)) cells[heads[i]] = text(data[i]).slice(0, 200);
    Shiny.setInputValue('rc_row_action', {table: id, cells: cells, n: Date.now()}, {priority: 'event'});
  });
  // Accessibility of every DataTable (QA 2026-12-12 issues 16, 17). scrollX keeps a zero-height copy of the
  // header (and its filter row) inside the body table: hide that copy from screen readers and Tab. Name the
  // per-column filters and the search box. Rows with actions get a keyboard target (Tab + Enter / Space).
  function rcA11y(settings){
    if (!jQuery.fn.dataTable) return;
    var api = new jQuery.fn.dataTable.Api(settings), w = jQuery(api.table().container());
    w.find('.dataTables_scrollBody thead').attr('aria-hidden', 'true')
      .find('input,select,button,a,[tabindex]').attr('tabindex', '-1');
    var heads = api.columns().header().toArray().map(function(h){ return (h.textContent || '').trim(); });
    var head = w.find('.dataTables_scrollHead thead');
    if (!head.length) head = jQuery(api.table().header());
    head.find('tr').last().children('td,th').each(function(i){
      var name = heads[i] || ('column ' + (i + 1));
      jQuery(this).find('input,select').each(function(){ if (!this.getAttribute('aria-label')) this.setAttribute('aria-label', 'Filter ' + name); });
    });
    w.find('.dataTables_filter input').each(function(){ if (!this.getAttribute('aria-label')) this.setAttribute('aria-label', 'Search table'); });
    var id = w.closest('.datatables').attr('id');
    if (id && cfg[id]) jQuery(api.table().body()).children('tr').each(function(){
      var first = jQuery(this).children('td').first();
      if (!first.length || first.hasClass('dataTables_empty')) return;
      this.setAttribute('tabindex', '0');
      this.setAttribute('aria-label', 'Open actions for ' + (first.text() || '').trim());
    });
  }
  jQuery(document).on('draw.dt init.dt', function(e, settings){ try { rcA11y(settings); } catch (err) {} });
  jQuery(document).on('keydown', '.datatables table.dataTable tbody tr[tabindex=0]', function(e){
    if (e.target !== this || (e.key !== 'Enter' && e.key !== ' ')) return;
    e.preventDefault(); jQuery(this).trigger('click');
  });
  var css = document.createElement('style');
  css.textContent = Object.keys(cfg).map(function(id){ return '#' + id + ' table.dataTable tbody tr'; }).join(',') + '{cursor:pointer}' +
    '.rc-row-hint{color:var(--rc-muted,#6b7c7a);font-size:.95rem;margin:-4px 0 10px 0}';
  document.head.appendChild(css);
})();", jsonlite::toJSON(lapply(tables, function(t) t$type), auto_unbox = TRUE))
}

#' One-line hint above a table with row actions
#' @param type "library" or "study"
#' @keywords internal
rc_row_actions_hint <- function(type = c("library", "study")) {
  type <- match.arg(type)
  tags$p(class = "rc-row-hint", if (type == "library") "Every library processed for RiboCrypt. Click a row for actions."
         else "Every study processed for RiboCrypt (and the merged tracks). Click a row for actions.")
}

#' What a clicked row is (pure)
#'
#' @param table character(1), DT output id
#' @param cells named list, header -> cell text of the clicked row
#' @param metadata sample metadata (Run, ScientificName, BioProject / study_accession, CELL_LINE, TISSUE) or NULL
#' @param tables rc_row_action_tables()
#' @param experiments experiment table of the app (name, samples) or NULL: number of libraries of a study row
#' @return NULL (unknown table / no id) or list(type, id, title, organism, study, runs, note); a study row also has
#' experiment (the full experiment name), typed (its name states a library type) and blocked (NULL, or why its libraries
#' cannot be selected)
#' @keywords internal
rc_row_action_context <- function(table, cells, metadata = NULL, tables = rc_row_action_tables(), experiments = NULL) {
  cfg <- tables[[table]]
  if (is.null(cfg) || !length(cells)) return(NULL)
  ok <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  val <- function(keys) { for (k in keys) if (ok(cells[[k]])) return(cells[[k]]); NULL }
  id <- val(cfg$key)
  if (is.null(id)) return(NULL)
  has_meta <- !is.null(metadata) && nrow(metadata) > 0L && "Run" %in% names(metadata)
  study_col <- if (has_meta) intersect(c("BioProject", "study_accession"), names(metadata)) else character()
  first <- function(x) { x <- as.character(x); x <- x[!is.na(x) & nzchar(x)]; if (length(x)) x[1] else NULL }
  if (cfg$type == "library") {
    row <- if (has_meta) metadata[metadata$Run == id] else NULL
    if (has_meta && !nrow(row)) {  # the id column was not the Run: any cell that is a Run of the metadata
      hit <- unlist(cells)[unlist(cells) %in% metadata$Run]
      if (!length(hit)) return(NULL)
      id <- unname(hit[1]); row <- metadata[metadata$Run == id]
    }
    organism <- if (!is.null(row) && "ScientificName" %in% names(row)) first(row$ScientificName) else val(c("Organism", "ScientificName"))
    study <- if (!is.null(row) && length(study_col)) first(row[[study_col[1]]]) else val(c("BioProject", "study_accession", "study"))
    what <- if (!is.null(row)) first(c(if ("CELL_LINE" %in% names(row)) row$CELL_LINE, if ("TISSUE" %in% names(row)) row$TISSUE))
            else val(c("CELL_LINE", "TISSUE"))
    return(list(type = "library", id = id, title = paste(c(id, what, study), collapse = " · "),
                organism = organism, study = study, runs = id, note = NULL))
  }
  if (cfg$type == "study") {
    organism <- val("organism")
    if (grepl("^all_", id)) return(list(type = "merged", id = id, title = paste(c(id, organism), collapse = " · "),
      organism = organism, study = NULL, runs = character(),
      note = "This row is a merged track or collection of many studies, not one study."))
    # The row is one experiment, not every library of its accession: the study card's lookup enforces the species and
    # the library type of the name (nightly QA 2026-12-31: a disome row selected the monosome libraries of the study)
    p <- study_name_parts(id)
    runs <- if (has_meta) unique(as.character(study_card_rows(id, metadata, organism)$Run)) else character()
    e <- study_card_experiment(id, experiments)
    n_exp <- if (!is.null(e) && "samples" %in% names(e)) as.integer(e$samples)[1] else NA_integer_
    type <- if (length(p$libtype)) if (p$libtype == "DISOME") "Disome" else study_libtype_label(p$libtype)
    n <- if (length(runs) || is.na(n_exp)) length(runs) else n_exp
    # why the libraries of this row cannot be used; the actions stay disabled, no other library stands in for them
    blocked <- if (!length(runs) && length(type)) sprintf(
      "The %s libraries of this experiment are not in the sample table of this app, which holds the Ribo-seq (monosome) libraries. They cannot be selected here, and the Ribo-seq libraries of the study are not used in their place.", type)
    return(list(type = "study", id = p$study, title = paste(c(p$study, organism, type, paste(n, if (n == 1L) "library" else "libraries")), collapse = " · "),
                organism = organism, study = p$study, runs = runs, experiment = id, typed = length(type) > 0L, blocked = blocked,
                note = blocked %||% if (!length(runs)) "No library of this study is in the sample table of this app."))
  }
  list(type = "gene", id = id, title = id, organism = NULL, study = NULL, runs = character(), note = NULL)
}

#' Jump targets offered for a row
#' @param ctx rc_row_action_context()
#' @return list(targets = character, labels = named character)
#' @keywords internal
rc_row_action_targets <- function(ctx) {
  switch(ctx$type,
    library = list(targets = c("qc", "tracks"), labels = NULL),
    # the QC page opens an accession, so a row of one library type (disome, RNA-seq) would get its sibling there
    study = if (length(ctx$runs)) list(targets = c("select", if (!isTRUE(ctx$typed)) "qc", "heatmap"), labels = c(select = "Select this study"))
            else if (!is.null(ctx$blocked)) list(targets = character(), labels = NULL)
            else list(targets = "qc", labels = NULL),
    gene = list(targets = c("tracks", "heatmap"), labels = NULL),
    list(targets = character(), labels = NULL))
}

#' Modal of a clicked row
#' @param ctx rc_row_action_context()
#' @param filtered integer, number of filtered rows that can become the selection (Samples table), 0 = no button
#' @keywords internal
rc_row_action_modal <- function(ctx, filtered = 0L) {
  t <- rc_row_action_targets(ctx)
  shiny::modalDialog(
    title = ctx$title, easyClose = TRUE, size = "m",
    if (!is.null(ctx$note)) tags$p(class = "text-muted", ctx$note),
    if (length(t$targets)) rc_open_in_ui(identity, t$targets, labels = t$labels),
    if (!is.null(ctx$blocked)) tags$button(type = "button", class = "btn btn-outline-secondary btn-sm", disabled = NA,
                                           title = ctx$blocked, shiny::icon("filter"), "Select this study"),
    # link audit 2026-12-16 (share gap 6): a direct link to this study (accession + organism) from the dialog itself
    if (identical(ctx$type, "study")) tags$div(class = "mt-2", app_share_link_ui("rc_row_share", label = "Copy study link")),
    if (filtered > 0L) tags$div(class = "mt-2", shiny::actionButton("rc_rows_as_selection",
      sprintf("Use filtered rows as selection (%s %s of this species)", format(filtered, big.mark = ","),
              if (filtered == 1L) "library" else "libraries"),
      icon = shiny::icon("filter"), class = "btn btn-outline-secondary btn-sm")),
    footer = tagList(tags$small(class = "text-muted me-auto", "Tip: the search box above accepts any Run or study id."),
                     shiny::modalButton("Close")))
}

#' Apply a jump: open the organism's collection when it differs from the active one, then the request
#' @param state rc_app_v2_state()
#' @param r rc_view_request
#' @param organism character(1) or NULL
#' @param collections character, collection names of the app
#' @param session root session
#' @keywords internal
rc_open_in_apply <- function(state, r, organism = NULL, collections = character(),
                             session = shiny::getDefaultReactiveDomain()) {
  if (!is.null(organism) && !identical(r$level, "qc")) {  # QC requests switch the collection themselves
    active <- tryCatch(as.character(BiocGenerics::organism(shiny::isolate(state$collection()))), error = function(e) NULL)
    wanted <- paste0("all_samples-", gsub(" ", "_", organism))
    if (!identical(active, organism) && wanted %in% collections) {
      n <- (shiny::isolate(state$collection_request())$n %||% 0L) + 1L
      state$collection_request(list(name = wanted, n = n))
    }
  }
  rc_apply_view_request(state, r, session)
}

#' Gene of a jump to Tracks / Heatmap of a species: the remembered gene when that species' collection has it, else
#' a housekeeping gene of the collection (study_card_heatmap_locus())
#' @param organism character(1) or NULL, species of the row
#' @param preferred character(1) or NULL, the remembered gene (label, symbol or transcript)
#' @param collections character, collection names
#' @param genes function(collection name) -> data.table(value, label) or NULL
#' @return character(1) or NULL; `preferred` when the species or its gene list is unknown
#' @keywords internal
rc_open_in_locus <- function(organism, preferred, collections, genes = study_card_collection_genes) {
  if (!is.character(organism) || length(organism) != 1L || is.na(organism)) return(preferred)
  coll <- paste0("all_samples-", gsub(" ", "_", organism))
  if (!coll %in% collections) return(preferred)
  g <- tryCatch(genes(coll), error = function(e) NULL)
  if (is.null(g) || !nrow(g)) return(preferred)
  if (is.character(preferred) && length(preferred) == 1L && preferred %in% g$value) return(preferred)  # a transcript id
  study_card_heatmap_locus(g, preferred)
}

#' Row actions server (app level)
#'
#' @param input,output,session root session
#' @param state rc_app_v2_state()
#' @param metadata sample metadata or NULL
#' @param all_exp experiment table (collection names)
#' @param gene_index reactive data.table(value, label) of the app gene list, or NULL
#' @param browser_options named character (default_gene_meta / default_gene: gene of "Open in Tracks / Heatmap")
#' @keywords internal
rc_row_actions_server <- function(input, output, session, state, metadata = NULL, all_exp = NULL,
                                  gene_index = NULL, browser_options = c()) {
  shiny::insertUI("head", "beforeEnd", immediate = TRUE, session = session, ui = tags$script(HTML(rc_row_actions_js())))
  collections <- if (is.null(all_exp)) character() else grep("^all_samples-", all_exp$name, value = TRUE)
  ctx <- shiny::reactiveVal(NULL)
  default_locus <- function() {
    g <- shiny::isolate(state$gene())$id
    opt <- function(k) if (k %in% names(browser_options)) unname(browser_options[[k]]) else NULL
    g %||% opt("default_gene_meta") %||% opt("default_gene")
  }
  filtered_runs <- function(c0) {  # filtered rows of the Samples table, same species as the clicked row
    rows <- shiny::isolate(input[["sample_info-sample_info_rows_all"]])
    if (is.null(metadata) || !length(rows) || is.null(c0$organism)) return(character())
    m <- metadata[rows[rows <= nrow(metadata)]]
    unique(as.character(m$Run[m$ScientificName %in% c0$organism]))
  }
  shiny::observeEvent(input$rc_row_action, {
    a <- input$rc_row_action
    c0 <- rc_row_action_context(a$table, as.list(a$cells), metadata, experiments = all_exp)
    shiny::req(c0)
    if (identical(c0$type, "gene")) {  # symbol / gene id / transcript -> transcript of the app gene list
      g <- if (shiny::is.reactive(gene_index)) app_search_gene_matches(c0$id, gene_index(), n = 1L) else NULL
      if (is.null(g) || !nrow(g) || !isTRUE(g$exact[1])) return()
      c0$locus <- g$value[1]; c0$title <- sub("-.*$", "", g$label[1])
    }
    c0$table <- a$table
    ctx(c0)
    n_filtered <- if (identical(a$table, "sample_info-sample_info")) length(filtered_runs(c0)) else 0L
    shiny::showModal(rc_row_action_modal(c0, n_filtered), session = session)
  })
  jump <- function(target) {
    c0 <- ctx()
    shiny::req(c0, target %in% rc_row_action_targets(c0)$targets)  # an action this row does not offer changes nothing
    # QA 2026-12-13 overnight 08: the remembered gene only when the row's species has it (else a gene of that species)
    locus <- if (target %in% c("tracks", "heatmap")) rc_open_in_locus(c0$organism, default_locus(), collections) else default_locus()
    r <- tryCatch(switch(c0$type,
      library = rc_open_in_request(target, run = c0$id, organism = c0$organism, locus = locus),
      study = rc_open_in_request(target, study = c0$study, runs = if (target == "qc") NULL else c0$runs,
                                 organism = c0$organism, locus = locus),
      gene = rc_open_in_request(target, locus = c0$locus)),
      error = function(e) { shiny::showNotification(conditionMessage(e), type = "warning", session = session); NULL })
    shiny::req(r)
    shiny::removeModal(session)
    rc_open_in_apply(state, r, c0$organism, collections, session)
  }
  for (t in c("qc", "tracks", "heatmap", "select")) local({
    target <- t
    shiny::observeEvent(input[[paste0("open_in_", target)]], jump(target))
  })
  app_share_link_server("rc_row_share", request = shiny::reactive({
    c0 <- ctx()
    if (is.null(c0) || !identical(c0$type, "study")) NULL else
      study_share_request(c0$experiment, c0$organism)  # reopens this experiment, not its sibling
  }))
  shiny::observeEvent(input$rc_rows_as_selection, {
    c0 <- ctx()
    shiny::req(c0)
    runs <- filtered_runs(c0)
    shiny::req(length(runs) > 0L)
    key <- shiny::isolate(input[["sample_info-sample_info_search"]])
    label <- if (is.character(key) && length(key) == 1L && nzchar(key)) paste("Samples:", substr(key, 1L, 30L)) else "Samples filter"
    shiny::removeModal(session)
    rc_open_in_apply(state, rc_open_in_request("select", runs = runs, organism = c0$organism, label = label),
                     c0$organism, collections, session)
  })
  invisible(ctx)
}
