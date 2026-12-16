# Ortholog view (app v2, single-locus level): a gene of a reference organism and its orthologs in
# other organisms, merged-track signal per codon on the reference codon axis (paper Fig. 2E).
# Helpers: R/ortholog_helpers.R. The view reads the merged tracks of all public libraries per
# organism (all_merged-<Organism>[_disome|_RNA|_SSU]); the library subset is not applied.

#' Ortholog view UI
#' @param id module id
#' @param label tab label
#' @keywords internal
ortholog_ui <- function(id, label = "Ortholog") {
  ns <- NS(id)
  tabPanel(label, value = id, icon = icon("code-branch"),
    ortholog_page_css(),
    div(class = "rc-ortholog-head",
      tags$h2(class = "rc-page-title", "Orthologs"),
      tags$p(class = "rc-page-sub", "Signal per codon of a gene and its orthologs in other species, on the codon axis of the reference.",
             tags$span(class = "rc-ortholog-help", icon("circle-info"), role = "img", `aria-label` = "About this view",
                       title = paste("Merged tracks of all public libraries per species (the library selection is not applied).",
                                     "Orthologs come from the ortholog table of the reference collection, else from the same gene symbol.")))),
    sidebarLayout(
    sidebarPanel(width = 3, class = "rc-ortholog-side",
      # the action first (Håkon 2026-12-11, w165): visible without scrolling past the species list
      actionButton(ns("go"), "Update plot", class = "btn-primary rc-ortholog-go"),
      # three blocks (design pass 2026-12-10): the reference gene, the species compared with it, what is drawn
      div(class = "rc-ortholog-block rc-ortholog-block-ref",
        div(class = "rc-ortholog-block-title", "Reference"),
        selectizeInput(ns("ref_organism"), "Reference organism", choices = NULL),
        selectizeInput(ns("gene"), "Gene", choices = NULL,
                       options = list(placeholder = "Type a gene symbol or id")),
        selectInput(ns("ref_tx"), "Reference isoform", choices = NULL)),
      div(class = "rc-ortholog-block rc-ortholog-block-compare",
        div(class = "rc-ortholog-block-title", "Other species"),
        div(class = "rc-ortholog-targets",
          selectizeInput(ns("targets"), "Compare with", choices = NULL, multiple = TRUE,
                         options = list(placeholder = "Species with an ortholog of the gene", plugins = list("remove_button"))),
          div(class = "rc-ortholog-target-actions",
            actionButton(ns("add_all"), "Add all", icon = icon("layer-group"), class = "btn-outline-primary btn-sm",
                         title = "Compare with every species in the list (all species with an ortholog that pass the read filter)"),
            actionButton(ns("clear_targets"), "Clear", class = "btn-outline-secondary btn-sm")),
          div(class = "rc-ortholog-filter",
            # default 1000 reads (Håkon 2026-12-11): species with a thin merged track only add noise rows
            numericInput(ns("min_rfp"), "Min. RFP reads on the ortholog", value = getOption("RiboCrypt.ortholog_min_rfp", 1000),
                         min = 0, step = 100),
            checkboxInput(ns("only_orthologs"), "Only species with an ortholog", value = TRUE)),
          uiOutput(ns("target_summary"))),
        uiOutput(ns("target_choices"))),
      div(class = "rc-ortholog-block rc-ortholog-block-tracks",
        div(class = "rc-ortholog-block-title", "Tracks"),
        # RFP only by default (Håkon 2026-12-11); disome / RNA / SSU on request
        checkboxGroupInput(ns("modalities"), "Tracks", inline = TRUE,
                           choices = names(ortholog_modality_suffix),
                           selected = getOption("RiboCrypt.ortholog_modalities", "RFP")),
        rc_advanced_drawer(class = "rc-ortholog-advanced",
          # the checkbox is not listed: rc_advanced.js reads input.value ("on") when it scans checkboxes
          defaults = stats::setNames(list(20, 0), ns(c("flank", "retain_introns"))),
          numericInput(ns("flank"), "Leader / trailer codons", value = 20, min = 0, max = 200, step = 5),
          numericInput(ns("retain_introns"), "Retain introns up to (nt; 0 = annotation)", value = 0,
                       min = 0, max = 100, step = 1),
          checkboxInput(ns("frames"), "Frame-coloured RFP tracks", value = FALSE)),
        # motif row (Håkon 2026-12-11): built-in conserved motifs (XBP1u arrest peptide, ...) and own boxes, drawn
        # over the reference codon axis like the paper's arrest-peptide box (R/ortholog_motifs.R)
        rc_advanced_drawer(class = "rc-ortholog-motifs", label = "Motifs",
          defaults = stats::setNames(list(""), ns("motifs")),
          checkboxInput(ns("known_motifs"), "Known conserved motifs (e.g. XBP1u arrest peptide)", value = TRUE),
          textAreaInput(ns("motifs"), "Own motifs, one per line: start-end label [@codon] [#RRGGBB], or PEPTIDE label",
                        value = "", rows = 3, width = "100%",
                        placeholder = "236-261 arrest peptide @260\nPPFLCQWG my motif #8fd3c7"),
          tags$small(class = "text-muted", "Codons of the reference isoform; a peptide is found in the reference protein. Drawn as boxes above the tracks.")))
    ),
    mainPanel(width = 9, class = "rc-ortholog-main",
      uiOutput(ns("notice")),
      div(class = "rc-ortholog-plot", shinycssloaders::withSpinner(uiOutput(ns("plot_ui")))),
      uiOutput(ns("motif_note")),
      div(class = "rc-ortholog-result",
        conditionalPanel("output.has_view", ns = ns,
          div(class = "rc-ortholog-result-head",
            tags$b("Alignments"), tags$small(" protein alignment of each ortholog to the reference isoform"),
            downloadButton(ns("download"), "Codon table (csv)", class = "btn-outline-secondary btn-sm"))),
        # outside the conditional panel: this output reads view_data() before the first plot request, which
        # bindEvent(ignoreInit = TRUE) needs (a table hidden until has_view left the first plot empty)
        rc_scroll_x(tableOutput(ns("summary"))))  # wide table scrolls inside the page
    )
  ))
}

#' Page-local CSS of the ortholog view (design pass 2026-12-08)
#' @noRd
ortholog_page_css <- function() {
  htmltools::singleton(tags$style(HTML("
  .rc-ortholog-head { color: var(--rc-ink, #253f47); }
  .rc-ortholog-head h2.rc-page-title { font-size: 24px; font-weight: 650; margin: 10px 0 2px 0; letter-spacing: -.01em; }
  .rc-ortholog-head .rc-page-sub { color: var(--rc-muted, #74888a); font-size: 14px; margin: 0 0 14px 0; max-width: 78ch; }
  .rc-ortholog-help { margin-left: 6px; cursor: help; color: var(--rc-accent, #218477); }
  /* sidebar: a white card (as Home / Contact / Select) of three blocks and the action */
  .rc-ortholog-side { background: #fff; border: 1px solid var(--rc-border, #e2ebe8); border-radius: 16px; padding: 16px 16px 14px;
    box-shadow: 0 6px 24px rgba(30, 71, 67, .06); color: var(--rc-ink, #253f47); min-height: 0; margin-bottom: 14px; }
  .rc-ortholog-block { padding: 0 0 12px; margin: 0 0 12px; border-bottom: 1px solid var(--rc-border, #e2ebe8); }
  .rc-ortholog-block-title { font-size: 11px; letter-spacing: .14em; text-transform: uppercase; font-weight: 700;
    color: var(--rc-accent, #218477); margin: 0 0 8px; }
  .rc-ortholog-side .form-group { margin-bottom: 8px; width: 100%; }
  .rc-ortholog-side label, .rc-ortholog-side .control-label { font-size: 13px !important; font-weight: 500; color: #4d6367; margin-bottom: 2px; }
  .rc-ortholog-side .selectize-control.form-control { padding: 0; border: 0; min-height: 0; background: none; }
  .rc-ortholog-side input.form-control, .rc-ortholog-side select.form-control, .rc-ortholog-side .form-select, .rc-ortholog-side .selectize-input {
    font-size: 14px !important; padding: 5px 10px; min-height: 34px; height: auto; border-radius: 10px; border-color: #c3d2ce; box-shadow: none; }
  .rc-ortholog-side select.form-control, .rc-ortholog-side select.form-select { padding-right: 30px; white-space: normal; }
  .rc-ortholog-side .selectize-input .item, .rc-ortholog-side .selectize-dropdown .option { white-space: normal; overflow-wrap: anywhere; }
  .rc-ortholog-side .selectize-dropdown { font-size: 13.5px; }
  /* Compare with: chips; a long list (Add all) scrolls inside the box instead of pushing the page down */
  .rc-ortholog-side .rc-ortholog-targets .selectize-control.multi .selectize-input,
  .rc-ortholog-side .rc-ortholog-targets .selectize-control.multi .selectize-input.has-items { max-height: 190px; overflow-y: auto; padding: 5px 6px 2px !important; }
  .rc-ortholog-targets .selectize-control.multi .selectize-input > .item { font-size: 12.5px; line-height: 1.3; margin: 0 4px 4px 0;
    padding: 2px 22px 2px 8px; border-radius: 8px; background: #eef5f3; color: #253f47; border: 0; }
  .rc-ortholog-targets .selectize-control.multi .selectize-input > .item .remove { border-left: 0; padding: 2px 6px 0; color: #74888a; }
  .rc-ortholog-targets .selectize-control.multi .selectize-input > .item .remove:hover { background: #dcebe7; color: #1b6f64; }
  .rc-ortholog-target-actions { display: flex; gap: 6px; margin: -2px 0 10px 0; }
  .rc-ortholog-side .btn-sm { font-size: 13px; padding: 4px 11px; }
  .rc-ortholog-side .btn-outline-secondary { color: #253f47; border-color: #c3d2ce; background: #fff; }
  .rc-ortholog-side .btn-outline-secondary:hover { background: #f2f8f6; color: #1b6f64; border-color: var(--rc-accent, #218477); }
  /* filter: the label and its number on one line, the checkbox under it */
  .rc-ortholog-filter { display: block; }
  .rc-ortholog-filter .form-group { margin-bottom: 4px; }
  .rc-ortholog-filter .form-group:first-child { display: flex; align-items: center; gap: 8px; }
  .rc-ortholog-filter .form-group:first-child > label { flex: 1 1 auto; margin: 0; }
  .rc-ortholog-filter .form-group:first-child > input { flex: 0 0 84px; width: 84px; text-align: right; }
  .rc-ortholog-side .checkbox, .rc-ortholog-side .checkbox-inline { font-size: 13.5px; margin-top: 0; margin-bottom: 0; }
  .rc-ortholog-side .checkbox label, .rc-ortholog-side .checkbox-inline { font-size: 13.5px !important; color: #253f47; font-weight: 400; }
  .rc-ortholog-summary { color: #3c5157; font-size: 12.5px; line-height: 1.4; margin: 8px 0 0; padding: 7px 10px; border-radius: 10px;
    background: var(--rc-surface, #f6faf8); border: 1px solid var(--rc-border, #e2ebe8); }
  .rc-ortholog-summary b { color: #1b6f64; font-variant-numeric: tabular-nums; }
  .rc-ortholog-isoforms { margin-top: 10px; }
  .rc-ortholog-isoforms > summary { cursor: pointer; font-weight: 500; font-size: 13px; color: #4b7972; margin-bottom: 6px; }
  .rc-ortholog-isoforms > summary:hover { color: var(--rc-accent, #218477); }
  .rc-ortholog-isoforms[open] { max-height: 340px; overflow-y: auto; padding-right: 4px; }
  .rc-ortholog-isoforms .help-block { font-size: 12.5px; }
  /* tracks: the block title is the label */
  .rc-ortholog-block-tracks { border-bottom: 0; padding-bottom: 0; }
  .rc-ortholog-block-tracks .shiny-input-checkboxgroup > label { position: absolute; width: 1px; height: 1px; overflow: hidden; clip: rect(0 0 0 0); }
  .rc-ortholog-block-tracks .shiny-options-group { display: flex; flex-wrap: wrap; gap: 4px 14px; }
  .rc-ortholog-block-tracks .checkbox-inline { margin: 0; padding-left: 0; }
  .rc-ortholog-side .rc-advanced { margin: 2px 0 0; }
  .rc-ortholog-motif-note { color: var(--rc-muted, #74888a); font-size: 13px; margin: 6px 4px 0; }
  .rc-ortholog-motif-note .fa { margin-right: 5px; color: var(--rc-accent, #218477); }
  .rc-ortholog-side .rc-ortholog-motifs textarea { font-family: var(--bs-font-monospace, monospace); font-size: 12.5px !important; }
  .rc-ortholog-side .rc-advanced-body { display: block; }
  .rc-ortholog-side .rc-advanced-body .form-group { width: 100%; }
  .rc-ortholog-go { display: block; width: 100%; font-weight: 600; font-size: 15px; padding: 8px 14px; border-radius: 12px; }
  /* the action sits at the top of the sidebar and stays in view while the sidebar scrolls */
  .rc-ortholog-go { position: sticky; top: 0; z-index: 3; margin-bottom: 12px; box-shadow: 0 -8px 0 6px #fff, 0 10px 10px 4px #fff; }
  /* result: the plot in a frame, the alignment table as a quiet card */
  .rc-ortholog-plot { border: 1px solid var(--rc-border, #e2ebe8); border-radius: 16px; background: #fff; padding: 8px 8px 4px; min-height: 120px; overflow: hidden; }
  .rc-ortholog-result { margin-top: 14px; }
  .rc-ortholog-result-head { display: flex; flex-wrap: wrap; align-items: baseline; gap: 4px 8px; margin-bottom: 4px; color: var(--rc-ink, #253f47); }
  .rc-ortholog-result-head b { font-size: 16px; }
  .rc-ortholog-result-head small { color: var(--rc-muted, #74888a); font-size: 13px; flex: 1 1 220px; }
  .rc-ortholog-result-head .btn { font-size: 13px; padding: 4px 11px; color: #253f47; border-color: #c3d2ce; background: #fff; }
  .rc-ortholog-result-head .btn:hover { background: #f2f8f6; color: #1b6f64; border-color: var(--rc-accent, #218477); }
  .rc-ortholog-result table { font-size: 13px; color: var(--rc-ink, #253f47); margin-bottom: 0; white-space: nowrap; }
  .rc-ortholog-result table th { font-size: 11px; letter-spacing: .06em; text-transform: uppercase; color: var(--rc-muted, #74888a); font-weight: 600;
    border-bottom: 1px solid var(--rc-border, #e2ebe8); }
  .rc-ortholog-result table td { padding: 5px 10px; border-color: #eef3f1; font-variant-numeric: tabular-nums; }
  .rc-ortholog-result table td:first-child { font-style: italic; }
  @media (min-width: 992px) { .rc-ortholog-side { position: sticky; top: calc(var(--rc-ctx-h, 52px) + 12px);
    max-height: calc(100vh - var(--rc-ctx-h, 52px) - 24px); overflow-y: auto; } }
  @media (max-width: 767px) {
    .rc-ortholog-head h2.rc-page-title { font-size: 22px; }
    .rc-ortholog-side { padding: 14px 14px 12px; }
    .rc-ortholog-side .rc-ortholog-targets .selectize-control.multi .selectize-input { max-height: 150px; }
    .rc-ortholog-isoforms[open] { max-height: 380px; }
    .rc-ortholog-go { position: static; box-shadow: none; }
    .rc-ortholog-side .btn-sm { padding: 6px 12px; }
    .rc-ortholog-plot { padding: 4px 2px 2px; border-radius: 12px; }
  }
  ")))
}

#' Ortholog view server
#'
#' @param id module id
#' @param subset reactive rc_subset or NULL (not applied: merged tracks of all libraries are used)
#' @param collection reactive ORFik experiment of the all_samples collection (sets the default
#'  reference organism)
#' @param metadata,browser_options module contract arguments (unused)
#' @param all_exp data.table of experiments (columns name, organism)
#' @param exps_dir directory of the experiment csv files
#' @param request reactive rc_view_request or NULL: a single-locus request with target "ortholog"
#'  (e.g. the translon card) selects its gene (locus$gene, else locus$id) in the reference organism
#' @return list(subset_out = reactive(NULL))
#' @keywords internal
ortholog_server <- function(id, subset = reactive(NULL), collection = reactive(NULL), metadata = NULL,
                            browser_options = NULL, all_exp, exps_dir = ORFik::config()["exp"],
                            request = reactive(NULL)) {
  moduleServer(id, function(input, output, session) {
    blocked <- !is.null(rc_access_context())
    species <- ortholog_species_table(all_exp$name, all_exp$organism)
    organisms <- unique(species$organism)
    # all-species index (R/ortholog_species_index.R): species with an ortholog of the gene, read filter, fast
    # resources and loci. NULL (no index file): every species with merged tracks is offered, as before.
    index <- if (!blocked) tryCatch(ortholog_species_index_read(), error = function(e) NULL)
    is_cellphone <- rc_session_is_cellphone(session)

    # link audit 2026-12-16 (share gap 4): a comparison link (ov=) asks for this comparison; NULL for gene-only links
    link <- reactiveVal(NULL)
    link_rev <- reactiveVal(0L)  # a new link (the selection observers follow a link once, not its clearing)
    link_targets_set <- reactiveVal(FALSE)  # the link's comparators were sent to the selector (the plot waits for it)
    link_inputs_ready <- reactiveVal(TRUE)
    observe({
      col <- tryCatch(ORFik::organism(collection()), error = function(e) NULL)
      default <- if (length(col) && col %in% organisms) col else intersect(c("Homo sapiens", organisms), organisms)[1]
      want <- isolate(link())
      if (!is.null(want$ref_organism) && want$ref_organism %in% organisms) default <- want$ref_organism
      updateSelectizeInput(session, "ref_organism", choices = organisms, selected = default)
    })
    # App v2: a request for this view (translon card -> Ortholog) selects its gene
    requested_gene <- reactiveVal(NULL)
    observeEvent(request(), {
      r <- request()
      req(is_rc_view_request(r), identical(r$target, "ortholog"), !is.null(r$locus))
      requested_gene(c(r$locus$gene, r$locus$id))
      want <- ortholog_link_decode(r, isolate(min_rfp_default))
      link(want)
      link_targets_set(FALSE)
      link_rev(isolate(link_rev()) + 1L)
      if (!is.null(want)) {
        link_inputs_ready(FALSE)
        if (!is.null(want$ref_organism) && want$ref_organism %in% organisms)
          updateSelectizeInput(session, "ref_organism", choices = organisms, selected = want$ref_organism)
        updateCheckboxGroupInput(session, "modalities", selected = want$modalities)
        updateNumericInput(session, "flank", value = want$flank)
        updateNumericInput(session, "retain_introns", value = want$retain)
        updateCheckboxInput(session, "frames", value = want$frames)
        updateCheckboxInput(session, "known_motifs", value = want$known_motifs)
        updateTextAreaInput(session, "motifs", value = want$motifs)
        updateNumericInput(session, "min_rfp", value = want$min_rfp)
        updateCheckboxInput(session, "only_orthologs", value = want$only_orthologs)
        expected <- list(flank = want$flank, retain_introns = want$retain, frames = want$frames, known_motifs = want$known_motifs,
                         min_rfp = want$min_rfp, only_orthologs = want$only_orthologs)
        rc_link_confirm(input, expected, function(ok, missing = character()) {
          link_inputs_ready(TRUE)
          if (!ok) showNotification(paste("This link's", paste(missing, collapse = ", "), "did not apply."), type = "warning", duration = 15)
        })
      }
      g <- tryCatch(unique(isolate(ref_res())$genes[, .(gene_id, symbol)]), error = function(e) NULL)
      hit <- if (is.null(g)) NA_character_ else ortholog_request_gene(requested_gene(), g)
      if (!is.na(hit)) updateSelectizeInput(session, "gene", selected = hit,
                                            choices = stats::setNames(g$gene_id, ifelse(is.na(g$symbol), g$gene_id,
                                              paste0(g$symbol, " (", g$gene_id, ")"))), server = TRUE)
      # a request asks for a plot: it is drawn once its gene, isoform and default species are selected
      wanted$gene <- if (!is.na(hit)) hit else NA_character_
      wanted$plot <- TRUE
    })
    # Plot when ready (speed budget, app v2 phase 3): a Plot press or a request that arrives before the
    # selectors are filled used to be dropped (the page stayed empty until Plot was pressed again).
    wanted <- reactiveValues(plot = FALSE, gene = NULL, targets = NULL, first_done = FALSE)
    min_rfp_default <- getOption("RiboCrypt.ortholog_min_rfp", 1000)
    plot_trigger <- reactiveVal(0L)
    observeEvent(input$go, wanted$plot <- TRUE)
    observe({
      req(wanted$plot)
      locus <- ref_locus()                               # gene and isoform selected and consistent
      # a comparison link names its species (also none): the default-species gate does not apply, its inputs must be in
      req(link_inputs_ready())
      lk <- link()
      if (!is.null(lk)) req(link_targets_set())
      if (!is.null(lk) && !is.null(lk$ref_tx)) req(identical(input$ref_tx, lk$ref_tx) || !lk$ref_tx %in% names(ref_loci()))
      req(ortholog_plot_ready(wanted$gene, input$gene, input$targets, wanted$first_done || !is.null(lk), default_targets()))
      # "Add all": drawn once the client sent the new selection (not with the previous one)
      req(is.null(wanted$targets) || setequal(input$targets, wanted$targets))
      chosen_targets()
      isolate({
        wanted$plot <- FALSE; wanted$gene <- NULL; wanted$targets <- NULL; wanted$first_done <- TRUE
        plot_trigger(plot_trigger() + 1L)
      })
    })
    retain <- reactive(as.integer(max(0, input$retain_introns %||% 0, na.rm = TRUE)))
    flank <- reactive(as.integer(min(200, max(0, input$flank %||% 0, na.rm = TRUE))))
    ref_res <- reactive({
      req(!blocked, input$ref_organism %in% organisms)
      ortholog_species_resources(input$ref_organism, species, exps_dir, index = index)
    })

    observeEvent(ref_res(), {
      g <- unique(ref_res()$genes[, .(gene_id, symbol)])
      choices <- stats::setNames(g$gene_id, ifelse(is.na(g$symbol), g$gene_id, paste0(g$symbol, " (", g$gene_id, ")")))
      default <- ortholog_request_gene(isolate(requested_gene()), g)
      if (!is.na(default) && isTRUE(isolate(wanted$plot))) wanted$gene <- default   # request seen before the gene table
      if (is.na(default)) default <- g$gene_id[which(toupper(g$symbol) == "XBP1")[1]]
      if (is.na(default)) default <- g$gene_id[1]
      updateSelectizeInput(session, "gene", choices = choices, selected = default, server = TRUE)
      if (is.null(index)) {
        others <- setdiff(organisms, ref_res()$organism)
        lk <- isolate(link())
        sel <- if (!is.null(lk)) intersect(lk$targets, others) else ortholog_default_targets(organisms, ref_res()$organism)
        if (!is.null(lk)) { wanted$targets <- sel; link_targets_set(TRUE) }
        updateSelectizeInput(session, "targets", choices = others, selected = sel)
      }
    })

    # ---- "Compare with": species with an ortholog of the gene (index), read filter, Add all ----------
    # avail: ortholog_available_species() for the selected gene (all species at once, ~0.1 s); pool: the species
    # offered (with an ortholog, merged RFP reads on it >= min_rfp); the selection follows the pool: kept where
    # possible, defaults when nothing is left, the whole pool after "Add all" until the user changes it.
    avail <- reactive({
      req(!is.null(index), input$gene)
      g <- ref_res()$gene_table
      sym <- g$symbol[match(input$gene, g$gene_id)]
      ortholog_available_species(index, ref_res()$organism, input$gene, sym, ortholog_table_option(table_source()),
                                 organisms = intersect(organisms, index$species$organism))
    })
    pool <- reactive({
      others <- setdiff(organisms, ref_res()$organism)
      if (is.null(index) || isFALSE(input$only_orthologs)) return(others)
      intersect(ortholog_filter_species(avail(), input$min_rfp), others)
    })
    default_targets <- reactive({
      if (is.null(index)) return(ortholog_default_targets(organisms, ref_res()$organism))
      ortholog_default_targets(pool(), ref_res()$organism, avail())
    })
    all_mode <- reactiveVal(FALSE)
    observeEvent(list(pool(), avail(), link_rev()), {
      req(!is.null(index))
      p <- pool()
      a <- avail()
      labels <- if (!is.null(a) && nrow(a)) {
        lab <- ortholog_species_labels(a[organism %in% p])
        c(lab, stats::setNames(setdiff(p, lab), setdiff(p, lab)))
      } else stats::setNames(p, p)
      cur <- isolate(input$targets)
      sel <- if (isolate(all_mode())) p else intersect(cur, p)
      if (!length(sel)) sel <- default_targets()
      lk <- isolate(link())
      if (!is.null(lk)) {  # the link's comparators (an empty list stays empty); one not offered here is reported after the plot
        sel <- intersect(lk$targets, p)
        wanted$targets <- sel
        link_targets_set(TRUE)
      }
      # QA round 2, 01: a cutoff that leaves no species errored here (order(NULL)) and the update was lost, so the
      # count, the choices and the below-cutoff selection stayed; an empty pool now empties choices and selection
      choices <- if (length(labels)) labels[order(names(labels))] else character(0)
      updateSelectizeInput(session, "targets", choices = choices, selected = sel)
    }, ignoreNULL = FALSE)
    # QA round 3, 16: "Add all" is disabled while no species passes the filter (and does nothing if pressed)
    observe(updateActionButton(session, "add_all", disabled = !length(tryCatch(pool(), error = function(e) character()))))
    observeEvent(input$add_all, {
      p <- pool()
      if (!length(p)) return(showNotification("No species passes the read filter: nothing to add.", type = "warning", duration = 4))
      all_mode(TRUE)
      updateSelectizeInput(session, "targets", selected = p)
      if (length(p)) wanted$targets <- p
      wanted$plot <- TRUE  # an explicit request for the comparison: drawn once the selection arrived
    })
    observeEvent(input$clear_targets, {
      all_mode(FALSE)
      updateSelectizeInput(session, "targets", selected = character(0))
    })
    observeEvent(input$targets, {
      if (isolate(all_mode()) && !setequal(input$targets, isolate(pool()))) all_mode(FALSE)
    }, ignoreNULL = FALSE, ignoreInit = TRUE)
    output$target_summary <- renderUI({
      if (is.null(index)) return(NULL)
      a <- avail(); p <- pool()
      g <- ref_res()$gene_table; sym <- g$symbol[match(input$gene, g$gene_id)]
      gene_lab <- if (is.na(sym)) input$gene else sym
      n_unindexed <- length(setdiff(setdiff(organisms, ref_res()$organism), index$species$organism))
      # one text node per part (textContent stays the plain sentence); the two counts that matter are bold
      tags$p(class = "rc-ortholog-summary", HTML(sprintf(
        "<b>%d</b> of %d species have an ortholog of %s; <b>%d</b> pass the read filter.%s", nrow(a),
        length(setdiff(organisms, ref_res()$organism)), htmltools::htmlEscape(gene_lab), length(intersect(a$organism, p)),
        if (n_unindexed) sprintf(" %d species %s not in the species index.", n_unindexed, if (n_unindexed == 1L) "is" else "are") else "")))
    })

    ref_loci <- reactive({
      req(input$gene)
      ortholog_gene_loci(ref_res(), input$gene, retain())
    })
    observeEvent(ref_loci(), {
      loci <- ref_loci()
      labels <- vapply(loci, function(l) sprintf("%s (%d aa%s)", l$tx_id, nchar(l$protein),
                                                 if (l$primary) ", primary" else ""), character(1))
      want <- isolate(link())$ref_tx
      updateSelectInput(session, "ref_tx", choices = stats::setNames(names(loci), labels),
                        selected = if (!is.null(want) && want %in% names(loci)) want else ortholog_default_isoform(loci))
    })
    ref_locus <- reactive({
      req(input$ref_tx %in% names(ref_loci()))
      ref_loci()[[input$ref_tx]]
    })

    # phase 3 T1: draw on first open and when the gene / isoform changes (no "Plot" press); the button
    # stays for the other inputs. Off: options(RiboCrypt.ortholog_autoplot = FALSE).
    auto_draw <- reactiveVal(0L)
    ref_tx_settled <- shiny::debounce(reactive(input$ref_tx), 400)
    observeEvent(ref_tx_settled(), {
      req(isTRUE(getOption("RiboCrypt.ortholog_autoplot", TRUE)), ref_tx_settled() %in% names(ref_loci()))
      auto_draw(auto_draw() + 1L)
      wanted$plot <- TRUE  # through the "plot when ready" gate (speed_ortholog_ready.R)
    })

    target_res <- reactive({
      targets <- intersect(input$targets, organisms)
      stats::setNames(lapply(targets, ortholog_species_resources, species = species, exps_dir = exps_dir,
                             index = index), targets)
    })
    # Ortholog table product: the collection of the reference organism (when it is the active
    # collection), else options(RiboCrypt.ortholog_table =), else same-symbol matching.
    table_source <- reactive({
      col <- tryCatch(collection(), error = function(e) NULL)
      same <- !is.null(col) && identical(as.character(ORFik::organism(col)), input$ref_organism)
      ortholog_table_source(if (same) rc_collection_dir(col))
    })
    candidates <- reactive({
      lapply(target_res(), ortholog_target_candidates, ref_locus = ref_locus(),
             ref_gene_ids = input$gene, retain_introns = retain(), table_source = table_source())
    })
    output$target_choices <- renderUI({
      cand <- candidates()
      if (!length(cand)) return(NULL)
      items <- lapply(names(cand), function(o) {
        cd <- cand[[o]]
        if (!nrow(cd)) return(helpText(o, ": no ortholog candidate found"))
        labels <- sprintf("%s %s (%d aa, score %.0f, %s)", cd$symbol, cd$tx_id, cd$aa, cd$score, cd$source)
        want <- isolate(link())$tx[[o]]
        selectInput(session$ns(paste0("cand_", make.names(o))), paste(o, "ortholog / isoform"),
                    choices = stats::setNames(cd$tx_id, labels), selected = if (isTRUE(want %in% cd$tx_id)) want else cd$tx_id[1])
      })
      # many species (e.g. after "Add all"): the isoform choices fold away
      tags$details(class = "rc-ortholog-isoforms", open = if (length(cand) <= 3L) NA else NULL,
                   tags$summary(sprintf("Ortholog isoforms (%d species)", length(cand))), tagList(items))
    })
    chosen_targets <- reactive({
      cand <- candidates()
      tx <- vapply(names(cand), function(o) {
        cd <- cand[[o]]
        if (!nrow(cd)) return(NA_character_)
        x <- input[[paste0("cand_", make.names(o))]]
        want <- isolate(link())$tx[[o]]
        if (!is.null(x) && x %in% cd$tx_id) x else if (isTRUE(want %in% cd$tx_id)) want else cd$tx_id[1]
      }, character(1))
      tx[!is.na(tx)]
    })

    view_data <- reactive({
      ref <- ref_locus(); tx <- chosen_targets(); res <- target_res()
      req(length(input$modalities) > 0)
      targets <- lapply(names(tx), function(o) {
        cand <- candidates()[[o]]
        locus <- ortholog_gene_loci(res[[o]], cand[tx_id == tx[[o]]]$gene_id, retain())[[tx[[o]]]]
        list(res = res[[o]], locus = locus)
      })
      ortholog_view_data(ref_res(), ref, targets, input$modalities, flank())
    }) %>%
      bindCache(input$ref_organism, input$ref_tx, chosen_targets(), input$modalities, flank(), retain(),
                ortholog_table_key(table_source())) %>%
      bindEvent(plot_trigger(), ignoreInit = TRUE)

    output$notice <- renderUI({
      msgs <- c(
        if (blocked) "The ortholog view uses pooled merged tracks, which are disabled in authenticated sessions.",
        if (!is.null(subset())) "The ortholog view shows the merged tracks of all libraries per organism; the library subset is not applied.",
        if (is.null(table_source())) "No ortholog table for this reference species: orthologs are matched by gene symbol.",
        if (!requireNamespace("pwalign", quietly = TRUE)) "The ortholog view needs the Bioconductor package 'pwalign'.",
        if (plot_trigger() > 0L && ortholog_reference_only(tryCatch(view_data(), error = function(e) NULL)))
          ortholog_reference_only_text()
      )
      if (length(msgs)) div(class = "alert alert-info", lapply(msgs, p))
    })
    # motif row: built-in motifs of the reference gene + the user's boxes (typing is debounced)
    motif_text <- shiny::debounce(reactive(input$motifs %||% ""), 600)
    custom_motifs <- reactive({
      parsed <- ortholog_motif_parse(motif_text())
      if (length(parsed$bad)) showNotification(paste("Motif lines skipped:", paste(utils::head(parsed$bad, 3), collapse = "; ")),
                                               type = "warning", duration = 5)
      parsed$motifs
    })
    motifs <- reactive({
      d <- view_data()
      loci <- tryCatch(isolate(ref_loci()), error = function(e) NULL)
      ortholog_motifs_resolve(d$ref, custom_motifs(), builtin = !isFALSE(input$known_motifs),
                              other_loci = loci[setdiff(names(loci), d$ref$tx_id)])
    })
    output$motif_note <- renderUI(if (plot_trigger() > 0L) ortholog_motif_note(motifs()))
    plot_obj <- reactive(ortholog_plot(view_data(), frames = isTRUE(input$frames), is_cellphone = is_cellphone,
                                       motifs = motifs()))
    output$plot_ui <- renderUI({
      if (plot_trigger() == 0L) return(rc_empty_state(
        ortholog_empty_text(input$gene, tryCatch(ref_res()$genes, error = function(e) NULL)),
        icon = "code-branch"))
      plotly::plotlyOutput(session$ns("plot"), height = paste0(plot_obj()$height, "px"))
    })
    output$has_view <- reactive(plot_trigger() > 0L)
    outputOptions(output, "has_view", suspendWhenHidden = FALSE)
    output$plot <- rc_render_plotly(plot_obj())
    output$summary <- renderTable({
      a <- view_data()$alignments
      if (!length(a)) return(NULL)
      s <- data.table::rbindlist(lapply(a, `[[`, "summary"))
      s[, `:=`(identity = sprintf("%.0f%%", 100 * identity), ref_coverage = sprintf("%.0f%%", 100 * ref_coverage),
               weak = ifelse(weak, "weak alignment", ""))]
      s
    })
    output$download <- downloadHandler(
      filename = function() paste0("ortholog_view_", input$ref_tx, ".csv"),
      content = function(file) {
        d <- view_data()
        # QA round 3, 16: a view without any other species is labelled as such, not framed as a comparison
        if (ortholog_reference_only(d)) writeLines(paste("#", ortholog_reference_only_text()), file)
        data.table::fwrite(d$tracks, file, append = ortholog_reference_only(d), col.names = TRUE)
      })
    # link audit 2026-12-16 (share gap 4): the drawn comparison is the share link (Copy comparison link); a link's
    # comparison is checked against what was drawn and a difference is reported
    drawn <- reactive(list(ref_organism = input$ref_organism, gene = input$gene, ref_tx = input$ref_tx,
                           targets = as.character(input$targets %||% character(0)), tx = chosen_targets(),
                           modalities = input$modalities, flank = flank(), retain = retain(), frames = isTRUE(input$frames),
                           known_motifs = !isFALSE(input$known_motifs), motifs = input$motifs %||% "",
                           min_rfp = input$min_rfp, only_orthologs = !isFALSE(input$only_orthologs))) %>%
      bindEvent(plot_trigger(), ignoreInit = TRUE)
    observeEvent(drawn(), {
      want <- link()
      req(want)
      link(NULL)
      msg <- ortholog_link_mismatch(want, drawn())
      if (!is.null(msg)) showNotification(msg, type = "warning", duration = 15)
    })
    current_view <- reactive(ortholog_link_request(drawn(), min_rfp_default))
    list(subset_out = reactive(NULL), current_view = current_view)
  })
}

#' Gene id of a view request in a reference gene table (gene id, then symbol; NA when absent)
#' @param ids character, candidate ids / symbols in order of preference (NULL allowed)
#' @param g data.table(gene_id, symbol)
#' @return character(1) gene id or NA
#' @keywords internal
ortholog_request_gene <- function(ids, g) {
  ids <- ids[!is.na(ids) & nzchar(ids)]
  for (x in ids) {
    hit <- g$gene_id[g$gene_id == x | toupper(g$symbol) %in% toupper(x)]
    if (length(hit)) return(hit[1])
  }
  NA_character_
}

#' TRUE when an ortholog view holds only the reference species (no ortholog passed / was chosen; QA round 3, 16)
#' @param d ortholog_view_data() or NULL
#' @keywords internal
ortholog_reference_only <- function(d) {
  !is.null(d) && !length(d$alignments) && length(d$species) <= 1L
}

#' @rdname ortholog_reference_only
#' @keywords internal
ortholog_reference_only_text <- function() {
  "Reference only: no other species is shown (none passes the read filter or none is selected); this is not an ortholog alignment."
}
