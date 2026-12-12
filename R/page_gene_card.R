# Gene atlas card (app v2 phase 3, builder F1; design_features/SPECS.md item 1): one page per gene:
# where and how much it is translated across the public atlas, before any track is opened.
# Data: product gene_by_library (R/gene_by_library.R), sample metadata, QC grades, translon table,
# ortholog table. Summaries over study medians (R/gene_card_data.R); plots R/gene_card_plots.R;
# "Best libraries" tab = R/library_recommender.R. Public collections only.

#' CSS of the gene card (A's tokens with fallbacks; scoped to .rc-gene-page)
#' @keywords internal
gene_card_css <- function() {
  "
  .rc-gene-page { --g-ink: var(--rc-ink, #253f47); --g-muted: var(--rc-muted, #74888a); --g-accent: var(--rc-accent, #218477);
    --g-surface: var(--rc-surface, #f6faf8); --g-border: var(--rc-border, #e2ebe8); --g-radius: var(--rc-radius, 14px);
    color: var(--g-ink); max-width: 1280px; margin: 0 auto; padding: 8px 16px 32px; }
  .rc-gene-page .rc-card { background: #fff; border: 1px solid var(--g-border); border-radius: var(--g-radius);
    box-shadow: 0 6px 24px rgba(30,71,67,.06); padding: 16px 18px; margin-bottom: 14px; min-width: 0; }
  .rc-gene-head { display: flex; flex-wrap: wrap; align-items: flex-end; gap: 10px 18px; }
  .rc-gene-title { margin: 0; font-size: 30px; font-weight: 700; letter-spacing: -.01em; line-height: 1.1; }
  .rc-gene-sub { color: var(--g-muted); font-size: 13px; margin: 4px 0 0; overflow-wrap: anywhere; }
  .rc-gene-sub code { color: var(--g-ink); background: var(--g-surface); padding: 1px 5px; border-radius: 6px; font-size: 12px; }
  .rc-gene-pick { margin-left: auto; min-width: 220px; max-width: 320px; flex: 1 1 220px; }
  .rc-gene-pick .form-group { margin-bottom: 0; }
  .rc-gene-pick label { font-size: 11px; text-transform: uppercase; letter-spacing: .08em; color: var(--g-muted); margin-bottom: 2px; }
  .rc-gene-jump-row { display: flex; flex-wrap: wrap; align-items: flex-end; justify-content: space-between; gap: 8px 12px; }
  .rc-gene-jump-row > .shiny-html-output { flex: 1 1 auto; min-width: 0; }
  .rc-gene-jump-row .rc-export { margin-top: 12px; }
  .rc-gene-jumps, .rc-gene-actions { display: flex; flex-wrap: wrap; gap: 8px; margin-top: 12px; align-items: center; }
  .rc-gene-badge { font-size: 12px; color: var(--g-muted); border: 1px solid var(--g-border); border-radius: 999px; padding: 2px 10px;
    background: var(--g-surface); white-space: nowrap; }
  .rc-gene-badge.live { color: #8a5a00; background: #fff7e6; border-color: #f1dfb8; }
  .rc-gene-tiles { display: grid; grid-template-columns: repeat(auto-fit, minmax(190px, 1fr)); gap: 12px; margin-bottom: 14px; }
  .rc-gene-tile { background: #fff; border: 1px solid var(--g-border); border-radius: var(--g-radius); padding: 14px 16px; min-width: 0; }
  .rc-gene-tile-label { font-size: 11px; text-transform: uppercase; letter-spacing: .08em; color: var(--g-muted); }
  .rc-gene-tile-value { font-size: 26px; font-weight: 700; font-variant-numeric: tabular-nums; line-height: 1.2; margin-top: 2px; overflow-wrap: anywhere; }
  .rc-gene-tile-value small { font-size: 14px; font-weight: 500; color: var(--g-muted); }
  .rc-gene-tile-sub { font-size: 12.5px; color: var(--g-muted); margin-top: 2px; }
  .rc-gene-h { font-size: 16px; font-weight: 650; margin: 0 0 2px; }
  .rc-gene-note { font-size: 12.5px; color: var(--g-muted); margin: 6px 0 0; }
  .rc-gene-controls { display: flex; flex-wrap: wrap; gap: 6px 14px; align-items: flex-end; margin: 6px 0 4px; }
  .rc-gene-controls .form-group { margin-bottom: 0; }
  .rc-gene-page .rc-gene-controls label, .rc-gene-page .rc-gene-controls .control-label { font-size: 12px !important; color: var(--g-muted);
    margin-bottom: 2px; font-weight: 500; }
  .rc-gene-row-head { display: flex; flex-wrap: wrap; gap: 6px 14px; align-items: baseline; justify-content: space-between; }
  .rc-gene-two { display: grid; grid-template-columns: minmax(0, 1fr) minmax(0, 1fr); gap: 14px; }
  @media (max-width: 900px) { .rc-gene-two { grid-template-columns: minmax(0, 1fr); } .rc-gene-title { font-size: 24px; }
    .rc-gene-page { padding: 6px 16px 24px; } .rc-gene-pick { margin-left: 0; max-width: none; } }
  .rc-gene-chip { display: inline-flex; gap: 6px; align-items: center; font-size: 12.5px; border: 1px solid var(--g-border);
    border-radius: 999px; padding: 2px 10px; background: var(--g-surface); margin: 2px 6px 2px 0; }
  .rc-gene-legend { display: flex; flex-wrap: wrap; gap: 4px 14px; font-size: 12.5px; color: var(--g-muted); margin-top: 4px; }
  .rc-gene-legend i { display: inline-block; width: 10px; height: 10px; border-radius: 50%; margin-right: 5px; }
  .rc-gene-table { width: 100%; font-size: 13px; }
  .rc-gene-table th { font-size: 11px; text-transform: uppercase; letter-spacing: .06em; color: var(--g-muted); font-weight: 600;
    border-bottom: 1px solid var(--g-border); padding: 4px 8px 4px 0; white-space: nowrap; }
  .rc-gene-table td { padding: 5px 8px 5px 0; border-bottom: 1px solid var(--g-border); font-variant-numeric: tabular-nums; }
  .rc-gene-table tr:last-child td { border-bottom: 0; }
  .rc-gene-picked { border-left: 3px solid var(--g-accent); background: var(--g-surface); border-radius: 8px; padding: 8px 12px; margin-top: 8px;
    font-size: 13px; display: flex; flex-wrap: wrap; gap: 6px 12px; align-items: center; }
  .rc-gene-page .nav-underline .nav-link { font-weight: 600; }
  .rc-gene-about { margin-top: 8px; }
  .rc-gene-about > summary { cursor: pointer; font-size: 12.5px; color: var(--g-muted); display: inline-flex; gap: 6px; align-items: center; }
  .rc-gene-about > summary:hover { color: var(--g-accent); }
  .rc-gene-page details.rc-gene-settings > summary { cursor: pointer; font-size: 13px; color: var(--g-muted); list-style: none; display: inline-flex;
    gap: 6px; align-items: center; padding: 3px 10px; border: 1px solid var(--g-border); border-radius: 999px; }
  .rc-gene-page details.rc-gene-settings[open] > summary { color: var(--g-accent); border-color: var(--g-accent); }
  .rc-gene-settings-body { margin-top: 8px; padding: 12px; border: 1px solid var(--g-border); border-radius: var(--g-radius); background: #fff; }
  "
}

#' Page settings drawer: Lead A's rc_page_settings() when it exists, else the same markup
#' @keywords internal
gene_card_settings <- function(id, ..., title = "Settings") {
  fn <- get0("rc_page_settings", mode = "function")
  if (!is.null(fn)) return(fn(id, ..., title = title))
  shiny::tags$details(class = "rc-gene-settings", id = id,
    shiny::tags$summary(title = title, shiny::icon("gear"), shiny::tags$span(title)),
    shiny::tags$div(class = "rc-gene-settings-body", ...))
}

#' Gene card UI
#' @param id module id (also the tab value: "gene_card")
#' @param label tab label
#' @param gene_input logical, show the page's own gene box (FALSE once the context bar's gene box
#' writes `v2$gene`)
#' @keywords internal
gene_card_ui <- function(id = "gene_card", label = "Gene", gene_input = TRUE) {
  ns <- shiny::NS(id)
  tags <- shiny::tags
  shiny::tabPanel(label, value = id, icon = shiny::icon("id-card"),
    tags$style(shiny::HTML(gene_card_css())),
    rc_plotly_react_script(),
    if (gene_input) gene_card_prefetch_script(id),
    gene_card_prerender_ui(),
    tags$div(class = "rc-gene-page",
      tags$div(class = "rc-card",
        tags$div(class = "rc-gene-head",
          tags$div(shiny::uiOutput(ns("title"))),
          if (gene_input) tags$div(class = "rc-gene-pick",
            shiny::selectizeInput(ns("gene"), "Gene", choices = NULL, width = "100%",
                                  options = list(placeholder = "Type a gene symbol or id", maxOptions = 50)))),
        tags$div(class = "rc-gene-jump-row", shiny::uiOutput(ns("jumps")), rc_export_ui(ns("export")))),
      shiny::uiOutput(ns("notice")),
      shiny::uiOutput(ns("tiles")),
      bslib::navset_card_underline(id = ns("view"), selected = "expression",
        bslib::nav_panel("Expression", value = "expression", icon = shiny::icon("chart-simple"),
          tags$div(class = "rc-gene-row-head",
            tags$div(tags$h3(class = "rc-gene-h", "Ribosome occupancy of the CDS by tissue | cell line"),
                     tags$p(class = "rc-gene-note", style = "margin-top:0",
                            "One dot = one study (median CPM of its libraries in the group). Box = quartiles over studies, drawn from 3 studies.")),
            gene_card_settings(ns("settings"), title = "Plot settings",
              tags$div(class = "rc-gene-controls",
                shiny::radioButtons(ns("scale"), "CPM axis", c("log10" = "log", "linear" = "linear"), selected = "log", inline = TRUE),
                shiny::selectInput(ns("rows"), "Groups shown", c("Top 30 (>= 3 studies)" = "top", "All with >= 3 studies" = "boxed",
                                                                 "All groups (dots only below 3 studies)" = "all"), selected = "top", width = "260px"),
                shiny::checkboxInput(ns("show_d"), "Include QC grade D libraries", value = FALSE),
                shiny::radioButtons(ns("ratio_region"), "Ratio panel", c("Leader : CDS" = "leaders", "Trailer : CDS" = "trailers"),
                                    selected = "leaders", inline = TRUE)))),
          shiny::uiOutput(ns("chips")),
          shinycssloaders::withSpinner(rc_plotly_react_output(ns("expression")), type = 8, size = 0.5, color = "#218477"),
          shiny::uiOutput(ns("picked")),
          tags$details(class = "rc-gene-about", tags$summary(shiny::icon("circle-info"), "About CPM"),
            tags$p(class = "rc-gene-note", "CPM = P-sites in the CDS of the gene's primary isoform per million gene-level mRNA P-sites of the library (all mappers).",
                 "Ribo-seq CDS counts = mRNA level x translation: this plot cannot separate them (use Global / differential for RNA-matched comparisons).",
                 "CPM compares one gene across libraries; do not rank different genes by it (no length normalisation). Descriptive, no test."))),
        bslib::nav_panel("Best libraries", value = "libraries", icon = shiny::icon("ranking-star"),
          library_recommender_ui(ns("reco")))),
      tags$div(class = "rc-gene-two",
        tags$div(class = "rc-card",
          tags$h3(class = "rc-gene-h", shiny::textOutput(ns("ratio_title"), inline = TRUE)),
          tags$p(class = "rc-gene-note", style = "margin-top:0", shiny::textOutput(ns("ratio_sub"), inline = TRUE)),
          rc_plotly_react_output(ns("ratio")),
          tags$div(class = "rc-gene-legend",
            tags$span(tags$i(style = "background:#0b8f7c"), "elongation inhibitor / none"),
            tags$span(tags$i(style = "background:#d0651f"), "initiation inhibitor (harringtonine, lactimidomycin)")),
          tags$p(class = "rc-gene-note", "Initiation inhibitors raise start-site and leader signal by design, so they are never pooled with cycloheximide or untreated libraries.")),
        tags$div(class = "rc-card",
          tags$h3(class = "rc-gene-h", shiny::textOutput(ns("translon_title"), inline = TRUE)),
          shiny::uiOutput(ns("translons")),
          shiny::uiOutput(ns("orthologs"))))))
}

#' Gene card server
#'
#' @param id module id
#' @param subset reactive rc_subset or NULL: its groups are drawn as extra rows on top of the
#' expression plot (study medians of the selection's groups)
#' @param collection reactive ORFik experiment of the active collection
#' @param metadata sample metadata of the app (data.frame) or a reactive of it
#' @param gene NULL, or a reactive / reactiveVal of the shared gene state: NULL or
#' list(id = app gene value ("ATF4-ENSG00000128272", a gene id or a symbol), label). A reactiveVal
#' is also written when the page's own gene box changes the gene (layout contract item 3).
#' @param browser_options app options (default_gene_meta = gene shown first)
#' @param request reactive rc_view_request or NULL: a request of level "gene_card" with a locus (gene symbol or
#' id) opens that gene (`?level=gene_card&locus=ALB`; `#gene_card?gene=ALB` also works)
#' @return list(subset_out = reactive rc_subset or NULL, view_request = reactive rc_view_request or NULL,
#' gene = reactive gene id, current_view = reactive rc_view_request of the page (share link))
#' @keywords internal
gene_card_server <- function(id = "gene_card", subset = shiny::reactive(NULL), collection = shiny::reactive(NULL), metadata = NULL,
                             gene = NULL, browser_options = c(), request = shiny::reactive(NULL)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    tags <- shiny::tags
    is_phone <- rc_session_is_cellphone(session)
    subset_out <- shiny::reactiveVal(NULL)
    view_request_value <- shiny::reactiveVal(NULL)
    # a nonce makes a repeated identical request (same button twice) a new value
    view_request <- function(r) view_request_value(structure(r, nonce = stats::runif(1)))
    meta <- shiny::reactive(if (shiny::is.reactive(metadata)) metadata() else metadata)

    df <- shiny::reactive(shiny::req(collection()))
    collection_name <- shiny::reactive(ORFik::name(df()))
    public <- shiny::reactive(!grepl("^local", collection_name()))
    organism <- shiny::reactive(as.character(BiocGenerics::organism(df())))
    collection_dir <- shiny::reactive(rc_collection_dir(df()))
    lib_sizes <- shiny::reactive(tryCatch(collection_lib_sizes_cached(collection_lib_sizes_file(df())), error = function(e) NULL))
    genes <- shiny::reactive({
      shiny::req(public(), !is.null(lib_sizes()))
      gene_by_library_gene_index(collection_dir(), df(), lib_sizes())
    })

    # ---- current gene (two-way with the shared gene `v2$gene`) ----
    # On start: a view request of this level (?level=gene_card&locus=ALB) > the link's gene (#gene_card?gene=ALB,
    # ?gene=) > the shared gene > the app default. Afterwards the last change wins: a new request, the shared gene
    # (gene chosen on another page) or the page's own box. Every change made here is written to the shared gene.
    current <- shiny::reactiveVal(NULL)
    url_gene <- shiny::isolate({
      h <- session$clientData$url_hash
      q <- if (is.character(h) && grepl("?", h, fixed = TRUE)) shiny::parseQueryString(sub("^[^?]*\\?", "", h)) else list()
      q$gene %||% shiny::getQueryString(session)$gene
    })
    request_gene <- function() {
      r <- request()
      if (is_rc_view_request(r) && identical(r$level, "gene_card")) r$locus$gene %||% r$locus$id else NULL
    }
    shared_gene <- function() if (shiny::is.reactive(gene)) gene()$id else NULL
    # The card may be built before its tab is first shown (idle prewarm, speed_gene_card.R): the gene is written to
    # the shared state only once the tab has been shown, as when the module was built on the first visit.
    root_input <- session$rootScope()$input
    shown <- shiny::isolate(is.null(root_input$navbarID) || identical(root_input$navbarID, id))
    pending_share <- NULL
    if (!shown) {
      shown_obs <- shiny::observeEvent(root_input$navbarID, {
        if (!identical(root_input$navbarID, id)) return()
        shown <<- TRUE
        shown_obs$destroy()
        if (!is.null(pending_share)) { pending_share <<- NULL; share(current(), genes()) }  # the gene shown now
      }, ignoreInit = FALSE, priority = 10)
    }
    share <- function(gid, g) {
      if (!inherits(gene, "reactiveVal")) return(invisible(NULL))
      if (!shown) { pending_share <<- list(gid = gid, g = g); return(invisible(NULL)) }
      row <- g[match(gid, gene_id)]
      value <- list(id = paste0(row$symbol, "-", row$gene_id), label = row$symbol, input = ns("gene"))
      if (!identical(shiny::isolate(gene())$id, value$id)) gene(value)
    }
    set_current <- function(x, g, write = TRUE) {
      hit <- gene_by_library_resolve(x %||% "", g)
      if (is.null(hit)) return(FALSE)
      if (!identical(hit, shiny::isolate(current()))) current(hit)
      if (write) share(hit, g)
      TRUE
    }
    started <- FALSE
    shiny::observe({
      g <- genes()
      if (started) return()
      started <<- TRUE
      found <- FALSE
      asked <- shiny::isolate(c(request_gene(), url_gene))
      for (candidate in asked) if (!found) found <- set_current(candidate, g)
      for (candidate in c(shiny::isolate(shared_gene()), browser_options[["default_gene_meta"]], browser_options[["default_gene"]], g$gene_id[1]))
        if (!found) found <- set_current(candidate, g)  # also the default gene: the bar chip shows the card's gene
    })
    shiny::observeEvent(request(), {
      x <- request_gene()
      if (started && !is.null(x)) set_current(x, genes())
    }, ignoreInit = TRUE)
    shiny::observeEvent(shared_gene(), {
      if (started) set_current(shared_gene(), genes(), write = FALSE)
    }, ignoreInit = TRUE)
    choice_values <- function(g) stats::setNames(g$gene_id, ifelse(g$symbol == g$gene_id, g$gene_id, paste0(g$symbol, " (", g$gene_id, ")")))
    shiny::observe({
      g <- genes()
      shiny::updateSelectizeInput(session, "gene", choices = choice_values(g), selected = shiny::isolate(current()), server = TRUE)
    })
    shiny::observeEvent(current(), {
      if (!identical(input$gene, current())) {
        g <- genes()
        shiny::updateSelectizeInput(session, "gene", choices = choice_values(g), selected = current(), server = TRUE)
      }
    })
    shiny::observeEvent(input$gene, {
      shiny::req(nzchar(input$gene), !identical(input$gene, current()))
      g <- genes()
      shiny::req(input$gene %in% g$gene_id)
      set_current(input$gene, g)  # the page changed the gene: also written to the shared state (v2$gene)
    }, ignoreInit = TRUE)

    # ---- data ----
    # one memoised computation per (collection, gene, grade D shown) shared by sessions (speed_gene_card.R)
    card <- shiny::reactive({
      shiny::req(current())
      gene_card_gene_data(df(), current(), meta(), lib_sizes(), show_d = isTRUE(input$show_d))
    })
    counts <- shiny::reactive(shiny::req(card()$counts))
    gene_row <- shiny::reactive(attr(shiny::req(counts()), "gene"))
    libs_all <- shiny::reactive(card()$libs_all)
    libs <- shiny::reactive(card()$libs)
    studies <- shiny::reactive(card()$studies)
    group_stats <- shiny::reactive(card()$group_stats)
    stats <- shiny::reactive(card()$stats)
    selection <- shiny::reactive(gene_card_selection(libs(), subset()))
    # cache keys of the rendered outputs (bindCache, app cache shared by sessions): the card (collection, gene,
    # grade-D setting, product, metadata, grades) + the page settings an output uses
    gck <- function() tryCatch(card()$key, error = function(e) NA_character_)
    sel_key <- shiny::reactive(rc_gene_card_subset_key(selection()))
    metrics <- shiny::reactive(tryCatch(global_metrics_load(df()), error = function(e) NULL))

    # ---- header ----
    output$title <- shiny::renderUI({
      if (!public()) return(tags$h2(class = "rc-gene-title", "Not available for this collection"))
      g <- tryCatch(gene_row(), error = function(e) NULL)
      if (is.null(g)) return(tagList(  # no gene yet (or no data for this species): never an empty header card
        tags$h2(class = "rc-gene-title", "Gene"),
        tags$p(class = "rc-gene-sub", "Where and how much a gene is translated across the public libraries. Type a gene symbol or id.")))
      tagList(
        tags$h2(class = "rc-gene-title", g$symbol),
        tags$p(class = "rc-gene-sub", tags$em(organism()), " · ", tags$code(g$gene_id), " · primary isoform ", tags$code(g$tx_name),
               sprintf(" · CDS %s nt · leader %s nt · trailer %s nt", format(g$cds_len, big.mark = ","),
                       format(g$utr5_len, big.mark = ","), format(g$utr3_len, big.mark = ","))))
    }) |> shiny::bindCache(gck(), public())  # speed_gene_card.R: rendered once per card
    output$jumps <- shiny::renderUI({
      shiny::req(public(), gene_row())
      info <- attr(counts(), "rc_product")
      jump <- function(id, label, icon_name, help, primary = FALSE) shiny::actionButton(ns(id), label, icon = shiny::icon(icon_name),
        class = paste("btn btn-sm", if (primary) "btn-primary" else "btn-outline-primary"), title = help)
      tags$div(class = "rc-gene-jumps",
        jump("jump_browser", "Tracks", "chart-line", "Open in Tracks: the track browser at the primary isoform", TRUE),
        jump("jump_megabrowser", "Heatmap", "table-cells", "Open in Heatmap (MegaBrowser): all libraries at this gene, grouped by the active selection"),
        jump("jump_metaloci", "Meta-loci", "align-center", "Meta-loci around start codons (stored TIS set) with the active selection"),
        jump("jump_ortholog", "Ortholog", "code-branch", "This gene next to its orthologs"),
        jump("jump_translons", "Translons", "dna", "Card of the gene's top translon (by ORF score), or the translon table of this species"),
        tags$span(class = paste("rc-gene-badge", if (identical(info$source, "live")) "live"),
                  title = if (identical(info$source, "live")) paste0("Product gene_by_library: ", info$status, " (", info$reason, "). Counts were computed from the collection count table.")
                          else paste("Product gene_by_library, built", info$built_at),
                  if (identical(info$source, "live")) "computed live: product not built" else "precomputed"))
    }) |> shiny::bindCache(gck(), public())  # speed_gene_card.R: rendered once per card
    output$notice <- shiny::renderUI({
      if (!public()) return(rc_empty_state("The gene card shows public collections only. Open the gene in Tracks or Heatmap instead.",
                                           icon = "lock"))
      if (is.null(lib_sizes())) return(rc_empty_state(paste("Expression across libraries is not available for this species yet",
        "(library sizes for CPM have not been computed). Open the gene in Tracks or Heatmap instead."), icon = "chart-simple"))
      NULL
    })

    # ---- tiles ----
    output$tiles <- shiny::renderUI({
      s <- stats()
      tile <- function(label, value, sub) tags$div(class = "rc-gene-tile", tags$div(class = "rc-gene-tile-label", label),
                                                   tags$div(class = "rc-gene-tile-value", value), tags$div(class = "rc-gene-tile-sub", sub))
      big <- function(x) format(x, big.mark = ",")
      tags$div(class = "rc-gene-tiles",
        tile(sprintf("Detected (>= %d P-sites)", as.integer(s$min_count)),
             tagList(big(s$n_detected), tags$small(paste0(" / ", big(s$n_libraries), " libraries"))),
             sprintf("%s of %s studies have a library with the gene", big(s$n_studies_detected), big(s$n_studies))),
        tile("Median CPM (Ribo-seq, CDS)", gene_card_format_cpm(s$median),
             sprintf("median of %s study medians; quartiles %s to %s", big(s$n_studies), gene_card_format_cpm(s$q25), gene_card_format_cpm(s$q75))),
        tile("Specificity (tau)", if (is.na(s$tau)) "n/a" else tagList(sprintf("%.2f", s$tau), tags$small(paste0(" ", gene_tau_label(s$tau)))),
             sprintf("over %d tissue | cell line groups with >= 3 studies; 0 = even, 1 = one group; descriptive", s$n_groups)),
        tile("Highest group", if (is.na(s$top_group)) "n/a" else tags$span(style = "font-size:18px", s$top_group),
             "by the median of its study medians"))
    }) |> shiny::bindCache(gck())  # speed_gene_card.R: rendered once per card
    output$chips <- shiny::renderUI({
      x <- libs_all()
      sel <- selection()
      chip <- function(...) tags$span(class = "rc-gene-chip", ...)
      n_d <- attr(x, "n_grade_d")
      tags$div(
        if (!is.null(sel)) chip(tags$i(style = "display:inline-block;width:10px;height:10px;border-radius:50%;background:#d0651f"),
                                sprintf("Active selection '%s': %d group%s on top", sel$label, nrow(sel$stats), if (nrow(sel$stats) == 1L) "" else "s")),
        if (n_d > 0L) chip(if (isTRUE(input$show_d)) sprintf("QC grade D included (%s libraries)", format(n_d, big.mark = ","))
                           else sprintf("QC grade D hidden (%s libraries; Plot settings)", format(n_d, big.mark = ","))),
        if (attr(x, "n_no_metadata") > 0L) chip(sprintf("%s libraries without curated metadata not shown", format(attr(x, "n_no_metadata"), big.mark = ","))))
    }) |> shiny::bindCache(gck(), sel_key(), isTRUE(input$show_d))  # speed_gene_card.R: rendered once per card

    # ---- expression plot ----
    rows <- shiny::reactive({  # the plot's rows (gene_card_expression_plot() builds them from the same inputs)
      mode <- input$rows %||% "top"
      rc_strip_rows(group_stats(), selection(), max_rows = if (identical(mode, "top")) 30L else 1000L, only_boxes = !identical(mode, "all"))
    })
    # payload built once per card and settings, shared by sessions (speed_gene_card.R)
    output$expression <- rc_render_plotly_payload(
      gene_card_expression_plot(card(), input$scale %||% "log", input$rows %||% "top", selection(), is_phone, ns("expr")))
    picked <- shiny::reactiveVal(NULL)
    shiny::observeEvent(current(), picked(NULL))
    shiny::observeEvent(suppressWarnings(plotly::event_data("plotly_click", source = ns("expr"))), {
      e <- plotly::event_data("plotly_click", source = ns("expr"))
      key <- strsplit(as.character(e$customdata %||% ""), "\t", fixed = TRUE)[[1]]
      shiny::req(length(key) == 3L)
      picked(list(kind = key[1], group = key[2], study = key[3]))
    }, ignoreInit = TRUE)
    picked_runs <- shiny::reactive({
      p <- shiny::req(picked())
      x <- libs()[study == p$study]
      if (identical(p$kind, "selection")) {
        tab <- rc_subset_table(shiny::req(subset()))
        x[Run %in% tab$Run[as.character(tab$group) == p$group]]
      } else x[group == p$group]
    })
    output$picked <- shiny::renderUI({
      p <- picked()
      if (is.null(p)) return(tags$p(class = "rc-gene-note", "Click a dot to use the libraries of that study as the selection."))
      x <- picked_runs()
      tags$div(class = "rc-gene-picked",
        tags$span(tags$strong(p$study), " · ", p$group, sprintf(" · %d librar%s · median CPM %s", nrow(x), if (nrow(x) == 1L) "y" else "ies",
                                                                 gene_card_format_cpm(stats::median(x$cpm)))),
        shiny::actionButton(ns("use_picked"), "Use these libraries as selection", icon = shiny::icon("layer-group"), class = "btn btn-primary btn-sm"),
        shiny::actionButton(ns("study_picked"), "Study", icon = shiny::icon("book"), class = "btn btn-outline-primary btn-sm", title = "Open this study in Data > Studies"))
    })
    shiny::observeEvent(input$use_picked, {
      p <- shiny::req(picked()); x <- picked_runs()
      shiny::req(nrow(x) > 0L)
      label <- sprintf("%s %s", p$study, p$group)
      subset_out(rc_subset(stats::setNames(list(x$Run), label), organism(), source = "manual", label = label,
                           recipe = list(gene_card = list(gene = gene_row()$symbol, study = p$study, group = p$group))))
      shiny::showNotification(sprintf("Selection '%s' (%d libraries) is now active on every level.", label, nrow(x)), type = "message", duration = 4)
    })
    shiny::observeEvent(input$study_picked, view_request(rc_view_request("data", study = shiny::req(picked())$study)))

    # ---- leader / trailer : CDS ----
    ratio <- shiny::reactive(gene_card_ratio_cached(card(), input$ratio_region %||% "leaders"))
    output$ratio_title <- shiny::renderText(if (identical(input$ratio_region, "trailers")) "Trailer : CDS occupancy by inhibitor" else "Leader : CDS occupancy by inhibitor")
    output$ratio_sub <- shiny::renderText({
      r <- ratio()
      if (!is.null(r$message)) return(r$message)
      sprintf("log2 of P-site density (per nt) in the %s over the CDS, per study; %s libraries with >= 30 CDS P-sites.",
              if (identical(input$ratio_region, "trailers")) "trailer" else "leader", format(r$n_libraries, big.mark = ","))
    }) |> shiny::bindCache(gck(), input$ratio_region %||% "leaders")  # speed_gene_card.R: rendered once per card
    output$ratio <- rc_render_plotly_payload(gene_card_ratio_plot(card(), input$ratio_region %||% "leaders", is_phone))

    # ---- translons + orthologs ----
    translons <- shiny::reactive(card()$translons)
    output$translon_title <- shiny::renderText({
      t <- tryCatch(translons(), error = function(e) NULL)  # no gene yet: the plain title, not an empty card
      if (is.null(t)) "Translons in this gene" else sprintf("Translons in this gene (n = %d)", nrow(t))
    })
    output$translons <- shiny::renderUI({
      t <- translons()
      if (is.null(t)) return(tags$p(class = "rc-gene-note", "No translon table for this species."))
      if (!nrow(t)) return(tags$p(class = "rc-gene-note", "No predicted translon in this gene (published ORFik predictions on the merged track of all libraries)."))
      shown <- utils::head(t, 8L)
      # translons without a pep ID are addressed by their coordinates (translon_request_row())
      link <- function(id, coordinates) {
        key <- if (is.na(id) || !nzchar(id)) coordinates else id
        tags$a(href = "#", class = "rc-gene-translon", `data-id` = key, title = paste("Translon card:", coordinates),
               onclick = sprintf("Shiny.setInputValue('%s', {id: this.dataset.id, n: Math.random()}); return false;", ns("translon_click")),
               if (is.na(id) || !nzchar(id)) "open" else id)
      }
      tagList(
        rc_scroll_x(tags$table(class = "rc-gene-table",
          tags$thead(tags$tr(tags$th("Card"), tags$th("Class"), tags$th("Length"), tags$th("ORF score"), tags$th("In frame"), tags$th("P-sites"))),
          tags$tbody(lapply(seq_len(nrow(shown)), function(i) tags$tr(
            tags$td(link(shown$ID[i], shown$coordinates[i])), tags$td(shown$class[i]), tags$td(sprintf("%s aa", format(shown$length_aa[i], big.mark = ","))),
            tags$td(if (is.na(shown$orf_score[i])) "" else sprintf("%.1f", shown$orf_score[i])),
            tags$td(if (is.na(shown$in_frame[i])) "" else sprintf("%.0f %%", 100 * shown$in_frame[i])),
            tags$td(format(round(shown$psites[i]), big.mark = ","))))))),
        tags$p(class = "rc-gene-note", if (nrow(t) > nrow(shown)) sprintf("Top %d of %d by ORF score. ", nrow(shown), nrow(t)),
               "Evidence columns are from the merged track of all libraries; open a card for usage across libraries."))
    }) |> shiny::bindCache(gck())  # speed_gene_card.R: rendered once per card
    shiny::observeEvent(input$translon_click, {
      id <- input$translon_click$id
      shiny::req(is.character(id), nzchar(id))
      view_request(rc_view_request("translons", subset(), translon = id, organism = organism()))
    })
    output$orthologs <- shiny::renderUI({
      g <- gene_row()
      o <- card()$orthologs
      if (is.null(o)) return(NULL)
      tags$div(style = "margin-top:12px", tags$h3(class = "rc-gene-h", "Other species"),
        lapply(seq_len(nrow(o)), function(i) tags$span(class = "rc-gene-chip", tags$em(o$organism[i]), o$gene[i])),
        tags$p(class = "rc-gene-note", "From the collection's ortholog table; the Ortholog button aligns their tracks."))
    }) |> shiny::bindCache(gck())  # speed_gene_card.R: rendered once per card

    # ---- jumps ----
    locus <- function() list(id = gene_row()$tx_name, gene = gene_row()$gene_id)
    shiny::observeEvent(input$jump_browser, view_request(rc_view_request("single_locus", subset(), locus = locus(), target = "browser")))
    shiny::observeEvent(input$jump_megabrowser, view_request(rc_view_request("single_locus", subset(), locus = locus(), target = "megabrowser")))
    shiny::observeEvent(input$jump_metaloci, view_request(rc_view_request("meta_loci", subset(), locus = locus(),
                                                                         locus_set = list(source = "stored", id = "TIS"))))
    shiny::observeEvent(input$jump_ortholog, view_request(rc_view_request("single_locus", subset(),
      locus = list(id = gene_row()$gene_id, gene = gene_row()$gene_id), target = "ortholog")))
    shiny::observeEvent(input$jump_translons, {
      t <- translons()
      view_request(if (!is.null(t) && nrow(t))
        rc_view_request("translons", subset(), translon = if (is.na(t$ID[1]) || !nzchar(t$ID[1])) t$coordinates[1] else t$ID[1], organism = organism())
      else rc_view_request("translons", subset(), organism = organism()))
    })

    # ---- export (rc_export.R): expression figure, study medians behind it, methods text ----
    rc_export_server("export", plot_id = ns("expression"),
      data = shiny::reactive({
        g <- gene_row()
        data.table::data.table(gene = g$symbol, gene_id = g$gene_id, studies()[, .(group, study, n_libraries, median_cpm = signif(value, 5))])
      }),
      provenance = shiny::reactive({
        g <- gene_row()
        rc_export_provenance(page = "Gene", collection = df(), subset = subset(), metadata = meta(),
          n_libraries = nrow(libs()), n_studies = length(unique(libs()$study)),
          sentence = paste0("Ribosome occupancy of the ", g$symbol, " (", g$gene_id, ") coding sequence, primary isoform ", g$tx_name,
                            ", by tissue | cell line: one value per study and group (median over its libraries)",
                            if (isTRUE(input$show_d)) "" else "; libraries with QC grade D excluded", "."),
          normalisation = "CPM (P-sites in the CDS per million gene-level mRNA P-sites of the library, all mappers)",
          request = rc_view_request("gene_card", subset(), locus = g$gene_id))
      }),
      filename = shiny::reactive(paste0("ribocrypt_gene_", gene_row()$symbol)))

    # ---- best libraries ----
    reco <- library_recommender_server("reco", libs = libs_all, gene = gene_row, metrics = metrics, organism = organism)
    # QA2-10: a shared link's Top N (?level=gene_card&tab=libraries&top_n=3); the panel itself is selected by
    # rc_view_request_apply_tab() (rc_view_subtab_inputs(): gene_card-view)
    shiny::observeEvent(request(), {
      r <- request()
      n <- if (is_rc_view_request(r) && identical(r$level, "gene_card")) rc_view_request_setting(r, "top_n")
      n <- suppressWarnings(as.integer(n))
      if (length(n) == 1L && !is.na(n) && n >= 1L) shiny::updateNumericInput(session, "reco-top_n", value = n)
    }, ignoreNULL = TRUE)
    shiny::observeEvent(reco$subset_out(), subset_out(reco$subset_out()), ignoreNULL = TRUE)
    shiny::observeEvent(reco$view_request(), view_request(reco$view_request()), ignoreNULL = TRUE)

    # Built before the first visit (idle prewarm): the card's outputs render once while hidden, so the first click
    # on the tab shows a drawn page; afterwards they are suspended while hidden again (speed_gene_card.R).
    if (!shown) gene_card_render_hidden_once(output, session, card)
    # first screen first: header, tiles and the expression plot are computed and sent before the panels below it
    gene_card_output_priorities(output)
    # a gene highlighted in the gene box's list (mouse or first match) is computed before it is clicked
    shiny::observeEvent(input$prefetch, {
      id <- input$prefetch$id
      g <- genes()
      shiny::req(is.character(id), length(id) == 1L, !identical(id, current()), id %in% g$gene_id)
      gene_card_prefetch(df(), id, meta(), lib_sizes(), show_d = isTRUE(input$show_d), scale = input$scale %||% "log",
                         mode = input$rows %||% "top", subset = subset(), is_phone = is_phone, source = ns("expr"),
                         region = input$ratio_region %||% "leaders")
    }, ignoreInit = TRUE)

    list(subset_out = shiny::reactive(subset_out()), view_request = shiny::reactive(view_request_value()),
         gene = shiny::reactive(current()),
         current_view = shiny::reactive({
           g <- tryCatch(gene_row(), error = function(e) NULL)
           if (is.null(g)) return(NULL)
           # the symbol reads better in a link; the gene id when the symbol is not unique in this species
           unique_symbol <- identical(gene_by_library_lookup(genes())$symbol_n[[toupper(g$symbol)]], 1L)  # = sum(toupper(symbol) == ...) == 1
           rc_view_request("gene_card", subset(), locus = if (unique_symbol) g$symbol else g$gene_id,
                           tab = gene_card_share_tab(input$view), settings = gene_card_share_settings(input$view, input[["reco-top_n"]]))
         }))
  })
}

#' Panel of the gene card a share link names (`tab=`): NULL for the default panel (Expression)
#' @param view character, input$view of the gene card
#' @keywords internal
gene_card_share_tab <- function(view) {
  if (is.character(view) && length(view) == 1L && !is.na(view) && nzchar(view) && view != "expression") view else NULL
}

#' Settings of the gene card a share link carries: Top N of Best libraries when that panel is shown and
#' N is not the default (10)
#' @param view character, input$view; top_n value of the Top N field
#' @return NULL or list(top_n = "<n>")
#' @keywords internal
gene_card_share_settings <- function(view, top_n) {
  if (!identical(view, "libraries")) return(NULL)
  n <- library_recommender_top_n(top_n, .Machine$integer.max)$n
  if (is.na(n) || n == 10L) return(NULL)
  list(top_n = as.character(n))
}
