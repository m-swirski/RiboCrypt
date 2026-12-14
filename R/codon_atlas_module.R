# Codon atlas (app v2 phase 3): page module. Relative codon dwell times of the active collection's organism
# from the canonical per-library atlas (R/codon_atlas_data.R), shown for the shared subset (v2$subset):
# genetic-code grid, synonymous codons, group comparison with study-aware intervals, cross-species agreement,
# position profile, one library against the collection, and a clustered heatmap. No inputs of its own for
# species / collection / subset: those come from the app's shared state.

#' One line saying what the page plots
#' @keywords internal
codon_atlas_what_text <- function() {
  paste("Log2 relative dwell time per codon: P-site density where the codon sits in the ribosome's A, P or E site,",
        "relative to the average sense codon of the same library (0 = average, +1 = twice as long).",
        "Per-library profiled-gene quasi-Poisson model, E / P / A fitted jointly, unique-mapper P-sites;",
        "values are medians over studies.")
}

#' Page styles
#' @keywords internal
codon_atlas_css <- function() {
  shiny::tags$style(shiny::HTML("
.ca-page{max-width:1280px;margin:0 auto;padding:4px 16px 40px;color:var(--rc-ink,#1f1f1d)}
.ca-head h2{font-size:1.5rem;font-weight:650;margin:6px 0 2px;letter-spacing:-0.01em}
.ca-sub{color:var(--rc-muted,#5d5c58);font-size:0.86rem;max-width:920px;margin:0 0 10px;line-height:1.4}
.ca-chips{display:flex;flex-wrap:wrap;gap:6px;margin:0 0 12px}
.ca-status.recalculating{opacity:1!important;position:relative}
.ca-status.recalculating>*{visibility:hidden}
.ca-status.recalculating::after{content:'Updating the library counts for the current selection...';position:absolute;left:0;top:0;font-size:0.82rem;color:var(--rc-muted,#5d5c58)}
.ca-chip{font-size:0.78rem;padding:3px 10px;border-radius:999px;background:#f1f0ed;color:#3b3a37;white-space:nowrap}
.ca-chip b{font-weight:650}
.ca-chip.ca-main{background:#e4eefb;color:#12407a}
.ca-chip.ca-out{background:#fbece5;color:#7a2a0e}
.ca-chip.ca-nofit{background:#f1f0ed;color:#5d5c58;border:1px dashed #b9b7b0}
.ca-chain{align-items:center;margin-bottom:4px}.ca-chain-label{font-size:0.82rem;color:#3b3a37}.ca-arrow{color:#8a8883}
.ca-controls{display:flex;flex-wrap:wrap;gap:8px 20px;align-items:flex-end;margin-bottom:8px}
.ca-controls .form-group{margin-bottom:0}
.ca-controls label.control-label{font-size:0.76rem;color:#5d5c58;font-weight:600;text-transform:uppercase;letter-spacing:0.04em;margin-bottom:2px}
.ca-controls .btn-group .btn{padding:3px 16px;font-size:0.9rem}
.ca-controls .selectize-input,.ca-row .selectize-input{min-height:34px;padding:5px 10px;font-size:0.9rem}
.ca-page .nav-pills{gap:4px;margin:10px 0 12px;border-bottom:1px solid #e7e6e2;padding-bottom:8px;flex-wrap:wrap}
.ca-page .nav-pills .nav-link{padding:4px 12px;font-size:0.9rem;border-radius:999px;color:#3b3a37}
.ca-page .nav-pills .nav-link.active{background:#1f1f1d;color:#fff}
.ca-note{color:var(--rc-muted,#5d5c58);font-size:0.82rem;margin:4px 0 8px;max-width:920px;line-height:1.4}
.ca-design{background:#f6f5f2;border-left:3px solid #2a78d6;padding:8px 12px;font-size:0.86rem;margin:6px 0 10px;max-width:920px}
.ca-row{display:flex;flex-wrap:wrap;gap:8px 20px;align-items:flex-end;margin-bottom:6px}
.ca-row .form-group{margin-bottom:0}
.ca-row .checkbox{margin:0 0 6px}
.ca-page .checkbox label,.ca-page .form-check-label,.ca-page .checkbox span{font-size:0.88rem;color:#3b3a37}
.ca-page .ca-row label.control-label{font-size:0.76rem;color:#5d5c58;font-weight:600;text-transform:uppercase;letter-spacing:0.04em;margin-bottom:2px}
.ca-dl .btn{font-size:0.84rem;border:1px solid #c9c8c3 !important;color:#3b3a37 !important;background:#fff;box-shadow:none;border-radius:8px;padding:5px 12px}
.ca-dl .btn:hover{background:#f1f0ed;color:#1f1f1d}
.ca-controls .shiny-input-container{width:auto}
.ca-split{display:grid;grid-template-columns:minmax(0,5fr) minmax(0,7fr);gap:16px}
.ca-card{display:flex;flex-wrap:wrap;gap:8px;margin:6px 0 10px}
.ca-tile{background:#f6f5f2;border-radius:var(--rc-radius,8px);padding:8px 14px;min-width:120px}
.ca-tile .k{font-size:0.7rem;color:#5d5c58;text-transform:uppercase;letter-spacing:0.04em}
.ca-tile .v{font-size:1.15rem;font-weight:650}
.ca-tile.bad{background:#fbece5}.ca-tile.bad .v{color:#7a2a0e}
.ca-tile.good .v{color:#12407a}
.ca-foot{margin-top:18px;font-size:0.82rem;color:#5d5c58;max-width:920px}
.ca-foot summary{cursor:pointer;color:#3b3a37;font-weight:600}
.ca-grid-narrow{max-width:760px}
.ca-dl{margin-top:10px}
.ca-help{color:var(--rc-accent,#218477);cursor:help;margin-left:2px}
.sa-estimator summary,.ca-howto summary{cursor:pointer;color:#3b3a37;font-weight:600;font-size:0.84rem}
.ca-page .rc-loading-note{margin:14px 0}
.ca-head-row{display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between;gap:6px 12px}
@media (max-width: 760px){
 .ca-page{padding:2px 16px 32px}.ca-split{grid-template-columns:minmax(0,1fr)}
 .ca-head h2{font-size:1.25rem}.ca-controls{gap:8px 12px}
 .ca-page .nav-pills .nav-link{padding:4px 10px;font-size:0.84rem}
}"))
}

#' Codon atlas page: UI
#' @param id module id (also the navbar tab value)
#' @param label tab title
#' @return a tabPanel
#' @keywords internal
codon_atlas_ui <- function(id = "codon_atlas", label = "Codon atlas") {
  ns <- shiny::NS(id)
  views <- shiny::tabsetPanel(
    id = ns("view"), type = "pills",
    shiny::tabPanel("Genetic code", value = "code", icon = shiny::icon("table-cells-large"),
      shiny::div(class = "ca-row", shiny::checkboxInput(ns("all_sites"), "E, P and A sites side by side", TRUE)),
      codon_atlas_ui_output(ns("grid_ui"), "Loading the genetic code grid...")),
    shiny::tabPanel("Synonymous codons", value = "synonymous", icon = shiny::icon("equals"),
      shiny::div(class = "ca-row", shiny::checkboxInput(ns("by_group"), "Subset groups side by side (first four)", TRUE)),
      shiny::div(class = "ca-note", "Dot: median over studies. Thick line: middle half of the studies. Thin line: 5 to 95 % of the studies.",
                 "Codons of one amino acid sit together; differences inside an amino acid are free of amino acid effects."),
      codon_atlas_ui_output(ns("syn_ui"), "Loading the synonymous codons...")),
    shiny::tabPanel("Compare groups", value = "compare", icon = shiny::icon("code-compare"),
      codon_atlas_ui_output(ns("compare_ui"), "Loading the selection groups...")),
    shiny::tabPanel("Species", value = "species", icon = shiny::icon("earth-americas"),
      codon_atlas_ui_output(ns("species_ui"), "Loading the species comparison...")),
    shiny::tabPanel("Positions", value = "positions", icon = shiny::icon("location-dot"),
      shiny::div(class = "ca-note", "A second model per library with the codons at 10 positions upstream to 5 downstream of the A site, fitted jointly.",
                 "Bars: spread of the codon effects at each position, i.e. where codon identity matters. Effects far from E / P / A",
                 "include footprint-end sequence bias of the library protocol, not only dwell."),
      codon_atlas_ui_output(ns("pos_ui"), "Loading the position profile...")),
    shiny::tabPanel("Library", value = "library", icon = shiny::icon("vials"),
      shiny::div(class = "ca-row", shiny::selectizeInput(ns("run"), "Library (Run)", choices = NULL, width = "260px",
                                                         options = list(placeholder = "type a Run accession"))),
      codon_atlas_ui_output(ns("library_ui"), "Loading the library view...")),
    shiny::tabPanel("Heatmap", value = "heatmap", icon = shiny::icon("table-cells"),
      shiny::uiOutput(ns("heat_note")),
      codon_atlas_ui_output(ns("heat_ui"), "Loading the heatmap...")))
  shiny::tabPanel(
    label, value = id, icon = shiny::icon("table-cells-large"), codon_atlas_css(),
    shiny::div(class = "ca-page",
      shiny::div(class = "ca-head",
                 shiny::div(class = "ca-head-row", shiny::h2(codon_atlas_title_output(ns("title"), "Codon atlas")),
                            rc_export_ui(ns("export"))),  # figure, plotted table and methods text of the shown view
                 shiny::p(class = "ca-sub", "Log2 relative dwell time per codon: how long ribosomes wait with the codon in the A, P or E site,",
                          "relative to the average sense codon of the same library (0 = average, +1 = twice as long). ",
                          codon_atlas_help_icon(codon_atlas_what_text()))),
      # QA round 3, 19: the counts of the previous selection are hidden (not greyed) while the new ones are computed
      shiny::uiOutput(ns("status"), class = "ca-status"),
      shiny::div(class = "ca-controls",
        # QA round 3, 02: Positions is one joint model anchored on the A site; the site choice does not apply there
        shiny::conditionalPanel(sprintf("input['%s'] !== 'positions'", ns("view")),
          shinyWidgets::radioGroupButtons(ns("site"), "Ribosome site", choices = c("A", "P", "E"), selected = "A", size = "sm")),
        shiny::selectInput(ns("group"), "Libraries", choices = c(`All selected libraries` = "__all__"), width = "260px"),
        shiny::checkboxInput(ns("elongation_only"), "Elongating ribosomes only (no initiation inhibitors, mito, disome)", TRUE)),
      # QA 2026-12-14 16: which of the controls above govern the open tab (the others are disabled there)
      shiny::uiOutput(ns("controls_scope"), class = "ca-note ca-scope"),
      views,
      shiny::tags$details(class = "ca-foot", shiny::tags$summary("Method and exclusions"),
        shiny::p("Model: for every library, P-site counts per codon position are fitted with a log-linear quasi-Poisson model in which",
                 "each gene has its own level (profiled out), so only the distribution of ribosomes inside genes is used. Genes with at least",
                 "100 CDS P-sites, codons 21 to 10 before the stop, unique mappers. Coefficients sum to zero over the 61 sense codons per",
                 "site: they are relative, a global slow-down is invisible. Standard errors are gene-clustered."),
        shiny::p("Excluded libraries: wrong P-site codon register (register flag table), failed fits (not converged or absurd",
                 "coefficients) and low depth (fewer than 1,000 fitted genes; their coefficient noise is a third of the codon signal).",
                 "They stay visible in the Library view, marked."),
        shiny::p("The study is the unit: libraries of one study share protocol, nuclease and inhibitor, which shape these estimates more",
                 "than most biology. Cycloheximide pre-treatment distorts A-site dwell: compare within a study or within an inhibitor class.",
                 "A codon effect is not a tRNA effect without tRNA data."))))
}

#' Output that shows a loading line until the server first renders it
#'
#' The note is the output's initial content, so a busy server (another page computing) shows
#' "Loading ..." instead of a blank area; Shiny replaces it with the rendered UI or message.
#' @param id namespaced output id
#' @param text character, what is being loaded
#' @keywords internal
codon_atlas_ui_output <- function(id, text = "Loading the plot...") {
  shiny::tagAppendChild(shiny::uiOutput(id), rc_loading_note(text))
}

#' Title output with its static text until the server fills in the organism
#' @keywords internal
codon_atlas_title_output <- function(id, text) shiny::tagAppendChild(shiny::textOutput(id, inline = TRUE), text)

#' Help icon with the text as tooltip (hover / long press)
#' @keywords internal
codon_atlas_help_icon <- function(text) {
  shiny::tags$span(class = "ca-help", title = text, `aria-label` = text, role = "img", tabindex = "0", shiny::icon("circle-info"))
}

#' Plot output with a height that depends on the device
#' @keywords internal
codon_atlas_plot_output <- function(id, height, class = NULL) {
  shiny::div(class = class, shinycssloaders::withSpinner(plotly::plotlyOutput(id, height = paste0(height, "px")), color = "#2a78d6", type = 7,
                                                         size = 0.6))
}

#' Status of a selection: the denominator chain of the species (QA 2026-12-14 17)
#'
#' catalog libraries -> with a dwell fit -> used, then why the others drop out: no fit available (not fitted or
#' unknown), excluded by a QC filter (named) or left out by the elongation toggle.
#' @param counts codon_atlas_denominator_chain() (codon_atlas_selection_counts() also works: no catalog step)
#' @param organism character(1), the species of the chain
#' @param n_groups integer, subset groups
#' @keywords internal
codon_atlas_status_ui <- function(counts, organism, n_groups = 1L) {
  fmt <- function(x) format(as.integer(x), big.mark = ",")
  n <- as.list(counts)
  get <- function(k) if (is.null(n[[k]])) NA_integer_ else n[[k]]
  chip <- function(x, text, class = NULL) shiny::span(class = paste("ca-chip", class), shiny::tags$b(fmt(x)), " ", text)
  step <- function(x, text, class = NULL) shiny::span(class = paste("ca-chip ca-step", class), shiny::tags$b(fmt(x)), " ", text)
  arrow <- shiny::span(class = "ca-arrow", `aria-hidden` = "true", "\u2192")
  catalog <- get("catalog")
  qc <- c(`P-site register flag` = n$register, `low depth` = n$low_depth, `failed fit` = n$fit)
  qc <- qc[qc > 0]
  shiny::tagList(
    shiny::div(class = "ca-chips ca-chain", role = "group", `aria-label` = paste("Library counts of", organism),
      shiny::span(class = "ca-chain-label", shiny::tags$i(organism), ":"),
      if (!is.na(catalog)) shiny::tagList(step(catalog, if (is.na(n$selected)) "libraries in the collection" else "libraries in the subset"), arrow),
      step(n$fitted, "with a dwell fit"), arrow,
      step(n$used, sprintf("used, from %s studies", fmt(n$studies)), "ca-main"),
      if (n_groups > 1L) chip(n_groups, "subset groups")),
    shiny::div(class = "ca-chips ca-chain-out",
      if (isTRUE(get("no_fit") > 0)) chip(get("no_fit"), "no fit available (not fitted or unknown)", "ca-nofit")
      else if (is.na(get("no_fit")) && !is.na(n$selected) && n$selected > n$fitted) chip(n$selected - n$fitted, "of the subset without a dwell fit", "ca-nofit"),
      if (length(qc)) shiny::span(class = "ca-chip ca-out", "excluded by QC: ",
                                  lapply(seq_along(qc), function(i) shiny::tagList(if (i > 1L) ", ", shiny::tags$b(fmt(qc[[i]])), " ", names(qc)[i]))),
      if (n$not_elongation > 0) chip(n$not_elongation, "left out: not elongating ribosomes"),
      if (isTRUE(get("outside") > 0)) chip(get("outside"), "fits of libraries outside the collection (not counted above)")))
}

#' Codon atlas page: server
#'
#' @param id module id
#' @param subset reactive, rc_subset or NULL (all libraries, one group)
#' @param collection reactive, ORFik experiment of the active collection (gives the organism)
#' @param metadata data.frame or reactive (Run, BioProject, ...; used only by the fallback reader)
#' @param request reactive rc_view_request or NULL: level "codon_atlas" with `run` opens the Library view
#' @param browser_options unused (module contract)
#' @return list(current_view = reactive rc_view_request)
#' @keywords internal
codon_atlas_server <- function(id = "codon_atlas", subset = shiny::reactive(NULL), collection, metadata = NULL,
                               request = shiny::reactive(NULL), browser_options = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    is_phone <- rc_session_is_cellphone(session)
    meta <- shiny::reactive(if (shiny::is.reactive(metadata)) metadata() else metadata)
    organism <- shiny::reactive({
      shiny::req(collection())
      as.character(BiocGenerics::organism(collection()))
    })
    atlas <- shiny::reactive({
      codon_atlas_load(organism(), rc_collection_dir(collection()), ORFik::name(collection()), meta())
    })
    output$title <- shiny::renderText(paste0("Codon atlas", if (!is.null(collection())) paste0(" · ", organism()) else ""))
    have <- shiny::reactive({
      a <- atlas()
      shiny::validate(shiny::need(!is.null(a), "No codon dwell atlas for this organism."))
      a
    })
    site <- shiny::reactive(if (isTRUE(input$site %in% c("A", "P", "E"))) input$site else "A")
    selection <- shiny::reactive(codon_atlas_selection(have(), subset(), isTRUE(input$elongation_only)))
    groups <- shiny::reactive(levels(droplevels(selection()[used == TRUE]$group)))
    shiny::observeEvent(groups(), {
      g <- groups()
      choices <- c(`All selected libraries` = "__all__", if (length(g) > 1L) stats::setNames(g, g))
      shiny::updateSelectInput(session, "group", choices = choices,
                               selected = if (isTRUE(input$group %in% choices)) input$group else "__all__")
    })
    if (is_phone) shiny::updateCheckboxInput(session, "all_sites", value = FALSE)
    runs_of <- function(grp = input$group) codon_atlas_runs_of(selection(), grp)
    output$status <- shiny::renderUI({
      if (is.null(collection())) return(NULL)
      if (is.null(atlas())) {
        return(shiny::tagList(
          rc_empty_state(paste0("No codon dwell times for ", organism(), " yet. Choose another species on Home."), icon = "table-cells-large"),
          shiny::tags$details(class = "ca-foot", shiny::tags$summary("For administrators"),
            "Point options(RiboCrypt.codon_atlas = <directory>) at the codon atlas product or build it into",
            "<collection>/app_products/ (codon_atlas_*.fst).")))
      }
      shiny::tagList(
        codon_atlas_status_ui(chain_counts(), organism(), length(groups())),
        if (identical(atlas()$source, "long")) shiny::div(class = "ca-note", "Reading the long coefficient table (no compact product):",
                                                          "depth filter, positions and species views are not available."))
    })
    # QA 2026-12-14 17: catalog = the subset's Runs, else the collection's (the CSV header's "libraries" line)
    catalog_runs <- shiny::reactive({
      if (!is.null(subset())) return(unique(unlist(subset()$groups)))
      tryCatch(qc_collection_runs(collection())$Run, error = function(e) NULL)
    })
    chain_counts <- shiny::reactive({
      n_sub <- if (is.null(subset())) NA_integer_ else length(unique(unlist(subset()$groups)))
      codon_atlas_denominator_chain(selection(), catalog_runs(), n_sub)
    })
    need_runs <- function(runs) shiny::validate(shiny::need(length(runs) > 0, "No usable library in this selection."))

    # Genetic code
    grid_sites <- shiny::reactive(if (isTRUE(input$all_sites)) c("E", "P", "A") else site())
    output$grid_ui <- shiny::renderUI({
      n <- length(grid_sites())
      h <- if (is_phone) 620 * n else if (n == 1L) 640 else 780
      codon_atlas_plot_output(ns("grid"), h, class = if (n == 1L && !is_phone) "ca-grid-narrow")
    })
    code_summaries <- shiny::reactive({
      runs <- runs_of(); need_runs(runs)
      stats::setNames(lapply(grid_sites(), function(s) codon_atlas_summary(have(), runs, s)), grid_sites())
    })
    output$grid <- rc_render_plotly(codon_atlas_grid_plot(code_summaries(), have()$code, is_phone))

    # Synonymous codons
    syn_summaries <- shiny::reactive({
      g <- groups()
      if (isTRUE(input$by_group) && length(g) > 1L && identical(input$group, "__all__")) {
        g <- utils::head(g, 4L)
        return(stats::setNames(lapply(g, function(x) codon_atlas_summary(have(), runs_of(x), site())), g))
      }
      runs <- runs_of(); need_runs(runs)
      label <- if (identical(input$group, "__all__")) "All selected libraries" else input$group
      stats::setNames(list(codon_atlas_summary(have(), runs, site())), label)
    })
    output$syn_ui <- shiny::renderUI(codon_atlas_plot_output(ns("syn"), if (is_phone) 1350 else 520))
    group_colours <- shiny::reactive(rc_subset_group_colours(subset()))  # the Select page's group colours
    output$syn <- rc_render_plotly(codon_atlas_synonymous_plot(syn_summaries(), site(), have()$code, is_phone, group_colours()))

    # Compare groups
    output$compare_ui <- shiny::renderUI({
      g <- groups()
      if (length(g) < 2L) {
        return(rc_empty_state(paste("Comparisons need a selection with at least two groups that have usable libraries:",
                                    "build one in Select (for example split by INHIBITOR, CONDITION or TISSUE)."), icon = "object-group"))
      }
      keep <- function(x, default) if (isTRUE(x %in% g)) x else default
      shiny::tagList(
        shiny::div(class = "ca-row",
          shiny::selectInput(ns("ref"), "Reference group", choices = g, selected = keep(shiny::isolate(input$ref), g[1]), width = "240px"),
          shiny::selectInput(ns("cmp"), "Comparison group", choices = g, selected = keep(shiny::isolate(input$cmp), g[2]), width = "240px")),
        shiny::uiOutput(ns("design")),
        codon_atlas_plot_output(ns("compare_plot"), if (is_phone) 1250 else 440),
        shiny::tags$h5("Difference at the E, P and A sites", style = "margin-top:14px;font-size:1rem"),
        codon_atlas_plot_output(ns("compare_grid"), if (is_phone) 1860 else 780),
        rc_table_output(ns("compare_table")))
    })
    comparison <- shiny::reactive({
      g <- groups()
      shiny::req(length(g) >= 2L, input$ref %in% g, input$cmp %in% g)
      shiny::validate(shiny::need(input$ref != input$cmp, "Choose two different groups."))
      codon_atlas_compare(have(), selection()[used == TRUE], input$ref, input$cmp)
    })
    output$design <- shiny::renderUI(shiny::div(class = "ca-design", codon_atlas_design_text(comparison()),
      " Values are differences of relative dwell: a codon changes relative to the other codons."))
    output$compare_plot <- rc_render_plotly(codon_atlas_compare_plot(comparison(), site(), input$ref, input$cmp, is_phone))
    output$compare_grid <- rc_render_plotly({
      res <- comparison()
      s <- stats::setNames(lapply(c("E", "P", "A"), function(x) res[as.character(res$site) == x]), c("E", "P", "A"))
      codon_atlas_grid_plot(s, have()$code, is_phone, value_label = "log2 dwell difference", column = "difference")
    })
    compare_table <- shiny::reactive({
      d <- data.table::copy(comparison())
      d[, .(site, codon = label, aa, difference = round(difference, 3), lo = round(lo, 3), hi = round(hi, 3),
            p_value = signif(p_value, 2), fdr = signif(fdr, 2), flag = ifelse(flag, "yes", ""))][order(fdr, -abs(difference))]
    })
    output$compare_table <- rc_render_table(rc_table(compare_table(), digits = NULL, page_length = 10L,
      colnames = c("Site", "Codon", "Amino acid", "Difference (log2)", "95 % low", "95 % high", "P", "FDR", "FDR < 5 %")))

    # Species
    cons <- shiny::reactive(codon_atlas_consensus(have()$dir))
    org_key <- shiny::reactive(codon_atlas_org_key(organism()))
    species_cor <- shiny::reactive({
      shiny::req(cons())
      codon_atlas_species_cor(cons(), org_key(), site())
    })
    output$species_ui <- shiny::renderUI({
      if (is.null(cons()) || is.null(shiny::isolate(species_cor())) || !nrow(shiny::isolate(species_cor()))) {
        return(rc_empty_state("The cross-species comparison is not available yet.", icon = "earth-americas"))
      }
      ct <- shiny::isolate(species_cor())
      ch <- stats::setNames(ct$organism, ct$label)
      default <- intersect(c("mus_musculus", "homo_sapiens", "saccharomyces_cerevisiae"), ct$organism)
      # QA 2026-12-14 01: the comparator of a link / CSV "# view" URL wins over the default
      wanted <- shiny::isolate(pending_other())
      if (isTRUE(wanted %in% ct$organism)) default <- wanted
      shiny::tagList(
        shiny::div(class = "ca-note", "Collection-wide values of each organism (median over studies of elongation libraries passing the filters;",
                   "the subset is not applied here). Correlations are over the 61 sense codons, so they are descriptive:",
                   "hollow dots are organisms with fewer than three studies."),
        shiny::div(class = "ca-row", shiny::selectInput(ns("other"), "Compare with", choices = ch[order(names(ch))],
                                                        selected = if (length(default)) default[1] else ct$organism[1], width = "280px"),
                   # QA 2026-12-14 16: the two plotted cohorts (same numbers as the CSV header)
                   shiny::uiOutput(ns("species_cohorts"))),
        shiny::div(class = "ca-split",
          codon_atlas_plot_output(ns("species_rank"), max(260, 40 + 20 * nrow(ct))),
          codon_atlas_plot_output(ns("species_scatter"), if (is_phone) 380 else 560)))
    })
    # QA 2026-12-14 01: comparator of a link / CSV "# view" URL, kept until the selector shows it (the selector may be
    # rendered before or after the request arrives); an organism without a consensus is dropped
    pending_other <- shiny::reactiveVal(NULL)
    shiny::observe({
      want <- pending_other(); have <- input$other
      if (is.null(want) || is.null(have)) return()
      if (identical(want, have)) return(pending_other(NULL))
      ct <- tryCatch(shiny::isolate(species_cor()), error = function(e) NULL)
      if (!isTRUE(want %in% ct$organism)) return(pending_other(NULL))
      shiny::updateSelectInput(session, "other", selected = want)
    })
    output$species_cohorts <- shiny::renderUI({
      shiny::req(cons(), input$other)
      codon_atlas_species_cohorts_ui(codon_atlas_species_cohorts(cons(), c(org_key(), input$other), site()))
    })
    # QA 2026-12-14 16: controls that do not govern the open tab are disabled there (and enabled again elsewhere)
    controls_scope <- shiny::reactive(codon_atlas_controls_scope(input$view %||% "code"))
    shiny::observeEvent(controls_scope(), {
      off <- controls_scope()$disabled
      for (id in c("group", "elongation_only")) shinyjs::toggleState(id, condition = !id %in% off)
    })
    output$controls_scope <- shiny::renderUI({
      note <- controls_scope()$note
      if (nzchar(note)) shiny::tagList(shiny::icon("circle-info"), " ", note)
    })
    output$species_rank <- rc_render_plotly(codon_atlas_species_rank_plot(species_cor(), input$other, is_phone, source = ns("species")))
    species_click <- shiny::reactive(suppressWarnings(plotly::event_data("plotly_click", source = ns("species"))))
    shiny::observeEvent(species_click(), {
      e <- species_click()
      org <- as.character(unlist(e$customdata))
      if (length(org) == 1L && !is.na(org)) shiny::updateSelectInput(session, "other", selected = org)
    })
    output$species_scatter <- rc_render_plotly({
      shiny::req(cons(), input$other)
      codon_atlas_species_scatter(cons(), org_key(), input$other, site(), have()$code, is_phone)
    })

    # Positions
    positions <- shiny::reactive({
      a <- have()
      s <- selection()[used == TRUE]
      # all usable elongation libraries of the collection: the stored consensus is the same summary
      whole <- is.null(subset()) && identical(input$group, "__all__") && isTRUE(input$elongation_only)
      if (whole && !is.null(cons())) {
        z <- codon_atlas_position_consensus(cons(), org_key())
        if (!is.null(z)) return(z)
      }
      pos <- codon_atlas_read_positions(a$dir, organism())
      if (!identical(input$group, "__all__") && isTRUE(input$group %in% s$group)) s <- s[s$group == input$group]
      z <- codon_atlas_position_matrix(pos, s$Run, s$study)
      if (is.null(z) && !is.null(cons())) z <- codon_atlas_position_consensus(cons(), org_key())
      shiny::validate(shiny::need(!is.null(z), "The wide-window coefficients are not available for this organism."))
      z
    })
    output$pos_ui <- shiny::renderUI(codon_atlas_plot_output(ns("pos"), if (is_phone) 980 else 900,
                                                             class = if (!is_phone) "ca-grid-narrow"))
    output$pos <- rc_render_plotly(codon_atlas_position_plot(positions(), have()$code, is_phone))

    # Library
    shiny::observeEvent(atlas(), {
      a <- atlas(); if (is.null(a)) return()
      shiny::updateSelectizeInput(session, "run", choices = a$libs$Run, server = TRUE,
                                  selected = shiny::isolate(pending_run()) %||% character())
    })
    pending_run <- shiny::reactiveVal(NULL)
    # QA-19: site= and tab= (view) of a link or of the CSV's "# view" URL
    shiny::observeEvent(request(), {
      r <- request()
      if (!is_rc_view_request(r) || !identical(r$level, "codon_atlas")) return()
      site <- rc_view_request_setting(r, "site")
      if (isTRUE(site %in% c("A", "P", "E"))) shinyWidgets::updateRadioGroupButtons(session, "site", selected = site)
      if (!is.null(r$tab) && is.null(r$run)) shiny::updateTabsetPanel(session, "view", selected = r$tab)
      other <- rc_view_request_setting(r, "other_species")
      if (!is.null(other)) pending_other(other)  # applied by the Species selector (render or update), see above
    })
    shiny::observe({
      r <- request()
      if (!is_rc_view_request(r) || !identical(r$level, "codon_atlas") || is.null(r$run)) return()
      pending_run(r$run)
      a <- atlas()
      if (!is.null(a)) shiny::updateSelectizeInput(session, "run", choices = a$libs$Run, server = TRUE, selected = r$run)
      shiny::updateTabsetPanel(session, "view", selected = "library")
    })
    library_data <- shiny::reactive({
      shiny::req(input$run)
      a <- have()
      shiny::validate(shiny::need(input$run %in% a$libs$Run, "This library has no codon dwell fit (too few genes with 100 CDS P-sites, or not processed)."))
      codon_atlas_library(a, input$run, site())
    })
    output$library_ui <- shiny::renderUI({
      if (!isTruthy(input$run)) return(shiny::div(class = "ca-note", "Choose a library to see it against the collection."))
      shiny::tagList(shiny::uiOutput(ns("library_card")), codon_atlas_plot_output(ns("library_plot"), if (is_phone) 1380 else 520))
    })
    output$library_card <- shiny::renderUI({
      lib <- library_data()
      l <- have()$libs[Run == input$run]
      tile <- function(k, v, class = NULL) shiny::div(class = paste("ca-tile", class), shiny::div(class = "k", k), shiny::div(class = "v", v))
      q <- c(ok = "Used", register = "Excluded: P-site register flag", fit = "Excluded: failed fit", low_depth = "Excluded: low depth")[[l$quality]]
      num <- function(x) if (is.na(x)) "n/a" else format(x, big.mark = ",")
      rq <- attr(lib, "r_quantile")
      shiny::tagList(
        shiny::div(class = "ca-card",
          tile("Status", q, if (l$quality == "ok") "good" else "bad"),
          tile("Study", l$study),
          tile("Fitted genes", num(l$genes)),
          tile("CDS P-sites (unique)", num(l$cds_psites)),
          tile("Held-out deviance explained", if (is.na(l$heldout_EPA)) "n/a" else sprintf("%.1f %%", 100 * l$heldout_EPA)),
          tile("r with collection median", sprintf("%.2f", attr(lib, "r"))),
          tile("Register test", c(ok = "passed", bad = "failed", untested = "not tested")[[l$register]], if (l$register == "bad") "bad"),
          if (!isTRUE(l$elongation)) tile("Ribosomes", paste("not elongation:", paste(c(l$inhibitor, l$fraction)[nzchar(c(l$inhibitor, l$fraction))], collapse = " ")), "bad")),
        shiny::div(class = "ca-note", sprintf("Blue: this library with 95 %% intervals (gene-clustered SE). Grey: reference libraries of the collection. %s",
          if (is.na(rq)) "" else sprintf("Its profile agrees with the collection median better than %.0f %% of the reference libraries.", 100 * rq))))
    })
    output$library_plot <- rc_render_plotly(codon_atlas_library_plot(library_data(), input$run, site(), have()$code, is_phone))

    # Heatmap
    heat <- shiny::reactive({
      s <- selection()
      if (!identical(input$group, "__all__") && isTRUE(input$group %in% s$group)) s <- s[s$group == input$group]
      hm <- codon_atlas_heatmap_matrix(have(), s, site())
      shiny::validate(shiny::need(!is.null(hm), "No usable library in this selection."))
      hm
    })
    output$heat_note <- shiny::renderUI({
      hm <- heat()
      shiny::div(class = "ca-note", if (hm$unit == "study")
        sprintf("More than 300 libraries: one row per study and group (median of its libraries, number in brackets on hover); %d rows.", nrow(hm$z))
        else sprintf("One row per library; %d rows.", nrow(hm$z)),
        "Rows are ordered inside each group by hierarchical clustering (average linkage, 1 - Pearson correlation of the codon profiles).")
    })
    output$heat_ui <- shiny::renderUI({
      n <- nrow(heat()$z)
      codon_atlas_plot_output(ns("heat"), min(max(320, 90 + n * if (n <= 50) 14 else 3), 1100))
    })
    output$heat <- rc_render_plotly(codon_atlas_heatmap_plot(heat(), is_phone, group_colours()))

    # Download of the table behind the shown view
    shown_table <- shiny::reactive({
      long <- function(l, name) data.table::rbindlist(lapply(names(l), function(n) data.table::data.table(x = n, l[[n]])) ) |>
        data.table::setnames("x", name)
      switch(input$view %||% "code",
        code = long(code_summaries(), "site"),
        synonymous = data.table::data.table(site = site(), long(syn_summaries(), "group")),
        compare = data.table::data.table(reference = input$ref, comparison = input$cmp, design = attr(comparison(), "design"), comparison()),
        species = {
          x <- cons(); o <- codon_atlas_sites()[[site()]]
          x[x$window == "EPA" & x$offset == o & x$organism %in% c(org_key(), input$other),
            .(organism, site = site(), codon, log2_relative_dwell = round(beta / log(2), 4), q25 = round(q25 / log(2), 4),
              q75 = round(q75 / log(2), 4), n_studies, n_libs)]
        },
        positions = {
          z <- positions()
          data.table::data.table(codon = rep(rownames(z), ncol(z)), position = rep(as.integer(colnames(z)), each = nrow(z)),
                                 log2_relative_dwell = round(as.numeric(z), 4))
        },
        library = data.table::data.table(Run = input$run, site = site(), library_data()),
        heatmap = {
          hm <- heat()
          data.table::data.table(hm$rows, round(hm$z, 4))
        })
    })
    output$download <- shiny::downloadHandler(
      filename = function() paste0(codon_atlas_export_filename(organism(), input$view %||% "code", site()), ".csv"),
      content = function(file) {
        d <- shown_table()
        num <- vapply(d, is.double, logical(1))
        for (j in names(d)[num]) data.table::set(d, j = j, value = signif(d[[j]], 5))
        data.table::fwrite(d, file)
      })

    current_view <- shiny::reactive({
      run <- if (identical(input$view, "library") && isTruthy(input$run)) input$run
      rc_view_request("codon_atlas", subset(), run = run,
                      settings = if (!identical(input$view, "positions"))
                        codon_atlas_share_settings(site(), other = if (identical(input$view, "species")) input$other),
                      tab = if (is.null(run) && isTruthy(input$view) && !identical(input$view, "code")) input$view)
    })
    # Export menu (rc_export.R): the figure of the shown view, its table and a methods text
    view_plots <- c(code = "grid", synonymous = "syn", compare = "compare_plot", species = "species_rank", positions = "pos",
                    library = "library_plot", heatmap = "heat")
    rc_export_server("export", plot_id = shiny::reactive(ns(view_plots[[input$view %||% "code"]])),
      data = shiny::reactive({
        d <- data.table::copy(shown_table())
        for (j in names(d)[vapply(d, is.double, logical(1))]) data.table::set(d, j = j, value = signif(d[[j]], 5))
        d
      }),
      provenance = shiny::reactive({
        view <- input$view %||% "code"
        rc_export_provenance(page = "Codon atlas", collection = collection(), subset = subset(), metadata = meta(),
          sentence = codon_atlas_export_sentence(view, site()),
          extra = if (identical(view, "species")) codon_atlas_species_export_counts(cons(), c(org_key(), input$other), site()) else
            codon_atlas_export_counts(chain_counts(), isTRUE(input$elongation_only),
                                      group = if (!identical(input$group, "__all__")) input$group),
          normalisation = "log2 relative dwell (0 = mean of the sense codons)", request = current_view())
      }),
      available = shiny::reactive(codon_atlas_export_available(input$view %||% "code", length(groups()))),
      filename = shiny::reactive(codon_atlas_export_filename(organism(), input$view %||% "code", site())))

    list(current_view = current_view, shown_table = shown_table)
  })
}

#' Runs of one selection group among the used libraries of the codon atlas
#'
#' The argument is not called `group`: inside `[.data.table` a variable named like the column compares the
#' column with itself and every library is returned (integration fix, phase 3).
#' @param selection data.table with Run, group, used (codon_atlas_selection())
#' @param grp character(1) group name, NULL or "__all__" for all used libraries
#' @return character Runs
#' @keywords internal
codon_atlas_runs_of <- function(selection, grp = NULL) {
  s <- selection[selection$used == TRUE, ]
  if (!is.null(grp) && !identical(grp, "__all__") && grp %in% s$group) s <- s[as.character(s$group) == grp, ]
  s$Run
}

#' Share-link settings of the Codon atlas: ribosome site (QA-19: the CSV's "# view" URL names the site) and the
#' Species tab's comparator organism (QA 2026-12-14 01: the link and the CSV "# view" URL dropped it)
#' @param site "A", "P" or "E"
#' @param other NULL or organism key of the Species "Compare with" selector
#' @keywords internal
codon_atlas_share_settings <- function(site, other = NULL) {
  out <- if (is.character(site) && length(site) == 1L && site %in% c("A", "P", "E")) list(site = site) else list()
  if (is.character(other) && length(other) == 1L && !is.na(other) && nzchar(other)) out$other_species <- other
  out
}

#' Provenance lines of the Species export: the two plotted cohorts (QA 2026-12-14 02)
#'
#' The Species view plots stored collection-wide consensus values (elongation libraries passing the filters, the
#' subset and the page's elongation toggle not applied), so the CSV header names the libraries and studies of each
#' plotted organism, not the totals of the page's own selection.
#' @param cons codon_atlas_consensus() table (organism, window, offset, n_studies, n_libs, ...)
#' @param organisms character, organism keys plotted (this collection's, then the comparator)
#' @param site "A", "P" or "E"
#' @return named character, extra provenance lines
#' @keywords internal
codon_atlas_species_export_counts <- function(cons, organisms, site) {
  fmt <- function(x) format(as.integer(x), big.mark = ",", trim = TRUE)
  rng <- function(x) { x <- unique(stats::na.omit(x)); if (!length(x)) "n/a" else if (length(x) == 1L) fmt(x) else
    paste0(fmt(min(x)), "-", fmt(max(x))) }
  o <- codon_atlas_sites()[[site]]
  organisms <- unique(organisms[!is.na(organisms) & nzchar(organisms)])
  x <- if (is.null(cons)) NULL else cons[cons$window == "EPA" & cons$offset == o & cons$organism %in% organisms]
  lines <- unlist(lapply(organisms, function(org) {
    r <- if (is.null(x)) x else x[x$organism == org]
    stats::setNames(c(if (is.null(r) || !nrow(r)) "n/a" else rng(r$n_libs), if (is.null(r) || !nrow(r)) "n/a" else rng(r$n_studies)),
                    paste0(org, c("_libraries_in_model", "_studies_in_model")))
  }))
  c(species_compared = paste(organisms, collapse = " vs "), lines,
    eligibility = paste("collection-wide stored consensus per organism: elongating ribosomes only (no initiation inhibitors,",
                        "mito, disome), register test passed, fit converged; median over studies; the subset and the",
                        "page's elongation toggle are not applied"))
}

#' Plotted cohorts of the Species view per organism (QA 2026-12-14 16)
#'
#' Same numbers as the CSV header (codon_atlas_species_export_counts()), shown beside "Compare with".
#' @inheritParams codon_atlas_species_export_counts
#' @return data.table(organism, label, libraries, studies) (formatted character counts, "n/a" when missing)
#' @keywords internal
codon_atlas_species_cohorts <- function(cons, organisms, site) {
  ex <- codon_atlas_species_export_counts(cons, organisms, site)
  organisms <- unique(organisms[!is.na(organisms) & nzchar(organisms)])
  lab <- sub("^(.)", "\\U\\1", gsub("_", " ", organisms), perl = TRUE)
  data.table::data.table(organism = organisms, label = lab,
                         libraries = unname(ex[paste0(organisms, "_libraries_in_model")]),
                         studies = unname(ex[paste0(organisms, "_studies_in_model")]))
}

#' @rdname codon_atlas_species_cohorts
#' @param cohorts codon_atlas_species_cohorts()
#' @keywords internal
codon_atlas_species_cohorts_ui <- function(cohorts) {
  shiny::div(class = "ca-chips ca-cohorts", `aria-label` = "Libraries and studies of the plotted cohorts",
    shiny::span(class = "ca-note", style = "margin:0", "Plotted cohorts (stored, elongating ribosomes):"),
    lapply(seq_len(nrow(cohorts)), function(i) shiny::span(class = paste("ca-chip", if (i == 1L) "ca-main"),
      shiny::tags$i(cohorts$label[i]), ": ", shiny::tags$b(cohorts$libraries[i]), " libraries from ",
      shiny::tags$b(cohorts$studies[i]), " studies")))
}

#' Which page controls govern a Codon atlas tab (QA 2026-12-14 16)
#'
#' The Species tab plots stored collection-wide consensus values: the Libraries group and the elongation toggle do not
#' apply there (only the site does), so they are disabled with a note. Positions hides the site selector itself.
#' @param view character(1), tab value
#' @return list(disabled = control ids to disable, note = character(1), "" when all controls apply)
#' @keywords internal
codon_atlas_controls_scope <- function(view) {
  if (identical(view, "species")) {
    return(list(disabled = c("group", "elongation_only"),
                note = paste("Species: only the ribosome site applies. Libraries and the elongation toggle are disabled here;",
                             "each organism uses its stored collection-wide cohort of elongating ribosomes (counts beside Compare with).")))
  }
  list(disabled = character(), note = "")
}

#' Export texts of the Codon atlas (QA round 3, 02 / 03 / 06 / 17)
#'
#' Positions is one joint model per library over codon positions -10 to +5 relative to the A site, so its
#' text, file name and link never name the site selector's value (identical data were labelled A or P).
#' @param view character(1) tab value; `site` "A", "P" or "E"
#' @return codon_atlas_export_sentence: character(1) content / methods sentence
#' @keywords internal
codon_atlas_export_sentence <- function(view, site) {
  if (identical(view, "positions")) return(paste0(
    "Joint positional model relative to the A site (view: positions): per library, one quasi-Poisson model of P-site counts ",
    "with a level per gene and codon terms at positions -10 to +5 codons from the A site (0 = A site, -1 = P site, -2 = E site), ",
    "fitted jointly; coefficients centred over the 61 sense codons per position, per-study medians of the libraries, then the ",
    "median over studies. The ribosome site selector does not apply to this view."))
  paste0("Relative codon dwell at the ribosome ", site, " site (view: ", view, "): per-library ",
         "quasi-Poisson model of P-site counts per codon position with a level per gene, coefficients centred over the 61 ",
         "sense codons and summarised over study medians.")
}

#' @rdname codon_atlas_export_sentence
#' @param counts codon_atlas_selection_counts(); `elongation_only` logical; `group` character(1) or NULL (one group shown)
#' @return codon_atlas_export_counts: named character, extra provenance lines: libraries and studies in the model,
#'   eligibility and exclusions (the "libraries" / "studies" lines stay the collection or selection totals)
#' @keywords internal
codon_atlas_export_counts <- function(counts, elongation_only = TRUE, group = NULL) {
  fmt <- function(x) format(as.integer(x), big.mark = ",", trim = TRUE)
  ex <- c(`P-site register flag` = counts[["register"]], `failed fit` = counts[["fit"]], `low depth` = counts[["low_depth"]],
          `not elongating` = counts[["not_elongation"]])
  ex <- ex[!is.na(ex) & ex > 0]
  opt <- function(k) if (k %in% names(counts) && !is.na(counts[[k]])) fmt(counts[[k]])
  # QA 2026-12-14 17: the denominator chain catalog -> with fit -> in model, with "no fit" apart from QC exclusions
  c(libraries_in_catalog = opt("catalog"), libraries_without_fit = opt("no_fit"),
    libraries_with_fit = fmt(counts[["fitted"]]),
    libraries_in_model = fmt(counts[["used"]]), studies_in_model = fmt(counts[["studies"]]),
    eligibility = paste0("register test passed, fit converged, >= 1,000 fitted genes",
                         if (isTRUE(elongation_only)) "; elongating ribosomes only (no initiation inhibitors, mito, disome)"),
    excluded = if (length(ex)) paste(sprintf("%s %s", fmt(ex), names(ex)), collapse = ", ") else "none",
    group_shown = if (length(group) == 1L && !is.na(group) && nzchar(group)) group)
}

#' @rdname codon_atlas_export_sentence
#' @return codon_atlas_export_filename: character(1) without extension (no site for Positions)
#' @keywords internal
codon_atlas_export_filename <- function(organism, view, site) {
  paste(c("RC_codon_atlas", codon_atlas_org_key(organism), view, if (!identical(view, "positions")) site), collapse = "_")
}

#' @rdname codon_atlas_export_sentence
#' @param n_groups integer, selection groups with usable libraries
#' @return codon_atlas_export_available: logical(1), FALSE when the shown view has no result (Compare groups needs two groups)
#' @keywords internal
codon_atlas_export_available <- function(view, n_groups) !(identical(view, "compare") && isTRUE(n_groups < 2L))
