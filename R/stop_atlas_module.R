# Stop codons and readthrough (app v2 phase 3, tab value "stop_atlas", menu Meta-loci): page module.
# Pause height at the stop codon and in-frame 3' UTR leakage per stop codon x +4 nucleotide, for the shared
# selection (v2$subset), with the study as the unit. Layout and controls follow the Codon atlas.

#' Shared styles of the stop / start codon pages (on top of the Codon atlas styles)
#' @keywords internal
site_atlas_css <- function() {
  shiny::tagList(codon_atlas_css(), shiny::tags$style(shiny::HTML("
.sa-two{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1fr);gap:8px 24px}
.sa-three{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:8px 18px}
.sa-two h5,.sa-three h5,.sa-h5{font-size:0.98rem;font-weight:650;margin:10px 0 0}
.sa-three .sa-cap{font-size:0.78rem;color:#5d5c58;line-height:1.3;min-height:2.6em}
.sa-estimator{background:#f6f5f2;border-left:3px solid #2a78d6;padding:6px 12px;font-size:0.84rem;margin:0 0 10px;max-width:980px;line-height:1.4;color:#3b3a37}
.sa-estimator[open] summary{margin-bottom:4px}
.sa-scope{display:inline-block;font-size:0.84rem;font-weight:600;padding:3px 10px;border-radius:12px;margin:0 0 8px;background:#eef3fb;color:#1f4f8f;border:1px solid #c9d9f0}
.sa-scope.sa-coll{background:#f3efe6;color:#6a5316;border-color:#e0d4b4}
.sa-headline{display:flex;flex-wrap:wrap;gap:8px;margin:2px 0 12px}
.sa-headline .ca-tile{flex:1 1 210px;max-width:340px}
.sa-headline .ca-tile .v{font-size:1.05rem}
.sa-headline .ca-tile .s{font-size:0.76rem;color:#5d5c58;line-height:1.3;margin-top:2px}
.sa-page .rc-page-settings{align-self:flex-end;margin-bottom:2px}
.sa-page .ca-controls > .btn{align-self:flex-end;font-size:0.86rem;padding:4px 12px;margin-bottom:1px}
@media (max-width: 1100px){.sa-three{grid-template-columns:minmax(0,1fr);max-width:560px}.sa-three .sa-cap{min-height:0}}
@media (max-width: 760px){.sa-two{grid-template-columns:minmax(0,1fr)}}")))
}

#' Headline tile
#' @keywords internal
site_atlas_tile <- function(key, value, sub = NULL, class = NULL) {
  shiny::div(class = paste("ca-tile", class), shiny::div(class = "k", key), shiny::div(class = "v", value),
             if (!is.null(sub)) shiny::div(class = "s", sub))
}

#' Stop codon page: UI
#' @param id module id (also the navbar tab value)
#' @param label tab title
#' @return a tabPanel
#' @keywords internal
stop_atlas_ui <- function(id = "stop_atlas", label = "Stop codons") {
  ns <- shiny::NS(id)
  views <- shiny::tabsetPanel(
    id = ns("view"), type = "pills",
    shiny::tabPanel("Contexts", value = "contexts", icon = shiny::icon("font"),
      shiny::div(class = "ca-note", "Rows: stop codon. Columns: the nucleotide after it (+4). Each cell is the median over studies."),
      shiny::div(class = "sa-three",
        shiny::div(shiny::h5("Pause at the stop codon"),
                   shiny::div(class = "sa-cap", shiny::textOutput(ns("pause_caption"), inline = TRUE)),
                   codon_atlas_ui_output(ns("grid_pause_ui"), "Loading...")),
        shiny::div(shiny::h5("Footprints after the stop"),
                   shiny::div(class = "sa-cap", "All frames: readthrough, but also unrecycled and re-initiating ribosomes."),
                   codon_atlas_ui_output(ns("grid_trailer_ui"), "Loading...")),
        shiny::div(shiny::h5("In-frame leakage"),
                   shiny::div(class = "sa-cap", "Only the periodic, in-frame part: the strict readthrough estimate. Near zero is the rule."),
                   codon_atlas_ui_output(ns("grid_leak_ui"), "Loading...")))),
    shiny::tabPanel("Ranked", value = "ranked", icon = shiny::icon("arrow-down-wide-short"),
      shiny::div(class = "ca-row",
        shinyWidgets::radioGroupButtons(ns("measure"), "Measure", size = "sm",
          choices = c(Pause = "pause", `In-frame leakage` = "leak", `3' UTR footprints` = "trailer"), selected = "pause"),
        shiny::checkboxInput(ns("by_group"), "Selection groups side by side (first four)", TRUE)),
      shiny::div(class = "ca-note", "Dot: median over studies. Thick line: middle half of the studies. Thin line: 5 to 95 % of the studies."),
      codon_atlas_ui_output(ns("ranked_ui"), "Loading the ranked contexts...")),
    shiny::tabPanel("Profile", value = "profile", icon = shiny::icon("chart-line"),
      shiny::div(class = "ca-note", "P-sites around the stop codon per stop codon, each gene scaled to its CDS level (codons -50 to -11),",
                 "median over studies. The peak 3 nt before the stop is the terminating ribosome (stop codon in the A site);",
                 "after the stop the level drops 20- to 50-fold. Log axis."),
      codon_atlas_ui_output(ns("profile_ui"), "Loading the profile...")),
    shiny::tabPanel("Species", value = "species", icon = shiny::icon("earth-americas"), codon_atlas_ui_output(ns("species_ui"), "Loading the species comparison...")),
    shiny::tabPanel("Genes", value = "genes", icon = shiny::icon("dna"), rc_spinner(shiny::uiOutput(ns("genes_ui")), color = "#2a78d6", type = 7, size = 0.6)))
  shiny::tabPanel(
    label, value = id, icon = shiny::icon("hand"), site_atlas_css(),
    shiny::div(class = "ca-page sa-page",
      shiny::div(class = "ca-head", shiny::h2(codon_atlas_title_output(ns("title"), "Stop codons and readthrough")),
                 shiny::p(class = "ca-sub", "How long ribosomes wait at each stop codon and how often they read through it, by stop codon",
                          "and the nucleotide that follows, in the selected libraries.")),
      shiny::tags$details(class = "sa-estimator", shiny::tags$summary("How is this computed?"), stop_atlas_estimator_text()),
      shiny::uiOutput(ns("status")),
      shiny::uiOutput(ns("headline")),
      shiny::uiOutput(ns("scope")),
      shiny::div(class = "ca-controls",
        shiny::selectInput(ns("group"), "Libraries", choices = c(`All selected libraries` = "__all__"), width = "260px"),
        shinyWidgets::radioGroupButtons(ns("pause_scale"), "Pause shown", size = "sm",
          choices = c(`Relative to the library's stops` = "pause_rel", `Absolute` = "pause"), selected = "pause_rel"),
        rc_page_settings(ns("settings"), title = "Filters",
          shiny::selectInput(ns("quality"), "Quality filter", choices = rc_quality_choices(), selected = "standard", width = "220px"),
          shiny::checkboxInput(ns("elongation_only"), "Elongating ribosomes only (no drug, flash frozen or cycloheximide; no mito, disome, 40S)", TRUE))),
      views,
      shiny::div(class = "ca-dl", shiny::downloadButton(ns("download"), "Download the shown table (csv)"),
                 shiny::checkboxInput(ns("show_exclusions"), "Show QC exclusions (libraries left out and why)", FALSE)),
      shiny::conditionalPanel("input.show_exclusions", ns = ns, shiny::uiOutput(ns("exclusions_ui"))),
      shiny::tags$details(class = "ca-foot", shiny::tags$summary("Method, exclusions and limits"),
        shiny::p("One transcript per gene (canonical isoform in human, longest CDS otherwise), all mappers, stored P-site coverage of every",
                 "library. A terminating ribosome has the stop codon in its A site, so its P-site is on the last sense codon: the pause is",
                 "measured there. Every gene with at least 40 P-sites in its CDS flank is scaled to its own flank level before genes are",
                 "averaged, so each gene counts once whatever its expression; \"relative\" subtracts the library's own all-stop pause, which removes most protocol effects (drug, lysis, nuclease)."),
        shiny::p("Leakage uses only the in-frame excess: footprints without periodicity (RNA fragments, scanning or unrecycled ribosomes)",
                 "add equally to all frames and cancel. The 3' UTR window ends before the next in-frame stop, where readthrough ribosomes",
                 "terminate. Negative values are noise around zero and are kept. A library needs 30 such genes in a context for a pause,",
                 "and an expected in-frame excess of 50 P-sites in the windows for a leakage value."),
        shiny::p("Excluded libraries: codon register flag, frame 0 not the best frame, low depth (quality filter), fewer than 5,000 P-sites in",
                 "the stop windows, and, by default, initiation-inhibitor, other-drug, mito, disome and 40S libraries. The study is the",
                 "unit: no P values are shown, because libraries of a study are not independent and contexts differ in gene content",
                 "(UGA C genes are not UAA A genes). Cycloheximide and no-drug libraries differ in stop peak height: compare within one class."))))
}

#' Stop codon page: server
#'
#' @param id module id
#' @param subset reactive, rc_subset or NULL (all libraries, one group)
#' @param collection reactive, ORFik experiment of the active collection
#' @param metadata data.frame or reactive (Run, INHIBITOR, FRACTION)
#' @param request reactive rc_view_request or NULL (level "stop_atlas")
#' @param browser_options unused (module contract)
#' @return list(current_view, view_request (gene -> single locus), shown_table)
#' @keywords internal
stop_atlas_server <- function(id = "stop_atlas", subset = shiny::reactive(NULL), collection, metadata = NULL,
                              request = shiny::reactive(NULL), browser_options = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    is_phone <- rc_session_is_cellphone(session)
    meta <- shiny::reactive(if (shiny::is.reactive(metadata)) metadata() else metadata)
    organism <- shiny::reactive({
      shiny::req(collection())
      as.character(BiocGenerics::organism(collection()))
    })
    output$title <- shiny::renderText(paste0("Stop codons and readthrough", if (!is.null(collection())) paste0(" · ", organism()) else ""))
    # Species change (QA 2026-12-12 #15): the cards, summaries and download of the previous species are cleared
    # in one flush and the new species' data is read in the next, so old numbers never stand next to the new
    # species name while it loads.
    shown_org <- rc_after_flush(session, organism)
    switching <- shiny::reactive(!identical(shown_org(), organism()))
    shiny::observe(if (switching()) shinyjs::disable("download"))
    shiny::observe({ have(); shinyjs::enable("download") })
    atlas <- shiny::reactive({
      shiny::req(!switching())
      stop_atlas_load(rc_collection_dir(collection()), organism(), ORFik::name(collection()))
    })
    have <- shiny::reactive({
      a <- atlas()
      shiny::validate(shiny::need(!is.null(a), "No stop codon data for this organism."))
      a
    })
    values <- shiny::reactive(stop_atlas_values(have()))
    quality <- shiny::reactive(rc_quality_preset(subset(), rc_quality_table(collection()), preset = input$quality %||% "standard"))
    selection <- shiny::reactive(site_atlas_selection(have()$runs, values()$depth, quality(), meta(),
                                                      protocol = if (isTRUE(input$elongation_only)) "elongation" else "all"))
    used <- shiny::reactive(selection()[used == TRUE])
    groups <- shiny::reactive(levels(droplevels(used()$group)))
    shiny::observeEvent(groups(), {
      g <- groups()
      choices <- c(`All selected libraries` = "__all__", if (length(g) > 1L) stats::setNames(g, g))
      shiny::updateSelectInput(session, "group", choices = choices, selected = if (isTRUE(input$group %in% choices)) input$group else "__all__")
    })
    runs_of <- function(grp = input$group) {
      s <- used()
      # `grp`, not `group`: inside [.data.table a variable named like a column is the column
      if (!is.null(grp) && !identical(grp, "__all__") && grp %in% s$group) s <- s[as.character(s$group) == grp]
      s
    }
    need_runs <- function(s) shiny::validate(shiny::need(nrow(s) > 0, "No usable library in this selection. Genes and Species are collection-wide; tick 'Show QC exclusions' below to see why libraries were left out."))
    contexts <- shiny::reactive(have()$classes)
    split_ok <- shiny::reactive(identical(have()$source, "product"))
    # Scope of the shown tab: selection tabs state how many selected libraries are usable, Species and Genes state that the
    # selection is not applied. Rendered from input$view with no dependence on the (possibly empty) selection (QA 2026-12-20).
    scope_info <- shiny::reactive({
      n_sel <- tryCatch(if (is.null(subset())) nrow(selection()) else length(unique(rc_subset_runs(subset()))), error = function(e) NA_integer_)
      n_ok <- tryCatch(nrow(used()), error = function(e) NA_integer_)
      stop_atlas_view_scope(input$view, n_sel, n_ok, tryCatch(organism(), error = function(e) NULL))
    })
    output$scope <- shiny::renderUI(shiny::div(class = paste("sa-scope", if (scope_info()$kind == "collection") "sa-coll"), scope_info()$badge))
    exclusions <- shiny::reactive({
      stop_atlas_exclusions(selection(), if (is.null(subset())) NULL else rc_subset_runs(subset()))
    })
    output$exclusions_ui <- shiny::renderUI({
      x <- exclusions()
      shiny::tagList(
        shiny::div(class = "ca-note", stop_atlas_exclusion_summary(x), ". These libraries are left out of the Contexts, Ranked and Profile tabs;",
                   "the Species and Genes tabs are collection-wide and do not use the selection."),
        if (nrow(x)) rc_table_output(ns("exclusion_table")),
        shiny::downloadButton(ns("download_exclusions"), "Download QC exclusions (csv)"))
    })
    output$exclusion_table <- rc_render_table(rc_table(exclusions()[, .(Run, Study = study, Group = group, Reason = reason_text)],
                                                       selection = "none", page_length = if (is_phone) 10L else 15L))
    output$download_exclusions <- shiny::downloadHandler(
      filename = function() sprintf("RC_stop_codons_%s_QC_exclusions.csv", codon_atlas_org_key(organism())),
      content = function(file) {
        x <- exclusions()
        prov <- stop_atlas_csv_provenance("contexts", pause_measure(), pause_measure(), collection(), subset(), meta(), NULL)
        rc_export_write_csv(data.table::copy(x)[, reason_text := NULL], file, prov,
                            extra = c(table = "QC exclusions (libraries left out of the selection views and why); not a result table",
                                      reconciliation = stop_atlas_exclusion_summary(x)))
      })
    output$status <- shiny::renderUI({
      if (is.null(collection())) return(NULL)
      if (switching()) return(rc_loading_note(sprintf("Loading the stop codon data of %s...", organism())))
      if (is.null(atlas())) return(shiny::tagList(
        rc_empty_state(paste0("No stop codon data for ", organism(), " yet. Choose another species on Home."), icon = "hand"),
        shiny::tags$details(class = "ca-foot", shiny::tags$summary("For administrators"),
          "Build it with inst/scripts/build_site_atlas.R into <collection>/app_products/ or point options(RiboCrypt.site_atlas = <dir>) at a staged build.")))
      n_sel <- if (is.null(subset())) nrow(selection()) else length(unique(rc_subset_runs(subset())))
      counts <- site_atlas_selection_counts(selection(), n_sel)
      warn_meta <- if (!is.null(meta())) data.table::as.data.table(meta())[Run %in% used()$Run]
      kept <- if (is.null(subset()) || !nrow(used())) NULL else rc_subset_restrict(subset(), used()$Run)
      shiny::tagList(
        rc_quality_chips(counts, extra = stats::setNames(list(counts[["protocol"]], if (length(groups()) > 1L) length(groups()) else 0L),
                                                         c("left out: not elongating ribosomes", "selection groups"))),
        rc_inhibitor_mix_ui(rc_inhibitor_mix_warning(kept, warn_meta)),
        if (!split_ok()) shiny::div(class = "alert alert-secondary", style = "font-size:0.86rem;padding:8px 12px",
          "The stop codon atlas product is not built for this collection: showing all stop codons pooled, from the stored stop-codon",
          "metaprofiles (no split by stop codon or context, no gene table)."))
    })
    stop_summary <- shiny::reactive({
      s <- runs_of(); need_runs(s)
      list(pause = stop_atlas_summary(values(), "pause", s), leak = stop_atlas_summary(values(), "leak", s),
           trailer = stop_atlas_summary(values(), "trailer", s))
    })
    output$headline <- shiny::renderUI({
      shiny::req(nrow(used()) > 0)
      x <- stop_summary()
      val <- function(t, cls) t[class == cls]$value
      tiles <- list()
      if (split_ok()) {
        d <- site_atlas_contrast(attr(x$pause, "study"), "TGA", "TAA")
        if (d$n > 0) tiles <- c(tiles, list(site_atlas_tile("UGA against UAA pause", sprintf("%+.2f log2 (%.2fx)", d$median, 2^d$median),
          sprintf("UGA pauses more in %d of %d studies", d$n_higher, d$n), if (d$median > 0) "good")))
        ctx <- x$trailer[class %in% contexts()$class & is.finite(value)]
        if (nrow(ctx)) {
          top <- ctx[which.max(value)]
          lk <- x$leak[class == top$class]
          tiles <- c(tiles, list(site_atlas_tile("Most footprints after the stop", gsub("_", " ", chartr("T", "U", top$class)),
            sprintf("%.1f %% of CDS level in all frames (studies 25-75 %%: %.1f to %.1f); in-frame leakage %.2f %%", top$value, top$q25, top$q75, lk$value))))
        }
        dl <- site_atlas_contrast(attr(x$trailer, "study"), "TGA", "TAA")
        if (dl$n > 0) tiles <- c(tiles, list(site_atlas_tile("UGA against UAA after the stop", sprintf("%+.1f %% points", dl$median),
          sprintf("more footprints after UGA in %d of %d studies", dl$n_higher, dl$n))))
      }
      a <- x$pause[class == "all"]; l <- x$leak[class == "all"]
      tiles <- c(list(site_atlas_tile("All stop codons", sprintf("pause %.1fx CDS", 2^a$value),
        sprintf("in-frame leakage %.2f %%; %s studies", l$value, a$n_studies))), tiles)
      shiny::div(class = "sa-headline", tiles)
    })

    # Contexts: grids
    grid_layout <- shiny::reactive({
      c <- contexts()
      data.table::data.table(class = c$class, row = factor(c$stop_label, unique(c$stop_label)), col = factor(c$n4_label, unique(c$n4_label)),
                             label = c$label)
    })
    grid_height <- if (is_phone) 250 else 280
    output$grid_pause_ui <- shiny::renderUI(codon_atlas_plot_output(ns("grid_pause"), grid_height))
    output$grid_leak_ui <- shiny::renderUI(codon_atlas_plot_output(ns("grid_leak"), grid_height))
    output$grid_trailer_ui <- shiny::renderUI(codon_atlas_plot_output(ns("grid_trailer"), grid_height))
    output$grid_trailer <- plotly::renderPlotly(
      site_atlas_grid_plot(context_summary("trailer"), grid_layout(), title = "% of CDS", diverging = FALSE, digits = 1, xlab = "+4 nucleotide",
                           is_phone = is_phone, filename = "RC_stop_trailer"))
    pause_measure <- shiny::reactive(if (isTRUE(input$pause_scale %in% c("pause", "pause_rel"))) input$pause_scale else "pause_rel")
    context_summary <- function(measure) {
      s <- runs_of(); need_runs(s)
      stop_atlas_summary(values(), measure, s, contexts()$class)
    }
    output$pause_caption <- shiny::renderText(if (pause_measure() == "pause_rel")
      "Terminating ribosomes; log2 relative to all stop codons of the same library." else
      "Terminating ribosomes; log2 of P-sites on the last sense codon over the CDS codon mean.")
    output$grid_pause <- plotly::renderPlotly({
      m <- pause_measure()
      site_atlas_grid_plot(context_summary(m), grid_layout(), title = "log2",
                           diverging = m == "pause_rel", xlab = "+4 nucleotide", is_phone = is_phone, filename = "RC_stop_pause")
    })
    output$grid_leak <- plotly::renderPlotly(
      site_atlas_grid_plot(context_summary("leak"), grid_layout(), title = "% of CDS", diverging = TRUE, xlab = "+4 nucleotide",
                           is_phone = is_phone, filename = "RC_stop_leak", min_lim = 1))

    # Ranked
    ranked_measure <- shiny::reactive({
      m <- input$measure %||% "pause"
      if (m == "pause") pause_measure() else m
    })
    ranked_summaries <- shiny::reactive({
      g <- groups(); m <- ranked_measure()
      cls <- c(contexts()$class)
      if (isTRUE(input$by_group) && length(g) > 1L && identical(input$group, "__all__")) {
        g <- utils::head(g, 4L)
        return(stats::setNames(lapply(g, function(x) stop_atlas_summary(values(), m, runs_of(x), cls)), g))
      }
      s <- runs_of(); need_runs(s)
      stats::setNames(list(stop_atlas_summary(values(), m, s, cls)), if (identical(input$group, "__all__")) "All selected libraries" else input$group)
    })
    output$ranked_ui <- shiny::renderUI(codon_atlas_plot_output(ns("ranked"), if (is_phone) 620 else 440))
    output$ranked <- plotly::renderPlotly({
      m <- ranked_measure(); def <- stop_atlas_measures()[[m]]
      c <- contexts()
      s <- ranked_summaries()
      site_atlas_dot_plot(s, data.table::data.table(class = c$class, label = c$label, block = c$stop), axis = def$axis,
                          zero = if (m == "pause") NULL else 0, is_phone = is_phone, digits = def$digits, filename = paste0("RC_stop_", m),
                          colors = codon_atlas_group_colors(names(s), rc_subset_group_colours(subset())))  # Select page colours
    })

    # Profile
    profile <- shiny::reactive({
      s <- runs_of(); need_runs(s)
      c <- contexts()
      sets <- if (split_ok()) split(c$class, factor(c$stop_label, unique(c$stop_label))) else list(`All stop codons` = c$class)
      stop_atlas_profile(have(), s, sets)
    })
    output$profile_ui <- shiny::renderUI(codon_atlas_plot_output(ns("profile"), if (is_phone) 380 else 460))
    output$profile <- plotly::renderPlotly({
      p <- profile()
      cols <- if (split_ok()) stop_atlas_stop_colors() else c(`All stop codons` = "#2a78d6")
      stop_atlas_profile_plot(p, cols, is_phone)
    })

    # Species
    cons <- shiny::reactive(site_atlas_consensus("stop"))
    output$species_ui <- shiny::renderUI({
      x <- cons()
      if (is.null(x) || !nrow(x)) return(rc_empty_state("The cross-species comparison of stop codons is not available yet.", icon = "earth-americas"))
      n <- data.table::uniqueN(x$organism)
      shiny::tagList(
        shiny::div(class = "ca-note", "Collection-wide values of each organism with a stop codon atlas (median over studies of elongation libraries",
                   "passing the filters; the selection is not applied here). Sorted by the UGA C value. * fewer than three studies.",
                   "Organisms without annotated 3' UTRs use the genomic sequence after the stop."),
        shiny::div(class = "sa-two",
          shiny::div(shiny::h5("Pause, relative to all stops (log2)"), codon_atlas_plot_output(ns("species_pause"), max(260, 70 + 19 * n))),
          shiny::div(shiny::h5("Footprints after the stop (% of CDS, all frames)"), codon_atlas_plot_output(ns("species_leak"), max(260, 70 + 19 * n)))))
    })
    species_classes <- shiny::reactive({ c <- stop_atlas_classes(); data.table::data.table(class = c$class, label = c$label) })
    output$species_pause <- plotly::renderPlotly(site_atlas_species_plot(cons()[measure == "pause_rel"], species_classes(), codon_atlas_org_key(organism()),
      "log2 vs<br>all stops", TRUE, is_phone, order_by = "TGA_C"))
    output$species_leak <- plotly::renderPlotly(site_atlas_species_plot(cons()[measure == "trailer"], species_classes(), codon_atlas_org_key(organism()),
      "% of CDS", FALSE, is_phone, digits = 1, order_by = "TGA_C"))

    # Genes
    genes <- shiny::reactive(stop_atlas_gene_table(have()))
    output$genes_ui <- shiny::renderUI({
      g <- genes()
      if (is.null(g)) return(rc_empty_state("The readthrough gene table is not built for this species yet.", icon = "dna"))
      shiny::tagList(
        shiny::div(class = "sa-scope sa-coll", stop_atlas_view_scope("genes", organism = organism())$badge),
        shiny::div(class = "ca-note", sprintf("%s genes are readthrough candidates out of %s with a testable 3' UTR window.",
                                                format(sum(g$candidate), big.mark = ","), format(nrow(g), big.mark = ",")),
          "Collection-wide (pooled quality-filtered elongation libraries of each study; the selection is not applied). A study is tested for a gene",
          "when 100 % readthrough would give at least 30 in-frame-excess P-sites in the window; it supports readthrough with at least 10",
          "P-sites there, an in-frame share of at least 0.5 (one third = no periodicity) and leakage of at least 2 %. Candidates: at least",
          "three supporting studies and a quarter of the tested ones. Candidates, not proof: a C-terminal isoform with a later stop, a",
          "downstream ORF in frame or a mis-annotated stop look the same (leakage near or above 100 % is almost always that).",
          "Select a row and open the gene in the MegaBrowser."),
        shiny::div(class = "ca-row",
          shiny::checkboxInput(ns("candidates_only"), "Candidates only", TRUE),
          shiny::actionButton(ns("open_gene"), "Open in MegaBrowser", icon = shiny::icon("dna"), class = "btn-sm btn-outline-secondary")),
        rc_table_output(ns("gene_table")))
    })
    gene_shown <- shiny::reactive({
      g <- genes(); shiny::req(g)
      if (isTRUE(input$candidates_only %||% TRUE)) g <- g[candidate == TRUE]
      g[, .(gene, stop = chartr("T", "U", stop), n4 = chartr("T", "U", n4), studies_supporting, studies_tested,
            leak_median = round(leak_median, 1), leak_q25 = round(leak_q25, 1), leak_q75 = round(leak_q75, 1),
            inframe_share = round(inframe_share, 2), window_psites = round(window_psites), rt_codons,
            note = ifelse(leak_median > 50, "above 50 %: longer isoform?", ""), tx_name)]
    })
    output$gene_table <- rc_render_table(rc_table(gene_shown(), selection = "single", page_length = if (is_phone) 10L else 15L,
      colnames = c("Gene", "Stop", "+4", "Studies supporting", "Studies tested", "Leakage % (median)", "25 %", "75 %", "In-frame share",
                   "P-sites in window", "Window (codons)", "Note", "Transcript"),
      options = list(order = list(list(3, "desc")))))
    view_request <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$open_gene, {
      i <- input$gene_table_rows_selected
      if (!length(i)) { shiny::showNotification("Select a gene row first.", type = "warning"); return() }
      r <- gene_shown()[i]
      view_request(tryCatch(rc_view_request("single_locus", subset(), locus = list(id = r$tx_name, gene = r$gene), target = "megabrowser"),
                            error = function(e) NULL))
    })

    shown_table <- shiny::reactive({
      long <- function(l, name) data.table::rbindlist(lapply(names(l), function(n) data.table::data.table(x = n, l[[n]]))) |>
        data.table::setnames("x", name)
      switch(input$view %||% "contexts",
        contexts = long(list(pause = context_summary(pause_measure()), footprints_after_stop_percent = context_summary("trailer"),
                             inframe_leakage_percent = context_summary("leak")), "measure"),
        ranked = data.table::data.table(measure = ranked_measure(), long(ranked_summaries(), "group")),
        profile = profile(),
        species = cons(),
        genes = genes())
    })
    output$download <- shiny::downloadHandler(
      filename = function() sprintf("RC_stop_codons_%s_%s_%s.csv", codon_atlas_org_key(organism()), input$view %||% "contexts", scope_info()$tag),
      content = function(file) {
        d <- data.table::copy(shown_table())
        num <- vapply(d, is.double, logical(1))
        for (j in names(d)[num]) data.table::set(d, j = j, value = signif(d[[j]], 5))
        # "# key: value" lines: scale / normalisation, collection, RiboCrypt version (QA 2026-12-12 #14)
        view <- input$view %||% "contexts"
        coll <- scope_info()$kind == "collection"
        # collection-wide tabs: no subset / library counts in the header, so a zero-library selection cannot be read as their scope
        rc_export_write_csv(d, file, stop_atlas_csv_provenance(view, pause_measure(), ranked_measure(), collection(),
                                                               if (!coll) subset(), meta(), if (!coll) used()$Run),
                            extra = c(scope = scope_info()$export, view = view))
      })
    # QA-13: the pause scale (Absolute / Relative) travels with the share link and is restored from it
    shiny::observeEvent(request(), {
      sc <- stop_atlas_request_scale(request())
      if (!is.null(sc)) shinyWidgets::updateRadioGroupButtons(session, "pause_scale", selected = sc)
    })
    current_view <- shiny::reactive(rc_view_request("stop_atlas", subset(), settings = stop_atlas_share_settings(input$pause_scale)))
    list(current_view = current_view, view_request = shiny::reactive(view_request()),
         shown_table = shown_table, selection = selection)
  })
}

#' Share-link setting of the stop codon pause scale: scale=absolute for "Absolute" (default relative; QA-13)
#' @param pause_scale input value ("pause" absolute, "pause_rel" relative)
#' @keywords internal
stop_atlas_share_settings <- function(pause_scale) {
  if (identical(pause_scale, "pause")) list(scale = "absolute") else list()
}

#' Pause-scale input value of a stop-codon request (`scale=absolute|relative`), NULL when absent (QA-13)
#' @param r rc_view_request
#' @keywords internal
stop_atlas_request_scale <- function(r) {
  if (!is_rc_view_request(r) || !identical(r$level, "stop_atlas")) return(NULL)
  switch(rc_view_request_setting(r, "scale") %||% "", absolute = "pause", relative = "pause_rel", NULL)
}

#' Provenance of the stop codon page CSV (QA 2026-12-12 #14)
#'
#' The download carries "# key: value" lines (rc_export_write_csv()): which pause scale the values use, the
#' collection, the libraries used and the RiboCrypt version, as the export menu of the codon atlas.
#' @param view character, shown tab (contexts / ranked / profile / species / genes)
#' @param pause_measure "pause_rel" or "pause" (Pause shown)
#' @param ranked_measure measure of the ranked view (pause_rel / pause / leak / trailer)
#' @param collection,subset,metadata as rc_export_provenance()
#' @param runs character, Runs used (after the filters), or NULL
#' @return rc_export_provenance() list
#' @keywords internal
stop_atlas_csv_provenance <- function(view, pause_measure, ranked_measure = pause_measure, collection = NULL, subset = NULL,
                                      metadata = NULL, runs = NULL) {
  scale <- function(m) switch(m %||% "",
    pause_rel = "pause: log2 relative to all stop codons of the same library (Relative to the library's stops)",
    pause = "pause: log2 of P-sites on the last sense codon over the CDS codon mean (Absolute)",
    leak = "in-frame leakage: % of CDS level", trailer = "footprints after the stop: % of CDS level (all frames)", m)
  norm <- switch(view %||% "contexts",
    contexts = paste0(scale(pause_measure), "; leakage and footprints after the stop: % of CDS level"),
    ranked = scale(ranked_measure),
    profile = "P-sites around the stop, each gene scaled to its CDS level (codons -50 to -11), median over studies",
    species = "collection-wide per organism: pause_rel = log2 relative to all stops; trailer = % of CDS (selection not applied)",
    genes = "readthrough gene table, collection-wide (selection not applied)", "")
  n_studies <- NULL
  if (!is.null(runs) && !is.null(metadata)) {
    col <- rc_study_column(metadata)
    if (!is.null(col)) {
      st <- as.character(metadata[[col]])[match(runs, as.character(metadata$Run))]
      n_studies <- length(unique(st[!is.na(st) & nzchar(st)]))
    }
  }
  rc_export_provenance(page = "Stop codons and readthrough", collection = collection, subset = subset, metadata = metadata,
                       sentence = paste0("Stop codon page, view: ", view %||% "contexts", "."), normalisation = norm,
                       n_libraries = if (!is.null(runs)) length(unique(runs)), n_studies = n_studies,
                       request = rc_view_request("stop_atlas", subset))
}
