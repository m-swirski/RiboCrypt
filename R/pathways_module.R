# Pathways (Global / differential > Pathways): page UI and server. Data layer: pathways_data.R.
# Views (pills): Atlas (paper Fig. 6A, species x pathway coupling, cell detail), Select by pathway
# (rules on pathway scores -> active selection), Compare groups (pathway differences between the groups
# of the active selection, study as the unit). Design: open_workspace/claude-megafst/ribocrypt_pathways_20261215/DESIGN.md

#' Pathways page: UI
#' @param id module id (also the navbar tab value)
#' @keywords internal
pathways_ui <- function(id = "pathways", label = "Pathways") {
  ns <- shiny::NS(id)
  clause <- function(i) {
    shiny::div(class = "pw-clause",
      if (i > 1L) shiny::checkboxInput(ns(paste0("use", i)), "and", FALSE) else shiny::tags$span(class = "pw-and", "Libraries with"),
      shiny::selectInput(ns(paste0("mod", i)), NULL, choices = NULL, width = "210px"),
      shiny::selectInput(ns(paste0("type", i)), NULL, choices = pathways_score_types(), width = "250px"),
      shiny::selectInput(ns(paste0("op", i)), NULL, width = "160px",
                         choices = c(`in the top %` = "top", `in the bottom %` = "bottom", `above` = "above", `below` = "below"),
                         selected = if (i == 2L) "bottom" else "top"),
      shiny::numericInput(ns(paste0("val", i)), NULL, value = if (i == 1L) 10 else 50, width = "90px"))
  }
  views <- shiny::tabsetPanel(id = ns("view"), type = "pills",
    shiny::tabPanel("Atlas", value = "atlas", icon = shiny::icon("table-cells"),
      shiny::div(class = "pw-note", "Coupling of 16 pathways across species (paper Fig. 6A): how strongly the member genes of a pathway",
                 "rise and fall together across the libraries of each study, above expression-matched random gene sets.",
                 "Pathways are human gene lists transferred to other species through orthologs. Click a dot for its genes and studies."),
      codon_atlas_plot_output(ns("atlas"), 760),
      shiny::uiOutput(ns("cell"))),
    shiny::tabPanel("Select by pathway", value = "select", icon = shiny::icon("filter"),
      shiny::div(class = "pw-note", "Build a library selection from pathway footprint scores, then use it as the active selection for",
                 "Tracks, Meta-loci or Differential. Percent thresholds rank the libraries in scope."),
      clause(1L), clause(2L), clause(3L),
      shiny::div(class = "pw-row",
        shiny::radioButtons(ns("scope"), "Scope", inline = TRUE,
                            choices = c(`All libraries of the species` = "all", `Active selection` = "subset")),
        shiny::radioButtons(ns("mode"), "Groups", inline = TRUE,
                            choices = c(`Matching libraries` = "match", `Matching vs other` = "match_rest",
                                        `Matching vs other, within the same studies` = "within_study")),
        shiny::checkboxInput(ns("elong"), "Elongation libraries only (>= 100,000 CDS reads, no initiation inhibitors)", TRUE)),
      shiny::uiOutput(ns("preview")),
      shiny::actionButton(ns("apply"), "Use as active selection", icon = shiny::icon("check"), class = "btn-primary btn-sm"),
      shiny::div(style = "margin-top:10px", rc_table_output(ns("enriched")))),
    shiny::tabPanel("Compare groups", value = "compare", icon = shiny::icon("code-compare"),
      shiny::uiOutput(ns("compare_ui"))))
  shiny::tabPanel(label, value = id, icon = shiny::icon("diagram-project"), codon_atlas_css(), pathways_css(),
    shiny::div(class = "ca-page pw-page",
      shiny::div(class = "ca-head", shiny::h2(shiny::textOutput(ns("title"), inline = TRUE)),
                 shiny::p(class = "ca-sub", "Footprint scores of pathways: ribosome occupancy of the member genes (mRNA level x translation),",
                          "not pathway activity.")),
      shiny::uiOutput(ns("status")),
      shiny::conditionalPanel(sprintf("output['%s'] == true", ns("ready")), views),
      shiny::tags$details(class = "ca-foot", shiny::tags$summary("Method"),
        shiny::p("Modules: 16 fixed human gene lists (705 genes) transferred by orthologs (all pairs with >= 20 % identity, each species",
                 "gene to its best human partner, the most expressed paralog per human gene). Coupling: mean within-study Spearman",
                 "correlation of the members (rank-standardised per study, 10 expression-decile mean profiles projected out) minus the",
                 "mean of 1,000 expression-matched random sets; significant when the empirical P < 0.01. Libraries: elongation",
                 "Ribo-seq, >= 100,000 CDS reads, studies with >= 4 libraries."),
        shiny::p("Scores per library: abs = mean log2(CPM + 1) of the members; rel = abs minus the expression-matched background of",
                 "the same library (the default for selections and comparisons; comparable across studies); ctr = rel minus the study",
                 "median; fig6 = abs centred on the study mean, kept only to reproduce the paper's Fig. 6 (scored only for the",
                 "figure's libraries; do not use it to select across studies). Study-centred scores of related pathways share one axis (ribosome-related",
                 "pathways move together), so read a high score of one translation pathway as a high score of all of them."))))
}

#' Page CSS
#' @keywords internal
pathways_css <- function() {
  shiny::tags$style(shiny::HTML("
.pw-note{color:#5f5d58;font-size:0.86rem;margin:6px 0 8px;max-width:980px}
.pw-clause{display:flex;flex-wrap:wrap;align-items:center;gap:4px 10px}
.pw-clause .form-group{margin-bottom:4px}.pw-clause .checkbox{margin:0}
.pw-and{font-weight:600;min-width:110px}
.pw-row{display:flex;flex-wrap:wrap;gap:4px 24px;align-items:flex-start;margin-top:6px}
.pw-preview{background:#f6f5f2;border-radius:6px;padding:8px 12px;margin:8px 0;font-size:0.9rem;max-width:980px}
.pw-warn{color:#b0451f;font-weight:600}
.pw-cell h4{font-size:1.05rem;margin-top:14px}
@media (max-width: 760px){.pw-clause .form-group{width:100% !important}.pw-and{min-width:0}}"))
}

#' Pathways page: server
#' @param id module id
#' @param subset reactive rc_subset or NULL
#' @param collection reactive ORFik experiment of the active collection
#' @param metadata data.frame or reactive (Run + metadata columns)
#' @param state rc_app_v2_state() or NULL (species switch from the atlas)
#' @return list(subset_out = reactive rc_subset)
#' @keywords internal
pathways_server <- function(id = "pathways", subset = shiny::reactive(NULL), collection, metadata = NULL, state = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    is_phone <- rc_session_is_cellphone(session)
    meta <- shiny::reactive(if (shiny::is.reactive(metadata)) metadata() else metadata)
    enabled <- shiny::reactive({
      st <- session$userData$rc_experimental
      if (!is.null(st) && shiny::is.reactive(st$unlocked)) st$unlocked()   # re-evaluate on unlock
      pathways_enabled(session)
    })
    organism <- shiny::reactive({ shiny::req(collection()); as.character(BiocGenerics::organism(collection())) })
    cdir <- shiny::reactive(rc_collection_dir(collection()))
    cname <- shiny::reactive(ORFik::name(collection()))
    prod <- shiny::reactive({ shiny::req(enabled()); pathways_load(cdir(), cname()) })
    atlas <- shiny::reactive({ shiny::req(enabled()); pathways_read(pathways_atlas_file(cdir())) })
    output$title <- shiny::renderText(paste0("Pathways", if (!is.null(collection())) paste0(" · ", organism()) else ""))
    output$ready <- shiny::reactive(isTRUE(enabled()) && !is.null(collection()))
    shiny::outputOptions(output, "ready", suspendWhenHidden = FALSE)
    output$status <- shiny::renderUI({
      if (!isTRUE(enabled())) return(rc_empty_state(paste("Custom access only. Pathways is unpublished work (RiboCrypt paper, Fig. 6);",
                                                          "unlock it with the collaborator access code on Home."), icon = "lock"))
      if (is.null(collection())) return(rc_empty_state("Choose a species on Home or Select first.", icon = "earth-americas"))
      p <- prod()
      if (is.null(p)) return(rc_empty_state(paste0("No pathway scores for ", organism(), " yet; the Atlas shows the other species."),
                                            icon = "diagram-project"))
      f <- p$filter
      shiny::div(class = "ca-chips",
        shiny::span(class = "ca-chip ca-main", shiny::tags$b(format(sum(p$scores$eligible), big.mark = ",")), " scored elongation libraries"),
        if (!is.null(f) && nrow(f) && isTRUE(f$pass)) shiny::span(class = "ca-chip", shiny::tags$b(format(f$libs, big.mark = ",")),
                                                                 sprintf(" in the coupling set (%s studies)", format(f$studies, big.mark = ","))),
        if (!is.null(subset())) shiny::span(class = "ca-chip", shiny::tags$b(length(unique(unlist(subset()$groups)))), " in the active selection"))
    })
    labels <- shiny::reactive({
      mods <- if (!is.null(prod())) pathways_score_modules(prod()$scores) else unique(atlas()$module)
      pathways_module_labels(mods, if (!is.null(atlas())) unique(atlas()[, .(module, label)]) else prod()$coupling)
    })

    # ---- Atlas ----
    output$atlas <- rc_render_plotly({
      a <- atlas()
      shiny::validate(shiny::need(!is.null(a), "The cross-species pathway atlas is not built yet (massiveNGSpipe::pathway_atlas_build)."))
      pathways_atlas_plot(a, active = organism(), is_phone = is_phone)
    })
    cell <- shiny::reactiveVal(NULL)
    shiny::observe({
      e <- plotly::event_data("plotly_click", source = "pathways_atlas")
      cd <- e$customdata
      if (length(cd) && is.character(cd[[1]]) && grepl("|", cd[[1]], fixed = TRUE)) cell(strsplit(cd[[1]], "|", fixed = TRUE)[[1]])
    })
    cell_prod <- shiny::reactive({
      x <- cell(); shiny::req(enabled(), x)
      name <- paste0("all_samples-", gsub(" ", "_", x[1]))
      d <- if (!is.null(cdir())) file.path(dirname(path.expand(cdir())), name) else NULL
      pathways_load(d, name)
    })
    output$cell <- shiny::renderUI({
      x <- cell()
      if (is.null(x) || !isTRUE(enabled())) return(NULL)
      a <- atlas(); row <- a[sp == x[1] & module == x[2]]
      lab <- labels()[x[2]] %||% x[2]
      if (is.na(lab)) lab <- row$label[1] %||% x[2]
      other <- !identical(x[1], organism())
      shiny::div(class = "pw-cell",
        shiny::h4(shiny::tags$i(x[1]), " · ", lab, if (nrow(row)) paste0(" (", row$state[1], ")")),
        if (other && !is.null(state)) shiny::actionButton(ns("open_species"), paste("Open", x[1]), icon = shiny::icon("earth-americas"), class = "btn-sm"),
        if (!isTRUE(enabled())) NULL else if (is.null(cell_prod())) shiny::div(class = "pw-note", "No per-gene products for this species.") else shiny::tagList(
          shiny::div(class = "ca-split",
            shiny::div(shiny::h5("Member genes, ranked by coupling to the rest of the pathway"), rc_table_output(ns("cell_members"))),
            shiny::div(shiny::h5("Coupling per study (studies with >= 6 libraries)"), rc_table_output(ns("cell_studies")))),
          shiny::h5("Non-member genes most coupled to the pathway"), rc_table_output(ns("cell_partners"))))
    })
    detail <- shiny::reactive({ shiny::req(cell(), cell_prod()); pathways_cell_detail(cell_prod(), cell()[2]) })
    output$cell_members <- rc_render_table(rc_table(detail()$members, page_length = 10L, filter = "none"))
    output$cell_studies <- rc_render_table(rc_table(detail()$studies, page_length = 10L))
    output$cell_partners <- rc_render_table(rc_table(detail()$partners, page_length = 10L))
    shiny::observeEvent(input$open_species, {
      x <- cell(); shiny::req(x, state)
      rc_request_collection(state, paste0("all_samples-", gsub(" ", "_", x[1])), session = session, switch_tab = FALSE)
    })

    # ---- Select by pathway ----
    shiny::observeEvent(labels(), {
      l <- labels(); shiny::req(length(l), !is.null(names(l)))
      ch <- stats::setNames(names(l), unname(l))
      def <- c("ISR", "RP", "HeatShock")
      for (i in 1:3) shiny::updateSelectInput(session, paste0("mod", i), choices = ch,
                                              selected = if (def[i] %in% names(l)) def[i] else names(l)[1])
    })
    clauses <- shiny::reactive({
      used <- c(TRUE, isTRUE(input$use2), isTRUE(input$use3))
      out <- lapply(which(used), function(i) list(module = input[[paste0("mod", i)]], type = input[[paste0("type", i)]],
                                                  op = input[[paste0("op", i)]], value = as.numeric(input[[paste0("val", i)]])))
      out[vapply(out, function(cl) !is.null(cl$module) && nzchar(cl$module) && length(cl$value) == 1L && !is.na(cl$value), logical(1))]
    }) |> shiny::debounce(400)
    rule <- shiny::reactive({
      p <- prod(); shiny::req(p, length(clauses()))
      scope <- if (identical(input$scope, "subset") && !is.null(subset())) unique(unlist(subset()$groups)) else NULL
      pathways_rule_apply(p$scores, clauses(), scope = scope, elongation_only = isTRUE(input$elong))
    })
    rule_label <- shiny::reactive({
      l <- labels()
      paste(vapply(clauses(), function(cl) sprintf("%s %s %s%s", l[cl$module] %||% cl$module, switch(cl$op, top = "top", bottom = "bottom",
                                                    above = ">", below = "<"), format(cl$value), if (cl$op %in% c("top", "bottom")) "%" else ""),
                   ""), collapse = " & ")
    })
    preview <- shiny::reactive(pathways_rule_preview(rule(), meta()))
    rule_groups <- shiny::reactive(pathways_rule_groups(rule(), input$mode %||% "match", name = rule_label()))
    output$preview <- shiny::renderUI({
      pv <- preview(); g <- rule_groups()
      shiny::div(class = "pw-preview",
        shiny::tags$b(format(pv$n, big.mark = ",")), sprintf(" of %s libraries match, from %s studies.", format(pv$n_scope, big.mark = ","), pv$studies),
        if (!is.na(pv$top_share)) shiny::span(class = if (pv$top_share > 0.5) "pw-warn", sprintf(" Largest study %s: %d %% of the matches.",
                                                                                                    pv$top_study, round(100 * pv$top_share))),
        shiny::br(), "Groups sent: ", paste(sprintf("%s (%d)", names(g), lengths(g)), collapse = ", "),
        if (identical(input$mode, "within_study")) " (studies with >= 2 libraries on both sides)")
    })
    output$enriched <- rc_render_table({
      e <- preview()$enriched
      shiny::validate(shiny::need(!is.null(e) && nrow(e), "No metadata value is over-represented among the matches."))
      rc_table(e[, .(column, value, matches = in_match, `in scope` = in_scope, `fold enrichment` = round(fold, 2))], page_length = 8L)
    })
    subset_out <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$apply, {
      g <- tryCatch(rule_groups(), error = function(e) list())
      if (!length(g)) { shiny::showNotification("No library matches these rules.", type = "warning"); return() }
      subset_out(rc_subset(g, organism(), source = "pathway", label = paste("Pathways:", rule_label()),
                           recipe = list(rule = rule_label(), clauses = clauses(), mode = input$mode, scope = input$scope,
                                         elongation_only = isTRUE(input$elong))))
      shiny::showNotification(sprintf("Active selection: %s", paste(sprintf("%s (%d)", names(g), lengths(g)), collapse = ", ")), type = "message")
    })

    # ---- Compare groups ----
    groups <- shiny::reactive({ p <- prod(); shiny::req(p); global_groups(subset(), p$scores$Run) })
    gnames <- shiny::reactive(levels(droplevels(groups()$group)))
    output$compare_ui <- shiny::renderUI({
      g <- gnames()
      if (length(g) < 2L) return(rc_empty_state(paste("Comparisons need an active selection with at least two groups: build one in Select",
                                                      "(for example split by INHIBITOR or CONDITION) or with Select by pathway."), icon = "object-group"))
      keep <- function(x, d) if (isTRUE(x %in% g)) x else d
      shiny::tagList(
        shiny::div(class = "ca-row pw-row",
          shiny::selectInput(ns("ref"), "Reference group", g, keep(shiny::isolate(input$ref), g[1]), width = "240px"),
          shiny::selectInput(ns("cmp"), "Comparison group", g, keep(shiny::isolate(input$cmp), g[2]), width = "240px"),
          shiny::selectInput(ns("ctype"), "Score", pathways_score_types(), shiny::isolate(input$ctype) %||% "rel", width = "220px")),
        shiny::div(class = "pw-note", "Each dot: median over studies of the difference of group medians in studies that hold both groups;",
                   "bar: 90 % bootstrap interval over studies (>= 3 studies); open grey dot: no shared study (between-study difference,",
                   "confounded by protocol). Click a pathway for its libraries."),
        codon_atlas_plot_output(ns("compare_plot"), if (is_phone) 700 else 520),
        codon_atlas_plot_output(ns("group_plot"), 380))
    })
    comparison <- shiny::reactive({
      g <- gnames(); shiny::req(length(g) >= 2L, input$ref %in% g, input$cmp %in% g)
      shiny::validate(shiny::need(input$ref != input$cmp, "Choose two different groups."))
      pathways_compare(prod()$scores, groups(), input$ref, input$cmp, type = input$ctype %||% "rel")
    })
    output$compare_plot <- rc_render_plotly(pathways_compare_plot(comparison(), labels(), input$ref, input$cmp, is_phone))
    picked <- shiny::reactiveVal(NULL)
    shiny::observe({
      e <- plotly::event_data("plotly_click", source = "pathways_compare")
      if (length(e$customdata)) picked(as.character(e$customdata[[1]]))
    })
    output$group_plot <- rc_render_plotly({
      mo <- picked() %||% comparison()[order(-abs(diff))]$module[1]
      shiny::req(mo)
      pathways_group_plot(prod()$scores, groups(), mo, input$ctype %||% "rel", labels()[mo], rc_subset_group_colours(subset()), is_phone)
    })

    list(subset_out = shiny::reactive(subset_out()))
  })
}
