# Start codons (app v2 phase 3, tab value "tis_atlas", menu Meta-loci): page module and its profile plot.
# P-site peak at AUG and near-cognate codons, at annotated CDS starts and at codon occurrences in 5' leaders,
# with the -3 / +4 (Kozak) context. Initiation-inhibitor libraries (harringtonine, lactimidomycin) are the proper
# evidence for initiation and are shown as their own series next to elongation libraries (no drug, cycloheximide):
# the height of a start peak depends on the protocol.

#' Series of the page: protocol classes with fixed colours
#' @keywords internal
tis_atlas_protocols <- function() {
  list(labels = c(elongation = "Elongation libraries (no drug, cycloheximide)", initiation = "Initiation-inhibitor libraries (harringtonine, lactimidomycin)"),
       short = c(elongation = "Elongation", initiation = "Initiation inhibitor"),
       colors = c(elongation = "#2a78d6", initiation = "#eb6834"))
}

#' Colours of the codons in the profile view (fixed order)
#' @keywords internal
tis_atlas_codon_colors <- function() c(AUG = "#1f1f1d", CUG = "#2a78d6", GUG = "#1baf7a", UUG = "#eb6834", `other codons` = "#b5b4ae")

#' Profiles around the codon, one panel per protocol
#' @param profiles named list (protocol -> tis_atlas_profile() table)
#' @param is_phone logical: panels stacked
#' @return plotly object
#' @keywords internal
tis_atlas_profile_plot <- function(profiles, is_phone = FALSE) {
  ink <- codon_atlas_ink(); cols <- tis_atlas_codon_colors(); pr <- tis_atlas_protocols()
  profiles <- profiles[vapply(profiles, function(x) !is.null(x) && nrow(x) > 0 && any(is.finite(x$value)), logical(1))]
  shiny::validate(shiny::need(length(profiles) > 0, "No usable library in this selection."))
  panels <- lapply(seq_along(profiles), function(k) {
    d <- profiles[[k]]
    p <- plotly::plot_ly()
    for (s in unique(d$set)) {
      x <- d[set == s]
      p <- plotly::add_trace(p, x = x$position, y = x$value, type = "scatter", mode = "lines", name = s, legendgroup = s, showlegend = k == 1L,
                             line = list(color = cols[[s]] %||% "#5d5c58", width = if (s == "other codons") 1.5 else 2),
                             text = sprintf("<b>%s</b> position %+d<br>%.2f x upstream background<br>studies 25-75 %%: %.2f to %.2f", s, x$position,
                                            x$value, x$q25, x$q75), hoverinfo = "text")
    }
    plotly::layout(p, yaxis = list(title = "P-sites / upstream background", type = "log", gridcolor = ink$grid, zeroline = FALSE, tickmode = "array",
                                   tickvals = c(0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200), ticktext = c("0.1", "0.2", "0.5", "1", "2", "5", "10", "20", "50", "100", "200")),
                   xaxis = list(title = if (is_phone) "Position from the codon's first nt" else "P-site position relative to the first nt of the codon (nt)", gridcolor = ink$grid, zeroline = FALSE, dtick = 3),
                   annotations = list(list(xref = "paper", yref = "paper", x = 0, y = 1.02, xanchor = "left", yanchor = "bottom", showarrow = FALSE,
                                           text = paste0("<b>", pr$short[[names(profiles)[k]]], "</b>"), font = list(size = 12, color = ink$primary))))
  })
  p <- if (length(panels) == 1L) panels[[1]] else if (is_phone) plotly::subplot(panels, nrows = 2, shareX = TRUE, titleY = TRUE, titleX = TRUE, margin = 0.07)
       else plotly::subplot(panels, nrows = 1, titleY = TRUE, titleX = TRUE, margin = 0.06)
  p <- plotly::layout(p, legend = list(orientation = "h", y = if (is_phone) -0.14 else -0.22, x = 0))
  codon_atlas_finish(p, is_phone, "RC_start_profile", margin = list(l = 60, r = 12, t = 30, b = 60))
}

#' Start codon page: UI
#' @param id module id (also the navbar tab value)
#' @param label tab title
#' @return a tabPanel
#' @keywords internal
tis_atlas_ui <- function(id = "tis_atlas", label = "Start codons") {
  ns <- shiny::NS(id)
  views <- shiny::tabsetPanel(
    id = ns("view"), type = "pills",
    shiny::tabPanel("Start codons", value = "codons", icon = shiny::icon("play"),
      shiny::div(class = "ca-row", shinyWidgets::radioGroupButtons(ns("kozak"), "Leader sites with", size = "sm",
        choices = c(`Any -3 nucleotide` = "any", `-3 A or G` = "R", `-3 C or U` = "Y"), selected = "any")),
      shiny::div(class = "ca-note", "Dot: median over studies. Thick line: middle half of the studies. Thin line: 5 to 95 %.",
                 "\"Other codons\" are the remaining 54 codons in leaders: the baseline of a codon that is not a start."),
      codon_atlas_ui_output(ns("codons_ui"), "Loading the start codons...")),
    shiny::tabPanel("Context", value = "context", icon = shiny::icon("font"),
      shiny::div(class = "ca-note", "Annotated CDS starts by Kozak strength (strong: -3 A/G and +4 G; medium: one of the two; weak: neither),",
                 "and leader AUG, CUG, GUG, UUG and ACG by the -3 nucleotide."),
      codon_atlas_ui_output(ns("context_ui"), "Loading the contexts...")),
    shiny::tabPanel("Selection groups", value = "groups", icon = shiny::icon("object-group"),
      shiny::div(class = "ca-row", shinyWidgets::radioGroupButtons(ns("group_protocol"), "Libraries", size = "sm",
        choices = c(Elongation = "elongation", `Initiation inhibitor` = "initiation"), selected = "elongation")),
      codon_atlas_ui_output(ns("groups_ui"), "Loading the selection groups...")),
    shiny::tabPanel("Profile", value = "profile", icon = shiny::icon("chart-line"),
      shiny::div(class = "ca-note", "P-sites around leader AUG, CUG, GUG and UUG and around other codons, each leader scaled to its own mean,",
                 "relative to the upstream background, median over studies. Log axis."),
      codon_atlas_ui_output(ns("profile_ui"), "Loading the profile...")),
    shiny::tabPanel("Species", value = "species", icon = shiny::icon("earth-americas"), codon_atlas_ui_output(ns("species_ui"), "Loading the species comparison...")))
  shiny::tabPanel(
    label, value = id, icon = shiny::icon("play"), site_atlas_css(),
    shiny::div(class = "ca-page sa-page",
      shiny::div(class = "ca-head", shiny::h2(codon_atlas_title_output(ns("title"), "Start codons")),
                 shiny::p(class = "ca-sub", "Where ribosomes start: the P-site peak on AUG and on near-cognate codons (CUG, GUG, UUG, ...), at annotated CDS",
                          "starts and in 5' leaders, by sequence context, in the selected libraries.")),
      shiny::div(class = "alert alert-warning", style = "font-size:0.86rem;padding:6px 12px;margin:0 0 8px;max-width:980px",
        shiny::tags$b("The start peak depends on the protocol. "),
        "Only harringtonine and lactimidomycin libraries measure initiation; the two classes are never pooled here."),
      shiny::tags$details(class = "sa-estimator", shiny::tags$summary("How is this computed?"),
        shiny::p(style = "margin:0 0 6px", tis_atlas_estimator_text()),
        shiny::p(style = "margin:0", "Harringtonine and lactimidomycin hold initiating ribosomes at the start codon and let elongating ones run off.",
                 "In cycloheximide and no-drug libraries the peak at a start mixes initiation, the first slow elongation steps and drug artefacts.")),
      shiny::uiOutput(ns("status")),
      shiny::uiOutput(ns("headline")),
      shiny::div(class = "ca-controls",
        shiny::selectInput(ns("group"), "Libraries", choices = c(`All selected libraries` = "__all__"), width = "260px"),
        shiny::actionButton(ns("open_translons"), "Translons table", icon = shiny::icon("table-list"), class = "btn-sm btn-outline-secondary",
                            title = "Called translated ORFs (uORFs, N-terminal extensions, ...) of this organism"),
        rc_page_settings(ns("settings"), title = "Filters",
          shiny::selectInput(ns("quality"), "Quality filter", choices = rc_quality_choices(), selected = "standard", width = "220px"))),
      views,
      shiny::div(class = "ca-dl", shiny::downloadButton(ns("download"), "Download the shown table (csv)")),
      shiny::tags$details(class = "ca-foot", shiny::tags$summary("Method, exclusions and limits"),
        shiny::p("One transcript per gene, annotated 5' leaders only, all mappers, stored P-site coverage. Leader sites are every occurrence of",
                 "the codon at least 18 nt from the cap and from the CDS start; non-AUG codons within 2 nt of an AUG are left out; at",
                 "most 20,000 sites per class (fixed random sample). Each leader with at least 20 P-sites is scaled to its own mean, so a",
                 "highly expressed gene does not carry a class. The peak compares the first nucleotide of the codon with the same reading",
                 "frame 6 to 15 nt upstream; a library needs 40 P-sites at those background positions of a class."),
        shiny::p("A codon occurrence is not a start site: most leader CUG codons are never used, so the class average is far below the",
                 "peak of a real start. Compare codons with each other and with the \"other codons\" baseline; for called start sites and",
                 "translated ORFs use the Translons table. Trinucleotide counts in leaders follow base composition (AT-rich leaders have",
                 "more AUG-like codons): the peak is a ratio per site and does not depend on how many sites there are."),
        shiny::p("Excluded libraries: codon register flag, frame 0 not the best frame, low depth (quality filter), fewer than 500 background",
                 "P-sites in leaders, other drugs, mito, disome and 40S fractions. The study is the unit; no P values."))))
}

#' Start codon page: server
#'
#' @param id module id
#' @param subset reactive, rc_subset or NULL
#' @param collection reactive, ORFik experiment of the active collection
#' @param metadata data.frame or reactive (Run, INHIBITOR, FRACTION)
#' @param request reactive rc_view_request or NULL (level "tis_atlas")
#' @param browser_options unused (module contract)
#' @return list(current_view, view_request (Translons table), shown_table)
#' @keywords internal
tis_atlas_server <- function(id = "tis_atlas", subset = shiny::reactive(NULL), collection, metadata = NULL,
                             request = shiny::reactive(NULL), browser_options = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    is_phone <- rc_session_is_cellphone(session)
    pr <- tis_atlas_protocols()
    meta <- shiny::reactive(if (shiny::is.reactive(metadata)) metadata() else metadata)
    organism <- shiny::reactive({
      shiny::req(collection())
      as.character(BiocGenerics::organism(collection()))
    })
    output$title <- shiny::renderText(paste0("Start codons", if (!is.null(collection())) paste0(" · ", organism()) else ""))
    atlas <- shiny::reactive(tis_atlas_load(rc_collection_dir(collection()), organism(), ORFik::name(collection())))
    have <- shiny::reactive({
      a <- atlas()
      shiny::validate(shiny::need(!is.null(a), "No start codon data for this organism."))
      a
    })
    has_leader <- shiny::reactive(any(have()$classes$region == "5' leader"))
    values <- shiny::reactive(tis_atlas_values(have()))
    quality <- shiny::reactive(rc_quality_preset(subset(), rc_quality_table(collection()), preset = input$quality %||% "standard"))
    selections <- shiny::reactive(stats::setNames(lapply(names(pr$labels), function(p)
      site_atlas_selection(have()$runs, values()$depth, quality(), meta(), protocol = p, min_depth = tis_atlas_min_depth())), names(pr$labels)))
    used <- function(protocol, grp = input$group) {
      s <- selections()[[protocol]]
      s <- s[s$used == TRUE]
      # `grp`, not `group`: inside [.data.table a variable named like a column is the column
      if (!is.null(grp) && !identical(grp, "__all__") && grp %in% s$group) s <- s[as.character(s$group) == grp]
      s
    }
    groups <- shiny::reactive(levels(droplevels(rbind(selections()$elongation[used == TRUE], selections()$initiation[used == TRUE])$group)))
    shiny::observeEvent(groups(), {
      g <- groups()
      choices <- c(`All selected libraries` = "__all__", if (length(g) > 1L) stats::setNames(g, g))
      shiny::updateSelectInput(session, "group", choices = choices, selected = if (isTRUE(input$group %in% choices)) input$group else "__all__")
    })
    output$status <- shiny::renderUI({
      if (is.null(collection())) return(NULL)
      if (is.null(atlas())) return(shiny::tagList(
        rc_empty_state(paste0("No start codon data for ", organism(), " yet. Choose another species on Home."), icon = "play"),
        shiny::tags$details(class = "ca-foot", shiny::tags$summary("For administrators"),
          "Build it with inst/scripts/build_site_atlas.R into <collection>/app_products/ or point options(RiboCrypt.site_atlas = <dir>) at a staged build.")))
      el <- selections()$elongation; ini <- selections()$initiation
      n_sel <- if (is.null(subset())) nrow(el) else length(unique(rc_subset_runs(subset())))
      counts <- site_atlas_selection_counts(el, n_sel)
      n_ini <- sum(ini$used)
      other <- sum(el$why == "protocol") - n_ini
      fmt <- function(x) format(x, big.mark = ",")
      shiny::tagList(
        shiny::div(class = "ca-chips", style = "margin-bottom:4px",
          shiny::span(class = "ca-chip ca-main", shiny::tags$b(fmt(counts[["kept"]])), sprintf(" elongation libraries from %s studies", fmt(counts[["studies"]]))),
          shiny::span(class = "ca-chip", style = "background:#fbece5;color:#7a2a0e", shiny::tags$b(fmt(n_ini)),
                      sprintf(" initiation-inhibitor libraries from %s studies", fmt(data.table::uniqueN(ini$study[ini$used]))))),
        rc_quality_chips(counts, main = FALSE, extra = stats::setNames(list(max(other, 0L)), "left out: other drugs or fractions")),
        if (!identical(have()$source, "product")) shiny::div(class = "alert alert-secondary", style = "font-size:0.86rem;padding:8px 12px",
          "The start codon atlas product is not built for this collection: showing annotated CDS starts only, from the stored start-codon metaprofiles."))
    })
    summary_of <- function(protocol, classes, grp = input$group) {
      s <- used(protocol, grp)
      m <- values()$peak
      site_atlas_summary(m[match(s$Run, rownames(m)), intersect(classes, colnames(m)), drop = FALSE], s$study)
    }
    by_protocol <- function(classes) {
      out <- lapply(names(pr$labels), function(p) summary_of(p, classes))
      names(out) <- pr$short[names(pr$labels)]
      keep <- vapply(out, function(x) any(x$n_studies > 0), logical(1))
      shiny::validate(shiny::need(any(keep), "No usable library in this selection."))
      out[keep]
    }
    protocol_colors <- stats::setNames(pr$colors, pr$short[names(pr$colors)])
    output$headline <- shiny::renderUI({
      shiny::req(!is.null(atlas()))
      tiles <- list()
      for (p in names(pr$labels)) {
        s <- summary_of(p, c("CDS_ATG", "leader_ATG", "leader_CTG", "leader_TTG"))
        cds <- s[class == "CDS_ATG"]
        if (nrow(cds) && isTRUE(cds$n_studies > 0)) tiles <- c(tiles, list(site_atlas_tile(paste("Annotated CDS AUG ·", pr$short[[p]]),
          sprintf("%.1fx background", 2^cds$value), sprintf("studies 25-75 %%: %.1fx to %.1fx; %s studies", 2^cds$q25, 2^cds$q75, cds$n_studies))))
        d <- site_atlas_contrast(attr(s, "study"), "leader_CTG", "leader_TTG")
        if (d$n > 0) tiles <- c(tiles, list(site_atlas_tile(paste("Leader CUG against UUG ·", pr$short[[p]]), sprintf("%+.2f log2 (%.2fx)", d$median, 2^d$median),
          sprintf("CUG higher in %d of %d studies", d$n_higher, d$n), if (d$median > 0) "good")))
      }
      shiny::div(class = "sa-headline", tiles)
    })

    # Start codons
    codon_classes <- shiny::reactive({
      cc <- tis_atlas_codon_classes(have()$classes)
      k <- input$kozak %||% "any"
      if (k %in% c("R", "Y")) cc[grepl("^leader_", class), class := paste0(class, "_", k)]
      cc
    })
    codons_summaries <- shiny::reactive(by_protocol(codon_classes()$class))
    axis_title <- "log2 peak over the upstream background"
    output$codons_ui <- shiny::renderUI(codon_atlas_plot_output(ns("codons"), if (is_phone) 600 else 440))
    output$codons <- plotly::renderPlotly(site_atlas_dot_plot(codons_summaries(), codon_classes(), axis = axis_title, zero = 0, is_phone = is_phone,
                                                              colors = protocol_colors, filename = "RC_start_codons"))
    # Context
    context_classes <- shiny::reactive(tis_atlas_context_classes(have()$classes))
    context_summaries <- shiny::reactive(by_protocol(context_classes()$class))
    output$context_ui <- shiny::renderUI(codon_atlas_plot_output(ns("context"), if (is_phone) 680 else 440))
    output$context <- plotly::renderPlotly(site_atlas_dot_plot(context_summaries(), context_classes(), axis = axis_title, zero = 0, is_phone = is_phone,
                                                               colors = protocol_colors, filename = "RC_start_context"))
    # Selection groups
    group_summaries <- shiny::reactive({
      g <- utils::head(groups(), 4L)
      p <- input$group_protocol %||% "elongation"
      out <- stats::setNames(lapply(g, function(x) summary_of(p, codon_classes()$class, x)), g)
      out[vapply(out, function(x) any(x$n_studies > 0), logical(1))]
    })
    output$groups_ui <- shiny::renderUI({
      if (length(groups()) < 2L) return(rc_empty_state(paste("This view needs a selection with at least two groups that have usable",
        "libraries: build one in Select (for example split by TISSUE, CELL_LINE or CONDITION). Splitting by INHIBITOR is already done on this page."),
        icon = "object-group"))
      if (!length(group_summaries())) return(rc_empty_state("No usable library of this protocol class in the selection groups: switch the Libraries buttons above.",
                                                            icon = "filter"))
      codon_atlas_plot_output(ns("groups"), if (is_phone) 600 else 440)
    })
    output$groups <- plotly::renderPlotly(site_atlas_dot_plot(group_summaries(), codon_classes(), axis = axis_title, zero = 0, is_phone = is_phone,
                                                              filename = "RC_start_groups",
                                                              colors = codon_atlas_group_colors(names(group_summaries()), rc_subset_group_colours(subset()))))
    # Profile
    profiles <- shiny::reactive({
      cls <- have()$classes
      sets <- if (has_leader()) {
        l <- cls[region == "5' leader"]
        x <- list(AUG = l[codon == "ATG"]$class, CUG = l[codon == "CTG"]$class, GUG = l[codon == "GTG"]$class, UUG = l[codon == "TTG"]$class,
                  `other codons` = l[codon == "other"]$class)
        x[lengths(x) > 0]
      } else list(AUG = cls$class)
      stats::setNames(lapply(names(pr$labels), function(p) { s <- used(p); if (nrow(s)) tis_atlas_profile(have(), s, sets) }), names(pr$labels))
    })
    output$profile_ui <- shiny::renderUI(codon_atlas_plot_output(ns("profile"), if (is_phone) 640 else 420))
    output$profile <- plotly::renderPlotly(tis_atlas_profile_plot(profiles(), is_phone))
    # Species
    cons <- shiny::reactive(site_atlas_consensus("tis"))
    species_table <- shiny::reactive({
      x <- cons(); shiny::req(x)
      x <- x[measure == "peak_elongation" & class %in% c("leader_CTG", "leader_TTG")]
      w <- data.table::dcast(x, organism ~ class, value.var = c("value", "n_studies"))
      if (!all(c("value_leader_CTG", "value_leader_TTG") %in% names(w))) return(NULL)
      w <- w[is.finite(value_leader_CTG) & is.finite(value_leader_TTG)]
      w[, .(class = organism, value = value_leader_CTG - value_leader_TTG, n_studies = pmin(n_studies_leader_CTG, n_studies_leader_TTG))][order(-value)]
    })
    output$species_ui <- shiny::renderUI({
      x <- cons()
      if (is.null(x) || !nrow(x)) return(rc_empty_state("The cross-species comparison of start codons is not available yet.", icon = "earth-americas"))
      n <- data.table::uniqueN(x[measure == "peak_elongation"]$organism)
      shiny::tagList(
        shiny::div(class = "ca-note", "Collection-wide values of each organism with annotated 5' leaders (elongation libraries passing the filters, median",
                   "over studies; the selection is not applied). Left: leader CUG minus leader UUG peak (log2): above 0, CUG codons carry the",
                   "larger peak. Right: peak per codon. * fewer than three studies."),
        shiny::div(class = "sa-two",
          shiny::div(shiny::h5("Leader CUG against UUG (log2 difference)"), codon_atlas_plot_output(ns("species_index"), max(260, 60 + 19 * n))),
          shiny::div(shiny::h5("Peak per codon (log2 over background)"), codon_atlas_plot_output(ns("species_heat"), max(260, 70 + 19 * n)))))
    })
    output$species_index <- plotly::renderPlotly({
      t <- species_table(); shiny::req(t)
      ink <- codon_atlas_ink()
      lab <- paste0(codon_atlas_org_label(t$class), ifelse(t$n_studies < 3L, " *", ""))
      me <- t$class == codon_atlas_org_key(organism())
      lab[me] <- paste0("<b>", lab[me], "</b>")
      p <- plotly::plot_ly(x = t$value, y = lab, type = "bar", orientation = "h",
                           marker = list(color = ifelse(t$value >= 0, "#2a78d6", "#eb6834"), line = list(width = 0)),
                           text = sprintf("<b>%s</b><br>CUG - UUG: %+.2f log2<br>%s studies", codon_atlas_org_label(t$class), t$value, t$n_studies),
                           hoverinfo = "text", textposition = "none")
      p <- plotly::layout(p, yaxis = list(title = "", autorange = "reversed", type = "category", categoryorder = "array", categoryarray = lab,
                                          tickfont = list(size = if (is_phone) 9 else 11), automargin = TRUE),
                          xaxis = list(title = "log2 peak, CUG minus UUG", gridcolor = ink$grid, zerolinecolor = ink$secondary), bargap = 0.3)
      codon_atlas_finish(p, is_phone, "RC_start_species_index", margin = list(l = 20, r = 10, t = 10, b = 44))
    })
    output$species_heat <- plotly::renderPlotly({
      x <- cons()[measure == "peak_elongation"]
      cc <- tis_atlas_codon_classes(data.table::data.table(region = c("CDS start", rep("5' leader", 11)), codon = c("ATG", "ATG", tis_atlas_near_cognates(), "other")))
      cc[, label := gsub("<br>", " ", label)]
      ord <- species_table()
      x <- x[class %in% cc$class]
      site_atlas_species_plot(x, cc[, .(class, label)], codon_atlas_org_key(organism()), "log2 peak", TRUE, is_phone, order_by = "leader_CTG")
    })

    view_request <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$open_translons, {
      view_request(tryCatch(rc_view_request("translons", organism = organism()), error = function(e) NULL))
    })
    shown_table <- shiny::reactive({
      long <- function(l, name) data.table::rbindlist(lapply(names(l), function(n) data.table::data.table(x = n, l[[n]]))) |>
        data.table::setnames("x", name)
      switch(input$view %||% "codons",
        codons = long(codons_summaries(), "libraries"),
        context = long(context_summaries(), "libraries"),
        groups = data.table::data.table(libraries = input$group_protocol %||% "elongation", long(group_summaries(), "group")),
        profile = long(Filter(Negate(is.null), profiles()), "libraries"),
        species = cons())
    })
    output$download <- shiny::downloadHandler(
      filename = function() sprintf("RC_start_codons_%s_%s.csv", codon_atlas_org_key(organism()), input$view %||% "codons"),
      content = function(file) {
        d <- data.table::copy(shown_table())
        num <- vapply(d, is.double, logical(1))
        for (j in names(d)[num]) data.table::set(d, j = j, value = signif(d[[j]], 5))
        data.table::fwrite(d, file)
      })
    list(current_view = shiny::reactive(rc_view_request("tis_atlas", subset())), view_request = shiny::reactive(view_request()),
         shown_table = shown_table, selections = selections)
  })
}
