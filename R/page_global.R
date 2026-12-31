# Level 3 of app v2, "Global / differential": each library of the selected subset reduced to
# features over all genes (R/global_metrics.R), shown as a scatter of any two metrics, as
# distributions per group and as a table; two groups compared on metrics and genes
# (R/global_differential.R); codon dwell times moved to the Codon atlas page (R/codon_atlas_*.R).
# A lasso selection goes back to the selector.

#' Scatter of two library metrics, one point per library
#'
#' One trace holds all points (WebGL on desktop, SVG on phones: Android WebGL bug), coloured
#' per point; legend entries are empty helper traces.
#' @param values data.table(Run, study, <metrics>)
#' @param x,y character, metric columns
#' @param colour factor, one level per library (global_colour_factor)
#' @param is_cellphone logical
#' @param source character, plotly event source
#' @return plotly object
#' @keywords internal
global_scatter_plot <- function(values, x, y, colour, is_cellphone = FALSE, source = "global_scatter",
                                group_colours = NULL) {
  labels <- global_metric_labels(c(x, y))
  ok <- is.finite(values[[x]]) & is.finite(values[[y]])
  pal <- global_palette(levels(colour), group_colours)
  type <- if (is_cellphone) "scatter" else "scattergl"
  hover <- paste0(values$Run, "<br>", colour, "<br>", values$study)[ok]
  p <- plotly::plot_ly(source = source)
  p <- plotly::add_trace(p, x = values[[x]][ok], y = values[[y]][ok], type = type, mode = "markers",
                         customdata = values$Run[ok], text = hover, hoverinfo = "text", showlegend = FALSE,
                         marker = list(color = unname(pal[as.character(colour[ok])]),
                                       size = if (is_cellphone) 6 else 5, opacity = 0.75),
                         name = "libraries")
  n <- table(colour[ok])
  legend <- lapply(names(n)[n > 0], function(l) {
    list(type = "scatter", mode = "markers", x = list(NULL), y = list(NULL), hoverinfo = "skip",
         marker = list(color = pal[[l]], size = 8), name = paste0(l, " (", n[[l]], ")"), showlegend = TRUE)
  })
  p <- plotly::layout(p, dragmode = if (is_cellphone) "pan" else "lasso",
                      xaxis = list(title = names(labels)[1], zeroline = FALSE),
                      yaxis = list(title = names(labels)[2], zeroline = FALSE),
                      legend = list(itemclick = FALSE, itemdoubleclick = FALSE),
                      title = list(text = paste0(sum(ok), " libraries"), font = list(size = 13)))
  p <- plotly::config(p, displaylogo = FALSE,
                      toImageButtonOptions = list(format = "svg", filename = "RC_global_scatter"))
  p <- plotly::plotly_build(plotly::event_register(p, "plotly_selected"))
  p$x$data <- c(p$x$data, legend) # legend-only helper traces, added after the build (no data)
  p$x$layout$showlegend <- length(legend) > 1L
  p
}

#' Distribution of one metric per group (box plot, SVG: few traces)
#' @keywords internal
global_group_box_plot <- function(values, metric, colour, ytitle = names(global_metric_labels(metric)),
                                  group_colours = NULL) {
  ok <- is.finite(values[[metric]])
  pal <- global_palette(levels(colour), group_colours)
  p <- plotly::plot_ly()
  for (l in levels(droplevels(colour[ok]))) {
    i <- ok & colour == l
    p <- plotly::add_trace(p, y = values[[metric]][i], type = "box", name = paste0(l, " (", sum(i), ")"),
                           marker = list(color = pal[[l]]), line = list(color = pal[[l]]),
                           fillcolor = global_fill_colour(pal[[l]]),  # else plotly fills from its own colorway
                           boxpoints = "outliers", text = values$Run[i], hoverinfo = "y+text")
  }
  p <- plotly::layout(p, showlegend = FALSE, yaxis = list(title = ytitle, zeroline = FALSE))
  plotly::config(p, displaylogo = FALSE)
}

#' Translucent fill of a box in its group colour ("#rrggbb" -> "rgba(r,g,b,alpha)")
#' @keywords internal
global_fill_colour <- function(colour, alpha = 0.35) {
  rgb <- tryCatch(grDevices::col2rgb(colour), error = function(e) NULL)
  if (is.null(rgb)) return(colour)
  sprintf("rgba(%d,%d,%d,%s)", rgb[1, 1], rgb[2, 1], rgb[3, 1], format(alpha))
}

#' Use SVG traces (phones): turn scattergl into scatter in a built plotly object
#' @keywords internal
global_svg_traces <- function(p) {
  p <- plotly::plotly_build(p)
  p$x$data <- lapply(p$x$data, function(tr) { if (identical(tr$type, "scattergl")) tr$type <- "scatter"; tr })
  p
}

#' Metadata columns offered for colouring
#' @keywords internal
global_colour_columns <- function(metadata) {
  c(`Subset group` = "group",
    intersect(c("BioProject", "INHIBITOR", "CONDITION", "GENE", "CELL_LINE", "TISSUE", "FRACTION", "LIBRARYTYPE"),
              names(metadata)))
}

#' Global / differential level: UI
#' @param id module id
#' @param label tab title
#' @return a tabPanel
#' @keywords internal
global_ui <- function(id, label = "Global / differential") {
  ns <- shiny::NS(id)
  spin <- function(x) rc_spinner(x, color = "#0dc5c1")
  card <- function(title, ..., help = NULL) shiny::div(class = "rc-card",
    shiny::div(class = "rc-card-head", shiny::tags$h3(class = "rc-card-title", title),
               if (!is.null(help)) shiny::tags$details(class = "rc-global-help", shiny::tags$summary(shiny::icon("circle-info"), "About these metrics"),
                                                       shiny::div(class = "rc-note", help))),
    ...)
  pause_help <- shiny::tagList(
    "Pause scores: log2 mean P-sites per nt at Pro-Pro motifs (0 to 5 nt from the first Pro nt) and before",
    "stop codons (the last two sense codons, -6 to 0 nt from the first stop-codon nt) relative to a CDS flank",
    "(Pro-Pro: 90 to 300 nt downstream; stop: 58 to 148 nt upstream), pseudocount 0.5, from the collection",
    "motif tables. Libraries with few P-sites there are noisy (see the depth metric). Raw pause scores",
    "reflect the arrest protocol: compare libraries within studies (Differential tab).",
    "Gene-set scores are mean log2(CPM + 1) of the set, minus the mean of the library's study.")
  metrics_tab <- shiny::tabPanel(
    "Library metrics", icon = shiny::icon("gauge"),
    shiny::div(class = "rc-global-controls",
      shiny::div(shiny::selectInput(ns("x"), "X metric", choices = NULL)),
      shiny::div(shiny::selectInput(ns("y"), "Y metric", choices = NULL)),
      shiny::div(shiny::selectInput(ns("colour"), "Colour by", choices = c(`Subset group` = "group"))),
      shiny::div(class = "rc-global-lasso", shiny::actionButton(ns("send_lasso"), "Send lasso selection to selector", icon = shiny::icon("share")),
                 shiny::div(class = "rc-note", shiny::textOutput(ns("lasso_info"), inline = TRUE)))),
    shiny::uiOutput(ns("product_note")),
    card("One point per library", help = pause_help,
         spin(plotly::plotlyOutput(ns("scatter"), height = "560px"))),
    card("Distribution of the Y metric", spin(plotly::plotlyOutput(ns("box"), height = "380px"))),
    card("Library metrics table", spin(rc_table_output(ns("table")))))
  diff_tab <- shiny::tabPanel(
    "Differential", icon = shiny::icon("scale-unbalanced"),
    shiny::uiOutput(ns("groups_ui")),
    shiny::tags$h3(class = "rc-global-h", "Genes: differential expression"),
    differential_ui(ns("de")),
    shiny::uiOutput(ns("metric_diff_ui")),
    shiny::p(class = "rc-note", shiny::icon("table-cells-large"), "Codon dwell times of the subset groups, with study-aware intervals, are on the ",
             shiny::tags$a(href = "#", onclick = "var a=document.querySelector('a[data-value=\"codon_atlas\"]');if(a)a.click();return false;",
                           "Codon atlas"), " page."))
  shiny::tabPanel(label, value = id, icon = shiny::icon("magnifying-glass-chart"), global_css(),
                  shiny::tabsetPanel(id = ns("tabs"), metrics_tab, diff_tab))
}

#' Page-local styles of the Global / differential page
#' @keywords internal
global_css <- function() {
  shiny::tagList(rc_pages_style(), rc_states_css(), shiny::tags$style(shiny::HTML("
.rc-global-controls { display: grid; grid-template-columns: repeat(auto-fit, minmax(200px, 1fr)); gap: 4px 16px; align-items: end; margin: 12px 0 4px; }
.rc-global-controls .shiny-input-container { width: 100% !important; }
.rc-global-lasso { margin-bottom: 15px; }
.rc-global-lasso .rc-note { margin: 4px 0 0 0; }
.tab-pane[data-value='Library metrics'] > .rc-card, .tab-pane[data-value='Differential'] > .rc-card { margin-bottom: 16px; }
.rc-global-help > summary { cursor: pointer; font-size: 13px; color: var(--rc-muted, #74888a); list-style: none; }
.rc-global-help > summary::-webkit-details-marker { display: none; }
.rc-global-help > summary .fa, .rc-global-help > summary svg { margin-right: 5px; color: var(--rc-accent, #218477); }
.rc-global-help[open] { flex-basis: 100%; }
.rc-global-help .rc-note { max-width: 90ch; }
h3.rc-global-h { font-size: 18px; font-weight: 650; margin: 18px 0 8px 0; }
.rc-global-groups { margin-top: 8px; }
.rc-global-groups .rc-actions { margin-top: 6px; align-items: flex-end; }
.rc-global-groups .rc-actions .form-group { margin-bottom: 0; }")))
}

#' Global / differential level: server
#' @param id module id
#' @param subset reactive, rc_subset or NULL (all libraries as one group "All")
#' @param collection reactive, ORFik experiment of the all_samples-<Organism> collection
#' @param metadata data.frame (or reactive) with Run, BioProject and optional QC columns
#' @param browser_options named character vector (unused, module contract)
#' @return list(subset_out = reactive(rc_subset or NULL))
#' @keywords internal
global_server <- function(id, subset, collection, metadata, browser_options = NULL,
                          extra_metrics = shiny::reactive(NULL)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    is_phone <- rc_session_is_cellphone(session)
    meta <- shiny::reactive(if (shiny::is.reactive(metadata)) metadata() else metadata)
    qc <- shiny::reactive(global_qc_table(meta()))
    base_metrics <- shiny::reactive({
      shiny::req(collection())
      global_metrics_load(collection(), qc())
    }) |> shiny::bindCache(global_metrics_key(collection(), qc()))
    # Per-library metrics sent by other levels (meta-loci peak score), joined by Run.
    extra_key <- shiny::reactive(if (is.null(extra_metrics())) "none" else digest::digest(extra_metrics(), algo = "xxhash64"))
    metrics <- shiny::reactive(global_metrics_join(base_metrics(), extra_metrics())) |>
      shiny::bindCache(global_metrics_key(collection(), qc()), extra_key())
    output$product_note <- shiny::renderUI({
      shiny::req(collection())
      if (!is.null(global_metrics_path(ORFik::name(collection()), collection_dir = rc_collection_dir(collection())))) return(NULL)
      shiny::div(class = "rc-note", shiny::icon("hourglass-half"), "Library metrics are computed live for this collection (no 5'TOP / ISR scores).",
                 shiny::tags$details(shiny::tags$summary("For administrators"),
                                     rc_missing_product_message("library_metrics", "RiboCrypt.library_metrics")))
    })
    # libraries + group names, order and colours ("All" without a selection)
    subset_hash <- shiny::reactive(rc_subset_display_key(subset()))
    group_colours <- shiny::reactive(if (identical(input$colour, "group")) rc_subset_group_colours(subset()))
    values <- shiny::reactive({
      m <- metrics()
      v <- global_values(m, global_groups(subset(), m$Run), meta())
      shiny::validate(shiny::need(nrow(v) > 0, "No library of the subset is in this collection."))
      v
    }) |> shiny::bindCache(global_metrics_key(collection(), qc()), extra_key(), subset_hash())
    metric_names <- shiny::reactive(global_metric_names(metrics()))

    shiny::observeEvent(metric_names(), {
      m <- global_metric_labels(metric_names())
      pick <- function(want, i) if (want %in% m) want else m[min(i, length(m))]
      shiny::updateSelectInput(session, "x", choices = m, selected = pick("pause_TTS", 1L))
      shiny::updateSelectInput(session, "y", choices = m, selected = pick("pause_PP", 2L))
      shiny::updateSelectInput(session, "colour", choices = global_colour_columns(meta()))
    })
    colour <- shiny::reactive({
      shiny::req(input$colour)
      global_colour_factor(values(), meta(), input$colour)
    })
    axes_ready <- shiny::reactive(shiny::req(input$x %in% names(values()), input$y %in% names(values())))

    output$scatter <- rc_render_plotly({
      axes_ready()
      global_scatter_plot(values(), input$x, input$y, colour(), is_phone, source = ns("scatter"), group_colours = group_colours())
    }) |> shiny::bindCache(global_metrics_key(collection(), qc()), extra_key(), subset_hash(), input$x, input$y,
                           input$colour, is_phone)
    output$box <- rc_render_plotly({
      axes_ready()
      global_group_box_plot(values(), input$y, colour(), group_colours = group_colours())
    }) |> shiny::bindCache(global_metrics_key(collection(), qc()), extra_key(), subset_hash(), input$y, input$colour)
    output$table <- rc_render_table({
      v <- data.table::copy(values())
      rc_table(v, page_length = 15L, digits = 3L)
    })

    lasso_runs <- shiny::reactive({
      e <- plotly::event_data("plotly_selected", source = ns("scatter"))
      unique(as.character(unlist(e$customdata)))
    })
    output$lasso_info <- shiny::renderText({
      n <- length(lasso_runs()); if (n) paste(n, "libraries selected") else "Lasso libraries in the scatter"
    })
    subset_out <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$send_lasso, {
      runs <- lasso_runs()
      if (!length(runs)) {
        shiny::showNotification("Draw a lasso around libraries first.", type = "warning")
        return()
      }
      g <- global_groups(subset(), runs)
      subset_out(rc_subset(split(g$Run, droplevels(g$group)), BiocGenerics::organism(collection()),
                           source = "manual", label = "Global lasso selection",
                           recipe = list(level = "global", x = input$x, y = input$y),
                           colours = rc_subset_group_colours(subset())))  # the selection groups keep their colours
    })

    # Differential
    shiny::observe({  # ?level=global&tab=Differential opens the tab
      tab <- session$userData$rc_url_query$tab
      if (isTRUE(tab %in% c("Differential", "Library metrics"))) shiny::updateTabsetPanel(session, "tabs", selected = tab)
    }) |> shiny::bindEvent(TRUE, once = TRUE)
    group_names <- shiny::reactive(levels(droplevels(values()$group)))
    split_columns <- shiny::reactive(intersect(c("INHIBITOR", "TISSUE", "CELL_LINE", "FRACTION", "CONDITION", "BioProject"), names(meta())))
    # Fewer than two groups: a card with an in-place split (workflow spec T13) instead of empty selects.
    # QA 2026-12-14 12: the prompt is shown only for the live selection-groups contrast; with a study contrast the
    # same setup stays one click away (collapsed) instead of a callout above a usable result
    # The pair of a share link (dref, dcmp, dwithin) is used until the page has its own choice; a choice that is still
    # possible is kept when the groups are drawn again
    url <- session$userData$rc_url_query %||% list()
    output$groups_ui <- shiny::renderUI({
      g <- group_names()
      if (length(g) < 2L) {
        setup <- shiny::div(class = "rc-actions",
          shiny::selectInput(ns("split_by"), "Split the selection by", choices = c(`Choose a column` = "", split_columns()), width = "220px"),
          shiny::actionButton(ns("edit_selection"), "Edit selection", icon = shiny::icon("filter"), class = "btn-outline-secondary btn-sm"))
        if (!identical(input[["de-source"]], "groups"))
          return(shiny::tags$details(class = "rc-global-groups rc-global-groups-ondemand", style = "margin:4px 0 8px; font-size:13px;",
            shiny::tags$summary(shiny::icon("object-group"), " Compare two groups of the selection (set up groups)"),
            shiny::div(class = "rc-note", "Study contrasts work without groups; a group comparison needs the selection split in two or more groups."),
            setup))
        return(shiny::div(class = "rc-card rc-empty rc-global-groups", role = "status",
          shiny::div(class = "rc-empty-icon", `aria-hidden` = "true", shiny::icon("object-group")),
          shiny::div(
            shiny::tags$p(class = "rc-empty-text", shiny::tags$b("Comparisons need two groups."),
                          " Split the selection here, or use a study contrast below (they work without groups)."),
            setup)))
      }
      pair <- global_pair_choice(g, shiny::isolate(input$ref) %||% url$dref, shiny::isolate(input$cmp) %||% url$dcmp)
      shiny::fluidRow(
        shiny::column(3, shiny::selectInput(ns("ref"), "Reference group", choices = g, selected = pair$ref)),
        shiny::column(3, shiny::selectInput(ns("cmp"), "Comparison group", choices = setdiff(g, pair$ref), selected = pair$cmp)),
        shiny::column(3, shiny::br(), shiny::checkboxInput(ns("within"), "Within study (studies holding both groups)",
                                                           shiny::isolate(input$within) %||% !identical(url$dwithin, "0"))),
        shiny::column(3, shiny::div(style = "margin-top:26px;", shiny::uiOutput(ns("fairness")))))
    })
    # Do the compared groups share studies / is the contrast confounded: builder F2's badge
    # (R/rc_subset_report.R): green "Paired", amber "Partly paired", red "Confounded with study".
    output$fairness <- shiny::renderUI({
      if (is.null(subset())) return(NULL)
      tryCatch(rc_subset_fairness_badge(subset(), meta()), error = function(e) NULL)
    })
    # Never the same group twice: the comparison choices leave out the reference.
    shiny::observeEvent(input$ref, {
      g <- setdiff(group_names(), input$ref)
      shiny::updateSelectInput(session, "cmp", choices = g, selected = if (isTRUE(input$cmp %in% g)) input$cmp else g[1])
    })
    shiny::observeEvent(input$split_by, {
      shiny::req(nzchar(input$split_by))
      v <- values()
      parts <- global_split_groups(v$Run, meta(), input$split_by)
      if (length(parts) < 2L) {
        shiny::showNotification(sprintf("%s has one value in this selection: choose another column.", input$split_by), type = "warning")
        return()
      }
      subset_out(rc_subset(parts, BiocGenerics::organism(collection()), source = "metadata",
                           label = paste("Split by", input$split_by), recipe = list(level = "global", split_by = input$split_by)))
    })
    shiny::observeEvent(input$edit_selection, rc_switch_tab(session$rootScope(), "Observatory"))
    pair_ready <- shiny::reactive(shiny::req(length(group_names()) >= 2L, input$ref, input$cmp, input$ref != input$cmp))
    output$metric_diff_ui <- shiny::renderUI({
      if (length(group_names()) < 2L) return(NULL)
      shiny::tagList(shiny::tags$h3(class = "rc-global-h", "Library metrics: comparison minus reference"),
                     rc_spinner(rc_table_output(ns("metric_diff")), color = "#0dc5c1"),
                     rc_spinner(plotly::plotlyOutput(ns("metric_diff_box"), height = "360px"), color = "#0dc5c1"))
    })
    de <- differential_server("de", subset = subset, collection = collection, metadata = meta,
                              pair = shiny::reactive(if (length(group_names()) >= 2L && shiny::isTruthy(input$ref) && shiny::isTruthy(input$cmp) && input$ref != input$cmp)
                                list(ref = input$ref, cmp = input$cmp, within = isTRUE(input$within))),
                              active = shiny::reactive(identical(input$tabs, "Differential")),
                              # private Translation atlas: read by the module only in an unlocked session
                              te_atlas_dir = tryCatch(translation_data_dir(browser_options), error = function(e) NULL))
    metric_diff <- shiny::reactive({
      pair_ready()
      global_metric_diff(values(), metric_names(), input$ref, input$cmp, isTRUE(input$within))
    }) |> shiny::bindCache(global_metrics_key(collection(), qc()), extra_key(), subset_hash(), input$ref, input$cmp, input$within)
    output$metric_diff <- rc_render_table({
      d <- data.table::copy(metric_diff())
      d[, metric := names(global_metric_labels(metric))]
      for (j in c("median_ref", "median_cmp", "difference")) data.table::set(d, j = j, value = signif(d[[j]], 3))
      for (j in c("p_value", "fdr")) data.table::set(d, j = j, value = signif(d[[j]], 2))
      rc_table(d, selection = list(mode = "single", selected = 1L), page_length = 10L, digits = NULL)
    })
    output$metric_diff_box <- rc_render_plotly({
      i <- input$metric_diff_rows_selected
      shiny::req(length(i) == 1L)
      m <- metric_diff()$metric[i]
      v <- global_pair_table(values(), input$ref, input$cmp, isTRUE(input$within))
      if (isTRUE(input$within)) v[, (m) := global_centre_by_study(get(m), study)]
      lab <- names(global_metric_labels(m))
      global_group_box_plot(v, m, factor(v$group, levels = c(input$ref, input$cmp)),
                            ytitle = if (isTRUE(input$within)) paste(lab, "(study-centred)") else lab)
    })


    list(subset_out = shiny::reactive(subset_out()), view_request = de$view_request, gene = de$gene)
  })
}

#' Reference and comparison group: the wanted ones when the selection has them, else the first two groups
#' @param groups character, group names (at least two)
#' @param ref,cmp character(1) or NULL
#' @return list(ref, cmp), two different groups
#' @keywords internal
global_pair_choice <- function(groups, ref = NULL, cmp = NULL) {
  known <- function(x) is.character(x) && length(x) == 1L && x %in% groups
  if (!known(cmp)) cmp <- NULL
  ref <- if (known(ref)) ref else setdiff(groups, cmp)[1]
  list(ref = ref, cmp = if (!is.null(cmp) && cmp != ref) cmp else setdiff(groups, ref)[1])
}

#' Groups of libraries from one metadata column (in-place split of the Differential tab)
#' @param runs character, libraries of the selection
#' @param metadata data.frame with Run and `column`
#' @param column character
#' @param max_groups integer, the largest groups are kept
#' @return named list of Run vectors (empty values left out)
#' @keywords internal
global_split_groups <- function(runs, metadata, column, max_groups = 8L) {
  v <- as.character(metadata[[column]][match(runs, metadata$Run)])
  ok <- !is.na(v) & nzchar(trimws(v))
  parts <- split(runs[ok], trimws(v[ok]))
  parts[utils::head(order(-lengths(parts)), max_groups)]
}
