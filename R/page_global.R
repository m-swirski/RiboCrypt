# Level 3 of app v2, "Global / differential": each library of the selected subset reduced to
# features over all genes (R/global_metrics.R), shown as a scatter of any two metrics, as
# distributions per group and as a table; two groups compared on metrics, genes and codon
# dwell times (R/global_differential.R). A lasso selection goes back to the selector.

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
global_scatter_plot <- function(values, x, y, colour, is_cellphone = FALSE, source = "global_scatter") {
  labels <- global_metric_labels(c(x, y))
  ok <- is.finite(values[[x]]) & is.finite(values[[y]])
  pal <- global_palette(levels(colour))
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
global_group_box_plot <- function(values, metric, colour, ytitle = names(global_metric_labels(metric))) {
  ok <- is.finite(values[[metric]])
  pal <- global_palette(levels(colour))
  p <- plotly::plot_ly()
  for (l in levels(droplevels(colour[ok]))) {
    i <- ok & colour == l
    p <- plotly::add_trace(p, y = values[[metric]][i], type = "box", name = paste0(l, " (", sum(i), ")"),
                           marker = list(color = pal[[l]]), line = list(color = pal[[l]]),
                           boxpoints = "outliers", text = values$Run[i], hoverinfo = "y+text")
  }
  p <- plotly::layout(p, showlegend = FALSE, yaxis = list(title = ytitle, zeroline = FALSE))
  plotly::config(p, displaylogo = FALSE)
}

#' Codon dwell difference heatmap: sites (rows) by codons grouped by amino acid (columns)
#' @param res data.table from global_dwell_diff
#' @keywords internal
global_dwell_heatmap <- function(res) {
  cod <- unique(res[order(aa, codon), .(aa, codon)])
  sites <- levels(res$site)
  z <- matrix(NA_real_, length(sites), nrow(cod), dimnames = list(sites, cod$codon))
  z[cbind(match(as.character(res$site), sites), match(res$codon, cod$codon))] <- res$difference
  zz <- z; zz[] <- NA_real_
  zz[cbind(match(as.character(res$site), sites), match(res$codon, cod$codon))] <- res$z
  hover <- matrix(sprintf("%s (%s) at %s<br>difference %.3f<br>z %.1f", rep(cod$codon, each = length(sites)),
                          rep(cod$aa, each = length(sites)), rep(sites, nrow(cod)), z, zz), nrow = length(sites))
  lim <- max(abs(z), na.rm = TRUE)
  p <- plotly::plot_ly(x = paste0(cod$codon, " ", cod$aa), y = sites, z = z, type = "heatmap",
                       text = hover, hoverinfo = "text", zmin = -lim, zmax = lim,
                       colorscale = list(c(0, "#2166AC"), c(0.5, "#F7F7F7"), c(1, "#B2182B")),
                       colorbar = list(title = "log dwell<br>difference"))
  p <- plotly::layout(p, xaxis = list(title = "", tickangle = -90, tickfont = list(size = 9)),
                      yaxis = list(title = "Site"))
  plotly::config(p, displaylogo = FALSE)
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
  spin <- function(x) shinycssloaders::withSpinner(x, color = "#0dc5c1")
  metrics_tab <- shiny::tabPanel(
    "Library metrics",
    shiny::fluidRow(
      shiny::column(3, shiny::selectInput(ns("x"), "X metric", choices = NULL)),
      shiny::column(3, shiny::selectInput(ns("y"), "Y metric", choices = NULL)),
      shiny::column(3, shiny::selectInput(ns("colour"), "Colour by", choices = c(`Subset group` = "group"))),
      shiny::column(3, shiny::br(), shiny::actionButton(ns("send_lasso"), "Send lasso selection to selector"),
                    shiny::textOutput(ns("lasso_info")))),
    shiny::uiOutput(ns("product_note")),
    spin(plotly::plotlyOutput(ns("scatter"), height = "560px")),
    shiny::helpText("Pause scores: log2 mean P-sites per nt at Pro-Pro motifs (0 to 5 nt from the first Pro nt) and before",
                    "stop codons (the last two sense codons, -6 to 0 nt from the first stop-codon nt) relative to a CDS flank",
                    "(Pro-Pro: 90 to 300 nt downstream; stop: 58 to 148 nt upstream), pseudocount 0.5, from the collection",
                    "motif tables. Libraries with few P-sites there are noisy (see the depth metric). Raw pause scores",
                    "reflect the arrest protocol: compare libraries within studies (Differential tab).",
                    "Gene-set scores are mean log2(CPM + 1) of the set, minus the mean of the library's study."),
    shiny::h4("Distribution of the Y metric"),
    spin(plotly::plotlyOutput(ns("box"), height = "380px")),
    shiny::h4("Library metrics table"),
    spin(DT::DTOutput(ns("table"))))
  diff_tab <- shiny::tabPanel(
    "Differential",
    shiny::uiOutput(ns("group_note")),
    shiny::fluidRow(
      shiny::column(3, shiny::selectInput(ns("ref"), "Reference group", choices = NULL)),
      shiny::column(3, shiny::selectInput(ns("cmp"), "Comparison group", choices = NULL)),
      shiny::column(3, shiny::br(), shiny::checkboxInput(ns("within"), "Within study (BioProjects holding both groups)", TRUE))),
    shiny::h4("Library metrics: comparison minus reference"),
    spin(DT::DTOutput(ns("metric_diff"))),
    spin(plotly::plotlyOutput(ns("metric_diff_box"), height = "360px")),
    shiny::h4("Gene level (CDS counts, Welch t-test on log2 CPM, libraries as replicates)"),
    shiny::actionButton(ns("run_genes"), "Compute gene-level differences"),
    spin(plotly::plotlyOutput(ns("gene_plot"), height = "520px")),
    DT::DTOutput(ns("gene_table")),
    shiny::h4("Codon dwell time at the E, P and A sites"),
    shiny::uiOutput(ns("dwell_ui")))
  shiny::tabPanel(label, value = id, shiny::tabsetPanel(id = ns("tabs"), metrics_tab, diff_tab))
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
      shiny::div(class = "alert alert-secondary", "Library metrics are computed on the fly (no 5'TOP / ISR scores).",
                 rc_missing_product_message("library_metrics", "RiboCrypt.library_metrics"))
    })
    subset_hash <- shiny::reactive(if (is.null(subset())) "All" else subset()$hash)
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

    output$scatter <- plotly::renderPlotly({
      axes_ready()
      global_scatter_plot(values(), input$x, input$y, colour(), is_phone, source = ns("scatter"))
    }) |> shiny::bindCache(global_metrics_key(collection(), qc()), extra_key(), subset_hash(), input$x, input$y,
                           input$colour, is_phone)
    output$box <- plotly::renderPlotly({
      axes_ready()
      global_group_box_plot(values(), input$y, colour())
    }) |> shiny::bindCache(global_metrics_key(collection(), qc()), extra_key(), subset_hash(), input$y, input$colour)
    output$table <- DT::renderDT({
      v <- data.table::copy(values())
      num <- vapply(v, is.double, logical(1))
      for (j in names(v)[num]) data.table::set(v, j = j, value = signif(v[[j]], 4))
      DT::datatable(v, rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE))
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
                           recipe = list(level = "global", x = input$x, y = input$y)))
    })

    # Differential
    group_names <- shiny::reactive(levels(droplevels(values()$group)))
    shiny::observeEvent(group_names(), {
      g <- group_names()
      shiny::updateSelectInput(session, "ref", choices = g, selected = g[1])
      shiny::updateSelectInput(session, "cmp", choices = g, selected = g[min(2L, length(g))])
    })
    output$group_note <- shiny::renderUI({
      if (length(group_names()) < 2L) shiny::div(class = "alert alert-info",
        "Differential comparisons need a subset with at least two groups: build one in the selector.")
    })
    pair_ready <- shiny::reactive(shiny::req(length(group_names()) >= 2L, input$ref, input$cmp, input$ref != input$cmp))
    metric_diff <- shiny::reactive({
      pair_ready()
      global_metric_diff(values(), metric_names(), input$ref, input$cmp, isTRUE(input$within))
    }) |> shiny::bindCache(global_metrics_key(collection(), qc()), extra_key(), subset_hash(), input$ref, input$cmp, input$within)
    output$metric_diff <- DT::renderDT({
      d <- data.table::copy(metric_diff())
      d[, metric := names(global_metric_labels(metric))]
      for (j in c("median_ref", "median_cmp", "difference")) data.table::set(d, j = j, value = signif(d[[j]], 3))
      for (j in c("p_value", "fdr")) data.table::set(d, j = j, value = signif(d[[j]], 2))
      DT::datatable(d, rownames = FALSE, selection = list(mode = "single", selected = 1L),
                    options = list(pageLength = 10, scrollX = TRUE))
    })
    output$metric_diff_box <- plotly::renderPlotly({
      i <- input$metric_diff_rows_selected
      shiny::req(length(i) == 1L)
      m <- metric_diff()$metric[i]
      v <- global_pair_table(values(), input$ref, input$cmp, isTRUE(input$within))
      if (isTRUE(input$within)) v[, (m) := global_centre_by_study(get(m), study)]
      lab <- names(global_metric_labels(m))
      global_group_box_plot(v, m, factor(v$group, levels = c(input$ref, input$cmp)),
                            ytitle = if (isTRUE(input$within)) paste(lab, "(study-centred)") else lab)
    })

    gene_diff <- shiny::reactive({
      pair_ready()
      df <- collection()
      v <- global_pair_table(values(), input$ref, input$cmp, isTRUE(input$within))
      counts <- global_collection_counts(df)
      counts <- counts[, colnames(counts) %in% v$Run, drop = FALSE]
      global_gene_diff(global_counts_by_gene(counts, ORFik::symbols(df)), v, input$ref, input$cmp,
                       isTRUE(input$within))
    }) |> shiny::bindCache(ORFik::name(collection()), subset_hash(), input$ref, input$cmp, input$within) |>
      shiny::bindEvent(input$run_genes)
    output$gene_plot <- plotly::renderPlotly({
      p <- DEG_plot(data.table::copy(gene_diff()), add_search_bar = FALSE)
      if (is_phone) global_svg_traces(p) else p
    })
    output$gene_table <- DT::renderDT({
      d <- gene_diff()[, .(id, LFC, meanCounts, pvalue = signif(pvalue, 2), padj = signif(padj, 2), Regulation)]
      DT::datatable(d, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE))
    })

    dwell_path <- shiny::reactive(global_dwell_path(ORFik::name(collection()),
                                                    collection_dir = rc_collection_dir(collection())))
    output$dwell_ui <- shiny::renderUI({
      if (is.null(dwell_path())) {
        return(shiny::div(class = "alert alert-secondary",
          "Codon dwell comparison is off.", rc_missing_product_message("codon_dwell", "RiboCrypt.dwell_store")))
      }
      shiny::tagList(shiny::actionButton(ns("run_dwell"), "Compare codon dwell times"),
                     shinycssloaders::withSpinner(plotly::plotlyOutput(ns("dwell_plot"), height = "320px"), color = "#0dc5c1"),
                     shiny::helpText("Log dwell, comparison minus reference; z uses the coefficient standard errors",
                                     "(technical spread, not a P value). Codon effects are relative within each library,",
                                     "so interpret within-study differences."))
    })
    dwell_diff <- shiny::reactive({
      pair_ready(); shiny::req(dwell_path())
      v <- global_pair_table(values(), input$ref, input$cmp, isTRUE(input$within))
      global_dwell_diff(global_dwell_read(dwell_path()), v, input$ref, input$cmp, isTRUE(input$within))
    }) |> shiny::bindCache(dwell_path(), file.mtime(dwell_path()), subset_hash(), input$ref, input$cmp, input$within) |>
      shiny::bindEvent(input$run_dwell)
    output$dwell_plot <- plotly::renderPlotly(global_dwell_heatmap(dwell_diff()))

    list(subset_out = shiny::reactive(subset_out()))
  })
}
