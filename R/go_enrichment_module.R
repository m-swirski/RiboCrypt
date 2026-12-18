# GO enrichment panel of the Differential page ("Enrichment", under the volcano). Data layer: go_enrichment_data.R.
# Design: open_workspace/claude-megafst/go_enrichment_20261216/DESIGN.md sections 7 and 8b.
# Views: group selector (axis x direction, sizes in the labels), dot / lollipop plot of one group (representative terms,
# toggle: all terms), term x group heatmap of the contrast (default: RNA / Ribo / TE up and down + TE ranked; toggle: all
# groups), table of the stored rows with CSV downloads, g:Profiler / STRING links (public collections only), footer.
# Public (no experimental unlock, Håkon 2026-12-16). Missing or unreadable products give an empty state, never an error.

#' Enrichment panel: UI
#' @param id module id
#' @keywords internal
go_enrichment_ui <- function(id) {
  ns <- shiny::NS(id)
  spin <- function(x) rc_spinner(x, color = "#0dc5c1")
  shiny::div(class = "rc-diff-card rc-go", id = ns("panel"),
    shiny::tags$style(shiny::HTML(paste0(
      ".rc-go{padding:10px 14px}.rc-go h4{font-size:15px;font-weight:700;margin:2px 0 6px}",
      ".rc-go .rc-go-row{display:flex;flex-wrap:wrap;gap:4px 18px;align-items:flex-end}",
      ".rc-go .rc-go-row .form-group{margin-bottom:4px}.rc-go .checkbox{margin:4px 0}",
      ".rc-go .rc-go-links{font-size:12px;margin:4px 0}.rc-go .rc-go-links a{margin-right:14px}",
      ".rc-go .rc-go-foot{font-size:11.5px;color:#6b6a66;line-height:1.45;margin-top:8px;max-width:1100px}",
      ".rc-go .rc-go-note{font-size:12px;color:#6b6a66}"))),
    shiny::h4(shiny::icon("sitemap"), " Enrichment (GO)"),
    shiny::uiOutput(ns("status")),
    shiny::conditionalPanel(sprintf("output['%s'] == true", ns("ready")),
      shiny::div(class = "rc-go-row",
        shiny::div(style = "flex:1 1 420px; min-width:260px;",
                   shiny::selectizeInput(ns("group"), "Gene group", choices = NULL, width = "100%")),
        shiny::checkboxInput(ns("all_terms"), "All terms (no redundancy collapse)", FALSE),
        shiny::checkboxInput(ns("all_groups"), "Heatmap: all groups (regulation classes, rotated axes, RNA / Ribo ranked)", FALSE)),
      shiny::uiOutput(ns("links")),
      shiny::fluidRow(
        shiny::column(6, spin(plotly::plotlyOutput(ns("dot"), height = "480px")),
                      shiny::tags$small(class = "rc-go-note", "Click a term to mark its genes on the plot above (Pasted list overlay).")),
        shiny::column(6, spin(plotly::plotlyOutput(ns("heatmap"), height = "480px")))),
      shiny::div(style = "margin:8px 0;",
        shiny::downloadButton(ns("download"), "Filtered table (csv)", class = "btn-sm"),
        shiny::downloadButton(ns("download_all"), "All terms of this study (csv)", class = "btn-sm")),
      rc_table_output(ns("table")),
      shiny::div(class = "rc-go-foot", shiny::textOutput(ns("footer")))))
}

#' Enrichment panel: server
#' @param id module id
#' @param collection reactive ORFik collection experiment
#' @param study reactive study name (NULL when the contrast is not a stored study contrast)
#' @param contrast reactive contrast_id
#' @param index reactive differential index of the study (n_genes per measure) or NULL
#' @param results reactive function(contrast, measures) returning the differential results (for the link gene lists) or NULL
#' @param method reactive differential backend of the page (GO products are built on the default backend)
#' @return list(highlight = reactive list(term, genes) of the last clicked term, or NULL)
#' @keywords internal
go_enrichment_server <- function(id, collection, study, contrast, index = shiny::reactive(NULL), results = shiny::reactive(NULL),
                                 method = shiny::reactive(differential_default_method())) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    is_phone <- rc_session_is_cellphone(session)
    enabled <- shiny::reactive(go_enrichment_enabled(session))
    cname <- shiny::reactive({ shiny::req(collection()); ORFik::name(collection()) })
    organism <- shiny::reactive({ shiny::req(collection()); as.character(BiocGenerics::organism(collection())) })
    # missing / unreadable products (species without a GO build) -> NULL -> empty state, never an error
    prod <- shiny::reactive({
      shiny::req(enabled(), collection())
      st <- study()
      if (is.null(st) || !length(st) || !nzchar(st)) return(NULL)
      tryCatch(go_enrichment_load(rc_collection_dir(collection()), st), error = function(e) NULL)
    })
    src <- shiny::reactive({
      shiny::req(enabled(), collection())
      ref <- tryCatch(ORFik::refFolder(collection()), error = function(e) NULL)
      tryCatch(go_enrichment_store_source(ref, organism()), error = function(e) NULL)
    })
    groups <- shiny::reactive({
      p <- prod(); shiny::req(!is.null(p), contrast())
      go_enrichment_groups(p$groups, contrast(), tryCatch(index(), error = function(e) NULL))
    })
    ready <- shiny::reactive(isTRUE(enabled()) && !is.null(prod()) && isTRUE(nrow(groups()) > 0))
    output$ready <- ready
    shiny::outputOptions(output, "ready", suspendWhenHidden = FALSE)
    output$status <- shiny::renderUI({
      st <- study()
      if (is.null(st) || !length(st) || !nzchar(st)) return(shiny::tags$p(class = "rc-go-note", "Enrichment is shown for stored study contrasts (Contrast from: Study design)."))
      if (is.null(prod())) return(shiny::tags$p(class = "rc-go-note", sprintf("No GO enrichment product for %s yet.", sub("-[a-z_]+$", "", st))))
      if (!nrow(groups())) return(shiny::tags$p(class = "rc-go-note", "No GO enrichment for this contrast (not tested, or no gene groups)."))
      if (!identical(method(), differential_default_method()))
        return(shiny::tags$p(class = "rc-go-note", "Note: the enrichment uses the standard (edgeR QL) gene groups, not the conservative FDR mode."))
      NULL
    })
    shiny::observe({
      g <- groups()
      sel <- shiny::isolate(input$group)
      if (!isTRUE(sel %in% g$key)) sel <- go_enrichment_default_group(g)
      shiny::updateSelectizeInput(session, "group", choices = go_enrichment_group_choices(g), selected = sel)
    })
    row <- shiny::reactive({ g <- groups(); shiny::req(input$group %in% g$key); g[key == input$group] })

    dot <- shiny::reactive({
      r <- row()
      go_enrichment_dot_data(prod()$results, contrast(), r$key, n = if (isTRUE(input$all_terms)) 60L else 15L,
                             collapse = !isTRUE(input$all_terms))
    })
    # rendered widgets are cached app-wide (all sessions) by the content of the data they draw
    output$dot <- rc_render_plotly({
      r <- row()
      go_enrichment_plot_dot(dot(), ora = r$analysis == "ora", is_phone = is_phone, source = ns("dot"))
    }) |> shiny::bindCache("go_dot_v1", differential_hash(list(dot(), row()$analysis, is_phone, ns("dot"))))
    heat <- shiny::reactive(go_enrichment_heatmap_data(prod()$results, contrast(), go_enrichment_columns(groups(), isTRUE(input$all_groups))))
    output$heatmap <- rc_render_plotly(go_enrichment_plot_heatmap(heat(), is_phone = is_phone)) |>
      shiny::bindCache("go_heatmap_v1", differential_hash(list(heat(), is_phone)))

    table <- shiny::reactive({
      p <- prod(); want <- contrast()
      x <- data.table::copy(p$results[contrast_id == want])
      if (nrow(x)) {
        x[, group_label := go_enrichment_group_label(axis, group)]
        rec <- p$recurrence
        if (!is.null(rec) && all(c("axis", "group", "analysis", "term_id", "recurrence") %in% names(rec)))
          x[rec, recurrence := i.recurrence, on = c("axis", "group", "analysis", "term_id")]
        lead <- c("group_label", "ontology", "term_id", "name", "padj", "q_contrast", "fold", "t", "n_hits", "set_size", "n_group")
        data.table::setcolorder(x, c(intersect(lead, names(x)), setdiff(names(x), c(lead, "contrast_id")), "contrast_id"))
        data.table::setorder(x, padj)
      }
      x
    })
    output$table <- rc_render_table({
      x <- table()
      shiny::validate(shiny::need(nrow(x) > 0, "No stored term for this contrast."))
      rc_mem_cached("go_enrichment_table", differential_hash(list("go_table_v1", x)), function() {
        dbl <- names(x)[vapply(x, is.double, logical(1))]
        DT::formatSignif(rc_table(x, filter = "top", page_length = 10L, digits = NULL), dbl, digits = 3)
      }, max_n = 20L)
    })
    file_stem <- shiny::reactive(gsub("[^A-Za-z0-9._-]+", "_", paste0("RC_GO_enrichment_", study(), "_", contrast())))
    table_export <- shiny::reactive(differential_table_export(table(), input$table_rows_all, input$table_search, input$table_search_columns))
    output$download <- shiny::downloadHandler(filename = function() paste0(file_stem(), table_export()$suffix, ".csv"),
                                              content = function(file) data.table::fwrite(table_export()$data, file))
    output$download_all <- shiny::downloadHandler(filename = function() paste0(gsub("[^A-Za-z0-9._-]+", "_", paste0("RC_GO_enrichment_", study())), "_all.csv"),
                                                  content = function(file) data.table::fwrite(prod()$results, file))

    # external links: public collections only (local data never leaves the server); 1D / class groups, not ranked tests
    output$links <- shiny::renderUI({
      r <- row()
      if (go_enrichment_is_local(cname())) return(NULL)
      if (r$analysis != "ora") return(shiny::div(class = "rc-go-links rc-go-note", "External tools: choose an up / down group for a gene list link."))
      fn <- results()
      genes <- if (is.function(fn)) tryCatch(go_enrichment_group_genes(fn(contrast(), c("rna", "ribo", "te")), r$axis, r$group),
                                             error = function(e) character()) else character()
      if (!length(genes)) return(NULL)
      l <- go_enrichment_links(genes, go_enrichment_gprofiler_organism(organism()), go_enrichment_taxid(src(), organism()))
      shiny::div(class = "rc-go-links",
        sprintf("%s %s genes (FDR < 0.05):", format(length(genes), big.mark = ","), r$column),
        if (!is.na(l[["gprofiler"]])) shiny::tags$a(href = l[["gprofiler"]], target = "_blank", rel = "noopener", class = "rc-go-gprofiler",
                                                     "Open in g:Profiler", shiny::icon("arrow-up-right-from-square")),
        if (!is.na(l[["string"]])) shiny::tags$a(href = l[["string"]], target = "_blank", rel = "noopener", class = "rc-go-string",
                                                  "Open in STRING", shiny::icon("arrow-up-right-from-square")),
        shiny::tags$span(class = "rc-go-note", "(g:Profiler uses its own background, not the tested genes)"))
    })
    output$footer <- shiny::renderText(go_enrichment_footer_text(src(), row()))

    highlight <- shiny::reactiveVal(NULL)
    dot_click <- function() suppressWarnings(plotly::event_data("plotly_click", source = ns("dot"), session = session))
    shiny::observeEvent(dot_click(), {
      e <- dot_click()
      tid <- as.character(unlist(e$customdata))[1]
      d <- dot()
      i <- match(tid, d$term_id)
      if (!is.na(i)) highlight(list(term = d$name[i], term_id = tid, genes = strsplit(d$genes[i], ",", fixed = TRUE)[[1]]))
    })
    list(highlight = shiny::reactive(highlight()), enabled = enabled)
  })
}

#' Dot (lollipop) plot of one group: x = fold enrichment (ORA) or CAMERA t (ranked), size = genes, colour = -log10 FDR
#' @param d go_enrichment_dot_data()
#' @param ora logical
#' @keywords internal
go_enrichment_plot_dot <- function(d, ora = TRUE, title = NULL, is_phone = FALSE, source = "go_dot") {
  font <- list(family = "system-ui, sans-serif", size = 11, color = "#191919")
  if (is.null(d) || !nrow(d)) {
    return(plotly::layout(plotly::plot_ly(type = "scatter", mode = "markers", source = source),
                          annotations = list(list(text = "No enriched terms (FDR < 0.05)", showarrow = FALSE, x = 0.5, y = 0.5,
                                                  xref = "paper", yref = "paper", font = list(color = "#6b6a66"))),
                          xaxis = list(visible = FALSE), yaxis = list(visible = FALSE), font = font) |> plotly::config(displaylogo = FALSE))
  }
  base <- if (ora) 1 else 0
  if (isTRUE(is_phone)) d <- data.table::copy(d)[, label := make.unique(paste0(go_enrichment_wrap(name, 28L), " [", ontology, "]"), sep = " ")]
  lab <- factor(d$label, levels = unique(d$label))
  seg_x <- as.vector(rbind(base, d$x, NA)); seg_y <- as.vector(rbind(as.character(lab), as.character(lab), NA))
  sz <- 7 + 15 * sqrt(d$size_v / max(d$size_v, 1))
  genes <- vapply(strsplit(d$genes, ",", fixed = TRUE), function(g) paste(c(utils::head(g, 25), if (length(g) > 25) sprintf("... +%d", length(g) - 25)),
                                                                          collapse = ", "), "")
  hover <- sprintf("<b>%s</b> [%s]<br>%s<br>FDR %s (contrast-wide q %s)<br>%s<br>set size %d<br>genes: %s",
                   d$name, d$ontology, d$term_id, formatC(d$padj, format = "g", digits = 2),
                   formatC(d$q_contrast %||% NA_real_, format = "g", digits = 2),
                   if (ora) sprintf("fold %.2f: %d of %d group genes (expected %.1f)", d$fold, d$n_hits, d$n_group, d$expected) else
                     sprintf("CAMERA t %.2f, %s", d$t, d$direction),
                   d$set_size, gsub("(([^,]*,){8})", "\\1<br>", genes))
  cmax <- max(d$mlog, 2)
  p <- plotly::plot_ly(source = source) |>
    plotly::add_trace(type = "scatter", mode = "lines", x = seg_x, y = seg_y, line = list(color = "#d9d9d9", width = 1.5),
                      hoverinfo = "skip", showlegend = FALSE) |>
    plotly::add_trace(type = "scatter", mode = "markers", x = I(d$x), y = I(as.character(lab)), customdata = I(d$term_id),
                      text = I(hover), hoverinfo = "text", showlegend = FALSE,
                      marker = list(size = I(sz), color = I(d$mlog), cmin = -log10(0.05), cmax = cmax,
                                    colorscale = list(c(0, "#b6d5f8"), c(1, "#0e3d7e")), line = list(color = "white", width = 1),
                                    colorbar = list(title = list(text = "-log10 FDR", font = list(size = 11)), thickness = 10, len = 0.5)))
  plotly::layout(p, title = list(text = title %||% "", font = list(size = 12), x = 0, xanchor = "left"),
                 xaxis = list(title = if (ora) "fold enrichment (observed / expected)" else "CAMERA t (set vs rest)", zeroline = FALSE,
                              gridcolor = "#eeeeee"),
                 yaxis = list(title = "", categoryorder = "array", categoryarray = levels(lab), tickfont = list(size = if (is_phone) 9 else 10),
                              automargin = TRUE, showgrid = FALSE),
                 shapes = list(list(type = "line", x0 = base, x1 = base, y0 = 0, y1 = 1, yref = "paper", line = list(color = "#9c9c9c", width = 1))),
                 margin = list(l = 10, r = 10, t = 40, b = 40), font = font, hovermode = "closest", plot_bgcolor = "white") |>
    plotly::config(displaylogo = FALSE) |> plotly::event_register("plotly_click")
}

#' Term x group heatmap of a contrast: signed -log10 FDR, red up / blue down on a gray midpoint, dot = FDR 0.05-0.25
#' @param h go_enrichment_heatmap_data()
#' @keywords internal
go_enrichment_plot_heatmap <- function(h, is_phone = FALSE) {
  font <- list(family = "system-ui, sans-serif", size = 11, color = "#191919")
  if (is.null(h)) {
    return(plotly::layout(plotly::plot_ly(type = "heatmap"), font = font,
                          annotations = list(list(text = "No enriched terms in the shown groups", showarrow = FALSE, x = 0.5, y = 0.5,
                                                  xref = "paper", yref = "paper", font = list(color = "#6b6a66"))),
                          xaxis = list(visible = FALSE), yaxis = list(visible = FALSE)) |> plotly::config(displaylogo = FALSE))
  }
  lim <- max(abs(h$z), 2, na.rm = TRUE)
  rows <- factor(h$rows, levels = h$rows); cols <- h$columns
  p <- plotly::plot_ly() |>
    plotly::add_trace(type = "heatmap", z = h$z, x = cols, y = h$rows, text = h$hover, hoverinfo = "text", zmin = -lim, zmax = lim, zmid = 0,
                      xgap = 2, ygap = 2, colorscale = list(c(0, "#1757ac"), c(0.5, "#efefef"), c(1, "#c62a2b")),
                      colorbar = list(title = list(text = "signed<br>-log10 FDR", font = list(size = 11)), thickness = 10, len = 0.5))
  weak <- which(!is.na(h$padj) & h$padj >= 0.05, arr.ind = TRUE)
  if (nrow(weak)) p <- plotly::add_trace(p, type = "scatter", mode = "text", x = cols[weak[, 2]], y = h$rows[weak[, 1]], text = "\u00b7",
                                         textfont = list(size = 18, color = "#555555"), hoverinfo = "skip", showlegend = FALSE)
  plotly::layout(p, title = list(text = "Terms across gene groups", font = list(size = 12), x = 0, xanchor = "left"),
                 xaxis = list(side = "top", tickangle = -40, title = "", categoryorder = "array", categoryarray = cols, showgrid = FALSE),
                 yaxis = list(title = "", autorange = "reversed", tickfont = list(size = if (is_phone) 9 else 10), automargin = TRUE,
                              categoryorder = "array", categoryarray = levels(rows), showgrid = FALSE),
                 annotations = list(list(text = "red: enriched among up genes / set shifted up; blue: down<br>\u00b7 = 0.05 < FDR < 0.25; blank = not enriched",
                                         showarrow = FALSE, x = 0, y = -0.03, xref = "paper", yref = "paper", xanchor = "left", yanchor = "top",
                                         font = list(size = 10, color = "#6b6a66"))),
                 margin = list(l = 10, r = 10, t = 110, b = 50), font = font, plot_bgcolor = "white") |>
    plotly::config(displaylogo = FALSE)
}
