#' Lazy coding-region comparison workspace.
#' @noRd
megabrowser_translon_ui <- function(ns) {
  tabPanel("Translon enrichment", value = "Translon enrichment", icon = icon("arrow-up-right-dots"),
    div(class = "mega-layout-controls",
      selectizeInput(ns("translon_pair"), "Coverage ratio", choices = NULL),
      tags$span(icon("info-circle"), role = "img", `aria-label` = "Statistical interpretation",
        title = "Raw mean coverage per nucleotide; no pseudocount. Zero ratios are counted in statistics but omitted from log2 boxes. Quartiles and Rank_biserial describe libraries (no test: libraries of a study are not replicates). P compares the group with the other libraries inside the same study (difference of log2 median ratios per study, Wilcoxon signed-rank over studies, BH over all pairs and groups), only from 6 paired studies. Exploratory when the groups are k-means clusters: they are built from the same coverage."),
      downloadButton(ns("translon_ratios_csv"), "Library ratios CSV"),
      downloadButton(ns("translon_stats_csv"), "Statistics CSV"),
      downloadButton(ns("translon_regions_csv"), "Regions CSV")),
    tabsetPanel(tabPanel("Ratios", icon = icon("percent"), uiOutput(ns("translon_status")), plotlyOutput(ns("translon_ratios_plot"))),
      tabPanel("Cluster statistics", icon = icon("calculator"), rc_table_output(ns("translon_statistics"))),
      tabPanel("Regions", icon = icon("location-dot"),
        actionButton(ns("translon_add_region"), label = NULL, icon = icon("plus"),
          title = "Add transcript region", `aria-label` = "Add transcript region"),
        rc_table_output(ns("translon_regions")))))
}

#' Log ratios omit zeros/undefined values; the statistics table retains their counts.
#' @noRd
megabrowser_translon_ratio_plot <- function(ratios) {
  finite <- ratios[is.finite(Log2_ratio)]
  validate(need(nrow(finite) > 0L, "No positive, finite ratios for this pair. See Cluster statistics for zero and undefined counts."))
  plotly::plot_ly(finite, x = ~Group, y = ~Log2_ratio, type = "box", boxpoints = FALSE,
    text = ~Run, hoverinfo = "y", source = "mb_translons") %>%
    plotly::layout(xaxis = list(title = "Group", type = "category", categoryorder = "array", categoryarray = unique(ratios$Group)), yaxis = list(title = "log2 coverage-density ratio"),
      shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = 0, y1 = 0,
                         line = list(dash = "dot", color = "#777777"))))
}

#' Tab gate is outside the cache so background observers cannot start the analysis.
#' @noRd
megabrowser_translon_outputs <- function(input, output, session, controller, table, grouped, workspace = NULL) {
  if (is.null(workspace)) workspace <- megabrowser_translon_workspace(controller, table)
  custom <- workspace$custom
  raw <- workspace$raw
  # QA7-H01: the effective run-to-group mapping is part of the key (regrouping the same runs must recompute)
  group_key <- reactive(megabrowser_translon_group_key(grouped()$meta, colnames(table()$table)))
  cached <- reactive(megabrowser_translon_analysis(controller(), table(), grouped(), custom(), raw())) %>%
    bindCache("translon-ratios-v2", controller()$table_hash, controller()$table_plot_hash, custom(), group_key())
  analysis <- reactive({req(identical(input$mb_tabs, "Translon enrichment")); cached()})
  megabrowser_user_region_events(input, session, custom, raw, workspace$regions)
  observeEvent(analysis(), {
    result <- analysis()
    labels <- setNames(result$regions$Labels, result$regions$Region)
    choices <- megabrowser_translon_pair_choices(result$pairs, labels)
    selected <- isolate(input$translon_pair)
    if (!length(selected) || !selected %in% choices) selected <- choices[1]
    updateSelectizeInput(session, "translon_pair", choices = choices, selected = selected, server = TRUE)
  })
  selected_ratios <- reactive({result <- analysis(); req(input$translon_pair); result$ratios[Pair == input$translon_pair]})
  selected_stats <- reactive({result <- analysis(); req(input$translon_pair); result$statistics[Pair == input$translon_pair]})
  output$translon_ratios_plot <- renderPlotly(megabrowser_translon_ratio_plot(selected_ratios()))
  output$translon_statistics <- rc_render_table(rc_table(selected_stats(), page_length = 10L, digits = 3L))
  output$translon_regions <- rc_render_table(rc_table(analysis()$regions, page_length = 10L))
  output$translon_ratios_csv <- megabrowser_csv_download(reactive(analysis()$ratios), "translon-ratios")
  output$translon_stats_csv <- megabrowser_csv_download(reactive(analysis()$statistics), "translon-statistics")
  output$translon_regions_csv <- megabrowser_csv_download(reactive(analysis()$regions), "translon-regions")
  # QA7-H06/H07: explain an unavailable result on the Ratios panel and disable the exports with the reason
  state <- reactive(megabrowser_translon_state(analysis))
  output$translon_status <- renderUI({
    current <- state()
    if (current$ok) return(NULL)
    div(class = "text-muted mega-translon-status", role = "status", current$reason)
  })
  observe(megabrowser_translon_exports_enable(session, state()), priority = -10)
  invisible(analysis)
}

#' Shared lazy raw coverage and custom regions for enrichment and display.
#' @noRd
megabrowser_translon_workspace <- function(controller, table) {
  # QA7-H03: user regions are kept per transcript (and display range), so a redraw of the same
  # transcript keeps them; another transcript starts empty and returning restores its regions.
  store <- reactiveVal(list())
  custom <- function(value) {
    if (missing(value)) {
      regions <- store()[[megabrowser_user_region_key(controller())]]
      return(if (is.null(regions)) list() else regions)
    }
    key <- megabrowser_user_region_key(isolate(controller()))
    current <- isolate(store())
    current[[key]] <- value
    store(current)
    invisible(value)
  }
  raw <- reactive(as.matrix(load_collection(controller()$table_path, columns = colnames(table()$table))))
  regions <- reactive({
    base <- megabrowser_translon_regions(megabrowser_translon_panel(controller()), names(controller()$annotation))
    result <- c(base, custom())
    names(result) <- paste0("R", seq_along(result))
    result
  })
  list(custom = custom, raw = raw, regions = regions)
}

#' Modal errors remain visible without discarding the entered values.
#' @noRd
megabrowser_user_region_events <- function(input, session, custom, raw, regions = NULL) {
  observeEvent(input$translon_add_region, {
    showModal(modalDialog(title = "Add transcript region",
      textInput(session$ns("translon_region_label"), "Label", paste0("UR", length(custom()) + 1L)),
      textInput(session$ns("translon_region_coordinates"), "Transcript coordinates", placeholder = "40:80"),
      uiOutput(session$ns("translon_region_error")),
      footer = tagList(modalButton("Cancel"), actionButton(session$ns("translon_region_save"), "Add region"))))
  })
  error <- reactiveVal(NULL)
  output <- session$output
  output$translon_region_error <- renderUI({req(error()); div(class = "text-danger", role = "alert", error())})
  observeEvent(input$translon_add_region, error(NULL))
  observeEvent(input$translon_region_save, {
    region <- tryCatch(megabrowser_user_region(input$translon_region_coordinates,
      input$translon_region_label, nrow(raw()),
      existing = megabrowser_existing_region_labels(custom, regions)), error = function(e) {error(conditionMessage(e)); NULL})
    if (is.null(region)) return()
    custom(append(custom(), list(region)))
    removeModal()
  })
}

#' Key of the user regions: transcript and displayed coordinate range (QA7-H03)
#' @noRd
megabrowser_user_region_key <- function(controller) {
  region <- controller$display_region
  width <- tryCatch(sum(BiocGenerics::width(region)), error = function(e) NA_integer_)
  paste(controller$id, width, controller$viewMode, sep = "|")
}

#' Labels a new user region must not repeat (QA7-H05)
#' @noRd
megabrowser_existing_region_labels <- function(custom, regions = NULL) {
  current <- if (!is.null(regions)) tryCatch(regions(), error = function(e) custom()) else custom()
  labels <- as.character(unlist(lapply(current, `[[`, "labels"), use.names = FALSE))
  if (!length(labels)) return(character())
  unique(trimws(unlist(strsplit(labels, ", ", fixed = TRUE), use.names = FALSE)))
}

#' Ratio picker choices; duplicated display labels get the region id (QA7-H05)
#' @noRd
megabrowser_translon_pair_choices <- function(pairs, labels) {
  dup <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
  labels[dup] <- paste0(labels[dup], " [", names(labels)[dup], "]")
  setNames(pairs$Pair, paste(labels[pairs$Numerator], labels[pairs$Denominator], sep = " / "))
}

#' Whether the translon result can be shown and exported, else why not (QA7-H06/H07)
#' @noRd
megabrowser_translon_state <- function(analysis) {
  result <- tryCatch(analysis(), error = function(e) e)
  if (inherits(result, "error")) {
    reason <- conditionMessage(result)
    if (!nzchar(reason)) reason <- "No translon enrichment result yet: open this tab after a plot has been drawn."
    return(list(ok = FALSE, reason = reason))
  }
  if (is.null(result$ratios) || !nrow(result$ratios))
    return(list(ok = FALSE, reason = "No eligible libraries: no library passes the current filters (e.g. minimum reads)."))
  list(ok = TRUE, reason = "")
}

#' @noRd
megabrowser_translon_exports_enable <- function(session, state,
    ids = c("translon_ratios_csv", "translon_stats_csv", "translon_regions_csv")) {
  ok_titles <- c(translon_ratios_csv = "Per-library region ratios of the current result",
                 translon_stats_csv = "Group statistics of the current result",
                 translon_regions_csv = "Compared regions of the current result")
  for (id in ids) {
    title <- if (state$ok) ok_titles[[id]] else paste("Unavailable:", state$reason)
    shinyjs::toggleState(id, condition = state$ok)
    shinyjs::runjs(sprintf(
      "(function(){var e=document.getElementById(%s); if(e){e.title=%s; e.setAttribute('aria-disabled', %s);}})();",
      jsonlite::toJSON(session$ns(id), auto_unbox = TRUE), jsonlite::toJSON(title, auto_unbox = TRUE),
      jsonlite::toJSON(if (state$ok) "false" else "true", auto_unbox = TRUE)))
  }
  invisible(state$ok)
}
