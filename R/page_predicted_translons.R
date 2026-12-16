# Translons page (app v2): Atlas (species overview), Table (classes, filters, plots), Card (one
# translon: evidence, start-site support, conservation, jumps) and Downloads. Pure helpers live in
# translon_atlas.R, translon_table.R, translon_evidence.R, translon_card.R and
# predicted_translons_helpers.R; this file is the thin Shiny module.

#' Experiments supported by the Predicted Translons page.
#' @noRd
predicted_translons_experiments <- function(all_exp) {
  all_exp[grep("all_merged", name), ][libtypes == "RFP", ][
    grep("Escherichia_coli", name, invert = TRUE), ]
}

#' Styles of the Translons page
#' @keywords internal
predicted_translons_css <- function() {
  tags$style(HTML("
    .rc-translon-toolbar { display: flex; flex-wrap: wrap; align-items: flex-end; gap: 12px 32px; padding: 4px 0 10px; }
    .rc-translon-study-group { flex: 1 1 360px; min-width: 0; max-width: 560px; }
    .rc-translon-study { display: flex; align-items: center; gap: 8px; min-width: 0; }
    .rc-translon-study .shiny-input-container { flex: 1; min-width: 0; width: auto !important; margin: 0 !important; }
    .rc-translon-toolbar .selectize-control { margin-bottom: 0; }
    .rc-translon-simplified { display: flex; align-items: center; min-height: 38px; }
    .rc-translon-simplified .shiny-input-container { width: auto; margin: 0 !important; }
    .rc-translon-toolbar .checkbox { margin: 0; }
    .rc-translon-toolbar .checkbox label { display: inline-flex; align-items: center; gap: 6px; margin: 0; }
    .rc-translon-toolbar .checkbox input[type=checkbox] { margin: 0; position: static; }
    .rc-translon-toolbar > .rc-translon-study-group > label { font-weight: 500; margin-bottom: 4px; }
    .rc-translon-toolbar .text-muted { line-height: 1.4; }
    .datatables.rc-table-wrap[id$='-translon_table'], .datatables.rc-table-wrap[id$='-atlas_table'] { max-height: none; overflow-y: visible; }
    @media (max-width: 600px) { .rc-translon-toolbar { gap: 8px 16px; } .rc-translon-kpi { min-width: 0; flex: 1 1 40%; } }
    .rc-translon-downloads { display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 8px; }
    .rc-translon-downloads .rc-translon-excel { background-color: #217346 !important; border-color: #217346 !important; color: white !important; }
    .rc-translon-downloads .rc-translon-excel:hover, .rc-translon-downloads .rc-translon-excel:focus { background-color: #185c37 !important; border-color: #185c37 !important; }
    .rc-translon-kpis { display: flex; flex-wrap: wrap; gap: 10px; margin: 4px 0 10px; }
    .rc-translon-kpi { background: #f6f9fc; border-radius: 10px; padding: 6px 14px; min-width: 120px; }
    .rc-translon-kpi b { display: block; font-size: 1.35em; color: #1f4e79; }
    .rc-translon-kpi span { font-size: 0.8em; color: #666; }
    .rc-translon-chips .checkbox-inline, .rc-translon-chips .form-check-inline { margin-right: 4px; }
    .rc-translon-chip { display: inline-block; border-radius: 12px; padding: 1px 9px; color: white; font-size: 0.85em; }
    .rc-translon-evidence { display: grid; grid-template-columns: repeat(auto-fill, minmax(130px, 1fr)); gap: 8px; }
    .rc-translon-stat { background: #f6f9fc; border-radius: 8px; padding: 6px 10px; cursor: help; }
    .rc-translon-stat-value { font-size: 1.2em; font-weight: 600; color: #1f4e79; }
    .rc-translon-stat-label { font-size: 0.8em; color: #666; }
    .rc-translon-facts { display: grid; grid-template-columns: max-content 1fr; gap: 2px 14px; margin: 0; }
    .rc-translon-facts dt { font-weight: 500; color: #666; } .rc-translon-facts dd { margin: 0; word-break: break-all; }
    .rc-translon-seq { font-size: 0.8em; white-space: pre-wrap; background: #f8f8f8; padding: 6px; }
    .rc-translon-jumps { display: flex; flex-wrap: wrap; gap: 8px; margin: 4px 0 12px; }
    .rc-translon-note { font-size: 0.78em; color: #777; margin-top: 6px; }
    .rc-translon-help { display: inline-block; margin-left: 6px; width: 18px; height: 18px; line-height: 18px; text-align: center;
                        border-radius: 50%; background: #6dbaff; color: white; font-size: 0.75em; cursor: help; }
    .rc-translon-badge { font-weight: 500; } .rc-translon-flag { margin-left: 6px; color: #D55E00; cursor: help; }
    .rc-translon-conserved { color: #0072B2; font-weight: 600; }
    table.dataTable td.dt-id { color: var(--rc-accent,#218477); cursor: pointer; font-weight: 500; text-decoration: none; }
    table.dataTable td.dt-id:hover { text-decoration: underline; }
    table.dataTable tbody tr { cursor: pointer; }
  "))
}

predicted_translons_ui <- function(id, all_exp_translons, label = "predicted_translons") {
  ns <- NS(id)
  plot_tab <- function(title, output, icon_name) bslib::nav_panel(title, icon = icon(icon_name), plotlyOutput(ns(output), height = "360px") %>%
                                                         shinycssloaders::withSpinner(color = "#0dc5c1"))
  tabPanel(
    title = "Translons", value = "Predicted Translons", icon = icon("bars-progress"),
    shinyjs::useShinyjs(), predicted_translons_css(),
    div(class = "rc-translon-toolbar",
      div(class = "rc-translon-study-group",
        tags$label("Species (merged translon table)", `for` = ns("dff")),
        div(class = "rc-translon-study",
          experiment_input_select(all_exp_translons$name, ns, label = NULL),
          actionButton(ns("go"), "Load", icon = icon("magnifying-glass")))),
      div(class = "rc-translon-simplified", checkboxInput(ns("simplified"), "Simplified columns", FALSE))),
    bslib::navset_card_underline(id = ns("view"), selected = "atlas",
      bslib::nav_panel("Atlas", value = "atlas", icon = icon("earth-europe"),
        div(class = "rc-translon-toolbar",
          radioButtons(ns("atlas_mode"), NULL, c("Share per class" = "share", "Counts (log)" = "count"), inline = TRUE),
          tags$small(class = "text-muted", "Species in the order of the home tree, dot = clade. Click a species to open its table.")),
        uiOutput(ns("atlas_kpis")),
        plotlyOutput(ns("atlas_plot"), height = "auto") %>% shinycssloaders::withSpinner(color = "#0dc5c1"),
        tags$details(tags$summary("Atlas table"), rc_table_output(ns("atlas_table")))),
      bslib::nav_panel("Table", value = "table", icon = icon("table"),
        bslib::layout_sidebar(
          sidebar = bslib::sidebar(width = 300, open = "desktop", title = "Filters", uiOutput(ns("filters"))),
          uiOutput(ns("table_kpis")),
          bslib::navset_pill(id = ns("plot_view"),
            plot_tab("Classes", "plot_classes", "shapes"), plot_tab("Length", "plot_lengths", "ruler-horizontal"),
            plot_tab("Start codon", "plot_starts", "play"), plot_tab("Position vs CDS", "plot_position", "arrows-left-right"),
            plot_tab("Score vs length", "plot_score", "braille")),
          tags$p(class = "rc-translon-note", "Click a row to open its card; click a pep ID to show its predicted structure."),
          rc_table_output(ns("translon_table")) %>% shinycssloaders::withSpinner(color = "#0dc5c1"))),
      bslib::nav_panel("Card", value = "card", icon = icon("id-card"),
        uiOutput(ns("card")), uiOutput(ns("proteinStruct"))),
      bslib::nav_panel("Downloads", value = "downloads", icon = icon("download"),
        h5("Selected species"),
        div(class = "rc-translon-downloads",
          actionButton(ns("trigger_download_csv"), "Full table (CSV)", icon = icon("file-csv"), class = "btn btn-primary"),
          actionButton(ns("trigger_download_excel"), "Full table (Excel)", icon = icon("file-excel"),
                       class = "btn btn-success rc-translon-excel"),
          downloadButton(ns("download_filtered_csv"), "Filtered table (CSV)", class = "btn btn-outline-primary"),
          downloadButton(ns("download_filtered_excel"), "Filtered table (Excel)", class = "btn btn-outline-success")),
        h5("All species"),
        div(class = "rc-translon-downloads",
          downloadButton(ns("download_atlas"), "Atlas summary, all species (CSV)", class = "btn btn-outline-primary")),
        tags$p(class = "rc-translon-note", "File names carry the species and the date of the translon table."))
    ),
    div(style = "display:none;",
      downloadButton(ns("download_csv"), label = NULL),
      downloadButton(ns("download_excel"), label = NULL),
      checkboxInput(ns("useCustomRegions"), "Protein structures", TRUE),
      textInput(ns("selectedRegion"), NULL, value = ""))
  )
}

#' Translons page server
#' @param subset reactive rc_subset or NULL (passed on in jump requests)
#' @param collection reactive ORFik experiment of the active collection (ortholog table lookup)
#' @param request reactive rc_view_request or NULL: level "translons" opens the species of
#'  `organism` (else the selected one) and the card of `translon` (pep ID of the table)
#' @param metadata sample metadata of the app (Run, BioProject, TISSUE, ...) for the card's "Usage across
#'  libraries" block (translon_usage.R); NULL = the QC library table
#' @param species reactiveVal shared species (v2$species, species_pairing.R) or NULL (pairing off): the
#'  species select follows it, and "Load" / an atlas click sets it
#' @return list(subset_out = reactive (libraries where a translon is seen, from the usage block), view_request = reactive, current_view = reactive
#'  rc_view_request of the shown species / card, for share links)
#' @keywords internal
predicted_translons_server <- function(id, all_exp, browser_options, subset = reactive(NULL),
                                       collection = reactive(NULL), request = reactive(NULL), metadata = NULL,
                                       species = NULL) {
  moduleServer(
    id,
    function(input, output, session) {
      ns <- session$ns
      is_phone <- rc_session_is_cellphone(session)
      plot_triggered <- reactiveVal(FALSE)
      download_trigger <- reactiveVal(NULL)
      downloaded_files <- reactiveVal(character(0))
      md <- reactiveVal(NULL)
      view_request <- reactiveVal(NULL)
      selected <- reactiveVal(NULL)

      load_species <- function(name) {
        md(load_data(name))
        plot_triggered(TRUE)
        selected(NULL)
      }
      tr_names <- predicted_translons_experiments(all_exp)$name
      species_exp <- function() if (is.null(species)) NULL else
        translon_request_experiment(isolate(species()), tr_names)
      # species pairing: the select follows the shared species; a loaded table is reloaded
      if (!is.null(species)) observeEvent(species(), {
        exp <- species_exp()
        if (is.null(exp)) return()
        if (!identical(exp, isolate(input$dff)))
          updateSelectizeInput(session, "dff", choices = tr_names, selected = exp, server = TRUE)
        loaded <- tryCatch(name(isolate(md())$df), error = function(e) NULL)
        if (!is.null(loaded) && !identical(loaded, exp)) load_species(exp)
      }, ignoreInit = FALSE, ignoreNULL = TRUE)
      observeEvent(input$go, {
        req(isTruthy(input$dff))
        if (!is.null(species)) rc_species_set(list(species = species), rc_species_of_name(isolate(input$dff)))
        load_species(isolate(input$dff))
        bslib::nav_select("view", "table")
      })
      # First visit of Table without a loaded species: load the selected one, so the subtab is never
      # empty waiting for "Load" (UI test 2026-12-02). "Load" still switches species later.
      observeEvent(input$view, {
        req(identical(input$view, "table"), is.null(md()), isTruthy(input$dff))
        load_species(species_exp() %||% input$dff)  # the client select may still hold the old species
      })
      table_key <- reactive({
        req(md(), md()$df)
        path <- translon_table_file(refFolder(md()$df))
        list(path, as.numeric(file.mtime(path)))
      })

      # ---- Table: derived columns, filters, plots ----
      ti_product <- reactive({
        p <- translon_ti_product_path(refFolder(md()$df), organism())
        if (is.null(p)) NULL else list(path = p, mtime = as.numeric(file.mtime(p)))
      })
      tab <- reactive({  # prepared once per process and table version (translon_page_table())
        req(md()$translon_table)
        translon_page_table(md()$df, md()$translon_table, ti_product()$path)
      })
      spec <- reactive(translon_filter_spec(tab())) %>% bindCache(table_key())
      output$filters <- renderUI(predicted_translons_filter_ui(spec(), ns))
      search <- debounce(reactive(input$search), 400)
      structure_ids <- reactive({
        req(isTRUE(input$structures))
        translon_structure_ids(file.path(refFolder(md()$df), "protein_structure_predictions"))
      })
      filters_now <- reactive({
        translon_filter_values(list(class = input$class, start_class = input$start_class, length = input$length,
                                    score_column = input$score_column, score_min = input$score_min,
                                    biotype = input$biotype, method = input$method, localisation = input$localisation,
                                    ti = input$ti, structures = if (isTRUE(input$structures)) structure_ids() else NULL,
                                    search = search()), spec())
      })
      # Filter values change only when the user changes a filter: a reactiveVal ignores identical values, so the
      # filter inputs arriving with their defaults (after the sidebar is drawn) no longer re-render the table and
      # plots twice (translon_filter_values() fills absent inputs with the sidebar's defaults).
      filters_set <- reactiveVal(NULL)
      observe(filters_set(filters_now()), priority = 10)
      filters <- reactive(req(filters_set()))
      filtered <- reactive(translon_apply_filters(tab(), filters()))
      plot_key <- reactive(list(table_key(), filters()))
      output$table_kpis <- renderUI(predicted_translons_kpis(filtered(), nrow(tab()))) %>% bindCache(plot_key(), "kpis")
      output$plot_classes <- rc_render_plotly(translon_plot_classes(filtered())) %>% bindCache(plot_key(), "classes")
      output$plot_lengths <- rc_render_plotly(translon_plot_lengths(filtered())) %>% bindCache(plot_key(), "lengths")
      output$plot_starts <- rc_render_plotly(translon_plot_starts(filtered())) %>% bindCache(plot_key(), "starts")
      regions <- reactive(list(leaders = loadRegion(md()$df, "leaders"), mrna = loadRegion(md()$df, "mrna")))  # per session
      cds_offsets <- reactive({  # per row of tab(), NA without ranges / CDS
        x <- tab()
        if (is.null(ranges()) || length(ranges()) != nrow(x) || !"ensembl_tx_name" %in% names(x)) return(rep(NA_integer_, nrow(x)))
        starts <- translon_tx_starts(ranges(), regions()$mrna, x$ensembl_tx_name)
        translon_cds_offset(starts, x$ensembl_tx_name, ORFik::widthPerGroup(regions()$leaders, keep.names = TRUE))
      }) %>% bindCache(table_key(), "cds_offsets")
      output$plot_position <- rc_render_plotly({
        x <- filtered()
        translon_plot_position(x, cds_offsets()[x$rc_row])
      }) %>% bindCache(plot_key(), "position")
      output$plot_score <- rc_render_plotly(translon_plot_score_length(filtered(), is_cellphone = is_phone, source = ns("score_plot"))) %>%
        bindCache(plot_key(), "score", is_phone)
      observeEvent(suppressWarnings(plotly::event_data("plotly_click", source = ns("score_plot"))), ignoreInit = TRUE, {
        e <- plotly::event_data("plotly_click", source = ns("score_plot"))
        req(e$customdata)
        selected(tab()[rc_row == as.integer(e$customdata)])
      })

      # table widget with links: once per table, filter set and app URL for all sessions (translon_table_widget())
      table_widget <- reactive({
        req(plot_triggered())
        translon_table_widget(filtered(), plot_key(), getHostFromURL(session), session)
      })
      table_columns <- reactive(colnames(table_widget()$x$data))
      output$translon_table <- rc_render_table(table_widget(), server = TRUE)
      # rendered in the flush that loads the species / switches to Table, not one browser round trip later
      # (it only renders after a species is loaded, and every load shows the Table tab)
      outputOptions(output, "translon_table", suspendWhenHidden = FALSE)
      observeEvent(input$translon_table_rows_selected, {
        i <- input$translon_table_rows_selected
        req(length(i) == 1L)
        selected(filtered()[i])
      })
      observeEvent(selected(), bslib::nav_select("view", "card"), ignoreNULL = TRUE)

      # ---- Requests (search box, share links): species + translon card ----
      pending_translon <- reactiveVal(NULL)
      observeEvent(request(), {
        r <- request()
        req(is_rc_view_request(r), identical(r$level, "translons"))
        if (is.null(r$organism) && is.null(r$translon)) return(bslib::nav_select("view", "atlas"))
        exp <- translon_request_experiment(r$organism, predicted_translons_experiments(all_exp)$name,
                                           current = isolate(input$dff))
        if (is.null(exp)) {
          showNotification(paste("No translon table for", r$organism %||% "this species"), type = "warning")
          bslib::nav_select("view", "atlas")
          return()
        }
        updateSelectizeInput(session, "dff", choices = predicted_translons_experiments(all_exp)$name, selected = exp)
        # the page opens on Atlas: do not build and draw the atlas the browser leaves at once (~0.5 s of a link)
        if (identical(isolate(input$view), "atlas")) atlas_hold(TRUE)
        loaded <- tryCatch(name(isolate(md())$df), error = function(e) NULL)
        if (!identical(loaded, exp)) load_species(exp)
        pending_translon(r$translon)
        bslib::nav_select("view", "table")
        # link audit 2026-12-16 (1c): the link's sidebar filters, then its table search / column filters / sort
        if (any(c("tsearch", "tcols", "torder", "tside", "tsimple") %in% names(r$settings))) {
          link_progress$stage <- "side"; link_progress$sent <- NULL; link_progress$until <- Sys.time() + 60
          link_pending(list(r = r, exp = exp))
        } else link_pending(NULL)
      })
      link_pending <- reactiveVal(NULL)
      link_progress <- new.env()
      sidebar_inputs <- function() list(class = input$class, start_class = input$start_class, length = input$length,
        score_column = input$score_column, score_min = input$score_min, biotype = input$biotype, method = input$method,
        localisation = input$localisation, ti = input$ti, structures = input$structures, search = input$search,
        simplified = input$simplified)
      send_sidebar <- function(w) {
        updateCheckboxGroupInput(session, "class", selected = w$class)
        updateCheckboxGroupInput(session, "start_class", selected = w$start_class)
        if (!is.null(w$length)) updateSliderInput(session, "length", value = w$length)
        if (!is.null(w$score_column)) updateSelectInput(session, "score_column", selected = w$score_column)
        updateNumericInput(session, "score_min", value = w$score_min %||% NA)
        for (k in c("biotype", "method", "localisation", "ti")) updateSelectizeInput(session, k, selected = w[[k]] %||% character(0))
        updateCheckboxInput(session, "structures", value = isTRUE(w$structures))
        updateTextInput(session, "search", value = w$search %||% "")
        updateCheckboxInput(session, "simplified", value = isTRUE(w$simplified))
      }
      # applied in stages, each read back before the next (a table drawn by new sidebar filters resets its search);
      # whatever did not apply within a minute is reported, never shown as the link's view
      observe({
        p <- link_pending()
        req(p)
        invalidateLater(500)
        isolate({
          lp <- link_progress
          if (Sys.time() > lp$until) {
            link_pending(NULL)
            return(showNotification(translon_link_mismatch_message(if (identical(lp$stage, "side")) "filters" else "table search / sort"),
                                    type = "warning", duration = 15))
          }
          loaded <- tryCatch(name(md()$df), error = function(e) NULL)
          sp <- tryCatch(spec(), error = function(e) NULL)
          if (!identical(loaded, p$exp) || is.null(sp)) return()
          if (identical(lp$stage, "side")) {
            want <- translon_sidebar_link_state(p$r, sp)
            if (is.null(want) || identical(translon_sidebar_share_settings(sidebar_inputs(), sp), translon_sidebar_share_settings(want, sp))) {
              lp$stage <- "table"; lp$sent <- NULL
              return()
            }
            if (is.null(lp$sent) || difftime(Sys.time(), lp$sent, units = "secs") > 5) { send_sidebar(want); lp$sent <- Sys.time() }
            return()
          }
          cols <- tryCatch(table_columns(), error = function(e) NULL)
          if (is.null(cols) || is.null(input$translon_table_rows_all) || !identical(filters_set(), filters_now())) return()
          want <- translon_table_link_state(p$r, cols)
          if (is.null(want)) return(link_pending(NULL))
          got <- translon_table_share_settings(input$translon_table_search, input$translon_table_search_columns,
                                              input$translon_table_order, cols)
          asked <- translon_table_share_settings(want$global, want$columns, want$order, cols)
          ok <- identical(got$tsearch, asked$tsearch) && identical(got$tcols, asked$tcols) &&
            (is.null(asked$torder) || identical(got$torder, asked$torder))
          if (ok) {
            link_pending(NULL)
            if (length(want$missing)) showNotification(translon_link_mismatch_message(paste("column", want$missing)), type = "warning", duration = 15)
            return()
          }
          # one request: the order is set without a draw, the search update draws once (a server-side draw of 42k rows
          # can take seconds; a new draw aborts the previous one, so it is re-sent only after 25 s)
          if (is.null(lp$sent) || difftime(Sys.time(), lp$sent, units = "secs") > 25) {
            if (length(want$order)) shinyjs::runjs(sprintf(
              "(function(){var t=$('#%s table.dataTable').DataTable(); if (t) t.order(%s);})();", ns("translon_table"),
              jsonlite::toJSON(want$order, auto_unbox = TRUE)))
            DT::updateSearch(DT::dataTableProxy("translon_table"), keywords = list(global = want$global, columns = want$columns))
            lp$sent <- Sys.time()
          }
        })
      })
      observe({
        id <- req(pending_translon())
        x <- tab()
        pending_translon(NULL)
        hit <- translon_request_row(x, id)
        if (is.null(hit)) {
          showNotification(paste0("Translon '", id, "' not found in this table (search by pep ID)."), type = "warning")
        } else selected(hit)
      })

      # ---- Card ----
      organism <- reactive(as.character(BiocGenerics::organism(md()$df)))
      ref_root <- reactive(dirname(refFolder(md()$df)))
      ranges <- reactive({
        p <- sub("\\.fst$", "_ranges.rds", table_key()[[1]])
        if (file.exists(p)) readRDS(p) else NULL
      }) %>% bindCache(table_key(), "ranges")
      ti <- reactive({
        row <- req(selected())
        x <- tab()
        i <- match(row$rc_row, x$rc_row)
        cand <- translon_ti_candidates(x, i)
        if (length(cand) > 25L) cand <- c(i, setdiff(cand, i)[seq_len(24L)])
        rows <- x[cand]
        res <- if (!is.null(ti_product())) {
          translon_ti_from_product(translon_ti_read_product(ti_product()$path), rows)
        } else {
          files <- translon_ti_track_files(resFolder(md()$df), organism())
          if (is.null(files)) return("No TI data: this organism has no initiation-inhibitor (harringtonine / lactimidomycin) merged track.")
          if (is.null(ranges())) return("No translon ranges file for this table.")
          tx <- if ("ensembl_tx_name" %in% names(rows)) rows$ensembl_tx_name else rep(NA_character_, nrow(rows))
          reg <- translon_ti_regions(ranges()[rows$rc_row], regions()$leaders, regions()$mrna, tx)
          translon_ti_support_compute(reg$start, reg$region, files)
        }
        out <- cbind(rows[, .(coordinates, start_codon = rc_start_codon, is_this = rc_row == row$rc_row)], res)
        out[, ti_rank := translon_ti_rank(ti_ratio, ti_start)]
        out[order(ti_rank)]
      }) %>% bindCache(table_key(), ti_product(), selected()$rc_row, "ti")
      conservation <- reactive({
        row <- req(selected())
        src <- ortholog_table_source(rc_collection_dir(collection()))
        if (is.null(src)) return("No ortholog table for this collection (product ortholog_table).")
        translon_conservation(row, organism(), ortholog_table_option(src), translon_atlas_tables(ref_root()))
      }) %>% bindCache(table_key(), selected()$rc_row, ortholog_table_key(ortholog_table_source(rc_collection_dir(collection()))))
      output$card <- renderUI({
        row <- selected()
        # phase 3 T1: empty state with one working example
        if (is.null(row)) return(rc_empty_state(
          "No translon chosen. Click a row in Table, or search a pep ID above (example: pep1).", icon = "id-card",
          example = list(label = "pep1 (SAMD11 uORF)", href = "?level=translons&organism=Homo%20sapiens&translon=pep1")))
        url <- translon_classic_url(row, session)
        # Structure button only when a model exists; otherwise "Structure not computed yet" (translon_card_body)
        has_structure <- "ID" %in% names(row) &&
          translon_structure_available(row$ID %|NA|% "", file.path(refFolder(md()$df), "protein_structure_predictions"))
        bslib::card(bslib::card_header(tags$h4(translon_card_title(row), tags$small(class = "text-muted", row$coordinates))),
          translon_card_body(row, translon_evidence_items(row), ti(), conservation(), ns, url, has_structure),
          translon_usage_ui(ns("usage")))  # phase 3 F1: usage across libraries (translon_usage.R)
      })
      outputOptions(output, "card", suspendWhenHidden = FALSE)  # same flush as the row click (a selection always shows Card)
      usage <- translon_usage_server("usage", row = selected, ranges = ranges, collection = collection,
                                     organism = organism, subset = subset, metadata = metadata)
      jump <- function(kind) {
        r <- translon_view_request(kind, req(selected()), subset())
        if (is.null(r)) {
          showNotification(if (kind == "ortholog") "The Ortholog view does not accept requests yet." else
            "This translon has no transcript or gene id.", type = "warning")
          return()
        }
        active <- tryCatch(as.character(BiocGenerics::organism(collection())), error = function(e) NULL)
        if (kind %in% c("megabrowser", "metaloci") && length(active) == 1L && !identical(active, organism())) {
          showNotification(sprintf("The active collection is %s, this translon is from %s: select %s first for this view.",
                                   active, organism(), organism()), type = "warning", duration = 8)
        }
        view_request(r)
      }
      observeEvent(input$jump_browser, jump("browser"))
      observeEvent(input$jump_megabrowser, jump("megabrowser"))
      observeEvent(input$jump_metaloci, jump("metaloci"))
      observeEvent(input$jump_ortholog, jump("ortholog"))
      observeEvent(input$jump_structure, show_structure(req(selected())$ID))

      # Protein structures (existing viewer): pep ID click in the table or the card button.
      show_structure <- function(pep_id) {
        req(pep_id != "")
        pep_dir <- file.path(refFolder(md()$df), "protein_structure_predictions")
        path <- pep_id_to_path(pep_id, pep_dir)[1]
        if (!structure_paths_available(path)) {
          showNotification(paste0(pep_id, ": ", structure_missing_text(pep_id)$title), type = "message")
          return(invisible())
        }
        showNotification(paste0("Protein id: ", pep_id, " (", path, ")"))
        bslib::nav_select("view", "card")
        updateTextInput(inputId = "selectedRegion", value = path)
        shinyjs::runjs("window.scrollTo(0, document.body.scrollHeight);")
      }
      observeEvent(input$translon_id_click, show_structure(input$translon_id_click$id))
      df <- reactive(md()$df)
      gene_name_list <- reactiveVal(data.table())
      module_protein(input, output, gene_name_list, session)

      # ---- Atlas (lazy: computed when the Atlas tab is shown) ----
      atlas_root <- reactive(translon_atlas_root(all_exp, browser_options))
      # TRUE while a table / card request moves the page away from Atlas (until the browser reports another subtab)
      atlas_hold <- reactiveVal(FALSE)
      observeEvent(input$view, if (!identical(input$view, "atlas")) atlas_hold(FALSE), ignoreInit = TRUE)
      atlas <- reactive({
        req(!atlas_hold())
        translon_atlas_cached(atlas_root(), progress = TRUE)
      })
      output$atlas_kpis <- renderUI(predicted_translons_atlas_kpis(atlas()))
      # the figure (112 species x 8 classes, 3 panels) is built once per atlas, mode and device for all sessions
      output$atlas_plot <- rc_render_plotly(translon_atlas_plot_cached(atlas(), input$atlas_mode, is_phone, source = ns("atlas"))) %>%
        bindCache(atlas(), input$atlas_mode, is_phone, ns("atlas"))
      output$atlas_table <- rc_render_table(rc_table(atlas(), filter = "top", page_length = 10L))
      observeEvent(suppressWarnings(plotly::event_data("plotly_click", source = ns("atlas"))), ignoreInit = TRUE, {
        e <- plotly::event_data("plotly_click", source = ns("atlas"))
        req(e$customdata)
        exp <- translon_experiment_of_species(e$customdata, all_exp$name)
        if (is.na(exp)) {
          showNotification(sprintf("No merged experiment for %s in this app.", translon_organism_name(e$customdata)), type = "warning")
          req(FALSE)
        }
        updateSelectizeInput(session, "dff", choices = predicted_translons_experiments(all_exp)$name, selected = exp, server = TRUE)
        if (!is.null(species)) rc_species_set(list(species = species), rc_species_of_name(exp))
        load_species(exp)
        bslib::nav_select("view", "table")
      })

      # ---- Downloads ----
      translon_specific_url_checker()
      selected_exp <- browser_options["default_experiment_translon"]
      experiment_update_select(NULL, all_exp, all_exp$name, selected_exp)
      observeEvent(download_trigger(), {
        req(download_trigger())
        type <- download_trigger()
        Sys.sleep(0.6)
        shinyjs::click(paste0("trigger_download_", type))
        download_trigger(NULL)
      }, priority = -300)
      for (format in c("csv", "xlsx")) {
        local({
          current_format <- format
          type <- ifelse(current_format == "xlsx", "excel", current_format)
          trigger_input <- paste0("trigger_download_", type)  # read by handle_download_trigger (caller env)
          download_button <- paste0("download_", type)
          handle_download_trigger(input, output, current_format, trigger_input, download_button, md, session)
          output[[download_button]] <- make_download_handler(current_format, function(file) {
            translon_write_table(md()$translon_table, file, current_format)
          }, md)
          outputOptions(output, download_button, suspendWhenHidden = FALSE)
          output[[paste0("download_filtered_", type)]] <- rc_download_handler(
            filename = function() generate_filename(md()$df, current_format, suffix = "_filtered"),
            content = function(file) {
              # the rows the table shows: sidebar filters + the table's own search box / column filters (QA 01)
              shown <- translon_export_rows(filtered(), input$translon_table_rows_all, input$translon_table_search,
                                            input$translon_table_search_columns)
              translon_write_table(translon_display_columns(shown, link = FALSE), file, current_format)
            })
        })
      }
      output$download_atlas <- rc_download_handler(
        filename = function() sprintf("translon_atlas_all_species_RiboCrypt_%s.csv", format(Sys.Date())),
        content = function(file) data.table::fwrite(atlas(), file))

      current_view <- reactive({
        org <- tryCatch(organism(), error = function(e) NULL)
        if (is.null(org)) return(rc_view_request("translons"))
        # link audit 2026-12-16 (1c): the shown rows (sidebar filters, table search / column filters / sort)
        cols <- tryCatch(table_columns(), error = function(e) NULL)
        settings <- c(tryCatch(translon_sidebar_share_settings(sidebar_inputs(), spec()), error = function(e) list()),
                      if (!is.null(cols)) translon_table_share_settings(input$translon_table_search, input$translon_table_search_columns,
                                                                        input$translon_table_order, cols))
        rc_view_request("translons", organism = org, translon = translon_share_id(selected()), settings = settings)
      })
      list(subset_out = usage$subset_out, view_request = reactive(view_request()), current_view = current_view)
    }
  )
}

#' Rows of the filtered translon table that the DataTable currently shows
#'
#' The sidebar filters give \code{x}; the table's own search box and column filters are applied by
#' DataTables, which reports the remaining rows (indices into \code{x}, in display order) as
#' \code{input$<id>_rows_all}. Without an active table search all rows of \code{x} are shown; with one,
#' only the reported rows are (none when DataTables reports none: an empty search result is not "no filter").
#' @param x data.table, the sidebar-filtered table the widget was built from
#' @param rows_all input$<id>_rows_all (integer indices, NULL / empty list when none)
#' @param search input$<id>_search (global search string)
#' @param search_columns input$<id>_search_columns (per-column filter strings)
#' @return x, or its rows shown by the table
#' @keywords internal
translon_export_rows <- function(x, rows_all = NULL, search = NULL, search_columns = NULL) {
  searched <- any(nzchar(trimws(as.character(unlist(search))))) ||
    any(nzchar(trimws(as.character(unlist(search_columns)))))
  if (!searched) return(x)
  rows <- suppressWarnings(as.integer(unlist(rows_all)))
  rows <- rows[!is.na(rows) & rows >= 1L & rows <= nrow(x)]
  x[rows]
}

#' Filter sidebar of the Table tab (only filters the table supports)
#' @keywords internal
predicted_translons_filter_ui <- function(spec, ns) {
  cols <- translon_class_colors(spec$classes)
  class_names <- lapply(spec$classes, function(cl) tags$span(class = "rc-translon-chip", style = sprintf("background:%s", cols[[cl]]),
                                                             title = translon_class_help()[cl] %|NA|% "",
                                                             sprintf("%s %s", translon_class_label(cl), format(spec$class_counts[[cl]], big.mark = ","))))
  tagList(
    div(class = "rc-translon-chips", checkboxGroupInput(ns("class"), "Class", choiceNames = class_names,
                                                        choiceValues = spec$classes, selected = spec$classes, inline = TRUE)),
    checkboxGroupInput(ns("start_class"), "Start codon", spec$start_classes, spec$start_classes, inline = TRUE),
    if (identical(spec$start_classes, "unknown")) tags$small(class = "text-muted", "This table stores no start codons."),
    if (!is.null(spec$length)) sliderInput(ns("length"), "Length (codons)", min = floor(spec$length[1] / 3),
                                           max = ceiling(spec$length[2] / 3), value = c(floor(spec$length[1] / 3), ceiling(spec$length[2] / 3))),
    if (length(spec$scores)) tagList(
      selectInput(ns("score_column"), "Minimum of", stats::setNames(names(spec$scores), spec$scores)),
      numericInput(ns("score_min"), NULL, value = NA)),
    if (length(spec$biotypes)) selectizeInput(ns("biotype"), "Gene biotype", spec$biotypes, multiple = TRUE,
                                              options = list(placeholder = "all")),
    if (length(spec$methods)) selectizeInput(ns("method"), "Primary isoform tier", spec$methods, multiple = TRUE,
                                             options = list(placeholder = "all")),
    if (length(spec$localisations)) selectizeInput(ns("localisation"), "Localisation", spec$localisations, multiple = TRUE,
                                                   options = list(placeholder = "all")),
    if (length(spec$ti)) tagList(
      selectizeInput(ns("ti"), tags$span("Start-site support (TI)", tags$span(class = "rc-translon-help", title = translon_ti_help(), "?")),
                     spec$ti, multiple = TRUE, options = list(placeholder = "all"))),
    if (spec$has_ids) checkboxInput(ns("structures"), "Has structure prediction", FALSE),
    textInput(ns("search"), "Search", placeholder = "gene, transcript, pep ID, chr:pos"))
}

#' KPI strip of the filtered table
#' @keywords internal
predicted_translons_kpis <- function(x, total) {
  kpi <- function(v, label) div(class = "rc-translon-kpi", tags$b(v), tags$span(label))
  genes <- if ("ensembl_gene_id" %in% names(x)) data.table::uniqueN(x$ensembl_gene_id) else NA
  known <- x$rc_start_class != "unknown"
  div(class = "rc-translon-kpis",
      kpi(format(nrow(x), big.mark = ","), sprintf("translons (of %s)", format(total, big.mark = ","))),
      if (!is.na(genes)) kpi(format(genes, big.mark = ","), "genes"),
      if (nrow(x) && any(!is.na(x$rc_length))) kpi(round(stats::median(x$rc_length, na.rm = TRUE) / 3), "median codons"),
      if (any(known)) kpi(sprintf("%.0f%%", 100 * mean(x$rc_start_class[known] == "ATG")), "ATG starts"),
      if (nrow(x)) kpi(format(round(stats::median(x$rc_psites)), big.mark = ","), "median P-sites"))
}

#' KPI strip of the atlas
#' @keywords internal
predicted_translons_atlas_kpis <- function(species) {
  if (!nrow(species)) return(NULL)
  kpi <- function(v, label) div(class = "rc-translon-kpi", tags$b(v), tags$span(label))
  div(class = "rc-translon-kpis",
      kpi(nrow(species), "species"), kpi(format(sum(species$translons), big.mark = ","), "translons"),
      kpi(length(unique(species$clade)), "clades"),
      kpi(max(species$table_date), "newest table"))
}

#' Translon table experiment of a request (all_merged-<Organism>), else the current one
#' @param organism character(1) or NULL ("Homo sapiens")
#' @param experiments character, experiments with a translon table (predicted_translons_experiments())
#' @param current character(1) or NULL, the selected experiment
#' @return character(1) or NULL
#' @keywords internal
translon_request_experiment <- function(organism, experiments, current = NULL) {
  if (is.character(organism) && length(organism) == 1L && nzchar(organism)) {
    want <- paste0("all_merged-", gsub(" ", "_", organism))
    return(if (want %in% experiments) want else NULL)
  }
  if (is.character(current) && length(current) == 1L && current %in% experiments) return(current)
  if ("all_merged-Homo_sapiens" %in% experiments) return("all_merged-Homo_sapiens")
  if (length(experiments)) experiments[1] else NULL
}

#' Translon id of a share link: the pep ID, else the coordinates (NULL without a row)
#' @param row one-row data.table of the translon table, or NULL
#' @keywords internal
translon_share_id <- function(row) {
  ok <- function(v) length(v) == 1L && !is.na(v) && nzchar(as.character(v))
  if (is.null(row)) return(NULL)
  if (ok(row$ID)) return(as.character(row$ID))
  # QA-11: translons without a pep ID (e.g. fly uORFs) are addressed by their coordinates (translon_request_row())
  if (ok(row$coordinates)) as.character(row$coordinates) else NULL
}

#' Row of a translon id (pep ID, case-insensitive; else exact coordinates) in a prepared table, or NULL
#' @param x translon table (translon_prepare_table)
#' @param id character(1)
#' @keywords internal
translon_request_row <- function(x, id) {
  if (!is.character(id) || length(id) != 1L || is.na(id)) return(NULL)
  i <- if ("ID" %in% names(x)) which(toupper(as.character(x$ID)) == toupper(id)) else integer()  # QA-11: tables without pep IDs
  # translons without a pep ID are addressed by their coordinates (gene card links)
  if (!length(i) && "coordinates" %in% names(x)) i <- which(as.character(x$coordinates) == id)
  if (length(i)) x[i[1]] else NULL
}
