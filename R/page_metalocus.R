# Meta-loci level (app v2, mode 2): libraries of the selected subset aggregated over a SET of loci
# (stored motif tables, annotation classes, codon motifs, uploaded regions; metalocus_sources.R),
# grouped by the subset's groups. Views: per-library heatmap with peak score, groups side by side
# with a difference track (pooled or within study), merged frame profile per group, frame share,
# and loci as rows (click -> single-locus megabrowser with the same subset). Engine: libmatrix_engine.R.

#' Meta-loci page UI
#' @param id character, module id
#' @param label character, tab title
#' @return a shiny tabPanel
#' @keywords internal
metalocus_ui <- function(id, label = "Meta-loci") {
  ns <- shiny::NS(id)
  on_demand <- sprintf("input['%s'] != 'stored'", ns("source"))
  tabPanel(
    title = label, value = id, icon = icon("align-center"),
    sidebarLayout(
      sidebarPanel(
        width = 3,
        radioButtons(ns("source"), "Locus set",
                     choices = c("Stored motif table" = "stored", "Annotation class" = "annotation",
                                 "Codon motif" = "codon", "Uploaded regions" = "upload"), selected = "stored"),
        # selectize placeholder: the anchor list arrives from the server a moment after the page opens
        conditionalPanel(sprintf("input['%s'] == 'stored'", ns("source")),
                         selectizeInput(ns("motif"), "Anchor", choices = NULL, options = list(placeholder = "Loading anchors..."))),
        conditionalPanel(sprintf("input['%s'] == 'annotation'", ns("source")), selectInput(ns("class"), "Class", choices = NULL)),
        conditionalPanel(sprintf("input['%s'] == 'codon'", ns("source")),
                         textInput(ns("codons"), "Codons (any of, comma separated)", "CCA,CCG,CCT,CCC")),
        conditionalPanel(sprintf("input['%s'] == 'upload'", ns("source")),
                         fileInput(ns("region_file"), "Region list (BED / text)", accept = c(".bed", ".txt", ".tsv", ".csv")),
                         textAreaInput(ns("region_text"), "Paste region IDs or coordinates (gene, transcript or chr:start-end:strand, one per line)", rows = 4,
                                       placeholder = "chr1:1000-2000:+\nENST00000337304:100-200\nATF4\n(BED lines also work)")),
        conditionalPanel(sprintf("input['%s'] == 'annotation' || input['%s'] == 'upload'", ns("source"), ns("source")),
                         radioButtons(ns("anchor"), "Anchor on", c("Start" = "start", "Stop" = "stop"), inline = TRUE)),
        conditionalPanel(on_demand,
                         numericInput(ns("max_loci"), "Maximum loci", value = 500, min = 1, step = 100),
                         uiOutput(ns("cost")),
                         actionButton(ns("aggregate"), "Update plot", icon = icon("play"))),
        sliderInput(ns("window"), "Window (nt from anchor)", min = -300, max = 299, value = c(-60, 90), step = 3),
        uiOutput(ns("summary")),
        # power-user controls: closed drawer, opens itself when a link restores a non-default value
        rc_advanced_drawer(class = "rc-metaloci-adv",
          defaults = stats::setNames(list("share", "frame", 500, "anchor"),
                                     ns(c("normalise", "heatmap_mode", "min_psites", "order_by"))),
          radioButtons(ns("normalise"), "Normalisation per library",
                       choices = c("Share of window P-sites" = "share", "z-score" = "z", "P-sites" = "raw"), selected = "share"),
          radioButtons(ns("heatmap_mode"), "Heatmap colour",
                       choices = c("P-sites per codon, green = frame excess" = "frame", "Normalised value" = "value"),
                       selected = "frame"),
          numericInput(ns("min_psites"), "Minimum P-sites in window per library", value = 500, min = 0, step = 100),
          radioButtons(ns("order_by"), "Order libraries in group by",
                       choices = c("Peak score" = "anchor", "Depth" = "depth"), inline = TRUE)),
        rc_advanced_drawer(label = "Tables (csv)", class = "rc-metaloci-csv",
          downloadButton(ns("download_libraries"), "Libraries (csv)", class = "btn-sm"),
          downloadButton(ns("download_profiles"), "Group profiles (csv)", class = "btn-sm"),
          downloadButton(ns("download_peaks"), "Peak scores (csv)", class = "btn-sm"))
      ),
      mainPanel(
        width = 9,
        metalocus_css(),
        # Export menu (R/rc_export.R): figure of the open tab + its plotted table with provenance
        # the row overlays the subtab strip (negative margin): only the menu itself takes clicks, not the empty row
        div(class = "rc-metaloci-export", style = "display:flex; justify-content:flex-end; margin-bottom:-34px; position:relative; z-index:2; pointer-events:none;",
            div(style = "pointer-events:auto;", rc_export_ui(ns("export"), label = "Download"))),
        tabsetPanel(
          id = ns("tabs"),
          header = tagList(uiOutput(ns("status")),
                           div(class = "rc-when-busy", rc_loading_note("Reading the P-sites of the libraries over the locus set (a few seconds; up to a minute the first time)."))),
          tabPanel("Libraries", icon = icon("table-cells"), plotly::plotlyOutput(ns("heatmap"), height = "750px") %>%
                     shinycssloaders::withSpinner(color = "#0dc5c1")),
          tabPanel("Groups side by side", icon = icon("table-columns"),
                   fluidRow(column(3, selectInput(ns("group_a"), "Group A", choices = NULL)),
                            column(3, selectInput(ns("group_b"), "minus group B", choices = NULL)),
                            column(3, checkboxInput(ns("within_study"), "Within study (only studies with both groups)", FALSE)),
                            # are the groups comparable (shared studies) or confounded with study: builder F2's badge
                            column(3, div(style = "margin-top:26px;", uiOutput(ns("fairness"))))),
                   uiOutput(ns("groups_note")),
                   plotly::plotlyOutput(ns("overlay"), height = "600px") %>% shinycssloaders::withSpinner(color = "#0dc5c1")),
          tabPanel("Merged per group", icon = icon("chart-line"), plotly::plotlyOutput(ns("profile"), height = "650px") %>%
                     shinycssloaders::withSpinner(color = "#0dc5c1")),
          tabPanel("Frame share", icon = icon("chart-pie"), plotly::plotlyOutput(ns("frame_share"), height = "450px") %>%
                     shinycssloaders::withSpinner(color = "#0dc5c1")),
          tabPanel("Loci as rows", icon = icon("bars"),
                   fluidRow(column(3, selectInput(ns("loci_group"), "Libraries", choices = c("All groups" = ""))),
                            column(5, uiOutput(ns("loci_cost"))),
                            column(4, conditionalPanel(sprintf("input['%s'] == 'stored'", ns("source")),
                                                       actionButton(ns("load_loci"), "Load loci", icon = icon("play"))))),
                   tags$p(class = "rc-note", "Each row is one locus of the set (sum over the chosen libraries), sorted by peak score. ",
                          "Click a row to open that locus in the single-locus megabrowser with the same subset."),
                   uiOutput(ns("loci_empty")),
                   plotly::plotlyOutput(ns("loci"), height = "700px") %>% shinycssloaders::withSpinner(color = "#0dc5c1"))
        )
      )
    )
  )
}

#' Meta-loci page server
#' @param id character, module id
#' @param subset reactive returning an rc_subset or NULL (all libraries, one group "All")
#' @param collection reactive returning the all_samples-<Organism> ORFik experiment
#' @param metadata data.table with Run and BioProject (within-study difference), or NULL
#' @param browser_options named character, app options (unused here)
#' @param request reactive returning an rc_view_request for this level (prefills the locus set) or NULL
#' @return list(subset_out = reactive(NULL), view_request = reactive(rc_view_request or NULL),
#' metrics_out = reactive(data.table(Run, metaloci_peak, locus_set) or NULL))
#' @keywords internal
metalocus_server <- function(id, subset, collection, metadata = NULL, browser_options = NULL,
                             request = shiny::reactive(NULL)) {
  moduleServer(id, function(input, output, session) {
    is_cellphone <- rc_session_is_cellphone(session)
    row_cap <- if (is_cellphone) 400L else 1500L
    subset_hash <- reactive(rc_subset_order_key(subset()))  # libraries, group names and group order
    collection_key <- reactive(name(collection()))

    motif_dir <- reactive(file.path(resFolder(collection()), "meta_collection_tables"))
    index <- reactive(file.path(collection_dir_from_exp(collection()), "coverage_index.fst"))
    files <- reactive(metalocus_motif_files(motif_dir()))
    observeEvent(files(), {
      choices <- metalocus_motif_choices(names(files()))
      selected <- if (isTruthy(input$motif) && input$motif %in% choices) input$motif else choices[1]
      updateSelectInput(session, "motif", choices = choices, selected = selected)
    })
    observeEvent(collection(), {
      tf <- metalocus_translon_files(collection())
      types <- if (is.null(tf)) character() else fst::read_fst(tf$table, columns = "type")$type
      updateSelectInput(session, "class", choices = metalocus_annotation_choices(types))
    })
    tx <- reactive(loadRegion(collection())) %>% bindCache(collection_key(), "tx")
    cds <- reactive(loadRegion(collection(), "cds")) %>% bindCache(collection_key(), "cds")

    # Requests from other levels (or an old megabrowser motif URL) prefill the locus set.
    focus_locus <- reactiveVal(NULL)
    observeEvent(request(), {
      r <- request()
      req(is_rc_view_request(r), r$level == "meta_loci")
      s <- r$locus_set
      updateRadioButtons(session, "source", selected = s$source)
      if (s$source == "stored") updateSelectInput(session, "motif", selected = s$id)
      if (s$source == "annotation") updateSelectInput(session, "class", selected = s$id)
      if (s$source == "codon") updateTextInput(session, "codons", value = s$id)
      if (s$source == "upload") updateTextAreaInput(session, "region_text", value = paste(s$regions, collapse = "\n"))
      if (!is.null(s$anchor)) updateRadioButtons(session, "anchor", selected = s$anchor)
      focus_locus(r$locus$id)
      pending_set(s)  # phase 3 T2: an on-demand locus set of a request is aggregated on arrival
      # link audit 2026-12-16 (1b): the link's window and view settings (the link wins as a whole: settings it does not
      # carry get their defaults), the sub-tab, and group A / B once the groups are listed; then read back. A handoff that
      # names no view (Heatmap -> Meta-loci of this set) keeps the page's settings.
      if (is.null(r$tab) && !any(names(r$settings) %in% names(rc_link_schema()$meta_loci))) return()
      a <- rc_link_settings_to_apply("meta_loci", r, defaults = TRUE)
      if (identical(s$source, "stored")) a$values[["metalocus-max_loci"]] <- NULL  # only on-demand sets read a sample
      rc_link_apply(session, "meta_loci", rc_metalocus_request_with_defaults(r), prefix = "metalocus-")
      updateTabsetPanel(session, "tabs", selected = r$tab %||% "Libraries")
      pending_groups(list(a = r$settings$ml_a, b = r$settings$ml_b))
      expected <- a$values[!names(a$values) %in% c("metalocus-group_a", "metalocus-group_b")]
      names(expected) <- sub("^metalocus-", "", names(expected))
      expected$tabs <- r$tab %||% "Libraries"
      rc_link_confirm(input, expected, function(ok, missing = character()) {
        if (!ok) showNotification(metalocus_link_mismatch_message(missing), type = "warning", duration = 15)
      })
    })
    pending_groups <- reactiveVal(NULL)
    pending_set <- reactiveVal(NULL)
    rc_metalocus_arrival_server(input, session, pending_set)

    all_runs <- reactive(fst::metadata_fst(files()[[1]])$columnNames)
    groups <- reactive({
      runs <- if (input$source == "stored") fst::metadata_fst(files()[[req(input$motif)]])$columnNames else all_runs()
      metalocus_groups(subset(), runs)
    })
    region_lines <- reactive({
      file <- input$region_file
      c(if (!is.null(file)) readLines(file$datapath, warn = FALSE), input$region_text)
    })

    # On-demand locus sets: windows first (cheap), then the cost check, then the read on "Aggregate".
    windows <- reactive({
      window <- as.integer(input$window)
      n <- max(1L, as.integer(input$max_loci %||% 500L))
      switch(input$source,
        annotation = {
          orfs <- metalocus_class_orfs(collection(), req(input$class), cds())
          orfs <- orfs[metalocus_sample(length(orfs), n)]
          metalocus_windows(metalocus_anchor_points(orfs, input$anchor), tx(), window)
        },
        codon = {
          sample <- cds()[metalocus_sample(length(cds()), max(n, 2000L))]
          points <- metalocus_codon_points(sample, ORFik::txSeqsFromFa(sample, collection(), is.sorted = TRUE),
                                           strsplit(req(input$codons), "[ ,;]+")[[1]])
          metalocus_windows(points[metalocus_sample(length(points), n)], tx(), window)
        },
        upload = {
          validate(need(metalocus_upload_given(region_lines()),
                        "No regions given: paste region IDs or coordinates, or choose a file."))
          regions <- metalocus_parse_regions(region_lines())
          validate(need(nrow(regions) > 0, "No valid region in the upload"))
          gene_names <- if (any(regions$kind == "id")) get_gene_name_categories(collection()) else NULL
          p <- metalocus_region_points(regions, tx(), cds(), gene_names, input$anchor)
          keep <- metalocus_sample(length(p$points), n)
          w <- metalocus_point_windows(p$points[keep], tx(), window, p$genomic[keep])
          attr(w, "invalid") <- rbind(attr(regions, "invalid"), p$unresolved)
          w
        })
    }) %>% bindCache(collection_key(), input$source, input$class, input$codons, region_lines(), input$anchor,
                     input$window, input$max_loci, cache = "session")
    cost <- reactive({
      req(input$source != "stored")
      metalocus_cost(length(windows()), nrow(groups()))
    })
    output$cost <- renderUI({
      c <- cost()
      invalid <- attr(windows(), "invalid")
      tagList(tags$p(style = if (c$ok) "" else "color:#b00020", c$message),
              if (isTRUE(attr(windows(), "dropped") > 0)) tags$small(attr(windows(), "dropped"), " windows cut by transcript ends left out. "),
              if (NROW(invalid)) tags$small(sprintf("%d input lines skipped (first: line %d, %s)", nrow(invalid),
                                                    invalid$line[1], invalid$reason[1])))
    })
    aggregated <- reactive({
      validate(need(cost()$ok, cost()$message))
      metalocus_aggregate(windows(), index(), groups())
    }) %>% bindCache(collection_key(), input$source, input$class, input$codons, region_lines(), input$anchor,
                     input$window, input$max_loci, subset_hash(), cache = "session") %>%
      bindEvent(input$aggregate)

    aggregated_source <- reactiveVal(NULL)
    observeEvent(input$aggregate, aggregated_source(input$source), priority = 10)
    counts <- reactive({
      if (input$source == "stored") {
        # product contract: the precomputed library-major matrix when it is a hit, else the same live
        # read (precompute_metaloci.R); identical value either way
        return(metalocus_counts_get(rc_collection_dir(collection()), files()[[req(input$motif)]], input$motif,
                                    groups()$Run, input$window))
      }
      # errors of another input mode do not leak into this one (QA 2026-12-12 r3 #12)
      validate(need(identical(aggregated_source(), input$source), "Press 'Update plot' to aggregate this input."))
      agg <- aggregated()
      keep <- agg$positions >= input$window[1] & agg$positions <= input$window[2]
      validate(need(any(keep), "Press 'Update plot' for the new window"))
      agg$counts[, keep, drop = FALSE]
    })
    anchor_kind <- reactive(if (input$source == "stored") input$motif else if (input$anchor == "stop") "TTS" else "TIS")
    result_body <- function() {
      req(nrow(groups()) > 0)
      cnt <- counts()
      # QA 2026-12-13, 07: no library passing the minimum is a normal, final result (an error here ended the session)
      eligible <- metalocus_eligible(cnt, input$min_psites %||% 0)
      validate(need(eligible$n > 0L, eligible$message))
      res <- metalocus_view(cnt, groups(), input$normalise, input$order_by, anchor_kind(), input$min_psites %||% 0)
      res$product <- rc_product_info(cnt)  # provenance badge (NULL for on-demand sources)
      res
    }
    result_key <- function() list(collection_key(), input$source, input$motif, input$class, input$codons, region_lines(),
                                  input$anchor, input$max_loci, input$aggregate, subset_hash(), input$window, input$normalise,
                                  input$order_by, input$min_psites)
    # stored tables: the view is a pure function of the key, so all sessions share it (the app cache; the 19k-library
    # read + view took ~2 s in every new session); on-demand sets hold per-session aggregates: session cache
    result_stored <- reactive(result_body()) %>% bindCache(result_key(), "stored")
    result_demand <- reactive(result_body()) %>% bindCache(result_key(), cache = "session")
    result <- reactive(if (identical(input$source, "stored")) result_stored() else result_demand())
    set_label <- reactive(switch(input$source, stored = input$motif, annotation = paste(input$class, input$anchor),
                                 codon = input$codons, upload = paste("upload", input$anchor)))

    observeEvent(result(), {
      g <- levels(droplevels(result()$groups$group))
      # a link's group A / B (link audit 2026-12-16, 1b): applied when its groups are listed, else reported
      want <- pending_groups()
      if (!is.null(want)) {
        pending_groups(NULL)
        bad <- c(if (!is.null(want$a) && !want$a %in% g) "Group A", if (!is.null(want$b) && !want$b %in% g) "Group B")
        if (length(bad)) showNotification(metalocus_link_mismatch_message(bad), type = "warning", duration = 15)
      }
      sel_a <- if (!is.null(want$a) && want$a %in% g) want$a else if (isTRUE(input$group_a %in% g)) input$group_a else g[min(2L, length(g))]
      sel_b <- if (!is.null(want$b) && want$b %in% g) want$b else if (isTRUE(input$group_b %in% g)) input$group_b else g[1]
      updateSelectInput(session, "group_a", choices = g, selected = sel_a)
      updateSelectInput(session, "group_b", choices = g, selected = sel_b)
      updateSelectInput(session, "loci_group", choices = c("All groups" = "", g), selected = input$loci_group)
    })

    output$summary <- shiny::renderUI({
      res <- result()
      missing <- attr(groups(), "missing")
      # one short line; how position 0 and the peak score are defined sits behind the info icon
      help <- sprintf(paste("Position 0 = first nt of the anchor codon. Peak score = mean P-sites per nt at %d to %d",
                            "/ mean of the plotted window (1 = no peak; changes with the window)."),
                      min(res$peak_at), max(res$peak_at))
      shiny::tags$p(class = "rc-note rc-metaloci-summary",
                    sprintf("%s libraries in %d group(s)%s%s.", format(nrow(res$counts), big.mark = ","),
                            nlevels(droplevels(res$groups$group)),
                            if (res$n_low) sprintf("; %d below the P-site minimum", res$n_low) else "",
                            if (length(missing)) sprintf("; %d without collection data", length(missing)) else ""),
                    " ", shiny::tags$span(class = "rc-help-icon", title = help, `aria-label` = help, role = "img",
                                          shiny::icon("circle-info")),
                    if (!is.null(res$product)) shiny::tagList(shiny::tags$br(), rc_product_badge(res$product)))
    })
    # Empty states above the plots: nothing to read yet (on-demand set not aggregated) or no stored table
    output$status <- shiny::renderUI({
      n_files <- tryCatch(length(files()), error = function(e) NA_integer_)
      if (identical(input$source, "stored") && identical(n_files, 0L))
        return(rc_empty_state("No stored motif table for this species yet: choose Annotation class, Codon motif or Uploaded regions.",
                              icon = "table-list"))
      if (!identical(input$source, "stored") && !isTruthy(input$aggregate))
        return(rc_empty_state("Choose the loci on the left, then press 'Update plot'.", icon = "play"))
      NULL
    })
    output$groups_note <- shiny::renderUI({
      n <- tryCatch(nlevels(droplevels(result()$groups$group)), error = function(e) NA_integer_)
      if (is.na(n) || n >= 2L) return(NULL)
      shiny::tags$p(class = "rc-note", shiny::icon("circle-info"),
                    "One group: make two groups in Select (or split by a column there) to see a difference track.")
    })
    output$loci_empty <- shiny::renderUI({
      if (!identical(input$source, "stored") || isTruthy(input$load_loci)) return(NULL)
      rc_empty_state("Press 'Load loci' to read one row per locus of this set.", icon = "bars")
    })
    output$heatmap <- rc_render_plotly(metalocus_heatmap_plot(result(), input$heatmap_mode, row_cap))
    output$profile <- rc_render_plotly(libmatrix_frame_profile_plot(result()$profile, metalocus_value_label(result()$normalise)))
    output$frame_share <- rc_render_plotly(libmatrix_frame_share_plot(result()$frame_share, result()$region))
    difference <- reactive({
      res <- result()
      a <- input$group_a; b <- input$group_b
      if (!(isTruthy(a) && isTruthy(b) && a != b)) return(NULL)
      study <- if (isTRUE(input$within_study) && !is.null(metadata) && "BioProject" %in% names(metadata))
        as.character(metadata$BioProject[match(rownames(res$values), metadata$Run)]) else NULL
      tryCatch(libmatrix_difference(res$values, res$groups$group, a, b, study), error = function(e) {
        showNotification(conditionMessage(e), type = "warning"); NULL
      })
    })
    output$overlay <- rc_render_plotly({
      res <- result()
      a <- input$group_a; b <- input$group_b
      difference <- difference()
      label <- if (is.null(difference)) "" else sprintf("%s - %s%s", a, b,
        if (is.na(attr(difference, "studies"))) "" else sprintf(" (%d studies)", attr(difference, "studies")))
      profiles <- data.table::data.table(position = res$profile$position, group = res$profile$group, value = res$profile$value)
      libmatrix_overlay_plot(profiles, difference, label, metalocus_value_label(res$normalise),
                             colours = rc_subset_group_colours(subset()))  # the Select page's group colours
    })

    # Loci as rows: on-demand sets already hold per-locus sums; stored sets load their loci on request.
    stored_loci <- reactive({
      dir <- motif_dir()
      n <- max(1L, floor(getOption("RiboCrypt.metaloci_cap", 5e4) / max(nrow(groups()), 1L)))
      agg <- metalocus_stored_loci_get(rc_collection_dir(collection()), dir, input$motif, min(n, 2000L), index(), groups())
      validate(need(!is.null(agg), "No stored loci for this motif table"))
      agg
    }) %>% bindCache(collection_key(), input$motif, subset_hash(), cache = "session") %>% bindEvent(input$load_loci)
    output$loci_cost <- renderUI({
      req(input$source == "stored")
      n <- max(1L, floor(getOption("RiboCrypt.metaloci_cap", 5e4) / max(nrow(groups()), 1L)))
      tagList(tags$small(metalocus_cost(min(n, 2000L), nrow(groups()))$message),
              rc_product_badge(tryCatch(rc_product_info(stored_loci()), error = function(e) NULL)))
    })
    loci_rows <- reactive({
      agg <- if (input$source == "stored") stored_loci() else aggregated()
      keep <- agg$positions >= input$window[1] & agg$positions <= input$window[2]
      agg$loci <- agg$loci[, keep, , drop = FALSE]
      metalocus_loci_rows(agg, if (isTruthy(input$loci_group)) input$loci_group else NULL, input$normalise,
                          metalocus_peak_positions(anchor_kind()))
    })
    output$loci <- rc_render_plotly({
      rows <- loci_rows()
      groups <- factor(rep(sprintf("%d loci", nrow(rows$values)), nrow(rows$values)))
      zlim <- c(0, stats::quantile(rows$values, 0.995, names = FALSE))
      p <- libmatrix_heatmap_plot(rows$values, groups, "Viridis", zlim, row_cap, side = rows$score,
                                  side_title = metalocus_peak_label(metalocus_peak_positions(anchor_kind())),
                                  row_label = "Loci", source = "metalocus_loci")
      focus <- match(focus_locus(), rownames(rows$values))
      if (!is.na(focus) && nrow(rows$values) <= row_cap) p <- plotly::layout(p, annotations = list(list(
        x = 0, xref = "paper", y = focus, text = "\u25B6", showarrow = FALSE, xanchor = "right")))
      plotly::event_register(p, "plotly_click")
    })
    view_request <- reactiveVal(NULL)
    observeEvent(plotly::event_data("plotly_click", source = "metalocus_loci", session = session), {
      ed <- plotly::event_data("plotly_click", source = "metalocus_loci", session = session)
      locus <- metalocus_clicked_locus(ed, loci_rows(), row_cap)
      req(locus)
      view_request(rc_view_request("single_locus", subset(), locus = locus,
                                   target = if (grepl("^ENS", locus)) "megabrowser" else "browser"))
    })

    output$fairness <- renderUI({
      if (is.null(subset()) || is.null(metadata)) return(NULL)
      tryCatch(rc_subset_fairness_badge(subset(), metadata), error = function(e) NULL)
    })

    # Export: the plot of the open tab and the table it draws
    export_plot <- reactive(session$ns(c(Libraries = "heatmap", `Groups side by side` = "overlay", `Merged per group` = "profile",
                                         `Frame share` = "frame_share", `Loci as rows` = "loci")[[input$tabs %||% "Libraries"]]))
    export_data <- reactive(switch(input$tabs %||% "Libraries",
      Libraries = metalocus_library_table(result()),
      `Frame share` = data.table::as.data.table(result()$frame_share),
      `Loci as rows` = { r <- loci_rows(); data.table::data.table(locus = rownames(r$values), peak_score = as.numeric(r$score), r$values) },
      `Groups side by side` = metalocus_comparison_table(result()$profile, difference(), input$group_a, input$group_b),
      data.table::as.data.table(result()$profile)))
    # QA 2026-12-13, 01 / 07: no export without a current result, and no "comparison" export of one group
    export_available <- reactive({
      ok <- tryCatch(!is.null(result()), error = function(e) FALSE)
      if (!ok) return(FALSE)
      if (identical(input$tabs, "Groups side by side")) return(nlevels(droplevels(result()$groups$group)) >= 2L)
      TRUE
    })
    norm_text <- reactive(c(share = "share of the library's P-sites in the window", z = "z-score within the library", raw = "P-sites (raw counts)")[[input$normalise]])
    rc_export_server("export", plot_id = export_plot, data = export_data,
                     provenance = reactive(rc_export_provenance(
                       page = paste("Meta-loci:", input$tabs %||% "Libraries"),
                       sentence = sprintf(paste("Ribo-seq P-sites of the libraries aggregated over the locus set '%s' (%s), window %d to %d nt from the anchor",
                                                "(position 0 = first nt of the anchor codon); value per library: %s; libraries with fewer than %s P-sites in the window left out."),
                                          set_label(), c(stored = "stored motif table", annotation = "annotation class", codon = "codon motif", upload = "uploaded regions")[[input$source]],
                                          input$window[1], input$window[2], norm_text(), format(input$min_psites %||% 0, big.mark = ",")),
                       collection = collection(), subset = subset(), metadata = metadata, normalisation = norm_text(),
                       # input (selection) vs effective (plotted) libraries, QA 2026-12-13, 01
                       extra = tryCatch(metalocus_export_counts(result(), groups()), error = function(e) NULL),
                       request = tryCatch({
                         ls <- rc_metalocus_input_locus_set(input$source, input$motif, input$class, input$codons, input$anchor)
                         if (!is.null(ls)) rc_view_request("meta_loci", subset(), locus_set = ls)
                       }, error = function(e) NULL))),
                     filename = reactive(gsub("[^A-Za-z0-9._-]+", "_", sprintf("RC_metaloci_%s_%s", set_label(), tolower(input$tabs %||% "libraries")))),
                     available = export_available,
                     runs = reactive(data.table::data.table(Run = rownames(result()$values), group = as.character(result()$groups$group))))

    peaks <- reactive(data.table::data.table(Run = names(result()$peak), group = as.character(result()$groups$group),
                                             metaloci_peak = unname(result()$peak), locus_set = set_label()))
    output$download_libraries <- downloadHandler(
      filename = function() sprintf("metaloci_%s_%s_libraries.csv", input$source, input$normalise),
      content = function(file) data.table::fwrite(metalocus_library_table(result()), file))
    output$download_profiles <- downloadHandler(
      filename = function() sprintf("metaloci_%s_%s_group_profiles.csv", input$source, input$normalise),
      content = function(file) data.table::fwrite(result()$profile, file))
    output$download_peaks <- downloadHandler(
      filename = function() sprintf("metaloci_%s_peak_scores.csv", input$source),
      content = function(file) data.table::fwrite(peaks(), file))

    list(subset_out = reactive(NULL), view_request = reactive(view_request()),
         metrics_out = reactive(tryCatch(peaks()[, .(Run, metaloci_peak, locus_set)], error = function(e) NULL)))
  })
}

#' Locus id of a click on the loci-as-rows heatmap
#' @param event plotly click event data (y = display row)
#' @param rows list from metalocus_loci_rows()
#' @param cap integer, display row cap used for the plot
#' @return character locus id or NULL
#' @keywords internal
metalocus_clicked_locus <- function(event, rows, cap) {
  y <- suppressWarnings(as.numeric(event$y))
  if (!length(y) || !is.finite(y[1])) return(NULL)
  bins <- libmatrix_row_bins(factor(rep("loci", nrow(rows$values))), cap)
  hit <- which(bins == round(y[1]))
  if (!length(hit)) return(NULL)
  rownames(rows$values)[hit[1]]
}

#' Page-local styles of the Meta-loci page (sidebar spacing, help icon, csv drawer)
#' @keywords internal
metalocus_css <- function() {
  shiny::tags$style(shiny::HTML("
.rc-metaloci-summary { margin: 6px 0 8px 0; }
.rc-help-icon { color: var(--rc-accent, #218477); cursor: help; }
.rc-metaloci-adv > .rc-advanced-body { display: block; }
.rc-metaloci-csv { margin-top: 4px; }
@media (max-width: 760px) { .rc-metaloci-export { margin-bottom: 4px !important; }
  #metalocus-tabs { flex-wrap: nowrap; overflow-x: auto; overflow-y: hidden; scrollbar-width: thin; }
  #metalocus-tabs > li > a { white-space: nowrap; padding: 8px 10px; } }"))
}

#' Libraries that pass the P-site minimum of a meta-loci count matrix
#' @param counts numeric matrix, libraries x positions
#' @param min_psites numeric
#' @return list(n = passing libraries, message = terminal-state text when none passes)
#' @keywords internal
metalocus_eligible <- function(counts, min_psites = 0) {
  tot <- rowSums(counts)
  n <- sum(tot >= max(min_psites, 1e-9))
  list(n = n, message = sprintf(paste("No library has at least %s P-sites in the window (%s libraries, highest %s):",
                                      "lower 'Minimum P-sites in window per library'."),
                                format(min_psites, big.mark = ",", scientific = FALSE), format(nrow(counts), big.mark = ","),
                                format(if (length(tot)) max(tot) else 0, big.mark = ",", scientific = FALSE)))
}

#' Export counts of a meta-loci view: libraries asked for vs libraries plotted (QA 2026-12-13, 01)
#' @param res metalocus_view() result
#' @param groups metalocus_groups() table (libraries with collection data; attribute "missing")
#' @return named character
#' @keywords internal
metalocus_export_counts <- function(res, groups) {
  missing <- length(attr(groups, "missing"))
  c(libraries_in_selection = as.character(nrow(groups) + missing),
    libraries_without_collection_data = as.character(missing),
    libraries_below_psite_minimum = as.character(res$n_low),
    libraries_plotted = as.character(nrow(res$values)),
    groups_plotted = as.character(nlevels(droplevels(res$groups$group))))
}

#' Table of the Groups side by side export: the group profiles and, when two groups are compared,
#' the difference track (QA 2026-12-13, 01)
#' @param profile libmatrix_group_profile() table
#' @param difference libmatrix_difference() table or NULL
#' @param a,b character, compared groups
#' @return data.table(group, position, frame, value, libraries)
#' @keywords internal
metalocus_comparison_table <- function(profile, difference = NULL, a = NULL, b = NULL) {
  out <- data.table::as.data.table(profile)
  out[, group := as.character(group)]
  if (is.null(difference) || !nrow(difference)) return(out[])
  d <- data.table::data.table(group = sprintf("%s - %s", a, b), position = as.integer(difference$position),
                              frame = as.integer(difference$position) %% 3L, value = as.numeric(difference$difference),
                              libraries = NA_integer_)
  rbind(out, d, fill = TRUE)[]
}

#' A Meta-loci request whose settings are completed with the schema defaults (the link wins as a whole)
#' @keywords internal
rc_metalocus_request_with_defaults <- function(r) {
  schema <- rc_link_schema()$meta_loci
  for (k in names(schema)) if (is.null(r$settings[[k]]) && !is.null(schema[[k]]$default)) r$settings[[k]] <- schema[[k]]$default
  r
}

#' Warning of a Meta-loci link whose settings did not all apply
#' @param missing character, input ids (without the module prefix) or labels
#' @keywords internal
metalocus_link_mismatch_message <- function(missing) {
  lab <- c(tabs = "view tab", window = "window", normalise = "normalisation", heatmap_mode = "heatmap colour",
           min_psites = "P-site minimum", order_by = "library order", max_loci = "maximum loci", within_study = "within study")
  shown <- ifelse(missing %in% names(lab), lab[missing], missing)
  paste0("This link's ", paste(shown, collapse = ", "), " did not apply: the Meta-loci view differs from the link's.")
}
