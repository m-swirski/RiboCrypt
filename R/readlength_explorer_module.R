# Read-length and offset explorer (app v2 phase 3): module shown as the "Read lengths" tab of the QC section.
# Answers "which read lengths can I trust in this selection": a per-length summary with the study as the unit and
# a heatmap libraries x read length (share of P-sites, frame-0 share or P-site offset), grouped and sorted;
# a click on a row opens the QC card of that library. Reads stored QC tables only (R/readlength_explorer_data.R).

#' Read-length explorer: UI (content of a tab; no tabPanel)
#' @param id module id
#' @keywords internal
readlength_explorer_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(codon_atlas_css(), shiny::tags$style(shiny::HTML(
    ".rl-verdicts{display:flex;flex-wrap:wrap;gap:6px 14px;font-size:0.88rem;margin:2px 0 8px}
     .rl-verdicts b{font-weight:650}.rl-dot{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:5px}
     .rl-page h5{font-size:1rem;font-weight:650;margin:18px 0 4px}.rl-page{width:100%}
     @media (max-width: 760px){.ca-page.rl-page{padding:0 0 16px}}")),
    shiny::div(class = "ca-page rl-page",
      shiny::div(class = "ca-head", shiny::h2(shiny::textOutput(ns("title"), inline = TRUE)),
        shiny::p(class = "ca-sub", "Which read lengths carry the P-sites of the selected libraries, how periodic each length is",
                 "(frame-0 share of CDS P-sites after shifting; one third = no periodicity) and which P-site offset the",
                 "pipeline used. Stored QC tables; counts are score-weighted reads.")),
      shiny::uiOutput(ns("status")),
      shiny::div(class = "ca-controls",
        shinyWidgets::radioGroupButtons(ns("value"), "Heatmap shows",
          choices = c(`Share of P-sites` = "share", `Frame-0 share` = "frame0", `P-site offset` = "offset"), selected = "share", size = "sm"),
        shiny::selectInput(ns("group_by"), "Group rows by", width = "190px",
          choices = c(`Selection group` = "selection", Study = "study", `Inhibitor class` = "inhibitor", `QC grade` = "grade", `No grouping` = "none")),
        shiny::selectInput(ns("sort_by"), "Sort inside a group by", width = "210px",
          choices = c(`Main read length` = "main_length", `Frame-0 share at the main length` = "frame0_main", Depth = "depth", Study = "study")),
        rc_page_settings(ns("settings"), title = "More",
          shiny::radioButtons(ns("mapper"), "Reads", c(`All mappers` = "all", `Unique mappers` = "unique"), inline = TRUE),
          shiny::selectInput(ns("quality"), "Quality filter", choices = rc_quality_choices(), selected = "off", width = "220px"),
          shiny::helpText("Off by default here: this page is where flagged libraries are inspected."))),
      shiny::h5("Read lengths of the selection (the study is the unit)"),
      shiny::uiOutput(ns("verdicts")),
      shiny::uiOutput(ns("trust_ui")),
      shiny::h5("Libraries"),
      shiny::uiOutput(ns("heat_note")),
      shiny::uiOutput(ns("heat_ui")),
      shiny::div(class = "ca-dl", shiny::downloadButton(ns("download"), "Download the per-length summary (csv)")),
      shiny::tags$details(class = "ca-foot", shiny::tags$summary("Method"),
        shiny::p("Per library and read length the collection frame table stores the P-site counts per frame in annotated CDS after",
                 "P-site shifting, and the offset used. Share = P-sites of the length / all P-sites of the library. Frame-0 share =",
                 "frame-0 P-sites / P-sites of the length. Summary: median over the libraries of a study, then median and quartiles",
                 "over studies. Verdict of a length: trusted = study-median frame-0 share at least 0.50 and frame 0 the best frame in",
                 "at least 80 % of the libraries using it; weak = frame-0 share below 0.40 or frame 0 best in under half; rare = used",
                 "by fewer than three libraries."),
        shiny::p("Above a few hundred libraries a heatmap row stands for neighbouring libraries of one group (mean share,",
                 "P-site-weighted frame-0 share, most common offset); select fewer libraries or group by study to see single",
                 "libraries. Periodicity says nothing about the codon register: a library can be periodic with the wrong",
                 "offset (see the register flag on the library card)."))))
}

#' Library opened by a click on a heatmap row: the row's library, or the middle library of a binned row
#' @param binned readlength_explorer_bin()
#' @param rows readlength_explorer_rows()
#' @param y the clicked row label
#' @return Run or NULL
#' @keywords internal
readlength_explorer_clicked_run <- function(binned, rows, y) {
  i <- match(as.character(y), readlength_explorer_row_labels(binned, rows))
  if (is.na(i)) return(NULL)
  r <- binned$runs[[i]]
  r[ceiling(length(r) / 2)]
}

#' Read-length explorer: server
#'
#' @param id module id
#' @param data reactive, qc_collection_data() of the active collection (list(table, lengths, organism, key))
#' @param subset reactive, rc_subset or NULL (all libraries)
#' @param on_run function(run): called when a library row is clicked (the QC section opens its library card)
#' @param max_rows heatmap rows before binning (NULL: 600 desktop, 300 phone)
#' @param collection reactive, ORFik experiment / collection name or NULL (provenance of the CSV)
#' @return list(trust = reactive data.table, clicked = reactive Run)
#' @keywords internal
readlength_explorer_server <- function(id, data, subset = shiny::reactive(NULL), on_run = function(run) NULL, max_rows = NULL,
                                       collection = shiny::reactive(NULL), request = shiny::reactive(NULL)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    # QA round 3, 07: a Read lengths link restores the metric, grouping and sort it was copied with (and, QA 2027-01-01,
    # the reads and the quality filter, which decide the libraries and the values shown)
    shiny::observeEvent(request(), {
      r <- request()
      if (!is_rc_view_request(r) || !identical(r$level, "qc") || !identical(r$tab, "readlengths")) return()
      v <- rc_view_request_setting(r, "rl_value"); g <- rc_view_request_setting(r, "rl_group"); o <- rc_view_request_setting(r, "rl_sort")
      if (isTRUE(v %in% readlength_share_choices()$value)) shinyWidgets::updateRadioGroupButtons(session, "value", selected = v)
      if (isTRUE(g %in% readlength_share_choices()$group_by)) shiny::updateSelectInput(session, "group_by", selected = g)
      if (isTRUE(o %in% readlength_share_choices()$sort_by)) shiny::updateSelectInput(session, "sort_by", selected = o)
      m <- rc_view_request_setting(r, "rl_reads"); q <- rc_view_request_setting(r, "rl_quality")
      if (isTRUE(m %in% readlength_share_choices()$mapper)) shiny::updateRadioButtons(session, "mapper", selected = m)
      if (isTRUE(q %in% readlength_share_choices()$quality)) shiny::updateSelectInput(session, "quality", selected = q)
    })
    is_phone <- rc_session_is_cellphone(session)
    max_rows <- max_rows %||% if (is_phone) 300L else 600L
    mapper <- shiny::reactive(if (isTRUE(input$mapper %in% c("all", "unique"))) input$mapper else "all")
    output$title <- shiny::renderText(paste0("Read lengths and P-site offsets · ", data()$organism))
    quality <- shiny::reactive(rc_quality_preset(subset(), rc_quality_table(data()$table), preset = input$quality %||% "off"))
    mats <- shiny::reactive({
      runs <- quality()$table[keep == TRUE]$Run
      m <- readlength_explorer_matrices(data()$lengths, mapper(), runs)
      mp <- mapper()
      keep <- colnames(m$share) %in% readlength_explorer_lengths(data()$lengths[data()$lengths$mapper == mp & Run %in% runs])
      for (k in c("share", "frame0", "offset", "psites", "best0")) m[[k]] <- m[[k]][, keep, drop = FALSE]
      m
    })
    rows <- shiny::reactive(readlength_explorer_rows(mats(), data()$table, if (!is.null(subset())) rc_subset_table(subset())))
    has_data <- shiny::reactive(nrow(mats()$share) > 0 && ncol(mats()$share) > 0)
    output$status <- shiny::renderUI({
      q <- quality()
      counts <- q$counts
      n <- nrow(mats()$share)
      counts[["kept"]] <- n
      counts[["studies"]] <- data.table::uniqueN(rows()$study)
      shiny::tagList(
        rc_quality_chips(counts, "shown", extra = stats::setNames(list(q$counts[["kept"]] - n), "without a stored frame / length table")),
        if (!identical(data()$source, "frames")) shiny::div(class = "ca-note",
          "This collection has no collection frame table: lengths come from the register table or per-sample files and may lack frame counts."))
    })
    trust <- shiny::reactive({
      shiny::validate(shiny::need(has_data(), "No stored read-length table for the selected libraries."))
      readlength_explorer_trust(mats(), rows()$study)
    })
    output$verdicts <- shiny::renderUI({
      t <- trust(); v <- readlength_explorer_verdicts()
      item <- function(k) {
        l <- t[verdict == k]$read_length
        if (!length(l)) return(NULL)
        shiny::span(shiny::span(class = "rl-dot", style = paste0("background:", v$colors[[k]])), shiny::tags$b(v$labels[[k]]), ": ",
                    paste(l, collapse = ", "), " nt")
      }
      shiny::div(class = "rl-verdicts", lapply(c("trusted", "mixed", "weak", "rare"), item))
    })
    output$trust_ui <- shiny::renderUI(codon_atlas_plot_output(ns("trust"), if (is_phone) 330 else 360))
    output$trust <- plotly::renderPlotly(readlength_explorer_trust_plot(trust(), is_phone))
    binned <- shiny::reactive({
      shiny::req(has_data())
      lev <- if (identical(input$group_by, "selection") && !is.null(subset())) rc_subset_group_names(subset())
      ord <- readlength_explorer_order(rows(), input$group_by %||% "selection", input$sort_by %||% "main_length", lev)
      readlength_explorer_bin(mats(), ord, max_rows)
    })
    output$heat_note <- shiny::renderUI({
      b <- binned()
      shiny::div(class = "ca-note", if (b$k > 1L)
        sprintf("%s libraries: one row = %d neighbouring libraries of a group. Click a row to open the QC card of its middle library.",
                format(sum(b$n), big.mark = ","), b$k)
        else sprintf("%s libraries, one row each. Click a row to open the QC card of the library.", format(sum(b$n), big.mark = ",")),
        "Blank = length not used by the library.")
    })
    output$heat_ui <- shiny::renderUI({
      n <- nrow(binned()$share)
      codon_atlas_plot_output(ns("heat"), min(max(260, 80 + n * if (n <= 60) 14 else if (n <= 200) 5 else 1.6), if (is_phone) 760 else 1080))
    })
    output$heat <- plotly::renderPlotly(readlength_explorer_heatmap(binned(), input$value %||% "share", rows(), is_phone, source = ns("heat")))
    clicked <- shiny::reactiveVal(NULL)
    click <- shiny::reactive(suppressWarnings(plotly::event_data("plotly_click", source = ns("heat"), priority = "event")))
    shiny::observeEvent(click(), {
      run <- readlength_explorer_clicked_run(binned(), rows(), unlist(click()$y)[1])
      if (is.null(run)) return()
      clicked(run)
      on_run(run)
    })
    output$download <- shiny::downloadHandler(
      filename = function() sprintf("RC_read_lengths_%s_%s.csv", codon_atlas_org_key(data()$organism), mapper()),
      content = function(file) {
        d <- data.table::copy(trust())
        num <- vapply(d, is.double, logical(1))
        for (j in names(d)[num]) data.table::set(d, j = j, value = signif(d[[j]], 4))
        # "# key: value" lines: collection, selection / scope, aggregation, RiboCrypt version (QA round 3, 08)
        rc_export_write_csv(d, file, readlength_explorer_csv_provenance(collection(), subset(), mapper(),
          input$quality %||% "off", nrow(mats()$share), data.table::uniqueN(rows()$study), data()$organism))
      })
    list(trust = trust, clicked = shiny::reactive(clicked()), binned = binned)
  })
}

#' Provenance of the Read lengths per-length CSV (QA round 3, 08)
#'
#' The file carries "# key: value" lines (rc_export_write_csv()): collection, the selection the summary covers
#' (or all libraries of the collection), how libraries and studies are aggregated, reads and quality filter,
#' and the RiboCrypt version / commit.
#' @param collection,subset as rc_export_provenance()
#' @param mapper "all" or "unique"
#' @param quality quality preset id ("off" = no filter)
#' @param n_libraries,n_studies libraries and studies summarised
#' @param organism character or NULL
#' @return rc_export_provenance() list
#' @keywords internal
readlength_explorer_csv_provenance <- function(collection, subset, mapper, quality = "off", n_libraries = NULL,
                                               n_studies = NULL, organism = NULL) {
  scope <- if (is.null(subset)) "scope: all libraries of the collection (no selection)" else
    paste0("scope: the current selection '", subset$label %||% "selection", "' (not a single study)")
  rc_export_provenance(page = "QC > Read lengths", collection = collection, subset = subset, organism = organism,
    n_libraries = n_libraries, n_studies = n_studies,
    sentence = paste0("Per-length summary of the read lengths; ", scope, "; reads: ",
                      if (identical(mapper, "unique")) "unique mappers" else "all mappers",
                      "; quality filter: ", quality %||% "off", "."),
    normalisation = paste("share = P-sites of the length / all P-sites of the library; frame0 = frame-0 P-sites / P-sites",
                          "of the length; median over the libraries of a study, then median and quartiles over studies",
                          "(the study is the unit)"))
}

#' Read lengths view choices that a share link carries (QA round 3, 07), defaults first
#' @keywords internal
readlength_share_choices <- function() list(value = c("share", "frame0", "offset"),
                                            group_by = c("selection", "study", "inhibitor", "grade", "none"),
                                            sort_by = c("main_length", "frame0_main", "depth", "study"),
                                            mapper = c("all", "unique"), quality = c("off", "standard", "strict"))

#' Share-link settings of the Read lengths view: only known, non-default choices (short links)
#' @param value,group_by,sort_by,mapper,quality character(1) or NULL, the module inputs
#' @return named list (rl_value, rl_group, rl_sort, rl_reads, rl_quality)
#' @keywords internal
readlength_share_settings <- function(value = NULL, group_by = NULL, sort_by = NULL, mapper = NULL, quality = NULL) {
  ch <- readlength_share_choices()
  pick <- function(x, opts) if (is.character(x) && length(x) == 1L && x %in% opts[-1]) x
  Filter(Negate(is.null), list(rl_value = pick(value, ch$value), rl_group = pick(group_by, ch$group_by),
                               rl_sort = pick(sort_by, ch$sort_by), rl_reads = pick(mapper, ch$mapper),
                               rl_quality = pick(quality, ch$quality)))
}
