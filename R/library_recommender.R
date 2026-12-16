# Library recommender (app v2 phase 3, builder F1; design_features/SPECS.md item 2): "best
# libraries for this gene". The rank is one visible number: P-sites of the gene in its CDS (the
# quantity that decides whether a single-library track looks good). Filters are explicit (QC
# grade, inhibitor, cap per study); frame share and grade describe the whole library, not the
# gene. No composite score.

#' QC grades ordered best first
#' @keywords internal
library_recommender_grades <- function() c("A", "B", "C", "D")

#' Rank the libraries of a collection for one gene
#'
#' @param libs gene_card_libraries() (Run, cds, cpm, study, group, inhibitor, grade), grade D included
#' @param metrics data.frame(Run, frame0 (\%), unique_pct, read_length_mode) or NULL (library_metrics product)
#' @param min_grade "A", "B", "C", "D" (keep this grade and better) or "any" (also ungraded libraries)
#' @param inhibitor NULL / "any" or inhibitor labels to keep
#' @param per_study maximum libraries per study in the ranked list (0 / NA = no cap)
#' @param min_psites minimum P-sites in the CDS
#' @param cap apply the per-study cap (FALSE returns all candidates, for the dot plot)
#' @return data.table(rank, Run, psites, cpm, frame0, grade, group, inhibitor, study, read_length,
#' unique_pct) sorted by psites (descending), ties by Run (stable)
#' @keywords internal
library_recommender_table <- function(libs, metrics = NULL, min_grade = "B", inhibitor = NULL, per_study = 3L,
                                      min_psites = 1, cap = TRUE) {
  # NULL / empty libs or a missing column (organisms without inhibitor labels, no product) -> typed NA columns
  n <- if (is.null(libs)) 0L else NROW(libs)
  col <- function(name, na = NA_character_) if (!is.null(libs) && name %in% names(libs) && length(libs[[name]]) == n) libs[[name]] else rep(na, n)
  x <- data.table::data.table(Run = as.character(col("Run")), psites = as.numeric(col("cds", NA_real_)), cpm = as.numeric(col("cpm", NA_real_)),
                              grade = as.character(col("grade")), group = as.character(col("group")),
                              inhibitor = as.character(col("inhibitor")), study = as.character(col("study")))
  m <- if (is.null(metrics)) NULL else match(x$Run, metrics$Run)
  metric <- function(name) if (!is.null(m) && name %in% names(metrics)) as.numeric(metrics[[name]])[m] else rep(NA_real_, nrow(x))
  x[, `:=`(frame0 = metric("frame0"), read_length = metric("read_length_mode"), unique_pct = metric("unique_pct"))]
  if (!identical(min_grade, "any")) {
    ok <- library_recommender_grades()[seq_len(match(min_grade, library_recommender_grades()))]
    x <- x[grade %in% ok]
  }
  keep_inhibitor <- inhibitor
  if (length(keep_inhibitor) && !"any" %in% keep_inhibitor) x <- x[x$inhibitor %in% keep_inhibitor]
  x <- x[!is.na(psites) & psites >= min_psites]
  x <- x[order(-psites, Run)]
  if (cap && !is.na(per_study) && per_study > 0L) x <- x[, utils::head(.SD, per_study), by = study][order(-psites, Run)]
  x[, rank := seq_len(.N)]
  data.table::setcolorder(x, c("rank", "Run", "psites", "cpm", "frame0", "grade", "group", "inhibitor", "study", "read_length", "unique_pct"))
  x[]
}

#' Subset of the top N recommended libraries
#' @param tab library_recommender_table()
#' @param n libraries
#' @param gene_label gene symbol
#' @param organism organism of the collection
#' @return rc_subset (one group "Best <n> for <gene>") or NULL
#' @keywords internal
library_recommender_subset <- function(tab, n, gene_label, organism) {
  runs <- utils::head(tab$Run, max(0L, as.integer(n)))
  if (!length(runs)) return(NULL)
  label <- sprintf("Best %d for %s", length(runs), gene_label)
  rc_subset(stats::setNames(list(runs), label), organism, source = "manual", label = label,
            recipe = list(recommender = list(gene = gene_label, n = length(runs), rank = "P-sites in the CDS")))
}

#' Validate the "Top N" field against the ranked table (pure; tested)
#' @param n value of the numeric input (NULL, NA, numeric or text)
#' @param n_rows rows of the ranked table
#' @return list(n = integer N used (capped at n_rows) or NA when invalid, message = NULL or the problem,
#'  caption = text shown above the ranked table)
#' @keywords internal
library_recommender_top_n <- function(n, n_rows) {
  n_rows <- as.integer(n_rows %||% 0L)
  v <- suppressWarnings(as.numeric(n %||% NA))
  if (length(v) != 1L || is.na(v) || v < 1 || v != round(v)) {
    return(list(n = NA_integer_, message = "Top N must be a whole number of at least 1.",
                caption = sprintf("Top N is not valid (whole number >= 1); %s ranked candidates below.",
                                  format(n_rows, big.mark = ","))))
  }
  used <- as.integer(min(v, n_rows))
  caption <- if (used < 1L) "No ranked candidates: nothing to use." else if (used < v) {
    sprintf("Top N = %d, capped at the %s ranked candidates; ranks 1-%d (# column) are used.", as.integer(v),
            format(n_rows, big.mark = ","), used)
  } else sprintf("Top N = %d of %s ranked candidates; ranks 1-%d (# column) are used.", used, format(n_rows, big.mark = ","), used)
  list(n = used, message = NULL, caption = caption)
}

#' Inhibitor choices of the recommender: "Any" + one entry per label with its library count
#' @param inhibitor character labels (NULL, empty or all NA give only "Any": organisms without inhibitor labels)
#' @return named character, names "<label> (<n>)"
#' @keywords internal
library_recommender_inhibitor_choices <- function(inhibitor) {
  v <- as.character(inhibitor)
  v <- v[!is.na(v) & nzchar(v)]
  if (!length(v)) return(c("Any" = "any"))
  counts <- sort(table(v), decreasing = TRUE)
  c("Any" = "any", stats::setNames(names(counts), sprintf("%s (%s)", names(counts), as.integer(counts))))
}

#' Recommender UI (a tab of the gene card)
#' @keywords internal
library_recommender_ui <- function(id) {
  ns <- shiny::NS(id)
  tags <- shiny::tags
  tags$div(class = "rc-gene-reco",
    tags$div(class = "rc-gene-controls",
      shiny::selectInput(ns("min_grade"), "QC grade", c("A only" = "A", "B or better" = "B", "C or better" = "C", "Any (also ungraded)" = "any"),
                         selected = "B", width = "170px"),
      shiny::selectizeInput(ns("inhibitor"), "Inhibitor", choices = c("Any" = "any"), selected = "any", multiple = TRUE, width = "220px"),
      shiny::numericInput(ns("per_study"), "Max per study", value = 3, min = 0, max = 50, step = 1, width = "120px"),
      shiny::numericInput(ns("top_n"), "Top N", value = 10, min = 1, max = 200, step = 1, width = "100px")),
    tags$p(class = "rc-gene-note", shiny::textOutput(ns("summary"), inline = TRUE)),
    tags$p(class = "rc-gene-note", tags$strong(shiny::textOutput(ns("top_n_caption"), inline = TRUE))),
    tags$div(class = "rc-gene-actions",
      shiny::actionButton(ns("use_top"), "Use top N as selection", icon = shiny::icon("layer-group"), class = "btn btn-primary btn-sm"),
      shiny::actionButton(ns("open_browser"), "Open in Tracks", icon = shiny::icon("chart-line"), class = "btn btn-outline-primary btn-sm",
                          title = "Track browser with the selected row (or #1) at this gene"),
      shiny::downloadButton(ns("download"), "Table (csv)", class = "btn btn-outline-secondary btn-sm")),
    rc_scroll_x(rc_table_output(ns("table"))),
    plotly::plotlyOutput(ns("plot"), height = "auto"),
    tags$p(class = "rc-gene-note", "Rank = P-sites of this gene in its CDS (primary isoform, all mappers), after the filters; no hidden score.",
           "Frame-0 share, read length and grade describe the whole library, not this gene. 'Max per study' keeps one deep study from filling the list."))
}

#' Recommender server
#' @param id module id
#' @param libs reactive gene_card_libraries() WITHOUT the grade D filter
#' @param gene reactive one-row gene table (gene_id, symbol, tx_name)
#' @param metrics reactive data.frame(Run, frame0, ...) or NULL
#' @param organism reactive character
#' @return list(subset_out = reactive rc_subset or NULL, view_request = reactive rc_view_request or NULL)
#' @keywords internal
library_recommender_server <- function(id, libs, gene, metrics = shiny::reactive(NULL), organism = shiny::reactive(NA_character_)) {
  shiny::moduleServer(id, function(input, output, session) {
    is_phone <- rc_session_is_cellphone(session)
    subset_out <- shiny::reactiveVal(NULL)
    view_request <- shiny::reactiveVal(NULL)
    shiny::observe({
      choices <- library_recommender_inhibitor_choices(libs()$inhibitor)
      shiny::updateSelectizeInput(session, "inhibitor", choices = choices, selected = "any")
    })
    args <- shiny::reactive(list(min_grade = input$min_grade %||% "B", inhibitor = input$inhibitor %||% "any",
                                 per_study = suppressWarnings(as.integer(input$per_study %||% 3L))))
    candidates <- shiny::reactive(library_recommender_table(libs(), metrics(), args()$min_grade, args()$inhibitor, cap = FALSE))
    ranked <- shiny::reactive(library_recommender_table(libs(), metrics(), args()$min_grade, args()$inhibitor, args()$per_study))
    top_n_check <- shiny::reactive(library_recommender_top_n(input$top_n %||% 10L, nrow(ranked())))
    top_n <- shiny::reactive({
      n <- top_n_check()$n
      if (is.na(n)) 0L else n
    })
    output$top_n_caption <- shiny::renderText(top_n_check()$caption)
    output$summary <- shiny::renderText({
      r <- ranked()
      sprintf("%s libraries of %s studies pass the filters and have P-sites in the CDS of %s (%s candidates before the per-study cap).",
              format(nrow(r), big.mark = ","), format(data.table::uniqueN(r$study), big.mark = ","), gene()$symbol,
              format(nrow(candidates()), big.mark = ","))
    })
    output$table <- rc_render_table({
      r <- ranked()
      show <- r[, .(`#` = rank, Run, `P-sites in CDS` = round(psites), CPM = round(cpm, 1), `Frame 0 (%)` = round(frame0), Grade = grade,
                    `Tissue | cell line` = group, Inhibitor = inhibitor, Study = study, `Read length` = read_length)]
      rc_table(show, selection = "single", digits = NULL, page_length = if (is_phone) 8L else 12L,
               options = list(searching = FALSE, order = list(list(0L, "asc"))))
    }, server = TRUE)
    output$plot <- plotly::renderPlotly(
      library_recommender_plot(candidates(), utils::head(ranked()$Run, top_n()), gene()$symbol, is_phone))
    shiny::observeEvent(input$use_top, {
      chk <- top_n_check()
      if (!is.null(chk$message)) return(shiny::showNotification(chk$message, type = "error", duration = 5))
      s <- library_recommender_subset(ranked(), top_n(), gene()$symbol, organism())
      if (is.null(s)) return(shiny::showNotification("No library passes the filters.", type = "warning"))
      subset_out(s)
      shiny::showNotification(sprintf("Selection '%s' is now active on every level.", s$label), type = "message", duration = 4)
    })
    shiny::observeEvent(input$open_browser, {
      r <- ranked()
      i <- input$table_rows_selected
      run <- if (length(i) == 1L && i <= nrow(r)) r$Run[i] else r$Run[1]
      if (is.na(run) || !length(run)) return(shiny::showNotification("No library passes the filters.", type = "warning"))
      view_request(structure(rc_view_request("single_locus", rc_subset(list(Library = run), organism(), label = run),
                                             locus = list(id = gene()$tx_name, gene = gene()$gene_id), target = "browser"),
                             nonce = stats::runif(1)))
    })
    output$download <- shiny::downloadHandler(
      filename = function() sprintf("best_libraries_%s.csv", gene()$symbol),
      content = function(file) data.table::fwrite(ranked(), file))
    list(subset_out = shiny::reactive(subset_out()), view_request = shiny::reactive(view_request()), ranked = ranked)
  })
}
