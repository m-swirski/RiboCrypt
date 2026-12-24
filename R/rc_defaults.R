# Arrival (app v2 phase 3, workflow T2): default gene per species. The Heatmap (MegaBrowser) is NOT drawn
# on arrival (Håkon 2026-12-13: a visit drew the default gene, and a later selection change redrew it while the
# user was elsewhere): it shows "Press Update plot" until the user presses it, a link / single-locus request
# or a paper preset presses it. rc_auto_draw_decision() is kept for the meta-loci and track browser arrivals.
# Off switch for all automatic draws of this file: options(RiboCrypt.auto_draw = FALSE).

#' Gene symbols tried as the default gene of a species, in order (after the launcher's default)
#' @keywords internal
rc_default_gene_symbols <- function() c("ATF4", "ACTB", "GAPDH", "GCN4", "YEL009C", "Act5C", "act-1", "actb1")

#' Default gene of a collection
#'
#' The launcher's gene (`browser_options["default_gene_meta"]`, e.g. "ATF4-ENSG00000128272") when the
#' annotation has it, else the first of rc_default_gene_symbols() present, else the first gene.
#' @param gene_index data.table(value = transcript id, label = "SYMBOL-GENEID") of the collection
#' @param browser_options named character or NULL
#' @return NULL (empty index) or list(gene = label, tx = first transcript of the gene, source)
#' @keywords internal
rc_default_gene <- function(gene_index, browser_options = NULL) {
  if (is.null(gene_index) || !nrow(gene_index)) return(NULL)
  label <- as.character(gene_index$label); value <- as.character(gene_index$value)
  pick <- function(i, source) list(gene = label[i], tx = value[i], source = source)
  opt <- if (!is.null(browser_options) && "default_gene_meta" %in% names(browser_options)) browser_options[["default_gene_meta"]] else NA
  if (!is.na(opt) && nzchar(opt)) {
    i <- match(opt, label)
    if (!is.na(i)) return(pick(i, "launcher"))
  }
  symbol <- toupper(ifelse(grepl("-", label, fixed = TRUE), sub("-[^-]*$", "", label), label))
  for (s in toupper(rc_default_gene_symbols())) {
    i <- match(s, symbol)
    if (!is.na(i)) return(pick(i, "common gene"))
  }
  pick(1L, "first gene")
}

#' Locus of a single-locus request, or the default gene with a notice when the link's gene is unknown
#' @param r rc_view_request (single_locus)
#' @param gene_index data.table(value, label)
#' @param browser_options named character or NULL
#' @param organism character(1) or NULL (for the notice)
#' @return NULL or list(gene, tx, fallback = logical, notice = character or NULL)
#' @keywords internal
rc_request_locus_or_default <- function(r, gene_index, browser_options = NULL, organism = NULL) {
  locus <- megabrowser_request_locus(r, gene_index)
  if (!is.null(locus)) return(c(locus, list(fallback = FALSE, notice = NULL)))
  d <- rc_default_gene(gene_index, browser_options)
  if (is.null(d)) return(NULL)
  list(gene = d$gene, tx = d$tx, fallback = TRUE,
       notice = paste0("This link names the gene '", substr(r$locus$id, 1L, 40L), "', which is not in ",
                       organism %||% "this collection", ". Showing the default gene."))
}

#' Are automatic draws on (default TRUE; `options(RiboCrypt.auto_draw = FALSE)` switches them off)
#' @keywords internal
rc_auto_draw_enabled <- function() isTRUE(getOption("RiboCrypt.auto_draw", TRUE))

#' Largest selection the Heatmap draws without asking when the view is not cached
#' @keywords internal
rc_auto_draw_max_libraries <- function() as.integer(getOption("RiboCrypt.auto_draw_max_libraries", 1500L))

# Views drawn since the app started (all sessions): their tables are in the app-level cache
.rc_drawn_views <- new.env(parent = emptyenv())

#' Key of a heatmap view (collection, transcript, selection)
#' @keywords internal
rc_drawn_key <- function(collection, tx, subset_hash = NULL) paste(collection, tx, subset_hash %||% "All", sep = "|")

#' Remember / look up a drawn view
#' @keywords internal
rc_drawn_note <- function(key) { assign(key, Sys.time(), envir = .rc_drawn_views); invisible(key) }
#' @rdname rc_drawn_note
#' @keywords internal
rc_drawn_has <- function(key) exists(key, envir = .rc_drawn_views, inherits = FALSE)

#' Draw now or ask first (pure)
#' @param n integer, libraries of the view
#' @param warm logical, the view was drawn since the app started (cached)
#' @param enabled logical, rc_auto_draw_enabled()
#' @param max integer, rc_auto_draw_max_libraries()
#' @return "draw" or "ask"
#' @keywords internal
rc_auto_draw_decision <- function(n, warm = FALSE, enabled = rc_auto_draw_enabled(), max = rc_auto_draw_max_libraries()) {
  if (!isTRUE(enabled)) return("ask")
  if (isTRUE(warm) || (length(n) == 1L && !is.na(n) && n <= max)) "draw" else "ask"
}

#' Rough cold time of a heatmap, seconds (measured: about 8 s for 5,200 human libraries, 2-4 s for a few hundred)
#' @keywords internal
rc_heatmap_estimate_s <- function(n) as.integer(max(3, round(2 + 6 * n / 5200)))

#' State line above a single-locus plot ("ATF4 in 5,224 libraries (all)")
#' @param gene character label, n integer, subset rc_subset or NULL
#' @keywords internal
rc_locus_state_text <- function(gene, n, subset = NULL) {
  f <- format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
  what <- if (is.null(subset)) "(all)" else {
    g <- length(subset$groups)
    paste0("(selection: ", subset$label, if (g > 1L) paste0(", ", g, " groups"), ")")
  }
  paste(gene, "in", f, if (n == 1L) "library" else "libraries", what)
}

#' State line of an empty heatmap: plotted rows, not the input cohort (QA 2026-12-12 r3 #11)
#' @param gene character, gene label
#' @param n integer, libraries selected
#' @return character(1), e.g. "ATF4: 0 plotted / 1 selected"
#' @keywords internal
rc_empty_count_text <- function(gene, n) {
  paste0(gene, ": 0 plotted / ", format(n, big.mark = ",", scientific = FALSE, trim = TRUE), " selected")
}

#' Heatmap (MegaBrowser) arrival: never draws by itself (press Update plot); state line, loading,
#' dropped-library and "settings changed" notes above the plot
#'
#' Called once inside browser_allsamp_server(). It never computes anything itself: its buttons (lower the minimum
#' count) press the module's own "go" (same cached path as a user click) and it reads the finished table.
#' @param input,output,session module session of the megabrowser
#' @param df reactive ORFik experiment (collection)
#' @param subset reactive rc_subset or NULL
#' @param request reactive rc_view_request or NULL
#' @param table_all reactive megabrowser table of all libraries (finished after a draw)
#' @param table reactive megabrowser table shown (restricted to the selection)
#' @param tab navbar tab value of the page
#' @param drawn_subset reactive rc_subset or NULL: the selection of the drawn heatmap (bound to the draw);
#' the state line of a drawn heatmap describes it, and a different live `subset` shows "press Update plot"
#' @keywords internal
rc_megabrowser_arrival_server <- function(input, output, session, df, subset, request, table_all, table,
                                          tab = "MegaBrowser", drawn_subset = subset) {
  ns <- session$ns
  shiny::insertUI(paste0("#", ns("mb_tabs")), "beforeBegin", immediate = TRUE, session = session,
                  ui = tags$div(class = "rc-arrival", style = "padding:0 12px;", shiny::uiOutput(ns("rc_arrival"))))
  state <- shiny::reactiveVal("init")
  root_input <- tryCatch(session$rootScope()$input, error = function(e) NULL)
  visible <- shiny::reactive(is.null(root_input) || identical(root_input$navbarID, tab))
  # (helpers never fail the page: a missing collection gives NA / a neutral key)
  n_all <- function() tryCatch(nrow(df()), error = function(e) NA_integer_)
  n_libs <- shiny::reactive({
    s <- subset()
    if (is.null(s)) n_all() else length(rc_subset_runs(s))
  })
  key <- shiny::reactive(rc_drawn_key(tryCatch(ORFik::name(df()), error = function(e) "collection"), input$tx %||% "",
                                      if (!is.null(subset())) subset()$hash))
  ready <- shiny::debounce(shiny::reactive(list(input$gene, input$tx, visible())), 250)
  shiny::observeEvent(ready(), {
    shiny::req(identical(state(), "init"), visible(), nzchar(input$gene %||% ""), nzchar(input$tx %||% ""))
    r <- shiny::isolate(request())
    if (is_rc_view_request(r) && identical(r$level, "single_locus") && identical(r$target, "megabrowser") &&
        !isFALSE(attr(r, "draw"))) {
      state("drawing")  # the request handler of the page draws it
      return()
    }
    # no automatic draw (Håkon 2026-12-13): the user presses Update plot
    state("ask")
  })
  # Press the page's "go" only when the isoform select has settled ON THE CLIENT and the app is idle:
  # while the page starts, the gene observers empty and refill the select, and a draw in between
  # fails ("Empty transcript isoform given"). rc_flow_js() polls and clicks (handler rc-click-when-ready).
  press_go <- function() session$sendCustomMessage("rc-click-when-ready", list(button = ns("go"), select = ns("tx")))
  want_go <- function(x) if (isTRUE(x)) press_go()
  shiny::observeEvent(input$go, state("drawing"), ignoreInit = TRUE)
  shiny::observeEvent(input$rc_draw, want_go(TRUE))
  drawn_tx <- shiny::reactiveVal(NULL)
  shiny::observeEvent(table_all(), {
    rc_drawn_note(shiny::isolate(key()))
    drawn_tx(shiny::isolate(input$tx))
    state("drawn")
  })
  # selection of the drawn heatmap (its count / label) and whether the inputs moved on since
  drawn_sel <- function() tryCatch(drawn_subset(), error = function(e) NULL)
  changed <- shiny::reactive({
    if (!identical(state(), "drawn")) return(FALSE)
    hash <- function(s) if (is.null(s)) "All" else s$hash
    live <- tryCatch(hash(subset()), error = function(e) NA_character_)
    !identical(live, hash(drawn_sel())) ||
      (nzchar(input$tx %||% "") && !identical(input$tx, drawn_tx()))
  })
  # No library reaches the minimum read count (QA 2026-12-12 #04): the table is a validation error
  # (megabrowser_min_count_empty_condition()); show the empty state instead of the last drawn counts.
  empty_min <- shiny::reactiveVal(NULL)
  # Any other failed request ends in one terminal state (QA 2026-12-12 r3 #15): the busy note and the
  # previous row count go, the error is shown once and the previous heatmap is labelled stale.
  fail_msg <- shiny::reactiveVal(NULL)
  shiny::observe({
    e <- tryCatch({ table_all(); NULL }, rc_min_count_empty = function(e) e, error = function(e) e)
    if (is.null(e)) return()
    if (inherits(e, "rc_min_count_empty")) {
      empty_min(e$min_count)
      state("empty")
      return()
    }
    msg <- conditionMessage(e)
    if (!length(msg) || !nzchar(msg[1])) return()  # req(): not a failure
    fail_msg(msg[1])
    state("failed")
  })
  shiny::observeEvent(input$rc_lower_min_count, {
    shiny::updateNumericInput(session, "min_count", value = 0)
    shinyjs::delay(300, want_go(TRUE))
  })
  # the last gene chosen (the select is empty for a moment while it is refilled)
  gene_label <- shiny::reactiveVal(NULL)
  shiny::observe({ g <- rc_context_gene_label(input$gene); if (!is.null(g)) gene_label(g) })
  arrival_sent <- rc_output_memory()
  output$rc_arrival <- shiny::renderUI({
    rc_output_begin(arrival_sent)
    rc_output_changed(arrival_sent, rc_arrival_html())
  })
  rc_arrival_html <- function() {
    st <- state()
    gene <- gene_label() %||% "the gene"
    n <- n_libs()
    if (length(n) != 1L || is.na(n)) return(NULL)
    line <- tags$p(class = "rc-locus-state", style = "margin:4px 0; font-weight:600;", rc_locus_state_text(gene, n, subset()))
    busy <- tags$div(class = "rc-when-drawing", rc_loading_note(sprintf(
      "Reading %s libraries at %s (about %d s the first time, 2 s afterwards).",
      format(n, big.mark = ","), gene, rc_heatmap_estimate_s(n))))
    if (identical(st, "init")) return(NULL)
    # (the loading note is already in the page: the draw starts in the same flush as the click)
    if (identical(st, "ask")) return(tagList(busy, rc_empty_state(
      sprintf("Press Update plot to draw the heatmap of %s in %s libraries (about %d s the first time).", gene,
              format(n, big.mark = ","), rc_heatmap_estimate_s(n)), icon = "table-cells")))
    if (identical(st, "empty")) return(tagList(rc_states_css(),
      tags$p(class = "rc-locus-state", style = "margin:4px 0; font-weight:600;",
             rc_empty_count_text(gene, n)), rc_empty_state(
      megabrowser_min_count_empty_text(empty_min()), icon = "filter",
      button = shiny::actionButton(ns("rc_lower_min_count"), "Show all libraries (minimum 0) and redraw", class = "btn-primary"))))
    if (identical(st, "failed")) return(tagList(rc_states_css(), rc_error_state(
      text = paste("The heatmap was not updated:", fail_msg() %||% "the request failed.",
                   "Any heatmap still shown is from the previous request (stale)."))))
    shown <- if (identical(st, "drawn")) tryCatch(ncol(table()$table), error = function(e) NA_integer_) else NA_integer_
    if (identical(st, "drawn")) {  # the line describes the drawn heatmap, not the selection made since
      d <- drawn_sel()
      n <- if (is.null(d)) n_all() else length(rc_subset_runs(d))
      line <- tags$p(class = "rc-locus-state", style = "margin:4px 0; font-weight:600;", rc_locus_state_text(gene, n, d))
    }
    stale <- if (isTRUE(changed())) tags$p(class = "rc-note rc-settings-changed", style = "margin:2px 0;",
      "Gene or selection changed: press Update plot to redraw the heatmap.")
    tagList(rc_states_css(), line, stale, busy,
            rc_dropped_note(shown, n, "are below the minimum count at this locus or have no coverage data"))
  }
  shiny::outputOptions(output, "rc_arrival", suspendWhenHidden = FALSE)
  invisible(state)
}

#' Meta-loci arrival: a request that carries an on-demand locus set is aggregated without pressing
#' the button (same code path as the button; the page's cost check still applies)
#' @param input,session module session of the meta-loci page
#' @param pending reactiveVal: locus_set of the last request (NULL when done)
#' @keywords internal
rc_metalocus_arrival_server <- function(input, session, pending) {
  shiny::observe({
    s <- pending()
    shiny::req(s, rc_auto_draw_enabled(), !identical(s$source, "stored"), identical(input$source, s$source))
    same <- switch(s$source, annotation = identical(input$class, s$id), codon = identical(input$codons, s$id),
                   upload = nzchar(input$region_text %||% ""), TRUE)
    shiny::req(same, is.null(s$anchor) || identical(input$anchor, s$anchor))
    pending(NULL)
    shinyjs::delay(400, shinyjs::click("aggregate"))
  })
  invisible(NULL)
}
