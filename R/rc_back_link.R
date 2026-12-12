# Back-link and arrival notice for jumps between pages (app v2 phase 3, workflow T6).
#
# Every jump is an rc_view_request applied by rc_apply_view_request(). Before the tab switch the
# page the user is on is remembered as the origin (state$origin = list(tab, label)); the target page
# then shows "‹ Back to Translon card pep1" in a row under the context bar. A click returns to the
# origin tab (its state is kept by Shiny). The link disappears when the user moves on by the navbar
# (or Back / Forward), i.e. on any tab change that is not the jump itself. A share link can name its
# origin with `from=<level>` (rc_view_request()).

#' Display names of the navbar tabs in back-links (user-facing names of SPECS 2.4)
#' @return named character, tab value -> name
#' @keywords internal
rc_back_link_tab_names <- function() {
  c(home = "Home", Observatory = "Select", browser = "Tracks", MegaBrowser = "Heatmap", ortholog = "Ortholog",
    metalocus = "Meta-loci", global = "Global", `Predicted Translons` = "Translons", qc = "QC",
    Samples = "Data", Studies = "Data", genomes = "Genomes", tutorial = "Tutorial", contact = "Contact", stop_atlas = "Stop codons", tis_atlas = "Start codons",
    Translation = "Translation")
}

#' Label of the page a jump starts from
#'
#' @param tab character(1), navbar tab value
#' @param inputs named list of input values of that page (qc-run, qc-study, qc-tabs, gene inputs,
#'  predicted_translons-view)
#' @param translon character(1) or NULL, translon of the open card
#' @return character(1), e.g. "Translon card pep1", "QC SRR14421803", "Heatmap ATF4"
#' @keywords internal
rc_back_link_label <- function(tab, inputs = list(), translon = NULL) {
  ok <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  name <- rc_back_link_tab_names()[tab]
  if (is.na(name)) name <- tab
  name <- unname(name)
  gene <- function(id) { g <- rc_context_gene_label(inputs[[id]]); if (is.null(g)) "" else paste0(" ", g) }
  switch(tab,
    `Predicted Translons` = if (ok(translon) && !identical(inputs[["predicted_translons-view"]], "table") &&
                                !identical(inputs[["predicted_translons-view"]], "atlas")) paste("Translon card", translon) else name,
    qc = if (identical(inputs[["qc-tabs"]], "study") && ok(inputs[["qc-study"]])) paste("QC study", inputs[["qc-study"]])
         else if (identical(inputs[["qc-tabs"]], "collection")) "QC collection"
         else if (ok(inputs[["qc-run"]])) paste("QC", inputs[["qc-run"]]) else name,
    MegaBrowser = paste0(name, gene("browser_allsamp-gene")),
    browser = paste0(name, gene("browser-gene")),
    ortholog = paste0(name, gene("ortholog-gene")),
    name)
}

#' Input ids rc_back_link_label() reads
#' @keywords internal
rc_back_link_inputs <- function() {
  c("qc-run", "qc-study", "qc-tabs", "browser_allsamp-gene", "browser-gene", "ortholog-gene",
    "predicted_translons-view")
}

#' What a request opens, in a few words (arrival notice)
#' @param r rc_view_request
#' @return character(1), e.g. "SAMD11", "SRR14421803", "Meta-loci uORF"
#' @keywords internal
rc_view_request_label <- function(r) {
  if (!is_rc_view_request(r)) return("")
  if (!is.null(r$locus)) return(rc_context_gene_label(r$locus$gene) %||% r$locus$id)
  if (!is.null(r$locus_set)) return(paste("Meta-loci", if (identical(r$locus_set$source, "upload")) "of uploaded regions" else r$locus_set$id))
  for (f in c("translon", "run", "study")) if (!is.null(r[[f]])) return(r[[f]])
  unname(rc_back_link_tab_names()[rc_view_request_tab(r)] %||% r$level)
}

#' Origin of a jump (pure)
#'
#' @param r rc_view_request
#' @param current_tab character(1) or NULL, tab the user is on
#' @param target_tab character(1), tab the request opens
#' @param label character(1), rc_back_link_label() of the current page
#' @param previous the origin so far (kept when the request stays on the tab)
#' @param from_url logical, the request was read from the URL at start (no page to go back to
#'  unless the link names one with `from=`)
#' @return NULL or list(tab, label)
#' @keywords internal
rc_back_link_origin <- function(r, current_tab, target_tab, label = NULL, previous = NULL, from_url = FALSE) {
  if (!is.null(r$from)) {
    tab <- rc_level_tabs()[[r$from]]
    if (identical(tab, target_tab)) return(NULL)
    return(list(tab = tab, label = unname(rc_back_link_tab_names()[tab])))
  }
  if (isTRUE(from_url) || is.null(current_tab)) return(NULL)
  if (identical(current_tab, target_tab)) return(previous)
  list(tab = current_tab, label = label %||% rc_back_link_label(current_tab))
}

#' Remember where a jump came from (called by rc_apply_view_request() before the tab switch)
#' @param state rc_app_v2_state()
#' @param r rc_view_request
#' @param session root shiny session
#' @return the origin (invisible)
#' @keywords internal
rc_back_link_note <- function(state, r, session = shiny::getDefaultReactiveDomain(), switched_from = NULL) {
  if (is.null(state$origin) || is.null(session)) return(invisible(NULL))
  tryCatch({
    input <- session$input
    current <- shiny::isolate(input$navbarID)
    target <- rc_view_request_tab(r)
    inputs <- shiny::isolate(stats::setNames(lapply(rc_back_link_inputs(), function(i) input[[i]]), rc_back_link_inputs()))
    translon <- shiny::isolate(state$views$translons)$translon
    from_url <- !isTRUE(session$userData$rc_nav_moved) && !isTRUE(session$userData$rc_request_seen) &&
      length(intersect(names(shiny::isolate(shiny::getQueryString(session))), c("level", "motif"))) > 0L
    session$userData$rc_request_seen <- TRUE
    o <- rc_back_link_origin(r, current, target, rc_back_link_label(current %||% "", inputs, translon),
                             shiny::isolate(state$origin()), from_url = from_url)
    session$userData$rc_request_tab <- target
    state$origin(o)
    if (!is.null(o) && !identical(current, target) && isTRUE(getOption("RiboCrypt.arrival_notice", TRUE)))
      shiny::showNotification(rc_arrival_text(r, o, switched_from), duration = if (is.null(switched_from)) 3 else 6, type = "message", session = session)
    invisible(o)
  }, error = function(e) invisible(NULL))
}

#' Arrival notice of a jump
#' @keywords internal
#' @param switched_from character(1) or NULL: organism of the collection that was open when the request
#'   names another organism (the collection is still loading: say so instead of "Opened", QA 2026-12-12 #03)
rc_arrival_text <- function(r, origin, switched_from = NULL) {
  if (!is.null(switched_from) && !is.null(r$organism))
    return(paste0("Opening ", rc_view_request_label(r), ": switching species from ", switched_from, " to ",
                  r$organism, " (its collection is loading)."))
  paste0("Opened ", rc_view_request_label(r), " from ", origin$label, ".")
}

#' Back-link row (rendered under the context bar)
#' @param origin NULL or list(tab, label)
#' @param current_tab character(1)
#' @return tag or NULL
#' @keywords internal
rc_back_link_ui <- function(origin, current_tab = NULL) {
  if (is.null(origin) || identical(origin$tab, current_tab)) return(NULL)
  tags$div(class = "rc-back-row",
    shiny::actionLink("rc_back_link", tagList(tags$span(class = "rc-back-chevron", `aria-hidden` = "true", "‹"),
                                              paste("Back to", origin$label)), class = "rc-back-link"))
}

#' CSS of the back-link row (A's tokens)
#' @keywords internal
rc_back_link_css <- function() {
  ".rc-back-row { padding: 4px 16px 0 16px; font-size: .92rem; }
  .rc-back-link { color: var(--rc-accent, #218477); text-decoration: none; font-weight: 600; display: inline-block; min-height: 28px; }
  .rc-back-link:hover { text-decoration: underline; }
  .rc-back-chevron { font-size: 1.25em; margin-right: 4px; line-height: 1; }
  body[data-rc-tab='home'] #rc-back-holder, body[data-rc-tab='contact'] #rc-back-holder { display: none; }
  @media (max-width: 767px) { .rc-back-row { padding: 6px 12px 0 12px; } .rc-back-link { min-height: 40px; line-height: 40px; } }"
}

#' Back-link server: renders the row, returns to the origin on click, forgets the origin when the
#' user moves on by the navbar or Back / Forward
#' @param input,output,session root session
#' @param state rc_app_v2_state()
#' @keywords internal
rc_back_link_server <- function(input, output, session, state) {
  shiny::insertUI("#rc-context-bar", "afterEnd", immediate = TRUE, session = session,
                  ui = tags$div(id = "rc-back-holder", tags$style(HTML(rc_back_link_css())), shiny::uiOutput("rc_back_link_row")))
  output$rc_back_link_row <- shiny::renderUI(rc_back_link_ui(state$origin(), input$navbarID))
  shiny::outputOptions(output, "rc_back_link_row", suspendWhenHidden = FALSE)
  shiny::observeEvent(input$rc_back_link, {
    o <- state$origin()
    shiny::req(o)
    state$origin(NULL)
    rc_switch_tab(session, o$tab)
  })
  shiny::observeEvent(input$navbarID, {
    jump <- session$userData$rc_request_tab
    session$userData$rc_request_tab <- NULL
    if (identical(jump, input$navbarID)) return()  # the jump itself
    state$origin(NULL)
  }, ignoreInit = TRUE, priority = -2)
  invisible(NULL)
}
