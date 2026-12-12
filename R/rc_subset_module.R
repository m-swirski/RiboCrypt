# Subset builder (Observatory selector) and level chooser of app v2.

#' Wide content scrolls inside its own box, so it cannot widen the page (phones: a page wider than the
#' screen is zoomed out and scrolls sideways)
#' @keywords internal
rc_scroll_x <- function(...) shiny::div(class = "rc-scroll-x", style = "max-width:100%;overflow-x:auto;", ...)

# The builder turns metadata filters, named UMAP / table selections, megabrowser clusters,
# pasted / uploaded Run lists or a saved JSON file into one rc_subset (R/rc_subset.R).
# Nothing changes in the Observatory until the user presses one of the "Use" buttons.

#' Classes offered for metadata splits
#' @keywords internal
rc_subset_class_choices <- function() {
  c("Raw terms" = "raw", "Inhibitor priority (Fig. 2F)" = "fig2_priority",
    "Control / stress / mTOR inhibition (Fig. 2D)" = "fig2d_stress")
}

#' Metadata columns offered as split / filter columns, preferred ones first
#' @keywords internal
rc_subset_metadata_columns <- function(columns) {
  preferred <- c("INHIBITOR", "CELL_LINE", "TISSUE", "CONDITION", "FRACTION", "BioProject", "GENE",
                 "TIMEPOINT", "Cell_type", "Cancer_type", "Organ_system", "Sex", "Life_stage", "YEAR", "AUTHOR")
  drop <- c("Run", "spots", "bases", "avgLength", "size_MB", "InsertSize", "InsertDev", "TaxID",
            "Submission", "Sample", "BioSample", "Experiment", "LibraryName", "name", "KEEP", "CHECKED")
  c(intersect(preferred, columns), setdiff(columns, c(preferred, drop)))
}

#' Recipe of the metadata tab (NULL split = one group)
#' @keywords internal
rc_subset_metadata_recipe <- function(filter_column, filter_values, split, classes, min_libs) {
  filters <- list()
  if (length(filter_column) && nzchar(filter_column) && length(filter_values)) filters[[filter_column]] <- filter_values
  if (!length(split) || !nzchar(split) || identical(split, "none")) split <- NULL
  if (identical(classes, "fig2_priority") && !tolower(split %||% "") %in% c("inhibitor", "inhibitors")) classes <- "raw"
  min_libs <- suppressWarnings(as.integer(min_libs))
  if (!length(min_libs) || is.na(min_libs) || min_libs < 1L) min_libs <- 1L
  list(split = split, classes = classes, min_libs = min_libs, filters = filters)
}

#' Read a pasted text or an uploaded file into rc_subset_from_text / _from_json
#' @keywords internal
rc_subset_from_upload <- function(path, name, organism, known_runs) {
  if (grepl("\\.json$", name, ignore.case = TRUE)) {
    return(rc_subset_from_json(paste(readLines(path, warn = FALSE), collapse = "\n"), known_runs))
  }
  rc_subset_from_text(readLines(path, warn = FALSE), organism, known_runs,
                      label = tools::file_path_sans_ext(basename(name)))
}

#' @keywords internal
rc_subset_builder_ui <- function(id) {
  ns <- shiny::NS(id)
  tab <- function(title, ..., icon = NULL) shiny::tabPanel(title, icon = if (!is.null(icon)) shiny::icon(icon), shiny::div(style = "padding-top:8px;", ...))
  shiny::wellPanel(
    style = "padding:10px;",
    shiny::h4("Library subset for analysis", style = "margin-top:0;"),
    shiny::tags$small("Optional. Without a subset every level uses all libraries of the organism as one group."),
    shiny::tabsetPanel(
      id = ns("source"),
      tab("Metadata", icon = "filter",
          shiny::fluidRow(
            shiny::column(3, shiny::selectInput(ns("filter_column"), "Filter column", choices = c("None" = ""))),
            shiny::column(5, shiny::selectizeInput(ns("filter_values"), "Keep values", choices = NULL, multiple = TRUE)),
            shiny::column(4, shiny::selectInput(ns("split"), "Split into groups by", choices = c("No split" = "none")))),
          shiny::fluidRow(
            shiny::column(5, shiny::selectInput(ns("classes"), "Group classes", rc_subset_class_choices())),
            shiny::column(3, shiny::numericInput(ns("min_libs"), "Min. libraries / group", 5, min = 1, step = 1)),
            shiny::column(4, shiny::br(), shiny::actionButton(ns("use_metadata"), "Use as subset", class = "btn-primary"))),
          rc_scroll_x(shiny::tableOutput(ns("metadata_preview"))),
          # phase 3 T5: one link grammar: "Copy link" of the active selection (?level=select&subset=...; server
          # rc_share_link_servers()). Old "#Observatory?explorer_recipe=" links are still read.
          shiny::div(class = "rc-select-share", style = "margin-top:6px;", app_share_link_ui("share_select"),
            shiny::tags$small(class = "text-muted ms-2", "Copies the active selection (press \"Use as subset\" first)."))),
      tab("Selections", icon = "object-group",
          shiny::checkboxGroupInput(ns("selection_ids"), "Named UMAP / table selections (each becomes a group)", choices = NULL),
          shiny::tags$small("A library in several selections is put in the smallest one."),
          shiny::br(), shiny::actionButton(ns("use_selections"), "Use as subset", class = "btn-primary")),
      tab("Clusters", icon = "circle-nodes",
          shiny::textOutput(ns("cluster_status")),
          shiny::actionButton(ns("use_clusters"), "Use megabrowser clusters as subset", class = "btn-primary")),
      tab("Paste / upload", icon = "paste",
          shiny::textAreaInput(ns("paste"), "Run ids, one per line; optional second column = group",
                               placeholder = "SRR1234567,control\nSRR1234568,stress", rows = 5, width = "100%"),
          shiny::fileInput(ns("upload"), "or upload a .csv / .tsv / .txt list or a saved .json subset",
                           accept = c(".csv", ".tsv", ".txt", ".json")),
          rc_paste_apply_button(ns, "Use pasted list", class = "btn btn-primary"),
          shiny::uiOutput(ns("import_report"))),
      tab("Saved", icon = "floppy-disk",
          shiny::tags$p("Download the active subset as JSON and upload it later (Paste / upload tab)."),
          shiny::downloadButton(ns("download_json"), "Download subset (JSON)"),
          shiny::downloadButton(ns("download_csv"), "Download Run / group table (CSV)"))
    ),
    shiny::hr(style = "margin:8px 0;"),
    shiny::fluidRow(
      shiny::column(4, shiny::textInput(ns("label"), "Subset name", value = "")),
      shiny::column(8, shiny::br(), shiny::actionButton(ns("clear"), "Clear subset (use all libraries)"))),
    shiny::uiOutput(ns("summary")),
    shiny::uiOutput(ns("levels"))
  )
}

#' Short text of the notification shown when a level replaces the active subset
#' @param x rc_subset
#' @keywords internal
rc_subset_replaced_text <- function(x) {
  sprintf("Subset replaced: %s (%d libraries, %d groups)", x$label %||% "subset",
          length(rc_subset_runs(x)), length(x$groups))
}

#' Subset builder server
#'
#' @param libraries_df reactive data.table of the organism's libraries (Observatory table)
#' @param organism reactive character, scientific name
#' @param selections reactive named list of Run vectors (named Observatory selections)
#' @param clusters reactive rc_subset or NULL (megabrowser k-means clusters)
#' @param subset_in reactive rc_subset or NULL sent back from an analysis level
#' @param initial_recipe list from the URL (explorer_recipe_from_hash) or NULL
#' @param collection_dir reactive collection directory or NULL (level chooser: libraries with data
#' per level from the subset_index product, when it exists)
#' @return list(subset = reactive(rc_subset or NULL), level = reactive(NULL or list(level, n)))
#' @keywords internal
rc_subset_builder_server <- function(id, libraries_df, organism,
                                     selections = shiny::reactive(list()),
                                     clusters = shiny::reactive(NULL),
                                     subset_in = shiny::reactive(NULL),
                                     initial_recipe = NULL,
                                     collection_dir = shiny::reactive(NULL), groups = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    # With `groups` (rc_selgroups_server(), Select page, UI rc_selection_panel_ui()) the selection groups are
    # the one source of the subset: reading active() gives their subset, writing it replaces the groups.
    active_value <- shiny::reactiveVal(NULL)
    active <- function(x) {
      if (missing(x)) return(if (is.null(groups)) active_value() else groups$subset())
      if (is.null(groups)) active_value(x) else if (is.null(x)) groups$clear() else groups$import(x)
    }
    level <- shiny::reactiveVal(NULL)
    known_runs <- shiny::reactive(as.character(libraries_df()$Run))

    set_active <- function(x, default_label) {
      if (is.null(x)) return(invisible(NULL))
      if (nzchar(trimws(input$label %||% ""))) x$label <- trimws(input$label) else x$label <- default_label
      report <- rc_subset_import_report(x)
      import_report(report)
      if (length(report)) shiny::showNotification(paste(report, collapse = " "), type = "warning", duration = 10)
      active(x)
    }
    guarded <- function(expr) tryCatch(expr, error = function(e) {
      import_report(paste("Not applied:", conditionMessage(e)))
      shiny::showNotification(conditionMessage(e), type = "error"); NULL
    })
    # what the last Run list / upload import left out, kept next to the import controls (QA round 2, 05 / 06)
    import_report <- shiny::reactiveVal(character())
    # before applying: the same report for the pasted text as it stands (debounced), so rejected Runs and
    # conflicting groups are visible before "Use as selection"
    paste_now <- shiny::debounce(shiny::reactive(input$paste %||% ""), 500)
    applied_paste <- shiny::reactiveVal(NULL)
    paste_preview <- shiny::reactive({
      t <- paste_now()
      if (!nzchar(trimws(t)) || identical(t, applied_paste())) return(NULL)
      x <- tryCatch(rc_subset_from_text(t, organism(), known_runs(), label = "Pasted subset"), error = function(e) NULL)
      list(text = t, report = rc_subset_import_report(x, verb = "Will import"))
    })
    # QA round 3, 04: a preview or an import report is bound to the exact text it describes; any edit hides it
    # at once (here when the new text arrives, and in the browser on the first keystroke, rc_paste_apply_button())
    shiny::observeEvent(input$paste, {
      if (!identical(input$paste, applied_paste())) import_report(character())
    }, ignoreInit = TRUE)
    output$import_report <- shiny::renderUI({
      p <- paste_preview()
      r <- if (!is.null(p) && identical(p$text, input$paste %||% "")) p$report else character()
      if (!length(r)) r <- import_report()
      if (!length(r)) return(NULL)
      shiny::div(class = "alert alert-warning rc-import-report", role = "status", lapply(r, shiny::div))
    })

    shiny::observe({
      cols <- rc_subset_metadata_columns(names(libraries_df()))
      split <- initial_recipe$split %||% "none"
      filter_col <- if (length(initial_recipe$filters)) names(initial_recipe$filters)[1] else ""
      shiny::updateSelectInput(session, "split", choices = c("No split" = "none", stats::setNames(cols, cols)),
                               selected = if (split %in% cols) split else "none")
      shiny::updateSelectInput(session, "filter_column", choices = c("None" = "", stats::setNames(cols, cols)),
                               selected = if (filter_col %in% cols) filter_col else "")
      if (!is.null(initial_recipe$classes)) shiny::updateSelectInput(session, "classes", selected = initial_recipe$classes)
      if (!is.null(initial_recipe$min_libs)) shiny::updateNumericInput(session, "min_libs", value = initial_recipe$min_libs)
    }) |> shiny::bindEvent(libraries_df())

    shiny::observe({
      col <- input$filter_column
      if (is.null(col) || !nzchar(col) || !col %in% names(libraries_df())) return()
      values <- sort(unique(as.character(libraries_df()[[col]])))
      selected <- if (length(initial_recipe$filters) && identical(col, names(initial_recipe$filters)[1])) initial_recipe$filters[[1]] else character()
      shiny::updateSelectizeInput(session, "filter_values", choices = values, selected = selected, server = TRUE)
    }) |> shiny::bindEvent(input$filter_column, libraries_df())

    recipe <- shiny::reactive({
      rc_subset_metadata_recipe(input$filter_column, input$filter_values, input$split, input$classes, input$min_libs)
    })
    # Select page: the selection is named after its recipe ("liver", "TISSUE: liver, kidney")
    metadata_label <- function() if (is.null(groups)) "Metadata subset" else rc_selection_recipe_name(recipe())
    candidate <- shiny::reactive({
      r <- recipe()
      guarded(rc_subset_from_metadata(libraries_df(), organism(), r$filters, r$split, r$min_libs,
                                      label = metadata_label(), classes = r$classes))
    })
    output$metadata_preview <- shiny::renderTable({
      x <- candidate()
      shiny::validate(shiny::need(!is.null(x), "No libraries match."))
      rc_subset_summary(x, libraries_df())
    })
    output$recipe_link <- shiny::renderText({
      paste0(getHostFromURL(session), "/", explorer_recipe_hash(c(list(exp = initial_recipe$exp), recipe())))
    })
    shiny::observeEvent(input$use_metadata, set_active(candidate(), metadata_label()))
    shiny::observeEvent(input$add_metadata, if (!is.null(groups) && !is.null(candidate())) groups$import(candidate(), append = TRUE))
    # Quick filters of the Select page: one click opens the metadata filter of that column
    lapply(names(rc_selection_quick_columns()), function(key) shiny::observeEvent(input[[paste0("quick_", key)]], {
      col <- intersect(rc_selection_quick_columns()[[key]], names(libraries_df()))
      if (!length(col)) return(shiny::showNotification("This species has no such annotation.", type = "warning", duration = 3))
      shiny::updateTabsetPanel(session, "source", selected = "Metadata")
      shiny::updateSelectInput(session, "filter_column", selected = col[1])
      session$sendCustomMessage("rcSelectionFocus", list(id = session$ns("filter_values")))
    }))

    # ---- simple view of the Select page (rc_selection_simple_ui()): Compare = one field, Group A, optional Group B.
    # Choosing a value applies at once; nothing happens while both are empty (a restored selection is kept).
    simple_placeholders <- c(a = "all libraries", b = "none")
    simple_applied <- NULL   # group names the Compare row made last (emptying both pickers removes only those)
    simple_reset <- function() {
      column <- shiny::isolate(input$simple_field)
      values <- rc_simple_values(libraries_df(), column)
      for (k in names(simple_placeholders)) shiny::updateSelectizeInput(session, paste0("simple_", k),
        choices = c(stats::setNames("", simple_placeholders[[k]]), values), selected = "")
    }
    if (!is.null(groups)) {
      shiny::observe({
        fields <- rc_simple_fields(names(libraries_df()))
        fields <- fields[vapply(fields, function(f) length(rc_simple_values(libraries_df(), f)) > 0L, logical(1))]
        keep <- shiny::isolate(input$simple_field)
        shiny::updateSelectInput(session, "simple_field", choices = if (length(fields)) fields else c("No annotation" = ""),
                                 selected = if (length(keep) && keep %in% fields) keep else if (length(fields)) fields[[1]] else "")
      }) |> shiny::bindEvent(libraries_df())
      shiny::observe(simple_reset()) |> shiny::bindEvent(input$simple_field, libraries_df())
      shiny::observeEvent(list(input$simple_a, input$simple_b), {
        a <- input$simple_a %||% ""; b <- input$simple_b %||% ""
        if (!nzchar(a) && !nzchar(b)) {
          if (!is.null(simple_applied) && identical(rc_selgroups_names(groups$state()), simple_applied)) active(NULL)
          simple_applied <<- NULL
          return()
        }
        x <- guarded(rc_simple_subset(libraries_df(), organism(), input$simple_field, a, b))
        if (is.null(x)) return(shiny::showNotification("No library has this annotation.", type = "warning", duration = 3))
        active(x)
        simple_applied <<- rc_selgroups_names(groups$state())
      }, ignoreInit = TRUE)
      output$simple_status <- shiny::renderUI({
        ns <- session$ns
        st <- groups$state()
        n_all <- length(known_runs()); n_target <- length(groups$target_runs())
        s <- rc_simple_status(if (length(st$groups)) rc_selgroups_table(st) else NULL, n_all = n_all,
                              n_highlight = if (!length(st$groups) && n_target < n_all) n_target else 0L, n_union = n_target)
        clear <- function(label, title) shiny::actionLink(ns("clear"), label, title = title, class = "rc-simple-clear")
        shiny::tagList(
          shiny::span(class = "rc-simple-status-text", s$text),
          if (!is.null(s$groups)) lapply(seq_len(nrow(s$groups)), function(i) shiny::span(class = "rc-simple-group",
            shiny::span(class = "rc-simple-dot", style = paste0("background:", s$groups$colour[i], ";")),
            shiny::span(class = "rc-simple-group-name", s$groups$name[i]),
            shiny::span(class = "rc-simple-group-n", format(s$groups$libraries[i], big.mark = ",", trim = TRUE)))),
          switch(s$kind,
            all = shiny::tags$small(class = "text-muted", "every page uses them as one group"),
            highlight = clear("Clear", "Remove the highlight: use all libraries"),
            groups = clear("Use all libraries", "Remove the groups: every page uses all libraries again")))
      })
      shiny::outputOptions(output, "simple_status", suspendWhenHidden = FALSE)
    }

    shiny::observe({
      s <- selections()
      choices <- as.character(names(s)[lengths(s) > 0L])
      labels <- if (length(choices)) paste0(choices, " (", lengths(s[choices]), ")") else character()
      shiny::updateCheckboxGroupInput(session, "selection_ids",
        choices = stats::setNames(choices, labels),
        selected = intersect(input$selection_ids, choices))
    })
    shiny::observeEvent(input$use_selections, {
      s <- selections()[intersect(input$selection_ids, names(selections()))]
      if (!length(s)) return(shiny::showNotification("Tick at least one selection.", type = "warning"))
      set_active(guarded(rc_subset_from_selections(s, organism())), "Selections")
    })

    output$cluster_status <- shiny::renderText({
      x <- clusters()
      if (is.null(x)) "Run the megabrowser with K-means clusters > 1 first." else
        sprintf("Megabrowser clusters available: %d libraries in %d clusters.", length(rc_subset_runs(x)), length(x$groups))
    })
    shiny::observeEvent(input$use_clusters, {
      x <- rc_subset_restrict(clusters(), known_runs())
      if (is.null(x)) return(shiny::showNotification("No megabrowser clusters for this organism.", type = "warning"))
      set_active(x, "Megabrowser clusters")
    })

    shiny::observeEvent(input$use_paste, {
      # the button sends the textarea's text with the click (rc_paste_apply_button()), so a click right after an
      # edit applies the edited text, not the last value the debounced text input had sent (QA round 3, 04)
      txt <- rc_paste_submitted_text(input$use_paste, input$paste)
      if (!nzchar(trimws(txt))) return(shiny::showNotification("Paste Run ids first.", type = "warning"))
      applied_paste(txt)
      set_active(guarded(rc_subset_from_text(txt, organism(), known_runs(), label = "Pasted subset")), "Pasted subset")
    })
    shiny::observeEvent(input$upload, {
      f <- input$upload
      set_active(guarded(rc_subset_from_upload(f$datapath, f$name, organism(), known_runs())),
                 tools::file_path_sans_ext(f$name))
    })

    shiny::observeEvent(subset_in(), {
      x <- rc_subset_restrict(subset_in(), known_runs())
      if (!is.null(x)) {
        active(x)
        # Requests from a level (URL, meta-loci jump, Global lasso, megabrowser clusters) replace the subset.
        shiny::showNotification(rc_subset_replaced_text(x), type = "message", duration = 2)
      }
    }, ignoreNULL = TRUE)
    shiny::observeEvent(input$clear, {
      active(NULL)
      if (!is.null(groups)) { simple_applied <<- NULL; simple_reset() }
    })
    # A subset belongs to one organism: drop it when the collection changes.
    shiny::observeEvent(organism(), {
      if (!is.null(active()) && !identical(active()$organism, organism())) active(NULL)
    })

    output$summary <- shiny::renderUI({
      x <- active()
      if (is.null(x)) return(shiny::tags$p(shiny::tags$b("Active subset: none"), " (all libraries, one group)."))
      shiny::tagList(
        shiny::tags$p(shiny::tags$b("Active subset: "), sprintf("%s (%s): %d libraries in %d group(s)",
                      x$label, x$source, length(rc_subset_runs(x)), length(x$groups))),
        rc_scroll_x(shiny::tableOutput(session$ns("summary_table"))))
    })
    output$summary_table <- shiny::renderTable(rc_subset_summary(shiny::req(active()), libraries_df()))
    output$levels <- shiny::renderUI({
      ns <- session$ns
      if (!is.null(groups)) {
        # Select page: one primary action, the other levels as quiet links; what is opened is the status line above
        n_target <- length(groups$target_runs())
        what <- if (!is.null(active())) sprintf("the selection (%s libraries, %d %s)", format(n_target, big.mark = ","),
                                                length(active()$groups), if (length(active()$groups) == 1L) "group" else "groups") else
          if (n_target < length(known_runs())) sprintf("the %s highlighted libraries", format(n_target, big.mark = ",")) else "all libraries"
        coverage <- tryCatch(rc_subset_level_coverage(subset_index(), groups$target_runs()), error = function(e) NULL)
        quiet <- function(input_id, label, icon_name, title) shiny::actionButton(ns(input_id), label, icon = shiny::icon(icon_name),
          class = "btn-link btn-sm rc-level-quiet", title = title)
        return(shiny::div(class = "rc-level-chooser", `data-rc-target` = what,
          shiny::actionButton(ns("level_single"), "Open in Single locus", icon = shiny::icon("dna"), class = "btn-primary rc-level-primary",
                              title = sprintf("Coverage tracks of a gene for %s: one track per group", what)),
          shiny::div(class = "rc-level-buttons", title = coverage,
            shiny::tags$small(class = "text-muted", "Other views:"),
            quiet("level_meta", "Meta-loci", "layer-group", "Average profile over many genes"),
            quiet("level_global", "Global", "globe", "Gene-level counts and differential expression"),
            quiet("level_qc", "QC", "clipboard-check", "Quality of these libraries"))))
      }
      shiny::div(class = "rc-level-chooser", style = "display:flex;gap:10px;flex-wrap:wrap;",
        shiny::tags$b(if (is.null(active())) "Analyse all libraries:" else "Analyse this subset:",
                      style = "align-self:center;"),
        shiny::actionButton(ns("level_single"), "Single locus", icon = shiny::icon("dna")),
        shiny::actionButton(ns("level_meta"), "Meta-loci", icon = shiny::icon("layer-group")),
        shiny::actionButton(ns("level_global"), "Global / differential", icon = shiny::icon("globe")),
        shiny::tags$small(shiny::textOutput(ns("level_coverage"), inline = TRUE),
                          style = "flex-basis:100%;color:#6c757d;"))
    })
    subset_index <- shiny::reactive(rc_subset_index(collection_dir()))
    output$level_coverage <- shiny::renderText({
      runs <- if (!is.null(active())) rc_subset_runs(active()) else if (!is.null(groups)) groups$target_runs() else known_runs()
      rc_subset_level_coverage(subset_index(), runs) %||% ""
    })
    n <- 0L
    choose <- function(x) {
      # highlighted libraries that are not a group yet become one, so the level gets what the button promised
      if (!is.null(groups)) groups$commit_selection()
      n <<- n + 1L; level(list(level = x, n = n))
    }
    shiny::observeEvent(input$level_qc, choose("qc"))
    shiny::observeEvent(input$level_single, choose("single_locus"))
    shiny::observeEvent(input$level_meta, choose("meta_loci"))
    shiny::observeEvent(input$level_global, choose("global"))

    output$download_json <- shiny::downloadHandler(
      filename = function() paste0("ribocrypt_subset_", active()$hash %||% "none", ".json"),
      content = function(file) {
        shiny::req(active())
        writeLines(rc_subset_to_json(active()), file)
      })
    output$download_csv <- shiny::downloadHandler(
      filename = function() paste0("ribocrypt_subset_", active()$hash %||% "none", ".csv"),
      content = function(file) {
        shiny::req(active())
        data.table::fwrite(rc_subset_table(active()), file)
      })

    list(subset = shiny::reactive(active()), level = shiny::reactive(level()))
  })
}

#' "Use as selection" for a pasted Run list, bound to the exact text (QA round 3, 04)
#'
#' Sends `input$use_paste = list(text = <textarea value>, n = <nonce>)` on click, so the server applies the text
#' the user sees even when the debounced textarea value has not arrived yet, and hides the preview / import
#' report (`import_report` output) on the first edit, before the server has seen the new text. The button keeps
#' the id `use_paste` but has no action-button binding: its value is only what the click sends.
#' @param ns namespace function of the module
#' @keywords internal
rc_paste_apply_button <- function(ns, label, class = "btn btn-primary btn-sm") {
  area <- ns("paste"); report <- ns("import_report"); input_id <- ns("use_paste")
  shiny::tagList(
    shiny::tags$button(id = input_id, type = "button", class = class, label,
      onclick = sprintf("var a = document.getElementById('%s'); if (window.Shiny) Shiny.setInputValue('%s', {text: a ? a.value : '', n: Date.now()}, {priority: 'event'});",
                        area, input_id)),
    shiny::tags$script(shiny::HTML(sprintf(
      "(function() { var a = document.getElementById('%s'); if (!a || a.rcPasteBound) return; a.rcPasteBound = true;
        a.addEventListener('input', function() { var r = document.getElementById('%s'); if (r) r.innerHTML = ''; }); })();",
      area, report))))
}

#' Text a Run list import applies: the text sent with the click, else the last textarea value
#' @keywords internal
rc_paste_submitted_text <- function(click, current) {
  if (is.list(click) && !is.null(click$text)) return(as.character(click$text))
  current %||% ""
}
