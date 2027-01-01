observatory_selector_dt_style <- function() {
  shiny::tags$style(shiny::HTML("
    .observatory-dt-top {
      align-items: center;
      display: flex;
      flex-wrap: nowrap;
      gap: 0.75rem;
      margin-bottom: 0.5rem;
      overflow-x: auto;
      white-space: nowrap;
    }

    .observatory-dt-top .dataTables_length,
    .observatory-dt-top .dataTables_filter,
    .observatory-dt-top .dataTables_info,
    .observatory-dt-top .dataTables_paginate,
    .observatory-dt-top .observatory-dt-actions,
    .observatory-dt-top .dt-length,
    .observatory-dt-top .dt-search,
    .observatory-dt-top .dt-info,
    .observatory-dt-top .dt-paging {
      clear: none !important;
      float: none !important;
      margin: 0;
      padding-top: 0;
      white-space: nowrap;
    }

    .observatory-dt-top .observatory-dt-actions {
      align-items: center;
      display: flex;
      flex: 0 0 auto;
      gap: 0.35rem;
    }

    .observatory-dt-top .observatory-dt-action {
      font-size: 0.85rem;
      line-height: 1.25;
      padding: 0.2rem 0.5rem;
    }

    .observatory-dt-top .dataTables_filter,
    .observatory-dt-top .dt-search {
      margin-left: auto;
    }

    .observatory-dt-top label {
      margin-bottom: 0;
    }
  "))
}

observatory_selector_ui <- function(id, meta_experiment_list, browser_options, metadata = NULL) {
  umap_column_names <- c(
    "Tissue" = "tissue",
    "Cell line" = "cell_line",
    "Inhibitor" = "inhibitors",
    "BioProject" = "BioProject",
    "Author" = "author"
  )
  ns <- shiny::NS(id)

  # Simple by default (SELECT_DESIGN.md, 2026-12-08): species, one card (status, Compare A vs B, "Open in Single
  # locus", one template) and the map with "Colour by" only. Every other control keeps its id and server code and
  # is shown by the "Advanced" toggle (groups card in place of the Compare card, with "Make groups" = templates, filters,
  # Run lists, map options as a dropdown; library table below the map). Advanced (2026-12-11): the Compare card is
  # gone; its "Open in Single locus" / "Other views" move into the Groups card.
  umap_dims <- shiny::div(class = "rc-select-dims-box",
    # Higher-dimensional UMAPs are a power-user view (design 2026-12-04): same inputs and defaults; the drawer opens
    # by itself when a link / bookmark sets a non-default dimensionality or axis.
    rc_advanced_drawer(class = "rc-select-advanced", label = "UMAP dimensions", open = TRUE,
      defaults = stats::setNames(list("2d", 1, 2), ns(c("umap_embedding", "umap_x", "umap_y"))),
      hint = "Each dimensionality is a separately optimised UMAP fit; components are not ordered like principal components. Human axis descriptions are exploratory associations ((+) / (-): correlation direction).",
      shiny::div(class = "rc-select-dims", shiny::selectInput(ns("umap_embedding"), "UMAP dimensions", choices=setNames(paste0(2:6, "d"), 2:6), selected="2d", width = "130px")),
      shiny::conditionalPanel(condition="input.umap_embedding != '2d'", ns=ns, class = "rc-select-axes",
        shiny::selectInput(ns("umap_x"), "X axis", choices=1:6, selected=1, width = "80px"),
        shiny::selectInput(ns("umap_y"), "Y axis", choices=1:6, selected=2, width = "80px"))),
    shiny::tags$small(class = "text-muted", "Colour by gene, Lasso / Box / Zoom, Labels and Reset are in the bar above the map while Advanced is open."))
  shiny::tabPanel(
    "Select libraries", icon = shiny::icon("filter"),
    observatory_selector_dt_style(),
    rc_umap_view_dependency(),
    rc_select_simple_dependency(),
    shiny::div(class = "rc-select-page", id = ns("page"),
      # One species state: this switch sets the collection every level and the context bar read.
      shiny::div(class = "rc-select-head",
        shiny::div(class = "rc-select-species",
          experiment_input_select(meta_experiment_list$name, ns, browser_options, "default_experiment_meta", label = "Species",
                                  render = rc_collection_select_render(meta_experiment_list$name, meta_experiment_list$samples))),
        # The colour column is chosen in the UMAP toolbar (client side, inst/js/umap_canvas.js); this hidden
        # input keeps the `color_by` of Observatory URLs and share links.
        shiny::div(style = "display:none;",
          shiny::selectInput(ns("color_by"), "Color by", umap_column_names, selected = umap_column_names[1:2], multiple = TRUE))),
      shiny::div(class = "rc-select-layout",
        shiny::div(class = "rc-select-side",
          # Advanced (2026-12-10): the Groups card takes the place of the Compare card; that card keeps only the
          # restore notice and the "Open in" actions (status, Compare and the one template are .rc-select-basic-only).
          # The group sources ("Make groups") are a dropdown in the Groups card title.
          shiny::div(class = "rc-select-adv-only rc-select-adv-groups",
            rc_selection_groups_card(ns("subset_builder"), rc_selgroups_ui(ns("groups")),
              tools = rc_selection_builder_dropdown(ns("subset_builder"), templates = observatory_presets_ui(ns, "templates"),
                                                    map = umap_dims, builder_id = ns("builder")), open_slot = TRUE)),
          # Advanced moves the simple card into the Groups card (.rc-select-adv-open-slot) and back on "Back to basic"
          shiny::div(class = "rc-select-simple-home",
            rc_selection_simple_ui(ns("subset_builder"), top = observatory_presets_ui(ns, "notice"), bottom = observatory_presets_ui(ns, "default"))),
          shiny::tags$button(type = "button", class = "rc-select-more-toggle", id = ns("advanced"), `aria-expanded` = "false",
            `aria-controls` = ns("advanced_body"),
            # one label per state (CSS shows one): the open page offers the way back
            shiny::tags$b(shiny::tags$span(class = "rc-select-more-closed", "Advanced"),
                          shiny::tags$span(class = "rc-select-more-opened", "Back to basic")),
            shiny::tags$span(class = "rc-select-more-hint", "templates, filters, more groups, Run lists, map tools, library table"))),
        shiny::div(class = "rc-select-main", observatory_colour_by_ui(ns("umap_view")), rc_umap_view_ui(ns("umap_view"),
          manifest = tryCatch(rc_umap_view_manifest(as.character(browser_options["default_experiment_meta"]), metadata, qc_library_table()),
                              error = function(e) NULL),
          collection = as.character(browser_options["default_experiment_meta"])),
          shiny::tags$small(class = "text-muted rc-select-note", "One point = one library, placed by its gene-level counts. Click a legend entry to highlight its libraries."))),
      # Advanced: the library table sits directly below the map
      shiny::div(class = "rc-select-more-body rc-select-adv-only rc-select-adv-table", id = ns("advanced_body"),
        shiny::div(class = "rc-select-table",
          shiny::div(class = "rc-selection-head", shiny::tags$b("Library table"),
            shiny::tags$small(class = "text-muted", " filter the columns or click rows to highlight libraries, then \"New group\".")),
          rc_scroll_x(rc_table_output(ns("libraries_data_table")))))))
}

#' Script + style of the simple Select page (inst/js/rc_select_simple.js / .css)
#' @keywords internal
rc_select_simple_dependency <- function() {
  htmltools::htmlDependency("rc-select-simple", as.character(utils::packageVersion("RiboCrypt")),
    src = c(file = system.file("js", package = "RiboCrypt")), script = "rc_select_simple.js",
    stylesheet = "rc_select_simple.css", all_files = FALSE)
}

#' Name, description and source of a group made from the highlighted libraries
#'
#' Legend click: the category ("kidney", "Tissue = kidney"); lasso: "Lasso <k>"; box: "Box <k>"; table filter: its terms.
#' @param event input$<umap>_selection (list(idx, source, label, column)) or NULL
#' @param plot_selection character, Runs highlighted on the UMAP (NULL = none)
#' @param filters list(global, columns) of the table
#' @param state selection-group state (numbers the lassos)
#' @param runs character, Runs of the current selection (for the smart name)
#' @param metadata data.frame of the collection's libraries (for the smart name)
#' @param table data.frame shown in the table (its columns are those of `filters$columns`) or NULL
#' @return list(name, description, source). The name is the smart name of the selection
#' (rc_selection_smart_name: study, "<study>-sub", "HEK293-sub", ...) when one can be made, except for
#' legend clicks (named by the clicked category); otherwise the names above. A part ("-sub") made with column filters
#' only names them instead: "PRJNA727298 | tis_peak_strength >= 2.96". The description names every filtered column.
#' @keywords internal
observatory_selection_hint <- function(event, plot_selection, filters, state, runs = NULL, metadata = NULL, table = NULL) {
  hint <- observatory_selection_hint_basic(event, plot_selection, filters, state)
  named <- observatory_filter_predicates(filters$columns, table)
  if (length(named)) {
    global <- observatory_single_search_value(filters$global)
    text <- paste("able filter:", paste(c(named, if (nzchar(global)) sprintf("search '%s'", global)), collapse = "; "))
    hint$description <- if (length(plot_selection)) sub("table filter: .*$", paste0("t", gsub("\\", "\\\\", text, fixed = TRUE)), hint$description) else paste0("T", text)
  }
  if (identical(hint$source, "metadata") || is.null(hint$name)) return(hint)   # legend click names itself
  smart <- if (length(runs) && !is.null(metadata)) {
    tryCatch(rc_selection_smart_name(runs, metadata, rc_selgroups_names(state)), error = function(e) "")
  } else ""
  if (nzchar(smart)) hint$name <- smart
  if (length(named) && !length(plot_selection) && grepl("-sub[0-9]*$", smart)) {
    base <- sub("-sub[0-9]*$", "", smart)
    # a filter that only repeats the name ("BioProject PRJNA727298") says nothing new
    extra <- named[!endsWith(tolower(named), paste0(" ", tolower(base)))]
    if (length(extra)) hint$name <- rc_selection_unique_name(observatory_filter_name(base, extra), rc_selgroups_names(state))
  }
  hint
}

#' Group name of a filtered part of a study: whole filters only, never a cut number ("A >= 33.25" as "A >= 3")
#' @param base character(1), name of the whole
#' @param filters character, observatory_filter_predicates()
#' @param max_chars longest name
#' @return character(1), filters that do not fit are counted ("PRJNA1 | GENE HSP70 | +2 filters")
#' @keywords internal
observatory_filter_name <- function(base, filters, max_chars = 56L) {
  n <- length(filters)
  for (k in rev(seq_len(n + 1L) - 1L)) {   # the whole list first, then one filter less at a time
    rest <- if (k < n) sprintf("+%d filter%s", n - k, if (n - k == 1L) "" else "s")
    name <- paste(c(base, filters[seq_len(k)], rest), collapse = " | ")
    if (nchar(name) <= max_chars) return(name)
  }
  name
}

#' Column filters of the library table in words ("tis_peak_strength >= 2.96", "GENE HSP70")
#'
#' An end of a range that is the end of the column's values is not a limit and is left out.
#' @param columns character, filter text per column of `table`
#' @param table data.frame shown in the table or NULL
#' @return character, one per column filter in use
#' @keywords internal
observatory_filter_predicates <- function(columns, table) {
  if (is.null(table) || !length(columns)) return(character())
  columns <- observatory_normalize_column_filters(columns, ncol(table))
  unlist(lapply(which(nzchar(columns)), function(i) {
    v <- table[[i]]; name <- names(table)[i]; text <- columns[i]
    if (!is.numeric(v)) return(paste(name, text))
    ends <- suppressWarnings(as.numeric(trimws(strsplit(text, "...", fixed = TRUE)[[1]])))
    lower <- ends[1]; upper <- ends[2]
    v <- v[is.finite(v)]
    if (!length(v)) return(NULL)
    if (is.na(lower) || lower <= min(v)) lower <- NULL
    if (is.na(upper) || upper >= max(v)) upper <- NULL
    num <- function(x) format(x, digits = 15, scientific = FALSE)
    if (!is.null(lower) && !is.null(upper)) return(sprintf("%s %s to %s", name, num(lower), num(upper)))
    if (!is.null(lower)) paste(name, ">=", num(lower)) else if (!is.null(upper)) paste(name, "<=", num(upper))
  }), use.names = FALSE) %||% character()
}

#' @rdname observatory_selection_hint
#' @keywords internal
observatory_selection_hint_basic <- function(event, plot_selection, filters, state) {
  terms <- observatory_table_filter_terms(filters$columns, filters$global)
  n_plot <- length(plot_selection)
  from_event <- n_plot > 0L && !is.null(event) && length(unlist(event$idx)) == n_plot
  plot_part <- if (from_event && identical(event$source, "legend") && nzchar(event$label %||% "")) {
    list(name = event$label, description = sprintf("%s = %s", event$column %||% "Category", event$label), source = "metadata")
  } else if (n_plot > 0L) {
    tool <- if (from_event && identical(event$source, "box")) "Box" else "Lasso"
    k <- sum(grepl(paste0("^", tool, " [0-9]+"), rc_selgroups_names(state))) + 1L
    list(name = paste(tool, k), description = if (tool == "Box") "Box drawn on the UMAP" else "Drawn on the UMAP",
         source = "umap")
  }
  if (!length(terms)) return(plot_part %||% list(name = NULL, description = NULL, source = "umap"))
  table_text <- paste(terms, collapse = " | ")
  if (is.null(plot_part)) return(list(name = substr(table_text, 1L, 60L), description = paste("Table filter:", table_text), source = "table"))
  list(name = substr(paste0(plot_part$name, ", ", table_text), 1L, 60L),
       description = paste0(plot_part$description, "; table filter: ", table_text), source = "manual")
}

#' Named Observatory selections (UMAP lasso + table filter) as a named list of Run ids
#' @param snapshot output of observatory_selection_snapshot()
#' @keywords internal
observatory_named_selections <- function(snapshot) {
  ids <- snapshot$index
  runs <- lapply(ids, function(id) snapshot$data_table_selections[[id]] %||% snapshot$plot_selections[[id]])
  labels <- vapply(ids, function(id) {
    l <- as.character(snapshot$labels[[id]] %||% "")
    if (length(l) && nzchar(l[1])) l[1] else paste("Selection", id)
  }, character(1))
  stats::setNames(runs, make.unique(unname(labels)))
}

#' Auto-label of an Observatory selection: the smart minimal name (rc_selection_smart_name), "" if none
#' @keywords internal
observatory_selection_subset_label <- function(selected_runs, libraries_df) {
  rc_selection_smart_name(selected_runs, libraries_df)
}

observatory_priority_library_columns <- function(df) {
  if (is.null(df) || ncol(df) == 0) {
    return(character())
  }

  priority_columns <- c(
    "Run",
    "BioProject",
    "TISSUE",
    "CELL_LINE",
    "tissue",
    "cell_line",
    "author",
    "inhibitors",
    "LIBRARYTYPE"
  )

  priority_columns <- intersect(priority_columns, colnames(df))
  c(priority_columns, setdiff(colnames(df), priority_columns))
}

observatory_format_libraries_df <- function(df, digits = 3L) {
  if (is.null(df) || nrow(df) == 0) {
    return(df)
  }

  formatted_df <- data.table::copy(df)
  drop_columns <- intersect(c("LIBRARYTYPE", "ScientificName"), colnames(formatted_df))
  if (length(drop_columns) > 0) {
    formatted_df[, (drop_columns) := NULL]
  }
  data.table::setcolorder(formatted_df, observatory_priority_library_columns(formatted_df))
  formatted_df
}

observatory_selection_is_all_merged <- function(selected_runs, all_runs) {
  if (is.null(all_runs)) {
    return(is.null(selected_runs) || length(selected_runs) == 0)
  }

  all_runs <- unique(as.character(all_runs))
  if (length(all_runs) == 0) {
    return(is.null(selected_runs) || length(selected_runs) == 0)
  }

  if (is.null(selected_runs)) {
    return(TRUE)
  }

  selected_runs <- unique(as.character(selected_runs))
  setequal(selected_runs, all_runs)
}

observatory_normalize_plot_selection <- function(selected_runs, all_runs) {
  if (is.null(selected_runs) || length(selected_runs) == 0) {
    return(NULL)
  }

  selected_runs <- unique(as.character(selected_runs))
  if (observatory_selection_is_all_merged(selected_runs, all_runs)) {
    return(NULL)
  }

  selected_runs
}

observatory_selector_umap_plot_shiny <- function(observatory_module, color_by, session,
                                                 templates = NULL, experiment = NULL,
                                                 embedding = "2d", axes = c(1L,2L)) {
  time_before <- Sys.time()
  p <- rc_umap_cached_plot(experiment, color_by, embedding, axes)
  if (is.null(p)) p <- umap_plot(observatory_module$get_umap_data(color_by, embedding),
                                 color.by = color_by, template = templates$observatory_umap_plotly,
                                 axes = axes)
  p <- rc_umap_axis_titles(p, experiment, embedding, axes)
  p <- rc_umap_svg_fallback(p)
  p <- htmlwidgets::onRender(p,
      fetchJS("umap_plot_extension.js"),
      session$ns("libraries_umap_plot_selection")
    )
  timer_done_nice_print("-- UMAP obs plotly done: ", time_before)
  p
}

observatory_selector_data_table_shiny <- function(libraries_df, table_id = "libraries_data_table") {
  time_before <- Sys.time()
  table_df <- observatory_format_libraries_df(libraries_df)
  numeric_targets <- unname(which(vapply(table_df, is.numeric, logical(1))) - 1L)
  left_columns <- min(sum(colnames(table_df) %in% c("Run", "BioProject", "TISSUE")), 3L)

  dt <- rc_table(
    table_df,
    filter = "top",
    page_length = 15L,
    digits = NULL,
    selection = "multiple",
    id = table_id,
    column_plan = rc_table_column_plan(table_df, pinned = left_columns),
    options = list(
      processing = FALSE,
      searching = TRUE,
      dom = '<"observatory-dt-top"l<"observatory-dt-actions">fip>rt',
      lengthChange = TRUE,
      lengthMenu = c(15, 25, 50, 100),
      language = list(
        lengthMenu = "Show _MENU_ libraries",
        info = "Showing _START_ to _END_ out of _TOTAL_ libraries",
        infoEmpty = "Showing 0 to 0 out of 0 libraries",
        infoFiltered = "(filtered from _MAX_ total libraries)"
      ),
      initComplete = DT::JS(
        "function(settings, json) {",
        "  var table = this.api();",
        "  var $container = $(table.table().container());",
        sprintf("  var baseId = %s;", jsonlite::toJSON(table_id, auto_unbox = TRUE)),
        sprintf("  var numericColumns = new Set(%s);", jsonlite::toJSON(as.integer(numeric_targets))),
        "  var selectedRuns = new Set();",
        "  var syncingSelection = false;",
        "  function tableFilterHeaderCells() {",
        "    return $(table.table().header()).find('tr:eq(1)').children();",
        "  }",
        "  function globalSearchInput() {",
        "    return $container.find('div.dataTables_filter input, div.dt-search input').first();",
        "  }",
        "  function normalizeFilterLayout() {",
        "    $container.css('overflow-x', 'auto');",
        "    tableFilterHeaderCells().each(function(i) {",
        "      var $input = $(this).children('div').first().children('input');",
        "      if ($input.length === 0) return;",
        "      var name = (table.column(i).header().textContent || '').trim();",
        "      if (!$input.val()) $input.attr('title', 'Filter ' + name);",
        "      $input.attr('placeholder', name);   // the box says which column it filters, also when scrolled sideways",
        "      if (numericColumns.has(i)) {",
        "        $input.addClass('observatory-dt-numeric-filter');",
        "      }",
        "    });",
        "  }",
        "  function runColumnIndex() {",
        "    var columns = table.settings()[0].aoColumns || [];",
        "    for (var i = 0; i < columns.length; i++) {",
        "      if (columns[i] && columns[i].sTitle === 'Run') return i;",
        "    }",
        "    return 0;",
        "  }",
        "  function sendSelectedRuns() {",
        "    Shiny.setInputValue(baseId + '_selected_runs', Array.from(selectedRuns), {priority: 'event'});",
        "  }",
        "  // The filters DataTables applies (not the text of the boxes): sent after every draw, so the highlighted",
        "  // libraries always belong to the rows of the table. Shiny drops a value that did not change.",
        "  function sendFilters() {",
        "    var columnFilters = [];",
        "    for (var i = 0; i < table.columns().count(); i++) columnFilters.push(table.column(i).search() || '');",
        "    Shiny.setInputValue(baseId + '_manual_search', table.search() || '');",
        "    Shiny.setInputValue(baseId + '_manual_search_columns', columnFilters);",
        "  }",
        "  function normalizeRuns(runs) {",
        "    var seen = new Set();",
        "    var out = [];",
        "    (runs || []).forEach(function(run) {",
        "      if (!run) return;",
        "      run = String(run);",
        "      if (seen.has(run)) return;",
        "      seen.add(run);",
        "      out.push(run);",
        "    });",
        "    return out;",
        "  }",
        "  function runFromData(data) {",
        "    if (!data) return null;",
        "    var runCol = runColumnIndex();",
        "    var run = Array.isArray(data) ? data[runCol] : (data.Run || data[runCol] || data[String(runCol)]);",
        "    return run == null ? null : String(run);",
        "  }",
        "  function runFromRowApi(rowApi) {",
        "    var run = runFromData(rowApi.data());",
        "    if (run) return run;",
        "    var node = rowApi.node ? rowApi.node() : null;",
        "    if (!node) return null;",
        "    run = $(node).children('td').eq(runColumnIndex()).text();",
        "    return run ? String(run) : null;",
        "  }",
        "  function runFromRowNode(row) {",
        "    var run = runFromRowApi(table.row(row));",
        "    if (run) return run;",
        "    run = $(row).children('td').eq(runColumnIndex()).text();",
        "    return run ? String(run) : null;",
        "  }",
        "  function setRowSelected(rowApi, isSelected) {",
        "    var node = rowApi && rowApi.node ? rowApi.node() : null;",
        "    if (!node) return;",
        "    $(node).toggleClass('selected', !!isSelected);",
        "  }",
        "  function collectSelectedRunsFromTable() {",
        "    var runs = Array.from(selectedRuns);",
        "    $container.find('tbody tr.selected').each(function() {",
        "      runs.push(runFromRowNode(this));",
        "    });",
        "    return normalizeRuns(runs);",
        "  }",
        "  function sendSubsetRuns(action, runs) {",
        "    Shiny.setInputValue(baseId + '_subset_runs', {",
        "      action: action,",
        "      runs: normalizeRuns(runs),",
        "      nonce: Date.now()",
        "    }, {priority: 'event'});",
        "  }",
        "  function showNoSamplesSelected() {",
        "    window.alert('No samples are selected.');",
        "  }",
        "  function setSelectedRuns(runs, action) {",
        "    runs = normalizeRuns(runs);",
        "    selectedRuns = new Set(runs);",
        "    applySelectionToCurrentPage();",
        "    if (action) sendSubsetRuns(action, runs);",
        "  }",
        "  function currentPageRuns() {",
        "    var runs = [];",
        "    table.rows({page: 'current'}).every(function() {",
        "      runs.push(runFromRowApi(this));",
        "    });",
        "    return normalizeRuns(runs);",
        "  }",
        "  function rememberClickedRowSelection(row) {",
        "    window.setTimeout(function() {",
        "      var run = runFromRowNode(row);",
        "      if (!run) return;",
        "      run = String(run);",
        "      if (selectedRuns.has(run)) selectedRuns.delete(run);",
        "      else selectedRuns.add(run);",
        "      applySelectionToCurrentPage();",
        "      sendSelectedRuns();",
        "    }, 0);",
        "  }",
        "  function installActionButtons() {",
        "    var $actions = $container.find('.observatory-dt-actions');",
        "    if ($actions.length === 0 || $actions.data('observatoryButtonsInstalled')) return;",
        "    $actions.data('observatoryButtonsInstalled', true);",
        "    var buttonClass = 'btn btn-outline-secondary btn-sm observatory-dt-action';",
        "    var $selectedOnly = $('<button/>', {type: 'button', text: 'Highlight clicked rows', 'class': buttonClass, title: 'Highlight the clicked table rows (table and UMAP); then press New group'});",
        "    var $pageOnly = $('<button/>', {type: 'button', text: 'Highlight this page', 'class': buttonClass, title: 'Highlight the rows of the current table page'});",
        "    var $removeSubset = $('<button/>', {type: 'button', text: 'Show all', 'class': buttonClass, title: 'Remove the highlight: show all libraries again'});",
        "    $selectedOnly.on('click', function() {",
        "      var runs = collectSelectedRunsFromTable();",
        "      if (runs.length === 0) {",
        "        showNoSamplesSelected();",
        "        return;",
        "      }",
        "      setSelectedRuns(runs, 'selected');",
        "    });",
        "    $pageOnly.on('click', function() {",
        "      var runs = currentPageRuns();",
        "      if (runs.length === 0) {",
        "        showNoSamplesSelected();",
        "        return;",
        "      }",
        "      setSelectedRuns(runs, 'page');",
        "    });",
        "    $removeSubset.on('click', function() {",
        "      selectedRuns = new Set();",
        "      applySelectionToCurrentPage();",
        "      sendSubsetRuns('reset', []);",
        "    });",
        "    $actions.append($selectedOnly, $pageOnly, $removeSubset);",
        "  }",
        "  function applySelectionToCurrentPage() {",
        "    syncingSelection = true;",
        "    table.rows({page: 'current'}).every(function() {",
        "      var run = runFromRowApi(this);",
        "      setRowSelected(this, selectedRuns.has(run));",
        "    });",
        "    syncingSelection = false;",
        "  }",
        "  $container.on('click', 'tbody tr', function() {",
        "    rememberClickedRowSelection(this);",
        "  });",
        "  table.on('draw.dt', function() {",
        "    normalizeFilterLayout();",
        "    applySelectionToCurrentPage();",
        "    sendFilters();",
        "  });",
        "  installActionButtons();",
        "  normalizeFilterLayout();",
        "  sendFilters();",
        "  Shiny.addCustomMessageHandler('librariesApplyTableFilters', function(message) {",
        "    if (!message || message.table_id !== baseId) return;",
        "    var global = message.global || '';",
        "    globalSearchInput().val(global);",
        "    // the draw that follows a change reports the new filters",
        "    if (!rcTableScroll.applyFilters($, table, tableFilterHeaderCells(), message.columns || [], global)) sendFilters();",
        "  });",
        "  Shiny.addCustomMessageHandler('librariesApplyTableSelection', function(message) {",
        "    if (!message || message.table_id !== baseId) return;",
        "    selectedRuns = new Set(message.selected_runs || []);",
        "    applySelectionToCurrentPage();",
        "  });",
        "  Shiny.setInputValue(baseId + '_ready', Math.random(), {priority: 'event'});",
        "}"
      )
    )
  )
  timer_done_nice_print("-- DT obs init done: ", time_before)
  dt
}

observatory_apply_dt_filters <- function(df, global_search, column_searches) {
  if (is.null(df) || nrow(df) == 0) {
    return(df)
  }

  keep <- rep(TRUE, nrow(df))
  global_search <- observatory_single_search_value(global_search)

  if (!is.null(column_searches)) {
    max_cols <- min(ncol(df), length(column_searches))
    for (col_index in seq_len(max_cols)) {
      pattern <- column_searches[[col_index]]
      keep <- keep & observatory_apply_dt_column_filter(df[[col_index]], pattern)
    }
  }

  if (nzchar(global_search)) {
    row_match <- Reduce(
      `|`,
      lapply(df, function(col) {
        observatory_text_match(global_search, col)
      })
    )
    keep <- keep & row_match
  }

  df[keep]
}

observatory_single_search_value <- function(x) {
  if (is.null(x) || length(x) == 0L || is.na(x[[1]])) return("")
  as.character(x[[1]])
}

# Runs inside observers on every keystroke in a filter box: text that is not (yet) a "min ... max" range filters
# nothing, as in the table itself. An error here would end the user's session.
observatory_filter_range <- function(values, search_string) {
  parts <- strsplit(search_string, "[.]{3}")[[1]]
  if (!grepl("[.]{3}", search_string) || length(parts) > 2 || !any(nzchar(trimws(parts)))) {
    return(rep(TRUE, length(values)))
  }
  if (length(parts) == 1) {
    parts <- c(parts, "")
  }
  parts <- gsub("^\\s+|\\s+$", "", parts)
  lower <- parts[1]
  upper <- parts[2]

  lower_num <- if (lower == "") NA_real_ else as.numeric(lower)
  upper_num <- if (upper == "") NA_real_ else as.numeric(upper)

  if (is.na(lower_num) && lower != "") {
    return(rep(FALSE, length(values)))
  }
  if (is.na(upper_num) && upper != "") {
    return(rep(FALSE, length(values)))
  }

  if (lower == "") {
    return(values <= upper_num)
  }
  if (upper == "") {
    return(values >= lower_num)
  }
  values >= lower_num & values <= upper_num
}

# Case-insensitive match; text that is not a valid regular expression (e.g. "HEK293 (") is searched literally
observatory_text_match <- function(pattern, x) {
  x <- as.character(x)
  tryCatch(suppressWarnings(grepl(pattern, x, ignore.case = TRUE)),
           error = function(e) grepl(tolower(pattern), tolower(x), fixed = TRUE))
}

observatory_apply_dt_column_filter <- function(column, pattern) {
  pattern <- observatory_single_search_value(pattern)
  if (!nzchar(pattern)) {
    return(rep(TRUE, length(column)))
  }

  if (is.numeric(column)) {
    return(observatory_filter_range(column, pattern))
  }

  observatory_text_match(pattern, column)
}

observatory_selection_snapshot <- function(
    index,
    plot_selections,
    data_table_selections,
    labels,
    active_selection_id,
    active_plot_selection = NULL,
    active_data_table_selection = NULL) {
  `%||%` <- function(x, y) if (is.null(x)) y else x
  clean_runs <- function(x) {
    if (is.null(x)) return(NULL)
    x <- unique(as.character(x))
    x <- x[!is.na(x) & nzchar(x)]
    x
  }

  plot_selections <- plot_selections %||% list()
  data_table_selections <- data_table_selections %||% list()
  labels <- labels %||% list()
  index <- as.character(index %||% names(plot_selections) %||% names(data_table_selections))
  index <- index[!is.na(index) & nzchar(index)]
  if (length(index) == 0) index <- "1"

  active_selection_id <- as.character(active_selection_id %||% index[1])
  active_selection_id <- active_selection_id[!is.na(active_selection_id) & nzchar(active_selection_id)]
  active_selection_id <- active_selection_id[1]
  if (length(active_selection_id) == 0 || !(active_selection_id %in% index)) {
    active_selection_id <- index[1]
  }

  active_plot_selection <- clean_runs(active_plot_selection)
  if (!is.null(active_plot_selection)) {
    plot_selections[[active_selection_id]] <- active_plot_selection
  }

  active_data_table_selection <- clean_runs(active_data_table_selection)
  if (!is.null(active_data_table_selection)) {
    data_table_selections[[active_selection_id]] <- active_data_table_selection
  }

  list(
    index = index,
    plot_selections = plot_selections,
    data_table_selections = data_table_selections,
    labels = labels,
    active_selection_id = active_selection_id
  )
}

#' Normalize DT column filters to the current displayed column count.
#' @noRd
observatory_normalize_column_filters <- function(columns, column_count) {
  normalized <- rep("", column_count)
  if (is.null(columns)) return(normalized)
  columns <- as.character(columns)
  columns[is.na(columns)] <- ""
  max_cols <- min(length(normalized), length(columns))
  if (max_cols > 0) normalized[seq_len(max_cols)] <- columns[seq_len(max_cols)]
  normalized
}

#' Empty DT filter state for an observatory selection.
#' @noRd
observatory_empty_table_filters <- function(column_count) {
  list(global = "", columns = observatory_normalize_column_filters(NULL, column_count))
}

#' Filter state for one observatory selection.
#' @noRd
observatory_table_filters_for_selection <- function(filters_by_selection,
                                                    selection_id,
                                                    column_count) {
  filters <- filters_by_selection[[selection_id]]
  if (is.null(filters)) return(observatory_empty_table_filters(column_count))
  filters$global <- observatory_single_search_value(filters$global)
  filters$columns <- observatory_normalize_column_filters(filters$columns, column_count)
  filters
}

#' Split one DT filter string into non-empty terms.
#' @noRd
observatory_filter_terms_from_string <- function(x) {
  if (is.null(x) || length(x) == 0) return(character())
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]
  if (!length(x)) return(character())
  terms <- unlist(strsplit(x, "\\|", fixed = FALSE), use.names = FALSE)
  terms <- trimws(terms)
  terms[nzchar(terms)]
}

#' Terms currently applied through DT global and column filters.
#' @noRd
observatory_table_filter_terms <- function(columns = NULL, global = NULL) {
  terms <- character()
  if (!is.null(columns)) {
    terms <- unlist(lapply(as.character(columns), observatory_filter_terms_from_string),
                    use.names = FALSE)
  }
  unique(c(terms, observatory_filter_terms_from_string(global)))
}

#' Auto-label for a selection represented by DT filters.
#' @noRd
observatory_table_filter_label <- function(columns = NULL, global = NULL) {
  terms <- observatory_table_filter_terms(columns, global)
  if (!length(terms)) return("All merged")
  paste(tolower(terms), collapse = "|")
}

#' Targeted UMAP selection message for the active observatory selector module.
#' @noRd
observatory_umap_selection_message <- function(session, runs = character()) {
  runs <- unique(as.character(runs %||% character()))
  runs <- runs[!is.na(runs) & nzchar(runs)]
  list(target = session$ns("libraries_umap_plot_selection"), runs = runs)
}

#' Send a UMAP highlight update for the active observatory selection.
#' @noRd
observatory_send_umap_selection_changed <- function(session, runs) {
  session$sendCustomMessage(
    "librariesActiveSelectionChanged",
    observatory_umap_selection_message(session, runs)
  )
}

#' Send a UMAP highlight reset for the active observatory selection.
#' @noRd
observatory_send_umap_selection_reset <- function(session) {
  session$sendCustomMessage(
    "librariesActiveSelectionReset",
    list(target = session$ns("libraries_umap_plot_selection"))
  )
}

observatory_selector_additional_controller <- function(input, output, session, observatory) {
  `%||%` <- function(x, y) if (is.null(x)) y else x

  current_plot_selection <- observatory$current_plot_selection
  observatory_module <- observatory$observatory_module
  libraries_df <- observatory$libraries_df
  selected_libraries <- observatory$selected_libraries
  libraries_data_table_proxy <- observatory$libraries_data_table_proxy
  filtered_libraries_df <- observatory$filtered_libraries_df
  current_table_filters <- observatory$current_table_filters
  data_table_selection <- observatory$data_table_selection
  data_table_selection_val <- observatory$data_table_selection_val
  displayed_libraries_df <- observatory$displayed_libraries_df %||%
    shiny::reactive(observatory_format_libraries_df(libraries_df()))
  filtered_displayed_libraries_df <- observatory$filtered_displayed_libraries_df %||%
    shiny::reactive(observatory_format_libraries_df(filtered_libraries_df()))

  data_table_filters <- shiny::reactiveVal(list())
  last_active_selection_id <- shiny::reactiveVal(NULL)
  restoring_active_plot_selection <- shiny::reactiveVal(FALSE)
  updating_active_subset <- shiny::reactiveVal(FALSE)

  displayed_column_count <- function() {
    ncol(displayed_libraries_df())
  }

  normalize_column_filters <- function(columns) {
    observatory_normalize_column_filters(columns, displayed_column_count())
  }

  table_filters_for_selection <- function(selection_id) {
    observatory_table_filters_for_selection(
      data_table_filters(), selection_id, displayed_column_count()
    )
  }

  table_filters_have_terms <- function(filters) {
    nzchar(filters$global %||% "") || any(nzchar(filters$columns))
  }

  with_active_plot_restore <- function(expr) {
    restoring_active_plot_selection(TRUE)
    session$onFlushed(
      function() restoring_active_plot_selection(FALSE),
      once = TRUE
    )
    force(expr)
  }

  with_active_subset_update <- function(expr) {
    updating_active_subset(TRUE)
    session$onFlushed(
      function() updating_active_subset(FALSE),
      once = TRUE
    )
    force(expr)
  }

  restore_active_plot_selection <- function(selection_id) {
    plot_sel <- selected_libraries$all_selections$plot_selections()[[selection_id]]
    plot_sel <- observatory_normalize_plot_selection(plot_sel, libraries_df()$Run)
    if (identical(current_plot_selection(), plot_sel)) {
      return(invisible(NULL))
    }

    with_active_plot_restore(current_plot_selection(plot_sel))
    invisible(NULL)
  }

  apply_data_table_filters <- function(selection_id) {
    filters <- table_filters_for_selection(selection_id)
    session$sendCustomMessage(
      "librariesApplyTableFilters",
      list(
        table_id = session$ns("libraries_data_table"),
        global = filters$global %||% "",
        columns = filters$columns
      )
    )
    invisible(NULL)
  }

  apply_data_table_selection <- function(selection_id, selected_runs = NULL) {
    if (missing(selected_runs)) {
      selected_runs <- selected_libraries$all_selections$data_table_selections()[[selection_id]]
    }
    if (is.null(selected_runs)) selected_runs <- character()
    if (observatory_selection_is_all_merged(selected_runs, libraries_df()$Run)) {
      selected_runs <- character()
    }
    session$sendCustomMessage(
      "librariesApplyTableSelection",
      list(
        table_id = session$ns("libraries_data_table"),
        selected_runs = as.character(selected_runs)
      )
    )
    invisible(NULL)
  }

  clear_active_table_filters <- function(selection_id) {
    filters <- data_table_filters()
    filters[[selection_id]] <- list(
      global = "",
      columns = normalize_column_filters(NULL)
    )
    data_table_filters(filters)
    apply_data_table_filters(selection_id)
    invisible(NULL)
  }

  commit_active_selection_runs <- function(runs) {
    selection_id <- selected_libraries$active_selection_id()
    if (is.null(selection_id) || selection_id == "") return(invisible(NULL))

    runs <- unique(as.character(runs))
    runs <- runs[!is.na(runs) & nzchar(runs)]
    if (length(runs) == 0) return(invisible(NULL))

    plot_selections <- selected_libraries$all_selections$plot_selections()
    plot_selections[[selection_id]] <- runs
    selected_libraries$all_selections$plot_selections(plot_selections)

    data_table_selections <- selected_libraries$all_selections$data_table_selections()
    data_table_selections[[selection_id]] <- runs
    selected_libraries$all_selections$data_table_selections(data_table_selections)

    data_table_selection_val(runs)
    selected_libraries$set_active_label(
      observatory_selection_subset_label(runs, libraries_df())
    )
    clear_active_table_filters(selection_id)
    with_active_subset_update(current_plot_selection(runs))
    observatory_send_umap_selection_changed(session, runs)
    apply_data_table_selection(selection_id)
    invisible(NULL)
  }

  reset_active_subset <- function() {
    selection_id <- selected_libraries$active_selection_id()
    if (is.null(selection_id) || selection_id == "") return(invisible(NULL))

    all_runs <- as.character(libraries_df()$Run)
    plot_selections <- selected_libraries$all_selections$plot_selections()
    plot_selections[[selection_id]] <- all_runs
    selected_libraries$all_selections$plot_selections(plot_selections)

    data_table_selections <- selected_libraries$all_selections$data_table_selections()
    data_table_selections[[selection_id]] <- all_runs
    selected_libraries$all_selections$data_table_selections(data_table_selections)

    data_table_selection_val(all_runs)
    selected_libraries$set_active_label("All merged")
    clear_active_table_filters(selection_id)
    with_active_subset_update(current_plot_selection(character()))
    observatory_send_umap_selection_reset(session)
    apply_data_table_selection(selection_id, character())
    invisible(NULL)
  }

  shiny::observe({
    current_plot_selection(input$libraries_umap_plot_selection)
  }) |> shiny::bindEvent(
    input$libraries_umap_plot_selection,
    ignoreInit = FALSE,
    ignoreNULL = FALSE
  )

  shiny::observe({
    event <- input$libraries_data_table_subset_runs
    if (is.null(event)) return()
    if (identical(event$action, "reset")) {
      reset_active_subset()
    } else {
      commit_active_selection_runs(event$runs %||% character())
    }
  }) |> shiny::bindEvent(
    input$libraries_data_table_subset_runs,
    ignoreInit = TRUE
  )

  reset_dataset_selection <- function() {
    current_plot_selection(NULL)
    if (!is.null(selected_libraries$active_selection_id())) {
      selected_libraries$set_active_label("All merged")
    }
  }
  shiny::observeEvent(input$go, {
    if (shiny::isTruthy(input$go)) reset_dataset_selection()
  }, ignoreInit = TRUE)
  shiny::observeEvent(observatory$experiment_name(), {
    reset_dataset_selection()
  }, ignoreInit = TRUE)

  shiny::observeEvent(
    list(
      current_table_filters(),
      filtered_libraries_df()
    ),
    {
      if (shiny::isolate(restoring_active_plot_selection())) {
        return()
      }
      if (shiny::isolate(updating_active_subset())) {
        return()
      }

      selection_value <- tryCatch(data_table_selection(), error = function(e) NULL)
      data_table_selection_val(selection_value)
    },
    ignoreInit = FALSE
  )

  shiny::observe({
    shiny::req(selected_libraries$active_selection_id())
    if (shiny::isolate(restoring_active_plot_selection())) {
      return()
    }
    if (shiny::isolate(updating_active_subset())) {
      return()
    }

    plot_sel <- current_plot_selection()
    if (!is.null(plot_sel) && length(plot_sel) != 0) {
      return()
    }

    selection_id <- selected_libraries$active_selection_id()
    filters <- data_table_filters()
    filters[[selection_id]] <- list(
      global = "",
      columns = normalize_column_filters(NULL)
    )
    data_table_filters(filters)
    selected_libraries$set_active_label("All merged")
    apply_data_table_filters(selection_id)
    apply_data_table_selection(selection_id, character())
  }) |> shiny::bindEvent(
    current_plot_selection(),
    ignoreInit = TRUE,
    ignoreNULL = FALSE
  )

  shiny::observe({
    shiny::req(selected_libraries$active_selection_id())
    if (shiny::isolate(restoring_active_plot_selection())) {
      return()
    }
    if (shiny::isolate(updating_active_subset())) {
      return()
    }

    plot_sel <- current_plot_selection()
    if (is.null(plot_sel) || length(plot_sel) == 0) return()

    selected_libraries$set_active_label(
      observatory_selection_subset_label(plot_sel, libraries_df())
    )
  }) |> shiny::bindEvent(
    current_plot_selection(),
    ignoreInit = TRUE,
    ignoreNULL = FALSE
  )

  shiny::observe({
    shiny::req(selected_libraries$active_selection_id())
    selection_id <- selected_libraries$active_selection_id()
    previous_id <- last_active_selection_id()
    if (!is.null(previous_id) && previous_id != selection_id) {
      filters <- data_table_filters()
      filters[[previous_id]] <- list(
        columns = normalize_column_filters(input$libraries_data_table_manual_search_columns),
        global = input$libraries_data_table_manual_search
      )
      data_table_filters(filters)
    }
    last_active_selection_id(selection_id)
    restore_active_plot_selection(selection_id)
    apply_data_table_filters(selection_id)
    apply_data_table_selection(selection_id)
  }) |> shiny::bindEvent(selected_libraries$active_selection_id(), selected_libraries$initialized())

  shiny::observe({
    columns <- input$libraries_data_table_manual_search_columns
    global <- input$libraries_data_table_manual_search
    plot_sel <- current_plot_selection()
    if (!is.null(plot_sel) && length(plot_sel) > 0) {
      return()
    }
    if (is.null(columns) && is.null(global)) {
      return()
    }

    selected_libraries$set_active_label(
      observatory_table_filter_label(columns, global)
    )
  }) |> shiny::bindEvent(
    input$libraries_data_table_manual_search_columns,
    input$libraries_data_table_manual_search
  )

  shiny::observe({
    shiny::req(selected_libraries$active_selection_id())
    selection_id <- selected_libraries$active_selection_id()
    filters <- data_table_filters()
    filters[[selection_id]] <- list(
      columns = normalize_column_filters(input$libraries_data_table_manual_search_columns),
      global = input$libraries_data_table_manual_search
    )
    data_table_filters(filters)
  }) |> shiny::bindEvent(
    input$libraries_data_table_manual_search,
    input$libraries_data_table_manual_search_columns
  )

  shiny::observe({
    shiny::req(selected_libraries$active_selection_id())
    selection_id <- selected_libraries$active_selection_id()
    filters <- table_filters_for_selection(selection_id)
    updated_df <- filtered_displayed_libraries_df()
    DT::replaceData(
      libraries_data_table_proxy(),
      updated_df,
      rownames = FALSE,
      resetPaging = TRUE,
      clearSelection = "none"
    )
    if (table_filters_have_terms(filters)) {
      apply_data_table_filters(selection_id)
    }
    apply_data_table_selection(selection_id)
  }) |> shiny::bindEvent(filtered_libraries_df(), ignoreInit = TRUE)

  shiny::observe({
    selection <- selected_libraries$active_data_table_selection()
    if (observatory_selection_is_all_merged(selection, libraries_df()$Run)) {
      observatory_send_umap_selection_reset(session)
    } else {
      observatory_send_umap_selection_changed(session, selection)
    }
  }) |> shiny::bindEvent(
    selected_libraries$active_data_table_selection(),
    libraries_df(),
    input$libraries_umap_plot_selection_ready,
    ignoreNULL = FALSE
  )
  shiny::observeEvent(input$libraries_data_table_ready, {
    selection_id <- selected_libraries$active_selection_id()
    apply_data_table_filters(selection_id)
    apply_data_table_selection(selection_id)
  })
}

observatory_selector_server <- function(
  id,
  meta_experiment_list,
  meta_experiment_df,
  all_libraries_df, experiments, org, rv, browser_options,
  observatory_url_state = shiny::reactiveVal(NULL),
  templates = NULL,
  clusters = shiny::reactive(NULL),
  subset_in = shiny::reactive(NULL),
  collection_request = shiny::reactive(NULL),
  gene = shiny::reactive(NULL)
) {
  shiny::moduleServer(id, function(input, output, session) {
    allsamples_observer_controller(input, output, session)

    obs_state <- shiny::reactive({
      observatory_url_state()
    }) |> shiny::bindEvent(observatory_url_state())

    url_state_pending_autogo <- shiny::reactiveVal(NULL)
    url_state_autogo_counter <- shiny::reactiveVal(0L)

    shiny::observe({
      st <- obs_state()
      if (is.null(st)) return()
      if (!is.null(st$exp) && st$exp %in% meta_experiment_list$name) {
        shiny::updateSelectizeInput(session, "dff", selected = st$exp)
      }
      if (!is.null(st$color_by) && length(st$color_by) > 0) {
        shiny::updateSelectInput(session, "color_by", selected = st$color_by)
      }
      url_state_pending_autogo(st)
    }) |> shiny::bindEvent(obs_state(), ignoreInit = FALSE, once = TRUE)

    shiny::observe({
      st <- url_state_pending_autogo()
      if (is.null(st)) return()

      exp_ready <- is.null(st$exp) || identical(as.character(input$dff), as.character(st$exp))
      color_ready <- is.null(st$color_by) || setequal(as.character(input$color_by), as.character(st$color_by))
      if (!exp_ready || !color_ready) return()

      url_state_autogo_counter(url_state_autogo_counter() + 1L)
      url_state_pending_autogo(NULL)
    }) |> shiny::bindEvent(
      url_state_pending_autogo(),
      input$dff,
      input$color_by,
      ignoreInit = TRUE
    )

    # App v2: open a collection on request (Home species click, `collection=` in a share link) and
    # draw its UMAP through the same auto-go path as an Observatory URL.
    shiny::observeEvent(collection_request(), {
      cr <- collection_request()
      shiny::req(is.list(cr), isTRUE(cr$name %in% meta_experiment_list$name))
      # server-side selectize: the choices travel with the selection
      shiny::updateSelectizeInput(session, "dff", choices = meta_experiment_list$name, selected = cr$name,
                                  server = TRUE)
      url_state_pending_autogo(list(exp = cr$name, n = cr$n))
    }, ignoreNULL = TRUE, ignoreInit = FALSE)

    observatory_module <- shiny::reactive({
      create_observatory_module(meta_experiment_df(), all_libraries_df)
    }) |> shiny::bindCache(name(meta_experiment_df())) |> shiny::bindEvent(
      input$go,
      url_state_autogo_counter()
    )

    libraries_df <- shiny::reactive({
      observatory_module()$get_libraries_data()
    })


    displayed_libraries_df <- shiny::reactive({
      observatory_format_libraries_df(libraries_df())
    })

    shiny::observeEvent(input$umap_embedding, {
      dim <- as.integer(sub("d$", "", input$umap_embedding %||% "2d"))
      if (is.na(dim) || !dim %in% 2:6) return()
      x <- suppressWarnings(as.integer(input$umap_x)); y <- suppressWarnings(as.integer(input$umap_y))
      if (!length(x) || is.na(x) || x > dim || x < 1) x <- 1L
      if (!length(y) || is.na(y) || y > dim || y < 1 || y == x) y <- if (x == 1L) 2L else 1L
      shiny::updateSelectInput(session, "umap_x", choices=seq_len(dim), selected=x)
      shiny::updateSelectInput(session, "umap_y", choices=seq_len(dim), selected=y)
    }, ignoreInit=FALSE)

    output$libraries_umap_plot <- plotly::renderPlotly({
      embedding <- input$umap_embedding %||% "2d"
      dim <- suppressWarnings(as.integer(sub("d$", "", embedding)))
      shiny::validate(shiny::need(length(dim)==1L && !is.na(dim) && dim %in% 2:6, "Choose a supported UMAP dimensionality."))
      axes <- if (dim == 2L) c(1L,2L) else as.integer(c(input$umap_x %||% 1L, input$umap_y %||% 2L))
      shiny::validate(shiny::need(length(axes)==2L && !anyNA(axes) && length(unique(axes))==2L && all(axes %in% seq_len(dim)), "Choose two different axes available in this UMAP."))
      observatory_selector_umap_plot_shiny(
        observatory_module = observatory_module(),
        color_by = input$color_by,
        session = session,
        templates = templates, experiment = meta_experiment_df(), embedding = embedding, axes = axes
      )
    }) |> shiny::bindCache(name(meta_experiment_df()), input$color_by, input$umap_embedding, input$umap_x, input$umap_y,
                           rc_umap_render_key(meta_experiment_df(), input$umap_embedding %||% "2d")) |>
      shiny::bindEvent(observatory_module())

    current_plot_selection <- shiny::reactiveVal(NULL)

    # ---- UMAP canvas (phase 3): the browser fetches a compact payload once and colours / selects client side
    umap_runs <- shiny::reactiveVal(character())   # Runs in payload order (selection indices refer to it)
    umap_colour <- shiny::reactiveVal(NULL)
    umap_last <- NULL
    # Species switch and arrival draw without a button press.
    shiny::observeEvent(name(meta_experiment_df()), {
      url_state_autogo_counter(shiny::isolate(url_state_autogo_counter()) + 1L)
    }, ignoreInit = TRUE)
    shiny::observeEvent(list(observatory_module(), input$umap_embedding), {
      embedding <- input$umap_embedding %||% "2d"
      source <- tryCatch(suppressWarnings(rc_umap_source_file(meta_experiment_df())), error = function(e) NA_character_)
      if (!isTRUE(file.exists(source))) {
        session$sendCustomMessage("rcUmap", list(id = session$ns("umap_view"), op = "error",
          message = "This species has no UMAP yet. Use Compare, or Advanced (filters, library table), to choose libraries."))
        umap_last <<- NULL; umap_runs(character())
        return()
      }
      payload <- tryCatch(
        # the whole metadata table (not libraries_df()): the same input as the page manifest and the stored product
        rc_umap_payload_session_url(session, meta_experiment_df(), embedding, all_libraries_df, qc_library_table()),
        error = function(e) {
          session$sendCustomMessage("rcUmap", list(id = session$ns("umap_view"), op = "error", message = conditionMessage(e)))
          umap_last <<- NULL; NULL })
      if (is.null(payload)) return()
      if (identical(umap_last, payload$url)) return()   # the browser already shows this payload
      umap_last <<- payload$url
      umap_runs(payload$runs)
      st <- shiny::isolate(observatory_url_state())   # not obs_state(): it cancels silently without a URL state
      colour <- shiny::isolate(umap_colour()) %||% if (!is.null(st$color_by) && length(st$color_by)) rc_umap_view_colour_id(st$color_by)
      rc_umap_view_load(session, "umap_view", payload, color_by = colour)
      timer_done_nice_print(sprintf("-- UMAP payload (%s, %d libraries, %.0f ms build): ", payload$source, payload$n, payload$build_ms), Sys.time())
    }, ignoreNULL = TRUE)
    umap_settled <- shiny::reactiveVal(0)   # nonce of the last highlight that was applied
    shiny::observeEvent(input$umap_view_selection, {
      current_plot_selection(rc_umap_view_selection_runs(input$umap_view_selection, umap_runs()))
      umap_settled(as.numeric(input$umap_view_selection$nonce %||% 0))
    }, ignoreNULL = TRUE)
    shiny::observeEvent(input$umap_view_pending, {
      if (isTRUE(input$umap_view_pending$dropped)) shiny::showNotification(
        "The library map was updated while it loaded, so the highlight was removed. Please highlight the libraries again.",
        type = "warning", duration = 8)
    }, ignoreNULL = TRUE)
    shiny::observeEvent(input$umap_view_color, {
      umap_colour(input$umap_view_color)
      legacy <- if (identical(input$umap_view_color, "tissue_cell_line")) c("tissue", "cell_line") else input$umap_view_color
      shiny::updateSelectInput(session, "color_by", choices = unique(c("tissue", "cell_line", "inhibitors", "BioProject", "author", legacy)),
                               selected = legacy)
    }, ignoreNULL = TRUE)
    shiny::observeEvent(list(input$umap_x, input$umap_y, input$umap_view_ready), {
      axes <- suppressWarnings(as.integer(c(input$umap_x %||% 1L, input$umap_y %||% 2L)))
      if (!identical(input$umap_embedding %||% "2d", "2d") && length(axes) == 2L && !anyNA(axes) && axes[1] != axes[2])
        rc_umap_view_set(session, "umap_view", axes = axes)
    }, ignoreInit = TRUE)

    plot_selection <- shiny::reactive({
      plot_sel <- current_plot_selection()
      if (is.null(plot_sel) || length(plot_sel) == 0) {
        return(libraries_df()$Run)
      }
      plot_sel
    })

    # Let the plot finish before building the table. A timeout keeps the table
    # accessible even when a plot is unavailable or the browser cannot render it.
    table_ready <- shiny::reactiveVal(FALSE)
    table_generation <- 0L
    shiny::observeEvent(observatory_module(), {
      table_ready(FALSE)
      table_generation <<- table_generation + 1L
      generation <- table_generation
      # When there is no selected embedding, the table need not wait for a
      # Plotly-ready event that cannot arrive.
      embedding <- shiny::isolate(input$umap_embedding) %||% "2d"
      source <- tryCatch({
        dir <- file.path(ORFik::refFolder(meta_experiment_df()), "UMAP")
        file.path(dir, paste0("UMAP_by_gene_counts", if (embedding == "2d") "" else paste0("_", embedding), ".fst"))
      }, error=function(e) "")
      if (!file.exists(source)) {
        table_ready(TRUE)
        return()
      }
      session$onFlushed(function() {
        later::later(function() {
          if (!session$isClosed() && identical(generation, table_generation)) table_ready(TRUE)
        }, delay=3)
      }, once=TRUE)
    }, priority=100, ignoreNULL=TRUE)
    shiny::observeEvent(input$libraries_umap_plot_selection_ready, {
      table_ready(TRUE)
    }, ignoreNULL=TRUE)
    shiny::observeEvent(input$umap_view_ready, table_ready(TRUE), ignoreNULL = TRUE)
    output$libraries_data_table <- rc_render_table({
      shiny::req(table_ready())
      observatory_selector_data_table_shiny(
        libraries_df(),
        table_id = session$ns("libraries_data_table")
      )
    }, server = TRUE)

    libraries_data_table_proxy <- shiny::reactive({
      DT::dataTableProxy("libraries_data_table")
    })

    data_table_selection_val <- shiny::reactiveVal(NULL)

    selected_libraries <- library_selection_server(
      "library_selection",
      plot_selection,
      data_table_selection_val,
      default_selection = shiny::reactive(libraries_df()$Run),
      initial_state = shiny::reactive({
        st <- obs_state()
        if (is.null(st) || is.null(st$selections)) return(NULL)
        st$selections
      })
    )

    filtered_libraries_df <- shiny::reactive({
      libs <- libraries_df()
      plot_sel <- current_plot_selection()
      if (is.null(plot_sel) || length(plot_sel) == 0) {
        return(libs)
      }
      libs[Run %in% plot_sel]
    }) |> shiny::bindEvent(
      libraries_df(),
      current_plot_selection(),
      ignoreNULL = FALSE
    )

    filtered_displayed_libraries_df <- shiny::reactive({
      displayed_libs <- displayed_libraries_df()
      plot_sel <- current_plot_selection()
      if (is.null(plot_sel) || length(plot_sel) == 0) {
        return(displayed_libs)
      }
      displayed_libs[Run %in% plot_sel]
    }) |> shiny::bindEvent(
      displayed_libraries_df(),
      current_plot_selection(),
      ignoreNULL = FALSE
    )

    current_table_filters <- shiny::reactive({
      manual_global <- input$libraries_data_table_manual_search
      manual_columns <- input$libraries_data_table_manual_search_columns
      if (is.null(manual_global) && is.null(manual_columns)) {
        manual_global <- input$libraries_data_table_search
        manual_columns <- input$libraries_data_table_search_columns
      }
      displayed_column_count <- ncol(displayed_libraries_df())
      displayed_columns <- rep("", displayed_column_count)
      if (!is.null(manual_columns)) {
        manual_columns <- as.character(manual_columns)
        max_cols <- min(displayed_column_count, length(manual_columns))
        if (max_cols > 0) {
          displayed_columns[seq_len(max_cols)] <- manual_columns[seq_len(max_cols)]
        }
      }
      list(
        global = observatory_single_search_value(manual_global),
        columns = displayed_columns
      )
    })

    data_table_filtered_df <- shiny::reactive({
      filters <- current_table_filters()
      observatory_apply_dt_filters(
        filtered_displayed_libraries_df(),
        filters$global,
        filters$columns
      )
    })

    data_table_selection <- shiny::reactive({
      filters <- current_table_filters()
      plot_sel <- current_plot_selection()
      has_filters <- nzchar(filters$global) || any(nzchar(filters$columns))
      has_plot_subset <- !is.null(plot_sel) && length(plot_sel) > 0

      if (!has_filters && !has_plot_subset) return(libraries_df()$Run)
      if (!has_filters) return(filtered_libraries_df()$Run)
      data_table_filtered_df()$Run
    })

    # ---- selection groups (phase 3): the current selection = UMAP selection and table filter
    current_selection <- shiny::reactive({
      runs <- tryCatch(data_table_selection(), error = function(e) NULL)
      if (is.null(runs) || observatory_selection_is_all_merged(runs, libraries_df()$Run)) NULL else as.character(runs)
    })
    presets <- NULL   # set below; read only when the reactive runs
    groups_ready <- shiny::reactive(!rc_umap_view_is_pending(input$umap_view_pending, umap_settled()) &&
                                      (is.null(presets) || isTRUE(presets$settled())))
    groups <- rc_selgroups_server("groups", ready = groups_ready,
      known_runs = shiny::reactive(as.character(libraries_df()$Run)),
      organism = shiny::reactive(as.character(BiocGenerics::organism(meta_experiment_df()))),
      selection = current_selection, metadata = libraries_df,
      select_runs = function(runs) current_plot_selection(as.character(runs)),
      after_add = function() current_plot_selection(NULL),
      suggest = function() observatory_selection_hint(
        shiny::isolate(input$umap_view_selection), shiny::isolate(current_plot_selection()),
        shiny::isolate(current_table_filters()), shiny::isolate(groups$state()),
        runs = shiny::isolate(current_selection()), metadata = shiny::isolate(libraries_df()),
        table = shiny::isolate(displayed_libraries_df())))
    # The canvas shows what the server holds: the current selection (table filters change it too) ...
    shiny::observe({
      runs <- current_selection()
      rc_umap_view_set(session, "umap_view", selection = if (is.null(runs)) integer() else match(runs, umap_runs()) - 1L)
    }) |> shiny::bindEvent(current_selection(), input$umap_view_ready, ignoreNULL = FALSE, ignoreInit = TRUE)
    # ... and the groups; the first group switches the colouring to "Selection groups".
    groups_drawn <- 0L
    shiny::observe({
      st <- groups$state()
      rc_umap_view_set(session, "umap_view", groups = rc_selgroups_client(st, umap_runs()),
                       color_by = if (groups_drawn == 0L && length(st$groups)) "__groups")
      groups_drawn <<- length(st$groups)
    }) |> shiny::bindEvent(groups$state(), input$umap_view_ready, ignoreInit = TRUE)

    # B2: colour by gene / library metric / QC grade + axis titles; preset chips + last selection per species
    observatory_colour_by_controller(input, output, session, experiment = meta_experiment_df, umap_runs = umap_runs,
                                     embedding = shiny::reactive(input$umap_embedding %||% "2d"), gene = gene)
    presets <- observatory_presets_controller(input, output, session, libraries_df = libraries_df, experiment = meta_experiment_df,
                                   groups = groups, subset_in = subset_in)

    selected_libraries_snapshot <- shiny::reactive({
      st <- groups$state()
      if (length(st$groups)) {
        # one track per group (Single locus reads the groups as v2$subset)
        ids <- rc_selgroups_ids(st)
        runs <- stats::setNames(lapply(st$groups, function(g) g$runs), ids)
        return(list(index = ids, plot_selections = runs, data_table_selections = runs,
                    labels = stats::setNames(as.list(rc_selgroups_names(st)), ids), active_selection_id = ids[1]))
      }
      observatory_selection_snapshot(
        index = selected_libraries$all_selections$index(),
        plot_selections = selected_libraries$all_selections$plot_selections(),
        data_table_selections = selected_libraries$all_selections$data_table_selections(),
        labels = selected_libraries$all_selections$labels(),
        active_selection_id = selected_libraries$active_selection_id(),
        active_plot_selection = plot_selection(),
        active_data_table_selection = data_table_selection()
      )
    })

    observatory_selector_additional_controller(
      input, output, session,
      observatory = list(
        current_plot_selection = current_plot_selection,
        experiment_name = shiny::reactive(name(meta_experiment_df())),
        observatory_module = observatory_module,
        libraries_df = libraries_df,
        displayed_libraries_df = displayed_libraries_df,
        selected_libraries = selected_libraries,
        libraries_data_table_proxy = libraries_data_table_proxy,
        filtered_libraries_df = filtered_libraries_df,
        filtered_displayed_libraries_df = filtered_displayed_libraries_df,
        current_table_filters = current_table_filters,
        data_table_selection = data_table_selection,
        data_table_selection_val = data_table_selection_val
      )
    )

    # "Clear" of the simple status line also removes the map highlight (the groups are cleared by the builder)
    shiny::observeEvent(input[["subset_builder-clear"]], current_plot_selection(NULL))

    subset_builder <- rc_subset_builder_server(
      "subset_builder", libraries_df,
      organism = shiny::reactive(as.character(BiocGenerics::organism(meta_experiment_df()))),
      selections = shiny::reactive(observatory_named_selections(selected_libraries_snapshot())),
      clusters = clusters, subset_in = subset_in,
      initial_recipe = explorer_recipe_from_hash(shiny::isolate(session$clientData$url_hash)),
      collection_dir = shiny::reactive(rc_collection_dir(meta_experiment_df())), groups = groups
    )

    list(
      dataset = subset_builder$subset,
      level = subset_builder$level,
      meta_experiment_df = meta_experiment_df,
      selected_libraries = selected_libraries$all_selections,
      selected_libraries_snapshot = selected_libraries_snapshot,
      all_library_runs = shiny::reactive(libraries_df()$Run),
      selected_experiment = shiny::reactive(input$dff),
      color_by = shiny::reactive(input$color_by),
      active_selection_id = selected_libraries$active_selection_id,
      groups = groups
    )
  })
}
