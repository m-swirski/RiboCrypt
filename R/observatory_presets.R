# Select page (app v2 phase 3): preset selections (features spec 11) and "remember the last selection per
# species" (ideas S7).
#
# Presets: inst/presets/<organism>.csv (id, label, description, filters, split, paired, min_libs), one row per
# chip. `filters` is JSON: {"COLUMN": ["value", ...]} or {"COLUMN": {"min_studies": k, "top": n}} (values with at
# least k studies, the n largest by studies). Only harmonised fields are allowed (rc_presets_fields()); CONDITION is
# free text per study and never used. Species without a file get generic presets built from their metadata.
# A click makes named groups through rc_subset_from_metadata(), the API of the metadata filter.
#
# Last selection: the groups are written to the browser's localStorage per collection
# (inst/js/umap_selection_restore.js) and offered back on the next visit, unless a selection came with the URL.

#' Fields a preset may filter or split by ("QC_GRADE" = grade of the QC page, joined by Run)
#' @keywords internal
rc_presets_fields <- function() c("INHIBITOR", "TISSUE", "CELL_LINE", "FRACTION", "QC_GRADE")

#' Preset file of an organism ("" when none is shipped)
#' @param organism scientific name, e.g. "Homo sapiens"
#' @keywords internal
rc_presets_file <- function(organism, dir = system.file("presets", package = "RiboCrypt")) {
  organism <- as.character(organism %||% "")[1]
  if (is.na(organism) || !nzchar(organism) || !nzchar(dir)) return("")
  f <- file.path(dir, paste0(gsub("[^a-z0-9]+", "_", tolower(trimws(organism))), ".csv"))
  if (file.exists(f)) f else ""
}

#' Generic presets for species without a file
#' @keywords internal
rc_presets_generic <- function() {
  x <- list(
    c("tissues", "Tissues with >= 3 studies", "One group per tissue that at least 3 studies profiled (the 8 tissues with most studies).",
      '{"TISSUE":{"min_studies":3,"top":8}}', "TISSUE"),
    c("cell_lines", "Cell lines with >= 3 studies", "One group per cell line or strain that at least 3 studies profiled (the 8 with most studies).",
      '{"CELL_LINE":{"min_studies":3,"top":8}}', "CELL_LINE"),
    c("inhibitors", "Inhibitors with >= 2 studies", "One group per translation inhibitor (or flash-freezing) used by at least 2 studies.",
      '{"INHIBITOR":{"min_studies":2,"top":8}}', "INHIBITOR"),
    c("grade_a", "QC grade A only", "Libraries with QC grade A (strong periodicity, start-codon peak and depth; rules on the QC page).",
      '{"QC_GRADE":["A"]}', ""),
    c("grade_ab", "QC grade A or B", "Libraries with QC grade A or B, one group per grade.", '{"QC_GRADE":["A","B"]}', "QC_GRADE"))
  x <- as.data.frame(do.call(rbind, x), stringsAsFactors = FALSE)
  names(x) <- c("id", "label", "description", "filters", "split")
  x$paired <- FALSE; x$min_libs <- 1L
  x
}

#' Read and validate a preset table
#' @param file csv path
#' @return data.frame(id, label, description, filters (JSON text), split, paired, min_libs); stops on an invalid file
#' @keywords internal
rc_presets_read <- function(file) {
  x <- utils::read.csv(file, stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character", na.strings = character())
  rc_presets_validate(x)
}

#' @keywords internal
rc_presets_validate <- function(x) {
  need <- c("id", "label", "description", "filters", "split")
  if (!all(need %in% names(x))) stop("A preset table needs the columns ", paste(need, collapse = ", "))
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (!"paired" %in% names(x)) x$paired <- FALSE
  if (!"min_libs" %in% names(x)) x$min_libs <- 1L
  x$paired <- toupper(trimws(as.character(x$paired))) %in% c("TRUE", "T", "1", "YES")
  x$min_libs <- suppressWarnings(as.integer(x$min_libs)); x$min_libs[is.na(x$min_libs) | x$min_libs < 1L] <- 1L
  x$split[is.na(x$split)] <- ""; x$split <- trimws(x$split)
  if (anyNA(x$id) || any(!nzchar(x$id)) || anyDuplicated(x$id)) stop("Preset ids must be unique and not empty")
  if (any(!nzchar(trimws(x$label))) || any(nchar(x$label) > 60L)) stop("Preset labels must have 1 to 60 characters")
  for (i in seq_len(nrow(x))) {
    f <- rc_presets_filters(x$filters[i])
    used <- c(names(f), if (nzchar(x$split[i])) x$split[i])
    bad <- setdiff(used, rc_presets_fields())
    if (length(bad)) stop("Preset '", x$id[i], "' uses a field that is not harmonised: ", paste(bad, collapse = ", "))
    if (!length(f)) stop("Preset '", x$id[i], "' has no filter")
    if (x$paired[i] && !nzchar(x$split[i])) stop("Preset '", x$id[i], "': paired needs a split")
  }
  x[, c(need, "paired", "min_libs")]
}

#' Filters of a preset: named list; an element is a character vector or list(min_studies, top)
#' @keywords internal
rc_presets_filters <- function(json) {
  f <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  if (!is.list(f) || is.null(names(f)) || any(!nzchar(names(f)))) stop("Preset filters must be a JSON object")
  lapply(f, function(v) {
    if (is.list(v) && !is.null(names(v))) {
      if (!all(names(v) %in% c("min_studies", "top"))) stop("Unknown filter rule: ", paste(names(v), collapse = ", "))
      list(min_studies = as.integer(v$min_studies %||% 1L), top = as.integer(v$top %||% 1000L))
    } else as.character(unlist(v, use.names = FALSE))
  })
}

#' Presets of an organism: its file, else the generic ones
#' @keywords internal
rc_presets_for <- function(organism) {
  f <- rc_presets_file(organism)
  if (nzchar(f)) rc_presets_read(f) else rc_presets_validate(rc_presets_generic())
}

#' Study column of a metadata table
#' @keywords internal
rc_presets_study_column <- function(metadata) intersect(c("BioProject", "study_accession"), names(metadata))[1]

#' Metadata as used by the presets: adds QC_GRADE when grades are given
#' @param grades NULL or data.frame(Run, grade)
#' @keywords internal
rc_presets_metadata <- function(metadata, grades = NULL) {
  metadata <- as.data.frame(metadata, stringsAsFactors = FALSE, check.names = FALSE)
  if (!is.null(grades) && all(c("Run", "grade") %in% names(grades)))
    metadata$QC_GRADE <- as.character(grades$grade)[match(as.character(metadata$Run), as.character(grades$Run))]
  metadata
}

#' Values of a column that satisfy a rule (min_studies, top), most studies first
#' @keywords internal
rc_presets_rule_values <- function(metadata, column, rule) {
  study <- rc_presets_study_column(metadata)
  v <- trimws(as.character(metadata[[column]]))
  ok <- !is.na(v) & nzchar(v) & v != "NA"
  if (!any(ok)) return(character())
  n_studies <- if (is.na(study)) table(v[ok]) else vapply(split(as.character(metadata[[study]])[ok], v[ok]), function(s) length(unique(s)), integer(1))
  n_libs <- table(v[ok])[names(n_studies)]
  keep <- names(n_studies)[n_studies >= rule$min_studies]
  keep <- keep[order(-as.integer(n_studies[keep]), -as.integer(n_libs[keep]), keep)]
  utils::head(keep, rule$top)
}

#' Subset a preset selects
#' @param preset one row of a preset table
#' @param metadata data.frame from rc_presets_metadata()
#' @param organism scientific name
#' @return rc_subset (source "metadata", group descriptions in the recipe) or NULL when nothing is selected or a
#' field is missing
#' @keywords internal
rc_presets_subset <- function(preset, metadata, organism) {
  filters <- rc_presets_filters(preset$filters)
  split <- if (nzchar(preset$split)) preset$split else NULL
  if (!all(c(names(filters), split) %in% names(metadata)) || !"Run" %in% names(metadata)) return(NULL)
  for (column in names(filters)) if (is.list(filters[[column]])) filters[[column]] <- rc_presets_rule_values(metadata, column, filters[[column]])
  if (any(lengths(filters) == 0L)) return(NULL)
  x <- tryCatch(rc_subset_from_metadata(metadata, organism, filters, split, min_libs = preset$min_libs,
                                        label = preset$label, classes = "raw"), error = function(e) NULL)
  if (is.null(x)) return(NULL)
  groups <- x$groups[rc_subset_group_names(x)]
  if (!is.null(split)) {
    groups <- groups[setdiff(names(groups), c("Other", "Unspecified"))]
    # keep the order of the filter values (a preset names its groups in a meaningful order)
    groups <- groups[c(intersect(filters[[split]], names(groups)), setdiff(names(groups), filters[[split]]))]
  }
  if (isTRUE(preset$paired)) {
    study_col <- rc_presets_study_column(metadata)
    if (is.na(study_col) || length(groups) < 2L) return(NULL)
    study <- as.character(metadata[[study_col]]); names(study) <- as.character(metadata$Run)
    both <- Reduce(intersect, lapply(groups, function(r) unique(study[r])))
    both <- both[!is.na(both) & nzchar(both)]
    groups <- lapply(groups, function(r) r[study[r] %in% both])
    if (!length(both) || any(lengths(groups) == 0L)) return(NULL)
  }
  groups <- groups[lengths(groups) > 0L]
  if (!length(groups) || (!is.null(split) && isTRUE(preset$paired) && length(groups) < 2L)) return(NULL)
  described <- lapply(stats::setNames(names(groups), names(groups)), function(g)
    substr(paste0("Preset \"", preset$label, "\"", if (!is.null(split)) paste0(": ", split, " = ", g) else "",
                  if (isTRUE(preset$paired)) "; only studies that have every group" else ""), 1L, 160L))
  rc_subset(groups, organism, source = "metadata", label = preset$label,
            recipe = list(preset = preset$id, filters = filters, split = split, paired = isTRUE(preset$paired),
                          group_descriptions = described))
}

#' Presets with their live counts; presets that select nothing are dropped
#' @return data.frame(id, label, description, libraries, studies, groups) (zero rows when nothing applies)
#' @keywords internal
rc_presets_counts <- function(presets, metadata, organism) {
  study_col <- rc_presets_study_column(metadata)
  rows <- lapply(seq_len(nrow(presets)), function(i) {
    x <- rc_presets_subset(presets[i, ], metadata, organism)
    if (is.null(x)) return(NULL)
    runs <- rc_subset_runs(x)
    s <- if (is.na(study_col)) NA_character_ else as.character(metadata[[study_col]])[match(runs, as.character(metadata$Run))]
    data.frame(id = presets$id[i], label = presets$label[i], description = presets$description[i], libraries = length(runs),
               studies = if (is.na(study_col)) NA_integer_ else length(unique(s[!is.na(s) & nzchar(s)])), groups = length(x$groups),
               stringsAsFactors = FALSE)
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (!length(rows)) return(data.frame(id = character(), label = character(), description = character(), libraries = integer(),
                                       studies = integer(), groups = integer(), stringsAsFactors = FALSE))
  do.call(rbind, rows)
}

# ------------------------------------------------------------------------- last selection per species

#' Selection groups as JSON for the browser's localStorage
#' @param state selection-group state (R/selection_groups.R)
#' @return character(1) or NULL (no groups, or larger than `max_chars`)
#' @keywords internal
rc_select_restore_json <- function(state, organism, collection, max_chars = 1e6) {
  if (!length(state$groups)) return(NULL)
  # auto_unbox turns a one-library group into a string: write the runs as arrays explicitly
  json <- as.character(jsonlite::toJSON(list(v = jsonlite::unbox(1L), organism = jsonlite::unbox(as.character(organism)[1]),
    collection = jsonlite::unbox(as.character(collection)[1]),
    groups = lapply(state$groups, function(g) list(name = jsonlite::unbox(g$name), colour = jsonlite::unbox(g$colour),
      description = jsonlite::unbox(as.character(g$description %||% "")), runs = as.character(g$runs))))))
  if (nchar(json) > max_chars) NULL else json
}

#' Selection-group state from a stored selection
#' @param json character(1) written by rc_select_restore_json()
#' @param organism,collection of the open collection; a selection of another one is refused
#' @param known_runs character, libraries of the open collection (others are dropped)
#' @return state or NULL (nothing usable)
#' @keywords internal
rc_select_restore_state <- function(json, organism, collection, known_runs) {
  if (!is.character(json) || length(json) != 1L || is.na(json) || !nzchar(json) || nchar(json) > 2e6) return(NULL)
  l <- tryCatch(jsonlite::fromJSON(json, simplifyVector = FALSE), error = function(e) NULL)
  if (!is.list(l) || !identical(as.integer(l$v %||% 0L), 1L) || !identical(as.character(l$organism), as.character(organism)[1]) ||
      !identical(as.character(l$collection), as.character(collection)[1]) || !is.list(l$groups)) return(NULL)
  state <- rc_selgroups_empty()
  for (g in l$groups) {
    runs <- intersect(as.character(unlist(g$runs, use.names = FALSE)), as.character(known_runs))
    name <- as.character(g$name %||% "")[1]
    if (!length(runs) || is.na(name)) next
    state <- rc_selgroups_add(state, runs, substr(name, 1L, 60L), source = "saved", colour = as.character(g$colour %||% NA)[1],
                              description = as.character(g$description %||% "")[1])
  }
  if (length(state$groups)) state else NULL
}

#' URL parameters that keep the stored selection from being restored: any selection or view setting (Håkon
#' 2026-12-13, rc_link_state_keys(); the same list is in inst/js/umap_selection_restore.js; a test compares them)
#' @keywords internal
rc_select_restore_url_keys <- function() rc_link_state_keys()

#' Does the URL carry a selection or a view setting? (share links, Observatory URLs, explorer recipes)
#' @param query named list (parsed query string); `hash` character(1) URL hash
#' @keywords internal
rc_select_restore_url_has_selection <- function(query = list(), hash = "") rc_link_query_has_state(query, hash)

#' May the stored selection be restored now?
#'
#' Never over groups that exist, never when the selection came with the URL (first collection of the session) and
#' never when a page sent a selection for this species (`subset_in`).
#' @param n_groups integer, groups that exist now
#' @param url_selection logical, the URL of this session carries a selection
#' @param first logical, this is the first collection opened in the session
#' @param sent_organism organism of the selection a page sent to Select (NULL = none)
#' @param organism,collection organism and collection being opened
#' @param url_collection collection named by the start URL (`collection=`), or NULL
#' @keywords internal
rc_select_restore_allowed <- function(n_groups, url_selection = FALSE, first = TRUE, sent_organism = NULL, organism = NULL,
                                      collection = NULL, url_collection = NULL) {
  if (isTRUE(n_groups > 0L)) return(FALSE)
  if (isTRUE(url_selection) && isTRUE(first)) return(FALSE)
  # the link's own collection, also when another collection was answered first (default collection of the page)
  if (isTRUE(url_selection) && !is.null(url_collection) && identical(as.character(collection)[1], as.character(url_collection)[1])) return(FALSE)
  if (!is.null(sent_organism) && identical(as.character(sent_organism)[1], as.character(organism)[1])) return(FALSE)
  TRUE
}

# ------------------------------------------------------------------------------------- UI + server

#' @keywords internal
rc_select_restore_dependency <- function() {
  htmltools::htmlDependency("rc-select-restore", as.character(utils::packageVersion("RiboCrypt")),
    src = c(file = system.file("js", package = "RiboCrypt")), script = "umap_selection_restore.js",
    stylesheet = "umap_selection_restore.css", all_files = FALSE)
}

#' Preset chips and the "restored" notice (above the Selection panel), static
#' @param ns namespace function of the selector module
#' @keywords internal
observatory_presets_ui <- function(ns, part = c("all", "notice", "templates", "default")) {
  part <- match.arg(part)
  switch(part,
    all = shiny::tagList(rc_select_restore_dependency(), shiny::uiOutput(ns("restore_notice")), shiny::uiOutput(ns("presets"))),
    notice = shiny::tagList(rc_select_restore_dependency(), shiny::uiOutput(ns("restore_notice"))),
    templates = shiny::uiOutput(ns("presets")),
    default = shiny::uiOutput(ns("preset_default")))
}

#' The one template shown on the default Select view (the others: Advanced > Templates)
#'
#' "QC grade A only" exists for every species (species files and the generic set) and makes one group; a species
#' whose grade A template selects nothing gets its first template.
#' @param counted data.frame of rc_presets_counts() (templates that select libraries)
#' @return template id, or NULL without templates
#' @keywords internal
rc_presets_default_id <- function(counted) {
  if (is.null(counted) || !nrow(counted)) return(NULL)
  if ("grade_a" %in% counted$id) "grade_a" else counted$id[1]
}

#' One preset chip
#' @keywords internal
rc_presets_chip <- function(input_id, row) {
  counts <- sprintf("%s libraries · %s %s", format(row$libraries, big.mark = ","), format(row$studies, big.mark = ","),
                    if (identical(row$studies, 1L)) "study" else "studies")
  shiny::tags$button(type = "button", class = "rc-preset-chip", `data-preset` = row$id,
    title = paste0(row$description, if (row$groups > 1L) sprintf(" Makes %d groups.", row$groups) else " Makes one group.",
                   " Replaces the current groups."),
    onclick = sprintf("Shiny.setInputValue('%s', {id: this.dataset.preset, nonce: Date.now()}, {priority: 'event'});", input_id),
    shiny::span(class = "rc-preset-label", row$label), shiny::span(class = "rc-preset-count", counts))
}

#' Server of the preset chips and of the last-selection memory
#'
#' @param input,output,session of the selector module
#' @param libraries_df reactive data.table of the collection's libraries
#' @param experiment reactive ORFik collection experiment
#' @param groups rc_selgroups_server() of the Select page
#' @param subset_in reactive rc_subset or NULL a page sent to Select
#' @param grades function(experiment) -> data.frame(Run, grade) or NULL (default: the QC table of the collection)
#' @param grade_delay seconds before the grades are read (the UMAP and the first chips come first)
#' @keywords internal
observatory_presets_controller <- function(input, output, session, libraries_df, experiment, groups,
                                           subset_in = shiny::reactive(NULL),
                                           grades = function(df) qc_collection_data(df)$table[, c("Run", "grade"), with = FALSE],
                                           grade_delay = 1.5) {
  organism <- shiny::reactive(as.character(BiocGenerics::organism(experiment())))
  collection <- shiny::reactive(ORFik::name(experiment()))
  # QC grades are read a moment after the page shows (first read of a process takes seconds; cached afterwards)
  grade_table <- shiny::reactiveVal(NULL); grade_due <- shiny::reactiveVal(NULL)
  shiny::observeEvent(collection(), { grade_table(NULL); grade_due(Sys.time() + grade_delay) })
  # ... after the page SHOWS: the Select page is also built in the background (prewarm, ~1 s after every session
  # start), and its first grade read (~2 s, 5 CPU-s of multi-threaded reads per process) then landed on whatever
  # the user did first, e.g. a showcase card's heatmap (speed 2026-12-02)
  root_input <- tryCatch(session$rootScope()$input, error = function(e) NULL)
  shown <- FALSE
  visible <- function() is.null(root_input) || is.null(root_input$navbarID) || identical(root_input$navbarID, "Observatory")
  shiny::observe({
    due <- grade_due()
    if (is.null(due)) return()
    if (!visible()) { shown <<- FALSE; return() }  # re-runs when the tab changes (navbarID dependency)
    if (!shown) { shown <<- TRUE; if (Sys.time() >= due) { due <- Sys.time() + grade_delay; shiny::isolate(grade_due(due)) } }
    if (Sys.time() < due) return(shiny::invalidateLater(250, session))
    df <- shiny::isolate(experiment())
    grade_table(tryCatch(as.data.frame(grades(df)), error = function(e) NULL))
    grade_due(NULL)
  })
  preset_metadata <- shiny::reactive(rc_presets_metadata(libraries_df(), grade_table()))
  presets <- shiny::reactive(tryCatch(rc_presets_for(organism()), error = function(e) NULL))
  counted <- shiny::reactive({
    p <- presets()
    if (is.null(p) || !nrow(p)) return(NULL)
    rc_presets_counts(p, preset_metadata(), organism())
  })
  output$presets <- shiny::renderUI({
    tab <- counted()
    if (is.null(tab) || !nrow(tab)) return(NULL)
    shiny::div(class = "rc-presets", `aria-label` = "Templates",
      shiny::tags$small(class = "rc-presets-title", "Start from a template (replaces the groups)"),
      shiny::div(class = "rc-presets-chips", lapply(seq_len(nrow(tab)), function(i) rc_presets_chip(session$ns("preset_click"), tab[i, ]))))
  })
  # default view: one template; all of them are in Advanced > Templates
  output$preset_default <- shiny::renderUI({
    tab <- counted(); id <- rc_presets_default_id(tab)
    if (is.null(id)) return(NULL)
    shiny::div(class = "rc-presets rc-presets-one", `aria-label` = "Shortcut",
      shiny::tags$small(class = "rc-presets-title", "Shortcut"),
      shiny::div(class = "rc-presets-chips", rc_presets_chip(session$ns("preset_click"), tab[tab$id == id, ])))
  })
  shiny::observeEvent(input$preset_click, {
    p <- presets(); id <- as.character(input$preset_click$id %||% "")[1]
    row <- p[p$id == id, , drop = FALSE]
    if (nrow(row) != 1L) return()
    x <- rc_presets_subset(row, preset_metadata(), organism())
    if (is.null(x)) return(shiny::showNotification("This preset selects no library of this species.", type = "warning", duration = 3))
    groups$import(x)
    notice(NULL)
  }, ignoreNULL = TRUE)

  # ---- last selection per species (browser localStorage)
  notice <- shiny::reactiveVal(NULL)
  armed <- shiny::reactiveVal(NULL)     # collection whose groups are written to the browser
  asked <- character()                  # collections asked for in this session
  url_query <- session$userData$rc_url_query %||% shiny::isolate(shiny::getQueryString(session))  # the start URL
  url_selection <- rc_select_restore_url_has_selection(url_query, shiny::isolate(session$clientData$url_hash))
  url_collection <- if (is.character(url_query$collection) && length(url_query$collection) == 1L) url_query$collection
  message_restore <- function(...) session$sendCustomMessage("rcSelectRestore", list(...))
  restored <- NULL                       # the state the restore notice describes
  shiny::observeEvent(libraries_df(), {
    name <- collection()
    if (identical(armed(), name)) return()
    if (name %in% asked) return(armed(name))   # a species seen before in this session: keep what is on screen
    armed(NULL)
    message_restore(op = "query", input = session$ns("restore_reply"), collection = name)
  })
  shiny::observeEvent(input$restore_reply, {
    r <- input$restore_reply; name <- collection()
    if (!identical(as.character(r$collection %||% "")[1], name) || name %in% asked) return()
    first <- !length(asked); asked <<- c(asked, name)
    sent <- tryCatch(subset_in(), error = function(e) NULL)
    # the client saw the URL the page was opened with; the server sees it only if the app has not rewritten it yet
    if (rc_select_restore_allowed(length(groups$state()$groups), url_selection || isTRUE(r$url_selection), first, sent$organism, organism(),
                                  collection = name, url_collection = url_collection)) {
      st <- rc_select_restore_state(r$json, organism(), name, as.character(libraries_df()$Run))
      if (!is.null(st)) {
        groups$state(st)
        restored <<- st
        n <- length(unique(unlist(lapply(st$groups, function(g) g$runs), use.names = FALSE)))
        notice(sprintf("Restored your last selection: %d %s, %s libraries.", length(st$groups),
                       if (length(st$groups) == 1L) "group" else "groups", format(n, big.mark = ",")))
      }
    }
    armed(name)
  }, ignoreNULL = TRUE)
  shiny::observeEvent(groups$state(), {
    name <- collection()
    if (!identical(armed(), name)) return()
    json <- rc_select_restore_json(groups$state(), organism(), name)
    if (is.null(json)) message_restore(op = "forget", collection = name) else message_restore(op = "save", collection = name, json = json)
    # QA round 2, 07: the restore notice describes the restored groups only; any other selection replaces it
    if (!length(groups$state()$groups) || !identical(groups$state(), restored)) notice(NULL)
  }, ignoreInit = TRUE)
  output$restore_notice <- shiny::renderUI({
    text <- notice()
    if (is.null(text)) return(NULL)
    shiny::div(class = "rc-restore-notice", role = "status",
      shiny::span(text),
      shiny::actionLink(session$ns("restore_undo"), "Start empty", title = "Remove the restored groups"),
      shiny::tags$button(type = "button", class = "btn-close rc-restore-close", `aria-label` = "Dismiss",
        onclick = sprintf("Shiny.setInputValue('%s', Date.now(), {priority: 'event'});", session$ns("restore_dismiss"))))
  })
  shiny::observeEvent(input$restore_dismiss, notice(NULL))
  shiny::observeEvent(input$restore_undo, { groups$clear(); notice(NULL) })
  # settled: the browser has answered for the open collection (its groups were restored, or there was nothing to restore)
  list(presets = counted, notice = notice, armed = armed,
       settled = shiny::reactive({ a <- armed(); !is.null(a) && identical(a, collection()) }))
}
