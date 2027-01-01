# Selection groups of the Select page (app v2 phase 3).
#
# A selection group is a named, coloured set of Run ids. Groups come from the UMAP (lasso / box / legend
# click), from the table filter, from metadata splits, megabrowser clusters, pasted / uploaded Runs or a
# subset sent back from an analysis level. Together they are the shared library subset (rc_subset,
# R/rc_subset.R) that every level reads: rc_subset groups must be disjoint, so a library in several
# groups counts for the smallest one (same rule as rc_subset_from_selections()).
#
# The state is a plain list handled by pure functions (tested in test_selection_groups.R); the Shiny
# module at the end only wires inputs to them.

#' Colours given to new groups, in order (the eight validated Select colours, then four more; repeated after twelve)
#' @keywords internal
rc_selgroups_palette <- function() c(rc_subset_palette(), "#8c564b", "#17becf", "#bcbd22", "#9e2a8f")

#' Group colours of the state, named by group name (the subset's `colours`)
#' @keywords internal
rc_selgroups_colours <- function(state) {
  if (!length(state$groups)) return(NULL)
  stats::setNames(vapply(state$groups, function(g) g$colour, character(1)), rc_selgroups_names(state))
}

#' Empty selection-group state
#' @return list(groups = list(), next_id = 1L, origin = NULL)
#' @keywords internal
rc_selgroups_empty <- function() list(groups = list(), next_id = 1L, origin = NULL, origin_signature = NULL)

#' @keywords internal
rc_selgroups_clean_runs <- function(runs) {
  runs <- unique(as.character(unlist(runs, use.names = FALSE)))
  runs[!is.na(runs) & nzchar(runs)]
}

#' @keywords internal
rc_selgroups_ids <- function(state) vapply(state$groups, function(g) g$id, character(1))

#' @keywords internal
rc_selgroups_names <- function(state) vapply(state$groups, function(g) g$name, character(1))

#' Name not used by another group ("Group 1", "Kidney (2)", ...)
#' @keywords internal
rc_selgroups_unique_name <- function(state, name, skip_id = NULL) {
  name <- trimws(as.character(name %||% "")[1])
  if (is.na(name) || !nzchar(name)) name <- paste("Group", state$next_id)
  name <- substr(name, 1L, 60L)
  taken <- rc_selgroups_names(state)[rc_selgroups_ids(state) != (skip_id %||% "")]
  candidate <- name; k <- 1L
  while (candidate %in% taken) { k <- k + 1L; candidate <- sprintf("%s (%d)", name, k) }
  candidate
}

#' @keywords internal
rc_selgroups_valid_colour <- function(colour) {
  is.character(colour) && length(colour) == 1L && !is.na(colour) && grepl("^#[0-9A-Fa-f]{6}$", colour)
}

#' Signature of the groups (names, order, runs): tells whether the user changed an imported subset
#' @keywords internal
rc_selgroups_signature <- function(state) {
  digest::digest(lapply(state$groups, function(g) list(g$name, sort(g$runs))), algo = "xxhash64")
}

#' Add a group
#' @param state selection-group state
#' @param runs character, Run ids (duplicates and empty values are dropped; no runs = no change)
#' @param name character or NULL (NULL / "" = "Group <n>"); made unique
#' @param source character, where the group came from ("umap", "table", "metadata", "upload", ...)
#' @param colour hex colour or NULL (next palette colour)
#' @param description character, one short line on how the group was made (context bar tooltip)
#' @return state
#' @keywords internal
rc_selgroups_add <- function(state, runs, name = NULL, source = "umap", colour = NULL, description = NULL) {
  runs <- rc_selgroups_clean_runs(runs)
  if (!length(runs)) return(state)
  id <- paste0("g", state$next_id)
  pal <- rc_selgroups_palette()
  if (!rc_selgroups_valid_colour(colour)) {
    used <- vapply(state$groups, function(g) g$colour, character(1))
    free <- setdiff(pal, used)
    colour <- if (length(free)) free[1] else pal[(state$next_id - 1L) %% length(pal) + 1L]
  }
  state$groups[[length(state$groups) + 1L]] <- list(id = id, name = rc_selgroups_unique_name(state, name),
    colour = tolower(colour), runs = runs, source = as.character(source)[1],
    description = rc_selgroups_description(description, source, length(runs)))
  state$next_id <- state$next_id + 1L
  state
}

#' Short description of a group; default from its source
#' @keywords internal
rc_selgroups_description <- function(description, source, n) {
  description <- trimws(as.character(description %||% "")[1])
  if (!is.na(description) && nzchar(description)) return(substr(description, 1L, 160L))
  labels <- c(umap = "Picked on the UMAP", table = "Table filter", metadata = "Metadata filter", cluster = "Heatmap cluster",
              upload = "Uploaded list", saved = "Saved selection", combined = "Combined groups", manual = "Manual selection")
  source <- as.character(source)[1]
  sprintf("%s (%s libraries when made)", if (source %in% names(labels)) labels[[source]] else "Selection", format(n, big.mark = ","))
}

#' @keywords internal
rc_selgroups_index <- function(state, id) match(as.character(id)[1], rc_selgroups_ids(state))

#' Rename a group (empty name = no change; made unique)
#' @keywords internal
rc_selgroups_rename <- function(state, id, name) {
  i <- rc_selgroups_index(state, id); name <- trimws(as.character(name %||% "")[1])
  if (is.na(i) || is.na(name) || !nzchar(name)) return(state)
  state$groups[[i]]$name <- rc_selgroups_unique_name(state, name, skip_id = state$groups[[i]]$id)
  state
}

#' Recolour a group (invalid colours are ignored)
#' @keywords internal
rc_selgroups_recolour <- function(state, id, colour) {
  i <- rc_selgroups_index(state, id)
  if (is.na(i) || !rc_selgroups_valid_colour(colour)) return(state)
  state$groups[[i]]$colour <- tolower(colour)
  state
}

#' Remove a group
#' @keywords internal
rc_selgroups_remove <- function(state, id) {
  i <- rc_selgroups_index(state, id)
  if (is.na(i)) return(state)
  state$groups[[i]] <- NULL
  state
}

#' Remove all groups (ids keep counting, so a stale client message cannot hit a new group)
#' @keywords internal
rc_selgroups_clear <- function(state) { state$groups <- list(); state$origin <- NULL; state$origin_signature <- NULL; state }

#' Change the libraries of one group with a set of runs
#' @param op "union" (add the runs), "intersect" (keep only the runs), "exclude" (remove the runs) or
#' "replace". A group that would become empty is left unchanged (remove it explicitly).
#' @return state; attr(, "unchanged") is TRUE when nothing was changed
#' @keywords internal
rc_selgroups_update <- function(state, id, runs, op = c("union", "intersect", "exclude", "replace")) {
  op <- match.arg(op)
  i <- rc_selgroups_index(state, id); runs <- rc_selgroups_clean_runs(runs)
  if (is.na(i)) return(structure(state, unchanged = TRUE))
  old <- state$groups[[i]]$runs
  new <- switch(op, union = union(old, runs), intersect = intersect(old, runs), exclude = setdiff(old, runs), replace = runs)
  if (!length(new) || setequal(new, old)) return(structure(state, unchanged = TRUE))
  state$groups[[i]]$runs <- new
  state
}

#' Runs of a set operation over groups
#' @param ids character, group ids in the order chosen; "exclude" = first group minus the others
#' @keywords internal
rc_selgroups_combine_runs <- function(state, ids, op = c("union", "intersect", "exclude")) {
  op <- match.arg(op)
  sets <- lapply(state$groups[stats::na.omit(match(as.character(ids), rc_selgroups_ids(state)))], function(g) g$runs)
  if (!length(sets)) return(character())
  switch(op, union = Reduce(union, sets), intersect = Reduce(intersect, sets),
         exclude = Reduce(setdiff, sets))
}

#' New group from a set operation over existing groups (no change when the result is empty)
#' @keywords internal
rc_selgroups_combine <- function(state, ids, op = c("union", "intersect", "exclude"), name = NULL, keep = TRUE) {
  op <- match.arg(op)
  ids <- intersect(as.character(ids), rc_selgroups_ids(state))
  runs <- rc_selgroups_combine_runs(state, ids, op)
  if (length(ids) < 2L || !length(runs)) return(structure(state, unchanged = TRUE))
  if (is.null(name) || !nzchar(trimws(name))) {
    nm <- rc_selgroups_names(state)[match(ids, rc_selgroups_ids(state))]
    name <- paste(nm, collapse = switch(op, union = " + ", intersect = " & ", exclude = " - "))
  }
  nm <- rc_selgroups_names(state)[match(ids, rc_selgroups_ids(state))]
  description <- paste0(switch(op, union = "In any of: ", intersect = "In all of: ", exclude = paste0(nm[1], " without: ")),
                        paste(if (op == "exclude") nm[-1] else nm, collapse = ", "))
  if (!isTRUE(keep)) for (id in ids) state <- rc_selgroups_remove(state, id)
  rc_selgroups_add(state, runs, name, source = "combined", description = description)
}

#' Keep only runs that exist in the collection; emptied groups are dropped
#' @keywords internal
rc_selgroups_restrict <- function(state, known_runs) {
  known_runs <- as.character(known_runs)
  for (i in rev(seq_along(state$groups))) {
    keep <- intersect(state$groups[[i]]$runs, known_runs)
    if (length(keep)) state$groups[[i]]$runs <- keep else state$groups[[i]] <- NULL
  }
  if (!length(state$groups)) { state$origin <- NULL; state$origin_signature <- NULL }
  state
}

#' Disjoint assignment: a library in several groups counts for the smallest one (ties: the first)
#' @return named list (group id -> runs) in group order; attr(, "shared") = number of libraries that
#' are in more than one group
#' @keywords internal
rc_selgroups_assignment <- function(state) {
  ids <- rc_selgroups_ids(state)
  sizes <- vapply(state$groups, function(g) length(g$runs), integer(1))
  taken <- character(); out <- stats::setNames(vector("list", length(ids)), ids)
  for (i in order(sizes, seq_along(sizes))) {
    out[[i]] <- setdiff(state$groups[[i]]$runs, taken)
    taken <- c(taken, out[[i]])
  }
  structure(out, shared = rc_selgroups_n_shared(state))
}

#' Number of libraries that are in more than one group
#' @keywords internal
rc_selgroups_n_shared <- function(state) {
  all_runs <- unlist(lapply(state$groups, function(g) g$runs), use.names = FALSE)
  length(unique(all_runs[duplicated(all_runs)]))
}

#' The shared subset of the groups
#'
#' NULL without groups (= all libraries). An imported subset is returned unchanged (same hash, source
#' and recipe) until the user edits the groups; afterwards the subset is rebuilt with source "manual".
#' Groups emptied by the disjoint assignment are dropped.
#' @param state selection-group state
#' @param organism character, scientific name
#' @param label character, name of the subset
#' @return rc_subset or NULL
#' @keywords internal
rc_selgroups_to_subset <- function(state, organism, label = NULL) {
  if (!length(state$groups)) return(NULL)
  if (!is.null(state$origin) && identical(state$origin_signature, rc_selgroups_signature(state)) &&
      identical(state$origin$organism, organism)) {
    # same groups as the imported subset: keep it (hash, source, recipe), with the colours shown here
    x <- state$origin
    x$colours <- rc_subset_clean_colours(rc_selgroups_colours(state), names(x$groups))
    return(x)
  }
  a <- rc_selgroups_assignment(state)
  groups <- stats::setNames(unname(a), rc_selgroups_names(state))
  # libraries of each group as made (before the disjoint assignment) and the groups it empties: Tracks and
  # the other levels report "used / selected" runs and name the groups that are not drawn
  selected_sizes <- stats::setNames(vapply(state$groups, function(g) length(g$runs), integer(1)), names(groups))
  emptied <- names(groups)[lengths(groups) == 0L]
  emptied <- stats::setNames(rep("all its libraries are in smaller groups", length(emptied)), emptied)
  groups <- groups[lengths(groups) > 0L]
  if (!length(groups)) return(NULL)
  sources <- unique(vapply(state$groups, function(g) g$source, character(1)))
  source <- if (length(sources) == 1L && sources %in% c("umap", "metadata", "cluster", "upload", "saved")) sources else "manual"
  if (is.null(label) || !nzchar(label)) label <- if (length(groups) == 1L) names(groups) else "Selection groups"
  descriptions <- stats::setNames(lapply(state$groups, function(g) g$description %||% ""), rc_selgroups_names(state))
  rc_subset(groups, organism, source = source, label = label,
            recipe = list(selection_groups = names(groups), group_descriptions = descriptions[names(groups)],
                          selected_sizes = as.list(selected_sizes[names(groups)]),
                          emptied_groups = if (length(emptied)) as.list(emptied)),
            colours = rc_selgroups_colours(state))
}

#' Replace (or extend) the groups with the groups of a subset
#' @param x rc_subset
#' @param state state to extend when `append` is TRUE
#' @param append logical, FALSE replaces all groups and remembers `x` as origin
#' @keywords internal
rc_selgroups_from_subset <- function(x, state = rc_selgroups_empty(), append = FALSE) {
  if (is.null(x)) return(state)
  if (!append) state <- rc_selgroups_clear(state)
  described <- x$recipe$group_descriptions
  whole <- tryCatch(rc_subset_describe(x), error = function(e) NULL)
  # its own colours; groups without one take a free colour of the Select palette (rc_selgroups_add()), so
  # appended groups never repeat a colour already on the page ("Other" / "NA" stay grey). The subset
  # handed to the levels then carries these colours (rc_selgroups_to_subset()), so every page agrees.
  own <- rc_subset_clean_colours(x$colours %||% x$colors, rc_subset_group_names(x))
  for (g in rc_subset_group_names(x)) state <- rc_selgroups_add(state, x$groups[[g]], g, source = x$source %||% "manual",
    colour = if (!is.null(own) && g %in% names(own)) own[[g]] else if (g %in% c("Other", "NA")) "#bbbbbb" else NULL,
    description = if (is.list(described) && !is.null(described[[g]])) described[[g]] else whole)
  if (!append) { state$origin <- x; state$origin_signature <- rc_selgroups_signature(state) }
  state
}

#' Group table for display: name, colour, libraries, libraries counted for it, studies
#' @keywords internal
rc_selgroups_table <- function(state, metadata = NULL, study_col = c("BioProject", "study_accession")) {
  if (!length(state$groups)) return(data.frame(id = character(), name = character(), colour = character(),
    libraries = integer(), counted = integer(), studies = integer(), source = character(), stringsAsFactors = FALSE))
  a <- rc_selgroups_assignment(state)
  study_col <- if (!is.null(metadata)) intersect(study_col, names(metadata)) else character()
  studies <- vapply(state$groups, function(g) {
    if (!length(study_col)) return(NA_integer_)
    s <- as.character(metadata[[study_col[1]]])[match(g$runs, as.character(metadata$Run))]
    length(unique(s[!is.na(s) & nzchar(s)]))
  }, integer(1))
  data.frame(id = rc_selgroups_ids(state), name = rc_selgroups_names(state),
             colour = vapply(state$groups, function(g) g$colour, character(1)),
             libraries = vapply(state$groups, function(g) length(g$runs), integer(1)),
             counted = unname(lengths(a)), studies = studies,
             source = vapply(state$groups, function(g) g$source, character(1)), stringsAsFactors = FALSE)
}

#' Groups as sent to the UMAP renderer: 0-based indices of the disjoint assignment
#' @param all_runs character, Runs in payload order
#' @keywords internal
rc_selgroups_client <- function(state, all_runs) {
  a <- rc_selgroups_assignment(state)
  lapply(seq_along(state$groups), function(i) {
    g <- state$groups[[i]]
    idx <- match(a[[i]], as.character(all_runs)) - 1L
    list(id = g$id, name = g$name, color = g$colour, idx = as.list(idx[!is.na(idx)]))
  })
}

#' Default name of a group made from a selection: the one study / cell line / tissue it covers
#' @keywords internal
rc_selgroups_default_name <- function(runs, metadata, taken = character()) {
  tryCatch(rc_selection_smart_name(runs, metadata, taken), error = function(e) "")
}

#' Metadata columns used for smart selection names, in tie-break order (most specific first)
#' @keywords internal
rc_selection_name_columns <- function() {
  c("CELL_LINE", "Cell_type", "TISSUE", "Organ_system", "Cancer_type", "INHIBITOR")
}

#' Smart, minimal name of a selection of libraries
#'
#' One study (BioProject, else study_accession): all of it -> the study, part of it -> "<study>-sub".
#' Otherwise the shared value (of \code{rc_selection_name_columns()}) whose full library set in
#' \code{metadata} is smallest, i.e. the most informative: "HEK293" when the selection is all HEK293
#' libraries, "HEK293-sub" when it is a part of them (a HEK293 subset is also a kidney subset, but HEK293
#' says more). Empty / generic values ("", NA, "none", "primary", ...) never name a selection.
#' Collisions with \code{taken} get a number: "HEK293-sub2", "HEK293-sub3".
#' Vectorised over the metadata table (one pass per column, no per-library loop).
#' @param runs character, Run ids of the selection
#' @param metadata data.frame with column Run and metadata columns (the libraries of the open collection)
#' @param taken character, names already in use
#' @return character(1), "" when no name can be made (callers fall back to "Lasso k" etc.)
#' @keywords internal
rc_selection_smart_name <- function(runs, metadata, taken = character()) {
  if (!length(runs) || is.null(metadata) || !NROW(metadata) || is.null(metadata[["Run"]])) return("")
  all_runs <- as.character(metadata[["Run"]])
  sel <- all_runs %in% as.character(runs)
  if (!any(sel)) return("")
  generic <- c("", "na", "none", "nan", "null", "unknown", "other", "others", "primary", "wt", "-", "missing", "not applicable")
  shared <- function(column) {
    v <- metadata[[column]]
    if (is.null(v)) return(NULL)
    v <- as.character(v)
    s <- unique(v[sel])
    if (length(s) != 1L || is.na(s) || tolower(trimws(s)) %in% generic) return(NULL)
    list(value = s, total = sum(v == s, na.rm = TRUE))
  }
  n_sel <- sum(sel)
  name <- ""
  study_col <- intersect(c("BioProject", "study_accession"), names(metadata))
  hit <- if (length(study_col)) shared(study_col[1]) else NULL
  if (!is.null(hit)) {
    name <- if (n_sel >= hit$total) hit$value else paste0(hit$value, "-sub")
  } else {
    hits <- Filter(Negate(is.null), lapply(intersect(rc_selection_name_columns(), names(metadata)), shared))
    if (length(hits)) {
      best <- hits[[which.min(vapply(hits, `[[`, numeric(1), "total"))]]   # first = most specific on ties
      name <- if (n_sel >= best$total) best$value else paste0(best$value, "-sub")
    }
  }
  if (!nzchar(name)) return("")
  rc_selection_unique_name(name, taken)
}

#' A group name that is not in use: "HEK293-sub", "HEK293-sub2", ... (at most 56 characters before the number)
#' @param name character(1)
#' @param taken character, names already in use
#' @keywords internal
rc_selection_unique_name <- function(name, taken = character()) {
  name <- substr(name, 1L, 56L)
  taken <- as.character(taken)
  if (!name %in% taken) return(name)
  k <- 2L
  sep <- if (grepl("[0-9]$", name) && grepl(" ", name)) " #" else ""   # "TIS >= 2.96" + 2 must not read 2.962
  while (paste0(name, sep, k) %in% taken) k <- k + 1L
  paste0(name, sep, k)
}

# ---------------------------------------------------------------------------------- Shiny module

#' @keywords internal
rc_selgroups_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::div(class = "rc-selgroups",
    shiny::div(class = "rc-selgroups-new",
      shiny::span(class = "rc-selgroups-current", shiny::textOutput(ns("current"), inline = TRUE)),
      shiny::div(class = "rc-selgroups-name", shiny::textInput(ns("new_name"), NULL, placeholder = "Group name (optional)", width = "190px")),
      shiny::actionButton(ns("add"), "New group", class = "btn-primary btn-sm", icon = shiny::icon("plus"),
                          title = "Make a group from the highlighted libraries (UMAP lasso / box / legend click, or the table filter)")),
    shiny::uiOutput(ns("list")),
    shiny::uiOutput(ns("combine")))
}

#' One row of the group list (plain HTML; the buttons send input$action)
#' @keywords internal
rc_selgroups_row <- function(ns, g, has_selection) {
  act <- function(op, extra = "") sprintf(
    "Shiny.setInputValue('%s', {op: '%s', id: '%s'%s, nonce: Date.now()}, {priority: 'event'});", ns("action"), op, g$id, extra)
  btn <- function(label, op, title, disabled = FALSE) shiny::tags$button(type = "button", label,
    class = "btn btn-outline-secondary btn-sm", title = title, onclick = act(op), disabled = if (disabled) NA else NULL)
  shiny::div(class = "rc-selgroups-row", `data-group` = g$id, title = g$description,
    shiny::tags$input(type = "color", value = g$colour, class = "rc-selgroups-colour", title = "Colour of the group",
                      `aria-label` = paste("Colour of", g$name), onchange = act("recolour", ", value: this.value")),
    shiny::tags$input(type = "text", value = g$name, class = "form-control form-control-sm rc-selgroups-rename",
                      `aria-label` = "Group name", maxlength = 60, onchange = act("rename", ", value: this.value")),
    shiny::span(class = "rc-selgroups-n", sprintf("%s libraries%s", format(g$libraries, big.mark = ","),
      if (!is.na(g$studies)) sprintf(", %d %s", g$studies, if (g$studies == 1L) "study" else "studies") else ""),
      if (g$counted != g$libraries) shiny::tags$small(class = "text-muted", sprintf(" (%s counted here)", format(g$counted, big.mark = ",")))),
    shiny::div(class = "btn-group btn-group-sm",
      btn("Show", "select", "Highlight the libraries of this group on the UMAP and in the table"),
      btn("+", "union", "Add the highlighted libraries to this group", !has_selection),
      btn("\u2229", "intersect", "Keep only libraries of this group that are highlighted", !has_selection),
      btn("\u2212", "exclude", "Remove the highlighted libraries from this group", !has_selection),
      btn("\u00d7", "remove", "Remove this group")))
}

#' Selection-group server
#'
#' @param known_runs reactive character, Runs of the open collection
#' @param organism reactive character
#' @param selection reactive character or NULL: the current selection (UMAP selection and table filter)
#' @param metadata reactive data.frame of the collection's libraries (study counts, default names)
#' @param select_runs function(runs): show these runs as the current selection (UMAP + table)
#' @param after_add function() called after "New group" made a group (the Select page clears the UMAP highlight)
#' @param ready reactive logical: FALSE while the saved groups of this collection are being restored or a highlight is
#' still on its way from the map. "New group" then waits (at most `max_wait` seconds) and is made after the restored groups.
#' @param max_wait numeric(1), seconds
#' @param suggest function(): NULL or list(name, description, source) for a group made from the current
#' selection (e.g. the legend category that was clicked, "Lasso 2", the table filter)
#' @return list(state (reactiveVal), subset (reactive rc_subset or NULL), import(x, append), add(runs, name, source),
#' commit_selection() (group from the current selection when there is no group), target_runs (reactive))
#' @keywords internal
rc_selgroups_server <- function(id, known_runs, organism, selection = shiny::reactive(NULL),
                                metadata = shiny::reactive(NULL), select_runs = function(runs) NULL,
                                suggest = function() NULL, after_add = function() NULL,
                                ready = shiny::reactive(TRUE), max_wait = 15) {
  shiny::moduleServer(id, function(input, output, session) {
    state <- shiny::reactiveVal(rc_selgroups_empty())
    notify <- function(text, type = "message") shiny::showNotification(text, type = type, duration = 3)
    current <- shiny::reactive({
      s <- selection()
      if (is.null(s) || !length(s)) character() else as.character(s)
    })

    add <- function(runs, name = NULL, source = "umap", description = NULL) {
      runs <- intersect(rc_selgroups_clean_runs(runs), known_runs())
      if (!length(runs)) return(invisible(FALSE))
      state(rc_selgroups_add(state(), runs, name, source, description = description))
      invisible(TRUE)
    }
    # group from the highlighted libraries, named after how they were picked unless the user typed a name
    add_current <- function(name = NULL) {
      hint <- tryCatch(suggest(), error = function(e) NULL)
      if (is.null(name) || !nzchar(trimws(name))) name <- hint$name
      add(current(), name, source = hint$source %||% "umap", description = hint$description)
    }
    import <- function(x, append = FALSE) {
      x <- rc_subset_restrict(x, known_runs())
      if (is.null(x)) return(invisible(FALSE))
      state(rc_selgroups_from_subset(x, state(), append = append))
      invisible(TRUE)
    }
    commit_selection <- function() {
      if (length(state()$groups) || !length(current())) return(invisible(FALSE))
      add_current()
    }

    make_group <- function(name) {
      if (!length(current())) return(notify(if (isTRUE(ready()))
        "Highlight libraries first: lasso or box on the UMAP, click a legend entry, or filter the table." else
        "The page is still loading your last selection, so no group was made. Press New group again in a moment.", "warning"))
      if (isTRUE(add_current(name))) after_add()   # the highlight has done its job: show the groups
      shiny::updateTextInput(session, "new_name", value = "")
    }
    waiting <- shiny::reactiveVal(NULL)   # a "New group" click before the page was ready: list(name, until)
    shiny::observeEvent(input$add, {
      if (isTRUE(ready())) return(make_group(input$new_name))
      if (is.null(waiting())) notify("Loading your last selection first. The new group is made as soon as this is done.")
      waiting(list(name = input$new_name, until = waiting()$until %||% (as.numeric(Sys.time()) + max_wait)))
    })
    shiny::observe({
      w <- waiting()
      if (is.null(w)) return()
      left <- w$until - as.numeric(Sys.time())
      if (!isTRUE(ready()) && left > 0) return(shiny::invalidateLater(1000 * min(left + 0.05, 1), session))
      waiting(NULL)
      shiny::isolate(make_group(w$name))
    })
    shiny::observeEvent(input$clear, state(rc_selgroups_clear(state())))
    shiny::observeEvent(input$action, {
      a <- input$action; st <- state()
      if (is.null(a$op) || is.na(rc_selgroups_index(st, a$id))) return()   # stale button of a removed group
      new <- switch(a$op,
        rename = rc_selgroups_rename(st, a$id, a$value),
        recolour = rc_selgroups_recolour(st, a$id, a$value),
        remove = rc_selgroups_remove(st, a$id),
        union = , intersect = , exclude = rc_selgroups_update(st, a$id, current(), a$op),
        select = { select_runs(st$groups[[rc_selgroups_index(st, a$id)]]$runs); st },
        st)
      if (a$op %in% c("union", "intersect", "exclude") && isTRUE(attr(new, "unchanged"))) {
        notify(if (!length(current())) "No libraries are highlighted." else
          if (a$op == "intersect") "No library of this group is highlighted: the group was left unchanged." else "The group did not change.", "warning")
      }
      attr(new, "unchanged") <- NULL
      state(new)
    })
    shiny::observeEvent(input$combine_go, {
      new <- rc_selgroups_combine(state(), input$combine_ids, input$combine_op %||% "union", keep = !isTRUE(input$combine_replace))
      if (isTRUE(attr(new, "unchanged"))) return(notify("Choose at least two groups; the result must contain libraries.", "warning"))
      attr(new, "unchanged") <- NULL
      state(new)
    })
    # A group belongs to one collection: drop runs (and groups) the open collection does not have.
    shiny::observeEvent(known_runs(), {
      new <- rc_selgroups_restrict(state(), known_runs())
      if (identical(new, state())) return()
      lost <- length(state()$groups) - length(new$groups)
      if (lost > 0L) notify(sprintf("%d %s of the previous species removed.", lost, if (lost == 1L) "group" else "groups"))
      state(new)
    }, ignoreNULL = FALSE)

    output$current <- shiny::renderText({
      n <- length(current())
      if (n) sprintf("%s libraries highlighted", format(n, big.mark = ",")) else
        if (isTRUE(ready())) "Nothing highlighted" else "Loading your last selection ..."
    })
    output$list <- shiny::renderUI({
      st <- state()
      if (!length(st$groups)) return(shiny::tags$p(class = "text-muted rc-selgroups-empty",
        "No groups yet: every page uses all libraries as one group. Use a template or filter (\"Make groups\"), or highlight libraries on the map (lasso, box, legend click) or with the table filter and press \"New group\"."))
      tab <- rc_selgroups_table(st, metadata())
      shared <- rc_selgroups_n_shared(st)
      shiny::tagList(
        lapply(seq_len(nrow(tab)), function(i) rc_selgroups_row(session$ns,
          c(as.list(tab[i, ]), list(description = st$groups[[i]]$description)), length(current()) > 0L)),
        shiny::div(class = "rc-selgroups-foot", shiny::actionButton(session$ns("clear"), "Clear selection", class = "btn-outline-danger btn-sm",
                                                                   title = "Remove all groups: every page uses all libraries again")),
        if (shared) shiny::tags$small(class = "text-muted", sprintf(
          "%s %s in more than one group and counted for the smallest of them (analysis groups are disjoint).",
          format(shared, big.mark = ","), if (shared == 1L) "library is" else "libraries are")),
        if (any(!is.na(tab$studies) & tab$studies == 1L) && nrow(tab) > 1L) shiny::tags$small(class = "text-muted d-block",
          "A group from a single study cannot separate biology from study effects."))
    })
    output$combine <- shiny::renderUI({
      st <- state()
      if (length(st$groups) < 2L) return(NULL)
      ns <- session$ns
      shiny::div(class = "rc-selgroups-combine",
        shiny::tags$small("Combine groups:"),
        shiny::selectizeInput(ns("combine_ids"), NULL, choices = stats::setNames(rc_selgroups_ids(st), rc_selgroups_names(st)),
                              multiple = TRUE, width = "260px", options = list(placeholder = "two or more groups")),
        shiny::selectInput(ns("combine_op"), NULL, width = "210px", selectize = FALSE,
                           c("Union (in any)" = "union", "Intersection (in all)" = "intersect", "First minus the others" = "exclude")),
        shiny::checkboxInput(ns("combine_replace"), "replace them", value = FALSE),
        shiny::actionButton(ns("combine_go"), "Create group", class = "btn-outline-secondary btn-sm"))
    })

    subset <- shiny::reactive(rc_selgroups_to_subset(state(), organism()))
    list(state = state, subset = subset, import = import, add = add, commit_selection = commit_selection,
         clear = function() state(rc_selgroups_clear(state())),
         # what an analysis level would get now: the groups, else the current selection, else everything
         target_runs = shiny::reactive({
           if (length(state()$groups)) return(unique(unlist(lapply(state()$groups, function(g) g$runs), use.names = FALSE)))
           if (length(current())) current() else as.character(known_runs())
         }))
  })
}
