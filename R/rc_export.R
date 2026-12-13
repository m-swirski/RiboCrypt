# Export with provenance (phase 3, design_features/SPECS.md item 6): one "Export" menu per page
# that gives the figure (PNG / SVG), the plotted data (CSV with "# " provenance lines), the
# selection (Run, group) and a methods text that says exactly what the figure is: collection,
# n libraries / n studies, selection, normalisation, app version + commit, date and a share link.
# Nothing is invented: every part comes from the provenance list the page hands over.
#
# RECIPE (3 lines) to add the menu to a page module:
#   UI:      rc_export_ui(ns("export"))                       # next to "Copy link"; figure = FALSE without a plot
#   server:  rc_export_server("export", plot_id = session$ns("plot"), data = reactive(<plotted data.table>),
#              provenance = reactive(rc_export_provenance(page = "Meta-loci", sentence = "<what is plotted, units,
#                normalisation>", collection = collection(), subset = subset(), metadata = metadata,
#                request = <rc_view_request of the view or NULL>)))
# `plot_id` is the full (namespaced) id of the plotlyOutput; NULL exports the first plotly graph of
# the active tab. Private pages pass restricted = TRUE to rc_export_provenance(): the methods text
# then says "restricted data" and no R snippet is shown.

#' App version and source commit ("1.15.7", "abc1234" or NA)
#' @return list(version, commit)
#' @keywords internal
rc_app_version <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    version <- tryCatch(as.character(utils::packageVersion("RiboCrypt")), error = function(e) NA_character_)
    desc <- tryCatch(utils::packageDescription("RiboCrypt"), error = function(e) NULL)
    commit <- NA_character_
    for (f in c("RemoteSha", "GithubSHA1")) if (is.list(desc) && is.character(desc[[f]]) && nzchar(desc[[f]])) commit <- desc[[f]]
    if (is.na(commit)) {
      # development checkout (devtools::load_all): the package directory is a git work tree
      dir <- tryCatch(find.package("RiboCrypt"), error = function(e) "")
      if (nzchar(dir) && (file.exists(file.path(dir, ".git")) || dir.exists(file.path(dir, ".git")))) {
        out <- tryCatch(suppressWarnings(system2("git", c("-C", shQuote(dir), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE)),
                        error = function(e) character())
        if (length(out) == 1L && grepl("^[0-9a-f]{40}$", out)) commit <- out
      }
    }
    cache <<- list(version = version, commit = if (is.na(commit)) NA_character_ else substr(commit, 1L, 7L))
    cache
  }
})

#' Provenance of a figure / table
#'
#' @param page character, page name ("Atlas in numbers")
#' @param sentence character, the page-specific sentence: what is plotted, units, normalisation
#' @param collection ORFik experiment, collection name or NULL
#' @param organism character or NULL (default: the collection's or the subset's organism)
#' @param subset rc_subset or NULL (NULL = all libraries)
#' @param metadata sample metadata (counts studies) or NULL
#' @param request rc_view_request that reopens the view, or NULL
#' @param normalisation character or NULL (e.g. "CPM (gene-level mRNA total)")
#' @param n_libraries,n_studies integer or NULL: override the counts (pages that plot a table of
#' their own, e.g. the atlas census)
#' @param restricted logical, private data: no R snippet, the text says "restricted data"
#' @param r_call character or NULL, page-specific ORFik call appended to the R snippet
#' @return list
#' @keywords internal
rc_export_provenance <- function(page, sentence = "", collection = NULL, organism = NULL, subset = NULL,
                                 metadata = NULL, request = NULL, normalisation = NULL,
                                 n_libraries = NULL, n_studies = NULL, restricted = FALSE, r_call = NULL, extra = NULL) {
  col_name <- if (is.null(collection)) NULL else if (is.character(collection)) collection[1] else
    tryCatch(ORFik::name(collection), error = function(e) NULL)
  if (is.null(organism)) organism <- if (!is.null(subset)) subset$organism else if (!is.null(collection) && !is.character(collection))
    tryCatch(as.character(BiocGenerics::organism(collection)), error = function(e) NULL)
  runs <- if (!is.null(subset)) rc_subset_runs(subset) else if (!is.null(collection) && !is.character(collection))
    tryCatch(qc_collection_runs(collection)$Run, error = function(e) NULL)
  if (is.null(n_libraries) && !is.null(runs)) n_libraries <- length(runs)
  study_col <- if (is.null(metadata)) NULL else rc_study_column(metadata)
  if (is.null(n_studies) && !is.null(runs) && !is.null(study_col)) {
    s <- as.character(metadata[[study_col]])[match(runs, as.character(metadata$Run))]
    n_studies <- length(unique(s[!is.na(s) & nzchar(s)]))
  }
  groups <- if (is.null(subset)) NULL else lengths(subset$groups[rc_subset_group_names(subset)])
  list(page = page, sentence = sentence, collection = col_name, organism = organism,
       subset_label = if (is.null(subset)) NULL else subset$label,
       subset_description = if (is.null(subset)) NULL else rc_export_subset_description(subset),
       groups = groups, n_libraries = n_libraries, n_studies = n_studies, normalisation = normalisation,
       request = request, subset = subset, restricted = isTRUE(restricted), r_call = r_call, extra = extra,
       version = rc_app_version()$version, commit = rc_app_version()$commit, date = as.character(Sys.Date()))
}

#' How a subset was made, in words (source, filters, split, report steps)
#' @keywords internal
rc_export_subset_description <- function(x) {
  r <- x$recipe
  parts <- c(metadata = "metadata filter", umap = "UMAP selection", cluster = "clusters", saved = "saved subset",
             upload = "uploaded Run list", manual = "manual selection", all = "all libraries")[[x$source %||% "manual"]]
  f <- r$filters[lengths(r$filters) > 0L]
  if (length(f)) parts <- c(parts, paste(vapply(names(f), function(n) {
    v <- as.character(unlist(f[[n]]))
    paste0(n, " = ", paste(utils::head(v, 4L), collapse = ", "), if (length(v) > 4L) sprintf(" (+%d)", length(v) - 4L) else "")
  }, character(1)), collapse = "; "))
  if (is.character(r$split) && length(r$split) == 1L && nzchar(r$split) && r$split != "none") parts <- c(parts, paste("split by", r$split))
  steps <- c(paired_studies = "only studies that contain every group")
  for (s in as.character(unlist(r$report))) parts <- c(parts,
    if (s %in% names(steps)) steps[[s]] else if (startsWith(s, "qc_gate")) "QC grades C / D dropped"
    else if (startsWith(s, "cap_per_study_")) paste("at most", sub("cap_per_study_", "", s), "libraries per study and group") else s)
  paste(parts, collapse = "; ")
}

#' Share link of a provenance list (NA when the view has no request; the subset travels in the
#' link only when it fits, see rc_view_request_to_query())
#' @param prov rc_export_provenance()
#' @param base character, URL before the query
#' @return list(url = character or NA, complete = logical: FALSE when the subset is too large for the link)
#' @keywords internal
rc_export_link <- function(prov, base = "") {
  if (!is_rc_view_request(prov$request)) return(list(url = NA_character_, complete = TRUE))
  q <- app_share_link_query(prov$request, prov$collection)
  list(url = app_share_link_url(prov$request, base = base, collection = prov$collection, explicit_scope = TRUE),
       complete = !"subset_hash" %in% names(q))
}

#' Methods text of a figure
#'
#' "RiboCrypt <version> (commit <sha>, <date>), <organism>, collection <name>: <n> libraries from <k>
#' studies (selection '<label>': <how>; groups: <g1> n=.., <g2> n=..). <sentence> Normalisation: <..>.
#' View: <link>." Parts that are not known are left out, never guessed.
#' @param prov rc_export_provenance()
#' @param link character(1) share link or NA; `link_complete = FALSE` adds the note that the Run list is needed
#' @return character(1)
#' @keywords internal
rc_export_methods_text <- function(prov, link = NA_character_, link_complete = TRUE) {
  ok <- function(x) length(x) == 1L && !is.na(x) && nzchar(as.character(x))
  fmt <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
  head <- paste0("RiboCrypt ", if (ok(prov$version)) prov$version else "(version unknown)", " (",
                 paste(c(if (ok(prov$commit)) paste("commit", prov$commit), prov$date), collapse = ", "), ")")
  where <- c(if (ok(prov$organism)) prov$organism, if (ok(prov$collection)) paste("collection", prov$collection))
  if (isTRUE(prov$restricted)) where <- c(where, "restricted data")
  counts <- if (ok(prov$n_libraries)) paste0(fmt(prov$n_libraries), if (prov$n_libraries == 1L) " library" else " libraries",
    if (ok(prov$n_studies)) paste0(" from ", fmt(prov$n_studies), if (prov$n_studies == 1L) " study" else " studies") else "")
  selection <- if (is.null(prov$subset_label)) "no selection: all libraries" else {
    g <- prov$groups
    paste0("selection '", prov$subset_label, "'", if (ok(prov$subset_description)) paste0(": ", prov$subset_description),
           if (length(g) > 1L) paste0("; groups: ", paste(sprintf("%s n=%s", names(g), fmt(g)), collapse = ", ")))
  }
  first <- paste0(paste(c(head, where), collapse = ", "),
                  if (!is.null(counts)) paste0(": ", counts, " (", selection, ")") else paste0(" (", selection, ")"), ".")
  sentence <- trimws(prov$sentence %||% "")
  if (nzchar(sentence) && !grepl("[.!?]$", sentence)) sentence <- paste0(sentence, ".")
  norm <- if (ok(prov$normalisation)) paste0("Normalisation: ", prov$normalisation, ".")
  if (length(prov$extra)) norm <- c(paste0(paste(gsub("_", " ", names(prov$extra)), prov$extra, sep = ": ", collapse = "; "), "."), norm)
  view <- if (ok(link)) paste0("View: ", link, if (!isTRUE(link_complete))
    " (the selection is too large for the link: use the exported Run list)", ".")
  paste(c(first, if (nzchar(sentence)) sentence, norm, view), collapse = " ")
}

#' Methods text of a figure, or the CSV provenance lines when it cannot be built; NULL without provenance
#' @param prov rc_export_provenance() or NULL
#' @param link function(prov) -> list(url, complete), see rc_export_link()
#' @return character(1) or NULL
#' @keywords internal
rc_export_methods_or_provenance <- function(prov, link = function(prov) rc_export_link(prov)) {
  if (is.null(prov)) return(NULL)
  l <- tryCatch(link(prov), error = function(e) list(url = NA_character_, complete = TRUE))
  text <- tryCatch(rc_export_methods_text(prov, l$url, l$complete), error = function(e) "")
  if (length(text) == 1L && !is.na(text) && nzchar(trimws(text))) return(text)
  head <- tryCatch(rc_export_csv_header(prov, l$url), error = function(e) character())
  if (length(head)) paste(sub("^# ", "", head), collapse = "\n") else NULL
}

#' Provenance lines for the top of an exported CSV ("# key: value")
#' @param prov rc_export_provenance()
#' @param link character(1) or NA
#' @return character
#' @keywords internal
rc_export_csv_header <- function(prov, link = NA_character_) {
  g <- prov$groups
  f <- list(source = paste0("RiboCrypt ", prov$version, if (!is.na(prov$commit %||% NA)) paste0(" (commit ", prov$commit, ")")),
            date = prov$date, page = prov$page, organism = prov$organism, collection = prov$collection,
            data = if (isTRUE(prov$restricted)) "restricted data",
            libraries = prov$n_libraries, studies = prov$n_studies,
            selection = prov$subset_label %||% "none (all libraries)", selection_made_by = prov$subset_description,
            groups = if (length(g)) paste(sprintf("%s n=%s", names(g), g), collapse = ", "))
  # QA round 3, 03: what the model actually used (effective n, eligibility, exclusions) next to the scope totals
  if (length(prov$extra)) f <- c(f, as.list(prov$extra))
  f <- c(f, list(normalisation = prov$normalisation, content = gsub("[\r\n]+", " ", prov$sentence %||% ""),
            view = if (!is.na(link)) link))
  f <- f[!vapply(f, function(x) is.null(x) || !length(x) || is.na(x[1]) || !nzchar(as.character(x[1])), logical(1))]
  paste0("# ", names(f), ": ", vapply(f, function(x) as.character(x)[1], character(1)))
}

#' Write a table with the provenance header; rc_export_read_csv() reads it back
#' @keywords internal
rc_export_write_csv <- function(data, file, prov, link = NA_character_, extra = NULL) {
  # extra: named character of page-specific "# key: value" lines after the common ones (e.g. a coverage manifest)
  extra <- extra[!is.na(extra) & nzchar(extra)]
  writeLines(c(rc_export_csv_header(prov, link),
               if (length(extra)) paste0("# ", names(extra), ": ", gsub("[\r\n]+", " ", extra))), file)
  data.table::fwrite(data, file, append = TRUE, col.names = TRUE)
  invisible(file)
}

#' @rdname rc_export_write_csv
#' @return rc_export_read_csv: data.table with attribute "provenance" (named character)
#' @keywords internal
rc_export_read_csv <- function(file) {
  lines <- readLines(file, warn = FALSE, encoding = "UTF-8")
  head <- lines[startsWith(lines, "# ")]
  tab <- data.table::fread(text = lines[!startsWith(lines, "#")])
  kv <- regmatches(head, regexpr(": ", head), invert = TRUE)
  data.table::setattr(tab, "provenance", stats::setNames(vapply(kv, function(x) paste(x[-1], collapse = ": "), character(1)),
                                                         sub("^# ", "", vapply(kv, `[`, character(1), 1L))))
  tab
}

#' R snippet (ORFik) that loads the same libraries; NULL for restricted data or without a collection
#' @keywords internal
rc_export_r_snippet <- function(prov) {
  if (isTRUE(prov$restricted) || is.null(prov$collection) || grepl("^local", prov$collection)) return(NULL)
  c("library(ORFik)",
    sprintf("df <- read.experiment(\"%s\", validate = FALSE)", prov$collection),
    if (!is.null(prov$subset_label)) c(
      "# Run list: Export > Selection (Run list)",
      "sel <- read.csv(\"ribocrypt_selection.csv\", comment.char = \"#\")",
      "df <- df[df$Run %in% sel$Run, ]"),
    prov$r_call)
}

#' Table of the Run list export: the plotted libraries when the page gives them, else the active
#' selection, else a note
#' @param plotted data.frame(Run, group, ...) or NULL
#' @param subset rc_subset or NULL
#' @return data.frame
#' @keywords internal
rc_export_runs_table <- function(plotted, subset = NULL) {
  if (is.data.frame(plotted) && nrow(plotted) && "Run" %in% names(plotted)) return(as.data.frame(plotted))
  if (!is.null(subset)) return(rc_subset_table(subset))
  data.frame(note = "No selection: all libraries of the collection")
}

#' Export menu
#' @param id module id
#' @param figure logical, show the figure items (FALSE for pages without a plotly graph)
#' @param label button label
#' @keywords internal
rc_export_ui <- function(id, figure = TRUE, label = "Download") {
  ns <- shiny::NS(id)
  item <- function(input_id, text, note = NULL, icon = NULL) shiny::tags$li(shiny::tags$button(
    id = ns(input_id), type = "button", class = "dropdown-item action-button", shiny::icon(icon), text,
    if (!is.null(note)) shiny::tags$small(note)))
  dl <- function(output_id, text, note = NULL, icon = NULL) shiny::tags$li(shiny::tags$a(
    id = ns(output_id), class = "dropdown-item shiny-download-link", href = "", target = "_blank", download = NA,
    shiny::icon(icon), text, if (!is.null(note)) shiny::tags$small(note)))
  shiny::tags$div(class = "rc-export dropdown",
    rc_pages_style(), clipboard_copy_handler(),
    htmltools::singleton(shiny::includeScript(system.file("js", "rc_export.js", package = "RiboCrypt"))),
    shiny::tags$button(class = "btn btn-outline-primary btn-sm dropdown-toggle", type = "button", id = ns("menu"),
                       `data-bs-toggle` = "dropdown", `aria-expanded` = "false",
                       title = "Download what is plotted, with its provenance", shiny::icon("download"), label),
    shiny::tags$ul(class = "dropdown-menu dropdown-menu-end", `aria-labelledby` = ns("menu"),
      if (figure) item("png", "Figure (PNG, 2x)", icon = "image"),
      if (figure) item("svg", "Figure (SVG)", "WebGL layers are embedded as a bitmap", icon = "bezier-curve"),
      dl("csv", "Data (CSV)", "the plotted table + provenance lines", icon = "table"),
      item("methods", "Methods text", "what, how many, which version", icon = "quote-left"),
      dl("runs", "Selection (Run list)", "Run, group", icon = "list")))
}

#' Export menu server
#'
#' @param id module id
#' @param plot_id character or reactive: full id of the plotly output; NULL = first graph of the active tab
#' @param data reactive data.frame of what is plotted (NULL: the CSV holds the provenance only)
#' @param provenance reactive rc_export_provenance()
#' @param filename reactive character, file name without extension
#' @param scope CSS selector searched for a graph when `plot_id` gives none
#' @param available NULL or reactive logical: FALSE disables the menu (no result in the shown view)
#' @param runs NULL or reactive data.frame(Run, group): the libraries the view plots. The Run list export
#' writes it (QA 2026-12-13, 06: a page without an active selection exported no Run at all); NULL = the
#' active selection's table
#' @return list(methods = reactive character): the last methods text shown
#' @keywords internal
rc_export_server <- function(id, plot_id = NULL, data = shiny::reactive(NULL),
                             provenance = shiny::reactive(rc_export_provenance(page = "RiboCrypt")),
                             filename = shiny::reactive("ribocrypt"), scope = NULL, available = NULL,
                             runs = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    # QA round 3, 17: no result shown (e.g. Compare groups without two groups) = no export actions
    is_available <- function() is.null(available) || isTRUE(tryCatch(available(), error = function(e) FALSE))
    if (!is.null(available)) shiny::observe({
      ok <- is_available()
      session$sendCustomMessage("rc-export-state", list(id = ns("menu"), enabled = ok,
        title = if (ok) "Download what is plotted, with its provenance" else "Nothing to export: this view has no result yet"))
    })
    pid <- function() if (shiny::is.reactive(plot_id)) plot_id() else plot_id
    link <- function(prov) rc_export_link(prov, base = tryCatch(getHostFromURL(session), error = function(e) ""))
    image <- function(format) session$sendCustomMessage("rc-export-image", list(
      plotId = pid(), format = format, filename = filename(), scope = scope, scale = 2, resultInputId = ns("image_result")))
    shiny::observeEvent(input$png, image("png"))
    shiny::observeEvent(input$svg, image("svg"))
    shiny::observeEvent(input$image_result, {
      if (!isTRUE(input$image_result$ok)) shiny::showNotification(
        paste("No figure exported:", input$image_result$error), type = "warning", duration = 4)
    })
    output$csv <- shiny::downloadHandler(
      filename = function() paste0(filename(), ".csv"),
      content = function(file) {
        prov <- provenance(); l <- link(prov)
        d <- if (is_available()) tryCatch(data(), error = function(e) NULL)
        if (is.null(d)) d <- data.frame(note = "No table for this view")
        d <- as.data.frame(d)
        d[] <- lapply(d, function(col) if (is.list(col)) vapply(col, function(v) paste(v, collapse = "|"), character(1)) else col)
        rc_export_write_csv(d, file, prov, l$url)
      })
    output$runs <- shiny::downloadHandler(
      filename = function() "ribocrypt_selection.csv",
      content = function(file) {
        prov <- provenance(); l <- link(prov)
        plotted <- if (!is.null(runs) && is_available()) tryCatch(runs(), error = function(e) NULL)
        tab <- rc_export_runs_table(plotted, prov$subset)
        rc_export_write_csv(tab, file, prov, l$url)
      })
    last <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$methods, {
      # QA round 2, item 14: never an empty dialog; the CSV provenance lines are the fallback, no text = a notice
      if (!is_available()) return(shiny::showNotification("Nothing to export: this view has no result yet.", type = "warning", duration = 4))
      prov <- tryCatch(provenance(), error = function(e) NULL)
      text <- rc_export_methods_or_provenance(prov, link)
      if (is.null(text)) return(shiny::showNotification("No methods text for this chart.", type = "warning", duration = 4))
      last(text)
      snippet <- rc_export_r_snippet(prov)
      shiny::showModal(shiny::modalDialog(title = "Methods text", easyClose = TRUE, size = "l",
        footer = shiny::tagList(shiny::actionButton(ns("copy"), "Copy", icon = shiny::icon("copy"), class = "btn btn-primary"),
                                shiny::modalButton("Close")),
        shiny::tags$textarea(id = ns("methods_text"), class = "rc-methods-text", readonly = NA, onclick = "this.select();", text),
        if (!is.null(snippet)) shiny::tagList(shiny::tags$p(class = "rc-card-note", style = "margin-top:12px;",
                                                           "The same libraries in R (ORFik, public collection):"),
                                              shiny::tags$pre(class = "rc-methods-code", paste(snippet, collapse = "\n")))))
    })
    shiny::observeEvent(input$copy, session$sendCustomMessage("ribocrypt-copy-url",
      list(text = last() %||% "", resultInputId = ns("copy_result"))))
    shiny::observeEvent(input$copy_result, shiny::showNotification(
      if (isTRUE(input$copy_result$ok)) "Methods text copied" else "Copy blocked by the browser: select the text",
      type = if (isTRUE(input$copy_result$ok)) "message" else "warning", duration = 3))
    list(methods = shiny::reactive(last()))
  })
}
