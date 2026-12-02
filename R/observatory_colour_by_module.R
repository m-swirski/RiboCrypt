# Select-page UMAP: "Colour by gene / library metric / QC grade" and the axis titles (features spec 10).
# UI = one static row above the UMAP; server = a controller called inside observatory_selector_server().
# Data: R/observatory_colour_by_data.R. Client: inst/js/umap_colour_extra.js.

#' Script and style of the extra colourings (after the UMAP canvas script)
#' @keywords internal
rc_umap_extra_dependency <- function() {
  htmltools::htmlDependency("rc-umap-colour-extra", as.character(utils::packageVersion("RiboCrypt")),
    src = c(file = system.file("js", package = "RiboCrypt")), script = "umap_colour_extra.js",
    stylesheet = "umap_colour_extra.css", all_files = FALSE)
}

#' Gene box of the UMAP ("Colour by gene"), static
#' @param umap_id id of the UMAP container (rc_umap_view_ui())
#' @keywords internal
observatory_colour_by_ui <- function(umap_id) {
  shiny::tagList(rc_umap_view_dependency(), rc_umap_extra_dependency(),
    shiny::div(class = "rc-umap-extra", id = paste0(umap_id, "_extra_bar"), `data-umap` = umap_id,
      shiny::tags$label(class = "rc-umap-extra-label", `for` = paste0(umap_id, "_extra_gene"), "Colour by gene"),
      shiny::tags$input(type = "search", class = "form-control form-control-sm rc-umap-extra-gene", id = paste0(umap_id, "_extra_gene"),
                        placeholder = "Gene symbol, e.g. ALB", autocomplete = "off", spellcheck = "false", enterkeyhint = "go"),
      shiny::tags$button(type = "button", class = "btn btn-sm btn-outline-secondary rc-umap-extra-go", "Colour"),
      shiny::tags$button(type = "button", class = "btn btn-sm btn-outline-secondary rc-umap-extra-ctx", style = "display:none;",
                         title = "Colour the UMAP by the gene of the context bar"),
      shiny::tags$span(class = "rc-umap-extra-status", role = "status", `aria-live` = "polite")))
}

#' Gene named in the URL for the UMAP colouring (`?colour_gene=ALB`, also `color_gene`)
#' @keywords internal
rc_umap_extra_url_gene <- function(query) {
  g <- query$colour_gene %||% query$color_gene
  if (is.character(g) && length(g) == 1L && !is.na(g) && nzchar(trimws(g)) && nchar(g) <= 60L) trimws(g) else NULL
}

#' Server side of the extra colourings
#'
#' @param input,output,session of the selector module (the UMAP is `umap_id` in its namespace)
#' @param experiment reactive ORFik collection experiment
#' @param umap_runs reactive character, Runs in payload order
#' @param embedding reactive "2d" .. "6d"
#' @param gene reactive NULL or list(id, label) (context bar gene, `v2$gene`)
#' @return list(active = reactiveVal(list(kind, value) or NULL)) (tests)
#' @keywords internal
observatory_colour_by_controller <- function(input, output, session, experiment, umap_runs,
                                             embedding = shiny::reactive("2d"), gene = shiny::reactive(NULL),
                                             umap_id = "umap_view") {
  send <- function(...) session$sendCustomMessage("rcUmapExtra", list(id = session$ns(umap_id), ...))
  active <- shiny::reactiveVal(NULL)
  url_gene <- rc_umap_extra_url_gene(shiny::isolate(shiny::getQueryString(session)))
  metrics <- shiny::reactive({
    df <- experiment()
    p <- tryCatch(global_metrics_path(ORFik::name(df), collection_dir = rc_collection_dir(df)), error = function(e) NULL)
    if (is.null(p)) return(NULL)
    tryCatch(fst::read_fst(p, as.data.table = TRUE), error = function(e) NULL)
  })
  grades <- function() tryCatch(qc_collection_data(experiment())$table[, c("Run", "grade"), with = FALSE], error = function(e) NULL)
  ctx_gene <- function() {
    g <- tryCatch(gene(), error = function(e) NULL)
    if (is.list(g) && is.character(g$id) && length(g$id) == 1L && nzchar(g$id)) list(id = g$id, label = as.character(g$label %||% g$id)[1]) else NULL
  }

  column <- function(kind, value) {
    runs <- umap_runs(); df <- experiment()
    if (!length(runs)) stop("The UMAP is not loaded yet.")
    if (kind == "gene") {
      dt <- gene_by_library_read(rc_collection_dir(df), value, regions = "cds", df = df)
      if (is.null(dt)) stop(sprintf("\"%s\" is not a gene of %s (use the gene symbol or the gene id).", value,
                                    as.character(BiocGenerics::organism(df))))
      col <- rc_umap_gene_column(dt, runs)
      if (is.null(col)) stop("No library of this UMAP has a count for this gene.")
    } else if (kind == "metric") {
      m <- metrics()
      col <- if (!is.null(m)) rc_umap_metric_column(m, value, runs)
      if (is.null(col)) stop("This library metric is not available for this species.")
    } else {
      col <- rc_umap_grade_column(grades(), runs)
      if (is.null(col)) stop("QC grades are not available for this species.")
    }
    col
  }
  show <- function(kind, value, user = TRUE) {
    t0 <- proc.time()[["elapsed"]]
    col <- tryCatch(column(kind, value), error = function(e) e)
    if (inherits(col, "error")) {
      if (user) send(op = "status", kind = "error", text = conditionMessage(col))
      if (!user) active(NULL)
      return(invisible(FALSE))
    }
    active(list(kind = kind, value = if (kind == "gene") col$gene_id else value))
    send(op = "column", column = col, server_ms = round(1000 * (proc.time()[["elapsed"]] - t0)))
    invisible(TRUE)
  }

  # A (new) payload is on screen: offer what this species has, the axis titles, and bring back the active colouring.
  shiny::observeEvent(input[[paste0(umap_id, "_ready")]], {
    df <- experiment()
    spec <- rc_umap_metric_specs(metrics())
    axes <- tryCatch(rc_umap_axis_meaning(file.path(ORFik::refFolder(df), "UMAP"), embedding() %||% "2d", annotation_dirs = rc_umap_axis_dirs(df)), error = function(e) NULL)
    send(op = "options", n = length(umap_runs()),
         metrics = lapply(seq_len(nrow(spec)), function(i) list(id = spec$id[i], label = spec$label[i])),
         grade = !is.null(getOption("RiboCrypt.library_qc")), axes = axes, ctx = ctx_gene())
    a <- shiny::isolate(active())
    if (!is.null(a)) show(a$kind, a$value, user = FALSE)
    else if (!is.null(url_gene)) { show("gene", url_gene); url_gene <<- NULL }
  }, ignoreNULL = TRUE)
  # A colouring belongs to one species.
  shiny::observeEvent(ORFik::name(experiment()), active(NULL), ignoreInit = TRUE)
  shiny::observeEvent(input[[paste0(umap_id, "_extra")]], {
    r <- input[[paste0(umap_id, "_extra")]]
    kind <- as.character(r$kind %||% "")[1]; value <- trimws(as.character(r$value %||% "")[1])
    if (kind == "off") return(active(NULL))
    if (!kind %in% c("gene", "metric", "grade") || (kind != "grade" && (!nzchar(value) || nchar(value) > 80L))) return()
    show(kind, value)
  }, ignoreNULL = TRUE)
  shiny::observeEvent(ctx_gene(), send(op = "ctx", ctx = ctx_gene()), ignoreNULL = FALSE, ignoreInit = TRUE)
  list(active = active)
}
