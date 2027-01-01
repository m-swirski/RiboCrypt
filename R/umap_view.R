# Select-page UMAP widget (app v2 phase 3): canvas renderer inst/js/umap_canvas.js fed by the compact
# payload of R/umap_payload.R. See those files for the design.

#' Script and style of the UMAP canvas (served once, cached by the browser)
#' @keywords internal
rc_umap_view_dependency <- function() {
  htmltools::htmlDependency("rc-umap-canvas", as.character(utils::packageVersion("RiboCrypt")),
    src = c(file = system.file("js", package = "RiboCrypt")), script = "umap_canvas.js",
    stylesheet = "umap_canvas.css", all_files = FALSE)
}

#' UMAP canvas container
#' @param id input id; the renderer sets `<id>_selection` (list(idx = 0-based indices, n, source, nonce)),
#' `<id>_color` (colour column chosen by the user) and `<id>_ready` (payload drawn)
#' @keywords internal
rc_umap_view_ui <- function(id, manifest = NULL, collection = NULL) {
  shiny::tagList(rc_umap_view_dependency(),
                 shiny::div(id = id, class = "rc-umap", `data-rc-umap` = "1",
                            `data-collection` = collection,
                            `data-manifest` = if (length(manifest)) as.character(jsonlite::toJSON(manifest, auto_unbox = TRUE))))
}

#' Payload URLs known when the page is built (early paint of the Select UMAP)
#'
#' The default collection's payload is built (or found) now; other collections are listed from the
#' product directory by file name (newest file per collection). The renderer fetches the matching file as
#' soon as the Select tab is visible; the server's own "load" message confirms or replaces it, so a stale
#' product file is corrected within the session start. NULL in access-filtered apps (payloads are per session).
#' @param default character, name of the default collection
#' @param libraries,qc data.frames with `Run` or NULL
#' @return named list(collection = list(url, gz)) or NULL
#' @keywords internal
rc_umap_view_manifest <- function(default = NULL, libraries = NULL, qc = NULL) {
  if (!is.null(rc_access_context()) || !isTRUE(getOption("RiboCrypt.umap_early_paint", TRUE))) return(NULL)
  out <- list()
  dir <- getOption("RiboCrypt.umap_payload_dir")
  if (is.character(dir) && length(dir) == 1L && dir.exists(dir)) {
    pattern <- paste0("^(.+)_2d_s", rc_umap_payload_schema(), "_[0-9a-f]{32}\\.json$")
    files <- list.files(dir, pattern = pattern, full.names = TRUE)
    files <- files[order(file.info(files)$mtime, decreasing = TRUE)]
    for (f in files) {
      collection <- sub(pattern, "\\1", basename(f))
      if (is.null(out[[collection]])) out[[collection]] <- list(url = rc_umap_payload_url(f), gz = file.exists(paste0(f, ".gz")))
    }
  }
  if (is.character(default) && length(default) == 1L && !is.na(default)) {
    f <- tryCatch(suppressWarnings(rc_umap_payload_file(rc_read_experiment(default, validate = FALSE), "2d", libraries, qc)),
                  error = function(e) NULL)
    if (!is.null(f)) out[[default]] <- list(url = rc_umap_payload_url(f$path), gz = file.exists(paste0(f$path, ".gz")))
  }
  if (length(out)) out else NULL
}

#' Tell the renderer to fetch and draw a payload
#' @param payload list from rc_umap_payload_session_url()
#' @keywords internal
rc_umap_view_load <- function(session, id, payload, color_by = NULL) {
  session$sendCustomMessage("rcUmap", list(id = session$ns(id), op = "load", url = payload$url,
    gz = isTRUE(payload$gz), key = payload$url, colorBy = color_by))
}

#' Change what the renderer shows without sending data again
#' @param color_by character(1) column id; `axes` two 1-based axis numbers; `selection` integer 0-based
#' indices (integer() clears); `groups` list from rc_selgroups_client()
#' @keywords internal
rc_umap_view_set <- function(session, id, color_by = NULL, axes = NULL, selection = NULL, groups = NULL) {
  msg <- list(id = session$ns(id), op = "set")
  if (!is.null(color_by)) msg$colorBy <- as.character(color_by)[1]
  if (!is.null(axes)) msg$axes <- as.list(as.integer(axes) - 1L)
  if (!is.null(selection)) msg$selection <- list(idx = as.list(as.integer(selection)))
  if (!is.null(groups)) msg$groups <- groups
  session$sendCustomMessage("rcUmap", msg)
}

#' Runs of a selection message of the renderer (NULL = nothing selected)
#' @param event input$<id>_selection
#' @param all_runs character, Runs in payload order
#' @keywords internal
rc_umap_view_selection_runs <- function(event, all_runs) {
  idx <- suppressWarnings(as.integer(unlist(event$idx, use.names = FALSE)))
  idx <- idx[!is.na(idx) & idx >= 0L & idx < length(all_runs)]
  if (!length(idx)) return(NULL)
  as.character(all_runs)[unique(idx) + 1L]
}

#' Is a highlight of the renderer still on its way to the server
#'
#' The renderer paints before the server has confirmed the payload. A highlight made in that time is announced
#' (input `<id>_pending`) and arrives as `<id>_selection` with the same nonce once the payload is confirmed.
#' @param pending input$<id>_pending (list(n, nonce, dropped)) or NULL
#' @param settled numeric(1), nonce of the last selection message the server has applied
#' @return logical(1)
#' @keywords internal
rc_umap_view_is_pending <- function(pending, settled = 0) {
  isTRUE(as.numeric(pending$n %||% 0) > 0) && isTRUE(as.numeric(pending$nonce %||% 0) > settled)
}

#' Renderer colour column for the legacy `color_by` value of Observatory URLs
#' @param color_by character, e.g. c("tissue", "cell_line") or "study"
#' @keywords internal
rc_umap_view_colour_id <- function(color_by) {
  color_by <- as.character(color_by %||% character())
  if (!length(color_by)) return("tissue")
  if (setequal(color_by, c("tissue", "cell_line"))) return("tissue_cell_line")
  alias <- c(study = "BioProject", bioproject = "BioProject", inhibitor = "inhibitors", groups = "__groups")
  id <- color_by[1]
  if (tolower(id) %in% names(alias)) alias[[tolower(id)]] else id
}
