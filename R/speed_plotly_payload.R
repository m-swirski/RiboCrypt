# Smaller plotly widget payloads (app v2 phase 3, speed budget).

#' Send a plotly widget without its R-side build state
#'
#' plotly keeps the arguments of every `add_*()` call (`attrs`), the data (`visdat`) and `cur_data`
#' in the widget and serialises them next to the built traces: a second copy of every x / y / text
#' vector that plotly.js never reads. The plot in the browser is identical; the websocket message
#' is up to half the size. Use on plots with thousands of points or long hover text.
#' @param p plotly htmlwidget (anything else is returned unchanged)
#' @return p with a JSON writer that drops attrs / visdat / cur_data
#' @keywords internal
rc_plotly_slim <- function(p) {
  if (!inherits(p, "plotly") || !inherits(p, "htmlwidget")) return(p)
  # plotly sets its own writer on every widget; a RiboCrypt writer (megabrowser heatmap) is already slim
  if (!identical(attr(p$x, "TOJSON_FUNC"), megabrowser_widget_json)) attr(p$x, "TOJSON_FUNC") <- rc_plotly_slim_json
  p
}

#' JSON writer of rc_plotly_slim(): plotly's own settings, without the build state
#' @param x htmlwidgets payload list(x, evals, jsHooks)
#' @keywords internal
rc_plotly_slim_json <- function(x, ...) {
  x$x[c("attrs", "visdat", "cur_data")] <- NULL
  jsonlite::toJSON(x, digits = 50, auto_unbox = TRUE, force = TRUE, null = "null", na = "null",
                   time_format = "%Y-%m-%d %H:%M:%OS6", ...)
}

#' renderPlotly() whose widget is sent without the R build state (rc_plotly_slim)
#'
#' Drop-in for plotly::renderPlotly in page servers: same expression, same plot, smaller message.
#' Works with bindCache / bindEvent like renderPlotly.
#' @param expr expression returning a plotly (or ggplot) object
#' @param env,quoted as in plotly::renderPlotly
#' @return render function
#' @keywords internal
rc_render_plotly <- function(expr, env = parent.frame(), quoted = FALSE) {
  if (!quoted) expr <- substitute(expr)
  eval(bquote(plotly::renderPlotly(rc_plotly_slim(.(expr)))), env)
}


# ---- one plotly build per Tracks plot (rc_loadtime 2026-12-24, a7) ----
# plotly_build() of an already built plot re-verifies every trace (~20-70 ms on the browser plot). When the
# only pending change is a layout() call (layoutAttrs), merging it the way plotly_build() does gives the same
# figure; rc_plotly_finished() then lets renderPlotly's own build return the plot unchanged.

#' Is p a built plotly whose traces need no (re)evaluation?
#' @param p any object
#' @return logical(1): TRUE when p$x$data exists and every trace attribute set was already evaluated
#' @keywords internal
rc_plotly_is_built <- function(p) {
  inherits(p, "plotly") && !is.null(p$x$data) && !is.null(p$x$layout) &&
    all(vapply(p$x$attrs %||% list(), inherits, logical(1), what = "plotly_eval"))
}

#' Merge pending layout() calls into a built plot, as plotly_build() does
#'
#' Same steps as the layout part of plotly:::plotly_build.plotly (4.10-4.12): evaluate each layoutAttrs entry
#' against its data, drop empty entries, modifyList them into p$x$layout in order and concatenate annotations.
#' @param p plotly object with rc_plotly_is_built(p)
#' @return p without layoutAttrs
#' @keywords internal
rc_plotly_merge_layout <- function(p) {
  la <- p$x$layoutAttrs
  p$x$layoutAttrs <- NULL
  if (!length(la)) return(p)
  modify <- function(x, y) utils::modifyList(x %||% list(), y %||% list())
  ids <- names(la) %||% rep("", length(la))
  layouts <- Map(function(x, id) {
    d <- plotly::plotly_data(p, id)
    x <- rapply(x, rc_plotly_eval_attr, data = d, how = "list")
    n_ann <- max(lengths(x$annotations) %||% 0)
    if (!is.null(names(x$annotations))) {
      font <- x$annotations[["font"]]
      cols <- lapply(x$annotations, function(a) as.list(rep(a, length.out = n_ann)))
      x$annotations <- lapply(seq_len(n_ann), function(i) lapply(cols, "[[", i))
      for (i in seq_len(n_ann)) x$annotations[[i]][["font"]] <- font
    }
    x[lengths(x) > 0]
  }, la, ids)
  ann <- lapply(layouts, "[[", "annotations")
  ann <- ann[lengths(ann) > 0]
  annotations <- Reduce(c, c(list(p$x$layout$annotations), stats::setNames(ann, NULL)))
  p$x$layout <- modify(p$x$layout, Reduce(modify, layouts))
  p$x$layout$annotations <- annotations
  p
}

#' plotly's attribute evaluation (formulas against the plot data; other values unchanged)
#' @noRd
rc_plotly_eval_attr <- function(x, data = NULL) {
  if (rlang::is_formula(x)) rlang::eval_tidy(rlang::f_rhs(x), data = data, env = rlang::f_env(x)) else x
}

#' Build a plotly object once: merge a pending layout() into a built plot, else plotly_build()
#' @param p plotly object
#' @return built plotly object
#' @keywords internal
rc_plotly_build_once <- function(p) {
  if (rc_plotly_is_built(p)) return(rc_plotly_merge_layout(p))
  plotly::plotly_build(p)
}

#' Mark a built plot as finished, so renderPlotly() does not build it again
#'
#' The class only skips builds while nothing is pending: after a later layout() / add_trace() the
#' plotly_build method falls back to the full build.
#' @param p plotly object
#' @return built p with class rc_plotly_finished
#' @keywords internal
rc_plotly_finished <- function(p) {
  if (!inherits(p, "plotly")) return(p)
  p <- rc_plotly_build_once(p)
  class(p) <- unique(c("rc_plotly_finished", class(p)))
  p
}

#' @export
plotly_build.rc_plotly_finished <- function(p, registerFrames = TRUE) {
  if (rc_plotly_is_built(p) && !length(p$x$layoutAttrs)) return(p)
  class(p) <- setdiff(class(p), "rc_plotly_finished")
  plotly::plotly_build(p, registerFrames = registerFrames)
}
