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
