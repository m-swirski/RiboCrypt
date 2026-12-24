lineDeSimplify <- function(plot) {
  plot <- withCallingHandlers(
    plotly_build(plot),
    warning = function(w) {
      msg <- conditionMessage(w)
      if (grepl("number of items to replace is not a multiple of replacement length",
                msg, fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
  for (i in 1:length(plot$x$data)) {
    trace <- plot$x$data[[i]]
    is_line_trace <- identical(trace$type, "scatter") &&
      identical(trace$mode, "lines")
    if (is_line_trace && !is.null(trace$line)) {
      plot$x$data[[i]]$line$simplify <- FALSE
    }
  }
  return(plot)
}

automateTicks <- function(plot) {
  plot %>% ggplotly(dynamicTicks = TRUE, tooltip=c("position")) %>%
    plotly::layout(yaxis=list(autorange = FALSE), xaxis=list(autorange=FALSE))
}

automateTicksGMP <- function(plot) {
  if (inherits(plot, "plotly")) {
    # style() rebuilds the (already built) gene model: that rebuild sets yaxis automargin and boxes
    # 1-point x/y, so it is kept here (identical figure; rc_loadtime a7 2026-12-24)
    return(plot %>%
      plotly::layout(yaxis = list(autorange = FALSE),
                     xaxis = list(autorange = FALSE)) %>%
      style(hoverinfo = "text"))
  }
  suppressWarnings(
    plot %>% ggplotly(dynamicTicks = TRUE, tooltip = "gene_names") %>%
      plotly::layout(yaxis=list(autorange = FALSE), xaxis=list(autorange=FALSE)) %>%
      style(hoverinfo = "text"))
}

automateTicksAA <- function(plot, is_cellphone = FALSE) {
  if (inherits(plot, "plotly")) {
    p <- plot %>%
      plotly::layout(
        yaxis = list(
          autorange = FALSE,
          fixedrange = TRUE,
          title = list(font = list(size = 22))
        ),
        xaxis = list(autorange = FALSE)
      )
  } else {
    p <- plot %>% ggplotlyHover(dynamicTicks = TRUE) %>%
      plotly::layout(yaxis=list(autorange = FALSE, fixedrange = TRUE,
                                title = list(font = list(size = 22))),
                     xaxis=list(autorange=FALSE))
  }
  aa_panel_renderer(p, is_cellphone)
}

#' Avoid WebGL startup for small codon panels; keep it for dense desktop panels.
#' @noRd
aa_panel_renderer <- function(plot, is_cellphone = FALSE, svg_point_limit = 2000L) {
  plot <- rc_plotly_build_once(plot)
  point_count <- sum(vapply(plot$x$data, function(trace) length(trace$x), integer(1)))
  if (!is_cellphone && point_count > svg_point_limit) {
    return(suppressWarnings(plotly::toWebGL(plot)))
  }
  plot
}

#'
#' @rawNamespace import(plotly, except = c(config, last_plot))
#' @keywords internal
automateTicksRNA <- function(plot, as_plotly = TRUE, scale_ticks = TRUE,
                             restrict_ticks = TRUE) {
  if (!as_plotly) return(plot)
  p <- plot %>% ggplotly() %>%  plotly::layout(xaxis=list(autorange=FALSE))
  if (scale_ticks) {

    y_max <- max(plot$data$count)
    y_nticks <- min(y_max + 1, 3)
    p <- p %>% plotly::layout(yaxis=list(autorange = TRUE, rangemode = "tozero", zeroline = TRUE,
                                    tickmode = "auto", nticks = y_nticks,
                                    title = list(standoff = 15),
                                    tickfont = list(size = 16)))


    if (restrict_ticks) {
      p <- p %>% plotly::layout(yaxis = list(nticks = 2))
    }
  }
  return(p)
}

automateTicksX <- function(plot) {
  plot %>% ggplotly(dynamicTicks = TRUE) %>%
    plotly::layout(xaxis=list(autorange = FALSE),
                   yaxis=list(autorange=FALSE,
                              ticktext=list("2","1","0"),
                              tickvals=list(-0.5,0.5,1.5),
                              tickmode = "array")
  ) %>% style(hoverinfo = "none")
}

automateTicksCustomTrack <- function(plot) {
  if (inherits(plot, "plotly")) {
    return(plot %>%
      plotly::layout(
        xaxis = list(autorange = FALSE),
        yaxis = list(
          autorange = TRUE,
          fixedrange = TRUE,
          title = list(font = list(size = 22))
        )
      ) %>%
      style(hoverinfo = "none"))
  }

  plot %>% ggplotly(dynamicTicks = TRUE) %>%
    plotly::layout(yaxis=list(autorange = TRUE, fixedrange = TRUE,
                              title = list(font = list(size = 22)))
                   ) %>% style(hoverinfo = "none")
}

#' Call ggplotly with hoveron defined
#' @param x a a ggplot argument
#' @param ... additional arguments for ggplotly
#' @return a ggplotly object
#' @keywords internal
ggplotlyHover <- function(x, ...) {
  gg <- plotly::ggplotly(x, ..., tooltip = "text")
  gg$x$data <- lapply(gg$x$data, function(x) {
    x$hoveron <- NULL
    x
  })
  return(gg)
}

#' Icon of the RiboCrypt modebar button (plotly createIcon() format; width / height make its viewBox)
#' @param path character, SVG path in a 30 x 30 box
#' @noRd
ribocrypt_modebar_icon <- function(path) {
  list(width = 30, height = 30, path = path, transform = "matrix(1 0 0 1 0 0)")
}

addToImageButtonOptions <- function(multiomics_plot, filename, width, height,
                                    format = "svg", modeBarButtonsToRemove = c("lasso2d", "select2d", "zoomIn2d", "zoomOut2d",
                                                                               "hoverCompareCartesian", "hoverClosestCartesian")) {
  # TODO: Add a proper button
  ribocrypt_svg_path <- "M24.92 12.183c0-1.586-.604-2.864-1.585-3.83.172-.547.398-1.763-.229-3.321 0 0-1.114-.348-3.628 1.315a12.695 12.695 0 0 0-3.081-.366c-1.154 0-2.322.143-3.409.44-2.596-1.747-3.74-1.391-3.74-1.391-.748 1.847-.287 3.215-.145 3.554-.883.936-1.414 2.133-1.414 3.594 0 1.111.128 2.099.44 2.964l.325.732c.879 1.614 2.606 2.655 5.677 2.983-.434.289-.885.779-1.062 1.612-.594.28-2.475.966-3.603-.944 0 0-.633-1.148-1.842-1.235 0 0-1.174-.017-.08.722 0 0 .782.367 1.326 1.738 0 0 .705 2.342 4.114 1.593v2.417s-.076.857-.867 1.143c0 0-.469.312.034.497 0 0 2.205.174 2.205-1.604v-2.643s-.09-1.047.429-1.404v4.332s-.032 1.031-.576 1.421c0 0-.362.646.433.468 0 0 1.517-.211 1.584-1.967l.035-4.383h.363l.033 4.383c.076 1.748 1.59 1.967 1.59 1.967.793.179.429-.468.429-.468-.54-.389-.579-1.421-.579-1.421v-4.297c.52.402.436 1.369.436 1.369v2.643c0 1.777 2.2 1.604 2.2 1.604.505-.186.036-.498.036-.498-.793-.286-.867-1.143-.867-1.143v-3.461c0-1.346-.574-2.056-1.137-2.435 3.277-.318 4.845-1.368 5.572-2.99-.015.027.26-.726.26-.726.25-.859.325-1.855.325-2.963h-.002z"

  ribocrypt <- list(
    name = "RiboCrypt",
    # plotly's createIcon() writes viewBox "0 0 <width> <height>": without width / height it was
    # "0 0 NaN" (console error on every page with this button). The path lives in a 30 x 30 box
    # (x 4.6-24.9, y 4.6-24.6), drawn upright (identity transform; plotly's default flips glyph icons).
    icon = ribocrypt_modebar_icon(ribocrypt_svg_path),
    click = htmlwidgets::JS(
      "function(gd) {
       var txt = {x: [1], y: [1], text: 'RiboCrypt', mode: 'text'};
       Plotly.addTraces(gd, txt);
    }"
    )
  )

  multiomics_plot %>% plotly::config(
    toImageButtonOptions = list(
      format = format,
      filename = filename,
      width = width,
      height = height
    ),
    displaylogo = FALSE,
    modeBarButtonsToAdd = list(ribocrypt),
    modeBarButtonsToRemove = modeBarButtonsToRemove
  )
}
