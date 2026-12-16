plot_button <- function(id, text = "Update plot", icon_type= icon("rocket"),
                        style = "width: 100%; font-size: 16px;") {
  actionButton(id, text, icon = icon_type,
               class = "btn-primary", style = style)
}

#' Draw button of the megabrowser: a bslib task button (busy label "Drawing...") when heatmaps are drawn
#' asynchronously (options(RiboCrypt.async_heatmap), default TRUE, and the pool packages installed), else the
#' classic plot button
#' @keywords internal
megabrowser_draw_button <- function(id, text = "Update plot", style = "width: 100%; font-size: 16px;") {
  if (!isTRUE(rc_async_options()$enabled) || !rc_async_installed()) return(plot_button(id, text, style = style))
  tagList(rc_async_css(),
          bslib::input_task_button(id, text, icon = icon("rocket"), label_busy = "Drawing...",
                                   class = "btn-primary", style = style))
}
