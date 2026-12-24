test_that("track_guides_built() equals guides before plotly_build(); a zero line without a default colour errors (caller falls back)", {
  base <- plotly::plot_ly(x = 1:20, y = (1:20) %% 7, type = "scatter", mode = "lines")
  lines <- c(red = 3, blue = 9, red = 15, "#00ff00" = 18)
  old <- plotly::plotly_build(RiboCrypt:::track_guides(base, c(1, 20), 10, lines, add_zero = TRUE))
  new <- RiboCrypt:::track_guides_built(plotly::plotly_build(RiboCrypt:::track_guides(base, c(1, 20), 10, numeric(),
                                                                                    add_zero = TRUE)),
                                        c(1, 20), 10, lines)
  strip <- function(p) jsonlite::toJSON(p$x$data, auto_unbox = TRUE, digits = NA, null = "null")
  expect_identical(strip(new), strip(old))
  broken <- plotly::plotly_build(RiboCrypt:::track_guides(base, c(1, 20), 10, numeric(), add_zero = TRUE))
  broken$x$data[[length(broken$x$data)]]$marker <- NULL
  expect_error(RiboCrypt:::track_guides_built(broken, c(1, 20), 10, lines), "unexpected default colour")
})
