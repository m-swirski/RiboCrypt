# Extra track in the browser: the provider's values replace the main track coverage (mock provider only).

local({
  old <- options(RiboCrypt.track_provider_key = file.path(tempdir(), "no_such_key_file"))
  withr::defer(options(old), teardown_env())
})

`%||%` <- function(a, b) if (is.null(a)) b else a

ext_browser_input <- function(library, tx_id, on) {
  list(gene = tx_id, tx = tx_id, other_tx = FALSE, add_uorfs = FALSE, add_translon = FALSE,
       add_translons_transcode = FALSE, collapsed_introns_width = 0, collapsed_introns = FALSE,
       genomic_region = "", zoom_range = "", viewMode = FALSE, extendLeaders = 0, extendTrailers = 0,
       library = library, unique_align = FALSE, withFrames = TRUE, frames_subset = "all", colors = "R",
       customSequence = "", plot_export_format = "svg", summary_track = FALSE, summary_track_type = "lines",
       kmer = 1, frames_type = "columns", log_scale = FALSE, phyloP = FALSE, mapability = FALSE,
       expression_plot = FALSE, dual_mappers = FALSE, track_ext1 = on)
}

# y values of the frame-coloured traces of track `k` (columns: x, x, NA; 0, v, NA)
ext_track_values <- function(plot, n_tracks) {
  b <- plotly::plotly_build(plot)$x
  axes <- vapply(b$data, function(d) d$yaxis %||% "y", character(1))
  lapply(seq_len(n_tracks), function(k) {
    ax <- if (k == 1) "y" else paste0("y", k)
    ys <- unlist(lapply(b$data[axes == ax], function(d) if (is.numeric(d$y)) d$y), use.names = FALSE)
    ys[!is.na(ys)]
  })
}

test_that("browser: toggle on draws provider values in the main tracks (no extra panel); off or no data = observed", {
  skip_if_not_installed("ORFik")
  df <- ORFik::ORFik.template.experiment()[9:10, ]
  df@listData$Run <- c("R1", "R2")
  tx <- ORFik::loadRegion(df, "mrna")
  cds <- ORFik::loadRegion(df, "cds")
  tx_id <- names(cds)[1]
  libs <- ORFik::bamVarName(df)
  env <- RiboCrypt:::.rc_track_ext_env
  rm(list = ls(env), envir = env)
  # known pattern: 1000 on every third position of the display, only for library R1
  prov <- list(label = "Mock track", version = "b1", track = function(runs, display, organism, tx_id) {
    if (!identical(runs, "R1")) return(NULL)
    pos <- unlist(lapply(seq_along(display), function(i) seq(GenomicRanges::start(display)[i], GenomicRanges::end(display)[i])))
    pos <- pos[seq(1, length(pos), by = 3)]
    data.frame(start = pos, end = pos, value = 1000)
  })
  withr::local_options(RiboCrypt.track_provider = prov)
  # observed coverage: library i has i reads on every position of the transcript
  nt <- unlist(GenomicRanges::tile(unlist(tx[tx_id], use.names = FALSE), width = 1), use.names = FALSE)
  reads <- lapply(1:2, function(i) { g <- nt; g$score <- i; g })
  testthat::local_mocked_bindings(controller_init = function(...) Sys.time(),
                                  get_track_paths = function(dff) reads[seq_len(nrow(dff))],
                                  experimental_feature_enabled = function(...) TRUE, .package = "RiboCrypt")
  build <- function(on) {
    input <- ext_browser_input(libs, tx_id, on)
    controls <- shiny::isolate(RiboCrypt:::click_plot_browser_main_controller(
      input, tx = function() tx, cds = function() cds, libs = function() libs, df = function() df,
      user_info = function() list(is_cellphone = FALSE, width = NULL)))
    ctl <- function() controls
    bottom <- RiboCrypt:::bottom_panel_shiny(ctl)
    plot <- RiboCrypt:::browser_track_panel_shiny(ctl, bottom, list(ns = identity))
    list(controls = controls, bottom = bottom, plot = plot)
  }
  on <- build(TRUE)
  off <- build(FALSE)
  expect_true(on$controls$cov_transform$active)
  expect_identical(on$controls$cov_transform$source, "track_ext")
  expect_false(on$controls$hash_browser == off$controls$hash_browser)   # toggling redraws
  expect_false("track_ext" %in% names(on$bottom$custom_bigwig_panels))   # nothing added at the bottom
  expect_equal(length(on$bottom$bottom_plots), length(off$bottom$bottom_plots))
  v_on <- ext_track_values(on$plot, 2)
  v_off <- ext_track_values(off$plot, 2)
  expect_true(all(v_on[[1]] %in% c(0, 1000)))              # main track 1 = provider pattern
  expect_true(any(v_on[[1]] == 1000))
  expect_false(any(v_off[[1]] == 1000))                    # off: observed coverage
  expect_equal(sort(v_on[[2]]), sort(v_off[[2]]))          # no provider data: observed
  labels <- attr(on$plot, "coverage_export")$labels
  expect_equal(grepl("(observed)", labels, fixed = TRUE), c(FALSE, TRUE))
  expect_false(any(grepl("(observed)", attr(off$plot, "coverage_export")$labels, fixed = TRUE)))
  rm(list = ls(env), envir = env)
})
