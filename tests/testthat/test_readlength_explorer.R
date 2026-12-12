# Read-length and offset explorer (phase 3 F3.1): data layer on a constructed table, plots, module.

rl_toy <- function() {
  # 6 libraries, 3 studies; lengths 28 (periodic), 29 (periodic), 31 (flat), 21 (rare: one library)
  runs <- paste0("R", 1:6)
  one <- function(run, l, n, f0, off) data.table::data.table(Run = run, mapper = "all", read_length = l, psites = n, frame0 = n * f0,
                                                             frame1 = n * (1 - f0) / 2, frame2 = n * (1 - f0) / 2, offset = -off)
  len <- data.table::rbindlist(c(
    lapply(runs, function(r) one(r, 28L, 600, 0.7, 12L)),
    lapply(runs, function(r) one(r, 29L, 300, 0.6, if (r == "R6") 13L else 12L)),
    lapply(runs, function(r) one(r, 31L, 100, 0.34, 13L)),
    list(one("R1", 21L, 1000, 0.5, 12L))))
  qc <- data.table::data.table(Run = runs, study = rep(c("P1", "P2", "P3"), each = 2), grade = c("A", "A", "B", "B", "D", "C"),
                               INHIBITOR = c("chx", "chx", "", "", "harr", "harr"), register_bad = FALSE, best_frame_top = 0L,
                               psites_unique = 1e6, psites_all = 1e6)
  list(lengths = len, table = qc, organism = "Homo sapiens", key = "toy", source = "frames")
}

test_that("matrices: share, frame-0 share, positive offsets, depth", {
  d <- rl_toy()
  m <- readlength_explorer_matrices(d$lengths, "all")
  expect_equal(dim(m$share), c(6L, 4L)); expect_equal(colnames(m$share), c("21", "28", "29", "31"))
  expect_equal(unname(m$share["R2", "28"]), 60); expect_equal(unname(m$share["R1", "21"]), 50)
  expect_true(is.na(m$share["R2", "21"]))
  expect_equal(unname(m$frame0["R3", "28"]), 0.7); expect_equal(unname(m$offset["R6", "29"]), 13)
  expect_equal(unname(m$depth["R1"]), 2000)
  expect_equal(unname(m$best0["R1", "31"]), 1)
  expect_equal(rownames(readlength_explorer_matrices(d$lengths, "all", c("R3", "R1", "zz"))$share), c("R3", "R1"))
  expect_equal(nrow(readlength_explorer_matrices(d$lengths, "unique")$share), 0L)
  # 21 nt is used by 1 of 6 libraries: kept (0.5 % rule needs one library here), dropped when 1 library in 300 uses it
  expect_equal(readlength_explorer_lengths(d$lengths), c(21L, 28L, 29L, 31L))
  big <- data.table::rbindlist(lapply(1:300, function(i) data.table::copy(d$lengths[Run == "R2"])[, Run := paste0("X", i)]))
  expect_equal(readlength_explorer_lengths(rbind(big, d$lengths[Run == "R1"])), c(28L, 29L, 31L))
})

test_that("rows, order and binning: known main length, weighted frame share, modal offset, no bin across groups", {
  d <- rl_toy()
  m <- readlength_explorer_matrices(d$lengths, "all")
  r <- readlength_explorer_rows(m, d$table)
  expect_equal(r$main_length, c(21L, 28L, 28L, 28L, 28L, 28L))
  expect_equal(r$inhibitor, c("chx", "chx", "none", "none", "initiation", "initiation"))
  o <- readlength_explorer_order(r, "inhibitor", "main_length")
  expect_equal(unique(o$group), c("none", "chx", "initiation"))
  expect_equal(r$Run[o$order][1:2], c("R3", "R4"))
  b1 <- readlength_explorer_bin(m, o, 100L)
  expect_equal(b1$k, 1L); expect_equal(unlist(b1$runs), r$Run[o$order])
  b <- readlength_explorer_bin(m, o, 3L)
  expect_equal(b$k, 2L); expect_equal(b$n, c(2L, 2L, 2L)); expect_equal(b$group, c("none", "chx", "initiation"))
  expect_equal(b$runs[[2]], c("R1", "R2"))
  # chx bin: R1 has 21 nt (50 %), R2 does not: mean share over the two libraries = 25
  expect_equal(unname(b$share[2, "21"]), 25)
  expect_equal(unname(b$frame0[2, "28"]), 0.7)
  expect_equal(unname(b$offset[3, "29"]), 12)     # R5 12, R6 13: tie -> the smaller
  expect_true(is.na(b$share[1, "21"]))
  o2 <- readlength_explorer_order(r, "none", "depth")
  expect_equal(r$Run[o2$order][1], "R1")
  expect_error(readlength_explorer_order(r, "study", "nope"), "unknown sort key")
})

test_that("trust table: study medians and verdicts", {
  d <- rl_toy()
  m <- readlength_explorer_matrices(d$lengths, "all")
  t <- readlength_explorer_trust(m, d$table$study)
  expect_equal(t$read_length, c(21L, 28L, 29L, 31L))
  expect_equal(t$verdict, c("rare", "trusted", "trusted", "weak"))
  expect_equal(t[read_length == 28]$frame0, 0.7); expect_equal(t[read_length == 28]$n_studies, 3L)
  expect_equal(t[read_length == 29]$offset, 12); expect_equal(t[read_length == 29]$offset_agree, 5 / 6)
  expect_equal(t[read_length == 28]$share, 60)   # P1 median of 30 and 60 = 45, P2 = P3 = 60
  expect_equal(t[read_length == 31]$libs_frame0_best, 1)
})

test_that("plots build for every value and carry the row index for clicks", {
  d <- rl_toy()
  m <- readlength_explorer_matrices(d$lengths, "all"); r <- readlength_explorer_rows(m, d$table)
  b <- readlength_explorer_bin(m, readlength_explorer_order(r, "study", "main_length"), 100L)
  for (v in c("share", "frame0", "offset")) {
    p <- plotly::plotly_build(readlength_explorer_heatmap(b, v, r))
    expect_equal(p$x$data[[1]]$type, "heatmap")
    expect_equal(as.character(p$x$data[[1]]$y), readlength_explorer_row_labels(b, r))
  }
  expect_match(readlength_explorer_row_labels(b, r)[1], "<b>R1</b> · P1 · P1", fixed = TRUE)
  expect_match(plotly::plotly_build(readlength_explorer_heatmap(b, "share", r))$x$data[[1]]$text[1, 2], "of P-sites")
  p <- plotly::plotly_build(readlength_explorer_trust_plot(readlength_explorer_trust(m, r$study)))
  expect_true(length(p$x$data) >= 3L)
  expect_equal(length(readlength_explorer_offset_scale()), 16L)
})

test_that("module: selection, quality filter, grouping, click -> library callback", {
  d <- rl_toy()
  opened <- NULL
  sub <- shiny::reactiveVal(NULL)
  shiny::testServer(readlength_explorer_server, args = list(data = shiny::reactive(d), subset = sub, on_run = function(r) opened <<- r, max_rows = 3L), {
    session$setInputs(value = "share", group_by = "study", sort_by = "main_length", mapper = "all", quality = "off")
    expect_equal(output$title, "Read lengths and P-site offsets · Homo sapiens")
    expect_equal(nrow(mats()$share), 6L)
    expect_equal(trust()$verdict, c("rare", "trusted", "trusted", "weak"))
    expect_match(as.character(output$status$html), "<b>6</b>\\s+libraries from 3 studies shown")
    expect_equal(binned()$k, 2L)
    expect_match(as.character(output$heat_note$html), "one row = 2 neighbouring libraries")
    expect_match(as.character(output$verdicts$html), "Trusted")
    sub(rc_subset(list(a = c("R1", "R2"), b = c("R3", "R4")), "Homo sapiens")); session$flushReact()
    session$setInputs(group_by = "selection")
    expect_equal(nrow(mats()$share), 4L)
    expect_equal(binned()$group, c("a", "b"))
    # a click on a heatmap row opens the middle library of the bin
    expect_equal(readlength_explorer_clicked_run(binned(), rows(), readlength_explorer_row_labels(binned(), rows())[2]), "R3")
    expect_null(readlength_explorer_clicked_run(binned(), rows(), "nope"))
    session$setInputs(mapper = "unique")
    expect_error(trust(), "No stored read-length table")
  })
  expect_null(opened)
})

test_that("QA3-08: the per-length CSV starts with collection, scope, aggregation and version lines", {
  d <- rl_toy()
  sub <- shiny::reactiveVal(NULL)
  shiny::testServer(readlength_explorer_server, args = list(data = shiny::reactive(d), subset = sub,
                                                            collection = shiny::reactive("all_samples-Homo_sapiens")), {
    session$setInputs(value = "share", group_by = "study", sort_by = "main_length", mapper = "unique", quality = "off")
    session$setInputs(mapper = "all")
    f <- output$download
    tab <- rc_export_read_csv(f)
    prov <- attr(tab, "provenance")
    expect_identical(prov[["collection"]], "all_samples-Homo_sapiens")
    expect_match(prov[["source"]], "^RiboCrypt ")
    expect_match(prov[["content"]], "scope: all libraries of the collection", fixed = TRUE)
    expect_match(prov[["content"]], "reads: all mappers", fixed = TRUE)
    expect_match(prov[["normalisation"]], "the study is the unit", fixed = TRUE)
    expect_identical(prov[["libraries"]], "6"); expect_identical(prov[["studies"]], "3")
    expect_true("read_length" %in% names(tab))
    sub(rc_subset(list(a = c("R1", "R2")), "Homo sapiens", label = "PRJ sel")); session$flushReact()
    prov <- attr(rc_export_read_csv(output$download), "provenance")
    expect_match(prov[["content"]], "the current selection 'PRJ sel'", fixed = TRUE)
    expect_identical(prov[["selection"]], "PRJ sel")
  })
})
