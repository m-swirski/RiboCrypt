library(GenomicRanges)
library(data.table)

# R5-04/05/07/09: window evidence card, residual lane, one-study label, export + manifest
make_r5_store <- function() {
  dir <- tempfile("explain_store_r5")
  dir.create(dir)
  fst::write_fst(data.frame(transcript = "TX1", gene = "G1", n = 200L, cs = 11L, ce = 190L,
                            w_from = 1L, w_to = 3L, l_from = 1L, l_to = 1L, p_from = 1L, p_to = 1L,
                            f_from = 1L, f_to = 1L), file.path(dir, "index.fst"))
  fst::write_fst(data.frame(start = c(1L, 11L, 101L), end = c(10L, 100L, 200L), region = 1:3,
                            status = c(1L, 2L, 3L), type = c(NA, 1L, NA), O = c(5, 500, 50), E = c(5, 250, 60),
                            usable_frac = c(1, 0.9, 1), status_all = c(1L, 1L, 3L), type_all = NA_integer_,
                            O_all = c(5, 520, 55), E_all = c(5, 260, 60), note = c(NA, 1L, NA),
                            terms = c(0L, 1L, 0L)), file.path(dir, "windows.fst"))
  fst::write_fst(data.frame(start = 50L, end = 58L), file.path(dir, "lowmap.fst"))
  fst::write_fst(data.frame(codon = 1L, plddt = 950L), file.path(dir, "plddt.fst"))
  fst::write_fst(data.frame(s = 1L, e = 2L, ftype = 1L, note = "test"), file.path(dir, "features.fst"))
  saveRDS(list(organism = "Homo sapiens", version = "vTEST", built = "2026-12-12",
               annotation = "toy annotation",
               status_levels = c("understood", "not understood", "study-specific"),
               status_colors = c("understood" = "#a1d99b", "not understood" = "#de2d26", "study-specific" = "#fd8d3c"),
               region_levels = c("leader", "CDS", "trailer"), type_levels = "CDS density bump",
               note_levels = "internal start isoform (CAGE)", term_levels = c("3'UTR RNA term", "D3"),
               ftype_levels = "domain", feature_lanes = list("Domains" = "domain")),
          file.path(dir, "meta.rds"))
  RiboCrypt:::explain_store_open(dir)
}
tx <- GRanges("chr1", IRanges(c(1001, 1401), c(1100, 1500)), "+")
display <- GRangesList(TX1 = GRanges("chr1", IRanges(1001, 1500), "+"))

r5_locus <- function(store, layers) {
  explain <- list(active = TRUE, ids = "TX1", layers = layers, tx_exons = GRangesList(TX1 = tx),
                  observed = list(study = "STUDY_A", n_libraries = 4L, unique = TRUE, dual = FALSE))
  RiboCrypt:::explain_locus_data(explain, display, store)
}

test_that("R5-07: replication label uses only what the store has, and says so", {
  r <- RiboCrypt:::explain_window_replication(c("study-specific", "understood", NA, "understood"),
                                              c("study-specific", "understood", NA, "not understood"))
  expect_equal(r$label, c("one study (model class study-specific)", "not flagged as one-study", "unknown",
                          "not flagged as one-study; mapper-sensitive"))
  expect_match(r$detail[4], "all mappers \\(not understood\\)")
  expect_match(r$limit, "no per-study counts or replication halves")
})

test_that("R5-04: click payload round trip and window evidence from the store", {
  store <- make_r5_store()
  ex <- r5_locus(store, c("status"))
  cd <- RiboCrypt:::explain_window_customdata(ex$status)
  expect_equal(cd[ex$status$start == 11][1], "rcexplain|TX1|11")
  expect_equal(RiboCrypt:::explain_window_click_parse("rcexplain|TX1|11"), list(tx = "TX1", start = 11L))
  expect_null(RiboCrypt:::explain_window_click_parse("other|TX1|11"))
  expect_null(RiboCrypt:::explain_window_click_parse("rcexplain|TX1|x"))
  expect_null(RiboCrypt:::explain_window_click_parse(NULL))
  # status traces carry the payload
  p <- RiboCrypt:::explain_status_panel(ex, display)
  expect_true(any(unlist(lapply(p$x$data, `[[`, "customdata")) == "rcexplain|TX1|11"))
  expect_true(any(grepl("Replication: ", unlist(lapply(p$x$data, `[[`, "hovertext")))))
  ev <- RiboCrypt:::explain_window_lookup(store, "TX1", 11L)
  expect_equal(ev$status, "not understood"); expect_equal(ev$type, "CDS density bump")
  expect_equal(ev$O, 500); expect_equal(ev$E, 250); expect_equal(ev$log2oe, log2(501 / 251))
  expect_equal(ev$terms, "3'UTR RNA term"); expect_equal(ev$note, "internal start isoform (CAGE)")
  expect_match(ev$replication, "mapper-sensitive")
  ev3 <- RiboCrypt:::explain_window_lookup(store, "TX1", 101L)
  expect_equal(ev3$replication, "one study (model class study-specific)")
  expect_null(RiboCrypt:::explain_window_lookup(store, "TX1", 999L))
  html <- as.character(RiboCrypt:::explain_window_card_ui(ev))
  for (k in c("Status", "Type", "Observed O", "Expected E", "O/E", "E terms applied", "Notes", "Replication halves"))
    expect_match(html, k, fixed = TRUE)
})

test_that("R5-05: residual lane is optional, signed and clamped", {
  store <- make_r5_store()
  ex <- r5_locus(store, c("status", "expected"))
  expect_false("explain_residual" %in% names(RiboCrypt:::explain_bottom_panels(ex, display)))
  ex <- r5_locus(store, c("residual"))
  expect_equal(nrow(ex$status), 0)
  panels <- RiboCrypt:::explain_bottom_panels(ex, display)
  expect_true("explain_residual" %in% names(panels))
  tr <- panels$explain_residual$x$data
  bars <- Filter(function(t) identical(t$type, "bar"), tr)
  expect_setequal(vapply(bars, `[[`, "", "name"), c("excess", "deficit"))
  expect_true(any(grepl("log2 O/E = 1.00", unlist(lapply(bars, `[[`, "hovertext")))))
  expect_true(all(unlist(lapply(bars, `[[`, "y")) <= 0.45))
  expect_true("residual" %in% RiboCrypt:::explain_layer_choices())
  expect_equal(RiboCrypt:::explain_layers_decode("status,residual"), c("status", "residual"))
  expect_match(RiboCrypt:::explain_lane_role("O/E"), "Residual")
})

test_that("R5-09: export table + manifest of the visible windows, no code in the link", {
  store <- make_r5_store()
  ex <- r5_locus(store, c("status", "residual", "exons"))
  tab <- RiboCrypt:::explain_export_table(ex)
  expect_equal(nrow(tab), nrow(ex$windows))
  expect_true(all(c("transcript", "tx_start", "status", "O", "E", "log2_O_over_E", "O_minus_E", "E_terms",
                    "note", "status_all_mappers", "replication") %in% names(tab)))
  lines <- RiboCrypt:::explain_export_csv(ex, link = "https://x.org/?gene=G1&experimental_code=DUMMY123&tx=TX1",
                                          time = as.POSIXct("2026-12-12 12:00:00", tz = "UTC"))
  man <- lines[startsWith(lines, "# ")]
  expect_true(any(man == "# store version: vTEST"))
  expect_true(any(man == "# transcripts: TX1"))
  expect_true(any(man == "# layers: status;residual;exons"))
  expect_true(any(grepl("^# observed cohort: STUDY_A \\(4 libraries\\), unique mappers", man)))
  expect_true(any(grepl("^# E fitting cohort: ", man)))
  expect_true(any(grepl("^# replication: .*no per-study counts", man)))
  expect_false(any(grepl("DUMMY123", lines)))
  expect_true(any(grepl("^# link: https://x.org/\\?gene=G1&", man)))
  body <- utils::read.csv(text = lines[!startsWith(lines, "# ")])
  expect_equal(nrow(body), nrow(tab))
  expect_equal(nrow(RiboCrypt:::explain_export_table(list(windows = NULL))), 0)
})

test_that("R5-04/09: server gives no data while locked", {
  store <- make_r5_store()
  ex <- r5_locus(store, c("status"))
  shiny::testServer(function(input, output, session) {
    explain_window_server(input, output, session, shiny::reactive(list(explain_data = ex)))
  }, {
    session$setInputs(explain_window_click = "rcexplain|TX1|11")
    f <- output$explain_export
    expect_match(paste(readLines(f), collapse = "\n"), "locked")
  })
})
