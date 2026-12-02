context("empty / loading / dropped / error states, QC example library, bad links (phase 3, T1)")
library(RiboCrypt)

test_that("empty state: card with one sentence, optional button and example", {
  html <- as.character(rc_empty_state("No library chosen. Search a Run above.", icon = "magnifying-glass",
                                      button = shiny::actionButton("x", "Draw heatmap", class = "btn-primary"),
                                      example = list(label = "SRR14421803", href = "?level=qc&run=SRR14421803")))
  expect_match(html, 'class="rc-card rc-empty"', fixed = TRUE)
  expect_match(html, "No library chosen. Search a Run above.", fixed = TRUE)
  expect_match(html, "Draw heatmap", fixed = TRUE)
  expect_match(html, 'href="?level=qc&amp;run=SRR14421803"', fixed = TRUE)
  expect_match(html, 'role="status"', fixed = TRUE)
  plain <- as.character(rc_empty_state("Nothing here."))
  expect_false(grepl("rc-empty-actions", plain, fixed = TRUE))
  # A's tokens, no hard-coded fonts
  css <- paste(unlist(RiboCrypt:::rc_states_css()), collapse = " ")
  expect_match(css, "var(--rc-surface", fixed = TRUE); expect_match(css, "var(--rc-radius", fixed = TRUE)
  expect_false(grepl("font-family", css, fixed = TRUE))
})

test_that("dropped-data line states shown, total and reason; nothing when nothing was dropped", {
  expect_equal(RiboCrypt:::rc_dropped_text(158, 220, "have fewer than 10 reads at this locus"),
               "158 of 220 libraries shown; 62 have fewer than 10 reads at this locus.")
  expect_equal(RiboCrypt:::rc_dropped_text(1126, 5224), "1,126 of 5,224 libraries shown.")
  expect_equal(RiboCrypt:::rc_dropped_text(220, 220, "x"), "")
  expect_equal(RiboCrypt:::rc_dropped_text(NA, 220), "")
  expect_null(rc_dropped_note(10, 10))
  expect_match(as.character(rc_dropped_note(3, 10, "are below the minimum", unit = "loci")), "3 of 10 loci shown; 7 are below the minimum.", fixed = TRUE)
  expect_match(as.character(rc_loading_note("Reading 5,224 libraries at SAMD11 (about 20 s the first time, 2 s afterwards).")),
               "about 20 s the first time", fixed = TRUE)
})

test_that("error state hides the R message behind a disclosure", {
  html <- as.character(rc_error_state(simpleError("subscript out of bounds")))
  expect_match(html, "This plot failed. Try", fixed = TRUE)
  expect_match(html, "<details>", fixed = TRUE)
  expect_match(html, "subscript out of bounds", fixed = TRUE)
  expect_match(html, 'role="alert"', fixed = TRUE)
  expect_false(grepl("<details>", as.character(rc_error_state()), fixed = TRUE))
})

test_that("QC example library: selection first, else the median graded library; option switches it off", {
  t <- data.table::data.table(Run = paste0("SRR", 1:5), frame0_top = c(0.9, NA, 0.5, 0.62, 0.3, 0.8)[1:5])
  t$frame0_top[2] <- 0.8
  expect_equal(RiboCrypt:::rc_qc_example_run(t), "SRR4")   # median of 0.3, 0.5, 0.62, 0.8, 0.9
  s <- rc_subset(list(A = c("SRR9", "SRR4", "SRR1")), "Homo sapiens")
  expect_true(RiboCrypt:::rc_qc_example_run(t, s) %in% c("SRR4", "SRR1"))  # a library of the selection
  expect_equal(RiboCrypt:::rc_qc_example_run(t, rc_subset(list(A = "SRR99"), "Homo sapiens")), "SRR4")
  expect_equal(RiboCrypt:::rc_qc_example_run(data.table::data.table(Run = c("a", "b"))), "a")
  expect_null(RiboCrypt:::rc_qc_example_run(t[0]))
  withr::with_options(list(RiboCrypt.qc_example_library = FALSE), expect_null(RiboCrypt:::rc_qc_example_run(t)))
  expect_match(as.character(RiboCrypt:::rc_qc_example_note()),
               "Example library. Search a Run or study, or click a library anywhere in the app.", fixed = TRUE)
  ui <- as.character(RiboCrypt:::qc_explorer_ui("qc"))
  expect_match(ui, 'id="qc-example_note"', fixed = TRUE)
  expect_match(ui, "Run (SRR...), study or grade", fixed = TRUE)
})

test_that("bad links: unknown level and damaged requests give a notice and a page", {
  n <- RiboCrypt:::rc_bad_link_notice(list(level = "bogus", locus = "xx"))
  expect_equal(n$text, "This link is not valid here (level 'bogus'). Showing Home.")
  expect_equal(n$tab, "home")
  n2 <- RiboCrypt:::rc_bad_link_notice(list(level = "bogus"), home = FALSE)
  expect_equal(n2$text, "This link is not valid here (level 'bogus')."); expect_null(n2$tab)
  expect_match(RiboCrypt:::rc_bad_link_notice(list(level = "single_locus"))$text, "incomplete or damaged")
  expect_null(RiboCrypt:::rc_bad_link_notice(list(level = "qc", run = "SRR1")))
  expect_null(RiboCrypt:::rc_bad_link_notice(list(level = "select")))
  expect_null(RiboCrypt:::rc_bad_link_notice(list(dff = "x", gene = "y")))
  expect_null(RiboCrypt:::rc_bad_link_notice(list()))
})

test_that("pages use the states: translon card, Ortholog auto-draw and button name", {
  src <- paste(deparse(RiboCrypt:::predicted_translons_server), collapse = " ")
  expect_true(grepl("No translon chosen. Click a row in Table, or search a pep ID above (example: pep1).", src, fixed = TRUE))
  ui <- as.character(RiboCrypt:::ortholog_ui("ortholog"))
  expect_match(ui, "Update plot", fixed = TRUE)
  osrc <- paste(deparse(RiboCrypt:::ortholog_server), collapse = " ")
  # the auto-draw goes through the optimizer's "plot when ready" gate (wanted$plot -> plot_trigger())
  expect_true(grepl("wanted$plot <- TRUE", osrc, fixed = TRUE))
  expect_true(grepl("bindEvent(plot_trigger()", osrc, fixed = TRUE))
  expect_true(grepl("RiboCrypt.ortholog_autoplot", osrc, fixed = TRUE))
})
