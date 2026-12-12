# QA round 6 (2026-12-12) 08: all explainability layers unchecked must stay "none" (plot, hash, link),
# not fall back to the defaults. A Shiny checkbox group with nothing checked reports NULL.

test_that("QA6-08: explicit empty layer selection is kept, a never-reported input gives defaults", {
  defaults <- RiboCrypt:::explain_layer_defaults()
  shiny::testServer(function(input, output, session) {}, {
    # input not reported yet (settings not rendered): defaults
    expect_equal(RiboCrypt:::explain_layers_selected(input), defaults)
    session$setInputs(explain_mode = TRUE, explain_layers = c("plddt", "status"))
    expect_equal(RiboCrypt:::explain_layers_selected(input), c("plddt", "status"))
    session$setInputs(explain_layers = NULL)  # user unchecked everything
    expect_identical(RiboCrypt:::explain_layers_selected(input), character())
    expect_match(paste(RiboCrypt:::explain_url_params(input, enabled = TRUE), collapse = "&"),
                 "explain_layers=none", fixed = TRUE)
    none_hash <- RiboCrypt:::explain_hash(input, enabled = TRUE)
    session$setInputs(explain_layers = defaults)
    expect_false(identical(none_hash, RiboCrypt:::explain_hash(input, enabled = TRUE)))
  })
  # plain-list inputs (unit tests, links): named NULL = explicit none, absent = defaults
  expect_identical(RiboCrypt:::explain_layers_selected(list(explain_mode = TRUE, explain_layers = NULL)), character())
  expect_equal(RiboCrypt:::explain_layers_selected(list(explain_mode = TRUE)), defaults)
  # the exon strip is not switched on by the (unselected) default "exons" layer
  grl <- GenomicRanges::GRangesList(TX1 = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 10), "+"))
  inp <- list(explain_mode = TRUE, explain_layers = NULL, exon_strip = FALSE, tx = "TX1")
  expect_false(RiboCrypt:::exon_strip_controller(inp, grl)$active)
})
