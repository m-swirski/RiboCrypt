# QA round 3 (2026-12-12, live report on d2a44bc)

test_that("QA3-01: result permalinks without a subset say scope=all and block the saved-selection restore", {
  r <- rc_view_request("codon_atlas", NULL, tab = "positions")
  url <- app_share_link_url(r, collection = "all_samples-Homo_sapiens", explicit_scope = TRUE)
  expect_match(url, "scope=all", fixed = TRUE)
  q <- shiny::parseQueryString(sub("^[^?]*\\?", "", url))
  expect_true(rc_select_restore_url_has_selection(q))
  expect_false(rc_select_restore_allowed(0L, url_selection = rc_select_restore_url_has_selection(q), first = TRUE))
  # the CSV "# view" / methods link is a result link too
  prov <- rc_export_provenance(page = "Codon atlas", collection = "all_samples-Homo_sapiens", request = r)
  expect_match(rc_export_link(prov)$url, "scope=all", fixed = TRUE)
  # a link with a subset carries the subset, not scope
  s <- rc_subset(list(A = c("SRR1", "SRR2")), organism = "Homo sapiens", label = "A")
  rs <- rc_view_request("codon_atlas", s)
  expect_false(grepl("scope=", app_share_link_url(rs, explicit_scope = TRUE), fixed = TRUE))
  # address-bar URLs (ordinary entry) stay resumable
  expect_false(grepl("scope=", app_share_link_url(r, collection = "x"), fixed = TRUE))
  # the link still opens the same view
  back <- app_share_link_parse(url)
  expect_identical(back$request$tab, "positions")
  expect_null(back$request$subset)
})
