context("level links without a complete request open the level's page (D-fix 2026-12-03)")
library(RiboCrypt)

test_that("?level=single_locus without locus opens the target page instead of Home", {
  q <- list(level = "single_locus", target = "megabrowser")
  expect_null(suppressWarnings(RiboCrypt:::rc_view_request_from_url(q)))  # no locus: no request
  expect_equal(RiboCrypt:::rc_url_level_fallback(q), list(tab = "MegaBrowser", subtab = NULL))
  expect_equal(RiboCrypt:::rc_url_level_fallback(list(level = "single_locus"))$tab, "MegaBrowser")
  expect_equal(RiboCrypt:::rc_url_level_fallback(list(level = "single_locus", target = "browser"))$tab, "browser")
  expect_equal(RiboCrypt:::rc_url_level_fallback(list(level = "single_locus", mode = "tracks"))$tab, "browser")
  expect_equal(RiboCrypt:::rc_url_level_fallback(list(level = "single_locus", mode = "ortholog"))$tab, "ortholog")
  expect_equal(RiboCrypt:::rc_url_level_fallback(list(level = "single_locus", mode = "heatmap"))$tab, "MegaBrowser")
  # also from the hash part
  expect_equal(RiboCrypt:::rc_url_level_fallback(list(), "#MegaBrowser?level=single_locus&target=browser")$tab, "browser")
})

test_that("level links of pages with sub-tabs keep the sub-tab; unknown / missing levels give NULL", {
  g <- RiboCrypt:::rc_url_level_fallback(list(level = "global", tab = "Differential"))
  expect_equal(g, list(tab = "global", subtab = list(id = "global-tabs", selected = "Differential")))
  expect_equal(RiboCrypt:::rc_url_level_fallback(list(level = "qc")), list(tab = "qc", subtab = NULL))
  expect_null(RiboCrypt:::rc_url_level_fallback(list()))
  expect_null(RiboCrypt:::rc_url_level_fallback(list(level = "nonsense")))
  expect_null(RiboCrypt:::rc_url_level_fallback(list(level = "")))
  expect_equal(RiboCrypt:::rc_url_level_fallback(list(level = "select", tab = "Browse"))$tab, "browser")
})

test_that("complete level links still become requests on the right tab (global Differential, qc)", {
  r <- RiboCrypt:::rc_view_request_from_url(list(level = "global", tab = "Differential"))
  expect_true(RiboCrypt:::is_rc_view_request(r))
  expect_equal(RiboCrypt:::rc_view_request_tab(r), "global")
  expect_equal(r$tab, "Differential")
  r <- RiboCrypt:::rc_view_request_from_url(list(level = "qc"))
  expect_equal(RiboCrypt:::rc_view_request_tab(r), "qc")
  r <- RiboCrypt:::rc_view_request_from_url(list(level = "single_locus", target = "megabrowser", locus = "ATF4"))
  expect_equal(RiboCrypt:::rc_view_request_tab(r), "MegaBrowser")
})

test_that("the app applies the fallback when the URL gives no request", {
  src <- paste(deparse(RiboCrypt:::RiboCrypt_app), collapse = "\n")
  expect_true(grepl("rc_url_level_fallback(url_query, url_hash)", src, fixed = TRUE))
})
