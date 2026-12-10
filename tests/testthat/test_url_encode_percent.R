# Share links encode values that already contain "%xx" (utils::URLencode skips them unless repeated = TRUE): a study
# or label like "a#b%29" used to reach the URL with a raw "#", which cut the link at the hash. Found by the
# property test test_property_view_request_url.R (rc_testing_review 2026-12-10).
test_that("view request URLs encode values that look already encoded", {
  r <- rc_view_request("global", study = "PRJ#1%29 x&y")
  url <- rc_view_request_url(r)
  expect_false(grepl("#", url, fixed = TRUE))
  back <- rc_view_request_from_query(shiny::parseQueryString(sub("^\\?", "", url)))
  expect_identical(back$study, "PRJ#1%29 x&y")
})

test_that("app share links round-trip values that look already encoded", {
  r <- rc_view_request("global", study = "a%41#b")
  url <- app_share_link_url(r, base = "https://example.org/")
  expect_false(grepl("#", url, fixed = TRUE))
  expect_identical(app_share_link_parse(url)$request$study, "a%41#b")
})
