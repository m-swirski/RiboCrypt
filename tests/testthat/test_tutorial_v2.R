# Tutorial v2 (PLAN_PHASE2.md section 8): markdown sections, word limits, state links.

test_that("tutorial has the seven sections, each <= 150 words with 2-3 relative state links", {
  s <- tutorial_v2_sections()
  expect_identical(s$section, c("Select", "Single locus", "Meta-loci", "Global / differential", "Translons", "QC",
                                "Share a view"))
  expect_true(all(s$words <= 150), info = paste(s$section, s$words, collapse = "; "))
  n <- lengths(s$links)
  expect_true(all(n >= 2 & n <= 3), info = paste(s$section, n, collapse = "; "))
  links <- unlist(s$links)
  expect_true(all(startsWith(links, "?")))           # relative: work on any host
  expect_false(any(grepl("png|jpg|iframe", readLines(tutorial_v2_file()), ignore.case = TRUE)))
})

test_that("every tutorial link parses to a view request or a collection", {
  cols <- c("all_samples-Homo_sapiens", "all_samples-Saccharomyces_cerevisiae")
  for (u in unlist(tutorial_v2_sections()$links)) {
    q <- shiny::parseQueryString(u)
    r <- rc_view_request_from_url(q, "")
    expect_true(is_rc_view_request(r) || !is.null(rc_url_collection(q, cols)), info = u)
    if (is_rc_view_request(r)) expect_true(rc_view_request_tab(r) %in% c(rc_level_tabs(), "Observatory", "ortholog", "Samples"), info = u)
  }
})

test_that("tutorial renders to HTML with section anchors for the help buttons", {
  html <- tutorial_v2_html()
  expect_match(html, '<h2 id="single-locus">Single locus</h2>', fixed = TRUE)
  expect_match(html, 'href="?level=qc&amp;run=SRR14421803"', fixed = TRUE)
  expect_false(grepl("<iframe", html, fixed = TRUE))
  ids <- tutorial_v2_sections()$id
  expect_true(all(tutorial_help_anchors() %in% ids))
  expect_identical(tutorial_slug("Global / differential"), "global-differential")
  ui <- htmltools::renderTags(tutorial_ui("tutorial"))$html
  expect_match(ui, 'data-value="tutorial"', fixed = TRUE)
})
