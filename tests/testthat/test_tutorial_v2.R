# Tutorial v2 (PLAN_PHASE2.md section 8): markdown sections, word limits, state links.

test_that("tutorial v2.1: question recipes first, seven page sections (<= 150 words, 2-3 links), glossary", {
  s <- tutorial_v2_sections()
  pages <- c("Select", "Single locus", "Meta-loci", "Global / differential", "Translons", "QC", "Share a view")
  expect_identical(s$section, c("Start with a question", pages, "Glossary"))
  p <- s[section %in% pages]
  expect_true(all(p$words <= 150), info = paste(p$section, p$words, collapse = "; "))
  n <- lengths(p$links)
  expect_true(all(n >= 2 & n <= 3), info = paste(p$section, n, collapse = "; "))
  # five recipes, one state link each; glossary without links
  expect_length(s[section == "Start with a question"]$links[[1]], 5L)
  expect_true(s[section == "Start with a question"]$words <= 260)
  expect_length(s[section == "Glossary"]$links[[1]], 0L)
  expect_true(s[section == "Glossary"]$words <= 200)
  md <- paste(readLines(tutorial_v2_file(), warn = FALSE), collapse = "\n")
  for (term in c("Library", "Selection", "Group", "P-site", "Frame", "CPM", "Translon", "TI library", "Grade"))
    expect_true(grepl(paste0("- **", term, "**:"), md, fixed = TRUE), info = term)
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
    if (is_rc_view_request(r)) expect_true(rc_view_request_tab(r) %in% c(rc_level_tabs(), "Observatory", "browser", "ortholog", "Samples"), info = u)
    expect_null(RiboCrypt:::rc_bad_link_notice(q), info = u)
  }
})

test_that("tutorial renders to HTML with section anchors for the help buttons", {
  html <- tutorial_v2_html()
  expect_match(html, '<h2 id="single-locus">Single locus</h2>', fixed = TRUE)
  expect_match(html, 'href="?level=qc&amp;run=SRR14421803"', fixed = TRUE)
  expect_false(grepl("<iframe", html, fixed = TRUE))
  ids <- tutorial_v2_sections()$id
  expect_true(all(tutorial_help_anchors() %in% ids))
  # one help key per page (phase 3, T8)
  expect_true(all(c("select", "single-locus", "meta-loci", "global", "translons", "qc", "data", "share") %in% names(tutorial_help_anchors())))
  expect_identical(tutorial_slug("Global / differential"), "global-differential")
  ui <- htmltools::renderTags(tutorial_ui("tutorial"))$html
  expect_match(ui, 'data-value="tutorial"', fixed = TRUE)
})

# ---- Phase 3, T8: "?" popovers and the first-visit strip ----
test_that("help popovers: every section has a short intro; '?' no longer leaves the page", {
  intros <- RiboCrypt:::tutorial_help_intros()
  expect_setequal(names(intros), tutorial_v2_sections()$id)
  words <- vapply(intros, function(x) length(strsplit(x$text, "\\s+")[[1]]), integer(1))
  expect_true(all(words >= 5 & words <= 75), info = paste(names(words), words, collapse = "; "))
  expect_false(any(grepl("\\*\\*|\\]\\(", vapply(intros, `[[`, character(1), "text"))))   # no markdown left
  expect_match(intros[["translons"]]$text, "^Translons are translated open reading frames")
  expect_equal(RiboCrypt:::tutorial_v2_intro("One. Two (a, b, ...), three. Four.\n\nNext paragraph."), "One. Two (a, b, ...), three. Four.")
  expect_equal(RiboCrypt:::tutorial_v2_intro("A b c. D e f. G h i.", max_words = 6L), "A b c. D e f.")
  js <- htmltools::renderTags(RiboCrypt:::helper_button_redirect_call())$head
  expect_match(js, "rcTutorialIntros", fixed = TRUE)
  expect_match(js, "window.rcHelp.open(", fixed = TRUE)
  btn <- as.character(RiboCrypt:::rc_help_button("qc"))
  expect_match(btn, "fakeClick(&#39;tutorial&#39;, &#39;qc&#39;)", fixed = TRUE)
  expect_error(RiboCrypt:::rc_help_button("nope"))
  expect_true(all(RiboCrypt:::rc_help_sections() %in% names(tutorial_help_anchors())))
  tab <- RiboCrypt:::rc_with_share_link(shiny::tabPanel("x", "body"), "share_qc")
  expect_match(as.character(tab), "rc-help-btn", fixed = TRUE)
  expect_false(grepl("rc-help-btn", as.character(RiboCrypt:::rc_with_share_link(shiny::tabPanel("x", "body"), "share_other")), fixed = TRUE))
})

test_that("first-visit strip: text, example link, remembered in localStorage with try / catch, not on shared links", {
  html <- as.character(RiboCrypt:::rc_onboarding_strip())
  expect_match(html, 'id="rc-onboarding"', fixed = TRUE); expect_match(html, "hidden", fixed = TRUE)
  for (t in c("New here?", "Pick a species (Home)", "Pick libraries (Select, optional)", "Search a gene",
              "Switch views in the menu.", "Show me an example", "Got it")) expect_match(html, t, fixed = TRUE)
  ex <- RiboCrypt:::rc_onboarding_example()
  r <- rc_view_request_from_url(shiny::parseQueryString(ex), "")
  expect_equal(r$target, "megabrowser"); expect_equal(r$locus$id, "ENST00000337304")
  expect_true(ex %in% unlist(tutorial_v2_sections()$links))          # the same link as recipe 1 of the tutorial
  js <- paste(readLines(system.file("js", "rc_onboarding.js", package = "RiboCrypt"), warn = FALSE), collapse = "\n")
  expect_match(js, "rc_onboarding_v1", fixed = TRUE)
  expect_match(js, "try { return window.localStorage.getItem(KEY)", fixed = TRUE)
  expect_match(js, "try { window.localStorage.setItem(KEY", fixed = TRUE)
  expect_match(js, "(level|motif)=", fixed = TRUE)
  expect_true(grepl("rc_onboarding_server", paste(deparse(RiboCrypt:::rc_flow_server), collapse = " "), fixed = TRUE))
  expect_true(grepl("RiboCrypt.onboarding", paste(deparse(RiboCrypt:::rc_onboarding_server), collapse = " "), fixed = TRUE))
})
