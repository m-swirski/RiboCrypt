# Contact page: top-level tab right of the Tutorial (page_contact.R)

test_that("Contact page names the creators, affiliations, feedback form and community", {
  tab <- contact_ui("contact")
  expect_identical(tab$attribs$`data-value`, "contact")
  expect_identical(tab$attribs$title, "Contact")
  html <- as.character(htmltools::renderTags(tab)$html)
  for (txt in c("Micha\u0142 \u015awirski", "H\u00e5kon Tjeldnes", "University of Oslo", "University of Warsaw",
                "Discord", "on request"))
    expect_true(grepl(txt, html, fixed = TRUE), info = txt)
  # the name in the Community card is the mail link (no separate address line); no Discord invite link
  expect_true(grepl("<a href=\"mailto:michal.swirski@uw.edu.pl\">Micha\u0142 \u015awirski</a>.", html, fixed = TRUE))
  expect_identical(lengths(regmatches(html, gregexpr("michal.swirski@uw.edu.pl", html, fixed = TRUE))), 1L)
  expect_identical(lengths(regmatches(html, gregexpr("H\u00e5kon Tjeldnes", html, fixed = TRUE))), 1L)  # named once
  expect_false(grepl("discord[.]gg|discord[.]com/invite", html))
  expect_false(grepl("<iframe", html, fixed = TRUE))
})

test_that("Contact page: every external link opens in a new tab with rel=noopener; feedback goes to the form", {
  html <- as.character(htmltools::renderTags(contact_ui("contact"))$html)
  a <- regmatches(html, gregexpr("<a [^>]*>", html))[[1]]
  a <- a[grepl("href=\"https?://", a)]
  expect_length(a, length(rc_contact_links()))
  expect_true(all(grepl("target=\"_blank\"", a, fixed = TRUE)))
  expect_true(all(grepl("rel=\"noopener\"", a, fixed = TRUE)))
  fb <- a[grepl("id=\"contact-feedback\"", a, fixed = TRUE)]
  expect_length(fb, 1L)
  expect_true(grepl("href=\"https://forms.gle/PXcLZGMdJtCqWdvQ9\"", fb, fixed = TRUE))
  expect_true(grepl("btn btn-primary", fb, fixed = TRUE))
})

test_that("Contact is the navbar tab directly right of the Tutorial and has a back-link name", {
  # R/ sources exist in a source checkout only (as in test_ui_icons.R)
  r_dir <- testthat::test_path("..", "..", "R")
  if (!file.exists(file.path(r_dir, "RiboCrypt_app.R"))) r_dir <- ""
  skip_if(!nzchar(r_dir), "package R sources not available")
  src <- readLines(file.path(r_dir, "RiboCrypt_app.R"), warn = FALSE)
  i <- grep("^\\s*tutorial_ui\\(\"tutorial\"", src)
  expect_length(i, 1L)
  expect_match(src[i + 1L], "^\\s*contact_ui\\(\"contact\"\\)")
  expect_identical(unname(rc_back_link_tab_names()["contact"]), "Contact")
  expect_false("contact" %in% names(rc_legacy_tab_redirects()))
})

test_that("Contact hides the context bar, the back-link and the first-visit strip (as Home hides the bar)", {
  css <- as.character(rc_header_styling())
  expect_true(grepl("body[data-rc-tab='home'] .rc-context-bar, body[data-rc-tab='contact'] .rc-context-bar { display: none; }",
                    css, fixed = TRUE))
  expect_true(grepl("body[data-rc-tab='contact'] .rc-onboarding { display:none; }", rc_onboarding_css(), fixed = TRUE))
  expect_false(grepl("data-rc-tab='home'] .rc-onboarding", rc_onboarding_css(), fixed = TRUE))  # the strip stays on Home
  expect_true(grepl("body[data-rc-tab='contact'] #rc-back-holder { display: none; }", rc_back_link_css(), fixed = TRUE))
  expect_false("contact" %in% rc_context_gene_tabs())
})
