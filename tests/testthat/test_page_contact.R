# Contact page: top-level tab right of the Tutorial (page_contact.R)

test_that("Contact page names the creators, affiliations, feedback form and community", {
  tab <- contact_ui("contact")
  expect_identical(tab$attribs$`data-value`, "contact")
  expect_identical(tab$attribs$title, "Contact")
  html <- as.character(htmltools::renderTags(tab)$html)
  for (txt in c("Michał Świrski", "Håkon Tjeldnes", "University of Oslo", "University of Warsaw",
                "Discord", "on request"))
    expect_true(grepl(txt, html, fixed = TRUE), info = txt)
  # no address or invite link that the project did not give
  expect_false(grepl("mailto:|discord\\.gg|discord\\.com/invite", html))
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
