# Ribosome loader (R/rc_loader.R): rc_spinner() keeps shinycssloaders' show/hide structure and swaps the loader
test_that("rc_spinner puts the ribosome loader where the shinycssloaders spinner was", {
  out <- rc_spinner(shiny::plotOutput("p"), color = "#0dc5c1", loader = "polysome")
  html <- as.character(out)
  expect_match(html, "shiny-spinner-output-container", fixed = TRUE)
  expect_match(html, 'class="load-container shiny-spinner-hidden rc-ldr-container"', fixed = TRUE)
  expect_match(html, 'data-rc-loader="polysome"', fixed = TRUE)
  expect_match(html, "<svg class=\"rc-ldr-svg\"", fixed = TRUE)
  expect_match(html, 'id="p"', fixed = TRUE)       # the output itself is still there
  expect_false(grepl('class="loader"', html, fixed = TRUE))  # old css-loader element gone
  expect_false(grepl("load1", html, fixed = TRUE))
  # shinycssloaders JS binding still attached (it toggles the container), loader CSS in the head
  deps <- vapply(htmltools::findDependencies(out), `[[`, "", "name")
  expect_true("shinycssloaders-binding" %in% deps)
  expect_match(htmltools::renderTags(out)$head, "rc-loader-css", fixed = TRUE)
})

test_that("size scales, the loader has five ribosomes and 'dots' falls back to the old spinner", {
  html <- as.character(rc_spinner(shiny::uiOutput("u"), size = 0.5))
  expect_match(html, 'data-rc-loader="polysome"', fixed = TRUE)
  expect_match(html, "--rc-ldr-scale:0.75", fixed = TRUE)
  svg <- rc_loader_svg()
  expect_false(grepl(" id=", svg, fixed = TRUE))  # no ids inside the SVG (many spinners per page)
  expect_equal(lengths(regmatches(svg, gregexpr('class="rc-ldr-lsu"', svg))), 5L)
  expect_equal(lengths(regmatches(svg, gregexpr('class="rc-ldr-bead"', svg))), 15L)  # 1..5 beads
  old <- as.character(rc_spinner(shiny::uiOutput("u"), color = "#0dc5c1", type = 7, loader = "dots"))
  expect_match(old, "load-container shiny-spinner-hidden load7", fixed = TRUE)
  expect_false(grepl("rc-ldr", old, fixed = TRUE))
  withr::with_options(list(RiboCrypt.loader = "dots"), expect_identical(rc_loader_choice(), "dots"))
  withr::with_options(list(RiboCrypt.loader = "nonsense"), expect_identical(rc_loader_choice(), "polysome"))
  withr::with_options(list(RiboCrypt.loader = NULL), expect_identical(rc_loader_choice(), "polysome"))
})

test_that("loader CSS animates only transform / opacity and has a reduced-motion fallback", {
  css <- rc_loader_css_text()
  expect_match(css, "prefers-reduced-motion: reduce", fixed = TRUE)
  frames <- regmatches(css, gregexpr("@keyframes [^{]+\\{([^{}]*\\{[^{}]*\\})+\\s*\\}", css))[[1]]
  expect_gte(length(frames), 1L)
  props <- unlist(regmatches(frames, gregexpr("[a-z-]+(?=:)", frames, perl = TRUE)))
  expect_true(all(props %in% c("transform", "opacity", "animation-timing-function")))
})

test_that("app pages use rc_spinner, not withSpinner directly", {
  r_dir <- testthat::test_path("..", "..", "R")
  skip_if_not(dir.exists(r_dir))
  src <- unlist(lapply(list.files(r_dir, "\\.R$", full.names = TRUE), readLines, warn = FALSE))
  calls <- grep("shinycssloaders::withSpinner(", src, fixed = TRUE, value = TRUE)
  calls <- calls[!grepl("^\\s*#", calls)]
  expect_length(setdiff(calls, grep("\"dots\")) return(", calls, fixed = TRUE, value = TRUE)), 0L)
  expect_gte(sum(grepl("rc_spinner(", src, fixed = TRUE)), 30L)
})
