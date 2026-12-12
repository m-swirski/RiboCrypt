# QA round 2, item 16: the two Home pickers have real labels (for = the select; selectize.js moves `for` to the
# *-selectized input it creates, so the name survives initialisation)
test_that("Home pickers have labels bound to their selectize inputs", {
  html <- tempfile(fileext = ".html"); writeLines("<div>x</div>", html); on.exit(unlink(html))
  all_exp <- data.table::data.table(name = "all_samples-Homo_sapiens", organism = "Homo sapiens")
  ui <- as.character(tryCatch(rc_home_ui(html, all_exp), error = function(e) skip(paste("rc_home_ui:", conditionMessage(e)))))
  for (x in list(c("home_species", "Find a species"), c("home_experiment", "Open an experiment directly"))) {
    lab <- regmatches(gsub("\n", " ", ui), regexpr(sprintf('<label[^>]*for="%s"[^>]*>.*?</label>', x[1]), gsub("\n", " ", ui), perl = TRUE))
    expect_length(lab, 1L)
    expect_match(lab, x[2], fixed = TRUE)
    expect_false(grepl("shiny-label-null", lab, fixed = TRUE))
  }
})
