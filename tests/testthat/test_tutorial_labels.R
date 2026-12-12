# QA round 2, item 13: every quoted control label of the tutorial exists in the app's UI code
test_that("quoted labels in the tutorial are live control labels", {
  txt <- readLines(tutorial_v2_file(), warn = FALSE)
  quoted <- unique(unlist(regmatches(txt, gregexpr('"[^"]+"', txt))))
  quoted <- sub("\\s*\\.\\.\\.$", "", gsub('"', "", quoted))
  expect_true(length(quoted) >= 5L)
  root <- system.file(package = "RiboCrypt")
  src_dir <- if (dir.exists(file.path(root, "R")) && length(list.files(file.path(root, "R"), "\\.R$"))) file.path(root, "R") else
    testthat::test_path("..", "..", "R")
  skip_if_not(dir.exists(src_dir))
  code <- tolower(paste(unlist(lapply(c(list.files(src_dir, "\\.R$", full.names = TRUE),
                                        list.files(file.path(root, "js"), "\\.js$", full.names = TRUE)), readLines, warn = FALSE)),
                        collapse = "\n"))
  # labels assembled at run time: each part must exist
  dynamic <- list("Back to Translon card" = c("\"back to\"", "translon card"))
  for (q in quoted) {
    parts <- dynamic[[q]] %||% q
    for (p in parts) expect_true(grepl(tolower(p), code, fixed = TRUE), info = paste("tutorial label not in the UI code:", q))
  }
  expect_false("Use as subset" %in% quoted)
})
