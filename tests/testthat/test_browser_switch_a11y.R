# QA round 6 (2026-12-12) 13: Tracks display switches need an accessible name (label for= / aria-label).

test_that("QA6-13: rc_pretty_switch names its input and attaches the label", {
  html <- as.character(RiboCrypt:::rc_pretty_switch("browser-other_tx", "All isoforms", value = TRUE,
                                                    status = "success", fill = TRUE))
  expect_match(html, '<input[^>]*id="browser-other_tx"[^>]*aria-label="All isoforms"')
  expect_match(html, '<label for="browser-other_tx">')
  expect_match(html, 'checked="checked"', fixed = TRUE)  # state and widget unchanged
  expect_match(html, "p-switch p-fill", fixed = TRUE)
})

test_that("QA6-13: browser and megabrowser UIs use only named switches", {
  for (fun in c("browser_ui_shared", "browser_allsamp_ui")) {
    src <- paste(deparse(get(fun, envir = asNamespace("RiboCrypt"))), collapse = "\n")
    expect_false(grepl("(^|[^_])prettySwitch\\(", src), info = fun)
    for (id in c("viewMode", "other_tx", "collapsed_introns"))
      expect_true(grepl(sprintf('rc_pretty_switch(ns("%s")', id), src, fixed = TRUE), info = paste(fun, id))
  }
})
