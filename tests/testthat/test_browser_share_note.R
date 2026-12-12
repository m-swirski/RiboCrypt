# QA2-04: Tracks "Copy link" tells the user that the custom annotation track is not in the link
test_that("rc_browser_share_note flags an active custom annotation track only", {
  expect_null(rc_browser_share_note(list()))
  expect_null(rc_browser_share_note(list(custom_annot = FALSE, custom_annot_regions = "1-15 Valid")))
  expect_null(rc_browser_share_note(list(custom_annot = TRUE, custom_annot_regions = "  ")))
  expect_match(rc_browser_share_note(list(custom_annot = TRUE, custom_annot_regions = "1-15 Valid #FF3344")),
               "without the custom annotation track")
})

test_that("app_share_link_server shows the note with the copy", {
  shown <- character()
  testthat::local_mocked_bindings(
    showNotification = function(ui, ...) { shown <<- c(shown, as.character(ui)); invisible("id") },
    .package = "shiny")
  note <- shiny::reactiveVal(NULL)
  shiny::testServer(function(input, output, session) {
    session$sendCustomMessage <- function(type, message) NULL
    app_share_link_server("share", url = shiny::reactive("http://x/?dff=a&gene=ATF4#browser"),
                          note = shiny::reactive(note()))
  }, {
    session$setInputs(`share-copy` = 1)
    expect_length(shown, 0L)
    note("Link copied without the custom annotation track")
    session$setInputs(`share-copy` = 2)
    expect_identical(shown, "Link copied without the custom annotation track")
  })
})
