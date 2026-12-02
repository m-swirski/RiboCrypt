# Observatory view routing (full test 2026-12-02): a track-browser request made while the module starts
# opens Browse even though the link's collection request is already there.

test_that("track-browser request at module start opens Browse; only a new collection request opens the selector", {
  views <- character()
  local_mocked_bindings(updateTabsetPanel = function(session, inputId, selected = NULL) views <<- c(views, selected),
                        .package = "shiny")
  req0 <- rc_view_request("single_locus", rc_subset(list(Library = "SRR1"), "Homo sapiens", label = "SRR1"),
                          locus = "ENST00000337304", target = "browser")
  shiny::testServer(function(input, output, session) {
    request <- shiny::reactiveVal(req0)
    collection <- shiny::reactiveVal(list(name = "all_samples-Homo_sapiens"))
    request_dataset <- shiny::reactiveVal(NULL); browser_request <- shiny::reactiveVal(NULL)
    observatory_view_routing(session, request, collection, request_dataset, browser_request)
    session$userData$collection <- collection; session$userData$rd <- request_dataset
  }, {
    session$flushReact()
    expect_identical(views, "Browse")
    expect_identical(rc_subset_runs(session$userData$rd()), "SRR1")
    session$userData$collection(list(name = "all_samples-Mus_musculus"))
    session$flushReact()
    expect_identical(views, c("Browse", "Select libraries"))
  })
})
