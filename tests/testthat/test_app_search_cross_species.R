# QA 2026-12-12 #03: a search hit (QC request) for a Run of another species must switch the species and the
# collection, also right after a Home species click (the species sync must not undo the switch).

test_that("QC request for another organism's Run switches species and collection (shortly after a Home click)", {
  exps <- data.table::data.table(name = c("all_samples-Homo_sapiens", "all_merged-Homo_sapiens",
                                          "all_samples-Drosophila_melanogaster", "all_merged-Drosophila_melanogaster"),
                                 libtypes = c(NA, "RFP", NA, "RFP"))
  pairings <- RiboCrypt:::rc_species_pairings(exps, TRUE)
  testthat::local_mocked_bindings(rc_switch_tab = function(session, tab) NULL, .package = "RiboCrypt")
  shiny::testServer(function(input, output, session) {
    v2 <- RiboCrypt:::rc_app_v2_state()
    rv <- shiny::reactiveValues(genome = "ALL", exp = "all_merged-Homo_sapiens")
    df <- shiny::reactive(rv$exp)
    # Select (Observatory) stand-in: serves collection requests
    shiny::observeEvent(v2$collection_request(), v2$collection(v2$collection_request()$name))
    v2$collection("all_samples-Homo_sapiens")
    RiboCrypt:::rc_species_sync_server(session, v2, rv, df, pairings, default_collection = "all_samples-Homo_sapiens",
                                       defer_seconds = 0)
  }, {
    session$flushReact()
    # Home: Drosophila (species + collection request, as RiboCrypt_app's Home handler)
    RiboCrypt:::rc_species_set(v2, "Drosophila melanogaster", pending_collection = TRUE)
    RiboCrypt:::rc_request_collection(v2, "all_samples-Drosophila_melanogaster", session, switch_tab = FALSE)
    session$flushReact(); session$flushReact()
    expect_identical(v2$collection(), "all_samples-Drosophila_melanogaster")
    # search box: human Run -> QC request with organism
    r <- rc_view_request("qc", run = "ERR2812352", organism = "Homo sapiens")
    RiboCrypt:::rc_apply_view_request(v2, r, session)
    session$flushReact(); session$flushReact()
    expect_identical(v2$collection(), "all_samples-Homo_sapiens")
    expect_identical(v2$species(), "Homo sapiens")   # header follows the species
    expect_identical(rv$exp, "all_merged-Homo_sapiens")
    expect_identical(v2$request()$run, "ERR2812352")
    expect_identical(v2$collection_request()$n, 2L)  # one request for the switch, not two
  })
})

test_that("cross-species arrival notice says the species is switched", {
  r <- rc_view_request("qc", run = "ERR2812352", organism = "Homo sapiens")
  txt <- RiboCrypt:::rc_arrival_text(r, list(label = "Data"), switched_from = "Drosophila melanogaster")
  expect_match(txt, "Homo sapiens", fixed = TRUE)
  expect_match(txt, "Drosophila melanogaster", fixed = TRUE)
  expect_false(startsWith(txt, "Opened"))
  expect_match(RiboCrypt:::rc_arrival_text(r, list(label = "Data")), "^Opened .*ERR2812352.* from Data\\.$")
})
