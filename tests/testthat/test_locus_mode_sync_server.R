# Server wiring of the Single locus mode switch (rc_locus_mode_sync_server(), R/rc_page_groups.R): which navbar change
# sends a Heatmap view request, which drives Tracks to the locus, and which does nothing. The pure decision
# (rc_locus_mode_sync_action) is covered in test_page_groups.R; this file checks the observer around it with
# shiny::testServer (no browser, < 1 s).

locus_sync_fixture <- function() {
  calls <- new.env(parent = emptyenv()); calls$requests <- list(); calls$pushes <- list(); calls$notes <- character()
  v2 <- list(subset = function() NULL, request = function(r) calls$requests[[length(calls$requests) + 1L]] <- r)
  genes <- function() data.table::data.table(value = c("ENST00000337304", "ENST00000396680", "ENST00000229239"),
                                             label = c("ATF4-ENSG00000128272", "ATF4-ENSG00000128272", "GAPDH-ENSG00000111640"))
  server <- function(input, output, session) rc_locus_mode_sync_server(input, session, v2, browser_genes = genes)
  list(calls = calls, server = server)
}

with_mocked_follower <- function(calls, code) {
  testthat::local_mocked_bindings(
    locus_follower = function(input, session, module, gene_index, on_synced)
      list(push = function(gene, tx) { calls$pushes[[length(calls$pushes) + 1L]] <- list(gene = gene, tx = tx); TRUE }),
    .package = "RiboCrypt")
  testthat::local_mocked_bindings(showNotification = function(ui, ...) { calls$notes <- c(calls$notes, as.character(ui)); "id" },
                                  .package = "shiny")
  force(code)
}

test_that("Tracks -> Heatmap sends one single-locus view request at the locus shown in Tracks", {
  f <- locus_sync_fixture()
  with_mocked_follower(f$calls, shiny::testServer(f$server, {
    session$setInputs(`browser-gene` = "ATF4-ENSG00000128272", `browser-tx` = "ENST00000337304", navbarID = "browser")
    expect_length(f$calls$requests, 0L)  # first navbar value: nothing to carry
    session$setInputs(navbarID = "MegaBrowser")
    expect_length(f$calls$requests, 1L)
    r <- f$calls$requests[[1]]
    expect_identical(r$level, "single_locus")
    expect_identical(r$locus$id, "ENST00000337304")
    expect_identical(r$locus$gene, "ATF4-ENSG00000128272")
    expect_true(is.numeric(attr(r, "nonce")))
    expect_false(attr(r, "draw"))  # select only: the heatmap draws on Update plot (Håkon 2026-12-13)
    expect_length(f$calls$pushes, 0L)
  }))
})

test_that("Heatmap -> Tracks drives the track browser to the Heatmap's gene and isoform", {
  f <- locus_sync_fixture()
  with_mocked_follower(f$calls, shiny::testServer(f$server, {
    session$setInputs(`browser_allsamp-gene` = "GAPDH-ENSG00000111640", `browser_allsamp-tx` = "ENST00000229239",
                      navbarID = "MegaBrowser")
    session$setInputs(navbarID = "browser")
    expect_length(f$calls$pushes, 1L)
    expect_identical(f$calls$pushes[[1]], list(gene = "GAPDH-ENSG00000111640", tx = "ENST00000229239"))
    expect_length(f$calls$requests, 0L)
    expect_length(f$calls$notes, 0L)
  }))
})

test_that("a Heatmap gene the Tracks experiment does not annotate is reported, not guessed", {
  f <- locus_sync_fixture()
  with_mocked_follower(f$calls, shiny::testServer(f$server, {
    session$setInputs(`browser_allsamp-gene` = "Atf4-ENSMUSG00000042406", `browser_allsamp-tx` = "ENSMUST00000109605",
                      navbarID = "MegaBrowser")
    session$setInputs(navbarID = "browser")
    expect_length(f$calls$pushes, 0L)
    expect_length(f$calls$notes, 1L)
    expect_match(f$calls$notes, "not annotated in the experiment open in Tracks")
  }))
})

test_that("same locus already drawn, non-locus tabs and missing loci do nothing", {
  f <- locus_sync_fixture()
  with_mocked_follower(f$calls, shiny::testServer(f$server, {
    same <- list(`browser-gene` = "ATF4-ENSG00000128272", `browser-tx` = "ENST00000337304",
                 `browser_allsamp-gene` = "ATF4-ENSG00000128272", `browser_allsamp-tx` = "ENST00000337304")
    do.call(session$setInputs, c(same, navbarID = "MegaBrowser"))
    session$setInputs(`browser-go` = 1)            # Tracks has drawn
    session$setInputs(navbarID = "browser")        # same locus + drawn: none
    expect_length(f$calls$pushes, 0L)
    session$setInputs(navbarID = "global")         # leaving the group: none
    session$setInputs(navbarID = "MegaBrowser")    # from a non-locus tab: none
    expect_length(f$calls$requests, 0L)
    session$setInputs(`browser_allsamp-tx` = "", navbarID = "browser")  # no complete locus shown: none
    expect_length(f$calls$pushes, 0L)
  }))
})

test_that("page groups off: the sync server registers nothing", {
  withr::local_options(RiboCrypt.page_groups = FALSE)
  f <- locus_sync_fixture()
  with_mocked_follower(f$calls, shiny::testServer(f$server, {
    session$setInputs(`browser-gene` = "ATF4-ENSG00000128272", `browser-tx` = "ENST00000337304", navbarID = "browser")
    session$setInputs(navbarID = "MegaBrowser")
    expect_length(f$calls$requests, 0L)
  }))
})
