# Species pairing (R/species_pairing.R): collection all_samples-<Org> <-> merged all_merged-<Org>
exps <- data.table::data.table(
  name = c("all_samples-Homo_sapiens", "all_merged-Homo_sapiens", "all_merged-Homo_sapiens_CHX",
           "all_merged-Homo_sapiens_RNA-seq", "all_samples-Mus_musculus", "all_merged-Mus_musculus",
           "all_samples-Saccharomyces_cerevisiae", "all_merged-Saccharomyces_cerevisiae",
           "all_samples-Danio_rerio", "all_merged-Bos_taurus", "all_merged-Escherichia_coli"),
  libtypes = c(NA, "RFP", "RFP", "RNA", NA, "RFP", NA, "RFP", NA, "RFP", "RFP"))

test_that("rc_species_pairing pairs collection and main merged master", {
  h <- rc_species_pairing("Homo sapiens", exps, enabled = TRUE)
  expect_s3_class(h, "rc_species_pairing")
  expect_identical(h$collection, "all_samples-Homo_sapiens")
  expect_identical(h$merged, "all_merged-Homo_sapiens")  # never the _CHX / _RNA-seq split
  expect_identical(h$status, "paired"); expect_identical(h$message, "")
  expect_true(h$enabled)
  expect_true(all(c("Single locus > Tracks", "Select (UMAP / table)") %in% h$pages$page))
  expect_identical(h$pages$source[h$pages$page == "Single locus > Tracks"], "merged")
  m <- rc_species_pairing("Mus musculus", exps$name)
  expect_identical(c(m$collection, m$merged), c("all_samples-Mus_musculus", "all_merged-Mus_musculus"))
  y <- rc_species_pairing("Saccharomyces cerevisiae", exps)
  expect_identical(y$status, "paired"); expect_identical(y$translons, "all_merged-Saccharomyces_cerevisiae")
})

test_that("one-sided species fall back with a message", {
  d <- rc_species_pairing("Danio rerio", exps)
  expect_identical(d$status, "collection_only"); expect_true(is.na(d$merged)); expect_match(d$message, "no merged track")
  b <- rc_species_pairing("Bos taurus", exps)
  expect_identical(b$status, "merged_only"); expect_true(is.na(b$collection)); expect_match(b$message, "no collection")
  e <- rc_species_pairing("Escherichia coli", exps)
  expect_true(is.na(e$translons))
  expect_identical(rc_species_pairing("Gallus gallus", exps)$status, "none")
})

test_that("pairing can be turned off by option or app parameter", {
  expect_true(rc_species_pairing_enabled(NULL))
  withr::with_options(list(RiboCrypt.species_pairing = FALSE), {
    expect_false(rc_species_pairing_enabled(NULL))
    expect_false(rc_species_pairing("Homo sapiens", exps)$enabled)
    expect_true(rc_species_pairing_enabled(c(species_pairing = "TRUE")))  # app parameter wins
  })
  expect_false(rc_species_pairing_enabled(c(species_pairing = "FALSE")))
  expect_false(isTRUE(attr(rc_species_pairings(exps, FALSE), "enabled")))
})

test_that("rc_species_pairings lists every organism once", {
  p <- rc_species_pairings(exps, TRUE)
  expect_true(all(c("Homo sapiens", "Mus musculus", "Danio rerio", "Bos taurus") %in% p$organism))
  expect_false(any(grepl("CHX|RNA", p$organism)))
  expect_false(any(p$merged %in% "all_merged-Homo_sapiens_CHX"))
  expect_identical(rc_species_pairing_lookup(p, "homo sapiens")$merged, "all_merged-Homo_sapiens")
  expect_null(rc_species_pairing_lookup(p, NA_character_))
  expect_identical(rc_species_of_name(c("all_merged-Mus_musculus", "x")), c("Mus musculus", NA))
})

test_that("default gene is the ATF4 ortholog", {
  g <- data.table::data.table(value = c("t1", "t2", "t3"), label = c("ACT1-YFL039C", "GCN4-YEL009C", "Atf4-x"))
  expect_identical(rc_species_default_gene(g), "Atf4-x")
  expect_identical(rc_species_default_gene(g[1:2]), "GCN4-YEL009C")
  expect_identical(rc_species_default_gene(g[1]), character())
})

test_that("species sync: wheel -> Tracks/Select, Tracks -> back, one-sided species", {
  pairings <- rc_species_pairings(exps, TRUE)
  shiny::testServer(function(input, output, session) {
    v2 <- rc_app_v2_state()
    rv <- shiny::reactiveValues(genome = "ALL", exp = "all_merged-Homo_sapiens")
    df <- shiny::reactive(rv$exp)  # rc_exp_organism() reads names too
    gl <- shiny::reactive(data.table::data.table(value = "t", label = paste0("G-", rv$exp)))
    search_index <- rc_species_search_index(v2, df, gl)
    # Select (Observatory) stand-in: serves collection requests
    shiny::observeEvent(v2$collection_request(), v2$collection(v2$collection_request()$name))
    v2$collection("all_samples-Homo_sapiens")
    rc_species_sync_server(session, v2, rv, df, pairings, default_collection = "all_samples-Homo_sapiens")
  }, {
    session$flushReact()
    expect_identical(v2$species(), "Homo sapiens")
    expect_null(v2$collection_request())  # no request at start (default collection already human)
    # wheel pick (as RiboCrypt_app's Home handler: species + collection request)
    rc_species_set(v2, "Mus musculus", pending_collection = TRUE)
    rc_request_collection(v2, "all_samples-Mus_musculus", session, switch_tab = FALSE)
    session$flushReact(); session$flushReact()
    expect_identical(rv$exp, "all_merged-Mus_musculus")
    expect_identical(v2$collection(), "all_samples-Mus_musculus")
    expect_identical(v2$collection_request()$n, 1L)  # one request, not two
    expect_identical(search_index()$label, "G-all_merged-Mus_musculus")
    # Tracks -> back: experiment of another species moves Select
    rv$exp <- "all_merged-Saccharomyces_cerevisiae"
    session$flushReact(); session$flushReact()
    expect_identical(v2$species(), "Saccharomyces cerevisiae")
    expect_identical(v2$collection(), "all_samples-Saccharomyces_cerevisiae")
    # Select dropdown -> Tracks
    v2$collection("all_samples-Homo_sapiens")
    session$flushReact(); session$flushReact()
    expect_identical(rv$exp, "all_merged-Homo_sapiens")
    # collection-only species: Tracks keeps human
    rc_species_set(v2, "Danio rerio")
    session$flushReact(); session$flushReact()
    expect_identical(v2$collection(), "all_samples-Danio_rerio")
    expect_identical(rv$exp, "all_merged-Homo_sapiens")
    expect_identical(v2$species(), "Danio rerio")
    # merged-only species: Select keeps Danio
    rc_species_set(v2, "Bos taurus")
    session$flushReact(); session$flushReact()
    expect_identical(rv$exp, "all_merged-Bos_taurus")
    expect_identical(v2$collection(), "all_samples-Danio_rerio")
    expect_identical(v2$species(), "Bos taurus")
  })
})

test_that("species switch on Tracks: Select follows after the Tracks draw, not before (speed r3)", {
  pairings <- rc_species_pairings(exps, TRUE)
  shiny::testServer(function(input, output, session) {
    v2 <- rc_app_v2_state()
    rv <- shiny::reactiveValues(genome = "ALL", exp = "all_merged-Homo_sapiens")
    df <- shiny::reactive(rv$exp)
    shiny::observeEvent(v2$collection_request(), v2$collection(v2$collection_request()$name))
    v2$collection("all_samples-Homo_sapiens")
    rc_species_sync_server(session, v2, rv, df, pairings, default_collection = "all_samples-Homo_sapiens",
                           defer_seconds = 30)
  }, {
    session$setInputs(navbarID = "browser")
    session$flushReact()
    rv$exp <- "all_merged-Mus_musculus"
    session$flushReact(); session$flushReact()
    expect_identical(v2$species(), "Mus musculus")
    expect_null(v2$collection_request())  # held while Tracks draws
    session$setInputs(`browser-go` = 1)   # the draw's flush releases it
    session$flushReact(); session$flushReact()
    expect_identical(v2$collection(), "all_samples-Mus_musculus")
    expect_identical(v2$collection_request()$n, 1L)
    # switch again, then leave Tracks: released at once
    rv$exp <- "all_merged-Saccharomyces_cerevisiae"
    session$flushReact(); session$flushReact()
    expect_identical(v2$collection(), "all_samples-Mus_musculus")
    session$setInputs(navbarID = "Observatory")
    session$flushReact(); session$flushReact()
    expect_identical(v2$collection(), "all_samples-Saccharomyces_cerevisiae")
    # off Tracks: immediate (old order)
    rv$exp <- "all_merged-Homo_sapiens"
    session$flushReact(); session$flushReact()
    expect_identical(v2$collection(), "all_samples-Homo_sapiens")
  })
})

test_that("a held collection request is dropped when the species moved back", {
  pairings <- rc_species_pairings(exps, TRUE)
  shiny::testServer(function(input, output, session) {
    v2 <- rc_app_v2_state()
    rv <- shiny::reactiveValues(genome = "ALL", exp = "all_merged-Homo_sapiens")
    df <- shiny::reactive(rv$exp)
    shiny::observeEvent(v2$collection_request(), v2$collection(v2$collection_request()$name))
    v2$collection("all_samples-Homo_sapiens")
    rc_species_sync_server(session, v2, rv, df, pairings, default_collection = "all_samples-Homo_sapiens",
                           defer_seconds = 30)
  }, {
    session$setInputs(navbarID = "browser")
    rv$exp <- "all_merged-Mus_musculus"
    session$flushReact(); session$flushReact()
    rv$exp <- "all_merged-Homo_sapiens"
    session$flushReact(); session$flushReact()
    session$setInputs(`browser-go` = 1)
    session$flushReact(); session$flushReact()
    expect_identical(v2$collection(), "all_samples-Homo_sapiens")
    expect_null(v2$collection_request())
  })
})

test_that("a held collection request whose timer fires after the session ended is ignored (no app crash)", {
  pairings <- rc_species_pairings(exps, TRUE)
  shiny::testServer(function(input, output, session) {
    v2 <- rc_app_v2_state()
    rv <- shiny::reactiveValues(genome = "ALL", exp = "all_merged-Homo_sapiens")
    df <- shiny::reactive(rv$exp)
    v2$collection("all_samples-Homo_sapiens")
    rc_species_sync_server(session, v2, rv, df, pairings, default_collection = "all_samples-Homo_sapiens",
                           defer_seconds = 0.05)
  }, {
    session$setInputs(navbarID = "browser")
    rv$exp <- "all_merged-Mus_musculus"
    session$flushReact(); session$flushReact()
    session$close()
    Sys.sleep(0.1)
    expect_no_error(later::run_now(0.2))
  })
})

test_that("the late default collection does not move Tracks from a linked species without a collection", {
  # link ?dff=all_merged-Bos_taurus: a merged track but no collection; Select loads its human default afterwards
  pairings <- rc_species_pairings(exps, TRUE)
  shiny::testServer(function(input, output, session) {
    v2 <- rc_app_v2_state()
    rv <- shiny::reactiveValues(genome = "ALL", exp = "all_merged-Bos_taurus")
    df <- shiny::reactive(rv$exp)
    shiny::observeEvent(v2$collection_request(), v2$collection(v2$collection_request()$name))
    rc_species_sync_server(session, v2, rv, df, pairings, default_collection = "all_samples-Homo_sapiens")
  }, {
    session$flushReact()
    v2$collection("all_samples-Homo_sapiens")
    session$flushReact(); session$flushReact()
    expect_identical(rv$exp, "all_merged-Bos_taurus")
    expect_identical(v2$species(), "Bos taurus")
    # a collection of another species chosen in Select still moves Tracks, also back to the default species
    v2$collection("all_samples-Mus_musculus")
    session$flushReact(); session$flushReact()
    expect_identical(rv$exp, "all_merged-Mus_musculus")
    v2$collection("all_samples-Homo_sapiens")
    session$flushReact(); session$flushReact()
    expect_identical(rv$exp, "all_merged-Homo_sapiens")
  })
})
