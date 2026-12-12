# Server logic of the Ortholog page (ortholog_server(), R/page_ortholog.R) with shiny::testServer: the "plot when ready"
# gate (a Plot press or a view request that arrives before the selectors are filled must not be dropped, speed budget
# phase 3), request -> gene, and auto-draw on isoform change. Species resources, loci and candidates are mocked: the
# alignment / plotting helpers are covered in test_ortholog.R. No browser, no data on disk, < 2 s.

ortholog_fixture <- function(env = parent.frame(), index = NULL, avail = NULL) {
  orgs <- c("Homo sapiens", "Mus musculus", "Rattus norvegicus", "Danio rerio")
  genes <- data.table::data.table(gene_id = c("ENSG01", "ENSG02", "ENSG03"), symbol = c("XBP1", "ATF4", NA))
  loci <- list(TX1 = list(tx_id = "TX1", protein = "MAAAK", primary = TRUE, n_codons = 6L),
               TX2 = list(tx_id = "TX2", protein = "MAK", primary = FALSE, n_codons = 4L))
  testthat::local_mocked_bindings(
    ortholog_species_table = function(name, organism) data.table::data.table(organism = orgs, name = paste0("all_merged-", orgs)),
    ortholog_species_resources = function(organism, species, exps_dir, ...)
      list(organism = organism, genes = genes, gene_table = unique(genes[, .(gene_id, symbol)])),
    ortholog_species_index_read = function(...) index,
    ortholog_available_species = function(...) avail,
    ortholog_table_option = function(...) NULL,
    ortholog_gene_loci = function(res, gene, retain) loci,
    ortholog_target_candidates = function(target_res, ...)
      data.table::data.table(tx_id = paste0("T_", gsub(" ", "_", target_res$organism)), gene_id = "G", symbol = "Xbp1", source = "table", aa = 5L, score = 10),
    ortholog_table_source = function(...) NULL,
    rc_access_context = function(...) NULL,
    rc_session_is_cellphone = function(session) FALSE,
    .package = "RiboCrypt", .env = env)
  list(all_exp = data.frame(name = paste0("all_merged-", orgs), organism = orgs), orgs = orgs)
}

test_that("a Plot press before the default species arrived is kept and drawn once they arrive", {
  withr::local_options(RiboCrypt.ortholog_autoplot = FALSE)
  fx <- ortholog_fixture()
  shiny::testServer(ortholog_server, args = list(all_exp = fx$all_exp, exps_dir = tempdir()), {
    session$setInputs(ref_organism = "Homo sapiens", gene = "ENSG01", ref_tx = "TX1", modalities = "RFP", retain_introns = 0L, flank = 0L)
    expect_identical(ref_locus()$tx_id, "TX1")
    session$setInputs(go = 1)
    expect_identical(plot_trigger(), 0L)                 # default species (mouse, rat) not yet selected by the client
    expect_true(wanted$plot)                              # ... but the press is remembered
    session$setInputs(targets = c("Mus musculus", "Rattus norvegicus"))
    expect_identical(plot_trigger(), 1L)
    expect_false(wanted$plot)
    expect_identical(unname(chosen_targets()), c("T_Mus_musculus", "T_Rattus_norvegicus"))
    session$setInputs(targets = character(0), go = 2)     # after the first plot the user's (empty) choice counts
    expect_identical(plot_trigger(), 2L)
  })
})

test_that("a view request selects its gene and draws only when that gene is the selected one", {
  withr::local_options(RiboCrypt.ortholog_autoplot = FALSE)
  fx <- ortholog_fixture()
  req_val <- shiny::reactiveVal(NULL)
  shiny::testServer(ortholog_server, args = list(all_exp = fx$all_exp, exps_dir = tempdir(), request = req_val), {
    session$setInputs(ref_organism = "Homo sapiens", gene = "ENSG01", ref_tx = "TX1",
                      targets = c("Mus musculus", "Rattus norvegicus"), modalities = "RFP", retain_introns = 0L, flank = 0L)
    req_val(rc_view_request("single_locus", locus = list(id = "TXATF4", gene = "ATF4"), target = "ortholog"))
    session$flushReact()
    expect_identical(wanted$gene, "ENSG02")              # ATF4 by symbol
    expect_identical(plot_trigger(), 0L)                 # XBP1 still selected: not drawn with the wrong gene
    session$setInputs(gene = "ENSG02")
    expect_identical(plot_trigger(), 1L)
  })
})

test_that("requests for other pages and unknown genes do not change the selected gene", {
  withr::local_options(RiboCrypt.ortholog_autoplot = FALSE)
  fx <- ortholog_fixture()
  req_val <- shiny::reactiveVal(NULL)
  shiny::testServer(ortholog_server, args = list(all_exp = fx$all_exp, exps_dir = tempdir(), request = req_val), {
    session$setInputs(ref_organism = "Homo sapiens", gene = "ENSG01", ref_tx = "TX1",
                      targets = c("Mus musculus", "Rattus norvegicus"), modalities = "RFP", retain_introns = 0L, flank = 0L)
    req_val(rc_view_request("single_locus", locus = list(id = "TX9", gene = "ATF4"), target = "megabrowser"))
    session$flushReact()
    expect_false(isTRUE(wanted$plot))
    req_val(rc_view_request("single_locus", locus = list(id = "TX9", gene = "NOTAGENE"), target = "ortholog"))
    session$flushReact()
    expect_null(wanted$gene)                             # no particular gene wanted: drawn at once with the current one
    expect_identical(input$gene, "ENSG01")
    expect_identical(plot_trigger(), 1L)
  })
})

test_that("auto-draw: a settled isoform change draws without a Plot press", {
  fx <- ortholog_fixture()
  shiny::testServer(ortholog_server, args = list(all_exp = fx$all_exp, exps_dir = tempdir()), {
    session$setInputs(ref_organism = "Homo sapiens", gene = "ENSG01", targets = c("Mus musculus", "Rattus norvegicus"),
                      modalities = "RFP", retain_introns = 0L, flank = 0L, ref_tx = "TX1")
    session$elapse(500)                                   # past the 400 ms isoform debounce
    expect_identical(plot_trigger(), 1L)
    session$setInputs(ref_tx = "TX2"); session$elapse(500)
    expect_identical(plot_trigger(), 2L)
    session$setInputs(ref_tx = "not-an-isoform"); session$elapse(500)
    expect_identical(plot_trigger(), 2L)
  })
})

# ---- all-species index: "Compare with" lists only species with an ortholog, read filter, Add all -----------
index_server_fixture <- function(env = parent.frame()) {
  avail <- data.table::data.table(organism = c("Danio rerio", "Mus musculus", "Rattus norvegicus"),
                                  n_genes = 1L, gene_id = c("Z1", "M1", "R1"), symbol = c("xbp1", "Xbp1", "Xbp1"),
                                  rfp = c(3, 900, 40), rna = NA_real_, route = "ortholog table")
  index <- list(species = data.table::data.table(organism = c("Homo sapiens", "Mus musculus", "Rattus norvegicus",
                                                              "Danio rerio")), built_at = "t")
  ortholog_fixture(env, index = index, avail = avail)
}

test_that("with the index, the species offered are those with an ortholog that pass the read filter", {
  withr::local_options(RiboCrypt.ortholog_autoplot = FALSE)
  fx <- index_server_fixture()
  shiny::testServer(ortholog_server, args = list(all_exp = fx$all_exp, exps_dir = tempdir()), {
    session$setInputs(ref_organism = "Homo sapiens", gene = "ENSG01", min_rfp = 10, only_orthologs = TRUE)
    expect_setequal(pool(), c("Mus musculus", "Rattus norvegicus"))        # zebrafish: 3 reads < 10
    expect_identical(default_targets(), c("Mus musculus", "Rattus norvegicus"))
    session$setInputs(min_rfp = 0)
    expect_setequal(pool(), c("Danio rerio", "Mus musculus", "Rattus norvegicus"))
    session$setInputs(min_rfp = 100)
    expect_identical(pool(), "Mus musculus")
    session$setInputs(only_orthologs = FALSE)                               # every species with merged tracks
    expect_setequal(pool(), c("Mus musculus", "Rattus norvegicus", "Danio rerio"))
  })
})

test_that("Add all selects the whole pool, follows it while unchanged, and asks for a plot", {
  withr::local_options(RiboCrypt.ortholog_autoplot = FALSE)
  fx <- index_server_fixture()
  sent <- list()
  testthat::local_mocked_bindings(updateSelectizeInput = function(session, inputId, ...) {
    a <- list(...); if (inputId == "targets" && "selected" %in% names(a)) sent[[length(sent) + 1L]] <<- a$selected
  }, .package = "RiboCrypt")
  shiny::testServer(ortholog_server, args = list(all_exp = fx$all_exp, exps_dir = tempdir()), {
    session$setInputs(ref_organism = "Homo sapiens", gene = "ENSG01", min_rfp = 0, only_orthologs = TRUE,
                      ref_tx = "TX1", modalities = "RFP", retain_introns = 0L, flank = 0L)
    expect_identical(sent[[length(sent)]], c("Mus musculus", "Rattus norvegicus"))   # defaults on first fill
    session$setInputs(add_all = 1)
    expect_setequal(sent[[length(sent)]], c("Danio rerio", "Mus musculus", "Rattus norvegicus"))
    expect_true(all_mode())
    expect_true(wanted$plot)
    expect_identical(plot_trigger(), 0L)                                    # not with the old selection
    session$setInputs(targets = c("Danio rerio", "Mus musculus", "Rattus norvegicus"))
    expect_identical(plot_trigger(), 1L)
    session$setInputs(min_rfp = 10)                                          # pool shrinks: selection follows
    expect_setequal(sent[[length(sent)]], c("Mus musculus", "Rattus norvegicus"))
    session$setInputs(targets = "Mus musculus")                              # user edit leaves "all" mode
    expect_false(all_mode())
    session$setInputs(clear_targets = 1)
    expect_identical(sent[[length(sent)]], character(0))
  })
})

test_that("QA2-01: a read cutoff above every species empties choices and selection (no error, no stale scope)", {
  withr::local_options(RiboCrypt.ortholog_autoplot = FALSE)
  fx <- index_server_fixture()
  sent <- list()
  testthat::local_mocked_bindings(updateSelectizeInput = function(session, inputId, ...) {
    a <- list(...); if (inputId == "targets") sent[[length(sent) + 1L]] <<- a
  }, .package = "RiboCrypt")
  shiny::testServer(ortholog_server, args = list(all_exp = fx$all_exp, exps_dir = tempdir()), {
    session$setInputs(ref_organism = "Homo sapiens", gene = "ENSG01", min_rfp = 10, only_orthologs = TRUE)
    session$setInputs(targets = c("Mus musculus", "Rattus norvegicus"))
    session$setInputs(min_rfp = 4000000)
    expect_identical(pool(), character(0))
    last <- sent[[length(sent)]]
    expect_length(last$choices, 0L)
    expect_length(last$selected, 0L)
    expect_match(as.character(output$target_summary$html), "<b>0</b> pass the read filter", fixed = TRUE)
    session$setInputs(min_rfp = 100)                                   # back: only mouse passes and is offered
    last <- sent[[length(sent)]]
    expect_identical(unname(last$choices), "Mus musculus")
    expect_identical(last$selected, "Mus musculus")
  })
})

test_that("QA3-16: Add all is disabled at zero eligible species; a reference-only view and CSV say so", {
  withr::local_options(RiboCrypt.ortholog_autoplot = FALSE)
  fx <- index_server_fixture()
  disabled <- list()
  testthat::local_mocked_bindings(
    updateActionButton = function(session, inputId, ..., disabled = NULL) if (inputId == "add_all") disabled[[length(disabled) + 1L]] <<- disabled,
    showNotification = function(...) NULL, .package = "RiboCrypt")
  shiny::testServer(ortholog_server, args = list(all_exp = fx$all_exp, exps_dir = tempdir()), {
    session$setInputs(ref_organism = "Homo sapiens", gene = "ENSG01", min_rfp = 0, only_orthologs = TRUE,
                      ref_tx = "TX1", modalities = "RFP", retain_introns = 0L, flank = 0L)
    expect_false(disabled[[length(disabled)]])
    session$setInputs(min_rfp = 4e6)
    expect_identical(pool(), character(0))
    expect_true(disabled[[length(disabled)]])
    session$setInputs(add_all = 1)
    expect_false(all_mode())
  })
  expect_true(ortholog_reference_only(list(alignments = list(), species = "Homo sapiens")))
  expect_false(ortholog_reference_only(list(alignments = list(Mm = 1), species = c("Homo sapiens", "Mus musculus"))))
  expect_false(ortholog_reference_only(NULL))
  expect_match(ortholog_reference_only_text(), "^Reference only")
})
