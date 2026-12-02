# Showcase (R/showcase_page.R): package cards are public and parse to valid view requests
show_meta <- function() data.table::data.table(
  Run = sprintf("SRR%02d", 1:20), ScientificName = "Homo sapiens",
  BioProject = c(rep("PRJNA238879", 4), rep("PRJNA289569", 4), rep("PRJNA1483377", 4), rep("PX", 4), rep("PY", 4)),
  CONDITION = c("WT", "WT", "arsenite", "arsenite", "control", "control", "control_arsenite", "control_arsenite",
                "dmso", "dmso", "tm", "tm", rep("", 8)),
  INHIBITOR = c(rep("chx", 12), "harr", "harr", "chx", "chx", "frozen", "frozen", "frozen", "frozen"))

test_that("package cards: public only, complete, valid requests on the test metadata", {
  cards <- showcase_read()
  expect_gte(nrow(cards), 3L)
  expect_identical(names(cards), showcase_columns())
  expect_true(all(cards$access == "public"))
  # no private card in package data, whatever access is asked for
  expect_identical(nrow(showcase_read(access = "private")), 0L)
  raw <- utils::read.csv(system.file("showcase", "showcase.csv", package = "RiboCrypt"), colClasses = "character")
  expect_true(all(raw$access == "public"))
  expect_false(anyDuplicated(cards$id) > 0L)
  expect_true(all(nzchar(cards$title) & nzchar(cards$claim) & nzchar(cards$look_for) & nzchar(cards$citation) & nzchar(cards$pmid)))
  m <- show_meta()
  for (i in seq_len(nrow(cards))) {
    r <- showcase_request(as.list(cards[i]), m)
    expect_true(is_rc_view_request(r), info = cards$id[i])
    if (nzchar(cards$subset[i])) expect_gte(length(rc_subset_runs(r$subset)), 1L)
  }
  out <- showcase_cards(cards, m, "all_samples-Homo_sapiens")
  expect_identical(out$id, cards$id)
  expect_length(attr(out, "dropped"), 0L)
  expect_true(all(startsWith(out$url, "?level=")))
  # every link reopens the same request
  for (i in seq_len(nrow(out))) {
    back <- app_share_link_parse(out$url[i])$request
    expect_identical(back$level, out$level[i])
    if (!is.na(out$n_libraries[i])) expect_identical(length(rc_subset_runs(back$subset)), out$n_libraries[i])
  }
  atf4 <- out[id == "atf4_isr"]
  expect_identical(atf4$n_studies, 3L); expect_identical(atf4$n_groups, 2L); expect_identical(atf4$n_libraries, 12L)
})

test_that("selections: explicit study lists and harmonised filters only", {
  m <- show_meta()
  x <- showcase_subset('{"type":"studies","label":"L","groups":{"A":[{"BioProject":"PRJNA238879","CONDITION":["WT"]}],"B":[{"BioProject":"PRJNA238879","CONDITION":["arsenite"]}]}}', m, "Homo sapiens")
  expect_identical(x$groups$A, c("SRR01", "SRR02")); expect_identical(x$groups$B, c("SRR03", "SRR04")); expect_identical(x$label, "L")
  expect_error(showcase_subset('{"type":"studies","groups":{"A":[{"BioProject":"NOPE"}]}}', m, "Homo sapiens"), "no library for BioProject = NOPE")
  # CONDITION is free text per study: never a cross-study filter
  expect_error(showcase_subset('{"type":"filter","filters":{"CONDITION":["arsenite"]}}', m, "Homo sapiens"), "not harmonised")
  expect_error(showcase_subset('{"type":"filter","split":"CONDITION","filters":{"INHIBITOR":["chx"]}}', m, "Homo sapiens"), "not harmonised")
  p <- showcase_subset('{"type":"filter","label":"H","split":"INHIBITOR","filters":{"INHIBITOR":["harr","chx"]},"paired":true,"cap":1}', m, "Homo sapiens")
  expect_setequal(rc_subset_runs(p), c("SRR13", "SRR15"))   # only study PX has both; one library per group
  expect_null(showcase_subset("", m, "Homo sapiens"))
  # another organism's libraries are never selected
  m2 <- data.table::copy(m)[, ScientificName := "Mus musculus"]
  expect_error(showcase_subset('{"type":"filter","filters":{"INHIBITOR":["frozen"]}}', m2, "Homo sapiens"))
})

test_that("cards that cannot be built are dropped, not shown broken", {
  cards <- showcase_read()
  out <- showcase_cards(cards, show_meta()[BioProject != "PRJNA238879"], "all_samples-Homo_sapiens")
  expect_false("atf4_isr" %in% out$id)
  expect_match(attr(out, "dropped"), "atf4_isr")
  out2 <- showcase_cards(cards, show_meta(), "all_samples-Mus_musculus")
  expect_false(any(nzchar(out2$collection)))
})

test_that("private cards: gated feature, read from a file outside the package, never without the unlock", {
  expect_true("showcase_private" %in% rc_experimental_features())
  f <- withr::local_tempfile(fileext = ".csv")
  priv <- data.frame(id = "dummy_private", title = "Dummy private card", claim = "c", look_for = "l", level = "translons", target = "",
                     organism = "Homo sapiens", collection = "", locus = "", locus_set = "", anchor = "", translon = "pep1", subset = "",
                     citation = "unpublished (dummy)", pmid = "", access = "private")
  utils::write.csv(priv, f, row.names = FALSE)
  expect_identical(showcase_read(f, access = "private")$id, "dummy_private")
  expect_identical(nrow(showcase_read(f, access = "public")), 0L)
  withr::local_options(RiboCrypt.showcase_private = f)
  m <- show_meta()
  read_log <- character()
  testthat::local_mocked_bindings(showcase_read = function(path = system.file("showcase", "showcase.csv", package = "RiboCrypt"), access = "public") {
    read_log <<- c(read_log, access)
    RiboCrypt:::showcase_read_impl(path, access)
  }, .package = "RiboCrypt")
  # locked session (no unlock configured): the private file is not read, no private card in the DOM
  shiny::testServer(showcase_server, args = list(metadata = m, collections = "all_samples-Homo_sapiens"), {
    html <- as.character(output$cards$html)
    expect_match(html, "showcase-atf4_isr")
    expect_false(grepl("dummy_private|Custom access", html))
    expect_null(private())
  })
  expect_false("private" %in% read_log)
  # unlocked session (dummy state): the private card appears with the tag
  shiny::testServer(showcase_server, args = list(metadata = m, collections = "all_samples-Homo_sapiens"), {
    session$userData$rc_experimental <- list(configured = TRUE, unlocked = shiny::reactiveVal(rc_experimental_features()))
    session$flushReact()
    html <- as.character(output$cards$html)
    expect_match(html, "showcase-dummy_private"); expect_match(html, "Custom access"); expect_match(html, "data-access=\"private\"")
  })
  expect_true("private" %in% read_log)
})

test_that("showcase UI", {
  html <- as.character(showcase_ui("showcase"))
  expect_match(html, "data-value=\"showcase\"")
  card <- as.list(showcase_cards(showcase_read(), show_meta(), "all_samples-Homo_sapiens")[1])
  h <- as.character(showcase_card_ui(card))
  expect_match(h, "Open view"); expect_match(h, "pubmed.ncbi.nlm.nih.gov"); expect_match(h, "12 libraries . 3 studies")
})

test_that("gene card showcase card and the stop-codon card wording (P1)", {
  cards <- showcase_read()
  alb <- as.list(cards[id == "alb_liver"])
  r <- showcase_request(alb, show_meta())
  expect_identical(r$level, "gene_card"); expect_identical(r$locus$id, "ALB"); expect_null(r$subset)
  out <- showcase_cards(cards[id == "alb_liver"], show_meta(), "all_samples-Homo_sapiens")
  expect_identical(out$url, "?level=gene_card&locus=ALB&collection=all_samples-Homo_sapiens")
  html <- gsub("\\s+", " ", as.character(showcase_card_ui(as.list(out))))
  expect_match(html, "· Gene · all libraries", fixed = TRUE)
  expect_identical(showcase_level_label("single_locus", "megabrowser"), "Heatmap")
  expect_identical(showcase_level_label("single_locus", "browser"), "Tracks")
  stop <- cards[id == "stop_codon"]
  expect_match(stop$claim, "not pre-treated with an elongation inhibitor", fixed = TRUE)   # what Ingolia 2011 Fig. 1D shows
  expect_false(grepl("slower than elongation", stop$claim, fixed = TRUE))
})

test_that("Open view opens the card in the running session (same request as the page load)", {
  m <- show_meta()
  cards <- showcase_cards(showcase_read(), m, "all_samples-Homo_sapiens")
  atf4 <- as.list(cards[id == "atf4_isr"])
  # the link stays a real link (new tab / copy link) and names its card for the click handler
  h <- as.character(showcase_card_ui(atf4))
  expect_match(h, "data-card=\"atf4_isr\"", fixed = TRUE)
  expect_match(h, "href=\"?level=single_locus", fixed = TRUE)
  js <- showcase_open_js("showcase-open")
  expect_match(js, "preventDefault", fixed = TRUE)
  expect_match(js, "e.metaKey || e.ctrlKey || e.shiftKey || e.altKey", fixed = TRUE)
  expect_match(js, "\"showcase-open\"", fixed = TRUE)
  # in session: the request is the one the page load reads from the same link
  t <- showcase_open_target(atf4$url, "all_samples-Homo_sapiens")
  expect_identical(t$mode, "session")
  expect_identical(t$request, app_share_link_parse(atf4$url)$request)
  expect_identical(t$request$target, "megabrowser")
  expect_setequal(rc_subset_runs(t$request$subset), rc_subset_runs(showcase_request(atf4, m)$subset))
  # another collection is active (or none known): the link is loaded as before
  expect_identical(showcase_open_target(atf4$url, "all_samples-Mus_musculus")$mode, "load")
  expect_identical(showcase_open_target(atf4$url, NULL)$mode, "load")
  expect_identical(showcase_open_target("?nothing=1", "all_samples-Homo_sapiens")$mode, "load")
  # server: a click emits the view request; a second click on the same card emits it again
  shiny::testServer(showcase_server, args = list(metadata = m, collections = "all_samples-Homo_sapiens",
                                                 collection = shiny::reactive(structure(list(), class = "fake_exp"))), {
    testthat::local_mocked_bindings(name = function(x) "all_samples-Homo_sapiens", .package = "RiboCrypt")
    n <- 0L
    obs <- shiny::observe({ r <- session$returned$view_request(); if (!is.null(r)) n <<- n + 1L })
    session$setInputs(open = list(id = "atf4_isr", url = atf4$url))
    expect_identical(session$returned$view_request()$target, "megabrowser")
    session$setInputs(open = list(id = "atf4_isr", url = atf4$url))
    session$flushReact()
    expect_identical(n, 2L)
  })
})
