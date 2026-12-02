context("back-link and arrival notice of jumps (phase 3, T6)")
library(RiboCrypt)

test_that("labels name the page the user came from", {
  lab <- RiboCrypt:::rc_back_link_label
  expect_equal(lab("Predicted Translons", list(`predicted_translons-view` = "card"), "pep1"), "Translon card pep1")
  expect_equal(lab("Predicted Translons", list(`predicted_translons-view` = "table"), "pep1"), "Translons")
  expect_equal(lab("Predicted Translons"), "Translons")
  expect_equal(lab("qc", list(`qc-run` = "SRR14421803", `qc-tabs` = "library")), "QC SRR14421803")
  expect_equal(lab("qc", list(`qc-study` = "PRJNA727298", `qc-tabs` = "study")), "QC study PRJNA727298")
  expect_equal(lab("qc", list(`qc-tabs` = "collection")), "QC collection")
  expect_equal(lab("MegaBrowser", list(`browser_allsamp-gene` = "ATF4-ENSG00000128272")), "Heatmap ATF4")
  expect_equal(lab("Observatory", list(`observatory-observatory_view` = "Browse", `observatory-browser_obs-gene` = "ATF4-ENSG00000128272")), "Tracks ATF4")
  expect_equal(lab("Observatory", list(`observatory-observatory_view` = "Select libraries")), "Select")
  expect_equal(lab("metalocus"), "Meta-loci"); expect_equal(lab("Studies"), "Data"); expect_equal(lab("some_new_tab"), "some_new_tab")
})

test_that("origin: the current page for jumps, none for links, from= for links that name one", {
  origin <- RiboCrypt:::rc_back_link_origin
  r <- rc_view_request("single_locus", locus = list(id = "ENST00000616016", gene = "SAMD11-ENSG00000187634"))
  o <- origin(r, "Predicted Translons", "MegaBrowser", "Translon card pep1")
  expect_equal(o, list(tab = "Predicted Translons", label = "Translon card pep1"))
  expect_null(origin(r, "browser", "MegaBrowser", "Tracks ATF4", from_url = TRUE))   # opened by a link
  expect_null(origin(r, NULL, "MegaBrowser"))
  expect_equal(origin(r, "MegaBrowser", "MegaBrowser", "Heatmap ATF4", previous = o), o)  # request inside the page keeps it
  f <- rc_view_request("single_locus", locus = "ENST00000616016", from = "translons")
  expect_equal(origin(f, "browser", "MegaBrowser", from_url = TRUE), list(tab = "Predicted Translons", label = "Translons"))
  expect_null(origin(rc_view_request("translons", from = "translons"), "browser", "Predicted Translons"))
  expect_equal(RiboCrypt:::rc_arrival_text(r, o), "Opened SAMD11 from Translon card pep1.")
  expect_equal(RiboCrypt:::rc_view_request_label(rc_view_request("qc", run = "SRR14421803")), "SRR14421803")
  expect_equal(RiboCrypt:::rc_view_request_label(rc_view_request("meta_loci", locus_set = list(source = "annotation", id = "uORF"))), "Meta-loci uORF")
  expect_equal(RiboCrypt:::rc_view_request_label(rc_view_request("global")), "Global")
})

test_that("UI: one link, hidden on the origin tab itself", {
  o <- list(tab = "Predicted Translons", label = "Translon card pep1")
  html <- as.character(RiboCrypt:::rc_back_link_ui(o, "MegaBrowser"))
  expect_match(html, "Back to Translon card pep1", fixed = TRUE)
  expect_match(html, 'id="rc_back_link"', fixed = TRUE)
  expect_null(RiboCrypt:::rc_back_link_ui(o, "Predicted Translons"))
  expect_null(RiboCrypt:::rc_back_link_ui(NULL, "MegaBrowser"))
})

test_that("applying a request stores the origin; state has the holder; the app server starts the row", {
  st <- RiboCrypt:::rc_app_v2_state()
  expect_true(shiny::is.reactive(st$origin) || is.function(st$origin))
  src <- paste(deparse(RiboCrypt:::rc_apply_view_request), collapse = " ")
  expect_true(grepl("rc_back_link_note", src, fixed = TRUE))
  expect_true(grepl("rc_back_link_server", paste(deparse(RiboCrypt:::rc_flow_server), collapse = " "), fixed = TRUE))
  expect_true(grepl("rc_flow_server(input, output, session, v2)", paste(deparse(body(RiboCrypt_app)), collapse = " "), fixed = TRUE))
  # mock session: on the card, a jump to the heatmap
  session <- shiny::MockShinySession$new()
  session$setInputs(navbarID = "Predicted Translons", `predicted_translons-view` = "card")
  shiny::isolate({
    st$views$translons <- rc_view_request("translons", translon = "pep1", organism = "Homo sapiens")
    r <- rc_view_request("single_locus", locus = list(id = "ENST00000616016", gene = "SAMD11-ENSG00000187634"))
    o <- RiboCrypt:::rc_back_link_note(st, r, session)
    expect_equal(o, list(tab = "Predicted Translons", label = "Translon card pep1"))
    expect_equal(st$origin(), o)
    expect_equal(session$userData$rc_request_tab, "MegaBrowser")
  })
})
