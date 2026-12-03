context("draw on arrival: default gene, auto-draw guard, state line (phase 3, T2)")
library(RiboCrypt)

genes <- data.table::data.table(
  value = c("ENST00000000001", "ENST00000646664", "ENST00000674920", "ENST00000337304"),
  label = c("A1BG-ENSG00000121410", "ACTB-ENSG00000075624", "ATF4-ENSG00000128272", "ATF4-ENSG00000128272"))

test_that("default gene: launcher's gene, else a common gene, else the first gene", {
  d <- RiboCrypt:::rc_default_gene(genes, c(default_gene_meta = "ACTB-ENSG00000075624"))
  expect_equal(d[c("gene", "tx", "source")], list(gene = "ACTB-ENSG00000075624", tx = "ENST00000646664", source = "launcher"))
  d2 <- RiboCrypt:::rc_default_gene(genes, c(default_gene_meta = "XYZ-ENSG0"))   # launcher's gene of another species
  expect_equal(d2$gene, "ATF4-ENSG00000128272"); expect_equal(d2$tx, "ENST00000674920"); expect_equal(d2$source, "common gene")
  yeast <- data.table::data.table(value = c("YAL001C_mRNA", "YEL009C_mRNA"), label = c("TFC3-YAL001C", "GCN4-YEL009C"))
  expect_equal(RiboCrypt:::rc_default_gene(yeast)$gene, "GCN4-YEL009C")
  other <- data.table::data.table(value = c("t1", "t2"), label = c("g1", "g2"))
  expect_equal(RiboCrypt:::rc_default_gene(other)[c("gene", "source")], list(gene = "g1", source = "first gene"))
  expect_null(RiboCrypt:::rc_default_gene(genes[0])); expect_null(RiboCrypt:::rc_default_gene(NULL))
})

test_that("a link with an unknown gene falls back to the default gene with a notice", {
  ok <- RiboCrypt:::rc_request_locus_or_default(rc_view_request("single_locus", locus = "ENST00000337304"), genes)
  expect_false(ok$fallback); expect_equal(ok$tx, "ENST00000337304"); expect_null(ok$notice)
  bad <- RiboCrypt:::rc_request_locus_or_default(rc_view_request("single_locus", locus = "NOTAGENE"), genes,
                                                 c(default_gene_meta = "ATF4-ENSG00000128272"), "Homo sapiens")
  expect_true(bad$fallback); expect_equal(bad$gene, "ATF4-ENSG00000128272")
  expect_equal(bad$notice, "This link names the gene 'NOTAGENE', which is not in Homo sapiens. Showing the default gene.")
  expect_null(RiboCrypt:::rc_request_locus_or_default(rc_view_request("single_locus", locus = "X"), genes[0]))
})

test_that("cost guard: draw when cached or small, ask otherwise; option switches auto-draw off", {
  dec <- RiboCrypt:::rc_auto_draw_decision
  expect_equal(dec(5224, warm = FALSE, enabled = TRUE, max = 1500L), "ask")
  expect_equal(dec(5224, warm = TRUE, enabled = TRUE, max = 1500L), "draw")
  expect_equal(dec(220, warm = FALSE, enabled = TRUE, max = 1500L), "draw")
  expect_equal(dec(220, warm = TRUE, enabled = FALSE, max = 1500L), "ask")
  expect_equal(dec(NA, warm = FALSE, enabled = TRUE, max = 1500L), "ask")
  withr::with_options(list(RiboCrypt.auto_draw = FALSE), {
    expect_false(RiboCrypt:::rc_auto_draw_enabled()); expect_equal(dec(10), "ask")
  })
  withr::with_options(list(RiboCrypt.auto_draw = NULL, RiboCrypt.auto_draw_max_libraries = 100), expect_equal(dec(220), "ask"))
  key <- RiboCrypt:::rc_drawn_key("all_samples-Test_species", "ENST1", NULL)
  expect_equal(key, "all_samples-Test_species|ENST1|All")
  expect_false(RiboCrypt:::rc_drawn_has(key)); RiboCrypt:::rc_drawn_note(key); expect_true(RiboCrypt:::rc_drawn_has(key))
  rm(list = key, envir = RiboCrypt:::.rc_drawn_views)
  expect_true(RiboCrypt:::rc_heatmap_estimate_s(5224) %in% 7:9); expect_equal(RiboCrypt:::rc_heatmap_estimate_s(10), 3L)
})

test_that("state line names gene, libraries and selection", {
  expect_equal(RiboCrypt:::rc_locus_state_text("ATF4", 5224), "ATF4 in 5,224 libraries (all)")
  s <- rc_subset(list(liver = c("SRR1", "SRR2"), kidney = "SRR3"), "Homo sapiens", label = "Tissues")
  expect_equal(RiboCrypt:::rc_locus_state_text("ATF4", 3, s), "ATF4 in 3 libraries (selection: Tissues, 2 groups)")
  expect_equal(RiboCrypt:::rc_locus_state_text("ATF4", 1, rc_subset(list(Library = "SRR1"), "Homo sapiens", label = "SRR1")),
               "ATF4 in 1 library (selection: SRR1)")
})

test_that("pages are wired: megabrowser arrival, meta-loci arrival, button names", {
  mb <- paste(deparse(RiboCrypt:::browser_allsamp_server), collapse = " ")
  expect_true(grepl("rc_megabrowser_arrival_server(", mb, fixed = TRUE))
  expect_true(grepl("rc_request_locus_or_default(", mb, fixed = TRUE))
  ml <- paste(deparse(RiboCrypt:::metalocus_server), collapse = " ")
  expect_true(grepl("rc_metalocus_arrival_server(input, session, pending_set)", ml, fixed = TRUE))
  expect_match(as.character(RiboCrypt:::plot_button("go")), "Update plot", fixed = TRUE)
  expect_match(as.character(RiboCrypt:::metalocus_ui("metalocus")), "Update plot", fixed = TRUE)
  expect_false(grepl(">Aggregate<", as.character(RiboCrypt:::metalocus_ui("metalocus")), fixed = TRUE))
  # the arrival helper only presses the page's own button (cached path); it computes nothing itself
  arr <- paste(deparse(RiboCrypt:::rc_megabrowser_arrival_server), collapse = " ")
  expect_true(grepl("rc-click-when-ready", arr, fixed = TRUE))  # pressed on the client once the isoform select settled
  expect_match(RiboCrypt:::rc_flow_js(), "rc-click-when-ready", fixed = TRUE)
  expect_match(RiboCrypt:::rc_flow_js(), "last === v", fixed = TRUE)
  expect_false(grepl("compute_collection_table", arr, fixed = TRUE))
})

test_that("meta-loci arrival presses the button once the request's inputs are set", {
  clicks <- 0L
  testthat::local_mocked_bindings(delay = function(ms, expr) force(expr), click = function(id) clicks <<- clicks + 1L,
                                  .package = "shinyjs")
  server <- function(input, output, session) {
    pending <- shiny::reactiveVal(NULL)
    RiboCrypt:::rc_metalocus_arrival_server(input, session, pending)
    shiny::observeEvent(input$set, pending(list(source = "annotation", id = "uORF", anchor = "start")))
    output$left <- shiny::renderText(if (is.null(pending())) "done" else "pending")
  }
  shiny::testServer(server, {
    session$setInputs(source = "stored", class = "CDS", anchor = "start", set = 1)
    expect_equal(clicks, 0L); expect_equal(output$left, "pending")
    session$setInputs(source = "annotation")
    expect_equal(clicks, 0L)
    session$setInputs(class = "uORF")
    expect_equal(clicks, 1L); expect_equal(output$left, "done")
  })
})

test_that("a link naming a gene symbol or a bare gene id resolves to the gene (no 'not in Homo sapiens' notice)", {
  idx <- data.table::data.table(value = c("ENST00000337304", "ENST00000404241", "ENST00000229239"),
                                label = c("ATF4-ENSG00000128272", "ATF4-ENSG00000128272", "GAPDH-ENSG00000111640"))
  for (id in c("ATF4", "atf4", "ENSG00000128272")) {
    x <- RiboCrypt:::rc_request_locus_or_default(rc_view_request("single_locus", locus = id), idx, organism = "Homo sapiens")
    expect_false(x$fallback); expect_null(x$notice)
    expect_equal(x[c("gene", "tx")], list(gene = "ATF4-ENSG00000128272", tx = "ENST00000337304"))
  }
  # ids keep working: a transcript id picks that isoform, a full label its first isoform
  expect_equal(RiboCrypt:::megabrowser_request_locus(rc_view_request("single_locus", locus = "ENST00000404241"), idx),
               list(gene = "ATF4-ENSG00000128272", tx = "ENST00000404241"))
  expect_equal(RiboCrypt:::megabrowser_request_locus(rc_view_request("single_locus", locus = "GAPDH-ENSG00000111640"), idx),
               list(gene = "GAPDH-ENSG00000111640", tx = "ENST00000229239"))
  # the track browser (Tracks) resolves symbols the same way
  expect_equal(RiboCrypt:::browser_request_locus(rc_view_request("single_locus", locus = "GAPDH", target = "browser"), idx)$tx,
               "ENST00000229239")
  expect_true(RiboCrypt:::rc_request_locus_or_default(rc_view_request("single_locus", locus = "NOTAGENE"), idx)$fallback)
})
