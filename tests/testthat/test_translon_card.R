translon_card_row <- function(...) {
  translon_prepare_table(data.table::data.table(ensembl_tx_name = "ENST1", ensembl_gene_id = "ENSG1",
    external_gene_name = "ATF4", type = "uORF", F1 = 8, F2 = 1, F3 = 1, ORFScores = 3, start_codons = "CTG",
    coordinates = "1:100-120:+", sequence_AA = "MAAAAA*", ...))
}

test_that("jump buttons emit view requests for the browser, megabrowser and meta-loci", {
  row <- translon_card_row()
  subset <- rc_subset(list(A = "SRR1", B = "SRR2"), "Homo sapiens")
  b <- translon_view_request("browser", row, subset)
  expect_true(is_rc_view_request(b)); expect_equal(b$target, "browser"); expect_equal(b$locus$id, "ENST1")
  m <- translon_view_request("megabrowser", row, subset)
  expect_equal(m$target, "megabrowser"); expect_identical(m$subset, subset)
  ml <- translon_view_request("metaloci", row, NULL)
  expect_equal(ml$level, "meta_loci")
  expect_equal(ml$locus_set, list(source = "annotation", id = "uORF", anchor = "start"))
  expect_equal(rc_view_request_tab(m), rc_level_tabs()[["single_locus"]])
  # the ortholog target is not part of rc_view_request() yet: NULL instead of an error
  o <- translon_view_request("ortholog", row, NULL)
  expect_true(is.null(o) || identical(o$target, "ortholog"))
  no_ids <- translon_prepare_table(data.table::data.table(type = "uORF", coordinates = "1:1-9:+"))
  expect_null(translon_view_request("browser", no_ids))
  expect_equal(translon_view_request("metaloci", no_ids)$locus_set$id, "uORF")
})

test_that("conservation uses the ortholog table and the target species' translon classes", {
  dir <- withr::local_tempdir()
  for (org in c("mus_musculus", "rattus_norvegicus")) {
    d <- file.path(dir, org, "predicted_translons"); dir.create(d, recursive = TRUE)
    fst::write_fst(data.frame(ensembl_gene_id = c("MG1", "RG1")[match(org, c("mus_musculus", "rattus_norvegicus"))],
                              type = c("uORF", "dORF")[match(org, c("mus_musculus", "rattus_norvegicus"))]),
                   file.path(d, "predicted_translons_with_sequence.fst"))
  }
  orth <- ortholog_read_table(data.frame(organism_1 = "Homo sapiens", gene_1 = "ENSG1",
                                         organism_2 = c("Mus musculus", "Rattus norvegicus", "Danio rerio"),
                                         gene_2 = c("MG1", "RG1", "ZG1")))
  res <- translon_conservation(translon_card_row(), "Homo sapiens", orth, translon_atlas_tables(dir))
  expect_equal(res$organism, c("Mus musculus", "Danio rerio", "Rattus norvegicus"))
  expect_equal(res$status, c("same class", "no translon table", "other class: dORF"))
  expect_null(translon_conservation(translon_card_row(), "Homo sapiens", NULL, translon_atlas_tables(dir)))
  expect_null(translon_conservation(translon_card_row(), "Gallus gallus", orth, translon_atlas_tables(dir)))
})

test_that("card body shows facts, evidence, TI table with flag, conservation and jumps", {
  row <- translon_card_row()
  ti <- data.table::data.table(coordinates = c("1:100-120:+", "1:91-120:+"), start_codon = c("CTG", "ATG"),
                               ti_start = c(1, 90), ti_ratio = c(0.5, 30), ti_support = c("none", "strong"),
                               ti_rank = c(2L, 1L), is_this = c(TRUE, FALSE))
  cons <- data.table::data.table(organism = "Mus musculus", ortholog = "MG1", status = "same class")
  html <- htmltools::renderTags(translon_card_body(row, translon_evidence_items(row), ti, cons, shiny::NS("t"),
                                                   classic_url = "http://x/?gene=ATF4", structure = TRUE))$html
  for (s in c("uORF", "1:100-120:+", "ENST1", "CTG (near-cognate)", "21 nt, 6 aa", "P-sites", "strong",
              "Near-cognate start without TI support", "same class", "Mus musculus", "t-jump_browser",
              "t-jump_megabrowser", "t-jump_metaloci", "t-jump_ortholog", "t-jump_structure", "Classic browser",
              "0.45", "Protein sequence")) {
    expect_match(html, s, fixed = TRUE)
  }
  plain <- htmltools::renderTags(translon_card_body(row, translon_evidence_items(row), "No TI data: none", NULL,
                                                    shiny::NS("t")))$html
  expect_match(plain, "No TI data", fixed = TRUE)
  expect_match(plain, "No ortholog data", fixed = TRUE)
  expect_false(grepl("t-jump_structure", plain, fixed = TRUE))
  expect_equal(translon_card_title(row), "ATF4 uORF")
  expect_equal(translon_wrap_sequence(strrep("A", 7), 3), "AAA\nAAA\nA")
  expect_equal(translon_wrap_sequence(NA), "")
})
