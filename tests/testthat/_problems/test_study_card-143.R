# Extracted from test_study_card.R:143

# prequel ----------------------------------------------------------------------
sc_meta <- function() data.table::data.table(
  Run = sprintf("SRR%02d", 1:14),
  BioProject = c(rep("PRJNA100", 12), "PRJNA200", "PRJNA200"),
  study_accession = c(rep("GSE555", 12), "PRJNA200", "PRJNA200"),
  ScientificName = c(rep("Homo sapiens", 12), "Mus musculus", "Homo sapiens"),
  AUTHOR = "Doe", YEAR = 2023L, Study_Pubmed_id = c(rep(31234567L, 12), 0L, 0L),
  LIBRARYTYPE = "RFP",
  CONDITION = c(rep(c("control", "KD_x", "KD_y"), each = 3), "control", "KD_x", "single", "a", "b"),
  INHIBITOR = "chx", TISSUE = "breast", CELL_LINE = "HMEC", GENE = "", FRACTION = "",
  TIMEPOINT = c(rep(c("1h", "4h"), 6), "", ""), REPLICATE = c(rep(1:3, 4), 1L, 1L))

# test -------------------------------------------------------------------------
genes <- data.table::data.table(value = c("T1", "T2", "T3"), label = c("AAA-G1", "ACTB-G2", "ATF4-G3"))
expect_identical(study_card_heatmap_locus(genes, "ATF4-G3"), "ATF4-G3")
expect_identical(study_card_heatmap_locus(genes, "atf4-ENSG0001"), "ATF4-G3")
expect_identical(study_card_heatmap_locus(genes, "NOPE-G9"), "ACTB-G2")
expect_identical(study_card_heatmap_locus(genes[1], NULL), "AAA-G1")
expect_null(study_card_heatmap_locus(NULL))
x <- rc_subset(list(a = c("SRR1", "SRR2"), b = "SRR3"), "Homo sapiens", label = "PRJNA100 by CONDITION")
gl <- function(collection) genes
shiny::testServer(function(input, output, session) {
    v2 <- rc_app_v2_state()
    go <- function(collection, subset = x) rc_apply_heatmap_request(v2, list(subset = subset, collection = collection), session, genes = gl,
                                                                    navigate = function(url) nav <<- url)
    nav <- NULL
  }, {
    v2$gene(list(id = "ATF4-ENSG00000128272", label = "ATF4"))
    # the MegaBrowser is not open yet (or on another collection): the view's share link is opened
    expect_identical(go("all_samples-Homo_sapiens"), "link")
    expect_match(nav, "^\\?level=single_locus&target=megabrowser&locus=ATF4-G3&subset=.+&collection=all_samples-Homo_sapiens$")
    expect_identical(app_share_link_parse(nav)$request$subset$hash, x$hash)
    # the MegaBrowser is on the study's collection: in place
    session$setInputs(`browser_allsamp-dff` = "all_samples-Homo_sapiens"); nav <- NULL
    expect_identical(go("all_samples-Homo_sapiens"), "view")
    expect_null(nav)
    expect_identical(v2$request()$target, "megabrowser"); expect_identical(v2$subset()$hash, x$hash)
    # too large for a link to another collection: Select
    big <- rc_subset(list(a = paste0("SRR", sample.int(1e8, 6000))), "Mus musculus", label = "big")
    expect_identical(go("all_samples-Mus_musculus", big), "select")
    expect_identical(v2$collection_request()$name, "all_samples-Mus_musculus")
    expect_null(rc_apply_heatmap_request(v2, NULL, session))
  })
