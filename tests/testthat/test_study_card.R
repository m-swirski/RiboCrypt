# Study card (R/study_card.R); toy metadata only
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

test_that("study rows are found by BioProject, GEO id and experiment name", {
  m <- sc_meta()
  expect_equal(nrow(study_card_rows("PRJNA100", m)), 12L)
  expect_equal(nrow(study_card_rows("GSE555", m)), 12L)
  expect_equal(nrow(study_card_rows("PRJNA100-homo_sapiens", m)), 12L)
  # a modality experiment resolves to its own library type only (nightly QA 2026-12-27): this toy sheet
  # has RFP rows only, so the RNA-seq experiment of the same study has no rows of its own
  expect_equal(nrow(study_card_rows("PRJNA100-homo_sapiens_RNA-seq", m)), 0L)
  expect_equal(study_card_rows("PRJNA200-mus_musculus", m)$Run, "SRR13")
  expect_equal(study_card_rows("PRJNA200", m, organism = "Homo sapiens")$Run, "SRR14")
  expect_equal(nrow(study_card_rows("local_project_x", m)), 0L)
  expect_null(study_card_data("local_project_x", m, extra = NULL))
})

test_that("links are built from ids only and skip missing ones", {
  l <- study_links("PRJNA100", "GSE555", 31234567)
  expect_identical(unname(l), c("https://www.ncbi.nlm.nih.gov/bioproject/PRJNA100",
                                "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE555",
                                "https://pubmed.ncbi.nlm.nih.gov/31234567"))
  expect_identical(names(l), c("BioProject", "GEO", "PubMed 31234567"))
  expect_identical(names(study_links("PRJEB1", "PRJEB1", 0)), "BioProject")
  expect_identical(names(study_links("PRJNA1", "SRP1", NA)), "BioProject")
  expect_length(study_links("my study", "", ""), 0L)
})

test_that("design table counts libraries and split fields are proposed", {
  m <- sc_meta()
  d <- study_card_data("PRJNA100", m, extra = NULL)
  expect_identical(d$id, "PRJNA100"); expect_identical(d$organism, "Homo sapiens"); expect_identical(d$n, 12L)
  expect_identical(d$author, "Doe"); expect_identical(d$year, "2023")
  expect_setequal(names(d$links), c("BioProject", "GEO", "PubMed 31234567"))
  tab <- study_design_table(d$rows, "CONDITION")
  expect_identical(rownames(tab), "Ribo-seq")
  expect_identical(tab["Ribo-seq", c("control", "KD_x", "KD_y", "single")], c(control = 4L, KD_x = 4L, KD_y = 3L, single = 1L))
  expect_identical(sum(tab), 12L)
  expect_identical(colnames(study_design_table(d$rows, NULL)), "All libraries")
  # CONDITION has most labels among the biological fields; REPLICATE is never a split
  expect_identical(d$split_fields[1], "CONDITION")
  expect_true("TIMEPOINT" %in% d$split_fields)
  expect_false("REPLICATE" %in% d$split_fields)
  expect_identical(unname(d$varying[["CONDITION"]]), 4L)
  html <- as.character(study_design_ui(tab))
  expect_match(html, "no replicate")   # the cell with one library is marked
  expect_match(html, "rc-warn-cell")
  # a field with more labels than the limit is not proposed
  m2 <- data.table::copy(m)[, GENE := paste0("g", seq_len(.N))]
  expect_false("GENE" %in% study_split_fields(study_card_rows("PRJNA100", m2), max_levels = 11L))
})

test_that("grades, strip and other modalities", {
  m <- sc_meta()
  grades <- data.frame(Run = m$Run[1:6], grade = c("A", "A", "B", "C", "D", "A"), frame0_top = 0.7, psites_unique = 2e6,
                       reasons = c("", "", "x", "y", "z", ""))
  exps <- data.table::data.table(name = c("PRJNA100-homo_sapiens", "PRJNA100-homo_sapiens_RNA-seq", "PRJNA100-mus_musculus",
                                          "local_PRJNA100-homo_sapiens"),
                                 author = "Doe", libtypes = list("RFP", "RNA", "RFP", "RFP"), samples = c(12L, 10L, 3L, 5L))
  d <- study_card_data("PRJNA100", m, grades, exps, extra = NULL)
  expect_identical(as.integer(d$grades[c("A", "B", "C", "D", "not graded")]), c(3L, 1L, 1L, 1L, 6L))
  expect_identical(nrow(d$strip), 12L)
  expect_match(d$strip[Run == "SRR01", title], "grade A . frame 0 70 % . 2.0 M CDS P-sites")
  # other modalities of the same study and organism; local experiments never listed
  expect_identical(d$modalities$name, c("PRJNA100-homo_sapiens", "PRJNA100-homo_sapiens_RNA-seq"))
  expect_identical(d$modalities$type, c("Ribo-seq", "RNA-seq"))
  expect_true(rc_is_local_experiment("local_PRJNA100-homo_sapiens"))
  expect_false(rc_is_local_experiment("PRJNA100-homo_sapiens"))
  # author / PubMed id from the extra table when the app metadata has no such columns
  m3 <- m[, !c("AUTHOR", "Study_Pubmed_id")]
  d3 <- study_card_data("PRJNA100", m3, extra = data.table::data.table(BioProject = "PRJNA100", AUTHOR = "Roe", Study_Pubmed_id = 111L))
  expect_identical(d3$author, "Roe"); expect_true("PubMed 111" %in% names(d3$links))
  expect_identical(study_card_data("PRJNA100", m3, experiments = exps, extra = NULL)$author, "Doe")
})

test_that("use as selection: one group per label of the split field", {
  m <- sc_meta()
  d <- study_card_data("PRJNA100", m, extra = NULL)
  x <- study_card_subset(d, "CONDITION")
  expect_true(is_rc_subset(x))
  expect_identical(x$label, "PRJNA100 by CONDITION")
  expect_setequal(names(x$groups), c("control", "KD_x", "KD_y", "single"))
  expect_identical(length(rc_subset_runs(x)), 12L)
  expect_identical(x$recipe$filters, list(BioProject = "PRJNA100"))
  one <- study_card_subset(d, "")
  expect_identical(names(one$groups), "PRJNA100")
})

test_that("study card server: card, select request and QC request", {
  m <- sc_meta()
  picked <- shiny::reactiveVal(list(id = "PRJNA100", organism = NULL))
  shiny::testServer(study_card_server, args = list(study = picked, metadata = m, collections = "all_samples-Homo_sapiens"), {
    html <- as.character(output$card$html)
    expect_match(html, "PRJNA100"); expect_match(html, "Design \\(libraries per label\\)"); expect_match(html, "rc-strip")
    expect_match(as.character(output$use_button$html), "split by CONDITION \\(4 groups\\)")
    session$setInputs(use = 1)
    r <- select_request()
    expect_identical(r$collection, "all_samples-Homo_sapiens")
    expect_identical(length(r$subset$groups), 4L)
    session$setInputs(split = "TIMEPOINT")
    session$setInputs(use = 2)
    expect_setequal(names(select_request()$subset$groups), c("1h", "4h"))
    session$setInputs(qc = 1)
    expect_identical(view_request()$level, "qc"); expect_identical(view_request()$study, "PRJNA100")
    # P1: "Open in Heatmap" = the study as selection, split as shown
    expect_match(html, "Open in Heatmap", fixed = TRUE)
    session$setInputs(heatmap = 1)
    h <- session$returned$heatmap_request()
    expect_identical(h$collection, "all_samples-Homo_sapiens")
    expect_setequal(names(h$subset$groups), c("1h", "4h"))
    session$setInputs(run = "SRR03")
    expect_identical(view_request()$run, "SRR03")
    picked(list(id = "unknown_study", organism = NULL)); session$flushReact()
    expect_match(as.character(output$card$html), "No curated sample sheet")
  })
})

test_that("Open in Heatmap: gene choice, in-place view on the same collection, link for another, Select when too large (P1)", {
  genes <- data.table::data.table(value = c("T1", "T2", "T3"), label = c("AAA-G1", "ACTB-G2", "ATF4-G3"))
  expect_identical(study_card_heatmap_locus(genes, "ATF4-G3"), "ATF4-G3")
  expect_identical(study_card_heatmap_locus(genes, "atf4-ENSG0001"), "ATF4-G3")   # same symbol in this species
  expect_identical(study_card_heatmap_locus(genes, "NOPE-G9"), "ACTB-G2")         # housekeeping fallback
  expect_identical(study_card_heatmap_locus(genes[1], NULL), "AAA-G1")
  expect_null(study_card_heatmap_locus(NULL))
  x <- rc_subset(list(a = c("SRR1", "SRR2"), b = "SRR3"), "Homo sapiens", label = "PRJNA100 by CONDITION")
  gl <- function(collection) genes
  shiny::testServer(function(input, output, session) {
    v2 <- rc_app_v2_state()
    go <- function(collection, subset = x) rc_apply_heatmap_request(v2, list(subset = subset, collection = collection), session, genes = gl,
                                                                    navigate = function(url) box$nav <- url)
    box <- new.env()
  }, {
    v2$gene(list(id = "ATF4-ENSG00000128272", label = "ATF4"))
    # the MegaBrowser is not open yet (or on another collection): the view's share link is opened
    expect_identical(go("all_samples-Homo_sapiens"), "link")
    expect_match(box$nav, "^\\?level=single_locus&target=megabrowser&locus=ATF4-G3&subset=.+&collection=all_samples-Homo_sapiens$")
    expect_identical(app_share_link_parse(box$nav)$request$subset$hash, x$hash)
    # the MegaBrowser is on the study's collection: in place
    session$setInputs(`browser_allsamp-dff` = "all_samples-Homo_sapiens"); box$nav <- NULL
    expect_identical(go("all_samples-Homo_sapiens"), "view")
    expect_null(box$nav)
    expect_identical(v2$request()$target, "megabrowser"); expect_identical(v2$subset()$hash, x$hash)
    # too large for a link to another collection: Select
    big <- rc_subset(list(a = paste0("SRR", sample.int(1e8, 6000))), "Mus musculus", label = "big")
    expect_identical(go("all_samples-Mus_musculus", big), "select")
    expect_identical(v2$collection_request()$name, "all_samples-Mus_musculus")
    expect_null(rc_apply_heatmap_request(v2, NULL, session))
  })
})
