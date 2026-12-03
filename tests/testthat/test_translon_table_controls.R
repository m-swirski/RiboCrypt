test_that("simplified columns preserve display order and optional localization columns", {
  columns <- c("link", "ID", "ensembl_gene_id", "alignment", "ensembl_tx_name",
               "external_gene_name", "type", "length", "sequence_AA", "mapability_score",
               "biotype", "LOC_nucleus", "LOC_mitochondria", "other_LOC_value")
  expect_equal(columns[translon_simplified_columns(columns)],
    c("link", "ID", "ensembl_gene_id", "external_gene_name", "type", "length",
      "mapability_score", "biotype", "LOC_nucleus", "LOC_mitochondria"))
  expect_equal(translon_simplified_columns(c("a", "b")), 1:2)
  expect_length(translon_simplified_columns(character()), 0)
  expect_equal(translon_simplified_columns(c("a", "b", "c", "unwanted")), 1:3)
})

test_that("table controls use post-link column indices and preserve ID clicks and exports", {
  data <- data.table::data.table(ensembl_gene_id = "GENE", alignment = "1:1-9:+",
    ensembl_tx_name = "TX", external_gene_name = "G", type = "uORF", length = 9,
    ID = "pep1", coordinates = "1:9", mapability_score = 1, biotype = "protein_coding",
    LOC_nucleus = 0.8)
  data.table::setattr(data, "exp", "experiment")
  before <- data.table::copy(data)
  session <- list(ns = shiny::NS("predicted_translons"), clientData = list(
    url_hostname = "localhost", url_port = "7821", url_pathname = "/", url_protocol = "http:"))
  widget <- render_translon_datatable(data, session)
  expect_identical(names(widget$x$data)[1:3], c("link", "ID", "ensembl_gene_id"))
  expect_match(widget$x$data$link, "GENE", fixed = TRUE)
  expect_true(widget$x$options$scrollX)
  expect_match(as.character(widget$x$callback), "predicted_translons-simplified", fixed = TRUE)
  expect_match(as.character(widget$x$callback), "predicted_translons-translon_id_click", fixed = TRUE)
  for (button in widget$x$options$buttons) expect_equal(button$exportOptions$columns, ":visible")
  expect_identical(data, before)
})

test_that("the page is a tabset with the species toolbar on top and downloads in their own tab", {
  html <- htmltools::renderTags(predicted_translons_ui("p", data.table::data.table(name = "exp")))$html
  expect_match(html, 'class="rc-translon-toolbar"', fixed = TRUE)
  for (group in c("study-group", "simplified", "downloads")) {
    expect_match(html, paste0('class="rc-translon-', group, '"'), fixed = TRUE)
  }
  expect_match(html, "rc-translon-excel", fixed = TRUE)
  for (tab in c("atlas", "table", "card", "downloads")) expect_match(html, sprintf('data-value="%s"', tab), fixed = TRUE)
  for (id in c("dff", "go", "simplified")) {
    expect_lt(regexpr(paste0('id="p-', id, '"'), html, fixed = TRUE)[1],
              regexpr('id="p-translon_table"', html, fixed = TRUE)[1])
  }
  for (id in c("trigger_download_csv", "trigger_download_excel", "download_filtered_csv", "download_filtered_excel",
               "download_atlas", "atlas_plot", "filters", "plot_classes", "plot_position", "plot_score", "card")) {
    expect_match(html, paste0('id="p-', id, '"'), fixed = TRUE)
  }
  expect_match(html, 'id="p-simplified" type="checkbox"', fixed = TRUE)
})

test_that("download names carry species, date and suffix; display drops derived columns", {
  dir <- withr::local_tempdir()
  ref <- file.path(dir, "homo_sapiens"); dir.create(file.path(ref, "predicted_translons"), recursive = TRUE)
  fst::write_fst(data.frame(a = 1), file.path(ref, "predicted_translons", "predicted_translons_with_sequence.fst"))
  testthat::local_mocked_bindings(refFolder = function(df) ref, organism = function(df) "Homo sapiens", .package = "RiboCrypt")
  date <- format(file.mtime(file.path(ref, "predicted_translons", "predicted_translons_with_sequence.fst")), "%Y-%m-%d")
  expect_equal(generate_filename(NULL, "csv", FALSE), paste0("Homo_sapiens_predicted_translons_RiboCrypt_", date, ".csv"))
  expect_equal(generate_filename(NULL, "xlsx", FALSE, "_filtered"),
               paste0("Homo_sapiens_predicted_translons_RiboCrypt_filtered_", date, ".xlsx"))
  x <- translon_prepare_table(data.table::data.table(type = "uORF", coordinates = "1:1-9:+"))
  data.table::setattr(x, "exp", "e")
  expect_equal(names(translon_display_columns(x)), c("type", "coordinates"))
  expect_equal(attr(translon_display_columns(x), "exp"), "e")
  expect_null(attr(translon_display_columns(x, link = FALSE), "exp"))
  f <- file.path(dir, "t.csv"); translon_write_table(translon_display_columns(x, FALSE), f, "csv")
  expect_equal(names(data.table::fread(f)), c("type", "coordinates"))
  expect_error(translon_write_table(x, f, "pdf"))
  expect_equal(translon_experiment_of_species("homo_sapiens", c("all_merged-Homo_sapiens", "x")), "all_merged-Homo_sapiens")
  expect_true(is.na(translon_experiment_of_species("mus_musculus", "x")))
  expect_equal(translon_structure_ids(file.path(dir, "none")), character())
  pep <- file.path(dir, "pep", "1", "predictions"); dir.create(pep, recursive = TRUE)
  file.create(file.path(pep, c("pep7_unrelaxed_rank_001_alphafold2_ptm_model_1_seed_000.pdb", "pep8_other.pdb")))
  expect_equal(translon_structure_ids(file.path(dir, "pep")), "pep7")
})

test_that("legacy translon structure folders include folder 0 (models at its top level)", {
  dir <- withr::local_tempdir()
  pep <- file.path(dir, "pep2")
  f0 <- file.path(pep, "0"); f17 <- file.path(pep, "17", "predictions"); fn <- file.path(pep, "nRNA_9", "predictions")
  for (d in c(f0, f17, fn, file.path(pep, "18", "predictions"))) dir.create(d, recursive = TRUE)
  m <- "_unrelaxed_rank_001_alphafold2_ptm_model_1_seed_000.pdb"
  file.create(file.path(f0, paste0("pep1", m)), file.path(f17, paste0("pep2", m)),
              file.path(fn, paste0("ncRNA_pep3", m)), file.path(pep, "18", "predictions", paste0("pep4", m)))
  expect_setequal(translon_structure_dirs(pep), c(f0, f17, fn))
  expect_setequal(translon_structure_ids(pep), c("pep1", "pep2", "ncRNA_pep3"))
  expect_equal(pep_id_to_path("pep1", pep), file.path(f0, paste0("pep1", m)))
  expect_equal(pep_id_to_path("pep2", pep), file.path(f17, paste0("pep2", m)))
  expect_equal(suppressWarnings(utils::capture.output(x <- pep_id_to_path("pep4", pep))), "[1] \"Linker peptide id found, but file does not exist!\"")
  expect_equal(x, "")
})

test_that("table widget supports single-row selection for the card", {
  data <- data.table::data.table(ensembl_gene_id = "GENE", ensembl_tx_name = "TX", type = "uORF", ID = "pep1",
                                 coordinates = "1:1-9:+")
  data.table::setattr(data, "exp", "experiment")
  session <- list(ns = shiny::NS("predicted_translons"), clientData = list(
    url_hostname = "localhost", url_port = "7821", url_pathname = "/", url_protocol = "http:"))
  widget <- render_translon_datatable(data, session, selection = "single")
  expect_equal(widget$x$selection$mode, "single")
  expect_equal(render_translon_datatable(data, session)$x$selection$mode, "none")
})

test_that("the shipped column toggle preserves table state and rebinds safely", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript callback tests")
  withr::local_envvar(RIBOCRYPT_TRANSLON_JS = system.file("js", "translon_table_controls.js", package = "RiboCrypt"))
  result <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "translon-table-controls.cjs"))),
                                     stdout = TRUE, stderr = TRUE))
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
})

test_that("simplified translon columns keep localization fields in either case", {
  cols <- c("id", "a", "b", "type", "loc_prediction", "loc_prediction_score", "LOC_extra", "other")
  keep <- cols[RiboCrypt:::translon_simplified_columns(cols)]
  expect_true(all(c("loc_prediction", "loc_prediction_score", "LOC_extra") %in% keep))
  expect_false("other" %in% keep)
})
