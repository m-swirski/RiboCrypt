# Translons page speed (speed_translon_page.R, t1202-68): shared caches give the values of the per-session path.

translon_speed_fixture <- function() {
  dt <- data.table::data.table(
    ID = c("pep1", "pep2", "pep3", "pep4", "pep5"), external_gene_name = c("ATF4", "ATF4", "GCN4", NA, "X"),
    ensembl_gene_id = c("ENSG1", "ENSG1", "ENSG2", "ENSG3", "ENSG4"),
    ensembl_tx_name = c("ENST1", "ENST1", "ENST2", NA, "ENST4"),
    coordinates = c("chr1:1-30:+", "chr1:10-30:+", "chr2:5-40:-", "chr3:1-9:+", "bad"),
    type = c("uORF", "NTE", "dORF", "uORF", NA), sequence_AA = c("MAAAAAAAA*", "MAAAAA*", "MAAAAAAAAAAA*", "MA*", ""),
    start_codons = c("ATG", "CTG", "ATG", "GTG", NA), F1 = c(10, 5, 3, 0, 1), F2 = c(1, 1, 1, 0, 1), F3 = c(1, 0, 2, 0, 1),
    ORFScores = c(2.5, 1.2345678, NA, 0.5, 1))
  data.table::setattr(dt, "exp", "all_merged-Homo_sapiens")
  translon_prepare_table(dt)
}

test_that("filter values fill absent inputs with the sidebar defaults (one render instead of three)", {
  x <- translon_speed_fixture()
  spec <- translon_filter_spec(x)
  before <- translon_filter_values(list(search = NULL), spec)
  # the inputs the sidebar sends after it is drawn (slider in codons, empty selectize = NULL, numeric NA)
  ui <- list(class = spec$classes, start_class = spec$start_classes,
             length = c(floor(spec$length[1] / 3), ceiling(spec$length[2] / 3)), score_column = names(spec$scores)[1],
             score_min = NA, biotype = NULL, method = NULL, localisation = NULL, ti = NULL, structures = NULL, search = "")
  after <- translon_filter_values(ui, spec)
  expect_identical(before, after)
  # same rows as the previous filter list of the page in its final state (inputs present)
  old <- list(class = ui$class, start_class = ui$start_class, length = ui$length * 3, score_column = ui$score_column,
              score_min = ui$score_min, biotype = NULL, method = NULL, localisation = NULL, ti = NULL, structures = NULL, search = "")
  expect_identical(translon_apply_filters(x, after), translon_apply_filters(x, old))
  # a user filter is kept
  f <- translon_filter_values(modifyList(ui, list(class = "uORF", score_min = 1, search = "atf")), spec)
  expect_identical(f$class, "uORF"); expect_identical(f$score_min, 1); expect_identical(f$search, "atf")
  expect_identical(translon_apply_filters(x, f)$ID, "pep1")
})

test_that("a filter that drops no row returns the table itself, else the same rows as before", {
  x <- translon_speed_fixture()
  none <- list(class = NULL, start_class = NULL, length = NULL, search = "")
  expect_identical(translon_apply_filters(x, none), x)
  expect_identical(attr(translon_apply_filters(x, none), "exp"), "all_merged-Homo_sapiens")
  some <- translon_apply_filters(x, list(class = c("uORF", "NTE")))
  expect_identical(some, x[which(x$rc_class %in% c("uORF", "NTE"))])
})

test_that("TI candidates without precomputed stop keys equal the full-table computation", {
  x <- translon_speed_fixture()
  stops <- translon_stop_keys(x$coordinates)
  for (i in seq_len(nrow(x))) expect_identical(translon_ti_candidates(x, i), translon_ti_candidates(x, i, stops), info = i)
  expect_identical(translon_ti_candidates(x, 1L), 1:2)
  y <- data.table::copy(x)[, ensembl_tx_name := NULL]
  for (i in seq_len(nrow(y))) expect_identical(translon_ti_candidates(y, i), translon_ti_candidates(y, i, translon_stop_keys(y$coordinates)))
})

test_that("links from host-free tails equal links built with the host", {
  x <- translon_display_columns(translon_speed_fixture())
  for (host in c("https://ribocrypt.org", "http://127.0.0.1:7850", "")) {
    urls <- translon_rc_urls(x, host)
    expect_identical(translon_table_with_links(x, host)$link,
                     paste0('<a href=', urls, ' target=\"_blank\">', translon_link_labels(x, length(urls)), '</a>'))
  }
})

test_that("the shared table widget equals the widget a session builds, for every host", {
  rc_app_memo_clear(c("translon_widget_base", "translon_display"))
  x <- translon_speed_fixture()
  key <- list(list("path", 1), translon_filter_values(list(), translon_filter_spec(x)))
  session <- list(ns = shiny::NS("predicted_translons"))
  for (host in c("https://ribocrypt.org", "http://127.0.0.1:7850")) {
    direct <- render_translon_datatable(translon_table_with_links(translon_display_columns(x), host), session,
                                        add_links = FALSE, selection = "single")
    shared <- translon_table_widget(x, key, host, session)
    expect_identical(shared$x, direct$x)
    expect_identical(shared$dependencies, direct$dependencies)
    expect_identical(translon_table_widget(x, key, host, session), shared)  # memo hit
  }
  rc_app_memo_clear(c("translon_widget_base", "translon_display"))
})

test_that("the prepared table is read once per table version", {
  rc_mem_clear("translon_page")
  x <- translon_speed_fixture()
  dir <- withr::local_tempdir()
  ref <- file.path(dir, "ref")
  dir.create(file.path(ref, "predicted_translons"), recursive = TRUE)
  fst::write_fst(as.data.frame(x[, 1:12]), file.path(ref, "predicted_translons", "predicted_translons_with_sequence.fst"))
  raw <- data.table::as.data.table(fst::read_fst(file.path(ref, "predicted_translons", "predicted_translons_with_sequence.fst")))
  data.table::setattr(raw, "exp", "e")
  local_mocked_bindings(refFolder = function(df) ref)
  calls <- 0L
  local_mocked_bindings(translon_genome_start_codons = function(df, table) { calls <<- calls + 1L; NULL })
  a <- translon_page_table(NULL, raw)
  b <- translon_page_table(NULL, raw)
  expect_identical(a, translon_prepare_table(raw))
  expect_identical(a, b)
  expect_identical(calls, 1L)
  rc_mem_clear("translon_page")
})

test_that("start codon pieces are joined as the split/paste version did", {
  ref <- function(seqs, n) toupper(vapply(split(seqs, rep(seq_along(n), n)), paste, character(1), collapse = ""))
  seqs <- c("atg", "CT", "G", "gtg", "A", "T", "G", "TTG")
  n <- c(1L, 2L, 1L, 3L, 1L)
  expect_identical(translon_join_codon_pieces(seqs, n), ref(seqs, n))
  big <- rep(c(1L, 2L), length.out = 1e5); s <- rep("a", sum(big))
  expect_identical(translon_join_codon_pieces(s, big), ref(s, big))
  expect_identical(translon_join_codon_pieces(c("ATG", "CTG"), c(1L, 0L, 1L)), ref(c("ATG", "CTG"), c(1L, 0L, 1L)))
})

test_that("the start codon product is used when current and ignored when stale or of another length", {
  dir <- withr::local_tempdir()
  path <- file.path(dir, "predicted_translons_with_sequence.fst")
  fst::write_fst(data.frame(a = 1:3), path)
  saveRDS(list(), sub("\\.fst$", "_ranges.rds", path))
  expect_null(translon_start_codons_read(path, 3L))
  Sys.sleep(1.1)
  fst::write_fst(data.frame(start_codon = c("ATG", "CTG", NA)), translon_start_codons_file(path))
  expect_identical(translon_start_codons_read(path, 3L), c(`1` = "ATG", `2` = "CTG", `3` = NA))
  expect_null(translon_start_codons_read(path, 4L))
  Sys.sleep(1.1)
  fst::write_fst(data.frame(a = 1:3), path)  # table rebuilt after the product
  expect_null(translon_start_codons_read(path, 3L))
})
