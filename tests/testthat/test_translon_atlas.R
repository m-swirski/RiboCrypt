translon_atlas_fixture <- function(dir) {
  mk <- function(org, dt) {
    d <- file.path(dir, org, "predicted_translons"); dir.create(d, recursive = TRUE)
    fst::write_fst(dt, file.path(d, "predicted_translons_with_sequence.fst"))
  }
  mk("homo_sapiens", data.frame(type = c("uORF", "uORF", "dORF"), length = c(9L, 12L, 30L),
                                ensembl_gene_id = c("G1", "G1", "G2"), ORFScores = c(1, 2, 3),
                                sequence_AA = c("MA*", "MAA*", "MAAAAAAAA*")))
  mk("saccharomyces_cerevisiae", data.frame(type = c("uORF", "NTE"), length = c(9L, 15L), start_codons = c("ATG", "CTG"),
                                            ensembl_gene_id = c("Y1", "Y2"), sequence_AA = c("MA*", "MAAA*")))
  mk("zz_unknown_species", data.frame(type = "uORF", length = 6L, sequence_AA = "M*"))
  dir.create(file.path(dir, "no_table_species"))
}

test_that("tables are found and summarised per class", {
  dir <- withr::local_tempdir()
  translon_atlas_fixture(dir)
  tables <- translon_atlas_tables(dir)
  expect_equal(tables$species_dir, c("homo_sapiens", "saccharomyces_cerevisiae", "zz_unknown_species"))
  expect_equal(tables$organism[2], "Saccharomyces cerevisiae")
  s <- translon_atlas_summarise(tables$path[1])
  expect_equal(s[class == "uORF"]$n, 2L); expect_equal(s[class == "uORF"]$n_genes, 1L)
  expect_equal(s[class == "uORF"]$median_length, 10.5)  # 3 * nchar(sequence_AA): 9, 12
  expect_equal(s[class == "uORF"]$unknown_start, 2L)
  expect_equal(unique(s$species_median_length), 12)
  y <- translon_atlas_summarise(tables$path[2])
  expect_equal(y[class == "NTE"]$near_cognate, 1L)
  g <- translon_atlas_summarise(tables$path[1], start_codons = c("ATG", "GTG", "ATG"))
  expect_equal(g[class == "uORF"]$atg, 1L)
})

test_that("a symlinked alias species directory is listed once, under the real directory name", {
  dir <- withr::local_tempdir()
  translon_atlas_fixture(dir)
  skip_if_not(file.symlink(file.path(dir, "saccharomyces_cerevisiae"), file.path(dir, "saccharomyces_cerevisiae_s288c")))
  # alias sorting before its target too
  skip_if_not(file.symlink(file.path(dir, "zz_unknown_species"), file.path(dir, "aa_alias_of_zz")))
  tables <- translon_atlas_tables(dir)
  expect_equal(tables$species_dir, c("homo_sapiens", "saccharomyces_cerevisiae", "zz_unknown_species"))
  expect_false(anyDuplicated(normalizePath(tables$path)) > 0)
  out <- translon_atlas_build(dir, file.path(withr::local_tempdir(), "atlas.fst"))
  expect_setequal(unique(out$species_dir), c("homo_sapiens", "saccharomyces_cerevisiae", "zz_unknown_species"))
  # only an alias whose target lives outside the references directory: kept under the alias name
  other <- withr::local_tempdir(); translon_atlas_fixture(other)
  dir2 <- withr::local_tempdir()
  skip_if_not(file.symlink(file.path(other, "homo_sapiens"), file.path(dir2, "human_alias")))
  expect_equal(translon_atlas_tables(dir2)$species_dir, "human_alias")
})

test_that("summary is cached by mtime and the product is used when current", {
  dir <- withr::local_tempdir()
  translon_atlas_fixture(dir)
  rc_mem_clear("translon_atlas")
  tables <- translon_atlas_tables(dir)
  calls <- 0L
  s <- translon_atlas_summary(tables, progress = function(i, n, sp) calls <<- calls + 1L)
  expect_equal(calls, 3L)
  expect_true(all(s$source == "table"))
  s2 <- translon_atlas_summary(tables, progress = function(i, n, sp) calls <<- calls + 1L)
  expect_equal(calls, 3L)
  expect_equal(s, s2)
  # product: current rows are read from it, stale species from their table
  rc_mem_clear("translon_atlas")
  product <- file.path(dir, "translon_atlas_summary.fst")
  translon_atlas_build(dir, product)
  pre <- fst::read_fst(product, as.data.table = TRUE)
  pre[species_dir == "zz_unknown_species", mtime := mtime - 100]
  fst::write_fst(pre, product)
  read <- character()
  s3 <- translon_atlas_summary(tables, product, progress = function(i, n, sp) read <<- c(read, sp))
  expect_equal(read, "zz_unknown_species")
  expect_equal(sort(unique(s3[source == "product"]$species_dir)), c("homo_sapiens", "saccharomyces_cerevisiae"))
  expect_equal(translon_atlas_product_path(dir, option = NULL), product)
  expect_equal(translon_atlas_product_path(NULL, option = dir), product)
  expect_null(translon_atlas_product_path(file.path(dir, "none"), option = NULL))
})

test_that("species table follows the home tree order and the plot builds (desktop, phone)", {
  ord <- translon_atlas_order(c("Mus musculus", "Zeta species", "Homo sapiens"),
                              data.frame(species = c("Homo sapiens", "Mus musculus"), clade = "Mammals"))
  expect_equal(ord$organism, c("Homo sapiens", "Mus musculus", "Zeta species"))
  expect_equal(ord$clade, c("Mammals", "Mammals", "Other"))
  dir <- withr::local_tempdir()
  translon_atlas_fixture(dir)
  sp <- translon_atlas_species(translon_atlas_summary(translon_atlas_tables(dir)))
  expect_equal(sp$organism[1], "Homo sapiens")
  expect_equal(sp$translons, c(3L, 2L, 1L))
  expect_true(is.na(sp$atg_share[1])); expect_equal(sp$atg_share[2], 50)
  expect_true(all(c("n_uORF", "n_dORF", "n_NTE", "table_date") %in% names(sp)))
  expect_equal(sp$n_dORF, c(1L, 0L, 0L))
  for (phone in c(FALSE, TRUE)) for (mode in c("share", "count")) {
    b <- plotly::plotly_build(translon_atlas_plot(sp, mode, phone))
    expect_true(any(vapply(b$x$data, function(t) identical(t$type, "bar"), TRUE)))
    expect_true("homo_sapiens" %in% unlist(lapply(b$x$data, `[[`, "customdata")))
  }
  expect_s3_class(plotly::plotly_build(translon_atlas_plot(data.table::data.table())), "plotly")
  expect_true(all(c("Mammals", "Bacteria", "Archaea") %in% names(translon_clade_colors())))
})
