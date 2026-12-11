# All-species index of the Ortholog view (R/ortholog_species_index.R): species with an ortholog of a gene (same
# rules as ortholog_candidate_genes() per target), the read filter, labels, defaults, the index reader and the
# coding-locus store (identical loci to the annotation path). Synthetic tables + the ORFik template experiment;
# no app data on disk.
library(data.table)

index_fixture <- function() {
  genes <- data.table(
    organism = c("Mus musculus", "Mus musculus", "Danio rerio", "Gorilla gorilla", "Macaca mulatta",
                 "Saccharomyces cerevisiae", "Rattus norvegicus", "Rattus norvegicus"),
    gene_id = c("M1", "M1", "Z1", "G1", "Q1", "Y1", "R1", "R2"),
    symbol = c("Xbp1", "Xbp1", "xbp1", "XBP1", "XBP1", "XBP1", "Xbp1", "Xbp1l"),
    tx = c("M1a", "M1b", "Z1a", "G1a", "Q1a", "Y1a", "R1a", "R2a"),
    primary = c(TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE),
    rfp_cds = c(500, 900, 3, NA, 40, 100, 20, 70), rna_cds = NA_real_)
  genes[, organism := factor(organism)]
  orgs <- levels(genes$organism)
  list(species = data.table(organism = orgs), genes = genes, gene_level = ortholog_index_gene_level(genes),
       built_at = "test")
}

index_table <- function() {
  ortholog_read_table(data.frame(
    organism_1 = c("Homo sapiens", "Homo sapiens", "Homo sapiens", "Mus musculus"),
    gene_1 = c("H1", "H1", "H1", "M1"),
    organism_2 = c("Mus musculus", "Danio rerio", "Rattus norvegicus", "Gorilla gorilla"),
    gene_2 = c("M1", "Z1", "R1", "G1")))
}

test_that("ortholog_available_species: table pairs, hub routes and same symbol per kingdom, as per target", {
  ix <- index_fixture(); tab <- index_table()
  withr::local_options(RiboCrypt.ortholog_hubs = c("homo_sapiens", "mus_musculus"))
  av <- ortholog_available_species(ix, "Homo sapiens", "H1", "XBP1", tab)
  # Gorilla via the mouse hub, macaque by symbol (no pair, same kingdom), yeast never (other kingdom)
  expect_setequal(av$organism, c("Danio rerio", "Gorilla gorilla", "Macaca mulatta", "Mus musculus", "Rattus norvegicus"))
  expect_equal(av[organism == "Gorilla gorilla"]$route, "ortholog table (via mus_musculus)")
  expect_equal(av[organism == "Macaca mulatta"]$route, "same symbol")
  expect_equal(av[organism == "Mus musculus"]$rfp, 900)        # best transcript of the gene
  expect_equal(av[organism == "Rattus norvegicus"]$gene_id, "R1") # the pair, not the other rat gene
  # identical species set to the per-target rule
  per_target <- vapply(setdiff(as.character(ix$species$organism), "Homo sapiens"), function(o) {
    g <- unique(ix$genes[organism == o, .(gene_id, symbol)])
    nrow(ortholog_candidate_genes("H1", "XBP1", "Homo sapiens", o, g, tab)) > 0
  }, logical(1))
  expect_setequal(av$organism, names(per_target)[per_target])
  expect_equal(nrow(ortholog_available_species(ix, "Homo sapiens", "H9", NA, tab)), 0L)
  expect_equal(nrow(ortholog_available_species(NULL, "Homo sapiens", "H1", "XBP1", tab)), 0L)
})

test_that("ortholog_filter_species applies the minimum RFP reads; species without counts pass only at 0", {
  ix <- index_fixture()
  av <- ortholog_available_species(ix, "Homo sapiens", "H1", "XBP1", index_table())
  expect_setequal(ortholog_filter_species(av, 0), av$organism)
  expect_setequal(ortholog_filter_species(av, 10), c("Macaca mulatta", "Mus musculus", "Rattus norvegicus"))
  expect_setequal(ortholog_filter_species(av, 100), "Mus musculus")
  expect_setequal(ortholog_filter_species(av, NA), av$organism)
  expect_identical(ortholog_filter_species(av[0], 10), character())
  lab <- ortholog_species_labels(av[organism %in% c("Mus musculus", "Gorilla gorilla")])
  expect_identical(unname(lab), c("Gorilla gorilla", "Mus musculus"))
  expect_match(names(lab)[2], "Mus musculus (Xbp1, 900 RFP reads)", fixed = TRUE)
  expect_match(names(lab)[1], "no counts", fixed = TRUE)
})

test_that("ortholog_default_targets falls back to the species with most reads when no preferred one is offered", {
  av <- data.table(organism = c("A a", "B b", "C c"), rfp = c(5, NA, 50))
  expect_identical(ortholog_default_targets(c("A a", "B b", "C c"), "X x", av), c("C c", "A a"))
  expect_identical(ortholog_default_targets(c("Mus musculus", "C c"), "Homo sapiens", av), "Mus musculus")
  expect_identical(ortholog_default_targets(character(), "X x", av), character())
})

test_that("ortholog_species_index_read: version check, stale inputs, path option", {
  d <- withr::local_tempdir()
  inp <- file.path(d, "symbols.fst"); writeLines("x", inp)
  ix <- index_fixture()
  sp <- data.table(organism = levels(ix$genes$organism), loci_tx = NA_character_, loci_exons = NA_character_,
                   genes_file = NA_character_)
  value <- list(version = ortholog_species_index_version, built_at = "t", species = sp,
                inputs = data.table(organism = "Mus musculus", path = inp, mtime = as.numeric(file.mtime(inp))))
  value$gene_level <- NULL
  fst::write_fst(ix$gene_level[, .(organism, org_n, rfp, rna, h_id, h_sym, gene_id, symbol, id_up, sym_up)],
                 file.path(d, ortholog_species_index_gene_file))
  qs2::qs_save(value, file.path(d, ortholog_species_index_file))
  withr::local_options(RiboCrypt.ortholog_species_index = d)
  expect_identical(ortholog_species_index_path(), file.path(d, ortholog_species_index_file))
  r <- ortholog_species_index_read()
  expect_false(any(r$species$stale))
  expect_false(any(r$species$loci_ok))
  expect_true(all(c("org_n", "h_id", "h_sym", "rfp") %in% names(r$gene_level)))   # strings stay on disk
  expect_false("gene_id" %in% names(r$gene_level))
  # lookups read the strings of the hit rows from the file: same result as the in-memory gene level
  tab <- index_table()
  r$species <- data.table(organism = levels(ix$genes$organism))
  expect_equal(ortholog_available_species(r, "Homo sapiens", "H1", "XBP1", tab)[, -"rna"],
               ortholog_available_species(ix, "Homo sapiens", "H1", "XBP1", tab)[, -"rna"])
  Sys.setFileTime(inp, Sys.time() + 3600)
  # the cache key holds the index mtime: touch the index too, as a rebuild would
  Sys.setFileTime(file.path(d, ortholog_species_index_file), Sys.time() + 10)
  r2 <- ortholog_species_index_read(file.path(d, ortholog_species_index_file))
  expect_identical(r2$species[stale == TRUE]$organism, "Mus musculus")
  value$version <- -1L
  qs2::qs_save(value, file.path(d, "old.qs2"))
  expect_null(ortholog_species_index_read(file.path(d, "old.qs2")))
  withr::local_options(RiboCrypt.ortholog_species_index = FALSE)
  expect_null(ortholog_species_index_path())
  withr::local_options(RiboCrypt.ortholog_species_index = file.path(d, "missing"))
  expect_null(ortholog_species_index_path())
})

test_that("coding-locus store gives the same loci as the annotation path", {
  skip_if_not_installed("ORFik")
  df <- suppressMessages(ORFik::ORFik.template.experiment())
  cds <- ORFik::loadRegion(df, "cds")
  skip_if(!length(cds))
  genes <- data.table(gene_id = paste0("G_", names(cds)), symbol = NA_character_, tx = names(cds))
  live <- list(organism = "Homo sapiens", experiments = list(RFP = df), genes = genes,
               gene_table = unique(genes[, .(gene_id, symbol)]), primary = names(cds)[1])
  store <- ortholog_index_loci_store(df)
  expect_identical(store$tx$tx, names(cds))
  d <- withr::local_tempdir()
  fst::write_fst(store$tx, file.path(d, "tx.fst")); fst::write_fst(store$exons, file.path(d, "ex.fst"))
  fast <- live; fast$experiments <- NULL; fast$loci_store <- c(tx = file.path(d, "tx.fst"), exons = file.path(d, "ex.fst"))
  norm <- function(L) lapply(L, function(l) {
    g <- unlist(l$tx)
    l$tx <- data.frame(s = as.character(GenomicRanges::seqnames(g)), a = GenomicRanges::start(g),
                       b = GenomicRanges::end(g), st = as.character(GenomicRanges::strand(g)))
    l[order(names(l))]
  })
  rc_mem_clear("ortholog")
  for (g in unique(genes$gene_id)) {
    a <- ortholog_gene_loci(live, g, 0L)
    b <- ortholog_gene_loci(fast, g, 0L)
    expect_identical(names(a), names(b))
    expect_equal(norm(a), norm(b))
  }
})

test_that("index paths are mapped between ~/livemount/Bio_data (processing) and ~/Bio_data (ribocrypt.org)", {
  root <- tempfile("rcmap")
  dir.create(file.path(root, "Bio_data", "references", "yeast"), recursive = TRUE)
  built <- file.path(root, "livemount", "Bio_data", "references", "yeast")
  x <- list(species = data.table::data.table(organism = "Yeast", reference_dir = built,
                                             txdb = file.path(built, "a.gtf.db"), loci_tx = "loci/yeast_tx.fst",
                                             n_tx = 3L, bigwig_fwd_RNA = NA_character_),
            inputs = data.table::data.table(organism = "Yeast", path = file.path(built, "a.gtf.db"), mtime = 1))
  y <- ortholog_index_localize_paths(x)
  local <- file.path(root, "Bio_data", "references", "yeast")
  expect_equal(y$species$reference_dir, local)
  expect_equal(y$species$txdb, file.path(local, "a.gtf.db"))
  expect_equal(y$inputs$path, file.path(local, "a.gtf.db"))
  expect_equal(y$species$loci_tx, "loci/yeast_tx.fst")       # relative paths untouched
  expect_true(is.na(y$species$bigwig_fwd_RNA))
  expect_equal(x$species$reference_dir, built)               # input not modified by reference
  # paths that exist (processing container) and paths with no mapped counterpart are left alone
  dir.create(built, recursive = TRUE)
  expect_identical(ortholog_index_localize_paths(x), x)
  unlink(built, recursive = TRUE); unlink(local, recursive = TRUE)
  expect_identical(ortholog_index_localize_paths(x), x)
})
