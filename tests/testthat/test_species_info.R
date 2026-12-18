# species_info.csv (reference folders) -> rc_species_info(), home catalog / hover fields, Data > Genomes page

si_fixture <- function() {
  root <- tempfile("si_"); exp_dir <- file.path(root, "exp"); ref <- file.path(root, "references")
  dir.create(exp_dir, recursive = TRUE)
  header <- function(name, folder, organism) writeLines(c(
    sprintf('"name","%s","","","",""', name),
    sprintf('"gff","%s/%s/x.gtf.db","","","organism","%s"', ref, folder, organism),
    '"fasta","x.fa","","","",""', '"libtype","stage","rep","condition","fraction","filepath"'),
    file.path(exp_dir, paste0(name, ".csv")))
  info <- function(folder, ...) {
    d <- file.path(ref, folder); dir.create(d, recursive = TRUE, showWarnings = FALSE)
    row <- as.list(stats::setNames(rep("", length(rc_species_info_columns())), rc_species_info_columns()))
    row$folder <- folder; row[names(list(...))] <- list(...)
    data.table::fwrite(data.table::as.data.table(row), file.path(d, "species_info.csv"))
  }
  header("all_merged-Homo_sapiens", "homo_sapiens", "Homo sapiens")
  header("PRJ1-homo_sapiens_x_sars_cov2", "homo_sapiens_x_sars_cov2", "Homo sapiens x Sars cov2")
  header("PRJ2-sars_cov2", "sars_cov2", "Sars cov2")
  header("PRJ3-danio_rerio", "danio_rerio", "Danio rerio")   # no species_info.csv: fallback
  info("homo_sapiens", scientific_name = "Homo sapiens", display_name = "Homo sapiens", common_name = "human",
       species_taxid = "9606", kingdom = "Animalia", group = "Mammals", phylum = "Chordata", class = "Mammalia",
       genetic_code = "1", mito_genetic_code = "2", assembly_name = "GRCh38", annotation_source = "Ensembl",
       annotation_release = "108", genome_size_bp = "3099750718", n_sequences = "194", organelle_sequences = "MT:16569")
  info("homo_sapiens_x_sars_cov2", scientific_name = "Homo sapiens x sars cov2", kingdom = "Composite",
       display_name = "Homo sapiens x sars cov2")
  info("sars_cov2", scientific_name = "Betacoronavirus pandemicum", display_name = "SARS-CoV-2", species_taxid = "3418604",
       kingdom = "Viruses", group = "Viruses", strain = "Wuhan-Hu-1 <isolate>", genetic_code = "1", mito_genetic_code = "0")
  all_exp <- data.table::data.table(
    name = c("all_merged-Homo_sapiens", "all_samples-Homo_sapiens", "PRJ1-homo_sapiens_x_sars_cov2", "PRJ2-sars_cov2",
             "PRJ3-danio_rerio"),
    organism = c("Homo sapiens", "Homo sapiens", "Homo sapiens x Sars cov2", "Sars cov2", "Danio rerio"))
  list(exp_dir = exp_dir, ref = ref, all_exp = all_exp)
}

test_that("rc_species_info reads species_info.csv next to each experiment's reference, NA rows otherwise", {
  f <- si_fixture()
  si <- rc_species_info(f$all_exp, exp_dir = f$exp_dir, ref_dir = f$ref)
  expect_equal(si$organism, sort(unique(f$all_exp$organism)))
  expect_equal(names(si), c("organism", "info_found", rc_species_info_columns()))
  expect_equal(si[organism == "Sars cov2"]$display_name, "SARS-CoV-2")
  expect_equal(si[organism == "Homo sapiens"]$species_taxid, "9606")
  expect_false(si[organism == "Danio rerio"]$info_found)
  expect_true(is.na(si[organism == "Danio rerio"]$scientific_name))
  # no header (experiment CSV missing): folder guessed from the organism under the reference directory
  e2 <- data.table::data.table(name = "nope", organism = "Homo sapiens")
  expect_equal(rc_species_info(e2, exp_dir = f$exp_dir, ref_dir = f$ref)$common_name, "human")
  # info_dir: <dir>/<folder>/species_info.csv instead of the reference folder
  alt <- tempfile("alt_"); dir.create(file.path(alt, "sars_cov2"), recursive = TRUE)
  data.table::fwrite(data.table::data.table(folder = "sars_cov2", display_name = "Alt"), file.path(alt, "sars_cov2", "species_info.csv"))
  a <- rc_species_info(f$all_exp, exp_dir = f$exp_dir, info_dir = alt, ref_dir = f$ref)
  expect_equal(a[organism == "Sars cov2"]$display_name, "Alt")
  expect_false(a[organism == "Homo sapiens"]$info_found)   # missing column set / file: graceful
  # switched off
  withr::with_options(list(RiboCrypt.species_info = FALSE), {
    off <- rc_species_info(f$all_exp, exp_dir = f$exp_dir, ref_dir = f$ref)
    expect_false(any(off$info_found))
  })
  # unreadable directories and empty catalogs
  expect_false(any(rc_species_info(f$all_exp, exp_dir = NA_character_, ref_dir = NA_character_)$info_found))
  expect_equal(nrow(rc_species_info(f$all_exp[0], exp_dir = f$exp_dir, ref_dir = f$ref)), 0L)
  expect_null(rc_species_info_read(file.path(f$ref, "missing.csv")))
})

test_that("home catalog: display names, clade and hover fields from species_info, old behaviour without it", {
  f <- si_fixture()
  si <- rc_species_info(f$all_exp, exp_dir = f$exp_dir, ref_dir = f$ref)
  m <- data.table::data.table(ScientificName = c("Homo sapiens", "Sars cov2"), Run = c("A", "B"), BioProject = c("P1", "P2"))
  a <- rc_home_catalog(f$all_exp, m, species_info = si)
  expect_equal(a$name, c("Danio rerio", "Homo sapiens", "Sars cov2"))   # keys unchanged (click targets, counts)
  s <- a[a$name == "Sars cov2", ]
  expect_equal(c(s$display, s$binomial, s$taxid, s$clade), c("SARS-CoV-2", "Betacoronavirus pandemicum", "3418604", "Viruses"))
  expect_true(is.na(s$mito_genetic_code))   # "0" = no mito code
  h <- a[a$name == "Homo sapiens", ]   # the host's own reference, not the composite
  expect_equal(c(h$common_name, h$lineage, h$assembly, h$annotation, h$mito_genetic_code),
               c("human", "Chordata › Mammalia", "GRCh38", "Ensembl 108", "2"))
  d <- a[a$name == "Danio rerio", ]
  expect_true(is.na(d$display)); expect_equal(d$clade, "Other vertebrates")   # species_clades.csv fallback
  old <- rc_home_catalog(f$all_exp, m, species_info = NULL)
  expect_equal(old$name, a$name); expect_equal(old$libraries, a$libraries); expect_true(all(is.na(old$display)))
  expect_equal(old$clade[old$name == "Sars cov2"], "Viruses")   # species_clades.csv
  ch <- rc_home_species_choices(a$name, f$all_exp, si)
  expect_equal(unname(ch), a$name)
  expect_equal(names(ch), c("Danio rerio", "Homo sapiens (human)", "SARS-CoV-2 (Betacoronavirus pandemicum)"))
})

test_that("Genomes table: one row per genome, counts, taxonomy link, escaped display", {
  f <- si_fixture()
  si <- rc_species_info(f$all_exp, exp_dir = f$exp_dir, ref_dir = f$ref)
  m <- data.table::data.table(ScientificName = c("Homo sapiens", "Homo sapiens", "Homo sapiens", "Sars cov2"),
                              Run = c("A", "B", "B", "C"), BioProject = c("P1", "P1", "P2", "P3"))
  g <- rc_genomes_table(f$all_exp, m, si, collections = "all_samples-Homo_sapiens")
  expect_equal(nrow(g), 4L)
  expect_equal(g$organism[1], "Homo sapiens")   # most libraries first
  h <- g[organism == "Homo sapiens"]
  expect_equal(c(h$libraries, h$studies, h$experiments), c(2L, 2L, 2L))
  expect_equal(h$collection, "all_samples-Homo_sapiens"); expect_equal(h$genome_mb, 3099.75)
  expect_equal(g[organism == "Sars cov2"]$display, "SARS-CoV-2")
  expect_equal(g[organism == "Danio rerio"]$binomial, "Danio rerio")
  expect_false(g[organism == "Danio rerio"]$info_found)
  expect_equal(rc_taxonomy_url(c("9606", NA, "x")),
               c("https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=9606", NA, NA))
  d <- rc_genomes_display(g)
  hs <- grepl("<i>Homo sapiens</i>", d$Organism, fixed = TRUE)
  expect_match(d$Taxid[hs], "wwwtax.cgi?id=9606", fixed = TRUE)
  expect_match(d$Organism[grepl("SARS", d$Organism)], "SARS-CoV-2 <i class='rc-genomes-bin'>Betacoronavirus pandemicum</i>", fixed = TRUE)
  # 2026-12-18: lineage in the tooltip, strain in the card only; species_info assembly / annotation without the stored table
  expect_match(d$Organism[hs], "title='Mammals. Chordata", fixed = TRUE)
  expect_equal(d[["Assembly name"]][hs], "GRCh38")
  expect_equal(d$Annotation[hs], "Ensembl 108")
  expect_false(any(grepl("title=''", d$Annotation, fixed = TRUE) | grepl("title='.'", d$Organism, fixed = TRUE)))
  # card: all fields of the species_info row, or a note without the file
  card <- as.character(rc_genomes_card(g[organism == "Sars cov2"], si[organism == "Sars cov2"]))
  expect_match(card, "Betacoronavirus pandemicum"); expect_match(card, "NCBI Taxonomy")
  expect_match(card, "&lt;isolate&gt;", fixed = TRUE)
  expect_equal(rc_genomes_field_label(c("ncbi_scientific_name", "common_name")), c("NCBI scientific name", "Common name"))
  expect_match(as.character(rc_genomes_card(g[organism == "Danio rerio"], si[organism == "Danio rerio"])), "No species_info.csv")
  expect_match(as.character(rc_genomes_card(h, si[organism == "Homo sapiens"])), "Open in Select")
  # no species info at all: counts only
  g0 <- rc_genomes_table(f$all_exp, NULL, NULL)
  expect_equal(nrow(g0), 4L); expect_true(all(g0$libraries == 0L)); expect_false(any(g0$info_found))
})

test_that("Genomes page: UI in the Data menu, server opens a collection in Select", {
  ui <- as.character(genomes_ui("genomes"))
  expect_match(ui, 'data-value="genomes"', fixed = TRUE)
  expect_match(ui, "genomes-table", fixed = TRUE)
  f <- si_fixture()
  m <- data.table::data.table(ScientificName = "Homo sapiens", Run = "A", BioProject = "P1")
  withr::with_options(list(RiboCrypt.species_info_dir = f$ref), {
    shiny::testServer(genomes_server, args = list(all_exp = f$all_exp, metadata = m,
                                                  collections = "all_samples-Homo_sapiens"), {
      expect_null(row())
      session$setInputs(table_rows_selected = 1L)
      expect_equal(row()$organism, "Homo sapiens")
      session$setInputs(open_select = 1)
      expect_equal(session$returned$select_request()$collection, "all_samples-Homo_sapiens")
    })
  })
  app_src <- testthat::test_path("..", "..", "R", "RiboCrypt_app.R")
  if (file.exists(app_src)) expect_match(paste(readLines(app_src), collapse = "\n"), 'genomes_ui("genomes")', fixed = TRUE)
})

test_that("QA3-10: a selected genome row hidden by the table filter has no details card and no Open in Select", {
  f <- si_fixture()
  m <- data.table::data.table(ScientificName = "Homo sapiens", Run = "A", BioProject = "P1")
  withr::with_options(list(RiboCrypt.species_info_dir = f$ref), {
    shiny::testServer(genomes_server, args = list(all_exp = f$all_exp, metadata = m,
                                                  collections = "all_samples-Homo_sapiens"), {
      session$setInputs(table_rows_selected = 1L, table_rows_all = c(1L, 2L))
      expect_equal(row()$organism, "Homo sapiens")
      session$setInputs(table_rows_all = integer())          # filter "no_genome_match_123": no rows match
      expect_null(row())
      expect_null(output$card$html)
      session$setInputs(open_select = 1)
      expect_null(session$returned$select_request())
      session$setInputs(table_rows_all = 1L)                 # filter cleared: the card is back
      expect_equal(row()$organism, "Homo sapiens")
    })
  })
})
