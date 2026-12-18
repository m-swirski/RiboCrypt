# Standardized genome metadata (R/genome_metadata.R) and the Data > Genomes page built on it (R/page_genomes.R)

gm_fixture <- function() {
  root <- tempfile("gm_"); ref <- file.path(root, "references"); exp_dir <- file.path(root, "exp")
  dir.create(exp_dir, recursive = TRUE)
  mk <- function(folder, files = list(), info = list(), rs = NULL) {
    d <- file.path(ref, folder); dir.create(d, recursive = TRUE, showWarnings = FALSE)
    for (f in names(files)) writeLines(files[[f]], file.path(d, f))
    row <- as.list(stats::setNames(rep("", length(rc_species_info_columns())), rc_species_info_columns()))
    row$folder <- folder; row[names(info)] <- info
    data.table::fwrite(data.table::as.data.table(row), file.path(d, "species_info.csv"))
    if (!is.null(rs)) saveRDS(rs, file.path(d, "reference_source.rds"))
    d
  }
  header <- function(name, folder, gtf, organism) writeLines(c(
    sprintf('"name","%s","","","",""', name),
    sprintf('"gff","%s/%s/%s.db","","","organism","%s"', ref, folder, gtf, organism),
    sprintf('"fasta","%s/%s/genome.fa","","","",""', ref, folder), '"libtype","stage","rep","condition","fraction","filepath"'),
    file.path(exp_dir, paste0(name, ".csv")))
  ens_gtf <- c("#!genome-build GRCh38.p13", "#!genome-version GRCh38", "#!genome-date 2013-12",
               "#!genome-build-accession GCA_000001405.28", "#!genebuild-last-updated 2022-07", "1\tensembl\tgene\t1\t10\t.\t+\t.\tgene_id \"G\";")
  hs_files <- list(ens_gtf, c(">1 dna:chromosome chromosome:GRCh38:1:1:248956422:1 REF", "ACGT"),
                   c("assembly_accession", "GCF_000001405.40"))
  names(hs_files) <- c("Homo_sapiens.GRCh38.108_ensembl.gtf", "genome.fa", "doc_Homo_sapiens_db_refseq.tsv")
  mk("homo_sapiens", hs_files,
     list(scientific_name = "Homo sapiens", common_name = "human", species_taxid = "9606", kingdom = "Animalia",
          group = "Mammals", phylum = "Chordata", class = "Mammalia"))
  dir.create(file.path(ref, "homo_sapiens", "gene_sets", "go"), recursive = TRUE)
  writeLines(c("organism folder: homo_sapiens (taxid 9606)", "UniProt-GOA reference proteome: UP000005640.tsv.gz",
               "NCBI gene2go + gene_info: 2026-12-13 / 2026-12-15", "GO ontology: releases/2026-07-26",
               "genes: 20446, annotated: 19714 (96.4%)", "written: 2026-12-16T09:07:20Z"),
             file.path(ref, "homo_sapiens", "gene_sets", "go", "SOURCE.txt"))
  header("all_merged-Homo_sapiens", "homo_sapiens", "Homo_sapiens.GRCh38.108_ensembl.gtf", "Homo sapiens")
  # NCBI RefSeq download (biomartr): accession from the header and the download record
  gg_files <- list(c("##gff-version 3", "#!gff-spec-version 1.21",
       "#!processor NCBI annotwriter", "#!genome-build NHGRI_mGorGor1-v2.1_pri",
       "#!genome-build-accession NCBI_Assembly:GCF_029281585.2", "#!annotation-source NCBI RefSeq GCF_029281585.2-RS_2025_04",
       "#!annotation-date 04/02/2025"), c(">NC_073224.2 Gorilla gorilla chromosome 1", "ACGT"),
       c("assembly_accession", "GCF_029281585.2"))
  names(gg_files) <- c("Gorilla_gorilla_genomic_refseq.gff", "genome.fa", "doc_Gorilla_gorilla_db_refseq.tsv")
  mk("gorilla_gorilla", gg_files, list(scientific_name = "Gorilla gorilla", species_taxid = "9593", kingdom = "Animalia", group = "Mammals"))
  header("PRJ1-gorilla_gorilla", "gorilla_gorilla", "Gorilla_gorilla_genomic_refseq.gff", "Gorilla gorilla")
  # Ensembl Genomes plant
  mk("arabidopsis_thaliana", list(Arabidopsis_thaliana.TAIR10.56_ensembl.gtf = c("#!genome-build TAIR10",
       "#!genome-build-accession GCA_000001735.1", "#!genebuild-last-updated 2010-09"),
       genome.fa = c(">1 dna:chromosome chromosome:TAIR10:1:1:30427671:1 REF", "ACGT")),
     list(scientific_name = "Arabidopsis thaliana", kingdom = "Plantae", group = "Plants"))
  header("PRJ2-arabidopsis_thaliana", "arabidopsis_thaliana", "Arabidopsis_thaliana.TAIR10.56_ensembl.gtf", "Arabidopsis thaliana")
  # custom reference without any accession
  mk("culex_tarsalis", list(Culex_tarsalis_custom_genomic.gff3 = c("##gff-version 3", "##genome-build CtarK1"),
       genome.fa = c(">tig00000001 LN:i:679564", "ACGT")),
     list(scientific_name = "Culex tarsalis", kingdom = "Animalia", group = "Invertebrates"),
     rs = list(organism = "Culex tarsalis", accession = NULL, genome_source = "/x/Culex-tarsalis_CtarK1.fa.gz"))
  header("PRJ3-culex_tarsalis", "culex_tarsalis", "Culex_tarsalis_custom_genomic.gff3", "Culex tarsalis")
  # conflicting evidence: header GCA_ vs a different assembly in reference_source.rds
  mk("sus_scrofa", list(Sus_scrofa.Sscrofa11.1.113._ensembl.gtf = c("#!genome-build Sscrofa11.1",
       "#!genome-build-accession GCA_000003025.6", "#!genebuild-last-updated 2024-08"),
       genome.fa = c(">1 dna:primary_assembly primary_assembly:Sscrofa11.1:1:1:274330532:1 REF", "ACGT")),
     list(scientific_name = "Sus scrofa", common_name = "pig", kingdom = "Animalia", group = "Mammals"),
     rs = list(accession = "GCA_031306245.1"))
  header("PRJ4-sus_scrofa", "sus_scrofa", "Sus_scrofa.Sscrofa11.1.113._ensembl.gtf", "Sus scrofa")
  # composite host x virus: the host's assembly and annotation
  mk("homo_sapiens_x_sars_cov2", list(homo_sapiens_x_sars_cov2.gtf = ens_gtf,
       genome.fa = c(">1 dna:chromosome chromosome:GRCh38:1:1:248956422:1 REF", "ACGT")),
     list(scientific_name = "Homo sapiens x sars cov2", kingdom = "Composite", composite_parts = "Homo sapiens + Sars cov2"))
  header("PRJ5-homo_sapiens_x_sars_cov2", "homo_sapiens_x_sars_cov2", "homo_sapiens_x_sars_cov2.gtf", "Homo sapiens x Sars cov2")
  ncbi <- data.table::data.table(
    accession = c("GCA_000001405.28", "GCF_029281585.2", "GCA_000001735.1", "GCA_000003025.6", "GCA_031306245.1"),
    assembly_name = c("GRCh38.p13", "NHGRI_mGorGor1-v2.1_pri", "TAIR10", "Sscrofa11.1", "x"),
    genbank = c("GCA_000001405.28", "GCA_029281585.3", "GCA_000001735.1", "GCA_000003025.6", NA),
    refseq = c("GCF_000001405.39", "GCF_029281585.2", "GCF_000001735.3", "GCF_000003025.6", NA),
    similarity = c("different", "different", "identical", "different", NA),
    assembly_level = "Chromosome", refseq_category = c("na", "reference genome", "reference genome", "na", "na"),
    submission_date = "2019/02/28",
    ftp_genbank = c("ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.28_GRCh38.p13", NA, NA, NA, NA),
    ftp_refseq = c(NA, "ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/029/281/585/GCF_029281585.2_NHGRI_mGorGor1-v2.1_pri", NA, NA, NA))
  list(ref = ref, exp_dir = exp_dir, ncbi = ncbi)
}

test_that("parsers: accessions, annotation headers, Ensembl release, FASTA assembly, FTP dirs", {
  expect_equal(rc_assembly_accessions(c("NCBI_Assembly:GCF_000001405.39", "GCA_000001405.28 x GCA_000001405", NA)),
               c("GCF_000001405.39", "GCA_000001405.28"))
  expect_equal(rc_assembly_accessions(character()), character())
  f <- tempfile(fileext = ".gtf")
  writeLines(c("#!genome-build GRCh38.p13", "##genome-build dup", "#!genome-build-accession GCA_000001405.28", "1\tx\tgene"), f)
  h <- rc_annotation_header(f)
  expect_equal(unname(h[c("genome-build", "genome-build-accession")]), c("GRCh38.p13", "GCA_000001405.28"))
  expect_equal(rc_annotation_header(tempfile()), character())
  expect_equal(rc_ensembl_release(c("Homo_sapiens.GRCh38.108_ensembl.gtf", "Sus_scrofa.Sscrofa11.1.113._ensembl.gtf",
                                    "Zea_mays.Zm-B73-REFERENCE-NAM-5.0.56.gtf", "X_GCF_000240135.3.star_exons.gtf")),
               c("108", "113", "56", NA))
  expect_equal(rc_fasta_assembly(">1 dna:chromosome chromosome:GRCh38:1:1:248956422:1 REF"), "GRCh38")
  expect_true(is.na(rc_fasta_assembly(">NC_073224.2 Gorilla gorilla")))
  expect_equal(rc_ncbi_ftp_dir(c("GCA_000001405.28", NA)), c("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/", NA))
  expect_equal(rc_ncbi_ftp_dir("GCA_000001405.28", "ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.28_GRCh38.p13"),
               "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.28_GRCh38.p13/")
  expect_equal(rc_ensembl_division(c("Plants", "Fungi", "Bacteria", "Protists", "Mammals"), "x"),
               c("plants", "fungi", "bacteria", "protists", "metazoa"))
  expect_equal(rc_genomes_annotation_label(c("Ensembl", "NCBI RefSeq", NA), c("108", "NCBI RefSeq GCF_1.2-RS_2025_04", "x")),
               c("Ensembl 108", "NCBI RefSeq RS_2025_04", NA))
})

test_that("resolve: header first, GCA/GCF twins agree, conflicts and FASTA mismatches are unverified, never guessed", {
  r <- rc_genome_assembly_resolve(data.frame(source = c("annotation header", "download record"),
                                             accession = c("GCA_000001405.28", "GCF_000001405.28")))
  expect_equal(r$status, "verified"); expect_match(r$evidence, "paired GCF_000001405.28")
  r <- rc_genome_assembly_resolve(data.frame(source = c("annotation header", "reference_source.rds"),
                                             accession = c("GCA_000001405.28", "GCA_000001405.29")))
  expect_equal(r$status, "unverified"); expect_match(r$evidence, "conflicting GCA_000001405.29")
  r <- rc_genome_assembly_resolve(data.frame(source = "annotation header", accession = NA_character_))
  expect_true(is.na(r$accession)); expect_equal(r$status, "unverified")
  r <- rc_genome_assembly_resolve(data.frame(source = "annotation header", accession = "GCA_000001405.28"),
                                  build = "GRCh38.p13", fasta_build = "GRCm39")
  expect_equal(r$status, "unverified"); expect_match(r$evidence, "differs")
  # Ensembl sanitises build names in FASTA headers ('#' -> '_') and some builds carry a prefix
  expect_equal(rc_genome_assembly_resolve(data.frame(source = "h", accession = "GCA_900135405.1"),
               build = "10625_4#57", fasta_build = "10625_4_57_")$status, "verified")
  expect_equal(rc_genome_assembly_resolve(data.frame(source = "h", accession = "GCA_000002945.2"),
               build = "PomBase ASM294v2", fasta_build = "ASM294v2")$status, "verified")
  # NCBI table given but the accession has no record
  expect_equal(rc_genome_assembly_resolve(data.frame(source = "h", accession = "GCA_000001405.28"),
               ncbi = data.frame(accession = "GCA_1"))$status, "unverified")
})

test_that("rc_genome_metadata_build: accessions from the files the experiments use, sources, links, GO, composites", {
  f <- gm_fixture()
  x <- rc_genome_metadata_build(f$ref, f$exp_dir, ncbi = f$ncbi)
  expect_equal(names(x), rc_genome_metadata_columns())
  expect_equal(sort(x$folder), sort(c("arabidopsis_thaliana", "culex_tarsalis", "gorilla_gorilla", "homo_sapiens",
                                      "homo_sapiens_x_sars_cov2", "sus_scrofa")))
  h <- x[folder == "homo_sapiens"]
  expect_equal(c(h$assembly_accession, h$assembly_accession_genbank, h$assembly_accession_refseq, h$assembly_pair,
                 h$assembly_name, h$assembly_status), c("GCA_000001405.28", "GCA_000001405.28", "GCF_000001405.39",
                 "different", "GRCh38.p13", "verified"))
  expect_equal(c(h$annotation_source, h$annotation_release, h$annotation_date, h$annotation_file),
               c("Ensembl", "108", "2022-07", "Homo_sapiens.GRCh38.108_ensembl.gtf"))
  expect_equal(h$annotation_url, "https://ftp.ensembl.org/pub/release-108/gtf/homo_sapiens/")
  expect_equal(h$assembly_url, "https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000001405.28/")
  expect_equal(h$ena_url, "https://www.ebi.ac.uk/ena/browser/view/GCA_000001405.28")
  expect_equal(h$ncbi_ftp_url, "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.28_GRCh38.p13/")
  expect_true(is.na(h$refseq_category))   # NCBI "na"
  # the refseq download record describes another file than the one used: not evidence, but noted
  expect_false(grepl("GCF_000001405.40", h$assembly_evidence)); expect_match(h$notes, "GCF_000001405.40")
  expect_equal(c(h$go_genes, h$go_annotated, h$go_annotated_pct), c(20446, 19714, 96.4))
  expect_equal(c(h$go_sources, h$go_ontology, h$go_written), c("UniProt-GOA + NCBI gene2go", "2026-07-26", "2026-12-16"))
  g <- x[folder == "gorilla_gorilla"]
  expect_equal(c(g$assembly_accession, g$assembly_accession_genbank, g$annotation_source, g$assembly_status),
               c("GCF_029281585.2", "GCA_029281585.3", "NCBI RefSeq", "verified"))
  expect_match(g$assembly_evidence, "annotation header + download record", fixed = TRUE)
  expect_equal(g$annotation_url, "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/029/281/585/GCF_029281585.2_NHGRI_mGorGor1-v2.1_pri/")
  expect_equal(g$annotation_date, "04/02/2025"); expect_true(is.na(g$go_genes))
  a <- x[folder == "arabidopsis_thaliana"]
  expect_equal(c(a$annotation_source, a$annotation_url), c("Ensembl Genomes (plants)",
    "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-56/gtf/arabidopsis_thaliana/"))
  cx <- x[folder == "culex_tarsalis"]
  expect_true(is.na(cx$assembly_accession)); expect_equal(cx$assembly_status, "unverified")
  expect_match(cx$assembly_evidence, "CtarK1"); expect_equal(cx$annotation_source, "Custom")
  s <- x[folder == "sus_scrofa"]
  expect_equal(c(s$assembly_accession, s$assembly_status), c("GCA_000003025.6", "unverified"))
  expect_match(s$assembly_evidence, "conflicting GCA_031306245.1 from reference_source.rds", fixed = TRUE)
  cp <- x[folder == "homo_sapiens_x_sars_cov2"]
  expect_equal(c(cp$assembly_accession, cp$annotation_source, cp$annotation_release),
               c("GCA_000001405.28", "Ensembl + added sequences", "108"))
  expect_match(cp$notes, "composite reference")
  # without NCBI records: header accessions stay verified, no twins
  x0 <- rc_genome_metadata_build(f$ref, f$exp_dir, folders = "homo_sapiens")
  expect_equal(x0$assembly_status, "verified"); expect_true(is.na(x0$assembly_accession_refseq))
  # no experiment directory: the folder's only annotation file
  expect_equal(rc_genome_metadata_build(f$ref, NULL, folders = "gorilla_gorilla")$assembly_accession, "GCF_029281585.2")
  expect_equal(nrow(rc_genome_metadata_build(f$ref, NULL, folders = character())), 0L)
})

test_that("stored table: path option, read (types), missing file", {
  f <- gm_fixture()
  x <- rc_genome_metadata_build(f$ref, f$exp_dir, ncbi = f$ncbi)
  out <- tempfile(fileext = ".csv"); data.table::fwrite(x, out)
  expect_equal(rc_genome_metadata_path("/r", option = out), out)
  expect_equal(rc_genome_metadata_path("/r", option = NULL), file.path("/r", "genome_metadata", "genome_metadata.csv"))
  expect_true(is.na(rc_genome_metadata_path("/r", option = FALSE)))
  y <- rc_genome_metadata_read(out)
  expect_equal(nrow(y), nrow(x)); expect_type(y$go_genes, "integer"); expect_type(y$go_annotated_pct, "double")
  expect_type(y$taxid, "character")
  expect_null(rc_genome_metadata_read(tempfile()))
})

test_that("Genomes page: column order, linked accession + twin, unverified flag, lineage tooltip, card with GO", {
  f <- gm_fixture()
  meta <- rc_genome_metadata_build(f$ref, f$exp_dir, ncbi = f$ncbi)
  all_exp <- data.table::data.table(name = c("all_merged-Homo_sapiens", "all_samples-Homo_sapiens", "PRJ4-sus_scrofa",
                                             "PRJ3-culex_tarsalis"),
                                    organism = c("Homo sapiens", "Homo sapiens", "Sus scrofa", "Culex tarsalis"))
  si <- rc_species_info(all_exp, exp_dir = f$exp_dir, ref_dir = f$ref)
  m <- data.table::data.table(ScientificName = c("Homo sapiens", "Sus scrofa"), Run = c("A", "B"), BioProject = c("P1", "P2"))
  go <- rc_genomes_go_live(si$folder, ref_dir = f$ref)
  expect_equal(go$folder, "homo_sapiens")
  g <- rc_genomes_table(all_exp, m, si, collections = "all_samples-Homo_sapiens", genome_meta = meta, go = go)
  expect_true(all(g$meta_found))
  d <- rc_genomes_display(g)
  expect_equal(names(d), c("Organism", "Common name", "Assembly accession", "Assembly name", "Annotation",
                           "GO annotated (%)", "Studies", "Libraries", "Experiments", "Taxid"))
  expect_false(any(c("Lineage", "Kingdom", "Group") %in% names(d)))
  hs <- d[grepl("Homo sapiens", d$Organism), ]
  acc <- hs[["Assembly accession"]]
  expect_match(acc, "href='https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000001405.28/'", fixed = TRUE)
  expect_match(acc, "rc-genomes-twin", fixed = TRUE); expect_match(acc, "GCF_000001405.39")
  expect_match(hs$Annotation, "release-108/gtf/homo_sapiens/' target='_blank' rel='noopener'>Ensembl 108</a>", fixed = TRUE)
  expect_match(hs$Organism, "title='Mammals. Chordata", fixed = TRUE)
  expect_equal(hs[["GO annotated (%)"]], 96.4); expect_match(hs$Taxid, "id=9606")
  pig <- d[grepl("Sus scrofa", d$Organism), ][["Assembly accession"]]
  expect_match(pig, "GCA_000003025.6"); expect_match(pig, ">unverified<", fixed = TRUE)
  expect_match(pig, "conflicting GCA_031306245.1", fixed = TRUE)
  cx <- d[grepl("Culex", d$Organism), ]
  expect_match(cx[["Assembly accession"]], ">no accession<", fixed = TRUE); expect_true(is.na(cx[["GO annotated (%)"]]))
  card <- as.character(rc_genomes_card(g[organism == "Homo sapiens"], si[organism == "Homo sapiens"], go_studies = 3L))
  for (s in c("Assembly and annotation", "GO support", "19,714 of 20,446", "UniProt-GOA + NCBI gene2go",
              "3 studies with stored enrichment", "NCBI Assembly", "ENA", "NCBI FTP", "GCF_000001405.39",
              "sequence sets differ", "Lineage", "Species information"))
    expect_match(card, s, fixed = TRUE)
  card2 <- as.character(rc_genomes_card(g[organism == "Culex tarsalis"], si[organism == "Culex tarsalis"]))
  expect_match(card2, "none for this genome", fixed = TRUE); expect_match(card2, "unverified", fixed = TRUE)
  # without a stored table: old species_info assembly / annotation fields, same columns
  g0 <- rc_genomes_table(all_exp, m, si, collections = character())
  expect_false(any(g0$meta_found)); expect_equal(names(rc_genomes_display(g0)), names(d))
})

test_that("Genomes page server renders with the stored table (option) and shows the GO card", {
  f <- gm_fixture()
  meta <- rc_genome_metadata_build(f$ref, f$exp_dir, ncbi = f$ncbi)
  out <- tempfile(fileext = ".csv"); data.table::fwrite(meta, out)
  all_exp <- data.table::data.table(name = c("all_merged-Homo_sapiens", "PRJ4-sus_scrofa"), organism = c("Homo sapiens", "Sus scrofa"))
  m <- data.table::data.table(ScientificName = "Homo sapiens", Run = "A", BioProject = "P1")
  withr::with_options(list(RiboCrypt.species_info_dir = f$ref, RiboCrypt.genome_metadata = out), {
    shiny::testServer(genomes_server, args = list(all_exp = all_exp, metadata = m, collections = character()), {
      expect_equal(tab$assembly_accession[tab$organism == "Homo sapiens"], "GCA_000001405.28")
      session$setInputs(table_rows_selected = 1L)
      html <- as.character(output$card$html)
      expect_match(html, "Assembly and annotation", fixed = TRUE)
      expect_match(html, "GCA_000001405.28", fixed = TRUE)
    })
  })
})
