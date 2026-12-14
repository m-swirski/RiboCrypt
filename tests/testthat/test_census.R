# Atlas in numbers (R/census_page.R); toy metadata only
cs_meta <- function() data.table::data.table(
  Run = sprintf("SRR%02d", 1:12),
  BioProject = c("P1", "P1", "P1", "P1", "P2", "P2", "P3", "P3", "P4", "P4", "P5", "P5"),
  ScientificName = c(rep("Homo sapiens", 8), rep("Saccharomyces cerevisiae", 4)),
  YEAR = c(2019, 2019, 2019, 2019, 2020, 2020, 2021, 2021, 2019, 2019, 2021, 2021),
  LIBRARYTYPE = "RFP",
  TISSUE = c("kidney", "kidney", "kidney", "kidney", "kidney", "liver", "liver", "", "", "", "", ""),
  CELL_LINE = c(rep("HEK293", 5), "HepG2", "Huh7", "", rep("BY4741", 4)),
  INHIBITOR = c("chx", "chx", "harr", "harr", "chx", "chx", "", "frozen", "chx", "chx", "", ""),
  FRACTION = "")

test_that("counts give libraries and studies per label", {
  m <- cs_meta()
  h <- m[ScientificName == "Homo sapiens"]
  t <- census_counts(h, "TISSUE")
  expect_identical(t$label, c("kidney", "liver", "(not stated)"))
  expect_identical(t$libraries, c(5L, 2L, 1L))
  expect_identical(t$studies, c(2L, 2L, 1L))
  expect_identical(sum(t$libraries), nrow(h))
  expect_identical(nrow(census_counts(h, "TISSUE", top = 1L)), 1L)
  expect_identical(nrow(census_counts(h, "NOPE")), 0L)
})

test_that("cross table margins equal the totals", {
  h <- cs_meta()[ScientificName == "Homo sapiens"]
  cr <- census_cross(h, "TISSUE", "INHIBITOR")
  expect_identical(sum(cr$libraries), nrow(h))
  expect_equal(unname(rowSums(cr$libraries)[c("kidney", "liver")]), c(5, 2))
  expect_equal(unname(colSums(cr$libraries)[c("chx", "harr")]), c(4, 2))
  expect_identical(cr$libraries["kidney", "chx"], 3L)
  expect_identical(cr$studies["kidney", "chx"], 2L)
  expect_identical(cr$studies["kidney", "harr"], 1L)
  expect_identical(dim(cr$libraries), dim(cr$studies))
  # labels beyond the top are pooled; the total is kept
  cr2 <- census_cross(h, "CELL_LINE", "INHIBITOR", top_rows = 1L, top_cols = 1L)
  expect_identical(rownames(cr2$libraries), c("HEK293", "Other")); expect_identical(sum(cr2$libraries), nrow(h))
})

test_that("atlas tables: totals, species with clades, years; local experiments are not counted", {
  m <- cs_meta()
  exps <- data.table::data.table(
    name = c("P1-homo_sapiens", "P1-homo_sapiens_RNA-seq", "PRJNA9-homo_sapiens_RNA-seq", "PRJNA8-mus_musculus_disome",
             "local_PRJNA7-homo_sapiens_RNA-seq", "PRJNA6_local-homo_sapiens_RNA-seq", "all_samples-Homo_sapiens_RNA"),
    samples = c(4L, 6L, 10L, 3L, 99L, 99L, 500L))
  mod <- census_modalities(exps)
  expect_identical(mod[modality == "RNA-seq", libraries], 10L)   # P1 is not an accession-named study; local ones are dropped
  expect_identical(mod[modality == "RNA-seq", studies], 1L)
  expect_identical(mod[modality == "Disome", libraries], 3L)
  t <- census_tables(m, exps)
  expect_identical(t$total, list(libraries = 12L, studies = 5L, species = 2L))
  expect_identical(t$species$species, c("Homo sapiens", "Saccharomyces cerevisiae"))
  expect_identical(t$species$libraries, c(8L, 4L)); expect_identical(t$species$studies, c(3L, 2L))
  expect_identical(t$species$clade, c("Mammals", "Fungi"))
  expect_identical(sum(t$year$libraries), 12L)
  expect_identical(t$year[year == 2019 & clade == "Mammals", libraries], 4L)
  expect_identical(census_tables(m, exps), t)   # cached
})

test_that("a clicked label gives a subset with exactly the bar's libraries", {
  m <- cs_meta()
  rows <- census_species_rows(m, "Homo sapiens", runs = m$Run[1:7])   # SRR08 is not in the collection
  expect_identical(nrow(rows), 7L)
  t <- census_counts(rows, "TISSUE")
  x <- census_subset(data.table::copy(rows), "Homo sapiens", list(TISSUE = "kidney"))
  expect_identical(length(rc_subset_runs(x)), t[label == "kidney", libraries])
  expect_identical(x$label, "TISSUE = kidney")
  expect_identical(x$recipe$filters, list(TISSUE = "kidney"))
  # two filters (heatmap cell) and the "(not stated)" label
  x2 <- census_subset(data.table::copy(rows), "Homo sapiens", list(TISSUE = "kidney", INHIBITOR = "harr"))
  expect_setequal(rc_subset_runs(x2), c("SRR03", "SRR04"))
  x3 <- census_subset(data.table::copy(rows), "Homo sapiens", list(INHIBITOR = "(not stated)"))
  expect_identical(rc_subset_runs(x3), "SRR07")
  expect_null(census_subset(data.table::copy(rows), "Homo sapiens", list(TISSUE = "brain")))
})

test_that("plots are built with click sources and both counts in the hover", {
  h <- cs_meta()[ScientificName == "Homo sapiens"]
  p <- plotly::plotly_build(census_bar_plot(census_counts(h, "TISSUE"), "src"))
  expect_identical(p$x$data[[1]]$type, "bar")
  expect_true(any(grepl("5 . 2 studies", p$x$data[[1]]$text)))
  expect_identical(p$x$source, "src")
  t <- census_tables(cs_meta())
  g <- plotly::plotly_build(census_growth_plot(t$year))
  expect_setequal(vapply(g$x$data, function(d) d$name, character(1)), c("Mammals", "Fungi"))
  expect_identical(g$x$layout$barmode, "stack")
  s <- plotly::plotly_build(census_species_plot(t$species, "sp"))
  expect_identical(s$x$data[[1]]$type, "treemap")
  expect_true(all(s$x$data[[1]]$parents %in% c("", s$x$data[[1]]$ids)))
  hm <- plotly::plotly_build(census_cross_plot(census_cross(h, "TISSUE", "INHIBITOR"), "cr"))
  expect_identical(hm$x$data[[1]]$type, "heatmap")
  gp <- plotly::plotly_build(census_grade_plot(data.table::data.table(year = c(2019, 2019, 2020), grade = c("A", "D", "A"), n = c(3L, 1L, 2L))))
  expect_equal(sum(vapply(gp$x$data, function(d) sum(d$y[d$x == 2019]), numeric(1))), 1)
})

test_that("census UI has the tab value and the export menus", {
  html <- as.character(census_ui("census"))
  expect_match(html, "data-value=\"census\"")
  for (id in c("census-growth", "census-species_map", "census-labels", "census-cross", "census-export_growth-csv")) expect_match(html, id, fixed = TRUE)
})

test_that("country counts join the per-study table to the loaded metadata", {
  m <- cs_meta()
  m[BioProject == "P5", study_accession := "GSE5"]
  m[BioProject == "P5", BioProject := ""]                   # no BioProject: matched by its study accession alias
  countries <- data.table::data.table(bioproject = c("P1", "P2", "P3", "P4", "P5"), study_accessions = c("", "", "", "", "GSE5;SRP5"),
                                      iso3 = c("USA", "USA", "unknown", "DEU", "JPN"),
                                      country = c("United States", "United States", "unknown", "Germany", "Japan"))
  cc <- census_country_counts(m, countries)
  expect_identical(cc$countries$iso3, c("USA", "DEU", "JPN"))
  expect_identical(cc$countries$libraries, c(6L, 2L, 2L))
  expect_identical(cc$countries$studies, c(2L, 1L, 1L))
  expect_identical(cc$unresolved, list(libraries = 2L, studies = 1L))   # P3: country unknown
  expect_identical(cc$total$libraries, nrow(m))
  expect_identical(sum(cc$countries$libraries) + cc$unresolved$libraries, nrow(m))
  # a new study missing from the table is not resolved
  m2 <- rbind(m, data.table::data.table(Run = "SRR99", BioProject = "P9"), fill = TRUE)
  expect_identical(census_country_counts(m2, countries)$unresolved, list(libraries = 3L, studies = 2L))
  expect_identical(nrow(census_country_counts(m, NULL)$countries), 0L)
  expect_s3_class(census_country_map(cc$countries), "plotly")
  expect_s3_class(census_country_bar(cc$countries, compact = TRUE), "plotly")
})

test_that("shipped country table has one row per BioProject", {
  tab <- census_country_table()
  skip_if(is.null(tab))
  expect_true(all(c("bioproject", "study_accessions", "iso3", "country") %in% names(tab)))
  expect_false(anyDuplicated(tab$bioproject) > 0)
  expect_true(all(nchar(tab$iso3) == 3L | tab$iso3 == "unknown"))
})

test_that("census page is pre-rendered once per process and metadata", {
  m <- cs_meta()
  sec <- census_prerender(m, NULL, character())
  expect_true(is.numeric(sec))
  a <- census_default_plots(m, NULL, FALSE)
  expect_identical(census_default_plots(m, NULL, FALSE), a)          # memo hit: same built objects
  expect_true(all(c("growth", "species_map", "country_map", "country_bar") %in% names(a)))
  expect_s3_class(a$growth, "plotly")
  expect_false(identical(census_key(m), census_key(m[-1])))         # new metadata -> new key -> recomputed
  sp <- census_species_plots(m, a$tabs$species$species[1], "TISSUE", character(), TRUE)
  expect_true(nrow(sp$label_all) > 0L)
  expect_s3_class(sp$labels, "plotly")
})

test_that("QA 19 census links round trip only local settings", {
  species <- c("Homo sapiens", "Mus musculus", "A & B")
  for (sp in species) {
    url <- census_share_url("https://example.org/app", sp, "CELL_LINE")
    expect_match(url, "#census$")
    q <- shiny::parseQueryString(sub("#census$", "", sub("^.*[?]", "", url)))
    expect_setequal(names(q), c("census_species", "census_by"))
    expect_identical(census_share_settings(q, species), list(species = sp, by = "CELL_LINE"))
  }
  expect_identical(census_share_settings(list(census_species = "bad", census_by = "Run"), species),
                   list(species = NULL, by = NULL))
})