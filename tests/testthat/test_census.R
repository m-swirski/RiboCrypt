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
