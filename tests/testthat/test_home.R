exp_fixture <- function() data.table::data.table(
  name = c("all_samples-Homo_sapiens", "all_merged-Homo_sapiens", "PRJ1-homo_sapiens",
           "all_merged-Saccharomyces_jurei", "PRJ2-saccharomyces_jurei", "PRJ3-oryza_x", "GSE9-sars_rozman2016"),
  organism = c("Homo sapiens", "Homo sapiens", "Homo sapiens x Sars cov2", "Saccharomyces jurei",
               "Saccharomyces jurei", "Oryza x", "Sars rozman2016"))

test_that("home groups modalities, merged tracks, collections and studies", {
  n <- c("all_merged-Homo_sapiens_modalities", "all_merged-Homo_sapiens_RNA",
         "all_samples-Homo_sapiens_RNA", "PRJ123-homo_sapiens")
  expect_equal(rc_home_groups(n), c("Modalities", "Merged tracks", "Collections", "Single experiments"))
})

test_that("select target: collection first, merged track or first experiment as fallback", {
  e <- exp_fixture()
  expect_equal(rc_home_select_target("Homo sapiens", e),
               list(species = "Homo sapiens", collection = "all_samples-Homo_sapiens", experiment = "all_merged-Homo_sapiens"))
  y <- rc_home_select_target("Saccharomyces jurei", e)
  expect_null(y$collection); expect_equal(y$experiment, "all_merged-Saccharomyces_jurei")
  expect_equal(rc_home_select_target("Oryza x", e)$experiment, "PRJ3-oryza_x")
  expect_equal(rc_home_select_target("Murine coronavirus", e)$experiment, "GSE9-sars_rozman2016")
  none <- rc_home_select_target("Danio rerio", e)
  expect_null(none$collection); expect_null(none$experiment)
  # collections restricted to the Observatory list
  expect_null(rc_home_select_target("Homo sapiens", e, collections = character())$collection)
  expect_error(rc_home_select_target(c("a", "b"), e))
})

test_that("home catalog counts libraries and BioProjects of the session metadata only", {
  e <- exp_fixture()
  m <- data.table::data.table(ScientificName = c("Homo sapiens", "Homo sapiens", "Homo sapiens x Sars cov2", "Mus musculus"),
                              Run = c("A", "B", "C", "D"), BioProject = c("P1", "P1", "P2", "P3"))
  a <- rc_home_catalog(e, m)
  expect_setequal(a$name, c("Homo sapiens", "Saccharomyces jurei", "Oryza x", "Murine coronavirus"))
  h <- a[a$name == "Homo sapiens", ]
  expect_equal(c(h$libraries, h$studies), c(3L, 2L))
  expect_equal(h$collection, "all_samples-Homo_sapiens")
  expect_equal(a$clade[a$name == "Saccharomyces jurei"], "Fungi")
  expect_equal(a$clade[a$name == "Oryza x"], "Unclassified")
  expect_true(is.na(a$collection[a$name == "Saccharomyces jurei"]))
  expect_equal(a$libraries[a$name == "Oryza x"], 0L)
  expect_equal(rc_home_counts(m, total = TRUE, species = "Homo sapiens")$studies, 2L)
  expect_equal(nrow(rc_home_counts(NULL)), 0L)
  expect_true(all(rc_home_catalog(e, NULL)$libraries == 0L))
})

test_that("study_accession is used when BioProject is missing", {
  m <- data.table::data.table(ScientificName = c("Homo sapiens", "Homo sapiens"), Run = c("A", "B"),
                              study_accession = c("GSE1", "GSE2"))
  expect_equal(rc_home_counts(m)$studies, 2L)
})

test_that("logo navigation is enabled only with a home page", {
  expect_match(as.character(rc_title(TRUE)), "#home", fixed = TRUE)
  expect_false(grepl("#home", as.character(rc_title(FALSE)), fixed = TRUE))
})

test_that("every species clade is a home clade and viral references are Viruses", {
  x <- utils::read.csv(system.file("home", "species_clades.csv", package = "RiboCrypt"), stringsAsFactors = FALSE)
  clades <- c("Mammals", "Other vertebrates", "Invertebrates", "Plants", "Fungi", "Protists", "Bacteria", "Archaea", "Viruses")
  expect_true(all(x$clade %in% clades))
  expect_false(anyDuplicated(x$species) > 0)
  expect_equal(x$clade[x$species %in% c("Sars cov2", "Murine coronavirus")], c("Viruses", "Viruses"))
})

test_that("home shows display names for custom references and hosts for host x pathogen genomes", {
  expect_equal(rc_home_host(c("Sars rozman2016", "Homo sapiens x Sars cov2", "Mus musculus")),
               c("Murine coronavirus", "Homo sapiens", "Mus musculus"))
})

test_that("home UI has the atlas, one species search and the direct experiment select, no sample search", {
  html <- tempfile(fileext = ".html"); writeLines("<div>x</div>", html); on.exit(unlink(html))
  ui <- as.character(rc_home_ui(html, exp_fixture()))
  for (id in c("rc-home-atlas", "rc-home-list", "home_species", "home_experiment", "home_open", "rc-home-credits"))
    expect_match(ui, id, fixed = TRUE)
  expect_false(grepl("home_sample", ui, fixed = TRUE))
  expect_match(ui, "aria-label", fixed = TRUE)
})

test_that("home server resolves clicks and the search again from the species name", {
  e <- exp_fixture()
  m <- data.table::data.table(ScientificName = "Homo sapiens", Run = "A", BioProject = "P1")
  rv <- shiny::reactiveValues(genome = NULL, exp = NULL)
  shiny::testServer(function(input, output, session) {
    sel <- rc_home_server(input, output, session, e, m, rv)
    session$userData$sel <- sel
  }, {
    sel <- session$userData$sel
    session$setInputs(home_select_species = list(species = "Homo sapiens", collection = "all_samples-EVIL", experiment = "x"))
    expect_equal(sel()$collection, "all_samples-Homo_sapiens")
    expect_equal(sel()$n, 1L)
    session$setInputs(home_select_species = list(species = "Homo sapiens"))
    expect_equal(sel()$n, 2L)
    session$setInputs(home_select_species = list(species = "Not a species"))
    expect_equal(sel()$n, 2L)
    session$setInputs(home_species = "Saccharomyces jurei")
    expect_equal(sel()$experiment, "all_merged-Saccharomyces_jurei")
    expect_null(sel()$collection)
    session$setInputs(home_experiment = "PRJ1-homo_sapiens", home_open = 1)
    expect_equal(shiny::isolate(rv$exp), "PRJ1-homo_sapiens")
  })
})

test_that("Home holds the app search (same module as the context bar, second placement)", {
  src <- paste(deparse(RiboCrypt:::rc_home_ui), collapse = "\n")
  expect_match(src, 'app_search_ui("app_search"', fixed = TRUE)
  expect_match(src, 'instance = "home"', fixed = TRUE)
  expect_match(src, "ATF4, pep1, SRR14421803", fixed = TRUE)
  css <- readLines(system.file("home", "home.css", package = "RiboCrypt"), warn = FALSE)
  expect_true(any(grepl(".rc-home-search", css, fixed = TRUE)))
})

test_that("a species click opens Tracks on the merged track, not Select (Håkon 2026-12-08)", {
  tgt <- function(species, collection, experiment) list(species = species, collection = collection, experiment = experiment)
  # species with a collection and a merged track: Tracks, the collection still follows
  h <- rc_home_click_target(tgt("Homo sapiens", "all_samples-Homo_sapiens", "all_merged-Homo_sapiens"))
  expect_identical(h, list(tab = "browser", collection = "all_samples-Homo_sapiens", experiment = "all_merged-Homo_sapiens"))
  # no collection: fallback experiment in Tracks (unchanged)
  j <- rc_home_click_target(tgt("Saccharomyces jurei", NULL, "all_merged-Saccharomyces_jurei"))
  expect_identical(j$tab, "browser"); expect_null(j$collection)
  expect_identical(rc_home_click_target(tgt("Oryza x", NULL, "PRJ3-oryza_x"))$experiment, "PRJ3-oryza_x")
  # a collection without its merged track (only an inhibitor split or the collection itself): Select as before
  for (e in list("all_merged-Mus_musculus_CHX", "all_samples-Mus_musculus", NULL)) {
    m <- rc_home_click_target(tgt("Mus musculus", "all_samples-Mus_musculus", e))
    expect_identical(m$tab, "Observatory"); expect_null(m$experiment)
    expect_identical(m$collection, "all_samples-Mus_musculus")
  }
  # the Home texts no longer promise Select for a species click
  html <- tempfile(fileext = ".html"); writeLines("<div>x</div>", html); on.exit(unlink(html))
  ui <- paste(as.character(rc_home_ui(html, exp_fixture())), collapse = "")
  expect_match(ui, "Single locus &gt; Tracks / Heatmap", fixed = TRUE)
  expect_false(grepl("Opens its libraries in Select", ui, fixed = TRUE))
  js <- paste(readLines(system.file("home", "home.js", package = "RiboCrypt")), collapse = "\n")
  expect_match(js, "Click to open its tracks (Single locus)", fixed = TRUE)
})
