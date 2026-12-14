# QA 2026-12-14 #18: Home tree and Atlas in numbers totals have named scopes; their difference is given as set
# differences of runs, species and studies (no nesting assumed), with the members listed and downloadable.

test_that("scope diff uses set differences, not subtraction (neither scope contains the other)", {
  a <- list(runs = c("R1", "R2", "R3"), species = c("Homo sapiens", "Mus musculus"), studies = c("P1", "P2"))
  b <- list(runs = c("R2", "R3", "R4", "R5"), species = c("Homo sapiens", "Danio rerio"), studies = c("P2", "P3"))
  d <- RiboCrypt:::census_scope_diff(a, b, c("home", "atlas"))
  expect_identical(names(d), c("what", "home", "atlas", "both", "only_home", "only_atlas"))
  expect_identical(d$home, c(3L, 2L, 2L)); expect_identical(d$atlas, c(4L, 2L, 2L))
  expect_identical(d$both, c(2L, 1L, 1L))
  expect_identical(d$only_home, c(1L, 1L, 1L)); expect_identical(d$only_atlas, c(2L, 1L, 1L))
  # equal totals can still differ in members (species: 2 vs 2, but one each only in one scope)
  expect_identical(d$home[2] - d$atlas[2], 0L)
  ids <- attr(d, "ids")
  expect_setequal(ids$id[ids$scope == "only home"], c("R1", "Mus musculus", "P1"))
  expect_setequal(ids$id[ids$scope == "only atlas"], c("R4", "R5", "Danio rerio", "P3"))
  txt <- RiboCrypt:::census_scope_text(d)
  expect_length(txt, 3L)
  expect_match(txt[1], "libraries (runs): Home 3, Atlas 4; 2 in both, 1 only on Home, 2 only here.", fixed = TRUE)
  same <- RiboCrypt:::census_scope_diff(a, a, c("home", "atlas"))
  expect_identical(RiboCrypt:::census_scope_text(same), "Both scopes hold the same runs, species and studies.")
  expect_identical(nrow(attr(same, "ids")), 0L)
})

test_that("scope sets: distinct runs / species / BioProjects, blanks are not members; Home = species with an experiment", {
  m <- data.table::data.table(Run = c("R1", "R1", "R2", "R3", "R4", ""), BioProject = c("P1", "P1", "", "P2", "P3", "P3"),
                              ScientificName = c("Homo sapiens", "Homo sapiens", "Homo sapiens", "Mus musculus",
                                                 "Danio rerio", "Danio rerio"))
  s <- RiboCrypt:::census_scope_sets(m)
  expect_identical(s$runs, c("R1", "R2", "R3", "R4"))
  expect_identical(s$studies, c("P1", "P2", "P3"))
  expect_identical(length(s$species), 3L)
  exps <- data.table::data.table(name = c("all_merged-Homo_sapiens", "all_merged-Mus_musculus"),
                                 organism = c("Homo sapiens", "Mus musculus"))
  rec <- RiboCrypt:::census_scope_reconcile(m, exps)
  d <- rec$diff
  expect_identical(d$only_atlas, c(1L, 1L, 1L))   # R4, Danio rerio, P3
  expect_identical(d$only_home, c(0L, 0L, 0L))
  expect_identical(attr(d, "ids")$id, c("R4", rec$atlas$species[!rec$atlas$species %in% rec$home$species], "P3"))
  # same totals as the Home tree (rc_home_counts over the catalog species) and the census tiles
  ht <- RiboCrypt:::rc_home_counts(m[nzchar(Run)], total = TRUE,
                                   species = unique(RiboCrypt:::rc_home_host(exps$organism)))
  expect_identical(d$home[1], ht$libraries)
  expect_identical(d$home[3], ht$studies - 1L)  # rc_home_counts also counts the blank BioProject of R2 as a study
})

test_that("census page shows the named scope and the reconciliation, Home names its scope", {
  m <- data.table::data.table(Run = sprintf("R%d", 1:4), BioProject = c("P1", "P1", "P2", "P3"),
                              ScientificName = c("Homo sapiens", "Homo sapiens", "Mus musculus", "Danio rerio"),
                              YEAR = 2020, LIBRARYTYPE = "RFP", TISSUE = "", CELL_LINE = "", INHIBITOR = "", FRACTION = "")
  exps <- data.table::data.table(name = c("all_merged-Homo_sapiens", "all_merged-Mus_musculus"),
                                 organism = c("Homo sapiens", "Mus musculus"), libtypes = "RFP")
  expect_match(as.character(RiboCrypt:::census_ui("census")), "census-scope", fixed = TRUE)
  shiny::testServer(RiboCrypt:::census_server, args = list(metadata = m, experiments = exps), {
    html <- as.character(output$scope$html)
    expect_match(html, "Scope: curated sample sheet", fixed = TRUE)
    expect_match(html, "Home tree counts only species with an experiment in this app:\\s+3 libraries")
    expect_match(html, "Why do the Home and Atlas totals differ?", fixed = TRUE)
    expect_match(html, "only atlas species: </b>\\s*Danio rerio")
    f <- output$scope_download
    csv <- utils::read.csv(f, comment.char = "#")
    expect_setequal(csv$id, c("R4", "Danio rerio", "P3"))
  })
  home <- as.character(RiboCrypt:::rc_home_ui(system.file("home", "home.html", package = "RiboCrypt"), exps))
  expect_match(home, "Totals: species with an experiment in this app (browsable).", fixed = TRUE)
})
