context("Selection -> Tracks routing (selection_tracks_routing.R)")
library(RiboCrypt)

sel_coll <- list(name = "all_samples-Homo_sapiens", runs = paste0("R", 1:6), organism = "Homo sapiens")
sel_cand <- data.table::data.table(
  experiment = c("all_merged-Homo_sapiens", "all_tissues-Homo_sapiens", "all_tissues-Homo_sapiens"),
  library = c(1L, 3L, 5L), label = c("All merged", "kidney", "lung"), kind = c("all", "manifest", "manifest"),
  runs = list(NULL, c("R1", "R2"), c("R5")), mtime = c(NA, 1, 1))

test_that("NULL subset routes to the all_merged library (fast path)", {
  r <- RiboCrypt:::selection_tracks_routes(NULL, sel_coll, sel_cand)
  expect_equal(nrow(r), 1L)
  expect_equal(r$group, "All")
  expect_equal(r$route, "merged")
  expect_equal(r$experiment, "all_merged-Homo_sapiens")
  expect_equal(r$library, 1L)
  expect_equal(r$n_runs, 6L)
  expect_identical(attr(r, "subset_hash"), "none")
})

test_that("manifest-exact group -> that merged library; other groups -> fst; order and names kept", {
  x <- RiboCrypt:::rc_subset(list(Zeta = c("R2", "R1"), alpha = c("R3", "R4"), mid = "R6"),
                             "Homo sapiens", source = "umap")
  r <- RiboCrypt:::selection_tracks_routes(x, sel_coll, sel_cand)
  expect_equal(r$group, c("Zeta", "alpha", "mid"))
  expect_equal(r$label, r$group)
  expect_equal(r$route, c("merged", "fst", "fst"))
  expect_equal(r$experiment, c("all_tissues-Homo_sapiens", NA, NA))
  expect_equal(r$library, c(3L, NA, NA))
  expect_equal(r$collection, c(NA, "all_samples-Homo_sapiens", "all_samples-Homo_sapiens"))
  expect_equal(r$runs[[2]], c("R3", "R4"))
  expect_identical(attr(r, "subset_hash"), x$hash)
})

test_that("a group equal to all runs of the collection -> all_merged library", {
  x <- RiboCrypt:::rc_subset(list(Everything = paste0("R", 6:1)), "Homo sapiens", source = "umap")
  r <- RiboCrypt:::selection_tracks_routes(x, sel_coll, sel_cand)
  expect_equal(r$route, "merged")
  expect_equal(r$experiment, "all_merged-Homo_sapiens")
  expect_equal(r$group, "Everything")
})

test_that("a subset of a manifest group or a superset is not routed to it", {
  x <- RiboCrypt:::rc_subset(list(a = "R1", b = c("R2", "R3")), "Homo sapiens")
  r <- RiboCrypt:::selection_tracks_routes(x, sel_coll, sel_cand)
  expect_equal(r$route, c("fst", "fst"))
})

test_that("single-library groups work (fst, or merged if a manifest library is exactly that run)", {
  x <- RiboCrypt:::rc_subset(list(one = "R3", lung = "R5"), "Homo sapiens")
  r <- RiboCrypt:::selection_tracks_routes(x, sel_coll, sel_cand)
  expect_equal(r$route, c("fst", "merged"))
  expect_equal(r$n_runs, c(1L, 1L))
  expect_equal(r$library[2], 5L)
})

test_that("runs outside the collection are dropped, empty groups dropped, all-unknown gives zero rows", {
  x <- RiboCrypt:::rc_subset(list(gone = c("X1", "X2"), kept = c("R4", "X3")), "Homo sapiens")
  r <- RiboCrypt:::selection_tracks_routes(x, sel_coll, sel_cand)
  expect_equal(r$group, "kept")
  expect_equal(r$runs[[1]], "R4")
  y <- RiboCrypt:::rc_subset(list(gone = "X1"), "Homo sapiens")
  r0 <- RiboCrypt:::selection_tracks_routes(y, sel_coll, sel_cand)
  expect_equal(nrow(r0), 0L)
})

test_that("without merged candidates everything is fst, including the all-runs group", {
  r <- RiboCrypt:::selection_tracks_routes(NULL, sel_coll, NULL)
  expect_equal(r$route, "fst")
})

test_that("authenticated sessions never use pooled tracks", {
  r <- RiboCrypt:::selection_tracks_routes(NULL, sel_coll, sel_cand, access_context = list(runs = sel_coll$runs))
  expect_equal(r$route, "fst")
})

test_that("colours: x$colours by name or in order, else the default palette", {
  x <- RiboCrypt:::rc_subset(list(b = "R1", a = "R2"), "Homo sapiens")
  r <- RiboCrypt:::selection_tracks_routes(x, sel_coll, sel_cand)
  expect_equal(r$colour, unname(RiboCrypt:::global_palette(c("b", "a"))))
  x$colours <- c(a = "#123456")
  r <- RiboCrypt:::selection_tracks_routes(x, sel_coll, sel_cand)
  expect_equal(r$colour, c(unname(RiboCrypt:::global_palette(c("b", "a")))[1], "#123456"))
  x$colours <- c("#000001", "#000002")
  r <- RiboCrypt:::selection_tracks_routes(x, sel_coll, sel_cand)
  expect_equal(r$colour, c("#000001", "#000002"))
})

test_that("cache key changes with the subset (runs, names, order, colours) and is empty without one", {
  h <- function(x) RiboCrypt:::selection_tracks_hash(RiboCrypt:::selection_tracks_routes(x, sel_coll, sel_cand))
  expect_identical(RiboCrypt:::selection_tracks_hash(NULL), "")
  a <- RiboCrypt:::rc_subset(list(g1 = c("R1", "R3"), g2 = "R4"), "Homo sapiens")
  b <- RiboCrypt:::rc_subset(list(g1 = c("R1", "R3"), g2 = c("R4", "R6")), "Homo sapiens")
  renamed <- RiboCrypt:::rc_subset(list(first = c("R1", "R3"), g2 = "R4"), "Homo sapiens")
  reordered <- RiboCrypt:::rc_subset(list(g2 = "R4", g1 = c("R1", "R3")), "Homo sapiens")
  coloured <- a; coloured$colours <- c(g1 = "#FF0000")
  keys <- c(h(a), h(b), h(renamed), h(reordered), h(coloured), h(NULL))
  expect_equal(length(unique(keys)), length(keys))
  expect_identical(h(a), h(RiboCrypt:::rc_subset(list(g1 = c("R3", "R1"), g2 = "R4"), "Homo sapiens")))
})

test_that("status line counts merged and fst groups and names the source of every group", {
  x <- RiboCrypt:::rc_subset(list(kidney = c("R1", "R2"), rest = c("R3", "R4")), "Homo sapiens", label = "Tissues")
  r <- RiboCrypt:::selection_tracks_routes(x, sel_coll, sel_cand)
  s <- RiboCrypt:::selection_tracks_status(r, x$label)
  expect_match(s, "Selection 'Tissues': 2 groups")
  expect_match(s, "1 precomputed merged")
  expect_match(s, "1 summed from libraries")
  expect_match(s, "kidney: precomputed merged track (2 / 2 runs)", fixed = TRUE)
  expect_match(s, "rest: summed from 2 libraries (2 / 2 runs)", fixed = TRUE)
})

test_that("D2 routing rule: a group with every selectable run (universe) routes to all_merged", {
  # the collection has R1..R6; Select only knows R1..R5 (R6 is not in the app metadata / fst)
  universe <- RiboCrypt:::selection_tracks_universe(sel_coll$runs, known_runs = c(paste0("R", 1:5), "X9"),
                                                    fst_columns = paste0("R", 1:6))
  expect_equal(universe, paste0("R", 1:5))
  all_sel <- RiboCrypt:::rc_subset(list(`All libraries` = paste0("R", 1:5)), "Homo sapiens", source = "metadata")
  r <- RiboCrypt:::selection_tracks_routes(all_sel, sel_coll, sel_cand, universe = universe)
  expect_equal(r$route, "merged")
  expect_equal(r$experiment, "all_merged-Homo_sapiens")
  expect_equal(r$merged_extra, 1L)  # the merged track holds R6, which the group lacks
  s <- RiboCrypt:::selection_tracks_status(r, "All")
  expect_match(s, "All libraries: precomputed merged track (5 / 5 runs; the merged track also holds runs outside this group (at least 1))", fixed = TRUE)
  # without the universe (old rule: all collection runs) the same group is summed from libraries
  expect_equal(RiboCrypt:::selection_tracks_routes(all_sel, sel_coll, sel_cand)$route, "fst")
  # one run less than the universe: fst; a manifest-exact group is still preferred only when not "all"
  part <- RiboCrypt:::rc_subset(list(most = paste0("R", 1:4)), "Homo sapiens")
  expect_equal(RiboCrypt:::selection_tracks_routes(part, sel_coll, sel_cand, universe = universe)$route, "fst")
  # NULL subset: unchanged (the default view, merged)
  expect_equal(RiboCrypt:::selection_tracks_routes(NULL, sel_coll, sel_cand, universe = universe)$route, "merged")
  # a universe that misses the collection entirely falls back to the collection runs
  expect_equal(RiboCrypt:::selection_tracks_routes(all_sel, sel_coll, sel_cand, universe = "zz")$route, "fst")
  expect_equal(RiboCrypt:::selection_tracks_universe(c("a", "b"), NULL, NULL), c("a", "b"))
})

test_that("used / selected runs per group, warning above 5 % missing, groups emptied by the disjoint rule", {
  st <- RiboCrypt:::rc_selgroups_empty()
  st <- RiboCrypt:::rc_selgroups_add(st, paste0("R", 1:5), "All libraries", source = "metadata")
  st <- RiboCrypt:::rc_selgroups_add(st, c("R1", "R2"), "Small")
  st <- RiboCrypt:::rc_selgroups_add(st, c("R1", "R2", "R3"), "Covered")  # R3 only: not covered fully
  st <- RiboCrypt:::rc_selgroups_add(st, c("R1"), "Tiny")
  st <- RiboCrypt:::rc_selgroups_add(st, c("R1", "R2"), "Twin")           # same runs as Small: emptied
  x <- RiboCrypt:::rc_selgroups_to_subset(st, "Homo sapiens")
  expect_equal(unlist(x$recipe$selected_sizes), c(`All libraries` = 5L, Small = 2L, Covered = 3L, Tiny = 1L))
  expect_equal(names(x$recipe$emptied_groups), "Twin")
  r <- RiboCrypt:::selection_tracks_routes(x, sel_coll, sel_cand, universe = paste0("R", 1:5))
  expect_equal(r$group, c("All libraries", "Small", "Covered", "Tiny"))
  expect_equal(r$n_runs, c(2L, 1L, 1L, 1L))
  expect_equal(r$n_selected, c(5L, 2L, 3L, 1L))
  expect_equal(r$route, rep("fst", 4))  # "All libraries" lost R1..R3 to smaller groups: not all runs any more
  expect_equal(attr(r, "emptied"), c(Twin = "all its libraries are in smaller groups"))
  s <- RiboCrypt:::selection_tracks_status(r, "G", available = c("R1", "R2", "R3", "R4"))
  expect_match(s, "\u26a0 All libraries: summed from 1 library (1 / 5 runs; 3 counted in smaller groups; 1 without coverage in the collection fst)", fixed = TRUE)
  expect_match(s, "Tiny: summed from 1 library (1 / 1 runs)", fixed = TRUE)
  expect_false(grepl("\u26a0 Tiny", s, fixed = TRUE))
  expect_match(s, "Not drawn: 'Twin' (all its libraries are in smaller groups)", fixed = TRUE)
  # 5 % threshold: 19 of 20 used is fine, 18 of 20 warns
  g <- data.table::data.table(group = "g", label = "g", runs = list(paste0("R", 1:20)), n_runs = 20L, n_selected = 20L,
                              route = "fst")
  expect_false(grepl("\u26a0", RiboCrypt:::selection_tracks_status(g, "S", paste0("R", 1:19)), fixed = TRUE))
  expect_true(grepl("\u26a0", RiboCrypt:::selection_tracks_status(g, "S", paste0("R", 1:18)), fixed = TRUE))
})

test_that("default view status names its source", {
  expect_match(RiboCrypt:::selection_tracks_default_status("all_merged-Homo_sapiens"),
               "All libraries from the precomputed merged track (all_merged-Homo_sapiens)", fixed = TRUE)
  expect_match(RiboCrypt:::selection_tracks_default_status("GSE1-homo_sapiens"), "libraries of experiment GSE1-homo_sapiens")
  expect_identical(RiboCrypt:::selection_tracks_default_status(NULL), "")
})

test_that("known runs of the app metadata: RFP rows, cached", {
  f <- RiboCrypt:::selection_tracks_known_runs_fn(data.frame(Run = c("A", "B", "C"), LIBRARYTYPE = c("RFP", "RNA", "RFP")))
  expect_equal(f("Homo sapiens"), c("A", "C"))
  expect_null(RiboCrypt:::selection_tracks_known_runs_fn(NULL)("Homo sapiens"))
})

test_that("manifest reader: group_manifest (file_label -> runs) and merge_manifest (included runs)", {
  d <- tempfile("selroute"); dir.create(d)
  data.table::fwrite(data.table::data.table(group = c("k", "k", "l"), file_label = c("k", "k", "l"),
                                            experiment = "E", Run = c("R1", "R2", "R5"), input = "per_sample"),
                     file.path(d, "group_manifest.csv"))
  m <- RiboCrypt:::selection_tracks_read_manifest(d)
  expect_equal(sort(m[file_label == "k"]$Run), c("R1", "R2"))
  d2 <- tempfile("selroute"); dir.create(d2)
  data.table::fwrite(data.table::data.table(experiment = "E", Run = c("R1", "R2", "R3"), INHIBITOR = "chx",
                                            included = c(TRUE, FALSE, TRUE), input = "study_pool"),
                     file.path(d2, "merge_manifest.csv"))
  m2 <- RiboCrypt:::selection_tracks_read_manifest(d2)
  expect_equal(sort(m2$Run), c("R1", "R3"))
  d3 <- tempfile("selroute"); dir.create(d3)
  data.table::fwrite(data.table::data.table(experiment = "E", Run = "R1", length = 28, mapper = "all"),
                     file.path(d3, "ultraperiodic_manifest.csv"))
  expect_null(RiboCrypt:::selection_tracks_read_manifest(d3))  # read-length subsets never route
})

test_that("coverage follows the routes: merged path per merged group, fst columns summed per fst group", {
  locus <- GenomicRanges::GRangesList(tx1 = GenomicRanges::GRanges("1", IRanges::IRanges(11, 20), "+"))
  fst_path <- tempfile(fileext = ".fst")
  tab <- data.table::data.table(R1 = 1:10, R2 = rep(1L, 10), R3 = rep(2L, 10), R4 = 0L)
  fst::write_fst(tab, fst_path)
  routes <- data.table::data.table(group = c("m", "f"), label = c("m", "f"), runs = list(c("R1", "R2"), c("R3", "R4")),
                                   n_runs = 2L, route = c("merged", "fst"), experiment = c("E", NA),
                                   library = c(1L, NA), collection = c(NA, "C"), colour = c("#000000", "#111111"))
  reads <- GenomicRanges::GRanges("1", IRanges::IRanges(c(12, 12, 15), width = 1), "+")
  mat <- RiboCrypt:::selection_tracks_coverage(routes, locus, fst_path, merged_paths = function(e, l, unique = FALSE) reads)
  expect_equal(colnames(mat), c("m", "f"))
  expect_equal(mat[, "m"], c(0, 2, 0, 0, 1, 0, 0, 0, 0, 0))
  expect_equal(mat[, "f"], rep(2, 10))
  # unique mappers: merged groups read the unique track, fst groups stay all mappers (no unique fst)
  uniq_reads <- GenomicRanges::GRanges("1", IRanges::IRanges(12, width = 1), "+")
  asked <- logical()
  paths <- function(e, l, unique = FALSE) { asked <<- c(asked, unique); if (unique) uniq_reads else reads }
  mat_u <- RiboCrypt:::selection_tracks_coverage(routes, locus, fst_path, merged_paths = paths, unique = TRUE)
  expect_equal(mat_u[, "m"], c(0, 1, 0, 0, 0, 0, 0, 0, 0, 0))
  expect_equal(mat_u[, "f"], rep(2, 10))
  mat_a <- RiboCrypt:::selection_tracks_coverage(routes, locus, fst_path, merged_paths = paths, unique = FALSE)
  expect_equal(mat_a, mat)
  expect_equal(asked, c(TRUE, FALSE))
})

test_that("mapper and colour modes: settings -> mode, status names the mappers of every group", {
  expect_identical(RiboCrypt:::selection_tracks_mapper_mode(FALSE, FALSE), "all")
  expect_identical(RiboCrypt:::selection_tracks_mapper_mode(TRUE, FALSE), "unique")
  expect_identical(RiboCrypt:::selection_tracks_mapper_mode(TRUE, TRUE), "dual")
  expect_identical(RiboCrypt:::selection_tracks_mapper_mode(NULL, NULL), "all")
  expect_identical(RiboCrypt:::selection_tracks_colour_mode(NULL), "frame")
  expect_identical(RiboCrypt:::selection_tracks_colour_mode("group"), "group")
  expect_identical(RiboCrypt:::selection_tracks_colour_mode("x"), "frame")
  x <- RiboCrypt:::rc_subset(list(kidney = c("R1", "R2"), rest = c("R3", "R4")), "Homo sapiens", label = "T")
  r <- RiboCrypt:::selection_tracks_routes(x, sel_coll, sel_cand)
  s_all <- RiboCrypt:::selection_tracks_status(r, "T")
  expect_false(grepl("mappers", s_all))
  s_u <- RiboCrypt:::selection_tracks_status(r, "T", mappers = "unique")
  expect_match(s_u, "kidney: precomputed merged track (2 / 2 runs; unique mappers)", fixed = TRUE)
  expect_match(s_u, "rest: summed from 2 libraries (2 / 2 runs; unique not available for summed groups, shown as all mappers)", fixed = TRUE)
  expect_match(RiboCrypt:::selection_tracks_status(r, "T", mappers = "dual"), "unique mappers, all mappers in grey", fixed = TRUE)
  # fst groups with a unique / dual switch on: the line starts with a warning (not a silent all-mapper draw)
  expect_true(startsWith(s_u, "\u26a0 Selection tracks: all mappers only for 1 of 2 groups (no unique-mapper collection"))
  expect_true(startsWith(RiboCrypt:::selection_tracks_status(r, "T", mappers = "dual"), "\u26a0 Selection tracks: all mappers only"))
  expect_false(grepl("all mappers only", s_all, fixed = TRUE))
  x_f <- RiboCrypt:::rc_subset(list(a = c("R1", "R3")), "Homo sapiens", label = "F")
  r_f <- RiboCrypt:::selection_tracks_routes(x_f, sel_coll, sel_cand)
  expect_identical(r_f$route, "fst")
  expect_true(startsWith(RiboCrypt:::selection_tracks_status(r_f, "F", mappers = "unique"),
                         "\u26a0 Selection tracks: all mappers only for the group"))
  # merged-only selections keep the plain line
  x_m <- RiboCrypt:::rc_subset(list(kidney = c("R1", "R2")), "Homo sapiens", label = "M")
  r_m <- RiboCrypt:::selection_tracks_routes(x_m, sel_coll, sel_cand)
  expect_identical(r_m$route, "merged")
  expect_false(grepl("all mappers only", RiboCrypt:::selection_tracks_status(r_m, "M", mappers = "unique"), fixed = TRUE))
})

test_that("merged path: all or unique-mapper track of the merged library", {
  e <- data.frame(x = 1:2)
  seen <- NULL
  testthat::local_mocked_bindings(
    selection_tracks_experiment = function(name) structure(list(name = name), class = "fake_exp"),
    get_track_paths = function(dff) list(paste0("path_unique_", isTRUE(attr(dff, "unique")))),
    .package = "RiboCrypt")
  testthat::local_mocked_bindings(`uniqueMappers<-` = function(x, value) { attr(x, "unique") <- value; x }, .package = "ORFik")
  `[.fake_exp` <- function(x, i, ...) x
  registerS3method("[", "fake_exp", `[.fake_exp`)
  expect_identical(RiboCrypt:::selection_tracks_merged_path("E", 1L), "path_unique_FALSE")
  expect_identical(RiboCrypt:::selection_tracks_merged_path("E", 1L, unique = TRUE), "path_unique_TRUE")
})

test_that("track view requests: only single_locus / target browser with a locus count", {
  r <- RiboCrypt:::rc_view_request("single_locus", locus = list(id = "ENST1", gene = "ATF4"), target = "browser")
  expect_true(RiboCrypt:::browser_request_is_tracks(r))
  expect_false(RiboCrypt:::browser_request_is_tracks(RiboCrypt:::rc_view_request("single_locus", locus = "ENST1")))
  expect_false(RiboCrypt:::browser_request_is_tracks(NULL))
  idx <- data.table::data.table(value = c("ENST1", "ENST2"), label = c("ATF4", "ATF4"))
  expect_equal(RiboCrypt:::browser_request_locus(r, idx), list(gene = "ATF4", tx = "ENST1"))
  r2 <- RiboCrypt:::rc_view_request("single_locus", locus = list(id = "ENST_unknown", gene = "ATF4"), target = "browser")
  expect_equal(RiboCrypt:::browser_request_locus(r2, idx)$gene, "ATF4")
  expect_null(RiboCrypt:::browser_request_locus(r2, idx[0]))
})

test_that("browser_selection_server: subset and requests drive the active routing table", {
  coll <- list(name = "all_samples-Homo_sapiens", runs = paste0("R", 1:6), organism = "Homo sapiens")
  sub <- shiny::reactiveVal(NULL)
  req <- shiny::reactiveVal(NULL)
  testthat::local_mocked_bindings(
    selection_tracks_collection = function(organism, active = NULL, all_exp = NULL) coll,
    selection_tracks_merged_candidates = function(collection, all_exp = NULL, processed_root = NULL) sel_cand,
    .package = "RiboCrypt")
  df <- shiny::reactive(structure(list(), class = "fake_df"))
  testthat::local_mocked_bindings(selection_tracks_df_organism = function(df) "Homo sapiens", .package = "RiboCrypt")
  shiny::testServer(function(id) shiny::moduleServer(id, function(input, output, session) {
    sel <- RiboCrypt:::browser_selection_server(input, session, list(subset = sub, collection = shiny::reactive(NULL),
                                                                     request = req),
                                                df, data.table::data.table(name = character()),
                                                shiny::reactive(data.table::data.table(value = "ENST1", label = "ATF4")),
                                                shiny::reactiveValues(), "browser")
    session$userData$sel <- sel
  }), {
    sel <- session$userData$sel
    expect_null(sel$active())
    sub(RiboCrypt:::rc_subset(list(B = c("R1", "R2"), A = c("R3")), "Homo sapiens", label = "Mine"))
    session$flushReact()
    a <- sel$active()
    expect_equal(a$routes$group, c("B", "A"))
    expect_equal(a$routes$route, c("merged", "fst"))
    session$setInputs(use_selection = FALSE)
    expect_null(sel$active())
    session$setInputs(use_selection = TRUE)
    one <- RiboCrypt:::rc_subset(list(SRR = "R4"), "Homo sapiens", label = "Library")
    req(RiboCrypt:::rc_view_request("single_locus", one, locus = list(id = "ENST1", gene = "ATF4"), target = "browser"))
    session$flushReact()
    expect_equal(sel$active()$routes$group, "SRR")
    # a request without a subset keeps the current one
    req(RiboCrypt:::rc_view_request("single_locus", locus = list(id = "ENST1", gene = "ATF4"), target = "browser"))
    session$flushReact()
    expect_equal(sel$active()$routes$group, "SRR")
  })
})

test_that("status line counts selected runs of fst groups that the collection fst lacks", {
  routes <- data.table::data.table(group = c("a", "b", "c"), label = c("a", "b", "c"),
                                   runs = list(c("R1", "R2", "R3"), c("R3", "R4"), c("R9", "R10")), n_runs = c(3L, 2L, 2L),
                                   route = c("fst", "fst", "merged"))
  base <- "Selection 'S': 3 groups (1 precomputed merged, 2 summed from libraries)"
  expect_true(startsWith(RiboCrypt:::selection_tracks_status(routes, "S"), base))
  expect_false(grepl("left out", RiboCrypt:::selection_tracks_status(routes, "S")))  # unknown columns: nothing added
  expect_false(grepl("left out", RiboCrypt:::selection_tracks_status(routes, "S", c("R1", "R2", "R3", "R4"))))  # all present
  expect_match(RiboCrypt:::selection_tracks_status(routes, "S", c("R1", "R3", "R9")),
               "; 2 of 4 selected runs not in the collection coverage, left out$")  # R9 is merged: not counted
  big <- data.table::data.table(group = "g", label = "g", runs = list(paste0("R", 1:5386)), n_runs = 5386L, route = "fst")
  expect_match(RiboCrypt:::selection_tracks_status(big, "All", paste0("R", 163:5386)),
               "; 162 of 5,386 selected runs not in the collection coverage, left out$")
  expect_match(RiboCrypt:::selection_tracks_status(big, "All", paste0("R", 163:5386)),
               "g: summed from 5,224 libraries (5,224 / 5,386 runs; 162 without coverage", fixed = TRUE)
  expect_equal(RiboCrypt:::selection_tracks_status(routes[3], "S", character()),
               "Selection 'S': 1 group (1 precomputed merged). c: precomputed merged track (2 / 2 runs)")  # no fst group: no count
})

test_that("fst column list is cached per collection path", {
  f <- tempfile(fileext = ".fst"); writeLines("x", f)
  n <- 0L
  reader <- function(path) { n <<- n + 1L; c("R1", "R2") }
  expect_equal(RiboCrypt:::selection_tracks_fst_columns_cached(f, reader), c("R1", "R2"))
  expect_equal(RiboCrypt:::selection_tracks_fst_columns_cached(f, reader), c("R1", "R2"))
  expect_equal(n, 1L)
  expect_null(RiboCrypt:::selection_tracks_fst_columns_cached(NULL, reader))
  expect_null(RiboCrypt:::selection_tracks_index_path(NULL))
})
