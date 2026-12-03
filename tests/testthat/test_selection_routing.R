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

test_that("status line counts merged and fst groups", {
  x <- RiboCrypt:::rc_subset(list(kidney = c("R1", "R2"), rest = c("R3", "R4")), "Homo sapiens", label = "Tissues")
  r <- RiboCrypt:::selection_tracks_routes(x, sel_coll, sel_cand)
  s <- RiboCrypt:::selection_tracks_status(r, x$label)
  expect_match(s, "Selection 'Tissues': 2 groups")
  expect_match(s, "1 precomputed merged")
  expect_match(s, "1 summed from libraries")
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
  mat <- RiboCrypt:::selection_tracks_coverage(routes, locus, fst_path, merged_paths = function(e, l) reads)
  expect_equal(colnames(mat), c("m", "f"))
  expect_equal(mat[, "m"], c(0, 2, 0, 0, 1, 0, 0, 0, 0, 0))
  expect_equal(mat[, "f"], rep(2, 10))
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
  expect_equal(RiboCrypt:::selection_tracks_status(routes, "S"), base)                       # unknown columns: nothing added
  expect_equal(RiboCrypt:::selection_tracks_status(routes, "S", c("R1", "R2", "R3", "R4")), base)  # all present
  expect_equal(RiboCrypt:::selection_tracks_status(routes, "S", c("R1", "R3", "R9")),
               paste0(base, "; 2 of 4 selected runs not in the collection coverage, left out"))  # R9 is merged: not counted
  big <- data.table::data.table(group = "g", label = "g", runs = list(paste0("R", 1:5386)), n_runs = 5386L, route = "fst")
  expect_match(RiboCrypt:::selection_tracks_status(big, "All", paste0("R", 163:5386)),
               "; 162 of 5,386 selected runs not in the collection coverage, left out$")
  expect_equal(RiboCrypt:::selection_tracks_status(routes[3], "S", character()),
               "Selection 'S': 1 group (1 precomputed merged)")  # no fst group: no count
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
