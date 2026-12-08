umap_dt <- function(n = 30L) {
  set.seed(1)
  data.table::data.table(`UMAP 1` = runif(n, -20, 20), `UMAP 2` = runif(n, -10, 30), sample = paste0("SRR", seq_len(n)),
    tissue = rep(c("kidney", "liver", "brain"), c(15, 10, 5))[seq_len(n)], cell_line = c(rep("hek293", n - 2L), NA, ""),
    tissues_cell_lines = "x", inhibitors = rep(c("chx", "none"), length.out = n), BioProject = rep(paste0("P", 1:3), length.out = n),
    author = "A")
}

test_that("categorical columns: levels by decreasing count, missing values last, 0-based codes", {
  x <- rc_umap_payload_cat(c("b", "a", "b", NA, "", "NA", "c", "b"))
  expect_identical(x$levels, c("b", "a", "c", "not annotated"))
  expect_identical(x$codes, c(0L, 1L, 0L, 3L, 3L, 3L, 2L, 0L)); expect_identical(x$missing, 3L)
  expect_identical(rc_umap_payload_cat(c("z", "y"))$missing, -1L)
  expect_identical(rc_umap_payload_cat(c(NA, NA))$levels, "not annotated")
})

test_that("numeric columns: percentile limits, 255 = missing, log scale drops non-positive values", {
  x <- rc_umap_payload_num(c(1:100, NA, 1e6))
  expect_true(all(x$q[1:100] >= 0L & x$q[1:100] <= 254L)); expect_identical(x$q[101], 255L)
  expect_identical(x$q[102], 254L)                           # outlier clamped to the upper limit
  expect_lt(x$hi, 1e6); expect_identical(x$max, 1e6); expect_identical(x$n_missing, 1L)
  l <- rc_umap_payload_num(c(0, 10, 100, 1000), "log")
  expect_identical(l$q[1], 255L); expect_identical(l$scale, "log"); expect_lt(l$q[2], l$q[4])
  expect_null(rc_umap_payload_num(c(5, 5, 5))); expect_null(rc_umap_payload_num(c(NA, 1)))
})

test_that("payload: quantised coordinates keep one scale, columns without content are dropped", {
  dt <- umap_dt()
  meta <- data.frame(Run = rev(dt$sample), CONDITION = rep(c("wt", "ko"), 15), FRACTION = "", YEAR = 2020)
  qc <- data.frame(Run = dt$sample, Frame_usage_0 = c(seq(0.4, 0.8, length.out = 20), rep(NA, 10)), spots = 1e6 * (1:30), check.names = FALSE)
  p <- rc_umap_payload(dt, meta, qc, "all_samples-Test", "2d")
  expect_identical(p$schema, rc_umap_payload_schema()); expect_identical(p$n, 30L); expect_identical(p$runs, dt$sample)
  ids <- vapply(p$columns, function(x) x$id, "")
  expect_identical(ids, c("tissue", "inhibitors", "BioProject", "CONDITION", "spots", "frame0"))  # one-level / empty columns dropped
  back <- lapply(1:2, function(k) p$origin[k] + unlist(p$coords[[k]]) * p$step)
  expect_lt(max(abs(back[[1]] - dt$`UMAP 1`)), 1e-3); expect_lt(max(abs(back[[2]] - dt$`UMAP 2`)), 1e-3)
  expect_true(all(unlist(p$coords) >= 0L & unlist(p$coords) <= 65535L))
  cond <- p$columns[[which(ids == "CONDITION")]]
  expect_identical(cond$levels[cond$codes + 1L], rev(rep(c("wt", "ko"), 15)))               # metadata matched by Run
  frame <- p$columns[[which(ids == "frame0")]]
  expect_identical(sum(frame$q == 255L), 10L)
  expect_identical(p$hover, c("BioProject", "tissue", "inhibitors", "CONDITION"))
  expect_error(rc_umap_payload(rbind(dt, dt)), "unique"); expect_error(rc_umap_payload(dt[, -2]), "two axes")
  js <- rc_umap_payload_json(p); again <- jsonlite::fromJSON(js, simplifyVector = FALSE)
  expect_identical(again$n, 30L); expect_identical(length(again$columns), 6L)
  expect_identical(rc_umap_payload_json(rc_umap_payload(dt, meta, qc, "all_samples-Test", "2d")), js)   # deterministic = stable key
})

test_that("payload files: plain + gzip copy, content-addressed name, served by a resource path", {
  dir <- withr::local_tempdir()
  js <- rc_umap_payload_json(rc_umap_payload(umap_dt(), collection = "all_samples-Test x"))
  key <- digest::digest(js, algo = "md5", serialize = FALSE)
  path <- file.path(dir, rc_umap_payload_filename("all_samples-Test x", "2d", key))
  expect_match(basename(path), "^all_samples-Test_x_2d_s1_[0-9a-f]{32}\\.json$")
  rc_umap_payload_write(js, path)
  expect_identical(paste(readLines(path, warn = FALSE), collapse = ""), js)
  expect_identical(rawToChar(memDecompress(readBin(paste0(path, ".gz"), "raw", 1e6), "gzip")), js)
  expect_length(list.files(dir, all.files = TRUE, pattern = "^\\.umap"), 0L)                # no temporary files left
  url <- rc_umap_payload_url(path)
  expect_match(url, "^rc-umap-[0-9a-f]{10}/all_samples-Test_x_2d_s1_"); expect_identical(rc_umap_payload_url(path), url)
  expect_true(any(vapply(shiny::resourcePaths(), function(p) identical(normalizePath(p), normalizePath(dir)), NA)))
})

test_that("payload directories: product option first, runtime cache last", {
  withr::local_options(RiboCrypt.umap_payload_dir = "/x/product", RiboCrypt.umap_payload_cache = "/x/cache")
  d <- rc_umap_payload_dirs(NULL)
  expect_identical(unname(d), c("/x/product", "/x/cache")); expect_identical(names(d), c("product", "cache"))
  withr::local_options(RiboCrypt.umap_payload_dir = NULL)
  expect_identical(names(rc_umap_payload_dirs(NULL)), "cache")
})

test_that("renderer messages: selections travel as indices, legacy colour values map to columns", {
  sent <- list(); session <- list(ns = function(x) paste0("sel-", x), sendCustomMessage = function(type, message) sent[[length(sent) + 1L]] <<- list(type, message))
  rc_umap_view_load(session, "umap", list(url = "rc-umap-1/a.json", gz = TRUE, key = "k"), "tissue")
  rc_umap_view_set(session, "umap", selection = c(0L, 4L), axes = c(3, 1))
  rc_umap_view_set(session, "umap", selection = integer(), groups = list())
  expect_identical(sent[[1]][[2]][c("id", "op", "url", "gz", "colorBy")], list(id = "sel-umap", op = "load", url = "rc-umap-1/a.json", gz = TRUE, colorBy = "tissue"))
  expect_identical(sent[[2]][[2]]$selection$idx, list(0L, 4L)); expect_identical(sent[[2]][[2]]$axes, list(2L, 0L))
  expect_identical(sent[[3]][[2]]$selection$idx, list()); expect_identical(sent[[3]][[2]]$groups, list())
  all_runs <- paste0("SRR", 1:5)
  expect_identical(rc_umap_view_selection_runs(list(idx = list(0, 4, 4, 99, -1)), all_runs), c("SRR1", "SRR5"))
  expect_null(rc_umap_view_selection_runs(list(idx = list()), all_runs))
  expect_identical(rc_umap_view_colour_id(c("tissue", "cell_line")), "tissue_cell_line")
  expect_identical(rc_umap_view_colour_id("study"), "BioProject"); expect_identical(rc_umap_view_colour_id(NULL), "tissue")
  ui <- as.character(rc_umap_view_ui("sel-umap"))
  expect_match(ui, 'id="sel-umap"'); expect_match(ui, "rc-umap")
})

test_that("Select page UI: canvas UMAP, Selection panel with groups, naming contract", {
  ui <- as.character(observatory_selector_ui("obs", data.frame(name = "all_samples-Test"), c(default_experiment_meta = "all_samples-Test")))
  expect_match(ui, 'id="obs-umap_view" class="rc-umap"'); expect_match(ui, "obs-groups-add"); expect_match(ui, "Add as groups")
  expect_match(ui, "Use as selection"); expect_match(ui, ">Species<"); expect_match(ui, "obs-subset_builder-quick_tissue")
  expect_false(grepl("libraries_umap_plot", ui)); expect_false(grepl("obs-subset_builder-selection_ids", ui))
  expect_false(grepl("Organism|Generate Plot|Use as subset|Share this recipe", ui))
  expect_lt(regexpr("rc-select-side", ui), regexpr("rc-select-main", ui))                   # action card first, map next to it (2026-12-08: simple Select)
  expect_match(as.character(rc_subset_builder_ui("b")), "b-selection_ids")                  # default builder unchanged
})
