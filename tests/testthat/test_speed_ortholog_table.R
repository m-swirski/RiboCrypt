library(data.table)

# Reference: ortholog_read_table() before the speed change (unique() over the normalised string columns)
ortholog_read_table_reference <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.character(x)) {
    x <- if (grepl("\\.fst$", x)) fst::read_fst(x, as.data.table = TRUE) else data.table::fread(x)
  }
  x <- data.table::as.data.table(x)
  type <- if ("type" %in% names(x)) as.character(x$type) else NA_character_
  src <- if ("source" %in% names(x)) as.character(x$source) else NA_character_
  both <- data.table::data.table(
    organism_a = ortholog_norm_organism(c(x$organism_1, x$organism_2)),
    gene_a = toupper(c(x$gene_1, x$gene_2)),
    organism_b = ortholog_norm_organism(c(x$organism_2, x$organism_1)),
    gene_b = toupper(c(x$gene_2, x$gene_1)), type = rep_len(type, nrow(x)),
    table_source = rep_len(src, nrow(x)))
  unique(both)
}

ortholog_fixture <- function(n = 3000L, seed = 1L) {
  set.seed(seed)
  orgs <- c("Homo sapiens", "homo_sapiens", " Mus  musculus", "Mus_musculus", "Danio rerio", "Saccharomyces cerevisiae")
  genes <- c(paste0("ENSG", 1:60), paste0("atf", 1:20), paste0("Atf", 1:20), NA)
  data.table(organism_1 = sample(orgs, n, TRUE), gene_1 = sample(genes, n, TRUE),
             organism_2 = sample(orgs, n, TRUE), gene_2 = sample(genes, n, TRUE),
             type = sample(c("one2one", "one2many", NA), n, TRUE),
             identity_1 = runif(n), score = runif(n),
             source = sample(c("Compara116", "DIAMOND-RBH-homo_sapiens", NA), n, TRUE))
}

test_that("ortholog_read_table equals the reference (duplicates, case, organism spelling, NA)", {
  x <- ortholog_fixture()
  x <- rbind(x, x[1:200])  # exact duplicates
  expect_identical(ortholog_read_table(x), ortholog_read_table_reference(x))
  # without type / source columns, and as a plain data.frame with factors
  expect_identical(ortholog_read_table(x[, 1:4]), ortholog_read_table_reference(x[, 1:4]))
  df <- as.data.frame(x[, c(1:5, 8)], stringsAsFactors = TRUE)
  df[] <- lapply(df, function(v) if (is.character(v)) factor(v) else v)
  expect_identical(ortholog_read_table(df), ortholog_read_table_reference(df))
  # zero rows
  expect_identical(ortholog_read_table(x[0]), ortholog_read_table_reference(x[0]))
})

test_that("ortholog_read_table equals the reference when read from fst and csv files", {
  x <- ortholog_fixture(seed = 2L)
  f <- tempfile(fileext = ".fst"); on.exit(unlink(f), add = TRUE)
  fst::write_fst(x, f)
  expect_identical(ortholog_read_table(f), ortholog_read_table_reference(f))
  g <- tempfile(fileext = ".csv"); on.exit(unlink(g), add = TRUE)
  data.table::fwrite(x, g)
  expect_identical(ortholog_read_table(g), ortholog_read_table_reference(g))
})

test_that("ortholog_table_option caches in its own store with a (gene_a, organism_a) index; lookups unchanged", {
  x <- ortholog_fixture(seed = 3L)
  f <- tempfile(fileext = ".fst"); on.exit(unlink(f), add = TRUE)
  fst::write_fst(x, f)
  rc_mem_clear("ortholog_table")
  tab <- ortholog_table_option(f)
  expect_true("gene_a__organism_a" %in% data.table::indices(tab))
  expect_identical(ortholog_table_option(f), tab)  # served from the cache
  ref <- ortholog_read_table_reference(f)
  for (q in list(c("homo_sapiens", "ATF1"), c("mus_musculus", "ENSG7"), c("danio_rerio", "ATF3"))) {
    expect_identical(tab[organism_a == q[1] & gene_a %in% q[2]], ref[organism_a == q[1] & gene_a %in% q[2]])
    expect_identical(gene_card_orthologs(tab, q[1], q[2]), gene_card_orthologs(ref, q[1], q[2]))
  }
  # 400 per-gene "ortholog" entries do not evict the table
  for (i in 1:405) ortholog_cached(list("dummy", i), function() i)
  expect_true(rc_mem_has("ortholog_table", digest::digest(list("table", ortholog_table_key(f)), algo = "xxhash64")))
  rc_mem_clear("ortholog"); rc_mem_clear("ortholog_table")
})

test_that("precomputed ortholog table: hit loads the same table and index; stale / other source / missing fall back", {
  d <- tempfile("orth_src"); dir.create(d); out <- tempfile("orth_out"); dir.create(out)
  on.exit(unlink(c(d, out), recursive = TRUE), add = TRUE)
  f <- file.path(d, "ortholog_table.fst")
  fst::write_fst(ortholog_fixture(seed = 4L), f)
  withr::local_options(list(RiboCrypt.ortholog_table = NULL, RiboCrypt.ortholog_product_dir = NULL))
  ref <- ortholog_read_table_reference(f)
  data.table::setindexv(ref, c("gene_a", "organism_a"))
  # missing: live path, says so
  expect_identical(ortholog_ready_status(f)$status, "miss")
  rc_mem_clear("ortholog_table")
  live <- ortholog_table_option(f)
  expect_identical(ortholog_table_info(f)$source, "live")
  expect_equal(live, ref)
  # build next to a staged option directory (the source stays read-only); the app finds it there
  path <- build_ortholog_table_product(f, out_dir = out)
  expect_true(file.exists(path))
  expect_identical(ortholog_ready_status(f)$status, "miss")  # not in the source directory
  withr::local_options(list(RiboCrypt.ortholog_product_dir = out))
  expect_identical(ortholog_ready_status(f)$status, "hit")
  rc_mem_clear("ortholog_table")
  tab <- ortholog_table_option(f)
  info <- ortholog_table_info(f)
  expect_identical(info$source, "precomputed")
  expect_true(is.numeric(info$bytes) && info$bytes > 0)
  for (j in names(ref)) expect_identical(tab[[j]], ref[[j]])
  expect_identical(attr(tab, "index"), attr(ref, "index"))
  expect_null(attr(tab, "rc_bytes")); expect_null(attr(tab, "rc_product"))
  for (q in list(c("homo_sapiens", "ATF1"), c("mus_musculus", "ENSG7"), c("danio_rerio", "ATF3"))) {
    plain <- ortholog_read_table_reference(f)
    expect_identical(tab[organism_a == q[1] & gene_a %in% q[2]], plain[organism_a == q[1] & gene_a %in% q[2]])
  }
  # another data.table version built it: the stored index is not used, the index is rebuilt (same result)
  o <- qs2::qs_read(path); o$datatable <- "0.0.1"; o$index <- NULL; qs2::qs_save(o, path)
  Sys.setFileTime(path, Sys.time())
  t2 <- ortholog_ready_load(path)
  expect_identical(attr(t2, "index"), attr(ref, "index"))
  # a manifest of another source is not a hit for this one
  g <- file.path(d, "other.fst"); file.copy(f, g)
  expect_identical(ortholog_ready_status(g)$status, "stale")
  # the source changed since the build: stale, live path again
  Sys.setFileTime(f, Sys.time() + 60)
  expect_identical(ortholog_ready_status(f)$status, "stale")
  rc_mem_clear("ortholog_table")
  invisible(ortholog_table_option(f))
  expect_identical(ortholog_table_info(f)$source, "live")
  expect_match(ortholog_table_info(f)$reason, "changed")
  rc_mem_clear("ortholog_table")
})

test_that("build_ortholog_table_product refuses Bio_data without allow_bio_data", {
  d <- tempfile("orth_src"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  f <- file.path(d, "ortholog_table.fst"); fst::write_fst(ortholog_fixture(n = 50L), f)
  expect_error(build_ortholog_table_product(f, out_dir = file.path(d, "Bio_data", "x")), "Bio_data")
})

test_that("rc_mem_set takes a given size instead of object.size()", {
  rc_mem_clear("test_bytes")
  rc_mem_set("test_bytes", "a", 1:10, bytes = 12345)
  expect_identical(unname(.rc_mem$size[rc_mem_id("test_bytes", "a")]), 12345)
  rc_mem_cached("test_bytes", "b", function() 1:10, bytes = function(v) NULL)  # NULL: object.size
  expect_identical(unname(.rc_mem$size[rc_mem_id("test_bytes", "b")]), as.numeric(utils::object.size(1:10)))
  rc_mem_clear("test_bytes")
})

test_that("init log: a step can add a note to its done line", {
  expect_identical(rc_init_log_line("Ortholog table", "done", 1.04, "precomputed", verb = "loaded"),
                   "Ortholog table loaded (1.0 s; precomputed)")
  expect_identical(rc_init_log_line("Ortholog table", "done", NA, "precomputed", verb = "loaded"),
                   "Ortholog table loaded (precomputed)")
  rc_init_log_reset(); withr::defer(rc_init_log_reset())
  suppressMessages(rc_init_log_start("default"))
  expect_message(rc_init_step("Outer", verb = "loaded", expr = {
    rc_init_step("Inner", expr = rc_init_note("inner note"))
    rc_init_note("outer note")
  }), "Outer loaded \\(.* s; outer note\\)")
  tab <- rc_init_log_table()
  expect_identical(tab[item == "Inner"]$detail, "inner note")
  expect_identical(tab[item == "Outer"]$detail, "outer note")
})
