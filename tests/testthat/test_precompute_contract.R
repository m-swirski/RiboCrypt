# Product contract: hit / miss / stale / corrupt / schema drift, live fallback, session cache.
local_product <- function(id = "test_tab", keyed = FALSE, env = parent.frame()) {
  rc_product_register(id, if (keyed) "sub/%s.fst" else paste0(id, ".fst"), version = 2L,
                      schema = c(Run = "character", value = "numeric"))
  root <- withr::local_tempdir(.local_envir = env)
  coll <- file.path(root, "all_samples-Test")
  dir.create(file.path(coll, "app_products"), recursive = TRUE)
  withr::local_options(list(RiboCrypt.product_root = NULL, RiboCrypt.product_cache_dir = NULL,
                            RiboCrypt.product_cache_mb = runif(1, 200, 300)), .local_envir = env)  # fresh session cache
  coll
}
value <- data.table::data.table(Run = c("SRR1", "SRR2"), value = c(1.5, 2))
live <- function() data.table::data.table(Run = c("SRR1", "SRR2"), value = c(10, 20))

test_that("hit: the precomputed table is read and labelled", {
  coll <- local_product()
  input <- file.path(coll, "input.txt"); writeLines("a", input)
  rc_product_write("test_tab", value, file.path(coll, "app_products"), inputs = input, runs = value$Run, params = list(k = 1))
  expect_identical(rc_product_status("test_tab", coll)$status, "hit")
  x <- rc_product_get("test_tab", coll, compute = function() stop("fallback must not run"))
  expect_equal(x$value, c(1.5, 2))
  info <- rc_product_info(x)
  expect_identical(info$source, "precomputed")
  expect_match(rc_product_label(x), "^precomputed 20[0-9]{2}-")
  expect_match(as.character(rc_product_badge(x)), "rc-product-precomputed")
  # runs (order-independent) and params are checked only when given
  expect_identical(rc_product_status("test_tab", coll, runs = c("SRR2", "SRR1"), params = list(k = 1))$status, "hit")
  # manifest in the massiveNGSpipe layout
  man <- readRDS(file.path(coll, "app_products", ".test_tab.manifest.rds"))
  expect_true(all(c("id", "version", "params", "runs_digest", "inputs", "built_at", "seconds", "outputs") %in% names(man)))
  expect_identical(names(man$inputs), c("path", "size", "mtime"))
})

test_that("miss: no file -> live fallback, cached for the session", {
  coll <- local_product()
  expect_identical(rc_product_status("test_tab", coll)$status, "miss")
  n <- 0
  x <- rc_product_get("test_tab", coll, compute = function() { n <<- n + 1; live() })
  expect_equal(x$value, c(10, 20))
  expect_identical(rc_product_info(x)$source, "live")
  expect_match(rc_product_label(x), "^computed live: no precomputed table")
  expect_match(as.character(rc_product_badge(x)), "rc-product-live")
  y <- rc_product_get("test_tab", coll, compute = function() { n <<- n + 1; live() })
  expect_identical(n, 1)
  expect_identical(rc_product_info(y)$source, "session cache")
  expect_null(rc_product_get("test_tab", coll))  # no fallback given
})

test_that("stale: version, input change, parameters and libraries each trigger the fallback", {
  coll <- local_product()
  out <- file.path(coll, "app_products")
  input <- file.path(coll, "input.txt"); writeLines("a", input)
  rc_product_write("test_tab", value, out, inputs = input, runs = value$Run, params = list(k = 1))
  expect_identical(rc_product_status("test_tab", coll, params = list(k = 2))$status, "stale")
  expect_identical(rc_product_status("test_tab", coll, runs = c("SRR1", "SRR3"))$reason, "libraries changed")
  writeLines(c("a", "changed"), input)  # size changes
  st <- rc_product_status("test_tab", coll)
  expect_identical(st$status, "stale")
  expect_match(st$reason, "input file")
  x <- rc_product_get("test_tab", coll, compute = live, cache = FALSE)
  expect_equal(x$value, c(10, 20))
  expect_match(rc_product_label(x), "stale")
  withr::with_options(list(RiboCrypt.product_check_inputs = FALSE), expect_identical(rc_product_status("test_tab", coll)$status, "hit"))
  # version bump of the registration
  rc_product_write("test_tab", value, out, inputs = input)
  expect_identical(rc_product_status("test_tab", coll)$status, "hit")
  rc_product_register("test_tab", "test_tab.fst", version = 3L, schema = c(Run = "character", value = "numeric"))
  expect_match(rc_product_status("test_tab", coll)$reason, "version 2, app expects 3")
  # a file without manifest is never a hit
  unlink(file.path(out, ".test_tab.manifest.rds"))
  expect_identical(rc_product_status("test_tab", coll)$reason, "no manifest")
})

test_that("corrupt file and corrupt manifest fall back", {
  coll <- local_product()
  out <- file.path(coll, "app_products")
  rc_product_write("test_tab", value, out)
  writeBin(as.raw(1:20), file.path(out, "test_tab.fst"))
  expect_identical(rc_product_status("test_tab", coll)$status, "corrupt")
  x <- rc_product_get("test_tab", coll, compute = live, cache = FALSE)
  expect_identical(rc_product_info(x)$source, "live")
  expect_match(rc_product_label(x), "unreadable")
  rc_product_write("test_tab", value, out)
  writeBin(as.raw(1:20), file.path(out, ".test_tab.manifest.rds"))
  expect_identical(suppressWarnings(rc_product_status("test_tab", coll))$status, "corrupt")
})

test_that("schema drift: missing column or wrong class falls back", {
  coll <- local_product()
  out <- file.path(coll, "app_products")
  rc_product_write("test_tab", value, out)
  man <- file.path(out, ".test_tab.manifest.rds")
  fst::write_fst(data.frame(Run = c("SRR1", "SRR2"), other = 1:2), file.path(out, "test_tab.fst"))
  st <- rc_product_status("test_tab", coll)
  expect_identical(st$status, "schema")
  expect_match(st$reason, "missing column")
  fst::write_fst(data.frame(Run = c("SRR1", "SRR2"), value = c("a", "b")), file.path(out, "test_tab.fst"))
  x <- rc_product_get("test_tab", coll, compute = live, cache = FALSE)
  expect_identical(rc_product_info(x)$status, "schema")
  expect_match(rc_product_label(x), "old layout")
  expect_equal(x$value, c(10, 20))
  expect_error(rc_product_write("test_tab", data.frame(Run = "a"), out), "schema")
})

test_that("keyed products, row ranges, staging root and the Bio_data guard", {
  coll <- local_product("test_keyed", keyed = TRUE)
  big <- data.table::data.table(Run = sprintf("SRR%d", 1:10), value = as.numeric(1:10))
  stage <- file.path(dirname(coll), "stage")
  rc_product_write("test_keyed", big, file.path(stage, basename(coll), "app_products"), key = "study A/1")
  expect_identical(rc_product_status("test_keyed", coll, "study A/1")$status, "miss")  # not in the collection
  withr::local_options(RiboCrypt.product_root = stage)
  expect_identical(rc_product_status("test_keyed", coll, "study A/1")$status, "hit")
  expect_identical(rc_product_keys("test_keyed", coll), "study_A_1")
  x <- rc_product_get("test_keyed", coll, "study A/1", rows = c(3L, 5L))
  expect_equal(x$value, 3:5)
  y <- rc_product_get("test_keyed", coll, "other", compute = function() big, rows = c(3L, 5L), cache = FALSE)
  expect_equal(y$value, 3:5)  # the live value is cut to the same rows
  expect_error(rc_product_get("test_keyed", coll), "needs a key")
  expect_error(rc_product_write("test_keyed", big, "/somewhere/Bio_data/processed_data/x/app_products", key = "a"), "Bio_data")
  expect_true(rc_product_is_bio_data("~/livemount/Bio_data/processed_data"))
  expect_warning(withr::with_options(list(RiboCrypt.product_cache_dir = "/x/Bio_data/cache", RiboCrypt.product_cache_mb = 11),
                                     rc_product_cache()), "Bio_data")
})

test_that("private products need allow_private; unknown products fail loudly", {
  coll <- local_product()
  rc_product_register("test_private", "test_private.fst", private = TRUE)
  expect_error(rc_product_get("test_private", coll, compute = live), "custom access only")
  x <- rc_product_get("test_private", coll, compute = live, allow_private = TRUE, cache = FALSE)
  expect_equal(nrow(x), 2L)
  expect_error(rc_products("no_such_product"), "Unknown product")
  expect_true(all(c("differential_index", "differential_results", "differential_qc", "differential_catalog") %in% rc_products()$id))
})

test_that("manifests written in a processing container are checked in the live container (path spelling)", {
  dir <- withr::local_tempdir()
  f <- file.path(dir, "a.txt"); writeLines("x", f)
  expect_identical(rc_product_local_paths(f), f)
  expect_identical(rc_product_local_paths("/home/nobody/livemount/Bio_data/none.txt"), "/home/nobody/livemount/Bio_data/none.txt")
})

test_that("accept_stale reads a stale file of the current version instead of computing (stored view, no fit)", {
  coll <- local_product()
  out <- file.path(coll, "app_products")
  rc_product_write("test_tab", value, out, params = list(k = 1))
  p <- rc_products("test_tab")
  st <- rc_product_status("test_tab", coll, params = list(k = 2))
  expect_identical(st$status, "stale"); expect_true(rc_product_stored(st, p))
  x <- rc_product_get("test_tab", coll, params = list(k = 2), accept_stale = TRUE, compute = function() stop("must not compute"))
  expect_equal(x$value, c(1.5, 2))
  info <- rc_product_info(x)
  expect_identical(c(info$source, info$status, info$reason), c("precomputed", "stale", "parameters changed"))
  expect_match(rc_product_label(x), "^stored 20[0-9]{2}-[0-9-]+, not current \\(parameters changed\\)$")
  expect_match(as.character(rc_product_badge(x)), "rc-product-live")  # amber, not the green "precomputed" badge
  # default: a stale file is never read
  expect_equal(rc_product_get("test_tab", coll, params = list(k = 2), compute = live, cache = FALSE)$value, c(10, 20))
  # not readable: a missing file, a file without manifest, another product version
  expect_false(rc_product_stored(rc_product_status("test_tab", file.path(coll, "nowhere")), p))
  file.remove(rc_product_manifest_path(st$path, "test_tab", NULL))
  expect_false(rc_product_stored(rc_product_status("test_tab", coll), p))
  expect_null(rc_product_get("test_tab", coll, accept_stale = TRUE))
  rc_product_write("test_tab", value, out)
  rc_product_register("test_tab", "test_tab.fst", version = 3L, schema = c(Run = "character", value = "numeric"))
  st3 <- rc_product_status("test_tab", coll)
  expect_identical(st3$status, "stale"); expect_false(rc_product_stored(st3, rc_products("test_tab")))
})
