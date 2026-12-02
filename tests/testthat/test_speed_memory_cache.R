context("shared memory cache (LRU, size budget)")

mb_vec <- function(mb) numeric(mb * 1024^2 / 8)  # about mb megabytes

test_that("rc_mem_set / rc_mem_get store and return values; NULL is a miss", {
  rc_mem_clear()
  withr::local_options(RiboCrypt.memory_cache_mb = 64)
  expect_null(rc_mem_get("t", "a"))
  expect_false(rc_mem_has("t", "a"))
  rc_mem_set("t", "a", 1:3)
  expect_equal(rc_mem_get("t", "a"), 1:3)
  expect_true(rc_mem_has("t", "a"))
  expect_null(rc_mem_get("other", "a"))
  rc_mem_set("t", "n", NULL)
  expect_false(rc_mem_has("t", "n"))
  rc_mem_clear()
})

test_that("rc_mem_cached computes once per key", {
  rc_mem_clear()
  withr::local_options(RiboCrypt.memory_cache_mb = 64)
  n <- 0L
  f <- function() rc_mem_cached("t", "k", function() { n <<- n + 1L; "v" })
  expect_equal(f(), "v"); expect_equal(f(), "v")
  expect_equal(n, 1L)
  rc_mem_clear()
})

test_that("the budget is respected and the least recently used entry goes first", {
  rc_mem_clear()
  withr::local_options(RiboCrypt.memory_cache_mb = 10)
  rc_mem_set("t", "a", mb_vec(4))
  rc_mem_set("u", "b", mb_vec(4))
  rc_mem_get("t", "a")                 # a is now more recent than b
  rc_mem_set("t", "c", mb_vec(4))      # 12 MB > 10: drop b (least recently used, other store)
  expect_true(rc_mem_has("t", "a"))
  expect_false(rc_mem_has("u", "b"))
  expect_true(rc_mem_has("t", "c"))
  expect_lte(sum(rc_mem_info()$mb), 10)
  rc_mem_set("t", "d", mb_vec(4))      # drop a (older than c)
  expect_false(rc_mem_has("t", "a"))
  expect_setequal(rc_mem_info()$key, c("c", "d"))
  expect_equal(rc_mem_info()$key[1], "d") # most recently used first
  rc_mem_clear()
})

test_that("the option is honoured: values above the budget are not stored, 0 switches off", {
  rc_mem_clear()
  withr::local_options(RiboCrypt.memory_cache_mb = 2)
  expect_equal(length(rc_mem_set("t", "big", mb_vec(3))), length(mb_vec(3)))
  expect_false(rc_mem_has("t", "big"))
  rc_mem_set("t", "small", 1:10)
  expect_true(rc_mem_has("t", "small"))
  withr::local_options(RiboCrypt.memory_cache_mb = 0)
  n <- 0L
  for (i in 1:2) rc_mem_cached("t", "off", function() { n <<- n + 1L; 1:10 })
  expect_equal(n, 2L)
  rc_mem_clear()
})

test_that("max_n caps the entries of one store; rc_mem_clear(store) leaves others", {
  rc_mem_clear()
  withr::local_options(RiboCrypt.memory_cache_mb = 64)
  expect_equal(rc_mem_set("t", "first", 1, max_n = 2L), 1)  # max_n on an empty cache
  rc_mem_clear()
  rc_mem_set("other", "x", 1)
  for (k in c("a", "b", "c")) rc_mem_set("t", k, k, max_n = 2L)
  expect_setequal(rc_mem_info()[store == "t"]$key, c("b", "c"))
  rc_mem_set("t", "b", "b2", max_n = 2L) # replacing a key does not evict another
  expect_setequal(rc_mem_info()[store == "t"]$key, c("b", "c"))
  expect_equal(rc_mem_get("t", "b"), "b2")
  rc_mem_clear("t")
  expect_equal(rc_mem_info()$store, "other")
  rc_mem_clear()
})
