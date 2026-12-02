test_that("megabrowser k-means clusters are reproducible and leave the caller's random stream alone", {
  set.seed(42)
  mat <- matrix(rpois(60 * 40, lambda = rep(c(2, 8, 20, 50), each = 60 * 10)), nrow = 60,
                dimnames = list(NULL, paste0("L", 1:40)))
  mat <- mat[, sample(ncol(mat))]
  set.seed(7); before <- .Random.seed
  a <- RiboCrypt:::clustering_megabrowser(mat, clusters = 4)
  expect_identical(.Random.seed, before)        # no side effect on the session's random numbers
  runif(5)                                       # a different random state before the second call
  b <- RiboCrypt:::clustering_megabrowser(mat, clusters = 4)
  expect_identical(attr(a, "km")$cluster, attr(b, "km")$cluster)
  expect_identical(attr(a, "row_order_list"), attr(b, "row_order_list"))
  expect_equal(attr(a, "clusters"), 4)
  expect_setequal(unlist(attr(a, "row_order_list"), use.names = FALSE), seq_len(ncol(mat)))
  # another seed is allowed to give another partition, and NULL is the old unseeded behaviour
  expect_no_error(RiboCrypt:::clustering_megabrowser(mat, clusters = 4, seed = NULL))
  withr::local_options(RiboCrypt.megabrowser_kmeans_seed = 1L)
  expect_identical(attr(RiboCrypt:::clustering_megabrowser(mat, 4), "km")$cluster, attr(a, "km")$cluster)
})

test_that("rc_with_seed restores an absent random seed", {
  callr_free <- function() {
    env <- globalenv()
    had <- exists(".Random.seed", envir = env, inherits = FALSE)
    old <- if (had) get(".Random.seed", envir = env)
    on.exit(if (had) assign(".Random.seed", old, envir = env))
    if (had) rm(".Random.seed", envir = env)
    x <- RiboCrypt:::rc_with_seed(3L, runif(1))
    list(x = x, restored_absent = !exists(".Random.seed", envir = env, inherits = FALSE))
  }
  r <- callr_free()
  expect_true(r$restored_absent)
  expect_identical(r$x, RiboCrypt:::rc_with_seed(3L, runif(1)))
})
