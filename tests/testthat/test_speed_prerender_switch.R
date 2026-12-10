# Speed round 4: each deferred pre-render item can be switched off (options(RiboCrypt.prerender = c(ortholog = FALSE))).

test_that("named switches keep the default level and turn single items off", {
  lv <- RiboCrypt:::rc_prerender_check(c(ortholog = FALSE))
  expect_identical(as.character(lv), "default")
  expect_identical(attr(lv, "items"), c(translon_orthologs = FALSE))
  expect_false(RiboCrypt:::rc_prerender_on("translon_orthologs", lv))
  expect_true(RiboCrypt:::rc_prerender_on("census", lv))
  expect_true(RiboCrypt:::rc_prerender_on("translon_orthologs", "default"))  # default: everything on as before
})

test_that("a list with a level, character TRUE/FALSE and switches on items that are off by default", {
  lv <- RiboCrypt:::rc_prerender_check(list(level = "none", census = TRUE, qc = "FALSE"))
  expect_identical(as.character(lv), "none")
  expect_true(RiboCrypt:::rc_prerender_on("census", lv))
  expect_false(RiboCrypt:::rc_prerender_on("qc", lv))
  expect_false(RiboCrypt:::rc_prerender_on("gene_card", lv))
  lv2 <- RiboCrypt:::rc_prerender_check(c(qc_collection = TRUE))
  expect_true(RiboCrypt:::rc_prerender_on("qc_collection", lv2))
})

test_that("a switch wins over the item's older option", {
  withr::local_options(RiboCrypt.ortholog_prerender = TRUE, RiboCrypt.census_prerender = FALSE)
  lv <- RiboCrypt:::rc_prerender_check(c(ortholog = FALSE))
  expect_false(RiboCrypt:::rc_prerender_on("translon_orthologs", lv))
  expect_false(RiboCrypt:::rc_prerender_on("census", lv))  # no switch: the item option still applies
})

test_that("bad switches fail with the list of items", {
  expect_error(RiboCrypt:::rc_prerender_check(c(orthologz = FALSE)), "Unknown pre-render item")
  expect_error(RiboCrypt:::rc_prerender_check(list(census = "maybe")), "TRUE or FALSE")
  expect_error(RiboCrypt:::rc_prerender_check("defaults"), "must be one of")
  expect_identical(RiboCrypt:::rc_prerender_check(c(level = "all")), "all")
})

test_that("the option drives the running level and the init log line names the switches", {
  withr::local_options(RiboCrypt.prerender = c(ortholog = FALSE))
  msg <- capture_messages(RiboCrypt:::rc_init_log_start(getOption("RiboCrypt.prerender")))
  expect_match(paste(msg, collapse = ""), "translon_orthologs = FALSE", fixed = TRUE)
  expect_false(RiboCrypt:::rc_prerender_on("translon_orthologs"))
  expect_true(RiboCrypt:::rc_prerender_on("gene_card"))
  RiboCrypt:::rc_init_log_start("default", quiet = TRUE)
  expect_true(RiboCrypt:::rc_prerender_on("translon_orthologs"))
})
