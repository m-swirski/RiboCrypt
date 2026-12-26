# Nightly QA fix (fix/qa-dots-20261226)

test_that("QC Collection link carries the active subset only with Active subset (QA 2026-12-24)", {
  s <- rc_subset(list(breast = c("SRR1", "SRR2", "SRR3")), "Homo sapiens", label = "Tissue: breast")
  state <- list(subset = shiny::reactiveVal(s), request = shiny::reactiveVal(NULL), views = list())
  sub_in <- list(`qc-tabs` = "collection", `qc-scope` = "subset")
  v <- shiny::isolate(rc_level_current_views(sub_in, state)$qc())
  expect_true(is_rc_subset(v$subset))
  expect_setequal(rc_subset_runs(v$subset), c("SRR1", "SRR2", "SRR3"))
  expect_identical(rc_view_request_setting(v, "qc_scope"), "subset")
  url <- app_share_link_url(v, collection = "all_samples-Homo_sapiens", explicit_scope = TRUE)
  expect_match(url, "[?&]subset=")
  expect_false(grepl("scope=all", url, fixed = TRUE))
  back <- app_share_link_parse(url, known_runs = c("SRR1", "SRR2", "SRR3", "SRR4"))$request
  expect_setequal(rc_subset_runs(back$subset), c("SRR1", "SRR2", "SRR3"))
  expect_identical(back$level, "qc")
  # All in collection: no subset, the link says scope=all as before
  all_in <- list(`qc-tabs` = "collection", `qc-scope` = "all")
  v_all <- shiny::isolate(rc_level_current_views(all_in, state)$qc())
  expect_null(v_all$subset)
  expect_match(app_share_link_url(v_all, collection = "all_samples-Homo_sapiens", explicit_scope = TRUE), "scope=all", fixed = TRUE)
  # Active subset without an active subset: nothing to carry
  state0 <- list(subset = shiny::reactiveVal(NULL), request = shiny::reactiveVal(NULL), views = list())
  expect_null(shiny::isolate(rc_level_current_views(sub_in, state0)$qc())$subset)
})
