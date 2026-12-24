test_that("collection read key and cache ignore the order of the columns, never the set", {
  path <- tempfile(fileext = ".fst"); on.exit(unlink(path))
  fst::write_fst(data.frame(a = 1:3, b = 4:6, c = 7:9), path)
  expect_identical(collection_read_key(path, NULL, c("a", "b")), collection_read_key(path, NULL, c("b", "a")))
  expect_false(identical(collection_read_key(path, NULL, c("a", "b")), collection_read_key(path, NULL, c("a", "c"))))
  t1 <- collection_read_in_order(data.table::data.table(a = 1:2, b = 3:4, c = 5:6), c("c", "a", "b"))
  expect_identical(names(t1), c("c", "a", "b"))
  expect_identical(t1$a, 1:2)
  stored <- data.table::data.table(a = 1:2, b = 3:4)
  expect_identical(collection_read_in_order(stored, c("b", "a")), data.table::data.table(b = 3:4, a = 1:2))
  expect_identical(names(stored), c("a", "b"))  # stored table untouched
})

test_that("client-only inputs are not part of the controller cache key, controller inputs are", {
  input <- list(tx = "x", kmer = 1, mb_zoom_rows = c(1, 2), mb_click = 3, visible_groups = "g",
                selectedRegion = "r", selectedRegion_copy = "r", dynamic_client_mode = "raw", heatmap_color = "red", dynamic_view = "v")
  input$"plotly_afterplot-mb_top" <- "x"; input$"plotly_relayout-mb_mid" <- "y"; input$rc_async_cancel <- 1; input$enrichment_metadata <- "m"
  input <- do.call(shiny::reactiveValues, input)
  a <- shiny::isolate(input_to_list(input))
  expect_false(any(c("mb_zoom_rows", "mb_click", "visible_groups", "selectedRegion", "selectedRegion_copy", "dynamic_client_mode",
                  "plotly_afterplot-mb_top", "plotly_relayout-mb_mid", "rc_async_cancel", "enrichment_metadata") %in% names(a)))
  expect_true(all(c("tx", "kmer", "heatmap_color", "dynamic_view") %in% names(a)))
})

test_that("megabrowser pass-through helpers", {
  expect_true(megabrowser_table_passthrough(NULL, list()))
  expect_false(megabrowser_table_passthrough(NULL, list(rank_by = "x")))
  expect_false(megabrowser_table_passthrough(list(), list()))
  expect_true(megabrowser_display_passthrough(list(), "", character(), FALSE, FALSE))
  expect_false(megabrowser_display_passthrough(list(fc = TRUE), "", character(), FALSE, FALSE))
  expect_false(megabrowser_display_passthrough(list(), "g", character(), FALSE, FALSE))
  expect_false(megabrowser_display_passthrough(list(), "", "g", FALSE, FALSE))
  expect_false(megabrowser_display_passthrough(list(), "", character(), TRUE, FALSE))
})
