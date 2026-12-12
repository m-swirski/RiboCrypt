test_that("named selections become disjoint groups, smallest selection wins", {
  sel <- list(`All merged` = paste0("SRR", 1:6), kidney = c("SRR1", "SRR2"), liver = c("SRR2", "SRR3", "SRR4"))
  s <- rc_subset_from_selections(sel, "Homo sapiens")
  expect_identical(rc_subset_group_names(s), names(sel))
  expect_identical(s$groups$kidney, c("SRR1", "SRR2"))
  expect_identical(s$groups$liver, c("SRR3", "SRR4"))
  expect_identical(s$groups$`All merged`, c("SRR5", "SRR6"))
  expect_error(rc_subset_from_selections(list(a = character()), "Homo sapiens"))
})

test_that("observatory snapshot gives named selections", {
  snap <- list(index = c("1", "2"), labels = list(`1` = "All merged", `2` = ""),
               plot_selections = list(`1` = c("a", "b"), `2` = "a"), data_table_selections = list(`1` = c("a", "b")))
  expect_identical(observatory_named_selections(snap), list(`All merged` = c("a", "b"), `Selection 2` = "a"))
})

test_that("cluster assignments, display order and restriction", {
  s <- rc_subset_from_clusters(c("r1", "r2", "r3", "r4"), c(2, 1, 10, 1), "Homo sapiens")
  expect_identical(rc_subset_group_names(s), c("Cluster 1", "Cluster 2", "Cluster 10"))
  expect_identical(as.character(rc_subset_table(s)$group), c("Cluster 1", "Cluster 1", "Cluster 2", "Cluster 10"))
  r <- rc_subset_restrict(s, c("r1", "r2", "r4"))
  expect_identical(rc_subset_group_names(r), c("Cluster 1", "Cluster 2"))
  expect_identical(rc_subset_restrict(s, rc_subset_runs(s)), s)
  expect_null(rc_subset_restrict(s, "x"))
  expect_null(rc_subset_restrict(NULL, "x"))
  all <- rc_subset_or_all(NULL, c("r1", "r2"), "Homo sapiens")
  expect_identical(all$groups, list(All = c("r1", "r2")))
  expect_identical(all$source, "all")
})

test_that("JSON keeps the display order; summary counts studies", {
  s <- rc_subset(list(stress = "SRR3", control = c("SRR1", "SRR2")), "Homo sapiens")
  expect_identical(rc_subset_group_names(s), c("stress", "control"))
  back <- rc_subset_from_json(rc_subset_to_json(s))
  expect_identical(rc_subset_group_names(back), c("stress", "control"))
  expect_identical(back$hash, s$hash)
  expect_error(rc_subset_from_json('{"a": 1}'), "Not a RiboCrypt subset")
  meta <- data.frame(Run = c("SRR1", "SRR2", "SRR3"), BioProject = c("P1", "P2", "P1"))
  sm <- rc_subset_summary(s, meta)
  expect_identical(sm$group, c("stress", "control"))
  expect_identical(sm$studies, c(1L, 2L))
  expect_match(sm$warning[1], "Single study")
  expect_identical(sm$warning[2], "")
})

test_that("uploaded files: run lists and saved JSON", {
  dir <- withr::local_tempdir()
  txt <- file.path(dir, "my.csv"); writeLines(c("Run\tgroup", "SRR1\tA", "SRR2\tB", "SRR9\tB"), txt)
  s <- rc_subset_from_upload(txt, "my.csv", "Homo sapiens", c("SRR1", "SRR2"))
  expect_identical(s$groups, list(A = "SRR1", B = "SRR2"))
  expect_identical(attr(s, "unknown"), "SRR9")
  js <- file.path(dir, "s.json"); writeLines(rc_subset_to_json(s), js)
  expect_identical(rc_subset_from_upload(js, "s.json", "Homo sapiens", "SRR2")$groups, list(B = "SRR2"))
})

test_that("metadata recipe: no split, inhibitor priority only on inhibitor columns, min size", {
  r <- rc_subset_metadata_recipe("TISSUE", c("kidney"), "none", "fig2_priority", NA)
  expect_null(r$split); expect_identical(r$filters, list(TISSUE = "kidney")); expect_identical(r$min_libs, 1L)
  expect_identical(rc_subset_metadata_recipe("", NULL, "CELL_LINE", "fig2_priority", 3)$classes, "raw")
  expect_identical(rc_subset_metadata_recipe("", NULL, "INHIBITOR", "fig2_priority", 3)$classes, "fig2_priority")
  expect_identical(rc_subset_metadata_columns(c("Run", "spots", "zzz", "TISSUE", "INHIBITOR")), c("INHIBITOR", "TISSUE", "zzz"))
  meta <- data.frame(Run = paste0("r", 1:7), CELL_LINE = c("A", "A", "A", "B", "B", "C", "A"))
  s <- rc_subset_from_metadata(meta, "Homo sapiens", split = "CELL_LINE", min_libs = 2)
  expect_identical(rc_subset_group_names(s), c("A", "B", "Other"))
})

test_that("Fig. 2D control / stress / mTOR classes", {
  meta <- data.frame(Run = paste0("r", 1:9),
    BioProject = c("P1", "P1", "P1", "P1", "P1", "P2", "P1", "P1", "P1"),
    CONDITION = c("WT", "tunicamycin", "torin1", "arsenite", "UV", "control", "control", "thapsigargin", "isrib_tg"),
    INHIBITOR = c("chx", "chx", "chx", "chx", "chx", "chx", "harr", "chx", "chx"),
    FRACTION = c("", "", "", "", "", "", "", "mito", ""), sample_title = "")
  cls <- explorer_stress_classes(meta)
  expect_identical(as.character(cls), c("Control", "Stress", "mTOR inhibition", "Stress", NA, NA, NA, NA, NA))
  s <- rc_subset_from_metadata(meta, "Homo sapiens", classes = "fig2d_stress")
  expect_identical(rc_subset_group_names(s), c("Control", "Stress", "mTOR inhibition"))
  expect_identical(s$groups$Stress, c("r2", "r4"))
})

test_that("a subset sent from a level replaces the active one with a 2 s notification", {
  s <- rc_subset(list(A = c("SRR1", "SRR2"), B = "SRR3"), "Homo sapiens", label = "AB")
  expect_identical(rc_subset_replaced_text(s), "Subset replaced: AB (3 libraries, 2 groups)")
  libs <- data.table::data.table(Run = paste0("SRR", 1:4))
  shown <- list()
  testthat::local_mocked_bindings(
    showNotification = function(ui, ..., duration = NULL, type = NULL) { shown[[length(shown) + 1L]] <<- list(ui, duration); NULL },
    .package = "shiny")
  inp <- shiny::reactiveVal(NULL)
  shiny::testServer(rc_subset_builder_server,
    args = list(libraries_df = shiny::reactive(libs), organism = shiny::reactive("Homo sapiens"), subset_in = inp), {
      inp(s); session$flushReact()
      expect_identical(shown[[1]][[1]], "Subset replaced: AB (3 libraries, 2 groups)")
      expect_identical(shown[[1]][[2]], 2)
    })
})

test_that("QA2-05/06: Run list import reports left-out Runs, empty groups and conflicts, before and after applying", {
  known <- c("SRR14421803", "SRR14421804")
  x <- rc_subset_from_text("SRR14421803\tControl\nSRR000000000\tMissing", "Homo sapiens", known_runs = known)
  r <- rc_subset_import_report(x)
  expect_identical(r[1], "Imported 1 of 2 listed Runs into 1 group.")
  expect_true(any(grepl("Not in this collection (left out): SRR000000000.", r, fixed = TRUE)))
  expect_true(any(grepl("Not created (no imported Run): group 'Missing'.", r, fixed = TRUE)))
  y <- rc_subset_from_text("SRR14421803,A\nSRR14421803,B\nSRR14421804,B", "Homo sapiens", known_runs = known)
  expect_identical(y$groups, list(A = "SRR14421803", B = "SRR14421804"))      # policy: the first group listed wins
  expect_true(any(grepl("Listed in two groups, kept in the first: SRR14421803 in 'A' (not 'B').", rc_subset_import_report(y), fixed = TRUE)))
  expect_identical(rc_subset_import_report(rc_subset_from_text("SRR14421803,A\nSRR14421804,B", "Homo sapiens", known_runs = known)),
                   character())
  libs <- data.table::data.table(Run = known)
  testthat::local_mocked_bindings(showNotification = function(...) NULL, .package = "shiny")
  shiny::testServer(rc_subset_builder_server,
    args = list(libraries_df = shiny::reactive(libs), organism = shiny::reactive("Homo sapiens")), {
      session$setInputs(paste = "SRR14421803,A\nSRR14421803,B\nSRR14421804,B", label = "")
      session$elapse(600)
      before <- as.character(output$import_report$html)
      expect_match(before, "Will import 2 of 2 listed Runs", fixed = TRUE)          # visible before applying
      expect_match(before, "kept in the first: SRR14421803 in", fixed = TRUE)
      session$setInputs(use_paste = 1); session$elapse(600)
      after <- as.character(output$import_report$html)
      expect_match(after, "Imported 2 of 2 listed Runs", fixed = TRUE)              # stays after applying
      expect_identical(rc_subset_group_names(session$getReturned()$subset()), c("A", "B"))
    })
})

test_that("QA3-04: an edit hides the old Run list preview at once and a quick click applies the edited text", {
  known <- c("SRR14421803", "SRR14421804")
  libs <- data.table::data.table(Run = known)
  shown <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) { shown <<- c(shown, paste(ui)); NULL }, .package = "shiny")
  shiny::testServer(rc_subset_builder_server,
    args = list(libraries_df = shiny::reactive(libs), organism = shiny::reactive("Homo sapiens")), {
      old <- "SRR14421803,A\nSRR000000000,A"
      session$setInputs(paste = old, label = ""); session$elapse(600)
      expect_match(as.character(output$import_report$html), "SRR000000000", fixed = TRUE)
      # edited text arrives: the old preview is gone before the 500 ms debounce has produced a new one
      session$setInputs(paste = "SRR14421804,B")
      expect_false(grepl("SRR000000000", paste(as.character(output$import_report$html), collapse = ""), fixed = TRUE))
      # quick click: the textarea value on the server is still the old text, the click carries the edited one
      session$setInputs(paste = old)
      session$setInputs(use_paste = list(text = "SRR14421803,clean\nSRR14421804,clean", n = 1))
      expect_identical(rc_subset_group_names(session$getReturned()$subset()), "clean")
      expect_false(any(grepl("SRR000000000", shown, fixed = TRUE)))
      session$setInputs(paste = "SRR14421803,clean\nSRR14421804,clean"); session$elapse(600)   # the text arrives late
      expect_false(grepl("SRR000000000", paste(as.character(output$import_report$html), collapse = ""), fixed = TRUE))
    })
  expect_identical(rc_paste_submitted_text(list(text = "a", n = 1), "b"), "a")
  expect_identical(rc_paste_submitted_text(1, "b"), "b")
  b <- gsub("&#39;", "'", as.character(rc_paste_apply_button(shiny::NS("x"), "Use")), fixed = TRUE)
  expect_match(b, "Shiny.setInputValue('x-use_paste', {text: a ? a.value", fixed = TRUE)
  expect_match(b, "getElementById('x-import_report'); if (r) r.innerHTML = ''", fixed = TRUE)
})
