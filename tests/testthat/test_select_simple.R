# Simple Select page (2026-12-08): one card (status, Compare A vs B, primary "Open in Single locus", one template),
# every other control behind the "Advanced" toggle with unchanged ids.

simple_meta <- function() data.frame(
  Run = paste0("R", 1:10), BioProject = rep(c("P1", "P2"), 5),
  TISSUE = c(rep("kidney", 5), rep("liver", 3), "", NA), CELL_LINE = c(rep("HEK293", 4), rep("", 6)),
  INHIBITOR = "chx", stringsAsFactors = FALSE)

test_that("Compare fields: the harmonised columns that exist, in biologist words", {
  expect_equal(rc_simple_fields(names(simple_meta())), c(Tissue = "TISSUE", `Cell line` = "CELL_LINE", Inhibitor = "INHIBITOR"))
  expect_equal(rc_simple_fields(c("Run", "tissue", "inhibitors")), c(Tissue = "tissue", Inhibitor = "inhibitors"))
  expect_length(rc_simple_fields("Run"), 0)
})

test_that("Compare values: largest first, counts in the label, no empty annotation", {
  v <- rc_simple_values(simple_meta(), "TISSUE")
  expect_equal(unname(v), c("kidney", "liver"))
  expect_equal(names(v), c("kidney (5)", "liver (3)"))
  expect_length(rc_simple_values(simple_meta(), "nope"), 0)
  expect_length(rc_simple_values(simple_meta(), ""), 0)
  expect_length(rc_simple_values(data.frame(Run = "a", TISSUE = NA_character_), "TISSUE"), 0)
  big <- data.frame(Run = as.character(1:1200), TISSUE = "kidney")
  expect_equal(names(rc_simple_values(big, "TISSUE")), "kidney (1,200)")
})

test_that("Compare selection: at most two groups, A first, one group when only one value is set", {
  md <- simple_meta()
  x <- rc_simple_subset(md, "Homo sapiens", "TISSUE", "liver", "kidney")
  expect_s3_class(x, "rc_subset")
  expect_equal(x$order, c("liver", "kidney"))                  # the order the user chose, not by size
  expect_equal(rc_selgroups_names(rc_selgroups_from_subset(x)), c("liver", "kidney"))
  expect_equal(x$groups$liver, paste0("R", 6:8)); expect_length(x$groups$kidney, 5)
  expect_equal(x$label, "liver vs kidney"); expect_equal(x$source, "metadata")
  one <- rc_simple_subset(md, "Homo sapiens", "TISSUE", "kidney", "")
  expect_equal(names(one$groups), "kidney"); expect_equal(one$label, "kidney")
  expect_equal(names(rc_simple_subset(md, "Homo sapiens", "TISSUE", NULL, "liver")$groups), "liver")   # only B set
  expect_equal(names(rc_simple_subset(md, "Homo sapiens", "TISSUE", "kidney", "kidney")$groups), "kidney")
  expect_null(rc_simple_subset(md, "Homo sapiens", "TISSUE", "", ""))
  expect_null(rc_simple_subset(md, "Homo sapiens", "TISSUE", NULL, NULL))
  expect_null(rc_simple_subset(md, "Homo sapiens", "TISSUE", "brain", ""))
  expect_null(rc_simple_subset(md, "Homo sapiens", "nope", "kidney", ""))
  # the same libraries as the metadata filter of Advanced
  ref <- rc_subset_from_metadata(md, "Homo sapiens", list(TISSUE = c("kidney", "liver")), "TISSUE", 1L)
  expect_setequal(rc_subset_runs(x), rc_subset_runs(ref))
})

test_that("status line: all libraries, a highlight, named groups, many groups", {
  expect_equal(rc_simple_status(NULL, n_all = 6498L)[c("kind", "text")], list(kind = "all", text = "All 6,498 libraries"))
  expect_equal(rc_simple_status(NULL, 6498L, n_highlight = 1129L)$text, "1,129 libraries highlighted on the map")
  expect_equal(rc_simple_status(NULL, 10L, n_highlight = 1L)$text, "1 library highlighted on the map")
  g <- data.frame(name = c("kidney", "liver"), colour = c("#111111", "#222222"), libraries = c(5L, 3L))
  s <- rc_simple_status(g, 10L)
  expect_equal(s$kind, "groups"); expect_equal(s$text, "2 groups:"); expect_equal(s$groups$name, c("kidney", "liver"))
  expect_equal(rc_simple_status(g[1, ], 10L)$text, "1 group:")
  many <- data.frame(name = letters[1:8], colour = "#000000", libraries = 600L)
  m <- rc_simple_status(many, 6498L, n_union = 4821L)
  expect_null(m$groups); expect_equal(m$text, "8 groups, 4,821 libraries (edit in Advanced)")
})

test_that("the one default template: QC grade A when it selects libraries, else the first", {
  tab <- data.frame(id = c("cell_lines4", "tissues", "grade_a"), stringsAsFactors = FALSE)
  expect_equal(rc_presets_default_id(tab), "grade_a")
  expect_equal(rc_presets_default_id(tab[1:2, , drop = FALSE]), "cell_lines4")
  expect_null(rc_presets_default_id(NULL)); expect_null(rc_presets_default_id(tab[0, , drop = FALSE]))
  # every shipped species file and the generic set have it
  expect_true("grade_a" %in% rc_presets_generic()$id)
  for (f in list.files(system.file("presets", package = "RiboCrypt"), "\\.csv$", full.names = TRUE))
    expect_true("grade_a" %in% rc_presets_read(f)$id, info = basename(f))
  ns <- shiny::NS("sel")
  expect_match(as.character(observatory_presets_ui(ns, "default")), 'id="sel-preset_default"', fixed = TRUE)
  expect_false(grepl("sel-presets\"", as.character(observatory_presets_ui(ns, "default")), fixed = TRUE))
  expect_match(as.character(observatory_presets_ui(ns, "templates")), 'id="sel-presets"', fixed = TRUE)
  expect_match(as.character(observatory_presets_ui(ns, "notice")), 'id="sel-restore_notice"', fixed = TRUE)
})

test_that("Select page: simple card first, everything else behind Advanced with unchanged ids", {
  ui <- as.character(observatory_selector_ui("obs", data.frame(name = "all_samples-Test"), c(default_experiment_meta = "all_samples-Test")))
  pos <- function(x) regexpr(x, ui, fixed = TRUE)[1]
  for (id in c("obs-subset_builder-simple_status", "obs-subset_builder-simple_field", "obs-subset_builder-simple_a",
               "obs-subset_builder-simple_b", "obs-subset_builder-levels", "obs-preset_default", "obs-restore_notice"))
    expect_gt(pos(sprintf('id="%s"', id)), 0, label = id)
  # ids of the power-user controls are all still on the page ...
  old <- c("obs-dff", "obs-color_by", "obs-umap_embedding", "obs-umap_x", "obs-umap_y", "obs-umap_view", "obs-presets",
           "obs-libraries_data_table", "obs-groups-add", "obs-groups-new_name", "obs-groups-list", "obs-groups-combine",
           paste0("obs-subset_builder-", c("source", "quick_tissue", "quick_cell_line", "quick_inhibitor", "filter_column", "filter_values",
             "split", "classes", "min_libs", "use_metadata", "add_metadata", "metadata_preview", "recipe_link", "paste", "use_paste",
             "upload", "cluster_status", "use_clusters", "download_json", "download_csv", "level_coverage")))
  for (id in old) expect_gt(pos(sprintf('id="%s"', id)), 0, label = id)
  ids <- regmatches(ui, gregexpr('id="obs-[^"]+"', ui))[[1]]
  expect_false(any(duplicated(ids)), info = paste(ids[duplicated(ids)], collapse = " "))
  # ... and sit inside the blocks that are hidden until Advanced is pressed (2026-12-10: the Groups card with the
  # "Make groups" dropdown before the Compare card, the library table after the map; test_select_advanced_layout.R)
  toggle <- pos('class="rc-select-more-toggle"')
  expect_gt(toggle, pos('id="obs-subset_builder-levels"'))
  adv <- gregexpr('class="[^"]*rc-select-adv-only', ui)[[1]]
  expect_length(adv, 2L)
  groups_end <- pos('class="rc-simple rc-card"')
  in_adv <- function(p) (p > adv[1] && p < groups_end) || p > adv[2]
  for (id in setdiff(old, c("obs-dff", "obs-color_by", "obs-umap_view")))
    expect_true(in_adv(pos(sprintf('id="%s"', id))), label = id)
  expect_match(ui, 'aria-expanded="false"', fixed = TRUE)
  expect_lt(pos("rc-select-side"), pos("rc-select-main"))      # the action card comes before the map (phones: on top)
  # tab values the server and old links use
  for (v in c("Metadata", "Clusters", "Paste / upload", "Save")) expect_match(ui, sprintf('data-value="%s"', v), fixed = TRUE)
  css <- readLines(system.file("js", "rc_select_simple.css", package = "RiboCrypt"))
  expect_true(any(grepl(".rc-select-page:not(.rc-adv-open) .rc-select-adv-only { display: none; }", css, fixed = TRUE)))
  expect_true(any(grepl(":not(.rc-adv-open) .rc-umap-toolbar > button", css, fixed = TRUE)))
})

test_that("Advanced opens by itself for recipe links (their filter lives there)", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  js <- system.file("js", "rc_select_simple.js", package = "RiboCrypt")
  code <- sprintf("global.window = {}; const m = require(%s); const r = [m.opensAdvanced('#Observatory?explorer_recipe=abc', ''), m.opensAdvanced('#Observatory', ''), m.opensAdvanced('', '?select_advanced=1'), m.opensAdvanced('', '?select_advanced=10'), m.opensAdvanced(null, undefined)]; console.log(r.join(','));",
                  jsonlite::toJSON(js, auto_unbox = TRUE))
  out <- system2(node, c("-e", shQuote(code)), stdout = TRUE, stderr = TRUE)
  expect_equal(out[length(out)], "true,false,true,false,false")
})

test_that("builder server: Compare makes one or two groups, clears only its own groups, level buttons keep their ids", {
  md <- data.table::as.data.table(simple_meta())
  shiny::testServer(function(id = "sel") shiny::moduleServer(id, function(input, output, session) {
    libs <- shiny::reactive(md)
    groups <- rc_selgroups_server("groups", known_runs = shiny::reactive(md$Run), organism = shiny::reactive("Homo sapiens"), metadata = libs)
    b <- rc_subset_builder_server("sb", libs, organism = shiny::reactive("Homo sapiens"), groups = groups)
    session$userData$b <- b; session$userData$groups <- groups
  }), {
    b <- session$userData$b; groups <- session$userData$groups
    session$setInputs(`sb-simple_field` = "TISSUE", `sb-simple_a` = "", `sb-simple_b` = "")
    expect_null(b$subset())
    session$setInputs(`sb-simple_a` = "kidney")
    expect_equal(names(b$subset()$groups), "kidney"); expect_length(rc_subset_runs(b$subset()), 5)
    session$setInputs(`sb-simple_b` = "liver")
    expect_equal(rc_selgroups_names(groups$state()), c("kidney", "liver"))
    expect_length(b$subset()$groups, 2)
    session$setInputs(`sb-simple_a` = "liver", `sb-simple_b` = "kidney")
    expect_equal(rc_selgroups_names(groups$state()), c("liver", "kidney"))   # Group A is the first group
    session$setInputs(`sb-simple_a` = "kidney", `sb-simple_b` = "liver")
    html <- as.character(output[["sb-simple_status"]]$html)
    expect_match(html, "2 groups:", fixed = TRUE); expect_match(html, "Use all libraries", fixed = TRUE); expect_match(html, "sb-clear", fixed = TRUE)
    lev <- as.character(output[["sb-levels"]]$html)
    for (id in c("level_single", "level_meta", "level_global", "level_qc")) expect_match(lev, paste0("sb-", id, "\""), fixed = TRUE)
    expect_match(lev, "Open in Single locus", fixed = TRUE); expect_match(lev, "btn-primary rc-level-primary", fixed = TRUE)
    session$setInputs(`sb-level_single` = 1)
    expect_equal(b$level()$level, "single_locus")
    # emptying both pickers removes the groups the pickers made ...
    session$setInputs(`sb-simple_a` = "", `sb-simple_b` = "")
    expect_null(b$subset())
    expect_match(as.character(output[["sb-simple_status"]]$html), "All 10 libraries", fixed = TRUE)
    # ... but never groups made elsewhere (template, lasso, link)
    groups$add(c("R1", "R9"), "mine")
    session$setInputs(`sb-simple_a` = "kidney"); session$setInputs(`sb-simple_a` = "")
    expect_null(b$subset())
    groups$add(c("R1", "R9"), "mine"); session$flushReact()
    session$setInputs(`sb-simple_b` = "")
    expect_equal(rc_selgroups_names(groups$state()), "mine")
    session$setInputs(`sb-clear` = 1)
    expect_null(b$subset())
  })
})
