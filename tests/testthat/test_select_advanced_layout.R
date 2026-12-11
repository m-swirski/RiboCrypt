# Select page, Advanced layout (Håkon 2026-12-10): the Groups card takes the place of the Compare (A/B) card, the group
# sources ("Make groups") are a dropdown in its title shown only in Advanced, the library table sits directly below the
# map, the "Open in" actions stay; Basic mode is unchanged.

adv_ui <- function() as.character(observatory_selector_ui("obs", data.frame(name = "all_samples-Test"),
                                                          c(default_experiment_meta = "all_samples-Test")))
adv_pos <- function(ui, x) regexpr(x, ui, fixed = TRUE)[1]

# the html of the element that starts at `start` (balanced tags of the same name)
adv_element <- function(ui, start) {
  tag <- sub("^<([a-z]+).*", "\\1", substr(ui, start, start + 20))
  open <- gregexpr(paste0("<", tag, "[ >]"), ui)[[1]]; close <- gregexpr(paste0("</", tag, ">"), ui, fixed = TRUE)[[1]]
  ev <- rbind(data.frame(p = open[open >= start], d = 1L), data.frame(p = close[close > start], d = -1L))
  ev <- ev[order(ev$p), ]
  end <- ev$p[which(cumsum(ev$d) == 0L)[1]]
  substr(ui, start, end + nchar(tag) + 2L)
}

test_that("Advanced: the Groups card sits where the Compare card is, before the map, with the builder dropdown", {
  ui <- adv_ui()
  side <- adv_element(ui, adv_pos(ui, '<div class="rc-select-side"'))
  groups <- adv_element(side, adv_pos(side, '<div class="rc-select-adv-only rc-select-adv-groups"'))
  # side column order: Groups card (Advanced only), Compare card, Advanced toggle
  expect_lt(adv_pos(side, "rc-select-adv-groups"), adv_pos(side, 'class="rc-simple rc-card"'))
  expect_lt(adv_pos(side, 'class="rc-simple rc-card"'), adv_pos(side, "rc-select-more-toggle"))
  expect_lt(adv_pos(ui, "rc-select-side"), adv_pos(ui, "rc-select-main"))
  expect_match(groups, "the libraries every analysis page uses.", fixed = TRUE)
  for (id in c("obs-groups-add", "obs-groups-new_name", "obs-groups-list", "obs-groups-combine", "obs-subset_builder-level_coverage"))
    expect_gt(adv_pos(groups, sprintf('id="%s"', id)), 0, label = id)
  # the builder: one <details> in the title of the Groups card, every source input inside with its old id
  b <- adv_element(groups, adv_pos(groups, '<details class="rc-select-adv-builder"'))
  expect_match(b, 'id="obs-builder"', fixed = TRUE)
  expect_match(b, "<summary[^>]*rc-select-adv-builder-toggle")
  expect_match(b, "Make groups", fixed = TRUE)
  expect_match(b, "a template, a metadata filter, a Run list or heatmap clusters", fixed = TRUE)
  expect_lt(adv_pos(groups, "rc-select-adv-head"), adv_pos(groups, "<details"))
  expect_lt(adv_pos(groups, "<details"), adv_pos(groups, 'id="obs-groups-add"'))
  for (id in c("obs-presets", "obs-umap_embedding", "obs-umap_x", "obs-umap_y",
               paste0("obs-subset_builder-", c("source", "quick_tissue", "quick_cell_line", "quick_inhibitor", "filter_column",
                 "filter_values", "split", "classes", "min_libs", "use_metadata", "add_metadata", "metadata_preview", "recipe_link",
                 "paste", "use_paste", "upload", "cluster_status", "use_clusters", "download_json", "download_csv"))))
    expect_gt(adv_pos(b, sprintf('id="%s"', id)), 0, label = id)
  for (v in c("Templates", "Metadata", "Paste / upload", "Clusters", "Save", "Map"))
    expect_match(b, sprintf('data-value="%s"', v), fixed = TRUE)
  expect_false(grepl("<details[^>]*rc-select-adv-builder[^>]* open", b))     # closed at start
  # the builder exists once (no second copy below the map) and only inside an Advanced-only block
  expect_equal(lengths(regmatches(ui, gregexpr('class="rc-selection-sources', ui, fixed = TRUE))), 1L)
  expect_equal(lengths(regmatches(ui, gregexpr("rc-select-adv-builder\"", ui, fixed = TRUE))), 1L)
  ids <- regmatches(ui, gregexpr('id="obs-[^"]+"', ui))[[1]]
  expect_false(any(duplicated(ids)), info = paste(ids[duplicated(ids)], collapse = " "))
})

test_that("Advanced: the library table follows the map directly", {
  ui <- adv_ui()
  table <- adv_pos(ui, '<div class="rc-select-more-body rc-select-adv-only rc-select-adv-table"')
  expect_gt(table, adv_pos(ui, 'class="rc-select-main"'))
  body <- adv_element(ui, table)
  expect_match(body, 'id="obs-libraries_data_table"', fixed = TRUE)
  expect_false(grepl("rc-selection-sources", body, fixed = TRUE))         # no builder between map and table
  expect_match(body, 'id="obs-advanced_body"', fixed = TRUE)              # aria-controls of the toggle
})

test_that("kept in Advanced: restore notice and every Open-in action; Basic-only: status, Compare, one template", {
  ui <- adv_ui()
  card <- adv_element(ui, adv_pos(ui, '<div class="rc-simple rc-card"'))
  basic <- regmatches(card, gregexpr('<div[^>]*class="[^"]*rc-select-basic-only[^"]*"[^>]*>', card))[[1]]
  expect_length(basic, 3L)
  expect_true(any(grepl('id="obs-subset_builder-simple_status"', basic, fixed = TRUE)))
  expect_true(any(grepl("rc-simple-compare", basic, fixed = TRUE)))
  # the levels output (Open in Single locus, Meta-loci, Global, QC) and the restore notice are not Basic-only
  for (id in c("obs-subset_builder-levels", "obs-restore_notice")) {
    p <- adv_pos(card, sprintf('id="%s"', id)); expect_gt(p, 0, label = id)
    expect_false(grepl("rc-select-basic-only", sub(".*<div", "", substr(card, 1, p)), fixed = TRUE), label = id)
  }
  default <- adv_pos(card, 'id="obs-preset_default"')
  expect_match(substr(card, default - 60, default), "rc-select-basic-only", fixed = TRUE)
  css <- paste(readLines(system.file("js", "rc_select_simple.css", package = "RiboCrypt")), collapse = "\n")
  expect_match(css, ".rc-select-page.rc-adv-open .rc-select-basic-only { display: none !important; }", fixed = TRUE)
  expect_match(css, ".rc-select-page:not(.rc-adv-open) .rc-select-adv-only { display: none; }", fixed = TRUE)
  expect_match(css, ".rc-select-adv-builder-menu {", fixed = TRUE)
})

test_that("Basic mode: the Compare card keeps its content and order", {
  ui <- adv_ui()
  card <- adv_element(ui, adv_pos(ui, '<div class="rc-simple rc-card"'))
  ord <- vapply(c('id="obs-restore_notice"', 'id="obs-subset_builder-simple_status"', 'id="obs-subset_builder-simple_field"',
                  'id="obs-subset_builder-simple_a"', 'id="obs-subset_builder-simple_b"', 'id="obs-subset_builder-levels"',
                  'id="obs-preset_default"'), function(x) adv_pos(card, x), numeric(1))
  expect_true(all(ord > 0)); expect_false(is.unsorted(ord))
  # outside the Advanced-only blocks the side column holds only this card and the toggle
  side <- adv_element(ui, adv_pos(ui, '<div class="rc-select-side"'))
  groups <- adv_element(side, adv_pos(side, '<div class="rc-select-adv-only rc-select-adv-groups"'))
  rest <- sub(groups, "", side, fixed = TRUE)
  expect_false(grepl("rc-selection-groups|rc-select-adv-builder|obs-groups-", rest))
  expect_match(rest, 'aria-expanded="false"', fixed = TRUE)
})

test_that("builder dropdown helper and the groups card title slot", {
  d <- as.character(rc_selection_builder_dropdown("sb", builder_id = "b1"))
  expect_match(d, '^<details class="rc-select-adv-builder" id="b1">')
  expect_match(d, 'id="sb-source"', fixed = TRUE)
  expect_false(grepl('data-value="Templates"', d, fixed = TRUE))       # no template / map tab without their UI
  expect_false(grepl("rc-selection-groups", d, fixed = TRUE))
  expect_match(as.character(rc_selection_groups_card("sb", shiny::div(), tools = shiny::span(class = "x-tool"))),
               'rc-select-adv-title.*x-tool')
  expect_false(grepl("x-tool", as.character(rc_selection_groups_card("sb", shiny::div())), fixed = TRUE))
})

test_that("rc_select_simple.js: the builder closes with Advanced and opens for recipe links", {
  js <- paste(readLines(system.file("js", "rc_select_simple.js", package = "RiboCrypt")), collapse = "\n")
  expect_match(js, "if (!open) setBuilder(page, false);", fixed = TRUE)
  expect_match(js, 'trigger(d.open ? "shown" : "hidden")', fixed = TRUE)
  expect_match(js, "setBuilder(page, true)", fixed = TRUE)
  expect_match(js, "Escape", fixed = TRUE)
})

test_that("design pass: the Advanced toggle has one label per state and the map note is hidden in Advanced", {
  ui <- adv_ui()
  toggle <- adv_element(ui, adv_pos(ui, '<button type="button" class="rc-select-more-toggle"'))
  expect_match(toggle, '<span class="rc-select-more-closed">Advanced</span>', fixed = TRUE)
  expect_match(toggle, '<span class="rc-select-more-opened">Back to basic</span>', fixed = TRUE)
  css <- paste(readLines(system.file("js", "rc_select_simple.css", package = "RiboCrypt")), collapse = "\n")
  expect_match(css, ".rc-select-more-opened { display: none; }", fixed = TRUE)
  expect_match(css, ".rc-select-page.rc-adv-open .rc-select-more-opened { display: inline; }", fixed = TRUE)
  expect_match(css, ".rc-select-page.rc-adv-open .rc-select-note { display: none; }", fixed = TRUE)
})

test_that("Advanced: the simple card (Open in Single locus / Other views) moves into the Groups card (2026-12-11)", {
  card <- as.character(rc_selection_groups_card("sb", shiny::div(), open_slot = TRUE))
  expect_match(card, "rc-select-adv-open-slot", fixed = TRUE)
  expect_false(grepl("rc-select-adv-open-slot", as.character(rc_selection_groups_card("sb", shiny::div())), fixed = TRUE))
  ui <- as.character(observatory_selector_ui("sel", data.table::data.table(name = "all_samples-Homo_sapiens", samples = 1L),
                                             c(default_experiment_meta = "all_samples-Homo_sapiens")))
  # the slot sits in the Groups card, the simple card in its home before Advanced opens
  expect_lt(regexpr("rc-select-adv-open-slot", ui), regexpr("rc-select-simple-home", ui))
  expect_match(ui, "rc-select-simple-home\">\\s*<div class=\"rc-simple rc-card")
  js <- paste(readLines(system.file("js", "rc_select_simple.js", package = "RiboCrypt")), collapse = "\n")
  expect_match(js, "placeSimple(page, open);", fixed = TRUE)
  expect_match(js, "var target = open ? slot : home;", fixed = TRUE)
})
