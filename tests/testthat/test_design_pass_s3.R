# Design pass (2026-12-08): Meta-loci Advanced drawer, loading placeholders and collapsed help on the
# Meta-loci, Global / differential, Codon atlas and Stop / Start codon pages. Input ids must not change.

test_that("Meta-loci keeps locus set, anchor and window visible and the rest in the Advanced drawer", {
  ui <- metalocus_ui("metalocus")
  html <- as.character(ui)
  for (id in c("source", "motif", "window", "normalise", "heatmap_mode", "min_psites", "order_by",
               "download_libraries", "download_profiles", "download_peaks", "status", "groups_note", "loci_empty"))
    expect_match(html, sprintf('id="metalocus-%s"', id), fixed = TRUE)
  drawers <- htmltools::tagQuery(ui)$find("details.rc-advanced")$selectedTags()
  adv <- paste(vapply(drawers, as.character, ""), collapse = "")
  for (id in c("normalise", "heatmap_mode", "min_psites", "order_by")) expect_match(adv, sprintf('id="metalocus-%s"', id), fixed = TRUE)
  for (id in c("source", "motif", "window")) expect_false(grepl(sprintf('id="metalocus-%s"', id), adv, fixed = TRUE))
  expect_match(adv, "&quot;metalocus-min_psites&quot;:&quot;500&quot;", fixed = TRUE)  # defaults reopen the drawer for restored links
  expect_match(html, "Loading anchors...", fixed = TRUE)
})

test_that("atlas outputs show a loading line until the server renders them", {
  ca <- as.character(codon_atlas_ui("codon_atlas"))
  expect_match(ca, "Loading the genetic code grid", fixed = TRUE)
  expect_match(ca, ">Codon atlas<", fixed = TRUE)  # static title before the organism arrives
  sa <- as.character(stop_atlas_ui("stop_atlas"))
  expect_match(sa, "<details class=\"sa-estimator\">", fixed = TRUE)
  expect_match(sa, "How is this computed?", fixed = TRUE)
  ta <- as.character(tis_atlas_ui("tis_atlas"))
  expect_match(ta, "How is this computed?", fixed = TRUE)
  expect_match(ta, "not called start sites", fixed = TRUE)  # estimator text still on the page, collapsed
})

test_that("Global pause-score help sits in a collapsible block", {
  g <- global_ui("global")
  help <- htmltools::tagQuery(g)$find("details.rc-global-help")$selectedTags()
  expect_length(help, 1L)
  expect_match(as.character(help[[1]]), "58 to 148 nt upstream", fixed = TRUE)
})
