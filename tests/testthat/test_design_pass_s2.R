# Design pass (C_design_s2): empty states and page structure of QC, Data, Tutorial and Translons

test_that("QC Library: empty state before a Run, plots only once a Run is chosen, tidy action row", {
  html <- as.character(htmltools::renderTags(qc_explorer_ui("qc"))$html)
  expect_match(html, "Pick a library (Run) above", fixed = TRUE)
  expect_match(html, 'data-display-if="input.run &amp;&amp; input.run.length &gt; 0"', fixed = TRUE)
  expect_match(html, 'class="rc-qc-pick"', fixed = TRUE)
  for (id in c("run", "open_browser", "show_study", "open_codon_atlas", "lib_ends", "lib_ends_note", "study", "example_note"))
    expect_match(html, sprintf('id="qc-%s"', id), fixed = TRUE)
  # the three buttons share one action row
  row <- regmatches(html, regexpr('<div class="rc-actions">.*?</div>', html))
  expect_match(row, "qc-open_codon_atlas", fixed = TRUE)
})

test_that("Data pages: page title, card and no clipping of full tables", {
  for (ui in list(sample_info_ui("sample_info"), study_info_ui("study_info"), genomes_ui("genomes"))) {
    html <- as.character(htmltools::renderTags(ui)$html)
    expect_match(html, 'class="rc-page-title"', fixed = TRUE)
    expect_match(html, "rc-data-page", fixed = TRUE)
  }
  expect_match(as.character(rc_data_page_css()), "max-height: none", fixed = TRUE)
})

test_that("Tutorial text is static HTML (no server round trip); Showcase has a loading placeholder", {
  html <- as.character(htmltools::renderTags(tutorial_ui("tutorial", showcase = showcase_section_ui("showcase")))$html)
  expect_match(html, 'id="start-with-a-question"', fixed = TRUE)
  expect_match(html, "Loading the showcase cards", fixed = TRUE)
  expect_match(html, 'id="showcase-cards"', fixed = TRUE)
})

test_that("Translons toolbar keeps its ids and the checkbox row is aligned with Load", {
  html <- htmltools::renderTags(predicted_translons_ui("p", data.table::data.table(name = "exp")))
  expect_match(html$html, "Simplified columns", fixed = TRUE)
  expect_match(as.character(predicted_translons_css()), ".rc-translon-simplified { display: flex; align-items: center; min-height: 38px; }",
               fixed = TRUE)
})
