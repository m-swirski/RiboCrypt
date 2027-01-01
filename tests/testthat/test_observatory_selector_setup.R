test_observatory_url_startup <- function(active, ids = c("1", "2")) {
  fixture <- make_observatory_selector_fixture()
  state <- list(exp = "exp-a", color_by = c("tissue", "cell_line"),
    selections = list(index = c("1", "2"), active_selection_id = active,
      plot_selections = list("1" = "SRR1", "2" = "SRR3"),
      data_table_selections = list("1" = "SRR1", "2" = "SRR3"),
      labels = list("1" = "First group", "2" = "Saved group")))
  state$selections$index <- ids
  for (field in c("plot_selections", "data_table_selections", "labels")) {
    state$selections[[field]] <- state$selections[[field]][ids]
  }
  local_mocked_bindings(
    allsamples_observer_controller = function(...) NULL,
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(get_libraries_data = function(...) libraries_df,
           get_umap_data = function(...) data.table::copy(fixture$umap_df))
    }, .package = "RiboCrypt"
  )
  shiny::testServer(observatory_selector_harness_server,
    args = list(all_exp = fixture$all_exp, experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df, initial_url_state = state), {
      session$setInputs(`selector-dff` = "exp-a", `selector-go` = 0,
                        `selector-color_by` = "tissue")
      session$flushReact()
      session$setInputs(`selector-color_by` = c("tissue", "cell_line"))
      session$flushReact()
      snapshot <- selected_libraries_snapshot()
      expect_equal(snapshot$active_selection_id, active)
      expect_equal(snapshot$labels, state$selections$labels)
      expect_equal(snapshot$plot_selections, state$selections$plot_selections)
      expect_equal(snapshot$data_table_selections, state$selections$data_table_selections)
    })
}

make_observatory_selector_fixture <- function() {
  all_exp <- data.frame(
    name = c("exp-a", "exp-b"),
    stringsAsFactors = FALSE
  )

  libraries_df <- data.table::data.table(
    Run = c("SRR1", "SRR2", "SRR3", "SRR4", "SRR5"),
    LIBRARYTYPE = c("RFP", "RFP", "RFP", "RFP", "RFP"),
    TISSUE = c("Cervix", "Cervix", "Lung", "Cervix", "Cervix"),
    CELL_LINE = c("HeLa", "HeLa", "A549", "SiHa", "HeLa"),
    BioProject = c("PRJ1", "PRJ1", "PRJ2", "PRJ3", "PRJ4"),
    author = c("Auth1", "Auth1", "Auth2", "Auth3", "Auth4"),
    inhibitors = c("none", "none", "drug", "none", "drug"),
    tissues_cell_lines = c(
      "Cervix | HeLa",
      "Cervix | HeLa",
      "Lung | A549",
      "Cervix | SiHa",
      "Cervix | HeLa"
    )
  )

  umap_df <- data.table::copy(libraries_df)[, `:=`(
    sample = Run,
    color_column = TISSUE,
    `UMAP 1` = c(0, 1, 2, 3, 4),
    `UMAP 2` = c(4, 3, 2, 1, 0)
  )]
  data.table::setattr(umap_df, "color.by", "tissue")

  experiment_df <- ORFik::ORFik.template.experiment()[9:10, ]

  list(
    all_exp = all_exp,
    libraries_df = libraries_df,
    umap_df = umap_df,
    experiment_df = experiment_df,
    browser_options = c(default_experiment_meta = "exp-a")
  )
}

observatory_selector_harness_server <- function(
  id,
  all_exp,
  experiment_df,
  libraries_df,
  browser_options = c(),
  initial_url_state = NULL
) {
  shiny::moduleServer(id, function(input, output, session) {
    observatory_url_state <- shiny::reactiveVal(initial_url_state)
    selections <- RiboCrypt:::observatory_selector_server(
      "selector",
      all_exp,
      shiny::reactive(experiment_df),
      libraries_df,
      experiments = NULL,
      org = shiny::reactive(NULL),
      rv = shiny::reactiveValues(),
      browser_options = browser_options,
      observatory_url_state = observatory_url_state
    )

    selected_libraries <- selections$selected_libraries
    selected_libraries_snapshot <- selections$selected_libraries_snapshot
    selected_experiment <- selections$selected_experiment
    color_by <- selections$color_by
    active_selection_id <- selections$active_selection_id
  })
}

test_that("URL groups survive delayed selector input acknowledgements", {
  test_observatory_url_startup("1")
  test_observatory_url_startup("2")
  test_observatory_url_startup("2", "2")
})

test_that("observatory_ui is the selector only (no Browse sub-page)", {
  ui <- RiboCrypt:::observatory_ui(
    "observatory",
    data.frame(name = "exp-a", stringsAsFactors = FALSE),
    c(
      default_experiment_meta = "exp-a",
      default_frame_type = "area",
      default_kmer = "1"
    )
  )

  html <- as.character(ui)
  expect_match(html, "Observatory")
  expect_no_match(html, "observatory_view", fixed = TRUE)
  expect_no_match(html, "browser_obs", fixed = TRUE)
  expect_no_match(html, ">Browse<", fixed = TRUE)
  expect_match(html, 'data-value="Observatory"', fixed = TRUE)
  expect_match(html, "observatory-dt-top")
  expect_match(html, "observatory-dt-actions")
  expect_match(html, "display: flex")
})

test_that("observatory UMAP JS attaches robust double-click reset handlers", {
  render_code <- RiboCrypt:::fetchJS("umap_plot_extension.js")

  expect_match(render_code, "plotly_doubleclick")
  expect_match(render_code, "plotly_deselect")
  expect_match(render_code, "addEventListener\\(\"dblclick\"")
  expect_match(render_code, "querySelectorAll")
  expect_match(render_code, "__rcUmapDblclickBound")
  expect_match(render_code, "preventDefault")
  expect_match(render_code, "stopImmediatePropagation")
  expect_match(render_code, "sendSelection\\(\\[\\]\\)")
  expect_match(render_code, "selectedpoints\"\\] = null")
})

test_that("observatory UMAP JS suppresses programmatic Plotly selection feedback", {
  render_code <- RiboCrypt:::fetchJS("umap_plot_extension.js")

  expect_match(render_code, "suppressSelectionEvents")
  expect_match(render_code, "runProgrammaticSelectionSync")
  expect_match(render_code, "if \\(suppressSelectionEvents > 0\\) return;")
  expect_match(render_code, "requestAnimationFrame")
  expect_match(render_code, "runProgrammaticSelectionSync\\(\\(\\) => Plotly\\.react")
})

test_that("observatory UMAP JS matches run ids exactly and targets live widget", {
  render_code <- RiboCrypt:::fetchJS("umap_plot_extension.js")

  expect_match(render_code, "runIdFromText")
  expect_match(render_code, "selectedRunSetFromMessage")
  expect_match(render_code, "selectedRuns.has\\(run\\)")
  expect_match(render_code, "__ribocryptUmapSelectionRegistry")
  expect_match(render_code, "message.target")
  expect_false(grepl("runId_counter", render_code, fixed = TRUE))
  expect_false(grepl("includes(selected", render_code, fixed = TRUE))
})

test_that("observatory UMAP plot reuses built plotly template", {
  fixture <- make_observatory_selector_fixture()
  template <- RiboCrypt:::observatoryUmapPlotlyTemplate()
  dt <- data.table::copy(fixture$umap_df)
  dt <- dt[c(3L, 1L, 2L, 5L, 4L)]
  dt[, color_column := BioProject]

  testthat::local_mocked_bindings(
    plotly_build = function(...) stop("plotly_build should not be called"),
    .package = "plotly"
  )

  p <- RiboCrypt:::umap_plot(dt, color.by = "BioProject", template = template)

  expect_s3_class(p, "plotly")
  # one data trace with every point, then one empty legend entry per group
  expect_equal(length(p$x$data), data.table::uniqueN(dt$BioProject) + 1L)
  expect_equal(length(p$x$data[[1]]$x), nrow(dt))
  expect_equal(
    vapply(p$x$data[-1], `[[`, character(1), "name"),
    sort(unique(dt$BioProject))
  )
  expect_equal(tabulate(p$x$layout$meta$rcPointGroup + 1L), c(2L, 1L, 1L, 1L))
  expect_equal(p$x$data[[2]]$marker$color, RiboCrypt:::umap_plot_palette(4L)[[1]])
  expect_equal(template$x$layout$legend$title$text, "")
  expect_equal(length(template$x$data[[1]]$x), 1L)
})

test_that("observatory selector harness initializes URL-backed selection state", {
  fixture <- make_observatory_selector_fixture()
  initial_state <- list(
    exp = "exp-a",
    color_by = c("tissue", "cell_line"),
    selections = list(
      index = c("1", "2", "3"),
      plot_selections = list(
        "1" = c("SRR1", "SRR2"),
        "2" = c("SRR3"),
        "3" = c("SRR4", "SRR5")
      ),
      data_table_selections = list(
        "1" = c("SRR1"),
        "2" = c("SRR3"),
        "3" = c("SRR4")
      ),
      labels = list(
        "1" = "brain",
        "2" = "heart",
        "3" = "tumor"
      ),
      active_selection_id = "3"
    )
  )

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options,
      initial_url_state = initial_state
    ),
    {
      session$setInputs(
        `selector-dff` = "exp-a",
        `selector-color_by` = c("tissue", "cell_line")
      )
      session$flushReact()

      expect_equal(selected_experiment(), "exp-a")
      expect_equal(color_by(), c("tissue", "cell_line"))
      expect_equal(active_selection_id(), "3")
      expect_equal(selected_libraries$index(), c("1", "2", "3"))
      expect_equal(selected_libraries$labels()[["1"]], "brain")
      expect_equal(selected_libraries$plot_selections()[["2"]], "SRR3")
      expect_equal(selected_libraries$data_table_selections()[["2"]], "SRR3")
      expect_equal(selected_libraries$plot_selections()[["3"]], c("SRR4", "SRR5"))
      expect_equal(selected_libraries$data_table_selections()[["3"]], "SRR4")
    }
  )
})

test_that("observatory selection snapshot overlays the live active selection", {
  stored_plot <- list(
    "1" = c("SRR1", "SRR2"),
    "2" = c("SRR1", "SRR2", "SRR3", "SRR4")
  )
  stored_data <- list(
    "1" = c("SRR1", "SRR2"),
    "2" = c("SRR1", "SRR2", "SRR3", "SRR4")
  )

  snapshot <- RiboCrypt:::observatory_selection_snapshot(
    index = c("1", "2"),
    plot_selections = stored_plot,
    data_table_selections = stored_data,
    labels = list("1" = "old subset", "2" = "All merged"),
    active_selection_id = "2",
    active_plot_selection = c("SRR3", "SRR4"),
    active_data_table_selection = "SRR4"
  )

  expect_equal(snapshot$plot_selections[["1"]], stored_plot[["1"]])
  expect_equal(snapshot$data_table_selections[["1"]], stored_data[["1"]])
  expect_equal(snapshot$plot_selections[["2"]], c("SRR3", "SRR4"))
  expect_equal(snapshot$data_table_selections[["2"]], "SRR4")
  expect_equal(snapshot$active_selection_id, "2")
})

test_that("observatory DT filter helpers normalize columns and derive labels", {
  filters <- list(
    "2" = list(global = " infected |", columns = c("WT|KO", NA))
  )

  normalized <- RiboCrypt:::observatory_table_filters_for_selection(filters, "2", 4)

  expect_equal(normalized$global, " infected |")
  expect_equal(normalized$columns, c("WT|KO", "", "", ""))
  expect_equal(
    RiboCrypt:::observatory_table_filter_label(normalized$columns, normalized$global),
    "wt|ko|infected"
  )
  expect_equal(RiboCrypt:::observatory_table_filter_label(NULL, ""), "All merged")
  expect_equal(
    RiboCrypt:::observatory_filter_terms_from_string(c("WT", "KO|IFN", NA)),
    c("WT", "KO", "IFN")
  )
  expect_equal(
    RiboCrypt:::observatory_normalize_column_filters(c("a", "b", "c"), 2),
    c("a", "b")
  )
})

test_that("observatory selector defaults active selection label to All merged", {
  fixture <- make_observatory_selector_fixture()

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(
        `selector-dff` = "exp-a",
        `selector-color_by` = c("tissue"),
        `selector-go` = 1
      )
      session$flushReact()

      expect_equal(selected_libraries$labels()[["1"]], "All merged")
      expect_equal(sort(selected_libraries$data_table_selections()[["1"]]), sort(fixture$libraries_df$Run))
    }
  )
})

test_that("observatory selection helper treats full-run selection as All merged", {
  expect_true(RiboCrypt:::observatory_selection_is_all_merged(NULL, c("SRR1", "SRR2")))
  expect_true(RiboCrypt:::observatory_selection_is_all_merged(c("SRR2", "SRR1"), c("SRR1", "SRR2")))
  expect_false(RiboCrypt:::observatory_selection_is_all_merged(c("SRR1"), c("SRR1", "SRR2")))

  expect_null(RiboCrypt:::observatory_normalize_plot_selection(NULL, c("SRR1", "SRR2")))
  expect_null(RiboCrypt:::observatory_normalize_plot_selection(character(), c("SRR1", "SRR2")))
  expect_null(RiboCrypt:::observatory_normalize_plot_selection(c("SRR2", "SRR1"), c("SRR1", "SRR2")))
  expect_equal(RiboCrypt:::observatory_normalize_plot_selection(c("SRR1"), c("SRR1", "SRR2")), "SRR1")
})

test_that("observatory selector derives data-table selection from UMAP selection", {
  fixture <- make_observatory_selector_fixture()

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(
        `selector-dff` = "exp-a",
        `selector-color_by` = c("tissue"),
        `selector-go` = 1
      )
      session$flushReact()

      session$setInputs(`selector-libraries_umap_plot_selection` = c("SRR1", "SRR3"))
      session$flushReact()

      expect_equal(active_selection_id(), "1")
      expect_equal(
        sort(selected_libraries$data_table_selections()[["1"]]),
        c("SRR1", "SRR3")
      )
    }
  )
})

test_that("observatory selector auto-labels UMAP selections by study first", {
  fixture <- make_observatory_selector_fixture()

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(`selector-dff` = "exp-a", `selector-color_by` = c("tissue"), `selector-go` = 1)
      session$flushReact()

      session$setInputs(`selector-libraries_umap_plot_selection` = c("SRR1", "SRR2"))
      session$flushReact()

      expect_equal(selected_libraries$labels()[["1"]], "PRJ1")
    }
  )
})

test_that("observatory selector auto-labels UMAP selections by cell line when study is mixed", {
  fixture <- make_observatory_selector_fixture()

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(`selector-dff` = "exp-a", `selector-color_by` = c("tissue"), `selector-go` = 1)
      session$flushReact()

      session$setInputs(`selector-libraries_umap_plot_selection` = c("SRR1", "SRR5"))
      session$flushReact()

      expect_equal(selected_libraries$labels()[["1"]], "HeLa-sub")
    }
  )
})

test_that("observatory selector auto-labels UMAP selections by tissue when study and cell line are mixed", {
  fixture <- make_observatory_selector_fixture()

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(`selector-dff` = "exp-a", `selector-color_by` = c("tissue"), `selector-go` = 1)
      session$flushReact()

      session$setInputs(`selector-libraries_umap_plot_selection` = c("SRR4", "SRR5"))
      session$flushReact()

      expect_equal(selected_libraries$labels()[["1"]], "Cervix-sub")
    }
  )
})

test_that("observatory selector waits for DT subset action before committing clicked rows", {
  fixture <- make_observatory_selector_fixture()

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(
        `selector-dff` = "exp-a",
        `selector-color_by` = c("tissue"),
        `selector-go` = 1
      )
      session$flushReact()

      session$setInputs(`selector-libraries_data_table_selected_runs` = c("SRR2"))
      session$flushReact()

      expect_equal(
        sort(selected_libraries$plot_selections()[["1"]]),
        sort(fixture$libraries_df$Run)
      )
      expect_equal(
        sort(selected_libraries$data_table_selections()[["1"]]),
        sort(fixture$libraries_df$Run)
      )
    }
  )
})

test_that("observatory selector subset button commits plot and table state", {
  fixture <- make_observatory_selector_fixture()
  original_controller <- RiboCrypt:::observatory_selector_additional_controller
  current_plot_selection <- NULL
  filtered_libraries_df <- NULL

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    observatory_selector_additional_controller = function(input, output, session, observatory) {
      current_plot_selection <<- observatory$current_plot_selection
      filtered_libraries_df <<- observatory$filtered_libraries_df
      original_controller(input, output, session, observatory)
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(
        `selector-dff` = "exp-a",
        `selector-color_by` = c("tissue"),
        `selector-go` = 1
      )
      session$flushReact()

      session$setInputs(
        `selector-libraries_data_table_subset_runs` = list(
          action = "selected",
          runs = c("SRR2")
        )
      )
      session$flushReact()

      expect_equal(selected_libraries$plot_selections()[["1"]], "SRR2")
      expect_equal(selected_libraries$data_table_selections()[["1"]], "SRR2")
      expect_equal(current_plot_selection(), "SRR2")
      expect_equal(filtered_libraries_df()$Run, "SRR2")
      expect_equal(selected_libraries$labels()[["1"]], "PRJ1-sub")

      empty_display_filters <- rep("", ncol(RiboCrypt:::observatory_format_libraries_df(fixture$libraries_df)))
      session$setInputs(
        `selector-libraries_data_table_manual_search` = "",
        `selector-libraries_data_table_manual_search_columns` = empty_display_filters
      )
      session$flushReact()

      expect_equal(selected_libraries$labels()[["1"]], "PRJ1-sub")

      session$setInputs(
        `selector-libraries_data_table_subset_runs` = list(
          action = "reset",
          runs = character()
        )
      )
      session$flushReact()

      expect_length(current_plot_selection(), 0L)
      expect_equal(sort(filtered_libraries_df()$Run), sort(fixture$libraries_df$Run))
      expect_equal(sort(selected_libraries$plot_selections()[["1"]]), sort(fixture$libraries_df$Run))
      expect_equal(sort(selected_libraries$data_table_selections()[["1"]]), sort(fixture$libraries_df$Run))
      expect_equal(selected_libraries$labels()[["1"]], "All merged")
    }
  )
})

test_that("observatory selector derives active selection label from DT search terms", {
  fixture <- make_observatory_selector_fixture()

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(
        `selector-dff` = "exp-a",
        `selector-color_by` = c("tissue"),
        `selector-go` = 1
      )
      session$flushReact()

      session$setInputs(`selector-libraries_data_table_manual_search` = "Brain")
      session$flushReact()

      expect_match(selected_libraries$labels()[["1"]], "brain")

      session$setInputs(
        `selector-libraries_data_table_manual_search` = "WT",
        `selector-libraries_data_table_search` = "W"
      )
      session$flushReact()

      expect_equal(selected_libraries$labels()[["1"]], "wt")
    }
  )
})

test_that("observatory table prioritizes key metadata columns", {
  df <- data.table::data.table(
    score = c(1.2345, 6.789),
    author = c("Auth1", "Auth2"),
    Run = c("SRR1", "SRR2"),
    BioProject = c("PRJ1", "PRJ2"),
    extra = c("x", "y"),
    TISSUE = c("Liver", "Brain")
  )

  expect_equal(
    RiboCrypt:::observatory_priority_library_columns(df),
    c("Run", "BioProject", "TISSUE", "author", "score", "extra")
  )
})

test_that("observatory table hides library type and scientific name columns", {
  df <- data.table::data.table(
    Run = c("SRR1", "SRR2"),
    BioProject = c("PRJ1", "PRJ2"),
    LIBRARYTYPE = c("RFP", "RFP"),
    ScientificName = c("Homo sapiens", "Homo sapiens"),
    author = c("Auth1", "Auth2")
  )

  formatted <- RiboCrypt:::observatory_format_libraries_df(df)

  expect_false("LIBRARYTYPE" %in% colnames(formatted))
  expect_false("ScientificName" %in% colnames(formatted))
  expect_equal(colnames(formatted), c("Run", "BioProject", "author"))
})

test_that("observatory table shows length, search, info, and pagination above rows", {
  df <- data.table::data.table(
    Run = c("SRR1", "SRR2"),
    BioProject = c("PRJ1", "PRJ2"),
    TISSUE = c("Liver", "Brain")
  )

  widget <- RiboCrypt:::observatory_selector_data_table_shiny(
    df,
    table_id = "selector-libraries_data_table"
  )
  init_complete <- as.character(widget$x$options$initComplete)

  expect_false(grepl("<th> </th>", widget$x$container, fixed = TRUE))
  expect_match(widget$x$container, "<th>Run</th>", fixed = TRUE)
  expect_equal(widget$x$options$dom, '<"observatory-dt-top"l<"observatory-dt-actions">fip>rt')
  expect_equal(widget$x$options$language$lengthMenu, "Show _MENU_ libraries")
  expect_equal(widget$x$options$language$info, "Showing _START_ to _END_ out of _TOTAL_ libraries")
  expect_equal(widget$x$options$language$infoEmpty, "Showing 0 to 0 out of 0 libraries")
  expect_equal(widget$x$options$language$infoFiltered, "(filtered from _MAX_ total libraries)")
  expect_match(init_complete, "Highlight clicked rows", fixed = TRUE)
  expect_match(init_complete, "Highlight this page", fixed = TRUE)
  expect_match(init_complete, "Show all", fixed = TRUE)
  expect_match(init_complete, "sendSubsetRuns('reset', [])", fixed = TRUE)
  expect_match(init_complete, 'var baseId = "selector-libraries_data_table";', fixed = TRUE)
  expect_match(init_complete, "rcTableScroll.applyFilters", fixed = TRUE)
  expect_match(init_complete, "globalSearchInput", fixed = TRUE)
  expect_match(init_complete, "currentPageRuns", fixed = TRUE)
  expect_match(init_complete, "runFromRowApi", fixed = TRUE)
  expect_match(init_complete, "data[String(runCol)]", fixed = TRUE)
  expect_match(init_complete, "collectSelectedRunsFromTable", fixed = TRUE)
  expect_match(init_complete, "setSelectedRuns", fixed = TRUE)
  expect_match(init_complete, "_subset_runs", fixed = TRUE)
  expect_match(init_complete, "tbody tr", fixed = TRUE)
  expect_match(init_complete, "window.alert('No samples are selected.');", fixed = TRUE)
})

test_that("observatory DT replacement keeps rownames disabled", {
  controller_source <- paste(
    deparse(RiboCrypt:::observatory_selector_additional_controller),
    collapse = "\n"
  )

  expect_match(controller_source, "DT::replaceData", fixed = TRUE)
  expect_match(controller_source, "rownames = FALSE", fixed = TRUE)
})

test_that("observatory numeric DT filter helper applies range syntax", {
  df <- data.table::data.table(
    Run = c("SRR1", "SRR2", "SRR3"),
    Frame_usage_0 = c(0.15, 0.45, 0.85)
  )

  filtered <- RiboCrypt:::observatory_apply_dt_filters(
    df,
    global_search = "",
    column_searches = c("", "0.2 ... 0.6")
  )

  expect_equal(filtered$Run, "SRR2")
})

test_that("text that is not a finished number range or regular expression never errors", {
  df <- data.table::data.table(
    Run = c("SRR1", "SRR2", "SRR3"), title = c("HEK293 (rep1)", "HeLa", NA), tis = c(1.53, 3.47, NA))
  runs <- function(title = "", tis = "", global = "")
    RiboCrypt:::observatory_apply_dt_filters(df, global, c("", title, tis))$Run
  # every prefix of a typed range, and text the table does not accept: no filter, as shown in the table
  for (txt in c(">", ">=3", "3", "3 .", "3 ..", "...", " ... ", "1 ... 2 ... 3")) expect_equal(runs(tis = txt), df$Run, info = txt)
  expect_equal(runs(tis = "3 ..."), "SRR2")
  expect_equal(runs(tis = "... 3"), "SRR1")
  expect_equal(runs(tis = "2.96 ... 117.03"), "SRR2")
  expect_equal(runs(tis = "1.53 ... 3.47"), c("SRR1", "SRR2")) # both ends inclusive
  # invalid regular expressions are searched as plain text
  expect_equal(runs(title = "hek293 ("), "SRR1")
  expect_equal(runs(global = "[rep"), character())
  expect_equal(runs(title = "hek|hela"), c("SRR1", "SRR2"))
})

test_that("typing in the filter boxes keeps the session and its selection", {
  fixture <- make_observatory_selector_fixture()
  fixture$libraries_df[, tis_peak_strength := c(1.5, 3.5, 1.6, 3.4, 3.0)]
  fixture$umap_df[, tis_peak_strength := c(1.5, 3.5, 1.6, 3.4, 3.0)]
  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(get_libraries_data = function(...) libraries_df,
           get_umap_data = function(...) data.table::copy(fixture$umap_df))
    }, .package = "RiboCrypt")
  shiny::testServer(observatory_selector_harness_server,
    args = list(all_exp = fixture$all_exp, experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df, browser_options = fixture$browser_options), {
      session$setInputs(`selector-dff` = "exp-a", `selector-color_by` = "tissue", `selector-go` = 1)
      session$flushReact()
      shown <- colnames(RiboCrypt:::observatory_format_libraries_df(fixture$libraries_df))
      type <- function(column, text) {
        filters <- rep("", length(shown)); filters[match(column, shown)] <- text
        session$setInputs(`selector-libraries_data_table_manual_search_columns` = filters)
        session$flushReact()
        expect_false(session$isClosed(), info = text)
        # the snapshot is read by observers without a guard: an error here ended the session
        expect_error(selected_libraries_snapshot(), NA, info = text)
        sort(selected_libraries$data_table_selections()[["1"]])
      }
      for (txt in c(">", ">=", ">=3")) expect_equal(type("tis_peak_strength", txt), sort(fixture$libraries_df$Run))
      expect_equal(type("CELL_LINE", "HeLa ("), character())
      expect_equal(type("tis_peak_strength", "3 ... 117.03"), c("SRR2", "SRR4", "SRR5"))
    })
})

test_that("observatory DT filtering treats NA search values as empty filters", {
  df <- data.table::data.table(
    Run = c("SRR1", "SRR2", "SRR3"),
    BioProject = c("PRJ1", "PRJ2", "PRJ3"),
    Frame_usage_0 = c(0.15, 0.45, 0.85)
  )

  expect_equal(
    RiboCrypt:::observatory_apply_dt_filters(df, NA_character_, c("", NA, ""))$Run,
    df$Run
  )
  expect_equal(
    RiboCrypt:::observatory_apply_dt_filters(df, "", c("", "", NA))$Run,
    df$Run
  )
})

test_that("observatory selector applies DT column filters using displayed column order", {
  fixture <- make_observatory_selector_fixture()

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(
        `selector-dff` = "exp-a",
        `selector-color_by` = c("tissue"),
        `selector-go` = 1
      )
      session$flushReact()

      displayed_columns <- colnames(RiboCrypt:::observatory_format_libraries_df(fixture$libraries_df))
      column_filters <- rep("", length(displayed_columns))
      column_filters[match("BioProject", displayed_columns)] <- "PRJ1"

      session$setInputs(`selector-libraries_data_table_manual_search_columns` = column_filters)
      session$flushReact()

      expect_equal(
        sort(selected_libraries$data_table_selections()[["1"]]),
        c("SRR1", "SRR2")
      )
    }
  )
})

test_that("observatory selector stores numeric DT range filters as filtered runs", {
  fixture <- make_observatory_selector_fixture()
  fixture$libraries_df[, Frame_usage_0 := c(0.15, 0.45, 0.55, 0.85, 0.95)]
  fixture$umap_df[, Frame_usage_0 := c(0.15, 0.45, 0.55, 0.85, 0.95)]

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(
        `selector-dff` = "exp-a",
        `selector-color_by` = c("tissue"),
        `selector-go` = 1
      )
      session$flushReact()

      displayed_columns <- colnames(RiboCrypt:::observatory_format_libraries_df(fixture$libraries_df))
      column_filters <- rep("", length(displayed_columns))
      column_filters[match("Frame_usage_0", displayed_columns)] <- "0.2 ... 0.6"

      session$setInputs(`selector-libraries_data_table_manual_search_columns` = column_filters)
      session$flushReact()

      expect_equal(
        sort(selected_libraries$data_table_selections()[["1"]]),
        c("SRR2", "SRR3")
      )
    }
  )
})

test_that("observatory selector clears active data-table selection when plot selection resets", {
  fixture <- make_observatory_selector_fixture()

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(
        `selector-dff` = "exp-a",
        `selector-color_by` = c("tissue"),
        `selector-go` = 1
      )
      session$flushReact()

      session$setInputs(`selector-libraries_umap_plot_selection` = c("SRR1", "SRR3"))
      session$flushReact()
      expect_equal(sort(selected_libraries$data_table_selections()[["1"]]), c("SRR1", "SRR3"))

      session$setInputs(`selector-libraries_umap_plot_selection` = character())
      session$flushReact()
      expect_equal(
        sort(selected_libraries$data_table_selections()[["1"]]),
        sort(fixture$libraries_df$Run)
      )
      expect_equal(selected_libraries$labels()[["1"]], "All merged")
    }
  )
})

test_that("observatory selector clears stale plot subset when go is triggered again", {
  fixture <- make_observatory_selector_fixture()

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(
        `selector-dff` = "exp-a",
        `selector-color_by` = c("tissue"),
        `selector-go` = 1
      )
      session$flushReact()

      session$setInputs(`selector-libraries_umap_plot_selection` = c("SRR1", "SRR3"))
      session$flushReact()
      expect_equal(sort(selected_libraries$data_table_selections()[["1"]]), c("SRR1", "SRR3"))

      session$setInputs(`selector-go` = 2)
      session$flushReact()

      expect_equal(sort(selected_libraries$plot_selections()[["1"]]), sort(fixture$libraries_df$Run))
      expect_equal(sort(selected_libraries$data_table_selections()[["1"]]), sort(fixture$libraries_df$Run))
      expect_equal(selected_libraries$labels()[["1"]], "All merged")
    }
  )
})

test_that("observatory selector new selections start as All merged over all runs", {
  fixture <- make_observatory_selector_fixture()

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(
        `selector-dff` = "exp-a",
        `selector-color_by` = c("tissue"),
        `selector-go` = 1
      )
      session$flushReact()

      session$setInputs(`selector-library_selection-active_selection_id` = "New selection...")
      session$flushReact()

      expect_equal(active_selection_id(), "2")
      expect_equal(selected_libraries$labels()[["2"]], "All merged")
      expect_equal(sort(selected_libraries$plot_selections()[["2"]]), sort(fixture$libraries_df$Run))
      expect_equal(sort(selected_libraries$data_table_selections()[["2"]]), sort(fixture$libraries_df$Run))
    }
  )
})

test_that("observatory selector restores plot filtering when switching groups", {
  fixture <- make_observatory_selector_fixture()
  original_controller <- RiboCrypt:::observatory_selector_additional_controller
  current_plot_selection <- NULL
  filtered_libraries_df <- NULL

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    observatory_selector_additional_controller = function(input, output, session, observatory) {
      current_plot_selection <<- observatory$current_plot_selection
      filtered_libraries_df <<- observatory$filtered_libraries_df
      original_controller(input, output, session, observatory)
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(
        `selector-dff` = "exp-a",
        `selector-color_by` = c("tissue"),
        `selector-go` = 1
      )
      session$flushReact()

      session$setInputs(`selector-library_selection-active_selection_label` = "custom all")
      session$flushReact()

      session$setInputs(`selector-library_selection-active_selection_id` = "New selection...")
      session$flushReact()

      session$setInputs(`selector-libraries_umap_plot_selection` = c("SRR1", "SRR3"))
      session$flushReact()

      session$setInputs(`selector-libraries_data_table_selected_runs` = c("SRR1", "SRR3"))
      session$flushReact()

      session$setInputs(`selector-library_selection-active_selection_label` = "custom subset")
      session$flushReact()

      expect_equal(current_plot_selection(), c("SRR1", "SRR3"))
      expect_equal(filtered_libraries_df()$Run, c("SRR1", "SRR3"))

      session$setInputs(`selector-library_selection-active_selection_id` = "1")
      session$flushReact()

      expect_null(current_plot_selection())
      expect_equal(sort(filtered_libraries_df()$Run), sort(fixture$libraries_df$Run))
      expect_equal(sort(selected_libraries$data_table_selections()[["1"]]), sort(fixture$libraries_df$Run))
      expect_equal(selected_libraries$labels()[["1"]], "custom all")
      expect_equal(selected_libraries$labels()[["2"]], "custom subset")

      session$setInputs(`selector-library_selection-active_selection_id` = "2")
      session$flushReact()

      expect_equal(current_plot_selection(), c("SRR1", "SRR3"))
      expect_equal(filtered_libraries_df()$Run, c("SRR1", "SRR3"))
      expect_equal(sort(selected_libraries$data_table_selections()[["2"]]), c("SRR1", "SRR3"))
      expect_equal(selected_libraries$labels()[["1"]], "custom all")
      expect_equal(selected_libraries$labels()[["2"]], "custom subset")
    }
  )
})

test_that("observatory selector resets active subset label to All merged on plot reset", {
  fixture <- make_observatory_selector_fixture()

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(
        `selector-dff` = "exp-a",
        `selector-color_by` = c("tissue"),
        `selector-go` = 1
      )
      session$flushReact()

      session$setInputs(`selector-library_selection-active_selection_id` = "New selection...")
      session$flushReact()
      expect_equal(active_selection_id(), "2")

      session$setInputs(`selector-libraries_umap_plot_selection` = c("SRR1", "SRR3"))
      session$flushReact()

      session$setInputs(`selector-libraries_umap_plot_selection` = character())
      session$flushReact()
      expect_equal(selected_libraries$labels()[["2"]], "All merged")
    }
  )
})

test_that("observatory selector resets active subset label to All merged on NULL plot reset", {
  fixture <- make_observatory_selector_fixture()

  local_mocked_bindings(
    allsamples_observer_controller = function(input, output, session) invisible(NULL),
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(
        get_libraries_data = function(library_types = c("RFP")) {
          libraries_df[LIBRARYTYPE %in% library_types]
        },
        get_umap_data = function(color_by = c("tissue", "cell_line")) {
          data.table::copy(fixture$umap_df)
        }
      )
    },
    .package = "RiboCrypt"
  )

  shiny::testServer(
    observatory_selector_harness_server,
    args = list(
      all_exp = fixture$all_exp,
      experiment_df = fixture$experiment_df,
      libraries_df = fixture$libraries_df,
      browser_options = fixture$browser_options
    ),
    {
      session$setInputs(
        `selector-dff` = "exp-a",
        `selector-color_by` = c("tissue"),
        `selector-go` = 1
      )
      session$flushReact()

      session$setInputs(`selector-library_selection-active_selection_id` = "New selection...")
      session$flushReact()
      expect_equal(active_selection_id(), "2")

      session$setInputs(`selector-libraries_umap_plot_selection` = c("SRR1", "SRR3"))
      session$flushReact()

      session$setInputs(`selector-libraries_umap_plot_selection` = NULL)
      session$flushReact()
      expect_equal(selected_libraries$labels()[["2"]], "All merged")
    }
  )
})

test_that("browser collection controller keeps All merged alongside subset group", {
  tx <- GenomicRanges::GRangesList(
    tx1 = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 10), "+")
  )
  display_region <- tx
  experiment_df <- structure(data.frame(dummy = 1), experiment = "exp-a")
  reads_dt <- data.table::data.table(
    SRR1 = c(1, 2, 3),
    SRR2 = c(4, 5, 6),
    SRR9 = c(7, 8, 9),
    SRR10 = c(10, 11, 12)
  )
  tmp_dir <- withr::local_tempdir()
  forward_fst <- file.path(tmp_dir, "dummy-forward.fst")
  index_fst <- file.path(tmp_dir, "dummy-index.fst")
  fst::write_fst(as.data.frame(reads_dt), forward_fst)
  fst::write_fst(data.frame(file_forward = forward_fst, dummy = 1), index_fst)

  local_mocked_bindings(
    collection_path_from_exp = function(experiment_df, selected_tx, grl_all = tx()) index_fst,
    load_collection = function(path, grl = NULL, columns = NULL) {
      as.data.frame(reads_dt[, ..columns])
    },
    smoothenMultiSampCoverage = function(x, kmer, kmers_type = "mean", split_by_frame = TRUE) x,
    .package = "RiboCrypt"
  )

  resolved <- list("1" = c("SRR1", "SRR2", "SRR9", "SRR10"), "2" = c("SRR9", "SRR10"))

  out <- RiboCrypt:::browser_collection_controller_data(
    input = list(
      extendLeaders = 0,
      extendTrailers = 0,
      kmer = 1
    ),
    selected_tx = "tx1",
    display_region = display_region,
    experiment_df = experiment_df,
    tx = function() tx,
    library_selections = resolved,
    library_selection_labels = list("1" = "All merged", "2" = "subset")
  )

  expect_equal(length(out$library_selections), 2)
  expect_true("All merged" %in% names(out$library_selections))
  expect_true(any(grepl("subset", names(out$library_selections), fixed = TRUE)))
  expect_equal(sort(out$library_selections[["All merged"]]), c("SRR1", "SRR10", "SRR2", "SRR9"))
  expect_equal(sort(out$library_selections[[grep("subset", names(out$library_selections), value = TRUE)[1]]]), c("SRR10", "SRR9"))
})

test_that("observatory table JS gets an array of numeric columns even with a single one", {
  # auto_unbox turned one numeric column into `new Set(6)` (TypeError: number is not iterable in initComplete)
  df <- data.table::data.table(Run = c("SRR1", "SRR2"), BioProject = c("PRJ1", "PRJ2"), reads = c(10, 20))
  widget <- RiboCrypt:::observatory_selector_data_table_shiny(df, table_id = "selector-libraries_data_table")
  init_complete <- as.character(widget$x$options$initComplete)
  expect_match(init_complete, "new Set\\(\\[[0-9]+\\]\\)")
  expect_false(grepl("new Set\\([0-9]+\\)", init_complete))
})

test_that("a highlight and New group during start up end as one exact group after the restored ones (QA 2027-01-01)", {
  fixture <- make_observatory_selector_fixture()
  source <- withr::local_tempfile(lines = "x")
  local_mocked_bindings(
    allsamples_observer_controller = function(...) NULL,
    create_observatory_module = function(meta_experiment_df, libraries_df) {
      list(get_libraries_data = function(...) libraries_df, get_umap_data = function(...) data.table::copy(fixture$umap_df))
    },
    rc_umap_source_file = function(...) source,
    rc_umap_payload_session_url = function(...) list(url = "u", gz = FALSE, runs = rev(fixture$libraries_df$Run), source = "test", n = 5L, build_ms = 0),
    .package = "RiboCrypt")
  saved <- rc_selgroups_add(rc_selgroups_empty(), c("SRR3", "SRR5"), "saved")
  for (order in c("restored first", "map first")) {
    shiny::testServer(observatory_selector_harness_server,
      args = list(all_exp = fixture$all_exp, experiment_df = fixture$experiment_df, libraries_df = fixture$libraries_df), {
        json <- rc_select_restore_json(saved, as.character(BiocGenerics::organism(experiment_df)), ORFik::name(experiment_df))
        reply <- function() session$setInputs(`selector-restore_reply` = list(collection = ORFik::name(experiment_df), json = json, nonce = 1))
        # positions in payload order (reversed here): 3 and 4 are SRR2 and SRR1
        arrive <- function() session$setInputs(`selector-umap_view_selection` = list(idx = list(3, 4), n = 2, source = "legend",
                                                                                     label = "cervix", column = "Tissue", nonce = 1))
        session$setInputs(`selector-umap_view_pending` = list(n = 2, nonce = 1, dropped = FALSE), `selector-groups-new_name` = "")
        session$setInputs(`selector-dff` = "exp-a", `selector-color_by` = "tissue", `selector-go` = 1)
        session$setInputs(`selector-groups-add` = 1)
        expect_length(selections$groups$state()$groups, 0L)
        if (order == "map first") { arrive(); reply() } else { reply(); arrive() }
        session$flushReact()
        st <- selections$groups$state()
        expect_identical(rc_selgroups_names(st), c("saved", "cervix"), info = order)
        expect_identical(st$groups[[1]]$runs, c("SRR3", "SRR5"), info = order)
        expect_setequal(st$groups[[2]]$runs, c("SRR1", "SRR2"))
      })
  }
})
