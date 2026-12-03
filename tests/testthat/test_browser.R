df <- ORFik::ORFik.template.experiment()[9:10, ]
tx <- ORFik::loadRegion(df, "mrna")
cds <- ORFik::loadRegion(df, "cds")

tx_unlisted <- unlist(tx[1])
cds_unlisted <- unlist(cds[1])
# Overlapping uORF
T1 <- GenomicRanges::GRanges(
  seqnames = GenomicRanges::seqnames(tx_unlisted)[1],
  ranges = IRanges::IRanges(start = c(start(cds_unlisted) - 16, start(cds_unlisted)),
                            end = c(end(tx_unlisted[1]), start(cds_unlisted) + 13)),
  strand = BiocGenerics::strand(tx_unlisted)[1]
)
# Non overlapping uORF
T2 <- GenomicRanges::GRanges(
  seqnames = GenomicRanges::seqnames(tx_unlisted)[1],
  ranges = IRanges::IRanges(start = c(start(tx_unlisted[1]) + 30),
                            end = c(start(tx_unlisted[1]) + 60)),
  strand = BiocGenerics::strand(tx_unlisted)[1]
)

# Helper functions
make_bottom_panel_test_controls <- function(viewMode = FALSE,
                                            df, tx, cds,
                                            tx_id = names(tx)[1],
                                            collapsed_introns_width = 0,
                                            genomic_string = NULL,
                                            extendLeaders = 0,
                                            extendTrailers = 0,
                                            frame_colors = "R") {

  display_region <- RiboCrypt:::observed_tx_annotation(tx_id, function() tx)
  annotation <- RiboCrypt:::observed_cds_annotation_internal(tx_id, cds, TRUE)
  tx_annotation <- RiboCrypt:::observed_cds_annotation_internal(tx_id, tx, TRUE)

  if (isTRUE(viewMode) && collapsed_introns_width > 0) {
    tx_annotation <- tx_annotation[tx_annotation %over% ORFik::flankPerGroup(display_region)]
    display_region_gr <- GenomicRanges::reduce(ORFik::unlistGrl(tx_annotation))
    display_region <- ORFik::groupGRangesBy(
      display_region_gr,
      rep(names(display_region), length(display_region_gr))
    )
  }
  display_region <- genomic_string_to_grl(genomic_string, display_region,
                                          max_size = 1e6, viewMode,
                                          0,
                                          0,
                                          collapsed_introns_width)

  controls <- list(
    dff = df,
    display_region = display_region,
    annotation = annotation,
    extendLeaders = extendLeaders,
    extendTrailers = extendTrailers,
    viewMode = viewMode,
    custom_sequence = "",
    customRegions = GenomicRanges::GRangesList(),
    tx_annotation = tx_annotation,
    collapsed_introns_width = collapsed_introns_width,
    frame_colors = frame_colors,
    phyloP = FALSE,
    mapability = FALSE,
    is_cellphone = FALSE
  )
  list(
    controls = function() controls,
    session = list(ns = function(x) x)
  )
}

make_browser_track_test_fixture <- function(frames_type, kmers, df, tx, cds) {
  df <- df[1,] # 1 is 9
  tx_id <- names(tx)[1]
  reads <- filepath(df, "bigwig")

  controls <- list(
    dff = df,
    display_region = RiboCrypt:::observed_tx_annotation(tx_id, function() tx),
    annotation = RiboCrypt:::observed_cds_annotation_internal(tx_id, cds, TRUE),
    extendLeaders = 0,
    extendTrailers = 0,
    viewMode = FALSE,
    custom_sequence = "",
    customRegions = GenomicRanges::GRangesList(),
    tx_annotation = RiboCrypt:::observed_cds_annotation_internal(tx_id, tx, TRUE),
    collapsed_introns_width = 0,
    frame_colors = "R",
    phyloP = FALSE,
    mapability = FALSE,
    is_cellphone = FALSE,
    reads = reads,
    withFrames = TRUE,
    frames_type = frames_type,
    colors = NULL,
    kmerLength = kmers,
    log_scale = FALSE,
    summary_track = FALSE,
    summary_track_type = frames_type,
    export_format = "svg",
    zoom_range = numeric(0),
    frames_subset = "all"
  )

  list(
    controls = function() controls,
    session = list(ns = function(x) x)
  )
}

make_custom_bottom_track <- function(x = 1:6, y = rep(1, length(x)), label = "P") {
  plotly::plot_ly(x = x, y = y, type = "bar", showlegend = FALSE) %>%
    plotly::layout(
      xaxis = list(showticklabels = FALSE),
      yaxis = list(title = list(text = label), showticklabels = FALSE)
    )
}

with_custom_bottom_track <- function(bottom_panel, custom_track) {
  bottom_panel$custom_bigwig_panels <- list(custom_track)
  bottom_panel$bottom_plots <- RiboCrypt:::bottom_plots_to_plotly(bottom_panel)
  bottom_panel$ncustom <- 1L
  bottom_panel
}

expect_plot_xaxis_range <- function(plot, expected) {
  expect_equal(unname(plot$x$layout$xaxis$range), expected)
  expect_false(isTRUE(plot$x$layout$xaxis$autorange))
}

make_collapsed_overlap_fixture <- function() {
  display_tx <- GenomicRanges::GRangesList(
    txA = GenomicRanges::GRanges(
      "chr1",
      IRanges::IRanges(c(100, 500, 900), c(199, 599, 999)),
      "+"
    )
  )

  cds_overlap <- GenomicRanges::GRangesList(
    txA = GenomicRanges::GRanges(
      "chr1",
      IRanges::IRanges(c(100, 500, 900), c(199, 599, 999)),
      "+"
    ),
    txB = GenomicRanges::GRanges(
      "chr1",
      IRanges::IRanges(c(450, 900), c(520, 950)),
      "+"
    )
  )

  tx_overlap <- GenomicRanges::GRangesList(
    txA = display_tx[[1]],
    txB = GenomicRanges::GRanges(
      "chr1",
      IRanges::IRanges(c(450, 520, 900, 980), c(520, 560, 950, 999)),
      "+"
    )
  )

  list(
    display_range = ORFik::exonsWithPseudoIntronsPerGroup(display_tx, 30),
    annotation = cds_overlap,
    tx_annotation = tx_overlap
  )
}


test_that("input_to_list drops ignored inputs and adds user info", {
  input <- shiny::reactiveValues(
    gene = "GENE1",
    tx = "TX1",
    go = 1,
    toggle_settings = 0,
    select_all_btn = 0,
    c__shinyjquiBookmarkState__resizable = NULL,
    c_is_resizing = FALSE,
    c_size = NULL,
    browser_plot__shinyjquiBookmarkState__resizable = NULL,
    browser_plot_is_resizing = FALSE,
    browser_plot_size = NULL
  )
  res <- shiny::isolate(RiboCrypt:::input_to_list(
    input,
    list(userAgent = "desktop", is_cellphone = FALSE, width = 1200, height = 700)
  ))
  resized <- shiny::isolate(RiboCrypt:::input_to_list(
    input,
    list(userAgent = "desktop", is_cellphone = FALSE, width = 800, height = 500)
  ))
  cellphone <- shiny::isolate(RiboCrypt:::input_to_list(
    input,
    list(userAgent = "android", is_cellphone = TRUE, width = 800, height = 500)
  ))
  expect_true("gene" %in% names(res))
  expect_true("tx" %in% names(res))
  expect_false("go" %in% names(res))
  expect_false("toggle_settings" %in% names(res))
  expect_false("select_all_btn" %in% names(res))
  expect_false("c__shinyjquiBookmarkState__resizable" %in% names(res))
  expect_false("c_is_resizing" %in% names(res))
  expect_false("c_size" %in% names(res))
  expect_false("browser_plot__shinyjquiBookmarkState__resizable" %in% names(res))
  expect_false("browser_plot_is_resizing" %in% names(res))
  expect_false("browser_plot_size" %in% names(res))
  expect_true("user.info.is_cellphone" %in% names(res))
  expect_false(res[["user.info.is_cellphone"]])
  expect_false("user.info.width" %in% names(res))
  expect_false("user.info.height" %in% names(res))
  expect_identical(res, resized)
  expect_false(identical(res, cellphone))
})

test_that("cached browser controller state is session-independent", {
  dff <- df[1, ]
  library_name <- ORFik::bamVarName(dff)[[1]]
  input <- list(
    gene = names(tx)[[1]], tx = names(tx)[[1]], other_tx = FALSE,
    add_uorfs = FALSE, add_translon = FALSE,
    add_translons_transcode = FALSE,
    collapsed_introns_width = 0, collapsed_introns = FALSE,
    genomic_region = "", zoom_range = "", viewMode = FALSE,
    extendLeaders = 0, extendTrailers = 0, library = library_name,
    unique_align = FALSE, withFrames = TRUE, frames_subset = "all",
    colors = "R", customSequence = "", plot_export_format = "svg",
    summary_track = FALSE, summary_track_type = "lines", kmer = 1,
    frames_type = "lines", log_scale = FALSE, phyloP = FALSE,
    mapability = FALSE, expression_plot = FALSE
  )

  testthat::local_mocked_bindings(
    controller_init = function(...) Sys.time(),
    get_track_paths = function(...) list("dummy.bw"),
    .package = "RiboCrypt"
  )
  controls <- shiny::isolate(RiboCrypt:::click_plot_browser_main_controller(
    input,
    tx = function() tx,
    cds = function() cds,
    libs = function() library_name,
    df = function() dff,
    user_info = function() list(is_cellphone = FALSE, width = NULL)
  ))

  expect_type(controls, "list")
  expect_false(inherits(controls, "reactivevalues"))
  expect_type(controls$hash_browser, "character")
  expect_identical(
    unserialize(serialize(controls, NULL))$hash_browser,
    controls$hash_browser
  )
  expect_identical(RiboCrypt:::browser_controller_cache_version(), "plain-list-v1")
})

test_that("browser plot hashes keep cellphone panels out of desktop caches", {
  input <- list(
    tx = names(tx)[1],
    collapsed_introns_width = 0,
    colors = "R"
  )

  desktop <- RiboCrypt:::hash_strings_browser(
    input, df[1, ], ciw = 0, is_cellphone = FALSE
  )
  cellphone <- RiboCrypt:::hash_strings_browser(
    input, df[1, ], ciw = 0, is_cellphone = TRUE
  )

  expect_false(identical(desktop$hash_bottom, cellphone$hash_bottom))
  expect_false(identical(desktop$hash_browser, cellphone$hash_browser))
})

test_that("go_when_input_is_ready triggers kickoff when inputs match", {
  browser_options <- c(
    plot_on_start = "TRUE",
    default_gene = "GENE1",
    default_isoform = "TX1",
    default_libs = "A,B"
  )
  input <- list(
    gene = "GENE1",
    tx = "TX1",
    library = c("A", "B")
  )
  libs <- shiny::reactiveVal(c("A", "B"))
  fired <- shiny::reactiveVal(FALSE)
  kickoff <- shiny::reactiveVal(FALSE)

  shiny::isolate(RiboCrypt:::go_when_input_is_ready(input, browser_options, fired, kickoff, libs))
  expect_true(shiny::isolate(isTRUE(fired())))
  expect_true(shiny::isolate(isTRUE(kickoff())))
})

test_that("short browser URL autostart resolves omitted gene and transcript defaults", {
  gene_name_list <- data.table::data.table(
    value = c("TXA1", "TXA2"),
    label = c("GENEA", "GENEA")
  )
  short_query <- list(
    dff = "all_samples-Saccharomyces_cerevisiae",
    library = "RUN1",
    go = "true"
  )
  browser_options <- c(
    plot_on_start = "true",
    default_gene = "OLDGENE",
    default_isoform = "OLDTX",
    default_libs = "RUN1"
  )
  input <- list(gene = "GENEA", tx = "TXA1", library = "RUN1")
  libs <- shiny::reactiveVal("RUN1")

  fired <- shiny::reactiveVal(FALSE)
  kickoff <- shiny::reactiveVal(FALSE)
  shiny::isolate(RiboCrypt:::go_when_input_is_ready(
    input, browser_options, fired, kickoff, libs
  ))
  expect_false(shiny::isolate(isTRUE(kickoff())))

  resolved <- RiboCrypt:::resolve_browser_default_options(
    browser_options, gene_name_list, "browser", query = short_query
  )
  expect_equal(unname(resolved["default_gene"]), "GENEA")
  expect_equal(unname(resolved["default_isoform"]), "TXA1")

  fired <- shiny::reactiveVal(FALSE)
  kickoff <- shiny::reactiveVal(FALSE)
  shiny::isolate(RiboCrypt:::go_when_input_is_ready(
    input, resolved, fired, kickoff, libs
  ))
  expect_true(shiny::isolate(isTRUE(fired())))
  expect_true(shiny::isolate(isTRUE(kickoff())))
})

test_that("run IDs in browser URLs resolve to library names", {
  libs <- c(
    "RFP_WT_HEK293_kidney_fdmso_PRJNA727298_r1",
    "RFP_WT_HEK293_kidney_fdmso_PRJNA727298_r2"
  )
  run_ids <- c("SRR14421803", "SRR14421804")

  expect_identical(
    RiboCrypt:::libraries_string_split("SRR14421803", libs, run_ids),
    libs[1]
  )
  expect_identical(
    RiboCrypt:::libraries_string_split(
      paste(libs[1], "SRR14421804", sep = ","), libs, run_ids
    ),
    libs
  )

  browser_options <- c(
    plot_on_start = "TRUE",
    default_gene = "ATF4-ENSG00000128272",
    default_isoform = "ENST00000674920",
    default_libs = "SRR14421803"
  )
  input <- list(
    gene = "ATF4-ENSG00000128272",
    tx = "ENST00000674920",
    library = libs[1]
  )
  available_libs <- shiny::reactiveVal(libs)
  fired <- shiny::reactiveVal(FALSE)
  kickoff <- shiny::reactiveVal(FALSE)

  shiny::isolate(RiboCrypt:::go_when_input_is_ready(
    input, browser_options, fired, kickoff, available_libs, run_ids
  ))

  expect_true(shiny::isolate(isTRUE(fired())))
  expect_true(shiny::isolate(isTRUE(kickoff())))
})

test_that("go_when_input_is_ready does not trigger when plot_on_start is FALSE", {
  browser_options <- c(
    plot_on_start = "FALSE",
    default_gene = "GENE1",
    default_isoform = "TX1",
    default_libs = "A,B"
  )
  input <- list(
    gene = "GENE1",
    tx = "TX1",
    library = c("A", "B")
  )
  libs <- shiny::reactiveVal(c("A", "B"))
  fired <- shiny::reactiveVal(FALSE)
  kickoff <- shiny::reactiveVal(FALSE)

  shiny::isolate(RiboCrypt:::go_when_input_is_ready(input, browser_options, fired, kickoff, libs))
  expect_true(shiny::isolate(isTRUE(fired())))
  expect_false(shiny::isolate(isTRUE(kickoff())))
})

test_that("browser selection helpers prefer valid species-specific defaults", {
  gene_name_list <- data.table::data.table(
    value = c("TXA1", "TXA2", "TXB1"),
    label = c("GENEA", "GENEA", "GENEB")
  )

  expect_equal(
    RiboCrypt:::resolve_gene_selection(gene_name_list, preferred = "GENEB", fallback = "GENEA"),
    "GENEB"
  )
  expect_equal(
    RiboCrypt:::resolve_gene_selection(gene_name_list, preferred = "MISSING", fallback = "GENEA"),
    "GENEA"
  )
  expect_equal(
    RiboCrypt:::resolve_tx_selection(gene_name_list, gene = "GENEA", preferred = "TXA2", fallback = "TXA1"),
    "TXA2"
  )
  expect_equal(
    RiboCrypt:::resolve_tx_selection(gene_name_list, gene = "GENEA", preferred = "MISSING", fallback = "TXA1"),
    "TXA1"
  )
  expect_equal(
    RiboCrypt:::resolve_tx_selection(gene_name_list, gene = "MISSING", preferred = "TXA1"),
    character()
  )
})

test_that("transcript updater dereferences the motif-page gene-list reactive", {
  gene_names <- data.table::data.table(
    value = c("ENST00000473358", "ENST00000469289"),
    label = c("ENSG00000243485", "ENSG00000243485")
  )

  shiny::testServer(function(input, output, session) {}, {
    gene_name_list <- shiny::reactiveVal(gene_names)
    expect_no_error(RiboCrypt:::tx_update_select(
      "ENSG00000243485", gene_name_list, "all", page = "Heatmap"
    ))
  })

  expect_identical(
    RiboCrypt:::tx_from_gene_list(
      gene_names, "ENSG00000243485", additionals = "all"
    ),
    c("all", "ENST00000473358", "ENST00000469289")
  )
})

test_that("library selection helpers sanitize, match and hash selections", {
  selections <- list(
    GroupA = c("SRR1", "SRR1", NA, ""),
    Empty = c(NA, "")
  )

  normalized <- RiboCrypt:::normalize_library_selections(selections)
  expect_named(normalized, "GroupA")
  expect_equal(normalized$GroupA, "SRR1")

  matched <- RiboCrypt:::match_library_selections_to_runs(
    list(GroupA = c("SRR1", "SRR2"), GroupB = c("SRR3")),
    c("SRR2", "SRR1")
  )
  expect_equal(matched$selections$GroupA, c("SRR1", "SRR2"))
  expect_equal(matched$selection_indices$GroupA, c(2, 1))
  expect_false("GroupB" %in% names(matched$selections))

  labeled <- RiboCrypt:::apply_library_selection_labels(
    list(GroupA = c("SRR1"), GroupB = c("SRR2")),
    list(GroupA = "Tumor", GroupB = "GroupB")
  )
  expect_identical(names(labeled), c("GroupA - Tumor", "GroupB"))

  expect_equal(
    RiboCrypt:::collection_library_hash_suffix(list(A = c("SRR1", "SRR2"), B = "SRR3")),
    "A:SRR1,SRR2|group|B:SRR3"
  )
})

test_that("browser profile helpers delegate to named builder functions", {
  calls <- list()

  testthat::local_mocked_bindings(
    createSinglePlot = function(profile, with_frames, frame_color, color,
                                ylabel, ylabel_full_name, lines,
                                type, lib_index, total_libs, templates = NULL, is_cellphone = FALSE) {
      calls[[length(calls) + 1L]] <<- list(
        profile = profile,
        with_frames = with_frames,
        frame_color = frame_color,
        color = color,
        ylabel = ylabel,
        ylabel_full_name = ylabel_full_name,
        lines = lines,
        type = type,
        lib_index = lib_index,
        total_libs = total_libs,
        templates = templates
      )
      paste("plot", lib_index)
    },
    getProfileWrapper = function(display_range, read, with_frames, kmer, log_scale,
                                 kmers_type, type, frames_subset) {
      list(
        display_range = display_range,
        read = read,
        with_frames = with_frames,
        kmer = kmer,
        log_scale = log_scale,
        kmers_type = kmers_type,
        type = type,
        frames_subset = frames_subset
      )
    },
    .package = "RiboCrypt"
  )

  track_plots <- RiboCrypt:::build_browser_track_plots(
    profiles = list("p1", "p2"),
    withFrames = c(TRUE, FALSE),
    frame_colors = c("red", "blue"),
    colors = c("black", "gray"),
    ylabels = c("a", "b"),
    ylabels_full_name = c("A", "B"),
    lines = 3,
    frames_type = "lines",
    BPPARAM = BiocParallel::SerialParam(),
    templates = list(panel = "template")
  )
  expect_equal(track_plots, list("plot 1", "plot 2"))
  expect_equal(length(calls), 2)
  expect_equal(calls[[2]]$total_libs, 2)
  expect_equal(calls[[2]]$templates$panel, "template")

  profiles <- RiboCrypt:::build_browser_profiles(
    display_range = "range",
    reads = list("r1", "r2"),
    kmers = c(1, 3),
    kmers_type = "mean",
    frames_type = "lines",
    frames_subset = "all",
    withFrames = c(TRUE, FALSE),
    log_scale = c(FALSE, TRUE),
    BPPARAM = BiocParallel::SerialParam()
  )
  expect_equal(profiles[[1]]$read, "r1")
  expect_equal(profiles[[2]]$kmer, 3)
  expect_equal(profiles[[2]]$log_scale, TRUE)
})

test_that("get_zoom_range_controller returns parsed zoom range without modal", {
  modal_calls <- list()

  testthat::local_mocked_bindings(
    showModal = function(...) {
      modal_calls[[length(modal_calls) + 1L]] <<- list(...)
      invisible(NULL)
    },
    modalDialog = function(...) list(...),
    .package = "RiboCrypt"
  )

  zoom_range <- RiboCrypt:::get_zoom_range_controller(
    zoom_range = "10:20",
    display_region = tx[1],
    max_size = 1e6,
    viewMode = FALSE,
    leader_extension = 0,
    trailer_extension = 0
  )

  expect_identical(zoom_range, c(10, 20))
  expect_length(modal_calls, 0)
})

test_that("get_zoom_range_controller shows modal when parser returns message", {
  modal_calls <- list()

  testthat::local_mocked_bindings(
    get_zoom_range = function(...) {
      range <- numeric(0)
      attr(range, "message") <- "Zoom range not overlapping displayed region."
      range
    },
    modalDialog = function(title, ...) list(title = title, body = list(...)),
    showModal = function(dialog) {
      modal_calls[[length(modal_calls) + 1L]] <<- dialog
      invisible(NULL)
    },
    .package = "RiboCrypt"
  )

  zoom_range <- RiboCrypt:::get_zoom_range_controller(
    zoom_range = "chr1:1-10",
    display_region = tx[1],
    max_size = 1e6,
    viewMode = TRUE,
    leader_extension = 0,
    trailer_extension = 0
  )

  expect_type(zoom_range, "double")
  expect_length(zoom_range, 0)
  expect_identical(attr(zoom_range, "message"), "Zoom range not overlapping displayed region.")
  expect_length(modal_calls, 1)
  expect_identical(modal_calls[[1]]$title, "Invalid zoom range")
  expect_identical(modal_calls[[1]]$body[[1]], "Zoom range not overlapping displayed region.")
})

test_that("multiOmicsControllerView supports default selected_libraries", {
  env <- rlang::env(
    reads = list(1, 2),
    withFrames = logical(),
    colors = NULL,
    kmers = NULL,
    ylabels = NULL,
    lib_proportions = NULL,
    annotation_proportions = NULL,
    frames_type = "lines",
    display_sequence = "none",
    viewMode = "tx",
    bottom_panel = list(annotation_layers = 1, ncustom = 0),
    lib_to_annotation_proportions = c(0.8, 0.2),
    summary_track = FALSE
  )

  expect_no_error(evalq(RiboCrypt:::multiOmicsControllerView(), env))
  expect_equal(env$withFrames, c(FALSE, FALSE))
  expect_equal(env$colors, c(1L, 2L))
  expect_equal(env$kmers, c(1, 1))
  expect_equal(env$ylabels, c("1", "2"))
  expect_equal(env$ylabels_full_name, c("1", "2"))
  expect_equal(env$lib_proportions, c(0.5, 0.5))
  expect_equal(env$annotation_proportions, c(0.35, 0.65))
  expect_equal(env$proportions, c(0.4, 0.4, 0.07, 0.13))
})

test_that("browser_ui returns a shiny tag object", {
  all_exp <- data.frame(
    organism = c("org1", "org2"),
    name = c("exp1", "exp2"),
    stringsAsFactors = FALSE
  )
  browser_options <- c(
    default_gene = "GENE1",
    default_isoform = "TX1",
    default_libs = "A|B",
    default_view_mode = "tx",
    collapsed_introns_width = "100",
    full_annotation = "FALSE",
    translons = "FALSE",
    translons_transcode = "FALSE",
    hide_settings = "TRUE",
    default_frame_type = "all",
    default_kmer = "1"
  )
  gene_names_init <- data.frame(label = "GENE1", stringsAsFactors = FALSE)
  libs <- c("A", "B")

  ui <- shiny::isolate(RiboCrypt:::browser_ui("test", all_exp, browser_options, gene_names_init, libs))
  expect_true(inherits(ui, "shiny.tag") || inherits(ui, "shiny.tag.list"))
})


test_that("bottom_panel_shiny handles transcript view", {
  controls <- make_bottom_panel_test_controls(viewMode = FALSE, df, tx, cds)

  bottom_panel <- RiboCrypt:::bottom_panel_shiny(controls$controls)

  expect_equal(ORFik::widthPerGroup(bottom_panel$display_range, FALSE), 551)
  expect_equal(unname(bottom_panel$lines), c(141, 446))
  expect_equal(length(bottom_panel$bottom_plots), 3)
  expect_equal(bottom_panel$annotation_layers, 1)
  expect_s3_class(bottom_panel$seq_nt_panel, "plotly")
  expect_equal(bottom_panel$seq_nt_panel$x$attrs[[1]]$x, c(1, 551))
  expect_equal(bottom_panel$seq_nt_panel$x$attrs[[1]]$y, c(0, 1))
  expect_equal(bottom_panel$seq_nt_panel$x$layoutAttrs[[1]]$xaxis$range, c(1, 551))
  expect_equal(bottom_panel$seq_nt_panel$x$layoutAttrs[[1]]$yaxis$range, c(0, 1))
  expect_false(isTRUE(bottom_panel$seq_nt_panel$x$layoutAttrs[[1]]$xaxis$showticklabels))
  expect_false(isTRUE(bottom_panel$seq_nt_panel$x$layoutAttrs[[1]]$yaxis$showticklabels))
})

test_that("bottom_panel_shiny reads plot controls once", {
  controls <- make_bottom_panel_test_controls(viewMode = FALSE, df, tx, cds)
  calls <- 0L
  counted_controls <- function() {
    calls <<- calls + 1L
    controls$controls()
  }

  bottom_panel <- RiboCrypt:::bottom_panel_shiny(counted_controls)

  expect_equal(calls, 1L)
  expect_equal(ORFik::widthPerGroup(bottom_panel$display_range, FALSE), 551)
})

test_that("bottom_panel_shiny applies 5' and 3' extensions", {
  original_size <- widthPerGroup(tx[1], FALSE)
  extendLeaders <- 10
  extendTrailers <- 20
  new_size <- original_size + extendLeaders + extendTrailers
  controls <- make_bottom_panel_test_controls(
    viewMode = FALSE, df, tx, cds,
    extendLeaders = extendLeaders,
    extendTrailers = extendTrailers
  )
  bottom_panel <- RiboCrypt:::bottom_panel_shiny(controls$controls)
  expect_equal(ORFik::widthPerGroup(bottom_panel$display_range, FALSE), new_size)


})

test_that("bottom_panel_shiny supports Color_blind frame theme", {
  controls <- make_bottom_panel_test_controls(
    viewMode = FALSE, df, tx, cds,
    frame_colors = "Color_blind"
  )

  bottom_panel <- RiboCrypt:::bottom_panel_shiny(controls$controls)
  cds_cols <- unique(bottom_panel$gene_model_panel_dt[type == "cds"]$cols)
  aa_shape_cols <- vapply(bottom_panel$seq_panel$x$layout$shapes, `[[`, character(1), "fillcolor")

  expect_true(all(cds_cols %in% RiboCrypt:::frame_color_themes("Color_blind", FALSE)))
  expect_equal(unname(aa_shape_cols), RiboCrypt:::frame_color_themes("Color_blind", FALSE))
})

test_that("bottom_panel_shiny handles transcript view with custom region overlapping CDS", {
  controls <- make_bottom_panel_test_controls(viewMode = FALSE, df, tx, cds)
  controls_with_custom <- controls$controls()
  tx_unlisted <- unlist(controls_with_custom$display_region[1])
  cds_unlisted <- unlist(controls_with_custom$annotation[1])
  controls_with_custom$customRegions <- GenomicRanges::GRangesList(
    T1 = T1
  )

  bottom_panel <- RiboCrypt:::bottom_panel_shiny(function() controls_with_custom)

  expect_equal(ORFik::widthPerGroup(bottom_panel$display_range, FALSE), 551)
  expect_equal(length(bottom_panel$bottom_plots), 3)
  expect_equal(bottom_panel$annotation_layers, 2)
})

test_that("bottom_panel_shiny handles transcript view with custom region overlapping CDS
          and one not overlapping any", {
  controls <- make_bottom_panel_test_controls(viewMode = FALSE, df, tx, cds)
  controls_with_custom <- controls$controls()

  controls_with_custom$customRegions <- GenomicRanges::GRangesList(
    T1 = T1,
    T2 = T2
  )

  bottom_panel <- RiboCrypt:::bottom_panel_shiny(function() controls_with_custom)

  expect_equal(ORFik::widthPerGroup(bottom_panel$display_range, FALSE), 551)
  expect_equal(length(bottom_panel$bottom_plots), 3)
  expect_equal(bottom_panel$annotation_layers, 2)
})

test_that("bottom_panel_shiny handles genomic view (non-spliced)", {
  controls <- make_bottom_panel_test_controls(viewMode = TRUE, df, tx, cds)

  bottom_panel <- RiboCrypt:::bottom_panel_shiny(controls$controls)

  expect_equal(ORFik::widthPerGroup(bottom_panel$display_range, FALSE), 551)
  expect_length(unlist(bottom_panel$display_range), 1)
  expect_equal(as.numeric(width(unlist(bottom_panel$display_range))), c(551))
  expect_equal(length(bottom_panel$bottom_plots), 3)
  expect_equal(bottom_panel$annotation_layers, 1)
})

test_that("bottom_panel_shiny handles genomic view (non-spliced)
          with custom region overlapping CDS", {
  controls <- make_bottom_panel_test_controls(viewMode = TRUE, df, tx, cds)
  controls_with_custom <- controls$controls()

  controls_with_custom$customRegions <- GenomicRanges::GRangesList(
    T1 = T1
  )
  bottom_panel <- RiboCrypt:::bottom_panel_shiny(function() controls_with_custom)
  dt <- bottom_panel$gene_model_panel_dt # Layer box
  expect_equal(ORFik::widthPerGroup(bottom_panel$display_range, FALSE), 551)
  expect_length(unlist(bottom_panel$display_range), 1)
  expect_equal(as.numeric(width(unlist(bottom_panel$display_range))), c(551))
  expect_equal(length(bottom_panel$bottom_plots), 3)
  expect_equal(bottom_panel$annotation_layers, 2)
  expect_equal(unique(dt[gene_names == "ENSTTEST10001"]$layers), 1)
  expect_equal(unique(dt[gene_names == "T1"]$layers), 2)
})

test_that("bottom_panel_shiny handles genomic view (spliced) with collapsed introns", {
  tx_spliced <- tx[1]
  end(tx_spliced[1])[[1]][1] <- 350
  controls <- make_bottom_panel_test_controls(
    viewMode = TRUE, df, tx_spliced, cds,
    collapsed_introns_width = 30
  )

  bottom_panel <- RiboCrypt:::bottom_panel_shiny(controls$controls)

  expect_equal(ORFik::widthPerGroup(bottom_panel$display_range, FALSE), 516)
  expect_length(unlist(bottom_panel$display_range), 2)
  expect_equal(as.numeric(width(unlist(bottom_panel$display_range))), c(75, 441))
  expect_equal(length(bottom_panel$bottom_plots), 3)
  expect_equal(bottom_panel$annotation_layers, 1)
})

test_that("bottom_panel_shiny keeps overlapping CDS exons in collapsed genomic view", {
  fixture <- make_collapsed_overlap_fixture()
  controls <- list(
    dff = df,
    display_region = fixture$display_range,
    annotation = fixture$annotation,
    extendLeaders = 0,
    extendTrailers = 0,
    viewMode = TRUE,
    custom_sequence = "",
    customRegions = GenomicRanges::GRangesList(),
    tx_annotation = fixture$tx_annotation,
    collapsed_introns_width = 30,
    frame_colors = "R",
    phyloP = FALSE,
    mapability = FALSE,
    is_cellphone = FALSE
  )

  bottom_panel <- suppressWarnings(RiboCrypt:::bottom_panel_shiny(function() controls))
  main_cds <- bottom_panel$gene_model_panel_dt[gene_names == "txA" & type == "cds"]
  overlapping_cds <- bottom_panel$gene_model_panel_dt[gene_names == "txB" & type == "cds"]

  # TODO: Decide if this is smart or not that RIboCrypt just removes txB here.
  expect_true("rect_starts" %in% colnames(overlapping_cds))
  expect_equal(nrow(overlapping_cds), 0)
  expect_equal(main_cds$rect_starts, c(1, 161, 321))
  expect_equal(main_cds$rect_ends, c(100,260,420))
})

test_that("bottom_panel_shiny handles genomic string input on non tx region", {
  genomic_string <- "chr1:1-300:+"
  # Tx is ignored when genomic string is given
  controls <- make_bottom_panel_test_controls(
    viewMode = TRUE, df, tx, cds,
    genomic_string = genomic_string
  )

  expect_no_warning(
    bottom_panel <- RiboCrypt:::bottom_panel_shiny(controls$controls)
  )

  expect_equal(ORFik::widthPerGroup(bottom_panel$display_range, FALSE), 300)
  expect_length(unlist(bottom_panel$display_range), 1)
  expect_equal(as.numeric(width(unlist(bottom_panel$display_range))), c(300))
  expect_equal(length(bottom_panel$bottom_plots), 3)
  expect_equal(bottom_panel$annotation_layers, 1)
})


test_that("browser_track_panel_shiny handles area tracks with 9-mers", {
  fixture <- make_browser_track_test_fixture(frames_type = "area", kmers = 9,
                                             df, tx, cds)

  bottom_panel <- RiboCrypt:::bottom_panel_shiny(fixture$controls)
  plot <- RiboCrypt:::browser_track_panel_shiny(
    fixture$controls,
    bottom_panel,
    fixture$session
  )

  expect_s3_class(plot, "plotly")
  expect_true(inherits(plot, "htmlwidget"))
  expect_gt(length(plot$x$data), 0)
})

test_that("browser_track_panel_shiny keeps closest hover for frame coverage", {
  fixture <- make_browser_track_test_fixture(frames_type = "lines", kmers = 1,
                                             df, tx, cds)
  bottom_panel <- RiboCrypt:::bottom_panel_shiny(fixture$controls)
  profile <- data.table::data.table(
    position = rep(1:4, each = 3),
    count = c(1, 2, 3, 2, 1, 2, 3, 2, 1, 1, 3, 2),
    frame = factor(rep(0:2, 4))
  )

  plot <- RiboCrypt:::browser_track_panel_shiny(
    fixture$controls,
    bottom_panel,
    fixture$session,
    profiles = list(profile)
  )

  frame_traces <- Filter(function(tr) {
    !is.null(tr$name) && as.character(tr$name[[1]]) %in% c("0", "1", "2") &&
      isTRUE(tr$showlegend)
  }, plot$x$data)
  frame_hover_templates <- vapply(frame_traces, function(tr) {
    paste(tr$hovertemplate, collapse = "\n")
  }, character(1))

  expect_identical(plot$x$layout$hovermode, "closest")
  expect_identical(plot$x$layout$yaxis$tickmode, "array")
  expect_length(plot$x$layout$yaxis$tickvals, 3)
  expect_false(any(plot$x$layout$yaxis$tickvals == 0))
  expect_identical(plot$x$layout$yaxis$fixedrange, FALSE)
  expect_length(frame_traces, 3)
  expect_true(all(grepl("frame: %\\{fullData.name\\}", frame_hover_templates)))
})

test_that("browser_track_panel_shiny reads plot controls once when defaults are used", {
  fixture <- make_browser_track_test_fixture(frames_type = "area", kmers = 1,
                                             df, tx, cds)
  bottom_panel <- RiboCrypt:::bottom_panel_shiny(fixture$controls)
  calls <- 0L
  counted_controls <- function() {
    calls <<- calls + 1L
    fixture$controls()
  }
  profile <- data.table::data.table(
    position = rep(1:4, each = 3),
    count = c(1, 2, 3, 2, 1, 2, 3, 2, 1, 1, 3, 2),
    frame = factor(rep(0:2, 4))
  )

  plot <- RiboCrypt:::browser_track_panel_shiny(
    counted_controls,
    bottom_panel,
    fixture$session,
    profiles = list(profile)
  )

  expect_equal(calls, 1L)
  expect_s3_class(plot, "plotly")
})

test_that("browser_track_panel_shiny handles column tracks with single-nucleotide bins", {
  fixture <- make_browser_track_test_fixture(frames_type = "columns", kmers = 1,
                                             df, tx, cds)

  bottom_panel <- RiboCrypt:::bottom_panel_shiny(fixture$controls)
  plot <- RiboCrypt:::browser_track_panel_shiny(
    fixture$controls,
    bottom_panel,
    fixture$session
  )

  expect_s3_class(plot, "plotly")
  expect_true(inherits(plot, "htmlwidget"))
  expect_gt(length(plot$x$data), 0)
})

test_that("browser_track_panel_shiny handles overlapping ranges", {
  fixture <- make_browser_track_test_fixture(frames_type = "columns", kmers = 1,
                                             df, tx, cds)
  controls <- make_bottom_panel_test_controls(viewMode = FALSE, df, tx, cds)
  controls_with_custom <- controls$controls()

  controls_with_custom$customRegions <- GenomicRanges::GRangesList(
    T1 = T1,
    T2 = T2
  )

  bottom_panel <- RiboCrypt:::bottom_panel_shiny(function() controls_with_custom)
  plot <- RiboCrypt:::browser_track_panel_shiny(
    fixture$controls,
    bottom_panel,
    fixture$session
  )

  expect_s3_class(plot, "plotly")
  expect_true(inherits(plot, "htmlwidget"))
  expect_gt(length(plot$x$data), 0)
})

test_that("browser_track_panel_shiny applies zoom_range to the shared x axis", {
  fixture <- make_browser_track_test_fixture(frames_type = "columns", kmers = 1,
                                             df, tx, cds)
  controls_with_zoom <- fixture$controls()
  controls_with_zoom$zoom_range <- c(20, 60)

  bottom_panel <- RiboCrypt:::bottom_panel_shiny(function() controls_with_zoom)
  plot <- RiboCrypt:::browser_track_panel_shiny(
    function() controls_with_zoom,
    bottom_panel,
    fixture$session
  )

  expect_plot_xaxis_range(plot, c(20, 60))
})

test_that("browser_track_panel_shiny keeps full x range with sparse custom bottom track", {
  fixture <- make_browser_track_test_fixture(frames_type = "columns", kmers = 1,
                                             df, tx, cds)
  controls <- fixture$controls()

  bottom_panel <- RiboCrypt:::bottom_panel_shiny(function() controls)
  bottom_panel <- with_custom_bottom_track(bottom_panel, make_custom_bottom_track())

  plot <- RiboCrypt:::browser_track_panel_shiny(
    function() controls,
    bottom_panel,
    fixture$session
  )

  expected_max <- as.numeric(ORFik::widthPerGroup(bottom_panel$display_range, FALSE))
  if (length(expected_max) > 1L) expected_max <- expected_max[[1]]
  expect_plot_xaxis_range(plot, c(1, expected_max))
})

test_that("browser_track_panel_shiny keeps zoom_range when a custom bottom track is present", {
  fixture <- make_browser_track_test_fixture(frames_type = "columns", kmers = 1,
                                             df, tx, cds)
  controls_with_zoom <- fixture$controls()
  controls_with_zoom$zoom_range <- c(20, 60)

  bottom_panel <- RiboCrypt:::bottom_panel_shiny(function() controls_with_zoom)
  custom_track <- make_custom_bottom_track(x = 1:100, y = rep(1, 100))
  bottom_panel <- with_custom_bottom_track(bottom_panel, custom_track)

  plot <- RiboCrypt:::browser_track_panel_shiny(
    function() controls_with_zoom,
    bottom_panel,
    fixture$session
  )

  xaxis_names <- names(plot$x$layout)[grepl("^xaxis[0-9]*$", names(plot$x$layout))]
  ranges <- lapply(xaxis_names, function(axis_name) plot$x$layout[[axis_name]]$range)

  expect_true(all(vapply(ranges, function(r) identical(unname(r), c(20, 60)), logical(1))))
})

test_that("observatory browser uses adaptive ticks for every selection track", {
  fixture <- make_browser_track_test_fixture(frames_type = "lines", kmers = 1,
                                             df, tx, cds)
  controls <- fixture$controls()
  maxima <- c(97, 173, 7, 1234)
  controls$library_selections <- stats::setNames(
    lapply(seq_along(maxima), function(i) paste0("SRR", i)),
    paste("Group", seq_along(maxima))
  )
  controls$profiles <- lapply(seq_along(maxima), function(i) {
    data.table::data.table(
      position = rep(1:12, each = 3),
      count = rep(seq(0, maxima[[i]], length.out = 12), each = 3),
      frame = factor(rep(0:2, 12))
    )
  })

  bottom_panel <- RiboCrypt:::bottom_panel_shiny(function() controls)
  # multi-group track plot (formerly the Select > Browse plot, now browser_track_panel_shiny directly)
  plot <- RiboCrypt:::browser_track_panel_shiny(
    function() controls,
    bottom_panel,
    fixture$session,
    ylabels = names(controls$library_selections),
    profiles = controls$profiles,
    use_fst = TRUE,
    selected_libraries = controls$library_selections
  )
  coverage_axes <- lapply(seq_along(maxima), function(i) {
    plot$x$layout[[if (i == 1L) "yaxis" else paste0("yaxis", i)]]
  })

  expect_true(all(vapply(
    coverage_axes,
    function(axis) identical(axis$tickmode, "array") &&
      length(axis$tickvals) == 1L && axis$tickvals[[1]] > 0 &&
      identical(axis$fixedrange, FALSE),
    logical(1)
  )))
  expect_equal(
    vapply(coverage_axes, function(axis) axis$tickvals[[1]], numeric(1)),
    c(80, 150, 6, 1000)
  )
})

test_that("browser x-range helpers prefer zoom and otherwise use full display", {
  display_range <- GenomicRanges::GRangesList(
    tx = GenomicRanges::GRanges("chr1", IRanges::IRanges(c(1, 10), c(4, 15)), "+")
  )

  expect_equal(RiboCrypt:::browser_display_x_range(display_range), c(1, 10))
  expect_equal(RiboCrypt:::browser_target_x_range(display_range, c(3, 7)), c(3, 7))
  expect_equal(RiboCrypt:::browser_target_x_range(display_range, numeric(0)), c(1, 10))

  empty_range <- GenomicRanges::GRangesList(
    tx = GenomicRanges::GRanges()
  )
  expect_null(RiboCrypt:::browser_display_x_range(empty_range))
})

test_that("custom_seq_track_panels omits unavailable optional tracks", {
  testthat::local_mocked_bindings(
    custom_seq_track_file = function(...) NULL,
    .package = "RiboCrypt"
  )

  panels <- RiboCrypt:::custom_seq_track_panels(df[1, ], tx[1], TRUE, TRUE)

  expect_identical(panels, list(custom_bigwig_panels = list()))
})

test_that("custom_seq_track_panels preserves available optional track names", {
  testthat::local_mocked_bindings(
    phylo_custom_seq_track_panel = function(...) "phylo-panel",
    mapability_custom_seq_track_panel = function(...) "map-panel",
    .package = "RiboCrypt"
  )

  panels <- RiboCrypt:::custom_seq_track_panels(df[1, ], tx[1], TRUE, TRUE)

  expect_identical(names(panels$custom_bigwig_panels), c("phylo", "mapability"))
  expect_identical(panels$custom_bigwig_panels$phylo, "phylo-panel")
  expect_identical(panels$custom_bigwig_panels$mapability, "map-panel")
})

test_that("custom_seq_track_panel_bigwig builds a native plotly bar track", {
  grl <- GenomicRanges::GRangesList(
    tx = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 4), "+")
  )

  testthat::local_mocked_bindings(
    coveragePerTiling = function(grl, bigwig_path) {
      data.frame(position = 1:4, count = c(0, 2, 1, 3))
    },
    .package = "RiboCrypt"
  )
  testthat::local_mocked_bindings(
    BigWigFile = function(path) grl,
    .package = "rtracklayer"
  )

  plot <- RiboCrypt:::custom_seq_track_panel_bigwig(grl, "dummy.bw", "P")
  built <- plotly::plotly_build(plot)

  expect_s3_class(plot, "plotly")
  expect_true(inherits(plot, "htmlwidget"))
  expect_identical(built$x$data[[1]]$type, "bar")
  expect_identical(built$x$layout$yaxis$title$text, "P")
  expect_false(isTRUE(built$x$data[[1]]$showlegend))
  expect_null(built$x$layout$width)
  expect_equal(unname(built$x$layout$xaxis$range), c(1, 4))
  expect_false(isTRUE(built$x$layout$xaxis$autorange))
})

test_that("automateTicksCustomTrack supports native plotly inputs", {
  plot <- plotly::plot_ly(
    x = 1:4,
    y = c(0, 2, 1, 3),
    type = "bar",
    showlegend = FALSE
  )

  styled <- RiboCrypt:::automateTicksCustomTrack(plot)
  built <- plotly::plotly_build(styled)

  expect_s3_class(styled, "plotly")
  expect_true(isTRUE(built$x$layout$yaxis$fixedrange))
  expect_false(isTRUE(built$x$data[[1]]$showlegend))
})

test_that("lineDeSimplify only updates pure line traces", {
  p <- plotly::plot_ly() %>%
    plotly::add_lines(x = 1:3, y = c(1, 2, 3), line = list(color = "red")) %>%
    plotly::add_trace(
      x = c(1, 1, NA, 2, 2),
      y = c(0, 1, NA, 0, 1),
      type = "scatter",
      mode = "lines+markers",
      line = list(color = "white", width = 2),
      marker = list(opacity = 0),
      showlegend = FALSE
    )

  built <- RiboCrypt:::lineDeSimplify(p)

  expect_false(is.null(built$x$data[[1]]$line$simplify))
  expect_identical(built$x$data[[1]]$line$simplify, FALSE)
  expect_null(built$x$data[[2]]$line$simplify)
})

test_that("fetchJS returns stable packaged scripts", {
  script <- RiboCrypt:::fetchJS("render_on_zoom.js")

  expect_type(script, "character")
  expect_identical(script, RiboCrypt:::fetchJS("render_on_zoom.js"))
  expect_match(script, "Plotly")
})

test_that("plotAASeqPanelPlotly hides frame tick labels", {
  hits <- data.table::data.table(
    col = "white",
    pos = c(3L, 9L),
    frames = c(0L, 1L)
  )

  p <- RiboCrypt:::plotAASeqPanelPlotly(hits, Biostrings::DNAString("ATGATGATGATG"))

  expect_false(isTRUE(p$x$layout$yaxis$showticklabels))
})

test_that("plotAASeqPanelPlotly keeps codon marker lines unsimplified", {
  hits <- data.table::data.table(
    col = c("white", "black"),
    pos = c(3L, 9L),
    frames = c(0L, 1L)
  )

  built <- plotly::plotly_build(
    RiboCrypt:::plotAASeqPanelPlotly(hits, Biostrings::DNAString("ATGATGATGATG"))
  )
  marker_traces <- built$x$data[vapply(built$x$data, function(tr) identical(tr$mode, "lines"), logical(1))]

  expect_length(marker_traces, 2)
  expect_true(all(vapply(marker_traces, function(tr) identical(tr$type, "scatter"), logical(1))))
  expect_true(all(vapply(marker_traces, function(tr) identical(tr$line$simplify, FALSE), logical(1))))
  expect_true(all(vapply(marker_traces, function(tr) identical(tr$line$width, 2), logical(1))))
})

test_that("plotAASeqPanelPlotly reuses template shapes without mutating template", {
  hits <- data.table::data.table(
    col = "white",
    pos = c(3L, 9L),
    frames = c(0L, 1L)
  )
  template <- RiboCrypt:::aaSeqPanelPlotlyTemplate()

  p <- RiboCrypt:::plotAASeqPanelPlotly(
    hits,
    Biostrings::DNAString("ATGATGATGATG"),
    template = template
  )
  built <- plotly::plotly_build(p)

  expect_equal(unname(p$x$layout$xaxis$range), c(1, 12))
  expect_equal(vapply(p$x$layout$shapes, function(shape) shape$x1, numeric(1)), rep(12, 3))
  expect_equal(vapply(template$x$layout$shapes, function(shape) shape$x1, numeric(1)), rep(1, 3))
  expect_true(length(built$x$data) > length(template$x$data))
})

test_that("geneModelPanelPlotly exposes gene id labels as a named legend item", {
  dt <- data.table::data.table(
    gene_names = c("txA", "txA", "txB"),
    rect_starts = c(1, 8, 3),
    rect_ends = c(5, 12, 10),
    labels_locations = c(3, 10, 6.5),
    layers = c(1, 1, 2),
    type = c("cds", "cds", "cds"),
    cols = c("#F8766D", "#F8766D", "#00BA38")
  )

  built <- plotly::plotly_build(RiboCrypt:::geneModelPanelPlotly(dt))
  legend_traces <- Filter(function(tr) isTRUE(tr$showlegend), built$x$data)

  expect_length(legend_traces, 1)
  expect_identical(legend_traces[[1]]$name, "id")
  expect_identical(legend_traces[[1]]$legendgroup, "id")
  expect_identical(legend_traces[[1]]$mode, "text")
  expect_equal(sort(as.character(legend_traces[[1]]$text)), c("txA", "txB"))
})

test_that("browser_legend_cleanup keeps gene id legend item alongside frame legends", {
  profile <- data.table::data.table(
    position = 1:6,
    count = c(1, 2, 3, 2, 1, 0),
    frame = factor(c(0, 1, 2, 0, 1, 2))
  )
  gene_dt <- data.table::data.table(
    gene_names = c("txA", "txA"),
    rect_starts = c(1, 8),
    rect_ends = c(5, 12),
    labels_locations = c(3, 10),
    layers = c(1, 1),
    type = c("cds", "cds"),
    cols = c("#F8766D", "#F8766D")
  )

  p1 <- RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "a", "a", numeric(),
    type = "lines", lib_index = 1, total_libs = 1
  )
  gene_plot <- RiboCrypt:::geneModelPanelPlotly(gene_dt)

  polished <- suppressWarnings(RiboCrypt:::browser_legend_cleanup(
    plotly::subplot(list(p1, gene_plot), nrows = 2, shareX = TRUE, titleY = TRUE, titleX = TRUE)
  ))

  legend_traces <- Filter(function(tr) isTRUE(tr$showlegend), polished$x$data)
  legend_names <- vapply(legend_traces, function(tr) as.character(if (is.null(tr$name)) "" else tr$name), character(1))

  expect_equal(sort(legend_names[nzchar(legend_names)]), c("0", "1", "2", "id"))
})

test_that("fast_subplot_shared_x keeps browser hover closest like plotly subplot", {
  profile <- data.table::data.table(
    position = rep(1:4, each = 3),
    count = c(1, 2, 3, 2, 1, 2, 3, 2, 1, 1, 3, 2),
    frame = factor(rep(0:2, 4))
  )
  gene_dt <- data.table::data.table(
    gene_names = c("txA", "txA"),
    rect_starts = c(1, 8),
    rect_ends = c(5, 12),
    labels_locations = c(3, 10),
    layers = c(1, 1),
    type = c("cds", "cds"),
    cols = c("#F8766D", "#F8766D")
  )

  coverage_plot <- RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "a", "a", numeric(),
    type = "lines", lib_index = 1, total_libs = 1
  )
  gene_plot <- RiboCrypt:::geneModelPanelPlotly(gene_dt)

  old_subplot <- suppressWarnings(plotly::subplot(
    list(coverage_plot, gene_plot),
    nrows = 2,
    shareX = TRUE,
    titleY = TRUE,
    titleX = TRUE
  ))
  merged <- RiboCrypt:::fast_subplot_shared_x(
    list(coverage_plot, gene_plot),
    nrows = 2,
    heights = c(0.5, 0.5),
    shareX = TRUE,
    titleY = TRUE,
    titleX = TRUE
  )

  expect_identical(old_subplot$x$layout$hovermode, "closest")
  expect_identical(merged$x$layout$hovermode, "closest")
  expect_false(identical(merged$x$layout$hovermode, "x unified"))

  frame_traces <- Filter(function(tr) {
    !is.null(tr$name) && as.character(tr$name[[1]]) %in% c("0", "1", "2") &&
      isTRUE(tr$showlegend)
  }, merged$x$data)
  frame_hover_templates <- vapply(frame_traces, function(tr) {
    paste(tr$hovertemplate, collapse = "\n")
  }, character(1))

  expect_length(frame_traces, 3)
  expect_true(all(grepl("frame: %\\{fullData.name\\}", frame_hover_templates)))
  expect_true(any(vapply(
    merged$x$data,
    function(tr) identical(tr$legendgroup, "id"),
    logical(1)
  )))
})

test_that("fast_subplot_shared_x reuses already built plotly widgets", {
  p1 <- plotly::plotly_build(
    plotly::plot_ly(x = 1:3, y = 1:3, type = "scatter", mode = "lines") %>%
      plotly::layout(
        shapes = list(list(type = "line", x0 = 1, x1 = 3, y0 = 2, y1 = 2))
      )
  )
  p2 <- plotly::plotly_build(
    plotly::plot_ly(x = 1:3, y = 3:1, type = "scatter", mode = "lines")
  )

  testthat::local_mocked_bindings(
    plotly_build = function(...) stop("plotly_build should not be called"),
    .package = "plotly"
  )

  merged <- RiboCrypt:::fast_subplot_shared_x(
    list(p1, p2),
    nrows = 2,
    heights = c(0.5, 0.5),
    shareX = TRUE,
    titleY = TRUE,
    titleX = TRUE
  )

  expect_length(merged$x$data, 2)
  expect_identical(merged$x$data[[1]]$xaxis, "x")
  expect_identical(merged$x$data[[1]]$yaxis, "y")
  expect_identical(merged$x$data[[2]]$xaxis, "x")
  expect_identical(merged$x$data[[2]]$yaxis, "y2")
  expect_equal(unname(merged$x$layout$yaxis$domain), c(0.5, 1))
  expect_equal(unname(merged$x$layout$yaxis2$domain), c(0, 0.5))
  expect_identical(merged$x$layout$shapes[[1]]$yref, "y")
})

test_that("fast_subplot_shared_x preserves AA codon traces and avoids inflated right margin", {
  sequence <- Biostrings::DNAString("ATGATGATGATGATGATG")
  hits <- RiboCrypt:::createSeqPanelPattern(
    sequence,
    start_codons = "ATG",
    stop_codons = c("TAA", "TAG", "TGA")
  )

  aa_plot <- RiboCrypt:::automateTicksAA(
    RiboCrypt:::plotAASeqPanelPlotly(hits, sequence, frame_colors = "R")
  )
  nt_plot <- RiboCrypt:::ntSeqPanelPlotly(sequence)
  gene_plot <- RiboCrypt:::automateTicksGMP(
    RiboCrypt:::geneModelPanelPlotly(data.table::data.table(
      gene_names = c("txA", "txA"),
      rect_starts = c(1, 12),
      rect_ends = c(8, 20),
      labels_locations = c(4, 16),
      layers = c(1L, 1L),
      type = c("cds", "cds"),
      cols = c("#F8766D", "#F8766D")
    ))
  )

  merged <- RiboCrypt:::fast_subplot_shared_x(
    list(nt_plot, gene_plot, aa_plot),
    nrows = 3,
    heights = c(1 / 3, 1 / 3, 1 / 3),
    shareX = TRUE,
    titleY = TRUE,
    titleX = TRUE
  )

  line_colors <- vapply(
    merged$x$data,
    function(tr) if (is.null(tr$line$color)) NA_character_ else as.character(tr$line$color),
    character(1)
  )

  expect_true("white" %in% line_colors)
  expect_true("black" %in% line_colors)
  expect_identical(if (is.null(merged$x$layout$margin$r)) 0 else merged$x$layout$margin$r, 0)
  expect_lte(length(merged$x$attrs), length(merged$x$data))
  expect_null(merged$x$visdat)
})

test_that("ntSeqPanelPlotly reuses template x-axis layout without mutating template", {
  template <- RiboCrypt:::ntSeqPanelPlotlyTemplate()

  p <- RiboCrypt:::ntSeqPanelPlotly(Biostrings::DNAString("ATGATG"), template = template)

  expect_equal(unname(p$x$layout$xaxis$range), c(1, 6))
  expect_equal(unname(template$x$layout$xaxis$range), c(1, 1))
})

test_that("multiOmicsPlot_bottom_panels uses nt sequence plotly template", {
  display_range <- tx[1]
  template <- RiboCrypt:::ntSeqPanelPlotlyTemplate()
  aa_template <- RiboCrypt:::aaSeqPanelPlotlyTemplate()

  panels <- RiboCrypt:::multiOmicsPlot_bottom_panels(
    reference_sequence = ORFik::findFa(df),
    display_range = display_range,
    annotation = cds,
    start_codons = "ATG",
    stop_codons = c("TAA", "TAG", "TGA"),
    custom_motif = NULL,
    custom_regions = NULL,
    viewMode = "tx",
    tx_annotation = tx[1],
    collapse_intron_flank = 100,
    frame_colors = "R",
    templates = list(
      nt_seq_panel_plotly = template,
      aa_seq_panel_plotly = aa_template
    )
  )

  expect_equal(
    unname(panels$seq_nt_panel$x$layout$xaxis$range),
    c(1, Biostrings::nchar(panels$target_seq))
  )
  expect_equal(unname(template$x$layout$xaxis$range), c(1, 1))
  expect_equal(
    vapply(panels$seq_panel$x$layout$shapes, function(shape) shape$x1, numeric(1)),
    rep(Biostrings::nchar(panels$target_seq), 3)
  )
  expect_equal(vapply(aa_template$x$layout$shapes, function(shape) shape$x1, numeric(1)), rep(1, 3))
})

test_that("browser_plot_final_layout_polish keeps x ticks only on bottom shared axis", {
  p <- plotly::subplot(
    plotly::plot_ly(x = 1:3, y = 1:3, type = "scatter", mode = "lines"),
    plotly::plot_ly(x = 1:3, y = 3:1, type = "scatter", mode = "lines"),
    nrows = 2,
    shareX = TRUE,
    titleX = TRUE
  )

  polished <- RiboCrypt:::browser_plot_final_layout_polish(
    p,
    plot_name = "default",
    display_range = GenomicRanges::GRangesList(
      tx = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 10), "+")
    ),
    width = NULL,
    height = NULL,
    export.format = "svg",
    plot_title = NULL,
    zoom_range = NULL,
    proportions = c(0.5, 0.5)
  )

  expect_true(isTRUE(polished$x$layout$xaxis$visible))
  expect_true(isTRUE(polished$x$layout$xaxis$showticklabels))
  expect_identical(polished$x$layout$xaxis$title$text, "position [nt]")
  expect_plot_xaxis_range(polished, c(1, 10))
  expect_identical(polished$x$layout$legend$x, 1.02)
  expect_identical(polished$x$layout$legend$xanchor, "left")
  expect_identical(polished$x$layout$legend$y, 0.92)
  expect_identical(polished$x$layout$legend$yanchor, "top")
  expect_identical(polished$x$layout$legend$orientation, "v")
})

test_that("browser_plot_final_layout_polish applies zoom_range to non-default shared axes", {
  testthat::local_mocked_bindings(
    lineDeSimplify = function(plot) plot,
    .package = "RiboCrypt"
  )

  p <- plotly::plot_ly(x = 1:100, y = 1:100, type = "scatter", mode = "lines")
  p$x$layout$xaxis <- list(anchor = "y", domain = c(0, 1))
  p$x$layout$xaxis2 <- list(anchor = "y2", domain = c(0, 1))
  p$x$layout$yaxis <- list(domain = c(0.4, 1))
  p$x$layout$yaxis2 <- list(domain = c(0, 0.3))

  polished <- RiboCrypt:::browser_plot_final_layout_polish(
    p,
    plot_name = "default",
    display_range = GenomicRanges::GRangesList(
      tx = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 100), "+")
    ),
    width = NULL,
    height = NULL,
    export.format = "svg",
    plot_title = NULL,
    zoom_range = c(20, 60),
    proportions = c(0.7, 0.3)
  )

  expect_equal(unname(polished$x$layout$xaxis$range), c(20, 60))
  expect_equal(unname(polished$x$layout$xaxis2$range), c(20, 60))
  expect_false(isTRUE(polished$x$layout$xaxis$visible))
  expect_true(isTRUE(polished$x$layout$xaxis2$visible))
  expect_identical(polished$x$layout$xaxis2$title$text, "position [nt]")
})

test_that("browser_legend_cleanup keeps one legend item per shared frame", {
  profile <- data.table::data.table(
    position = 1:6,
    count = c(1, 2, 3, 2, 1, 0),
    frame = factor(c(0, 1, 2, 0, 1, 2))
  )

  p1 <- RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "a", "a", numeric(),
    type = "lines", lib_index = 1, total_libs = 2
  )
  p2 <- RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "b", "b", numeric(),
    type = "lines", lib_index = 2, total_libs = 2
  )

  polished <- RiboCrypt:::browser_legend_cleanup(
    plotly::subplot(list(p1, p2), nrows = 2, shareX = TRUE, titleY = TRUE, titleX = TRUE)
  )

  legend_traces <- Filter(function(tr) isTRUE(tr$showlegend), polished$x$data)
  legend_names <- vapply(legend_traces, function(tr) as.character(if (is.null(tr$name)) "" else tr$name), character(1))

  expect_equal(sort(legend_names[nzchar(legend_names)]), c("0", "1", "2"))
})

test_that("browser y-axis density and fonts scale with visible library count", {
  library_counts <- c(1L, 2L, 3L, 4L, 8L, 20L, 40L, 60L)

  expect_identical(
    vapply(library_counts, RiboCrypt:::browser_y_tick_count, integer(1)),
    c(3L, 3L, 2L, 1L, 1L, 1L, 1L, 1L)
  )
  expect_identical(
    vapply(library_counts, RiboCrypt:::browser_y_tick_font_size, integer(1)),
    c(14L, 13L, 13L, 11L, 11L, 9L, 7L, 6L)
  )
  expect_identical(
    vapply(library_counts, RiboCrypt:::browser_y_title_font_size, integer(1)),
    c(16L, 14L, 12L, 12L, 10L, 9L, 7L, 6L)
  )

  expect_identical(RiboCrypt:::browser_library_count(integer()), 1L)
  expect_identical(RiboCrypt:::browser_library_count(NA_integer_), 1L)
  expect_identical(RiboCrypt:::browser_library_count(0), 1L)
})

test_that("browser y-axis ticks are explicit, non-zero and near the track maximum", {
  expect_equal(RiboCrypt:::browser_y_ticks(97, 1)$values, c(30, 60, 90))
  expect_equal(RiboCrypt:::browser_y_ticks(97, 3)$values, c(40, 80))
  expect_equal(RiboCrypt:::browser_y_ticks(97, 4)$values, 80)
  expect_equal(
    RiboCrypt:::browser_y_ticks(0, 12),
    list(values = 1, text = "1", range = c(0, 1.08))
  )

  maxima <- c(1e-6, 0.03, 0.2, 1, 2, 4, 7, 11, 47, 97, 173,
              999, 1234, 47000, 8e6, 1e12)
  for (library_count in c(1L, 2L, 3L, 4L, 8L, 20L)) {
    for (maximum in maxima) {
      ticks <- RiboCrypt:::browser_y_ticks(maximum, library_count)
      expect_length(ticks$values, RiboCrypt:::browser_y_tick_count(library_count))
      expect_true(all(is.finite(ticks$values)))
      expect_true(all(ticks$values > 0))
      expect_true(all(diff(ticks$values) > 0))
      expect_gte(max(ticks$values) / maximum, 0.78)
      expect_lte(max(ticks$values) / maximum, 1.1)
      expect_gt(ticks$range[[2]], maximum)
      expect_gt(ticks$range[[2]], max(ticks$values))
      expect_false(any(ticks$text == "0" | ticks$text == ""))
    }
  }
})

test_that("integer coverage uses positive integer ticks without losing small ranges", {
  expect_equal(RiboCrypt:::browser_y_ticks(3, 6, TRUE)$values, 2)
  expect_equal(RiboCrypt:::browser_y_ticks(0.8, 6, TRUE)$values, 1)
  expect_equal(RiboCrypt:::browser_y_ticks(3, 1, TRUE)$values, 1:3)
  expect_equal(RiboCrypt:::browser_y_ticks(2, 1, TRUE)$values, 1:2)
  expect_equal(RiboCrypt:::browser_y_ticks(3, 6, FALSE)$values, 2.5)

  expect_true(RiboCrypt:::browser_track_has_integer_counts(
    data.table::data.table(count = c(0, 1, 2, 3))
  ))
  expect_false(RiboCrypt:::browser_track_has_integer_counts(
    data.table::data.table(count = c(0, 0.5, 2, 3))
  ))
  expect_false(RiboCrypt:::browser_track_has_integer_counts(
    data.table::data.table(count = c(NA_real_, Inf))
  ))

  for (library_count in c(1L, 2L, 3L, 4L, 6L, 20L)) {
    for (maximum in c(1:20, 97, 1000, 1e12)) {
      ticks <- RiboCrypt:::browser_y_ticks(
        maximum, library_count, integer_only = TRUE
      )
      expect_length(
        ticks$values,
        min(RiboCrypt:::browser_y_tick_count(library_count), maximum)
      )
      expect_true(all(ticks$values >= 1))
      expect_true(all(ticks$values <= maximum))
      expect_true(all(ticks$values %% 1 == 0))
      expect_true(all(diff(ticks$values) > 0))
      expect_gt(ticks$range[[2]], maximum)
      expect_gt(ticks$range[[2]], max(ticks$values))
    }
  }
})

test_that("browser y-axis labels use compact readable units", {
  values <- c(8e-7, 0.3, 1200, 1.2e6, 2e9, 3e12)
  expect_identical(
    vapply(values, RiboCrypt:::browser_format_y_tick, character(1)),
    c("8e-7", "0.3", "1.2k", "1.2M", "2B", "3T")
  )
})

test_that("browser track maxima match regular and stacked rendering", {
  profile <- data.table::data.table(
    position = rep(1:2, each = 3),
    count = c(10, 20, 30, 4, 5, 6),
    frame = factor(rep(0:2, 2))
  )

  expect_equal(RiboCrypt:::browser_track_y_max(profile, "lines"), 30)
  expect_equal(RiboCrypt:::browser_track_y_max(profile, "stacks"), 60)
  expect_equal(
    RiboCrypt:::browser_track_y_max(
      data.table::data.table(position = 1:2, count = c(NA_real_, Inf)),
      "lines"
    ),
    0
  )
})

test_that("coverage plots keep requested ticks in range and allow y zoom", {
  make_coverage_plot <- function(maximum, total_libs, label = "library") {
    profile <- data.table::data.table(
      position = rep(1:12, each = 3),
      count = rep(seq(0, maximum, length.out = 12), each = 3),
      frame = factor(rep(0:2, 12))
    )
    plotly::plotly_build(RiboCrypt:::createSinglePlot(
      profile, TRUE, "R", NULL, label, label, numeric(),
      type = "lines", lib_index = 1, total_libs = total_libs
    ))
  }

  expected_tick_counts <- c(`1` = 3L, `2` = 3L, `3` = 2L,
                            `4` = 1L, `12` = 1L)
  for (library_count in as.integer(names(expected_tick_counts))) {
    built <- make_coverage_plot(97, library_count)
    axis <- built$x$layout$yaxis
    expect_identical(axis$tickmode, "array")
    expect_length(axis$tickvals, expected_tick_counts[[as.character(library_count)]])
    expect_false(any(axis$tickvals == 0))
    expect_identical(axis$autorange, FALSE)
    expect_identical(axis$fixedrange, FALSE)
    expect_identical(axis$showticklabels, TRUE)
    expect_gt(axis$range[[2]], max(97, axis$tickvals))
  }

  zero_plot <- make_coverage_plot(0, 4)
  expect_equal(as.numeric(zero_plot$x$layout$yaxis$tickvals), 1)
  expect_identical(as.character(zero_plot$x$layout$yaxis$ticktext), "1")
})

test_that("dense browser axes retain one per-library tick and separated labels", {
  maxima <- c(97, 173, 7, 1234, 2, 47000, 0.3, 8e6)
  plots <- lapply(seq_along(maxima), function(i) {
    profile <- data.table::data.table(
      position = rep(1:12, each = 3),
      count = rep(seq(0, maxima[[i]], length.out = 12), each = 3),
      frame = factor(rep(0:2, 12))
    )
    RiboCrypt:::createSinglePlot(
      profile, TRUE, "R", NULL, i, paste("Library", i), numeric(),
      type = "lines", lib_index = i, total_libs = length(maxima)
    )
  })

  merged <- RiboCrypt:::fast_subplot_shared_x(
    plots,
    nrows = length(plots),
    heights = rep(1 / length(plots), length(plots)),
    shareX = TRUE,
    titleY = TRUE,
    titleX = TRUE
  )
  axes <- lapply(seq_along(maxima), function(i) {
    merged$x$layout[[if (i == 1L) "yaxis" else paste0("yaxis", i)]]
  })

  expect_true(all(vapply(axes, function(axis) length(axis$tickvals) == 1L,
                         logical(1))))
  expect_true(all(vapply(axes, function(axis) axis$tickvals[[1]] > 0,
                         logical(1))))
  expect_equal(
    vapply(axes, function(axis) axis$tickvals[[1]], numeric(1)),
    c(80, 150, 6, 1000, 2, 40000, 0.25, 8e6)
  )
  expect_equal(
    vapply(merged$x$layout$annotations, `[[`, character(1), "yref"),
    c("y domain", paste0("y", 2:8, " domain"))
  )
  expect_true(all(vapply(
    merged$x$layout$annotations,
    function(annotation) annotation$xshift < 0,
    logical(1)
  )))
  expect_equal(
    unique(vapply(merged$x$layout$annotations, `[[`, numeric(1), "xshift")),
    -52
  )
  expect_equal(
    unique(vapply(merged$x$layout$annotations, `[[`, numeric(1), "x")),
    0
  )
})

test_that("six-library indexes stay aligned across integer and decimal axes", {
  counts <- list(
    c(0, 1, 2, 3),
    c(0, 0, 1),
    c(0, 2, 7),
    c(0, 0.5, 1.5, 3),
    c(0, 0.2, 0.8),
    c(0, 0.5, 2.5)
  )
  plots <- lapply(seq_along(counts), function(i) {
    profile <- data.table::data.table(
      position = seq_along(counts[[i]]),
      count = counts[[i]]
    )
    RiboCrypt:::createSinglePlot(
      profile, FALSE, "R", NULL, i, paste("Library", i), numeric(),
      type = "lines", lib_index = i, total_libs = length(counts)
    )
  })

  merged <- RiboCrypt:::fast_subplot_shared_x(
    plots,
    nrows = length(plots),
    heights = rep(1 / length(plots), length(plots)),
    shareX = TRUE,
    titleY = TRUE,
    titleX = TRUE
  )
  axes <- lapply(seq_along(counts), function(i) {
    merged$x$layout[[if (i == 1L) "yaxis" else paste0("yaxis", i)]]
  })

  expect_equal(
    vapply(axes, function(axis) axis$tickvals[[1]], numeric(1)),
    c(2, 1, 6, 2.5, 0.8, 2)
  )
  expect_true(all(vapply(
    axes[1:3],
    function(axis) axis$tickvals[[1]] %% 1 == 0,
    logical(1)
  )))
  expect_identical(
    vapply(merged$x$layout$annotations, `[[`, numeric(1), "xshift"),
    rep(-52, 6)
  )
  expect_identical(
    vapply(merged$x$layout$annotations, `[[`, numeric(1), "x"),
    rep(0, 6)
  )
  expect_equal(
    vapply(merged$x$layout$annotations, `[[`, character(1), "yref"),
    c("y domain", paste0("y", 2:6, " domain"))
  )
})

test_that("createSinglePlot uses native plotly traces for supported track types", {
  profile <- data.table::data.table(
    position = rep(1:4, each = 3),
    count = c(1, 2, 3, 2, 1, 2, 3, 2, 1, 1, 3, 2),
    frame = factor(rep(0:2, 4))
  )

  line_plot <- plotly::plotly_build(RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "a", "a", numeric(),
    type = "lines", lib_index = 1, total_libs = 2
  ))
  line_traces <- Filter(function(tr) isTRUE(tr$showlegend), line_plot$x$data)
  expect_true(length(line_traces) >= 3)
  expect_true(all(vapply(line_traces, function(tr) identical(tr$type, "scatter"), logical(1))))
  expect_true(all(vapply(line_traces, function(tr) identical(tr$mode, "lines"), logical(1))))
  expect_true(all(vapply(line_traces, function(tr) any(grepl("%\\{x:\\.0f\\}", tr$hovertemplate)), logical(1))))

  column_plot <- plotly::plotly_build(RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "a", "a", numeric(),
    type = "columns", lib_index = 1, total_libs = 2
  ))
  column_traces <- Filter(function(tr) isTRUE(tr$showlegend), column_plot$x$data)
  expect_true(all(vapply(column_traces, function(tr) identical(tr$type, "scattergl"), logical(1))))
  expect_true(all(vapply(column_traces, function(tr) identical(tr$mode, "lines"), logical(1))))
  expect_true(all(vapply(column_traces, function(tr) identical(tr$line$simplify, FALSE), logical(1))))
  expect_true(all(vapply(column_traces, function(tr) identical(tr$visible, "legendonly"), logical(1))))
  expect_true(all(vapply(column_traces, function(tr) identical(tr$meta$rc_columns_switch, "gl_subset"), logical(1))))
  hidden_column_line_traces <- Filter(function(tr) identical(tr$meta$rc_columns_switch, "line"), column_plot$x$data)
  expect_length(hidden_column_line_traces, 3)
  expect_true(all(vapply(hidden_column_line_traces, function(tr) identical(tr$visible, TRUE), logical(1))))
  expect_equal(vapply(hidden_column_line_traces, function(tr) length(tr$x), integer(1)), c(4L, 4L, 4L))

  column_gl_plot <- plotly::plotly_build(RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "a", "a", numeric(),
    type = "columns", lib_index = 1, total_libs = 2,
    templates = list(cov_panel_columns_plotly = RiboCrypt:::covPanelColumnsGLPlotlyTemplate())
  ))
  column_gl_traces <- Filter(function(tr) isTRUE(tr$showlegend), column_gl_plot$x$data)
  expect_true(all(vapply(column_gl_traces, function(tr) identical(tr$type, "scattergl"), logical(1))))
  expect_true(all(vapply(column_gl_traces, function(tr) identical(tr$mode, "lines"), logical(1))))
  expect_true(all(vapply(column_gl_traces, function(tr) identical(tr$line$simplify, FALSE), logical(1))))

  area_plot <- plotly::plotly_build(RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "a", "a", numeric(),
    type = "area", lib_index = 1, total_libs = 2
  ))
  area_traces <- Filter(function(tr) isTRUE(tr$showlegend), area_plot$x$data)
  expect_true(all(vapply(area_traces, function(tr) identical(tr$type, "scatter"), logical(1))))
  expect_true(all(vapply(area_traces, function(tr) identical(tr$fill, "tozeroy"), logical(1))))
  expect_true(all(vapply(area_traces, function(tr) {
    if (!grepl("^#[0-9A-Fa-f]{8}$", tr$fillcolor)) return(FALSE)
    alpha_hex <- substr(tr$fillcolor, 8, 9)
    alpha <- strtoi(alpha_hex, base = 16) / 255
    alpha >= 0.58 && alpha <= 0.62
  }, logical(1))))

  stack_plot <- plotly::plotly_build(RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "a", "a", numeric(),
    type = "stacks", lib_index = 1, total_libs = 2
  ))
  stack_traces <- Filter(function(tr) isTRUE(tr$showlegend), stack_plot$x$data)
  expect_true(all(vapply(stack_traces, function(tr) identical(tr$type, "scatter"), logical(1))))
  expect_true(all(vapply(stack_traces, function(tr) identical(tr$stackgroup, "coverage"), logical(1))))

  heatmap_plot <- plotly::plotly_build(RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "a", "a", numeric(),
    type = "heatmap", lib_index = 1, total_libs = 2
  ))
  expect_identical(heatmap_plot$x$data[[1]]$type, "heatmap")
  expect_false(isTRUE(heatmap_plot$x$data[[1]]$showscale))
})

test_that("multiOmicsPlot_all_track_plots assigns distinct lib_index groups for multiple column tracks", {
  profiles <- list(
    data.table::data.table(
      position = rep(1:4, each = 3),
      count = c(1, 2, 3, 2, 1, 2, 3, 2, 1, 1, 3, 2),
      frame = factor(rep(0:2, 4))
    ),
    data.table::data.table(
      position = rep(1:4, each = 3),
      count = c(2, 1, 2, 3, 2, 1, 1, 3, 2, 2, 2, 1),
      frame = factor(rep(0:2, 4))
    )
  )

  track_panel <- RiboCrypt:::multiOmicsPlot_all_track_plots(
    profiles = profiles,
    withFrames = c(TRUE, TRUE),
    frame_colors = "R",
    colors = c(NA, NA),
    ylabels = c("lib1", "lib2"),
    ylabels_full_name = c("lib1", "lib2"),
    lines = numeric(),
    frames_type = "columns",
    summary_track = FALSE,
    summary_track_type = "columns",
    BPPARAM = BiocParallel::SerialParam(),
    templates = list(cov_panel_columns_plotly = RiboCrypt:::covPanelColumnsPlotlyTemplate())
  )

  expect_length(track_panel$plots, 2)
  group_ids <- vapply(track_panel$plots, function(plot) plot$x$data[[1]]$meta$rc_columns_group, character(1))
  expect_equal(group_ids, c("track_1", "track_2"))
})

test_that("createSinglePlot reuses framed coverage template for line tracks", {
  profile <- data.table::data.table(
    position = rep(1:4, each = 3),
    count = c(1, 2, 3, 2, 1, 2, 3, 2, 1, 1, 3, 2),
    frame = factor(rep(0:2, 4))
  )
  template <- RiboCrypt:::covPanelWithFramesPlotlyTemplate()

  p <- RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "a", "a", numeric(),
    type = "lines", lib_index = 1, total_libs = 2,
    templates = list(cov_panel_with_frames_plotly = template)
  )
  built <- plotly::plotly_build(p)

  expect_equal(length(built$x$data), 4)
  expect_equal(vapply(built$x$data[1:3], function(tr) length(tr$x), integer(1)), c(4L, 4L, 4L))
  expect_equal(vapply(template$x$data, function(tr) length(tr$x), integer(1)), c(1L, 1L, 1L))
})

test_that("createSinglePlot reuses non-framed coverage template for line tracks", {
  profile <- data.table::data.table(
    position = 1:4,
    count = c(1, 2, 3, 2)
  )
  template <- RiboCrypt:::covPanelWithoutFramesPlotlyTemplate()

  p <- RiboCrypt:::createSinglePlot(
    profile, FALSE, "R", "#4C78A8", "a", "a", numeric(),
    type = "lines", lib_index = 1, total_libs = 2,
    templates = list(cov_panel_without_frames_plotly = template)
  )
  built <- plotly::plotly_build(p)

  expect_true(length(built$x$data) >= 2)
  expect_equal(as.numeric(built$x$data[[1]]$x), 1:4)
  expect_equal(as.numeric(built$x$data[[1]]$y), c(1, 2, 3, 2))
  expect_identical(length(template$x$data[[1]]$x), 1L)
})

test_that("createSinglePlot reuses column coverage template", {
  profile <- data.table::data.table(
    position = rep(1:4, each = 3),
    count = c(1, 2, 3, 2, 1, 2, 3, 2, 1, 1, 3, 2),
    frame = factor(rep(0:2, 4))
  )
  template <- RiboCrypt:::covPanelColumnsPlotlyTemplate()

  p <- RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "a", "a", numeric(),
    type = "columns", lib_index = 1, total_libs = 2,
    templates = list(cov_panel_columns_plotly = template)
  )
  built <- plotly::plotly_build(p)

  expect_true(all(vapply(built$x$data[1:3], function(tr) identical(tr$type, "scattergl"), logical(1))))
  expect_true(all(vapply(built$x$data[1:3], function(tr) identical(tr$visible, "legendonly"), logical(1))))
  expect_equal(vapply(built$x$data[1:3], function(tr) length(tr$x), integer(1)), c(1L, 1L, 1L))
  expect_true(all(vapply(built$x$data[4:6], function(tr) identical(tr$type, "scatter"), logical(1))))
  expect_true(all(vapply(built$x$data[4:6], function(tr) identical(tr$visible, TRUE), logical(1))))
  expect_equal(vapply(built$x$data[4:6], function(tr) length(tr$x), integer(1)), c(4L, 4L, 4L))
  expect_equal(vapply(template$x$data, function(tr) length(tr$x), integer(1)), rep(1L, 6))
})

test_that("createSinglePlot reuses GL column coverage template", {
  profile <- data.table::data.table(
    position = rep(1:4, each = 3),
    count = c(1, 2, 3, 2, 1, 2, 3, 2, 1, 1, 3, 2),
    frame = factor(rep(0:2, 4))
  )
  template <- RiboCrypt:::covPanelColumnsGLPlotlyTemplate()

  p <- RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "a", "a", numeric(),
    type = "columns", lib_index = 1, total_libs = 2,
    templates = list(cov_panel_columns_plotly = template)
  )
  built <- plotly::plotly_build(p)

  expect_true(all(vapply(built$x$data[1:3], function(tr) identical(tr$type, "scattergl"), logical(1))))
  expect_true(all(vapply(built$x$data[1:3], function(tr) identical(tr$mode, "lines"), logical(1))))
  expect_equal(vapply(template$x$data, function(tr) length(tr$x), integer(1)), c(1L, 1L, 1L))
})

test_that("browser_plot_final_layout_polish adds a render hook for column zoom switching", {
  p <- plotly::subplot(
    list(
      RiboCrypt:::createSinglePlot(
        data.table::data.table(
          position = rep(1:4, each = 3),
          count = c(1, 2, 3, 2, 1, 2, 3, 2, 1, 1, 3, 2),
          frame = factor(rep(0:2, 4))
        ),
        TRUE, "R", NULL, "a", "a", numeric(),
        type = "columns", lib_index = 1, total_libs = 1
      )
    ),
    nrows = 1, shareX = TRUE, titleY = TRUE, titleX = TRUE
  )

  polished <- RiboCrypt:::browser_plot_final_layout_polish(
    p, "default", tx[1], NULL, NULL, "svg", NULL, numeric(0), 1
  )

  render_hooks <- polished$jsHooks$render
  expect_true(length(render_hooks) >= 2)
  render_code <- paste(vapply(render_hooks, `[[`, character(1), "code"), collapse = "\n")
  expect_match(render_code, "gl_subset")
  expect_match(render_code, "buildSegments")
  expect_match(render_code, "getGlLineWidth")
  expect_match(render_code, "line\\.width")
  expect_match(render_code, "hoverinfo")
  expect_match(render_code, "hovertemplate")
  expect_match(render_code, "%\\{text\\}<extra></extra>")
  expect_match(render_code, "max_x")
  expect_match(render_code, "clampRange")
})


test_that("createSinglePlot reuses area coverage template", {
  profile <- data.table::data.table(
    position = rep(1:4, each = 3),
    count = c(1, 2, 3, 2, 1, 2, 3, 2, 1, 1, 3, 2),
    frame = factor(rep(0:2, 4))
  )
  template <- RiboCrypt:::covPanelAreaPlotlyTemplate()

  p <- RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "a", "a", numeric(),
    type = "area", lib_index = 1, total_libs = 2,
    templates = list(cov_panel_area_plotly = template)
  )
  built <- plotly::plotly_build(p)

  expect_true(all(vapply(built$x$data[1:3], function(tr) identical(tr$fill, "tozeroy"), logical(1))))
  expect_equal(vapply(built$x$data[1:3], function(tr) length(tr$x), integer(1)), c(4L, 4L, 4L))
  expect_equal(vapply(template$x$data, function(tr) length(tr$x), integer(1)), c(1L, 1L, 1L))
})

test_that("createSinglePlot reuses heatmap coverage template", {
  profile <- data.table::data.table(
    position = rep(1:4, each = 3),
    count = c(1, 2, 3, 2, 1, 2, 3, 2, 1, 1, 3, 2),
    frame = factor(rep(0:2, 4))
  )
  template <- RiboCrypt:::covPanelHeatmapPlotlyTemplate()

  p <- RiboCrypt:::createSinglePlot(
    profile, TRUE, "R", NULL, "a", "a", numeric(),
    type = "heatmap", lib_index = 1, total_libs = 2,
    templates = list(cov_panel_heatmap_plotly = template)
  )
  built <- plotly::plotly_build(p)

  expect_identical(built$x$data[[1]]$type, "heatmap")
  expect_equal(as.numeric(built$x$data[[1]]$x), rep(1:4, each = 3))
  expect_identical(dim(built$x$data[[1]]$z), c(1L, 12L))
  expect_identical(length(template$x$data[[1]]$x), 1L)
})

test_that("getPlotAnimate produces native plotly animation frames", {
  profile <- data.table::data.table(
    position = rep(1:4, each = 3),
    count = c(1, 2, 3, 2, 1, 2, 3, 2, 1, 1, 3, 2),
    frame = factor(rep(0:2, 4))
  )
  profile_anim <- data.table::rbindlist(list(
    a = profile,
    b = data.table::copy(profile)[, count := count + 1L]
  ), idcol = "file")

  animate_plot <- suppressWarnings(plotly::plotly_build(
    RiboCrypt:::getPlotAnimate(profile_anim, TRUE, NULL, "R", "anim", numeric())
  ))

  expect_s3_class(animate_plot, "plotly")
  expect_equal(length(animate_plot$x$frames), 2)
  expect_identical(animate_plot$x$layout$yaxis$tickmode, "array")
  expect_length(animate_plot$x$layout$yaxis$tickvals, 3)
  expect_false(any(animate_plot$x$layout$yaxis$tickvals == 0))
  expect_identical(animate_plot$x$layout$yaxis$fixedrange, FALSE)
  expect_true(all(vapply(animate_plot$x$frames[[1]]$data, function(tr) identical(tr$type, "scatter"), logical(1))))
  expect_true(all(vapply(animate_plot$x$frames[[1]]$data, function(tr) any(grepl("%\\{x:\\.0f\\}", tr$hovertemplate)), logical(1))))
})

test_that("lineDeSimplify does not warn on animated plotly tracks", {
  profile <- data.table::data.table(
    position = rep(1:4, each = 3),
    count = c(1, 2, 3, 2, 1, 2, 3, 2, 1, 1, 3, 2),
    frame = factor(rep(0:2, 4))
  )
  profile_anim <- data.table::rbindlist(list(
    a = profile,
    b = data.table::copy(profile)[, count := count + 1L]
  ), idcol = "file")

  expect_no_warning(
    RiboCrypt:::lineDeSimplify(
      RiboCrypt:::getPlotAnimate(profile_anim, TRUE, NULL, "R", "anim", numeric())
    )
  )
})

test_that("browser column traces use SVG on phones", {
  profile <- data.table::data.table(position = 1:12,
    count = 1:12, frame = factor(rep(0:2, 4)))
  for (mobile in c(FALSE, TRUE)) {
    for (template in list(NULL, RiboCrypt:::covPanelColumnsPlotlyTemplate())) {
      plots <- RiboCrypt:::multiOmicsPlot_all_track_plots(
        list(profile), TRUE, "R", "black", "track", "track", numeric(),
        "columns", TRUE, "columns", BiocParallel::SerialParam(),
        templates = list(cov_panel_columns_plotly = template), is_cellphone = mobile
      )$plots
      for (plot in plots) {
        traces <- Filter(function(tr) identical(tr$meta$rc_columns_switch, "gl_subset"),
                         plotly::plotly_build(plot)$x$data)
        expect_length(traces, 3)
        expect_true(all(vapply(traces, function(tr) identical(tr$type,
          if (mobile) "scatter" else "scattergl"), logical(1))))
        expect_true(all(vapply(traces, function(tr) identical(tr$hovertemplate,
          "%{text}<extra></extra>"), logical(1))))
      }
    }
  }
  expect_true(RiboCrypt:::rc_is_cellphone_ua("Android"))
  expect_false(RiboCrypt:::rc_is_cellphone_ua("desktop"))
})

test_that("input_to_list ignores shinyjs::delay timers (cache key equal across sessions)", {
  s1 <- shiny::reactiveValues(gene = "ATF4", tx = "ENST00000337304",
                              `shinyjs-delay-a636697dbd55ba425bc6a88f988f1530` = 400L)
  s2 <- shiny::reactiveValues(gene = "ATF4", tx = "ENST00000337304",
                              `shinyjs-delay-39d4c69c85817bc2e17b41097acea9a3` = 400L,
                              `shinyjs-delay-8b0cdbac416e28753b9db500cc13d38e` = 150L)
  k1 <- shiny::isolate(RiboCrypt:::input_to_list(s1, list(userAgent = "x")))
  k2 <- shiny::isolate(RiboCrypt:::input_to_list(s2, list(userAgent = "x")))
  expect_false(any(startsWith(names(k1), "shinyjs-delay-")))
  expect_identical(k1, k2)
  # a real input still changes the key
  s3 <- shiny::reactiveValues(gene = "ATF4", tx = "ENST00000674920")
  expect_false(identical(k1, shiny::isolate(RiboCrypt:::input_to_list(s3, list(userAgent = "x")))))
})
