usage_raw <- function() {
  # transcript of 300 nt: translon 31-90 (60 nt), CDS 121-300 (180 nt); 6 libraries
  raw <- matrix(0L, nrow = 300, ncol = 6, dimnames = list(NULL, paste0("SRR", 1:6)))
  frame0 <- seq(31, 90, by = 3)             # 20 in-frame positions
  raw[frame0, 1] <- 3L                       # 60 P-sites, all in frame
  raw[frame0 + 1L, 2] <- 1L                  # 20 P-sites, all in frame +1
  raw[31:90, 3] <- 1L                        # 60 P-sites, uniform (1/3 in frame)
  cds0 <- seq(121, 300, by = 3)
  raw[cds0, 1] <- 2L; raw[cds0, 2] <- 1L; raw[121:300, 3] <- 1L   # CDS: 120, 60, 180
  raw[cds0[1:5], 4] <- 1L                    # 5 P-sites in the CDS: below the minimum
  raw[cds0, 5] <- 1L                         # CDS 60, translon 0 -> ratio 0
  raw
}

test_that("regions: separate, overlapping (non-overlapping parts) and internal translons", {
  r <- translon_usage_regions(IRanges::IRanges(31, 90), IRanges::IRanges(121, 300))
  expect_equal(c(r$translon_nt, r$cds_nt, r$overlap_nt, r$start, r$cds_start), c(60, 180, 0, 31, 121))
  expect_null(r$note)
  o <- translon_usage_regions(IRanges::IRanges(100, 150), IRanges::IRanges(121, 300))
  expect_equal(c(o$translon_nt, o$cds_nt, o$overlap_nt), c(21, 150, 30))
  expect_equal(IRanges::end(o$translon), 120L); expect_equal(IRanges::start(o$cds), 151L)
  expect_match(o$note, "non-overlapping")
  inside <- translon_usage_regions(IRanges::IRanges(150, 200), IRanges::IRanges(121, 300))
  expect_equal(inside$translon_nt, 0L); expect_match(inside$note, "inside the CDS")
  none <- translon_usage_regions(IRanges::IRanges(c(10, 50), c(20, 60)), NULL)
  expect_null(none$cds); expect_equal(none$translon_nt, 22L); expect_match(none$note, "no annotated CDS")
})

test_that("per-library densities, frames and ratios are exact; no pseudo-counts", {
  raw <- usage_raw()
  r <- translon_usage_regions(IRanges::IRanges(31, 90), IRanges::IRanges(121, 300))
  u <- translon_usage_table(raw, r, min_cds = 30)
  expect_equal(u$Run, colnames(raw))
  expect_equal(u$translon_psites, c(60, 20, 60, 0, 0, 0))
  expect_equal(u$cds_psites, c(120, 60, 180, 5, 60, 0))
  expect_equal(u$in_frame, c(60, 0, 20, 0, 0, 0))
  expect_equal(u$cds_in_frame, c(120, 60, 60, 5, 60, 0))
  expect_equal(u$ratio[1:3], c((60 / 60) / (120 / 180), (20 / 60) / (60 / 180), (60 / 60) / (180 / 180)))
  expect_true(is.na(u$ratio[4]))            # CDS below 30 P-sites: undefined, not 0
  expect_equal(u$ratio[5], 0)               # translon 0 with a covered CDS: a real 0
  expect_true(is.na(u$ratio[6]))
  inside <- translon_usage_table(raw, translon_usage_regions(IRanges::IRanges(150, 200), IRanges::IRanges(121, 300)))
  expect_true(all(is.na(inside$ratio)))
  expect_error(translon_usage_table(unname(raw), r), "unique Runs")
  # overlapping translon: only its non-overlapping part is counted
  o <- translon_usage_table(raw, translon_usage_regions(IRanges::IRanges(61, 150), IRanges::IRanges(121, 300)))
  expect_equal(o$translon_psites[3], 30)    # positions 61-90 of the uniform library
})

usage_libs <- function() {
  # 8 studies x 2 libraries per group; group B has ratio = ratio A * 2^effect
  set.seed(3)
  study <- rep(paste0("S", 1:8), each = 4)
  grp <- rep(c("a", "a", "b", "b"), 8)
  base <- rep(2^stats::rnorm(8, 0, 1), each = 4)
  ratio <- base * ifelse(grp == "b", 2, 1) * 2^stats::rnorm(32, 0, 0.05)
  data.table::data.table(Run = paste0("R", 1:32), study = study, sel = grp, ratio = ratio, initiation = FALSE,
                         group = "liver | X", inhibitor = "chx", translon_psites = 50, in_frame = 30, cds_psites = 100, cds_in_frame = 60)
}

test_that("groups are summarised over studies: log2 of the study's median ratio, zeros counted", {
  libs <- usage_libs()
  libs[study == "S8", ratio := 0]
  libs[Run == "R1", initiation := TRUE]
  g <- translon_usage_groups(libs, "group")
  expect_equal(nrow(g$studies), 7L)
  expect_equal(g$n_zero, 1L)
  expect_equal(g$n_libraries, 31L)                       # the initiation-inhibitor library is excluded
  expect_equal(translon_usage_groups(libs, "group", include_initiation = TRUE)$n_libraries, 32L)
  expect_equal(g$studies[study == "S2"]$value, log2(stats::median(libs[study == "S2"]$ratio)))
  expect_true(g$stats$box)
  by_sel <- translon_usage_groups(libs, stats::setNames(libs$sel, libs$Run), include_initiation = TRUE)
  expect_setequal(by_sel$stats$group, c("a", "b"))
  expect_equal(translon_usage_groups(libs, "inhibitor")$n_libraries, 32L)  # by inhibitor keeps them
  expect_null(translon_usage_groups(libs[0], "group")$stats)
})

test_that("paired-study bootstrap: covers the true difference, is reproducible, needs 5 shared studies", {
  libs <- usage_libs()
  groups <- list(a = libs[sel == "a"]$Run, b = libs[sel == "b"]$Run)
  before <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  p <- translon_usage_paired_diff(libs, groups)
  after <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  expect_identical(before, after)                        # the global RNG is not touched
  expect_equal(p$n_shared, 8L); expect_null(p$message)
  expect_true(p$lo <= 1 && p$hi >= 1)                    # true difference: log2(2) = 1
  expect_lt(p$hi - p$lo, 0.5)
  expect_equal(p$estimate, stats::median(p$diffs$diff))
  expect_equal(c(p$a, p$b), c("a", "b"))
  expect_identical(translon_usage_paired_diff(libs, groups)[c("estimate", "lo", "hi")], p[c("estimate", "lo", "hi")])
  # studies with only one group are not used; fewer than 5 shared studies -> message, no estimate
  few <- libs[study %in% c("S1", "S2", "S3", "S4") | sel == "a"]
  q <- translon_usage_paired_diff(few, list(a = few[sel == "a"]$Run, b = few[sel == "b"]$Run))
  expect_equal(q$n_shared, 4L); expect_match(q$message, "Too few studies"); expect_true(is.na(q$estimate))
  # a study whose group median is 0 has no log difference
  z <- data.table::copy(libs)[study == "S1" & sel == "b", ratio := 0]
  expect_equal(translon_usage_paired_diff(z, groups)$n_shared, 7L)
  expect_equal(translon_usage_paired_diff(z, groups)$n_both, 8L)
  expect_s3_class(translon_usage_paired_plot(p), "plotly")
  types <- vapply(plotly::plotly_build(translon_usage_paired_plot(p, TRUE))$x$data, function(t) t$type, character(1))
  expect_true(all(types == "scatter"))
})

test_that("headline numbers: seen counts, pooled frame share and its spread over studies", {
  u <- translon_usage_table(usage_raw(), translon_usage_regions(IRanges::IRanges(31, 90), IRanges::IRanges(121, 300)))
  meta <- data.frame(Run = paste0("SRR", c(1:5, 9)), BioProject = c("A", "A", "B", "B", "C", "Z"), TISSUE = "liver", CELL_LINE = "",
                     INHIBITOR = c("chx", "chx", "harr", "", "", ""), LIBRARYTYPE = "RFP")
  libs <- translon_usage_libraries(u, meta)
  expect_equal(nrow(libs), 5L); expect_equal(attr(libs, "n_no_metadata"), 1L)
  expect_equal(libs$initiation, c(FALSE, FALSE, TRUE, FALSE, FALSE))
  s <- translon_usage_stats(libs)
  expect_equal(c(s$n_libraries, s$n_seen, s$n_studies, s$n_studies_seen), c(5, 3, 3, 2))
  expect_equal(s$frame_pooled, 80 / 140)
  expect_equal(s$frame_studies, 2L)                      # studies with >= 30 P-sites in the translon
  expect_equal(s$frame_cds, sum(libs$cds_in_frame) / sum(libs$cds_psites))
  expect_equal(c(s$n_ratio, s$n_ratio_zero), c(4, 1))
})

test_that("usage server is lazy, joins by Run, compares two selection groups within studies", {
  raw <- usage_raw()
  meta <- data.frame(Run = paste0("SRR", 1:6), BioProject = c("A", "A", "B", "B", "C", "C"), TISSUE = "liver", CELL_LINE = "",
                     INHIBITOR = "chx", LIBRARYTYPE = "RFP")
  df <- ORFik::ORFik.template.experiment()
  loads <- 0L
  testthat::local_mocked_bindings(
    translon_usage_coverage = function(df, tx, tx_grl) { loads <<- loads + 1L; raw },
    translon_usage_map_regions = function(translon_gr, tx, tx_grl, cds_grl) translon_usage_regions(IRanges::IRanges(31, 90), IRanges::IRanges(121, 300)))
  testthat::local_mocked_bindings(loadRegion = function(df, part = "tx", ...) list(TX1 = 1), .package = "ORFik")
  row <- shiny::reactiveVal(data.table::data.table(ensembl_tx_name = "TX1", rc_row = 1L, coordinates = "1:1-9:+", ID = "pep9"))
  subset <- shiny::reactiveVal(NULL)
  org <- as.character(BiocGenerics::organism(df))
  shiny::testServer(translon_usage_server, args = list(id = "usage", row = row, ranges = shiny::reactive(list("x")),
                                                       collection = shiny::reactive(df), organism = shiny::reactive(org),
                                                       subset = subset, metadata = meta), {
    session$flushReact()
    expect_null(problem())
    expect_match(output$body$html, "Show usage across libraries")
    expect_equal(loads, 0L)                              # nothing loaded before the user asks
    session$setInputs(show = 1)
    u <- usage()
    expect_equal(loads, 1L)
    expect_equal(u$libs$Run, paste0("SRR", 1:6))
    expect_equal(u$libs$study, c("A", "A", "B", "B", "C", "C"))
    expect_match(output$tiles$html, "Seen")
    expect_null(paired())
    subset(rc_subset(list(one = c("SRR1", "SRR3"), two = c("SRR2", "SRR5")), org, label = "two groups")); session$flushReact()
    p <- paired()
    expect_equal(c(p$a, p$b), c("one", "two"))
    expect_match(p$message, "Too few studies")
    expect_match(output$paired$html, "Too few studies")
    session$setInputs(use_seen = 1)
    expect_setequal(rc_subset_runs(session$returned$subset_out()), c("SRR1", "SRR2", "SRR3"))
    row(NULL); session$flushReact()
    expect_equal(problem(), "Select a translon.")
  })
  # another organism's collection: explicit message, no data loaded
  shiny::testServer(translon_usage_server, args = list(id = "usage", row = row, ranges = shiny::reactive(list("x")),
                                                       collection = shiny::reactive(df), organism = shiny::reactive("Mus musculus"), metadata = meta), {
    row(data.table::data.table(ensembl_tx_name = "TX1", rc_row = 1L, coordinates = "1:1-9:+")); session$flushReact()
    expect_match(problem(), "active collection")
  })
})

test_that("translons without a pep ID are found by coordinates", {
  x <- data.table::data.table(ID = c("pep1", NA), coordinates = c("1:1-9:+", "2:5-50:-"))
  expect_equal(translon_request_row(x, "PEP1")$coordinates, "1:1-9:+")
  expect_equal(translon_request_row(x, "2:5-50:-")$coordinates, "2:5-50:-")
  expect_null(translon_request_row(x, "nope"))
})
