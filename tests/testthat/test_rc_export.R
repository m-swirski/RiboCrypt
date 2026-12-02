# Export with provenance (R/rc_export.R)
exp_meta <- function() data.table::data.table(Run = sprintf("SRR%02d", 1:8), BioProject = rep(c("P1", "P2", "P3", "P4"), 2),
                                              INHIBITOR = rep(c("chx", "frozen"), each = 4))

test_that("methods text: no selection, one group, two groups", {
  m <- exp_meta()
  p0 <- rc_export_provenance(page = "Atlas in numbers", sentence = "Libraries per tissue", collection = "all_samples-Homo_sapiens",
                             organism = "Homo sapiens", n_libraries = 5386L, n_studies = 512L)
  t0 <- rc_export_methods_text(p0)
  expect_match(t0, "^RiboCrypt [0-9.]+ \\(")
  expect_match(t0, "Homo sapiens, collection all_samples-Homo_sapiens: 5,386 libraries from 512 studies \\(no selection: all libraries\\)\\.")
  expect_match(t0, "Libraries per tissue\\.$")
  expect_false(grepl("View:", t0))

  one <- rc_subset(m$Run[1:3], "Homo sapiens", source = "upload", label = "My runs")
  t1 <- rc_export_methods_text(rc_export_provenance(page = "X", collection = "all_samples-Homo_sapiens", subset = one, metadata = m))
  expect_match(t1, "3 libraries from 3 studies \\(selection 'My runs': uploaded Run list\\)")
  expect_false(grepl("groups:", t1))

  two <- rc_subset_from_metadata(m, "Homo sapiens", filters = list(INHIBITOR = c("chx", "frozen")), split = "INHIBITOR", label = "Inhibitor")
  p2 <- rc_export_provenance(page = "Global", sentence = "Stop codon peak per library", collection = "all_samples-Homo_sapiens",
                             subset = two, metadata = m, normalisation = "CPM (gene-level mRNA total)",
                             request = rc_view_request("global", two))
  l <- rc_export_link(p2, base = "https://ribocrypt.org")
  t2 <- rc_export_methods_text(p2, l$url, l$complete)
  expect_match(t2, "8 libraries from 4 studies")
  expect_match(t2, "selection 'Inhibitor': metadata filter; INHIBITOR = chx, frozen; split by INHIBITOR; groups: chx n=4, frozen n=4")
  expect_match(t2, "Normalisation: CPM \\(gene-level mRNA total\\)\\.")
  expect_match(t2, "View: https://ribocrypt.org\\?level=global")
  # the link reopens the same selection
  back <- app_share_link_parse(l$url)
  expect_setequal(rc_subset_runs(back$request$subset), m$Run)
  expect_identical(back$collection, "all_samples-Homo_sapiens")
  expect_true(l$complete)
})

test_that("large selections are flagged, restricted data is named and gets no R snippet", {
  runs <- sprintf("SRR%07d", sample(1e6, 6000))
  big <- rc_subset(runs, "Homo sapiens", label = "big")
  p <- rc_export_provenance(page = "X", collection = "all_samples-Homo_sapiens", subset = big, request = rc_view_request("global", big))
  l <- rc_export_link(p)
  expect_false(l$complete)
  expect_match(rc_export_methods_text(p, l$url, l$complete), "too large for the link")
  r <- rc_export_provenance(page = "Translation", collection = "all_samples-Homo_sapiens", restricted = TRUE)
  expect_match(rc_export_methods_text(r), "restricted data")
  expect_null(rc_export_r_snippet(r))
  expect_null(rc_export_r_snippet(rc_export_provenance(page = "X", collection = "local_project")))
  s <- rc_export_r_snippet(p)
  expect_match(s[2], "read.experiment\\(\"all_samples-Homo_sapiens\"")
  expect_true(any(grepl("df\\$Run %in% sel\\$Run", s)))
  expect_identical(parse(text = s)[[1]], quote(library(ORFik)))
})

test_that("report steps are described in the selection", {
  m <- exp_meta()
  x <- rc_subset_from_metadata(m, "Homo sapiens", split = "INHIBITOR", label = "Inhibitor")
  d <- rc_export_subset_description(rc_subset_cap_per_study(rc_subset_keep_paired(x, m), m, 6L))
  expect_match(d, "only studies that contain every group; at most 6 libraries per study and group")
})

test_that("CSV header round trip", {
  m <- exp_meta()
  x <- rc_subset_from_metadata(m, "Homo sapiens", split = "INHIBITOR", label = "Inhibitor, by \"drug\"")
  p <- rc_export_provenance(page = "Global", sentence = "A, B\nand C", collection = "all_samples-Homo_sapiens", subset = x, metadata = m)
  f <- withr::local_tempfile(fileext = ".csv")
  d <- data.table::data.table(Run = m$Run, value = c(1.5, 2, 3, 4, 5, 6, 7, 8), label = c("a,b", rep("c", 7)))
  rc_export_write_csv(d, f, p, "https://ribocrypt.org?level=global")
  lines <- readLines(f)
  head <- lines[startsWith(lines, "# ")]
  expect_true(all(c("# libraries: 8", "# studies: 4", "# page: Global", "# view: https://ribocrypt.org?level=global") %in% head))
  expect_true(any(grepl("^# source: RiboCrypt [0-9.]+", head)))
  expect_true(any(head == "# content: A, B and C"))
  back <- rc_export_read_csv(f)
  for (cl in names(d)) expect_equal(back[[cl]], d[[cl]])
  expect_identical(names(back), names(d))
  expect_identical(attr(back, "provenance")[["collection"]], "all_samples-Homo_sapiens")
  # plain readers: comment lines are skipped
  expect_equal(nrow(utils::read.csv(f, comment.char = "#")), 8L)
  expect_equal(nrow(data.table::fread(f, skip = length(head))), 8L)
})

test_that("version and commit are reported", {
  v <- rc_app_version()
  expect_match(v$version, "^[0-9]+\\.[0-9]+")
  expect_true(is.na(v$commit) || grepl("^[0-9a-f]{7}$", v$commit))
})

test_that("export menu UI and server", {
  html <- as.character(rc_export_ui("e"))
  for (id in c("e-png", "e-svg", "e-csv", "e-methods", "e-runs")) expect_match(html, paste0("id=\"", id, "\""), fixed = TRUE)
  expect_false(grepl("e-png", as.character(rc_export_ui("e", figure = FALSE))))
  expect_false(grepl("href=\"#\"", html, fixed = TRUE))  # a hash link would switch the navbar tab
  m <- exp_meta()
  x <- rc_subset_from_metadata(m, "Homo sapiens", split = "INHIBITOR", label = "Inhibitor")
  shiny::testServer(rc_export_server, args = list(plot_id = "p", data = shiny::reactive(data.frame(a = 1:2)),
      provenance = shiny::reactive(rc_export_provenance(page = "T", collection = "all_samples-Homo_sapiens", subset = x, metadata = m))), {
    csv <- rc_export_read_csv(output$csv)
    expect_identical(csv$a, 1:2)
    expect_identical(attr(csv, "provenance")[["page"]], "T")
    runs <- rc_export_read_csv(output$runs)
    expect_setequal(runs$Run, m$Run); expect_setequal(runs$group, c("chx", "frozen"))
  })
})
