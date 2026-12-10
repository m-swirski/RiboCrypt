# Every navbar entry, navbar dropdown item and sub-tab has a Font Awesome icon (Håkon 2026-12-08:
# "All pages in the top menu need icons"). Two checks:
#  1. static: every tabPanel() / nav_panel() / navbarMenu() / nav_menu() call in R/ passes `icon`
#     (also inside do.call(<tab fun>, list(...))), so tabs built only in the full app are covered;
#  2. rendered: the page UIs that need only an id render every tab link with an <i> icon.

# The R/ sources: present in a source checkout (load_all, tools/run_tests.R), absent in an installed package
# (R CMD check, covr: <lib>/RiboCrypt/R holds only the lazy-load database). "" when not available -> tests skip.
pkg_r_dir <- function() {
  for (d in c(testthat::test_path("..", "..", "R"), system.file("R", package = "RiboCrypt")))
    if (nzchar(d) && file.exists(file.path(d, "RiboCrypt_app.R"))) return(d)
  ""
}

tab_funs <- c("tabPanel", "nav_panel", "navbarMenu", "nav_menu")

# js_helpers.R: a hidden script holder, not a tab.
icon_exempt <- list(js_helpers.R = "tabPanel(\"a\"")

calls_without_icon <- function(expr, file) {
  out <- character()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    f <- e[[1]]
    fname <- if (is.name(f)) as.character(f) else if (is.call(f) && identical(f[[1]], as.name("::"))) as.character(f[[3]]) else ""
    if (fname %in% tab_funs && !"icon" %in% names(as.list(e))) out <<- c(out, paste(deparse(e, width.cutoff = 60L)[1], collapse = ""))
    if (identical(fname, "do.call")) {
      target <- e[[2]]
      tname <- if (is.name(target)) as.character(target) else if (is.call(target)) as.character(target[[3]]) else ""
      if (tname %in% tab_funs && !grepl("icon", paste(deparse(e[[3]]), collapse = ""), fixed = TRUE))
        out <<- c(out, paste("do.call", tname))
    }
    for (a in as.list(e)[-1]) if (!missing(a)) walk(a)
    invisible()
  }
  for (x in expr) walk(x)
  out
}

test_that("every tabPanel / nav_panel / navbarMenu in R/ has an icon", {
  files <- list.files(pkg_r_dir(), pattern = "\\.R$", full.names = TRUE)
  skip_if(length(files) == 0, "package R sources not available")
  missing_icon <- list()
  for (f in files) {
    bad <- calls_without_icon(parse(f, keep.source = FALSE), f)
    ex <- icon_exempt[[basename(f)]]
    if (!is.null(ex)) bad <- if (identical(ex, "")) character() else bad[!startsWith(gsub("^shiny::", "", bad), ex)]
    if (length(bad)) missing_icon[[basename(f)]] <- bad
  }
  expect_equal(missing_icon, list(), info = paste(names(missing_icon), vapply(missing_icon, paste, "", collapse = " | "), sep = ": ", collapse = "\n"))
})

tab_links_without_icon <- function(ui) {
  html <- as.character(htmltools::renderTags(ui)$html)
  links <- regmatches(html, gregexpr("<a[^>]*data-(bs-)?toggle=\"(tab|pill)\"[^>]*>.*?</a>", html, perl = TRUE))[[1]]
  links[!grepl("<i[^>]*class=\"[^\"]*fa", links)]
}

test_that("page UIs render an icon on every tab link", {
  uis <- list(codon_atlas = codon_atlas_ui("codon_atlas"), stop_atlas = stop_atlas_ui("stop_atlas"),
              tis_atlas = tis_atlas_ui("tis_atlas"), qc = qc_explorer_ui("qc"), global = global_ui("global"),
              gene_card = gene_card_ui("gene_card"), translation = translation_ui("translation"),
              metalocus = metalocus_ui("metalocus"), ortholog = ortholog_ui("ortholog"))
  for (nm in names(uis)) {
    expect_equal(tab_links_without_icon(shiny::tabsetPanel(uis[[nm]])), character(), info = nm)
    expect_equal(tab_links_without_icon(uis[[nm]]), character(), info = nm)
  }
})

test_that("navbar icons are distinct within the top level and within each menu", {
  # top level and the Data menu are defined in different files: check the icon names used there
  src <- function(f) paste(readLines(file.path(pkg_r_dir(), f), warn = FALSE), collapse = "\n")
  icon_of <- function(f, pattern) sub(".*icon\\(\"([a-z0-9-]+)\"\\).*", "\\1", regmatches(src(f), regexpr(pattern, src(f))))
  skip_if(!nzchar(pkg_r_dir()), "package R sources not available")
  data_menu <- c(samples = icon_of("page_run_info.R", "title = \"Samples\", icon = icon\\(\"[a-z0-9-]+\"\\)"),
                 studies = icon_of("page_study_info.R", "title = \"Studies\", icon = icon\\(\"[a-z0-9-]+\"\\)"),
                 census = icon_of("census_page.R", "value = \"census\", icon = shiny::icon\\(\"[a-z0-9-]+\"\\)"),
                 genomes = icon_of("page_genomes.R", "value = \"genomes\", icon = shiny::icon\\(\"[a-z0-9-]+\"\\)"))
  expect_length(data_menu, 4L)
  expect_false(anyDuplicated(data_menu) > 0, info = paste(data_menu, collapse = ","))
  top <- c(single_locus = icon_of("RiboCrypt_app.R", "navbarMenu\\(\"Single locus\", icon = icon\\(\"[a-z0-9-]+\"\\)"),
           global = icon_of("RiboCrypt_app.R", "navbarMenu\\(\"Global / differential\", icon = icon\\(\"[a-z0-9-]+\"\\)"),
           translons = icon_of("page_predicted_translons.R", "value = \"Predicted Translons\", icon = icon\\(\"[a-z0-9-]+\"\\)"),
           data = icon_of("page_metadata.R", "title = title, icon = icon\\(\"[a-z0-9-]+\"\\)"),
           tutorial = icon_of("page_tutorial.R", "value = \"tutorial\", icon = icon\\(\"[a-z0-9-]+\"\\)"),
           contact = icon_of("page_contact.R", "value = \"contact\", icon = icon\\(\"[a-z0-9-]+\"\\)"),
           metaloci = "align-center", qc = "clipboard-check", home = "house", select = "filter")
  expect_false(anyDuplicated(c(top, data_menu["genomes"])) > 0, info = paste(top, collapse = ","))
})
