# Start codons (phase 3 F3.3): estimator on a constructed product with known answers, protocol split, module.

tis_toy <- function(dir) {
  design <- sa_toy_design(); design[, inhibitor := ifelse(group == "drug", "harr", "chx")]
  sa_toy_tis(dir, design = design)
  design
}

test_that("class sets and display tables", {
  dir <- withr::local_tempdir(); tis_toy(dir)
  withr::local_options(RiboCrypt.site_atlas = dir, RiboCrypt.product_root = NULL)
  a <- tis_atlas_read(NULL, "Homo sapiens", "x")
  expect_equal(a$source, "product"); expect_equal(dim(a$prof), c(12L, 25L, 36L))
  sets <- tis_atlas_sets(a$classes)
  expect_equal(sets$leader_CTG, c("leader_CTG_R", "leader_CTG_Y")); expect_equal(length(sets$CDS_ATG), 3L)
  cc <- tis_atlas_codon_classes(a$classes)
  expect_equal(cc$class[1:3], c("CDS_ATG", "leader_ATG", "leader_CTG")); expect_equal(cc$label[3], "CUG")
  expect_equal(utils::tail(cc$block, 1), "control"); expect_equal(nrow(cc), 12L)
  kc <- tis_atlas_context_classes(a$classes)
  expect_equal(kc$class[1:3], paste0("CDS_ATG_", c("strong", "medium", "weak")))
  expect_true(all(c("leader_ATG_R", "leader_CTG_Y") %in% kc$class))
  expect_match(tis_atlas_estimator_text(), "not called start sites")
  expect_equal(length(tis_atlas_near_cognates()), 9L)
})

test_that("peak reproduces the constructed folds; initiation libraries are 4x higher on starts only", {
  dir <- withr::local_tempdir(); design <- tis_toy(dir)
  withr::local_options(RiboCrypt.site_atlas = dir, RiboCrypt.product_root = NULL)
  a <- tis_atlas_read(NULL, "Homo sapiens", "x"); v <- tis_atlas_values(a)
  chx <- design[inhibitor == "chx"]$Run[1]; harr <- design[inhibitor == "harr"]$Run[1]
  expect_equal(unname(v$peak[chx, c("CDS_ATG", "leader_ATG", "leader_CTG", "leader_TTG", "leader_GTG", "leader_other")]),
               log2(c(16, 4, 2, 1.25, 1, 1)), tolerance = 0.01)
  expect_equal(unname(v$peak[harr, c("leader_CTG", "leader_other")]), log2(c(8, 1)), tolerance = 0.01)
  expect_equal(unname(v$peak[chx, "leader_CTG_R"]), 1, tolerance = 0.01)
  expect_equal(unname(v$depth[chx]), 22 * 400)
  expect_true(all(is.na(tis_atlas_values(a, min_background = 1e6)$peak)))
  p <- tis_atlas_profile(a, design[inhibitor == "chx", .(Run, study)], list(CUG = sets <- tis_atlas_sets(a$classes)$leader_CTG))
  expect_equal(p[position == 0]$value, 2); expect_equal(p[position == -9]$value, 1); expect_equal(p$n_studies[1], 3L)
})

test_that("fallback: stored start-codon metaprofile, CDS starts only", {
  dir <- withr::local_tempdir(); mdir <- file.path(dir, "meta_collection_tables"); dir.create(mdir)
  pos <- metalocus_positions(600L, "TIS")
  x <- rep(10, 600); x[pos == 0] <- 80
  fst::write_fst(data.frame(A = x, B = x * 2), file.path(mdir, "meta_collection_table_TIS.fst"))
  a <- tis_atlas_load(dir, "Homo sapiens", "none")
  expect_equal(a$source, "metaprofile"); expect_equal(a$classes$class, "CDS_ATG")
  v <- tis_atlas_values(a)
  expect_equal(unname(v$peak[, "CDS_ATG"]), log2(c(80.5 / 10.5, 160.5 / 20.5)))
  expect_equal(nrow(tis_atlas_codon_classes(a$classes)), 1L)
})

test_that("module server: protocols are separate series, chips, headline, groups, Translons link", {
  root <- withr::local_tempdir()
  design <- tis_toy(file.path(root, "all_samples-Homo_sapiens", "app_products"))
  withr::local_options(RiboCrypt.site_atlas = root, RiboCrypt.product_root = NULL)
  meta <- data.table::data.table(Run = design$Run, INHIBITOR = design$inhibitor, FRACTION = "")
  testthat::local_mocked_bindings(rc_collection_dir = function(df) NULL,
                                  rc_quality_table = function(collection) sa_toy_qc(design, low = design$Run[1]))
  local_mocked_bindings(organism = function(object) "Homo sapiens", .package = "BiocGenerics")
  local_mocked_bindings(name = function(x) "all_samples-Homo_sapiens", .package = "ORFik")
  sub <- shiny::reactiveVal(NULL)
  shiny::testServer(tis_atlas_server, args = list(subset = sub, collection = shiny::reactive("collection"), metadata = meta), {
    session$setInputs(group = "__all__", quality = "standard", kozak = "any", view = "codons", group_protocol = "elongation")
    expect_equal(output$title, "Start codons · Homo sapiens")
    expect_equal(sum(selections()$elongation$used), 5L); expect_equal(sum(selections()$initiation$used), 6L)
    html <- as.character(output$status$html)
    expect_match(html, "<b>5</b>\\s+elongation libraries from 3 studies"); expect_match(html, "<b>6</b>\\s+initiation-inhibitor libraries from 3 studies")
    expect_match(html, "excluded: low depth")
    s <- codons_summaries()
    expect_equal(names(s), c("Elongation", "Initiation inhibitor"))
    expect_equal(s$Elongation[class == "leader_CTG"]$value, 1, tolerance = 0.01)
    expect_equal(s$`Initiation inhibitor`[class == "leader_CTG"]$value, 3, tolerance = 0.01)
    head <- as.character(output$headline$html)
    expect_match(head, "CUG higher in 3 of 3 studies"); expect_match(head, "Annotated CDS AUG · Initiation inhibitor")
    session$setInputs(kozak = "R")
    expect_true("leader_CTG_R" %in% codon_classes()$class); expect_true("CDS_ATG" %in% codon_classes()$class)
    expect_equal(nrow(shown_table()), 24L)
    session$setInputs(view = "profile")
    expect_equal(names(profiles()), c("elongation", "initiation"))
    expect_equal(unique(profiles()$elongation$set), c("AUG", "CUG", "GUG", "UUG", "other codons"))
    # groups: split by study -> three groups; each has only its own libraries
    sub(rc_subset(split(design$Run, design$study), "Homo sapiens")); session$flushReact()
    expect_equal(length(groups()), 3L)
    session$setInputs(view = "groups")
    expect_equal(names(group_summaries()), groups())
    expect_equal(group_summaries()[[1]]$n_libs[1], 1L)      # PRJ1 ctrl: 2 chx libraries, one below the depth rule
    expect_equal(group_summaries()[[2]]$n_libs[1], 2L)
    session$setInputs(open_translons = 1L)
    expect_equal(view_request()$level, "translons"); expect_equal(view_request()$organism, "Homo sapiens")
    expect_equal(session$returned$current_view()$level, "tis_atlas")
  })
})

test_that("profile plot and page UI", {
  dir <- withr::local_tempdir(); design <- tis_toy(dir)
  withr::local_options(RiboCrypt.site_atlas = dir, RiboCrypt.product_root = NULL)
  a <- tis_atlas_read(NULL, "Homo sapiens", "x")
  sets <- list(AUG = c("leader_ATG_R", "leader_ATG_Y"), CUG = c("leader_CTG_R", "leader_CTG_Y"))
  pr <- list(elongation = tis_atlas_profile(a, design[inhibitor == "chx", .(Run, study)], sets),
             initiation = tis_atlas_profile(a, design[inhibitor == "harr", .(Run, study)], sets))
  expect_equal(length(plotly::plotly_build(tis_atlas_profile_plot(pr))$x$data), 4L)
  expect_equal(length(plotly::plotly_build(tis_atlas_profile_plot(pr[1], is_phone = TRUE))$x$data), 2L)
  ui <- as.character(tis_atlas_ui("tis_atlas"))
  expect_match(ui, "The start peak depends on the protocol"); expect_match(ui, "Translons table")
  expect_equal(tis_atlas_ui("tis_atlas")$attribs$`data-value`, "tis_atlas")
})
