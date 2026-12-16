context("link replay (audit 2026-12-16): the link carries the rendered result")
library(RiboCrypt)

s <- rc_subset(list(DMSO = c("SRR1", "SRR2"), Thaps = c("SRR3", "SRR4")), "Homo sapiens", label = "ATF4 fixture")
reparse <- function(r, collection = "all_samples-Homo_sapiens") {
  app_share_link_parse(app_share_link_url(r, base = "https://ribocrypt.org", collection = collection, explicit_scope = TRUE))$request
}

# ---------------------------------------------------------------------------------------------- 1a Heatmap
test_that("1a Heatmap (audit repro): inputs with Genomic view + Collapse introns -> link -> decoded state keeps both", {
  inputs <- list(region_type = "leader+cds", kmer = 1, frame = FALSE, viewMode = TRUE, collapsed_introns = TRUE,
                 collapsed_introns_width = 30, collapsed_clusters = TRUE)
  v <- megabrowser_link_values(inputs)
  enc <- megabrowser_link_encode(v, NULL)
  d <- megabrowser_link_decode(reparse(rc_view_request("single_locus", s, locus = "ENST00000674920", target = "megabrowser",
                                                       settings = list(hv = enc$hv))))
  expect_true(isTRUE(d$settings$viewMode))
  expect_true(isTRUE(d$settings$collapsed_introns))
})

test_that("1a Heatmap: Genomic view, Collapse introns (and flank) travel with the link and are applied", {
  page <- megabrowser_link_page_defaults(c(default_kmer = "1", default_view_mode = "tx", collapsed_introns_width = "30",
                                           full_annotation = "FALSE"))
  drawn <- utils::modifyList(megabrowser_link_defaults(page),
                             list(viewMode = TRUE, collapsed_introns = TRUE, collapsed_clusters = TRUE))
  enc <- megabrowser_link_encode(drawn, NULL, page)
  r <- rc_view_request("single_locus", s, locus = "ENST00000674920", target = "megabrowser",
                       settings = c(megabrowser_share_settings(100, enc$preset), list(hv = enc$hv)))
  back <- reparse(r)
  d <- megabrowser_link_decode(back, page)
  expect_false(is.null(d))
  expect_true(d$settings$viewMode)
  expect_true(d$settings$collapsed_introns)
  expect_equal(d$settings$collapsed_introns_width, 30)
  expect_true(d$settings$collapsed_clusters)
  # the plot waits until these draw-time controls are read back
  ex <- megabrowser_link_expected(d, 100)
  expect_true(all(c("viewMode", "collapsed_introns", "collapsed_introns_width") %in% names(ex)))
  expect_true(ex$viewMode); expect_true(ex$collapsed_introns)
  # the flank alone (Collapse introns on, 60 nt) is a difference too
  d2 <- megabrowser_link_decode(reparse(rc_view_request("single_locus", s, locus = "X", target = "megabrowser",
    settings = list(hv = megabrowser_link_encode(utils::modifyList(megabrowser_link_defaults(page),
                    list(collapsed_introns = TRUE, collapsed_introns_width = 60)), NULL, page)$hv))), page)
  expect_equal(d2$settings$collapsed_introns_width, 60)
  expect_false(d2$settings$viewMode)
  # a link with these overrides resets controls it does not carry to the page defaults (the link wins as a whole)
  expect_false(d$settings$frame)
  # the page's own defaults: a genomic-default app encodes tx view explicitly
  gpage <- megabrowser_link_page_defaults(c(default_kmer = "1", default_view_mode = "genomic", collapsed_introns_width = "30"))
  expect_true(megabrowser_link_defaults(gpage)$viewMode)
  tx_only <- utils::modifyList(megabrowser_link_defaults(gpage), list(viewMode = FALSE))
  dg <- megabrowser_link_decode(rc_view_request("single_locus", NULL, locus = "X", target = "megabrowser",
                                                settings = list(hv = megabrowser_link_encode(tx_only, NULL, gpage)$hv)), gpage)
  expect_false(dg$settings$viewMode)
  # old numeric default_kmer callers keep working
  expect_identical(megabrowser_link_defaults(1)$kmer, 1L)
})

test_that("1a Heatmap: the link reports controls that did not apply (visible mismatch, never a silent fallback)", {
  page <- megabrowser_link_page_defaults(c(default_kmer = "1", default_view_mode = "tx", collapsed_introns_width = "30"))
  want <- utils::modifyList(megabrowser_link_defaults(page), list(viewMode = TRUE, collapsed_introns = TRUE))
  got <- megabrowser_link_defaults(page)
  mm <- megabrowser_link_mismatch(want, got)
  expect_setequal(mm, c("viewMode", "collapsed_introns"))
  expect_length(megabrowser_link_mismatch(want, want), 0L)
  msg <- megabrowser_link_mismatch_message(mm)
  expect_match(msg, "Genomic view", fixed = TRUE); expect_match(msg, "Collapse introns", fixed = TRUE)
})

# ---------------------------------------------------------------------------------------------- 1b Meta-loci
ml_inputs <- function(...) utils::modifyList(list(`metalocus-source` = "stored", `metalocus-motif` = "TIS",
  `metalocus-tabs` = "Libraries", `metalocus-window` = c(-60, 90), `metalocus-normalise` = "share",
  `metalocus-heatmap_mode` = "frame", `metalocus-min_psites` = 500, `metalocus-order_by` = "anchor",
  `metalocus-max_loci` = 500, `metalocus-within_study` = FALSE), list(...))
ml_view <- function(inputs) shiny::isolate(rc_level_current_views(inputs, list(subset = function() s, views = NULL))$meta_loci())

test_that("1b Meta-loci (audit repro): Groups side by side, window and view settings travel with the link", {
  v <- ml_view(ml_inputs(`metalocus-tabs` = "Groups side by side", `metalocus-window` = c(-90, 120),
                         `metalocus-normalise` = "z", `metalocus-min_psites` = 100, `metalocus-within_study` = TRUE,
                         `metalocus-group_a` = "Thaps", `metalocus-group_b` = "DMSO"))
  back <- reparse(v)
  expect_identical(back$tab, "Groups side by side")
  expect_identical(back$settings$ml_window, "-90,120")
  expect_identical(back$settings$ml_norm, "z")
  expect_identical(back$settings$ml_min, "100")
  expect_identical(back$settings$ml_within, "TRUE")
  expect_identical(back$settings$ml_a, "Thaps"); expect_identical(back$settings$ml_b, "DMSO")
  # applied to the page inputs (the window as the slider's two numbers)
  a <- rc_link_settings_to_apply("meta_loci", back)$values
  expect_equal(a[["metalocus-window"]], c(-90, 120))
  expect_identical(a[["metalocus-normalise"]], "z")
  expect_identical(a[["metalocus-within_study"]], TRUE)
  expect_equal(a[["metalocus-min_psites"]], 100)
  # defaults stay out of the link, the link wins as a whole: defaults = TRUE resets the rest
  d <- ml_view(ml_inputs())
  expect_length(d$settings, 0L)
  expect_identical(rc_link_settings_to_apply("meta_loci", d, defaults = TRUE)$values[["metalocus-normalise"]], "share")
  # a broken window is dropped and reported, never applied
  bad <- rc_view_request("meta_loci", s, locus_set = list(source = "stored", id = "TIS"), settings = list(ml_window = "a,b"))
  expect_identical(rc_link_settings_to_apply("meta_loci", bad)$dropped, "ml_window")
})

# ---------------------------------------------------------------------------------------------- 1c Translons table
test_that("1c Translons (audit repro): table search, column filters and sort travel with the link", {
  q <- list(level = "translons", organism = "Homo sapiens", tsearch = "ATF4", collection = "all_samples-Homo_sapiens")
  r <- rc_view_request_from_query(q)
  expect_identical(r$settings$tsearch, "ATF4")
  cols <- c("link", "ID", "gene", "length", "score")
  st <- translon_table_share_settings(search = "ATF4", search_columns = c("", "", "ATF", "10 ... 50", ""),
                                      order = list(list(3L, "desc")), columns = cols)
  expect_identical(st$tsearch, "ATF4")
  expect_identical(st$torder, "length:desc")
  back <- reparse(rc_view_request("translons", organism = "Homo sapiens", settings = st))
  dt <- translon_table_link_state(back, cols)
  expect_identical(dt$global, "ATF4")
  expect_identical(dt$columns, c("", "", "ATF", "10 ... 50", ""))
  expect_identical(dt$order, list(list(3L, "desc")))
  # the default view (no search, filters, sort) carries nothing
  expect_length(translon_table_share_settings("", rep("", 5), NULL, cols), 0L)
  # a column the table no longer has is reported, not silently dropped
  dt2 <- translon_table_link_state(back, c("link", "ID", "gene", "score"))
  expect_identical(dt2$missing, "length")
  # several sort columns
  st3 <- translon_table_share_settings("", NULL, list(list(2L, "asc"), list(4L, "desc")), cols)
  expect_identical(translon_table_link_state(reparse(rc_view_request("translons", organism = "Homo sapiens", settings = st3)), cols)$order,
                   list(list(2L, "asc"), list(4L, "desc")))
})

test_that("1c Translons: sidebar filters that differ from the defaults travel; defaults do not", {
  spec <- list(classes = c("uORF", "CDS"), start_classes = c("ATG", "near-cognate"), length = c(30, 300),
               scores = c(score = "Score"), biotypes = c("protein_coding", "lncRNA"))
  inp <- list(class = "uORF", start_class = c("ATG", "near-cognate"), length = c(10, 100), score_column = "score",
              score_min = NA, biotype = NULL, search = "ATF4", structures = FALSE, simplified = TRUE)
  st <- translon_sidebar_share_settings(inp, spec)
  side <- jsonlite::fromJSON(rc_url_unpack(st$tside), simplifyVector = TRUE)$s
  expect_identical(side$class, "uORF"); expect_identical(side$search, "ATF4")
  expect_null(side$start_class); expect_null(side$length)  # defaults
  expect_identical(st$tsimple, "TRUE")
  back <- translon_sidebar_link_state(reparse(rc_view_request("translons", organism = "Homo sapiens", settings = st)), spec)
  expect_identical(back$class, "uORF"); expect_identical(back$search, "ATF4")
  expect_identical(back$start_class, c("ATG", "near-cognate"))  # the link wins as a whole: defaults for the rest
  expect_true(back$simplified)
  expect_length(translon_sidebar_share_settings(list(class = spec$classes, start_class = spec$start_classes, length = c(10, 100),
                                                     search = "", structures = FALSE, simplified = FALSE), spec), 0L)
})

# ---------------------------------------------------------------------------------------------- 3 Orthologs
test_that("3 Orthologs: comparison link carries reference / target isoforms and the comparator list, also empty", {
  drawn <- list(ref_organism = "Homo sapiens", gene = "ENSG00000100219", ref_tx = "ENST00000216037",
                targets = c("Mus musculus", "Rattus norvegicus"),
                tx = c(`Mus musculus` = "ENSMUST00000063084", `Rattus norvegicus` = "ENSRNOT00000013010"),
                modalities = c("RFP", "RNA"), flank = 30L, retain = 0L, frames = TRUE, known_motifs = TRUE, motifs = "",
                min_rfp = 1000, only_orthologs = TRUE)
  r <- ortholog_link_request(drawn, min_rfp_default = 1000)
  expect_identical(r$isoform, "ENST00000216037"); expect_identical(r$organism, "Homo sapiens")
  back <- reparse(r)
  w <- ortholog_link_decode(back, min_rfp_default = 1000)
  expect_identical(w$targets, c("Mus musculus", "Rattus norvegicus"))
  expect_identical(w$tx, as.list(drawn$tx))
  expect_identical(w$modalities, c("RFP", "RNA")); expect_identical(w$flank, 30L); expect_true(w$frames)
  # explicitly empty comparator list: the link says "none", it does not fall back to the default species
  empty <- utils::modifyList(drawn, list(targets = character(0), tx = character(0)))
  e <- reparse(ortholog_link_request(empty, 1000))
  expect_match(app_share_link_url(e, "https://x", explicit_scope = TRUE), "ov=", fixed = TRUE)
  we <- ortholog_link_decode(e, 1000)
  expect_identical(we$targets, character(0))
  expect_false(is.null(we$targets))
  # an old gene-only link has no comparison state (the page uses its defaults, as before)
  expect_null(ortholog_link_decode(rc_view_request("single_locus", locus = "ENSG00000100219", target = "ortholog"), 1000))
  # mismatch: a comparator that was not drawn is reported by name
  got <- utils::modifyList(drawn, list(targets = "Mus musculus", tx = c(`Mus musculus` = "ENSMUST00000063084")))
  mm <- ortholog_link_mismatch(w, got)
  expect_match(mm, "Rattus norvegicus", fixed = TRUE)
  expect_null(ortholog_link_mismatch(w, drawn))
  expect_null(ortholog_link_mismatch(we, empty))
})

# ---------------------------------------------------------------------------------------------- 3 Atlas in numbers, Study
test_that("3 Atlas in numbers: a facet link names species and label and opens the census tab", {
  r <- census_share_request("Mus musculus", "FRACTION")
  url <- app_share_link_url(r, "https://ribocrypt.org", explicit_scope = TRUE)
  expect_match(url, "level=census", fixed = TRUE); expect_match(url, "organism=Mus%20musculus", fixed = TRUE)
  expect_match(url, "census_by=FRACTION", fixed = TRUE)
  back <- app_share_link_parse(url)$request
  expect_identical(rc_view_request_tab(back), "census")
  st <- census_link_state(back, c("Homo sapiens", "Mus musculus"))
  expect_identical(st, list(species = "Mus musculus", by = "FRACTION", missing = character()))
  # the default label is written explicitly (the link names the facet, not "whatever the page starts with")
  expect_match(app_share_link_url(census_share_request("Homo sapiens", "TISSUE"), ""), "census_by=TISSUE", fixed = TRUE)
  # unknown species / label: reported, not silently replaced
  bad <- census_link_state(rc_view_request("census", organism = "Danio rerio", settings = list(census_by = "COLOUR")), "Homo sapiens")
  expect_null(bad$species); expect_null(bad$by); expect_setequal(bad$missing, c("species Danio rerio", "label COLOUR"))
  expect_null(census_link_state(rc_view_request("qc"), "Homo sapiens"))
})

test_that("3 Studies: the study card's Copy study link opens that study (accession + organism)", {
  r <- study_share_request("PRJNA727298", "Homo sapiens")
  back <- app_share_link_parse(app_share_link_url(r, "https://ribocrypt.org", explicit_scope = TRUE))$request
  expect_identical(back$level, "data"); expect_identical(back$study, "PRJNA727298"); expect_identical(back$organism, "Homo sapiens")
  expect_identical(rc_view_request_tab(back), "Studies")
  expect_null(study_share_request(NULL, "Homo sapiens"))
})

# ---------------------------------------------------------------------------------------------- P1 hash-only subsets
test_that("P1: a hash-only subset that cannot be resolved is marked and announced, never a silent all-libraries view", {
  runs <- sprintf("SRR%07d", seq_len(3000))
  big <- rc_subset(list(A = runs[1:1500], B = runs[1501:3000]), "Homo sapiens", label = "large")
  r <- rc_view_request("single_locus", big, locus = "ENST00000674920", target = "megabrowser")
  url <- app_share_link_url(r, "https://ribocrypt.org", collection = "all_samples-Homo_sapiens", explicit_scope = TRUE)
  expect_match(url, "subset_hash=", fixed = TRUE)
  expect_false(grepl("scope=all", url, fixed = TRUE))
  back <- rc_view_request_from_url(shiny::parseQueryString(sub("^[^?]*\\?", "", url)))
  expect_null(back$subset)
  expect_identical(attr(back, "subset_unresolved"), big$hash)
  expect_match(rc_view_request_subset_notice(back), "could not be restored", fixed = TRUE)
  # a packed subset is not marked
  small <- rc_view_request_from_url(shiny::parseQueryString(sub("^[^?]*\\?", "", app_share_link_url(
    rc_view_request("single_locus", s, locus = "X", target = "megabrowser"), "", explicit_scope = TRUE))))
  expect_null(rc_view_request_subset_notice(small))
})

test_that("4 share preview: what the recipient gets, in one line", {
  page <- megabrowser_link_page_defaults(c(default_kmer = "1", default_view_mode = "tx", collapsed_introns_width = "30"))
  v <- utils::modifyList(megabrowser_link_defaults(page), list(viewMode = TRUE, collapsed_introns = TRUE))
  r <- rc_view_request("single_locus", s, locus = "ENST00000674920", target = "megabrowser",
                       settings = list(hv = megabrowser_link_encode(v, NULL, page)$hv))
  expect_identical(rc_share_preview(r), "Heatmap · ENST00000674920 · 4 libraries · 2 groups · genomic, introns collapsed")
  e <- ortholog_link_request(list(ref_organism = "Homo sapiens", gene = "ENSG00000100219", ref_tx = "ENST00000216037",
                                  targets = character(0)), 1000)
  expect_match(rc_share_preview(e), "no comparators", fixed = TRUE)
  expect_match(rc_share_preview(census_share_request("Mus musculus", "FRACTION")), "Atlas in numbers · Mus musculus · by fraction", fixed = TRUE)
  expect_null(rc_share_preview(NULL))
})

test_that("3 Studies: the row dialog of a study offers Copy study link (libraries and merged rows do not)", {
  st <- list(type = "study", id = "PRJNA727298", title = "PRJNA727298 · Homo sapiens · 16 libraries", organism = "Homo sapiens",
             study = "PRJNA727298", runs = sprintf("SRR%d", 1:16), note = NULL)
  html <- as.character(rc_row_action_modal(st))
  expect_match(html, "rc_row_share-copy", fixed = TRUE); expect_match(html, "Copy study link", fixed = TRUE)
  lib <- utils::modifyList(st, list(type = "library", id = "SRR1", runs = "SRR1"))
  expect_false(grepl("rc_row_share-copy", as.character(rc_row_action_modal(lib)), fixed = TRUE))
})

test_that("1a Heatmap read-back: draw-time controls checked on the drawn result, display controls only when set by the link", {
  page <- megabrowser_link_page_defaults(c(default_kmer = "1", default_view_mode = "tx", collapsed_introns_width = "30"))
  want <- c(utils::modifyList(megabrowser_link_defaults(page), list(viewMode = TRUE, collapsed_clusters = TRUE)), list(min_count = 100))
  sp <- megabrowser_link_check_split(want, page)
  expect_true(all(c("viewMode", "collapsed_introns", "min_count") %in% names(sp$draw)))
  expect_identical(names(sp$display), "collapsed_clusters")   # rank view defaults etc. are not checked
  # a display control that arrives after the draw is not a mismatch once it is there
  expect_length(megabrowser_link_mismatch(sp$display, list(collapsed_clusters = TRUE)), 0L)
  expect_identical(megabrowser_link_mismatch(sp$display, list(collapsed_clusters = FALSE)), "collapsed_clusters")
})
