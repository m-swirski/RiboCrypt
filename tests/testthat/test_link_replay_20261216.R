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

