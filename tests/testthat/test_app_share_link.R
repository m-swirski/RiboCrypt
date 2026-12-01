context("share links: rc_view_request + subset recipe <-> URL")
library(RiboCrypt)

s <- rc_subset(list(Control = c("SRR1", "SRR2"), Stress = "SRR3"), "Homo sapiens", label = "Fig2D")
new_levels <- function() all(c("translons", "qc", "data") %in% rc_view_levels())

test_that("single-locus and meta-loci views round-trip with subset and collection", {
  r <- rc_view_request("single_locus", s, locus = "ENST00000337304")
  url <- app_share_link_url(r, collection = "all_samples-Homo_sapiens")
  expect_match(url, "^\\?level=single_locus&target=megabrowser&locus=ENST00000337304&subset=")
  expect_match(url, "&collection=all_samples-Homo_sapiens$")
  back <- app_share_link_parse(url)
  expect_equal(back$collection, "all_samples-Homo_sapiens")
  expect_equal(back$request$locus$id, "ENST00000337304")
  expect_equal(back$request$subset$groups, s$groups)
  expect_equal(back$request$subset$hash, s$hash)
  m <- rc_view_request("meta_loci", s, locus_set = list(source = "annotation", id = "uORF", anchor = "stop"))
  mb <- app_share_link_parse(app_share_link_url(m))$request
  expect_equal(mb$locus_set[c("source", "id", "anchor")], list(source = "annotation", id = "uORF", anchor = "stop"))
  expect_null(app_share_link_parse(app_share_link_url(m))$collection)
})

test_that("base URL is kept, old query / hash dropped, and hash links parse too", {
  r <- rc_view_request("global", s)
  url <- app_share_link_url(r, base = "https://ribocrypt.org/?old=1#home")
  expect_match(url, "^https://ribocrypt.org/\\?level=global&subset=")
  expect_equal(app_share_link_parse(url)$request$level, "global")
  expect_equal(app_share_link_parse("https://x.org/#MegaBrowser?motif=TIS")$request$locus_set$id, "TIS")
  expect_null(app_share_link_parse("https://ribocrypt.org/")$request)
})

test_that("uploaded locus sets and large subsets (hash only) survive", {
  up <- rc_view_request("meta_loci", locus_set = list(source = "upload", id = "upload",
                                                      regions = c("ENST1:10-20", "ENST2:5-9")))
  expect_equal(app_share_link_parse(app_share_link_url(up))$request$locus_set$regions, c("ENST1:10-20", "ENST2:5-9"))
  big <- rc_subset(list(A = sprintf("SRR%07d", 1:3000)), "Homo sapiens")
  url <- app_share_link_url(rc_view_request("global", big), max_subset_chars = 100L)
  expect_match(url, paste0("subset_hash=", big$hash))
  expect_null(app_share_link_parse(url)$request$subset)
})

test_that("subset runs outside the collection are dropped on parse", {
  url <- app_share_link_url(rc_view_request("global", s))
  back <- app_share_link_parse(url, known_runs = c("SRR1", "SRR3"))$request
  expect_equal(unlist(back$subset$groups, use.names = FALSE), c("SRR1", "SRR3"))
})

test_that("QC / Data / Translons links round-trip (after the levels are wired)", {
  skip_if_not(new_levels(), "rc_view_request levels translons / qc / data not wired yet (integrator patch)")
  q <- rc_view_request("qc", run = "SRR1049093", organism = "Saccharomyces cerevisiae")
  url <- app_share_link_url(q)
  expect_equal(url, "?level=qc&run=SRR1049093&organism=Saccharomyces%20cerevisiae")
  back <- app_share_link_parse(url)$request
  expect_equal(back[c("level", "run", "organism")], list(level = "qc", run = "SRR1049093", organism = "Saccharomyces cerevisiae"))
  t <- app_share_link_parse(app_share_link_url(rc_view_request("translons", translon = "TC12", organism = "Homo sapiens")))$request
  expect_equal(t$translon, "TC12")
  expect_equal(app_share_link_parse("?level=data&study=GSE91068")$request$study, "GSE91068")
})

test_that("copy button module sends the URL to the clipboard handler", {
  html <- as.character(app_share_link_ui("share"))
  expect_match(html, "share-copy", fixed = TRUE)
  expect_match(html, "ribocrypt-copy-url", fixed = TRUE)
  req <- shiny::reactiveVal(NULL)
  sent <- list()
  link <- NULL
  shiny::testServer(function(input, output, session) {
    session$sendCustomMessage <- function(type, message) sent[[length(sent) + 1L]] <<- list(type = type, message = message)
    link <<- app_share_link_server("share", req, shiny::reactive("all_samples-Homo_sapiens"))
  }, {
    session$setInputs(`share-copy` = 1)
    expect_null(link())
    expect_length(sent, 0L)
    req(rc_view_request("single_locus", s, locus = "ATF4", target = "browser"))
    session$setInputs(`share-copy` = 2)
    expect_match(link(), "level=single_locus&target=browser&locus=ATF4", fixed = TRUE)
    expect_equal(sent[[1]]$type, "ribocrypt-copy-url")
    expect_equal(sent[[1]]$message$text, link())
    expect_equal(sent[[1]]$message$resultInputId, "share-copy_result")
    expect_equal(app_share_link_parse(link())$collection, "all_samples-Homo_sapiens")
  })
})
