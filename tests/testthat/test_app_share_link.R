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

# Phase 3, T5: one share-link grammar (mode, isoform, region, tab, from, level select); old links keep working
test_that("new fields round-trip: isoform, region, tab, from; level select", {
  r <- rc_view_request("single_locus", s, locus = "ENSG00000128272", target = "browser",
                       isoform = "ENST00000337304", region = "120-237", from = "translons")
  url <- app_share_link_url(r, collection = "all_samples-Homo_sapiens")
  expect_match(url, "isoform=ENST00000337304", fixed = TRUE)
  expect_match(url, "region=120-237", fixed = TRUE)
  expect_match(url, "from=translons", fixed = TRUE)
  back <- app_share_link_parse(url)$request
  expect_equal(back[c("isoform", "region", "from", "target")],
               list(isoform = "ENST00000337304", region = "120-237", from = "translons", target = "browser"))
  expect_equal(back$subset$hash, s$hash)
  g <- app_share_link_parse(app_share_link_url(rc_view_request("global", tab = "Differential")))$request
  expect_equal(g$tab, "Differential")
  sel <- rc_view_request("select", s)
  expect_equal(RiboCrypt:::rc_view_request_tab(sel), "Observatory")
  b <- app_share_link_parse(app_share_link_url(sel, collection = "all_samples-Homo_sapiens"))
  expect_equal(b$request$level, "select"); expect_equal(b$request$subset$groups, s$groups)
  expect_equal(b$collection, "all_samples-Homo_sapiens")
  expect_error(rc_view_request("global", region = "abc"), "region")
  expect_error(rc_view_request("global", from = "nowhere"), "from")
  expect_warning(bad <- app_share_link_parse("?level=global&region=1-x")$request, "invalid view request")
  expect_null(bad)
})

test_that("mode= is read as alias of target=; org= as alias of collection=", {
  expect_equal(app_share_link_parse("?level=single_locus&mode=tracks&locus=ENST00000337304")$request$target, "browser")
  expect_equal(app_share_link_parse("?level=single_locus&mode=heatmap&locus=ENST00000337304")$request$target, "megabrowser")
  expect_equal(app_share_link_parse("?level=single_locus&mode=ortholog&locus=ENSG00000100219")$request$target, "ortholog")
  expect_equal(app_share_link_parse("?level=single_locus&locus=ENST00000337304")$request$target, "megabrowser")
  expect_equal(RiboCrypt:::rc_view_target_mode("browser"), "tracks")
  cols <- c("all_samples-Homo_sapiens", "all_samples-Mus_musculus")
  expect_equal(RiboCrypt:::rc_url_collection(list(org = "Homo sapiens"), cols), "all_samples-Homo_sapiens")
  expect_equal(RiboCrypt:::rc_url_collection(list(org = "mus musculus"), cols), "all_samples-Mus_musculus")
  expect_null(RiboCrypt:::rc_url_collection(list(org = "Danio rerio"), cols))
  expect_equal(RiboCrypt:::rc_url_collection(list(collection = "all_samples-Mus_musculus", org = "Homo sapiens"), cols),
               "all_samples-Mus_musculus")
})

test_that("isoform= names the transcript the page opens (gene kept)", {
  r <- app_share_link_parse("?level=single_locus&mode=tracks&locus=ENSG00000128272&isoform=ENST00000337304")$request
  rr <- RiboCrypt:::rc_view_request_resolve_isoform(r)
  expect_equal(rr$locus, list(id = "ENST00000337304", gene = "ENSG00000128272"))
  genes <- data.table::data.table(value = c("ENST00000674920", "ENST00000337304"), label = "ATF4-ENSG00000128272")
  expect_equal(RiboCrypt:::megabrowser_request_locus(rr, genes), list(gene = "ATF4-ENSG00000128272", tx = "ENST00000337304"))
  plain <- rc_view_request("single_locus", locus = "ENST00000337304")
  expect_identical(RiboCrypt:::rc_view_request_resolve_isoform(plain), plain)
})

test_that("tab= selects the sub-tab of the level's page", {
  ids <- RiboCrypt:::rc_view_subtab_inputs()
  expect_equal(unname(ids[c("global", "qc")]), c("global-tabs", "qc-tabs"))
  sent <- list()
  session <- list(sendInputMessage = function(id, message) sent[[id]] <<- message, ns = identity, input = list())
  class(session) <- "ShinySession"
  testthat::local_mocked_bindings(updateTabsetPanel = function(session, inputId, selected = NULL) sent[[inputId]] <<- selected,
                                  .package = "shiny")
  expect_equal(RiboCrypt:::rc_view_request_apply_tab(rc_view_request("global", tab = "Differential"), session), "global-tabs")
  expect_equal(sent[["global-tabs"]], "Differential")
  expect_null(RiboCrypt:::rc_view_request_apply_tab(rc_view_request("global"), session))
  expect_null(RiboCrypt:::rc_view_request_apply_tab(rc_view_request("data", study = "GSE1", tab = "x"), session))
})

test_that("every old link form of READY.md still works", {
  # 1. phase 2 share links: ?level=...&target=...&collection=...
  old <- app_share_link_parse("?level=single_locus&target=megabrowser&locus=ENST00000337304&collection=all_samples-Homo_sapiens")
  expect_equal(old$request$target, "megabrowser"); expect_equal(old$collection, "all_samples-Homo_sapiens")
  expect_equal(app_share_link_parse("?level=single_locus&target=browser&locus=ENST00000337304")$request$target, "browser")
  expect_equal(app_share_link_parse("?level=single_locus&target=ortholog&locus=ENSG00000100219")$request$target, "ortholog")
  expect_equal(app_share_link_parse("?level=translons&organism=Homo%20sapiens&translon=pep1")$request$translon, "pep1")
  expect_equal(app_share_link_parse("?level=qc&run=SRR14421803")$request$run, "SRR14421803")
  expect_equal(app_share_link_parse("?level=meta_loci&locus_set=annotation:uORF&anchor=start")$request$locus_set$id, "uORF")
  # new links still carry target= (read by apps of phase 2)
  expect_match(app_share_link_url(rc_view_request("single_locus", locus = "ENST1")), "target=megabrowser", fixed = TRUE)
  # 2. old megabrowser motif hash -> Meta-loci
  m <- app_share_link_parse("https://ribocrypt.org/#MegaBrowser?motif=TIS")$request
  expect_equal(m$level, "meta_loci"); expect_equal(RiboCrypt:::rc_view_request_tab(m), "metalocus")
  # 3. removed pages: old hashes redirect
  red <- RiboCrypt:::rc_legacy_tab
  expect_equal(red("SRA search"), "Studies"); expect_equal(red("UMAP"), "Observatory")
  expect_equal(red("FastQ report"), "qc"); expect_equal(red("Frame bias"), "qc")
  expect_equal(red("MegaBrowser"), "MegaBrowser"); expect_equal(red("browser"), "browser")
  expect_equal(RiboCrypt:::rc_history_action("FastQ report", "qc", "browser")$mode, "none")
  # 4. Select recipe links (#Observatory?explorer_recipe=...) are still read by the Select page
  recipe <- list(exp = "all_samples-Homo_sapiens", filters = list(TISSUE = "liver"), split = "none")
  h <- RiboCrypt:::explorer_recipe_hash(recipe)
  expect_match(h, "^#Observatory\\?explorer_recipe=")
  expect_equal(RiboCrypt:::explorer_recipe_from_hash(h)$filters$TISSUE, "liver")
  expect_null(app_share_link_parse(paste0("https://ribocrypt.org/", h))$request)  # not a view request: the page reads it
  expect_equal(RiboCrypt:::getPageFromURL(url = h), "Observatory")
  # 5. classic browser API ?dff=&gene=&tx=&go= is not a view request; reactive_url still hands it to the classic reader
  expect_null(app_share_link_parse("?dff=all_merged-Homo_sapiens&gene=ATF4-ENSG00000128272&go=TRUE")$request)
  expect_true(grepl("check_url_for_basic_parameters", paste(deparse(RiboCrypt:::reactive_url), collapse = " "), fixed = TRUE))
  src <- paste(deparse(RiboCrypt:::check_url_for_basic_parameters), collapse = " ")
  for (tag in c("dff", "gene", "tx")) expect_true(grepl(paste0('"', tag, '"'), src, fixed = TRUE))
  # 6. Observatory state links (#Observatory?obs_state=...)
  expect_equal(RiboCrypt:::getPageFromURL(url = "#Observatory?obs_state=abc"), "Observatory")
  # 7. Select > Browse (removed 2026-12-03): track requests and old Browse links open Single locus > Tracks
  tab <- RiboCrypt:::rc_view_request_tab
  expect_equal(tab(app_share_link_parse("?level=single_locus&target=browser&locus=ENST00000337304")$request), "browser")
  expect_equal(tab(app_share_link_parse("?level=single_locus&mode=tracks&locus=ENST00000337304")$request), "browser")
  b <- app_share_link_parse("?level=select&tab=Browse&locus=ENST00000337304&collection=all_samples-Homo_sapiens")
  expect_equal(b$request$level, "single_locus"); expect_equal(b$request$target, "browser")
  expect_equal(b$request$locus$id, "ENST00000337304"); expect_equal(tab(b$request), "browser")
  expect_equal(b$collection, "all_samples-Homo_sapiens")
  v <- app_share_link_parse("?level=select&view=browser&locus=ENST00000337304")$request
  expect_equal(v$target, "browser"); expect_equal(tab(v), "browser")
  n <- app_share_link_parse(paste0("?level=select&tab=Browse&subset=", RiboCrypt:::rc_url_pack(RiboCrypt:::rc_subset_to_json(s))))$request
  expect_equal(n$level, "select"); expect_equal(n$subset$hash, s$hash); expect_equal(tab(n), "browser")
  expect_equal(tab(rc_view_request("select")), "Observatory")
  expect_equal(tab(rc_view_request("select", tab = "Select libraries")), "Observatory")
})

test_that("Select and the track view have Copy link servers; Select UI holds the button", {
  expect_true(grepl('app_share_link_ui("share_select")', paste(deparse(RiboCrypt:::rc_subset_builder_ui), collapse = " "), fixed = TRUE))
  expect_false(grepl('"share_tracks"', paste(deparse(RiboCrypt:::observatory_ui), collapse = " "), fixed = TRUE))
  expect_true(grepl("rc_browser_share_row", paste(deparse(RiboCrypt:::browser_ui), collapse = " "), fixed = TRUE))  # Tracks has its own Copy link
  st <- RiboCrypt:::rc_app_v2_state()
  shiny::isolate({
    views <- RiboCrypt:::rc_level_current_views(list(`browser-tx` = "ENST00000337304", `global-tabs` = "Differential"), st)
    expect_true(all(c("select", "tracks") %in% names(views)))
    expect_equal(views$select()$level, "select")
    expect_null(views$select()$subset)
    st$subset(s)
    expect_equal(views$select()$subset$hash, s$hash)
    tr <- views$tracks()
    expect_equal(tr$target, "browser"); expect_equal(tr$locus$id, "ENST00000337304")
    expect_equal(views$global()$tab, "Differential")
    one <- rc_subset(list(Library = "SRR1"), "Homo sapiens")
    st$request(rc_view_request("single_locus", one, locus = "ENST00000337304", target = "browser"))
    expect_equal(views$tracks()$subset$hash, one$hash)  # the library the track view shows
  })
})
