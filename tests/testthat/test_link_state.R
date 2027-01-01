context("link state: schema round trips, precedence, canonical links, Heatmap preset overrides, handoffs")
library(RiboCrypt)

s <- rc_subset(list(Control = c("SRR1", "SRR2"), Stress = "SRR3"), "Homo sapiens", label = "Fig2D")
roundtrip <- function(r, collection = "all_samples-Homo_sapiens") {
  back <- app_share_link_parse(app_share_link_url(r, base = "https://ribocrypt.org", collection = collection, explicit_scope = TRUE))
  expect_identical(back$collection, collection)
  back$request
}
same_request <- function(a, b) {
  strip <- function(x) { x <- unclass(x); x$subset <- if (!is.null(x$subset)) x$subset[c("groups", "hash", "organism")]; x }
  expect_equal(strip(b), strip(a))
}

test_that("every level round-trips: state -> link -> parse -> state", {
  set <- function(...) list(...)
  reqs <- list(
    rc_view_request("single_locus", s, locus = "ENST00000674920", target = "megabrowser",
                    settings = set(min_reads = "50", preset = "fig6c_v1", hv = rc_url_pack('{"v":1,"s":{"collapsed_clusters":true}}'))),
    rc_view_request("single_locus", s, locus = "ATF4", isoform = "ENST00000674920", region = "10-200", target = "browser"),
    rc_view_request("single_locus", NULL, locus = "ATF4", target = "ortholog"),
    rc_view_request("meta_loci", s, locus_set = list(source = "codon", id = "CCA,CCG", anchor = "stop"), tab = "Merged per group"),
    # link audit 2026-12-16: Meta-loci window / view settings, Translons table state, Ortholog comparison
    rc_view_request("meta_loci", s, locus_set = list(source = "stored", id = "TIS"), tab = "Groups side by side",
                    settings = set(ml_window = "-90,120", ml_norm = "z", ml_colour = "value", ml_min = "100", ml_order = "depth",
                                   ml_max = "200", ml_within = "TRUE", ml_a = "Thaps", ml_b = "DMSO")),
    rc_view_request("translons", organism = "Homo sapiens", settings = set(tsearch = "ATF4", tcols = rc_url_pack('{"v":1,"s":{"gene":"ATF"}}'),
                                                                           torder = "length:desc", tside = rc_url_pack('{"v":1,"s":{"class":["uORF"]}}'),
                                                                           tsimple = "TRUE")),
    rc_view_request("single_locus", NULL, locus = "ENSG00000100219", isoform = "ENST00000216037", organism = "Homo sapiens",
                    target = "ortholog", settings = set(ov = rc_url_pack('{"v":1,"s":{"targets":[]}}'))),
    rc_view_request("global", s, tab = "Differential", settings = set(dstudy = "PRJNA1", dcontrast = "a vs b", dview = "2d", dmeasures = "lfc,te")),
    rc_view_request("global", s, tab = "Differential", settings = set(dview = "ma", dmeasures = "ribo", dsource = "groups", dref = "High TIS", dcmp = "PRJNA727298-sub", dwithin = "1")),
    rc_view_request("translons", translon = "T1", organism = "Homo sapiens"),
    rc_view_request("qc", run = "SRR1049093", settings = set(qc_mapper = "unique", qc_anchor = "TTS")),
    rc_view_request("qc", settings = set(qc_scope = "subset", qc_grade_by = "study", qc_colour = "INHIBITOR",
                                         qc_hist = "tis_peak_strength", qc_x = "frame0_top", qc_y = "psites_unique")),
    rc_view_request("qc", tab = "readlengths", settings = set(rl_value = "frame", rl_group = "study", rl_sort = "n", rl_reads = "unique", rl_quality = "strict")),
    rc_view_request("qc", study = "PRJNA231536"),
    rc_view_request("data", study = "PRJNA231536"),
    rc_view_request("codon_atlas", s, tab = "species", settings = set(site = "A", other_species = "saccharomyces_cerevisiae")),
    rc_view_request("stop_atlas", s, settings = set(scale = "absolute")),
    rc_view_request("tis_atlas", s),
    rc_view_request("gene_card", s, locus = "ATF4", tab = "best", settings = set(top_n = "25")),
    rc_view_request("select", s))
  for (r in reqs) same_request(r, roundtrip(r))
  # every schema key and every setting field is covered by a round trip above
  covered <- unique(unlist(lapply(reqs, function(r) names(r$settings))))
  expect_setequal(setdiff(rc_view_request_setting_fields(), covered), character())
})

test_that("QC settings: inputs -> link -> inputs; defaults are left out, tab decides which settings travel", {
  inputs <- list(`qc-lib_mapper` = "unique", `qc-lib_anchor` = "TTS", `qc-scope` = "all", `qc-grade_by` = "YEAR",
                 `qc-colour` = "group", `qc-hist_metric` = "frame0_top", `qc-x` = "rRNA_Pct", `qc-y` = "frame0_top")
  lib <- rc_link_capture("qc", inputs, "library")
  expect_identical(lib, list(qc_mapper = "unique", qc_anchor = "TTS"))
  col <- rc_link_capture("qc", inputs, "collection")
  expect_identical(col, list(qc_colour = "group", qc_x = "rRNA_Pct"))  # scope, grade_by, hist, y are defaults
  r <- roundtrip(rc_view_request("qc", run = "SRR1049093", settings = lib))
  a <- rc_link_settings_to_apply("qc", r)
  expect_identical(a$values, list(`qc-lib_mapper` = "unique", `qc-lib_anchor` = "TTS"))
  # the exact QA link (overnight 03) now carries both radios
  url <- app_share_link_url(rc_view_request("qc", run = "SRR1049093", settings = lib), base = "https://ribocrypt.org",
                            collection = "all_samples-Saccharomyces_cerevisiae", explicit_scope = TRUE)
  expect_match(url, "qc_mapper=unique", fixed = TRUE); expect_match(url, "qc_anchor=TTS", fixed = TRUE)
  # defaults on request (the link wins as a whole)
  expect_identical(rc_link_settings_to_apply("qc", r, defaults = TRUE)$values[["qc-scope"]], "all")
  # deferred metric selects: the link's value when the collection lists it, else the default
  rc <- roundtrip(rc_view_request("qc", settings = col))
  expect_identical(qc_link_metric_selection(rc, c("frame0_top", "psites_unique", "rRNA_Pct")),
                   list(hist_metric = "frame0_top", x = "rRNA_Pct", y = "frame0_top"))
  expect_identical(qc_link_metric_selection(rc, c("frame0_top", "psites_unique"))$x, "psites_unique")
  expect_identical(qc_link_metric_selection(NULL, "frame0_top")$x, "psites_unique")
})

test_that("invalid values in a link are dropped and reported, never applied", {
  r <- app_share_link_parse("?level=qc&run=SRR1&qc_mapper=bogus&qc_anchor=TTS")$request
  a <- rc_link_settings_to_apply("qc", r)
  expect_identical(a$values, list(`qc-lib_anchor` = "TTS"))
  expect_identical(a$dropped, "qc_mapper")
  expect_identical(rc_link_capture("qc", list(`qc-lib_mapper` = NA, `qc-lib_anchor` = "XYZ")), list())
  # unknown keys of newer links are ignored, the rest opens
  expect_identical(app_share_link_parse("?level=qc&run=SRR1&future_key=1")$request$run, "SRR1")
})

test_that("precedence: a URL with any selection or setting wins as a whole over restored state", {
  d <- list(gene = "ACTB", mapper = "all", groups = NULL)
  restored <- list(groups = "my last selection", gene = "ATF4")
  expect_identical(rc_link_resolve(list(gene = "MYC"), restored, d),
                   list(source = "url", state = list(gene = "MYC", mapper = "all", groups = NULL)))
  expect_identical(rc_link_resolve(list(), restored, d)$source, "restored")
  expect_identical(rc_link_resolve(list(), restored, d)$state$gene, "ATF4")
  expect_identical(rc_link_resolve(list(gene = "", x = NULL), NULL, d), list(source = "default", state = d))
  expect_identical(rc_link_resolve(NULL, list(gene = NA), d)$source, "default")
  # which URLs carry state
  has <- function(u) { q <- if (grepl("?", sub("#.*", "", u), fixed = TRUE)) shiny::parseQueryString(sub("^[^?]*\\?", "", sub("#.*", "", u))) else list()
                       rc_link_query_has_state(q, if (grepl("#", u, fixed = TRUE)) sub("^[^#]*", "", u) else "") }
  expect_false(has("https://ribocrypt.org/"))
  expect_false(has("?level=qc"))                                  # navigation only
  expect_false(has("?level=select&collection=all_samples-Homo_sapiens"))
  expect_false(has("?level=single_locus&target=megabrowser"))
  expect_true(has("?level=single_locus&target=megabrowser&locus=ATF4"))   # address-bar link without subset
  expect_true(has("?level=qc&run=SRR1"))
  expect_true(has("?level=qc&qc_mapper=unique"))
  expect_true(has("?level=single_locus&locus=X&preset=fig6c_v1"))
  expect_true(has("?dff=all_merged-Homo_sapiens&gene=ATF4"))     # classic browser API
  expect_true(has("#MegaBrowser?motif=TIS"))
  expect_true(has("#Observatory?obs_state=abc"))
  expect_true(has("?level=meta_loci&locus_set=stored:TIS&scope=all"))
  # the Select restore uses the same rule
  expect_identical(rc_select_restore_url_keys(), rc_link_state_keys())
  expect_true(rc_select_restore_url_has_selection(list(level = "qc", qc_anchor = "TTS")))
})

test_that("the stored selection is never restored over a link's collection, even when another collection was first", {
  expect_false(rc_select_restore_allowed(0L, url_selection = TRUE, first = TRUE))
  expect_false(rc_select_restore_allowed(0L, url_selection = TRUE, first = FALSE, collection = "all_samples-Mus_musculus",
                                         url_collection = "all_samples-Mus_musculus"))
  expect_true(rc_select_restore_allowed(0L, url_selection = TRUE, first = FALSE, collection = "all_samples-Homo_sapiens",
                                        url_collection = "all_samples-Mus_musculus"))
  expect_true(rc_select_restore_allowed(0L, url_selection = FALSE, first = TRUE))
})

test_that("JS selection-restore key list equals rc_link_state_keys()", {
  js <- readLines(system.file("js", "umap_selection_restore.js", package = "RiboCrypt"))
  i <- grep("var URL_KEYS", js)
  block <- paste(js[i:(i + 6L)], collapse = " ")
  block <- sub("\\];.*$", "", sub("^.*URL_KEYS = \\[", "", block))
  keys <- gsub('^\\s*"|"\\s*$', "", strsplit(block, ",")[[1]])
  expect_identical(keys, rc_link_state_keys())
})

test_that("canonical address bar: a resolved view replaces the requested one; the same view gives nothing", {
  r <- rc_view_request("single_locus", s, locus = "ATF4-ENSG00000128272", target = "megabrowser", from = "data")
  v <- rc_view_request("single_locus", s, locus = "YAL069W_mRNA", target = "megabrowser")
  q <- rc_link_canonical_query(r, v, "all_samples-Saccharomyces_cerevisiae")
  expect_match(q, "locus=YAL069W_mRNA", fixed = TRUE)
  expect_false(grepl("ATF4", q))
  expect_match(q, "from=data", fixed = TRUE)                       # back-link kept
  expect_match(q, "collection=all_samples-Saccharomyces_cerevisiae", fixed = TRUE)
  expect_null(rc_link_canonical_query(r, structure(c(unclass(r)[setdiff(names(r), "from")]), class = "rc_view_request"), "c"))
  # settings of an intermediate committed view (controls still arriving) never reach the address bar: only the locus
  rp <- rc_view_request("single_locus", NULL, locus = "ATF4", target = "megabrowser", settings = list(preset = "fig6c_v1"))
  vp <- rc_view_request("single_locus", NULL, locus = "ENST00000674920", target = "megabrowser", settings = list(hv = "abc"))
  qp <- rc_link_canonical_query(rp, vp)
  expect_match(qp, "locus=ENST00000674920&preset=fig6c_v1", fixed = TRUE); expect_false(grepl("hv=", qp))
  expect_null(rc_link_canonical_query(rc_view_request("single_locus", NULL, locus = "ENST00000674920", target = "megabrowser",
                                                      settings = list(preset = "fig6c_v1")), vp))
  expect_null(rc_link_canonical_query(r, NULL))
  expect_null(rc_link_canonical_query(r, rc_view_request("qc", run = "SRR1")))
  expect_identical(rc_link_view_key(r), "single_locus_megabrowser")
  expect_null(rc_link_view_key(rc_view_request("single_locus", s, locus = "X", target = "browser")))
})

test_that("row action gene: the remembered gene only when the target species has it (overnight 08)", {
  yeast <- data.table::data.table(value = c("YAL069W_mRNA", "YFL039C_mRNA", "YJL052W_mRNA"),
                                  label = c("YAL069W-YAL069W", "ACT1-YFL039C", "TDH1-YJL052W"))
  mouse <- data.table::data.table(value = c("ENSMUST1", "ENSMUST2"), label = c("Atf4-ENSMUSG1", "Actb-ENSMUSG2"))
  genes <- function(coll) switch(coll, `all_samples-Saccharomyces_cerevisiae` = yeast, `all_samples-Mus_musculus` = mouse, NULL)
  cols <- c("all_samples-Saccharomyces_cerevisiae", "all_samples-Mus_musculus", "all_samples-Homo_sapiens")
  expect_identical(rc_open_in_locus("Saccharomyces cerevisiae", "ATF4-ENSG00000128272", cols, genes), "ACT1-YFL039C")
  expect_identical(rc_open_in_locus("Mus musculus", "ATF4-ENSG00000128272", cols, genes), "Atf4-ENSMUSG1")
  expect_identical(rc_open_in_locus("Saccharomyces cerevisiae", "YFL039C_mRNA", cols, genes), "YFL039C_mRNA")
  expect_identical(rc_open_in_locus("Homo sapiens", "ATF4-ENSG00000128272", cols, genes), "ATF4-ENSG00000128272")  # list unknown
  expect_identical(rc_open_in_locus(NULL, "ATF4", cols, genes), "ATF4")
  expect_identical(rc_open_in_locus("Danio rerio", "ATF4", cols, genes), "ATF4")  # no collection
})

test_that("Heatmap link: preset + overrides; returning to the preset gives its canonical link (daily 01)", {
  p6 <- megabrowser_preset_state("fig6c")
  values <- utils::modifyList(megabrowser_link_defaults(), c(p6$settings, p6$view)[intersect(names(c(p6$settings, p6$view)),
                                                                                            names(megabrowser_link_defaults()))])
  # untouched preset: the token alone
  e0 <- megabrowser_link_encode(values, "fig6c_v1")
  expect_identical(e0, list(preset = "fig6c_v1", hv = NULL))
  expect_identical(megabrowser_link_encode(values, NULL)$preset, "fig6c_v1")       # recognised without the session flag
  # collapse on: preset kept, collapse as override
  v1 <- values; v1$collapsed_clusters <- TRUE
  e1 <- megabrowser_link_encode(v1, "fig6c_v1")
  expect_identical(e1$preset, "fig6c_v1"); expect_false(is.null(e1$hv))
  r1 <- roundtrip(rc_view_request("single_locus", NULL, locus = "ENST00000674920", target = "megabrowser",
                                  settings = megabrowser_share_settings(100, e1$preset) |> c(list(hv = e1$hv))))
  d1 <- megabrowser_link_decode(r1)
  expect_true(d1$settings$collapsed_clusters)
  expect_identical(d1$view$rank_by, "ISR_noATF4"); expect_identical(d1$view$rank_breaks, "50,90")
  expect_identical(d1$view$anchor_region, "27:282"); expect_true(d1$view$rank_stretch)
  expect_identical(d1$settings$min_count, 100L)
  # decode -> values -> encode is the identity
  dv <- c(d1$settings[setdiff(names(d1$settings), "min_count")], d1$view)
  expect_identical(megabrowser_link_encode(dv, "fig6c_v1"), e1)
  # collapse back off: canonical preset link again
  expect_identical(megabrowser_link_encode(values, "fig6c_v1"), e0)
  # no preset: only the changed controls, decoded over the defaults
  v2 <- megabrowser_link_defaults(); v2$normalization <- "cpm"; v2$kmer <- 5L; v2$rank_by <- "ISR"
  e2 <- megabrowser_link_encode(v2, NULL)
  expect_null(e2$preset)
  d2 <- megabrowser_link_decode(rc_view_request("single_locus", NULL, locus = "X", target = "megabrowser", settings = list(hv = e2$hv)))
  expect_identical(d2$settings$normalization, "cpm"); expect_identical(d2$settings$kmer, 5L); expect_identical(d2$view$rank_by, "ISR")
  expect_null(d2$settings$min_count)
  # defaults: nothing to carry
  expect_identical(megabrowser_link_encode(megabrowser_link_defaults(), NULL), list(preset = NULL, hv = NULL))
  # old link (preset only) opens as the full preset; links without preset/hv leave the controls alone
  old <- app_share_link_parse("?level=single_locus&target=megabrowser&locus=ENST00000674920&preset=fig6c_v1&scope=all")$request
  d0 <- megabrowser_link_decode(old)
  expect_identical(d0$view, megabrowser_link_base("fig6c_v1")[names(megabrowser_rank_view_defaults())])
  expect_null(megabrowser_link_decode(rc_view_request("single_locus", NULL, locus = "X", target = "megabrowser")))
  # a broken hv is ignored, the preset still applies
  bad <- rc_view_request("single_locus", NULL, locus = "X", target = "megabrowser", settings = list(preset = "fig6c_v1", hv = "%%%"))
  expect_identical(megabrowser_link_decode(bad)$view$rank_by, "ISR_noATF4")
  # read-back before drawing: draw-time controls and minimum reads
  # link audit 2026-12-16: the coordinate mode and region controls are draw-time controls too
  expect_identical(megabrowser_link_expected(d1, 50), list(region_type = "leader+cds", kmer = 1L, frame = FALSE,
                                                           normalization = "max", viewMode = FALSE, collapsed_introns = FALSE,
                                                           collapsed_introns_width = 30, extendLeaders = 0, extendTrailers = 0,
                                                           other_tx = FALSE, min_count = 50))
})

test_that("Heatmap -> Meta-loci hands over the plotted libraries with explicit run IDs (daily 02)", {
  all_runs <- sprintf("SRR%02d", 1:10)
  plotted <- c("SRR01", "SRR02", "SRR03", "SRR05", "SRR08", "SRR09")
  h <- rc_handoff_plotted_subset(NULL, plotted, all_runs, "Homo sapiens")
  expect_identical(h$subset$groups, list(`Plotted in Heatmap` = c("SRR01", "SRR02", "SRR03", "SRR05", "SRR08", "SRR09")))
  expect_identical(c(h$n_plotted, h$n_selection), c(6L, 10L))
  expect_match(h$note, "6 libraries plotted in the Heatmap (of 10 in the collection)", fixed = TRUE)
  # with an active selection: its groups, restricted to the plotted runs
  sel <- rc_subset(list(DMSO = c("SRR01", "SRR02", "SRR04"), Thaps = c("SRR05", "SRR06", "SRR08")), "Homo sapiens", label = "ISR")
  h2 <- rc_handoff_plotted_subset(sel, plotted, all_runs, "Homo sapiens")
  expect_identical(h2$subset$groups, list(DMSO = c("SRR01", "SRR02"), Thaps = c("SRR05", "SRR08")))
  expect_match(h2$subset$label, "^ISR, plotted in Heatmap \\(4 libraries\\)$")
  expect_match(h2$note, "of 6 in the active selection", fixed = TRUE)
  # everything plotted: the selection is handed over unchanged, no note
  h3 <- rc_handoff_plotted_subset(sel, all_runs, all_runs, "Homo sapiens")
  expect_identical(h3$subset, sel); expect_null(h3$note)
  expect_null(rc_handoff_plotted_subset(NULL, all_runs, all_runs, "Homo sapiens")$subset)
  # nothing plotted yet: unchanged
  expect_identical(rc_handoff_plotted_subset(sel, character(), all_runs, "Homo sapiens")$subset, sel)
})

test_that("read-back: success is reported only after the inputs hold the link's values", {
  calls <- list()
  shiny::testServer(function(id) shiny::moduleServer(id, function(input, output, session) {
    rc_link_confirm(input, list(lib_mapper = "unique", lib_anchor = "TTS"),
                    function(ok, missing = character()) calls[[length(calls) + 1L]] <<- list(ok = ok, missing = missing))
  }), {
    session$setInputs(lib_mapper = "all", lib_anchor = "TIS")
    expect_length(calls, 0L)
    session$setInputs(lib_mapper = "unique")
    expect_length(calls, 0L)               # one of two applied: no success yet
    session$setInputs(lib_anchor = "TTS")
    expect_length(calls, 1L)
    expect_true(calls[[1]]$ok)
    session$setInputs(lib_anchor = "TIS")  # one report only
    expect_length(calls, 1L)
  })
  calls <- list()
  shiny::testServer(function(id) shiny::moduleServer(id, function(input, output, session) {
    rc_link_confirm(input, list(x = "a"), function(ok, missing = character()) calls[[length(calls) + 1L]] <<- list(ok = ok, missing = missing),
                    timeout_s = 0.2)
  }), {
    session$setInputs(x = "b")
    Sys.sleep(0.3)
    session$elapse(300)
    expect_length(calls, 1L)
    expect_false(calls[[1]]$ok); expect_identical(calls[[1]]$missing, "x")
  })
  done <- NULL
  rc_link_confirm(list(), list(), function(ok, missing = character()) done <<- ok)
  expect_true(done)
})

test_that("QC page applies a link's chart settings on arrival (testServer)", {
  sent <- list()
  testthat::local_mocked_bindings(updateRadioButtons = function(session, inputId, ..., selected = NULL) sent[[inputId]] <<- selected,
                                  updateSelectInput = function(session, inputId, ..., selected = NULL) sent[[inputId]] <<- selected,
                                  .package = "shiny")
  r <- app_share_link_parse("?level=qc&run=SRR1049093&qc_mapper=unique&qc_anchor=TTS&qc_colour=INHIBITOR&qc_x=rRNA_Pct")$request
  applied <- rc_link_apply(NULL, "qc", r, prefix = "qc-")
  expect_identical(sent, list(lib_mapper = "unique", lib_anchor = "TTS", colour = "INHIBITOR"))  # qc_x waits for its choices
  expect_identical(applied[["qc-x"]], "rRNA_Pct")
})
