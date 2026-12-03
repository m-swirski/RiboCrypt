test_that("malformed Observatory payloads are rejected without breaking startup", {
  valid <- observatory_state_from_inputs("exp", "tissue", "browser",
    list(gene = "G", tx = "T", go = TRUE),
    list(index = "2", active_selection_id = "2", labels = list("2" = "Saved"),
      plot_selections = list("2" = "SRR2"), data_table_selections = list("2" = "SRR2")))
  expect_true(is.list(parse_observatory_url_state_param(make_observatory_url_state_param(valid))))
  malformed <- list(list(v = 2), list(browser = list(kmer = c(1, 2))),
    list(browser = list(log_scale = "invalid")), list(browser = list(colors = "invalid")),
    list(selections = list(order = c("1", "1"), active = "1")),
    list(selections = list(order = "1", active = "1", runs = "SRR1", d = list("1" = 2))))
  for (state in malformed) {
    expect_null(parse_observatory_url_state_param(make_observatory_url_state_param(state)))
  }
  expect_null(parse_observatory_url_state_param(NA_character_))
  expect_null(parse_observatory_url_state_param(c("a", "b")))
})

test_that("shared URLs preserve HTTPS and reverse proxy paths", {
  session <- list(clientData = list(url_protocol = "https:", url_hostname = "example.org",
    url_port = "", url_pathname = "/apps/ribo/"))
  expect_equal(getHostFromURL(session), "https://example.org/apps/ribo")
  session$clientData$url_port <- "8443"
  expect_equal(getHostFromURL(session), "https://example.org:8443/apps/ribo")
  expect_equal(getPageFromURL(url = "#Observatory?obs_state=abc"), "Observatory")
})

test_that("URL collection annotations are loaded together and only when needed", {
  calls <- character()
  local_mocked_bindings(
    name = function(df) df$id,
    get_exp = function(experiment, ...) list(id = experiment),
    get_gene_name_categories = function(df) paste0(df$id, "-names"),
    loadRegion = function(df, region = "mrna") {
      calls <<- c(calls, region)
      paste(df$id, region)
    }, .package = "RiboCrypt")
  initial <- list(id = "human")
  for (state in list(NULL, list(exp = "human"), list(exp = "unknown"))) {
    expect_null(observatory_url_collection_init(state, c("human", "yeast"), initial, ""))
  }
  expect_length(calls, 0)
  restored <- observatory_url_collection_init(list(exp = "yeast"), c("human", "yeast"), initial, "")
  expect_equal(restored, list(df = list(id = "yeast"), names = "yeast-names",
    tx = "yeast mrna", cds = "yeast cds"))
  expect_equal(calls, c("mrna", "cds"))
})

# Select > Browse was removed (2026-12-03): old Browse links (obs_state with view "browser") open
# Single locus > Tracks with the same locus and selection groups.
test_that("old Browse obs_state links become a Tracks request with the same locus and groups", {
  state <- observatory_state_from_inputs("all_samples-Homo_sapiens", "tissue", "browser",
    list(gene = "ATF4-ENSG00000128272", tx = "ENST00000337304", kmer = 3, go = TRUE),
    list(index = c("1", "2"), active_selection_id = "2", labels = list("1" = "liver", "2" = ""),
      plot_selections = list("1" = c("SRR1", "SRR2"), "2" = "SRR3"),
      data_table_selections = list("1" = c("SRR1", "SRR2"), "2" = "SRR3")))
  hash <- paste0("#Observatory?obs_state=", make_observatory_url_state_param(state))
  parsed <- parse_observatory_url(list(), hash)
  r <- rc_legacy_browse_request(parsed, "Homo sapiens")
  expect_s3_class(r, "rc_view_request")
  expect_equal(r$level, "single_locus"); expect_equal(r$target, "browser")
  expect_equal(r$locus$id, "ENST00000337304"); expect_equal(r$locus$gene, "ATF4-ENSG00000128272")
  expect_equal(rc_view_request_tab(r), "browser")
  expect_equal(rc_subset_group_names(r$subset), c("liver", "Selection 2"))
  expect_equal(r$subset$groups$liver, c("SRR1", "SRR2")); expect_equal(r$subset$organism, "Homo sapiens")
  # the same link in the query string
  expect_equal(rc_legacy_browse_request(parse_observatory_url(list(obs_state = make_observatory_url_state_param(state))),
                                        "Homo sapiens")$locus$id, "ENST00000337304")
  # gene only -> the gene is the locus; no organism -> no subset; no locus -> Tracks with the selection
  st <- parsed; st$browser$tx <- NULL
  expect_equal(rc_legacy_browse_request(st, "Homo sapiens")$locus$id, "ATF4-ENSG00000128272")
  expect_null(rc_legacy_browse_request(parsed, NULL)$subset)
  st$browser$gene <- NULL
  sel <- rc_legacy_browse_request(st, "Homo sapiens")
  expect_equal(sel$level, "select"); expect_equal(rc_view_request_tab(sel), "browser"); expect_false(is.null(sel$subset))
  # Select (UMAP) states and non-states are not Browse links
  parsed$view <- "umap"
  expect_null(rc_legacy_browse_request(parsed, "Homo sapiens"))
  expect_null(rc_legacy_browse_request(NULL, "Homo sapiens"))
})

test_that("collection organism comes from the experiment table or the collection name", {
  all_exp <- data.frame(name = c("all_samples-Homo_sapiens", "x"), organism = c("Homo sapiens", NA))
  expect_equal(rc_collection_organism("all_samples-Homo_sapiens", all_exp), "Homo sapiens")
  expect_equal(rc_collection_organism("all_samples-Mus_musculus", all_exp), "Mus musculus")
  expect_null(rc_collection_organism("x", all_exp))
  expect_null(rc_collection_organism(NULL, all_exp))
})
