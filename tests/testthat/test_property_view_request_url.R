# Property-based test (seeded random cases, base R generators, no extra package): every view request survives
# share link -> URL -> parseQueryString -> rc_view_request_from_query unchanged, for awkward strings (unicode, &, =, #,
# %, +, spaces, slashes) in loci, ids, group names and labels, subsets packed into the URL, and uploaded locus sets.
# On failure the smallest failing case (by URL length) is reported with its seed, so it can be replayed alone.

prop_chars <- c(letters, LETTERS, 0:9, "-", "_", ".", " ", "&", "=", "#", "%", "+", "/", "?", ":", ",", ";", "'", "é", "ø", "α", "中")
prop_string <- function(min = 1L, max = 12L) {
  s <- paste(sample(prop_chars, sample(min:max, 1L), replace = TRUE), collapse = "")
  if (!nzchar(trimws(s))) "x" else s
}
prop_id <- function() paste0(sample(c("ENST", "ENSG", "SRR", "tx"), 1L), sample(1e6, 1L))
prop_subset <- function() {
  ng <- sample(1:4, 1L)
  groups <- stats::setNames(lapply(seq_len(ng), function(i) paste0("SRR", sample(1e6, sample(1:6, 1L)))),
                            make.unique(vapply(seq_len(ng), function(i) prop_string(1L, 8L), "")))
  rc_subset(groups, sample(c("Homo sapiens", "Mus musculus", "Saccharomyces cerevisiae"), 1L),
            source = "manual", label = prop_string())
}
prop_request <- function() {
  level <- sample(rc_view_levels(), 1L)
  locus <- if (level == "single_locus" || stats::runif(1) < 0.3) list(id = prop_id())
  locus_set <- if (level == "meta_loci" || stats::runif(1) < 0.2) {
    src <- sample(rc_locus_set_sources(), 1L)
    if (src == "upload") list(source = "upload", regions = paste0("chr", sample(1:22, 3L), ":", sample(1e6, 3L), "-", sample(1e6, 3L) + 1e6))
    else list(source = src, id = paste0("set", sample(100, 1L)), anchor = sample(c("start", "stop"), 1L))
  }
  opt <- function(p, f) if (stats::runif(1) < p) f()
  rc_view_request(level, subset = opt(0.6, prop_subset), locus = locus, locus_set = locus_set,
                  target = if (level == "single_locus") sample(c("megabrowser", "browser", "ortholog"), 1L),
                  run = opt(0.3, function() paste0("SRR", sample(1e6, 1L))), study = opt(0.3, prop_string),
                  organism = opt(0.2, prop_string), isoform = opt(0.3, prop_id),
                  region = opt(0.3, function() { a <- sample(1e4, 1L); paste0(a, "-", a + sample(1e3, 1L)) }),
                  tab = opt(0.3, function() sample(c("Differential", "Library metrics", "expression", "tables"), 1L)),
                  from = opt(0.3, function() sample(rc_view_levels(), 1L)))
}
prop_same <- function(a, b) {
  fields <- c("level", "target", rc_view_request_fields(), rc_view_request_view_fields())
  for (f in fields) if (!identical(a[[f]], b[[f]])) return(paste("field", f, ":", format(a[[f]]), "->", format(b[[f]])))
  if (!identical(a$locus$id, b$locus$id)) return("locus id")
  if (!identical(a$locus_set$source, b$locus_set$source) || !identical(a$locus_set$regions, b$locus_set$regions) ||
      (!identical(a$locus_set$source, "upload") && !identical(a$locus_set$id, b$locus_set$id)) ||
      !identical(a$locus_set$anchor, b$locus_set$anchor)) return("locus set")
  if (is.null(a$subset) != is.null(b$subset)) return("subset presence")
  if (!is.null(a$subset)) {
    if (!identical(a$subset$organism, b$subset$organism) || !identical(a$subset$label, b$subset$label)) return("subset organism / label")
    if (!identical(rc_subset_group_names(a$subset), rc_subset_group_names(b$subset))) return("subset group names / order")
    ga <- a$subset$groups[rc_subset_group_names(a$subset)]; gb <- b$subset$groups[rc_subset_group_names(b$subset)]
    if (!identical(lapply(ga, sort), lapply(gb, sort))) return("subset libraries")
  }
  TRUE
}

test_that("property: a view request survives URL serialisation (200 random requests)", {
  n <- as.integer(Sys.getenv("RC_PROPERTY_N", "200"))
  fails <- list()
  for (i in seq_len(n)) {
    seed <- 20261210L + i
    set.seed(seed)
    r <- prop_request()
    url <- rc_view_request_url(r)
    q <- shiny::parseQueryString(sub("^\\?", "", url))
    back <- suppressWarnings(rc_view_request_from_query(q, known_runs = if (!is.null(r$subset)) rc_subset_runs(r$subset)))
    res <- if (is.null(back)) "request not read back (NULL)" else prop_same(r, back)
    if (!isTRUE(res)) fails[[length(fails) + 1L]] <- list(seed = seed, url = url, why = res)
  }
  if (length(fails)) {
    small <- fails[[which.min(vapply(fails, function(f) nchar(f$url), 1L))]]
    fail(sprintf("%d of %d random requests changed on the URL round trip; smallest: seed %d (set.seed(%d); prop_request()): %s\nURL: %s",
                 length(fails), n, small$seed, small$seed, small$why, small$url))
  } else succeed()
})

test_that("property: rc_url_pack / rc_url_unpack are inverse and URL-safe for any UTF-8 text", {
  set.seed(42)
  for (i in 1:200) {
    txt <- paste(replicate(sample(0:20, 1L), prop_string(0L, 30L)), collapse = sample(c("\n", " ", ""), 1L))
    p <- rc_url_pack(txt)
    expect_match(p, "^[A-Za-z0-9_-]*$")
    expect_identical(enc2utf8(rc_url_unpack(p)), enc2utf8(txt), info = paste("case", i))
  }
})
