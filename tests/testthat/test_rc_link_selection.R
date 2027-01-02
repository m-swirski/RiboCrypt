# Selections in share links: compact form, link store, missing libraries (R/rc_link_selection.R)
d <- readRDS(test_path("fixtures", "link_collection_runs.rds"))  # public run ids of the two collections, 2027-01-01
link_selections <- function(d) {
  one <- function(org, runs, label) rc_subset(stats::setNames(list(runs), label), org, label = label)
  h <- d[d$organism == "Homo sapiens", ]; m <- d[d$organism == "Mus musculus", ]
  every <- function(x, k) x$Run[seq_len(nrow(x)) %% k == 0L]
  half <- function(x) x$Run[order(vapply(x$Run, digest::digest, "", algo = "xxhash64", serialize = FALSE))][seq_len(nrow(x) %/% 2L)]
  top <- function(x, n) { t <- sort(table(as.character(x$TISSUE)), decreasing = TRUE); split(x$Run, factor(x$TISSUE, levels = names(t)[seq_len(n)])) }
  list(kidney = one("Homo sapiens", h$Run[h$TISSUE == "kidney"], "kidney"),
       human_half = one("Homo sapiens", half(h), "half"),
       human_all_but_10 = one("Homo sapiens", setdiff(h$Run, utils::head(every(h, 600), 10)), "all but 10"),
       human_tissues = rc_subset(top(h, 6), "Homo sapiens", label = "tissues"),
       liver = one("Mus musculus", m$Run[m$TISSUE == "liver"], "liver"),
       mouse_half = one("Mus musculus", half(m), "half"),
       mouse_all_but_10 = one("Mus musculus", setdiff(m$Run, utils::head(every(m, 500), 10)), "all but 10"))
}
sel <- link_selections(d)
# group and run content of every selection (rc_subset hash), pinned: a link must give exactly these
pinned <- c(kidney = "6535e770f478ee92", human_half = "97e4c3664abd25f1", human_all_but_10 = "c404db7692ae1d1a",
            human_tissues = "577dff4fd5a6a2bc", liver = "bd9f86e3756f87f4", mouse_half = "7a552c569852c7d9",
            mouse_all_but_10 = "47e17b4bf8f7dde2")
# a selection no link can hold: random accessions in ten random groups
huge <- local({
  set.seed(1)
  r <- paste0("SRR", sample.int(3e7, 9000))
  rc_subset(split(r, paste0("g", sample.int(10, 9000, TRUE))), "Homo sapiens", label = "huge")
})
huge2 <- rc_subset(list(a = rc_subset_runs(huge)[-1]), "Homo sapiens", label = "huge2")
with_store <- function(code, ...) {
  dir <- withr::local_tempdir()
  withr::local_options(list(RiboCrypt.link_store = dir, ...))
  force(code(dir))
}

test_that("real large selections fit in the link and reopen with the same runs and groups", {
  expect_identical(vapply(sel, function(s) s$hash, ""), pinned)
  expect_identical(lengths(lapply(sel, rc_subset_runs))[c("kidney", "human_half", "human_all_but_10")],
                   c(kidney = 1559L, human_half = 3413L, human_all_but_10 = 6817L))
  for (k in names(sel)) {
    url <- app_share_link_url(rc_view_request("global", sel[[k]]), "https://ribocrypt.org", collection = "c", explicit_scope = TRUE)
    expect_lt(nchar(url), 4600)
    expect_match(url, "[?&]subset=r1\\.[A-Za-z0-9_-]+&")
    back <- app_share_link_parse(url)$request$subset
    expect_identical(back$hash, pinned[[k]])
    expect_identical(back[c("groups", "order", "label", "organism", "modality", "colours")],
                     sel[[k]][c("groups", "order", "label", "organism", "modality", "colours")])
  }
})

test_that("the whole human collection split by tissue fits, and the link stays below the limit of web servers", {
  h <- d[d$organism == "Homo sapiens", ]
  s <- rc_subset(split(h$Run, as.character(h$TISSUE)), "Homo sapiens", label = "TISSUE")
  expect_length(s$groups, 38)
  url <- app_share_link_url(rc_view_request("global", s), "https://ribocrypt.org", collection = "all_samples-Homo_sapiens", store = TRUE)
  expect_match(url, "subset=r1.", fixed = TRUE)
  expect_lt(nchar(url), 7500)
  expect_identical(app_share_link_parse(url)$request$subset$groups, s$groups)
  # long settings leave less room for the selection
  long <- rc_view_request("translons", s, settings = list(tsearch = strrep("a", 2000)))
  expect_match(app_share_link_url(long), "subset_hash=")
})

test_that("every page that shares a selection gives it back", {
  s <- sel$human_tissues
  views <- list(rc_view_request("single_locus", s, locus = "ENST00000674920", target = "megabrowser"),
                rc_view_request("single_locus", s, locus = "ENST00000674920", target = "browser"),
                rc_view_request("meta_loci", s, locus_set = list(source = "stored", id = "TIS")),
                rc_view_request("qc", s, tab = "readlengths", settings = list(rl_sort = "depth")),
                rc_view_request("qc", s, settings = list(qc_scope = "subset")))
  for (lv in c("global", "translons", "select", "codon_atlas", "gene_card", "stop_atlas", "tis_atlas"))
    views <- c(views, list(rc_view_request(lv, s)))
  for (v in views) {
    back <- app_share_link_parse(app_share_link_url(v, "https://x", explicit_scope = TRUE))$request
    expect_identical(back$subset$hash, pinned[["human_tissues"]])
    expect_identical(back[c("level", "target", "tab", "settings")], v[c("level", "target", "tab", "settings")])
  }
  url <- rc_browser_selection_share_url(list(tx = "ENST00000674920"), "https://x", s, "all_samples-Homo_sapiens")
  expect_identical(app_share_link_parse(url)$request$subset$hash, pinned[["human_tissues"]])
})

test_that("group names, colours, leading zeros and other ids survive; the format is frozen", {
  s <- rc_subset(list(b = c("SRR10", "SRR9", "ERR1"), "A é" = c("SRR057511", "DRR3")), "Homo sapiens", label = "golden",
                 colours = c(b = "#ff0000"))
  golden <- "r1.aAlkla63jKp4nGthrFbKV7JS8sjPzVcoTizITM0rVtJRygUKBbkFAFk5QFZ6fk5Kah6Qk65kFa2UBGQ4KhxeqRSro5SsZFUNFLBSUk5LMwACpVodpQKQIpegIKAyVzAZDCMNQFrygNKGOoY6RjqGQF4FkBdby8zIybj8IDMjAwMDIwBeCCSy"
  back <- rc_subset_from_compact(golden)  # a link copied on 2027-01-02
  expect_identical(back$hash, "9718f974e1c10692")
  expect_identical(back[c("groups", "order", "label", "colours")], s[c("groups", "order", "label", "colours")])
  odd <- rc_subset(list(x = c("my lib 1", "SRR1_2", "SRR000", "SRR0", "srr5", "SRR12345678901234567890", "SRR7"), y = "SRR70"), "Yeast", label = "x")
  expect_identical(rc_subset_from_compact(rc_subset_to_compact(odd))$groups, odd$groups)
  only <- rc_subset(list(x = c("a", "b")), "Yeast", label = "x")
  expect_identical(rc_subset_from_compact(rc_subset_to_compact(only))$groups, only$groups)
  v <- c(0, 1, 127, 128, 16383, 16384, 2^31, 2^53)
  expect_identical(rc_varint_read(rc_varint(v)), v)
})

test_that("links made before this version, and small selections, keep the JSON form", {
  s <- rc_subset(list(A = c("SRR1", "SRR2"), B = "SRR3"), "Homo sapiens", label = "small")
  expect_identical(rc_link_subset_param(s), c(subset = rc_url_pack(rc_subset_to_json(s))))
  old <- paste0("?level=global&subset=", rc_url_pack(rc_subset_to_json(rc_subset(list(x = utils::head(sel$kidney$groups$kidney, 900)), "Homo sapiens"))))
  expect_length(rc_subset_runs(app_share_link_parse(old)$request$subset), 900)
  hash_only <- app_share_link_parse("?level=global&subset_hash=abc")$request
  expect_null(hash_only$subset)
  expect_match(rc_view_request_subset_notice(hash_only), "could not be restored")
})

test_that("damaged and hostile values never give libraries", {
  ok <- rc_subset_to_compact(sel$kidney)
  bad <- c(substr(ok, 1, nchar(ok) - 1), substr(ok, 1, 500), paste0(ok, "AAAA"), "r1.", "r1.AAAA", "r1.%2e", paste0("r1.", strrep("A", 70000)),
           "r2.abc", "s1.", "s1.../../etc/passwd", paste0("s1.", strrep("a", 31)), paste0("s1.", strrep("a", 32), "\n"), "s1.ABCDEF0123456789ABCDEF0123456789")
  set.seed(1)
  for (i in 1:60) { p <- sample(4:nchar(ok), 1); x <- ok; substr(x, p, p) <- sample(setdiff(c(letters, LETTERS, 0:9), substr(ok, p, p)), 1); bad <- c(bad, x) }
  for (b in bad) {
    r <- suppressWarnings(rc_view_request_from_query(list(level = "global", subset = b)))
    # the last base64 character can carry unused bits: then the content is unchanged
    if (!is.null(r)) expect_identical(r$subset$hash, pinned[["kidney"]]) else expect_null(r)
  }
  cut <- rc_bad_link_notice(list(level = "select", subset = substr(ok, 1, 500)))
  expect_match(cut$text, "may have been cut off")
  expect_null(cut$tab)
  expect_true(cut$stay)
  expect_null(rc_bad_link_notice(list(level = "select", subset = ok)))
  # right checksum, wrong content
  forge <- function(head, rest = raw(0), n = nchar(head)) {
    b <- memCompress(c(rc_varint(n), charToRaw(head), rest), "gzip")
    paste0("r1.", rc_b64url(c(rc_link_checksum(b), b)))
  }
  h <- '{"o":"Homo sapiens","m":"RFP","l":"x","g":["x"],"p":["SRR"],"n":[2],"x":[]}'
  expect_identical(rc_subset_from_compact(forge(h, rc_varint(c(5, 1))))$groups$x, c("SRR5", "SRR6"))
  expect_error(rc_subset_from_compact(forge(h, rc_varint(5))))
  expect_error(rc_subset_from_compact(forge(h, rc_varint(c(5, 1, 1)))))
  expect_error(rc_subset_from_compact(forge(h, rc_varint(c(5, 1)), n = 1e9)))
  expect_error(rc_subset_from_compact(forge(sub("[2]", "[1e12]", h, fixed = TRUE), rc_varint(5))))
  expect_error(rc_subset_from_compact(forge(sub("[2]", "[1.5]", h, fixed = TRUE), rc_varint(5))))
  expect_error(rc_subset_from_compact(forge(sub("SRR", "../x", h, fixed = TRUE), rc_varint(c(5, 1)))))
  expect_error(rc_subset_from_compact(forge("[1,2]")))
  two <- sub('["x"]', '["x","y"]', h, fixed = TRUE)
  expect_error(rc_subset_from_compact(forge(two, rc_varint(c(5, 1, 0, 7)))))
  expect_error(rc_subset_from_compact(forge(sub('["x"]', '["x","x"]', h, fixed = TRUE), rc_varint(c(5, 1, 0, 1)))))
})

test_that("small links that expand or nest hugely are refused at once", {
  pack <- function(x) rc_url_pack(x)
  forge <- function(rest) { b <- memCompress(rest, "gzip"); paste0("r1.", rc_b64url(c(rc_link_checksum(b), b))) }
  nested <- pack(paste0('{"organism":"H","groups":{"a":[', strrep("[],", 3e5), "1]}}"))  # 1,400 characters: 6 minutes before
  bomb <- pack(paste0('{"organism":"H","groups":{"a":[', strrep("1,", 2e6), "1]}}"))
  for (v in c(nested, bomb, forge(raw(3e6)))) {
    expect_lt(nchar(v), 8000)
    t <- system.time(suppressWarnings(rc_view_request_from_query(list(level = "global", subset = v))))[["elapsed"]]
    expect_lt(t, 5)
  }
  expect_error(rc_url_unpack(bomb), "too large")
  expect_error(rc_link_subset_read(forge(raw(3e6))), "too large")
})

test_that("text in a link is never opened as a file or a web address", {
  f <- withr::local_tempfile(fileext = ".json")
  writeLines(as.character(rc_subset_to_json(rc_subset(list(secret = "SRR1"), "Homo sapiens"))), f)
  expect_null(suppressWarnings(rc_view_request_from_query(list(level = "global", subset = rc_url_pack(f)))))
  leak <- withr::local_tempfile(fileext = ".json"); writeLines('{"v":1,"s":{"targets":["leaked"]}}', leak)
  r <- rc_view_request("single_locus", locus = "ATF4", target = "ortholog", settings = list(ov = rc_url_pack(leak)))
  expect_null(ortholog_link_decode(r))
})

test_that("without a store a selection that fits nowhere keeps the fingerprint and the warning", {
  for (o in list(NULL, "", NA_character_, file.path(tempdir(), "no_such_folder"))) {
    withr::local_options(list(RiboCrypt.link_store = o))
    url <- app_share_link_url(rc_view_request("global", huge), store = TRUE)
    expect_match(url, paste0("subset_hash=", huge$hash), fixed = TRUE)
    expect_identical(rc_link_copy_note(url)$type, "warning")
  }
  expect_false(dir.exists(file.path(tempdir(), "no_such_folder")))
})

test_that("store: only a copied link writes; the same selection has one file; the link reopens it", {
  with_store(function(dir) {
    r <- rc_view_request("global", huge)
    expect_match(app_share_link_url(r), "subset_hash=")          # address bar, exports
    expect_length(list.files(dir, all.files = TRUE, no.. = TRUE), 0)
    url <- app_share_link_url(r, store = TRUE)
    expect_match(url, "subset=s1\\.[0-9a-f]{32}$")
    expect_identical(app_share_link_url(r, store = TRUE), url)
    expect_length(list.files(dir, all.files = TRUE, no.. = TRUE), 1)
    expect_identical(app_share_link_url(r), url)                 # stored already: the address bar keeps it
    expect_identical(app_share_link_parse(url)$request$subset$groups, huge$groups)
    expect_match(rc_link_copy_note(url)$text, "365 days")
    # a selection that fits is never stored
    app_share_link_url(rc_view_request("global", sel$human_all_but_10), store = TRUE)
    expect_length(list.files(dir), 1)
    # ids that are no public archive runs are never stored
    private <- rc_subset(list(a = c(rc_subset_runs(huge), "collab_lib_1")), "Homo sapiens", label = "p")
    expect_match(app_share_link_url(rc_view_request("global", private), store = TRUE), "subset_hash=")
    expect_length(list.files(dir), 1)
  })
})

test_that("store: gone, changed, oversized or foreign files are refused with a clear message", {
  with_store(function(dir) {
    url <- app_share_link_url(rc_view_request("global", huge), store = TRUE)
    f <- list.files(dir, full.names = TRUE)
    text <- readChar(f, file.size(f))
    for (content in c(rc_subset_to_compact(sel$kidney), substr(text, 1, 100), "", strrep("x", 1e5))) {
      cat(content, file = f)
      back <- app_share_link_parse(url)$request
      expect_null(back$subset)
      expect_match(rc_view_request_subset_notice(back), "not there any more")
    }
    unlink(f)
    expect_match(rc_view_request_subset_notice(app_share_link_parse(url)$request), "Ask the sender for a new link")
    expect_identical(app_share_link_url(rc_view_request("global", huge), store = TRUE), url)  # copied again: back
    withr::local_options(list(RiboCrypt.link_store = NULL))
    expect_match(rc_view_request_subset_notice(app_share_link_parse(url)$request), "not there any more")
  })
})

test_that("store: a full store refuses new selections, old files expire, opening one keeps it", {
  with_store(RiboCrypt.link_store_max_files = 1, RiboCrypt.link_store_days = 30, code = function(dir) {
    u1 <- app_share_link_url(rc_view_request("global", huge), store = TRUE)
    expect_message(u2 <- app_share_link_url(rc_view_request("global", huge2), store = TRUE), "full")
    expect_match(u2, "subset_hash=")
    expect_identical(app_share_link_parse(u1)$request$subset$hash, huge$hash)
    f <- list.files(dir, full.names = TRUE)
    Sys.setFileTime(f, Sys.time() - 29 * 86400)
    expect_false(is.null(app_share_link_parse(u1)$request$subset))
    expect_lt(as.numeric(difftime(Sys.time(), file.mtime(f), units = "days")), 1)
    Sys.setFileTime(f, Sys.time() - 31 * 86400)
    writeLines("keep", file.path(dir, "operator_notes.txt"))
    expect_match(app_share_link_url(rc_view_request("global", huge2), store = TRUE), "subset=s1\\.")
    expect_false(file.exists(f))
    expect_true(file.exists(file.path(dir, "operator_notes.txt")))
    expect_null(app_share_link_parse(u1)$request$subset)
  })
  # not expired, but not opened for more than 30 days: gives way when the store is full
  with_store(RiboCrypt.link_store_max_files = 1, code = function(dir) {
    u1 <- app_share_link_url(rc_view_request("global", huge), store = TRUE)
    Sys.setFileTime(list.files(dir, full.names = TRUE), Sys.time() - 31 * 86400)
    expect_match(app_share_link_url(rc_view_request("global", huge2), store = TRUE), "subset=s1\\.")
    expect_length(list.files(dir), 1)
    expect_null(app_share_link_parse(u1)$request$subset)
  })
})

test_that("store: a folder that cannot be written falls back to the warning", {
  skip_if(Sys.info()[["effective_user"]] == "root")
  with_store(function(dir) {
    Sys.chmod(dir, "0555"); on.exit(Sys.chmod(dir, "0755"))
    expect_match(suppressMessages(app_share_link_url(rc_view_request("global", huge), store = TRUE)), "subset_hash=")
  })
})

test_that("a changed collection: missing libraries are named, never replaced", {
  r <- app_share_link_parse(app_share_link_url(rc_view_request("global", sel$human_tissues)))$request
  now <- d$Run[d$organism == "Homo sapiens"]
  expect_null(rc_link_check_runs(r, now)$notice)
  expect_identical(rc_link_check_runs(r, c("SRR1", now))$request$subset$hash, pinned[["human_tissues"]])  # new ones stay out
  lost <- sel$human_tissues$groups[[1]][1:7]
  x <- rc_link_check_runs(r, setdiff(now, lost))
  expect_match(x$notice, "^7 of the 4,426 libraries of this link are not in this collection any more")
  expect_true(all(vapply(lost[1:5], grepl, NA, x = x$notice, fixed = TRUE)) || grepl("...", x$notice, fixed = TRUE))
  expect_setequal(rc_subset_runs(x$request$subset), setdiff(rc_subset_runs(sel$human_tissues), lost))
  none <- rc_link_check_runs(r, "SRR1")
  expect_null(none$request$subset)
  expect_match(none$notice, "^None of the 4,426 libraries")
  expect_s3_class(none$request, "rc_view_request")
  expect_null(rc_link_check_runs(r, NULL)$notice)
  expect_null(rc_link_check_runs(NULL, now)$request)
})

test_that("a link without a known collection opens the one of its species", {
  all <- c("all_samples-Homo_sapiens", "all_samples-Mus_musculus")
  m <- rc_view_request("global", sel$liver)
  expect_identical(rc_link_selection_collection(m, NULL, all, all[1]), all[2])
  expect_identical(rc_link_selection_collection(m, all[1], all, all[1]), all[1])
  expect_null(rc_link_selection_collection(m, NULL, all, all[2]))
  expect_null(rc_link_selection_collection(m, NULL, all[1], all[1]))
  expect_null(rc_link_selection_collection(rc_view_request("global"), NULL, all, all[1]))
})

test_that("the loaded collection is checked once; a selection with no library left is cleared with a notice", {
  seen <- character(); left <- asked <- NULL
  testthat::local_mocked_bindings(showNotification = function(ui, ...) seen <<- c(seen, as.character(ui)), .package = "shiny")
  testthat::local_mocked_bindings(runIDs = function(x, ...) x$runs, name = function(x, ...) x$name)
  r <- rc_view_request("global", sel$liver)
  check <- function(runs, other = NULL) {
    seen <<- character()
    shiny::testServer(function(input, output, session) {
      v2 <- rc_app_v2_state(); v2$subset(other %||% r$subset); v2$request(r)
      rc_link_collection_check_server(v2, r, "all_samples-Mus_musculus")
    }, {
      v2$collection(list(name = "all_samples-Homo_sapiens", runs = "SRR1")); session$flushReact()
      expect_length(seen, 0)  # another collection is not the link's
      v2$collection(list(name = "all_samples-Mus_musculus", runs = NULL)); session$flushReact()
      v2$collection(list(name = "all_samples-Mus_musculus", runs = runs)); session$flushReact()
      left <<- v2$subset(); asked <<- v2$request()$subset
      v2$collection(list(name = "all_samples-Mus_musculus", runs = "SRR2")); session$flushReact()
    })
    length(seen)
  }
  expect_identical(check(sel$liver$groups$liver), 0L)
  expect_identical(check(sel$liver$groups$liver[-1]), 1L)
  expect_match(seen, "^1 of the 1,441 libraries of this link is not")
  expect_identical(rc_subset_runs(left), sel$liver$groups$liver[-1])
  expect_identical(asked$hash, left$hash)
  expect_identical(check("SRR1"), 1L)
  expect_match(seen, "^None of the 1,441")
  expect_null(left); expect_null(asked)
  check("SRR1", other = sel$mouse_half)  # the user chose another selection meanwhile
  expect_identical(left$hash, pinned[["mouse_half"]])
})

test_that("Copy link says what happened to a large selection, also on Tracks", {
  seen <- list(); box <- new.env()
  testthat::local_mocked_bindings(showNotification = function(ui, ..., type = "default") seen[[length(seen) + 1L]] <<- list(text = as.character(ui), type = type), .package = "shiny")
  copy <- function(...) {
    seen <<- list()
    shiny::testServer(app_share_link_server, args = list(...), { session$setInputs(copy = 1); box$url <- last() })
    seen
  }
  tracks <- shiny::reactive(rc_browser_selection_share_url(list(tx = "T1"), "https://x", huge))
  expect_length(copy(url = shiny::reactive(rc_browser_selection_share_url(list(tx = "T1"), "https://x", sel$kidney))), 0)
  expect_match(copy(url = tracks)[[1]]$text, "only its fingerprint")
  with_store(function(dir) {
    expect_match(copy(url = shiny::reactive(rc_browser_selection_share_url(list(tx = "T1"), "https://x", huge)))[[1]]$text, "stored on this server")
    expect_match(box$url, "subset=s1\\.")
  })
})
