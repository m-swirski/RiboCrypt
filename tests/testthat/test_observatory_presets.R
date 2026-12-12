# Preset selections and the last selection per species (B2.2).

preset_meta <- function() {
  data.frame(Run = paste0("SRR", 1:12), stringsAsFactors = FALSE,
    BioProject = c("P1", "P1", "P1", "P2", "P2", "P2", "P3", "P3", "P4", "P4", "P5", "P6"),
    TISSUE = c("liver", "liver", "liver", "liver", "brain", "brain", "brain", "kidney", "liver", "brain", "", NA),
    CELL_LINE = c("HepG2", "HepG2", "", "", "", "", "", "HEK293", "HepG2", "", "HEK293", "HEK293"),
    INHIBITOR = c("chx", "frozen", "chx", "chx", "chx", "frozen", "harr", "chx", "frozen", "frozen", "chx", ""),
    FRACTION = c(rep("", 10), "mito", "mito"), CONDITION = "free text")
}
preset_row <- function(filters, split = "", paired = FALSE, label = "Test preset", id = "t")
  rc_presets_validate(data.frame(id = id, label = label, description = "d", filters = filters, split = split, paired = paired))

test_that("preset tables are validated: harmonised fields only, never CONDITION", {
  expect_identical(rc_presets_fields(), c("INHIBITOR", "TISSUE", "CELL_LINE", "FRACTION", "QC_GRADE"))
  ok <- preset_row('{"TISSUE":["liver"]}', "TISSUE")
  expect_identical(names(ok), c("id", "label", "description", "filters", "split", "paired", "min_libs"))
  expect_false(ok$paired); expect_identical(ok$min_libs, 1L)
  expect_error(preset_row('{"CONDITION":["stress"]}'), "not harmonised: CONDITION")
  expect_error(preset_row('{"TISSUE":["liver"]}', "CONDITION"), "not harmonised: CONDITION")
  expect_error(preset_row('{"BioProject":["P1"]}'), "not harmonised")
  expect_error(preset_row('{}'), "JSON object|no filter")
  expect_error(preset_row('{"TISSUE":{"at_least":3}}'), "Unknown filter rule")
  expect_error(preset_row('{"TISSUE":["liver"]}', paired = TRUE), "paired needs a split")
  expect_error(rc_presets_validate(data.frame(id = c("a", "a"), label = "x", description = "", filters = '{"TISSUE":["liver"]}', split = "")), "unique")
  expect_error(rc_presets_validate(data.frame(id = "a", label = "x")), "needs the columns")
  f <- rc_presets_filters('{"TISSUE":{"min_studies":3,"top":8},"INHIBITOR":["chx","frozen"]}')
  expect_identical(f$TISSUE, list(min_studies = 3L, top = 8L)); expect_identical(f$INHIBITOR, c("chx", "frozen"))
  expect_identical(rc_presets_filters('{"QC_GRADE":"A"}')$QC_GRADE, "A")
})

test_that("every shipped preset file is valid; species without a file get the generic presets", {
  files <- list.files(system.file("presets", package = "RiboCrypt"), pattern = "\\.csv$", full.names = TRUE)
  expect_setequal(basename(files), c("homo_sapiens.csv", "mus_musculus.csv"))
  for (f in files) {
    p <- rc_presets_read(f)
    expect_gte(nrow(p), 4L)
    expect_false(any(grepl("CONDITION", paste(p$filters, p$split))), info = f)
    expect_true(all(nchar(p$description) > 20L), info = f)
  }
  expect_match(rc_presets_file("Homo sapiens"), "homo_sapiens.csv$"); expect_match(rc_presets_file("Mus musculus"), "mus_musculus.csv$")
  expect_identical(rc_presets_file("Danio rerio"), ""); expect_identical(rc_presets_file(NULL), "")
  generic <- rc_presets_for("Danio rerio")
  expect_identical(generic$id, c("tissues", "cell_lines", "inhibitors", "grade_a", "grade_ab"))
  expect_identical(rc_presets_for("Homo sapiens")$id[1], "cell_lines4")
})

test_that("a preset becomes named groups through the metadata-selection API", {
  md <- preset_meta()
  x <- rc_presets_subset(preset_row('{"TISSUE":["brain","liver"]}', "TISSUE", label = "Two tissues"), md, "Homo sapiens")
  expect_s3_class(x, "rc_subset"); expect_identical(x$source, "metadata"); expect_identical(x$label, "Two tissues")
  expect_identical(rc_subset_group_names(x), c("brain", "liver"))             # the order the preset names them in
  expect_identical(x$groups$liver, c("SRR1", "SRR2", "SRR3", "SRR4", "SRR9"))
  expect_identical(x$recipe$group_descriptions$liver, "Preset \"Two tissues\": TISSUE = liver")
  st <- rc_selgroups_from_subset(x)                                             # what a click does (groups$import)
  expect_identical(rc_selgroups_names(st), c("brain", "liver"))
  expect_identical(st$groups[[1]]$description, "Preset \"Two tissues\": TISSUE = brain")
  # no split: one group named after the preset; two filters are combined
  one <- rc_presets_subset(preset_row('{"CELL_LINE":["HepG2"],"INHIBITOR":["chx"]}', label = "HepG2 CHX"), md, "Homo sapiens")
  expect_identical(one$groups, list(`HepG2 CHX` = "SRR1"))
  # rule: values with enough studies, most studies first, capped
  expect_identical(rc_presets_rule_values(md, "TISSUE", list(min_studies = 3L, top = 8L)), c("liver", "brain"))   # same studies: more libraries first
  expect_identical(rc_presets_rule_values(md, "TISSUE", list(min_studies = 1L, top = 1L)), "liver")
  expect_identical(rc_presets_rule_values(md, "TISSUE", list(min_studies = 9L, top = 8L)), character())
  rule <- rc_presets_subset(preset_row('{"TISSUE":{"min_studies":3,"top":8}}', "TISSUE"), md, "Homo sapiens")
  expect_identical(rc_subset_group_names(rule), c("liver", "brain"))
  expect_false(any(c("SRR11", "SRR12") %in% rc_subset_runs(rule)))             # libraries without a tissue are in no group
  # paired: only studies that have every group (P1 and P2 have chx and frozen)
  paired <- rc_presets_subset(preset_row('{"INHIBITOR":["frozen","chx"]}', "INHIBITOR", paired = TRUE), md, "Homo sapiens")
  expect_identical(paired$groups, list(chx = c("SRR1", "SRR3", "SRR4", "SRR5"), frozen = c("SRR2", "SRR6")))
  expect_identical(rc_subset_group_names(paired), c("frozen", "chx"))
  expect_match(paired$recipe$group_descriptions$chx, "only studies that have every group")
  expect_null(rc_presets_subset(preset_row('{"INHIBITOR":["harr","frozen"]}', "INHIBITOR", paired = TRUE), md, "Homo sapiens"))
  # nothing selected, or a field the species does not have
  expect_null(rc_presets_subset(preset_row('{"TISSUE":["testis"]}'), md, "Homo sapiens"))
  expect_null(rc_presets_subset(preset_row('{"QC_GRADE":["A"]}'), md, "Homo sapiens"))
  graded <- rc_presets_metadata(md, data.frame(Run = c("SRR1", "SRR2", "SRR3"), grade = c("A", "B", "A")))
  expect_identical(rc_presets_subset(preset_row('{"QC_GRADE":["A"]}', label = "QC grade A only"), graded, "Homo sapiens")$groups,
                   list(`QC grade A only` = c("SRR1", "SRR3")))
})

test_that("chips: libraries and studies are counted live and empty presets are hidden", {
  md <- preset_meta()
  presets <- rc_presets_validate(data.frame(id = c("a", "b", "c", "d"), label = c("Liver", "Testis", "Mito", "Grade A"), description = "d",
    filters = c('{"TISSUE":["liver"]}', '{"TISSUE":["testis"]}', '{"FRACTION":["mito"]}', '{"QC_GRADE":["A"]}'), split = ""))
  tab <- rc_presets_counts(presets, md, "Homo sapiens")
  expect_identical(tab$id, c("a", "c"))                                        # testis: nothing; grade: no grades yet
  expect_identical(tab$libraries, c(5L, 2L)); expect_identical(tab$studies, c(3L, 2L)); expect_identical(tab$groups, c(1L, 1L))
  expect_identical(nrow(rc_presets_counts(presets[2, ], md, "Homo sapiens")), 0L)
  chip <- as.character(rc_presets_chip("sel-preset_click", tab[1, ]))
  expect_match(chip, "5 libraries · 3 studies", fixed = TRUE); expect_match(chip, 'data-preset="a"', fixed = TRUE)
  expect_match(chip, "sel-preset_click", fixed = TRUE)
  expect_match(as.character(rc_presets_chip("x", data.frame(id = "z", label = "Z", description = "d", libraries = 1234L, studies = 1L, groups = 2L))),
               "1,234 libraries · 1 study", fixed = TRUE)
  generic <- rc_presets_counts(rc_presets_for("Danio rerio"), md, "Danio rerio")
  expect_identical(generic$id, c("tissues", "cell_lines", "inhibitors"))
  expect_identical(generic$groups, c(2L, 1L, 2L))
})

test_that("every shipped preset selects libraries in the real metadata of its organism", {
  meta_file <- path.expand("~/livemount/Bio_data/NGS_pipeline/metadata_done_samples_extended.csv")
  qc_file <- path.expand("~/livemount/Bio_data/NGS_pipeline/metadata_done_samples_extended_qc.csv")
  skip_if(!file.exists(meta_file) || !file.exists(qc_file), "The server's library metadata is not available")
  cols <- c("Run", "BioProject", "ScientificName", "LIBRARYTYPE", "INHIBITOR", "TISSUE", "CELL_LINE", "FRACTION")
  md <- data.table::fread(meta_file, select = cols, showProgress = FALSE)
  # grades as the app computes them need the collection; the QC table gives the same graded / not graded split for the
  # test: a library with frame and depth columns can get a grade A in principle
  withr::local_options(RiboCrypt.library_qc = qc_file)
  for (f in list.files(system.file("presets", package = "RiboCrypt"), pattern = "\\.csv$", full.names = TRUE)) {
    organism <- md$ScientificName[match(sub("\\.csv$", "", basename(f)), gsub("[^a-z0-9]+", "_", tolower(md$ScientificName)))]
    expect_false(is.na(organism), info = f)
    lib <- md[ScientificName == organism & LIBRARYTYPE == "RFP"]
    collection <- paste0("all_samples-", gsub(" ", "_", organism))
    grades <- tryCatch(qc_collection_data(ORFik::read.experiment(collection, validate = FALSE))$table[, c("Run", "grade"), with = FALSE],
                       error = function(e) NULL)
    presets <- rc_presets_read(f)
    if (is.null(grades)) presets <- presets[!grepl("QC_GRADE", presets$filters), ]
    tab <- rc_presets_counts(presets, rc_presets_metadata(lib, grades), organism)
    expect_identical(tab$id, presets$id, info = paste(organism, ": presets that select nothing:", paste(setdiff(presets$id, tab$id), collapse = ", ")))
    expect_true(all(tab$libraries >= 1L & tab$studies >= 1L), info = organism)
    expect_true(all(tab$groups[presets$split != ""] >= 2L), info = paste(organism, "split presets make at least two groups"))
  }
})

test_that("last selection: JSON round trip keeps names, colours, descriptions and one-library groups", {
  st <- rc_selgroups_add(rc_selgroups_empty(), c("SRR1", "SRR2"), "liver", source = "metadata", description = "TISSUE = liver")
  st <- rc_selgroups_add(st, "SRR3", "one", colour = "#123456")
  json <- rc_select_restore_json(st, "Homo sapiens", "all_samples-Homo_sapiens")
  expect_type(json, "character"); expect_match(json, '"runs":["SRR3"]', fixed = TRUE)
  back <- rc_select_restore_state(json, "Homo sapiens", "all_samples-Homo_sapiens", paste0("SRR", 1:5))
  expect_identical(rc_selgroups_names(back), c("liver", "one"))
  expect_identical(lapply(back$groups, function(g) g$runs), list(c("SRR1", "SRR2"), "SRR3"))
  expect_identical(back$groups[[2]]$colour, "#123456"); expect_identical(back$groups[[1]]$colour, st$groups[[1]]$colour)
  expect_identical(back$groups[[1]]$description, "TISSUE = liver")
  expect_s3_class(rc_selgroups_to_subset(back, "Homo sapiens"), "rc_subset")
  # libraries that left the collection are dropped; a group without libraries is not restored
  part <- rc_select_restore_state(json, "Homo sapiens", "all_samples-Homo_sapiens", c("SRR2", "SRR9"))
  expect_identical(lapply(part$groups, function(g) g$runs), list("SRR2"))
  expect_null(rc_select_restore_state(json, "Homo sapiens", "all_samples-Homo_sapiens", "SRR9"))
  # never across species or collections, never from broken input
  expect_null(rc_select_restore_state(json, "Mus musculus", "all_samples-Homo_sapiens", "SRR1"))
  expect_null(rc_select_restore_state(json, "Homo sapiens", "other", "SRR1"))
  for (bad in list(NULL, NA_character_, "", "not json", '{"v":2}', '{"v":1,"organism":"Homo sapiens"}', 42))
    expect_null(rc_select_restore_state(bad, "Homo sapiens", "all_samples-Homo_sapiens", "SRR1"))
  expect_null(rc_select_restore_json(rc_selgroups_empty(), "Homo sapiens", "c"))
  expect_null(rc_select_restore_json(st, "Homo sapiens", "c", max_chars = 20))  # too large for the browser store: not saved
})

test_that("last selection: never over existing groups, never over a selection from the URL or from a page", {
  expect_true(rc_select_restore_allowed(0L))
  expect_false(rc_select_restore_allowed(1L))
  expect_false(rc_select_restore_allowed(0L, url_selection = TRUE, first = TRUE))
  expect_true(rc_select_restore_allowed(0L, url_selection = TRUE, first = FALSE))     # a later species switch in the same session
  expect_false(rc_select_restore_allowed(0L, sent_organism = "Homo sapiens", organism = "Homo sapiens"))
  expect_true(rc_select_restore_allowed(0L, sent_organism = "Mus musculus", organism = "Homo sapiens"))
  expect_true(rc_select_restore_url_has_selection(list(level = "global", subset = "abc")))
  expect_true(rc_select_restore_url_has_selection(list(subset_hash = "h")))
  expect_true(rc_select_restore_url_has_selection(list(), "#Observatory?explorer_recipe=eJy"))
  expect_true(rc_select_restore_url_has_selection(list(level = "qc", run = "SRR1")))
  expect_false(rc_select_restore_url_has_selection(list(level = "select", collection = "all_samples-Homo_sapiens"), "#Observatory"))
  expect_false(rc_select_restore_url_has_selection(list(), NULL))
})

test_that("controller: chips, preset click, restore with notice, save and forget", {
  md <- data.table::as.data.table(preset_meta())
  testthat::local_mocked_bindings(name = function(x) x, .package = "ORFik")
  testthat::local_mocked_bindings(organism = function(object) "Homo sapiens", .package = "BiocGenerics")
  run <- function(query = "", stored = NULL, sent_subset = NULL, check) {
    sent <- list(); groups <- NULL; ctl <- NULL
    host <- function(input, output, session) {
      session$sendCustomMessage <- function(type, message) sent[[length(sent) + 1L]] <<- message
      groups <<- rc_selgroups_server("groups", shiny::reactive(md$Run), shiny::reactive("Homo sapiens"))
      ctl <<- observatory_presets_controller(input, output, session, libraries_df = shiny::reactive(md), experiment = shiny::reactive("coll"),
        groups = groups, subset_in = shiny::reactive(sent_subset),
        grades = function(df) data.frame(Run = c("SRR1", "SRR2"), grade = c("A", "B")), grade_delay = 0)
    }
    session <- shiny::MockShinySession$new()
    session$clientData <- shiny::reactiveValues(url_search = query, url_hash = "")
    shiny::testServer(host, {
      session$flushReact()
      ops <- function() vapply(sent, function(m) m$op, "")
      check(session, groups, function() sent, ops, ctl, stored)
    }, session = session)
  }
  json <- rc_select_restore_json(rc_selgroups_add(rc_selgroups_empty(), c("SRR5", "SRR6"), "mine"), "Homo sapiens", "coll")
  # first visit, something stored: restored with a notice, then every change is saved, clearing forgets
  run(stored = json, check = function(session, groups, sent, ops, out, stored) {
    expect_identical(sent()[[1]]$op, "query"); expect_identical(sent()[[1]]$collection, "coll")
    tab <- out$presets()
    expect_true(all(c("cell_lines4", "frozen_chx", "mito", "grade_a") %in% tab$id))        # human file; grades arrived
    session$setInputs(restore_reply = list(collection = "coll", json = stored, nonce = 1))
    expect_identical(rc_selgroups_names(groups$state()), "mine")
    expect_match(out$notice(), "Restored your last selection: 1 group, 2 libraries.")
    expect_identical(out$armed(), "coll")
    # QA2-07: a selection applied by another route (Run list import) replaces the restore notice
    groups$state(rc_selgroups_add(rc_selgroups_empty(), "SRR1", "A")); session$flushReact()
    expect_null(out$notice())
    session$setInputs(preset_click = list(id = "frozen_chx", nonce = 1))
    expect_identical(rc_selgroups_names(groups$state()), c("frozen", "chx")); expect_null(out$notice())
    expect_identical(utils::tail(ops(), 1), "save")
    expect_match(sent()[[length(sent())]]$json, '"name":"frozen"', fixed = TRUE)
    groups$clear(); session$flushReact()
    expect_identical(utils::tail(ops(), 1), "forget")
    session$setInputs(preset_click = list(id = "no such preset", nonce = 2))
    expect_length(groups$state()$groups, 0L)
  })
  # "Start empty" removes the restored groups; dismiss keeps them
  run(stored = json, check = function(session, groups, sent, ops, out, stored) {
    session$setInputs(restore_reply = list(collection = "coll", json = stored, nonce = 1))
    session$setInputs(restore_dismiss = 1)
    expect_null(out$notice()); expect_length(groups$state()$groups, 1L)
    session$setInputs(restore_undo = 1)
    expect_length(groups$state()$groups, 0L); expect_identical(utils::tail(ops(), 1), "forget")
  })
  # a selection in the URL: nothing is restored, but the selection of this visit is remembered afterwards
  run(query = "?level=global&subset=abc", stored = json, check = function(session, groups, sent, ops, out, stored) {
    session$setInputs(restore_reply = list(collection = "coll", json = stored, nonce = 1))
    expect_length(groups$state()$groups, 0L); expect_null(out$notice()); expect_identical(out$armed(), "coll")
    groups$add(c("SRR1", "SRR2"), "new"); session$flushReact()
    expect_identical(utils::tail(ops(), 1), "save")
  })
  # the app rewrote the URL before the page server started: the client still knows that a selection came with it
  run(stored = json, check = function(session, groups, sent, ops, out, stored) {
    session$setInputs(restore_reply = list(collection = "coll", json = stored, url_selection = TRUE, nonce = 1))
    expect_length(groups$state()$groups, 0L); expect_null(out$notice())
  })
  # a page sent a selection for this species, or groups exist already: not restored
  run(stored = json, sent_subset = rc_subset(list(a = "SRR1"), "Homo sapiens"), check = function(session, groups, sent, ops, out, stored) {
    session$setInputs(restore_reply = list(collection = "coll", json = stored, nonce = 1))
    expect_length(groups$state()$groups, 0L); expect_null(out$notice())
  })
  run(stored = json, check = function(session, groups, sent, ops, out, stored) {
    groups$add("SRR9", "typed first"); session$flushReact()
    expect_false("save" %in% ops())                                         # nothing is written before the stored value was read
    session$setInputs(restore_reply = list(collection = "coll", json = stored, nonce = 1))
    expect_identical(rc_selgroups_names(groups$state()), "typed first"); expect_null(out$notice())
    session$setInputs(restore_reply = list(collection = "other", json = stored, nonce = 2))   # stale answer of another species
    expect_identical(rc_selgroups_names(groups$state()), "typed first")
  })
  # nothing stored (or storage blocked): no notice, saving starts
  run(check = function(session, groups, sent, ops, out, stored) {
    session$setInputs(restore_reply = list(collection = "coll", json = NULL, nonce = 1))
    expect_null(out$notice()); expect_identical(out$armed(), "coll")
  })
})

test_that("the browser side of the last selection: save, load, forget; blocked storage never throws", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  withr::local_envvar(RIBOCRYPT_UMAP_RESTORE_JS = system.file("js", "umap_selection_restore.js", package = "RiboCrypt"),
                      RC_RESTORE_URL_KEYS = paste(rc_select_restore_url_keys(), collapse = ","))
  result <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "select-restore.cjs"))), stdout = TRUE, stderr = TRUE))
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
  html <- as.character(observatory_presets_ui(shiny::NS("sel")))
  expect_match(html, 'id="sel-presets"', fixed = TRUE); expect_match(html, 'id="sel-restore_notice"', fixed = TRUE)
})

test_that("controller: QC grades are read only once the Select page shows (not in a background prewarm)", {
  md <- data.table::as.data.table(preset_meta())
  testthat::local_mocked_bindings(name = function(x) x, .package = "ORFik")
  testthat::local_mocked_bindings(organism = function(object) "Homo sapiens", .package = "BiocGenerics")
  reads <- 0L
  host <- function(input, output, session) {
    groups <- rc_selgroups_server("groups", shiny::reactive(md$Run), shiny::reactive("Homo sapiens"))
    observatory_presets_controller(input, output, session, libraries_df = shiny::reactive(md), experiment = shiny::reactive("coll"),
      groups = groups, grades = function(df) { reads <<- reads + 1L; data.frame(Run = c("SRR1", "SRR2"), grade = c("A", "B")) },
      grade_delay = 0)
  }
  session <- shiny::MockShinySession$new()
  session$clientData <- shiny::reactiveValues(url_search = "", url_hash = "")
  shiny::testServer(host, {
    session$setInputs(navbarID = "tutorial")
    session$flushReact()
    expect_identical(reads, 0L)            # hidden: nothing read
    session$setInputs(navbarID = "Observatory")
    session$flushReact()
    expect_identical(reads, 1L)            # shown: read once
    session$setInputs(navbarID = "tutorial"); session$setInputs(navbarID = "Observatory")
    expect_identical(reads, 1L)
  }, session = session)
})
