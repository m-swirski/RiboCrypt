# Library stability model: fake sources -> stable / unstable + reasons (no pipeline data needed)

fake_lib <- function() {
  data.table::data.table(
    Run = c("SRR100001", "SRR100002", "SRR100003", "SRR100004", "SRR200001", "SRR200002", "SRR300001"),
    study = c(rep("PRJNA111-homo_sapiens", 2), rep("GSE222-homo_sapiens", 2), rep("PRJNA111-homo_sapiens_RNA-seq", 2),
              "PRJNA333-mus_musculus"),
    BioProject = c("PRJNA111", "PRJNA111", "PRJNA222", "PRJNA222", "PRJNA111", "PRJNA111", "PRJNA333"),
    organism = c(rep("Homo sapiens", 6), "Mus musculus"),
    modality = c(rep("RFP", 4), "RNA", "RNA", "RFP"))
}

fake_sources <- function(..., use = character()) {
  library_stability_sources(inject = c(list(final = fake_lib()), list(...)), use = use)
}

test_that("a library without any reason is stable; the table has the contract columns", {
  x <- library_stability(fake_sources())
  expect_identical(names(x), c("Run", "study", "BioProject", "organism", "modality", "stable", "reason", "checked_at"))
  expect_true(all(x$stable))
  expect_true(all(x$reason == ""))
  expect_identical(nrow(x), 7L)
  expect_length(attr(x, "sources_not_checked"), 0L)
  expect_match(x$checked_at[1], "^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9:]{8}Z$")
})

test_that("Run keys, experiment names and bare accessions mark the right libraries", {
  src <- fake_sources(
    use = c("jobs", "strand", "board", "codon_register"),
    jobs = data.table::data.table(Run = "SRR100001", study = NA_character_, reason = "queued: re-trim"),
    # the suffix-free experiment name is the Ribo-seq experiment
    board = data.table::data.table(Run = NA_character_, study = "GSE222-homo_sapiens", reason = "board hold"),
    # a bare accession covers every assay of the BioProject unless the row names a modality
    strand = data.table::data.table(Run = NA_character_, study = "PRJNA111", reason = "strand rebuild", modality = "RNA"),
    codon_register = data.table::data.table(Run = c("SRR100001", "SRR999999"), study = NA_character_,
                                            reason = "codon register flag"))
  x <- library_stability(src)
  r <- stats::setNames(x$reason, x$Run)
  expect_identical(r[["SRR100001"]], "codon register flag; queued: re-trim")
  expect_identical(r[["SRR100002"]], "")
  expect_identical(r[["SRR100003"]], "board hold")
  expect_identical(r[["SRR100004"]], "board hold")
  expect_identical(r[["SRR200001"]], "strand rebuild")
  expect_identical(r[["SRR300001"]], "")
  expect_identical(x$stable, !nzchar(x$reason))
  counts <- attr(x, "source_counts")
  expect_identical(counts[source == "board"]$libraries, 2L)

  all_assays <- library_stability(fake_sources(use = "valen", valen = data.table::data.table(
    Run = NA_character_, study = "PRJNA111", reason = "valen batch pending")))
  expect_identical(sum(!all_assays$stable), 4L)
  with_suffix <- library_stability(fake_sources(use = "jobs", jobs = data.table::data.table(
    Run = NA_character_, study = "PRJNA111-homo_sapiens_RNA-seq", reason = "strand rebuild")))
  expect_setequal(with_suffix[stable == FALSE]$Run, c("SRR200001", "SRR200002"))
})

test_that("organism and modality filters; KEEP = FALSE is never stable", {
  x <- library_stability(fake_sources(), organism = "Mus musculus")
  expect_identical(x$Run, "SRR300001")
  x <- library_stability(fake_sources(), organism = "homo_sapiens", modality = "RNA")
  expect_setequal(x$Run, c("SRR200001", "SRR200002"))
  lib <- fake_lib()
  lib$keep <- lib$Run != "SRR100002"
  x <- library_stability(library_stability_sources(inject = list(final = lib), use = character()))
  expect_identical(x[Run == "SRR100002"]$reason, "not kept")
  expect_false(x[Run == "SRR100002"]$stable)
})

test_that("study_stability: a study is stable only when all its libraries are", {
  src <- fake_sources(use = "jobs", jobs = data.table::data.table(
    Run = c("SRR100001", "SRR100003", "SRR100004"), study = NA_character_,
    reason = c("queued: re-shift", "queued: re-shift", "not done")))
  st <- study_stability(library_stability(src))
  expect_identical(names(st), c("study", "BioProject", "organism", "modality", "n", "n_stable", "stable", "reasons"))
  one <- st[study == "PRJNA111-homo_sapiens"]
  expect_identical(c(one$n, one$n_stable), c(2L, 1L))
  expect_false(one$stable)
  expect_identical(one$reasons, "queued: re-shift (1)")
  two <- st[study == "GSE222-homo_sapiens"]
  expect_identical(two$n_stable, 0L)
  expect_identical(two$reasons, "not done (1); queued: re-shift (1)")
  expect_true(st[study == "PRJNA111-homo_sapiens_RNA-seq"]$stable)
  expect_identical(st[study == "PRJNA333-mus_musculus"]$reasons, "")
})

test_that("a missing or failing source is never silently stable", {
  src <- fake_sources(use = c("jobs", "board"))
  src$jobs_dir <- file.path(tempdir(), "no_such_jobs_dir")
  src$board <- file.path(tempdir(), "no_such_board.md")
  expect_warning(x <- library_stability(src), "not checked")
  expect_false(any(x$stable))
  expect_true(all(grepl("unknown: jobs", x$reason) & grepl("unknown: board", x$reason)))
  expect_true(any(grepl("^jobs", attr(x, "sources_not_checked"))))
  expect_true(any(grepl("^board", attr(x, "sources_not_checked"))))

  # a source that only covers one assay leaves the others verifiable
  src <- fake_sources(use = "codon_register")
  src$codon_register <- file.path(tempdir(), "no_such_flags.fst")
  expect_warning(x <- library_stability(src), "codon_register")
  expect_true(all(x[modality == "RNA"]$stable))
  expect_true(all(x[modality == "RFP"]$reason == "unknown: codon_register"))

  # an error inside a source function marks everything it should have covered
  src <- fake_sources(use = "reshift")
  src$reshift_plans <- list(list(plan = NULL))
  expect_warning(x <- library_stability(src), "reshift")
  expect_false(any(x[modality == "RFP"]$stable))
})

test_that("identifiers are found in job text and list files", {
  tok <- stability_tokens(c("rebuild PRJNA541924-mus_musculus_RNA-seq and GSE1-homo_sapiens",
                            "subset realign_PRJNA599422-homo_sapiens_20261127.csv; PRJNA99 (SRR1234567, ERR7654321)",
                            "job rna-PRJNA339006-strand"))
  expect_setequal(tok$study, c("PRJNA541924-mus_musculus_RNA-seq", "GSE1-homo_sapiens", "PRJNA599422-homo_sapiens"))
  expect_setequal(tok$accession, c("PRJNA99", "PRJNA339006"))
  expect_setequal(tok$run, c("SRR1234567", "ERR7654321"))
})

test_that("pending agent_sync jobs: argv, list files, status and read-only notes", {
  dir <- file.path(tempdir(), paste0("jobs_", as.integer(runif(1, 1, 1e9))))
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  list_file <- file.path(dir, "batch1.txt")
  writeLines(c("PRJNA111-homo_sapiens_RNA-seq"), list_file)
  job <- function(id, status, argv, note = "", ...) {
    jsonlite::write_json(c(list(id = id, status = status, argv = as.list(argv), cwd = dir, note = note), list(...)),
                         file.path(dir, paste0(id, ".json")), auto_unbox = TRUE)
  }
  job("rna-strand-rebuild-b1", "queued", c("Rscript", "rebuild_strand.R", list_file), "RNA strand rebuild batch 1")
  job("pshift-apply-re04", "running", c("bash", "run.sh", "GSE222-homo_sapiens"), "P-shift apply")
  job("retrim-old", "done", c("bash", "run.sh", "PRJNA333-mus_musculus"), "re-trim wave")
  job("verify", "queued", c("Rscript", "verify.R", "PRJNA333-mus_musculus"), "verify apply set; read-only")
  job("dead", "blocked", c("bash", "run.sh", "PRJNA333-mus_musculus"), "re-trim", ended = "2026-11-27T06:55:27+00:00")
  src <- fake_sources(use = "jobs")
  src$jobs_dir <- dir
  x <- library_stability(src)
  r <- stats::setNames(x$reason, x$Run)
  expect_identical(unname(r[c("SRR200001", "SRR200002")]), rep("strand rebuild", 2))
  expect_identical(unname(r[c("SRR100003", "SRR100004")]), rep("queued: re-shift", 2))
  expect_identical(unname(r[c("SRR100001", "SRR300001")]), c("", ""))
})

test_that("outputs and P-shift freshness from a scan table", {
  now <- 1.8e9
  scan <- data.table::data.table(
    study = c(rep("PRJNA111-homo_sapiens", 2), rep("GSE222-homo_sapiens", 2), "PRJNA333-mus_musculus",
              rep("PRJNA111-homo_sapiens_RNA-seq", 2)),
    modality = c(rep("RFP", 5), "RNA", "RNA"), branch = "all",
    Run = c("SRR100001", "SRR100002", "SRR100003", "SRR100004", "SRR300001", "SRR200001", "SRR200002"),
    has_raw = TRUE, raw_mtime = now - 5000,
    has_output = c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE), out_mtime = now - 4000,
    has_downstream = TRUE, down_mtime = c(now, now, now, now, now, now - 9000, now),
    table_entry = c(TRUE, TRUE, TRUE, TRUE, TRUE, NA, NA), table_mtime = c(now - 3990, now - 3990, now, now, now, NA, NA),
    pending = c(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE),
    provenance = c("ok", "ok", "mismatch", NA, NA, NA, NA), unfinalized = FALSE)
  src <- fake_sources(use = "outputs", scan = scan)
  x <- library_stability(src)
  r <- stats::setNames(x$reason, x$Run)
  expect_identical(r[["SRR100001"]], "")
  expect_identical(r[["SRR100002"]], "queued: re-shift")
  expect_identical(r[["SRR100003"]], "pshift stale")           # provenance record does not match
  expect_identical(r[["SRR100004"]], "pshift stale")           # no record, table edited, nothing rewritten
  expect_identical(r[["SRR300001"]], "outputs missing")
  expect_identical(r[["SRR200001"]], "downstream stale")
  expect_identical(r[["SRR200002"]], "")
})

test_that("scan of a small processed-data tree: provenance record decides P-shift freshness", {
  root <- file.path(tempdir(), paste0("processed_", as.integer(runif(1, 1, 1e9))))
  on.exit(unlink(root, recursive = TRUE))
  aligned <- file.path(root, "PRJNA111-homo_sapiens", "aligned")
  for (d in c("ofst", "pshifted/.offset_provenance", "cov_RLE")) dir.create(file.path(aligned, d), recursive = TRUE)
  offsets <- data.frame(fraction = 28:29, offsets_start = c(-12L, -12L))
  shifts <- list()
  for (run in c("SRR100001", "SRR100002")) {
    raw <- file.path(aligned, "ofst", paste0(run, ".ofst"))
    shifted <- file.path(aligned, "pshifted", paste0(run, "_pshifted.ofst"))
    writeLines("raw", raw); writeLines("shifted", shifted)
    writeLines("cov", file.path(aligned, "cov_RLE", paste0(run, "_pshifted.covqs")))
    identity <- function(p) list(path = p, size = file.size(p), mtime = as.numeric(file.mtime(p)))
    saveRDS(list(schema = 1L, raw = identity(raw), shifted = identity(shifted), offsets = offsets),
            file.path(aligned, "pshifted", ".offset_provenance", paste0(run, ".rds")))
    shifts[[raw]] <- offsets
  }
  shifts[[2]]$offsets_start <- c(-12L, -13L) # table edited after the files were written
  saveRDS(shifts, file.path(aligned, "pshifted", "shifting_table.rds"))
  src <- fake_sources(use = "outputs")
  src$processed[["RFP"]] <- root
  lib <- fake_lib()[1:2]
  scan <- stability_scan_outputs(src, cbind(lib, study_base = lib$study))
  expect_identical(scan$provenance, c("ok", "mismatch"))
  expect_true(all(scan$has_output & scan$has_downstream & scan$table_entry))
  x <- library_stability(library_stability_sources(inject = list(final = lib), use = "outputs",
                                                   processed = c(RFP = root)))
  expect_identical(x$reason, c("", "pshift stale"))
})

test_that("board holds, Valen lists, re-trim and re-shift plans are read from files", {
  dir <- file.path(tempdir(), paste0("queues_", as.integer(runif(1, 1, 1e9))))
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  board <- file.path(dir, "BOARD.md")
  writeLines(c("# board", "## Active holds and windows", "", "| Work | Owner | State | Next |", "| --- | --- | --- | --- |",
               "| reshift of PRJNA333 | a | RUNNING 2026-11-19 | Do not touch |",
               "| old thing GSE222 | a | DONE 2026-11-20 | - |",
               "## Recent state", "| x PRJNA111 | a | RUNNING | - |"), board)
  wave <- file.path(dir, "valen_wave01.txt"); writeLines(c("PRJNA111", "PRJNA222"), wave)
  Sys.setFileTime(wave, Sys.time() - 3600)
  fin <- file.path(dir, "valen_import_finalize_20990101.csv")
  data.table::fwrite(data.table::data.table(exp = "GSE222-homo_sapiens", status = "ok"), fin)
  plan <- file.path(dir, "plan.csv")
  data.table::fwrite(data.table::data.table(Run = c("SRR100001", "SRR100002"), category = c("retrim", "retrim")), plan)
  verify <- file.path(dir, "wave_01_verify.csv")
  data.table::fwrite(data.table::data.table(run = "SRR100002", pass = TRUE), verify)
  review <- file.path(dir, "review.csv")
  data.table::fwrite(data.table::data.table(Run = c("SRR100003", "SRR100003", "SRR100004", "SRR300001"),
                                            read_length = c(28, 29, 28, 30),
                                            class = c("apply: frame fix", "apply: frame fix", "hold: no peak", "drop: low depth")), review)
  applied <- file.path(dir, "applied.tsv")
  data.table::fwrite(data.table::data.table(Run = "SRR100003", read_length = 28), applied, sep = "\t")
  src <- fake_sources(use = c("board", "valen", "retrim", "reshift"))
  src$board <- board
  src$valen_lists <- list(RFP = wave)
  src$valen_finalized <- file.path(dir, "valen_import_finalize_2*.csv")
  src$retrim_plans <- list(list(plan = plan, verify = file.path(dir, "wave_*_verify.csv")))
  src$reshift_plans <- list(list(plan = review, applied = applied))
  expect_silent(x <- library_stability(src))
  r <- stats::setNames(x$reason, x$Run)
  expect_identical(r[["SRR100001"]], "queued: re-trim; valen batch pending")
  expect_identical(r[["SRR100002"]], "valen batch pending")        # re-trim verified
  expect_identical(r[["SRR100003"]], "queued: re-shift")           # length 29 not applied; Valen study finalized
  expect_identical(r[["SRR100004"]], "re-shift proposal held")
  expect_identical(r[["SRR300001"]], "board hold")
  expect_identical(r[["SRR200001"]], "")                           # Valen list was for Ribo-seq only
})

test_that("the stability product is registered and round-trips through the contract", {
  rc_register_stability_products()
  p <- rc_products("library_stability")
  expect_identical(p$scope, "collection")
  expect_identical(p$file, "library_stability.fst")
  expect_identical(p$version, 1L)
  x <- library_stability(fake_sources())
  out <- file.path(tempdir(), paste0("stab_", as.integer(runif(1, 1, 1e9))), "all_samples-Homo_sapiens")
  on.exit(unlink(dirname(out), recursive = TRUE))
  rc_product_write("library_stability", x, file.path(out, "app_products"), runs = x$Run)
  back <- rc_product_get("library_stability", out)
  expect_identical(back$Run, x$Run)
  expect_identical(back$stable, x$stable)
  expect_identical(rc_product_info(back)$source, "precomputed")
})
