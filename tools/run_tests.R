#!/usr/bin/env Rscript
# Fast, tiered testthat runner for RiboCrypt (load the package ONCE, then fork one child per test file).
#
#   Rscript tools/run_tests.R                       # tier "fast": files whose last measured time <= 3 s (~1 min)
#   Rscript tools/run_tests.R --tier full           # every tests/testthat/test*.R (~80 s on 12 cores, 6.5 min serial)
#   Rscript tools/run_tests.R --changed             # files whose name shares a word with R/ files changed vs master
#   Rscript tools/run_tests.R --files 'browser|megabrowser' --workers 4
#   Rscript tools/run_tests.R --tier full --update-timings   # rewrite tools/test_timings.tsv from this run
#   Rscript tools/run_tests.R --tier browser        # only the browser (end-to-end) files test_e2e_*.R: real app + headless
#                                                   # Chromium, minutes; --browser adds them to any other tier
#
# Options: --tier fast|full|browser (default fast), --browser, --files <regex on file name>, --changed [ref] (default master),
#   --workers N (default min(12, cores/2)), --max-s S (fast tier cut, default 3), --pkg <dir> (default: this checkout),
#   --out <tsv> (per-file results), --update-timings, --serial (no fork; for debugging).
# Tiers are defined by measured run time (tools/test_timings.tsv), not by hand: a new file without a timing is in the
# fast tier until a full run with --update-timings measures it. Exit status 1 when any expectation failed or errored.
# Why fork: devtools::load_all() takes ~15 s; testthat's own parallel mode (Config/testthat/parallel) starts N callr
# workers that each load the package again and needs edition 3. Forked children share the loaded namespace for free.
# Files are scheduled longest first (LPT) so the 30-40 s files start at once and do not form the tail.
args <- commandArgs(TRUE)
opt <- function(name, default = NULL) { i <- match(name, args); if (is.na(i)) default else if (i == length(args) || startsWith(args[i + 1], "--")) TRUE else args[i + 1] }
script_dir <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) dirname(normalizePath(f)) else "tools" })
pkg <- normalizePath(opt("--pkg", dirname(script_dir)))
tier <- opt("--tier", "fast"); pattern <- opt("--files"); changed <- opt("--changed")
workers <- as.integer(opt("--workers", max(1L, min(12L, parallel::detectCores() %/% 2L))))
max_s <- as.numeric(opt("--max-s", 3)); serial <- isTRUE(opt("--serial", FALSE)) || .Platform$OS.type == "windows"
timing_file <- file.path(pkg, "tools", "test_timings.tsv")
out <- opt("--out", file.path(tempdir(), "rc_test_results.tsv"))

files <- sort(list.files(file.path(pkg, "tests", "testthat"), pattern = "^test.*\\.[rR]$", full.names = TRUE))
timings <- if (file.exists(timing_file)) utils::read.delim(timing_file) else data.frame(file = character(), seconds = numeric())
secs <- stats::setNames(timings$seconds, timings$file)[basename(files)]
if (!is.null(pattern) && !isTRUE(pattern)) files <- files[grepl(pattern, basename(files))]
if (!is.null(changed)) {
  ref <- if (isTRUE(changed)) "master" else changed
  ch <- system2("git", c("-C", shQuote(pkg), "diff", "--name-only", ref, "--", "R", "inst", "tests/testthat"), stdout = TRUE)
  words <- unique(unlist(strsplit(tolower(sub("\\.[A-Za-z]+$", "", basename(ch))), "[_.-]")))
  words <- setdiff(words[nchar(words) >= 4], c("test", "page", "helpers", "module", "data", "utils"))
  direct <- basename(ch[grepl("^tests/testthat/test", ch)])
  hit <- vapply(basename(files), function(f) f %in% direct || any(vapply(words, grepl, logical(1), x = tolower(f), fixed = TRUE)), logical(1))
  files <- files[hit]
  message("changed vs ", ref, ": ", length(ch), " files -> ", length(files), " test files")
  tier <- "changed"
} else if (!is.null(pattern) && !isTRUE(pattern)) {
  tier <- "selected"
} else if (tier == "fast") {
  files <- files[is.na(secs[basename(files)]) | secs[basename(files)] <= max_s]
}
# Browser tier: test_e2e_*.R start the app and a browser; they skip unless RC_BROWSER_TESTS=1, which only
# --tier browser / --browser set (fast and full tiers list them as skipped, at no cost).
if (tier == "browser") files <- files[grepl("^test_e2e_", basename(files))]
if (tier == "browser" || isTRUE(opt("--browser", FALSE))) Sys.setenv(RC_BROWSER_TESTS = "1")
if (!length(files)) { message("no test files selected"); quit(status = 0) }
ord <- order(-ifelse(is.na(secs[basename(files)]), 1, secs[basename(files)]))
files <- files[ord]

t0 <- Sys.time()
Sys.setenv(RC_TEST_TIER = tier, TESTTHAT = "true", NOT_CRAN = "true", OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
options(warn = 1)
suppressMessages(devtools::load_all(pkg, quiet = TRUE, export_all = TRUE, helpers = TRUE))
# one thread per forked worker (data.table / fst default to all cores: N workers x 48 threads thrash)
if (requireNamespace("data.table", quietly = TRUE)) data.table::setDTthreads(1L)
if (requireNamespace("fst", quietly = TRUE)) invisible(fst::threads_fst(1L))
t_load <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
message(sprintf("tier %s: %d files, %d workers, load_all %.1f s", tier, length(files), if (serial) 1L else workers, t_load))

run_one <- function(f) {
  s <- proc.time()[[3]]
  r <- tryCatch(testthat::test_file(f, reporter = "silent", stop_on_failure = FALSE, package = "RiboCrypt", load_package = "none"),
                error = function(e) structure(list(), crash = conditionMessage(e)))
  el <- proc.time()[[3]] - s
  msgs <- character()
  for (t in r) for (e in t$results) if (inherits(e, c("expectation_failure", "expectation_error")))
    msgs <- c(msgs, sprintf("%s > %s: %s", basename(f), t$test, gsub("\\s+", " ", substr(conditionMessage(e), 1, 400))))
  if (!is.null(attr(r, "crash"))) msgs <- c(msgs, sprintf("%s: file crashed: %s", basename(f), attr(r, "crash")))
  df <- if (length(r)) as.data.frame(r) else NULL
  data.frame(file = basename(f), seconds = round(el, 2),
             n = if (is.null(df)) 0L else sum(df$nb), failed = if (is.null(df)) 0L else sum(df$failed),
             error = !is.null(attr(r, "crash")) || (!is.null(df) && any(df$error)), skipped = if (is.null(df)) 0L else sum(df$skipped),
             messages = paste(msgs, collapse = " || "), stringsAsFactors = FALSE)
}
res <- if (serial || workers <= 1) lapply(files, run_one) else
  parallel::mclapply(files, run_one, mc.cores = workers, mc.preschedule = FALSE)
bad_child <- !vapply(res, is.data.frame, logical(1))
if (any(bad_child)) res[bad_child] <- lapply(which(bad_child), function(i)
  data.frame(file = basename(files[i]), seconds = NA, n = 0L, failed = 0L, error = TRUE, skipped = 0L,
             messages = paste("worker died:", paste(format(res[[i]]), collapse = " ")), stringsAsFactors = FALSE))
res <- do.call(rbind, res)
wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
utils::write.table(res, out, sep = "\t", row.names = FALSE, quote = FALSE)
if (isTRUE(opt("--update-timings", FALSE)) && tier == "full" && is.null(pattern) && is.null(changed)) {
  utils::write.table(res[order(res$file), c("file", "seconds")], timing_file, sep = "\t", row.names = FALSE, quote = FALSE)
  message("timings written to ", timing_file)
}
fails <- res[res$failed > 0 | res$error, ]
cat(sprintf("\n%s tier: %d files, %d expectations, %d failed, %d files with errors, %d skipped; wall %.1f s (load %.1f s, sum of file times %.1f s)\n",
            tier, nrow(res), sum(res$n), sum(res$failed), sum(res$error), sum(res$skipped), wall, t_load, sum(res$seconds, na.rm = TRUE)))
if (nrow(fails)) { cat("\nFAILURES\n"); for (m in fails$messages) cat(" -", gsub(" \\|\\| ", "\n - ", m), "\n") }
cat("per-file results:", out, "\n")
quit(status = if (nrow(fails)) 1L else 0L)
