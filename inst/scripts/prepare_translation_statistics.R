#!/usr/bin/env Rscript
# Add statistics products (redesign steps 3 and 4/P4-P5) to a new immutable Translation release.
#   Rscript prepare_translation_statistics.R <source_run> <base_release_with_functions> <new_release> [kernel_dir] [threads]
# The new release hard-links every file of the base release (cp -al) and adds or replaces (new inodes only):
#   function_scores.fst  + z_random, p_random, q_random (random-set statistic on the TE absolute proportionality
#                          network; q = Benjamini-Hochberg over ALL non-member pairs of the predictable terms, and
#                          separately over all non-member pairs of the moderate terms)
#   tier_calibration.csv (P5, predictions made with older labels checked against later annotation)
#   gene_contrasts.fst + gene_contrasts_index.fst (P4, precomputed descriptive contrasts per gene, sorted by gene)
#   function_manifest.json (statistics_present = TRUE), release.json, output_manifest.csv
# Progress lines start with "progress:".
suppressPackageStartupMessages({library(data.table); library(fst); library(jsonlite); library(Matrix)})
args <- commandArgs(TRUE); stopifnot(length(args) >= 3L)
source_run <- normalizePath(args[1]); base_release <- normalizePath(args[2]); new_release <- args[3]
kernel_dir <- if (length(args) >= 4L) normalizePath(args[4]) else normalizePath("~/shared_workspace/hakon_playground/Ribo_RNA_matching")
threads <- if (length(args) >= 5L) as.integer(args[5]) else 8L
log <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n", sep = " ")
check <- function(ok, msg) { if (!isTRUE(ok)) stop("CHECK FAILED: ", msg); log("check ok:", msg) }
script_file <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
pkg_dir <- dirname(dirname(dirname(script_file)))
if (file.exists(file.path(pkg_dir, "DESCRIPTION"))) suppressMessages(pkgload::load_all(pkg_dir, quiet = TRUE, export_all = FALSE))
build_ns <- asNamespace("RiboCrypt"); tfb <- function(name) get(name, envir = build_ns)
kernel_files <- file.path(kernel_dir, "R", c("fig4_helpers.R", "fig4_neighbor_voting.cpp"))
source(kernel_files[1]); Rcpp::sourceCpp(kernel_files[2])
sha <- function(f) sub(" .*", "", system2("sha256sum", shQuote(f), stdout = TRUE))

log("progress: reading inputs")
scores_src <- readRDS(file.path(source_run, "fig5/all_current_prediction_scores.rds"))
profiles <- readRDS(file.path(source_run, "fig4/functional_profiles.rds"))$profiles
genes <- as.data.table(scores_src$genes)[, .(gene_id)]
fs <- setDT(read_fst(file.path(base_release, "function_scores.fst")))
terms <- setDT(read_fst(file.path(base_release, "function_terms.fst")))
atlas_go <- readRDS(file.path(base_release, "atlas_go.rds"))
memberships <- unique(as.data.table(atlas_go$memberships)[, .(GO_ID, gene_id)])
scored <- terms[term_tier %in% c("predictable", "moderate"), GO_ID]
pred_terms <- terms[term_tier == "predictable", GO_ID]
check(setequal(unique(fs$GO_ID), scored), sprintf("function_scores covers the %d scored terms", length(scored)))
check(identical(rownames(profiles$TE), genes$gene_id), "profiles follow the gene table")

# ---- z / p / q (random-set null) ----
log("progress: TE network")
net <- fig4_abs_network(profiles$TE, threads = threads)
dev <- max(abs(net$degree - scores_src$degree$TE)); check(dev <= 1e-8, sprintf("TE network degree equals stored degree (%.2e)", dev))
mm <- memberships[GO_ID %in% scored]
M <- sparseMatrix(i = match(mm$gene_id, genes$gene_id), j = match(mm$GO_ID, scored), x = 1, dims = c(nrow(genes), length(scored)))
check(!anyNA(match(mm$gene_id, genes$gene_id)), "members are atlas genes")
log("progress: random-set statistic for", length(scored), "terms")
zz <- tfb("tfb_random_set_z")(net$weights, M); rm(net); gc(FALSE)
colnames(zz$z) <- colnames(zz$p) <- scored
fam <- split(scored, terms[match(scored, GO_ID), term_tier])
q <- zz$p; q[] <- NA_real_
for (f in names(fam)) q[, fam[[f]]] <- tfb("tfb_bh_matrix")(zz$p[, fam[[f]], drop = FALSE])
n_tests <- vapply(fam, function(f) sum(!is.na(zz$p[, f])), 1)
log("tests per family:", paste(names(n_tests), n_tests, collapse = ", "))
gi <- match(fs$gene_id, genes$gene_id); ti <- match(fs$GO_ID, scored)
fs2 <- copy(fs)
fs2[, `:=`(z_random = zz$z[cbind(gi, ti)], p_random = zz$p[cbind(gi, ti)], q_random = q[cbind(gi, ti)])]
check(fs2[novelty_class == "known_member", all(is.na(z_random))] && fs2[novelty_class != "known_member", !anyNA(z_random)],
      "z defined exactly for the non-member rows")
o <- fs2[novelty_class != "known_member" & GO_ID %in% pred_terms][order(p_random)]
check(!is.unsorted(o$q_random), "q monotone in p within the predictable family")
rm(zz, q); gc(FALSE)

# ---- P5 calibration ----
log("progress: tier calibration")
temporal <- fread(file.path(source_run, "fig5/temporal_top1_predictions_and_later_support.csv"), integer64 = "double")
per_term <- fread(file.path(source_run, "fig5/temporal_validation_per_term.csv"), integer64 = "double")
cal <- tfb("tfb_tier_calibration")(temporal, per_term)
check(cal[tier == "te_top_1_percent", n_predictions_old_labels] == nrow(temporal), "calibration rows = temporal predictions")
print(cal)

# ---- P4 gene contrasts ----
log("progress: gene contrasts")
audit <- fread(file.path(base_release, "descriptive_precompute_audit.csv"), integer64 = "double",
               colClasses = list(character = c("study", "context", "cache_key")))
audit <- audit[status == "cached_descriptive"][order(cache_key, context != "__all__")]
audit <- audit[!duplicated(cache_key)]
paths <- file.path(base_release, "fit_cache", paste0(audit$cache_key, ".rds"))
check(all(file.exists(paths)), sprintf("%d distinct cached contrasts present", nrow(audit)))
gc_tab <- tfb("tfb_gene_contrasts")(lapply(paths, readRDS), as.data.frame(audit))
gc_idx <- tfb("tfb_gene_index")(gc_tab$gene_id)
check(!anyDuplicated(gc_idx$gene_id) && sum(gc_idx$to - gc_idx$from + 1L) == nrow(gc_tab), "gene index covers every row once")

# ---- release directory ----
log("progress: writing release", new_release)
if (!dir.exists(new_release)) {
  tmp_dir <- paste0(new_release, ".partial"); if (dir.exists(tmp_dir)) unlink(tmp_dir, recursive = TRUE)
  stopifnot(system2("cp", c("-al", shQuote(base_release), shQuote(tmp_dir))) == 0L, file.rename(tmp_dir, new_release))
}
new_release <- normalizePath(new_release)
old_sha <- vapply(file.path(base_release, c("function_scores.fst", "function_manifest.json", "release.json", "output_manifest.csv")), sha, "")
write_new <- function(name, writer) { path <- file.path(new_release, name); tmp <- paste0(path, ".tmp"); writer(tmp); stopifnot(file.rename(tmp, path)); path }
write_new("function_scores.fst", function(p) write_fst(fs2, p, compress = 50))
write_new("tier_calibration.csv", function(p) fwrite(cal, p))
write_new("gene_contrasts.fst", function(p) write_fst(gc_tab, p, compress = 50))
write_new("gene_contrasts_index.fst", function(p) write_fst(gc_idx, p))
build_code <- c(script_file, file.path(pkg_dir, "R", "translation_functions_build.R"), kernel_files)
build_code <- setNames(as.list(vapply(build_code, sha, "")), build_code)
man <- fromJSON(file.path(base_release, "function_manifest.json"), simplifyVector = FALSE)
man$statistics_present <- TRUE
man$statistics <- list(build_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), base_release = base_release, build_code = build_code,
  random_set = "z: summed TE absolute proportionality weight to the term members versus the exact mean and variance for the same number of genes drawn without replacement from all other genes; p one-sided normal; q Benjamini-Hochberg per family over all non-member pairs (not only stored rows)",
  q_families = as.list(n_tests), calibration = "tier_calibration.csv", gene_contrasts = "gene_contrasts.fst + gene_contrasts_index.fst",
  leave_one_context_out = "not built")
new_files <- c("function_scores.fst", "tier_calibration.csv", "gene_contrasts.fst", "gene_contrasts_index.fst")
man$files <- c(Filter(function(f) !f$file %in% new_files, man$files),
  lapply(new_files, function(f) list(file = f, bytes = file.size(file.path(new_release, f)), sha256 = sha(file.path(new_release, f)))))
write_new("function_manifest.json", function(p) write_json(man, p, auto_unbox = TRUE, pretty = TRUE, digits = NA))
rel <- fromJSON(file.path(base_release, "release.json"), simplifyVector = FALSE)
rel$statistics_build <- list(manifest = "function_manifest.json", build_code = build_code, base_release = base_release, build_utc = man$statistics$build_utc)
write_new("release.json", function(p) write_json(rel, p, auto_unbox = TRUE, pretty = TRUE, digits = NA))
all_new <- c(new_files, "function_manifest.json", "release.json")
om <- fread(file.path(base_release, "output_manifest.csv"), integer64 = "double")[!file %in% c(all_new, "output_manifest.csv")]
om <- rbind(om, data.table(file = all_new, bytes = file.size(file.path(new_release, all_new)), sha256 = vapply(file.path(new_release, all_new), sha, "")), fill = TRUE)
write_new("output_manifest.csv", function(p) fwrite(om, p))
check(identical(unname(vapply(file.path(base_release, c("function_scores.fst", "function_manifest.json", "release.json", "output_manifest.csv")), sha, "")), unname(old_sha)), "base release unchanged")
log("progress: done", nrow(fs2), "score rows,", nrow(gc_tab), "gene contrast rows,", nrow(gc_idx), "genes")
