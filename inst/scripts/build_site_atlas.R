# build_site_atlas.R: builder of the two "site atlas" products of RiboCrypt app v2 (phase 3, builder F3):
#   stop_atlas  (page "Stop codons and readthrough")  and  tis_atlas  (page "Start codons").
# One pass over the P-site coverage (covRle) of every library of a collection, the same input files as the
# stored TIS / TTS metaprofile tables (meta_collection_tables, all mappers), scored on small windows:
#   * stop windows: nt -150..+59 around the first nt of the stop codon of one transcript per gene
#     (canonical isoform in human, longest CDS otherwise), classes = stop codon x +4 nucleotide (12);
#   * start windows: nt -18..+17 around (a) annotated CDS starts by Kozak class, (b) AUG, the nine near-cognate
#     codons and a control set of other codons in annotated 5' leaders, by the -3 nucleotide (purine or not).
# Output (never Bio_data unless you point <out_dir> there on purpose = publication):
#   <out_dir>/<collection>/app_products/
#     stop_atlas_<org>.fst         Run x class: flank / readthrough counts per frame (raw and gene-normalised) +
#                                  gene-normalised nt profile -60..+59
#     stop_atlas_genes_<org>.fst   gene x study (pooled libraries of --gene-runs): readthrough-window counts
#     stop_atlas_gene_runs_<org>.fst  Run, study of the libraries pooled into the gene table
#     stop_atlas_classes_<org>.fst class table; stop_atlas_gene_info_<org>.fst gene table
#     tis_atlas_<org>.fst          Run x class: leader-normalised nt profile -18..+17, raw counts at 0 and background
#     tis_atlas_classes_<org>.fst  class table
#     .stop_atlas.manifest.rds / .tis_atlas.manifest.rds   (fields of phase3/leadC/CONTRACT.md)
# Usage:
#   Rscript build_site_atlas.R <collection experiment> <out_dir> [workers = 8] [gene_runs.csv | NA] [max_libs | NA] [both | tis]
#   gene_runs.csv: column Run = libraries pooled into the gene table (quality-filtered elongation libraries,
#   written by RiboCrypt:::stop_atlas_gene_runs()); NA = all libraries.
# Progress: <out_dir>/<collection>/build_site_atlas.progress (one line per batch).
suppressPackageStartupMessages({
  library(ORFik); library(data.table); library(GenomicRanges); library(Biostrings); library(fst)
})
SITE_ATLAS_VERSION <- 2L
args <- commandArgs(TRUE)
if (length(args) < 2L && !interactive()) stop("Usage: build_site_atlas.R <collection experiment> <out_dir> [workers] [gene_runs.csv] [max_libs]")
exp_name <- args[1]; out_root <- path.expand(args[2])
workers <- if (length(args) > 2L) as.integer(args[3]) else 8L
gene_runs_file <- if (length(args) > 3L && !args[4] %in% c("NA", "")) args[4] else NA_character_
max_libs <- if (length(args) > 4L && !args[5] %in% c("NA", "")) as.integer(args[5]) else NA_integer_
DO_STOP <- !(length(args) > 5L && identical(args[6], "tis"))   # "tis": only the start codon product (stop product kept)
t0 <- Sys.time()
UP <- 150L; DN <- 60L; W_STOP <- UP + DN          # stop window: rel -150..+59 (rel 0 = first nt of the stop codon)
FLANK <- 1:120                                    # rows of rel -150..-31: codons -50..-11, the CDS reference
RT_FIRST <- 2L; RT_LAST <- 11L                    # readthrough codons after the stop (stop = 0): +2..+11 at most
TW <- 18L; W_TIS <- 2L * TW                       # start window: rel -18..+17 (rel 0 = first nt of the codon)
MAX_SITES <- 20000L; SEED <- 1L
MIN_GENE <- 40                                    # flank P-sites of a gene to enter the gene-normalised sums
MIN_LEADER <- 20                                  # leader P-sites of a transcript to enter the normalised start profiles
NEAR <- c("CTG", "GTG", "TTG", "ACG", "AGG", "AAG", "ATC", "ATT", "ATA")

df <- read.experiment(exp_name, validate = FALSE)
org <- as.character(organism(df))
org_key <- gsub("[^a-z0-9]+", "_", tolower(trimws(org)))
out_dir <- file.path(out_root, exp_name, "app_products")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
progress_file <- file.path(out_root, exp_name, "build_site_atlas.progress")
progress <- function(...) {
  line <- paste0(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), " ", exp_name, " ", sprintf(...))
  cat(line, "\n", file = progress_file, append = TRUE); message(line)
}
progress("start (workers %d)", workers)

# ---- libraries and coverage files (the manifest of the stored metaprofile tables when there is one)
coll_dir <- resFolder(df)
man_file <- file.path(coll_dir, "meta_collection_tables", "motif_manifest.fst")
if (file.exists(man_file)) {
  lib <- read_fst(man_file, as.data.table = TRUE)[, .(Run, cov_path)]
} else {
  runs <- if ("Run" %in% colnames(df)) as.character(df$Run) else ORFik::runIDs(df)
  base <- dirname(as.character(df$filepath))
  cand <- file.path(base, "cov_RLE", paste0(sub("\\.(bam|ofst)$", "", basename(as.character(df$filepath))), "_pshifted.covqs"))
  lib <- data.table(Run = runs, cov_path = cand)
}
lib <- lib[file.exists(cov_path)]
lib[, study := basename(dirname(sub("/aligned/.*$", "/aligned/x", cov_path)))]
lib[, study := sub("/aligned/.*$", "", cov_path)][, study := basename(study)]
if (!is.na(max_libs)) lib <- lib[seq_len(min(.N, max_libs))]
if (!nrow(lib)) { progress("no coverage files: nothing built"); quit(status = 0) }
gene_runs <- if (is.na(gene_runs_file)) lib$Run else intersect(fread(gene_runs_file)$Run, lib$Run)
progress("%d libraries with coverage, %d in the gene table", nrow(lib), length(gene_runs))

# ---- transcripts: one per gene
txdb <- loadTxdb(df)
len <- as.data.table(optimizedTranscriptLengths(df, create.fst.version = FALSE))
sel <- character()
if (org_key == "homo_sapiens") sel <- tryCatch(canonical_isoforms(df), error = function(e) character())
if (!length(sel)) sel <- tryCatch(filterTranscripts(txdb, 0, 30, 0, longestPerGene = TRUE), error = function(e) character())
len <- len[tx_name %in% sel & cds_len >= UP + 51L & cds_len %% 3L == 0L]
cds_all <- loadRegion(txdb, "cds"); mrna_all <- loadRegion(txdb, "mrna")
len <- len[tx_name %in% names(cds_all) & tx_name %in% names(mrna_all)]
cds <- cds_all[len$tx_name]; mrna <- mrna_all[len$tx_name]
pseudo_utr <- mean(len$utr3_len >= 36L) < 0.5      # annotation without 3' UTRs: genomic flank is used
fa <- findFa(df)

# ---- stop windows
mrna_ext <- extendTrailersUntil(mrna, cds, DN + 3L)
stop_last <- stopSites(cds, TRUE, TRUE, TRUE)
win_stop <- windowPerGroup(stop_last, tx = mrna_ext, upstream = UP + 2L, downstream = DN - 3L)
win_stop <- win_stop[widthPerGroup(win_stop) == W_STOP]
sq <- as.character(txSeqsFromFa(win_stop, fa, TRUE))
g <- data.table(tx_name = names(win_stop), stop = substr(sq, UP + 1L, UP + 3L), n4 = substr(sq, UP + 4L, UP + 4L),
                last_codon = substr(sq, UP - 2L, UP))
g <- merge(g, len[, .(tx_name, gene_id, cds_len, utr3_len)], by = "tx_name", sort = FALSE)
stopifnot(identical(g$tx_name, names(win_stop)))
ok <- g$stop %in% c("TAA", "TAG", "TGA") & g$n4 %in% c("A", "C", "G", "T")
progress("stop windows %d, stop codon at the expected position in %.1f %%", nrow(g), 100 * mean(ok))
stopifnot(mean(ok) > 0.9)
# readthrough window per gene: codons +2 .. the codon before the next in-frame stop (at most +11), real 3' UTR only
trail <- substring(sq, UP + 4L)                                     # rel 3..59 = codons 1..19
cod <- function(i) substr(trail, 3L * i - 2L, 3L * i)
next_stop <- rep(20L, length(trail))
for (i in 19:1) next_stop[cod(i) %in% c("TAA", "TAG", "TGA")] <- i
utr_cod <- if (pseudo_utr) rep(19L, nrow(g)) else pmin(g$utr3_len %/% 3L, 19L)
rt_end <- pmin(next_stop - 1L, RT_LAST, utr_cod)
g[, rt_codons := pmax(rt_end - RT_FIRST + 1L, 0L)]
g[rt_codons < 3L, rt_codons := 0L]
g[, next_stop_codon := ifelse(next_stop <= 19L, next_stop, NA_integer_)]
g <- g[ok]; win_stop <- win_stop[ok]
g[, class := paste0(stop, "_", n4)]
stop_classes <- as.vector(outer(c("TAA", "TAG", "TGA"), c("A", "C", "G", "T"), paste, sep = "_"))
g[, ci := match(class, stop_classes)]
G <- nrow(g)
# masks [W_STOP x G] of the readthrough nts per frame are implicit: rows 150 + 3 * RT_FIRST + 1 .. per gene
rt_mask <- matrix(FALSE, W_STOP, G)
rel <- seq_len(W_STOP) - UP - 1L
for (j in which(g$rt_codons > 0L)) rt_mask[rel >= 3L * RT_FIRST & rel < 3L * (RT_FIRST + g$rt_codons[j]), j] <- TRUE
frame_row <- rel %% 3L
gene_symbols <- tryCatch({
  s <- as.data.table(symbols(df)); s[match(g$tx_name, s$ensembl_tx_name), external_gene_name]
}, error = function(e) rep(NA_character_, G))
g[, symbol := gene_symbols]

# ---- start windows
lead <- len[utr5_len >= TW]                                           # annotated leaders only
tis_tab <- NULL
if (nrow(lead) >= 200L) {
  mr <- mrna[lead$tx_name]
  lseq <- as.character(txSeqsFromFa(mr, fa, TRUE))
  lseq <- substr(lseq, 1L, lead$utr5_len + 6L)
  # annotated CDS starts by Kozak class
  p0 <- lead$utr5_len + 1L
  a <- data.table(ti = seq_len(nrow(lead)), pos = p0, codon = substr(lseq, p0, p0 + 2L),
                  m3 = substr(lseq, p0 - 3L, p0 - 3L), p4 = substr(lseq, p0 + 3L, p0 + 3L), region = "CDS start")
  a <- a[codon == "ATG"]
  a[, kozak := c("weak", "medium", "strong")[1L + (m3 %in% c("A", "G")) + (p4 == "G")]]
  a[, class := paste0("CDS_ATG_", kozak)]
  # leader sites: every codon start with 18 nt of leader on both sides of the codon
  L5 <- lead$utr5_len
  okl <- which(L5 >= 2L * TW + 3L)
  sites <- rbindlist(lapply(okl, function(i) {
    p <- (TW + 1L):(L5[i] - TW - 2L)
    s <- lseq[i]
    data.table(ti = i, pos = p, codon = substring(s, p, p + 2L), m3 = substring(s, p - 3L, p - 3L))
  }))
  sites <- sites[!grepl("N", codon) & m3 %in% c("A", "C", "G", "T")]
  # non-AUG sites within 2 nt of an AUG are dropped (the AUG pile would be scored)
  aug <- sites[codon == "ATG", .(ti, pos)]
  near_aug <- unique(rbindlist(lapply(c(-2L, -1L, 1L, 2L), function(d) aug[, .(ti, pos = pos + d)])))
  sites[, near := FALSE]; sites[near_aug, near := TRUE, on = c("ti", "pos")]
  sites <- sites[codon == "ATG" | !near]
  sites[, codon_class := fifelse(codon == "ATG", "ATG", fifelse(codon %in% NEAR, codon, "other"))]
  sites[, kozak := fifelse(m3 %in% c("A", "G"), "R", "Y")]
  sites[, class := paste0("leader_", codon_class, "_", kozak)]
  sites[, region := "5' leader"]
  n_all <- rbind(sites[, .(n_all = .N), by = class], a[, .(n_all = .N), by = class])
  set.seed(SEED)
  sites <- sites[, .SD[if (.N > MAX_SITES) sort(sample.int(.N, MAX_SITES)) else seq_len(.N)], by = class]
  tis_tab <- rbind(a[, .(ti, pos, class, region, codon, kozak)],
                   sites[, .(ti, pos, class, region, codon = codon_class, kozak)])
  tis_tab <- tis_tab[, if (.N >= 30L) .SD, by = class]
  setorder(tis_tab, class, ti, pos)
  # one coverage vector per transcript (leader + first 18 nt of the CDS); the site windows index into it
  tis_tx <- sort(unique(tis_tab$ti))
  lead_w <- lead$utr5_len[tis_tx] + TW
  win_tis <- pmapFromTranscriptF(IRanges(1L, lead_w), mr[tis_tx], removeEmpty = TRUE)
  stopifnot(length(win_tis) == length(tis_tx), all(widthPerGroup(win_tis, FALSE) == lead_w))
  tis_txi <- match(tis_tab$ti, tis_tx)
  lead_start <- cumsum(as.numeric(lead_w)) - lead_w                      # 0-based start of each transcript's vector
  lead_len <- lead$utr5_len[tis_tx]
  tis_base <- lead_start[tis_txi] + tis_tab$pos                          # index of rel 0
  tis_classes <- tis_tab[, .(region = region[1], codon = codon[1], kozak = kozak[1], n_sites = .N), by = class]
  tis_classes <- merge(tis_classes, n_all, by = "class", sort = FALSE)
  tis_ci <- match(tis_tab$class, tis_classes$class)
  progress("start windows %d in %d classes", nrow(tis_tab), nrow(tis_classes))
} else progress("fewer than 200 annotated leaders of %d nt: no tis_atlas for this collection", TW)

names(win_stop) <- paste0("s", seq_along(win_stop))
if (!is.null(tis_tab)) names(win_tis) <- paste0("t", seq_along(win_tis))
windows_all <- if (is.null(tis_tab)) win_stop else if (DO_STOP) c(win_stop, win_tis) else win_tis
n_stop_nt <- if (DO_STOP) W_STOP * G else 0
if (!DO_STOP && is.null(tis_tab)) { progress("tis only: nothing to do"); quit(status = 0) }

score_library <- function(cov_path) {
  out <- tryCatch({
    cov <- fimport(cov_path)
    v <- as.numeric(unlist(coveragePerTiling(windows_all, cov, is.sorted = TRUE), use.names = FALSE))
    stop_part <- gene_part <- NULL
    if (DO_STOP) {
    m <- matrix(v[seq_len(n_stop_nt)], nrow = W_STOP)
    stopifnot(ncol(m) == G)
    # per gene: flank counts per frame, readthrough-window counts per frame (raw)
    flank <- rowsum(m[FLANK, , drop = FALSE], frame_row[FLANK])            # 3 x G (frames 0, 1, 2)
    rt <- rowsum(m * rt_mask, frame_row)                                    # 3 x G
    expd <- sweep(flank, 2L, g$rt_codons / 40, `*`)                         # expected at CDS density, per frame
    # gene-normalised: every gene with at least MIN_GENE flank P-sites is scaled to 1 P-site per flank codon,
    # so each gene counts once whatever its expression (a pooled sum is carried by a few genes)
    ft <- colSums(flank)
    wg <- ifelse(ft >= MIN_GENE, 40 / pmax(ft, 1), 0)
    agg <- function(x) t(rowsum(t(x), g$ci, reorder = TRUE))                # rows x classes present
    scale <- function(x) sweep(x, 2L, wg, `*`)
    present <- sort(unique(g$ci))
    has_rt <- g$rt_codons > 0L
    prof <- agg(scale(m[(UP - 59L):(UP + 60L), , drop = FALSE]))            # 120 x classes: rel -60..+59, normalised
    stop_part <- list(present = present, flank = agg(flank), rt = agg(rt), expd = agg(expd),
                      nflank = agg(scale(flank)), nrt = agg(scale(rt)), nexpd = agg(scale(expd)), prof = prof,
                      n_g = rowsum(as.numeric(wg > 0), g$ci, reorder = TRUE)[, 1],
                      n_g_rt = rowsum(as.numeric(wg > 0 & has_rt), g$ci, reorder = TRUE)[, 1])
    gene_part <- list(rt0 = rt[1, ], rt12 = rt[2, ] + rt[3, ], cds = ft)
    }
    tis_part <- NULL
    if (!is.null(tis_tab)) {
      vt <- if (DO_STOP) v[-seq_len(n_stop_nt)] else v
      stopifnot(length(vt) == sum(lead_w))
      # leader-normalised: every leader with at least MIN_LEADER P-sites is scaled to a mean of 1 P-site per nt
      cs <- c(0, cumsum(vt))
      lead_tot <- cs[lead_start + lead_len + 1] - cs[lead_start + 1]     # cs[k + 1] = sum of the first k values
      w_tx <- ifelse(lead_tot >= MIN_LEADER, lead_len / pmax(lead_tot, 1), 0)
      w_site <- w_tx[tis_txi]
      nprof <- vapply((-TW):(TW - 1L), function(d) rowsum(vt[tis_base + d] * w_site, tis_ci, reorder = TRUE)[, 1],
                      numeric(nrow(tis_classes)))                           # classes x 36
      raw0 <- rowsum(vt[tis_base], tis_ci, reorder = TRUE)[, 1]
      rawbg <- rowsum(vt[tis_base - 15L] + vt[tis_base - 12L] + vt[tis_base - 9L] + vt[tis_base - 6L], tis_ci, reorder = TRUE)[, 1]
      tis_part <- list(prof = nprof, raw0 = raw0, rawbg = rawbg, n_used = rowsum(as.numeric(w_site > 0), tis_ci, reorder = TRUE)[, 1])
    }
    list(stop = stop_part, gene = gene_part, tis = tis_part)
  }, error = function(e) structure(list(error = conditionMessage(e)), class = "site_atlas_error"))
  out
}

# ---- score all libraries in batches
rel_names <- function(lo, hi) paste0("p", ifelse(lo:hi < 0, "m", ""), abs(lo:hi))
stop_rows <- vector("list", nrow(lib)); tis_rows <- vector("list", nrow(lib))
studies <- unique(lib[Run %in% gene_runs]$study)
acc <- list(rt0 = matrix(0, G, length(studies)), rt12 = matrix(0, G, length(studies)), cds = matrix(0, G, length(studies)))
n_lib_study <- setNames(integer(length(studies)), studies)
failed <- character()
batches <- split(seq_len(nrow(lib)), ceiling(seq_len(nrow(lib)) / (workers * 12L)))
for (b in seq_along(batches)) {
  rows <- batches[[b]]
  res <- parallel::mclapply(lib$cov_path[rows], score_library, mc.cores = workers, mc.preschedule = FALSE)
  for (k in seq_along(rows)) {
    i <- rows[k]; r <- res[[k]]
    if (inherits(r, "site_atlas_error") || inherits(r, "try-error") || is.null(r)) { failed <- c(failed, lib$Run[i]); next }
    s <- r$stop
    if (DO_STOP) {
    d <- data.table(Run = lib$Run[i], class = stop_classes[s$present],
                    cds_f0 = s$flank[1, ], cds_f1 = s$flank[2, ], cds_f2 = s$flank[3, ],
                    rt_f0 = s$rt[1, ], rt_f1 = s$rt[2, ], rt_f2 = s$rt[3, ],
                    exp_f0 = s$expd[1, ], exp_f1 = s$expd[2, ], exp_f2 = s$expd[3, ],
                    n_g = s$n_g, n_g_rt = s$n_g_rt,
                    ncds_f0 = s$nflank[1, ], ncds_f1 = s$nflank[2, ], ncds_f2 = s$nflank[3, ],
                    nrt_f0 = s$nrt[1, ], nrt_f1 = s$nrt[2, ], nrt_f2 = s$nrt[3, ],
                    nexp_f0 = s$nexpd[1, ], nexp_f1 = s$nexpd[2, ], nexp_f2 = s$nexpd[3, ])
    p <- as.data.table(t(s$prof)); setnames(p, rel_names(-60L, 59L))
    stop_rows[[i]] <- cbind(d, p)
    }
    if (!is.null(r$tis)) {
      p <- as.data.table(r$tis$prof); setnames(p, rel_names(-TW, TW - 1L))
      tis_rows[[i]] <- cbind(data.table(Run = lib$Run[i], class = tis_classes$class, n_used = r$tis$n_used,
                                        raw_0 = r$tis$raw0, raw_bg = r$tis$rawbg), p)
    }
    if (DO_STOP && lib$Run[i] %in% gene_runs) {
      j <- match(lib$study[i], studies)
      acc$rt0[, j] <- acc$rt0[, j] + r$gene$rt0; acc$rt12[, j] <- acc$rt12[, j] + r$gene$rt12
      acc$cds[, j] <- acc$cds[, j] + r$gene$cds
      n_lib_study[j] <- n_lib_study[j] + 1L
    }
  }
  rm(res); gc(FALSE)
  done <- max(rows)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  progress("batch %d/%d: %d/%d libraries, %.1f min elapsed, about %.1f min left, %d failed", b, length(batches), done, nrow(lib),
           el, el / done * (nrow(lib) - done), length(failed))
}

# ---- write
write_atomic <- function(x, f) { tmp <- paste0(f, ".tmp"); write_fst(x, tmp, compress = 60); stopifnot(file.rename(tmp, f)); f }
in_files <- c(df@txdb, df@fafile)
inputs <- data.table(path = in_files, size = file.size(in_files), mtime = as.numeric(file.mtime(in_files)))
manifest <- function(id, outputs, params, runs) list(
  id = id, version = SITE_ATLAS_VERSION, params = params, runs_digest = digest::digest(sort(unique(runs))),
  inputs = inputs, built_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")), outputs = outputs, n_runs = length(unique(runs)),
  contract = 1L, collection = exp_name, organism = org, failed = failed)
if (DO_STOP) {
stop_tab <- rbindlist(stop_rows)
stop_cls <- g[, .(n_genes = .N, n_genes_rt = sum(rt_codons > 0L), rt_codons = sum(rt_codons)), by = .(class, stop, n4)]
stop_cls <- stop_cls[match(stop_classes, class)][!is.na(class)]
f1 <- write_atomic(stop_tab, file.path(out_dir, sprintf("stop_atlas_%s.fst", org_key)))
f2 <- write_atomic(stop_cls, file.path(out_dir, sprintf("stop_atlas_classes_%s.fst", org_key)))
g[, gi := .I]
f3 <- write_atomic(g[, .(gi, tx_name, gene_id, symbol, stop, n4, last_codon, rt_codons, next_stop_codon, cds_len, utr3_len)],
                   file.path(out_dir, sprintf("stop_atlas_gene_info_%s.fst", org_key)))
# every gene x study pair with a readthrough window and at least 100 flank P-sites (pairs without a P-site in the
# window are kept: they are the denominator of "studies tested")
keep <- which(acc$cds >= 100 & g$rt_codons > 0L, arr.ind = TRUE)
genes_long <- data.table(gi = keep[, 1], study = studies[keep[, 2]], rt_f0 = acc$rt0[keep], rt_f12 = acc$rt12[keep], cds = acc$cds[keep])
depth <- data.table(study = studies, n_libs = as.integer(n_lib_study), cds_total = colSums(acc$cds),
                    genes_cds = colSums(acc$cds >= 40))
f4 <- write_atomic(genes_long, file.path(out_dir, sprintf("stop_atlas_genes_%s.fst", org_key)))
f5 <- write_atomic(depth, file.path(out_dir, sprintf("stop_atlas_gene_studies_%s.fst", org_key)))
f5b <- write_atomic(lib[Run %in% gene_runs & !Run %in% failed, .(Run, study)],
                    file.path(out_dir, sprintf("stop_atlas_gene_runs_%s.fst", org_key)))
params <- list(min_gene = MIN_GENE, up = UP, down = DN, flank_codons = c(-50L, -11L), rt_codons = c(RT_FIRST, RT_LAST), mapper = "all",
               transcripts = if (org_key == "homo_sapiens") "canonical" else "longest CDS per gene", pseudo_utr = pseudo_utr,
               gene_runs = length(gene_runs))
saveRDS(manifest("stop_atlas", c(f1, f2, f3, f4, f5, f5b), params, stop_tab$Run), file.path(out_dir, ".stop_atlas.manifest.rds"))
}
if (!is.null(tis_tab)) {
  tis_out <- rbindlist(tis_rows)
  f6 <- write_atomic(tis_out, file.path(out_dir, sprintf("tis_atlas_%s.fst", org_key)))
  f7 <- write_atomic(tis_classes, file.path(out_dir, sprintf("tis_atlas_classes_%s.fst", org_key)))
  saveRDS(manifest("tis_atlas", c(f6, f7), list(min_leader = MIN_LEADER, window = c(-TW, TW - 1L), max_sites = MAX_SITES, seed = SEED, mapper = "all",
                                               near_cognate = NEAR), tis_out$Run),
          file.path(out_dir, ".tis_atlas.manifest.rds"))
}
progress("DONE %d libraries (%d failed) in %.1f min", nrow(lib) - length(failed), length(failed),
         as.numeric(difftime(Sys.time(), t0, units = "mins")))
file.create(file.path(out_root, exp_name, "build_site_atlas.DONE"))
