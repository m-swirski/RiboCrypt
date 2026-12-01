# Build the start-site support table of one organism (product translon_ti_support.fst; Translons
# card, after M. Swirski's note (a), H011): TI P-sites on each translon's start codon relative to
# the mean per nt over the 5' leader (or transcript), from the organism's initiation-inhibitor
# merged track (<all_merged-Org>_TI/bigwig). Candidate starts = translons of the same transcript
# sharing a stop; ti_rank ranks them (1 = best TI support). Only organisms with a TI track.
# The app reads it via options(RiboCrypt.translon_ti_support = <file or directory>) or
# <reference>/predicted_translons/translon_ti_support.fst.
#
# Usage: Rscript build_translon_ti_support.R <all_merged experiment> <output .fst> [<package source>]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript build_translon_ti_support.R <all_merged-Organism> <output .fst> [<RiboCrypt source>]")
if (length(args) >= 3) devtools::load_all(args[3], quiet = TRUE) else library(RiboCrypt)
suppressPackageStartupMessages(library(data.table))
ns <- asNamespace("RiboCrypt")
t0 <- Sys.time()
df <- ORFik::read.experiment(args[1], validate = FALSE)
org <- as.character(BiocGenerics::organism(df))
files <- ns$translon_ti_track_files(ORFik::resFolder(df), org)
if (is.null(files)) stop("No TI merged track for ", org)
path <- ns$translon_table_file(ORFik::refFolder(df))
tab <- fst::read_fst(path, as.data.table = TRUE)
x <- ns$translon_prepare_table(tab, ns$translon_genome_start_codons(df, tab))
grl <- readRDS(sub("\\.fst$", "_ranges.rds", path))
stopifnot(length(grl) == nrow(x))
tx_ids <- if ("ensembl_tx_name" %in% names(x)) x$ensembl_tx_name else rep(NA_character_, nrow(x))
reg <- ns$translon_ti_regions(grl, ORFik::loadRegion(df, "leaders"), ORFik::loadRegion(df, "mrna"), tx_ids)
cov <- lapply(files, function(f) rtracklayer::import(f, as = "RleList"))
message("inputs ready: ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s")
res <- ns$translon_ti_support_compute(reg$start, reg$region, cov)
out <- cbind(x[, .(ensembl_tx_name = tx_ids, coordinates, type, start_codon = rc_start_codon)], res)
out[, group := paste(ensembl_tx_name, ns$translon_stop_keys(coordinates))]
out[, `:=`(ti_rank = ns$translon_ti_rank(ti_ratio, ti_start), n_starts = .N), by = group]
out[, near_cognate_without_ti := ns$translon_ti_flag(ns$translon_start_class(start_codon), ti_support)]
out[, `:=`(table_mtime = as.numeric(file.mtime(path)), ti_track = dirname(dirname(files[["forward"]])))]
fst::write_fst(out, path.expand(args[2]))
message(sprintf("%s: %d translons, %d multi-start groups -> %s (%.0f s)", org, nrow(out),
                uniqueN(out[n_starts > 1]$group), args[2], as.numeric(difftime(Sys.time(), t0, units = "secs"))))
