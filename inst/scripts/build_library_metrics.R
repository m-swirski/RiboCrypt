# Build the library metrics table of one collection for the RiboCrypt "Global / differential" level.
# One row per Run: QC-table metrics, the Pro-Pro / stop-codon pausing fingerprint from the
# collection motif tables, leader:CDS and trailer:CDS from the region totals. score_TOP / score_ISR now come
# from the massiveNGSpipe product library_geneset_scores v2 (pathway modules; one ISR definition), so the old
# study-centred 5'TOP / ISR scores of this script are off by default (--gene-sets: legacy v1 definition).
# Reads stored products only; writes one fst file. Point the app at it with
#   options(RiboCrypt.library_metrics = "<output file or directory>")
#
# Usage:
#   Rscript build_library_metrics.R <collection> <output.fst | output_dir> [qc_csv] [--gene-sets] [--pkg <RiboCrypt checkout>]
#   collection: ORFik experiment name, e.g. all_samples-Homo_sapiens
#   output_dir: the file is written as <output_dir>/library_metrics_<collection>.fst
#   qc_csv:     metadata_done_samples_extended_qc.csv (Run, BioProject, QC columns); optional
args <- commandArgs(trailingOnly = TRUE)
gene_sets <- "--gene-sets" %in% args
pkg <- if ("--pkg" %in% args) args[match("--pkg", args) + 1L] else NULL
args <- args[!args %in% c("--gene-sets", "--no-gene-sets", "--pkg", pkg)]
if (length(args) < 2L) stop("Usage: Rscript build_library_metrics.R <collection> <output.fst | output_dir> [qc_csv] [--gene-sets] [--pkg <dir>]")
collection <- args[1]; out <- path.expand(args[2]); qc_file <- if (length(args) >= 3L) args[3] else NULL

if (is.null(pkg)) suppressPackageStartupMessages(library(RiboCrypt)) else devtools::load_all(pkg, quiet = TRUE)
ns <- asNamespace("RiboCrypt")
df <- ORFik::read.experiment(collection, validate = FALSE)
if (dir.exists(out)) out <- file.path(out, paste0("library_metrics_", collection, ".fst"))
if (startsWith(normalizePath(dirname(out)), normalizePath(ORFik::resFolder(df))))
  stop("Write the metrics outside the collection directory (it is a shared stored product folder)")
qc <- if (!is.null(qc_file)) data.table::fread(qc_file) else NULL

t0 <- Sys.time()
metrics <- ns$global_library_metrics(df, qc, gene_sets = gene_sets)
tmp <- paste0(out, ".tmp")
fst::write_fst(metrics, tmp, compress = 50)
stopifnot(file.rename(tmp, out))
message(sprintf("Wrote %s: %d libraries x %d metrics (%.1f s)", out, nrow(metrics), ncol(metrics) - 1L,
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
