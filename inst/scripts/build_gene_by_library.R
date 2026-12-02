# Build the product `gene_by_library` of one PUBLIC collection (gene x library P-site counts of the
# primary isoform, regions cds / leaders / trailers; R/gene_by_library.R). The gene card and the
# library recommender read one gene from it in ~10 ms.
#
# Usage:
#   Rscript build_gene_by_library.R <collection dir> <reference dir> <output dir> [--pkg <RiboCrypt checkout>] [--threads N]
#   collection dir: processed_data/all_samples-<Organism> (needs QC_STATS/countTable_{cds,leaders,trailers}.qs with a
#                   Run colData column and the Run-keyed QC_STATS/libSizes_gene_mrna.rds)
#   reference dir:  references/<organism> (ORFik_optimized/*_txLengths.fst, primary_isoforms.csv, gene_symbol_tx_table.fst)
#   output dir:     a STAGING directory outside the collection. Point the app at it with
#                   options(RiboCrypt.gene_by_library = c(`all_samples-<Organism>` = "<output dir>")); publish by copying
#                   its files (including the hidden .gene_by_library*.manifest.rds) to <collection dir>/app_products/.
# Rows are keyed by Run (never by position); the build stops when the Runs of a count table differ from the library
# sizes or when cds + leaders + trailers do not add up to the library size. Human: ~1 min, ~5 GB peak.
args <- commandArgs(trailingOnly = TRUE)
opt <- function(flag) if (flag %in% args) args[match(flag, args) + 1L] else NULL
pkg <- opt("--pkg"); threads <- as.integer(opt("--threads") %||% 4L)
args <- args[!args %in% c("--pkg", pkg, "--threads", opt("--threads"))]
if (length(args) != 3L) stop("Usage: Rscript build_gene_by_library.R <collection dir> <reference dir> <output dir> [--pkg <dir>] [--threads N]")
if (is.null(pkg)) suppressPackageStartupMessages(library(RiboCrypt)) else suppressMessages(devtools::load_all(pkg, quiet = TRUE))
ns <- asNamespace("RiboCrypt")
out <- path.expand(args[3])
if (startsWith(normalizePath(out, mustWork = FALSE), normalizePath(args[1])))
  stop("Write the product outside the collection directory and publish it by copying (see the header)")
res <- ns$gene_by_library_build(args[1], args[2], out, nthreads = threads)
message(sprintf("gene_by_library %s: %d libraries x %d genes, %.0f s", basename(args[1]), length(res$runs), nrow(res$genes), res$seconds))
print(res$validation)
print(file.info(res$files)[, "size", drop = FALSE])
