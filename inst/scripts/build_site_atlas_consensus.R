# build_site_atlas_consensus.R: cross-species table of the stop / start codon atlases (Species views).
# Reads every <root>/<collection>/app_products/ built by build_site_atlas.R and writes
# <root>/site_atlas_consensus.fst: per organism, class and measure the median over studies of the elongation
# (and, for start codons, initiation-inhibitor) libraries that pass the standard quality filter.
# Usage: Rscript build_site_atlas_consensus.R <root> <metadata csv (Run, INHIBITOR, FRACTION, BioProject)> [library QC csv]
# RC_PKG=<RiboCrypt source dir> loads the package from source (default: the installed package).
args <- commandArgs(TRUE)
if (length(args) < 2L) stop("Usage: build_site_atlas_consensus.R <root> <metadata csv> [library QC csv]")
pkg <- Sys.getenv("RC_PKG", "")
if (nzchar(pkg)) suppressMessages(devtools::load_all(pkg, quiet = TRUE)) else suppressMessages(library(RiboCrypt))
root <- path.expand(args[1])
metadata <- data.table::fread(args[2], select = c("Run", "INHIBITOR", "FRACTION", "BioProject"))
if (length(args) > 2L) options(RiboCrypt.library_qc = path.expand(args[3]))
rc <- asNamespace("RiboCrypt")
quality <- function(collection) rc$rc_quality_table(ORFik::read.experiment(collection, validate = FALSE))
tab <- rc$site_atlas_consensus_build(root, metadata, quality)
message(sprintf("site_atlas_consensus.fst: %d rows, %d organisms (stop), %d organisms (start codons)", nrow(tab),
                data.table::uniqueN(tab[kind == "stop"]$organism), data.table::uniqueN(tab[kind == "tis"]$organism)))
