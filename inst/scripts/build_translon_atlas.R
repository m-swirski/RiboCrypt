# Build the translon atlas summary (product `translon_atlas`, file translon_atlas_summary.fst):
# one row per species x translon class over all references/<organism>/predicted_translons/
# predicted_translons_with_sequence.fst tables, with start codons from the genome for tables that
# store none. The app reads it via options(RiboCrypt.translon_atlas = <file or directory>) or
# <references>/translon_atlas_summary.fst, and re-reads only species whose table mtime changed.
#
# Usage: Rscript build_translon_atlas.R <references directory> <output .fst> [<package source>]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript build_translon_atlas.R <references dir> <output .fst> [<RiboCrypt source>]")
if (length(args) >= 3) devtools::load_all(args[3], quiet = TRUE) else library(RiboCrypt)
ns <- asNamespace("RiboCrypt")
experiment_of <- function(species_dir) {
  name <- paste0("all_merged-", gsub(" ", "_", ns$translon_organism_name(species_dir)))
  ORFik::read.experiment(name, validate = FALSE)
}
t0 <- Sys.time()
out <- ns$translon_atlas_build(path.expand(args[1]), path.expand(args[2]), experiment_of)
message(sprintf("%d species, %d rows -> %s (%.1f s)", data.table::uniqueN(out$species_dir), nrow(out), args[2],
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
