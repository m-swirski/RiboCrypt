# Build the translon start-codon product (product `translon_start_codons`, schema v1): for every
# references/<organism>/predicted_translons/predicted_translons_with_sequence.fst that stores no start codon
# (`start_codons` / `sequence_DNA`), write predicted_translons_with_sequence_start_codons_v1.fst beside it
# (one column `start_codon`, row order of the table, from the translon ranges + genome). The Translons page
# reads it instead of the genome FASTA (3-14 s per species on first visit). Existing files are not changed;
# a product older than its table or ranges file is ignored by the app and rebuilt here.
#
# Usage: Rscript build_translon_start_codons.R <references directory> [<RiboCrypt source>] [force]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript build_translon_start_codons.R <references dir> [<RiboCrypt source>] [force]")
if (length(args) >= 2 && nzchar(args[2])) devtools::load_all(args[2], quiet = TRUE) else library(RiboCrypt)
ns <- asNamespace("RiboCrypt")
experiment_of <- function(species_dir) {
  name <- paste0("all_merged-", gsub(" ", "_", ns$translon_organism_name(species_dir)))
  ORFik::read.experiment(name, validate = FALSE)
}
t0 <- Sys.time()
out <- ns$translon_start_codons_build(path.expand(args[1]), experiment_of, force = identical(args[3], "force"))
print(out[, .N, by = status])
print(out[status == "written" | grepl("^error|match", status)], nrows = 200)
message(sprintf("%d tables, %d written (%.1f s)", nrow(out), sum(out$status == "written"),
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
