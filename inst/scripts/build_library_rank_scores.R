# Build the per-library rank score product of a collection: <collection>/app_products/library_rank_scores.fst
# (read by megabrowser_library_columns(): columns to rank the Single locus > Heatmap by, and categorical
# columns for its sidebar / enrichment). Staged builds: options(RiboCrypt.library_scores = <file or dir>).
#
# Source: the per-library table of the paper's Fig. 6C data script
# (ribocrypt_paper/scripts/06h_fig6_atf4_heatmap_data.R -> atf4_per_library_<Organism>.csv):
#   ISR_noATF4   ISR score without ATF4: mean log2(CPM + 1) of PPP1R15A, DDIT3, ATF5, SLC35A4, ASNS, CHAC1, TRIB3
#                (CDS counts, most expressed isoform), centred within BioProject; NA for libraries with an
#                initiation inhibitor, < 1e5 CDS reads or in a BioProject with < 4 such libraries
#   ISR_stressor known ISR stressor from the curated labels (regex of 06h; factor, NA = none)
# Usage: Rscript build_library_rank_scores.R <atf4_per_library_<Organism>.csv> <out.fst>
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, file.exists(args[1]))
x <- fread(args[1])
stopifnot(all(c("Run", "ISR_noATF4", "stress") %in% names(x)), !anyDuplicated(x$Run))
levels <- c("Amino-acid starvation", "ER stress", "Arsenite / oxidative", "Other ISR stressor")
out <- data.table(Run = x$Run, ISR_noATF4 = x$ISR_noATF4,
                  ISR_stressor = factor(ifelse(x$stress %in% levels, x$stress, NA_character_), levels = levels))
dir.create(dirname(args[2]), FALSE, TRUE)
tmp <- paste0(args[2], ".tmp")
fst::write_fst(out, tmp, compress = 50)
file.rename(tmp, args[2])
message(sprintf("%s: %d libraries, %d with a known stressor", args[2], nrow(out), sum(!is.na(out$ISR_stressor))))
