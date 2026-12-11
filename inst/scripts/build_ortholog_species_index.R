# Build (or refresh) the all-species index of the RiboCrypt Ortholog view (R/ortholog_species_index.R).
# Usage: Rscript build_ortholog_species_index.R [--allow-bio-data] <out_dir> [cores] [organism ...]
#  - no organisms: every organism with a merged RFP track (all_merged-<Organism>), ~60-70 min with 4 cores
#  - organisms given: only those are rebuilt, the others are kept from the existing index (update = TRUE)
# Shared location read by the app without options:
#   <processed_data>/ortholog_tables/ortholog_species_index/   (Bio_data: publication, needs --allow-bio-data)
# Refresh it after merged tracks / collections are rebuilt (massiveNGSpipe merge + collection steps) or when
# organisms are added; the app marks organisms whose txdb / symbols / count tables changed as stale and uses
# its slow path for them until then. Development: options(RiboCrypt.ortholog_species_index = "<out_dir>").
args <- commandArgs(TRUE)
allow <- "--allow-bio-data" %in% args   # writing under Bio_data (published data) must be asked for
args <- setdiff(args, "--allow-bio-data")
if (!length(args)) stop("Usage: Rscript build_ortholog_species_index.R <out_dir> [cores] [organism ...]")
out_dir <- args[1]
cores <- if (length(args) >= 2) as.integer(args[2]) else 1L
orgs <- if (length(args) >= 3) args[-(1:2)] else NULL
# RIBOCRYPT_SRC=<checkout>: use a source checkout (devtools::load_all) instead of the installed package
src <- Sys.getenv("RIBOCRYPT_SRC")
if (nzchar(src)) suppressMessages(devtools::load_all(src, quiet = TRUE)) else suppressMessages(library(RiboCrypt))
t0 <- Sys.time()
p <- build_ortholog_species_index(out_dir, organisms = orgs, cores = cores, update = !is.null(orgs),
                                             allow_bio_data = allow)
cat("Ortholog species index written:", p, "in", format(difftime(Sys.time(), t0, units = "mins")), "\n")
