#!/usr/bin/env Rscript
# Build the Meta-loci products of the app v2 product contract (R/precompute_metaloci.R):
#   metaloci_library_matrix_<anchor>.fst  stored motif table, library-major (seconds per anchor)
#   metaloci_stored_loci_<anchor>.fst     sparse loci x positions x libraries of the first --loci
#                                         stored loci (reads the indexed coverage: minutes to hours)
# into <out root>/<collection name>/app_products/ (staging; the app finds them with
# options(RiboCrypt.product_root = "<out root>")). Publishing = the same build with the out root
# set to the parent of the collection directory and --allow-bio-data (a Bio_data write: needs approval).
#
# Usage: Rscript precompute_metaloci_products.R --out <out root> [--collection <dir>]... [--loci N]
#          [--products matrix,loci] [--anchors TIS,TTS] [--progress <file>] [--pkg <RiboCrypt source>]
#          [--allow-bio-data]
# Defaults: collections all_samples-Homo_sapiens then all_samples-Mus_musculus, --loci 0 (matrix only).
args <- commandArgs(TRUE)
opt <- function(name, default = NULL, all = FALSE) {
  i <- which(args == paste0("--", name))
  if (!length(i)) return(default)
  v <- args[i + 1L]
  if (all) v else v[length(v)]
}
out_root <- opt("out")
if (is.null(out_root)) stop("--out <out root> is required")
collections <- opt("collection", path.expand(file.path("~/livemount/Bio_data/processed_data",
                                                        c("all_samples-Homo_sapiens", "all_samples-Mus_musculus"))), all = TRUE)
loci <- as.integer(opt("loci", "0"))
products <- c(matrix = "metaloci_library_matrix", loci = "metaloci_stored_loci")[strsplit(opt("products", "matrix,loci"), ",")[[1]]]
anchors <- opt("anchors"); if (!is.null(anchors)) anchors <- strsplit(anchors, ",")[[1]]
progress_file <- opt("progress")
pkg <- opt("pkg", Sys.getenv("RC_PKG", ""))
if (nzchar(pkg)) suppressMessages(devtools::load_all(pkg, quiet = TRUE)) else suppressMessages(library(RiboCrypt))
ns <- asNamespace("RiboCrypt")
t_start <- Sys.time()
say <- function(text) {
  line <- sprintf("%s %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S", tz = "UTC"), text)
  cat(line, "\n")
  if (!is.null(progress_file)) cat(line, "\n", file = progress_file, append = TRUE)
}
ns$rc_register_metaloci_products()
res <- list()
for (coll in collections) {
  say(sprintf("START %s (products: %s; loci %d)", basename(coll), paste(products, collapse = ", "), loci))
  res[[coll]] <- ns$metalocus_products_build(coll, out_root, anchors = anchors, loci = loci, products = products,
                                             allow_bio_data = "--allow-bio-data" %in% args,
                                             progress = function(text) say(paste(basename(coll), text)))
  res[[coll]]$collection <- basename(coll)
}
res <- do.call(rbind, res)
print(res[, c("collection", "product", "key", "seconds", "mb")], row.names = FALSE)
say(sprintf("DONE %d files, %.1f MB, %.0f s", nrow(res), sum(res$mb), as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
