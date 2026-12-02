# Synthetic public collection for the gene_by_library / gene card / recommender tests:
# 3 genes (G1 with two isoforms), 12 libraries of 4 studies, Run-keyed library sizes.
gbl_fixture <- function(env = parent.frame()) {
  root <- withr::local_tempdir(.local_envir = env)
  coll <- file.path(root, "all_samples-Test_species"); ref <- file.path(root, "ref")
  dir.create(file.path(coll, "QC_STATS"), recursive = TRUE); dir.create(file.path(ref, "ORFik_optimized"), recursive = TRUE)
  runs <- sprintf("SRR%07d", 1:12)
  tx <- c("T1a", "T1b", "T2", "T3")
  fst::write_fst(data.frame(tx_name = c(tx, "TX"), gene_id = c("G1", "G1", "G2", "G3", "G9"), tx_len = c(900L, 1200L, 600L, 500L, 100L),
                            cds_len = c(300L, 600L, 300L, 150L, 0L), utr5_len = c(100L, 200L, 0L, 50L, 0L),
                            utr3_len = c(500L, 400L, 300L, 300L, 0L)), file.path(ref, "ORFik_optimized", "ann_x_txLengths.fst"))
  data.table::fwrite(data.frame(gene_id = "G1", tx_name = "T1a"), file.path(ref, "primary_isoforms.csv"))
  fst::write_fst(data.frame(ensembl_gene_id = c("G1", "G1", "G2", "G3"), external_gene_name = c("ALPHA", "ALPHA", "BETA", ""),
                            ensembl_tx_name = tx), file.path(ref, "gene_symbol_tx_table.fst"))
  set.seed(42)
  mat <- function(scale) matrix(as.integer(stats::rpois(length(tx) * length(runs), scale)), nrow = length(tx), dimnames = list(tx, NULL))
  counts <- list(cds = mat(200), leaders = mat(20), trailers = mat(10))
  counts$cds["T1a", 1:3] <- c(5000L, 4000L, 3000L)  # study S1 expresses G1 strongly
  counts$leaders <- counts$leaders[c("T1a", "T1b", "T3"), ]  # T2 has no leader: not a row of the leaders table
  labels <- rep(c("RFP_r1", "RFP_r2", "RFP_r3"), 4)  # non-unique labels, as in real collection tables
  se <- lapply(counts, function(m) {
    colnames(m) <- labels
    SummarizedExperiment::SummarizedExperiment(list(counts = m), colData = S4Vectors::DataFrame(Run = runs, row.names = NULL))
  })
  pick <- c("T1a", "T2", "T3")
  total <- function(region) { m <- counts[[region]]; colSums(m[intersect(pick, rownames(m)), , drop = FALSE]) }
  sizes <- stats::setNames(as.numeric(total("cds") + total("leaders") + total("trailers")), runs)
  saveRDS(sizes, file.path(coll, "QC_STATS", "libSizes_gene_mrna.rds"))
  for (region in names(se)) file.create(file.path(coll, "QC_STATS", paste0("countTable_", region, ".qs")))
  metadata <- data.table::data.table(Run = runs, BioProject = rep(c("S1", "S2", "S3", "S4"), each = 3),
    TISSUE = rep(c("liver", "liver", "liver", "brain"), each = 3), CELL_LINE = rep(c("HepG2", "HepG2", "HepG2", ""), each = 3),
    INHIBITOR = rep(c("chx", "chx", "harr", ""), each = 3), LIBRARYTYPE = "RFP")
  list(root = root, collection = coll, reference = ref, runs = runs, counts = counts, se = se, sizes = sizes, metadata = metadata,
       read_table = function(file) se[[sub("^countTable_(.*)\\.qs$", "\\1", basename(file))]],
       out = file.path(root, "stage", "app_products"))
}
