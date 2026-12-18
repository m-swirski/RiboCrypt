#!/usr/bin/env Rscript
# Build the standardized genome metadata table of the Data > Genomes page (RiboCrypt R/genome_metadata.R).
#
#   Rscript build_genome_metadata.R --ref <ORFik ref dir> --exp <experiment CSV dir> --out <dir> [--pkg <RiboCrypt src>]
#                                   [--no-ncbi] [--date YYYYMMDD]
# Writes <out>/genome_metadata_<date>.csv (never overwrites; the app reads <ref>/genome_metadata/genome_metadata.csv,
# a symlink set at deploy time) and <out>/ncbi_assembly_<date>/ (raw NCBI E-utilities assembly records: esearch +
# esummary JSON, the evidence of every GCA <-> GCF pair). NCBI is queried because the shared source_cache has no
# assembly kind (2026-12-18); requests are batched (<= 3 per second).
args <- commandArgs(trailingOnly = TRUE)
arg <- function(k, default = NULL) { i <- match(k, args); if (is.na(i)) default else args[i + 1L] }
ref <- path.expand(arg("--ref", "~/livemount/Bio_data/references"))
exp <- path.expand(arg("--exp", "~/livemount/Bio_data/ORFik_experiments_local"))
out <- path.expand(arg("--out", file.path(ref, "genome_metadata")))
pkg <- arg("--pkg", NULL)
date <- arg("--date", format(Sys.Date(), "%Y%m%d"))
use_ncbi <- !"--no-ncbi" %in% args
suppressMessages({ library(data.table) })
if (!is.null(pkg)) suppressMessages(devtools::load_all(pkg, quiet = TRUE)) else library(RiboCrypt)
ns <- asNamespace("RiboCrypt")
build <- get("rc_genome_metadata_build", ns)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
target <- file.path(out, paste0("genome_metadata_", date, ".csv"))
if (file.exists(target)) stop("exists, not overwriting: ", target)

t0 <- Sys.time()
x0 <- build(ref, exp)
message(sprintf("pass 1: %d folders, %d with an accession (%.0f s)", nrow(x0), sum(!is.na(x0$assembly_accession)),
                as.numeric(Sys.time() - t0, units = "secs")))

ncbi <- NULL
if (use_ncbi) {
  cache <- file.path(out, paste0("ncbi_assembly_", date)); dir.create(cache, showWarnings = FALSE)
  # every accession any evidence source mentions (primary + conflicting ones), so conflicts can be looked up too
  acc <- unique(c(x0$assembly_accession, unlist(regmatches(x0$assembly_evidence, gregexpr("GC[AF]_[0-9]{9}\\.[0-9]+", x0$assembly_evidence)))))
  acc <- sort(acc[!is.na(acc)])
  eu <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
  get_json <- function(url, file) {
    if (!file.exists(file)) { Sys.sleep(0.4); utils::download.file(url, file, quiet = TRUE, mode = "wb") }
    jsonlite::fromJSON(file, simplifyVector = FALSE)
  }
  # one esearch per accession (OR-batched searches silently dropped hits)
  uids <- character()
  for (a in acc) {
    j <- get_json(paste0(eu, "esearch.fcgi?db=assembly&retmode=json&term=", a, "%5BAssembly%20Accession%5D"),
                  file.path(cache, sprintf("esearch_%s.json", a)))
    uids <- c(uids, unlist(j$esearchresult$idlist))
  }
  uids <- unique(uids)
  recs <- list()
  for (b in split(uids, ceiling(seq_along(uids) / 100))) {
    j <- get_json(paste0(eu, "esummary.fcgi?db=assembly&retmode=json&id=", paste(b, collapse = ",")),
                  file.path(cache, sprintf("esummary_%s_%s.json", b[1], length(b))))
    for (u in j$result$uids) {
      r <- j$result[[u]]
      s <- function(v) if (is.null(v) || !length(v) || identical(v, "")) NA_character_ else as.character(v)
      recs[[length(recs) + 1L]] <- data.table(uid = u, record_accession = s(r$assemblyaccession),
        assembly_name = s(r$assemblyname), genbank = s(r$synonym$genbank), refseq = s(r$synonym$refseq),
        similarity = s(r$synonym$similarity), assembly_level = s(r$assemblystatus), refseq_category = s(r$refseq_category),
        submission_date = substr(s(r$submissiondate), 1, 10), ftp_genbank = s(r$ftppath_genbank),
        ftp_refseq = s(r$ftppath_refseq), taxid = s(r$taxid), ncbi_organism = s(r$organism))
    }
  }
  rec <- rbindlist(recs)
  # one row per accession the record answers for (its own + the GenBank / RefSeq twin)
  ncbi <- unique(rbindlist(list(copy(rec)[, accession := record_accession], copy(rec)[!is.na(genbank)][, accession := genbank],
                                copy(rec)[!is.na(refseq)][, accession := refseq])), by = "accession")
  # GCA <-> GCF twins are kept; similarity ("identical" / "different") says whether NCBI finds the sequence sets equal
  fwrite(ncbi, file.path(cache, "ncbi_assembly_records.csv"))
  message(sprintf("NCBI: %d accessions asked, %d records, %d answered", length(acc), nrow(rec), sum(acc %in% ncbi$accession)))
}
x <- build(ref, exp, ncbi = ncbi)
fwrite(x, target)
message(sprintf("wrote %s: %d rows, %d verified, %d unverified (%.0f s)", target, nrow(x), sum(x$assembly_status == "verified"),
                sum(x$assembly_status != "verified"), as.numeric(Sys.time() - t0, units = "secs")))
