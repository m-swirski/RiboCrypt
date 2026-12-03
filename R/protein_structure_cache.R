# Protein structure cache per reference (CDS proteins + predicted translons)
#
# Layout (one folder per organism reference, next to the genome):
#   <ref>/protein_structures/
#     README.md                 what is cached, from where, how to add more
#     index.csv                 one row per structure (columns: structure_cache_columns())
#     cds/<transcript>.cif.gz   CDS protein model (AlphaFold DB, MANE / canonical isoform)
#     cds/<transcript>.residues.tsv   per residue: res, aa, plddt, sse, domain, region, tm, signal, coiled
#     translons/<id>.pdb        predicted translon models (optional; index rows of type "translon")
# The app looks a clicked region up in index.csv (by id or transcript, version suffix ignored) before
# the legacy translon / uORF folders (<ref>/protein_structure_predictions/) and the online 3D-Beacons
# fetch, so both old and new caches keep working.

#' Columns of protein_structures/index.csv
#' @noRd
structure_cache_columns <- function() {
  c("id", "type", "transcript", "gene", "uniprot", "file", "format", "n_res", "mean_plddt",
    "source", "residues")
}

#' Protein structure cache folder of a reference folder
#' @param ref_folder the reference folder (ORFik::refFolder(df))
#' @noRd
structure_cache_dir <- function(ref_folder) file.path(ref_folder, "protein_structures")

#' Read the structure cache index (memory cached by path + mtime)
#' @return data.table (0 rows when there is no cache)
#' @noRd
structure_cache_index <- function(ref_folder) {
  empty <- data.table::as.data.table(stats::setNames(
    replicate(length(structure_cache_columns()), character(), simplify = FALSE), structure_cache_columns()))
  file <- file.path(structure_cache_dir(ref_folder), "index.csv")
  if (length(ref_folder) != 1L || !file.exists(file)) return(empty)
  key <- paste0(normalizePath(file), "|", format(as.numeric(file.mtime(file)), digits = 15))
  if (rc_mem_has("protein_structures", key)) return(rc_mem_get("protein_structures", key))
  index <- data.table::fread(file, colClasses = "character")
  missing <- setdiff(structure_cache_columns(), names(index))
  for (col in missing) data.table::set(index, j = col, value = NA_character_)
  rc_mem_set("protein_structures", key, index, max_n = 8L)
  index
}

#' Look up cached structures of a clicked region
#'
#' @param ref_folder reference folder
#' @param region clicked region name (transcript id, translon id, ...)
#' @return named character of absolute structure paths (names = labels), with
#'  attributes "residues" (per-residue table paths, same order) and "rows" (index rows);
#'  character(0) when nothing is cached
#' @noRd
structure_cache_lookup <- function(ref_folder, region) {
  if (length(region) != 1L || is.na(region) || !nzchar(region)) return(character())
  index <- structure_cache_index(ref_folder)
  if (!nrow(index)) return(character())
  key <- sub("\\.[0-9]+$", "", region)
  rows <- index[id == key | (!is.na(transcript) & transcript == key)]
  if (!nrow(rows)) return(character())
  root <- structure_cache_dir(ref_folder)
  paths <- file.path(root, rows$file)
  ok <- file.exists(paths)
  rows <- rows[ok]; paths <- paths[ok]
  if (!length(paths)) return(character())
  labels <- paste0(ifelse(is.na(rows$gene) | rows$gene == "", rows$id, rows$gene), " (", rows$type, ", ",
                   rows$source, ")")
  names(paths) <- make.unique(labels, sep = " ")
  residues <- ifelse(is.na(rows$residues) | rows$residues == "", NA_character_, file.path(root, rows$residues))
  attr(paths, "residues") <- stats::setNames(residues, names(paths))
  attr(paths, "rows") <- rows
  paths
}

#' Per-residue annotation tracks of a cached structure (for the viewer colourings)
#' @param path residues.tsv path (or NA)
#' @return list(plddt, sse, feature, feature_labels) or NULL
#' @noRd
structure_residue_tracks <- function(path) {
  if (length(path) != 1L || is.na(path) || !file.exists(path)) return(NULL)
  r <- data.table::fread(path, sep = "\t", colClasses = list(character = c("domain", "region", "tm",
                                                                             "signal", "coiled")),
                         na.strings = c("", "NA"))
  for (col in intersect(c("domain", "region", "tm", "signal", "coiled"), names(r)))
    data.table::set(r, i = which(r[[col]] == ""), j = col, value = NA_character_)
  if (!nrow(r)) return(NULL)
  # one feature label per residue: signal > transmembrane > domain > coiled coil > region
  pick <- function(...) {
    out <- rep(NA_character_, nrow(r))
    for (x in list(...)) { use <- is.na(out) & !is.na(x$value); out[use] <- paste0(x$prefix, x$value[use]) }
    out
  }
  # residues with several labels ("a|b"): the most specific one (fewest residues) wins
  short <- function(x) {
    parts <- strsplit(ifelse(is.na(x), "", x), "|", fixed = TRUE)
    span <- table(unlist(lapply(parts, unique), use.names = FALSE))
    vapply(parts, function(p) {
      p <- p[nzchar(p)]
      if (!length(p)) NA_character_ else p[which.min(span[p])]
    }, character(1))
  }
  feature <- pick(list(prefix = "Signal peptide", value = ifelse(is.na(r$signal), NA, "")),
                  list(prefix = "Transmembrane", value = ifelse(is.na(r$tm), NA, "")),
                  list(prefix = "", value = short(r$domain)),
                  list(prefix = "Coiled coil", value = ifelse(is.na(r$coiled), NA, "")),
                  list(prefix = "", value = short(r$region)))
  labels <- unique(feature[!is.na(feature)])
  list(res = r$res, plddt = r$plddt, sse = r$sse,
       feature = if (length(labels)) match(feature, labels) - 1L else NULL,
       feature_labels = labels)
}

#' Build (or extend) the CDS protein structure cache of a reference
#'
#' Copies AlphaFold DB models of MANE transcripts into `<ref>/protein_structures/cds/` and writes the
#' per-residue tables and index rows. Existing files are never overwritten; index rows of other ids
#' are kept.
#' @param ref_folder reference folder of the organism
#' @param selection data.frame with columns transcript, gene, uniprot, af_file (AlphaFold file name
#'  in `af_dir`), optional n_res, mean_plddt
#' @param af_dir folder of AlphaFold DB model files (*.cif.gz)
#' @param residues_fst per-residue MANE track table (columns transcript, res, aa_u, plddt, sse,
#'  domain, region, tm, signal, coiled), or NULL
#' @param source label of the source written to the index
#' @return the updated index (invisibly)
#' @keywords internal
build_cds_structure_cache <- function(ref_folder, selection, af_dir, residues_fst = NULL,
                                      source = "AlphaFold DB v6") {
  stopifnot(all(c("transcript", "gene", "uniprot", "af_file") %in% names(selection)))
  selection <- data.table::as.data.table(selection)
  root <- structure_cache_dir(ref_folder)
  dir.create(file.path(root, "cds"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(root, "translons"), recursive = TRUE, showWarnings = FALSE)
  res_dt <- NULL
  if (!is.null(residues_fst) && file.exists(residues_fst)) {
    res_dt <- fst::read_fst(residues_fst, as.data.table = TRUE)
    res_dt <- res_dt[transcript %in% selection$transcript]
  }
  rows <- vector("list", nrow(selection))
  for (i in seq_len(nrow(selection))) {
    s <- selection[i]
    src <- file.path(af_dir, s$af_file)
    if (!file.exists(src)) { warning("missing AlphaFold model: ", src); next }
    rel <- file.path("cds", paste0(s$transcript, ".cif.gz"))
    dest <- file.path(root, rel)
    if (!file.exists(dest)) file.copy(src, dest, overwrite = FALSE, copy.date = TRUE)
    rel_res <- NA_character_
    if (!is.null(res_dt)) {
      r <- res_dt[transcript == s$transcript]
      if (nrow(r)) {
        r <- r[!is.na(res)][order(res)]
        r <- r[, .(res, aa = aa_u, plddt, sse, domain, region, tm, signal, coiled)]
        for (col in c("domain", "region", "tm", "signal", "coiled"))  # "" = no feature: written as empty field
          data.table::set(r, i = which(r[[col]] == ""), j = col, value = NA_character_)
        rel_res <- file.path("cds", paste0(s$transcript, ".residues.tsv"))
        if (!file.exists(file.path(root, rel_res)))
          data.table::fwrite(r, file.path(root, rel_res), sep = "\t", na = "")
      }
    }
    rows[[i]] <- data.table::data.table(
      id = s$transcript, type = "cds", transcript = s$transcript, gene = s$gene, uniprot = s$uniprot,
      file = rel, format = "cif.gz",
      n_res = if (!is.null(s$n_res)) as.character(s$n_res) else NA_character_,
      mean_plddt = if (!is.null(s$mean_plddt)) as.character(s$mean_plddt) else NA_character_,
      source = paste0(source, " ", sub("\\.cif\\.gz$", "", s$af_file)), residues = rel_res)
  }
  new <- data.table::rbindlist(rows)
  index_file <- file.path(root, "index.csv")
  old <- if (file.exists(index_file)) data.table::fread(index_file, colClasses = "character") else NULL
  if (!is.null(old)) old <- old[!(id %in% new$id & type == "cds")]
  index <- data.table::rbindlist(list(old, new), fill = TRUE)
  data.table::setcolorder(index, intersect(structure_cache_columns(), names(index)))
  data.table::fwrite(index, index_file)
  invisible(index)
}
