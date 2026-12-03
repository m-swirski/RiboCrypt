# Protein structure cache per reference (CDS proteins + predicted translons)
#
# Layout (one folder per organism reference, next to the genome):
#   <ref>/protein_structures/
#     README.md                 what is cached, from where, how to add more
#     index.csv                 one row per structure (columns: structure_cache_columns())
#     cds/<transcript>.cif.gz   CDS protein model (AlphaFold DB, MANE / canonical isoform)
#     cds/<transcript>.residues.tsv   per residue: res, aa, plddt, sse, domain, region, tm, signal, coiled
#     cds_residues.fst          per residue tables of many transcripts in one file (rows sorted by
#                               transcript; index columns residues_from / residues_to give the row range)
#     translons/<id>.pdb        predicted translon models (optional; index rows of type "translon")
# Index `file` paths are relative to protein_structures/ and may point outside it ("../...", e.g. the
# AlphaFold DB models in ../protein_structure_predictions_mane/alphafold_v6/ and the legacy translon
# models in ../protein_structure_predictions/), or be absolute: rows can point instead of copying.
# The app looks a clicked region up in index.csv (by id or transcript, version suffix ignored) before
# the legacy translon / uORF folders (<ref>/protein_structure_predictions/) and the online 3D-Beacons
# fetch, so both old and new caches keep working.

#' Columns of protein_structures/index.csv
#' @noRd
structure_cache_columns <- function() {
  c("id", "type", "transcript", "gene", "uniprot", "file", "format", "n_res", "mean_plddt",
    "source", "residues", "residues_from", "residues_to")
}

#' Absolute path of an index `file` / `residues` entry (relative to the cache folder, or absolute)
#' @noRd
structure_cache_path <- function(root, rel) {
  rel <- as.character(rel)
  out <- rep(NA_character_, length(rel))
  use <- !is.na(rel) & nzchar(rel)
  out[use] <- ifelse(startsWith(rel[use], "/"), rel[use], file.path(root, rel[use]))
  out
}

#' Path of `path` relative to the cache folder `root` ("../x/y" when both lie under one reference folder)
#' @noRd
structure_cache_relpath <- function(root, path, ref_folder = dirname(root)) {
  ref <- normalizePath(ref_folder, mustWork = TRUE)
  p <- normalizePath(path, mustWork = FALSE)
  if (startsWith(p, paste0(ref, "/"))) file.path("..", substring(p, nchar(ref) + 2L)) else p
}

#' Append index rows, keeping every existing row (rows whose id + type already exist are dropped)
#' @return the full index
#' @noRd
structure_cache_append <- function(root, new) {
  index_file <- file.path(root, "index.csv")
  old <- if (file.exists(index_file)) data.table::fread(index_file, colClasses = "character") else NULL
  if (!is.null(old) && nrow(new)) new <- new[!(paste(id, type) %in% paste(old$id, old$type))]
  index <- data.table::rbindlist(list(old, new), fill = TRUE)
  for (col in setdiff(structure_cache_columns(), names(index))) data.table::set(index, j = col, value = NA_character_)
  data.table::setcolorder(index, intersect(structure_cache_columns(), names(index)))
  if (nrow(new)) data.table::fwrite(index, index_file, na = "")
  index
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
  paths <- structure_cache_path(root, rows$file)
  ok <- !is.na(paths) & file.exists(paths)
  rows <- rows[ok]; paths <- paths[ok]
  if (!length(paths)) return(character())
  labels <- paste0(ifelse(is.na(rows$gene) | rows$gene == "", rows$id, rows$gene), " (", rows$type, ", ",
                   rows$source, ")")
  names(paths) <- make.unique(labels, sep = " ")
  residues <- structure_cache_path(root, rows$residues)
  # rows of a shared residue table: "<file>#<from>:<to>" (row range, see structure_residue_table())
  ranged <- !is.na(residues) & !is.na(rows$residues_from) & nzchar(rows$residues_from)
  residues[ranged] <- paste0(residues[ranged], "#", rows$residues_from[ranged], ":", rows$residues_to[ranged])
  attr(paths, "residues") <- stats::setNames(residues, names(paths))
  attr(paths, "rows") <- rows
  paths
}

#' Per-residue table of a cached structure
#' @param path residues.tsv path, or "<residues.fst>#<from>:<to>" (row range of a shared fst table)
#' @return data.table (res, aa, plddt, sse, domain, region, tm, signal, coiled, optional codon) or NULL
#' @noRd
structure_residue_table <- function(path) {
  if (length(path) != 1L || is.na(path)) return(NULL)
  range <- NULL
  if (grepl("#[0-9]+:[0-9]+$", path)) {
    range <- as.numeric(strsplit(sub("^.*#", "", path), ":", fixed = TRUE)[[1]])
    path <- sub("#[0-9]+:[0-9]+$", "", path)
  }
  if (!file.exists(path)) return(NULL)
  feat <- c("domain", "region", "tm", "signal", "coiled")
  if (grepl("\\.fst$", path)) {
    if (is.null(range)) return(NULL)
    r <- fst::read_fst(path, from = range[1], to = range[2], as.data.table = TRUE)
  } else {
    r <- data.table::fread(path, sep = "\t", colClasses = list(character = feat), na.strings = c("", "NA"))
  }
  for (col in intersect(feat, names(r)))
    data.table::set(r, i = which(r[[col]] == ""), j = col, value = NA_character_)
  if (!nrow(r)) NULL else r
}

#' Per-residue annotation tracks of a cached structure (for the viewer colourings)
#' @param path residues.tsv path, "<residues.fst>#<from>:<to>", or NA
#' @return list(res, plddt, sse, feature, feature_labels, codon) or NULL; `codon` (transcript codon of
#'  each structure residue) only when it differs from `res` (MANE protein not identical to UniProt)
#' @noRd
structure_residue_tracks <- function(path) {
  r <- structure_residue_table(path)
  if (is.null(r)) return(NULL)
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
  codon <- if ("codon" %in% names(r) && any(r$codon != r$res, na.rm = TRUE)) r$codon else NULL
  list(res = r$res, plddt = r$plddt, sse = r$sse,
       feature = if (length(labels)) match(feature, labels) - 1L else NULL,
       feature_labels = labels, codon = codon)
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
  for (col in setdiff(structure_cache_columns(), names(index))) data.table::set(index, j = col, value = NA_character_)
  data.table::setcolorder(index, intersect(structure_cache_columns(), names(index)))
  data.table::fwrite(index, index_file)
  invisible(index)
}

#' Index the MANE AlphaFold DB models of a reference (rows point to the models, no copies)
#'
#' One `cds` row per MANE transcript whose UniProt protein has a single AlphaFold DB fragment (F1);
#' proteins split in fragments (long proteins) and transcripts without a model are skipped (the app then
#' fetches online). `file` points into `af_dir` (relative "../..." path when under the reference
#' folder). Per-residue tables of all indexed transcripts go to one fst table (`residues_file`, rows
#' sorted by transcript; index columns residues_from / residues_to). Non-identical MANE proteins
#' (match "partial" / "aligned") keep the transcript codon of each structure residue (column `codon`),
#' so the viewer places Ribo-seq coverage on the right residue. Existing index rows and files are
#' never changed: transcripts already in the index are skipped and an existing `residues_file` is
#' reused (row ranges read from it).
#' @param ref_folder reference folder of the organism
#' @param mane_dir folder with alphafold_v6/ and tracks/ (mane_map.csv, af_models.tsv, mane_residues.fst)
#' @param af_dir folder of the AlphaFold DB model files
#' @param residues_file name of the shared residue table inside protein_structures/
#' @param source label of the source written to the index
#' @return the updated index (invisibly)
#' @keywords internal
build_mane_structure_index <- function(ref_folder,
                                       mane_dir = file.path(ref_folder, "protein_structure_predictions_mane"),
                                       af_dir = file.path(mane_dir, "alphafold_v6"),
                                       residues_file = "cds_residues.fst", source = "AlphaFold DB v6") {
  root <- structure_cache_dir(ref_folder)
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  mm <- data.table::fread(file.path(mane_dir, "tracks", "mane_map.csv"))
  af <- data.table::fread(file.path(mane_dir, "tracks", "af_models.tsv"))
  nfrag <- af[, .N, by = uniprot]
  af1 <- af[fragment == "F1" & uniprot %in% nfrag[N == 1L]$uniprot]
  x <- merge(mm, af1[, .(uniprot, af_file = file, n_res, mean_plddt)], by = "uniprot")
  x <- x[file.exists(file.path(af_dir, af_file))]
  old <- structure_cache_index(ref_folder)
  x <- x[!(transcript %in% old$id[old$type == "cds"])]
  data.table::setorder(x, transcript)
  res_path <- file.path(root, residues_file)
  if (file.exists(res_path)) {
    r <- fst::read_fst(res_path, columns = "transcript", as.data.table = TRUE)
  } else {
    r <- fst::read_fst(file.path(mane_dir, "tracks", "mane_residues.fst"), as.data.table = TRUE,
                       columns = c("transcript", "codon", "res", "aa_u", "plddt", "sse", "domain", "region",
                                   "tm", "signal", "coiled"))
    r <- r[transcript %in% x$transcript & !is.na(res)]
    data.table::setnames(r, "aa_u", "aa")
    data.table::setorder(r, transcript, res)
    for (col in c("domain", "region", "tm", "signal", "coiled"))
      data.table::set(r, i = which(r[[col]] == ""), j = col, value = NA_character_)
    fst::write_fst(r, res_path, compress = 75)
  }
  r[, row := .I]
  ranges <- r[, .(from = min(row), to = max(row)), by = transcript]
  x <- merge(x, ranges, by = "transcript", all.x = TRUE, sort = TRUE)
  note <- ifelse(x$match == "exact", "", paste0(" (MANE protein ", x$match, " UniProt match, residues mapped by codon)"))
  new <- data.table::data.table(
    id = x$transcript, type = "cds", transcript = x$transcript, gene = x$gene, uniprot = x$uniprot,
    file = file.path(structure_cache_relpath(root, af_dir, ref_folder), x$af_file), format = "cif.gz",
    n_res = as.character(x$n_res), mean_plddt = as.character(x$mean_plddt),
    source = paste0(source, " ", sub("\\.cif\\.gz$", "", x$af_file), note),
    residues = ifelse(is.na(x$from), NA_character_, residues_file),
    residues_from = ifelse(is.na(x$from), NA_character_, as.character(x$from)),
    residues_to = ifelse(is.na(x$to), NA_character_, as.character(x$to)))
  invisible(structure_cache_append(root, new))
}

#' Index the legacy predicted translon models of a reference (rows point to the models, no copies)
#'
#' One `translon` row per peptide id found in the legacy folders (`translon_structure_dirs()`: 0/,
#' 0..17/predictions, nRNA_1..9/predictions of `pep_dir`), `file` pointing to the rank 1 model
#' ("../protein_structure_predictions/..."). The legacy folders stay as they are and keep working.
#' Ids already in the index are skipped.
#' @param ref_folder reference folder of the organism
#' @param pep_dir legacy protein_structure_predictions folder
#' @param source label of the source written to the index
#' @return the updated index (invisibly)
#' @keywords internal
build_translon_structure_index <- function(ref_folder,
                                           pep_dir = file.path(ref_folder, "protein_structure_predictions"),
                                           source = "ColabFold AlphaFold2 ptm rank 1") {
  root <- structure_cache_dir(ref_folder)
  dir.create(file.path(root, "translons"), recursive = TRUE, showWarnings = FALSE)
  pattern <- "_unrelaxed_rank_001_alphafold2_ptm_.*\\.pdb$"
  files <- unlist(lapply(translon_structure_dirs(pep_dir), list.files, pattern = pattern, full.names = TRUE),
                  use.names = FALSE)
  ids <- sub(pattern, "", basename(files))
  keep <- !duplicated(ids)
  files <- files[keep]; ids <- ids[keep]
  folder <- basename(sub("/predictions$", "", dirname(files)))
  new <- data.table::data.table(
    id = ids, type = rep("translon", length(ids)), transcript = NA_character_, gene = NA_character_,
    uniprot = NA_character_,
    file = vapply(files, function(f) structure_cache_relpath(root, f, ref_folder), character(1), USE.NAMES = FALSE),
    format = rep("pdb", length(ids)), n_res = NA_character_, mean_plddt = NA_character_,
    source = paste0(source, " (legacy folder ", folder, ")"), residues = NA_character_,
    residues_from = NA_character_, residues_to = NA_character_)
  invisible(structure_cache_append(root, new))
}

#' Indexed translon models of a reference: named character (names = peptide ids) of absolute paths
#' @noRd
structure_cache_translons <- function(ref_folder) {
  index <- structure_cache_index(ref_folder)
  rows <- index[type == "translon"]
  stats::setNames(structure_cache_path(structure_cache_dir(ref_folder), rows$file), rows$id)
}
