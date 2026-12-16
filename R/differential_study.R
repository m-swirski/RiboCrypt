# Differential expression, part 3: one study end to end, and its products.
#
#  differential_study_inputs()   experiments + count tables + design of a study (all modalities)
#  differential_study_compute()  contrasts -> models -> long result table + index + sanity outputs
#  differential_study_get()      the three keyed products through the contract (precomputed or live)
#
# Products (collection scope, staged or in `<collection>/app_products/`):
#  differential_index    differential/<study>.index.fst     one row per contrast x measure
#  differential_results  differential/<study>.results.fst   one row per contrast x measure x gene,
#                        sorted so that the index row_from / row_to address one block
#  differential_qc       differential/<study>.qc.rds        samples, PCA, correlations, dispersion
#  differential_catalog  differential_catalog.fst           all index rows of the built studies
#  differential_studies  differential_studies.fst           build status per study (incl. skipped)

#' Register the differential products
#'
#' The products of the DEFAULT backend keep the plain ids and files (`differential/<study>...`);
#' every other backend has its own set, id `<id>_<method>` in `differential_<method>/` (catalog and
#' status table: `differential_catalog_<method>.fst`, `differential_studies_<method>.fst`), so the
#' products of two backends live side by side and one is never served for the other. On top of
#' that the method is part of the manifest parameters (differential_params()).
#' @keywords internal
rc_register_differential_products <- function() {
  index <- c(study = "character", contrast_id = "character", measure = "character", kind = "character",
             label = "character", factor = "character", cmp = "character", ref = "character", stratum = "character",
             n_cmp = "integer", n_ref = "integer", tested = "logical", n_genes = "integer", n_sig = "integer",
             row_from = "integer", row_to = "integer", design = "character", batch = "logical",
             fit_type = "character", shrink = "character", stat_scale = "numeric", note = "character")
  for (method in differential_methods()) {
    id <- function(base) differential_product_id(base, method)
    dir <- if (identical(method, differential_default_method())) "differential" else paste0("differential_", method)
    flat <- function(stem) if (identical(method, differential_default_method())) paste0(stem, ".fst") else paste0(stem, "_", method, ".fst")
    what <- differential_method_info(method)$short
    rc_product_register(id("differential_index"), file.path(dir, "%s.index.fst"), version = 1L, schema = index,
                        description = paste0("Study contrasts (", what, "): one row per contrast x measure (arms, model, tests)"))
    rc_product_register(id("differential_results"), file.path(dir, "%s.results.fst"), version = 1L,
                        schema = c(contrast_id = "character", measure = "character", id = "character", gene = "character",
                                   mean = "numeric", lfc = "numeric", se = "numeric", shrunk = "numeric", stat = "numeric",
                                   pvalue = "numeric", padj = "numeric", class = "character"),
                        description = paste0("Study contrasts (", what, "): results per contrast x measure x gene"))
    rc_product_register(id("differential_qc"), file.path(dir, "%s.qc.rds"), version = 1L, format = "rds",
                        schema = c(samples = "data.frame", dispersion = "any", cor = "any", pca_var = "any", params = "list"),
                        description = paste0("Study contrasts (", what, "): samples, size factors, PCA, correlations, dispersion"))
    rc_product_register(id("differential_catalog"), flat("differential_catalog"), version = 1L, schema = index,
                        description = paste0("All study contrasts of a collection (picker; ", what, ")"))
    rc_product_register(id("differential_studies"), flat("differential_studies"), version = 1L,
                        schema = c(study = "character", status = "character", reason = "character", n_contrasts = "integer",
                                   n_tested = "integer", modalities = "character", n_libraries = "integer", seconds = "numeric"),
                        description = paste0("Differential build status per study (", what, ")"))
  }
  invisible()
}

#' Product id of a differential product for a backend
#' @param base "differential_index", "_results", "_qc", "_catalog" or "_studies"
#' @param method backend (default: the active one)
#' @return character(1): `base` for the default backend, else `<base>_<method>`
#' @keywords internal
differential_product_id <- function(base, method = differential_method()) {
  if (identical(method, differential_default_method())) base else paste0(base, "_", method)
}


# Small file-backed tables cached per process by path + mtime
differential_cached_read <- function(path, reader) {
  key <- paste(normalizePath(path, mustWork = FALSE), file.mtime(path))
  rc_mem_cached("differential", key, function() reader(path))
}

#' Design columns of libraries from metadata tables (curated sheets as csv)
#'
#' @param runs character
#' @param sources character, csv files with Run and the design columns (FINAL_LIST.csv of each
#'  pipeline); rows with KEEP = FALSE are left out. Default: options(RiboCrypt.differential_metadata =)
#' @return data.table(Run, Experiment, LIBRARYTYPE, <design columns>) or NULL without sources
#' @keywords internal
differential_metadata <- function(runs, sources = getOption("RiboCrypt.differential_metadata")) {
  sources <- sources[file.exists(path.expand(as.character(sources)))]
  if (!length(sources)) return(NULL)
  cols <- differential_metadata_columns()
  tabs <- lapply(path.expand(sources), function(f) differential_cached_read(f, function(p) {
    head <- names(data.table::fread(p, nrows = 0L))
    x <- data.table::fread(p, select = intersect(cols, head), colClasses = "character", showProgress = FALSE)
    if ("KEEP" %in% names(x)) x <- x[toupper(KEEP) %in% c("TRUE", "T", "1")]
    x
  }))
  x <- data.table::rbindlist(tabs, fill = TRUE)
  x <- x[Run %in% runs]
  unique(x, by = c("Run", "LIBRARYTYPE"))
}

#' Metadata columns read for a differential design (also the columns of its content fingerprint)
#' @keywords internal
differential_metadata_columns <- function() {
  c("Run", "Experiment", "BioProject", "LIBRARYTYPE", "KEEP", differential_bio_factors(), differential_protocol_factors(), "REPLICATE", "BATCH")
}

#' Columns read from the duplicate-link sources
#' @keywords internal
differential_duplicate_columns <- function() c(differential_metadata_columns(), "COMMENT")

#' Content fingerprint specs of the shared tables a study's design reads
#'
#' Metadata sources: the rows of the study's Runs (all Runs of its experiments, a superset of the
#' design) over the design columns. Duplicate sources: the rows of the study's BioProjects, and the
#' rows of every Run their COMMENTs name as the kept copy. A rewrite of these files that leaves those
#' rows unchanged keeps the stored products fresh (rc_product_content_spec()).
#' @param runs character, Runs of the study's experiments
#' @param bioprojects character, BioProjects of the study
#' @param metadata_sources,duplicate_sources character, files listed as inputs
#' @return list of rc_product_content_spec()
#' @keywords internal
differential_study_content <- function(runs, bioprojects, metadata_sources = character(), duplicate_sources = character()) {
  out <- lapply(metadata_sources, function(f) rc_product_content_spec(f, "Run", runs, differential_metadata_columns()))
  for (f in duplicate_sources) {
    rows <- differential_cached_read(path.expand(f), function(p) {
      head <- names(data.table::fread(p, nrows = 0L))
      data.table::fread(p, select = intersect(c("Run", "BioProject", "COMMENT"), head), colClasses = "character", showProgress = FALSE)
    })
    hit <- if (all(c("BioProject", "COMMENT") %in% names(rows))) rows[BioProject %in% bioprojects]$COMMENT else character()
    m <- regmatches(hit, regexec("(?i)(duplicate of|identical reads/alignments to)\\s+([SED]RR[0-9]+)", hit, perl = TRUE))
    targets <- unique(unlist(lapply(m, function(z) if (length(z) == 3L) z[3])))
    out <- c(out, list(rc_product_content_spec(f, "BioProject", bioprojects, differential_duplicate_columns()),
                       rc_product_content_spec(f, "Run", targets, differential_duplicate_columns())))
  }
  out
}

#' Files holding ALL sheet rows (KEEP = FALSE included) next to the metadata sources
#'
#' Default: `next_round_manual.csv` (local copy of the curated sheet) in the folder of each
#' metadata source; options(RiboCrypt.differential_duplicate_sources =) overrides it, FALSE disables
#' duplicate links.
#' @keywords internal
differential_duplicate_sources <- function(metadata_sources = getOption("RiboCrypt.differential_metadata"),
                                           sources = getOption("RiboCrypt.differential_duplicate_sources")) {
  if (isFALSE(sources)) return(character())
  if (is.null(sources)) sources <- file.path(dirname(path.expand(as.character(metadata_sources))), "next_round_manual.csv")
  sources <- unique(path.expand(as.character(sources)))
  sources[file.exists(sources)]
}

#' Duplicate links: KEEP = FALSE libraries that are re-uploads of a kept library of ANOTHER study
#'
#' A library deposited twice (SRA re-accession, double deposition) is kept once in the sheets
#' (KEEP = FALSE, COMMENT "duplicate of <Run>" / "identical reads/alignments to <Run>"), so masters,
#' collections and counts use it once. Its own study still needs it for its design (e.g. the WT Ribo
#' of a KO study whose WT reads were first deposited with an earlier study): the source design pairs
#' it with that study's RNA. The link lets the differential design of the study use the library
#' under its own Run and labels, with the data of the kept copy; nothing in the sheets, FINAL lists,
#' experiments or merges changes.
#' @param meta data.frame of sheet rows with Run, BioProject, LIBRARYTYPE, KEEP, COMMENT (+ design columns)
#' @return data.table: the KEEP = FALSE rows with a link, plus kept, kept_bioproject
#' @keywords internal
differential_duplicate_links <- function(meta) {
  x <- data.table::as.data.table(meta)
  empty <- x[0][, `:=`(kept = character(), kept_bioproject = character())]
  if (!nrow(x) || !all(c("Run", "BioProject", "LIBRARYTYPE", "KEEP", "COMMENT") %in% names(x))) return(empty)
  keep <- toupper(as.character(x$KEEP)) %in% c("TRUE", "T", "1")
  hit <- regmatches(x$COMMENT, regexec("(?i)(duplicate of|identical reads/alignments to)\\s+([SED]RR[0-9]+)", x$COMMENT, perl = TRUE))
  target <- vapply(hit, function(z) if (length(z) == 3L) z[3] else NA_character_, character(1))
  links <- x[!keep & !is.na(target)]
  if (!nrow(links)) return(empty)
  links[, kept := target[!keep & !is.na(target)]]
  kept_rows <- unique(x[keep, .(kept = Run, kept_bioproject = BioProject, kept_modality = differential_modality_of(LIBRARYTYPE))], by = "kept")
  links <- merge(links, kept_rows, by = "kept", sort = FALSE)
  links <- links[BioProject != kept_bioproject & differential_modality_of(LIBRARYTYPE) %in% kept_modality]
  links[, kept_modality := NULL]
  unique(links, by = c("Run", "LIBRARYTYPE"))
}

#' Duplicate-linked rows of some BioProjects (see differential_duplicate_links())
#' @keywords internal
differential_duplicate_rows <- function(bioprojects, sources = differential_duplicate_sources()) {
  if (!length(sources)) return(NULL)
  cols <- differential_duplicate_columns()
  tabs <- lapply(sources, function(f) differential_cached_read(f, function(p) {
    head <- names(data.table::fread(p, nrows = 0L))
    differential_duplicate_links(data.table::fread(p, select = intersect(cols, head), colClasses = "character", showProgress = FALSE))
  }))
  x <- data.table::rbindlist(tabs, fill = TRUE)
  if (!nrow(x)) return(NULL)
  x[BioProject %in% bioprojects]
}

#' Experiments of a study by modality
#'
#' The Ribo-seq experiment carries the study name; companions are `<study>_RNA-seq`,
#' `<study>_disome`, `<study>_SSU`.
#' @param study character, study (Ribo experiment) name
#' @param available character, names of the experiments that exist
#' @return named character, modality -> experiment name
#' @keywords internal
differential_study_experiments <- function(study, available) {
  cand <- c(ribo = study, rna = paste0(study, "_RNA-seq"), disome = paste0(study, "_disome"), ssu = paste0(study, "_SSU"))
  cand[cand %in% available]
}

#' Transcript -> gene table from the txLengths cache
#'
#' Fallback for references whose gene_symbol_tx_table.fst has no gene ids: the gene id doubles as the name.
#' @param ref_dir character, reference folder of the organism
#' @return data.table(ensembl_tx_name, ensembl_gene_id, external_gene_name); 0 rows without a cache
#' @keywords internal
differential_txlengths_tx2gene <- function(ref_dir) {
  empty <- data.table::data.table(ensembl_tx_name = character(), ensembl_gene_id = character(), external_gene_name = character())
  tl <- Sys.glob(file.path(ref_dir, "ORFik_optimized", "*txLengths.fst"))
  if (!length(tl)) return(empty)
  tl <- tl[order(file.mtime(tl), decreasing = TRUE)][1L]
  if (!all(c("tx_name", "gene_id") %in% fst::metadata_fst(tl)$columnNames)) return(empty)
  g <- differential_cached_read(tl, function(p) fst::read_fst(p, columns = c("tx_name", "gene_id"), as.data.table = TRUE))
  unique(data.table::data.table(ensembl_tx_name = as.character(g$tx_name), ensembl_gene_id = as.character(g$gene_id),
                                external_gene_name = as.character(g$gene_id)), by = "ensembl_tx_name")
}

#' One transcript per gene: the canonical isoform when listed, else the highest-count one
#' @param ids character, transcript ids of the count tables
#' @param totals numeric, total counts per transcript (all libraries of the study)
#' @param tx2gene data.frame with ensembl_tx_name, ensembl_gene_id, external_gene_name
#' @param canonical character or NULL, canonical transcript ids
#' @return data.table(id, gene_id, gene) of the kept transcripts
#' @keywords internal
differential_gene_rows <- function(ids, totals, tx2gene, canonical = NULL) {
  # A gene_symbol_tx_table without these columns (0 x 0 for references without gene ids) maps nothing
  col <- function(name) if (name %in% names(tx2gene)) as.character(tx2gene[[name]]) else rep(NA_character_, nrow(tx2gene))
  i <- match(ids, col("ensembl_tx_name"))
  d <- data.table::data.table(id = ids, total = totals, gene_id = col("ensembl_gene_id")[i],
                              gene = col("external_gene_name")[i])
  d[is.na(gene_id), gene_id := id]
  d[is.na(gene) | gene == "", gene := gene_id]
  d[, canon := id %in% canonical]
  d <- d[order(gene_id, -canon, -total, id)]
  d[!duplicated(gene_id), .(id, gene_id, gene)]
}

#' Load everything a study needs: experiments, raw count matrices, design
#'
#' @param study character, study name
#' @param exp_dir character or NULL, ORFik experiment directory (NULL = ORFik default)
#' @param available character, existing experiment names (NULL = list them)
#' @param metadata_sources see differential_metadata(); NULL = design from the experiment columns
#' @return list(study, samples, counts (modality -> integer matrix genes x Runs, one transcript per
#'  gene), genes (id, gene_id, gene), inputs (files for the staleness check), design_source)
#' @keywords internal
differential_study_inputs <- function(study, exp_dir = NULL, available = NULL,
                                      metadata_sources = getOption("RiboCrypt.differential_metadata"),
                                      duplicate_sources = differential_duplicate_sources(metadata_sources)) {
  read_exp <- function(name) {
    args <- list(name, validate = FALSE, output.env = new.env())
    if (!is.null(exp_dir)) args$in.dir <- exp_dir
    suppressMessages(do.call(ORFik::read.experiment, args))
  }
  if (is.null(available)) {
    dir <- if (is.null(exp_dir)) ORFik::config()["exp"] else exp_dir
    available <- sub("\\.csv$", "", list.files(dir, "\\.csv$"))
  }
  exps <- differential_study_experiments(study, available)
  if (!length(exps)) stop("No experiment found for study ", study)
  regions <- differential_count_regions()
  ref_dir <- NULL
  # count matrix (genes x Runs) of one experiment, NULL when missing or not matching its rows
  read_counts <- function(name, m) {
    df <- read_exp(name)
    if (is.null(ref_dir)) ref_dir <<- dirname(df@txdb)
    if (!"Run" %in% colnames(df)) return(NULL)
    path <- file.path(ORFik::QCfolder(df), paste0("countTable_", regions[[m]], c(".qs", ".rds")))
    path <- path[file.exists(path)][1]
    if (is.na(path)) return(NULL)
    se <- suppressMessages(ORFik::countTable(df, regions[[m]], type = "summarized"))
    mat <- SummarizedExperiment::assay(se)
    if (ncol(mat) != nrow(df) || !identical(colnames(mat), ORFik::bamVarName(df))) {
      warning("Count table of ", name, " does not match the experiment rows: modality left out", call. = FALSE)
      return(NULL)
    }
    colnames(mat) <- as.character(df$Run)
    list(df = df, mat = mat, path = path)
  }
  counts <- list(); samples <- list(); inputs <- character()
  for (m in names(exps)) {
    ct <- read_counts(exps[[m]], m)
    if (is.null(ct)) next
    design <- differential_samples_from_experiment(ct$df)
    keep <- design$modality == m & !duplicated(design$Run)
    design <- design[keep]
    if (!nrow(design)) next
    counts[[m]] <- ct$mat[, design$Run, drop = FALSE]
    samples[[m]] <- design
    inputs <- c(inputs, ct$path)
  }
  if (!length(counts)) stop("No count table found for study ", study)
  samples <- data.table::rbindlist(samples)
  design_source <- "experiment"
  duplicates <- data.table::data.table(Run = character(), modality = character(), data_run = character(), data_experiment = character())
  meta <- differential_metadata(samples$Run, metadata_sources)
  candidate_runs <- samples$Run
  content <- list()
  units <- NULL
  if (!is.null(meta) && nrow(meta)) {
    # Duplicate links (differential_duplicate_links()): this study's re-uploaded libraries join its
    # design under their own Run and labels, with the counts of the kept copy when the experiment of
    # this study does not hold them.
    dups <- if (length(duplicate_sources)) differential_duplicate_rows(unique(c(meta$BioProject, sub("-.*$", "", study))), duplicate_sources)
    if (!is.null(dups) && nrow(dups)) {
      dups <- dups[!Run %in% meta$Run & !kept %in% samples$Run]
      suffix <- sub("^[^-]*", "", study)
      for (i in seq_len(nrow(dups))) {
        d <- dups[i]; m <- differential_modality_of(d$LIBRARYTYPE)
        if (is.na(m)) next
        if (m %in% names(counts) && d$Run %in% colnames(counts[[m]])) {
          src <- exps[[m]]
        } else {
          src <- differential_study_experiments(paste0(d$kept_bioproject, suffix), available)[m]
          if (is.na(src)) next
          ct <- read_counts(src, m)
          if (is.null(ct) || !d$kept %in% colnames(ct$mat)) next
          col <- ct$mat[, d$kept]
          if (m %in% names(counts)) {
            if (!all(rownames(counts[[m]]) %in% names(col))) next
            counts[[m]] <- cbind(counts[[m]], col[rownames(counts[[m]])])
            colnames(counts[[m]])[ncol(counts[[m]])] <- d$Run
          } else {
            counts[[m]] <- matrix(col, ncol = 1L, dimnames = list(names(col), d$Run))
          }
          inputs <- c(inputs, ct$path)
        }
        samples <- rbind(samples, data.table::data.table(Run = d$Run, modality = m), fill = TRUE)
        meta <- rbind(meta, d[, intersect(names(meta), names(d)), with = FALSE], fill = TRUE)
        duplicates <- rbind(duplicates, data.table::data.table(Run = d$Run, modality = m, data_run = d$kept, data_experiment = src))
      }
      if (nrow(duplicates)) {
        inputs <- c(inputs, duplicate_sources)
        content <- c(content, differential_study_content(character(), unique(c(meta$BioProject, sub("-.*$", "", study))),
                                                         duplicate_sources = duplicate_sources))
      }
    }
    meta[, modality := differential_modality_of(LIBRARYTYPE)]
    if ("Experiment" %in% names(meta)) units <- unique(meta[, .(Run, modality, unit = as.character(Experiment))], by = c("Run", "modality"))
    meta <- differential_samples(meta)
    samples <- merge(unique(samples[, .(Run, modality)]), meta, by = c("Run", "modality"))
    design_source <- "metadata"
    used <- metadata_sources[file.exists(path.expand(as.character(metadata_sources)))]
    inputs <- c(inputs, used)
    content <- c(differential_study_content(unique(c(candidate_runs, samples$Run)), character(), used), content)
  }
  for (m in names(counts)) {
    runs <- intersect(colnames(counts[[m]]), samples[modality == m, Run])
    counts[[m]] <- if (length(runs)) counts[[m]][, runs, drop = FALSE]
  }
  counts <- counts[!vapply(counts, is.null, logical(1))]
  if (!length(counts)) stop("No library of study ", study, " is in the metadata (KEEP = TRUE)")
  # Technical runs (several Runs of one SRA library) are summed into one library before any model
  tech <- differential_collapse_runs(samples, counts, units)
  samples <- tech$samples; counts <- tech$counts
  ids <- Reduce(intersect, lapply(counts, rownames))
  totals <- Reduce(`+`, lapply(counts, function(m) rowSums(m[ids, , drop = FALSE])))
  sym_file <- file.path(ref_dir, "gene_symbol_tx_table.fst")
  tx2gene <- if (file.exists(sym_file)) differential_cached_read(sym_file, function(p) fst::read_fst(p, as.data.table = TRUE)) else
    data.table::data.table(ensembl_tx_name = character(), ensembl_gene_id = character(), external_gene_name = character())
  if (!nrow(tx2gene) || !all(c("ensembl_tx_name", "ensembl_gene_id") %in% names(tx2gene))) tx2gene <- differential_txlengths_tx2gene(ref_dir)
  can_file <- file.path(ref_dir, "canonical_isoforms.txt")
  canonical <- if (file.exists(can_file)) differential_cached_read(can_file, function(p) readLines(p, warn = FALSE))
  genes <- differential_gene_rows(ids, totals, tx2gene, canonical)
  counts <- lapply(counts, function(m) m[genes$id, , drop = FALSE])
  list(study = study, samples = samples, counts = counts, genes = genes, inputs = unique(inputs), content = content,
       design_source = design_source, experiments = exps, runs = tech$runs, duplicates = duplicates)
}

#' Sum technical runs of one sequencing library
#'
#' Several SRA Runs of ONE library (same SRA Experiment, SRX) are multinomial splits of the same
#' molecules: counted as replicates they make the residual variance technical and the tests
#' anti-conservative (de_method_20261202: PRJNA450369, 1,215 calls with Runs as replicates, 0 after
#' summing). Runs are summed when they share the Experiment AND the cell, i.e. the design factors
#' with pipeline uniqueness tags in FRACTION (`auto_<n>`, `run<n>`) ignored. A summed library is
#' named by its Experiment (suffixed when one Experiment spans several cells). When Experiment
#' information exists, such FRACTION tags are removed from every library (also single-run ones: the
#' tag is a run index, so cells "run1" / "run2" would contrast runs). Within a summed library, a BATCH or
#' REPLICATE that differs is set to "" / the first value (the run index is not a batch).
#' Runs without an Experiment are left alone.
#' @param samples data.table(Run, modality, <design factors>, REPLICATE, BATCH)
#' @param counts named list modality -> matrix genes x Runs
#' @param units data.table(Run, modality, unit) or NULL (no collapsing)
#' @return list(samples, counts, runs = data.table(Run, modality, library))
#' @keywords internal
differential_collapse_runs <- function(samples, counts, units) {
  samples <- data.table::as.data.table(samples)
  runs_tab <- samples[, .(Run, modality, library = Run)]
  if (is.null(units) || !nrow(units)) return(list(samples = samples, counts = counts, runs = runs_tab))
  tag <- "^(auto_[0-9]+|run[0-9]+)$"
  untag <- function(v) { v[grepl(tag, v)] <- ""; v }
  s <- merge(samples, units, by = c("Run", "modality"), all.x = TRUE, sort = FALSE)
  s[is.na(unit) | unit == "", unit := Run]
  f <- c(differential_bio_factors(), differential_protocol_factors())
  s[, frac_u := untag(FRACTION)]
  s[, cellkey := do.call(paste, c(.SD, sep = "\r")), .SDcols = c(setdiff(f, "FRACTION"), "frac_u")]
  s[, grp := paste(modality, unit, cellkey, sep = "\r")]
  if (!anyDuplicated(s$grp)) {
    samples[, FRACTION := untag(FRACTION)]
    return(list(samples = samples, counts = counts, runs = runs_tab))
  }
  g <- s[, .(n = .N, unit = unit[1], modality = modality[1], cellkey = cellkey[1]), by = grp]
  g[, library := if (.N == 1L) unit else paste0(unit, "_", seq_len(.N)), by = .(modality, unit)]
  g[n == 1L, library := s$Run[match(grp, s$grp)]]  # a single run keeps its Run id
  s[, library := g$library[match(grp, g$grp)]]
  out_counts <- counts
  for (m in names(counts)) {
    sm <- s[modality == m & Run %in% colnames(counts[[m]])]
    if (!anyDuplicated(sm$library)) { colnames(out_counts[[m]]) <- sm$library[match(colnames(counts[[m]]), sm$Run)]; next }
    key <- factor(sm$library, levels = unique(sm$library))
    out_counts[[m]] <- t(rowsum(t(counts[[m]][, sm$Run, drop = FALSE]), key, reorder = FALSE))
  }
  one <- function(v, empty = TRUE) if (length(unique(v)) == 1L) v[1] else if (empty) "" else v[1]
  merged <- s[, c(list(Run = library[1], modality = modality[1]),
                  lapply(.SD[, setdiff(f, "FRACTION"), with = FALSE], `[`, 1),
                  list(FRACTION = one(frac_u),
                       REPLICATE = one(REPLICATE, empty = FALSE), BATCH = one(BATCH))), by = grp]
  merged[, grp := NULL]
  data.table::setcolorder(merged, names(samples)[names(samples) %in% names(merged)])
  list(samples = merged, counts = out_counts, runs = s[, .(Run, modality, library)])
}

#' Parameters that decide the content of the differential products (stored in the manifest)
#' @keywords internal
differential_params <- function(alpha = 0.05, max_contrasts = 40L, min_count = 10L, method = differential_method()) {
  list(alpha = alpha, max_contrasts = as.integer(max_contrasts), min_count = as.integer(min_count),
       regions = differential_count_regions(), ratios = names(differential_ratios()),
       method = method, technical_runs = "summed per SRA Experiment within a cell", design = differential_design_version(),
       isoform = "canonical_isoforms.txt, else highest count", shrink = "ashr (modalities only)",
       ratio_fit = "local", size_factors = "median of ratios per modality")
}

#' Differential expression of one study: every design contrast, every modality and ratio
#'
#' @param samples data.frame for differential_samples()
#' @param counts named list, modality -> integer matrix genes x Runs (raw counts, one row per gene)
#' @param genes data.frame(id, gene) or NULL
#' @param study character
#' @param alpha numeric FDR level (independent filtering, n_sig, regulation classes)
#' @param max_contrasts integer
#' @param min_count integer, expression filter
#' @param progress function(fraction, message) or NULL
#' @return list(index, results, qc) in the layout of the products
#' @keywords internal
differential_study_compute <- function(samples, counts, genes = NULL, study = "", alpha = 0.05, max_contrasts = 40L,
                                       min_count = 10L, progress = NULL) {
  tick <- function(f, msg) if (is.function(progress)) progress(f, msg)
  samples <- differential_samples(samples)
  samples <- samples[vapply(seq_len(nrow(samples)), function(i) Run[i] %in% colnames(counts[[modality[i]]]), logical(1))]
  des <- differential_contrasts(samples, max_contrasts)
  arms <- des$arms; contrasts <- des$contrasts
  s <- des$samples
  labels <- differential_modalities()
  res <- list(); idx <- list(); fits <- list(); sf <- list(); notes <- character()
  put <- function(cid, measure, kind, tab, n_cmp, n_ref, tested, fit = NULL, shrink = "none", stat_scale = NA_real_, note = "") {
    tab <- tab[!is.na(lfc)]
    res[[length(res) + 1L]] <<- cbind(contrast_id = rep(cid, nrow(tab)), measure = rep(measure, nrow(tab)), tab)
    idx[[length(idx) + 1L]] <<- data.table::data.table(
      contrast_id = cid, measure = measure, kind = kind, n_cmp = as.integer(n_cmp), n_ref = as.integer(n_ref),
      tested = tested, n_genes = nrow(tab), n_sig = if (tested) sum(tab$padj < alpha, na.rm = TRUE) else NA_integer_,
      design = if (is.null(fit)) "none (no replicates: effect sizes only, no p-values)" else fit$design,
      batch = if (is.null(fit)) FALSE else fit$batch, fit_type = if (is.null(fit)) "none" else paste0(fit$method, ":", fit$fit_type),
      shrink = shrink, stat_scale = stat_scale, note = note)
  }
  mods <- intersect(names(labels), unique(arms$modality))
  step <- 0; steps <- length(mods) + length(differential_ratios()) + 1
  for (m in mods) {
    step <- step + 1; tick(step / steps, paste(labels[[m]], "model"))
    am <- arms[modality == m]
    cell_of <- unique(am[, .(Run, cell)])
    cm <- counts[[m]][, cell_of$Run, drop = FALSE]
    sf[[m]] <- differential_size_factors(cm)
    batch <- s$BATCH[match(paste(cell_of$Run, m), paste(s$Run, s$modality))]
    fits[[m]] <- tryCatch(differential_fit(cm, cell_of$cell, batch, sf[[m]], min_count = min_count),
                          error = function(e) { notes <<- c(notes, paste0(m, ": ", conditionMessage(e))); NULL })
    for (cid in unique(am$contrast_id)) {
      a <- am[contrast_id == cid]
      cmp <- a[arm == "cmp"]; ref <- a[arm == "ref"]
      if (!nrow(cmp) || !nrow(ref)) next
      fit <- fits[[m]]
      can_test <- !is.null(fit) && all(c(cmp$cell[1], ref$cell[1]) %in% names(fit$groups))
      if (can_test) {
        w <- stats::setNames(c(1, -1), c(cmp$cell[1], ref$cell[1]))
        tab <- differential_test(fit, w, alpha)
        put(cid, m, "modality", tab, nrow(cmp), nrow(ref), TRUE, fit, differential_shrink_type(), differential_stat_scale(tab$stat))
      } else {
        tab <- differential_effect_only(cm, cmp$Run, ref$Run, sf[[m]], min_count)
        put(cid, m, "modality", tab, nrow(cmp), nrow(ref), FALSE,
            note = if (min(nrow(cmp), nrow(ref)) < 2L) "no replicates" else "model not estimable")
      }
    }
  }
  for (r in names(differential_ratios())) {
    step <- step + 1
    def <- differential_ratios()[[r]]
    if (!all(c(def$num, def$den) %in% mods)) next
    tick(step / steps, paste(def$label, "model"))
    both <- intersect(arms[modality == def$num, contrast_id], arms[modality == def$den, contrast_id])
    if (!length(both)) next
    an <- arms[modality == def$num & contrast_id %in% both]; ad <- arms[modality == def$den & contrast_id %in% both]
    cn <- unique(an[, .(Run, cell)]); cd <- unique(ad[, .(Run, cell)])
    fit <- tryCatch(differential_fit_ratio(counts[[def$num]][, cn$Run, drop = FALSE], counts[[def$den]][, cd$Run, drop = FALSE],
                                           cn$cell, cd$cell, sf[[def$num]][cn$Run], sf[[def$den]][cd$Run], min_count = min_count),
                    error = function(e) { notes <<- c(notes, paste0(r, ": ", conditionMessage(e))); NULL })
    fits[[r]] <- fit
    for (cid in both) {
      cells <- c(paste0("num\r", an[contrast_id == cid & arm == "cmp", cell][1]), paste0("num\r", an[contrast_id == cid & arm == "ref", cell][1]),
                 paste0("den\r", ad[contrast_id == cid & arm == "cmp", cell][1]), paste0("den\r", ad[contrast_id == cid & arm == "ref", cell][1]))
      n_cmp <- min(an[contrast_id == cid & arm == "cmp", .N], ad[contrast_id == cid & arm == "cmp", .N])
      n_ref <- min(an[contrast_id == cid & arm == "ref", .N], ad[contrast_id == cid & arm == "ref", .N])
      if (!is.null(fit) && all(cells %in% names(fit$groups))) {
        tab <- differential_test(fit, stats::setNames(c(1, -1, -1, 1), cells), alpha, shrink = FALSE)
        tab[, mean := NA_real_]
        put(cid, r, "ratio", tab, n_cmp, n_ref, TRUE, fit, "none (interaction)", differential_stat_scale(tab$stat))
      } else {
        get <- function(m) { for (x in res) if (isTRUE(x$contrast_id[1] == cid && x$measure[1] == m)) return(x); NULL }
        num <- get(def$num); den <- get(def$den)
        if (is.null(num) || is.null(den)) next
        j <- merge(num[, .(id, a = lfc)], den[, .(id, b = lfc)], by = "id")
        put(cid, r, "ratio", differential_result_table(j$id, lfc = j$a - j$b), n_cmp, n_ref, FALSE, note = "no replicates")
      }
    }
  }
  tick(1, "Tables")
  empty_results <- data.table::data.table(contrast_id = character(), measure = character(), id = character(), gene = character(),
                                          mean = numeric(), lfc = numeric(), se = numeric(), shrunk = numeric(), stat = numeric(),
                                          pvalue = numeric(), padj = numeric(), class = character())
  if (length(res)) {
    results <- data.table::rbindlist(res)
    results[, gene := if (is.null(genes)) id else { g <- genes$gene[match(id, genes$id)]; ifelse(is.na(g), id, g) }]
    results[, class := NA_character_]
    order_m <- names(differential_measure_labels())
    results <- results[order(match(contrast_id, contrasts$contrast_id), match(measure, order_m))]
    # Regulation classes where RNA, Ribo and TE are all tested
    index <- data.table::rbindlist(idx)
    te_ok <- index[, .(ok = all(c("rna", "ribo", "te") %in% measure[tested])), by = contrast_id][ok == TRUE, contrast_id]
    for (cid in te_ok) {
      w <- data.table::dcast(results[contrast_id == cid & measure %in% c("rna", "ribo", "te")], id ~ measure, value.var = c("lfc", "padj"))
      w[, class := differential_regulation(padj_rna, padj_ribo, padj_te, lfc_rna, lfc_te, alpha)]
      results[contrast_id == cid & measure == "te", class := w$class[match(id, w$id)]]
    }
    results[, row := .I]
    rows <- results[, .(row_from = min(row), row_to = max(row)), by = .(contrast_id, measure)]
    results[, row := NULL]
    index <- merge(index, rows, by = c("contrast_id", "measure"), sort = FALSE)
    index <- merge(index, contrasts[, .(contrast_id, label, factor, cmp, ref, stratum, cnote = note)], by = "contrast_id", sort = FALSE)
    index[, note := trimws(paste(note, cnote, sep = ifelse(nzchar(note) & nzchar(cnote), "; ", "")))][, cnote := NULL]
    index[, study := study]
    index <- index[order(row_from)]
    data.table::setcolorder(results, names(empty_results))
    index <- index[, .(study, contrast_id, measure, kind, label, factor, cmp, ref, stratum, n_cmp, n_ref, tested, n_genes, n_sig,
                       row_from, row_to, design, batch, fit_type, shrink, stat_scale, note)]
  } else {
    results <- empty_results
    index <- data.table::data.table(study = character(), contrast_id = character(), measure = character(), kind = character(),
      label = character(), factor = character(), cmp = character(), ref = character(), stratum = character(), n_cmp = integer(),
      n_ref = integer(), tested = logical(), n_genes = integer(), n_sig = integer(), row_from = integer(), row_to = integer(),
      design = character(), batch = logical(), fit_type = character(), shrink = character(), stat_scale = numeric(), note = character())
  }
  # Sanity outputs
  qs <- list(); cors <- list(); pvar <- list(); disp <- list()
  for (m in mods) {
    runs <- unique(arms[modality == m, Run])
    cm <- counts[[m]][, runs, drop = FALSE]
    q <- differential_sample_qc(cm, sf[[m]])
    sm <- s[modality == m][match(runs, Run)]
    qs[[m]] <- data.table::data.table(Run = runs, modality = m, cell = differential_cell_label(sm$cell), batch = sm$BATCH,
                                      replicate = sm$REPLICATE, counts = as.numeric(colSums(cm)), size_factor = unname(sf[[m]][runs]),
                                      genes_detected = as.integer(colSums(cm >= min_count)),
                                      in_model = if (is.null(fits[[m]])) FALSE else runs %in% fits[[m]]$runs,
                                      PC1 = q$pca$PC1, PC2 = q$pca$PC2)
    cors[[m]] <- q$cor; pvar[[m]] <- q$var
  }
  for (f in names(fits)) if (!is.null(fits[[f]])) disp[[f]] <- differential_dispersion_summary(fits[[f]])
  # QA 2026-12-14 11: the libraries of each arm, recorded at fit time (the page lists them; never rebuilt from
  # today's metadata). Technical runs of a library are in params$technical_runs (differential_study_run()).
  arm_manifest <- if (nrow(arms)) as.data.frame(unique(arms[, .(contrast_id, modality, arm, library = Run)])) else
    data.frame(contrast_id = character(), modality = character(), arm = character(), library = character())
  qc <- list(samples = as.data.frame(data.table::rbindlist(qs)), dispersion = disp, cor = cors, pca_var = pvar,
             params = c(differential_params(alpha, max_contrasts, min_count),
                        list(study = study, dropped_contrasts = des$dropped, notes = notes,
                             versions = differential_versions(), arms = arm_manifest, arms_version = 1L)))
  list(index = index, results = results, qc = qc)
}

#' Versions of the statistical packages behind the active backend
#' @keywords internal
differential_versions <- function() {
  pkgs <- unique(c(switch(differential_method(), deseq2 = , deseq2_gp = "DESeq2", edger = , edger4 = "edgeR", limma = c("limma", "edgeR"),
                          glmgampoi = "glmGamPoi", character()), "DESeq2", if (differential_shrink_type() == "ashr") "ashr"))
  ok <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
  c(method = differential_method(), vapply(pkgs[ok], function(p) as.character(utils::packageVersion(p)), character(1)))
}

#' Run a study from its inputs
#' @keywords internal
differential_study_run <- function(inputs, alpha = 0.05, max_contrasts = 40L, progress = NULL) {
  out <- differential_study_compute(inputs$samples, inputs$counts, inputs$genes, inputs$study, alpha, max_contrasts,
                                    progress = progress)
  out$qc$params$design_source <- inputs$design_source
  if (!is.null(inputs$runs)) out$qc$params$technical_runs <- as.data.frame(inputs$runs[Run != library])
  out$qc$params$experiments <- inputs$experiments
  out$qc$params$duplicates <- inputs$duplicates
  out
}

#' Size guard of a live computation
#'
#' Seconds for a whole study (all contrasts, ratios, ashr, sanity outputs) as a function of the
#' number of libraries, per backend: quadratic fits to the six human studies of
#' phase3/leadC/DE_METHOD.md section 2.1 (8 to 180 libraries, measured at machine load 50-90, so an
#' upper bound on a quiet machine): edger4 5.5-150 s, deseq2 18-436 s.
#' @param n_libraries integer
#' @param limit integer, options(RiboCrypt.differential_live_max =) (default 80 libraries)
#' @param method backend
#' @return list(ok, seconds, message)
#' @keywords internal
differential_live_cost <- function(n_libraries, limit = getOption("RiboCrypt.differential_live_max", 80L),
                                   method = differential_method()) {
  k <- differential_live_cost_coef()
  k <- if (method %in% rownames(k)) k[method, ] else k["deseq2", ]
  seconds <- round(k[["a"]] + k[["b"]] * n_libraries + k[["c"]] * n_libraries^2)
  ok <- n_libraries <= limit
  list(ok = ok, seconds = seconds,
       message = if (ok) sprintf("Not precomputed: computing live for %d libraries, about %d s.", n_libraries, seconds) else
         sprintf("Not precomputed, and %d libraries exceed the live limit of %d: ask for this study to be precomputed.", n_libraries, limit))
}

# seconds = a + b * n + c * n^2 (n = libraries of the study)
differential_live_cost_coef <- function() {
  rbind(edger4 = c(a = 4, b = 0.45, c = 0.002), edger = c(a = 4, b = 0.55, c = 0.005), limma = c(a = 3, b = 0.2, c = 0.001),
        glmgampoi = c(a = 8, b = 0.6, c = 0.003), deseq2 = c(a = 8, b = 1.2, c = 0.007), deseq2_gp = c(a = 12, b = 1.3, c = 0.006))
}

#' The differential products of a study through the contract
#'
#' The index is read first; results are read per contrast x measure block. With `live = TRUE`, when the
#' products are missing or stale the whole study is computed live once (session cache) under the size guard.
#' With `live = FALSE` nothing is ever fitted: the stored products are read, also when they are stale (built
#' with other parameters or inputs; the provenance says so), and a study without stored products raises a
#' condition of class "rc_differential_not_stored" (the Differential page then offers "Update plot").
#' @param collection_dir character, collection directory
#' @param study character
#' @param exp_dir,available,metadata_sources see differential_study_inputs()
#' @param progress function(fraction, message) or NULL
#' @param method backend whose products are read or computed (default: the active one); the page's
#'  "conservative" FDR mode passes "limma"
#' @param live logical, allow the live fit (default TRUE); FALSE = stored products only
#' @return list(index, qc(), results(contrast_id, measures)) with provenance in attribute "rc_product" of index
#' @keywords internal
differential_study_get <- function(collection_dir, study, exp_dir = NULL, available = NULL,
                                   metadata_sources = getOption("RiboCrypt.differential_metadata"), progress = NULL,
                                   method = differential_method(), live = TRUE) {
  live_allowed <- isTRUE(live)
  with_method <- function(expr) { op <- options(RiboCrypt.differential_method = method); on.exit(options(op)); force(expr) }
  live <- NULL
  live_all <- function() {
    if (is.null(live)) {
      key <- digest::digest(list("differential_live", study, exp_dir, metadata_sources, differential_params(method = method)), algo = "xxhash64")
      store <- rc_product_cache()
      hit <- store$get(key)
      if (cachem::is.key_missing(hit)) {
        hit <- with_method({
          inputs <- differential_study_inputs(study, exp_dir, available, metadata_sources)
          cost <- differential_live_cost(sum(vapply(inputs$counts, ncol, integer(1))), method = method)
          if (!cost$ok) stop(cost$message)
          differential_study_run(inputs, progress = progress)
        })
        store$set(key, hit)
      }
      live <<- hit
    }
    live
  }
  # the parameters (thresholds, backend, regions) must be the app's: a product built otherwise is stale
  params <- differential_params(method = method)
  id <- function(base) differential_product_id(base, method)
  get <- function(base, part, ...) rc_product_get(id(base), collection_dir, study, compute = if (live_allowed) function() live_all()[[part]],
                                                  cache = FALSE, params = params, accept_stale = !live_allowed, ...)
  index <- get("differential_index", "index")
  if (is.null(index)) {
    st <- rc_product_status(id("differential_index"), collection_dir, study, params = params)
    why <- if (identical(st$status, "miss")) "not precomputed" else paste0("the stored table cannot be used: ", st$reason)
    stop(structure(class = c("rc_differential_not_stored", "error", "condition"),
                   list(message = sprintf("No stored contrast for %s (%s).", sub("-[a-z_]+$", "", study), why), call = NULL)))
  }
  list(index = index,
       qc = function() get("differential_qc", "qc"),
       results = function(contrast, measures) {
         rows <- index[index$contrast_id %in% contrast & index$measure %in% measures]
         data.table::rbindlist(lapply(seq_len(nrow(rows)), function(i) {
           get("differential_results", "results", rows = c(rows$row_from[i], rows$row_to[i]))
         }))
       })
}

#' Does a study have stored differential products the page can show without a fit?
#'
#' A hit or a stale table of the current product version (differential_study_get(live = FALSE) reads both).
#' Input files are not re-checked here (one manifest read per study; the read itself reports staleness).
#' @param collection_dir character, collection directory
#' @param study character(1)
#' @param method backend
#' @return logical(1)
#' @keywords internal
differential_study_stored <- function(collection_dir, study, method = differential_method()) {
  id <- differential_product_id("differential_index", method)
  st <- tryCatch(rc_product_status(id, collection_dir, study, params = differential_params(method = method), check_inputs = FALSE),
                 error = function(e) NULL)
  !is.null(st) && rc_product_stored(st, rc_products(id))
}

#' Catalog of the precomputed study contrasts of a collection (NULL when not built)
#' @param method backend whose products are read (default: the active one)
#' @keywords internal
differential_catalog <- function(collection_dir, method = differential_method()) {
  rc_product_get(differential_product_id("differential_catalog", method), collection_dir)
}

#' Custom contrast between two groups of libraries of one modality (live)
#'
#' The active backend (differential_method()) on raw counts, design ~ group, or ~ study + group when
#' the groups span several studies (`within_study`: only studies holding both groups are used, and
#' the study is a blocking term). Without `within_study` every library of the two groups is used;
#' the study is still a blocking term when the design allows it, and when it does not (groups and
#' studies are confounded) the model is ~ group and the result says so in `note` and `confounded`. When no
#' study holds both groups (fully confounded) no model is fitted: effect sizes only, `tested` FALSE (QA 2026-12-14 13).
#' @param counts integer matrix genes x Runs
#' @param tab data.table(Run, group, study)
#' @param ref,cmp character, group names
#' @param within_study logical
#' @param alpha numeric
#' @return list(table = data.table(id, mean, lfc, se, shrunk, stat, pvalue, padj), n_cmp, n_ref, design, tested, note)
#' @keywords internal
differential_custom <- function(counts, tab, ref, cmp, within_study = TRUE, alpha = 0.05) {
  x <- global_pair_table(tab, ref, cmp, within_study)
  x <- x[Run %in% colnames(counts)]
  n_cmp <- sum(x$group == cmp); n_ref <- sum(x$group == ref)
  if (!n_cmp || !n_ref) stop("Both groups need libraries with counts", if (within_study) " in studies holding both groups")
  cm <- counts[, x$Run, drop = FALSE]
  sf <- differential_size_factors(cm)
  if (min(n_cmp, n_ref) < 2L) {
    return(list(table = differential_effect_only(cm, x[group == cmp, Run], x[group == ref, Run], sf), n_cmp = n_cmp, n_ref = n_ref,
                design = "none (no replicates: effect sizes only, no p-values)", tested = FALSE, note = "no replicates"))
  }
  # QA 2026-12-14 13: no study holds both groups -> group and study are fully confounded; the libraries of a study
  # are not independent replicates, so no test is offered: effect sizes (a descriptive ranking) only
  n_studies <- data.table::uniqueN(x$study)
  shared <- intersect(x$study[x$group == cmp], x$study[x$group == ref])
  if (n_studies > 1L && !length(shared)) {
    return(list(table = differential_effect_only(cm, x[group == cmp, Run], x[group == ref, Run], sf), n_cmp = n_cmp, n_ref = n_ref,
                design = "none (no study holds both groups: group and study fully confounded; effect sizes only, no p-values)",
                tested = FALSE, note = "group and study fully confounded: effect sizes only", stat_scale = NA_real_,
                confounded = TRUE, n_studies = n_studies, method = "none"))
  }
  batch <- if (n_studies > 1L) x$study
  fit <- differential_fit(cm, x$group, batch, sf)
  if (is.null(fit)) stop("The model is not estimable for these groups")
  confounded <- !is.null(batch) && !fit$batch
  note <- if (confounded) "study could not be used as a blocking term (confounded with the groups)" else ""
  list(table = differential_test(fit, stats::setNames(c(1, -1), c(cmp, ref)), alpha), n_cmp = n_cmp, n_ref = n_ref,
       design = sub("batch", "study", fit$design), tested = TRUE, note = note, stat_scale = NA_real_, confounded = confounded,
       n_studies = data.table::uniqueN(x$study), method = fit$method)
}
