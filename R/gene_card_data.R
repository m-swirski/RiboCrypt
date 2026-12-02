# Gene atlas card (app v2 phase 3, builder F1): data layer. Pure functions on the output of
# gene_by_library_read() + the app's sample metadata; no reactives.
#
# Rules of the page (design_features/SPECS.md, item 1):
#   - CPM = CDS P-sites of the gene / gene-level mRNA P-sites of the library x 1e6. It compares one
#     gene across libraries; the page never ranks genes against each other with it.
#   - Libraries of one study are not independent, so every summary is made over STUDY MEDIANS; a
#     group gets a box only with >= 3 studies. No p-values.

#' Colours of the gene card and recommender plots (validated categorical order: teal, orange,
#' indigo, magenta; dataviz skill validator, light surface)
#' @keywords internal
gene_card_colours <- function() {
  c(main = "#0b8f7c", selection = "#d0651f", third = "#5b6fbf", fourth = "#b0457b",
    muted = "#9aa7a8", ink = "#253f47", grid = "#e2ebe8")
}

#' Library types counted as Ribo-seq
#' @keywords internal
gene_card_ribo_types <- function() c("RFP", "Ribo-seq", "LSU")

#' Display label of an inhibitor value
#' @keywords internal
gene_card_inhibitor_label <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | !nzchar(x)] <- "none stated"
  x
}

#' Does an inhibitor label contain an initiation inhibitor (harringtonine, lactimidomycin)?
#' They raise start-codon and leader signal by design.
#' @keywords internal
gene_card_is_initiation_inhibitor <- function(x) grepl("(^|_)(harr|ltm)(_|$)", tolower(as.character(x)))

#' Per-library table of the card: counts of the gene joined to metadata and grades by Run
#'
#' @param dt gene_by_library_read()
#' @param metadata data.frame of the app (Run, BioProject, TISSUE, CELL_LINE, INHIBITOR, LIBRARYTYPE)
#' @param grades data.frame(Run, grade) or NULL (qc_collection_data()$table)
#' @param hide_grade_d drop libraries of QC grade D
#' @return data.table(Run, cds, leaders, trailers, lib_size, cpm, study, group, inhibitor, grade)
#' of the Ribo-seq libraries with metadata; attributes "n_total" (libraries with counts),
#' "n_no_metadata", "n_other_type", "n_grade_d" (grade D among the kept types, hidden or not)
#' @keywords internal
gene_card_libraries <- function(dt, metadata, grades = NULL, hide_grade_d = TRUE) {
  metadata <- data.table::as.data.table(metadata)
  i <- match(dt$Run, metadata$Run)
  x <- data.table::copy(dt)
  col <- function(name) if (name %in% names(metadata)) as.character(metadata[[name]])[i] else rep(NA_character_, length(i))
  study <- col("BioProject")
  if (all(is.na(study))) study <- col("study_accession")
  x[, `:=`(study = study, group = gene_group_label(metadata)[i], inhibitor = gene_card_inhibitor_label(col("INHIBITOR")),
           libtype = col("LIBRARYTYPE"))]
  x[, grade := if (is.null(grades)) NA_character_ else as.character(grades$grade)[match(Run, grades$Run)]]
  no_meta <- is.na(i) | is.na(x$study) | !nzchar(x$study)
  ribo <- is.na(x$libtype) | x$libtype %in% gene_card_ribo_types()
  keep <- !no_meta & ribo
  is_d <- keep & x$grade %in% "D"
  out <- x[keep & !(hide_grade_d & is_d)]
  out[, libtype := NULL]
  data.table::setattr(out, "n_total", nrow(dt))
  data.table::setattr(out, "n_no_metadata", sum(no_meta))
  data.table::setattr(out, "n_other_type", sum(!no_meta & !ribo))
  data.table::setattr(out, "n_grade_d", sum(is_d))
  out[]
}

#' Headline numbers of the card
#' @param libs gene_card_libraries()
#' @param min_count P-sites in the CDS for "detected"
#' @param min_studies studies a group needs to enter tau
#' @return list(n_libraries, n_detected, n_studies, n_studies_detected, median, q25, q75
#' (CPM over the per-study medians of all libraries), tau, n_groups, top_group, min_count)
#' @keywords internal
gene_card_stats <- function(libs, min_count = 10, min_studies = 3L) {
  per_study <- libs[, .(value = stats::median(cpm), detected = any(cds >= min_count)), by = study]
  groups <- gene_group_stats(libs[, .(n_libraries = .N, value = stats::median(cpm)), by = .(group, study)], min_studies)
  boxed <- groups[box == TRUE]
  q <- if (nrow(per_study)) stats::quantile(per_study$value, c(.25, .5, .75), names = FALSE) else rep(NA_real_, 3)
  list(n_libraries = nrow(libs), n_detected = sum(libs$cds >= min_count), n_studies = nrow(per_study),
       n_studies_detected = sum(per_study$detected), median = q[2], q25 = q[1], q75 = q[3],
       tau = gene_tau(log10(boxed$median + 1)), n_groups = nrow(boxed),
       top_group = if (nrow(boxed) && boxed$median[1] > 0) boxed$group[1] else NA_character_, min_count = min_count)
}

#' Words for a tau value (descriptive)
#' @keywords internal
gene_tau_label <- function(tau) {
  if (is.na(tau)) return("not defined")
  if (tau < 0.3) "broad" else if (tau < 0.7) "intermediate" else "specific"
}

#' Study medians of the active selection's groups
#' @param libs gene_card_libraries()
#' @param subset rc_subset or NULL
#' @param value column of libs
#' @return list(studies, stats) as gene_group_summary() / gene_group_stats() with the groups in
#' the selection's display order, or NULL without a selection / without libraries in it
#' @keywords internal
gene_card_selection <- function(libs, subset, value = "cpm", min_studies = 3L) {
  if (is.null(subset) || !is_rc_subset(subset)) return(NULL)
  tab <- rc_subset_table(subset)
  x <- libs[Run %in% tab$Run]
  if (!nrow(x)) return(NULL)
  x[, sel := as.character(tab$group)[match(Run, tab$Run)]]
  x <- x[is.finite(x[[value]])]
  if (!nrow(x)) return(NULL)
  studies <- x[, .(n_libraries = .N, value = stats::median(get(value))), by = .(group = sel, study)]
  st <- gene_group_stats(studies, min_studies)
  st <- st[order(match(group, rc_subset_group_names(subset)))]
  list(studies = studies, stats = st, label = subset$label)
}

#' Leader : CDS (or trailer : CDS) ratio of the gene per study, split by inhibitor
#'
#' Per library: gene_region_ratio() (length-normalised, log2, +0.5 pseudo-count; only libraries
#' with >= `min_cds` CDS P-sites for the gene). Then the median per (inhibitor, study).
#' @param libs gene_card_libraries()
#' @param gene one-row gene table (cds_len, utr5_len, utr3_len)
#' @param region "leaders" or "trailers"
#' @return list(studies, stats, n_libraries (with a ratio), message (NULL or why there is none))
#' @keywords internal
gene_card_ratio <- function(libs, gene, region = "leaders", min_cds = 30, min_studies = 3L) {
  len <- if (identical(region, "leaders")) gene$utr5_len else gene$utr3_len
  what <- if (identical(region, "leaders")) "leader" else "trailer"
  if (all(is.na(libs[[region]]))) return(list(message = sprintf("The %s counts need the precomputed product gene_by_library (not built for this collection).", what)))
  if (is.null(len) || is.na(len) || len < 1L) return(list(message = sprintf("The primary isoform has no annotated %s.", what)))
  ratio <- gene_region_ratio(libs[[region]], libs$cds, len, gene$cds_len, min_cds)
  x <- libs[is.finite(ratio), .(Run, study, group = inhibitor)]
  x[, value := ratio[is.finite(ratio)]]
  if (!nrow(x)) return(list(message = sprintf("No library has >= %d CDS P-sites for this gene.", as.integer(min_cds))))
  studies <- x[, .(n_libraries = .N, value = stats::median(value)), by = .(group, study)]
  st <- gene_group_stats(studies, min_studies)
  st <- st[order(-n_studies, group)]
  list(studies = studies, stats = st, n_libraries = nrow(x), message = NULL)
}

gene_card_cache <- new.env(parent = emptyenv())

#' Translons of one gene from the species' translon table
#' @param path predicted_translons_with_sequence.fst (translon_table_file()) or NULL
#' @param gene_id gene id
#' @return data.table(ID, class, length_aa, orf_score, in_frame, psites, coordinates, tx) sorted by
#' ORF score (descending), or NULL without a table
#' @keywords internal
gene_card_translons <- function(path, gene_id) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  key <- paste("translons", path, as.numeric(file.mtime(path)))
  if (is.null(gene_card_cache[[key]])) {
    cols <- intersect(c("ensembl_gene_id", "ensembl_tx_name", "type", "length", "F1", "F2", "F3", "ORFScores", "ID", "coordinates"),
                      fst::metadata_fst(path)$columnNames)
    assign(key, fst::read_fst(path, columns = cols, as.data.table = TRUE), envir = gene_card_cache)
  }
  x <- gene_card_cache[[key]]
  if (!"ensembl_gene_id" %in% names(x)) return(NULL)
  x <- x[toupper(ensembl_gene_id) == toupper(gene_id)]
  col <- function(n, default = NA) if (n %in% names(x)) x[[n]] else rep(default, nrow(x))
  psites <- rowSums(cbind(as.numeric(col("F1")), as.numeric(col("F2")), as.numeric(col("F3"))), na.rm = TRUE)
  out <- data.table::data.table(ID = as.character(col("ID")), class = translon_class_label(as.character(col("type"))),
    length_aa = as.integer(col("length")) %/% 3L - 1L, orf_score = as.numeric(col("ORFScores")),
    in_frame = ifelse(psites > 0, as.numeric(col("F1")) / psites, NA_real_), psites = psites,
    coordinates = as.character(col("coordinates")), tx = as.character(col("ensembl_tx_name")))
  out[order(-orf_score, ID)]
}

#' Orthologs of a gene from the collection's ortholog table
#' @param orthologs ortholog_read_table() output or NULL
#' @param organism organism of the gene
#' @param ids gene id and symbol
#' @return data.table(organism, gene) or NULL
#' @keywords internal
gene_card_orthologs <- function(orthologs, organism, ids) {
  if (is.null(orthologs) || !nrow(orthologs)) return(NULL)
  hits <- orthologs[organism_a == ortholog_norm_organism(organism) & gene_a %in% toupper(ids)]
  if (!nrow(hits)) return(NULL)
  out <- hits[, .(gene = paste(utils::head(unique(gene_b), 3L), collapse = ", ")), by = .(organism = translon_organism_name(organism_b))]
  out[order(organism)]
}

#' Format a CPM value for text
#' @keywords internal
gene_card_format_cpm <- function(x) {
  ifelse(is.na(x), "NA", ifelse(x >= 100, format(round(x), big.mark = ",", trim = TRUE),
                                ifelse(x >= 10, sprintf("%.0f", x), ifelse(x >= 1, sprintf("%.1f", x), sprintf("%.2f", x)))))
}
