
#' Load a ORFik collection table
#' @param path the path to megafst index file
#' @param grl a GRangesList, default attr(path, "range"),
#' for new fst format, which range to get.
#' @param columns character vector of columns to read from the collection file.
#' @return a data.table in wide format
#' @importFrom fst read_fst
load_collection <- function(path, grl = attr(path, "range"), columns = NULL) {
  stopifnot(length(path) == 1 & is.character(path))
  context <- rc_access_context()
  if (!is.null(context)) {
    rc_access_path(path, context$collection_roots, context)
    if (!is.null(columns) && any(!columns %in% context$runs)) stop("Library access denied.")
    if (basename(path) == "coverage_index.fst") {
      index <- fst::read_fst(path, as.data.table = TRUE)
      page <- file.path(dirname(path), basename(index$file_forward[1]))
      rc_access_path(page, context$collection_roots, context)
      available <- fst::metadata_fst(page)$columnNames
      columns <- intersect(if (is.null(columns)) context$runs else columns, available)
      if (!length(columns)) stop("Collection has no authorized libraries.")
    }
  }

  subset_defined <- !is.null(grl)
  index_provided <- basename(path) == "coverage_index.fst"
  if (index_provided) {
    if (!subset_defined) stop("When path is index, grl must be a defined GRangesList")
    # Hotfix (pre-v2 line): the collection experiment can list libraries that the megafst (built earlier) lacks.
    # Read only the libraries present in the megafst pages instead of failing on missing columns.
    if (!is.null(columns)) {
      first_page <- fst::read_fst(path, columns = "file_forward", from = 1, to = 1)$file_forward
      available <- fst::metadata_fst(file.path(dirname(path), basename(first_page)))$columnNames
      missing_cols <- setdiff(columns, available)
      if (length(missing_cols) > 0) {
        message("Collection: ", length(missing_cols), " requested libraries are not in the megafst and are skipped (e.g. ",
                paste(head(missing_cols, 3), collapse = ", "), ")")
        columns <- intersect(columns, available)
        if (!length(columns)) stop("None of the selected libraries are in this collection's megafst")
      }
    }
    avoid_lapply_speedup <- length(columns) > 3000 & widthPerGroup(grl) < 4e4
    if (avoid_lapply_speedup) {
      table <- coverageByTranscriptFST(grl, path, NULL)[[1]][, ..columns]
    } else table <- coverageByTranscriptFST(grl, path, columns)[[1]]
  } else table <- fst::read_fst(path, as.data.table = TRUE)
  if ("position" %in% colnames(table)) warning("Old megafst format not supported downstream anymore!")

  return(rc_access_collection_columns(table, context))
}

collection_user_attributes <- function(x) {
  attrs <- attributes(x)
  attrs[setdiff(
    names(attrs),
    c("names", "row.names", "class", ".internal.selfref", "sorted", "index", "dim", "dimnames")
  )]
}

set_collection_user_attributes <- function(x, attrs) {
  if (length(attrs) == 0) return(x)
  for (nm in names(attrs)) {
    setattr(x, nm, attrs[[nm]])
  }
  x
}

subset_collection_columns <- function(table, columns) {
  attrs <- collection_user_attributes(table)
  out <- if (is.matrix(table)) {
    table[, columns, drop = FALSE]
  } else {
    table[, ..columns]
  }
  set_collection_user_attributes(out, attrs)
}

collection_valid_library_names <- function(valid_libs) {
  if (is.null(valid_libs)) return(character())
  if (is.logical(valid_libs)) {
    if (is.null(names(valid_libs))) return(character())
    return(names(valid_libs)[valid_libs])
  }
  as.character(valid_libs)
}

#' Normalize collection table
#'
#' @param table a data.table in long format
#' @param normalization a character string, which mode, for options see RiboCrypt:::normalizations
#' @param lib_sizes named integer vector, default NULL. If given will do a pre tpm normalization
#' for full library sizes
#' @param kmer integer, default 1L (off), if > 1 will smooth out signal with sliding window size kmer.
#' @param add_logscore logical, default TRUE, adds a log(score + 1) to table
#' @param split_by_frame logical, default FALSE
#'  For kmer sliding window, should it split by frame
#' @return a data.table of normalized results
normalize_collection <- function(table, normalization, lib_sizes = NULL,
                                 kmer = 1L, add_logscore = TRUE,
                                 split_by_frame = FALSE, frame_phase = NULL) {
  mat <- if (is.matrix(table)) table else as.matrix(table)
  setattr(table, "summary_cov", summary_track(mat))
  if (is.character(lib_sizes)) lib_sizes <- readRDS(lib_sizes)
  setattr(table, "lib_sizes", lib_sizes)
  # A frame-aware bin emits three phase columns per codon window. Its spacing
  # is the window's codon count, not the original nucleotide bin width.
  effective_ratio <- if (isTRUE(split_by_frame)) {
    if (kmer > 1L && nrow(mat) > kmer) ceiling(kmer / 3) else 1L
  } else kmer
  setattr(table, "ratio", effective_ratio)
  setattr(table, "split_by_frame", isTRUE(split_by_frame))
  if (isTRUE(split_by_frame) && !is.null(frame_phase) && length(frame_phase) == nrow(mat) && all(frame_phase %in% 0:2)) {
    setattr(table, "frame_reference", "CDS")
  } else frame_phase <- NULL
  # Binned window
  if (kmer > 1) mat <- multiSampleBinRows(mat, kmer, split_by_frame, frame_phase)
  if (!is.null(frame_phase)) {
    if (kmer > 1L && length(frame_phase) > kmer) {
      setattr(table, "frame_cell_present", attr(mat, "frame_cell_present"))
      frame_phase <- (seq_len(nrow(mat)) - 1L) %% 3L
    }
    setattr(table, "frame_phase", frame_phase)
  }
  attrs <- collection_user_attributes(table)

  # Transcript normalization mode
  norm_opts <- normalizations("metabrowser")
  if (normalization == "transcriptNormalized") {
    cs <- colSums(mat)
    mat <- sweep(mat, 2L, cs, "/")
    mat <- mat * as.integer(1e6)
  } else if (normalization == "maxNormalized") {
    cs <- matrixStats::colMaxs(mat)
    mat <- sweep(mat, 2L, cs, "/")
  } else if (normalization == "zscore") {
    mat <- scale(mat, center = TRUE, scale = TRUE)
  } else if (normalization == "tpm") {
    valid_libs <- if (!is.null(attrs$valid_libs)) attrs$valid_libs else colnames(mat)
    mat <- tpm_calc_megabrowser(mat, valid_libs, lib_sizes)
  } else stop("Invalid normalization for collection!")
  mat[is.na(mat)] <- 0L

  if (add_logscore) mat <- log(mat + 1L)
  set_collection_user_attributes(mat, attrs)
}

summary_track <- function(mat) {
  summary_profile <- data.table(count = rowSums(mat))
  summary_profile[, `:=`(position = seq.int(.N)) ]
  summary_profile[, `:=`(frame = factor((position-1) %% 3)) ]
  return(summary_profile)
}

tpm_calc_megabrowser <- function(mat, valid_libs = colnames(mat), lib_sizes) {
  if (!is.null(lib_sizes)) {
    overflowed <- FALSE
    mat_scaled <- withCallingHandlers(
      {
        ((mat * 1000L) / lib_sizes[valid_libs]) * as.integer(1e6)
      },
      warning = function(w) {
        if (grepl("integer overflow", conditionMessage(w), fixed = TRUE)) {
          overflowed <<- TRUE
          invokeRestart("muffleWarning")
        }
      }
    )
    if (overflowed) {
      mat_scaled <- ((mat * 1000) / as.numeric(lib_sizes[valid_libs])) * 1e6
    }
    mat <- mat_scaled
  }
  return(mat)
}

match_collection_to_exp <- function(metadata, df) {
  matchings <- chmatch(runIDs(df), metadata$Run)
  matchings <- matchings[!is.na(matchings)]
  if (length(matchings) != nrow(df))
    stop("Metadata does not contain information on all collection samples!")
  return(matchings)
}

match_metadata_to_table <- function(metadata, table) {
  matchings <- chmatch(colnames(table), metadata$Run)
  matchings <- matchings[!is.na(matchings)]
  if (length(matchings) != ncol(table))
    stop("Metadata does not contain information on all megafst samples!")
  return(matchings)
}

filter_collection_on_count <- function(table, min_count) {
  if (min_count > 0) {
    libs_counts_total <- colSums(table)
    valid_libs <- libs_counts_total >= min_count
    if (sum(valid_libs) == 0)
      stop("Count filter too strict, no libraries with that much reads for this transcript!")

    filt_libs <- names(libs_counts_total[valid_libs])
    table <- subset_collection_columns(table, filt_libs)

    setattr(table, "valid_libs", valid_libs)
  } else {
    x <- rep(TRUE, ncol(table))
    names(x) <- colnames(table)
    setattr(table, "valid_libs", x)
  }

  return(table)
}

compute_collection_table_grouping <- function(metadata, df, metadata_field, table,
                                              ratio_interval, group_on_tx_tpm,
                                              decreasing_order = FALSE,
                                              enrichment_term) {
  matchings <- match_metadata_to_table(metadata, table)
  valid_libs <- attr(table, "valid_libs")
  metadata_field <- c(metadata_field, "Run")
  other_columns <- all_metadata_fields <- metadata[matchings, ..metadata_field]
  order_on_ratios <- !is.null(ratio_interval)
  order_on_other_tx_tpm <- !is.null(group_on_tx_tpm)
  enrichment_term_char <- colnames(all_metadata_fields)[1]
  if (order_on_ratios) {
    tpm <- subset_fst_interval_sum(ratio_interval[seq(2)], table)
    is_ratio <- length(ratio_interval) == 4
    if (is_ratio) {
      tpm2 <- subset_fst_interval_sum(ratio_interval[seq(3,4)], table)
      tpm <- (tpm + 1) / (tpm2 + 1) # Pseudo ratio
    }
    ordering_vector <- tpm
  } else if (order_on_other_tx_tpm) {
    isoform <- group_on_tx_tpm
    table_path_other <- collection_path_from_exp(df, isoform)
    valid_lib_names <- collection_valid_library_names(valid_libs)
    table_other <- load_collection(table_path_other)
    if (length(valid_lib_names) > 0) {
      table_other <- subset_collection_columns(table_other, valid_lib_names)
    }
    setattr(table_other, "valid_libs", valid_libs)
    table_other <- normalize_collection(table_other, "tpm", attr(table, "lib_sizes"), 1)
    ordering_vector <- colSums(table_other)
  } else { # Else order on metadata enrichment_term column
    if (!enrichment_term %in% colnames(all_metadata_fields))
      enrichment_term <- enrichment_term_char
    ordering_vector <- all_metadata_fields[, ..enrichment_term][[1]]
    names(ordering_vector) <- all_metadata_fields$Run
    other_columns <- all_metadata_fields[, .SD, .SDcols = !enrichment_term]
    enrichment_term_char <- enrichment_term
  }
  names(ordering_vector) <- all_metadata_fields$Run
  sample_ordering <- order(ordering_vector, decreasing = decreasing_order)
  ordering_vector <- ordering_vector[sample_ordering]
  attr(ordering_vector, "meta_order") <- sample_ordering
  attr(ordering_vector, "other_columns") <- other_columns[sample_ordering, ]
  attr(ordering_vector, "xlab") <- enrichment_term_char
  attr(ordering_vector, "runIDs") <- metadata[matchings, .(Run, BioProject)][sample_ordering,]
  return(ordering_vector)
}

clustering_megabrowser <- function(table, clusters = 1) {
  km <- kmeans(t(if (is.matrix(table)) table else as.matrix(table)), centers = clusters)
  row_clusters <- split(seq_along(km$cluster), km$cluster)
  setattr(table, "km", km)
  setattr(table, "row_order_list", row_clusters)
  setattr(table, "clusters", length(row_clusters))
  return(table)
}

#' Cast a collection table to wide format
#' @param table a data.table in long format
#' @param value.var which column to use as scores, default "logscore"
#' @return a table in wide format
collection_to_wide <- function(table, value.var = "logscore") {
  # Remove columns not to be casted to wide format
  # table[, score_tpm := NULL]
  # table[, score := NULL]
  # table[, count := NULL]
  # To wide format
  dtable <- dcast(table, position ~ library, value.var = value.var)
  dtable[, position := NULL]
  return(dtable)
}

#' Get collection table normalized in wide format
#'
#' @inheritParams load_collection
#' @inheritParams normalize_collection
#' @inheritParams collection_to_wide
#' @param df the ORFik experiment to load the precomputed collection from.
#'  It must also have defined runIDs() for all samples.
#' @param metadata a data.table of metadata, must contain the Run column to
#' select libraries.
#' @param metadata_field the column name in metadata, to select to group on.
#' @param as_list logical, default FALSE. Return as list of size 2,
#' count data.table and metadata data.table Set to TRUE if you need metadata
#' subset (needed if you subset the table, to get correct matching)
#' @param subset numeric vector, positional interval to subset, must be <= size of
#' whole region.
#' @param group_on_tx_tpm numeric vector, default NULL.
#' tpm values per libraries. Either for that gene or some other gene.
#' @param min_count integer, default 0. Minimum counts of coverage over transcript
#' to be included.
#' @param format character, default "wide", alternative "long". The format of
#' the table output.
#' @param ratio_interval numeric vector of size 2 or 4, default NULL.
#' If 2, means you should
#' sort libraries on coverage in that region. If 4, means to sort on ratio
#' of that region in this gene vs the other region in another gene.
#' @param decreasing_order logical, default FALSE. Sort you ordering vector from lowest (default).
#' If TRUE, sort from highest downwards.
#' @param enrichment_term character, metadata column used when ordering by
#' metadata rather than signal.
#' @param clusters integer, default 1. Number of k-means clusters for sample
#' ordering metadata stored on the returned table.
#' @return a data.table in long or wide (default) format, if as list, it is a
#' list of size 2 (see argument as_list)
compute_collection_table <- function(path, lib_sizes, df,
                                     metadata_field, normalization,
                                     kmer, metadata, min_count = 0, format = "wide",
                                     value.var = "logscore", as_list = FALSE,
                                     subset = NULL, group_on_tx_tpm = NULL,
                                     split_by_frame = FALSE,
                                     frame_phase = NULL,
                                     ratio_interval = NULL,
                                     decreasing_order = FALSE,
                                     enrichment_term = metadata_field[1],
                                     clusters = 1) {

  table <- as.matrix(load_collection(path))
  intersect <- intersect(colnames(table), runIDs(df))
  # Hotfix (pre-v2 line): the megafst can hold libraries that were later removed from the done-samples metadata
  # (collection not yet rebuilt). Use the libraries present in the metadata too instead of stopping.
  if (!is.null(metadata) && "Run" %in% colnames(metadata)) {
    dropped <- setdiff(intersect, as.character(metadata$Run))
    if (length(dropped) > 0) {
      message("Megabrowser: ", length(dropped), " collection libraries are not in the metadata and are skipped (e.g. ",
              paste(head(dropped, 3), collapse = ", "), ")")
      intersect <- setdiff(intersect, dropped)
    }
  }
  if (length(intersect) == 0) stop("Malformed experiment to megafst format intersect, no matching runs!")
  table <- subset_collection_columns(table, intersect)
  if (!all(runIDs(df) %in% intersect)) df <- df[runIDs(df) %in% intersect,]


  if (!is.null(subset)) {
    table <- subset_fst_by_interval(table, subset)
  }
  table <- filter_collection_on_count(table, min_count)
  # Normalize
  table <- normalize_collection(table, normalization, lib_sizes, kmer, TRUE,
                                split_by_frame, frame_phase)
  ## # Sort table by metadata column selected
  # Match metadata table and collection runIDs
  meta_sub <- compute_collection_table_grouping(metadata, df, metadata_field, table,
                                                ratio_interval, group_on_tx_tpm,
                                                decreasing_order, enrichment_term)
  # Update order of libraries to follow grouping created
  table <- subset_collection_columns(table, attr(meta_sub, "meta_order"))
  table <- clustering_megabrowser(table, clusters)


  if (as_list) return(list(table = table, metadata_field = meta_sub))
  return(table)
}

subset_fst_by_region <- function(df_all, table, id,
                                 gene_mrna = loadRegion(df_all, names.keep = id),
                                 subset = loadRegion(df_all,part = "cds", names.keep = id),
                                 flank_cutoff = 0) {
  stopifnot(is(table, "data.table"))


  subset_pos <- subset_coordinates_grl_to_ir(gene_mrna, subset, flank_cutoff)
  is_long_format <- all(c("library", "position") %in% colnames(table))
  if (is_long_format) {
    return(table[position %in% subset_pos,])
  }
  return(table[subset_pos,])
}

subset_fst_interval_sum <- function(ratio_interval, table) {
  stopifnot(is.numeric(ratio_interval) && length(ratio_interval) == 2)
  stopifnot(all(is.finite(ratio_interval)))

  if (ratio_interval[1] > ratio_interval[2]) stop("Ratio interval must start on >= 1")
  if (ratio_interval[1] < 1) stop("Ratio interval must start on >= 1")
  table_pos_ratio <- attr(table, "ratio")
  if (!is.null(table_pos_ratio) && table_pos_ratio > 1) {
    coordinates <- if (isTRUE(attr(table, "split_by_frame"))) {
      (seq_len(nrow(table)) - 1L) * table_pos_ratio + 1L
    } else seq.int(1, nrow(table), by = table_pos_ratio)
    ratio_interval[1] <- tail(which(coordinates <= ratio_interval[1]), 1)
    ratio_interval[2] <- tail(which(coordinates <= ratio_interval[2]), 1)
  }
  if (ratio_interval[2] > max(nrow(table))) stop("Ratio interval must end on <= max position (i.e. nrow)")

  return(colSums(table[seq.int(ratio_interval[1], ratio_interval[2]), , drop = FALSE]))
}


subset_fst_coord_by_region <- function(df, id, region_type) {
  extend <- 650 # For yeast
  region <- NULL
  subset <-
    if (region_type != "mrna") {
      if (organism(df) == "Saccharomyces cerevisiae") {
        region2 <- loadRegion(df, part = "cds", names.keep = id)
        gene_mrna <- extendTrailers(extendLeaders(region2, extend), extend)
      } else gene_mrna <- loadRegion(df, part = "mrna", names.keep = id)

      if (region_type == "leader+cds") {
        if (organism(df) == "Saccharomyces cerevisiae") {
          region <- extendLeaders(GRangesList(startSites(region2, TRUE, FALSE, FALSE)), extend)
        } else {
          region2 <- loadRegion(df, part = "cds", names.keep = id)
          region <- loadRegion(df, part = "leaders", names.keep = id)
        }

        region <- unlistGrl(c(region, region2))
        region <- GRangesList(region)
        names(region) <- id
      } else {
        if (organism(df) == "Saccharomyces cerevisiae" & region_type != "cds") {
          if (region_type == "leader") {
            region <- extendLeaders(GRangesList(startSites(region2, TRUE, FALSE, FALSE)), extend)
          } else if (region_type == "trailer") {
            region <- extendTrailers(GRangesList(stopSites(region2, TRUE, FALSE, FALSE)), extend)
          }
        } else region <- loadRegion(df, part = region_type, names.keep = id)
      }
    }
  if (!is.null(region)) {
    subset <- subset_coordinates_grl_to_ir(df, id = id, gene_mrna = gene_mrna,
                                           subset = region)
    attr(subset, "region") <- region
    attr(subset, "full_region") <- region

  }
  return(subset)
}

subset_tx_by_region <- function(df, id, region_type,
                                cds_annotation = loadRegion(df, part = "cds"),
                                tx_annotation = loadRegion(df)) {
  extend <- 650 # For yeast
  region <- region2 <- NULL

  if (organism(df) == "Saccharomyces cerevisiae") {
    region <- region2 <- cds_annotation
    gene_mrna <- extendTrailers(extendLeaders(region2, extend), extend)
  } else region <- gene_mrna <- tx_annotation


  region <- region2 <- region[id]
  gene_mrna <- gene_mrna[id]

  is_mrna <- id %in% names(cds_annotation)
  subset <-
    if (region_type != "mrna" && is_mrna) {
      if (region_type == "leader+cds") {
        if (organism(df) == "Saccharomyces cerevisiae") {
          region <- extendLeaders(GRangesList(startSites(region2, TRUE, FALSE, FALSE)), extend)
        } else {
          region2 <- cds_annotation[id]
          region <- loadRegion(df, part = "leaders", names.keep = id)
        }

        region <- reduce(unlistGrl(c(region, region2)))
        region <- sortPerGroup(GRangesList(region), quick.rev = TRUE)
        names(region) <- id
      } else {
        if (organism(df) == "Saccharomyces cerevisiae" & region_type != "cds") {
          if (region_type == "leader") {
            region <- extendLeaders(GRangesList(startSites(region2, TRUE, FALSE, FALSE)), extend)
          } else if (region_type == "trailer") {
            region <- extendTrailers(GRangesList(stopSites(region2, TRUE, FALSE, FALSE)), extend)
          }
        } else region <- loadRegion(df, part = region_type, names.keep = id)
      }
    }
  return(list(region = region, gene_mrna = gene_mrna, cds_annotation = cds_annotation))
}


subset_coordinates_grl_to_ir <- function(df, id,
                                         gene_mrna = loadRegion(df, names.keep = id),
                                         subset = loadRegion(df,part = "cds", names.keep = id),
                                         flank_cutoff = 0) {
  stopifnot(flank_cutoff >= 0)
  stopifnot(length(subset) == 1)
  stopifnot(length(gene_mrna) == 1)

  subset_txcoord <- pmapToTranscriptF(subset, gene_mrna)
  subset_pos <- seq(as.integer(start(subset_txcoord)) + flank_cutoff, as.integer(end(subset_txcoord)) - flank_cutoff)
  return(subset_pos)
}

subset_fst_by_interval <- function(table, subset) {
  stopifnot(is.numeric(subset) && length(subset) > 0)
  stopifnot(is(table, "data.frame") | is(table, "matrix"))

  is_long_format <- all(c("library", "position") %in% colnames(table))
  if (is_long_format) {
    return(table[position %in% subset,])
  }
  return(table[subset,])
}

#' Get collection directory
#' @param df ORFik experiment
#' @param must_exists logical, stop if dir does not exists
#' @param new_format logical, TRUE is new or old fst format (FALSE)
#' @return file.path(resFolder(df), "collection_tables")
#' @export
#' @examples
#' df <- ORFik.template.experiment()
#' collection_dir_from_exp(df)
#'
collection_dir_from_exp <- function(df, must_exists = FALSE, new_format = TRUE) {
  table_dir <- file.path(resFolder(df), "collection_tables")
  if (new_format) table_dir <- paste0(table_dir, "_indexed")

  if (must_exists & !dir.exists(table_dir))
    stop("There is no collection fst tables directory for this organism,",
         " see vignette for more information on how to make these.")
  return(table_dir)
}

#' Get collection path
#'
#' For directory and id, must be fst format file
#' @inheritParams collection_dir_from_exp
#' @param id character, transcript ids
#' @param gene_name_list a data.table, default NULL, with gene ids
#' @param collection_dir = collection_dir_from_exp(df, must_exists)
#' @param grl_all a GRangesList for new format, what genomic range to get.
#' @return file.path(resFolder(df), "collection_tables")
#' @export
#' @examples
#' df <- ORFik.template.experiment()
#' tx_id <- "ENST0000012312"
#' collection_path_from_exp(df, id = tx_id, must_exists = FALSE)
collection_path_from_exp <- function(df, id, gene_name_list = NULL,
                                     must_exists = TRUE,
                                     collection_dir = collection_dir_from_exp(df, must_exists),
                                     grl_all = loadRegion(df)) {
  index <- file.path(collection_dir, "coverage_index.fst")
  new_format_exists <- file.exists(index)
  if (new_format_exists) {
    table_path <- index
    names(table_path) <- "index"
    attr(table_path, "range") <- grl_all[id]
  } else {
    table_path <- file.path(collection_dir, paste0(id, ".fst"))
    names(table_path) <- "old_format"
    if (must_exists && !file.exists(table_path)) {
      all_ids_print <- "None"
      if (!is.null(gene_name_list)) {
        all_ids <- gene_name_list[label == gene_name_list[value == id,]$label,]$value
        all_ids_paths <- file.path(collection_dir, paste0(all_ids, ".fst"))
        all_ids <- all_ids[file.exists(all_ids_paths)]
        if (length(all_ids) > 0) {
          all_ids_print <- paste(all_ids, collapse = ", ")
        }
      }
      stop("Gene isoform has no precomputed table, existing isoforms: ", all_ids_print)
    }
  }

  return(table_path)
}
