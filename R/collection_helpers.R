
#' Load a ORFik collection table
#' @param path the path to megafst index file
#' @param grl a GRangesList, default attr(path, "range"),
#' for new fst format, which range to get.
#' @param columns character vector of columns to read from the collection file.
#' @param copy logical, default TRUE: return a copy of a cached read (FALSE only for callers that never
#'  change the table by reference, e.g. as.matrix() right away)
#' @return a data.table in wide format
#' @importFrom fst read_fst
load_collection <- function(path, grl = attr(path, "range"), columns = NULL, copy = TRUE) {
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

  # Public sessions share the read (speed_collection_cache.R): the same locus and libraries are read once per
  # process; authenticated sessions always read with their own column checks.
  table <- if (is.null(context)) collection_read_cached(path, grl, columns, copy = copy) else load_collection_read(path, grl, columns)
  if ("position" %in% colnames(table)) warning("Old megafst format not supported downstream anymore!")

  return(rc_access_collection_columns(table, context))
}

#' Read collection coverage from disk (the uncached part of load_collection())
#' @inheritParams load_collection
#' @return data.table positions x libraries
#' @keywords internal
load_collection_read <- function(path, grl = attr(path, "range"), columns = NULL) {
  subset_defined <- !is.null(grl)
  index_provided <- basename(path) == "coverage_index.fst"
  if (index_provided) {
    if (!subset_defined) stop("When path is index, grl must be a defined GRangesList")
    avoid_lapply_speedup <- length(columns) > 3000 & widthPerGroup(grl) < 4e4
    if (avoid_lapply_speedup) {
      table <- coverageByTranscriptFST(grl, path, NULL)[[1]]
      # The full read is a fresh table: subset (a full copy) only when the requested columns differ.
      if (!identical(as.character(columns), names(table))) table <- table[, ..columns]
    } else table <- coverageByTranscriptFST(grl, path, columns)[[1]]
  } else table <- fst::read_fst(path, as.data.table = TRUE)
  table
}

#' Load the collection coverage of several ranges at once (meta-loci aggregation)
#'
#' Same access checks as load_collection(); one table per range (positions x libraries).
#' @param path character, coverage_index.fst of an indexed collection
#' @param grl GRangesList of ranges
#' @param columns character, Run columns
#' @return list of data.tables, one per range of grl
#' @keywords internal
load_collection_ranges <- function(path, grl, columns) {
  stopifnot(length(path) == 1, basename(path) == "coverage_index.fst", length(columns) > 0)
  context <- rc_access_context()
  if (!is.null(context)) {
    rc_access_path(path, context$collection_roots, context)
    if (any(!columns %in% context$runs)) stop("Library access denied.")
  }
  lapply(coverageByTranscriptFST(grl, path, columns), rc_access_collection_columns, context = context)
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

#' Megabrowser normalisation modes
#'
#' Values are the internal mode names, names are the labels shown in the app. Every mode works
#' per library (matrix column). See TPM_REVIEW.md (2026-12-01) for the definitions.
#' @return named character
#' @keywords internal
megabrowser_normalizations <- function() {
  c("Max per library" = "max", "Share of displayed region" = "region_share",
    "CPM by library size" = "cpm", "Z-score per library" = "zscore", "Raw counts" = "none")
}

#' Old megabrowser normalisation values (scripts, bookmarks, cached controllers) -> current values
#' @keywords internal
megabrowser_normalization_aliases <- function() {
  c(maxNormalized = "max", transcriptNormalized = "region_share", tpm = "cpm")
}

#' Resolve a megabrowser normalisation value, accepting the old names
#' @param x character, a current or old mode name; NULL / "" gives the default "max"
#' @return character, one of megabrowser_normalizations()
#' @keywords internal
megabrowser_normalization_value <- function(x) {
  if (is.null(x) || !length(x) || is.na(x[1]) || !nzchar(x[1])) return("max")
  x <- as.character(x[1])
  aliases <- megabrowser_normalization_aliases()
  if (x %in% names(aliases)) x <- aliases[[x]]
  if (!x %in% megabrowser_normalizations()) stop("Invalid normalization for collection: ", x)
  x
}

#' Normalize collection table
#'
#' @param table a positions x libraries matrix (or data.table), columns named by Run
#' @param normalization a character string, one of megabrowser_normalizations() or an old alias
#' (maxNormalized, transcriptNormalized, tpm)
#' @param lib_sizes numeric vector named by Run (see collection_lib_sizes()), or a path to such
#' an rds file; only used (and required) by "cpm"
#' @param kmer integer, default 1L (off), if > 1 will smooth out signal with sliding window size kmer.
#' @param add_logscore logical, default TRUE except for "zscore": display transform log(x + 1)
#' @param split_by_frame logical, default FALSE
#'  For kmer sliding window, should it split by frame
#' @param frame_phase integer vector of CDS phases per position, or NULL
#' @return a matrix of normalized values, attribute "normalization" holds the resolved mode
normalize_collection <- function(table, normalization, lib_sizes = NULL,
                                 kmer = 1L, add_logscore = NULL,
                                 split_by_frame = FALSE, frame_phase = NULL,
                                 order = NULL) {
  normalization <- megabrowser_normalization_value(normalization)
  if (is.null(add_logscore)) add_logscore <- normalization != "zscore"
  # collection_count_matrix() hands over a table that is already binned (blockwise from the read):
  # its full-resolution row count and position sums come with it
  pre <- attr(table, "rc_prebinned")
  if (!is.null(pre)) setattr(table, "rc_prebinned", NULL)
  mat <- if (is.matrix(table)) table else as.matrix(table)
  n_positions <- if (is.null(pre)) nrow(mat) else pre$n_positions
  setattr(table, "summary_cov", summary_track(if (is.null(pre)) mat else pre$row_sums))
  if (is.character(lib_sizes)) lib_sizes <- readRDS(lib_sizes)
  setattr(table, "lib_sizes", lib_sizes)
  # A frame-aware bin emits three phase columns per codon window. Its spacing
  # is the window's codon count, not the original nucleotide bin width.
  effective_ratio <- if (isTRUE(split_by_frame)) {
    if (kmer > 1L && n_positions > kmer) ceiling(kmer / 3) else 1L
  } else kmer
  setattr(table, "ratio", effective_ratio)
  setattr(table, "split_by_frame", isTRUE(split_by_frame))
  if (isTRUE(split_by_frame) && !is.null(frame_phase) && length(frame_phase) == n_positions && all(frame_phase %in% 0:2)) {
    setattr(table, "frame_reference", "CDS")
  } else frame_phase <- NULL
  # Binned window
  if (kmer > 1 && is.null(pre)) mat <- multiSampleBinRows(mat, kmer, split_by_frame, frame_phase)
  if (!is.null(frame_phase)) {
    if (kmer > 1L && length(frame_phase) > kmer) {
      setattr(table, "frame_cell_present", attr(mat, "frame_cell_present"))
      frame_phase <- (seq_len(nrow(mat)) - 1L) %% 3L
    }
    setattr(table, "frame_phase", frame_phase)
  }
  setattr(table, "normalization", normalization)
  attrs <- collection_user_attributes(table)

  # One output matrix, filled column by column (libraries in 'order' when given): no sweep() /
  # scale() intermediates, no is.na() mask or log(mat + 1) copies of the whole matrix.
  mat <- collection_scale_columns(mat, normalization, lib_sizes, add_logscore, order)
  set_collection_user_attributes(mat, attrs)
}

#' Normalise the columns of a positions x libraries count matrix into a new matrix
#'
#' Same values as sweep() / scale() over the whole matrix followed by `mat[is.na(mat)] <- 0` and
#' `log(mat + 1)` (per element: x / s, (x - centre) / sd, NA -> 0, log(x + 1)), computed one column
#' at a time into a single preallocated result.
#' @param mat count matrix (integer or double)
#' @param normalization a resolved mode (megabrowser_normalization_value())
#' @param lib_sizes numeric named by Run (cpm only)
#' @param add_logscore logical
#' @param order integer column order of the result, or NULL (columns as in mat)
#' @return matrix with dim and dimnames only (columns in 'order')
#' @keywords internal
collection_scale_columns <- function(mat, normalization, lib_sizes = NULL, add_logscore = TRUE, order = NULL) {
  divisor <- switch(normalization,
    region_share = colSums(mat) / 1e6,
    max = matrixStats::colMaxs(mat),
    zscore = NULL,
    cpm = collection_cpm_divisor(mat, lib_sizes),
    none = NULL)
  if (normalization == "zscore") center <- colMeans(mat, na.rm = TRUE)
  if (is.null(order)) order <- seq_len(ncol(mat))
  dn <- dimnames(mat)
  if (!is.null(dn)) dn[2L] <- list(dn[[2L]][order])
  # Raw counts without the log keep their storage type (as before); every other mode gives doubles
  type <- if (normalization == "none" && !add_logscore) typeof(mat) else "double"
  out <- matrix(vector(type, nrow(mat) * length(order)), nrow(mat), length(order), dimnames = dn)
  zero <- if (type == "double") 0 else 0L
  for (j in seq_along(order)) {
    i <- order[j]
    x <- mat[, i]
    if (!is.null(divisor)) {
      x <- x / divisor[i]
    } else if (normalization == "zscore") {
      x <- x - center[i]
      v <- x[!is.na(x)]
      x <- x / sqrt(sum(v^2) / max(1, length(v) - 1L))
    }
    # 0 / 0 (empty library, constant z-score profile) -> 0
    if (anyNA(x)) x[is.na(x)] <- zero
    if (add_logscore) x <- log(x + 1L)
    out[, j] <- x
  }
  out
}


summary_track <- function(mat) {
  # mat: positions x libraries matrix, or its row sums (collection_count_matrix())
  summary_profile <- data.table(count = if (is.null(dim(mat))) mat else rowSums(mat))
  summary_profile[, `:=`(position = seq.int(.N)) ]
  summary_profile[, `:=`(frame = factor((position-1) %% 3)) ]
  return(summary_profile)
}

#' Counts per million by library size, per library (matrix column)
#'
#' Each column is divided by its own library size, looked up by column name (Run). There is no
#' positional matching: a missing, NA or non-positive size stops with the Runs named.
#' Replaces tpm_calc_megabrowser(), which before 2026-12-01 recycled the size vector down the rows
#' (every position divided by a different library's size; TPM_REVIEW.md section 3).
#' @param mat positions x libraries count matrix with Run column names
#' @param lib_sizes numeric vector named by Run, unique names
#' @param scale numeric, default 1e6 (per million)
#' @return double matrix of the same shape
#' @keywords internal
collection_cpm <- function(mat, lib_sizes, scale = 1e6) {
  sweep(mat, 2L, collection_cpm_divisor(mat, lib_sizes, scale), "/")
}

#' @describeIn collection_cpm per-library divisor (library size / scale), same checks
#' @keywords internal
collection_cpm_divisor <- function(mat, lib_sizes, scale = 1e6) {
  runs <- colnames(mat)
  if (is.null(runs)) stop("CPM needs library (Run) column names on the count matrix")
  if (is.null(lib_sizes) || is.null(names(lib_sizes)))
    stop("CPM needs library sizes named by Run (none or unnamed sizes given)")
  dup <- unique(names(lib_sizes)[duplicated(names(lib_sizes))])
  if (length(dup)) stop("Library sizes are not keyed by Run (duplicated names: ",
                        paste(utils::head(dup, 5), collapse = ", "), ")")
  size <- as.numeric(lib_sizes[runs])
  bad <- runs[is.na(size) | size <= 0]
  if (length(bad)) stop("No positive library size for ", length(bad), " of ", length(runs),
                        " libraries: ", paste(utils::head(bad, 5), collapse = ", "),
                        if (length(bad) > 5) ", ...")
  size / scale
}

#' Library-size file of a collection, used for CPM
#'
#' Prefers the gene-level total `QC_STATS/libSizes_gene_mrna.rds` (one isoform per gene, all
#' mappers, Run-keyed; job rcv2-libsizes, LIBSIZES.md), then the isoform-summed
#' `QC_STATS/totalCounts_mrna.rds`, then `getOption("RiboCrypt.lib_sizes_file")`.
#' @param dff the collection ORFik experiment
#' @return a file path, or NULL when none exists
#' @keywords internal
collection_lib_sizes_file <- function(dff) {
  qc <- QCfolder(dff)
  candidates <- c(file.path(qc, c("libSizes_gene_mrna.rds", "totalCounts_mrna.rds")),
                  getOption("RiboCrypt.lib_sizes_file", character()))
  hit <- candidates[file.exists(candidates)]
  if (length(hit)) hit[1] else NULL
}

#' Read collection library sizes keyed by Run
#'
#' @param path a file from collection_lib_sizes_file() (rds of a numeric vector named by Run)
#' @param runs character, Runs of the collection; at least one must be among the names
#' @return numeric vector named by Run
#' @keywords internal
collection_lib_sizes <- function(path, runs = NULL) {
  if (is.null(path) || !file.exists(path))
    stop("No library-size file for this collection (QC_STATS/libSizes_gene_mrna.rds or totalCounts_mrna.rds); ",
         "CPM is unavailable until the collection is processed.")
  sizes <- readRDS(path)
  nms <- names(sizes)
  if (!is.numeric(sizes) || is.null(nms) || anyDuplicated(nms) ||
      (!is.null(runs) && !any(nms %in% runs)))
    stop("Library sizes in ", basename(path), " are not keyed by Run; regenerate them ",
         "(massiveNGSpipe collection step, see LIBSIZES.md). CPM is unavailable.")
  sizes
}

#' Expression of another gene per library, for "Sort by other gene"
#'
#' Gene total of raw counts per library divided by its library size, per million (CPM of the
#' gene; no log, no position-wise sum of logs as before 2026-12-01).
#' @param table_other positions x libraries raw count matrix of the other gene
#' @param lib_sizes numeric vector named by Run
#' @return named numeric, one value per library
#' @keywords internal
collection_other_gene_cpm <- function(table_other, lib_sizes) {
  mat <- as.matrix(table_other)
  colSums(collection_cpm(matrix(colSums(mat), nrow = 1L, dimnames = list(NULL, colnames(mat))), lib_sizes))[colnames(mat)]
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

#' Condition raised when no library reaches the heatmap's minimum read count (QA 2026-12-12 #04)
#'
#' A Shiny validation error (classes "validation" and "shiny.silent.error"): every output that depends on
#' the table shows the message instead of keeping its previous content, observers stop silently (no
#' session crash, no draw left hanging), and the arrival line catches the class "rc_min_count_empty" to
#' show the empty state with a way to lower the threshold. Outside Shiny it is an ordinary error.
#' @param min_count numeric, the threshold that left no library
#' @return a condition object
#' @keywords internal
megabrowser_min_count_empty_condition <- function(min_count) {
  structure(class = c("rc_min_count_empty", "validation", "shiny.silent.error", "error", "condition"),
            list(message = megabrowser_min_count_empty_text(min_count), call = NULL, min_count = min_count))
}

#' Downstream view of the megabrowser table: the conditions the arrival line reports itself (no
#' library left, invalid ratio interval) become a silent req() so the panels show nothing instead of
#' repeating the message (QA 2026-12-12 r3 #11). Other errors pass through unchanged.
#' @param expr expression giving the table
#' @keywords internal
megabrowser_quiet_failure <- function(expr) {
  tryCatch(expr, rc_min_count_empty = function(e) shiny::req(FALSE),
           rc_ratio_interval_invalid = function(e) shiny::req(FALSE))
}

#' @rdname megabrowser_min_count_empty_condition
#' @keywords internal
megabrowser_min_count_empty_text <- function(min_count) {
  sprintf("No libraries meet the %s-read threshold at this locus. Lower 'Minimum reads per library in the region' (Settings) and press Update plot.",
          format(min_count, big.mark = ",", scientific = FALSE, trim = TRUE))
}

#' Count matrix of the selected libraries straight from a collection read (one copy, blockwise binning)
#'
#' Same result as `filter_collection_on_count(subset_collection_columns(as.matrix(read), columns), min_count)`
#' followed by the binning of normalize_collection(), without the full-resolution intermediates: the
#' library totals are summed per column of the read, only the libraries that pass are copied, and with
#' kmer > 1 the copy is binned in blocks of libraries (a 100 kb locus never exists as a whole
#' positions x libraries matrix). Binning is per library (rowsum), so the blocks give the same numbers.
#' @param read data.table positions x libraries (load_collection(copy = FALSE); not modified)
#' @param columns character, libraries in table order
#' @inheritParams filter_collection_on_count
#' @inheritParams normalize_collection
#' @param block_cells numeric, most cells of one block
#' @return count matrix with attributes valid_libs and, when binned, rc_prebinned (list(n_positions,
#'  row_sums)) read by normalize_collection(); NULL when the read has NA counts (use the old path)
#' @keywords internal
collection_count_matrix <- function(read, columns, min_count, kmer = 1L, split_by_frame = FALSE,
                                    frame_phase = NULL, block_cells = 2e7) {
  cols <- unclass(read)[columns]   # shallow: the column vectors themselves, no copy
  if (!length(cols) || !all(vapply(cols, is.numeric, logical(1)))) return(NULL)
  if (any(vapply(cols, anyNA, logical(1)))) return(NULL)
  if (min_count > 0) {
    # sum(x, 0): double accumulation of the integer counts (no overflow), equal to colSums()
    valid_libs <- vapply(cols, function(x) sum(x, 0), numeric(1)) >= min_count
    if (sum(valid_libs) == 0) stop(megabrowser_min_count_empty_condition(min_count))
    keep <- columns[valid_libs]
  } else {
    valid_libs <- stats::setNames(rep(TRUE, length(columns)), columns)
    keep <- columns
  }
  n <- length(cols[[1L]])
  binned <- kmer > 1 && n > kmer
  if (isTRUE(split_by_frame) && !(!is.null(frame_phase) && length(frame_phase) == n && all(frame_phase %in% 0:2)))
    frame_phase <- NULL
  if (!binned) {
    table <- do.call(cbind, cols[keep])
  } else {
    per_block <- max(1L, as.integer(block_cells %/% max(1, n)))
    starts <- seq.int(1L, length(keep), by = per_block)
    row_sums <- numeric(n)
    table <- NULL
    for (s in starts) {
      idx <- seq.int(s, min(length(keep), s + per_block - 1L))
      block <- do.call(cbind, cols[keep[idx]])
      row_sums <- row_sums + rowSums(block)
      b <- multiSampleBinRows(block, kmer, split_by_frame, frame_phase)
      rm(block)
      if (is.null(table)) {
        table <- matrix(vector(typeof(b), nrow(b) * length(keep)), nrow(b), length(keep),
                        dimnames = list(rownames(b), keep))
        present <- attr(b, "frame_cell_present")
      }
      table[, idx] <- b
    }
    if (!is.null(present)) setattr(table, "frame_cell_present", present)
    setattr(table, "rc_prebinned", list(n_positions = n, row_sums = row_sums))
  }
  setattr(table, "valid_libs", valid_libs)
  table
}

filter_collection_on_count <- function(table, min_count) {
  if (min_count > 0) {
    libs_counts_total <- colSums(table)
    valid_libs <- libs_counts_total >= min_count
    if (sum(valid_libs) == 0) stop(megabrowser_min_count_empty_condition(min_count))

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
    ordering_vector <- collection_other_gene_cpm(table_other, attr(table, "lib_sizes"))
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

#' K-means row clusters of the megabrowser table (libraries = observations, positions = features)
#'
#' Euclidean k-means (Hartigan-Wong, one random start) on the normalised display matrix. The start
#' is seeded, so the same table gives the same clusters on every Plot, in every session and in share
#' links; the caller's random number stream is left untouched.
#' @param table positions x libraries matrix from normalize_collection()
#' @param clusters integer, number of clusters
#' @param seed integer, seed of the random start (option `RiboCrypt.megabrowser_kmeans_seed`, default 1)
#' @return table with attributes km, row_order_list, clusters
#' @keywords internal
clustering_megabrowser <- function(table, clusters = 1,
                                   seed = getOption("RiboCrypt.megabrowser_kmeans_seed", 1L)) {
  # k-means needs fewer centers than libraries (a small selection, or few libraries above the minimum count)
  n_libs <- ncol(table)
  clusters <- if (n_libs <= 2L) 1L else min(as.integer(clusters), n_libs - 1L)
  km <- if (clusters <= 1L) list(cluster = stats::setNames(rep(1L, n_libs), colnames(table))) else
    rc_with_seed(seed, kmeans(t(if (is.matrix(table)) table else as.matrix(table)), centers = clusters))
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
#' @param runs character, default NULL (all libraries of df). Libraries (Run ids) to read: only these
#' columns are read from the collection (a selection of 14 libraries reads 14 columns, not the whole
#' collection). Every normalisation works per library, so their values equal those of a full read.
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
                                     clusters = 1, runs = NULL) {
  columns <- NULL
  collection_runs <- runIDs(df)  # the parent collection: megafst membership is compared to it, not to a selection
  if (!is.null(runs)) {
    df <- df[runIDs(df) %in% as.character(runs), ]
    if (nrow(df) == 0) stop("None of the selected libraries are in this collection")
    columns <- runIDs(df)
  }
  # Soft collection rebuilds: the collection experiment, its megafst pages, the done-samples metadata and the
  # library sizes can briefly disagree. Use the libraries present in all of them and report the rest.
  if (identical(normalization, "cpm") && is.character(lib_sizes) && length(lib_sizes) == 1) lib_sizes <- readRDS(lib_sizes)
  usable <- collection_usable_runs(path, runIDs(df), metadata,
                                   if (identical(normalization, "cpm")) lib_sizes else NULL,
                                   collection_runs = collection_runs)
  mismatch <- attr(usable, "mismatch")
  if (length(usable) == 0) stop("No library is in the collection, its megafst and the metadata at the same time: ",
                                collection_mismatch_message(mismatch))
  if (length(usable) < nrow(df)) {
    df <- df[runIDs(df) %in% usable, ]
    columns <- runIDs(df)
  }
  # Long locus (> 1e8 cells, no interval subset): read, filtered and binned per column block, so the
  # full positions x libraries read never exists; same count matrix as collection_count_matrix()
  binned <- if (is.null(subset)) collection_read_binned(path, columns, runIDs(df), min_count, kmer,
                                                        split_by_frame, frame_phase) else NULL
  if (!is.null(binned)) {
    intersect <- binned$intersect
    if (!all(runIDs(df) %in% intersect)) df <- df[runIDs(df) %in% intersect,]
    table <- binned$table
    rm(binned)
  } else {
    read <- load_collection(path, columns = columns, copy = FALSE)  # the cached read itself: never changed below
    intersect <- intersect(colnames(read), runIDs(df))
    if (length(intersect) == 0) stop("Malformed experiment to megafst format intersect, no matching runs!")
    if (!all(runIDs(df) %in% intersect)) df <- df[runIDs(df) %in% intersect,]

    # One copy of the libraries that pass min_count (binned blockwise when kmer > 1), instead of
    # as.matrix() + column subset + count filter copies of the full-resolution matrix
    table <- if (is.null(subset) && is.data.frame(read))
      collection_count_matrix(read, intersect, min_count, kmer, split_by_frame, frame_phase)
    if (is.null(table)) {
      table <- subset_collection_columns(as.matrix(read), intersect)
      if (!is.null(subset)) {
        table <- subset_fst_by_interval(table, subset)
      }
      table <- filter_collection_on_count(table, min_count)
    }
    rm(read)
  }
  # The library order depends on the normalised values only when ordering by a region ratio: else it
  # is computed first and normalize_collection() writes the libraries in that order (no reorder copy)
  order_first <- is.null(ratio_interval)
  meta_sub <- order <- NULL
  if (order_first) {
    if (is.character(lib_sizes)) lib_sizes <- readRDS(lib_sizes)
    setattr(table, "lib_sizes", lib_sizes)  # "Sort by other gene" reads them (set again, same value, below)
    meta_sub <- compute_collection_table_grouping(metadata, df, metadata_field, table,
                                                  ratio_interval, group_on_tx_tpm,
                                                  decreasing_order, enrichment_term)
    order <- attr(meta_sub, "meta_order")
  }
  # Normalize
  table <- normalize_collection(table, normalization, lib_sizes, kmer,
                                split_by_frame = split_by_frame, frame_phase = frame_phase,
                                order = order)
  if (!order_first) {
    ## # Sort table by metadata column selected
    # Match metadata table and collection runIDs
    meta_sub <- compute_collection_table_grouping(metadata, df, metadata_field, table,
                                                  ratio_interval, group_on_tx_tpm,
                                                  decreasing_order, enrichment_term)
    # Update order of libraries to follow grouping created
    table <- subset_collection_columns(table, attr(meta_sub, "meta_order"))
  }
  table <- clustering_megabrowser(table, clusters)


  setattr(table, "run_mismatch", mismatch)
  if (as_list) return(list(table = table, metadata_field = meta_sub, run_mismatch = mismatch))
  return(table)
}

#' Read a long locus of an indexed collection in column blocks, filtered and binned per block
#'
#' For a long locus (TTN: 109 kb x 6,827 libraries = 3 GB of integers) the full positions x libraries read
#' (and its cache entry) dominates the heatmap memory. Each block of columns is read, filtered on
#' `min_count` and binned with multiSampleBinRows() at once; only the binned blocks are kept. Library
#' totals, the per-position sums (integer sums, exact in double) and the bins are per column, so the
#' result equals collection_count_matrix() of the full read exactly (same format: valid_libs, and
#' rc_prebinned / frame_cell_present when binned).
#' Used by compute_collection_table() only without an interval subset.
#' @param path collection path (coverage_index.fst, with attribute "range")
#' @param columns NULL (all libraries of the collection) or the Run columns to read
#' @param runs character, Run ids of the experiment (columns outside it are dropped, as in the full path)
#' @param min_count,kmer,split_by_frame,frame_phase see compute_collection_table()
#' @param min_cells numeric, use blocks only above this many cells (positions x libraries);
#'  option RiboCrypt.collection_block_min_cells, default 1e8 (about 400 MB of integers)
#' @param block integer, libraries per block; option RiboCrypt.collection_block_columns, default 512
#' @return NULL when the usual full read applies (short locus, old format, authenticated session, NA or
#'  non-numeric counts, unexpected shape), else list(table = count matrix as collection_count_matrix(),
#'  intersect = the libraries read, in table order)
#' @keywords internal
collection_read_binned <- function(path, columns, runs, min_count, kmer, split_by_frame = FALSE, frame_phase = NULL,
                                   min_cells = getOption("RiboCrypt.collection_block_min_cells", 1e8),
                                   block = getOption("RiboCrypt.collection_block_columns", 512L)) {
  grl <- attr(path, "range")
  if (is.null(grl) || basename(path) != "coverage_index.fst" || !is.null(rc_access_context())) return(NULL)
  cols <- if (is.null(columns)) collection_megafst_runs(path) else as.character(columns)
  cols <- intersect(cols, as.character(runs))  # the full path: intersect(colnames(read), runIDs(df))
  n_rows <- sum(as.numeric(BiocGenerics::width(unlist(grl, use.names = FALSE))))
  if (!length(cols) || !is.finite(n_rows) || n_rows * length(cols) <= min_cells) return(NULL)
  # as collection_count_matrix(): frame_phase only when normalize_collection() would accept it
  if (isTRUE(split_by_frame) && !(!is.null(frame_phase) && length(frame_phase) == n_rows && all(frame_phase %in% 0:2)))
    frame_phase <- NULL
  binned <- kmer > 1 && n_rows > kmer
  blocks <- split(cols, ceiling(seq_along(cols) / max(1L, as.integer(block))))
  bins <- vector("list", length(blocks)); valid <- vector("list", length(blocks)); row_sums <- numeric(n_rows)
  for (i in seq_along(blocks)) {
    d <- load_collection_read(path, grl, blocks[[i]])
    if (nrow(d) != n_rows || !identical(names(d), blocks[[i]])) return(NULL)  # unexpected shape: full path
    # NA or non-numeric counts: the full path (collection_count_matrix() also falls back there)
    if (!all(vapply(d, function(x) is.numeric(x) && !anyNA(x), logical(1)))) return(NULL)
    if (min_count > 0) {
      # sum(x, 0): double accumulation (no overflow), as collection_count_matrix()
      keep <- vapply(d, function(x) sum(x, 0), numeric(1)) >= min_count
    } else keep <- stats::setNames(rep(TRUE, ncol(d)), names(d))
    valid[[i]] <- keep
    if (!any(keep)) next
    # only the kept libraries become a matrix (TTN: 431 of 6,827)
    m <- do.call(cbind, unclass(d)[names(d)[keep]])
    rm(d)
    if (binned) {
      row_sums <- row_sums + rowSums(m)
      bins[[i]] <- multiSampleBinRows(m, kmer, split_by_frame, frame_phase)
    } else bins[[i]] <- m
    rm(m)
  }
  valid_libs <- unlist(valid)
  if (min_count > 0 && sum(valid_libs) == 0) stop(megabrowser_min_count_empty_condition(min_count))
  bins <- bins[!vapply(bins, is.null, logical(1))]
  present <- attr(bins[[1L]], "frame_cell_present")
  table <- if (length(bins) == 1L) bins[[1L]] else do.call(cbind, bins)
  rm(bins)
  # dim and dimnames only (as collection_count_matrix()); the binner's attributes are set again below
  attributes(table) <- list(dim = dim(table), dimnames = dimnames(table))
  if (binned) {
    if (!is.null(present)) setattr(table, "frame_cell_present", present)
    setattr(table, "rc_prebinned", list(n_positions = as.integer(n_rows), row_sums = row_sums))
  }
  setattr(table, "valid_libs", valid_libs)
  list(table = table, intersect = cols)
}

#' Library (Run) columns of a collection's megafst
#'
#' For an indexed collection (coverage_index.fst) the columns of its first page, else of the fst file.
#' Cached per file path and modification time.
#' @param path character, collection path (coverage_index.fst or a single fst)
#' @return character, Run ids
#' @keywords internal
collection_megafst_runs <- local({
  cache <- new.env(parent = emptyenv())
  function(path) {
    page <- path
    if (basename(path) == "coverage_index.fst") {
      first <- fst::read_fst(path, columns = "file_forward", from = 1, to = 1)$file_forward
      page <- file.path(dirname(path), basename(first))
    }
    key <- paste(page, file.mtime(page))
    if (is.null(cache[[key]])) cache[[key]] <- fst::metadata_fst(page)$columnNames
    cache[[key]]
  }
})

#' Libraries usable in the megabrowser: in the collection, its megafst, the metadata and the library sizes
#'
#' @param path character, collection path
#' @param runs character, Run ids of the collection experiment (df)
#' @param metadata data.table with a Run column (done-samples metadata)
#' @param lib_sizes named numeric (by Run) or NULL
#' @param collection_runs character, all Run ids of the collection experiment when `runs` is a selection
#' of it: megafst columns outside the selection are not a mismatch (QA 2026-12-13: a 16-library study
#' reported "6737 in megafst but not in the collection")
#' @return character, usable Run ids (collection order) with attribute "mismatch": a list of Run vectors
#'  (not_in_megafst, megafst_not_in_collection, not_in_metadata, no_lib_size), empty when everything agrees
#' @keywords internal
collection_usable_runs <- function(path, runs, metadata, lib_sizes = NULL, collection_runs = runs) {
  runs <- as.character(runs)
  collection_runs <- union(as.character(collection_runs), runs)
  mega <- tryCatch(collection_megafst_runs(path), error = function(e) runs)
  meta <- if (!is.null(metadata) && "Run" %in% colnames(metadata)) as.character(metadata$Run) else runs
  mismatch <- list(not_in_megafst = setdiff(runs, mega),
                   megafst_not_in_collection = setdiff(mega, collection_runs),
                   not_in_metadata = setdiff(intersect(runs, mega), meta))
  if (!is.null(lib_sizes) && !is.null(names(lib_sizes)))
    mismatch$no_lib_size <- setdiff(Reduce(intersect, list(runs, mega, meta)), names(lib_sizes)[lib_sizes > 0])
  mismatch <- mismatch[lengths(mismatch) > 0]
  usable <- runs[runs %in% mega & runs %in% meta]
  if (!is.null(mismatch$no_lib_size)) usable <- setdiff(usable, mismatch$no_lib_size)
  structure(usable, mismatch = mismatch)
}

#' One short sentence describing a collection / megafst / metadata mismatch (for the app notification)
#' @param mismatch list from collection_usable_runs()
#' @return character(1), "" when there is no mismatch
#' @keywords internal
collection_mismatch_message <- function(mismatch) {
  if (!length(mismatch)) return("")
  lab <- c(not_in_megafst = "in the collection but not in megafst (megafst must be recomputed)",
           megafst_not_in_collection = "in megafst but not in the collection (megafst must be recomputed)",
           not_in_metadata = "without done-samples metadata (metadata must be refreshed)",
           no_lib_size = "without library size (library sizes must be recomputed)")
  parts <- vapply(names(mismatch), function(k) sprintf("%d %s", length(mismatch[[k]]), lab[[k]]), character(1))
  paste0("Collection is being rebuilt; showing the libraries present everywhere. ", paste(parts, collapse = "; "), ".")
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
          region <- rc_load_region_cached(df, part = "leaders", names.keep = id)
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
          region <- rc_load_region_cached(df, part = "leaders", names.keep = id)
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
