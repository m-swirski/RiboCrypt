# Product `gene_by_library` (app v2 phase 3, builder F1): P-site counts of every gene in every
# library of a collection, so a gene page reads one gene in milliseconds instead of loading the
# collection count table (594 MB .qs for human, 7 s, ~2.5 GB RAM).
#
# Files (schema version gene_by_library_version(); `<collection>/app_products/`, or a staged
# directory given by options(RiboCrypt.gene_by_library =), see rc_collection_product_path()):
#   gene_by_library_cds.fst, _leaders.fst, _trailers.fst
#       one row per library, column `Run` (character, SRR / ERR / DRR accession) + one integer
#       column per gene (gene id) = count of the gene's primary isoform in that region
#   gene_by_library_genes.fst
#       one row per gene column: gene_id, symbol, tx_name (the isoform), cds_len, utr5_len,
#       utr3_len, tx_len, primary (isoform came from primary_isoforms.csv), cds_total
#   .gene_by_library__<region>.manifest.rds, .gene_by_library_genes.manifest.rds
#       list(id, key, version, params, runs_digest, inputs = data.table(path, size, mtime),
#       built_at, seconds, outputs, schema, validation): the manifest format of the massiveNGSpipe
#       collection product registry and of the app's product contract (precompute_contract.R of
#       workstream C: keyed product `gene_by_library` with key = region).
#
# Rows are keyed by Run and nothing else: the builder takes Runs from the count table's colData
# and requires the same set as the Run-keyed library sizes; the reader joins by Run. There is no
# positional matching anywhere (the prototype wrote the SummarizedExperiment column names, which
# are labels such as "RFP_r1" and are not unique).
#
# The isoform of a gene is the one the CPM denominator uses (QC_STATS/libSizes_gene_mrna.rds):
# references/<organism>/primary_isoforms.csv when that transcript is in the count table, else
# longest CDS, longest transcript, name.

#' Schema version of the gene_by_library product
#' @keywords internal
gene_by_library_version <- function() 1L

#' Regions of the gene_by_library product
#' @keywords internal
gene_by_library_regions <- function() c("cds", "leaders", "trailers")

#' Isoform rule recorded in the manifest (a change of the rule is a new version)
#' @keywords internal
gene_by_library_params <- function() list(isoform = "primary_isoforms.csv > longest CDS > longest transcript > name",
                                          counts = "countTable_<region>.qs, all mappers, P-sites")

#' File name of one part of the product
#' @param part "cds", "leaders", "trailers" or "genes"
#' @keywords internal
gene_by_library_file <- function(part) paste0("gene_by_library_", part, ".fst")

#' Manifest path of one part (convention of the product contract)
#' @keywords internal
gene_by_library_manifest_path <- function(dir, part) {
  stem <- if (identical(part, "genes")) "gene_by_library_genes" else paste0("gene_by_library__", part)
  file.path(dir, paste0(".", stem, ".manifest.rds"))
}

#' Order-independent digest of a Run list (same as the product contract's)
#' @keywords internal
gene_by_library_runs_digest <- function(runs) {
  # memoised per Run vector (speed_gene_card.R): the status key of every read hashed all ~5,000 Runs
  memo <- gene_by_library_cache$runs_digest_memo
  if (!is.null(memo) && identical(memo$runs, runs)) return(memo$digest)
  value <- digest::digest(sort(unique(as.character(runs))))
  assign("runs_digest_memo", list(runs = runs, digest = value), envir = gene_by_library_cache)
  value
}

#' Size and mtime of input files
#' @keywords internal
gene_by_library_input_sig <- function(paths) {
  paths <- sort(unique(path.expand(as.character(paths))))
  info <- file.info(paths, extra_cols = FALSE)
  data.table::data.table(path = paths, size = as.numeric(info$size), mtime = round(as.numeric(info$mtime), 3))
}

#' One isoform per gene, by the rule of the CPM denominator
#'
#' @param tx_names character, transcripts of the count table
#' @param tx_lengths data.frame(tx_name, gene_id, tx_len, cds_len, utr5_len, utr3_len) of the annotation
#' @param primary character or NULL, transcript ids of primary_isoforms.csv
#' @return data.table(gene_id, tx_name, cds_len, utr5_len, utr3_len, tx_len, primary), one row
#' per gene, sorted by gene_id
#' @keywords internal
gene_by_library_pick_isoforms <- function(tx_names, tx_lengths, primary = NULL) {
  tl <- data.table::as.data.table(tx_lengths)
  for (col in c("utr5_len", "utr3_len")) if (!col %in% names(tl)) tl[, (col) := NA_integer_]
  tl <- tl[tx_name %in% tx_names, .(gene_id = as.character(gene_id), tx_name = as.character(tx_name),
                                    cds_len, utr5_len, utr3_len, tx_len)]
  tl <- tl[!is.na(gene_id) & nzchar(gene_id)]
  tl[, primary := tx_name %in% primary]
  data.table::setorder(tl, gene_id, -primary, -cds_len, -tx_len, tx_name)
  tl[!duplicated(gene_id)]
}

#' Runs of a collection count table, strictly from its colData
#' @param se SummarizedExperiment
#' @param what character, file label for the error
#' @return character, one Run per column
#' @keywords internal
gene_by_library_table_runs <- function(se, what = "count table") {
  runs <- SummarizedExperiment::colData(se)$Run
  if (is.null(runs)) stop(what, " has no Run in its colData: rebuild the collection count table ",
                          "(Runs are never taken by position)")
  runs <- as.character(runs)
  if (anyNA(runs) || any(!nzchar(runs)) || anyDuplicated(runs))
    stop(what, " has missing or duplicated Runs in its colData")
  runs
}

#' Annotation tables the builder needs, from a reference directory
#' @param reference_dir references/<organism>
#' @param tx_lengths_file txLengths fst; default: the one recorded in the library-size file, else
#' the newest `ORFik_optimized/*_txLengths.fst`
#' @return list(tx_lengths, tx_lengths_file, primary, primary_file, symbols, symbols_file)
#' @keywords internal
gene_by_library_reference <- function(reference_dir, tx_lengths_file = NULL) {
  if (is.null(tx_lengths_file) || !file.exists(tx_lengths_file)) {
    cand <- Sys.glob(file.path(reference_dir, "ORFik_optimized", "*_txLengths.fst"))
    if (!length(cand)) stop("No txLengths.fst in ", file.path(reference_dir, "ORFik_optimized"))
    tx_lengths_file <- cand[which.max(file.mtime(cand))]
  }
  primary_file <- file.path(reference_dir, "primary_isoforms.csv")
  symbols_file <- file.path(reference_dir, "gene_symbol_tx_table.fst")
  list(tx_lengths = fst::read_fst(tx_lengths_file, as.data.table = TRUE), tx_lengths_file = tx_lengths_file,
       primary = if (file.exists(primary_file)) data.table::fread(primary_file, select = "tx_name")$tx_name,
       primary_file = if (file.exists(primary_file)) primary_file,
       symbols = if (file.exists(symbols_file)) fst::read_fst(symbols_file, as.data.table = TRUE),
       symbols_file = if (file.exists(symbols_file)) symbols_file)
}

#' Gene table of the product from the isoform picks
#' @keywords internal
gene_by_library_gene_table <- function(picks, symbols = NULL) {
  genes <- data.table::copy(picks)
  genes[, symbol := NA_character_]
  if (!is.null(symbols) && all(c("ensembl_gene_id", "external_gene_name") %in% names(symbols))) {
    genes[, symbol := as.character(symbols$external_gene_name[match(gene_id, symbols$ensembl_gene_id)])]
  }
  genes[is.na(symbol) | !nzchar(symbol), symbol := gene_id]
  genes[, .(gene_id, symbol, tx_name, cds_len = as.integer(cds_len), utr5_len = as.integer(utr5_len),
            utr3_len = as.integer(utr3_len), tx_len = as.integer(tx_len), primary)]
}

#' Build the gene_by_library product of one collection
#'
#' Reads `<collection>/QC_STATS/countTable_{cds,leaders,trailers}.qs` and the Run-keyed
#' `libSizes_gene_mrna.rds`, writes the product into `out_dir` (never into the collection: the
#' caller publishes by copying `out_dir` to `<collection>/app_products/`). Peak memory is about
#' twice one count table (human: ~5 GB).
#' @param collection_dir collection directory (processed_data/all_samples-<Organism>)
#' @param reference_dir references/<organism>
#' @param out_dir output directory (created)
#' @param regions regions to build, "cds" first
#' @param tx_lengths_file see gene_by_library_reference()
#' @param nthreads threads of qs2
#' @param read_table function(file) -> SummarizedExperiment (tests replace it)
#' @return invisibly list(genes, runs, files, validation, seconds)
#' @keywords internal
gene_by_library_build <- function(collection_dir, reference_dir, out_dir,
                                  regions = gene_by_library_regions(), tx_lengths_file = NULL, nthreads = 4L,
                                  read_table = function(file) qs2::qs_read(file, nthreads = nthreads)) {
  t0 <- proc.time()[["elapsed"]]
  collection_dir <- path.expand(collection_dir); out_dir <- path.expand(out_dir)
  if (grepl("^local_", basename(collection_dir))) stop("gene_by_library is built for public collections only")
  stopifnot(identical(regions[1], "cds"), all(regions %in% gene_by_library_regions()))
  qc <- file.path(collection_dir, "QC_STATS")
  size_file <- file.path(qc, "libSizes_gene_mrna.rds")
  sizes <- collection_lib_sizes(size_file)
  if (is.null(tx_lengths_file)) tx_lengths_file <- attr(sizes, "tx_lengths")
  ref <- gene_by_library_reference(reference_dir, tx_lengths_file)
  table_files <- stats::setNames(file.path(qc, paste0("countTable_", regions, ".qs")), regions)
  if (!all(file.exists(table_files))) stop("Missing count table(s): ", paste(basename(table_files[!file.exists(table_files)]), collapse = ", "))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  inputs <- gene_by_library_input_sig(c(table_files, size_file, ref$tx_lengths_file, ref$primary_file, ref$symbols_file))

  genes <- NULL; runs <- NULL; totals <- 0; files <- character()
  for (region in regions) {
    se <- read_table(table_files[[region]])
    m <- SummarizedExperiment::assay(se)
    region_runs <- gene_by_library_table_runs(se, basename(table_files[[region]]))
    rm(se)
    if (!setequal(region_runs, names(sizes)))
      stop(basename(table_files[[region]]), ": Runs differ from libSizes_gene_mrna.rds (",
           length(setdiff(region_runs, names(sizes))), " without a library size, ",
           length(setdiff(names(sizes), region_runs)), " sizes without a column)")
    if (is.null(runs)) {
      runs <- region_runs
      genes <- gene_by_library_gene_table(gene_by_library_pick_isoforms(rownames(m), ref$tx_lengths, ref$primary), ref$symbols)
      if (!nrow(genes)) stop("No transcript of the count table is in ", basename(ref$tx_lengths_file))
    } else if (!identical(region_runs, runs)) stop(basename(table_files[[region]]), ": Runs differ from the cds table")
    rows <- match(genes$tx_name, rownames(m))
    # cds defines the genes; a transcript without a leader / trailer is not a row of that table: count 0
    if (region == "cds" && anyNA(rows)) stop("picked isoforms are not rows of the cds table")
    x <- m[ifelse(is.na(rows), 1L, rows), , drop = FALSE]
    if (anyNA(rows)) x[is.na(rows), ] <- 0L
    rm(m)
    if (anyNA(x) || any(x < 0)) stop(basename(table_files[[region]]), ": NA or negative counts")
    whole <- is.integer(x) || (max(x) < .Machine$integer.max && all(x == round(x)))
    region_total <- colSums(x)
    totals <- totals + region_total
    if (region == "cds") genes[, cds_total := as.numeric(rowSums(x))]
    x <- t(x)
    if (whole) storage.mode(x) <- "integer"
    d <- data.table::as.data.table(x)
    rm(x)
    data.table::setnames(d, genes$gene_id)
    d <- cbind(Run = region_runs, d)
    out <- file.path(out_dir, gene_by_library_file(region))
    tmp <- paste0(out, ".tmp")
    fst::write_fst(d, tmp, compress = 50)
    back <- fst::read_fst(tmp, columns = c("Run", genes$gene_id[1]))
    if (!identical(back$Run, region_runs) || !isTRUE(all.equal(sum(back[[2]]), sum(d[[2]])))) stop("Read-back of ", out, " differs")
    stopifnot(file.rename(tmp, out))
    rm(d); gc(verbose = FALSE)
    files[region] <- out
  }
  # Validation of the Run key: the three regions of the picked isoforms add up to about the
  # gene-level mRNA total of the same Run (a wrong key gives ratios far from 1).
  ratio <- totals / as.numeric(sizes[runs])
  validation <- list(n_runs = length(runs), n_genes = nrow(genes),
                     runs_pattern_ok = mean(grepl("^[SED]RR[0-9]+$", runs)),
                     regions_over_libsize = if (length(regions) == 3L) stats::quantile(ratio[is.finite(ratio)], c(0, .01, .5, .99, 1)) else NULL,
                     cds_total_equal = isTRUE(all.equal(sum(genes$cds_total), sum(fst::read_fst(files[["cds"]], columns = genes$gene_id[seq_len(min(50L, nrow(genes)))])) +
                                                          sum(genes$cds_total[-seq_len(min(50L, nrow(genes)))]))))
  if (length(regions) == 3L && (stats::median(ratio, na.rm = TRUE) < 0.9 || stats::median(ratio, na.rm = TRUE) > 1.2))
    stop("Validation failed: cds + leaders + trailers of the picked isoforms is ", signif(stats::median(ratio, na.rm = TRUE), 3),
         " x the library size (median): Runs or isoforms do not match libSizes_gene_mrna.rds")
  genes_out <- file.path(out_dir, gene_by_library_file("genes"))
  fst::write_fst(genes, paste0(genes_out, ".tmp"), compress = 50)
  stopifnot(file.rename(paste0(genes_out, ".tmp"), genes_out))
  seconds <- proc.time()[["elapsed"]] - t0
  manifest <- function(part, output, schema) list(
    id = if (part == "genes") "gene_by_library_genes" else "gene_by_library", key = if (part != "genes") part,
    version = gene_by_library_version(), params = gene_by_library_params(),
    runs_digest = gene_by_library_runs_digest(runs), n_runs = length(runs), n_genes = nrow(genes), inputs = inputs,
    built_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"), seconds = seconds,
    outputs = basename(output), schema = schema, validation = validation)
  for (region in regions) saveRDS(manifest(region, files[[region]], c(Run = "character")),
                                  gene_by_library_manifest_path(out_dir, region))
  saveRDS(manifest("genes", genes_out, vapply(genes, function(x) class(x)[1], character(1))),
          gene_by_library_manifest_path(out_dir, "genes"))
  invisible(list(genes = genes, runs = runs, files = c(files, genes = genes_out), validation = validation, seconds = seconds))
}

# ---- reader ---------------------------------------------------------------------------------

gene_by_library_cache <- new.env(parent = emptyenv())

# The processing containers see the storage at ~/livemount/Bio_data, the live app at ~/Bio_data.
gene_by_library_local_paths <- function(paths) {
  miss <- !file.exists(paths)
  if (!any(miss)) return(paths)
  alt <- ifelse(grepl("/livemount/", paths, fixed = TRUE), sub("/livemount/", "/", paths, fixed = TRUE),
                sub("^(/home/[^/]+)/", "\\1/livemount/", paths))
  use <- miss & file.exists(alt)
  paths[use] <- alt[use]
  paths
}

#' Directory holding the product of a collection, or NULL
#' @param collection_dir collection directory or NULL
#' @param option see rc_collection_product_path(): a directory, or directories named by collection
#' @keywords internal
gene_by_library_dir <- function(collection_dir, option = getOption("RiboCrypt.gene_by_library")) {
  p <- rc_collection_product_path(collection_dir, gene_by_library_file("cds"), option)
  if (is.null(p)) NULL else dirname(p)
}

#' State of the product in a directory: hit, miss, stale, corrupt or schema
#'
#' hit = files and manifests present, manifest version equal to gene_by_library_version(), `Run`
#' column present, the Run list equal to `runs` (when given) and no input file changed since the
#' build (size and mtime; `check_inputs`). Cached for 60 s per directory.
#' @param dir product directory or NULL
#' @param runs character or NULL, Runs the product must hold (names of the library sizes)
#' @param regions regions needed
#' @return list(status, reason, dir, built_at, manifest)
#' @keywords internal
gene_by_library_status <- function(dir, runs = NULL, regions = gene_by_library_regions(),
                                   check_inputs = isTRUE(getOption("RiboCrypt.product_check_inputs", TRUE))) {
  out <- function(status, reason = "", man = NULL) list(status = status, reason = reason, dir = dir,
    built_at = if (is.null(man$built_at)) NA_character_ else as.character(man$built_at), manifest = man)
  if (is.null(dir) || !dir.exists(dir)) return(out("miss", "not built"))
  key <- paste(dir, paste(regions, collapse = ","), if (!is.null(runs)) gene_by_library_runs_digest(runs), check_inputs)
  hit <- gene_by_library_cache[[paste("status", key)]]
  if (!is.null(hit) && difftime(Sys.time(), hit$at, units = "secs") < 60) return(hit$value)
  value <- (function() {
    # the product contract's check (R/precompute_contract.R, products registered in precompute_adopted.R):
    # file, manifest, registry version, Run list, unchanged inputs, schema columns
    man <- NULL
    for (part in c(regions, "genes")) {
      st <- rc_product_status_dir(if (part == "genes") "gene_by_library_genes" else "gene_by_library", dir,
                                  if (part != "genes") part, runs = runs, check_inputs = check_inputs)
      if (st$status != "hit") return(out(st$status, if (st$status %in% c("miss", "schema", "corrupt")) paste0(gene_by_library_file(part), ": ", st$reason) else st$reason, st$manifest))
      man <- st$manifest
    }
    out("hit", "", man)
  })()
  assign(paste("status", key), list(at = Sys.time(), value = value), envir = gene_by_library_cache)
  value
}

#' Gene table of the product (cached per file and mtime)
#' @param dir product directory
#' @return data.table(gene_id, symbol, tx_name, cds_len, utr5_len, utr3_len, tx_len, primary, cds_total)
#' @keywords internal
gene_by_library_genes <- function(dir) {
  f <- file.path(dir, gene_by_library_file("genes"))
  key <- paste("genes", f, as.numeric(file.mtime(f)))
  if (is.null(gene_by_library_cache[[key]])) assign(key, fst::read_fst(f, as.data.table = TRUE), envir = gene_by_library_cache)
  gene_by_library_cache[[key]]
}

#' Gene table computed live from the collection experiment (fallback; cached per collection)
#' @param df ORFik experiment of the collection
#' @keywords internal
gene_by_library_genes_live <- function(df) {
  counts <- global_collection_counts(df, "cds")
  key <- paste("genes_live", ORFik::name(df), nrow(counts), ncol(counts))
  if (is.null(gene_by_library_cache[[key]])) {
    ref <- gene_by_library_reference(ORFik::refFolder(df),
                                     attr(tryCatch(collection_lib_sizes(collection_lib_sizes_file(df)), error = function(e) NULL), "tx_lengths"))
    assign(key, gene_by_library_gene_table(gene_by_library_pick_isoforms(rownames(counts), ref$tx_lengths, ref$primary), ref$symbols),
           envir = gene_by_library_cache)
  }
  gene_by_library_cache[[key]]
}

#' Genes available for a collection: product gene table, else the live one
#' @param collection_dir collection directory
#' @param df ORFik experiment of the collection, or NULL (no live fallback)
#' @param lib_sizes Run-keyed library sizes or NULL
#' @return data.table (see gene_by_library_genes()) with attribute "source", or NULL
#' @keywords internal
gene_by_library_gene_index <- function(collection_dir, df = NULL, lib_sizes = NULL,
                                       option = getOption("RiboCrypt.gene_by_library")) {
  dir <- gene_by_library_dir(collection_dir, option)
  st <- gene_by_library_status(dir, names(lib_sizes))
  if (st$status == "hit") return(structure(gene_by_library_genes(dir), source = "precomputed"))
  if (is.null(df)) return(NULL)
  structure(gene_by_library_genes_live(df), source = "live")
}

#' Resolve an app gene value to a gene id of the product
#'
#' Accepts a gene id, a symbol, or the app's gene input value "<SYMBOL>-<gene id>".
#' @param x character(1)
#' @param genes gene table (gene_id, symbol)
#' @return gene id or NULL
#' @keywords internal
gene_by_library_resolve <- function(x, genes) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x) || is.null(genes) || !nrow(genes)) return(NULL)
  # hashed lookups built once per gene table (speed_gene_card.R); same answers as the scans over all genes:
  # a gene id, else the longest gene id that ends `x` after a "-", else the first gene with the symbol
  lk <- gene_by_library_lookup(genes)
  if (!is.null(lk$id[[x]])) return(x)
  pos <- gregexpr("-", x, fixed = TRUE)[[1]]
  if (pos[1] > 0L) {
    after <- substring(x, pos + 1L)
    hit <- after[nzchar(after) & vapply(after, function(a) nzchar(a) && !is.null(lk$id[[a]]), logical(1), USE.NAMES = FALSE)]
    if (length(hit)) return(hit[which.max(nchar(hit))])
  }
  lk$symbol[[toupper(x)]]
}

#' Counts of one gene in every library of a collection
#'
#' Reads the product when it is a hit (about 10 ms per region), else computes the CDS counts live
#' from the collection count table (`df` needed; first call loads the table: ~7 s and ~2.5 GB for
#' human, then warm; leaders / trailers are NA in the live value, they would need two more
#' tables in memory).
#' @param collection_dir collection directory
#' @param gene_id gene id (see gene_by_library_resolve())
#' @param regions regions wanted
#' @param df ORFik experiment of the collection, for the live fallback (NULL = no fallback)
#' @param lib_sizes numeric named by Run (default: the collection's libSizes_gene_mrna.rds)
#' @param option product location override, see gene_by_library_dir()
#' @return data.table(Run, cds, leaders, trailers, lib_size, cpm) keyed by nothing, one row per
#' library with a library size; cpm = cds / lib_size * 1e6. Attributes: "rc_product" =
#' list(id, source = "precomputed" | "live", status, reason, built_at, path, seconds), "gene" =
#' one-row gene table. NULL when the gene is unknown or neither product nor fallback exists.
#' @keywords internal
gene_by_library_read <- function(collection_dir, gene_id, regions = gene_by_library_regions(), df = NULL,
                                 lib_sizes = NULL, option = getOption("RiboCrypt.gene_by_library")) {
  t0 <- proc.time()[["elapsed"]]
  if (is.null(lib_sizes)) {
    f <- if (!is.null(df)) collection_lib_sizes_file(df) else file.path(collection_dir, "QC_STATS", "libSizes_gene_mrna.rds")
    lib_sizes <- collection_lib_sizes(f)
  }
  if (is.null(names(lib_sizes)) || anyDuplicated(names(lib_sizes))) stop("Library sizes are not keyed by Run")
  dir <- gene_by_library_dir(collection_dir, option)
  st <- gene_by_library_status(dir, names(lib_sizes), regions)
  info <- list(id = "gene_by_library", source = "precomputed", status = st$status, reason = st$reason,
               built_at = st$built_at, path = dir, seconds = NA_real_)
  out <- NULL
  if (st$status == "hit") {
    genes <- gene_by_library_genes(dir)
    gid <- gene_by_library_resolve(gene_id, genes)
    if (is.null(gid)) return(NULL)
    # Run column read and checked once per product files (gene_by_library_runs_cached()); a read is the gene's column
    out <- data.table::data.table(Run = gene_by_library_runs_cached(dir, regions))
    for (region in regions)
      out[, (region) := as.numeric(fst::read_fst(file.path(dir, gene_by_library_file(region)), columns = gid)[[1L]])]
  } else {
    if (is.null(df)) return(NULL)
    genes <- gene_by_library_genes_live(df)
    gid <- gene_by_library_resolve(gene_id, genes)
    if (is.null(gid)) return(NULL)
    counts <- global_collection_counts(df, "cds")  # columns = Run (colData), cached per process
    if (is.null(colnames(counts)) || anyDuplicated(colnames(counts))) stop("The collection count table is not keyed by Run")
    out <- data.table::data.table(Run = colnames(counts),
                                  cds = as.numeric(counts[genes$tx_name[match(gid, genes$gene_id)], ]))
    info$source <- "live"
  }
  for (region in setdiff(gene_by_library_regions(), names(out))) out[, (region) := NA_real_]
  out[, lib_size := as.numeric(lib_sizes[Run])]
  out <- out[!is.na(lib_size) & lib_size > 0]
  out[, cpm := cds / lib_size * 1e6]
  data.table::setcolorder(out, c("Run", gene_by_library_regions(), "lib_size", "cpm"))
  info$seconds <- proc.time()[["elapsed"]] - t0
  data.table::setattr(out, "rc_product", info)
  data.table::setattr(out, "gene", genes[match(gid, genes$gene_id)])
  out[]
}

# ---- summaries (studies are the independent unit) ---------------------------------------------

#' Tissue | cell line label of libraries (the UMAP's rule: CELL_LINE alone holds "primary")
#' @param metadata data.frame with TISSUE and CELL_LINE
#' @return character, "liver | Huh7", "liver" (no cell line), "unknown"
#' @keywords internal
gene_group_label <- function(metadata) {
  clean <- function(x) { x <- trimws(as.character(x)); x[is.na(x) | x %in% c("NA", "none")] <- ""; x }
  tissue <- if ("TISSUE" %in% names(metadata)) clean(metadata$TISSUE) else rep("", nrow(metadata))
  line <- if ("CELL_LINE" %in% names(metadata)) clean(metadata$CELL_LINE) else rep("", nrow(metadata))
  out <- ifelse(nzchar(tissue) & nzchar(line), paste(tissue, line, sep = " | "), paste0(tissue, line))
  out[!nzchar(out)] <- "unknown"
  out
}

#' Study medians of a per-library value within groups
#'
#' Libraries of one study are not independent (lab and protocol dominate), so every summary of
#' the gene card is made over study medians: one row per (group, study).
#' @param dt data.table with Run and the value column
#' @param metadata data.frame with Run, the study column and (for `by` = a column name) that column
#' @param by a metadata column name, "tissue_cell_line" (gene_group_label()), or a named
#' character vector Run -> group
#' @param value column of dt
#' @param study_col study column of metadata
#' @return data.table(group, study, n_libraries, value = median of the study's libraries in the
#' group); libraries without metadata, study or group are dropped (attribute "dropped" = their number)
#' @keywords internal
gene_group_summary <- function(dt, metadata, by = "tissue_cell_line", value = "cpm", study_col = "BioProject") {
  metadata <- data.table::as.data.table(metadata)
  i <- match(dt$Run, metadata$Run)
  group <- if (length(by) == 1L && is.null(names(by))) {
    if (identical(by, "tissue_cell_line")) gene_group_label(metadata)[i] else as.character(metadata[[by]])[i]
  } else as.character(by[dt$Run])
  x <- data.table::data.table(group = group, study = as.character(metadata[[study_col]])[i], value = dt[[value]])
  ok <- !is.na(x$group) & nzchar(x$group) & !is.na(x$study) & nzchar(x$study) & is.finite(x$value)
  out <- x[ok, .(n_libraries = .N, value = stats::median(value)), by = .(group, study)]
  data.table::setattr(out, "dropped", sum(!ok))
  out[]
}

#' Group statistics over study medians
#' @param studies gene_group_summary()
#' @param min_studies studies needed for quartiles (a box)
#' @return data.table(group, n_studies, n_libraries, median, q25, q75, min, max, box); quartiles
#' are NA below `min_studies`; sorted by median, then upper quartile and maximum, descending
#' @keywords internal
gene_group_stats <- function(studies, min_studies = 3L) {
  # vectorised (speed_gene_card.R): one sort instead of a data.table group with median / quantile per group;
  # the values of stats::median(), stats::quantile(type 7), min(), max() and sum() per group
  grp <- as.character(studies$group)
  u <- unique(grp); ng <- length(u)
  g <- match(grp, u)
  v <- as.numeric(studies$value)
  n <- tabulate(g, ng)
  o <- order(g, v, method = "radix")
  sv <- v[o]
  start <- cumsum(c(0L, n[-ng]))
  bad <- tabulate(g[is.na(v)], ng) > 0L
  box <- n >= min_studies
  q7 <- function(p) {
    out <- rep(NA_real_, ng)
    k <- which(box & !bad)
    index <- 1 + (n[k] - 1) * p
    lo <- floor(index); hi <- ceiling(index)
    qs <- sv[start[k] + lo]; xhi <- sv[start[k] + hi]
    i <- which(index > lo & xhi != qs)
    h <- (index - lo)[i]
    qs[i] <- (1 - h) * qs[i] + h * xhi[i]
    out[k] <- qs
    out
  }
  nl <- studies$n_libraries
  n_lib <- if (ng) as.vector(rowsum(nl, g, reorder = TRUE)) else nl[0]
  out <- data.table::data.table(group = studies$group[match(u, grp)],
    n_studies = n, n_libraries = n_lib, median = rc_median_by(v, g, ng), q25 = q7(.25), q75 = q7(.75),
    min = ifelse(bad, NA_real_, sv[start + 1L]), max = ifelse(bad, NA_real_, sv[start + n]), box = box)
  out[order(-median, -ifelse(is.na(q75), -Inf, q75), -max, group)]
}

#' Tissue-specificity index tau (Yanai et al. 2005)
#'
#' tau = sum(1 - x / max(x)) / (n - 1) over group values x >= 0: 0 = the same in every group,
#' 1 = one group only. Descriptive; NA with fewer than 2 groups or when all values are 0.
#' @param x numeric, one value per group (e.g. log10(CPM + 1) of the group medians)
#' @keywords internal
gene_tau <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L || any(x < 0) || max(x) <= 0) return(NA_real_)
  sum(1 - x / max(x)) / (length(x) - 1L)
}

#' Length-normalised log2 ratio of two regions of a gene per library
#'
#' log2(((numerator + 0.5) / numerator_len) / ((cds + 0.5) / cds_len)); NA where the CDS has
#' fewer than `min_cds` P-sites or a length is missing / 0.
#' @param numerator,cds numeric counts per library
#' @param numerator_len,cds_len lengths in nt (scalars)
#' @param min_cds minimum CDS count of a library
#' @keywords internal
gene_region_ratio <- function(numerator, cds, numerator_len, cds_len, min_cds = 30) {
  if (is.null(numerator_len) || is.null(cds_len) || is.na(numerator_len) || is.na(cds_len) || numerator_len <= 0 || cds_len <= 0)
    return(rep(NA_real_, length(cds)))
  out <- log2(((numerator + 0.5) / numerator_len) / ((cds + 0.5) / cds_len))
  out[is.na(cds) | cds < min_cds | is.na(numerator)] <- NA_real_
  out
}
