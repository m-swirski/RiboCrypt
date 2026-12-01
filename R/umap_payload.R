# Compact UMAP payload of the Select page (app v2 phase 3).
#
# The canvas renderer (inst/js/umap_canvas.js) fetches ONE json file per collection and embedding over
# HTTP: quantised coordinates, Run ids and every colour-by column (categorical: levels + integer codes,
# numeric: 8-bit quantised values). Recolouring, filtering, highlighting and selecting then happen in
# the browser; the server only receives the indices of the selected libraries.
#
# The file name holds the md5 of its content, so a file is immutable and can be cached by the browser.
# Lookup order: product directory (options(RiboCrypt.umap_payload_dir =), then <reference>/UMAP/app_payload)
# -> runtime cache directory -> built on the fly and written to the runtime cache. Access-filtered
# sessions never use shared files: their payload is built per session (rc_umap_payload_session_url()).

#' Schema version of the UMAP payload (bump when the JSON layout changes; the renderer checks it)
#' @keywords internal
rc_umap_payload_schema <- function() 1L

#' Colour-by columns offered on the Select UMAP
#'
#' `source`: "umap" (columns of the UMAP table), "meta" (library metadata) or "qc" (library QC table).
#' Numeric columns: `scale` "log" colours log10(value); `unit` is shown in the legend.
#' @return data.frame(id, label, type, source, column, scale, unit)
#' @keywords internal
rc_umap_colour_columns <- function() {
  x <- list(
    c("tissue", "Tissue", "cat", "umap", "tissue", "", ""),
    c("cell_line", "Cell line", "cat", "umap", "cell_line", "", ""),
    c("tissue_cell_line", "Tissue | cell line", "cat", "umap", "tissues_cell_lines", "", ""),
    c("inhibitors", "Inhibitor", "cat", "umap", "inhibitors", "", ""),
    c("BioProject", "Study (BioProject)", "cat", "umap", "BioProject", "", ""),
    c("author", "Author", "cat", "umap", "author", "", ""),
    c("CONDITION", "Condition", "cat", "meta", "CONDITION", "", ""),
    c("FRACTION", "Fraction", "cat", "meta", "FRACTION", "", ""),
    c("Cell_type", "Cell type", "cat", "meta", "Cell_type", "", ""),
    c("Cancer_type", "Cancer type", "cat", "meta", "Cancer_type", "", ""),
    c("Organ_system", "Organ system", "cat", "meta", "Organ_system", "", ""),
    c("Sex", "Sex", "cat", "meta", "Sex", "", ""),
    c("Life_stage", "Life stage", "cat", "meta", "Life_stage", "", ""),
    c("YEAR", "Year of submission", "num", "meta", "YEAR", "linear", ""),
    c("spots", "Sequenced reads", "num", "meta", "spots", "log", "reads"),
    c("avgLength", "Mean raw read length", "num", "meta", "avgLength", "linear", "nt"),
    c("unique_pct", "Uniquely mapped reads", "num", "qc", "Uniquely mapped reads %", "linear", "% of input reads"),
    c("top_readlength", "Most frequent footprint length", "num", "qc", "top_readlength", "linear", "nt"),
    c("frame0", "Reads in the main frame", "num", "qc", "Frame_usage_0", "linear", "share of CDS reads"),
    c("cds_pct", "Reads in CDS", "num", "qc", "CDS_Pct_mRNA", "linear", "% of mRNA reads"),
    c("rrna_pct", "rRNA reads", "num", "qc", "rRNA_Pct", "linear", "% of mapped reads"),
    c("pc_genes", "Protein-coding genes with >= 10 reads", "num", "qc", "Active_PC_Genes_min10", "linear", "genes"))
  x <- as.data.frame(do.call(rbind, x), stringsAsFactors = FALSE)
  names(x) <- c("id", "label", "type", "source", "column", "scale", "unit")
  x
}

#' One categorical payload column: levels by decreasing count, 0-based codes; missing = last level
#' @keywords internal
rc_umap_payload_cat <- function(values, missing_label = "not annotated") {
  v <- trimws(as.character(values))
  v[is.na(v) | !nzchar(v) | v == "NA"] <- NA_character_
  tab <- table(v)
  levels <- if (length(tab)) names(tab)[order(-as.integer(tab), names(tab))] else character()
  codes <- match(v, levels) - 1L
  n_missing <- sum(is.na(v))
  if (n_missing) { codes[is.na(codes)] <- length(levels); levels <- c(levels, missing_label) }
  list(levels = levels, codes = as.integer(codes), missing = if (n_missing) length(levels) - 1L else -1L,
       n_levels = length(levels))
}

#' One numeric payload column: values clamped to the 1st-99th percentile and quantised to 0..254
#' (255 = missing). `lo` / `hi` are the colour limits in data units, `min` / `max` the true range.
#' @keywords internal
rc_umap_payload_num <- function(values, scale = c("linear", "log")) {
  scale <- match.arg(scale)
  v <- suppressWarnings(as.numeric(values))
  if (scale == "log") v[!is.na(v) & v <= 0] <- NA_real_
  ok <- is.finite(v)
  if (sum(ok) < 2L) return(NULL)
  t <- if (scale == "log") log10(v) else v
  lim <- as.numeric(stats::quantile(t[ok], c(0.01, 0.99), names = FALSE))
  if (!is.finite(lim[2] - lim[1]) || lim[2] <= lim[1]) lim <- range(t[ok])
  if (lim[2] <= lim[1]) return(NULL)
  q <- round(254 * (pmin(pmax(t, lim[1]), lim[2]) - lim[1]) / (lim[2] - lim[1]))
  q[!ok] <- 255
  back <- function(x) if (scale == "log") 10^x else x
  list(scale = scale, lo = signif(back(lim[1]), 4), hi = signif(back(lim[2]), 4),
       min = signif(min(v[ok]), 4), max = signif(max(v[ok]), 4), q = as.integer(q), n_missing = sum(!ok))
}

#' Build the payload (an R list, serialised by rc_umap_payload_json())
#'
#' @param dt_umap data.table from load_data_umap_internal(): `sample`, `UMAP 1..k`, label columns
#' @param libraries data.frame of library metadata with `Run` (or NULL)
#' @param qc data.frame of the library QC table with `Run` (or NULL)
#' @param collection,embedding character, stored in the payload
#' @param axis_labels character or NULL, one description per UMAP axis
#' @param min_fill numeric, a column is offered when at least this share of libraries has a value
#' @return list
#' @keywords internal
rc_umap_payload <- function(dt_umap, libraries = NULL, qc = NULL, collection = "", embedding = "2d",
                            axis_labels = NULL, min_fill = 0.05) {
  dt_umap <- as.data.frame(dt_umap, check.names = FALSE, stringsAsFactors = FALSE)
  runs <- as.character(dt_umap$sample)
  if (!length(runs) || anyNA(runs) || anyDuplicated(runs)) stop("UMAP needs unique library identifiers")
  axes <- grep("^UMAP [0-9]+$", names(dt_umap), value = TRUE)
  axes <- axes[order(as.integer(sub("UMAP ", "", axes)))]
  if (length(axes) < 2L) stop("UMAP needs at least two axes")
  coords <- lapply(axes, function(a) {
    v <- as.numeric(dt_umap[[a]])
    if (any(!is.finite(v))) stop("UMAP has missing coordinates")
    v
  })
  # One scale for all axes (equal aspect in the plot); 16 bit = far below one pixel.
  lo <- vapply(coords, min, numeric(1)); hi <- vapply(coords, max, numeric(1))
  span <- max(hi - lo); if (!is.finite(span) || span <= 0) span <- 1
  sources <- list(
    umap = dt_umap,
    meta = if (!is.null(libraries) && "Run" %in% names(libraries))
      as.data.frame(libraries, check.names = FALSE)[match(runs, as.character(libraries$Run)), , drop = FALSE],
    qc = if (!is.null(qc) && "Run" %in% names(qc))
      as.data.frame(qc, check.names = FALSE)[match(runs, as.character(qc$Run)), , drop = FALSE])
  spec <- rc_umap_colour_columns()
  columns <- list()
  for (i in seq_len(nrow(spec))) {
    src <- sources[[spec$source[i]]]
    if (is.null(src) || !spec$column[i] %in% names(src)) next
    v <- src[[spec$column[i]]]
    if (spec$type[i] == "cat") {
      col <- rc_umap_payload_cat(v)
      n_real <- col$n_levels - (col$missing >= 0L)
      filled <- 1 - (if (col$missing >= 0L) mean(col$codes == col$missing) else 0)
      if (n_real < 2L || filled < min_fill) next
      columns[[length(columns) + 1L]] <- list(id = spec$id[i], label = spec$label[i], type = "cat",
        levels = col$levels, missing = col$missing, codes = col$codes)
    } else {
      col <- rc_umap_payload_num(v, spec$scale[i])
      if (is.null(col) || (1 - col$n_missing / length(runs)) < min_fill) next
      columns[[length(columns) + 1L]] <- c(list(id = spec$id[i], label = spec$label[i], type = "num",
        unit = spec$unit[i]), col[c("scale", "lo", "hi", "min", "max", "q")])
    }
  }
  if (!is.null(axis_labels)) {
    axis_labels <- as.character(axis_labels)
    if (length(axis_labels) != length(axes) || anyNA(axis_labels)) axis_labels <- NULL
  }
  list(schema = rc_umap_payload_schema(), collection = as.character(collection), embedding = as.character(embedding),
       n = length(runs), dims = length(axes), runs = runs,
       origin = signif(lo, 7), step = signif(span / 65535, 7),
       coords = lapply(seq_along(coords), function(k) as.integer(round((coords[[k]] - lo[k]) / (span / 65535)))),
       axis_labels = axis_labels, columns = columns,
       hover = intersect(c("BioProject", "tissue", "cell_line", "inhibitors", "author", "CONDITION"),
                         vapply(columns, function(x) x$id, character(1))))
}

#' Payload as JSON text (stable: the md5 of this text is the payload key)
#' @keywords internal
rc_umap_payload_json <- function(payload) {
  as.character(jsonlite::toJSON(payload, auto_unbox = TRUE, null = "null", digits = NA))
}

#' @keywords internal
rc_umap_payload_filename <- function(collection, embedding, key) {
  paste0(gsub("[^A-Za-z0-9_.-]", "_", collection), "_", embedding, "_s", rc_umap_payload_schema(), "_", key, ".json")
}

#' Directories searched for a stored payload file, in order (the last one is written to)
#' @keywords internal
rc_umap_payload_dirs <- function(experiment = NULL) {
  product <- getOption("RiboCrypt.umap_payload_dir")
  reference <- tryCatch(file.path(ORFik::refFolder(experiment), "UMAP", "app_payload"), error = function(e) NULL)
  cache <- getOption("RiboCrypt.umap_payload_cache", file.path(tempdir(), "rc_umap_payload"))
  dirs <- c(product = if (is.character(product) && length(product) == 1L) path.expand(product),
            reference = reference, cache = path.expand(cache))
  dirs[!is.na(dirs) & nzchar(dirs)]
}

.rc_umap_payload_env <- new.env(parent = emptyenv())

#' Write a payload as <path> (plain JSON) and <path>.gz (the renderer prefers the gzip copy and
#' inflates it in the browser, because httpuv serves static files uncompressed); atomic renames
#' @keywords internal
rc_umap_payload_write <- function(json, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  raw <- charToRaw(enc2utf8(json))
  for (gz in c(TRUE, FALSE)) {
    tmp <- tempfile(pattern = ".umap-payload-", tmpdir = dirname(path))
    writeBin(if (gz) memCompress(raw, "gzip") else raw, tmp)
    # memCompress("gzip") writes a zlib stream: the renderer inflates it with DecompressionStream("deflate")
    if (!file.rename(tmp, if (gz) paste0(path, ".gz") else path)) { unlink(tmp); stop("Could not write ", path) }
  }
  invisible(path)
}

#' Human axis descriptions of an embedding (NULL unless the annotation matches the coordinate table)
#' @keywords internal
rc_umap_payload_axis_labels <- function(experiment, embedding) {
  if (!identical(ORFik::name(experiment), "all_samples-Homo_sapiens")) return(NULL)
  dims <- as.integer(sub("d$", "", embedding))
  dir <- file.path(ORFik::refFolder(experiment), "UMAP")
  source <- file.path(dir, paste0("UMAP_by_gene_counts", if (dims == 2L) "" else paste0("_", embedding), ".fst"))
  annotation <- file.path(dir, paste0("UMAP_", embedding, "_axis_annotations.csv"))
  if (!file.exists(annotation) || !file.exists(source)) return(NULL)
  tryCatch({
    if (file.info(annotation)$mtime < file.info(source)$mtime) return(NULL)
    a <- utils::read.csv(annotation, stringsAsFactors = FALSE, check.names = FALSE)
    if (!all(c("axis", "label", "source_md5") %in% names(a)) || nrow(a) != dims || !setequal(a$axis, seq_len(dims)) ||
        anyNA(a$label) || !all(a$source_md5 == unname(tools::md5sum(source)))) return(NULL)
    paste0("Enriched: ", a$label[order(a$axis)])
  }, error = function(e) NULL)
}

#' Payload file of a collection: stored product when it matches, else built and cached
#'
#' The result is memoised per process on the collection name, embedding, the modification times of the
#' coordinate files and the number of metadata rows, so later sessions only pay a file.exists().
#' @param experiment ORFik collection experiment
#' @param embedding "2d" .. "6d"
#' @param libraries,qc data.frames with `Run` (metadata of the collection, library QC table) or NULL
#' @param write logical, write a missing file into the runtime cache directory
#' @return list(path, key, dir_type = "product" | "reference" | "cache", n, build_ms, json (only when not written))
#' @keywords internal
rc_umap_payload_file <- function(experiment, embedding = "2d", libraries = NULL, qc = NULL, write = TRUE) {
  name <- ORFik::name(experiment)
  umap_dir <- file.path(ORFik::refFolder(experiment), "UMAP")
  source_files <- list.files(umap_dir, pattern = "^UMAP_(by_gene_counts|[0-9]d_axis_annotations)", full.names = TRUE)
  memo_key <- paste(name, embedding, paste(file.info(source_files)$mtime, collapse = ","), length(ORFik::runIDs(experiment)),
                    NROW(libraries), NROW(qc), paste(rc_umap_payload_dirs(experiment), collapse = "|"), sep = "::")
  hit <- .rc_umap_payload_env[[memo_key]]
  if (!is.null(hit) && file.exists(hit$path)) { hit$build_ms <- 0; return(hit) }
  t0 <- proc.time()[[3]]
  dt <- load_data_umap_internal(name, embedding = embedding)
  payload <- rc_umap_payload(dt, libraries, qc, collection = name, embedding = embedding,
                             axis_labels = rc_umap_payload_axis_labels(experiment, embedding))
  json <- rc_umap_payload_json(payload)
  key <- digest::digest(json, algo = "md5", serialize = FALSE)
  file <- rc_umap_payload_filename(name, embedding, key)
  dirs <- rc_umap_payload_dirs(experiment)
  found <- dirs[file.exists(file.path(dirs, file))]
  out <- list(key = key, n = payload$n, gz = TRUE, runs = payload$runs, columns = vapply(payload$columns, function(x) x$id, character(1)))
  if (length(found)) {
    out$path <- file.path(found[[1]], file); out$dir_type <- names(found)[1]
  } else {
    out$path <- file.path(dirs[["cache"]], file); out$dir_type <- "cache"
    if (!write) { out$json <- json; out$build_ms <- 1000 * (proc.time()[[3]] - t0); return(out) }
    rc_umap_payload_write(json, out$path)
  }
  out$build_ms <- 1000 * (proc.time()[[3]] - t0)
  .rc_umap_payload_env[[memo_key]] <- out
  out
}

#' URL of a stored payload file (its directory is served as a static resource path)
#' @keywords internal
rc_umap_payload_url <- function(path) {
  dir <- normalizePath(dirname(path), mustWork = TRUE)
  prefix <- paste0("rc-umap-", substr(digest::digest(dir, algo = "md5", serialize = FALSE), 1, 10))
  if (!identical(.rc_umap_payload_env[[paste0("res::", prefix)]], dir)) {
    shiny::addResourcePath(prefix, dir)
    .rc_umap_payload_env[[paste0("res::", prefix)]] <- dir
  }
  paste0(prefix, "/", utils::URLencode(basename(path), reserved = TRUE))
}

#' Payload URL for a session
#'
#' Public sessions get the shared, content-addressed file (browser cacheable). Access-filtered sessions
#' get a per-session data object built from the libraries they may see; nothing is written or shared.
#' @return list(url, key, n, source = "product" | "reference" | "cache" | "session", build_ms)
#' @keywords internal
rc_umap_payload_session_url <- function(session, experiment, embedding = "2d", libraries = NULL, qc = NULL) {
  if (!is.null(rc_access_context())) {
    t0 <- proc.time()[[3]]
    dt <- load_data_umap_internal(ORFik::name(experiment), embedding = embedding)
    json <- rc_umap_payload_json(rc_umap_payload(dt, libraries, qc, ORFik::name(experiment), embedding))
    key <- digest::digest(json, algo = "md5", serialize = FALSE)
    url <- session$registerDataObj(paste0("umap_payload_", embedding), json, function(data, req) {
      shiny::httpResponse(200L, "application/json", data, headers = list("Cache-Control" = "no-store"))
    })
    return(list(url = url, key = key, n = nrow(dt), source = "session", gz = FALSE, runs = as.character(dt$sample), build_ms = 1000 * (proc.time()[[3]] - t0)))
  }
  f <- rc_umap_payload_file(experiment, embedding, libraries, qc)
  list(url = rc_umap_payload_url(f$path), key = f$key, n = f$n, source = f$dir_type, build_ms = f$build_ms,
       gz = file.exists(paste0(f$path, ".gz")), runs = f$runs)
}

#' Precompute the Select-page UMAP payload of a collection
#'
#' Writes `<collection>_<embedding>_s<schema>_<md5>.json` for every embedding that exists. The app uses
#' a stored file only when its content hash equals the payload it would build now, so stale files are
#' ignored (and can be deleted). Publishing = `dir` set to `<reference>/UMAP/app_payload` (a Bio_data
#' write) or `options(RiboCrypt.umap_payload_dir = dir)` in the launcher.
#' @param experiment an ORFik collection experiment
#' @param dir output directory
#' @param libraries data.frame of library metadata with `Run`
#' @param qc data.frame of the library QC table, default the table of `options(RiboCrypt.library_qc)`
#' @param embeddings character, embeddings to write
#' @return character, the files written (invisibly)
#' @export
precompute_observatory_umap_payload <- function(experiment, dir, libraries = NULL, qc = qc_library_table(),
                                                embeddings = paste0(2:6, "d")) {
  if (!is.null(rc_access_context())) stop("Shared UMAP payloads cannot be built within an access-filtered session")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  name <- ORFik::name(experiment)
  umap_dir <- file.path(ORFik::refFolder(experiment), "UMAP")
  out <- character()
  for (embedding in embeddings) {
    source <- file.path(umap_dir, paste0("UMAP_by_gene_counts", if (embedding == "2d") "" else paste0("_", embedding), ".fst"))
    if (!file.exists(source)) next
    dt <- tryCatch(load_data_umap_internal(name, embedding = embedding), error = function(e) {
      warning(name, " ", embedding, ": ", conditionMessage(e), call. = FALSE); NULL })
    if (is.null(dt)) next
    json <- rc_umap_payload_json(rc_umap_payload(dt, libraries, qc, name, embedding,
                                                 rc_umap_payload_axis_labels(experiment, embedding)))
    path <- file.path(dir, rc_umap_payload_filename(name, embedding, digest::digest(json, algo = "md5", serialize = FALSE)))
    rc_umap_payload_write(json, path)
    out <- c(out, path)
  }
  invisible(out)
}
