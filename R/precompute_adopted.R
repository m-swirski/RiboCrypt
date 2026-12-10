# Product contract, part 2 (builder C2): products built by other workstreams, registered under the
# contract WITHOUT rebuilding them ("adopted").
#
#   gene_by_library / gene_by_library_genes   builder F1, R/gene_by_library.R (manifests already in
#                                             the contract layout; the reader's hit / stale check is
#                                             the contract's since this file exists)
#   codon_atlas_libs / _epa / _w10_5 / _consensus   workstream D, R/codon_atlas_data.R (version 2;
#                                             adopt manifests written by rc_product_adopt())
#   umap_payload                              workstream B: NOT adopted, see
#                                             phase3/buildC2/CONTRACT_ADOPTION.md (content-addressed
#                                             JSON served as a static file; the plan is there)
#
# These products live in the directory the owner's option names (RiboCrypt.gene_by_library,
# RiboCrypt.codon_atlas) or in `<collection>/app_products/`, so their state is asked for an
# explicit directory: rc_product_status_dir(). rc_product_adopt() writes the contract manifest for
# an existing file after a schema check; rc_adopted_products_check() lists the state of all of them.

#' Register the adopted products (called from rc_register_default_products())
#' @keywords internal
rc_register_adopted_products <- function() {
  rc_product_register("gene_by_library", "gene_by_library_%s.fst", version = 1L, schema = c(Run = "character"),
                      description = "Gene x library counts of one region (cds, leaders, trailers): Run + one column per gene")
  rc_product_register("gene_by_library_genes", "gene_by_library_genes.fst", version = 1L,
                      schema = c(gene_id = "character", symbol = "character", tx_name = "character", cds_len = "integer",
                                 utr5_len = "integer"),
                      description = "Gene table of gene_by_library (chosen isoform, region lengths)")
  rc_product_register("codon_atlas_libs", "codon_atlas_libs_%s.fst", version = 2L,
                      schema = c(Run = "character", study = "character", genes = "integer", cds_psites = "integer",
                                 register = "character", inhibitor = "character", fraction = "character",
                                 elongation = "logical", quality = "character"),
                      description = "Codon atlas: fitted libraries of an organism with quality class")
  rc_product_register("codon_atlas_epa", "codon_atlas_epa_%s.fst", version = 2L, schema = c(Run = "character", offset = "integer"),
                      description = "Codon atlas: E / P / A site dwell coefficients and standard errors per library (wide)")
  rc_product_register("codon_atlas_w10_5", "codon_atlas_w10_5_%s.fst", version = 2L, schema = c(Run = "character", offset = "integer"),
                      description = "Codon atlas: wide-context (-10 .. +5) dwell coefficients per library")
  rc_product_register("codon_atlas_consensus", "codon_atlas_consensus.fst", version = 2L,
                      schema = c(organism = "character", window = "character", offset = "integer", codon = "character",
                                 beta = "numeric", n_studies = "integer", n_libs = "integer"),
                      description = "Codon atlas: study-balanced consensus dwell per organism, window, offset and codon")
  invisible()
}

#' State of a product in an explicit directory (the owner's option directory)
#'
#' Same checks as rc_product_status(): file, manifest, registry version, parameters / Run list when
#' given, unchanged inputs, schema columns.
#' @param id product id
#' @param dir directory holding the file (not a collection directory)
#' @param key,runs,params,check_inputs see rc_product_status()
#' @return list(status, reason, path, built_at, manifest)
#' @keywords internal
rc_product_status_dir <- function(id, dir, key = NULL, runs = NULL, params = NULL,
                                  check_inputs = isTRUE(getOption("RiboCrypt.product_check_inputs", TRUE))) {
  p <- rc_products(id)
  if (is.null(dir) || length(dir) != 1L || is.na(dir) || !dir.exists(dir)) {
    return(list(status = "miss", reason = "not built", path = NA_character_, built_at = NA_character_, manifest = NULL))
  }
  rc_product_status_at(p, file.path(path.expand(dir), rc_product_file(p, key)), key, runs, params, check_inputs)
}

#' Adopt an existing file as a product: schema check, then the contract manifest next to it
#'
#' The file is not rewritten. `built_at` is the file's modification time.
#' @param id product id
#' @param dir directory holding the file
#' @param key product key or NULL
#' @param inputs character, source files of the build (size and mtime are recorded as they are NOW:
#'  adopt right after a build, or pass only inputs known to be unchanged since)
#' @param runs character or NULL, Runs of the product
#' @param params list or NULL
#' @param allow_bio_data logical, needed to write a manifest under Bio_data (publication)
#' @param content list of rc_product_content_spec() (see rc_product_write())
#' @return path of the manifest (invisible)
#' @keywords internal
rc_product_adopt <- function(id, dir, key = NULL, inputs = character(), runs = NULL, params = NULL, allow_bio_data = FALSE,
                             content = NULL) {
  p <- rc_products(id)
  if (rc_product_is_bio_data(dir) && !isTRUE(allow_bio_data)) stop("Refusing to adopt product '", id, "' under Bio_data without allow_bio_data = TRUE")
  path <- file.path(path.expand(dir), rc_product_file(p, key))
  if (!file.exists(path)) stop("No file to adopt: ", path)
  cols <- NULL
  if (p$format == "fst") {
    meta <- fst::metadata_fst(path)
    head <- fst::read_fst(path, from = 1L, to = min(5L, meta$nrOfRows), as.data.table = TRUE)
    why <- rc_product_schema_check(head, p$schema)
    if (nzchar(why)) stop("Product '", id, "' (", basename(path), ") does not match its schema: ", why)
    cols <- vapply(head, function(x) class(x)[1], character(1))
  }
  newer <- inputs[file.exists(inputs) & file.mtime(inputs) > file.mtime(path) + 1.5]
  if (length(newer)) stop("Input newer than the product, not adopted (rebuild it): ", basename(newer[1]))
  man <- list(id = id, version = p$version, params = params, runs_digest = if (!is.null(runs)) rc_product_runs_digest(runs),
              inputs = rc_product_input_sig(inputs), built_at = format(file.mtime(path), tz = "UTC", usetz = TRUE), seconds = NA_real_,
              outputs = path, key = key, n_runs = length(unique(runs)), contract = 1L, schema = cols, adopted = TRUE,
              content = if (length(content)) rc_product_content_record(content))
  mpath <- rc_product_manifest_path(path, id, if (p$keyed) key)
  tmp <- paste0(mpath, ".tmp-", Sys.getpid())
  saveRDS(man, tmp)
  file.rename(tmp, mpath)
  invisible(mpath)
}

#' Contract state of the adopted products found in the given directories
#' @param gene_by_library character, product directories (one per collection)
#' @param codon_atlas character(1) or NULL, codon atlas directory
#' @return data.table(id, key, dir, status, reason, built_at)
#' @keywords internal
rc_adopted_products_check <- function(gene_by_library = character(), codon_atlas = NULL) {
  row <- function(id, key, dir) {
    st <- rc_product_status_dir(id, dir, key)
    out <- data.table::data.table(id = id, product_key = if (is.null(key)) NA_character_ else key, dir = dir, status = st$status,
                                  reason = st$reason, built_at = as.character(st$built_at))
    data.table::setnames(out, "product_key", "key")  # `key =` is an argument of data.table()
    out
  }
  out <- list()
  for (d in gene_by_library) {
    for (k in c("cds", "leaders", "trailers")) out[[length(out) + 1L]] <- row("gene_by_library", k, d)
    out[[length(out) + 1L]] <- row("gene_by_library_genes", NULL, d)
  }
  if (!is.null(codon_atlas) && dir.exists(codon_atlas)) {
    orgs <- sub("^codon_atlas_libs_(.*)\\.fst$", "\\1", list.files(codon_atlas, "^codon_atlas_libs_.*\\.fst$"))
    for (o in orgs) for (id in c("codon_atlas_libs", "codon_atlas_epa", "codon_atlas_w10_5")) out[[length(out) + 1L]] <- row(id, o, codon_atlas)
    out[[length(out) + 1L]] <- row("codon_atlas_consensus", NULL, codon_atlas)
  }
  data.table::rbindlist(out)
}

#' Read a product file from an explicit directory, with the contract's checks when it has a manifest
#'
#' For readers of adopted products: the owner's behaviour is kept (the file is read when it
#' exists), and on top the schema is checked and the value carries the provenance
#' (`rc_product_info()`: source "precomputed" with status "hit", or the reason why the file is not
#' a contract hit, e.g. "no manifest" or changed inputs) for a badge.
#' @param id product id
#' @param dir directory holding the file
#' @param key product key or NULL
#' @param columns character or NULL
#' @return data.table (fst) or the stored object (rds)
#' @keywords internal
rc_product_read_dir <- function(id, dir, key = NULL, columns = NULL) {
  p <- rc_products(id)
  st <- rc_product_status_dir(id, dir, key)
  path <- file.path(path.expand(dir), rc_product_file(p, key))
  if (!file.exists(path)) stop("Product '", id, "' not found: ", path)
  t0 <- proc.time()[["elapsed"]]
  value <- rc_product_read_file(path, p$format, columns)
  schema <- if (is.null(columns) || is.null(p$schema)) p$schema else p$schema[names(p$schema) %in% columns]
  why <- rc_product_schema_check(value, schema)
  if (nzchar(why)) stop("Product '", id, "' (", basename(path), ") does not match its schema: ", why)
  rc_product_tag(value, list(id = id, key = key, source = "precomputed", status = st$status, reason = st$reason, built_at = st$built_at,
                             path = path, seconds = proc.time()[["elapsed"]] - t0))
}
