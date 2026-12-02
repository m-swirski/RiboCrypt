# Meta-loci precompute on the product contract (precompute_contract.R; app v2 phase 3, workstream C).
#
# Product `metaloci_library_matrix` (one file per stored anchor: TIS, TTS, PP, ...): the stored
# motif table (meta_collection_tables/meta_collection_table_<anchor>.fst, positions x ~5,400 Run
# columns) turned library-major: one row per Run, one double column per row of the motif table
# (`r1` .. `r600`, in table order), same values, nothing summarised. A request (any subset, any
# window) reads the Run column and the window's columns and takes the subset's rows, instead of
# decoding one fst column per library; the result is identical to metalocus_read() because the
# values are copied, the positions come from the same metalocus_positions() rule (TTS shift
# included) and rows are returned in the requested Run order.
#
# Nothing derived per library is stored: depth, peak score, frame share, codon intensity and the
# normalisations all depend on the user's window (and the P-site minimum on the window total), so a
# fixed-window summary would give a different filter than the page (the `metaloci_library_summary`
# mistake, READY.md); they cost milliseconds from the matrix (leadC/METALOCI_PROFILE.md).
#
# Product `metaloci_stored_loci` (one file per stored anchor): P-sites per locus x position x
# library of the FIRST `n_loci` loci of the stored locus sample (motif_regions.qs), sparse, for the
# loci-as-rows view. The page reads the first n = floor(cap / libraries) loci from the indexed
# collection coverage on request (seconds with cached pages, minutes without); with the product any
# subset whose n is within the stored loci is a filter + sum. Requests beyond it are computed live.

#' Register the meta-loci products (called once by the app's product registration)
#' @return character, the registered ids, invisibly
#' @keywords internal
rc_register_metaloci_products <- function() {
  # schema = NULL: the live fallback returns the requested matrix, not the stored table; the layout
  # (Run + r<row> columns) is validated by metalocus_counts_get() and reported as status "schema".
  rc_product_register("metaloci_library_matrix", "metaloci_library_matrix_%s.fst", scope = "collection",
                      version = 1L, schema = NULL, format = "fst",
                      description = paste("Stored motif table of one anchor, library-major: Run + one column per",
                                          "position row (summed P-sites); Meta-loci page, any subset / window"))
  rc_product_register("metaloci_stored_loci", "metaloci_stored_loci_%s.fst", scope = "collection",
                      version = 1L, schema = NULL, format = "fst",
                      description = paste("P-sites per locus x position x library (sparse) of the first loci of",
                                          "the stored locus sample of one anchor; Meta-loci loci-as-rows view"))
  invisible(c("metaloci_library_matrix", "metaloci_stored_loci"))
}

metalocus_products_registered <- function() {
  all(c("metaloci_library_matrix", "metaloci_stored_loci") %in% ls(.rc_products)) || {
    rc_register_metaloci_products(); TRUE
  }
}

#' Position columns of the library-major matrix product
#' @param rows integer, rows of the motif table
#' @keywords internal
metalocus_matrix_columns <- function(rows) paste0("r", rows)

#' Library-major table of one stored motif table (the value of `metaloci_library_matrix`)
#' @param file character, meta_collection_table_<anchor>.fst
#' @return data.table(Run, r1 .. r<rows>), rows in the column order of the motif table
#' @keywords internal
metalocus_matrix_table <- function(file) {
  tab <- fst::read_fst(file)
  m <- t(as.matrix(tab))
  storage.mode(m) <- "double"
  out <- data.table::as.data.table(m)
  data.table::setnames(out, metalocus_matrix_columns(seq_len(ncol(m))))
  out[, Run := names(tab)]
  data.table::setcolorder(out, "Run")
  out[]
}

#' Parameters stored in the manifest of `metaloci_library_matrix`
#' @keywords internal
metalocus_matrix_params <- function(n_positions) {
  list(n_positions = as.integer(n_positions), layout = "Run + r<row of the motif table>, double")
}

#' Counts of a stored anchor for the Meta-loci page: precomputed when possible, else read live
#'
#' Same value as `metalocus_read(file, runs, window, anchor)` in both cases (same matrix, same
#' dimnames, same error when no library matches). Provenance: `rc_product_info()` of the result.
#' @param collection_dir character or NULL, the collection directory (resFolder of the collection)
#' @inheritParams metalocus_read
#' @return numeric matrix, libraries x positions, with attribute "rc_product"
#' @details `options(RiboCrypt.metaloci_matrix_min_ratio =)` (default 4.5): the product is read when
#'  the request has at least this many libraries per window position; 0 = always when it is a hit.
#' @keywords internal
metalocus_counts_get <- function(collection_dir, file, anchor, runs, window) {
  metalocus_products_registered()
  id <- "metaloci_library_matrix"
  live <- function() metalocus_read(file, runs, window, anchor)
  st <- rc_product_status(id, collection_dir, anchor)
  n <- if (st$status == "hit") suppressWarnings(as.integer(st$manifest$params$n_positions)) else NA_integer_
  cols <- NULL
  if (length(n) == 1L && !is.na(n) && n > 0L) {
    # same window rule as metalocus_read()
    pos <- metalocus_positions(n, anchor)
    window <- sort(pmin(pmax(as.integer(window), min(pos)), max(pos)))
    rows <- match(window, pos)
    cols <- c("Run", metalocus_matrix_columns(rows[1]:rows[2]))
  }
  # Both paths give the same matrix, so the cheaper one is taken: the product reads every library
  # for the window's columns (about 0.15 ms per position column), the motif table one fst column
  # per library (about 0.035 ms each); small subsets with wide windows are faster read directly
  # (measured on the human collection, leadC/METALOCI_PROFILE.md).
  ratio <- getOption("RiboCrypt.metaloci_matrix_min_ratio", 4.5)
  if (!is.null(cols) && length(runs) < ratio * (length(cols) - 1L)) {
    t0 <- proc.time()[["elapsed"]]
    m <- live()
    return(rc_product_tag(m, list(id = id, key = anchor, source = "live", status = "hit",
                                  reason = "small subset, direct read is faster", built_at = st$built_at,
                                  path = st$path, seconds = proc.time()[["elapsed"]] - t0)))
  }
  value <- rc_product_get(id, collection_dir, key = anchor, compute = live, columns = cols, cache = FALSE)
  info <- rc_product_info(value)
  if (!identical(info$source, "precomputed")) return(value)
  t0 <- proc.time()[["elapsed"]]
  why <- if (is.null(cols)) "no position count in the manifest" else metalocus_matrix_layout_check(value, cols)
  if (nzchar(why)) {
    info$status <- "schema"; info$reason <- why; info$source <- "live"
    t0 <- proc.time()[["elapsed"]]
    m <- live()
    info$seconds <- proc.time()[["elapsed"]] - t0
    return(rc_product_tag(m, info))
  }
  runs <- intersect(runs, value$Run)
  if (!length(runs)) stop("None of the selected libraries are in ", basename(file))
  idx <- match(runs, value$Run)
  m <- matrix(unlist(lapply(cols[-1L], function(col) value[[col]][idx]), use.names = FALSE), nrow = length(idx))
  storage.mode(m) <- "double"
  dimnames(m) <- list(runs, as.character(pos[rows[1]:rows[2]]))
  info$seconds <- info$seconds + proc.time()[["elapsed"]] - t0
  rc_product_tag(m, info)
}

metalocus_matrix_layout_check <- function(value, cols) {
  missing <- setdiff(cols, names(value))
  if (length(missing)) return(paste0("missing column(s): ", paste(utils::head(missing, 5L), collapse = ", ")))
  if (!is.character(value$Run)) return("column 'Run' is not character")
  if (anyDuplicated(value$Run)) return("duplicated Run rows")
  num <- vapply(value, is.numeric, logical(1))[-1L]
  if (!all(num)) return(sprintf("column '%s' is not numeric", names(num)[!num][1]))
  ""
}

#' Sparse per-locus table of loci x positions x libraries (the value of `metaloci_stored_loci`)
#'
#' Same reads as metalocus_aggregate() (load_collection_ranges() over the indexed coverage, in the
#' same locus order); only non-zero cells are kept.
#' @param windows GRangesList of equal-width windows with attribute "positions"
#' @param index character, coverage_index.fst
#' @param runs character, Run columns
#' @param chunk integer, loci per read
#' @param progress function(done, total) or NULL
#' @return data.table(locus (integer, index in `windows`), pos (integer, column of the window),
#' run (integer, index in `runs`), count (double)), sorted by locus; attribute "complete" = logical
#' per locus (FALSE: the coverage table did not have the window width, as in metalocus_aggregate())
#' @keywords internal
metalocus_loci_sparse <- function(windows, index, runs, chunk = 20L, progress = NULL) {
  width <- length(attr(windows, "positions"))
  complete <- logical(length(windows))
  parts <- vector("list", length(windows))
  for (start in seq.int(1L, length(windows), by = chunk)) {
    ids <- start:min(start + chunk - 1L, length(windows))
    tabs <- load_collection_ranges(index, windows[ids], columns = runs)
    for (k in seq_along(ids)) {
      m <- as.matrix(tabs[[k]])
      if (nrow(m) != width) next
      m <- m[, runs, drop = FALSE]
      complete[ids[k]] <- TRUE
      nz <- which(m != 0, arr.ind = TRUE, useNames = FALSE)
      parts[[ids[k]]] <- data.table::data.table(locus = rep(ids[k], nrow(nz)), pos = as.integer(nz[, 1L]),
                                                run = as.integer(nz[, 2L]), count = as.numeric(m[nz]))
    }
    if (is.function(progress)) progress(max(ids), length(windows))
  }
  out <- data.table::rbindlist(parts)
  if (!nrow(out)) out <- data.table::data.table(locus = integer(), pos = integer(), run = integer(), count = numeric())
  data.table::setattr(out, "complete", complete)
  out
}

#' Parameters stored in the manifest of `metaloci_stored_loci`
#' @param windows the stored loci (first `n_loci` of motif_regions.qs for the anchor)
#' @param runs character, Run order of the `run` index
#' @param complete logical per locus
#' @keywords internal
metalocus_loci_params <- function(windows, runs, complete) {
  list(n_loci = length(windows), locus_ids = names(windows), complete = complete,
       positions = as.integer(attr(windows, "positions")), runs = as.character(runs),
       loci_digest = digest::digest(lapply(seq_along(windows), function(i) as.character(windows[[i]]))),
       layout = "locus, pos, run (indices), count; non-zero cells, sorted by locus")
}

#' Loci-as-rows aggregate of a stored anchor: precomputed when possible, else aggregated live
#'
#' Same value as `metalocus_aggregate(metalocus_stored_loci(motif_dir, anchor, n_loci), index, groups)`
#' in both cases. The product is used when it holds at least the first `n_loci` loci of the same
#' stored sample and every requested library; otherwise (and on miss / stale) the live path runs.
#' @param collection_dir character or NULL, the collection directory
#' @param motif_dir character, meta_collection_tables directory
#' @param anchor character, motif name
#' @param n_loci integer, loci to use (the page: min(floor(cap / libraries), 2000))
#' @param index character, coverage_index.fst
#' @param groups data.table(Run, group) from metalocus_groups()
#' @return list as metalocus_aggregate(), with attribute "rc_product"; NULL when the collection has
#' no stored loci for the anchor
#' @keywords internal
metalocus_stored_loci_get <- function(collection_dir, motif_dir, anchor, n_loci, index, groups) {
  metalocus_products_registered()
  id <- "metaloci_stored_loci"
  windows <- NULL
  loci <- function() {
    if (is.null(windows)) windows <<- metalocus_stored_loci(motif_dir, anchor, n_loci)
    windows
  }
  live <- function() {
    if (is.null(loci())) return(NULL)
    metalocus_aggregate(loci(), index, groups)
  }
  tag_live <- function(info, why = NULL) {
    if (!is.null(why)) { info$status <- "stale"; info$reason <- why }
    info$source <- "live"
    t0 <- proc.time()[["elapsed"]]
    value <- live()
    if (is.null(value)) return(NULL)
    info$seconds <- proc.time()[["elapsed"]] - t0
    rc_product_tag(value, info)
  }
  st <- rc_product_status(id, collection_dir, anchor)
  info <- list(id = id, key = anchor, source = "precomputed", status = st$status, reason = st$reason,
               built_at = st$built_at, path = st$path, seconds = NA_real_)
  if (st$status != "hit") return(tag_live(info))
  # access-controlled sessions keep the per-library checks of load_collection_ranges()
  if (!is.null(rc_access_context())) return(tag_live(info, "access-controlled session"))
  p <- st$manifest$params
  n_loci <- as.integer(n_loci)
  if (!is.list(p) || is.null(p$n_loci) || is.null(p$runs) || is.null(p$locus_ids)) return(tag_live(info, "no locus list in the manifest"))
  if (n_loci > p$n_loci && p$n_loci < p$n_total %||% Inf) {
    return(tag_live(info, sprintf("needs %d loci, the table holds %d", n_loci, p$n_loci)))
  }
  if (!all(groups$Run %in% p$runs)) return(tag_live(info, "libraries missing in the table"))
  n_use <- min(n_loci, p$n_loci)
  t0 <- proc.time()[["elapsed"]]
  # The loci are the first n of the stored sample, as the live path reads them: motif_regions.qs is
  # an input of the manifest (unchanged since the build, else the status is stale), so the stored
  # ids and positions are used and the region file is not read.
  if (length(p$row_end) != p$n_loci) return(tag_live(info, "no row index in the manifest"))
  to <- max(p$row_end[seq_len(n_use)], 0)
  tab <- tryCatch(if (to > 0) fst::read_fst(st$path, from = 1L, to = to, as.data.table = TRUE) else
    data.table::data.table(locus = integer(), pos = integer(), run = integer(), count = numeric()),
    error = function(e) e)
  if (inherits(tab, "error")) { info$status <- "corrupt"; info$reason <- conditionMessage(tab); return(tag_live(info)) }
  if (!all(c("locus", "pos", "run", "count") %in% names(tab))) {
    info$status <- "schema"; info$reason <- "missing column(s)"; return(tag_live(info))
  }
  value <- metalocus_aggregate_sparse(tab, p$locus_ids[seq_len(n_use)], p$positions, p$runs,
                                      p$complete[seq_len(n_use)], groups)
  info$seconds <- proc.time()[["elapsed"]] - t0
  rc_product_tag(value, info)
}

#' metalocus_aggregate() from the sparse per-locus table
#' @param tab data.table(locus, pos, run, count) of the first loci
#' @param locus_ids character, names of those loci (in stored order)
#' @param positions integer, position of each `pos` index
#' @param runs character, Run of each `run` index
#' @param complete logical per locus
#' @param groups data.table(Run, group)
#' @return list as metalocus_aggregate()
#' @keywords internal
metalocus_aggregate_sparse <- function(tab, locus_ids, positions, runs, complete, groups) {
  width <- length(positions)
  n_loci <- length(locus_ids)
  g <- droplevels(groups$group)
  sel <- match(tab$run, match(groups$Run, runs))   # row of `groups` per cell (NA: not requested)
  keep <- !is.na(sel)
  locus <- tab$locus[keep]; pos <- tab$pos[keep]; count <- tab$count[keep]; sel <- sel[keep]
  acc <- matrix(0, width, nrow(groups))
  per_locus <- array(0, c(n_loci, width, nlevels(g)))
  if (length(count)) {
    # counts are whole numbers, so the order of summation cannot change the result
    cells <- data.table::data.table(lib = (sel - 1) * width + pos,
                                    loc = ((as.integer(g)[sel] - 1) * width + (pos - 1)) * n_loci + locus,
                                    count = count)
    s <- cells[, list(s = sum(count)), by = lib]
    acc[s$lib] <- s$s
    s <- cells[, list(s = sum(count)), by = loc]
    per_locus[s$loc] <- s$s
  }
  counts <- t(acc)
  dimnames(counts) <- list(groups$Run, as.character(positions))
  per_locus <- per_locus[complete, , , drop = FALSE]
  dimnames(per_locus) <- list(locus_ids[complete], as.character(positions), levels(g))
  list(counts = counts, loci = per_locus, locus_ids = locus_ids[complete], positions = positions,
       incomplete = sum(!complete))
}

#' Build the meta-loci products of one collection (builder side: scripts and jobs, never the app)
#'
#' @param collection_dir character, the collection directory (holds meta_collection_tables/)
#' @param out_root character, staging root: products go to `<out_root>/<collection name>/app_products`
#' @param anchors character or NULL (all stored anchors)
#' @param loci integer, loci per anchor for `metaloci_stored_loci` (0 = skip that product)
#' @param index character, coverage_index.fst (needed when loci > 0)
#' @param progress function(text) or NULL
#' @return data.table(product, key, path, seconds, mb)
#' @keywords internal
metalocus_products_build <- function(collection_dir, out_root, anchors = NULL, loci = 0L,
                                     index = file.path(collection_dir, "collection_tables_indexed", "coverage_index.fst"),
                                     products = c("metaloci_library_matrix", "metaloci_stored_loci"),
                                     allow_bio_data = FALSE, progress = NULL) {
  metalocus_products_registered()
  collection_dir <- path.expand(collection_dir)
  dir <- file.path(collection_dir, "meta_collection_tables")
  files <- metalocus_motif_files(dir)
  if (!length(files)) stop("No stored motif tables in ", dir)
  if (!is.null(anchors)) files <- files[names(files) %in% anchors]
  out_dir <- file.path(path.expand(out_root), basename(collection_dir), "app_products")
  say <- function(...) if (is.function(progress)) progress(sprintf(...))
  params_file <- file.path(dir, "motif_params.rds")
  res <- list()
  add <- function(product, key, path, seconds) {
    res[[length(res) + 1L]] <<- data.frame(product = product, key = key, path = path, seconds = seconds,
                                           mb = round(file.size(path) / 1e6, 2))
  }
  if ("metaloci_library_matrix" %in% products) for (a in names(files)) {
    t0 <- proc.time()[["elapsed"]]
    value <- metalocus_matrix_table(files[[a]])
    path <- rc_product_write("metaloci_library_matrix", value, out_dir, key = a,
                             inputs = c(files[[a]], params_file[file.exists(params_file)]), runs = value$Run,
                             params = metalocus_matrix_params(ncol(value) - 1L),
                             seconds = proc.time()[["elapsed"]] - t0, allow_bio_data = allow_bio_data)
    add("metaloci_library_matrix", a, path, proc.time()[["elapsed"]] - t0)
    say("metaloci_library_matrix %s: %d libraries x %d positions, %.1f s", a, nrow(value), ncol(value) - 1L,
        proc.time()[["elapsed"]] - t0)
  }
  regions_file <- file.path(dir, "motif_regions.qs")
  if ("metaloci_stored_loci" %in% products && loci > 0L && file.exists(regions_file)) for (a in names(files)) {
    t0 <- proc.time()[["elapsed"]]
    n_total <- length(read_RDSQS(regions_file)[[a]])
    w <- metalocus_stored_loci(dir, a, loci)
    if (is.null(w)) next
    runs <- fst::metadata_fst(files[[a]])$columnNames
    tab <- metalocus_loci_sparse(w, index, runs, progress = function(done, total) {
      say("metaloci_stored_loci %s: locus %d / %d, %.0f s", a, done, total, proc.time()[["elapsed"]] - t0)
    })
    params <- metalocus_loci_params(w, runs, attr(tab, "complete"))
    params$n_total <- n_total
    # rows of each locus in the (locus-sorted) table, so the first n loci are one contiguous read
    cnt <- tabulate(tab$locus, length(w))
    params$row_end <- cumsum(cnt)
    params$row_start <- params$row_end - cnt + 1L
    data.table::setattr(tab, "complete", NULL)
    path <- rc_product_write("metaloci_stored_loci", tab, out_dir, key = a,
                             inputs = c(regions_file, files[[a]], params_file[file.exists(params_file)]),
                             runs = runs, params = params, seconds = proc.time()[["elapsed"]] - t0,
                             allow_bio_data = allow_bio_data)
    add("metaloci_stored_loci", a, path, proc.time()[["elapsed"]] - t0)
    say("metaloci_stored_loci %s: %d loci, %s non-zero cells, %.1f s", a, length(w), format(nrow(tab), big.mark = ","),
        proc.time()[["elapsed"]] - t0)
  }
  data.table::rbindlist(res)
}
