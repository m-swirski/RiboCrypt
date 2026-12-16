# Product contract of app v2 (phase 3, workstream C): one API for every precomputed table the app
# reads, with an automatic live fallback.
#
#   rc_product_register(id, file, scope, version, schema, format)     declare a product
#   rc_product_get(id, collection_dir, key, compute = <fallback fn>)  read it, or compute it live
#   rc_product_write(id, value, root, key, inputs, runs, params)      builder side (scripts, jobs)
#   rc_product_status(...) / rc_product_info(x) / rc_product_badge(x) state for the UI
#
# The manifest is the one of the massiveNGSpipe collection product registry
# (collection_products.R: `.<id>.manifest.rds` next to the output, a list with id, version, params,
# runs_digest, inputs = data.table(path, size, mtime), built_at, seconds, outputs), so a product
# built by `massiveNGSpipe::collection_products_update()` is read by this contract unchanged. Two
# optional fields are added: `key` (per-study / per-anchor products hold one file per key, manifest
# `.<id>__<key>.manifest.rds`) and `schema` (columns and classes at build time).
#
# A product is used only when it is a HIT: file present, manifest present, registry version equal,
# parameters / Run list equal when the caller passes them, every input file unchanged (size and
# mtime; for a shared table with a recorded content fingerprint: the rows / columns the product used,
# see precompute_content.R), readable, and the columns match the registered schema. Anything else (miss, stale,
# corrupt, schema drift) calls `compute` and labels the value "computed live". Live values go to a
# session cache (memory, optional disk directory outside Bio_data); the app never writes products.

.rc_products <- new.env(parent = emptyenv())
.rc_product_state <- new.env(parent = emptyenv())

#' Register a precomputed product
#'
#' @param id character, product id (the massiveNGSpipe registry id when the product is built there)
#' @param file character, output file relative to the product directory; `\%s` is replaced by the
#'  key for products with one file per key (study, anchor)
#' @param scope "collection" (`<collection>/app_products/`) or "study" (`<study>/QC_STATS/`)
#' @param version integer, bumped when the content or its meaning changes (older files are stale)
#' @param schema named character, column -> class ("character", "integer", "numeric" (integer or
#'  double), "logical", "factor", "any"); for rds lists: element -> class. NULL = not checked.
#' @param format "fst" (data.table), "rds" or "qs2" (any R object, faster to read than a compressed rds)
#' @param private logical, the product holds restricted data: `rc_product_get()` refuses to read
#'  or compute it unless `allow_private = TRUE` (set from `experimental_feature_enabled()`)
#' @param description character, one line for the catalog
#' @return the registration, invisibly
#' @keywords internal
rc_product_register <- function(id, file, scope = c("collection", "study"), version = 1L, schema = NULL,
                                format = c("fst", "rds", "qs2"), private = FALSE, description = "") {
  scope <- match.arg(scope); format <- match.arg(format)
  stopifnot(is.character(id), length(id) == 1L, nzchar(id), is.character(file), length(file) == 1L)
  if (!is.null(schema)) stopifnot(is.character(schema), !is.null(names(schema)))
  p <- list(id = id, file = file, scope = scope, version = as.integer(version), schema = schema,
            format = format, private = isTRUE(private), description = description,
            keyed = grepl("%s", file, fixed = TRUE))
  assign(id, p, envir = .rc_products)
  invisible(p)
}

# The package's own products are registered on first use (no .onLoad needed; collate-order free).
rc_register_default_products <- function() {
  if (isTRUE(.rc_product_state$registered)) return(invisible())
  .rc_product_state$registered <- TRUE
  for (f in c("rc_register_differential_products", "rc_register_metaloci_products", "rc_register_stability_products",
              "rc_register_te_atlas_products", "rc_register_adopted_products",
              "rc_register_ortholog_products")) {
    fn <- get0(f, mode = "function")
    if (!is.null(fn)) fn()
  }
  invisible()
}

#' Registered products
#' @param id character or NULL (all)
#' @return one registration, or a data.table of all
#' @keywords internal
rc_products <- function(id = NULL) {
  rc_register_default_products()
  if (!is.null(id)) {
    p <- get0(id, envir = .rc_products, inherits = FALSE)
    if (is.null(p)) stop("Unknown product '", id, "': register it with rc_product_register()")
    return(p)
  }
  ids <- sort(ls(.rc_products))
  data.table::rbindlist(lapply(ids, function(i) {
    p <- get(i, envir = .rc_products)
    data.table::data.table(id = p$id, scope = p$scope, file = p$file, version = p$version, format = p$format,
                           private = p$private, columns = length(p$schema), description = p$description)
  }))
}

#' Directories searched for a product, in order
#'
#' The real location first (`<collection>/app_products` or `<study>/QC_STATS`), then the staging
#' root `options(RiboCrypt.product_root =)`: a directory holding `<collection name>/app_products`
#' (or `<study name>/QC_STATS`), or a vector of such roots named by collection.
#' `options(RiboCrypt.product_root_first = TRUE)` searches the staging root first.
#' @param dir character or NULL, collection directory (scope collection) or study directory
#' @param scope "collection" or "study"
#' @param root staging root(s), see above
#' @return character vector of directories (may be empty)
#' @keywords internal
rc_product_dirs <- function(dir, scope = "collection", root = getOption("RiboCrypt.product_root"),
                            root_first = isTRUE(getOption("RiboCrypt.product_root_first", FALSE))) {
  sub <- if (identical(scope, "study")) "QC_STATS" else "app_products"
  ok <- !is.null(dir) && length(dir) == 1L && !is.na(dir) && nzchar(dir)
  real <- if (ok) file.path(path.expand(dir), sub)
  staged <- NULL
  if (ok && is.character(root) && length(root)) {
    name <- basename(path.expand(dir))
    if (!is.null(names(root)) && any(nzchar(names(root)))) root <- root[names(root) %in% c(name, "")]
    if (length(root)) staged <- file.path(path.expand(unname(root)), name, sub)
  }
  unique(if (root_first) c(staged, real) else c(real, staged))
}

rc_product_file <- function(p, key = NULL) {
  if (!p$keyed) return(p$file)
  if (is.null(key) || length(key) != 1L || is.na(key) || !nzchar(key)) stop("Product '", p$id, "' needs a key")
  sprintf(p$file, rc_product_safe_key(key))
}

#' File-name-safe key
#' @keywords internal
rc_product_safe_key <- function(key) gsub("[^A-Za-z0-9._-]+", "_", as.character(key))

#' Manifest path of a product output (massiveNGSpipe convention; keyed products add `__<key>`)
#' @keywords internal
rc_product_manifest_path <- function(output, id, key = NULL) {
  stem <- if (is.null(key)) id else paste0(id, "__", rc_product_safe_key(key))
  file.path(dirname(output), paste0(".", stem, ".manifest.rds"))
}

#' Size + mtime signature of input files (same columns as massiveNGSpipe's)
#' @param paths character, files or directories (listed recursively)
#' @return data.table(path, size, mtime); missing files have NA
#' @keywords internal
rc_product_input_sig <- function(paths) {
  paths <- sort(unique(path.expand(as.character(paths))))
  if (!length(paths)) return(data.table::data.table(path = character(), size = numeric(), mtime = numeric()))
  isdir <- dir.exists(paths)
  if (any(isdir)) paths <- sort(unique(c(paths[!isdir], unlist(lapply(paths[isdir], list.files, recursive = TRUE,
                                                                      full.names = TRUE)))))
  info <- file.info(paths, extra_cols = FALSE)
  data.table::data.table(path = paths, size = as.numeric(info$size), mtime = round(as.numeric(info$mtime), 3))
}

# The processing containers see the storage at ~/livemount/Bio_data, the live app at ~/Bio_data:
# a manifest written in one is checked in the other by trying both spellings of each input path.
rc_product_local_paths <- function(paths) {
  miss <- !file.exists(paths)
  if (!any(miss)) return(paths)
  alt <- ifelse(grepl("/livemount/", paths, fixed = TRUE), sub("/livemount/", "/", paths, fixed = TRUE),
                sub("^(/home/[^/]+)/", "\\1/livemount/", paths))
  use <- miss & file.exists(alt)
  paths[use] <- alt[use]
  paths
}

#' Digest of a Run list (order-independent), as stored in the manifest
#' @keywords internal
rc_product_runs_digest <- function(runs) digest::digest(sort(unique(as.character(runs))))

rc_product_class_ok <- function(x, want) {
  switch(want, any = TRUE, numeric = is.numeric(x), integer = is.integer(x), character = is.character(x),
         logical = is.logical(x), factor = is.factor(x), inherits(x, want))
}

#' Check a value against a registered schema
#' @param value data.frame or list
#' @param schema named character (column -> class) or NULL
#' @return "" when it matches, else the reason
#' @keywords internal
rc_product_schema_check <- function(value, schema) {
  if (is.null(schema)) return("")
  if (!is.list(value)) return("not a table")
  missing <- setdiff(names(schema), names(value))
  if (length(missing)) return(paste0("missing column(s): ", paste(utils::head(missing, 5L), collapse = ", ")))
  bad <- names(schema)[!mapply(function(col, want) rc_product_class_ok(value[[col]], want), names(schema), schema)]
  if (length(bad)) return(sprintf("column '%s' is %s, expected %s", bad[1], class(value[[bad[1]]])[1], schema[[bad[1]]]))
  ""
}

rc_product_read_file <- function(path, format, columns = NULL, rows = NULL) {
  if (format == "fst") {
    if (!is.null(columns)) columns <- intersect(columns, fst::metadata_fst(path)$columnNames)
    if (is.null(rows)) return(fst::read_fst(path, columns = columns, as.data.table = TRUE))
    fst::read_fst(path, columns = columns, from = rows[1], to = rows[2], as.data.table = TRUE)
  } else if (format == "qs2") qs2::qs_read(path, nthreads = 1L) else readRDS(path)
}

rc_product_rows <- function(value, rows) {
  if (is.null(rows) || !is.data.frame(value)) return(value)
  data.table::as.data.table(value)[seq.int(rows[1], min(rows[2], nrow(value)))]
}

#' State of a product for one collection / study (and key): hit, miss, stale, corrupt or schema
#'
#' Does not read the data (the schema of an fst file is checked on its column names; classes are
#' checked on read).
#' @param id character, registered product
#' @param dir character or NULL, collection or study directory
#' @param key character or NULL, key of a keyed product
#' @param runs character or NULL: when given, the manifest's Run list digest must match
#' @param params list or NULL: when given, the manifest's parameters must be identical
#' @param check_inputs logical, re-stat the manifest's input files (size, mtime)
#' @return list(status, reason, path, built_at, manifest)
#' @keywords internal
rc_product_status <- function(id, dir, key = NULL, runs = NULL, params = NULL,
                              check_inputs = isTRUE(getOption("RiboCrypt.product_check_inputs", TRUE))) {
  p <- rc_products(id)
  file <- rc_product_file(p, key)
  dirs <- rc_product_dirs(dir, p$scope)
  first <- NULL
  for (d in dirs) {
    st <- rc_product_status_at(p, file.path(d, file), key, runs, params, check_inputs)
    if (st$status == "hit") return(st)
    if (is.null(first) || (first$status == "miss" && st$status != "miss")) first <- st
  }
  if (is.null(first)) list(status = "miss", reason = "no product directory", path = NA_character_,
                           built_at = NA_character_, manifest = NULL) else first
}

rc_product_status_at <- function(p, path, key, runs, params, check_inputs) {
  out <- function(status, reason = "", man = NULL) {
    list(status = status, reason = reason, path = path,
         built_at = if (is.null(man$built_at)) NA_character_ else as.character(man$built_at), manifest = man)
  }
  if (!file.exists(path)) return(out("miss", "not built"))
  mpath <- rc_product_manifest_path(path, p$id, if (p$keyed) key)
  if (!file.exists(mpath)) return(out("stale", "no manifest"))
  man <- tryCatch(readRDS(mpath), error = function(e) NULL)
  if (!is.list(man)) return(out("corrupt", "unreadable manifest"))
  if (!identical(as.integer(man$version), p$version)) {
    return(out("stale", sprintf("version %s, app expects %s", man$version, p$version), man))
  }
  if (!is.null(params) && !identical(man$params, params)) return(out("stale", "parameters changed", man))
  if (!is.null(runs) && !identical(man$runs_digest, rc_product_runs_digest(runs))) {
    return(out("stale", "libraries changed", man))
  }
  if (check_inputs && NROW(man$inputs)) {
    local <- rc_product_local_paths(man$inputs$path)
    now <- rc_product_input_sig(local)
    now <- now[match(path.expand(local), now$path)]   # manifest order (the signature is sorted by path)
    changed <- which(is.na(now$size) | !(now$size == man$inputs$size & abs(now$mtime - man$inputs$mtime) < 1.5))
    # Rewritten shared tables whose used rows / columns are unchanged (precompute_content.R)
    if (length(changed) && length(man$content)) {
      changed <- changed[!rc_product_content_unchanged(man$content, man$inputs$path[changed], now$path[changed], now[changed])]
    }
    if (length(changed)) {
      return(out("stale", sprintf("%d input file(s) changed since the build, e.g. %s", length(changed),
                                  basename(man$inputs$path[changed[1]])), man))
    }
  }
  if (!is.null(p$schema) && p$format == "fst") {
    cols <- tryCatch(fst::metadata_fst(path)$columnNames, error = function(e) NULL)
    if (is.null(cols)) return(out("corrupt", "unreadable file", man))
    missing <- setdiff(names(p$schema), cols)
    if (length(missing)) return(out("schema", paste0("missing column(s): ", paste(utils::head(missing, 5L), collapse = ", ")), man))
  }
  out("hit", "", man)
}

#' Session cache of live-computed products
#'
#' Memory cache (`options(RiboCrypt.product_cache_mb =)`, default 256 MB, least recently used
#' evicted). With `options(RiboCrypt.product_cache_dir =)` values are also kept on disk between
#' sessions of one app process tree; a directory inside Bio_data is refused (products are published
#' by the pipeline, never by the app).
#' @return a cachem cache
#' @keywords internal
rc_product_cache <- function() {
  dir <- getOption("RiboCrypt.product_cache_dir")
  key <- paste(dir, getOption("RiboCrypt.product_cache_mb", 256))
  if (!identical(.rc_product_state$cache_key, key)) {
    mb <- as.numeric(getOption("RiboCrypt.product_cache_mb", 256))
    mem <- cachem::cache_mem(max_size = mb * 1024^2, evict = "lru")
    if (is.character(dir) && length(dir) == 1L && nzchar(dir)) {
      if (rc_product_is_bio_data(dir)) {
        warning("RiboCrypt.product_cache_dir points into Bio_data: ignored (the app never writes there)", call. = FALSE)
        .rc_product_state$cache <- mem
      } else {
        dir.create(dir, recursive = TRUE, showWarnings = FALSE)
        .rc_product_state$cache <- cachem::cache_layered(mem, cachem::cache_disk(dir, max_size = 4 * mb * 1024^2, evict = "lru"))
      }
    } else .rc_product_state$cache <- mem
    .rc_product_state$cache_key <- key
  }
  .rc_product_state$cache
}

rc_product_is_bio_data <- function(path) {
  grepl("/Bio_data(/|$)", normalizePath(path.expand(path), mustWork = FALSE))
}

rc_product_tag <- function(value, info) {
  if (data.table::is.data.table(value)) data.table::setattr(value, "rc_product", info) else attr(value, "rc_product") <- info
  value
}

#' Get a product: the precomputed file when it is a hit, else the live fallback
#'
#' @param id character, registered product
#' @param dir character or NULL, collection directory (scope collection) or study directory
#' @param key character or NULL, key of a keyed product (study, anchor)
#' @param compute function() returning the same value the builder would store, or NULL (no
#'  fallback: NULL is returned on a miss)
#' @param runs,params optional, see rc_product_status()
#' @param columns character or NULL, fst columns to read (schema columns are always checked on
#'  the file)
#' @param rows integer(2) or NULL, first and last row of an fst table to read (the live value is
#'  cut to the same rows, the session cache keeps the whole table)
#' @param cache logical, keep live values in the session cache
#' @param cache_key any R object identifying the live computation (default: id, dir, key, params, runs)
#' @param allow_private logical, required TRUE for products registered as private
#' @param on_fallback function(status) called before a live computation (progress, notification)
#' @param accept_stale logical, also read a stale file of the current product version (rc_product_stored());
#'  the provenance keeps status "stale" and its reason
#' @return the value, with attribute "rc_product": list(id, key, source = "precomputed" |
#'  "live" | "session cache", status, reason, built_at, path, seconds). Read with rc_product_info().
#' @keywords internal
rc_product_get <- function(id, dir, key = NULL, compute = NULL, runs = NULL, params = NULL, columns = NULL,
                           rows = NULL, cache = TRUE, cache_key = NULL, allow_private = FALSE, on_fallback = NULL,
                           accept_stale = FALSE) {
  p <- rc_products(id)
  if (p$private && !isTRUE(allow_private)) stop("Product '", id, "' is restricted: custom access only")
  st <- rc_product_status(id, dir, key, runs, params)
  info <- list(id = id, key = key, source = "precomputed", status = st$status, reason = st$reason,
               built_at = st$built_at, path = st$path, seconds = NA_real_)
  if (st$status == "hit" || (isTRUE(accept_stale) && rc_product_stored(st, p))) {
    t0 <- proc.time()[["elapsed"]]
    value <- tryCatch(rc_product_read_file(st$path, p$format, columns, rows), error = function(e) e)
    if (inherits(value, "error")) {
      info$status <- "corrupt"; info$reason <- conditionMessage(value)
    } else {
      schema <- p$schema
      if (!is.null(columns) && !is.null(schema)) schema <- schema[names(schema) %in% columns]
      why <- rc_product_schema_check(value, schema)
      if (!nzchar(why)) {
        info$seconds <- proc.time()[["elapsed"]] - t0
        return(rc_product_tag(value, info))
      }
      info$status <- "schema"; info$reason <- why
    }
  }
  if (is.null(compute)) return(NULL)
  ck <- digest::digest(list(id, if (is.null(dir)) NULL else path.expand(dir), key, params,
                            if (!is.null(runs)) rc_product_runs_digest(runs), cache_key, p$version), algo = "xxhash64")
  store <- if (isTRUE(cache)) rc_product_cache()
  if (!is.null(store)) {
    hit <- store$get(ck)
    if (!cachem::is.key_missing(hit)) {
      info$source <- "session cache"
      return(rc_product_tag(rc_product_rows(hit, rows), info))
    }
  }
  if (is.function(on_fallback)) on_fallback(info)
  t0 <- proc.time()[["elapsed"]]
  value <- compute()
  info$seconds <- proc.time()[["elapsed"]] - t0
  info$source <- "live"
  why <- rc_product_schema_check(value, if (is.null(columns)) p$schema else p$schema[names(p$schema) %in% columns])
  if (nzchar(why)) warning("Live value of product '", id, "' does not match its schema: ", why, call. = FALSE)
  if (!is.null(store)) store$set(ck, value)
  rc_product_tag(rc_product_rows(value, rows), info)
}

#' Is there a stored file the app can read: a hit, or a stale file of the current product version?
#'
#' Stale = built with other parameters, libraries or input files (the layout is the same). A file without a
#' manifest or of another product version is not readable. Used where a stored result is shown instead of an
#' expensive live computation (Differential page); the provenance then says "stored ..., not current".
#' @param st list from rc_product_status()
#' @param p product record (rc_products(id))
#' @return logical(1)
#' @keywords internal
rc_product_stored <- function(st, p) {
  identical(st$status, "hit") ||
    (identical(st$status, "stale") && is.list(st$manifest) && identical(as.integer(st$manifest$version), p$version) &&
       isTRUE(file.exists(st$path)))
}

#' Provenance of a value returned by rc_product_get()
#' @keywords internal
rc_product_info <- function(x) attr(x, "rc_product", exact = TRUE)

#' One-line provenance text ("precomputed 2026-12-01" / "computed live: not built")
#' @param info list from rc_product_info() (or the value itself)
#' @keywords internal
rc_product_label <- function(info) {
  if (!is.null(attr(info, "rc_product", exact = TRUE))) info <- rc_product_info(info)
  if (is.null(info)) return("")
  if (identical(info$source, "precomputed")) {
    day <- substr(as.character(info$built_at), 1L, 10L)
    if (identical(info$status, "stale"))  # read with accept_stale: shown, but not what a fit would give now
      return(paste0("stored", if (!is.na(day) && nzchar(day)) paste0(" ", day), ", not current (", info$reason, ")"))
    return(if (is.na(day) || !nzchar(day)) "precomputed" else paste("precomputed", day))
  }
  why <- switch(info$status, miss = "no precomputed table", stale = paste0("precomputed table is stale (", info$reason, ")"),
                corrupt = "precomputed table unreadable", schema = paste0("precomputed table has an old layout (", info$reason, ")"),
                info$reason)
  paste0(if (identical(info$source, "session cache")) "computed live (cached this session): " else "computed live: ", why)
}

#' Small UI badge with the provenance of a product value
#' @param info list from rc_product_info() (or the value itself)
#' @param prefix character, text before the label
#' @return shiny tag
#' @keywords internal
rc_product_badge <- function(info, prefix = NULL) {
  if (!is.null(attr(info, "rc_product", exact = TRUE))) info <- rc_product_info(info)
  if (is.null(info)) return(NULL)
  pre <- identical(info$source, "precomputed") && !identical(info$status, "stale")
  col <- if (pre) "#2e7d5b" else "#a8641a"
  shiny::tags$span(
    class = paste("rc-product-badge", if (pre) "rc-product-precomputed" else "rc-product-live"),
    title = paste0("Product ", info$id, if (!is.null(info$key)) paste0(" [", info$key, "]"),
                   if (is.finite(info$seconds %||% NA_real_)) sprintf(", %.2f s", info$seconds)),
    style = paste0("display:inline-block;font-size:11px;line-height:1.5;padding:0 8px;border-radius:9px;",
                   "border:1px solid ", col, ";color:", col, ";white-space:normal;"),
    shiny::tags$span(style = paste0("display:inline-block;width:6px;height:6px;border-radius:3px;margin-right:5px;",
                                    "vertical-align:middle;background:", col, ";")),
    paste0(prefix, rc_product_label(info)))
}

#' Write a product (builder side: precompute scripts and pipeline jobs, never the app)
#'
#' The value is checked against the schema, written to `<file>.tmp-<pid>` and renamed; the
#' manifest is written last (a crash leaves a file without manifest = stale, never a wrong hit).
#' @param id character, registered product
#' @param value the product (data.frame for fst)
#' @param out_dir character, the product directory itself (`<root>/<collection>/app_products`)
#' @param key character or NULL
#' @param inputs character, input files / directories whose size and mtime decide staleness
#' @param runs character or NULL, the libraries the value was built from
#' @param params list or NULL
#' @param seconds numeric, build time
#' @param allow_bio_data logical, must be TRUE to write under a Bio_data directory (publication)
#' @param content list of rc_product_content_spec(): shared table inputs whose used rows / columns
#'  decide staleness when the file is rewritten (fingerprints are recorded here)
#' @return output path, invisibly
#' @keywords internal
rc_product_write <- function(id, value, out_dir, key = NULL, inputs = character(), runs = NULL, params = NULL,
                             seconds = NA_real_, allow_bio_data = FALSE, compress = 50L, content = NULL) {
  p <- rc_products(id)
  if (rc_product_is_bio_data(out_dir) && !isTRUE(allow_bio_data)) {
    stop("Refusing to write product '", id, "' under Bio_data without allow_bio_data = TRUE")
  }
  why <- rc_product_schema_check(value, p$schema)
  if (nzchar(why)) stop("Product '", id, "' does not match its schema: ", why)
  path <- file.path(path.expand(out_dir), rc_product_file(p, key))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  sig <- rc_product_input_sig(inputs)
  tmp <- paste0(path, ".tmp-", Sys.getpid())
  if (p$format == "fst") fst::write_fst(value, tmp, compress = compress)
  else if (p$format == "qs2") qs2::qs_save(value, tmp) else saveRDS(value, tmp)
  content <- if (length(content)) rc_product_content_record(content)
  after <- rc_product_input_sig(inputs)
  if (!identical(sig$size, after$size) || !identical(sig$mtime, after$mtime)) {
    unlink(tmp)
    stop("An input of product '", id, "' changed during the build: nothing written")
  }
  if (!file.rename(tmp, path)) stop("Could not move ", tmp, " to ", path)
  man <- list(id = id, version = p$version, params = params,
              runs_digest = if (!is.null(runs)) rc_product_runs_digest(runs),
              inputs = sig, built_at = format(Sys.time(), tz = "UTC", usetz = TRUE), seconds = seconds,
              outputs = path, key = key, n_runs = length(unique(runs)), contract = 1L,
              schema = if (is.data.frame(value)) vapply(value, function(x) class(x)[1], character(1)),
              content = content)
  mpath <- rc_product_manifest_path(path, id, if (p$keyed) key)
  mtmp <- paste0(mpath, ".tmp-", Sys.getpid())
  saveRDS(man, mtmp)
  file.rename(mtmp, mpath)
  invisible(path)
}

#' Keys of a keyed product that are built (hit or not) in the product directories
#' @param id character, registered keyed product
#' @param dir character, collection or study directory
#' @return character vector of safe keys
#' @keywords internal
rc_product_keys <- function(id, dir) {
  p <- rc_products(id)
  if (!p$keyed) stop("Product '", id, "' has no key")
  parts <- strsplit(basename(p$file), "%s", fixed = TRUE)[[1]]
  sub <- dirname(p$file)
  quote <- function(s) gsub("([.^$*+?()\\[{|\\\\])", "\\\\\\1", s)
  pattern <- paste0("^", quote(parts[1]), "(.+)", quote(if (length(parts) > 1L) parts[2] else ""), "$")
  dirs <- file.path(rc_product_dirs(dir, p$scope), sub)
  files <- unlist(lapply(dirs[dir.exists(dirs)], list.files, pattern = pattern))
  unique(sub(pattern, "\\1", files))
}
