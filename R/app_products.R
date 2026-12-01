# Precomputed collection products read by the app v2 modules (massiveNGSpipe collection product
# registry, COLLECTION_PRODUCTS.md, 2026-12-01). Every product is looked up in the collection
# directory first (`<collection>/app_products/<file>`) and in an option second, so a staged build
# can be tested without touching the collection.

#' Directory of the app products of a collection
#' @param collection_dir character, the collection directory (resFolder of all_samples-<Org>)
#' @keywords internal
rc_app_products_dir <- function(collection_dir) file.path(collection_dir, "app_products")

#' Resolve a collection product file
#'
#' @param collection_dir character or NULL, the collection directory
#' @param file character, file name inside `<collection>/app_products/`
#' @param option NULL, a file path, a directory holding `file`, or a vector of those named by
#' collection (option override, used when the collection has no such product)
#' @param collection_name character, name of the collection (selects a named option entry)
#' @return existing file path or NULL
#' @keywords internal
rc_collection_product_path <- function(collection_dir, file, option = NULL,
                                       collection_name = if (!is.null(collection_dir)) basename(collection_dir)) {
  if (!is.null(collection_dir) && length(collection_dir) == 1L && !is.na(collection_dir)) {
    p <- file.path(rc_app_products_dir(collection_dir), file)
    if (file.exists(p)) return(p)
  }
  if (is.null(option) || !length(option) || !is.character(option)) return(NULL)
  if (!is.null(names(option))) option <- option[names(option) == collection_name]
  if (length(option) != 1L || is.na(option)) return(NULL)
  p <- path.expand(option)
  if (dir.exists(p)) p <- file.path(p, file)
  if (file.exists(p) && !dir.exists(p)) p else NULL
}

#' Collection directory of an ORFik collection experiment, or NULL
#' @keywords internal
rc_collection_dir <- function(df) {
  if (is.null(df)) return(NULL)
  tryCatch(ORFik::resFolder(df), error = function(e) NULL)
}

#' Message shown when a product is missing
#' @param product character, product id of the registry
#' @param option character, option name of the override
#' @keywords internal
rc_missing_product_message <- function(product, option) {
  sprintf(paste("The precomputed product '%s' is not available for this collection: build it with",
                "massiveNGSpipe::collection_products_update(<collection>, products = \"%s\")",
                "or point options(%s = <file>) at a staged copy."), product, product, option)
}
