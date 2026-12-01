# rc_subset: the one library-subset object passed from the selector to every analysis level
# (single locus, meta-loci, global / differential). It wraps the explorer_dataset contract
# (R/dataset.R): named, disjoint groups of Run ids + organism + the recipe that made them.
#
# Module interface (app v2): every level module is
#   <level>_ui(id)
#   <level>_server(id, subset = reactive(<rc_subset or NULL>), collection = reactive(<ORFik experiment>),
#                  metadata, browser_options)
# and returns list(subset_out = reactive(<rc_subset or NULL>)) so a lasso / table selection made
# inside a level can be sent back to the selector (round trip). Levels never select libraries
# themselves; NULL subset = all libraries of the collection as one group "All".

#' Create a library subset
#' @param groups named list of character vectors of Run ids (disjoint), or a
#' character vector of Run ids (becomes one group named by `label`)
#' @param organism character, scientific name
#' @param source one of "metadata", "umap", "cluster", "saved", "upload", "manual", "all"
#' @param label character, display name of the subset
#' @param recipe list describing how the subset was made (filters, split column, ...)
#' @param modality character, default "RFP"
#' @return an object of class c("rc_subset", "explorer_dataset")
#' @keywords internal
rc_subset <- function(groups, organism, source = "manual", label = "Subset",
                      recipe = list(), modality = "RFP") {
  sources <- c("metadata", "umap", "cluster", "saved", "upload", "manual", "all")
  source <- match.arg(source, sources)
  if (is.character(groups)) groups <- stats::setNames(list(groups), label)
  groups <- lapply(groups, function(x) unique(as.character(x[!is.na(x) & nzchar(x)])))
  groups <- groups[lengths(groups) > 0L]
  if (!length(groups)) stop("A subset needs at least one library")
  x <- explorer_dataset(organism, modality, groups, c(recipe, list(source = source)))
  x$source <- source
  x$label <- label
  class(x) <- c("rc_subset", class(x))
  x
}

is_rc_subset <- function(x) inherits(x, "rc_subset")

rc_subset_runs <- function(x) unlist(x$groups, use.names = FALSE)

# data.table(Run, group), in group order
rc_subset_table <- function(x) {
  data.table::data.table(Run = rc_subset_runs(x),
                         group = rep(names(x$groups), lengths(x$groups)))
}

# Named groups from a metadata table: filters = named list(column = allowed values),
# split = NULL (one group) or a column name (one group per term; rare terms -> "Other").
rc_subset_from_metadata <- function(metadata, organism, filters = list(), split = NULL,
                                    min_libs = 1L, label = "Subset", source = "metadata") {
  metadata <- as.data.frame(metadata)
  if (is.null(split)) {
    for (column in names(filters)) {
      metadata <- metadata[as.character(metadata[[column]]) %in% unlist(filters[[column]]), , drop = FALSE]
    }
    groups <- stats::setNames(list(as.character(metadata$Run)), label)
  } else {
    groups <- explorer_groups(metadata, split = split, classes = "raw", min_libs = min_libs, filters = filters)
  }
  rc_subset(groups, organism, source = source, label = label,
            recipe = list(filters = filters, split = split, min_libs = min_libs))
}

# User-defined subset from a table or text: one Run per line, optional second column = group.
# Runs not in `known_runs` are dropped and reported in attr(, "unknown").
rc_subset_from_text <- function(text, organism, known_runs = NULL, label = "Uploaded subset",
                                source = "upload") {
  lines <- trimws(unlist(strsplit(paste(text, collapse = "\n"), "\r?\n")))
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  parts <- strsplit(lines, "[,;\t ]+")
  run <- vapply(parts, `[`, character(1), 1L)
  group <- vapply(parts, function(p) if (length(p) > 1L) paste(p[-1L], collapse = " ") else label, character(1))
  header <- tolower(run) %in% c("run", "runs", "library", "sample")
  run <- run[!header]; group <- group[!header]
  keep <- !duplicated(run)
  run <- run[keep]; group <- group[keep]
  unknown <- character()
  if (!is.null(known_runs)) {
    unknown <- run[!run %in% known_runs]
    group <- group[run %in% known_runs]; run <- run[run %in% known_runs]
  }
  x <- rc_subset(split(run, factor(group, levels = unique(group))), organism, source = source,
                 label = label, recipe = list(n_input = length(lines)))
  attr(x, "unknown") <- unknown
  x
}

# Saved subsets: JSON a user can download and upload again (also the URL payload).
rc_subset_to_json <- function(x) {
  jsonlite::toJSON(list(version = 1L, organism = x$organism, modality = x$modality, label = x$label,
                        source = x$source, groups = x$groups), auto_unbox = FALSE)
}

rc_subset_from_json <- function(json, known_runs = NULL) {
  l <- jsonlite::fromJSON(json, simplifyVector = TRUE)
  groups <- lapply(l$groups, as.character)
  if (!is.null(known_runs)) groups <- lapply(groups, intersect, known_runs)
  rc_subset(groups, as.character(l$organism)[1], source = "saved", label = as.character(l$label)[1],
            modality = as.character(l$modality)[1])
}

#' @export
print.rc_subset <- function(x, ...) {
  cat("RiboCrypt subset '", x$label, "' (", x$organism, ", ", x$source, "): ",
      length(rc_subset_runs(x)), " libraries in ", length(x$groups), " group(s)\n", sep = "")
  n <- lengths(x$groups)
  cat(paste0("  ", names(n), ": ", n, collapse = "\n"), "\n")
  invisible(x)
}
