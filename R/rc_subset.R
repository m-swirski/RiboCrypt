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
#' @return an object of class c("rc_subset", "explorer_dataset"). `groups` is sorted by
#' name (the hash is order free); `order` keeps the display order given by the caller.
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
  x$order <- names(groups)
  class(x) <- c("rc_subset", class(x))
  x
}

#' @keywords internal
is_rc_subset <- function(x) inherits(x, "rc_subset")

#' Group names in display order (old objects without `order` fall back to name order)
#' @keywords internal
rc_subset_group_names <- function(x) {
  o <- x$order
  if (is.null(o) || !setequal(o, names(x$groups))) names(x$groups) else o
}

#' Run ids of a subset, in display order of the groups
#' @keywords internal
rc_subset_runs <- function(x) unlist(x$groups[rc_subset_group_names(x)], use.names = FALSE)

#' data.table(Run, group) in group display order; group is a factor with that level order
#' @keywords internal
rc_subset_table <- function(x) {
  g <- rc_subset_group_names(x)
  data.table::data.table(Run = rc_subset_runs(x),
                         group = factor(rep(g, lengths(x$groups[g])), levels = g))
}

#' Keep only runs that exist (e.g. in a collection); drops emptied groups, NULL if nothing is left
#' @keywords internal
rc_subset_restrict <- function(x, runs) {
  if (is.null(x)) return(NULL)
  g <- rc_subset_group_names(x)
  groups <- lapply(x$groups[g], intersect, as.character(runs))
  groups <- groups[lengths(groups) > 0L]
  if (!length(groups)) return(NULL)
  if (identical(lengths(groups), lengths(x$groups[g]))) return(x)
  rc_subset(groups, x$organism, source = x$source, label = x$label,
            recipe = x$recipe[setdiff(names(x$recipe), "source")], modality = x$modality)
}

#' NULL subset means all libraries as one group "All"
#' @keywords internal
rc_subset_or_all <- function(x, runs, organism) {
  if (!is.null(x)) return(x)
  rc_subset(list(All = as.character(runs)), organism, source = "all", label = "All")
}

#' Named groups from a metadata table
#'
#' filters = named list(column = allowed values); split = NULL (one group) or a column
#' name (one group per term; groups smaller than `min_libs` -> "Other"). `classes`:
#' "raw" (terms as is), "fig2_priority" (inhibitor priority classes) or "fig2d_stress"
#' (control / stress / mTOR inhibition, Fig. 2D; ignores `split`).
#' @keywords internal
rc_subset_from_metadata <- function(metadata, organism, filters = list(), split = NULL,
                                    min_libs = 1L, label = "Subset", source = "metadata",
                                    classes = "raw") {
  metadata <- as.data.frame(metadata)
  if (identical(classes, "fig2d_stress")) {
    for (column in names(filters)) {
      metadata <- metadata[as.character(metadata[[column]]) %in% unlist(filters[[column]]), , drop = FALSE]
    }
    cls <- explorer_stress_classes(metadata)
    keep <- !is.na(cls)
    groups <- split(as.character(metadata$Run[keep]), cls[keep])
    groups <- groups[intersect(levels(cls), names(groups))]
    groups <- groups[lengths(groups) >= min_libs]
  } else if (is.null(split) || !nzchar(split)) {
    for (column in names(filters)) {
      metadata <- metadata[as.character(metadata[[column]]) %in% unlist(filters[[column]]), , drop = FALSE]
    }
    groups <- stats::setNames(list(as.character(metadata$Run)), label)
  } else {
    groups <- explorer_groups(metadata, split = split, classes = classes, min_libs = min_libs, filters = filters)
    big <- names(groups)[order(-lengths(groups), names(groups))]
    groups <- groups[c(setdiff(big, "Other"), intersect("Other", big))]
  }
  rc_subset(groups, organism, source = source, label = label,
            recipe = list(filters = filters, split = split, min_libs = min_libs, classes = classes))
}

#' User-defined subset from a table or text
#'
#' One Run per line, optional second column = group. Runs not in `known_runs` are dropped
#' and reported in attr(, "unknown").
#' @keywords internal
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

#' Subset from named selections (Observatory UMAP / table selections)
#'
#' Each named selection becomes one group. A run in several selections goes to the
#' smallest one, so a broad selection ("All merged") becomes the remainder group.
#' @param selections named list of character vectors of Run ids
#' @keywords internal
rc_subset_from_selections <- function(selections, organism, label = "Selections", source = "umap") {
  selections <- lapply(selections, function(x) unique(as.character(x)))
  selections <- selections[lengths(selections) > 0L]
  if (!length(selections)) stop("No non-empty selection")
  names(selections) <- make.unique(ifelse(nzchar(names(selections)), names(selections), "Selection"))
  by_size <- names(selections)[order(lengths(selections))]
  taken <- character()
  groups <- list()
  for (nm in by_size) {
    groups[[nm]] <- setdiff(selections[[nm]], taken)
    taken <- c(taken, groups[[nm]])
  }
  rc_subset(groups[names(selections)], organism, source = source, label = label,
            recipe = list(selections = names(selections)))
}

#' Subset from a cluster assignment (e.g. megabrowser k-means), groups "Cluster 1", ...
#' @keywords internal
rc_subset_from_clusters <- function(runs, cluster, organism, label = "Clusters") {
  stopifnot(length(runs) == length(cluster))
  cl <- as.character(cluster)
  nm <- if (all(grepl("^[0-9]+$", cl))) paste("Cluster", cl) else cl
  lev <- unique(nm[order(suppressWarnings(as.numeric(cl)), cl)])
  rc_subset(split(as.character(runs), factor(nm, levels = lev)), organism, source = "cluster", label = label)
}

#' Libraries and studies per group, with a warning for single-study groups
#' @param study_col first existing of these columns counts studies
#' @return data.frame(group, libraries, studies, warning)
#' @keywords internal
rc_subset_summary <- function(x, metadata, study_col = c("BioProject", "study_accession")) {
  g <- rc_subset_group_names(x)
  study_col <- intersect(study_col, names(metadata))
  studies <- if (length(study_col)) {
    s <- as.character(metadata[[study_col[1]]])[match(rc_subset_runs(x), as.character(metadata$Run))]
    vapply(split(s, rc_subset_table(x)$group), function(v) length(unique(v[!is.na(v) & nzchar(v)])), integer(1))
  } else stats::setNames(rep(NA_integer_, length(g)), g)
  data.frame(group = g, libraries = lengths(x$groups[g]), studies = unname(studies[g]),
             warning = ifelse(!is.na(studies[g]) & studies[g] == 1L,
                              "Single study: group differences may be study effects", ""),
             row.names = NULL, stringsAsFactors = FALSE)
}

#' Saved subsets: JSON a user can download and upload again (also the URL payload)
#' @keywords internal
rc_subset_to_json <- function(x) {
  jsonlite::toJSON(list(version = 1L, organism = x$organism, modality = x$modality, label = x$label,
                        source = x$source, order = rc_subset_group_names(x), groups = x$groups),
                   auto_unbox = FALSE)
}

#' @keywords internal
rc_subset_from_json <- function(json, known_runs = NULL) {
  l <- jsonlite::fromJSON(json, simplifyVector = TRUE)
  if (is.null(l$groups) || is.null(l$organism)) stop("Not a RiboCrypt subset file")
  groups <- lapply(l$groups, as.character)
  if (!is.null(l$order) && setequal(l$order, names(groups))) groups <- groups[as.character(l$order)]
  if (!is.null(known_runs)) groups <- lapply(groups, intersect, known_runs)
  modality <- if (is.null(l$modality)) "RFP" else as.character(l$modality)[1]
  rc_subset(groups, as.character(l$organism)[1], source = "saved", label = as.character(l$label)[1],
            modality = modality)
}

#' @export
print.rc_subset <- function(x, ...) {
  cat("RiboCrypt subset '", x$label, "' (", x$organism, ", ", x$source, "): ",
      length(rc_subset_runs(x)), " libraries in ", length(x$groups), " group(s)\n", sep = "")
  n <- lengths(x$groups[rc_subset_group_names(x)])
  cat(paste0("  ", names(n), ": ", n, collapse = "\n"), "\n")
  invisible(x)
}
