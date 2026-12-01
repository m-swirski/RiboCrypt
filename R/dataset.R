# Explorer dataset contract and reproducible metadata recipes.
# Class patterns are ordered: the first matching pattern wins.
explorer_fig2_classes <- function() c(
  Lactimidomycin = "ltm|lactim", Harringtonine = "harr",
  Cycloheximide = "chx", `No drug / frozen` = "frozen|none|no_drug",
  Unspecified = "^$|not.?stated|unknown"
)

explorer_groups <- function(metadata, split = "INHIBITOR", classes = "fig2_priority", min_libs = 5L, filters = list()) {
  if (!is.data.frame(metadata) || !"Run" %in% names(metadata)) stop("Metadata must contain Run")
  if (anyNA(metadata$Run) || any(!nzchar(as.character(metadata$Run))) || anyDuplicated(metadata$Run)) stop("Runs must be unique and nonempty")
  if (length(split) != 1L || !is.character(split) || !split %in% names(metadata)) stop("Unknown split column")
  if (length(min_libs) != 1L || is.na(min_libs) || !is.numeric(min_libs) || min_libs < 1 || min_libs != floor(min_libs)) stop("Invalid minimum group size")
  if (!is.list(filters) || (length(filters) && (is.null(names(filters)) || any(!names(filters) %in% names(metadata))))) stop("Invalid filters")
  for (column in names(filters)) metadata <- metadata[!is.na(metadata[[column]]) & as.character(metadata[[column]]) %in% unlist(filters[[column]], use.names = FALSE), , drop = FALSE]
  value <- as.character(metadata[[split]])
  value[is.na(value)] <- ""
  if (identical(classes, "fig2_priority")) {
    if (!tolower(split) %in% c("inhibitor", "inhibitors")) stop("Fig. 2 classes require an inhibitor column")
    classes <- explorer_fig2_classes()
  }
  if (identical(classes, "raw")) {
    group <- value
    group[!nzchar(trimws(group))] <- "Unspecified"
  } else {
    if (is.list(classes)) classes <- unlist(classes, use.names = TRUE)
    if (!is.character(classes) || is.null(names(classes)) || any(!nzchar(names(classes))) || anyDuplicated(names(classes)) || anyNA(classes)) stop("Invalid priority classes")
    group <- rep("Other", length(value)); matched <- rep(FALSE, length(value))
    for (i in seq_along(classes)) {
      hit <- !matched & grepl(classes[[i]], value, ignore.case = TRUE, perl = TRUE)
      group[hit] <- names(classes)[i]; matched <- matched | hit
    }
  }
  if (!length(group)) return(setNames(list(), character()))
  counts <- table(group)
  group[group %in% names(counts)[counts < min_libs]] <- "Other"
  result <- split(as.character(metadata$Run), group)
  lapply(result, sort, method = "radix")
}

explorer_dataset <- function(organism, modality, groups, recipe) {
  groups <- groups[order(names(groups), method = "radix")]
  groups <- lapply(groups, function(x) sort(unique(x), method = "radix"))
  dataset <- structure(list(organism = organism, modality = modality, groups = groups,
                            recipe = recipe, hash = digest::digest(groups, algo = "xxhash64", serialize = TRUE)), class = "explorer_dataset")
  explorer_validate_dataset(dataset)
  dataset
}

explorer_validate_dataset <- function(x) {
  for (field in c("organism", "modality")) if (!is.character(x[[field]]) || length(x[[field]]) != 1L || is.na(x[[field]]) || !nzchar(x[[field]])) stop("Invalid ", field)
  g <- x$groups
  if (!is.list(g) || is.null(names(g)) || anyNA(names(g)) || any(!nzchar(names(g))) || anyDuplicated(names(g)) ||
      any(!vapply(g, function(v) is.character(v) && !anyNA(v) && all(nzchar(v)) && !anyDuplicated(v), logical(1))) || anyDuplicated(unlist(g, use.names = FALSE))) stop("Invalid groups")
  if (!is.list(x$recipe) || !identical(x$hash, digest::digest(g, algo = "xxhash64", serialize = TRUE))) stop("Invalid recipe or hash")
  invisible(TRUE)
}

explorer_recipe_hash <- function(recipe) {
  if (!is.list(recipe)) stop("Recipe must be a list")
  paste0("#Observatory?explorer_recipe=", make_observatory_url_state_param(recipe))
}
explorer_recipe_from_hash <- function(hash) {
  if (!is.character(hash) || length(hash) != 1L || is.na(hash) || !startsWith(hash, "#Observatory?")) return(NULL)
  p <- shiny::parseQueryString(sub("^#Observatory\\?", "", hash))$explorer_recipe
  if (is.null(p)) return(NULL)
  tryCatch({
    raw <- jsonlite::base64_dec(paste0(chartr("-_", "+/", p), strrep("=", (4 - nchar(p) %% 4) %% 4)))
    jsonlite::fromJSON(rawToChar(memDecompress(raw, "gzip")), simplifyVector = TRUE)
  }, error = function(e) NULL)
}

#' Control / stress / mTOR inhibition classes of Fig. 2D (Methods "Megabrowser stratified by condition")
#'
#' Pattern matching on the curated CONDITION, FRACTION and sample_title. Stress pools ER stress,
#' oxidative stress and amino-acid starvation (UV is left out). Libraries with initiation /
#' elongation inhibitors other than CHX, non-cytosolic or IP fractions, and studies without any
#' stress or mTOR-inhibited library are NA (not used).
#' @param metadata data.frame with Run, BioProject, CONDITION, INHIBITOR, FRACTION, sample_title
#' @return factor (levels Control, Stress, mTOR inhibition) per row, NA = not used
#' @keywords internal
explorer_stress_classes <- function(metadata) {
  col <- function(x) if (x %in% names(metadata)) metadata[[x]] else rep(NA_character_, nrow(metadata))
  txt <- tolower(paste(col("CONDITION"), col("FRACTION"), col("sample_title")))
  isr <- paste0("tunicamycin|thapsig|thaps|(^| )tg( |$)|arsenite|aa_starv|amino|starved_aa|met(hionine)?_starv|",
                "_depletion|starved( |$)|(^| )tm( |$)|tuni|er_stress|wt_oxidative|depleted_oxidative|h2o2|(^| )uv( |$)|histidinol")
  mtor <- "torin|rapamycin|rapa( |$)|pp242|ink128|mtorinhibitor"
  control <- grepl("^(wt|control|ctrl|dmso|untreated|mock|vehicle|nc|no_drug|)$", tolower(col("CONDITION"))) |
    grepl("unstressed|ctrl|control|untreated|dmso|vehicle", txt)
  cls <- ifelse(grepl(mtor, txt), "mTOR inhibition",
         ifelse(grepl(isr, txt) & !grepl("isrib|serum|unstressed", txt),
                ifelse(grepl("(^| )uv( |$)", txt) & !grepl("tunicamycin|thaps|tuni|(^| )tm( |$)|(^| )tg( |$)|er_stress|arsenite|h2o2|oxidative", txt),
                       NA_character_, "Stress"),
                ifelse(control, "Control", NA_character_)))
  ok <- !is.na(col("BioProject")) & !grepl("harr|ltm|puro|tig|chl|aniso", col("INHIBITOR")) &
    !grepl("mito|dis|ip$|^ip|ssu", tolower(col("FRACTION")))
  cls[!ok] <- NA_character_
  perturbed <- unique(col("BioProject")[cls %in% c("Stress", "mTOR inhibition")])
  cls[!col("BioProject") %in% perturbed] <- NA_character_
  factor(cls, levels = c("Control", "Stress", "mTOR inhibition"))
}
