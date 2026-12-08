# Per-species metadata of the reference folders (species_info.csv, one row per reference folder; written by
# massiveNGSpipe / the w128 generator: binomial, display and common name, taxid, kingdom / group, lineage,
# genetic codes, strain, assembly, annotation, organelles, composite parts, name status).
# The file sits next to the annotation of each experiment: dirname(<gff of the experiment header>)/species_info.csv,
# so the same rule works on the processing mount (~/livemount/Bio_data) and in the live container (~/Bio_data).
# Read once per process per catalog (app memo). Missing files give NA rows: callers keep their old behaviour.
#
# Options:
#  - RiboCrypt.species_info = FALSE: do not read the files (all rows NA)
#  - RiboCrypt.species_info_dir = <dir>: read <dir>/<reference folder>/species_info.csv instead (development
#    against a dry run)

#' Columns of species_info.csv (all read as character)
#' @keywords internal
rc_species_info_columns <- function() {
  c("folder", "scientific_name", "display_name", "common_name", "species_taxid", "ncbi_scientific_name", "rank",
    "kingdom", "domain", "group", "phylum", "class", "order", "family", "genus", "lineage", "genetic_code",
    "mito_genetic_code", "plastid_genetic_code", "strain", "sheet_taxids", "assembly_accession", "assembly_name",
    "annotation_source", "annotation_release", "genome_file", "gtf_file", "n_sequences", "genome_size_bp",
    "organelle_sequences", "organelle_notes", "star_index", "composite_parts", "name_status", "planned_folder",
    "notes", "source", "updated")
}

#' Read one species_info.csv
#' @param file path
#' @return one-row data.table with rc_species_info_columns() (character, "" -> NA), or NULL if the file is
#'  missing or unreadable
#' @keywords internal
rc_species_info_read <- function(file) {
  if (!length(file) || is.na(file) || !file.exists(file)) return(NULL)
  x <- tryCatch(data.table::fread(file, colClasses = "character", na.strings = c("", "NA"), nrows = 1L,
                                  showProgress = FALSE),
                error = function(e) NULL, warning = function(w) NULL)
  if (is.null(x) || !nrow(x)) return(NULL)
  cols <- rc_species_info_columns()
  for (col in setdiff(cols, names(x))) x[, (col) := NA_character_]
  x[, cols, with = FALSE]
}

#' Reference folder (annotation directory) of an experiment from its CSV header
#' @param name experiment name
#' @param exp_dir directory of the experiment CSVs
#' @return character(1) directory or NA
#' @keywords internal
rc_experiment_reference_dir <- function(name, exp_dir) {
  file <- file.path(exp_dir, paste0(name, ".csv"))
  if (!file.exists(file)) return(NA_character_)
  head <- tryCatch(readLines(file, n = 3L, warn = FALSE), error = function(e) character())
  gff <- grep('^"?gff"?,', head, value = TRUE)[1]
  if (is.na(gff)) return(NA_character_)
  path <- gsub('"', "", strsplit(gff, ",", fixed = TRUE)[[1]][2], fixed = TRUE)
  if (is.na(path) || !nzchar(path)) NA_character_ else dirname(path)
}

#' Species info of the organisms of an experiment catalog
#'
#' For each organism one experiment is used (its merged track first): its reference folder comes from the
#' gff path in the experiment header, and `species_info.csv` of that folder is read. Without a readable
#' header the folder is guessed from the organism name (lower case, spaces to "_") under the ORFik
#' reference directory. Cached per process (catalog + directories).
#' @param all_exp data.table of experiments (columns name, organism)
#' @param exp_dir directory of the experiment CSVs (default ORFik::config()[["exp"]])
#' @param info_dir NULL, or a directory holding <folder>/species_info.csv (option RiboCrypt.species_info_dir)
#' @param ref_dir reference directory for the folder guess (default ORFik::config()[["ref"]])
#' @return data.table, one row per organism: organism, info_found (logical), then rc_species_info_columns()
#' @export
#' @examples
#' \dontrun{
#' rc_species_info(ORFik::list.experiments(validate = FALSE))
#' }
rc_species_info <- function(all_exp, exp_dir = rc_config_dir("exp"),
                            info_dir = getOption("RiboCrypt.species_info_dir"), ref_dir = rc_config_dir("ref")) {
  org <- as.character(all_exp$organism)
  orgs <- sort(unique(org[!is.na(org) & nzchar(org)]))
  enabled <- !isFALSE(getOption("RiboCrypt.species_info", TRUE))
  key <- rlang::hash(list(orgs, as.character(all_exp$name), exp_dir, info_dir, ref_dir, enabled))
  rc_app_memo(key, rc_species_info_build(all_exp, orgs, exp_dir, info_dir, ref_dir, enabled),
              store = "species_info", max_n = 4L)
}

#' @rdname rc_species_info
#' @param orgs unique organisms
#' @param enabled logical, read the files
#' @keywords internal
rc_species_info_build <- function(all_exp, orgs, exp_dir, info_dir, ref_dir, enabled = TRUE) {
  cols <- rc_species_info_columns()
  empty_row <- function() data.table::as.data.table(stats::setNames(rep(list(NA_character_), length(cols)), cols))
  rows <- lapply(orgs, function(o) {
    row <- NULL
    if (enabled) {
      e <- as.character(all_exp$name[!is.na(all_exp$organism) & all_exp$organism == o])
      e <- e[order(!grepl("^all_merged-", e), e)]
      dir <- NA_character_
      for (name in utils::head(e, 3L)) {
        if (is.null(exp_dir) || is.na(exp_dir)) break
        dir <- rc_experiment_reference_dir(name, exp_dir)
        if (!is.na(dir)) break
      }
      if (is.na(dir) && !is.null(ref_dir) && !is.na(ref_dir)) dir <- file.path(ref_dir, gsub(" ", "_", tolower(o)))
      if (!is.na(dir)) {
        file <- if (!is.null(info_dir)) file.path(info_dir, basename(dir), "species_info.csv")
                else file.path(dir, "species_info.csv")
        row <- rc_species_info_read(file)
      }
    }
    found <- !is.null(row)
    if (!found) row <- empty_row()
    cbind(data.table::data.table(organism = o, info_found = found), row)
  })
  if (!length(rows)) return(cbind(data.table::data.table(organism = character(), info_found = logical()),
                                  empty_row()[0]))
  data.table::rbindlist(rows, use.names = TRUE)
}

#' ORFik config directory, NA when the config cannot be read
#' @param type "exp" or "ref"
#' @keywords internal
rc_config_dir <- function(type) {
  tryCatch(path.expand(unname(ORFik::config()[[type]])), error = function(e) NA_character_)
}

#' Display name per organism: species_info display_name, else the old home page label
#' @param organism character
#' @param info rc_species_info() table or NULL
#' @return character, same length
#' @keywords internal
rc_species_display <- function(organism, info = NULL) {
  out <- rc_home_host(organism)
  if (is.null(info) || !nrow(info)) return(out)
  i <- match(organism, info$organism)
  d <- info$display_name[i]
  ok <- !is.na(d) & nzchar(d) & !(info$kingdom[i] %in% "Composite")
  out[ok] <- d[ok]
  out
}
