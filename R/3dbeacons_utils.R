beacon_main_api_url <- function() {
  'https://www.ebi.ac.uk/pdbe/pdbe-kb/3dbeacons/api/uniprot/summary/'
}

alphafold_main_dir <- function() "https://alphafold.ebi.ac.uk/files/"

get_protein_structure <- function(gene_name_list, selectedRegion, selectedTX, region_dir,
                                  protein_structure_dir, df, customRegions,
                                  ref_folder = dirname(protein_structure_dir)) {
  print("Selecting local or online pdb")
  # 1. Structure cache of the reference (<ref>/protein_structures/index.csv: CDS proteins, translons)
  cached <- structure_cache_lookup(ref_folder, selectedRegion)
  if (length(cached)) {
    rc_access_reference(df)
    message("Structure from cache: ", paste(names(cached), collapse = ", "))
    attr(cached, "selected") <- cached[[1]]
    return(cached)
  }
  uniprot_id <- if (NROW(gene_name_list) && "uniprot_id" %in% names(gene_name_list))
    gene_name_list[gene_name_list$value == selectedRegion]$uniprot_id else NULL
  uniprot_id <- uniprot_id[!is.na(uniprot_id)]

  # TODO wrap this in a general fetches
  protein_clicked_info(selectedRegion, selectedTX, uniprot_id)
  online <- length(uniprot_id) > 0 && isTruthy(uniprot_id[1])
  pdb_files <- NULL
  if (online) {
    pdb_files <- try(get_protein_structure_online(uniprot_id[1]), silent = TRUE)
  }

  online <- isTruthy(pdb_files)
  if (online) {
    res <- pdb_files
    print("Structure searched online")
  } else {
    res <- get_protein_structure_local_on_disk(selectedRegion,
                                               region_dir, protein_structure_dir,
                                               df, customRegions)
    print("Structure searched local")
  }
  print(res)

  # if (is.null(input$structureViewerSelector)) {
  #   head(structure_variants())
  # } else input$structureViewerSelector
  print(paste("Selected variant: ", head(res, 1)))
  attr(res, "selected") <- head(res, 1)
  return(res)
}

#' Download pdb by uniprot id
#' @param uniprot_id character vector of UniProt identifiers.
#' @return character vector of downloaded structure file paths.
get_protein_structure_online <- function(uniprot_id) {
  results <- get_protein_structure_urls(uniprot_id)
  if (!length(results)) return(character())
  tempfiles <- make_tempfile_paths_for_protein_structures(results)
  responses <- download_protein_structures_by_url(tempfiles, results)
  ok <- vapply(responses, function(r) inherits(r, "response") && httr::status_code(r) == 200L, logical(1))
  if (any(!ok)) message("Structure download failed: ", paste(results[!ok], collapse = ", "))
  return(tempfiles[ok])
}

get_protein_structure_urls <- function(uniprot_id) {
  print("Fetching protein structure URLs..")
  model_urls <-
    fetch_summary(uniprot_id) %>%
    model_urls_from_summary()
  # mmCIF is kept: AlphaFold DB v6 no longer serves .pdb files (403) and the viewer reads mmCIF
  return(model_urls)
}

#' Fetch summary of uniprot id from provider
#' @param qualifier uniprot ids
#' @param provider "pdbe", alternatives: "alphafold", "all"
#' @return a character of json
#' @importFrom RCurl getURI
#' @importFrom jsonlite fromJSON
fetch_summary <- function(qualifier, provider = "alphafold") {
  provider_url <-
  if (provider == "all") {
    stop("This does not work yet!")
    ""
  } else paste0("?provider=", provider)
  summary <- stringr::str_interp(
    paste0(beacon_main_api_url(), "${qualifier}", ".json", provider_url),
    list(qualifier = qualifier)
  ) %>% RCurl::getURI()
  error_codes <- "502 Bad gateway|503 Service Temporarily Unavailable"
  if (grepl(error_codes, summary, ignore.case = TRUE)) {
    warning("Protein structure Provider webpage is down for the moment!")
    summary <- "{}"
  }

  jsonlite::fromJSON(summary)
}

make_tempfile_paths_for_protein_structures <- function(results) {
  model_labels <- mapply(
    function(x) {
      str_sub(x, start = gregexpr("/", x) %>% unlist() %>% last() + 1)
    },
    results
  )
  model_paths <- tempfile(pattern = rep("structure", length(model_labels)))
  model_paths <- paste0(model_paths, ".", file_ext(results))
  result <- model_paths
  names(result) <- model_labels
  return(result)
}

download_protein_structures_by_url <- function(tempfiles, results) {
  print("Fetching structures..")
  tmp_paths <- unname(tempfiles)
  names(tmp_paths) <- results
  lapply(results, function(x) {
    tryCatch(httr::GET(x, httr::write_disk(tmp_paths[x], overwrite = TRUE), httr::timeout(20)),
             error = function(e) NULL)
  })
}

get_protein_structure_local_on_disk <- function(selectedRegion, region_dir,
                                                protein_structure_dir, df,
                                                customRegions) {
  rc_access_reference(df)
  paths <- character()
  if (!isTruthy(selectedRegion)) return(paths)
  pdb_input <- grepl("\\.pdb$", selectedRegion)
  uorf_clicked <- length(grep("^U[0-9]+$", selectedRegion)) == 1
  translon_clicked <- length(grep(translon_name_regex(), selectedRegion)) == 1
  if (pdb_input) {
    rc_access_path(selectedRegion, protein_structure_dir)
    paths <- selectedRegion
  } else if (uorf_clicked) {
    if (!is.null(rc_access_context())) rc_access_path(region_dir, protein_structure_dir)
    paths <- list.files(region_dir, full.names = TRUE)
    paths <- paths[grep(paste0("^uorf_",selectedRegion, ".pdb$"), basename(paths))]
    if (length(paths) == 0) warning("No local protein structure for this uORF!")
  } else if (translon_clicked) {
    selected_grl <- customRegions
    selected_as_coord <- as.character(selected_grl[names(selected_grl) == selectedRegion])
    paths <- translon_structure_from_linker(selected_as_coord, refFolder(df), protein_structure_dir)
    if (!nzchar(paths[1])) return("")
  } else {
    paths <- paths[-grep("uorf", paths)] # Remove uorf structures
  }

  path_labels <- mapply(
    function(x) {
      str_sub(x, start = gregexpr("/", x) %>% unlist() %>% last() + 1)
    },
    basename(paths)
  )
  result <- paths
  names(result) <- path_labels
  result
}

#' Structure model of a predicted translon via the peptide linker
#'
#' `<ref>/predicted_translons/predicted_translons_with_sequence_pep_linker.fst` (columns ID, coordinates;
#' extra columns allowed) maps translon coordinates to peptide ids, which map to model files
#' (`pep_id_to_path()`). Species without a linker, linkers without an ID column, unreadable linkers,
#' coordinates without a peptide id and ids without a model all give "" (shown as "Structure not
#' computed yet"), never an error.
#' @param coordinates character(1), translon coordinates as in the linker ("1:924167-924283:+")
#' @param ref_folder reference folder of the organism
#' @param pep_dir protein_structure_predictions directory of the reference
#' @return character, model paths, or ""
#' @noRd
translon_structure_from_linker <- function(coordinates, ref_folder, pep_dir) {
  linker_file <- file.path(ref_folder, "predicted_translons",
                           "predicted_translons_with_sequence_pep_linker.fst")
  if (length(coordinates) != 1L || is.na(coordinates) || !file.exists(linker_file)) {
    message("No translon peptide linker for this organism / region: structure not computed")
    return("")
  }
  linker_dt <- tryCatch(fst::read_fst(linker_file, columns = intersect(c("ID", "coordinates"),
                                                                       fst::metadata_fst(linker_file)$columnNames),
                                      as.data.table = TRUE),
                        error = function(e) { message("Translon linker unreadable: ", conditionMessage(e)); NULL })
  if (is.null(linker_dt)) return("")
  coordinates_to_pep_id_path(coordinates, linker_dt, pep_dir)
}

model_identifiers_from_summary <- function(data) {
  data$model_identifiers
}

model_categories_from_summary <- function(data) {
  data$model_category
}

model_urls_from_summary <- function(data) {
  data$structures$summary$model_url
}

model_formats_from_summary <- function(data) {
  data$model_format
}

entity_identifiers_from_summary <- function(data) {
  mapply(function (x) {
    x$identifier
  },
  data$structures$summary$entities)
}

entity_identifier_categories_from_summary <- function(data) {
  mapply(function (x) {
    x$identifier_category
  },
  data$structures$summary$entities)
}

chain_ids_from_summary <- function(data) {
  mapply(function (x) {
    x$chain_ids
  },
  data$structures$summary$entities)
}
