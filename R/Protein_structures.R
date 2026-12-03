# Utilities or computing coloring scheme based on Ribo-Seq results
valuesToColors <- function(vals) {
  palette <- colorRampPalette(c("blue", "green", "yellow", "orange", "red"), bias = 0.5)(1001)
  palette[(vals / max(vals) * 1000) + 1]
}

protein_struct_render <- function(selectedRegionProfile, structure_file) {
  req(structure_file, selectedRegionProfile)
  suppressWarnings(structure_file %>% NGLVieweR()) %>%
    stageParameters(backgroundColor = "white") %>%
    onRender(fetchJS("sequence_viewer_coloring.js"),
             valuesToColors(selectedRegionProfile))
}

pdb_exists <- function(pdb_file) {
  req(pdb_file())
  file.exists(pdb_file())
}

coordinates_to_pep_id_path <- function(grl_coordinates, linker_dt, pep_dir) {
  stopifnot(is(linker_dt, "data.table"))
  stopifnot(colnames(linker_dt) == c("ID", "coordinates"))
  selected_linker <- linker_dt[coordinates == as.character(grl_coordinates),]
  if (nrow(selected_linker) == 0) {
    print("Translon does not have a peptide linker ID, is there a longer one?")
    return("")
  }
  paths <- pep_id_to_path(selected_linker[1,]$ID, pep_dir)
  return(paths)
}

pep_id_to_path <- function(id, pep_dir) {
  regex_str <- paste0("^", id, "_unrelaxed_rank_001_alphafold2_ptm_.*\\.pdb$")
  pep_dirs <- file.path(pep_dir, c(seq(0:17), paste0("nRNA_", seq(9))), "predictions")
  pep_dirs <- pep_dirs[dir.exists(pep_dirs)]
  paths <- unlist(lapply(pep_dirs, function(x)
    list.files(x, regex_str, full.names = TRUE)), use.names = FALSE)
  if (length(paths) == 0) {
    print("Linker peptide id found, but file does not exist!")
    return("")
  }
  return(paths)
}

protein_struct_plot <- function(selectedRegion, selectedRegionProfile, dynamicVisible,
                                session, structureChoices = list()) {
  req(dynamicVisible(), selectedRegion(), selectedRegionProfile())
  protein_struct_plot_internal(selectedRegion(), session, structureChoices())

}

protein_struct_plot_internal <- function(selectedRegion, session, structureChoices = list()) {
  ns <- session$ns
  print("Rendering protein now")
  widgetCloseBtn <- actionButton(
    ns("dynamicClose"),
    label = icon("times", class = "text-white"),
    class = "btn btn-sm btn-primary",
    style = "width: 100%; background-color: #007bff; border-color: #007bff;",
    title = "Remove protein structure"
  )

  widgetHeader <- tags$div(
    h4(paste("Protein isoform:", sub("_.*", "", basename(selectedRegion)))),
    style = "display: flex; align-items: flex-end; height: 100%;"
  )
  tags$head(tags$style(HTML("
    .selectize-input {
      white-space: normal !important;
      word-wrap: break-word;
    }
  ")))
  names(structureChoices)
  widgetSelector <- selectizeInput(ns("structureViewerSelector"), NULL, structureChoices, width = "100%")

  tagList(
    tags$div(
      style = "border-top: 2px solid black; margin-top: 15px; padding-top: 10px;",
      fluidRow(
        column(5),  # Blank space for padding left
        column(4, widgetHeader),
        column(2),
        column(1, widgetCloseBtn)
      ),
      widgetSelector
    ),
    fluidRow(NGLVieweROutput(ns("dynamic")))
  )
}

protein_clicked_info <- function(selectedRegion, tx, uniprot_id) {
  uorf_clicked <- length(grep("^U[0-9]+$", selectedRegion)) == 1
  translon_clicked <- length(grep("^T[0-9]+$", selectedRegion)) == 1
  if (uorf_clicked) {
    print("- Searching for local uorf protein structure:")
  }
  if (translon_clicked) {
    print("- Searching for local translon protein structure:")
  }
  print(selectedRegion)
  print(paste("In tx:", tx))
  print(paste("Uniprot id:", uniprot_id))
}

#' Per-residue Ribo-seq coverage of the clicked region (CDS, uORF or translon)
#'
#' The browser holds its tracks in two shapes: per-library files / ranges
#' (experiment browser: bigwig paths, GRanges, covRle) or one coverage matrix
#' over the displayed locus (selection groups, observatory collections,
#' explorer datasets; rows = nt of the locus, columns = tracks). Taking
#' `reads[[1]]` of a matrix gave a single number, which ORFik's
#' coveragePerTiling() rejected ("unable to find an inherited method for
#' function 'mcols' for signature x = 'numeric'").
#' @param controls the browser controller list (reads, display_region,
#'  extendLeaders, extendTrailers, customRegions).
#' @param cds GRangesList of CDS.
#' @param selectedRegion name of the clicked region.
#' @param log_scale_protein logical, log2 the counts.
#' @param id page id; other pages than "browser" get a flat profile.
#' @return numeric, in-frame (first codon nt) counts per codon; a flat profile
#'  when the region has no coverage source (non-coding tx, mismatching matrix).
#' @noRd
getCoverageProtein <- function(controls, cds, selectedRegion,
                               log_scale_protein, id) {
  flat <- rep(1, 1e6)
  if (id != "browser") { # For translon table viewer
    return(flat)
  }
  coverage_region <- c(cds, controls$customRegions)
  coverage_region <- coverage_region[names(coverage_region) == selectedRegion]
  if (length(coverage_region) != 1) {
    message("No CDS / custom region named ", selectedRegion, ": structure without Ribo-seq colouring")
    return(flat)
  }
  counts <- protein_region_nt_coverage(controls$reads, coverage_region, controls)
  if (is.null(counts)) return(flat)
  result <- counts[seq.int(1, length(counts), 3)]
  if (log_scale_protein) {
    result <- floor(log2(result))
    result[!is.finite(result)] <- 0
  }
  return(result)
}

#' Per-nt coverage of one region from the browser's reads (any shape)
#' @return numeric per nt of `region` (5' -> 3'), or NULL
#' @noRd
protein_region_nt_coverage <- function(reads, region, controls = list()) {
  if (is.matrix(reads) || is.data.frame(reads)) {
    return(protein_region_matrix_coverage(reads, region, controls))
  }
  first <- if (is.list(reads) && !is(reads, "GRanges")) reads[[1]] else reads
  if (!(is.character(first) || is(first, "GenomicRanges") || is(first, "GAlignments") ||
        is(first, "GAlignmentPairs") || is(first, "covRle") || is(first, "covRleList") ||
        is(first, "RleList"))) {
    message("Unsupported read container for protein colouring: ", class(first)[1])
    return(NULL)
  }
  getRiboProfile(region, first)$count
}

#' Coverage matrix over the displayed locus -> per-nt coverage of `region`
#'
#' The matrix rows are the nt of display_region extended by
#' extendLeaders / extendTrailers (selection_tracks_controller_data,
#' browser_collection_controller_data, explorer_browser_controller_data);
#' all tracks (columns) are summed. Region nt outside the locus get 0.
#' @noRd
protein_region_matrix_coverage <- function(reads, region, controls) {
  locus <- controls$display_region
  if (is.null(locus) || length(locus) != 1) return(NULL)
  ext_l <- controls$extendLeaders
  ext_t <- controls$extendTrailers
  if (is.numeric(ext_l) && length(ext_l) == 1L && !is.na(ext_l) && ext_l != 0)
    locus <- ORFik::extendLeaders(locus, ext_l)
  if (is.numeric(ext_t) && length(ext_t) == 1L && !is.na(ext_t) && ext_t != 0)
    locus <- ORFik::extendTrailers(locus, ext_t)
  mat <- as.matrix(reads)
  storage.mode(mat) <- "double"
  if (nrow(mat) != sum(widthPerGroup(locus, FALSE))) {
    message("Coverage matrix does not match the displayed locus: no Ribo-seq colouring")
    return(NULL)
  }
  per_nt <- rowSums(mat, na.rm = TRUE)
  nt <- unlistGrl(tile1(region, matchNaming = FALSE))
  pos <- GenomicFeatures::pmapToTranscripts(nt, locus[rep(1L, length(nt))])
  idx <- start(pos)
  out <- numeric(length(nt))
  ok <- width(pos) > 0 & idx >= 1 & idx <= length(per_nt)
  out[ok] <- per_nt[idx[ok]]
  out
}
