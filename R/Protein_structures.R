# Protein structure viewer: NGL (from the NGLVieweR package, loaded lazily in the browser on the
# first structure) driven by inst/structure_viewer/structure_viewer.js. The server sends one message
# per structure (file URL + per-residue tracks); colourings and settings run client side.

#' Viewer colourings offered in the colour menu (value = label)
#' @noRd
structure_viewer_colorings <- function() {
  c(ribo = "Ribo-seq coverage", plddt = "AlphaFold confidence (pLDDT)", sse = "Secondary structure",
    features = "UniProt domains / features", rainbow = "Rainbow N \u2192 C", hydrophobicity = "Hydrophobicity")
}

#' Viewer representations (value = label)
#' @noRd
structure_viewer_styles <- function() {
  c(cartoon = "Cartoon", cartoon_surface = "Cartoon + surface", surface = "Surface", sticks = "Sticks",
    spheres = "Spheres", backbone = "Backbone trace")
}

#' Browser URL of the NGL library shipped with NGLVieweR (registered as a static resource path)
#' @noRd
structure_viewer_ngl_url <- function() {
  lib <- system.file("htmlwidgets", "lib", package = "NGLVieweR")
  dir <- list.files(lib, pattern = "^NGL-", full.names = TRUE)
  dir <- dir[file.exists(file.path(dir, "ngl.js"))]
  if (!length(dir)) stop("NGL library not found in the NGLVieweR package", call. = FALSE)
  dir <- utils::tail(sort(dir), 1L)
  prefix <- paste0("rc-", tolower(basename(dir)))
  shiny::addResourcePath(prefix, dir)
  paste0(prefix, "/ngl.js")
}

#' Dependency of the structure viewer (small JS + CSS; the NGL library itself loads on demand)
#' @noRd
structure_viewer_dependency <- function() {
  htmltools::htmlDependency("rc-structure-viewer", as.character(utils::packageVersion("RiboCrypt")),
                            src = system.file("structure_viewer", package = "RiboCrypt"),
                            script = "structure_viewer.js", stylesheet = "structure_viewer.css",
                            all_files = FALSE)
}

#' Viewer container (toolbar, stage, legend)
#' @param ns namespace function
#' @param variant_selector optional UI (structure variant selector)
#' @noRd
structure_viewer_ui <- function(ns, title = "", variant_selector = NULL) {
  opt <- function(values, selected = NULL) lapply(names(values), function(v)
    tags$option(value = v, selected = if (identical(v, selected)) NA else NULL, values[[v]]))
  tags$div(class = "rcs-root", id = ns("structure_viewer"), `data-ready-input` = ns("structure_viewer_ready"),
    structure_viewer_dependency(),
    tags$div(class = "rcs-head",
      tags$div(class = "rcs-icon", icon("cubes")),
      tags$div(class = "rcs-titles", tags$div(class = "rcs-title", title), tags$div(class = "rcs-sub")),
      actionButton(ns("dynamicClose"), label = NULL, icon = icon("times"), class = "rcs-close",
                   title = "Close protein structure")),
    if (!is.null(variant_selector)) tags$div(class = "rcs-variant", variant_selector),
    tags$div(class = "rcs-toolbar",
      tags$label("Colour", tags$select(class = "rcs-color", opt(structure_viewer_colorings(), "plddt"))),
      tags$label(class = "rcs-log-wrap", style = "display:none", tags$input(type = "checkbox", class = "rcs-log"),
                 "log2"),
      tags$label("Style", tags$select(class = "rcs-style", opt(structure_viewer_styles(), "cartoon"))),
      tags$label("Background", tags$select(class = "rcs-bg",
        opt(c(light = "Light", white = "White", dark = "Dark", black = "Black"), "light"))),
      tags$div(class = "rcs-btns",
        tags$button(type = "button", class = "rcs-btn rcs-spin", title = "Spin", icon("sync"), "Spin"),
        tags$button(type = "button", class = "rcs-btn rcs-reset", title = "Reset view", icon("compress-arrows-alt")),
        tags$button(type = "button", class = "rcs-btn rcs-full", title = "Fullscreen", icon("expand")),
        tags$button(type = "button", class = "rcs-btn rcs-png", title = "Download PNG", icon("camera")))),
    tags$div(class = "rcs-stage-wrap",
      tags$div(class = "rcs-stage"),
      tags$div(class = "rcs-status", "Loading 3D viewer..."),
      tags$div(class = "rcs-hover")),
    tags$div(class = "rcs-legend"))
}

#' Format of a structure file for NGL
#' @return list(ext, compressed)
#' @noRd
structure_file_format <- function(path) {
  p <- tolower(path)
  compressed <- if (grepl("\\.gz$", p)) "gz" else FALSE
  p <- sub("\\.gz$", "", p)
  ext <- tools::file_ext(p)
  if (ext %in% c("mmcif", "cif")) ext <- "cif"
  if (!ext %in% c("cif", "pdb", "bcif", "mmtf", "ent")) ext <- "pdb"
  list(ext = ext, compressed = compressed)
}

#' Serve one structure file to this session (no directory exposed)
#' @return URL relative to the app
#' @noRd
structure_file_url <- function(session, path) {
  fmt <- structure_file_format(path)
  # gzip files go out as they are, with Content-Encoding: the browser inflates them (small transfer,
  # no decompression code in the client)
  headers <- list(`Cache-Control` = "private, max-age=3600")
  if (!isFALSE(fmt$compressed)) headers$`Content-Encoding` <- "gzip"
  session$registerDataObj("structure_file", path, function(data, req) {
    shiny::httpResponse(200L, "text/plain", readBin(data, "raw", file.size(data)), headers = headers)
  })
}

#' Message for structure_viewer.js
#' @param path structure file
#' @param label variant label
#' @param profile per-codon Ribo-seq counts or NULL (flat profiles are dropped)
#' @param residues residues.tsv path of a cached CDS structure or NA
#' @param info list(title, subtitle) parts
#' @noRd
structure_viewer_message <- function(session, path, label = basename(path), profile = NULL, residues = NA,
                                     info = list(), log_default = FALSE, n_res = NULL) {
  fmt <- structure_file_format(path)
  tracks <- structure_residue_tracks(residues)
  if (is.null(n_res) && !is.null(tracks)) n_res <- max(tracks$res)
  coverage <- NULL
  if (length(profile) && length(unique(profile)) > 1L) {
    coverage <- as.numeric(profile)
    coverage[!is.finite(coverage)] <- 0
    if (!is.null(tracks$codon)) {  # structure residue -> transcript codon (MANE protein != UniProt)
      by_res <- numeric(max(tracks$res))
      ok <- !is.na(tracks$codon) & tracks$codon <= length(coverage)
      by_res[tracks$res[ok]] <- coverage[tracks$codon[ok]]
      coverage <- by_res
    }
    if (!is.null(n_res)) coverage <- coverage[seq_len(min(length(coverage), n_res))]
    coverage <- round(coverage, 2)
  }
  features <- NULL
  if (!is.null(tracks) && length(tracks$feature_labels)) {
    v <- rep(-1L, max(tracks$res))
    v[tracks$res] <- ifelse(is.na(tracks$feature), -1L, tracks$feature)
    features <- list(values = v, labels = tracks$feature_labels)
  }
  list(id = session$ns("structure_viewer"), ngl_url = structure_viewer_ngl_url(),
       url = structure_file_url(session, path), ext = fmt$ext, compressed = fmt$compressed,
       title = info$title %||% label, subtitle = info$subtitle %||% "",
       file_label = gsub("[^A-Za-z0-9_.-]+", "_", info$file_label %||% sub("\\..*$", "", basename(path))),
       coverage = coverage, coverage_label = "Ribo-seq", log = isTRUE(log_default),
       plddt_in_bfactor = TRUE, features = features,
       default_color = if (!is.null(coverage)) "ribo" else "plddt")
}

#' Title / subtitle of a structure for the viewer header
#' @noRd
structure_viewer_info <- function(region, tx, label, rows = NULL, path = "") {
  if (!is.null(rows) && nrow(rows) && identical(rows$type[1], "translon")) {
    r <- rows[1]
    return(list(title = paste0("Predicted translon: ", r$id),
                subtitle = paste(c(if (isTruthy(tx) && !identical(tx, region)) paste("in", tx), r$source),
                                 collapse = "  \u00b7  "),
                file_label = r$id))
  }
  if (!is.null(rows) && nrow(rows)) {
    r <- rows[1]
    plddt <- suppressWarnings(as.numeric(r$mean_plddt))
    title <- paste0(r$gene, "  \u00b7  ", r$transcript)
    sub <- paste(c(paste0("CDS protein, ", r$n_res, " aa"),
                   if (is.finite(plddt)) paste0("mean pLDDT ", round(plddt)), r$source), collapse = "  \u00b7  ")
    return(list(title = title, subtitle = sub, file_label = paste(r$gene, r$transcript, sep = "_")))
  }
  kind <- if (grepl("^U[0-9]+$", region)) "uORF" else if (grepl(translon_name_regex(), region)) "Predicted translon" else
    if (grepl("\\.pdb$", region)) "Predicted translon" else "Protein"
  list(title = paste0(kind, ": ", if (grepl("/", region)) sub("_.*", "", basename(region)) else region),
       subtitle = paste(c(if (isTruthy(tx) && !identical(tx, region)) paste("in", tx), label), collapse = "  \u00b7  "),
       file_label = sub("\\..*$", "", basename(label)))
}

pdb_exists <- function(pdb_file) {
  req(pdb_file())
  file.exists(pdb_file())
}

coordinates_to_pep_id_path <- function(grl_coordinates, linker_dt, pep_dir) {
  stopifnot(is(linker_dt, "data.table"))
  # extra columns are allowed (recomputed tables); without ID / coordinates there is no model to find
  if (!all(c("ID", "coordinates") %in% colnames(linker_dt)) || length(grl_coordinates) != 1L) return("")
  selected_linker <- linker_dt[coordinates == as.character(grl_coordinates) & !is.na(ID) & nzchar(ID), ]
  if (nrow(selected_linker) == 0) {
    print("Translon does not have a peptide linker ID, is there a longer one?")
    return("")
  }
  paths <- pep_id_to_path(selected_linker[1,]$ID, pep_dir)
  return(paths)
}

pep_id_to_path <- function(id, pep_dir) {
  # structure cache index first (<ref>/protein_structures/index.csv, type translon), then the folders
  indexed <- structure_cache_translons(dirname(pep_dir))
  hit <- indexed[names(indexed) == id]
  hit <- hit[file.exists(hit)]
  if (length(hit)) return(unname(hit))
  # ids without any model (new translons): answer from the cached id list instead of scanning the
  # legacy folders with a regex (150 s on the human folders)
  if (!id %in% translon_structure_ids(pep_dir)) {
    print("Linker peptide id found, but file does not exist!")
    return("")
  }
  regex_str <- paste0("^", id, "_unrelaxed_rank_001_alphafold2_ptm_.*\\.pdb$")
  pep_dirs <- translon_structure_dirs(pep_dir)
  paths <- unlist(lapply(pep_dirs, function(x)
    list.files(x, regex_str, full.names = TRUE)), use.names = FALSE)
  if (length(paths) == 0) {
    print("Linker peptide id found, but file does not exist!")
    return("")
  }
  return(paths)
}

protein_struct_plot <- function(selectedRegion, dynamicVisible, session, structureChoices) {
  req(dynamicVisible(), selectedRegion())
  protein_struct_plot_internal(selectedRegion(), session, structureChoices())
}

protein_struct_plot_internal <- function(selectedRegion, session, structureChoices = character()) {
  ns <- session$ns
  if (!structure_paths_available(structureChoices)) return(structure_missing_ui(ns, selectedRegion))
  selector <- NULL
  if (length(structureChoices) > 1L) {
    choices <- stats::setNames(as.character(seq_along(structureChoices)), names(structureChoices))
    selector <- selectizeInput(ns("structureViewerSelector"), NULL, choices, width = "100%")
  }
  structure_viewer_ui(ns, title = sub("_.*", "", basename(selectedRegion)), variant_selector = selector)
}

#' Is at least one structure file of a lookup result on disk?
#' @param paths result of get_protein_structure() (character, may be "" or empty)
#' @noRd
structure_paths_available <- function(paths) {
  paths <- as.character(unlist(paths, use.names = FALSE))
  any(!is.na(paths) & nzchar(paths) & file.exists(paths))
}

#' Text shown instead of the viewer when the clicked region has no structure model
#' @param region clicked region (translon "T12" / "TC3", uORF "U1", peptide id or path, transcript id)
#' @return list(title, detail)
#' @noRd
structure_missing_text <- function(region) {
  region <- as.character(region %||% "")[1]
  if (is.na(region)) region <- ""
  local_model <- grepl(translon_name_regex(), region) || grepl("^U[0-9]+$", region) ||
    grepl("^(ncRNA_)?pep[0-9]+", basename(region))
  if (local_model) {
    return(list(title = "Structure not computed yet",
                detail = "No predicted protein structure model exists for this translon yet."))
  }
  list(title = "Structure not available",
       detail = paste0("No AlphaFold DB or local protein structure model was found",
                       if (nzchar(region)) paste0(" for ", region), "."))
}

#' Panel shown in place of the structure viewer when there is no model (same header + close button)
#' @noRd
structure_missing_ui <- function(ns, region) {
  txt <- structure_missing_text(region)
  tags$div(class = "rcs-root rcs-missing", id = ns("structure_viewer"),
    structure_viewer_dependency(),
    tags$div(class = "rcs-head",
      tags$div(class = "rcs-icon", icon("cubes")),
      tags$div(class = "rcs-titles", tags$div(class = "rcs-title", sub("_.*", "", basename(region %||% ""))),
               tags$div(class = "rcs-sub")),
      actionButton(ns("dynamicClose"), label = NULL, icon = icon("times"), class = "rcs-close",
                   title = "Close protein structure")),
    tags$div(class = "rcs-missing-msg", style = "padding:24px 16px;text-align:center",
      tags$p(style = "font-weight:600;margin:0 0 4px", txt$title),
      tags$p(class = "text-muted", style = "margin:0", txt$detail)))
}

#' Does a predicted translon (peptide id from the table column ID) have a structure model?
#' @param id peptide id ("pep12", "ncRNA_pep3"), NA / "" / NULL when the table has none
#' @param pep_dir protein_structure_predictions directory of the reference (need not exist)
#' @return logical(1)
#' @noRd
translon_structure_available <- function(id, pep_dir) {
  if (length(id) != 1L || is.na(id) || !nzchar(id) || length(pep_dir) != 1L) return(FALSE)
  path <- ""
  utils::capture.output(path <- pep_id_to_path(id, pep_dir))  # pep_id_to_path() prints its misses
  structure_paths_available(path)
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
#' Files / ranges: all displayed libraries summed (at most 50); matrices: all tracks summed.
#' @return numeric, reads per codon (sum of its 3 nt); a flat profile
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
  # reads per codon (all three nt): smoother than the in-frame nt alone on the structure
  n_codons <- length(counts) %/% 3L
  if (n_codons == 0L) return(flat)
  result <- colSums(matrix(counts[seq_len(3L * n_codons)], nrow = 3L))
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
  # one entry per displayed library (bigwig paths, ranges, covRle): summed, at most 50 libraries
  tracks <- if (is.list(reads) && !is(reads, "GRanges") && !is(reads, "covRle")) reads else list(reads)
  supported <- function(x) is.character(x) || is(x, "GenomicRanges") || is(x, "GAlignments") ||
    is(x, "GAlignmentPairs") || is(x, "covRle") || is(x, "covRleList") || is(x, "RleList")
  tracks <- Filter(supported, tracks)
  if (!length(tracks)) {
    message("Unsupported read container for protein colouring: ", class(reads)[1])
    return(NULL)
  }
  tracks <- utils::head(tracks, 50L)
  Reduce(`+`, lapply(tracks, function(x) getRiboProfile(region, x)$count))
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
