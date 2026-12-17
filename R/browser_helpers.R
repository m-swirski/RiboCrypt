browser_tx_seqs_getSeq <- function(reference_sequence, display_range,
                                   keep.names = FALSE) {
  if (is(display_range, "GRanges")) {
    display_range <- GenomicRanges::GRangesList(tx = display_range)
  }
  stopifnot(is(display_range, "GRangesList"))

  tx_count <- length(display_range)
  if (tx_count == 0L) return(Biostrings::DNAStringSet())

  tx_names <- names(display_range)
  if (is.null(tx_names)) tx_names <- as.character(seq_len(tx_count))

  if (tx_count == 1L) {
    gr <- display_range[[1]]
    tx_strand <- as.character(GenomicRanges::strand(gr)[1])

    if (length(gr) > 1L && identical(tx_strand, "-")) {
      starts <- BiocGenerics::start(gr)
      if (!all(starts[-1L] >= starts[-length(starts)])) {
        gr <- gr[order(starts, BiocGenerics::end(gr))]
      }
    }

    GenomicRanges::strand(gr) <- "+"
    exon_seqs <- if (is(reference_sequence, "FaFile")) {
      Rsamtools::scanFa(reference_sequence, param = gr)
    } else {
      Biostrings::getSeq(reference_sequence, gr)
    }
    tx_string <- if (length(exon_seqs) == 1L) {
      exon_seqs[[1]]
    } else {
      Biostrings::DNAString(paste0(as.character(exon_seqs), collapse = ""))
    }

    if (identical(tx_strand, "-")) {
      tx_string <- Biostrings::reverseComplement(tx_string)
    }
    return(tx_string)
  }

  exon_counts <- lengths(display_range)

  gr <- unlist(display_range, use.names = FALSE)
  group_starts <- cumsum(c(1L, head(exon_counts, -1L)))
  tx_strands <- as.character(GenomicRanges::strand(gr)[group_starts])
  tx_ends <- cumsum(exon_counts)

  if (tx_count == 1L && exon_counts[[1]] > 1L && identical(tx_strands[[1]], "-")) {
    ord <- order(BiocGenerics::start(gr), BiocGenerics::end(gr))
    gr <- gr[ord]
  } else if (any(exon_counts > 1L & tx_strands == "-")) {
    exon_idx <- seq_along(gr)
    tx_starts <- c(1L, head(tx_ends, -1L) + 1L)
    for (i in which(exon_counts > 1L & tx_strands == "-")) {
      grp_idx <- tx_starts[[i]]:tx_ends[[i]]
      exon_idx[grp_idx] <- grp_idx[order(
        BiocGenerics::start(gr)[grp_idx],
        BiocGenerics::end(gr)[grp_idx]
      )]
    }
    gr <- gr[exon_idx]
  }

  # Fetch genomic sequence directly and apply transcript-level reverse
  # complement after exon concatenation for minus-strand transcripts.
  GenomicRanges::strand(gr) <- "+"
  exon_seqs <- if (is(reference_sequence, "FaFile")) {
    Rsamtools::scanFa(reference_sequence, param = gr)
  } else {
    Biostrings::getSeq(reference_sequence, gr)
  }

  if (all(exon_counts == 1L)) {
    tx_strings <- as.character(exon_seqs)
  } else {
    tx_starts <- c(1L, head(tx_ends, -1L) + 1L)
    exon_strings <- as.character(exon_seqs)
    tx_strings <- character(tx_count)
    for (i in seq_len(tx_count)) {
      tx_strings[[i]] <- paste0(exon_strings[tx_starts[[i]]:tx_ends[[i]]], collapse = "")
    }
  }

  minus_tx <- tx_strands == "-"
  if (any(minus_tx)) {
    tx_strings[minus_tx] <- vapply(
      tx_strings[minus_tx],
      function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x))),
      character(1)
    )
  }

  tx_seqs <- Biostrings::DNAStringSet(tx_strings)

  if (isTRUE(keep.names)) {
    tx_seqs@ranges@NAMES <- tx_names
  } else {
    tx_seqs@ranges@NAMES <- NULL
  }
  tx_seqs
}

multiOmicsPlot_bottom_panels <- function(reference_sequence, display_range, annotation,
                                         start_codons, stop_codons, custom_motif,
                                         custom_regions, viewMode,
                                         tx_annotation = NULL, collapse_intron_flank = 100,
                                         frame_colors = "R",
                                         templates = NULL) {
  force(display_range)
  # Get sequence and create basic seq panel
  target_seq <- browser_tx_seqs_getSeq(reference_sequence, display_range)
  seq_panel_hits <- createSeqPanelPattern(target_seq, start_codons = start_codons,
                                          stop_codons = stop_codons, custom_motif = custom_motif)
  seq_aa_panel <- plotAASeqPanelPlotly(
    seq_panel_hits,
    target_seq,
    frame_colors = frame_colors,
    template = templates$aa_seq_panel_plotly
  )
  # Get the panel for the annotation track
  gene_model_panel_dt <- createGeneModelPanel(display_range, annotation,
                                           tx_annotation = tx_annotation,
                                           custom_regions = custom_regions,
                                           viewMode = viewMode, collapse_intron_flank,
                                           frame_colors = frame_colors)
  lines <- gene_model_panel_dt[[2]]
  layers <- if (nrow(gene_model_panel_dt[[1]]) == 0) 1L else max(gene_model_panel_dt[[1]]$layers)

  gene_model_panel <- if (inherits(templates$gene_model_panel_plotly, "plotly")) {
    geneModelPanelPlotly(
      gene_model_panel_dt[[1]],
      template = templates$gene_model_panel_plotly
    )
  } else {
    geneModelPanelPlotly(gene_model_panel_dt[[1]])
  }
  seq_nt_panel <- ntSeqPanelPlotly(
    target_seq,
    template = templates$nt_seq_panel_plotly
  )
  return(list(seq_panel = seq_aa_panel, seq_nt_panel = seq_nt_panel,
              gene_model_panel_dt = gene_model_panel_dt[[1]],
              gene_model_panel = gene_model_panel, frame_colors = frame_colors,
              lines = lines, target_seq = target_seq, annotation_layers = layers))
}

multiOmicsPlot_all_track_plots <- function(profiles, withFrames, frame_colors, colors,
                                           ylabels, ylabels_full_name, lines,
                                           frames_type, summary_track, summary_track_type,
                                           BPPARAM, templates = NULL, is_cellphone = FALSE) {
  force(colors)
  force(lines)
  force(ylabels)

  if (frames_type == "animate") {
    plots <- list(getPlotAnimate(rbindlist(profiles, idcol = "file", use.names = TRUE, fill = TRUE), withFrames = withFrames[1],
                                colors = colors[1], frame_colors = frame_colors,
                                ylabels = ylabels[1], lines = lines))
  } else {
    plots <- build_browser_track_plots(
      profiles,
      withFrames,
      frame_colors,
      colors,
      ylabels,
      ylabels_full_name,
      lines,
      frames_type,
      BPPARAM,
      templates = templates, is_cellphone = is_cellphone
    )
  }

  nplots <- ifelse(frames_type == "animate", 1, length(plots))
  if (summary_track) {
    nplots <- nplots + 1
    plots <- make_summary_track(profiles, plots, withFrames, frame_colors, colors,
                                lines, summary_track_type, nplots, templates = templates,
                                is_cellphone = is_cellphone)
  }
  return(list(plots = plots, nplots = nplots, track_type = frames_type))
}

multiOmicsPlot_all_profiles <- function(display_range, reads, kmers,
                                        kmers_type, frames_type, frames_subset,
                                        withFrames, log_scale, BPPARAM, transforms = NULL) {
  force(display_range)
  force(reads)
  force(kmers)
  force(kmers_type)
  force(frames_type)
  force(withFrames)
  force(log_scale)
  force(frames_subset)
  profiles <- build_browser_profiles(
    display_range,
    reads,
    kmers,
    kmers_type,
    frames_type,
    frames_subset,
    withFrames,
    log_scale,
    BPPARAM,
    transforms = transforms
  )
  return(profiles)
}

multiOmicsPlot_complete_plot <- function(track_panel, bottom_panel, display_range,
                                         proportions, seq_render_dist,
                                         display_sequence,
                                         aa_letter_code, input_id, plot_name,
                                         plot_title,  width, height, export.format,
                                         zoom_range = NULL, frame_colors = "R") {
  print("Merging coverage tracks and bottom")
  track_plots <- browser_plots_highlighted(track_panel$plots, zoom_range)
  bottom_plots <- bottom_panel$bottom_plots
  plots <- c(track_plots, bottom_plots)

  multiomics_plot <- suppressWarnings(fast_subplot_shared_x(plots,
                                                            margin = 0,
                                                            nrows = length(plots),
                                                            heights = proportions,
                                                            shareX = TRUE,
                                                            titleY = TRUE,
                                                            titleX = TRUE))

  if (isTruthy(display_sequence)) {
    nt_seq_y_index <- length(plots) - bottom_panel$ncustom - 3
    multiomics_plot <- addJSrender(multiomics_plot, bottom_panel$target_seq,
                                   nt_seq_y_index, seq_render_dist,
                                   aa_letter_code, input_id, bottom_panel$frame_colors)
  }

  multiomics_plot <- browser_plot_final_layout_polish(multiomics_plot, plot_name, display_range,
                                                      width, height, export.format, plot_title,
                                                      zoom_range, proportions,
                                                      apply_line_desimplify = identical(track_panel$track_type, "animate"))
  if (isTruthy(display_sequence)) {
    multiomics_plot <- rc_sequence_startup_state(multiomics_plot, nt_seq_y_index, seq_render_dist)
  }
  return(multiomics_plot)
}

#' @importFrom Biostrings nchar translate
#'
multiOmicsPlot_internal <- function(display_range, df, annotation = "cds", reference_sequence = findFa(df),
                                    reads = outputLibs(df, type = "pshifted", output.mode = "envirlist",
                                                       naming = "full", BPPARAM = BiocParallel::SerialParam()),
                                    viewMode = c("tx", "genomic")[1],
                                    custom_regions = NULL,
                                    leader_extension = 0, trailer_extension = 0,
                                    withFrames = libraryTypes(df, uniqueTypes = FALSE) %in% c("RFP", "RPF", "LSU", "TI"),
                                    frames_type = "lines", colors = NULL, kmers = NULL, kmers_type = c("mean", "sum")[1],
                                    ylabels = bamVarName(df), lib_to_annotation_proportions = c(0.8,0.2),lib_proportions = NULL,
                                    annotation_proportions = NULL,width = NULL, height = NULL,
                                    plot_name = "default", plot_title = NULL,
                                    display_sequence = c("both","nt", "aa", "none")[1], seq_render_dist = 100,
                                    aa_letter_code = c("one_letter", "three_letters")[1],
                                    annotation_names = NULL, start_codons = "ATG", stop_codons = c("TAA", "TAG", "TGA"),
                                    custom_motif = NULL, log_scale = FALSE, BPPARAM = BiocParallel::SerialParam(),
                                    input_id = "", summary_track = FALSE,
                                    summary_track_type = frames_type, export.format = "svg", frames_subset = "all",
                                    zoom_range = NULL, tx_annotation = NULL, collapse_intron_flank = 100,
                                    frame_colors = "R", phyloP = FALSE, mapability = FALSE,
                                    mappability_shading = FALSE,
                                    mappability_shading_threshold = rc_mappability_shading_threshold(),
                                    reads_all = NULL) {

  multiOmicsController()
  # Get Bottom annotation and sequence panels
  bottom_panel <- multiOmicsPlot_bottom_panels(reference_sequence, display_range, annotation,
                                               start_codons, stop_codons, custom_motif,
                                               custom_regions, viewMode,
                                               tx_annotation,
                                               collapse_intron_flank,
                                               frame_colors)
  custom_bigwig_panels <- custom_seq_track_panels(df, display_range, phyloP, mapability)
  bottom_panel <- c(bottom_panel, annotation_list, custom_bigwig_panels,
                    ncustom = length(custom_bigwig_panels[[1]]))

  bottom_panel$bottom_plots <- bottom_plots_to_plotly(bottom_panel)


  # Get NGS data track panels
  multiOmicsControllerView()
  profiles <- multiOmicsPlot_all_profiles(display_range, reads, kmers,
                                          kmers_type, frames_type, frames_subset,
                                          withFrames, log_scale, BPPARAM)

  track_panel <- multiOmicsPlot_all_track_plots(profiles, withFrames,
                                          frame_colors, colors, ylabels,
                                          ylabels_full_name, bottom_panel$lines,
                                          frames_type,
                                          summary_track, summary_track_type,
                                          BPPARAM)
  if (!is.null(reads_all)) {
    if (!is(reads_all, "list")) reads_all <- list(reads_all)
    profiles_all <- browser_dual_mapper_profiles(display_range, reads_all, kmers, kmers_type,
                                                 frames_subset, log_scale, BPPARAM)
    track_panel$plots <- browser_add_dual_mapper_traces(track_panel$plots, profiles_all,
                                                        summary_track, frames_type)
  }
  track_panel$plots <- mappability_shade_track_plots(
    track_panel$plots,
    mappability_shading_controller(mappability_shading, df, display_range, mappability_shading_threshold))
  return(multiOmicsPlot_complete_plot(track_panel, bottom_panel, display_range,
                                      proportions, seq_render_dist,
                                      display_sequence,
                                      aa_letter_code, input_id, plot_name,
                                      plot_title,  width, height, export.format,
                                      zoom_range, frame_colors))
}

# Browser coordinates are bounded by the indexed contig, including circular references.
browser_extend_display_range <- function(grl, leader_extension, trailer_extension, df = NULL) {
  contig_lengths <- GenomeInfoDb::seqlengths(grl)
  used <- GenomeInfoDb::seqlevelsInUse(grl)
  missing <- used[is.na(contig_lengths[used])]
  if (length(missing) && methods::is(df, "experiment")) {
    contig_lengths[missing] <- GenomeInfoDb::seqlengths(seqinfo(df))[missing]
    GenomeInfoDb::seqlengths(grl) <- contig_lengths
  }

  gr <- unlist(grl, use.names = FALSE)
  starts <- start(gr)
  ends <- end(gr)
  has_extension <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x != 0
  if (length(gr) && (has_extension(leader_extension) || has_extension(trailer_extension))) {
    # Exons are in transcript order, so the first exon on the minus strand is at the high end.
    last <- cumsum(lengths(grl))
    first <- last - lengths(grl) + 1L
    nonempty <- lengths(grl) > 0L
    plus <- ORFik::strandBool(grl[nonempty])
    first <- first[nonempty]
    last <- last[nonempty]
    if (has_extension(leader_extension)) {
      starts[first[plus]] <- starts[first[plus]] - leader_extension
      ends[first[!plus]] <- ends[first[!plus]] + leader_extension
    }
    if (has_extension(trailer_extension)) {
      starts[last[!plus]] <- starts[last[!plus]] - trailer_extension
      ends[last[plus]] <- ends[last[plus]] + trailer_extension
    }
  }

  limit <- unname(contig_lengths[as.character(GenomicRanges::seqnames(gr))])
  limit[is.na(limit)] <- Inf
  starts <- pmin(pmax(starts, 1L), limit)
  ends <- pmin(pmax(ends, 1L), limit)
  if (any(start(gr) != starts | end(gr) != ends)) {
    ranges(grl) <- relist(IRanges::IRanges(starts, ends), grl)
  }
  grl
}

#' Problem with the "Genomic region" field (pure; QA 2026-12-12 r3 #20)
#'
#' Syntax only (the chromosome is checked against the annotation later): shown once, inline under the
#' field, and checked before the Tracks controller closes Settings or reads data.
#' @param text character or NULL, input$genomic_region
#' @return NULL when empty or valid, else one sentence with one simple valid example
#' @keywords internal
browser_genomic_region_problem <- function(text) {
  if (is.null(text) || length(text) != 1L || is.na(text) || !nzchar(trimws(text))) return(NULL)
  example <- " Example: chr22:19000000-19001000:+ (several regions: separate with ';')."
  gr <- tryCatch(suppressWarnings(as(trimws(unlist(strsplit(text, ";"))), "GRanges")), error = function(e) NULL)
  if (is.null(gr) || !length(gr)) return(paste0("Genomic region '", text, "' is not chr:start-end:strand.", example))
  if (any(BiocGenerics::start(gr) < 1)) return(paste0("Genomic region positions start at 1 ('", text, "').", example))
  NULL
}

genomic_string_to_grl <- function(genomic_string, display_region, max_size = 1e6,
                                  viewMode, extendLeaders, extendTrailers,
                                  collapsed_introns_width = 0, type = "region") {
  input_given <- !is.null(genomic_string) && genomic_string != ""
  if (input_given) {
    gr <- try(as(unlist(strsplit(genomic_string, ";")), "GRanges"))
    if (is(gr, "GRanges")) {
      if (any(start(gr) < 1)) stop("Position 1 is minimum position to show on a chromosome! (input ",
                                   paste(start(gr), collapse = ", "), ")")

      suppressWarnings(try(seqlevelsStyle(gr) <- seqlevelsStyle(display_region)[1], silent = TRUE))

      if (any(!(as.character(seqnames(gr)) %in% seqnames(seqinfo(display_region)))))
        stop("Invalid chromosome selected!")
      seqinfo(gr) <- seqinfo(display_region)[seqlevels(gr)]
      display_region <- GRangesList(Region = gr)
    } else stop("Malformed genomic ", type, ": format: chr1:39517672-39523668:+;chr1:39527673-39520669:+")
  }
  extension_size <- extendLeaders + extendTrailers
  true_sized_grl <- if (!viewMode) {
    display_region
  }  else {
    if (collapsed_introns_width > 0) {
      print("Collapsing introns")
      display_region <- exonsWithPseudoIntronsPerGroup(display_region, collapsed_introns_width)
    } else display_region <- flankPerGroup(display_region)
  }

  size <- widthPerGroup(true_sized_grl, FALSE)
  if (size > max_size) stop("Only up to ", round(max_size/1e6, 3) ," million bases can be shown, input: ",
                            round(size/1e6, 3), " million bases")
  return(display_region)
}

#' Parse a transcript-coordinate zoom "start:end"
#'
#' @param text character(1), e.g. "200:400"
#' @return numeric(2); an error with a message for the user (no assertion text, QA 2026-12-12 #09) when
#'  the two parts are not numbers or start > end
#' @keywords internal
browser_parse_zoom_interval <- function(text) {
  parts <- trimws(unlist(strsplit(text, ":", fixed = TRUE)))
  zoom_interval <- suppressWarnings(as.numeric(parts))
  if (length(zoom_interval) != 2 || anyNA(zoom_interval))
    stop(sprintf("Zoom to (start:end) needs two numbers, e.g. 200:400 (got '%s').", text), call. = FALSE)
  if (zoom_interval[1] > zoom_interval[2])
    stop(sprintf("Zoom to (start:end): start must be <= end (got %s). Did you mean %s:%s?", text,
                 parts[2], parts[1]), call. = FALSE)
  zoom_interval
}

#' Validate the "Zoom to (start:end)" field before a Tracks draw
#'
#' A transcript zoom (one colon) that is not two numbers with start <= end shows a modal and stops the draw
#' with a Shiny validation message (outputs show the message, not an assertion). Empty and genomic zooms
#' pass (genomic ones are checked by get_zoom_range()).
#' @param value character or NULL, input$zoom_range
#' @return invisible TRUE
#' @keywords internal
browser_validate_zoom_range <- function(value) {
  if (is.character(value) && length(value) == 1L && !is.na(value) && nzchar(trimws(value)) &&
      lengths(regmatches(value, gregexpr(":", value, fixed = TRUE))) == 1L) {
    tryCatch(browser_parse_zoom_interval(value), error = function(error) {
      message <- conditionMessage(error)
      shiny::showModal(shiny::modalDialog(title = "Invalid zoom range", message, easyClose = TRUE))
      shiny::validate(shiny::need(FALSE, message))
    })
  }
  invisible(TRUE)
}

get_zoom_range <- function(zoom_range, display_region, max_size,
                           viewMode, leader_extension, trailer_extension,
                           zoom_range_flank = 10, df = NULL) {
  if (!is.null(zoom_range)) {
    valid_zoom <- is.character(zoom_range) && nchar(zoom_range) > 0
    if (valid_zoom) {
      count_colon <- stringr::str_count(zoom_range, ":")
      tx_coord_interval <- count_colon == 1
      geomic_coord_interval <- count_colon > 1
      if (tx_coord_interval) {
        zoom_range <- browser_parse_zoom_interval(zoom_range)
      } else if (geomic_coord_interval) {
        gr <- genomic_string_to_grl(zoom_range, display_region, max_size,
                                    viewMode, leader_extension, trailer_extension,
                                    type = "zoom region")
        display_range_zoom <- display_region
        if (viewMode) {
          display_range_zoom <- flankPerGroup(display_range_zoom)
          gr <- flankPerGroup(gr)
        }
        display_range_zoom <- browser_extend_display_range(display_range_zoom, leader_extension,
                                                          trailer_extension, df)
        ir <- suppressWarnings(pmapToTranscriptF(gr, display_range_zoom))
        if (as.numeric(width(ir)) > 0) {
          zoom_range <- c(max(as.numeric(start(ir))[1] - zoom_range_flank, 1),
                          min(as.numeric(end(ir))[1] + zoom_range_flank,
                              widthPerGroup(display_range_zoom, FALSE)))
        } else {
          zoom_range <- numeric(0)
          if (!viewMode) {
            attr(zoom_range, "message") <-
            "Zoom range not overlapping displayed region, did you mean to use genomic coordinates?"
          } else {
            attr(zoom_range, "message") <-
              "Zoom range not overlapping displayed region."
          }
          warning(attr(zoom_range, "message"))
        }
      }
    }
  }
  if (!is.numeric(zoom_range)) zoom_range <- numeric(0)
  return(zoom_range)
}

browser_plots_highlighted <- function(plots, zoom_range, color = "rgba(255, 255, 102, 0.18)") {
  if (!is.null(zoom_range) && length(zoom_range) == 2) {
    plots_highlighted <- lapply(plots, function (p) {
      p$x$layout$shapes <- c(
        p$x$layout$shapes,
        list(list(
          type = "rect",
          yref = "paper",  # "paper" ensures full Y-axis coverage
          x0 = zoom_range[1], x1 = zoom_range[2],
          y0 = 0, y1 = 1,  # Full height
          fillcolor = color,  # Light yellow
          line = list(width = 0) # Remove border
        ))
      )
      return(p)
    })
    plots <- plots_highlighted
  }
  return(plots)
}

browser_input_or_default <- function(input, name, default = NULL) {
  value <- tryCatch(input[[name]], error = function(e) NULL)
  if (is.null(value) || length(value) == 0) default else value
}

browser_legend_cleanup <- function(plot) {
  `%||%` <- function(x, y) if (is.null(x)) y else x
  seen_legends <- character()

  for (i in seq_along(plot$x$data)) {
    trace <- plot$x$data[[i]]
    legend_key <- trace$legendgroup %||% trace$name

    if (isTRUE(trace$showlegend) && !is.null(legend_key) && nzchar(legend_key)) {
      if (legend_key %in% seen_legends) {
        plot$x$data[[i]]$showlegend <- FALSE
      } else {
        seen_legends <- c(seen_legends, legend_key)
      }
    }
  }

  plot
}

hash_strings_browser <- function(input, dff, ciw = input$collapsed_introns_width,
                                 is_cellphone = FALSE, display_region = NULL) {
  # Run ids name the libraries; a library without a Run (NA or "") is named by its full name, so two such
  # libraries never share a key (and an all-NA Run column does not stop the controller with if (NA))
  full_names <- as.character(runIDs(dff))
  no_run <- is.na(full_names) | !nzchar(full_names)
  if (any(no_run)) full_names[no_run] <- orfik_name_decider(dff, naming = "full")[no_run]

  locus_key <- digest::digest(list(dff@txdb, dff@fafile, display_region), algo = "xxhash64")
  hash_bottom <- paste(locus_key, browser_input_or_default(input, "tx", ""),
                       browser_input_or_default(input, "other_tx", FALSE),
                       browser_input_or_default(input, "add_uorfs", FALSE),
                       browser_input_or_default(input, "add_translon", FALSE),
                       browser_input_or_default(input, "add_translons_transcode", FALSE),
                       browser_input_or_default(input, "extendTrailers", 0),
                       browser_input_or_default(input, "extendLeaders", 0),
                       browser_input_or_default(input, "genomic_region", ""),
                       browser_input_or_default(input, "viewMode", FALSE),
                       ciw,
                       browser_input_or_default(input, "colors", ""),
                       browser_input_or_default(input, "customSequence", ""),
                       browser_input_or_default(input, "phyloP", FALSE),
                       browser_input_or_default(input, "mapability", FALSE),
                       browser_input_or_default(input, "exon_strip", FALSE),
                       custom_annot_hash(input),
                       browser_mappability_shading_hash(input),
                       junction_track_hash(input),
                       sequence_flags_hash(input, dff),
                       explain_hash(input),
                       isTRUE(is_cellphone),
                       collapse = "|_|")
  # Until plot and coverage is split (bottom must be part of browser hash)
  hash_browser <- paste(hash_bottom,
                        full_names,
                        browser_input_or_default(input, "plot_export_format", "svg"),
                        browser_input_or_default(input, "summary_track", FALSE),
                        browser_input_or_default(input, "summary_track_type", "lines"),
                        browser_input_or_default(input, "kmer", 1),
                        browser_input_or_default(input, "frames_type", "lines"),
                        browser_input_or_default(input, "withFrames", TRUE),
                        browser_input_or_default(input, "log_scale", FALSE),
                        browser_input_or_default(input, "zoom_range", ""),
                        browser_input_or_default(input, "y_range", "auto"),
                        browser_input_or_default(input, "frames_subset", "all"),
                        browser_input_or_default(input, "unique_align", FALSE),
                        browser_dual_mappers_hash(input),
                        collapse = "|_|")
  hash_expression <- paste(full_names,
                           browser_input_or_default(input, "tx", ""),
                           browser_input_or_default(input, "expression_plot", FALSE),
                           browser_input_or_default(input, "extendTrailers", 0),
                           browser_input_or_default(input, "extendLeaders", 0),
                           collapse = "|_|")
  hash_strings <- list(hash_bottom = hash_bottom, hash_browser = hash_browser,
                       hash_expression = hash_expression)
  stopifnot(all(lengths(hash_strings) == 1))
  return(hash_strings)
}

# Lock yaxis domains from a proportions vector (top -> bottom)
lock_yaxis_domains_by_proportions <- function(p, proportions, gap = 0, fixed = TRUE, layer_below = TRUE,
                                              uirevision = TRUE, margins = list(t = 30, b = 60, l = 60, r = 10)) {
  stopifnot(length(proportions) >= 1)
  n <- length(proportions)

  # normalize proportions and compute absolute heights after gaps
  prop <- proportions / sum(proportions)
  total_gap <- (n - 1) * gap
  avail <- 1 - total_gap
  heights <- prop * avail

  # build yaxisN domains (Plotly expects y=0 bottom, y=1 top; yaxis is the TOP row)
  layout_updates <- list()
  current_top <- 1.0
  for (i in seq_len(n)) {
    h  <- heights[i]
    y1 <- current_top
    y0 <- y1 - h
    ax <- if (i == 1) "yaxis" else paste0("yaxis", i)

    ya <- list(domain = c(y0, y1))
    if (fixed)        ya$fixedrange <- FALSE
    if (layer_below)  ya$layer <- "below traces"

    layout_updates[[ax]] <- ya

    # move down for next row (add gap below this row)
    current_top <- y0 - gap
  }

  # apply with do.call (no tidy-eval)
  p <- do.call(
    plotly::layout,
    c(
      list(p, uirevision = uirevision, margin = margins),
      layout_updates
    )
  )
#   onRender(p, "
# function(el, x){
#   const gd = document.getElementById(el.id);
#   let guarding = false;
#   gd.on('plotly_relayout', ev => {
#     if (guarding) return;
#     // if the y range changed, clamp the lower bound to 0
#     const y0 = ev['yaxis.range[0]'];
#     const y1 = ev['yaxis.range[1]'];
#     const y = ev['yaxis.range'];
#     if (y0 !== undefined || y1 !== undefined || Array.isArray(y)) {
#       const newMax = Array.isArray(y) ? y[1] : (y1 !== undefined ? y1 : gd.layout.yaxis.range[1]);
#       guarding = true;
#       Plotly.relayout(gd, {'yaxis.range': [0, newMax]}).then(() => guarding = false);
#     }
#   });
# }
# ")
  p
}

#' Use x = 1..transcript-width as the browser's full reset range.
#' @noRd
browser_display_x_range <- function(display_range) {
  max_x <- suppressWarnings(as.numeric(widthPerGroup(display_range, FALSE)))
  if (!length(max_x) || !is.finite(max_x[[1]]) || max_x[[1]] < 1) return(NULL)
  c(1, max_x[[1]])
}

#' Prefer an explicit zoom range, otherwise use the full browser display range.
#' @noRd
browser_target_x_range <- function(display_range, zoom_range = NULL) {
  if (is.numeric(zoom_range) && length(zoom_range) == 2L &&
      all(is.finite(zoom_range))) return(unname(zoom_range))
  browser_display_x_range(display_range)
}

#' Set a Plotly x-axis range and disable autorange.
#' @noRd
browser_set_xaxis_range <- function(axis, x_range) {
  if (is.null(axis)) axis <- list()
  if (is.null(x_range)) return(axis)
  axis$range <- unname(x_range)
  axis$autorange <- FALSE
  axis
}

#' Plotly layout names for x axes.
#' @noRd
browser_xaxis_names <- function(plot) {
  layout_names <- names(plot$x$layout)
  layout_names[grepl("^xaxis[0-9]*$", layout_names)]
}

#' Return x if present, otherwise default.
#' @noRd
browser_value_or <- function(x, default) {
  if (is.null(x)) default else x
}

#' Bottom domain coordinate for the y-axis anchored to an x-axis.
#' @noRd
browser_xaxis_bottom <- function(plot, axis_name) {
  axis <- browser_value_or(plot$x$layout[[axis_name]], list())
  anchor <- browser_value_or(axis$anchor, "y")
  yaxis_name <- if (identical(anchor, "y")) "yaxis" else paste0("yaxis", sub("^y", "", anchor))
  domain <- browser_value_or(plot$x$layout[[yaxis_name]]$domain, c(0, 1))
  domain[[1]]
}

#' Identify the bottom x-axis so only it renders tick labels.
#' @noRd
browser_bottom_xaxis <- function(plot, xaxis_names = browser_xaxis_names(plot)) {
  if (!length(xaxis_names)) return("xaxis")
  bottoms <- vapply(xaxis_names, browser_xaxis_bottom, numeric(1), plot = plot)
  xaxis_names[[which.min(bottoms)]]
}

#' Style one browser x-axis after shared subplot assembly.
#' @noRd
browser_style_xaxis <- function(axis, axis_name, bottom_xaxis) {
  if (is.null(axis)) axis <- list()
  axis$visible <- identical(axis_name, bottom_xaxis)
  axis$showticklabels <- identical(axis_name, bottom_xaxis)
  axis$tickfont <- list(size = 16)
  axis$title <- browser_xaxis_title(axis_name, bottom_xaxis)
  axis
}

#' Browser x-axis title for bottom and non-bottom axes.
#' @noRd
browser_xaxis_title <- function(axis_name, bottom_xaxis) {
  if (identical(axis_name, bottom_xaxis)) {
    return(list(text = "position [nt]", font = list(size = 22)))
  }
  list(text = "")
}

#' Hide duplicate x axes and keep the bottom x-axis labelled.
#' @noRd
browser_style_xaxes <- function(plot) {
  xaxis_names <- browser_xaxis_names(plot)
  bottom_xaxis <- browser_bottom_xaxis(plot, xaxis_names)
  for (axis_name in xaxis_names) {
    plot$x$layout[[axis_name]] <- browser_style_xaxis(
      plot$x$layout[[axis_name]], axis_name, bottom_xaxis
    )
  }
  plot
}

#' Browser legend layout shared by all browser plots.
#' @noRd
browser_legend_layout <- function() {
  list(x = 1.02, xanchor = "left", y = 0.92, yanchor = "top",
       orientation = "v")
}

#' Apply the browser legend layout to Plotly and its backing layout list.
#' @noRd
browser_apply_legend_layout <- function(plot) {
  legend <- browser_legend_layout()
  plot <- plot %>% plotly::layout(legend = legend)
  plot$x$layout$legend <- legend
  plot
}

#' Add Plotly export options using the transcript name by default.
#' @noRd
browser_apply_export_options <- function(plot, plot_name, display_range,
                                         width, height, export.format) {
  filename <- ifelse(plot_name == "default", names(display_range), plot_name)
  addToImageButtonOptions(plot, filename, width, height, format = export.format)
}

#' Add an optional browser plot title.
#' @noRd
browser_apply_plot_title <- function(plot, plot_title) {
  if (is.null(plot_title)) return(plot)
  plot %>% plotly::layout(title = plot_title)
}

#' Force every shared x-axis onto the same reset/initial range.
#' @noRd
browser_apply_shared_x_range <- function(plot, x_range) {
  axis_names <- browser_xaxis_names(plot)
  if (!length(axis_names)) axis_names <- "xaxis"
  for (axis_name in axis_names) {
    plot$x$layout[[axis_name]] <- browser_set_xaxis_range(
      plot$x$layout[[axis_name]], x_range
    )
  }
  plot
}

#' Add browser JS hooks that depend on the full display range.
#' @noRd
browser_apply_browser_interactivity <- function(plot, display_x_range) {
  if (!is.null(display_x_range)) {
    plot <- addBrowserXRangeClamp(plot, min_x = 1, max_x = display_x_range[[2]])
  }
  plot <- browser_legend_cleanup(plot)
  addColumnsZoomSwitch(plot)
}

#' Optionally disable Plotly line simplification for animated traces.
#' @noRd
browser_apply_line_desimplify <- function(plot, apply_line_desimplify) {
  if (isTRUE(apply_line_desimplify)) return(lineDeSimplify(plot))
  plot
}

browser_plot_final_layout_polish <- function(multiomics_plot,
                                             plot_name,
                                             display_range,
                                             width,
                                             height,
                                             export.format,
                                             plot_title,
                                             zoom_range,
                                             proportions,
                                             apply_line_desimplify = FALSE) {
  display_x_range <- browser_display_x_range(display_range)
  multiomics_plot <- browser_style_xaxes(multiomics_plot)
  multiomics_plot <- browser_apply_legend_layout(multiomics_plot)
  multiomics_plot <- browser_apply_export_options(multiomics_plot, plot_name, display_range, width, height, export.format)
  multiomics_plot <- browser_apply_plot_title(multiomics_plot, plot_title)
  multiomics_plot <- browser_apply_shared_x_range(multiomics_plot, browser_target_x_range(display_range, zoom_range))
  multiomics_plot <- browser_apply_browser_interactivity(multiomics_plot, display_x_range)
  browser_apply_line_desimplify(multiomics_plot, apply_line_desimplify)
}

fast_subplot_shared_x <- function(...,
                                  nrows = NULL,
                                  heights = NULL,
                                  shareX = FALSE,
                                  titleY = TRUE,
                                  titleX = TRUE,
                                  margin = 0) {
  `%||%` <- function(x, y) if (is.null(x)) y else x

  args <- list(...)
  plots <- if (length(args) == 1L && is.list(args[[1]]) && !
               inherits(args[[1]], "plotly")) {
    args[[1]]
  } else {
    args
  }

  if (!length(plots)) stop("No plots supplied.")
  if (!all(vapply(plots, inherits, logical(1), what = "plotly"))) {
    stop("All inputs must be plotly objects.")
  }
  if (!isTRUE(shareX)) {
    stop("fast_subplot_shared_x currently only supports shareX = TRUE.")
  }

  n <- length(plots)
  if (is.null(nrows)) nrows <- n
  if (length(nrows) != 1L || is.na(nrows) || nrows != n) {
    stop("fast_subplot_shared_x currently only supports one plot per row.")
  }

  if (is.null(heights)) heights <- rep(1, n)
  if (length(heights) != n) stop("`heights` must have one value per plot.")
  if (n > 1L && (length(margin) != 1L || !is.numeric(margin) || is.na(margin)
                 || margin < 0)) {
    stop("`margin` must be a single non-negative number.")
  }

  built <- lapply(plots, function(p) {
    is_materialized <- !is.null(p$x$data) &&
      !is.null(p$x$layout) &&
      length(p$x$layoutAttrs %||% list()) == 0L
    if (is_materialized) {
      p
    } else {
      suppressWarnings(plotly::plotly_build(p))
    }
  })
  layouts <- lapply(built, function(p) p$x$layout %||% list())

  total_gap <- margin * max(0, n - 1L)
  if (total_gap >= 1) stop("`margin` is too large for the number of rows.")
  heights <- heights / sum(heights) * (1 - total_gap)

  domains <- vector("list", n)
  top <- 1
  for (i in seq_len(n)) {
    bottom <- top - heights[[i]]
    domains[[i]] <- c(bottom, top)
    top <- bottom - margin
  }

  axis_ref <- function(prefix, i) {
    if (i == 1L) prefix else paste0(prefix, i)
  }

  remap_axis_ref <- function(ref, target, axis_prefix) {
    if (is.null(ref)) return(target)

    ref_chr <- as.character(ref)
    if (identical(ref_chr, "paper")) return("paper")
    if (grepl(paste0("^", axis_prefix, "[0-9]* domain$"), ref_chr)) {
      return(paste0(target, " domain"))
    }
    if (grepl(paste0("^", axis_prefix, "[0-9]*$"), ref_chr)) {
      return(target)
    }
    ref_chr
  }

  out <- built[[1]]
  trace_counts <- vapply(built, function(p) length(p$x$data %||% list()), integer(1))
  attrs_counts <- vapply(built, function(p) length(p$x$attrs %||% list()), integer(1))
  shape_counts <- vapply(layouts, function(lay) length(lay$shapes %||% list()), integer(1))
  annotation_counts <- vapply(layouts, function(lay) length(lay$annotations %||% list()), integer(1))
  image_counts <- vapply(layouts, function(lay) length(lay$images %||% list()), integer(1))

  out$x$data <- vector("list", sum(trace_counts))
  out$x$attrs <- vector("list", sum(attrs_counts))
  out$x$layout <- out$x$layout %||% list()
  out$x$layoutAttrs <- list()
  out$x$layout$shapes <- vector("list", sum(shape_counts))
  out$x$layout$annotations <- vector("list", sum(annotation_counts))
  out$x$layout$images <- vector("list", sum(image_counts))
  # Match plotly::subplot() here; otherwise row-level "x unified" hover from
  # coverage panels makes browser hover aggregate all frames at a position.
  out$x$layout$hovermode <- "closest"
  out$x$visdat <- NULL
  out$x$cur_data <- NULL

  shared_xaxis <- layouts[[n]]$xaxis %||% layouts[[1]]$xaxis %||% list()
  bottom_yaxis_name <- paste0("yaxis", if (n == 1L) "" else n)
  shared_xaxis$domain <- c(0, 1)
  shared_xaxis$anchor <- sub("^yaxis", "y", bottom_yaxis_name)
  if (!isTRUE(titleX)) shared_xaxis$title <- list(text = "")
  out$x$layout$xaxis <- shared_xaxis

  out$x$layout$margin <- layouts[[1]]$margin %||% list(l = 0, r = 0, t = 0, b = 0, pad = 0)

  trace_index <- 1L
  attrs_index <- 1L
  shape_index <- 1L
  annotation_index <- 1L
  image_index <- 1L

  for (i in seq_len(n)) {
    p <- built[[i]]
    layout_i <- layouts[[i]]

    yaxis_name <- axis_ref("yaxis", i)
    ytrace_name <- axis_ref("y", i)

    yaxis <- layout_i$yaxis %||% list()
    yaxis$domain <- domains[[i]]
    yaxis$anchor <- "x"
    if (!isTRUE(titleY)) yaxis$title <- list(text = "")
    out$x$layout[[yaxis_name]] <- yaxis

    traces_i <- p$x$data %||% list()
    if (length(traces_i)) {
      for (j in seq_along(traces_i)) {
        traces_i[[j]]$xaxis <- "x"
        traces_i[[j]]$yaxis <- ytrace_name
      }
      idx <- trace_index:(trace_index + length(traces_i) - 1L)
      out$x$data[idx] <- traces_i
      trace_index <- trace_index + length(traces_i)
    }

    attrs_i <- p$x$attrs %||% list()
    if (length(attrs_i)) {
      idx <- attrs_index:(attrs_index + length(attrs_i) - 1L)
      out$x$attrs[idx] <- attrs_i
      attrs_index <- attrs_index + length(attrs_i)
    }

    shapes_i <- layout_i$shapes %||% list()
    if (length(shapes_i)) {
      for (j in seq_along(shapes_i)) {
        shape <- shapes_i[[j]]
        shape$xref <- remap_axis_ref(shape$xref %||% "x", "x", "x")
        shape$yref <- remap_axis_ref(shape$yref %||% "y", ytrace_name, "y")
        out$x$layout$shapes[[shape_index]] <- shape
        shape_index <- shape_index + 1L
      }
    }

    annotations_i <- layout_i$annotations %||% list()
    if (length(annotations_i)) {
      for (j in seq_along(annotations_i)) {
        annotation <- annotations_i[[j]]
        annotation$xref <- remap_axis_ref(annotation$xref %||% "x", "x", "x")
        annotation$yref <- remap_axis_ref(annotation$yref %||% "y", ytrace_name, "y")
        out$x$layout$annotations[[annotation_index]] <- annotation
        annotation_index <- annotation_index + 1L
      }
    }

    images_i <- layout_i$images %||% list()
    if (length(images_i)) {
      for (j in seq_along(images_i)) {
        image <- images_i[[j]]
        image$xref <- remap_axis_ref(image$xref %||% "x", "x", "x")
        image$yref <- remap_axis_ref(image$yref %||% "y", ytrace_name, "y")
        out$x$layout$images[[image_index]] <- image
        image_index <- image_index + 1L
      }
    }
  }

  render_hooks <- unlist(lapply(built, function(p) p$jsHooks$render %||%
                                  list()), recursive = FALSE)
  if (length(render_hooks)) out$jsHooks$render <- render_hooks

  deps <- unlist(lapply(built, function(p) p$dependencies %||% list()),
                 recursive = FALSE)
  if (length(deps)) {
    dep_keys <- vapply(
      deps,
      function(d) paste(d$name %||% "", d$version %||% "", d$src$file %||%
                          d$src$href %||% "", sep = "::"),
      character(1)
    )
    out$dependencies <- deps[!duplicated(dep_keys)]
  }

  out
}

#' prettySwitch with an accessible name (QA6-13)
#'
#' shinyWidgets::prettySwitch() puts the visible label in a `<label>` without `for`, so screen readers
#' announce an unnamed checkbox. Attach the label to the input (`for`) and name the input (`aria-label`).
#' @noRd
rc_pretty_switch <- function(inputId, label, ...) {
  sw <- prettySwitch(inputId, label, ...)
  q <- htmltools::tagQuery(sw)
  q$find("input")$addAttrs(`aria-label` = as.character(label))$resetSelected()
  q$find("label")$addAttrs(`for` = inputId)
  q$allTags()
}
