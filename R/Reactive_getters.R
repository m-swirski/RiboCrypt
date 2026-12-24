get_gene_name_categories <- function(df) {
  print("Updating gene symbol / id table")
  dt <- suppressMessages(symbols(df))
  if (nrow(dt) == 0) {
    # Todo: make it faster
    dt <- mcols(GenomicFeatures::transcripts(loadTxdb(df),
      columns = c("gene_id", "tx_name")
    ))
    dt <- data.table(
      gene_id = unlist(dt$gene_id, use.names = FALSE),
      tx_name = dt$tx_name
    )
    return(data.table(value = dt$tx_name, label = dt$gene_id))
  }
  dt[, merged_name := do.call(paste, .SD, ), .SDcols = c(2, 1)]
  dt[, merged_name := sub(" ", "-", merged_name, fixed = TRUE)]
  dt[, merged_name := sub("(^-)|(^NA-)", "", merged_name, perl = TRUE)]
  output_dt <- data.table(value = dt$ensembl_tx_name, label = dt$merged_name)
  if (!is.null(dt$uniprot_id)) output_dt[, uniprot_id := dt$uniprot_id]
  return(output_dt)
}

get_exp <- function(exp_name, experiments, env,
                    exps_dir = ORFik::config()["exp"], page = "") {
  req(exp_name %in% experiments)
  print(paste0("Loading exp: ", exp_name, if (page != "") {
    paste0("(", page, ")")
  }))

  exp <- rc_read_experiment(exp_name,
    output.env = env, validate = FALSE,
    in.dir = exps_dir
  )
  print("- New experiment loaded")
  return(exp)
}

bottom_panel_shiny <- function(mainPlotControls, templates = NULL) {
  time_before <- Sys.time()
  print("Creating bottom panel..")
  controls <- mainPlotControls()
  viewMode <- ifelse(controls$viewMode, "genomic", "tx")
  df <- controls$dff
  is_cellphone <- controls$is_cellphone
  annotation_list <- annotation_controller(
    df = df,
    display_range = controls$display_region,
    annotation = controls$annotation,
    leader_extension = controls$extendLeaders,
    trailer_extension = controls$extendTrailers,
    viewMode = viewMode
  )

  bottom_panel <- multiOmicsPlot_bottom_panels(
    reference_sequence = findFa(df),
    annotation_list$display_range,
    annotation_list$annotation,
    start_codons = "ATG", stop_codons = c("TAA", "TAG", "TGA"),
    custom_motif = controls$custom_sequence,
    custom_regions = controls$customRegions,
    viewMode,
    tx_annotation = controls$tx_annotation,
    controls$collapsed_introns_width,
    controls$frame_colors,
    templates = templates
  )
  custom_bigwig_panels <- custom_seq_track_panels(
    df, annotation_list$display_range,
    controls$phyloP, controls$mapability
  )
  explain_data <- explain_locus_data(controls$explain, annotation_list$display_range)
  custom_bigwig_panels$custom_bigwig_panels <- c(
    custom_bigwig_panels$custom_bigwig_panels,
    explain_bottom_panels(explain_data, annotation_list$display_range)
  )
  custom_bigwig_panels$custom_bigwig_panels <- exon_strip_insert(
    custom_bigwig_panels$custom_bigwig_panels,
    exon_strip_track_panel(controls$exon_strip, annotation_list$display_range)
  )
  custom_bigwig_panels$custom_bigwig_panels <- sequence_flags_insert(
    custom_bigwig_panels$custom_bigwig_panels, controls$sequence_flags,
    bottom_panel$target_seq, annotation_list$display_range
  )
  custom_bigwig_panels$custom_bigwig_panels$custom_annotation <- custom_annot_track_panel(
    controls$custom_annot, annotation_list$display_range)
  custom_bigwig_panels$custom_bigwig_panels$junctions <- junction_track_panel(
    controls$junctions, df, annotation_list$display_range, is_cellphone)
  bottom_panel <- c(bottom_panel, annotation_list, custom_bigwig_panels,
    ncustom = length(custom_bigwig_panels[[1]])
  )
  bottom_panel$explain_expected <- explain_data$expected
  bottom_panel$explain_data <- explain_data  # R5-04/09: window card + export of the current view
  bottom_panel$mappability_shading <- mappability_shading_controller(
    controls$mappability_shading, df, annotation_list$display_range,
    controls$mappability_shading_threshold %||% rc_mappability_shading_threshold()
  )

  bottom_panel$bottom_plots <- bottom_plots_to_plotly(bottom_panel, is_cellphone)

  timer_done_nice_print("Done (bottom panel):", time_before)
  return(bottom_panel)
}

bottom_plots_to_plotly <- function(bottom_panel, is_cellphone = FALSE) {
  c(
    list(
      DNA_model = bottom_panel$seq_nt_panel,
      gene_model = automateTicksGMP(bottom_panel$gene_model_panel),
      AA_model = automateTicksAA(bottom_panel$seq_panel, is_cellphone)
    ),
    custom_panels_to_plotly(bottom_panel$custom_bigwig_panels)
  )
}

#' Axis polish of custom bottom tracks; explainability, mappability and exon strip panels keep their hover.
#' @noRd
custom_panels_to_plotly <- function(panels) {
  if (!length(panels)) return(list())
  nms <- names(panels)
  if (is.null(nms)) nms <- rep("", length(panels))
  out <- lapply(seq_along(panels), function(i) {
    if (startsWith(nms[i], "explain") || nms[i] %in% c("mappability_strip", "exon_strip", "sequence_flags", "custom_annotation", "junctions")) automateTicksExplainTrack(panels[[i]])
    else automateTicksCustomTrack(panels[[i]])
  })
  names(out) <- names(panels)
  out
}


#' Build optional browser bottom tracks from sequence-level bigWig files.
#' @noRd
custom_seq_track_panels <- function(df, display_range, phyloP, mapability) {
  tracks <- list()
  tracks <- append_custom_seq_track(tracks, "phylo", phyloP, function() {
    phylo_custom_seq_track_panel(df, display_range)
  })
  if (isTRUE(mapability) && !is.null(mappability_store_dir(df))) {
    # coloured two-row strip (unique perfect match / <=2 mm) from the compact store
    strip <- mappability_strip_track_panel(df, display_range)
    if (!is.null(strip)) tracks$mappability_strip <- strip
  } else {
    tracks <- append_custom_seq_track(tracks, "mapability", mapability, function() {
      mapability_custom_seq_track_panel(df, display_range)
    })
  }
  list(custom_bigwig_panels = tracks)
}

#' Add an enabled custom sequence track when the backing file exists.
#' @noRd
append_custom_seq_track <- function(tracks, name, enabled, builder) {
  if (!isTRUE(enabled)) return(tracks)
  panel <- builder()
  if (!is.null(panel)) tracks[[name]] <- panel
  tracks
}

#' Build the phyloP browser panel when the species file is available.
#' @noRd
phylo_custom_seq_track_panel <- function(df, display_range) {
  custom_seq_track_panel_from_dir(
    df, display_range, "phyloP100way", "\\.phyloP100way\\.bw$", "P",
    "- Loading PhyloP track"
  )
}

#' Build the 28mer mappability browser panel when the species file is available.
#' @noRd
mapability_custom_seq_track_panel <- function(df, display_range) {
  custom_seq_track_panel_from_dir(
    df, display_range, "mapability", "28mers_mappability\\.bw$", "M",
    "- Loading mapability track"
  )
}

#' Find and build one custom sequence track from a reference sibling directory.
#' @noRd
custom_seq_track_panel_from_dir <- function(df, display_range, subdir,
                                            pattern, ylab, message) {
  bw_track <- custom_seq_track_file(df, subdir, pattern)
  if (is.null(bw_track)) return(NULL)
  print(message)
  custom_seq_track_panel_bigwig(display_range, bw_track, ylab)
}

#' Return the first matching custom sequence track file, or NULL.
#' @noRd
custom_seq_track_file <- function(df, subdir, pattern) {
  bw_dir <- file.path(dirname(df@fafile), subdir)
  if (!dir.exists(bw_dir)) return(NULL)
  bw_track <- list.files(bw_dir, pattern = pattern, full.names = TRUE)
  if (!length(bw_track)) return(NULL)
  bw_track[[1]]
}

#' Build a compact plotly bar panel from a custom sequence bigWig track.
#' @noRd
custom_seq_track_panel_bigwig <- function(grl, bigwig_path, ylab) {
  seqlevelsStyle(grl) <- seqlevelsStyle(rtracklayer::BigWigFile(bigwig_path))[1]
  dt <- coveragePerTiling(grl, bigwig_path)
  plot <- plotly::plot_ly(
    data = dt,
    x = ~position,
    y = ~count,
    type = "bar",
    marker = list(color = "black"),
    hoverinfo = "none",
    showlegend = FALSE
  )
  do.call(plotly::layout, c(list(plot), custom_seq_track_layout(grl, ylab)))
}

#' Plotly layout for compact custom browser sequence tracks.
#' @noRd
custom_seq_track_layout <- function(grl, ylab) {
  list(
    bargap = 0,
    margin = list(t = 0, r = 0, b = 0, l = 0, pad = 0),
    xaxis = custom_seq_track_xaxis(grl),
    yaxis = custom_seq_track_yaxis(ylab)
  )
}

#' X-axis layout for a custom sequence track.
#' @noRd
custom_seq_track_xaxis <- function(grl) {
  browser_set_xaxis_range(custom_seq_track_xaxis_base(), browser_display_x_range(grl))
}

#' Base x-axis style for custom sequence tracks.
#' @noRd
custom_seq_track_xaxis_base <- function() {
  list(title = list(text = ""), showticklabels = FALSE, ticks = "",
       showgrid = FALSE, zeroline = FALSE, showline = FALSE,
       fixedrange = FALSE)
}

#' Y-axis layout for compact custom sequence tracks.
#' @noRd
custom_seq_track_yaxis <- function(ylab) {
  list(title = list(text = ylab, font = list(size = 8)),
       showticklabels = FALSE, ticks = "", showgrid = FALSE,
       zeroline = FALSE, showline = FALSE, fixedrange = TRUE)
}


browser_track_panel_shiny <- function(mainPlotControls, bottom_panel, session,
                                      reads = mainPlotControls()$reads,
                                      withFrames = mainPlotControls()$withFrames,
                                      viewMode = ifelse(mainPlotControls()$viewMode, "genomic", "tx"),
                                      frames_type = mainPlotControls()$frames_type,
                                      frame_colors = mainPlotControls()$frame_colors,
                                      colors = mainPlotControls()$colors,
                                      kmers = mainPlotControls()$kmerLength,
                                      kmers_type = c("mean", "sum")[1],
                                      ylabels = bamVarName(mainPlotControls()$dff),
                                      lib_to_annotation_proportions = c(0.75, 0.25), lib_proportions = NULL,
                                      annotation_proportions = NULL, width = NULL, height = NULL,
                                      plot_name = "default", plot_title = NULL,
                                      display_sequence = "nt",
                                      seq_render_dist = ifelse(mainPlotControls()$is_cellphone, 100, 250),
                                      aa_letter_code = c("one_letter", "three_letters")[1],
                                      log_scale = mainPlotControls()$log_scale,
                                      BPPARAM = BiocParallel::SerialParam(),
                                      summary_track = mainPlotControls()$summary_track,
                                      summary_track_type = mainPlotControls()$summary_track_type,
                                      export.format = mainPlotControls()$export_format,
                                      zoom_range = mainPlotControls()$zoom_range,
                                      frames_subset = mainPlotControls()$frames_subset,
                                      profiles = NULL,
                                      use_fst = FALSE,
                                      selected_libraries = list(),
                                      templates = NULL) {
  time_before <- Sys.time()
  print("Creating track panel..")
  timing_messages <- isTRUE(getOption("RiboCrypt.browser_profile", FALSE))
  timing_enabled <- timing_messages || !is.null(rc_perf_file())  # perf trace: one line per phase (speed_perf_trace.R)
  timing_start <- if (timing_enabled) as.numeric(Sys.time()) else NULL
  timing_phase <- function(name) {
    if (!timing_enabled) return(invisible(NULL))
    now <- as.numeric(Sys.time())
    if (timing_messages) message(sprintf("[browser profile] %s: %.3f s", name, now - timing_start))
    rc_perf_log(paste0("track_panel:", name), timing_start, (now - timing_start) * 1000)
    timing_start <<- now
    invisible(NULL)
  }
  controls <- mainPlotControls()
  if (missing(reads)) reads <- controls$reads
  if (missing(withFrames)) withFrames <- controls$withFrames
  if (missing(viewMode)) viewMode <- ifelse(controls$viewMode, "genomic", "tx")
  if (missing(frames_type)) frames_type <- controls$frames_type
  if (missing(frame_colors)) frame_colors <- controls$frame_colors
  if (missing(colors)) colors <- controls$colors
  if (missing(kmers)) kmers <- controls$kmerLength
  if (missing(ylabels)) ylabels <- bamVarName(controls$dff)
  if (missing(seq_render_dist)) {
    seq_render_dist <- ifelse(controls$is_cellphone, 100, 250)
  }
  if (missing(log_scale)) log_scale <- controls$log_scale
  if (missing(summary_track)) summary_track <- controls$summary_track
  if (missing(summary_track_type)) summary_track_type <- controls$summary_track_type
  if (missing(export.format)) export.format <- controls$export_format
  if (missing(zoom_range)) zoom_range <- controls$zoom_range
  if (missing(frames_subset)) frames_subset <- controls$frames_subset
  client_dynamic <- isTRUE(controls$dynamic_display$client)
  if (client_dynamic) { frames_type <- "columns"; kmers <- 1L }
  # Input controller
  multiOmicsControllerView(use_fst, selected_libraries)
  timing_phase("track controls")
  # Get NGS data track panels
  try_dual_profiles <- client_dynamic && !use_fst && is.null(profiles)
  # optional coverage transform per library track (coverage_transform.R; NULL when off)
  # (the extra track, when on, replaces the coverage of every library track: track_extension.R)
  transforms <- if (is.null(profiles) && !use_fst && isTRUE(controls$cov_transform$active)) {
    if (track_ext_is_replacement(controls$cov_transform)) {
      track_ext_track_functions(controls$cov_transform, controls$dff)
    } else cov_transform_track_functions(controls$cov_transform, as.character(ORFik::runIDs(controls$dff)), withFrames)
  }
  dual_profiles <- if (try_dual_profiles) {
    browser_dynamic_dual_profiles(bottom_panel$display_range, reads, frames_subset, log_scale,
                                  transforms = transforms)
  } else NULL
  if (!is.null(dual_profiles)) profiles <- dual_profiles$raw
  if (is.null(profiles)) {
    profiles <- multiOmicsPlot_all_profiles(
      bottom_panel$display_range, reads, kmers,
      kmers_type, frames_type, frames_subset,
      withFrames, log_scale, BPPARAM, transforms = transforms
    )
  }
  smooth_profiles <- NULL
  if (client_dynamic) {
    smooth_profiles <- if (!is.null(dual_profiles)) {
      dual_profiles$smooth
    } else if (use_fst) {
      lapply(profiles, function(profile) smoothenMultiSampCoverage(
        data.table::copy(profile), 9L, kmers_type = "mean", split_by_frame = TRUE))
    } else if (!try_dual_profiles) {
      multiOmicsPlot_all_profiles(bottom_panel$display_range, reads, 9L,
        kmers_type, "area", frames_subset, withFrames, log_scale, BPPARAM, transforms = transforms)
    }
  }
  timing_phase("coverage profiles")
  if (track_ext_is_replacement(controls$cov_transform)) {
    # tracks without provider data show observed coverage: say so in their label
    labels <- track_ext_track_labels(profiles, ylabels, ylabels_full_name)
    ylabels <- labels$ylabels
    ylabels_full_name <- labels$ylabels_full_name
  }

  track_panel <- multiOmicsPlot_all_track_plots(
    profiles, withFrames, frame_colors,
    colors, ylabels, ylabels_full_name,
    bottom_panel$lines, frames_type,
    summary_track, summary_track_type,
    BPPARAM,
    templates = templates, is_cellphone = isTRUE(controls$is_cellphone)
  )
  # explain mode compares with observed counts (also when a coverage transform is shown)
  track_panel$plots <- explain_add_expected_traces(
    track_panel$plots, bottom_panel$explain_expected,
    if (is.null(bottom_panel$explain_expected)) profiles else cov_transform_observed(profiles), withFrames,
    log_scale, summary_track, frames_type
  )
  # dual mappers: the experiment's libraries, or (selection groups, use_fst) merged groups' all-mapper tracks
  if (!is.null(controls$reads_all) && (!use_fst || !is.null(controls$selection_routes))) {
    # dynamic client mode draws raw columns for unique mappers but swaps to smoothed
    # (k = 9) lines/areas for wide views: smooth the all-mapper area like the initial view
    kmers_all <- if (client_dynamic) (controls$kmerLength %||% 1L) else kmers
    profiles_all <- browser_dual_mapper_profiles(
      bottom_panel$display_range, controls$reads_all, kmers_all, kmers_type,
      frames_subset, log_scale, BPPARAM
    )
    track_panel$plots <- browser_add_dual_mapper_traces(
      track_panel$plots, profiles_all, summary_track, frames_type
    )
  }
  track_panel$plots <- mappability_shade_track_plots(track_panel$plots, bottom_panel$mappability_shading)
  timing_phase("track plots")
  timer_done_nice_print("Done (track panel):", time_before)
  time_before <- Sys.time()
  plot <- multiOmicsPlot_complete_plot(track_panel, bottom_panel,
    bottom_panel$display_range,
    proportions, seq_render_dist,
    display_sequence, aa_letter_code,
    input_id = session$ns("selectedRegion"),
    plot_name, plot_title, width, height,
    export.format, zoom_range, frame_colors
  )
  timing_phase("subplot assembly")
  timer_done_nice_print("Done (Final panel):", time_before)
  if (isTRUE(controls$dynamic_display$active)) {
    plot <- browser_apply_shared_x_range(plot, controls$dynamic_display$range)
    if (client_dynamic) {
      config <- if (!is.null(smooth_profiles)) {
        browser_dynamic_client_config(profiles, smooth_profiles, frame_colors,
          session$ns("dynamic_client_mode"), session$ns("dynamic_display_status"))
      }
      if (is.null(config)) {
        # The smoothed counts cannot use the raw columns' x coordinates on this draw.
        smooth_profiles <- NULL
      } else {
        plot <- htmlwidgets::onRender(plot, fetchJS("browser_dynamic_client.js"), config)
      }
    } else {
      plot <- htmlwidgets::onRender(plot, fetchJS("browser_dynamic_display.js"), list(
        active = TRUE, type = controls$dynamic_display$type,
        context = controls$dynamic_display$context, input_id = session$ns("dynamic_view")))
    }
  }
  plot <- browser_apply_y_range(plot, controls$y_range,
                                 browser_coverage_track_types(controls, profiles))
  plot <- browser_local_y_zoom(plot, controls$y_range,
    browser_coverage_track_types(controls, profiles), session$ns("local_y_max"),
    browser_display_x_range(bottom_panel$display_range))
  timing_phase("y-axis and zoom")
  # Server-only attribute: retain exactly the profiles used to draw these tracks.
  attr(plot, "coverage_export") <- list(profiles = profiles, smooth_profiles = smooth_profiles, labels = ylabels_full_name,
                                         summary = summary_track)
  return(plot)
}

click_plot_browser <- function(mainPlotControls, session) {
  time_before <- Sys.time()
  print("Starting loading + Profile + plot calc")

  a <- RiboCrypt::multiOmicsPlot_ORFikExp(
    display_range = mainPlotControls()$display_region,
    df = mainPlotControls()$dff,
    display_sequence = "nt",
    reads = mainPlotControls()$reads,
    trailer_extension = mainPlotControls()$extendTrailers,
    leader_extension = mainPlotControls()$extendLeaders,
    annotation = mainPlotControls()$annotation,
    viewMode = ifelse(mainPlotControls()$viewMode, "genomic", "tx"),
    kmers = mainPlotControls()$kmerLength,
    frames_type = mainPlotControls()$frames_type,
    custom_regions = mainPlotControls()$customRegions,
    custom_motif = mainPlotControls()$custom_sequence,
    log_scale = mainPlotControls()$log_scale,
    input_id = session$ns("selectedRegion"),
    summary_track = mainPlotControls()$summary_track,
    summary_track_type = mainPlotControls()$summary_track_type,
    export.format = mainPlotControls()$export_format
  )

  cat("lib loading + Coverage calc: ")
  print(round(Sys.time() - time_before, 2))
  return(a)
}

click_plot_boxplot <- function(boxPlotControls, session) {
  return(distribution_plot(
    boxPlotControls()$dff,
    boxPlotControls()$display_region,
    boxPlotControls()$annotation,
    boxPlotControls()$extendLeaders,
    boxPlotControls()$extendTrailers
  ))
}

click_plot_codon_shiny <- function(mainPlotControls, coverage) {
  click_plot_codon(coverage,
    min_ratio_change = mainPlotControls$ratio_thresh, min_total_N_codons = 100,
    exclude_start_stop = mainPlotControls$exclude_start_stop,
    codon_score = mainPlotControls$codon_score, differential = mainPlotControls$differential,
    background = mainPlotControls$background,
    only_significant_difexp = mainPlotControls$only_significant_difexp,
    format = mainPlotControls$plot_export_format
  )
}

filter_codon_start_stop <- function(dt) {
  dt <- dt[!grepl("^(#|\\*)", as.character(seqs))]
  dt[, relative_to_max_score := {
    max_score <- max(relative_to_max_score, na.rm = TRUE)
    if (!is.finite(max_score) || max_score == 0) {
      relative_to_max_score
    } else {
      relative_to_max_score / max_score * 100
    }
  }, by = .(variable, type)]
  dt[, seqs := droplevels(seqs)]
  dt
}

click_plot_codon <- function(dt, min_ratio_change = 1.7, min_total_N_codons = 100,
                             exclude_start_stop = FALSE, codon_score = "percentage",
                             differential = FALSE, background = NULL,
                             only_significant_difexp = FALSE, format = "png") {
  message("-- Plotting codon usage")

  plot <- if (differential) {
    dt <- ORFik::diff_exp_codon(
      dt, min_ratio_change, min_total_N_codons,
      exclude_start_stop, codon_score, background
    )
    ORFik::diff_exp_codon_plot(dt, min_total_N_codons, only_significant_difexp)
  } else {
    if (exclude_start_stop) dt <- filter_codon_start_stop(dt)
    ORFik::codon_dotplot(dt, codon_score, min_total_N_codons)
  }

  plotly_plot <- plotly::ggplotly(plot, tooltip = "text") %>%
    plotly::config(toImageButtonOptions = list(format = format, filename = "RC_codon_analysis"), displaylogo = FALSE)
  attr(plotly_plot, "input_data") <- dt
  return(plotly_plot)
}
