#' Main controller for browser settings
#' Takes shiny input and converts to a proper list of settings
#' @noRd
browser_collection_controller_data <- function(input, selected_tx, display_region,
                                               experiment_df, tx,
                                               library_selections,
                                               library_selection_labels = NULL, kmer = input$kmer,
                                               cov_transform = list(active = FALSE)) {
  path <- collection_path_from_exp(experiment_df, selected_tx, grl_all = tx())
  profile_display_range <- browser_extend_display_range(display_region, input$extendLeaders,
                                                       input$extendTrailers, experiment_df)

  lib_sel <- normalize_library_selections(library_selections)
  if (length(lib_sel) == 0) {
    stop("No non-empty library selection groups available for observatory browse.")
  }

  runs <- unique(unlist(lib_sel, use.names = FALSE))
  reads <- load_collection(path, grl = profile_display_range, columns = runs)
  available_runs <- colnames(reads)
  matched_selections <- match_library_selections_to_runs(lib_sel, available_runs)
  lib_sel <- matched_selections$selections
  if (length(lib_sel) == 0) {
    stop("No selected runs are available for the chosen transcript in observatory browse.")
  }
  reads_mat <- as.matrix(reads)
  lib_sel <- apply_library_selection_labels(lib_sel, library_selection_labels)
  lib_sel <- rename_all_merged_library_selections(lib_sel, path)
  cov_transform <- track_ext_add_groups(cov_transform, lib_sel)  # extra track: "All merged" = merged track

  profiles <- if (isTRUE(cov_transform$active)) {
    tm <- cov_transform_group_matrix(reads_mat, matched_selections$selection_indices, cov_transform,
                                     profile_display_range)
    build_collection_profiles(as.list(seq_len(ncol(tm$transformed))), tm$transformed, kmer,
                              observed = tm$observed)
  } else build_collection_profiles(
    matched_selections$selection_indices,
    reads_mat,
    kmer
  )

  list(
    dff = experiment_df,
    reads = reads,
    profiles = profiles,
    library_selections = lib_sel,
    hash_suffix = collection_library_hash_suffix(lib_sel)
  )
}

get_zoom_range_controller <- function(zoom_range, display_region, max_size,
                                      viewMode, leader_extension, trailer_extension,
                                      zoom_range_flank = 10, df = NULL) {
  zoom_range <- get_zoom_range(
    zoom_range = zoom_range,
    display_region = display_region,
    max_size = max_size,
    viewMode = viewMode,
    leader_extension = leader_extension,
    trailer_extension = trailer_extension,
    zoom_range_flank = zoom_range_flank, df = df
  )

  if (!is.null(attr(zoom_range, "message"))) {
    showModal(modalDialog(
      title = "Invalid zoom range",
      attr(zoom_range, "message")
    ))
  }

  zoom_range
}

click_plot_browser_main_controller <- function(input, tx, cds, libs, df, user_info,
                                               library_selections = NULL,
                                               library_selection_labels = NULL,
                                               explorer_dataset = NULL, explorer_cache = NULL,
                                               selection = NULL) {
  {
    # Malformed genomic region: one inline error under the field, Settings stay open (QA 2026-12-12 r3 #20)
    if (!is.null(browser_genomic_region_problem(isolate(input$genomic_region)))) {
      try(shinyjs::removeClass(id = "floating_settings", class = "hidden"), silent = TRUE)
      shiny::req(FALSE)
    }
    time_before <- controller_init(input, id = "Browser")
    y_range <- browser_validate_y_range(input$y_range)
    browser_validate_zoom_range(input$zoom_range)  # before any data is read or drawn (QA 2026-12-12 #09)
    # selection: NULL (today's Tracks: the experiment's libraries) or list(routes, collection) from
    # selection_tracks_routes(): one track per selection group (selection_tracks_routing.R)
    is_selection <- !is.null(selection) && NROW(selection$routes) > 0
    is_observatory <- !is.null(library_selections) || is_selection
    if (is.null(user_info)) {
      user_info <- function() list(is_cellphone = FALSE, width = NULL)
    }
    user_info_value <- user_info()

    # Annotation
    display_region <- observed_tx_annotation(isolate(input$tx), tx)
    tx_annotation <- observed_cds_annotation(isolate(input$tx), tx,
                                             isolate(input$other_tx))
    cds_annotation <- observed_cds_annotation(isolate(input$tx), cds,
                                             isolate(input$other_tx))
    uorf_annotation <- observed_uorf_annotation(isolate(input$tx), df,
                                                isolate(input$other_tx), isolate(input$add_uorfs))
    translon_annotation <- observed_translon_annotation(isolate(input$tx), df(),
                                                        isolate(input$other_tx), isolate(input$add_translon),
                                                        isolate(input$add_translons_transcode))
    customRegions <- c(uorf_annotation, translon_annotation)
    # Optional coverage transform (experimental, off unless unlocked + switched on; coverage_transform.R)
    cov_transform <- cov_transform_controller(
      input, df(), isolate(input$tx), tx = display_region,
      cds = observed_cds_annotation(isolate(input$tx), cds, FALSE),
      mapper = if (isTRUE(input$unique_align) || isTRUE(input$dual_mappers)) "unique" else "all")
    # Optional extra track (experimental; track_extension.R): when on, its values replace the coverage of
    # the library tracks, through the per-track hook of the coverage transform (which it then takes over)
    track_ext <- list(active = FALSE)
    if (track_ext_wanted(input)) {  # locked or switched off: nothing below runs
      track_ext_src <- if (is_selection) {
        track_ext_sources(NULL, routes = selection$routes)
      } else if (!is.null(explorer_dataset)) {
        track_ext_sources(df(), groups = explorer_dataset$groups)
      } else if (!is.null(library_selections)) {
        track_ext_sources(df(), groups = library_selections())
      } else track_ext_sources(observed_exp_subset(isolate(input$library), libs, df))
      track_ext <- track_ext_controller(input, if (is_selection) selection$collection else df(),
                                        track_ext_src$runs, isolate(input$tx), merged = track_ext_src$merged)
      if (isTRUE(track_ext$active)) cov_transform <- track_ext_replacement(track_ext)
    }

    # View controller
    collapsed_introns_width <- input$collapsed_introns_width
    if (!input$collapsed_introns) collapsed_introns_width <- 0
    if (collapsed_introns_width > 0) {
      tx_annotation <- tx_annotation[tx_annotation %over% flankPerGroup(display_region)]
      display_region_gr <- reduce(unlistGrl(tx_annotation))
      display_region <- groupGRangesBy(display_region_gr, rep(names(display_region), length(display_region_gr)))
    }
    display_region <- genomic_string_to_grl(isolate(input$genomic_region), display_region,
                                            max_size = 1e6, isolate(input$viewMode),
                                            isolate(input$extendLeaders),
                                            isolate(input$extendTrailers),
                                            collapsed_introns_width)
    zoom_range <- get_zoom_range_controller(
      zoom_range = isolate(input$zoom_range),
      display_region = display_region,
      max_size = 1e6,
      viewMode = isolate(input$viewMode),
      leader_extension = isolate(input$extendLeaders),
      trailer_extension = isolate(input$extendTrailers),
      df = df()
    )

    dynamic <- browser_dynamic_settings(input, display_region, zoom_range, df())
    profiles <- NULL
    selected_library_groups <- NULL
    reads_all <- NULL
    selection_routes <- NULL
    fst_missing <- character()
    if (is_selection) {
      selection_data <- selection_tracks_controller_data(
        input, selection$routes, display_region, selection$collection, isolate(input$tx), tx,
        if (dynamic$active && isTRUE(input$withFrames) && !isTRUE(input$summary_track)) 1L else dynamic$kmer,
        cov_transform = cov_transform)
      dff <- selection_data$dff
      reads <- selection_data$reads
      profiles <- selection_data$profiles
      selected_library_groups <- selection_data$library_selections
      selection_routes <- selection_data$routes
      fst_missing <- selection_data$fst_missing
      reads_all <- selection_data$reads_all  # dual mappers: all-mapper area of merged groups
      selection_mapper_mode <- selection_data$mapper_mode
      # "Colour: Frame | Group": Group fills each group track with its group colour (no frame colours)
      selection_colour_mode <- selection_tracks_colour_mode(input$colour_mode)
      withFrames <- rep(isTRUE(isolate(input$withFrames)) && selection_colour_mode == "frame", length(profiles))
    } else if (is_observatory) {
      lib_labels <- if (is.null(library_selection_labels)) NULL else library_selection_labels()
      collection_data <- if (!is.null(explorer_dataset)) explorer_browser_controller_data(
        input, isolate(input$tx), display_region, df(), tx, explorer_dataset,
        explorer_cache, if (dynamic$active && isTRUE(input$withFrames) && !isTRUE(input$summary_track)) 1L else dynamic$kmer,
        cov_transform = cov_transform
      ) else browser_collection_controller_data(
        input = input,
        selected_tx = isolate(input$tx),
        display_region = display_region,
        experiment_df = df(),
        tx = tx,
        library_selections = library_selections(),
        library_selection_labels = lib_labels, kmer = if (dynamic$active && isTRUE(input$withFrames) && !isTRUE(input$summary_track)) 1L else dynamic$kmer,
        cov_transform = cov_transform
      )
      dff <- collection_data$dff
      reads <- collection_data$reads
      profiles <- collection_data$profiles
      selected_library_groups <- collection_data$library_selections
      withFrames <- rep(isTRUE(isolate(input$withFrames)), length(profiles))
    } else {
      dff <- observed_exp_subset(isolate(input$library), libs, df)
      if (nrow(dff) > 200) stop("Browser only supports up to 200 libraries for now,
                                use Observatory Browser / Megabrowser")
      reads_all <- NULL
      if (isTRUE(input$dual_mappers)) {
        # unique mappers as the main (frame coloured) tracks, all mappers as a grey area behind
        dual_reads <- browser_dual_mapper_reads(dff)
        uniqueMappers(dff) <- TRUE
        reads <- dual_reads$unique
        reads_all <- dual_reads$all
      } else {
        if (input$unique_align) uniqueMappers(dff) <- TRUE
        reads <- get_track_paths(dff)
      }
      if (isolate(input$withFrames)) {
        withFrames <- libraryTypes(dff, uniqueTypes = FALSE) %in% c("RFP", "RPF", "LSU", "TI")
      } else withFrames <- rep(FALSE, nrow(dff))
    }

    dynamic$client <- browser_dynamic_client_supported(dynamic$active, withFrames, input$summary_track)
    explain <- explain_controller(input, dff, tx(), display_region)

    # Hash strings for cache
    hash_strings <- hash_strings_browser(
      input, dff, collapsed_introns_width,
      is_cellphone = user_info_value$is_cellphone, display_region = display_region
    )
    hash_strings$hash_browser <- paste(hash_strings$hash_browser, dynamic$active, dynamic$client, dynamic$type, dynamic$kmer, paste(dynamic$range, collapse = ":"), sep = "|dynamic|")
    if (is_observatory) {
      hash_strings <- lapply(hash_strings, paste,
                             paste(selected_library_groups, collapse = "|sel|"),
                             sep = "|obs|")
    }
    if (is_selection) {
      hash_strings <- lapply(hash_strings, paste, selection_tracks_hash(selection_routes), selection_mapper_mode,
                             selection_colour_mode, sep = "|seltracks|")
    }
    hash_strings$hash_browser <- paste(hash_strings$hash_browser, track_ext_hash(track_ext), sep = "|ext|")
    if (isTRUE(cov_transform$active)) {
      cov_transform$note <- if (is_observatory) {
        cov_transform_note(cov_transform, unlist(selected_library_groups, use.names = FALSE), "collection")
      } else cov_transform_note(cov_transform, runIDs(dff), "library")
    }
    hash_strings$hash_browser <- paste(hash_strings$hash_browser, cov_transform_hash(cov_transform), sep = "|ct|")


    frames_subset <- input$frames_subset
    use_all_frames <- length(frames_subset) == 0 || any(c("","all") %in% frames_subset)
    if (use_all_frames) frames_subset <- "all"
    frame_colors <- isolate(input$colors)
    colors <- NULL

    timer_done_nice_print("-- Browser controller done: ", time_before)
    # This snapshot is cached at app scope by the regular and observatory
    # browsers. It must not contain session-owned reactiveValues.
    list(dff = dff,
                   display_region = display_region,
                   customRegions = customRegions,
                   extendTrailers = input$extendTrailers,
                   extendLeaders = input$extendLeaders,
                   export_format = input$plot_export_format,
                   summary_track = input$summary_track,
                   summary_track_type = input$summary_track_type,
                   viewMode = input$viewMode,
                   collapsed_introns_width = collapsed_introns_width,
                   kmerLength = dynamic$kmer,
                   frames_type = dynamic$type,
                   dynamic_display = dynamic,
                   annotation = cds_annotation,
                   tx_annotation = tx_annotation,
                   reads = reads,
                   custom_sequence = custom_motif_controller(input$customSequence),
                   log_scale = input$log_scale,
                   phyloP = input$phyloP,
                   withFrames = withFrames,
                   y_range = y_range,
                   zoom_range = zoom_range,
                   frames_subset = frames_subset,
                   mapability = input$mapability,
                   mappability_shading = isTRUE(input$mappability_shading),
                   mappability_shading_threshold = rc_mappability_shading_threshold(),
                   reads_all = reads_all,
                   explain = explain,
                   track_ext = track_ext,
                   cov_transform = cov_transform,
                   junctions = junction_controller(input),
                   exon_strip = exon_strip_controller(input, tx(), explain, collapsed_introns_width),
                   custom_annot = custom_annot_controller(input, tx(), cds()),
                   sequence_flags = sequence_flags_controller(input, dff),
                   frame_colors = frame_colors,
                   colors = colors,
                   library_selections = selected_library_groups,
                   profiles = profiles,
                   selection_routes = selection_routes,
                   selection_fst_missing = fst_missing,
                   mapper_mode = browser_controls_mapper_mode(is_selection, selection_mapper_mode, input),
                   is_cellphone = user_info_value$is_cellphone,
                   user_browser_width = user_info_value$width,
                   hash_bottom = hash_strings[["hash_bottom"]],
                   hash_browser = hash_strings[["hash_browser"]],
                   hash_expression = hash_strings[["hash_expression"]])
  }
}

click_plot_browser_allsamp_controller <- function(input, df, gene_name_list, cds, tx) {
    time_before <- controller_init(input, id = "Mega Browser")

    # Input copies
    dff <- df()

    id <- isolate(input$tx)
    region_type <- isolate(input$region_type)
    leader_extension <- isolate(input$extendLeaders)
    trailer_extension <- isolate(input$extendTrailers)
    display_annot <- isolate(input$display_annot)
    viewMode <- isolate(input$viewMode)


    # Single locus (meta-loci over motif sets moved to the Meta-loci page, app v2)
    # annotation extractors
    annotation_list <- subset_tx_by_region(dff, id, region_type, cds(), tx())
    tx_annotation <- display_region <- annotation_list$region
    cds_annotation <- observed_cds_annotation_internal(id,
                                                       annotation_list$cds_annotation,
                                                       isolate(input$other_tx))

    collapsed_introns_width <- input$collapsed_introns_width
    if (!input$collapsed_introns) collapsed_introns_width <- 0
    if (collapsed_introns_width > 0) {
      tx_annotation <- tx_annotation[tx_annotation %over% flankPerGroup(display_region)]
      display_region_gr <- reduce(unlistGrl(tx_annotation))
      display_region <- groupGRangesBy(display_region_gr, rep(names(display_region), length(display_region_gr)))
    }
    display_region <- genomic_string_to_grl(isolate(input$genomic_region), display_region,
                                            max_size = 1e6, viewMode,
                                            leader_extension, trailer_extension,
                                            collapsed_introns_width)
    if (isTRUE(leader_extension > 5e5)) stop("Maximum leader extension is 5e5 nt")
    if (isTRUE(trailer_extension > 5e5)) stop("Maximum trailer extension is 5e5 nt")
    display_region <- browser_extend_display_range(display_region, leader_extension, trailer_extension, dff)

    table_path <- collection_path_from_exp(dff, id, isolate(gene_name_list()),
                                           grl_all = display_region)

    # Generic input copies
    clusters <- isolate(input$clusters)
    ratio_interval <- isolate(input$ratio_interval)
    metadata_field <- isolate(input$metadata)
    other_gene <- isolate(input$other_gene)
    enrichment_term <- megabrowser_enrichment_term_value(isolate(input$enrichment_term))
    summary_track <- isolate(input$summary_track)
    normalization <- megabrowser_normalization_value(isolate(input$normalization))
    kmer <- isolate(input$kmer)
    min_count <- isolate(input$min_count)
    frame <- isolate(input$frame)
    translon_annotation <- observed_translon_annotation(
      isolate(input$tx),
      dff,
      isolate(input$other_tx),
      isolate(input$add_translon),
      isolate(input$add_translons_transcode)
    )
    customRegions <- translon_annotation

    # Generic validators and geters
    min_count <- controller_min_count(min_count)  # QA7 H08: never negative
    validate_enrichment_term(enrichment_term, clusters, ratio_interval, other_gene,
                             metadata_field)
    ratio_interval <- get_ratio_interval(ratio_interval)
    # Library sizes (Run-keyed) only when CPM or "Sort by other gene" needs them.
    lib_sizes_file <- lib_sizes <- NULL
    if (normalization == "cpm" || isTruthy(other_gene)) {
      lib_sizes_file <- collection_lib_sizes_file(dff)
      lib_sizes <- tryCatch(collection_lib_sizes(lib_sizes_file, runIDs(dff)),
                            error = function(e) shiny::validate(shiny::need(FALSE, conditionMessage(e))))
      lib_sizes_file <- paste(lib_sizes_file, file.mtime(lib_sizes_file))
    }
    other_tx_hash <- other_tx <- NULL
    if (isTruthy(other_gene)) {
      print(paste("Sorting on", other_gene))
      other_tx <- tx_from_gene_list(isolate(gene_name_list()), other_gene)[1]
      other_tx_hash <- paste0("sortOther:", other_tx)
    }

    frame_phase <- NULL
    if (isTRUE(frame)) {
      all_cds <- cds()
      cds_index <- match(id, names(all_cds))
      if (!is.na(cds_index)) frame_phase <- megabrowser_cds_phase(display_region, all_cds[cds_index])
    }
    # Hash strings
    # "norm_v2": normalisation schema of 2026-12-01 (cached tables of the scrambled tpm are not reused)
    table_hash <- paste(name(dff), id, table_path, "norm_v2", lib_sizes_file, clusters, min_count,
                        region_type, paste(metadata_field, collapse = ":"), normalization, frame,
                        kmer, other_tx_hash, paste(ratio_interval, collapse = ":"), enrichment_term,
                        isolate(input$add_translon), isolate(input$add_translons_transcode),
                        leader_extension, trailer_extension,
                        isolate(input$viewMode), isolate(input$genomic_region), collapsed_introns_width, sep = "|_|")
    table_plot_hash <- paste(table_hash, isolate(input$other_tx), "plotly", # renderer: plotly only since 2026-12-03 (key kept)
                             summary_track, isolate(input$heatmap_color),
                             isolate(input$color_mult), sep = "|_|")

    timer_done_nice_print("-- Mega Browser controller done: ", time_before)
    # The mega-browser controller is cached across sessions as well.
    list(dff = dff,
                   id = id,
                   display_region = display_region,
                   tx_annotation = tx_annotation,
                   annotation = cds_annotation,
                   customRegions = customRegions,
                   table_path = table_path,
                   lib_sizes = lib_sizes,
                   metadata_field = metadata_field,
                   normalization = normalization,
                   kmer = kmer,
                   min_count = min_count,
                   viewMode = viewMode,
                   collapsed_introns_width = collapsed_introns_width,
                   subset = NULL,
                   region_type = region_type,
                   group_on_tx_tpm = other_tx,
                   ratio_interval = ratio_interval,
                   frame = frame,
                   frame_phase = frame_phase,
                   clusters = clusters,
                   summary_track = summary_track,
                   enrichment_term = enrichment_term,
                   table_hash = table_hash,
                   table_plot_hash = table_plot_hash)
}

controller_init <- function(input, id = "Browser") {
  time_before <- Sys.time()
  print(paste("-",  id, "controller"))
  shinyjs::toggleClass(id = "floating_settings", class = "hidden", condition = TRUE)
  print(paste("Gene:", isolate(input$gene)))
  print(paste("Tx:", isolate(input$tx)))
  if (isolate(input$tx) == "") stop("Empty transcript isoform given!")
  return(time_before)
}

click_plot_browser_new_controller <- function(input, tx, cds, libs, df) {
  {
    print(paste("here is gene!", isolate(input$gene)))
    print(paste("here is tx!", isolate(input$tx)))
    display_region <- observed_tx_annotation(isolate(input$tx), tx)
    annotation <- observed_cds_annotation(isolate(input$tx), cds,
                                          isolate(input$other_tx))
    dff <- observed_exp_subset(isolate(input$library), libs, df)
    customRegions <- load_custom_regions(isolate(input$useCustomRegions), df)

    #reads <- load_reads(dff, "cov")
    reads <- filepath(dff, "bigwig", suffix_stem = c("_pshifted", ""))
    trailer_extension <- input$extendTrailers
    leader_extension <- input$extendLeaders
    export.format <- input$plot_export_format
    summary_track <- input$summary_track
    summary_track_type <- input$summary_track_type
    viewMode <- input$viewMode
    kmers <- input$kmer
    frames_type <- input$frames_type

    #other defaults
    annotation_names <- NULL
    display_sequence <- "both"
    withFrames <- libraryTypes(dff, uniqueTypes = FALSE) %in% c("RFP", "RPF", "LSU")
    lib_proportions <- NULL
    colors = NULL
    ylabels = bamVarName(dff)
    lib_to_annotation_proportions <- c(0.8,0.2)

    multiOmicsController()

    reactiveValues(dff = dff,
                   display_region = display_region,
                   customRegions = customRegions,
                   extend_trailers = extend_trailers,
                   extend_leaders = extend_trailers,
                   export.format = export.format,
                   summary_track = summary_track,
                   summary_track_type = summary_track_type,
                   viewMode = viewMode,
                   kmers = kmers,
                   frames_type = frames_type,
                   annotation = annotation,
                   reads = reads,
                   withFrames = withFrames,
    )
  }
}

click_plot_heatmap_main_controller <- function(input, tx, cds, libs, df,
                                               minFiveUTR = NULL) {
  display_region <- observed_gene_heatmap(isolate(input$tx), tx)
  cds_display <- observed_cds_heatmap(isolate(input$tx), cds, length_table = NULL,
                              minFiveUTR = minFiveUTR, df = df())
  dff <- observed_exp_subset(isolate(input$library), libs, df)

  additional_extension <- 0
  shift_table <- data.table()
  if (!is.null(input$p_shifted)) {
    shift_table <- load_library_shift_table(dff)
    if (nrow(shift_table) > 0) {
      shift_table <- shift_table[
        fraction %between% c(input$readlength_min, input$readlength_max)
      ]
      if (!input$p_shifted && nrow(shift_table) > 0) {
        additional_extension <- max(abs(shift_table$offsets_start))
      }
    }
  }

  hash_string_anchor <-  paste(input$extendLeaders + additional_extension,
                               input$extendTrailers + additional_extension,
                               input$region, input$customSequence, sep = "|__|")

  hash_string <- paste(hash_string_anchor,
                       input$normalization,
                       paste(orfik_name_decider(dff, naming = "full"), collapse = "|__|"),
                       input$readlength_min,
                       input$readlength_max, sep = "|__|")

  time_before <- Sys.time()
  reads <- load_covRleList(dff)

  cat("Library loading: "); print(round(Sys.time() - time_before, 2))
  message("-- Data loading complete")
  reactiveValues(dff = dff,
                 display_region = display_region,
                 extendTrailers = input$extendTrailers + additional_extension,
                 extendLeaders = input$extendLeaders + additional_extension,
                 viewMode = input$viewMode,
                 cds_display = cds_display,
                 region = input$region,
                 readlength_min = input$readlength_min,
                 readlength_max = input$readlength_max,
                 normalization = input$normalization,
                 summary_track = input$summary_track,
                 custom_sequence = custom_motif_controller(input$customSequence),
                 p_shifted = input$p_shifted,
                 shift_table = shift_table,
                 reads = reads,
                 hash_string_anchor = hash_string_anchor,
                 hash_string = hash_string,)
}

click_plot_codon_main_controller <- function(input, tx, cds, libs, df, length_table) {
  cds_display <- observed_cds_heatmap(isolate(input$tx), cds, length_table,
                                      minFiveUTR = 3)
  all_libs <- isolate(input$library)
  background <- if (isTruthy(input$background)) {
    all_libs <- unique(c(all_libs, isolate(input$background)))
    orfik_name_decider(observed_exp_subset(isolate(input$background), libs, df), "full")
  }
  dff <- observed_exp_subset(all_libs, libs, df)

  time_before <- Sys.time()
  reads <- load_covRle(dff)
  names <- orfik_name_decider(dff, "full")
  names(reads) <- names

  filter_value <- input$codon_filter_value
  normalization <- input$normalization
  differential <- input$differential
  exclude_start_stop <- input$exclude_start_stop
  ratio_thresh <- input$ratio_thresh
  only_significant_difexp <- input$only_significant_difexp


  plot_export_format <- isolate(input$plot_export_format)

  hash_string <- paste(name(dff), names, filter_value, paste(background, collapse = "|lib|"), sep = "|__|")
  hash_string_plot <- paste(hash_string, normalization, differential,
                            exclude_start_stop, ratio_thresh, plot_export_format,
                            only_significant_difexp, sep = "|__|")
  if (differential & length(names) == 1) stop("For differential mode you need at least 2 libraries!")

  cat("Library loading: "); print(round(Sys.time() - time_before, 2))
  message("-- Data loading complete")
  reactiveValues(dff = dff,
                 cds_display = cds_display,
                 reads = reads,
                 normalization = input$normalization,
                 codon_score = input$codon_score,
                 filter_value = filter_value,
                 differential = differential,
                 ratio_thresh = ratio_thresh,
                 exclude_start_stop = exclude_start_stop,
                 background = background,
                 only_significant_difexp = only_significant_difexp,
                 plot_export_format = plot_export_format,
                 hash_string = hash_string,
                 hash_string_plot = hash_string_plot)
}

click_plot_DEG_main_controller <- function(input, df, all_libs, factor = NULL) {
  if (nrow(df()) < 2) stop("Differential expression only allowed for studies with > 1 sample")
  diff_method <- isolate(input$diff_method)
  draw_unregulated <- isolate(input$draw_unnreg)
  conditions <- isolate(input$condition)
  target.contrast <- input$factor
  if (diff_method == "DESeq2" & length(conditions) != 2)
    stop("For DESeq2 method, you must specify 2 levels for the contrast on factor: ", target.contrast)
  # dff <- df()[which(df()$condition %in% conditions),]
  dff <- df()
  design <- factor


  pairs <- list(conditions)
  # pairs <- combn.pairs(unlist(dff[, target.contrast]))
  pval <- isolate(input$pval)

  full <- isolate(input$other_tx)
  libs <- paste(orfik_name_decider(dff, naming = "full"), collapse = "")
  group_1 <- input$library1
  group_2 <- input$library2
  plot_export_format <- isolate(input$plot_export_format)

  hash_string_pre <- paste(libs, diff_method, full, paste(group_1, collapse = "|"),
                           paste(group_2, collapse = "|"),
                           sep = "_|-|_")
  hash_string_full <- paste(pval, conditions, plot_export_format,
                            hash_string_pre, sep = "_|-|_")
  hash_string_plot <- paste(draw_unregulated, plot_export_format, hash_string_full,
                            sep = "_|-|_")
  time_before <- Sys.time()
  print("experiment subsetting based on condition")
  reactiveValues(dff = dff, draw_unregulated = draw_unregulated,
                 design = design,
                 target.contrast = target.contrast,
                 all_libs = isolate(all_libs()),
                 group_1 = group_1, group_2 = group_2,
                 pairs = pairs, pval = pval,
                 diff_method = diff_method,
                 full = full,
                 plot_export_format = plot_export_format,
                 hash_string_pre = hash_string_pre,
                 hash_string_full = hash_string_full,
                 hash_string_plot = hash_string_plot)
}

#' Mapper mode of the browser tracks, for the coverage table manifest (QA round 3, 09); NULL when unknown
#' @noRd
browser_controls_mapper_mode <- function(is_selection, selection_mapper_mode, input) {
  if (isTRUE(is_selection)) return(if (length(selection_mapper_mode) == 1L) as.character(selection_mapper_mode))
  if (isTRUE(shiny::isolate(input$dual_mappers))) return("dual: unique mappers (tracks) + all mappers (area)")
  u <- shiny::isolate(input$unique_align)
  if (is.null(u)) NULL else if (isTRUE(u)) "unique mappers" else "all mappers"
}

#' Minimum read count of the heatmap controller: blank, non-numeric or negative input means 0 (QA7 H08)
#' @keywords internal
controller_min_count <- function(x) {
  v <- suppressWarnings(as.numeric(x))
  if (length(v) != 1L || is.na(v) || v < 0) 0 else v
}
