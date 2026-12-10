# Controller for input validation
multiOmicsController <- function() {
  with(rlang::caller_env(), {
    annotation_list <- annotation_controller(
      df, display_range,
      annotation, annotation_names,
      leader_extension, trailer_extension, viewMode
    )
    display_range <- annotation_list$display_range
    annotation <- annotation_list$annotation
  })
}

# Controller for view input validation
multiOmicsControllerView <- function(
  use_fst = FALSE, selected_libraries = list()
) {
  caller <- rlang::caller_env()
  reads <- rlang::env_get(caller, "reads")
  withFrames <- rlang::env_get(caller, "withFrames")
  colors <- rlang::env_get(caller, "colors")
  kmers <- rlang::env_get(caller, "kmers")
  ylabels <- rlang::env_get(caller, "ylabels")
  lib_proportions <- rlang::env_get(caller, "lib_proportions")
  frames_type <- rlang::env_get(caller, "frames_type")
  annotation_proportions <- rlang::env_get(caller, "annotation_proportions")
  display_sequence <- rlang::env_get(caller, "display_sequence")
  viewMode <- rlang::env_get(caller, "viewMode")
  bottom_panel <- rlang::env_get(caller, "bottom_panel")
  lib_to_annotation_proportions <- rlang::env_get(caller, "lib_to_annotation_proportions")
  summary_track <- rlang::env_get(caller, "summary_track")

  if (!is(reads, "list")) reads <- list(reads)

  selection_count <- length(selected_libraries)

  if (length(withFrames) == 0) withFrames <- FALSE
  if (!(length(withFrames) %in% c(1, length(reads), selection_count))) stop("length of withFrames must be 0, 1 or the same as reads list")
  if (length(withFrames) == 1) withFrames <- rep(withFrames, length(reads))

  if (length(colors) == 0 && !use_fst) colors <- 1:length(reads)
  if (length(colors) == 0 && use_fst) colors <- selection_count

  if (!(length(colors) %in% c(1, length(reads), selection_count))) stop("length of colors must be 0, 1 or the same as reads list")

  if (length(colors) == 1 && !use_fst) colors <- rep(colors, length(reads))
  if (length(colors) == 1 && use_fst) colors <- rep(colors, selection_count)

  if (length(kmers) == 0) kmers <- 1
  if (!(length(kmers) %in% c(1, length(reads), selection_count))) stop("length of kmers must be 0, 1 or the same as reads list")

  if (length(kmers) == 1 && !use_fst) kmers <- rep(kmers, length(reads))
  if (length(kmers) == 1 && use_fst) kmers <- rep(kmers, selection_count)

  if (length(ylabels) == 0 && !use_fst) ylabels <- as.character(1:length(reads))
  if (length(ylabels) == 0 && use_fst) ylabels <- as.character(1:selection_count)

  if (!(length(ylabels) %in% c(1, length(reads), selection_count))) stop("length of ylabels must be 0, 1 or the same as reads list")

  if (length(ylabels) == 1 && !use_fst) ylabels <- rep(ylabels, length(reads))
  if (length(ylabels) == 1 && use_fst) ylabels <- rep(ylabels, selection_count)

  ylabels_full_name <- ylabels

  if (length(ylabels) > 5 && !use_fst) ylabels <- 1:length(reads)
  # selection groups keep their names (short form; the full name is the hover text of the label)
  if (length(ylabels) > 5 && use_fst) ylabels <- browser_dense_group_label(ylabels)

  if (length(lib_proportions) == 0) lib_proportions <- 1
  if (!(length(lib_proportions) %in% c(1, length(reads), selection_count))) stop("length of lib_proportions must be 0, 1 or the same as reads list")
  if (length(lib_proportions) == 1) {
    lib_proportions <- if (frames_type == "animate") {
      lib_proportions
    } else {
      if (!use_fst) rep(lib_proportions, length(reads)) else rep(lib_proportions, selection_count)
    }
  }
  lib_proportions <- lib_proportions / sum(lib_proportions)
  if (length(annotation_proportions) == 0) {
    if (display_sequence %in% c("none", FALSE)) {
      annotation_proportions <- c(0.35, 0.65)
    } else if (viewMode == "genomic") {
      lib_to_annotation_proportions <- c(0.6, 0.4)
      annotation_proportions <- c(0.2, 0.5, 0.3)
    } else { # tx coordinates
      annotation_proportions <- c(0.2, 0.2, 0.6)
      if (bottom_panel$annotation_layers > 1) {
        annotation_proportions[2] <- annotation_proportions[2] * sqrt(bottom_panel$annotation_layers)
      }
    }
  } else {
    annotation_proportions <- annotation_proportions / sum(annotation_proportions)
  }
  proportions <- c(lib_proportions * lib_to_annotation_proportions[1], annotation_proportions * lib_to_annotation_proportions[2])
  if (summary_track) proportions <- c(0.2, proportions * 0.8)

  if (bottom_panel$ncustom > 0) {
    custom_heights <- rep(0.12, bottom_panel$ncustom)
    custom_names <- names(bottom_panel$custom_bigwig_panels)
    if (length(custom_names) == bottom_panel$ncustom) custom_heights[custom_names == "junctions"] <- 0.24
    proportions <- c(proportions, custom_heights)
  }
  proportions <- proportions / sum(proportions)

  rlang::env_bind(
    caller,
    reads = reads,
    withFrames = withFrames,
    colors = colors,
    kmers = kmers,
    ylabels = ylabels,
    ylabels_full_name = ylabels_full_name,
    lib_proportions = lib_proportions,
    annotation_proportions = annotation_proportions,
    lib_to_annotation_proportions = lib_to_annotation_proportions,
    proportions = proportions
  )
}

# Controller for correct annotation definition
annotation_controller <- function(df, display_range, annotation, annotation_names = NULL,
                                  leader_extension, trailer_extension, viewMode) {
  # Load ranges if defined as character
  if (is(display_range, "character")) {
    display_range <- loadRegion(df, part = "tx", names.keep = display_range)
    if (length(display_range) == 0) stop("display_range specified as name of non existing transcript,
                                       did you specify a name from a different genome?")
  }
  if (is(annotation, "character")) {
    annotation <- loadRegion(df, part = annotation)
    if (length(annotation) == 0) stop("annotation specified on valid transcript,
                                    but does not contain this region, did you specify cds on
                                    a non coding RNA or leader for mRNA without defined leader?")
  }

  seqlevels(display_range) <- seqlevels(annotation)
  display_range <- GRangesList(display_range)

  if (!is.null(leader_extension) && is.numeric(leader_extension) && leader_extension != 0) {
    display_range <- extendLeaders(display_range, leader_extension)
  }
  if (!is.null(trailer_extension) && is.numeric(trailer_extension) && trailer_extension != 0) {
    display_range <- extendTrailers(display_range, trailer_extension)
  }

  if (!is.null(annotation_names)) {
    if (length(annotation_names) == 1) {
      if (annotation_names %in% annotation) {
        names(annotation) <- mcols(annotation)[[annotation_names]]
      } else {
        stop(wmsg("wrong annotation_names argument"))
      }
    } else if (length(annotation_names) == length(annotation)) {
      names(annotation) <- annotation_names
    } else {
      stop(wmsg("wrong annotation_names argument"))
    }
  }
  return(list(display_range = display_range, annotation = annotation))
}

#' Short track label of a selection group in the dense (> 5 tracks) layout
#' @param x character, group names
#' @param max_chars integer, longest label (longer names end in "...")
#' @keywords internal
browser_dense_group_label <- function(x, max_chars = browser_dense_label_chars()) {
  x <- as.character(x)
  long <- nchar(x) > max_chars
  x[long] <- paste0(substr(x[long], 1L, max_chars - 1L), "\u2026")
  x
}

#' Longest named track label in the dense layout (characters)
#' @keywords internal
browser_dense_label_chars <- function() 14L
