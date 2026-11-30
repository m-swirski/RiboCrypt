
#' Multi-omics plot using ORFik experiment input
#'
#' Customizable html plots for visualizing genomic data.
#' @inheritParams multiOmicsPlot_list
#' @param df an ORFik \code{\link[ORFik]{experiment}} or a list containing ORFik experiments.
#' Usually a list when you have split Ribo-seq and RNA-seq etc.
#' @param reference_sequence the genome reference, default ORFik::findFa(df)
#' @param reads the NGS libraries, as a list of \code{\link[GenomicRanges]{GRanges}}
#' with or without 'score' column for replicates. Can also be a covRle object
#' of precomputed coverage.
#' Default: \code{outputLibs(df, type = "pshifted", output.mode = "envirlist",
#' naming = "full", BPPARAM = BiocParallel::SerialParam())}
#' @param withFrames a logical vector, default
#' \code{libraryTypes(df, uniqueTypes = FALSE) \%in\% c("RFP", "RPF", "LSU", "TI")}
#' Alternative: a length 1 or same length as list length of "reads" argument.
#' @param ylabels character, default \code{bamVarName(df)}. Name of libraries in "reads" list argument.
#' @param plot_name character, default "default" (will create name from display_range name).
#' @param input_id character path, default: "", id for shiny to disply structures,
#'  should be "" for local users.
#' @param mappability_shading logical, default
#' \code{getOption("RiboCrypt.mappability_shading", FALSE)}. If TRUE, shade (light grey, behind
#' the coverage) regions where fewer than \code{mappability_shading_threshold} of the 28-mer
#' P-site positions are uniquely mappable. Uses the species mappability store or the
#' 28mers_mappability.bw track next to the genome; species without one get no shading.
#' @param mappability_shading_threshold numeric in 0..1, default
#' \code{getOption("RiboCrypt.mappability_shading_threshold", 0.5)}.
#' @param reads_all NULL (default) or all-mapper reads in the same layout as \code{reads}
#' (usually \code{reads} are then unique mappers). If given, all-mapper coverage is drawn as a
#' light grey area behind each track (NULL list elements skip a library).
#' @return the plot object
#' @importFrom GenomicFeatures extractTranscriptSeqs seqlevels<-
#' @importFrom GenomeInfoDb seqlevels
#' @importFrom GenomicRanges GRangesList mcols
#' @importFrom htmlwidgets onRender
#' @export
#' @examples
#' library(RiboCrypt)
#' df <- ORFik.template.experiment()[9,] #Use third library in experiment only
#' cds <- loadRegion(df, "cds")
#' multiOmicsPlot_ORFikExp(extendLeaders(extendTrailers(cds[1], 30), 30), df,
#'                         frames_type = "columns")
#' # Show 2 ribo-seq libs as animation
#' df <- ORFik.template.experiment()[9:10,]
#' multiOmicsPlot_ORFikExp(extendLeaders(extendTrailers(cds[1], 30), 30), df,
#'                         frames_type = "animate")
multiOmicsPlot_ORFikExp <- function(display_range, df, annotation = "cds",reference_sequence = findFa(df),
                                reads = outputLibs(df, type = "pshifted", output.mode = "envirlist",
                                                   naming = "full", BPPARAM = BiocParallel::SerialParam()),
                                viewMode = c("tx", "genomic")[1],
                                custom_regions = NULL,
                                leader_extension = 0, trailer_extension = 0,
                                withFrames = libraryTypes(df, uniqueTypes = FALSE) %in% c("RFP", "RPF", "LSU", "TI"),
                                frames_type = "lines", colors = NULL, kmers = NULL, kmers_type = c("mean", "sum")[1],
                                ylabels = bamVarName(df), lib_to_annotation_proportions = c(0.8,0.2),lib_proportions = NULL,
                                annotation_proportions = NULL, width = NULL, height = NULL,
                                plot_name = "default", plot_title = NULL,
                                display_sequence = c("both","nt", "aa", "none")[1], seq_render_dist = 100,
                                aa_letter_code = c("one_letter", "three_letters")[1],
                                annotation_names = NULL, start_codons = "ATG", stop_codons = c("TAA", "TAG", "TGA"),
                                custom_motif = NULL, log_scale = FALSE,
                                BPPARAM = BiocParallel::SerialParam(),
                                input_id = "", summary_track = FALSE,
                                summary_track_type = frames_type, export.format = "svg", frames_subset = "all",
                                zoom_range = NULL, tx_annotation = NULL, collapse_intron_flank = 100,
                                frame_colors = "R",
                                mappability_shading = rc_mappability_shading_default(),
                                mappability_shading_threshold = rc_mappability_shading_threshold(),
                                reads_all = NULL) {

  multiOmicsPlot_internal(display_range, df, annotation,reference_sequence,
                          reads,
                          viewMode,
                          custom_regions,
                          leader_extension, trailer_extension,
                          withFrames,
                          frames_type, colors, kmers, kmers_type,
                          ylabels, lib_to_annotation_proportions,lib_proportions,
                          annotation_proportions,width, height,
                          plot_name, plot_title,
                          display_sequence, seq_render_dist,
                          aa_letter_code,
                          annotation_names, start_codons, stop_codons,
                          custom_motif, log_scale, BPPARAM, input_id,
                          summary_track, summary_track_type, export.format, frames_subset,
                          zoom_range, tx_annotation, collapse_intron_flank, frame_colors,
                          mappability_shading = mappability_shading,
                          mappability_shading_threshold = mappability_shading_threshold,
                          reads_all = reads_all)

}
