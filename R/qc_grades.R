# QC grades of Ribo-seq libraries (app v2 QC section). All thresholds live in
# qc_grade_thresholds(); the UI help text is generated from the same list (qc_grade_help()).
# Inputs come from qc_collection_table(): frame-0 share at the read length with most P-sites
# (collection frame table), the QC table's TIS peak strength, unique-mapper CDS P-sites
# (score-weighted), and the codon register flag. Other library types are "not graded".

#' Grade thresholds (one place; shown in the app help)
#'
#' A: frame-0 share >= A$frame0_top at the top read length, TIS peak >= A$tis_peak, >= A$psites
#' unique CDS P-sites and no register flag. B: the same with the B values. D: register flag, frame 0
#' not the best frame at the top length, or < D$psites unique CDS P-sites. C: everything else.
#' @return list
#' @keywords internal
qc_grade_thresholds <- function() {
  list(A = list(frame0_top = 0.60, tis_peak = 1.5, psites = 1e6),
       B = list(frame0_top = 0.50, tis_peak = 1.1, psites = 3e5),
       D = list(psites = 1e5),
       graded_types = c("RFP", "Ribo-seq"))
}

#' Grade levels and their colours
#' @keywords internal
qc_grade_colours <- function() {
  c(A = "#1A9850", B = "#91CF60", C = "#FDAE61", D = "#D73027", `not graded` = "#BDBDBD")
}

#' Format a P-site count (1.2 M, 340 k)
#' @keywords internal
qc_format_count <- function(x) {
  out <- ifelse(is.na(x), "NA",
         ifelse(x >= 1e6, sprintf("%.1f M", x / 1e6),
         ifelse(x >= 1e3, sprintf("%.0f k", x / 1e3), sprintf("%.0f", x))))
  unname(out)
}

#' Grade libraries
#' @param tab data.table with LIBRARYTYPE, frame0_top, best_frame_top, top_length, tis_peak_strength,
#' psites_unique (psites_all used when unique is missing), register_bad, register_lengths
#' @param thresholds qc_grade_thresholds()
#' @return data.table(grade = factor of names(qc_grade_colours()), reasons = character; "; "-separated
#' explanations of every unmet A criterion and every D reason)
#' @keywords internal
qc_grade <- function(tab, thresholds = qc_grade_thresholds()) {
  n <- nrow(tab)
  col <- function(x, default = NA) if (x %in% names(tab)) tab[[x]] else rep(default, n)
  f0 <- as.numeric(col("frame0_top")); best <- as.integer(col("best_frame_top"))
  tis <- as.numeric(col("tis_peak_strength"))
  depth_unique <- as.numeric(col("psites_unique")); depth_all <- as.numeric(col("psites_all"))
  depth <- ifelse(is.na(depth_unique), depth_all, depth_unique)
  reg <- as.logical(col("register_bad")); reg_len <- as.character(col("register_lengths", ""))
  len <- col("top_length")
  type <- as.character(col("LIBRARYTYPE"))
  A <- thresholds$A; B <- thresholds$B; D <- thresholds$D

  graded <- type %in% thresholds$graded_types
  measured <- graded & !is.na(depth) & !is.na(f0)
  reg_flag <- reg %in% TRUE
  d_frame <- measured & !is.na(best) & best != 0L
  d_depth <- measured & depth < D$psites
  is_d <- measured & (reg_flag | d_frame | d_depth)
  pass <- function(t) measured & f0 >= t$frame0_top & !is.na(tis) & tis >= t$tis_peak &
    depth >= t$psites & !reg_flag
  grade <- ifelse(!graded, "not graded", ifelse(!measured, "not graded",
           ifelse(is_d, "D", ifelse(pass(A), "A", ifelse(pass(B), "B", "C")))))

  reason <- function(cond, text) ifelse(cond, text, NA_character_)
  depth_label <- ifelse(is.na(depth_unique), "CDS P-sites (all mappers)", "unique CDS P-sites")
  parts <- cbind(
    reason(!graded, sprintf("library type %s is not graded (Ribo-seq only)", type)),
    reason(graded & !measured, "no stored frame / length table for this library"),
    reason(measured & reg_flag, ifelse(nzchar(reg_len) & !is.na(reg_len),
                                       sprintf("codon register flag (contradicted lengths: %s)", reg_len),
                                       "codon register flag")),
    reason(d_frame, sprintf("frame %s, not frame 0, is the best frame at %s nt", best, len)),
    reason(d_depth, sprintf("only %s %s (D below %s)", qc_format_count(depth), depth_label,
                            qc_format_count(D$psites))),
    reason(measured & !d_frame & f0 < A$frame0_top,
           sprintf("frame-0 share %.3f at %s nt (A needs >= %.2f)", f0, len, A$frame0_top)),
    reason(measured & (is.na(tis) | tis < A$tis_peak),
           ifelse(is.na(tis), "TIS peak not measured",
                  sprintf("TIS peak %.2f (A needs >= %.1f)", tis, A$tis_peak))),
    reason(measured & !d_depth & depth < A$psites,
           sprintf("%s %s (A needs >= %s)", qc_format_count(depth), depth_label, qc_format_count(A$psites))))
  reasons <- apply(parts, 1L, function(r) paste(stats::na.omit(r), collapse = "; "))
  if (!n) reasons <- character()
  data.table::data.table(grade = factor(grade, levels = names(qc_grade_colours())), reasons = reasons)
}

#' Help text of the grades, generated from the thresholds
#' @return character, one line per grade
#' @keywords internal
qc_grade_help <- function(thresholds = qc_grade_thresholds()) {
  A <- thresholds$A; B <- thresholds$B; D <- thresholds$D
  rule <- function(t) sprintf("frame-0 share >= %.2f at the read length with most P-sites, TIS peak >= %.1f, >= %s unique CDS P-sites, no codon register flag",
                              t$frame0_top, t$tis_peak, qc_format_count(t$psites))
  c(A = paste("A:", rule(A)),
    B = paste("B:", rule(B)),
    C = "C: not A or B, and none of the D reasons",
    D = sprintf("D: codon register flag, frame 0 not the best frame at the top read length, or < %s unique CDS P-sites",
                qc_format_count(D$psites)),
    `not graded` = sprintf("Not graded: library types other than %s, or no stored frame table",
                           paste(thresholds$graded_types, collapse = " / ")),
    note = paste("P-sites are score-weighted (collapsed reads expanded). TIS peak = P-sites within 2 nt of",
                 "the start codon relative to the same width of CDS 16-55 nt downstream (1 = no peak; QC table). The codon register flag marks libraries",
                 "whose P-site offsets put the TIS / TTS peaks out of codon register."))
}
