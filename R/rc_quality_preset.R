# Shared "quality filter" of library selections and the inhibitor-mix warning (app v2 phase 3, IDEAS S2 / S8).
#
# One rule for every page that summarises libraries: drop libraries with a P-site codon register flag, with
# frame 0 not the best frame at their main read length, and with too few CDS P-sites; optionally also below a
# QC grade. The rule works on the QC table of the collection (qc_collection_data(), all from stored products)
# and returns the kept subset plus the counts a page shows as chips.
#
# Recipe for a page (3 lines):
#   q   <- shiny::reactive(rc_quality_preset(subset(), rc_quality_table(collection()), preset = input$quality))
#   output$chips <- shiny::renderUI(rc_quality_chips(q()$counts))    # "n libraries from n studies used / excluded"
#   runs <- q()$table[keep == TRUE]                                   # or q()$subset: the filtered rc_subset
# Inhibitor mixes: output$warn <- renderUI(rc_inhibitor_mix_ui(rc_inhibitor_mix_warning(q()$subset, metadata)))

#' Presets of the quality filter
#'
#' `standard`: no codon register flag, frame 0 is the best frame at the main read length, at least 100,000 CDS
#' P-sites (the three reasons for QC grade D, R/qc_grades.R). `strict`: grade A or B (adds frame-0 share, depth and
#' the protocol-dependent TIS peak criteria of the grades). `off`: nothing removed.
#' @param preset "standard", "strict" or "off"
#' @return list(preset, label, register, frame, min_psites, grades (allowed grades or NULL), keep_ungraded)
#' @keywords internal
rc_quality_rule <- function(preset = c("standard", "strict", "off")) {
  preset <- match.arg(preset)
  d <- qc_grade_thresholds()$D$psites
  switch(preset,
    standard = list(preset = preset, label = "Standard", register = TRUE, frame = TRUE, min_psites = d, grades = NULL,
                    keep_ungraded = TRUE),
    strict = list(preset = preset, label = "Strict (QC grade A or B)", register = TRUE, frame = TRUE, min_psites = d,
                  grades = c("A", "B"), keep_ungraded = FALSE),
    off = list(preset = preset, label = "Off", register = FALSE, frame = FALSE, min_psites = 0, grades = NULL,
               keep_ungraded = TRUE))
}

#' Choices for a preset input
#' @keywords internal
rc_quality_choices <- function() c(Standard = "standard", `Strict (grade A / B)` = "strict", Off = "off")

#' One sentence describing a rule (for help texts)
#' @keywords internal
rc_quality_rule_text <- function(rule = rc_quality_rule()) {
  if (identical(rule$preset, "off")) return("Quality filter off: every selected library is used.")
  base <- sprintf("Excluded: libraries with a P-site codon register flag, with frame 0 not the best frame at their main read length, or with fewer than %s CDS P-sites",
                  qc_format_count(rule$min_psites))
  if (!is.null(rule$grades)) paste0(base, ", and libraries not graded ", paste(rule$grades, collapse = " or "), ".")
  else paste0(base, " (the reasons for QC grade D). Libraries without a QC measurement are kept and counted.")
}

#' QC columns the quality filter needs, for the libraries of a collection
#'
#' @param collection ORFik collection experiment, or a data.frame that already has the columns
#' @return data.table(Run, study, grade, register_bad, best_frame_top, psites, INHIBITOR), keyed by Run; NULL without
#'  a collection
#' @keywords internal
rc_quality_table <- function(collection) {
  if (is.null(collection)) return(NULL)
  tab <- if (is.data.frame(collection)) data.table::as.data.table(collection) else qc_collection_data(collection)$table
  col <- function(x, default) if (x %in% names(tab)) tab[[x]] else rep(default, nrow(tab))
  unique_depth <- as.numeric(col("psites_unique", NA_real_))
  out <- data.table::data.table(
    Run = as.character(tab$Run),
    study = as.character(col("BioProject", NA_character_)),
    grade = as.character(col("grade", NA_character_)),
    register_bad = as.logical(col("register_bad", NA)),
    best_frame_top = as.integer(col("best_frame_top", NA_integer_)),
    psites = ifelse(is.na(unique_depth), as.numeric(col("psites_all", NA_real_)), unique_depth),
    INHIBITOR = as.character(col("INHIBITOR", NA_character_)))
  study2 <- as.character(col("study", NA_character_))
  out[is.na(study) | !nzchar(study), study := sub("-.*", "", study2[is.na(out$study) | !nzchar(out$study)])]
  out[is.na(study) | !nzchar(study), study := "unknown"]
  out <- out[!duplicated(Run)]
  data.table::setkeyv(out, "Run")
  out
}

#' Apply the quality filter to a subset
#'
#' Reasons are exclusive and checked in this order: "register" (codon register flag), "frame" (frame 0 is not the
#' best frame at the main read length), "low_depth" (fewer than `rule$min_psites` CDS P-sites; unique mappers when
#' stored, else all), "grade" (not one of `rule$grades`). A library the QC table does not measure has reason
#' "ok" with `measured = FALSE` (kept unless the rule says otherwise).
#' @param subset rc_subset or NULL (all libraries of `qc`, one group "All")
#' @param qc rc_quality_table()
#' @param preset "standard", "strict" or "off"
#' @param rule rc_quality_rule(); overrides `preset`
#' @return list(subset = rc_subset of the kept libraries (NULL when none is kept), table = data.table(Run, group,
#'  study, measured, why, keep), counts = named integer (selected, kept, studies, register, frame, low_depth, grade,
#'  unmeasured, missing), rule)
#' @keywords internal
rc_quality_preset <- function(subset = NULL, qc, preset = "standard", rule = rc_quality_rule(preset)) {
  stopifnot(is.data.frame(qc), "Run" %in% names(qc))
  qc <- data.table::as.data.table(qc)
  groups <- if (is.null(subset)) data.table::data.table(Run = qc$Run, group = factor("All")) else rc_subset_table(subset)
  n_selected <- nrow(groups)
  tab <- groups[Run %in% qc$Run]
  q <- qc[match(tab$Run, qc$Run)]
  measured <- !is.na(q$psites) | !is.na(q$register_bad)
  why <- rep("ok", nrow(tab))
  if (!is.null(rule$grades)) {
    why[!(q$grade %in% rule$grades)] <- "grade"
    if (isTRUE(rule$keep_ungraded)) why[!measured] <- "ok"
  }
  if (rule$min_psites > 0) why[!is.na(q$psites) & q$psites < rule$min_psites] <- "low_depth"
  if (isTRUE(rule$frame)) why[!is.na(q$best_frame_top) & q$best_frame_top != 0L] <- "frame"
  if (isTRUE(rule$register)) why[q$register_bad %in% TRUE] <- "register"
  tab <- data.table::data.table(Run = tab$Run, group = droplevels(tab$group), study = q$study, measured = measured,
                                why = why, keep = why == "ok")
  kept <- tab[keep == TRUE]
  counts <- c(selected = n_selected, kept = nrow(kept), studies = data.table::uniqueN(kept$study),
              register = sum(why == "register"), frame = sum(why == "frame"), low_depth = sum(why == "low_depth"),
              grade = sum(why == "grade"), unmeasured = sum(kept$measured == FALSE), missing = n_selected - nrow(tab))
  out_subset <- NULL
  if (nrow(kept)) {
    if (is.null(subset)) {
      out_subset <- NULL   # NULL keeps meaning "all libraries"; pages use `table` for the kept Runs
    } else out_subset <- rc_subset_restrict(subset, kept$Run)
  }
  list(subset = out_subset, table = tab, counts = counts, rule = rule)
}

#' Chips for the counts of a quality filter (same look as the Codon atlas chips)
#' @param counts `counts` of rc_quality_preset(), optionally with more named integers
#' @param used_label text after "n libraries from n studies"
#' @param extra named list of additional chips: list(text = n) shown as "left out" chips
#' @param main logical: draw the "n libraries from n studies used" chip
#' @keywords internal
rc_quality_chips <- function(counts, used_label = "used", extra = NULL, main = TRUE) {
  n <- as.list(counts)
  fmt <- function(x) format(x, big.mark = ",")
  chip <- function(n, text, class = NULL) shiny::span(class = paste("ca-chip", class), shiny::tags$b(fmt(n)), " ", text)
  out <- function(key, text) if (isTRUE(n[[key]] > 0)) chip(n[[key]], text, "ca-out")
  shiny::div(class = "ca-chips",
    if (isTRUE(main)) chip(n$kept, sprintf("libraries from %s studies %s", fmt(n$studies), used_label), "ca-main"),
    out("register", "excluded: P-site register flag"),
    out("frame", "excluded: frame 0 not the best frame"),
    out("low_depth", "excluded: low depth"),
    out("grade", "excluded: QC grade"),
    if (isTRUE(n$unmeasured > 0)) chip(n$unmeasured, "without a QC measurement (kept)"),
    if (isTRUE(n$missing > 0)) chip(n$missing, "of the selection without data here"),
    lapply(names(extra), function(k) if (isTRUE(extra[[k]] > 0)) chip(extra[[k]], k)))
}

#' Class of a translation inhibitor label (curated INHIBITOR column)
#'
#' "initiation": harringtonine, lactimidomycin, retapamulin or Onc112 in any combination (ribosomes held at
#' start codons); "chx": cycloheximide; "none": no drug, flash frozen; "other": every other drug (chloramphenicol,
#' tigecycline, emetine, anisomycin, puromycin, ...).
#' @param x character
#' @return factor with levels none, chx, initiation, other
#' @keywords internal
rc_inhibitor_class <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x[is.na(x)] <- ""
  cls <- rep("other", length(x))
  cls[x %in% c("", "none", "frozen", "no", "nodrug", "no_drug")] <- "none"
  cls[grepl("^(chx|cycloheximide)$", x)] <- "chx"
  cls[grepl("harr|ltm|lactim|retapamulin|onc112", x)] <- "initiation"
  factor(cls, levels = c("none", "chx", "initiation", "other"))
}

#' Display names of the inhibitor classes
#' @keywords internal
rc_inhibitor_class_labels <- function() {
  c(none = "No drug / flash frozen", chx = "Cycloheximide", initiation = "Initiation inhibitor (harringtonine, lactimidomycin, ...)",
    other = "Other translation inhibitor")
}

#' Does a selection mix inhibitor classes?
#'
#' Elongation statistics (codon dwell, pause scores, stop and start peaks) depend on the inhibitor more than on
#' most biology. A group "mixes" when a second class holds at least `min_share` of its libraries (and at least
#' `min_libs`). Initiation-inhibitor libraries mixed with elongation libraries is the serious case (`severe`).
#' @param subset rc_subset or NULL (then all libraries of `metadata`, one group)
#' @param metadata data.frame(Run, INHIBITOR)
#' @param min_share,min_libs thresholds for the minority class
#' @return NULL when nothing is mixed; else list(text, severe, table = data.table(group, class, n))
#' @keywords internal
rc_inhibitor_mix_warning <- function(subset, metadata, min_share = 0.05, min_libs = 2L) {
  if (is.null(metadata) || !all(c("Run", "INHIBITOR") %in% names(metadata))) return(NULL)
  metadata <- data.table::as.data.table(metadata)
  groups <- if (is.null(subset)) data.table::data.table(Run = as.character(metadata$Run), group = factor("All"))
            else rc_subset_table(subset)
  groups <- groups[Run %in% metadata$Run]
  if (!nrow(groups)) return(NULL)
  groups[, class := rc_inhibitor_class(metadata$INHIBITOR[match(Run, metadata$Run)])]
  tab <- groups[, .(n = .N), by = .(group, class)]
  tab[, share := n / sum(n), by = group]
  real <- tab[n >= min_libs & share >= min_share]
  mixed <- real[, .(k = .N, initiation = any(class == "initiation") && .N > 1L), by = group][k > 1L]
  if (!nrow(mixed)) return(NULL)
  lab <- c(none = "no drug", chx = "cycloheximide", initiation = "initiation inhibitor", other = "other inhibitor")
  parts <- vapply(as.character(mixed$group), function(g) {
    x <- tab[group == g][order(-n)]
    paste0(if (data.table::uniqueN(groups$group) > 1L) paste0(g, ": "),
           paste(sprintf("%s %s", format(x$n, big.mark = ",", trim = TRUE), lab[as.character(x$class)]), collapse = ", "))
  }, character(1))
  severe <- any(mixed$initiation)
  text <- paste0("This selection mixes inhibitor treatments (", paste(parts, collapse = "; "), "). ",
                 if (severe) "Initiation-inhibitor libraries hold ribosomes at start codons: do not pool them with elongation libraries. "
                 else "Cycloheximide changes pauses and peaks: ",
                 "Compare within one inhibitor class, or split the selection by INHIBITOR in Select.")
  list(text = text, severe = severe, table = tab[order(group, -n)])
}

#' Alert box of an inhibitor-mix warning (NULL when there is none)
#' @keywords internal
rc_inhibitor_mix_ui <- function(warning) {
  if (is.null(warning)) return(NULL)
  shiny::div(class = paste("alert", if (isTRUE(warning$severe)) "alert-warning" else "alert-secondary", "rc-inhibitor-mix"),
             style = "font-size:0.86rem;padding:8px 12px;margin:6px 0 10px;max-width:920px",
             shiny::tags$b("Inhibitor mix. "), warning$text)
}

#' Is a library a profile of elongating cytosolic 80S ribosomes?
#'
#' TRUE for no drug / flash frozen / cycloheximide libraries that are not mito, disome or 40S fractions (the rule
#' of the Codon atlas product). Initiation inhibitors and other drugs are FALSE.
#' @param inhibitor,fraction character (curated INHIBITOR and FRACTION)
#' @return logical
#' @keywords internal
rc_elongation_library <- function(inhibitor, fraction = "") {
  fraction <- as.character(fraction); fraction[is.na(fraction)] <- ""
  rc_inhibitor_class(inhibitor) %in% c("none", "chx") & !grepl("mito|disome|^di$|ssu|40S", fraction, ignore.case = TRUE)
}
