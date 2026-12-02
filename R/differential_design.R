# Differential expression, part 1: contrasts from the SOURCE DESIGN of a study.
#
# Input is one row per library with the curated design columns of the metadata sheets
# (CELL_LINE, TISSUE, CONDITION, GENE, TIMEPOINT, INHIBITOR, FRACTION, REPLICATE, BATCH) and a
# modality (rna, ribo, disome, ssu). A "cell" is one combination of the design factors.
#  - Biological factors (CELL_LINE, TISSUE, CONDITION, GENE, TIMEPOINT) define contrasts shared by
#    the modalities: two cells that differ in exactly ONE factor. RNA and Ribo (and disome, SSU) of
#    a contrast are the libraries of the same two biological cells in each modality: pairs come
#    from the design, never from KEEP or naming tags.
#  - Protocol factors (INHIBITOR, FRACTION) are properties of one modality (arrest drug, cell
#    fraction): they give single-modality contrasts only, and inside a biological contrast both
#    arms of a modality must share them.
# Nothing is tested here; arms with fewer than two libraries are kept and flagged, the statistics
# then report effect sizes without p-values for them.

#' Modalities (names = internal ids, values = labels)
#' @keywords internal
differential_modalities <- function() c(rna = "RNA", ribo = "Ribo", disome = "Disome", ssu = "SSU (40S)")

#' Count region used per modality
#' @keywords internal
differential_count_regions <- function() c(rna = "mrna", ribo = "cds", disome = "cds", ssu = "leaders")

#' Ratio measures: interaction of two modalities (numerator minus denominator log2 fold change)
#' @keywords internal
differential_ratios <- function() {
  list(te = list(num = "ribo", den = "rna", label = "TE (Ribo / RNA)"),
       collision = list(num = "disome", den = "ribo", label = "Disome / Ribo"),
       disome_rna = list(num = "disome", den = "rna", label = "Disome / RNA"),
       scanning = list(num = "ssu", den = "rna", label = "SSU / RNA"),
       initiation = list(num = "ribo", den = "ssu", label = "Ribo / SSU"))
}

#' Labels of all measures (modalities and ratios)
#' @param short logical, short axis names
#' @keywords internal
differential_measure_labels <- function(short = FALSE) {
  r <- differential_ratios()
  lab <- c(differential_modalities(), vapply(r, function(x) x$label, character(1)))
  if (short) lab[] <- sub(" \\(.*", "", lab)
  lab
}

#' @keywords internal
differential_bio_factors <- function() c("CELL_LINE", "TISSUE", "CONDITION", "GENE", "TIMEPOINT")
#' @keywords internal
differential_protocol_factors <- function() c("INHIBITOR", "FRACTION")

#' Map a LIBRARYTYPE / libtype to a modality id (NA when not supported)
#' @keywords internal
differential_modality_of <- function(libtype) {
  x <- toupper(trimws(as.character(libtype)))
  out <- rep(NA_character_, length(x))
  out[x %in% c("RFP", "RPF", "RIBO", "RIBO-SEQ", "80S", "LSU")] <- "ribo"
  out[x %in% c("RNA", "RNA-SEQ", "MRNA", "TOTAL RNA")] <- "rna"
  out[x %in% c("DISOME", "DISOME-SEQ", "DI")] <- "disome"
  out[x %in% c("SSU", "40S", "TCP")] <- "ssu"
  out
}

#' Clean a sample table: required columns, character values, NA -> ""
#' @param samples data.frame with Run, modality and any of the design columns
#' @return data.table(Run, modality, <design factors>, REPLICATE, BATCH), one row per Run x modality
#' @keywords internal
differential_samples <- function(samples) {
  x <- data.table::as.data.table(samples)
  if (!all(c("Run", "modality") %in% names(x))) stop("samples need the columns Run and modality")
  cols <- c(differential_bio_factors(), differential_protocol_factors(), "REPLICATE", "BATCH")
  for (j in setdiff(cols, names(x))) data.table::set(x, j = j, value = "")
  for (j in cols) {
    v <- trimws(as.character(x[[j]])); v[is.na(v) | v == "NA"] <- ""
    data.table::set(x, j = j, value = v)
  }
  # Baseline spellings of CONDITION differ between the sheets of the modalities (WT, control, "",
  # untreated): they are one level, "control", so that the cells of a study match across modalities.
  x[differential_is_control(CONDITION), CONDITION := "control"]
  x <- x[, c("Run", "modality", cols), with = FALSE]
  x[, Run := as.character(Run)]
  x <- x[!is.na(modality) & modality %in% names(differential_modalities())]
  unique(x, by = c("Run", "modality"))
}

#' Design of an ORFik experiment as a sample table (fallback when no metadata sheet is available)
#'
#' stage -> CELL_LINE, condition -> CONDITION, fraction -> FRACTION, rep -> REPLICATE. The
#' experiment columns are a compressed copy of the sheet, so the sheet is preferred.
#' @param df ORFik experiment
#' @return data.table for differential_samples()
#' @keywords internal
differential_samples_from_experiment <- function(df) {
  col <- function(n) if (n %in% colnames(df)) as.character(df[[n]]) else rep("", nrow(df))
  runs <- if ("Run" %in% colnames(df)) as.character(df$Run) else ORFik::bamVarName(df)
  differential_samples(data.table::data.table(
    Run = runs, modality = differential_modality_of(col("libtype")), CELL_LINE = col("stage"),
    CONDITION = col("condition"), FRACTION = col("fraction"), REPLICATE = col("rep")))
}

#' Is a factor level a control / baseline level?
#' @keywords internal
differential_is_control <- function(level) {
  x <- tolower(trimws(level))
  x == "" | grepl(paste0("^(wt|wildtype|wild[ _-]?type|control|ctrl|ctl|untreated|untr|mock|dmso|vehicle|veh|none|",
                         "normal|healthy|parental|empty|ev|nt|ntc|scr|scramble[d]?|si?ctrl|sh?ctrl|sinc|shnc|",
                         "sicontrol|shcontrol|siscr.*|shscr.*|non[ _-]?target.*|luc|gfp|shgfp|siluc|shluc|",
                         "0|0 ?h|0 ?hr?s?|0 ?min|0 ?m|t0|unstim.*|unstarved|fed|basal|steady[ _-]?state|normoxia)$"), x)
}

# Order two levels as (comparison, reference): control-like level is the reference; otherwise the
# smaller time / number, then alphabetical order.
differential_orient <- function(a, b) {
  ca <- differential_is_control(a); cb <- differential_is_control(b)
  if (ca != cb) return(if (ca) c(b, a) else c(a, b))
  na <- suppressWarnings(as.numeric(sub("^([0-9.]+).*", "\\1", a))); nb <- suppressWarnings(as.numeric(sub("^([0-9.]+).*", "\\1", b)))
  if (is.finite(na) && is.finite(nb) && na != nb) return(if (na < nb) c(b, a) else c(a, b))
  if (a < b) c(b, a) else c(a, b)
}

differential_show <- function(v) ifelse(v == "", "none", v)

# Pairs of levels to compare inside one stratum: all pairs up to `all_pairs_max` levels, else every
# level against the reference (first control-like level, else the first level).
differential_level_pairs <- function(levels, all_pairs_max = 4L) {
  levels <- sort(unique(levels))
  if (length(levels) < 2L) return(NULL)
  if (length(levels) <= all_pairs_max) {
    pairs <- utils::combn(levels, 2L)
    return(t(apply(pairs, 2L, function(p) differential_orient(p[1], p[2]))))
  }
  ctrl <- levels[differential_is_control(levels)]
  ref <- if (length(ctrl)) ctrl[1] else levels[1]
  cbind(setdiff(levels, ref), ref)
}

#' Contrasts of a study from its design
#'
#' @param samples data.frame for differential_samples()
#' @param max_contrasts integer, cap per study (contrasts against a control level, with more
#'  modalities and more replicates, are kept first)
#' @param all_pairs_max integer, factors with more levels are compared against their reference only
#' @return list(contrasts = data.table(contrast_id, factor, cmp, ref, stratum, label, kind, note),
#'  arms = data.table(contrast_id, modality, arm, Run, cell), dropped = integer, samples)
#' @keywords internal
differential_contrasts <- function(samples, max_contrasts = 40L, all_pairs_max = 4L) {
  s <- differential_samples(samples)
  # CONDITION and GENE describe one perturbation ("KD" of "EIF4E2"): a knock-down against the
  # control differs in both columns, so they are compared as one factor.
  s[, PERTURBATION := ifelse(GENE == "", CONDITION, paste(CONDITION, GENE))]
  bio <- c("CELL_LINE", "TISSUE", "PERTURBATION", "TIMEPOINT"); prot <- differential_protocol_factors()
  empty <- list(contrasts = data.table::data.table(contrast_id = character(), factor = character(), cmp = character(),
                                                   ref = character(), stratum = character(), label = character(),
                                                   kind = character(), note = character()),
                arms = data.table::data.table(contrast_id = character(), modality = character(), arm = character(),
                                              Run = character(), cell = character()),
                dropped = 0L, samples = s)
  if (!nrow(s)) return(empty)
  key <- function(d, cols) if (length(cols)) do.call(paste, c(unname(as.list(d[, cols, with = FALSE])), sep = "\r")) else rep("", nrow(d))
  s[, bio_key := key(s, bio)]
  s[, prot_key := key(s, prot)]
  s[, cell := paste(modality, bio_key, prot_key, sep = "\r")]
  varying <- function(cols) cols[vapply(cols, function(j) data.table::uniqueN(s[[j]]) > 1L, logical(1))]
  stratum_text <- function(row, cols) {
    cols <- intersect(cols, varying(c(bio, prot)))
    if (!length(cols)) return("")
    paste(differential_show(unlist(row[, cols, with = FALSE])), collapse = ", ")
  }
  out <- list(); arms <- list()
  add <- function(factor, cmp, ref, stratum, kind, note, arm_tab) {
    if (factor == "PERTURBATION") factor <- "CONDITION"
    id <- paste0(factor, ":", differential_show(cmp), "_vs_", differential_show(ref), if (nzchar(stratum)) paste0("@", stratum),
                 if (kind == "protocol") paste0("#", arm_tab$modality[1]))
    out[[length(out) + 1L]] <<- data.table::data.table(
      contrast_id = id, factor = factor, cmp = cmp, ref = ref, stratum = stratum,
      label = paste0(differential_show(cmp), " vs ", differential_show(ref), " (", tolower(factor), ")",
                     if (nzchar(stratum)) paste0(" in ", stratum),
                     if (kind == "protocol") paste0(" [", differential_modalities()[[arm_tab$modality[1]]], " only]")),
      kind = kind, note = note)
    arms[[length(arms) + 1L]] <<- cbind(contrast_id = id, arm_tab)
  }
  # Biological contrasts, shared by the modalities
  cells <- unique(s[, c(bio, "bio_key"), with = FALSE])
  for (f in bio) {
    others <- setdiff(bio, f)
    cells[, stratum_key := key(cells, others)]
    for (sk in unique(cells$stratum_key)) {
      grp <- cells[stratum_key == sk]
      pairs <- differential_level_pairs(grp[[f]], all_pairs_max)
      if (is.null(pairs)) next
      for (i in seq_len(nrow(pairs))) {
        kc <- grp$bio_key[grp[[f]] == pairs[i, 1]]; kr <- grp$bio_key[grp[[f]] == pairs[i, 2]]
        arm_tab <- list(); notes <- character()
        for (m in unique(s$modality)) {
          a <- s[modality == m & bio_key == kc]; b <- s[modality == m & bio_key == kr]
          common <- intersect(a$prot_key, b$prot_key)
          if (!length(common)) next
          if (length(common) > 1L) {
            size <- vapply(common, function(p) min(sum(a$prot_key == p), sum(b$prot_key == p)), numeric(1))
            pick <- sort(common[size == max(size)])[1]
            notes <- c(notes, sprintf("%s: %d inhibitor / fraction strata, used '%s'", m, length(common),
                                      paste(differential_show(strsplit(paste0(pick, "\r "), "\r")[[1]][1:2]), collapse = " / ")))
            common <- pick
          }
          a <- a[prot_key == common]; b <- b[prot_key == common]
          arm_tab[[m]] <- data.table::data.table(modality = m, arm = rep(c("cmp", "ref"), c(nrow(a), nrow(b))),
                                                 Run = c(a$Run, b$Run), cell = c(a$cell, b$cell))
        }
        if (!length(arm_tab)) next
        add(f, pairs[i, 1], pairs[i, 2], stratum_text(grp[1], others), "biological", paste(notes, collapse = "; "),
            data.table::rbindlist(arm_tab))
      }
    }
  }
  # Protocol contrasts, one modality each
  for (f in prot) for (m in unique(s$modality)) {
    sm <- s[modality == m]
    others <- setdiff(c(bio, prot), f)
    sm[, stratum_key := key(sm, others)]
    for (sk in unique(sm$stratum_key)) {
      grp <- sm[stratum_key == sk]
      pairs <- differential_level_pairs(grp[[f]], all_pairs_max)
      if (is.null(pairs)) next
      for (i in seq_len(nrow(pairs))) {
        a <- grp[grp[[f]] == pairs[i, 1]]; b <- grp[grp[[f]] == pairs[i, 2]]
        add(f, pairs[i, 1], pairs[i, 2], stratum_text(grp[1], others), "protocol", "",
            data.table::data.table(modality = m, arm = rep(c("cmp", "ref"), c(nrow(a), nrow(b))),
                                   Run = c(a$Run, b$Run), cell = c(a$cell, b$cell)))
      }
    }
  }
  if (!length(out)) return(empty)
  contrasts <- data.table::rbindlist(out); arms <- data.table::rbindlist(arms)
  dup <- duplicated(contrasts$contrast_id)
  if (any(dup)) { arms <- arms[contrast_id %in% contrasts$contrast_id[!dup]]; contrasts <- contrasts[!dup] }
  # Rank and cap
  n <- arms[, .(n = .N), by = .(contrast_id, modality, arm)][, .(min_n = min(n), both = data.table::uniqueN(arm) == 2L),
                                                              by = .(contrast_id, modality)]
  rank <- n[both == TRUE, .(modalities = .N, replicated = sum(min_n >= 2L), depth = sum(pmin(min_n, 6L))), by = contrast_id]
  contrasts <- merge(contrasts, rank, by = "contrast_id", sort = FALSE)
  contrasts <- contrasts[order(-(replicated > 0L), kind != "biological", !differential_is_control(ref), -replicated, -modalities, -depth, contrast_id)]
  dropped <- max(0L, nrow(contrasts) - as.integer(max_contrasts))
  contrasts <- utils::head(contrasts, max_contrasts)
  arms <- arms[contrast_id %in% contrasts$contrast_id]
  list(contrasts = contrasts[, .(contrast_id, factor, cmp, ref, stratum, label, kind, note)], arms = arms,
       dropped = dropped,
       samples = s[, c("Run", "modality", differential_bio_factors(), prot, "REPLICATE", "BATCH", "cell"), with = FALSE])
}

#' Readable label of a cell key
#' @keywords internal
differential_cell_label <- function(cell) {
  vapply(strsplit(paste0(cell, "\r "), "\r"), function(p) {
    p <- trimws(p[-1]); p <- p[nzchar(p)]
    if (length(p)) paste(p, collapse = " | ") else "none"
  }, character(1))
}
