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

#' Version of the design rules (part of the product parameters: products built with older rules are stale)
#' @keywords internal
differential_design_version <- function() "2026-12-02.rules1"

#' Is a factor level a control / baseline level?
#'
#' A level of several words ("control siCTRL", "control mock", the PERTURBATION level of a control
#' with a matched-control FRACTION token) is control-like when every word is.
#' @keywords internal
differential_is_control <- function(level) {
  pat <- paste0("^(wt|wildtype|wild[ _-]?type|control|ctrl|ctl|untreated|untr|mock|dmso|vehicle|veh|none|",
                "normal|healthy|parental|empty|ev|nt|ntc|scr|scramble[d]?|si?ctrl|sh?ctrl|sg?ctrl|sinc|shnc|",
                "sicontrol|shcontrol|siscr.*|shscr.*|non[ _-]?target.*|luc|gfp|shgfp|siluc|shluc|uninfect(ed)?|",
                "uninduced|untransfected|unexposed|non[ _-]?treated|naive|",
                "0|0 ?h|0 ?hr?s?|0 ?min|0 ?m|0 ?d|d0|day ?0|t0|zt0+|ct0+|unstim.*|unstarved|fed|al|ad[ _]?lib(itum)?|",
                "basal|steady[ _-]?state|normoxia)$")
  x <- tolower(trimws(as.character(level)))
  grepl(pat, x) | vapply(strsplit(x, " +"), function(w) !length(w) || all(grepl(pat, w)), logical(1), USE.NAMES = FALSE)
}

#' A time or stage label in hours (NA when it is not a time)
#'
#' 30min, 2h, 2hr, 6hpi, 1d, 15d, 2w, e15 (embryonic day), ZT04 / CT4 (hours) and bare numbers.
#' @keywords internal
differential_time_hours <- function(x) {
  x <- tolower(gsub("[ _]", "", as.character(x)))
  out <- rep(NA_real_, length(x))
  m <- regmatches(x, regexec("^(e|zt|ct|p|day|d)?([0-9]+\\.?[0-9]*)(min|m|s|sec|h|hr|hrs|hour|hours|hpi|d|day|days|dpi|w|wk|week|weeks)?$", x))
  for (i in seq_along(m)) {
    if (length(m[[i]]) < 4L) next
    pre <- m[[i]][2]; v <- as.numeric(m[[i]][3]); u <- m[[i]][4]
    f <- if (u %in% c("min", "m")) 1 / 60 else if (u %in% c("s", "sec")) 1 / 3600 else if (u %in% c("d", "day", "days", "dpi")) 24 else
      if (u %in% c("w", "wk", "week", "weeks")) 168 else if (u == "" && pre %in% c("e", "p", "day", "d")) 24 else 1
    out[i] <- v * f
  }
  out
}

#' Is a TIMEPOINT a baseline (no time given, or time zero)?
#' @keywords internal
differential_is_baseline_time <- function(tp) {
  tp <- trimws(as.character(tp))
  tp == "" | (!is.na(differential_time_hours(tp)) & differential_time_hours(tp) == 0) | differential_is_control(tp)
}

# Order two levels as (comparison, reference): the control-like level (control, WT, untreated, mock,
# 0h ...) is the reference; otherwise the earlier time (unit-aware: 30min < 2h < 1d); only when
# neither applies, alphabetical order decides (Håkon 2026-12-02: the reference is control / 0h).
differential_orient <- function(a, b) {
  ca <- differential_is_control(a); cb <- differential_is_control(b)
  if (ca != cb) return(if (ca) c(b, a) else c(a, b))
  na <- differential_time_hours(a); nb <- differential_time_hours(b)
  if (is.na(na) || is.na(nb)) {
    na <- suppressWarnings(as.numeric(sub("^([0-9.]+).*", "\\1", a))); nb <- suppressWarnings(as.numeric(sub("^([0-9.]+).*", "\\1", b)))
  }
  if (is.finite(na) && is.finite(nb) && na != nb) return(if (na < nb) c(b, a) else c(a, b))
  if (a < b) c(b, a) else c(a, b)
}

differential_show <- function(v) ifelse(v == "", "none", v)

#' Reference level of a factor with many levels
#'
#' Ranked by: control-like (control, WT, untreated, 0h ...), present in the most modalities, earliest
#' time (unit-aware), then name. Never plain alphabetical when a control or a time exists.
#' @param levels character
#' @param coverage integer, number of modalities with libraries per level (same order), or NULL
#' @return character(1)
#' @keywords internal
differential_reference_level <- function(levels, coverage = NULL) {
  if (is.null(coverage)) coverage <- rep(1L, length(levels))
  h <- differential_time_hours(levels); h[is.na(h)] <- Inf
  o <- order(!differential_is_control(levels), -coverage, h, levels)
  levels[o[1]]
}

# Pairs of levels to compare inside one stratum: all pairs up to `all_pairs_max` levels, else every
# level against the reference (differential_reference_level()). When that reference lacks a
# modality that other levels have, the levels are also compared against the best reference among
# the fully covered levels (so that a 0h present in RNA only does not remove every TE contrast).
differential_level_pairs <- function(levels, all_pairs_max = 4L, coverage = NULL) {
  if (is.null(coverage)) coverage <- stats::setNames(rep(1L, length(unique(levels))), sort(unique(levels)))
  levels <- sort(unique(levels))
  if (length(levels) < 2L) return(NULL)
  cov <- as.integer(coverage[levels]); cov[is.na(cov)] <- 1L
  if (length(levels) <= all_pairs_max) {
    pairs <- utils::combn(levels, 2L)
    return(t(apply(pairs, 2L, function(p) differential_orient(p[1], p[2]))))
  }
  ref <- differential_reference_level(levels, cov)
  out <- cbind(setdiff(levels, ref), ref)
  full <- levels[cov == max(cov)]
  if (!ref %in% full) {
    ref2 <- differential_reference_level(full, cov[match(full, levels)])
    out <- rbind(out, cbind(setdiff(levels, c(ref, ref2)), ref2))
  }
  unname(out)
}

#' Rule table: FRACTION values that carry a biological factor
#'
#' CONDITION stays pure in the sheets (e.g. every infection is CONDITION "infected", so enrichment
#' over studies generalises); the study-specific part (virus strain, matched control, drug or diet on
#' top of a genotype) is curated into FRACTION. FRACTION is otherwise a protocol column (physical
#' fraction, digestion, IP, sequencing run). These rules move the biological part of a FRACTION
#' value into the design, so that it defines contrasts shared by the modalities instead of blocking
#' them. A FRACTION value is split into "_" tokens; protocol tokens (differential_protocol_tokens())
#' always stay protocol; the remaining (biological) part is handled by the first matching rule:
#'
#' \describe{
#'  \item{infection_agent}{CONDITION is infected (also "<x>_infected"): the part names the agent,
#'   strain or dose (hiv1, PR8deltaNS1, DENV2, MOI_10) and is appended to the perturbation level
#'   ("infected hiv1"). Håkon 2026-12-02 decision 1.}
#'  \item{matched_control}{The part is a matched-control word (siCTRL, shCtrl, non-targeting, mock,
#'   uninfected) or, in a study with infection-agent rows, an agent part on a control-like row (the
#'   mock of that infection set, e.g. "WT low_SARS2"): appended to the perturbation level
#'   ("control siCTRL"), which stays control-like. siCTRL convention: curation 2026-12-01; mock = WT:
#'   2026-11-27.}
#'  \item{treatment}{The part contains a treatment word (DMSO, tamoxifen, queuine, fasting / AL,
#'   noFBS, TGFb, torin, rapamycin, AZD, untreated, normal, starvation, recovery ...): it becomes
#'   the separate biological factor TREATMENT, so genotype x treatment designs give genotype
#'   contrasts per treatment and treatment contrasts per genotype. The vehicle (DMSO, vehicle) is
#'   the untreated level (""), so a DMSO arm matches an unlabelled control of the other modality. When TREATMENT is fully
#'   determined by the perturbation in a study (aliased, e.g. WT always AL and starved always
#'   fasting), it is folded into the perturbation level instead. Håkon 2026-12-02 decision 1;
#'   PRJEB7901 2026-12-01 (generic CONDITION, detail in FRACTION).}
#' }
#' Values with an IP marker (RiboTag, TRAP) stay protocol as a whole (the cell type belongs to the IP).
#' @return data.table(rule, condition, fraction_part, target, decided)
#' @keywords internal
differential_fraction_rules <- function() {
  data.table::data.table(
    rule = c("infection_agent", "matched_control", "treatment"),
    condition = c("^(.+_)?infected$", "", ""),
    fraction_part = c(".", differential_matched_control_pattern(), differential_treatment_pattern()),
    target = c("PERTURBATION", "PERTURBATION", "TREATMENT"),
    decided = c("Hakon 2026-12-02 (1)", "curation 2026-12-01 siCTRL; 2026-11-27 mock = WT", "Hakon 2026-12-02 (1); PRJEB7901 2026-12-01"))
}

#' @rdname differential_fraction_rules
#' @keywords internal
differential_protocol_tokens <- function() {
  paste0("^(cyto|cytosol(ic)?|cytoplasm(ic)?|er|membrane|nuclear|nucleus|nuc|mito|mt|monosomes?|polysomes?|disomes?|",
         "trisomes?|80s|40s|60s|input|ip|total|polya|nonpolya|rnasei|rnase|mnase|s7|p1|nuclease|run[0-9]+|lane[0-9]+|",
         "l[0-9]+|rep[0-9]+|b[0-9]+|batch[0-9]+|pellet|supernatant|triton|ribolace|long|short|reads|frozen|chx|harr|lysis)$")
}
#' @rdname differential_fraction_rules
#' @keywords internal
differential_matched_control_pattern <- function() {
  "^((si|sh|sg)?(ctrl|control|scr|scramble[d]?|nt|ntc|nc|neg)|non[-_ ]?target(ing)?|mock|uninfect(ed)?|(si|sh)(luc|gfp))$"
}
#' @rdname differential_fraction_rules
#' @keywords internal
differential_treatment_pattern <- function() {
  paste0("^(dmso|vehicle|veh|tamoxifen|tam|4-?oht|queuine|fasting|fasted|refed|al|ad[-]?lib(itum)?|nofbs|fbs|serum|",
         "noserum|tgfb1?|torin1?|rapamycin|rapa|rapalog|azd|azd8055|osm|untreated|normal|starved|starvation|",
         "recovery|insulin|dox|doxycycline|lps)$")
}

#' Split FRACTION into its protocol part and a biological part (see differential_fraction_rules())
#'
#' @param fraction,condition character, one value per library (CONDITION as in the sheet)
#' @return data.table(prot, pert_suffix, treatment, rule) with one row per library; libraries no
#'  rule applies to keep FRACTION unchanged as their protocol value
#' @keywords internal
differential_split_fraction <- function(fraction, condition) {
  fraction <- as.character(fraction); condition <- as.character(condition)
  n <- length(fraction)
  out <- data.table::data.table(prot = fraction, pert_suffix = "", treatment = "", rule = "")
  if (!n) return(out)
  prot_pat <- differential_protocol_tokens(); ctrl_pat <- differential_matched_control_pattern()
  trt_pat <- differential_treatment_pattern(); inf_pat <- differential_fraction_rules()$condition[1]
  parts <- lapply(fraction, function(v) {
    if (!nzchar(v)) return(NULL)
    auto <- regmatches(v, gregexpr("(^|_)auto_[0-9]+", v))[[1]]
    rest <- gsub("(^|_)auto_[0-9]+", "", v)
    tok <- strsplit(rest, "_", fixed = TRUE)[[1]]; tok <- tok[nzchar(tok)]
    if (any(grepl("^(ribotag|trap)$", tolower(tok)))) return(NULL)
    is_prot <- grepl(prot_pat, tolower(tok))
    list(bio = paste(tok[!is_prot], collapse = "_"),
         prot = paste(c(tok[is_prot], sub("^_", "", auto)), collapse = "_"))
  })
  infected <- grepl(inf_pat, tolower(trimws(condition)))
  agent_parts <- unique(vapply(parts[infected], function(p) if (is.null(p)) "" else p$bio, character(1)))
  agent_parts <- agent_parts[nzchar(agent_parts)]
  for (i in seq_len(n)) {
    p <- parts[[i]]
    if (is.null(p) || !nzchar(p$bio)) next
    bio_tok <- tolower(strsplit(p$bio, "_", fixed = TRUE)[[1]])
    rule <- if (infected[i]) "infection_agent" else
      if (grepl(ctrl_pat, tolower(p$bio)) || (differential_is_control(condition[i]) && p$bio %in% agent_parts)) "matched_control" else
      if (any(grepl(trt_pat, bio_tok))) "treatment" else ""
    if (!nzchar(rule)) next
    data.table::set(out, i, "prot", p$prot)
    data.table::set(out, i, "rule", rule)
    # the vehicle (DMSO) is the untreated level of TREATMENT: a vehicle arm in one modality and an
    # unlabelled control in the other are one control cell
    val <- if (rule == "treatment" && grepl("^(dmso|vehicle|veh)$", tolower(p$bio))) "" else p$bio
    data.table::set(out, i, if (rule == "treatment") "treatment" else "pert_suffix", val)
  }
  out
}

#' Is factor b determined by factor a over the cells (each level of a has one level of b)?
#' @keywords internal
differential_aliased <- function(a, b) {
  d <- unique(data.table::data.table(a = a, b = b))
  data.table::uniqueN(d$b) > 1L && !anyDuplicated(d$a)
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
  # FRACTION rule table (differential_fraction_rules()): the biological part of FRACTION goes to the
  # perturbation level or to the TREATMENT factor; the design uses DESIGN_FRACTION (protocol part).
  fr <- differential_split_fraction(s$FRACTION, s$CONDITION)
  s[, DESIGN_FRACTION := fr$prot]
  s[, PERTURBATION := ifelse(fr$pert_suffix == "", PERTURBATION, paste(PERTURBATION, fr$pert_suffix))]
  s[, TREATMENT := fr$treatment]
  # Aliased factors are one factor (Håkon 2026-12-02 decision 2c): TREATMENT fully determined by the
  # perturbation is folded into its level; TISSUE determined by CELL_LINE (tissue of origin of a
  # cell line) is not a second factor, so a cell line switch (HEK293 / kidney vs Huh7 / liver) is one
  # CELL_LINE contrast. The sheet values stay in the samples table.
  if (differential_aliased(s$PERTURBATION, s$TREATMENT)) {
    s[, PERTURBATION := ifelse(TREATMENT == "", PERTURBATION, paste(PERTURBATION, TREATMENT))]
    s[, TREATMENT := ""]
  }
  s[, DESIGN_TISSUE := TISSUE]
  with_line <- s$CELL_LINE != ""
  if (data.table::uniqueN(s$TISSUE[with_line]) > 1L && !anyDuplicated(unique(s[with_line, .(CELL_LINE, TISSUE)])$CELL_LINE))
    s[with_line, DESIGN_TISSUE := ""]
  bio <- c("CELL_LINE", "DESIGN_TISSUE", "PERTURBATION", "TREATMENT", "TIMEPOINT"); prot <- c("INHIBITOR", "DESIGN_FRACTION")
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
    rename <- c(PERTURBATION = "CONDITION", DESIGN_TISSUE = "TISSUE", DESIGN_FRACTION = "FRACTION")
    if (factor %in% names(rename)) factor <- rename[[factor]]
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
  n_mod <- s[, .(n_mod = data.table::uniqueN(modality)), by = bio_key]
  cells[, n_mod := n_mod$n_mod[match(bio_key, n_mod$bio_key)]]
  bio_arms <- function(kc, kr) {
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
        list(arm_tab = arm_tab, notes = notes)
  }
  for (f in bio) {
    others <- setdiff(bio, f)
    cells[, stratum_key := key(cells, others)]
    for (sk in unique(cells$stratum_key)) {
      grp <- cells[stratum_key == sk]
      pairs <- differential_level_pairs(grp[[f]], all_pairs_max, stats::setNames(grp$n_mod, grp[[f]]))
      if (is.null(pairs)) next
      for (i in seq_len(nrow(pairs))) {
        kc <- grp$bio_key[grp[[f]] == pairs[i, 1]]; kr <- grp$bio_key[grp[[f]] == pairs[i, 2]]
        ba <- bio_arms(kc, kr)
        if (!length(ba$arm_tab)) next
        add(f, pairs[i, 1], pairs[i, 2], stratum_text(grp[1], others), "biological", paste(ba$notes, collapse = "; "),
            data.table::rbindlist(ba$arm_tab))
      }
    }
  }
  # Baseline references (Håkon 2026-12-02 decision 2a): an untreated control without a time (or at
  # 0h) is the reference of the treated cells at every time point when the study has no control at
  # that time (e.g. mock without time vs infected 2h / 4h / 8h; WT 0h vs tunicamycin 2h / 6h).
  for (f in intersect(c("PERTURBATION", "TREATMENT"), bio)) {
    others <- setdiff(bio, c(f, "TIMEPOINT"))
    cells[, stratum_key := key(cells, others)]
    for (sk in unique(cells$stratum_key)) {
      grp <- cells[stratum_key == sk]
      base <- grp[differential_is_control(grp[[f]]) & differential_is_baseline_time(TIMEPOINT)]
      treated <- grp[!differential_is_control(grp[[f]]) & !differential_is_baseline_time(TIMEPOINT)]
      if (!nrow(base) || !nrow(treated)) next
      for (r in unique(base[[f]])) {
        br <- base[base[[f]] == r]
        br <- br[order(TIMEPOINT == "")][1]  # 0h before "no time"
        for (j in seq_len(nrow(treated))) {
          tc <- treated[j]
          if (nrow(grp[grp[[f]] == r & TIMEPOINT == tc$TIMEPOINT])) next  # a control at that time exists
          ba <- bio_arms(tc$bio_key, br$bio_key)
          if (!length(ba$arm_tab)) next
          note <- sprintf("reference: %s at baseline time (%s)", differential_show(r), differential_show(br$TIMEPOINT))
          add(f, tc[[f]], r, stratum_text(tc, setdiff(bio, f)), "biological", paste(c(note, ba$notes), collapse = "; "),
              data.table::rbindlist(ba$arm_tab))
        }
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
       samples = s[, c("Run", "modality", differential_bio_factors(), differential_protocol_factors(), "REPLICATE", "BATCH", "cell"), with = FALSE])
}

#' Readable label of a cell key
#' @keywords internal
differential_cell_label <- function(cell) {
  vapply(strsplit(paste0(cell, "\r "), "\r"), function(p) {
    p <- trimws(p[-1]); p <- p[nzchar(p)]
    if (length(p)) paste(p, collapse = " | ") else "none"
  }, character(1))
}
