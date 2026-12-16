# Selection report + fairness guard (phase 3, design_features/SPECS.md item 3).
#
# What is in the groups of the active selection (rc_subset) and is a comparison of the groups
# confounded with study? The unit of replication is the study (BioProject): libraries of one study
# share lab, protocol and batch. Pure functions (tested in test_rc_subset_report.R):
#   rc_subset_report()       composition per group and field + studies x groups + fairness
#   rc_subset_fairness()     verdict "paired" / "partly" / "confounded" / "single" with the reasons
#   rc_subset_keep_paired()  new subset: only studies that contain every group
#   rc_subset_qc_gate()      new subset: QC grades C / D dropped
#   rc_subset_cap_per_study() new subset: at most n libraries per study and group
#   rc_subset_fairness_badge() one-line badge for group pickers of other pages (Differential, Meta-loci)
# No p-values anywhere: libraries are not independent replicates. Imbalance of a covariate between
# groups is a bias-corrected Cramer's V (a size, 0 = balanced, 1 = fully aligned with the groups).
# Only INHIBITOR / TISSUE / CELL_LINE / FRACTION are harmonised across studies; CONDITION is free
# text per study and is therefore not a report field.

#' Metadata fields of the selection report (column -> label)
#' @keywords internal
rc_subset_report_fields <- function() {
  c(TISSUE = "Tissue", CELL_LINE = "Cell line", INHIBITOR = "Inhibitor", FRACTION = "Fraction",
    LIBRARYTYPE = "Library type", YEAR = "Year", grade = "QC grade")
}

#' Study column of a metadata table (first of BioProject, study_accession)
#' @keywords internal
rc_study_column <- function(metadata, candidates = c("BioProject", "study_accession")) {
  hit <- intersect(candidates, names(metadata))
  if (length(hit)) hit[1] else NULL
}

#' Libraries of a subset with their study and the report fields
#' @param subset rc_subset
#' @param metadata data.frame with Run and any of the report fields
#' @param grades NULL or data.frame(Run, grade) (qc_collection_table())
#' @return data.table(Run, group (factor, display order), study, <fields present>); empty labels are
#' "(not stated)", libraries without a study have study NA
#' @keywords internal
rc_subset_annotate <- function(subset, metadata, grades = NULL) {
  stopifnot(is_rc_subset(subset))
  tab <- rc_subset_table(subset)
  i <- match(tab$Run, as.character(metadata$Run))
  study_col <- rc_study_column(metadata)
  study <- if (is.null(study_col)) rep(NA_character_, nrow(tab)) else as.character(metadata[[study_col]])[i]
  study[!is.na(study) & !nzchar(study)] <- NA_character_
  tab[, study := study]
  for (f in setdiff(names(rc_subset_report_fields()), "grade")) {
    if (!f %in% names(metadata)) next
    v <- trimws(as.character(metadata[[f]])[i])
    v[is.na(v) | !nzchar(v)] <- "(not stated)"
    data.table::set(tab, j = f, value = v)
  }
  if (!is.null(grades) && all(c("Run", "grade") %in% names(grades))) {
    g <- as.character(grades$grade)[match(tab$Run, as.character(grades$Run))]
    g[is.na(g)] <- "not graded"
    tab[, grade := g]
  }
  tab[]
}

#' Bias-corrected Cramer's V of two categorical vectors (Bergsma 2013)
#'
#' A size of association in [0, 1], not a test: 0 = the groups have the same label mix, 1 = the
#' label is fully aligned with the group.
#' @param x,g vectors of equal length
#' @return numeric(1); NA when either has fewer than two levels
#' @keywords internal
rc_cramers_v <- function(x, g) {
  ok <- !is.na(x) & !is.na(g)
  tab <- table(as.character(x[ok]), as.character(g[ok]))
  n <- sum(tab); r <- nrow(tab); k <- ncol(tab)
  if (r < 2L || k < 2L || n < 3L) return(NA_real_)
  expected <- outer(rowSums(tab), colSums(tab)) / n
  phi2 <- sum((tab - expected)^2 / expected) / n
  phi2c <- max(0, phi2 - (k - 1) * (r - 1) / (n - 1))
  rc <- r - (r - 1)^2 / (n - 1); kc <- k - (k - 1)^2 / (n - 1)
  den <- min(kc - 1, rc - 1)
  if (den <= 0) return(NA_real_)
  min(1, sqrt(phi2c / den))
}

#' Composition of each group by field
#' @param subset rc_subset
#' @param metadata sample metadata
#' @param grades NULL or data.frame(Run, grade)
#' @param top integer, labels kept per field (by libraries over all groups); the rest is "Other"
#' @param annotated rc_subset_annotate() result (computed when NULL)
#' @return data.table(field, label, group, level, n (libraries), studies, share (of the group's libraries), rank);
#' `rank` is the display order of the level within its field (largest first, then Other, "(not stated)")
#' @keywords internal
rc_subset_composition <- function(subset, metadata, grades = NULL, top = 7L, annotated = NULL) {
  tab <- if (is.null(annotated)) rc_subset_annotate(subset, metadata, grades) else annotated
  fields <- rc_subset_report_fields()
  fields <- fields[names(fields) %in% names(tab)]
  grade_levels <- names(qc_grade_colours())
  out <- lapply(names(fields), function(f) {
    v <- tab[[f]]
    if (f == "grade") {
      lev <- intersect(grade_levels, unique(v))
    } else {
      cnt <- sort(table(v[v != "(not stated)"]), decreasing = TRUE)
      keep <- names(cnt)[seq_len(min(top, length(cnt)))]
      if (f == "YEAR") keep <- sort(keep)
      other <- !v %in% c(keep, "(not stated)")
      v[other] <- "Other"
      lev <- c(keep, if (any(other)) "Other", if (any(v == "(not stated)")) "(not stated)")
    }
    d <- data.table::data.table(group = tab$group, level = v, study = tab$study)
    d <- d[, .(n = .N, studies = data.table::uniqueN(study[!is.na(study)])), by = .(group, level)]
    d[, share := n / sum(n), by = group]
    d[, rank := match(level, lev)]
    data.table::setorder(d, group, rank)
    cbind(data.table::data.table(field = f, label = unname(fields[[f]])), d)
  })
  data.table::rbindlist(out)
}

#' Studies x groups table of a subset
#' @return data.table(study, <one integer column per group>, groups (number of groups in the study),
#' libraries, tissue, year), studies with most groups first
#' @keywords internal
rc_subset_study_table <- function(subset, metadata, annotated = NULL) {
  tab <- if (is.null(annotated)) rc_subset_annotate(subset, metadata) else annotated
  g <- rc_subset_group_names(subset)
  d <- tab[!is.na(study)]
  if (!nrow(d)) return(data.table::data.table(study = character()))
  wide <- data.table::dcast(d[, .N, by = .(study, group)], study ~ group, value.var = "N", fill = 0L, drop = FALSE)
  for (x in setdiff(g, names(wide))) wide[, (x) := 0L]
  data.table::setcolorder(wide, c("study", g))
  top <- function(v) {
    v <- v[v != "(not stated)"]
    if (!length(v)) return("")
    t <- sort(table(v), decreasing = TRUE)
    paste0(names(t)[1], if (length(t) > 1L) paste0(" +", length(t) - 1L) else "")
  }
  extra <- d[, .(tissue = if ("TISSUE" %in% names(d)) top(TISSUE) else "",
                 cell_line = if ("CELL_LINE" %in% names(d)) top(CELL_LINE) else "",
                 year = if ("YEAR" %in% names(d)) top(YEAR) else ""), by = study]
  wide <- merge(wide, extra, by = "study", sort = FALSE)
  counts <- as.matrix(wide[, ..g])
  wide[, groups := as.integer(rowSums(counts > 0L))]
  wide[, libraries := as.integer(rowSums(counts))]
  data.table::setorder(wide, -groups, -libraries, study)
  wide[]
}

#' Is a comparison of the groups of a subset fair?
#'
#' Rules (fixed): per pair of groups, `confounded` = no study contains both; `paired` = at least
#' `min_shared` (3) studies contain both and at least half of the pair's libraries are in those
#' studies; `partly` = everything in between. The verdict of the subset is its worst pair.
#' A subset with one group is `single` (nothing is compared).
#' @param subset rc_subset
#' @param metadata sample metadata (Run, BioProject or study_accession, optional report fields)
#' @param grades NULL or data.frame(Run, grade)
#' @param min_shared integer, shared studies needed for "paired"
#' @param v_min numeric, covariates with a Cramer's V of at least this are reported
#' @return list(level, n_shared_studies (minimum over pairs), n_paired_libraries (libraries in studies
#' that contain every group), text (one line), lines (data.frame(status = ok / warn / bad / info, text)),
#' pairs (data.table(a, b, shared, only_a, only_b, share_libraries, level)),
#' imbalance (data.table(field, label, v, drivers)), n_no_study)
#' @keywords internal
rc_subset_fairness <- function(subset, metadata, grades = NULL, min_shared = 3L, v_min = 0.3, annotated = NULL) {
  stopifnot(is_rc_subset(subset))
  tab <- if (is.null(annotated)) rc_subset_annotate(subset, metadata, grades) else annotated
  g <- rc_subset_group_names(subset)
  n_no_study <- sum(is.na(tab$study))
  lines <- list()
  add <- function(status, text) lines[[length(lines) + 1L]] <<- data.frame(status = status, text = text, stringsAsFactors = FALSE)
  fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
  studies <- split(tab$study[!is.na(tab$study)], tab$group[!is.na(tab$study)])[g]
  studies <- lapply(studies, unique)
  empty_pairs <- data.table::data.table(a = character(), b = character(), shared = integer(), only_a = integer(),
                                        only_b = integer(), share_libraries = numeric(), level = character())
  empty_imb <- data.table::data.table(field = character(), label = character(), v = numeric(), drivers = character())
  if (length(g) < 2L) {
    k <- length(studies[[1]])
    add("info", sprintf("One group (%s): nothing is compared.", rc_n_label(nrow(tab), k)))
    if (k == 1L) add("warn", "All libraries come from one study: anything seen here may be specific to that lab and protocol.")
    if (n_no_study) add("info", sprintf("%s without a study in the metadata.", rc_n_label(n_no_study)))
    return(list(level = "single", n_shared_studies = NA_integer_, n_paired_libraries = NA_integer_,
                text = "One group: no comparison", lines = do.call(rbind, lines), pairs = empty_pairs,
                imbalance = empty_imb, n_no_study = n_no_study))
  }
  pr <- utils::combn(g, 2L, simplify = FALSE)
  pairs <- data.table::rbindlist(lapply(pr, function(p) {
    sh <- intersect(studies[[p[1]]], studies[[p[2]]])
    in_pair <- tab$group %in% p
    share <- if (any(in_pair)) sum(in_pair & tab$study %in% sh) / sum(in_pair) else 0
    level <- if (!length(sh)) "confounded" else if (length(sh) >= min_shared && share >= 0.5) "paired" else "partly"
    data.table::data.table(a = p[1], b = p[2], shared = length(sh),
                           only_a = length(setdiff(studies[[p[1]]], sh)), only_b = length(setdiff(studies[[p[2]]], sh)),
                           share_libraries = share, level = level)
  }))
  level <- if (any(pairs$level == "confounded")) "confounded" else if (any(pairs$level == "partly")) "partly" else "paired"
  in_all <- Reduce(intersect, studies)
  n_paired <- sum(tab$study %in% in_all)
  n_single <- length(setdiff(unique(unlist(studies)), in_all))
  two <- length(g) == 2L
  both <- if (two) "both groups" else sprintf("all %d groups", length(g))
  if (length(in_all)) {
    add(if (length(in_all) >= min_shared) "ok" else "warn",
        sprintf("%s %s %s: compare within those studies (%s of %s).",
                fmt(length(in_all)), if (length(in_all) == 1L) "study contains" else "studies contain", both,
                fmt(n_paired), rc_n_label(nrow(tab))))
  } else {
    add("bad", sprintf("No study contains %s: every difference between the groups may be lab or protocol, not biology.", both))
  }
  if (!two) {
    bad <- pairs[level == "confounded"]
    if (nrow(bad)) add("bad", sprintf("%d of %d group pairs share no study (e.g. %s vs %s).", nrow(bad), nrow(pairs), bad$a[1], bad$b[1]))
    part <- pairs[level == "partly"]
    if (nrow(part)) add("warn", sprintf("%d of %d group pairs share only 1-2 studies or less than half of their libraries.", nrow(part), nrow(pairs)))
  } else if (level == "partly" && length(in_all) >= min_shared) {
    add("warn", sprintf("Only %.0f %% of the libraries are in studies with both groups.", 100 * pairs$share_libraries[1]))
  }
  if (n_single) add("warn", sprintf("%s %s: differences there may be lab or protocol, not biology.", fmt(n_single),
                                    if (n_single == 1L) paste("study does not contain", both) else paste("studies do not contain", both)))
  if (n_no_study) add("info", sprintf("%s without a study in the metadata (not counted above).", rc_n_label(n_no_study)))
  # imbalance of covariates between the groups
  fields <- rc_subset_report_fields()
  # the column the groups were split by is the contrast itself, not a covariate
  fields <- fields[names(fields) %in% names(tab) & !names(fields) %in% as.character(unlist(subset$recipe$split))]
  imbalance <- data.table::rbindlist(lapply(names(fields), function(f) {
    v <- rc_cramers_v(tab[[f]], tab$group)
    if (is.na(v)) return(NULL)
    share <- prop.table(table(tab[[f]], tab$group), 2L)
    spread <- apply(share, 1L, function(s) max(s) - min(s))
    top <- names(sort(spread, decreasing = TRUE))[seq_len(min(2L, length(spread)))]
    drivers <- paste(vapply(top, function(l) {
      s <- share[l, ]
      sprintf("%s %.0f %% in %s vs %.0f %% in %s", l, 100 * max(s), names(s)[which.max(s)], 100 * min(s), names(s)[which.min(s)])
    }, character(1)), collapse = "; ")
    data.table::data.table(field = f, label = unname(fields[[f]]), v = v, drivers = drivers)
  }))
  if (!nrow(imbalance)) imbalance <- empty_imb
  data.table::setorder(imbalance, -v)
  big <- imbalance[v >= v_min]
  if (nrow(big)) {
    add("warn", paste0("Groups also differ in: ", paste(sprintf("%s (V = %.2f: %s)", tolower(big$label), big$v, big$drivers),
                                                        collapse = " | "), "."))
  } else if (nrow(imbalance)) {
    add("ok", sprintf("No covariate is strongly unbalanced between the groups (largest Cramer's V %.2f, %s).",
                      imbalance$v[1], tolower(imbalance$label[1])))
  }
  text <- switch(level,
    paired = sprintf("Paired: %s shared studies", fmt(min(pairs$shared))),
    # QA round 2, 08: this verdict is about study overlap; with every library in shared studies, "Partly paired"
    # read as a claim about (missing) sample pairing
    partly = if (n_paired == nrow(tab)) sprintf("All libraries in %s shared %s; sample pairing not assessed",
                                                fmt(length(in_all)), if (length(in_all) == 1L) "study" else "studies") else
      sprintf("Partly paired: %s shared %s", fmt(min(pairs$shared)), if (min(pairs$shared) == 1L) "study" else "studies"),
    confounded = "Confounded with study: no shared study")
  list(level = level, n_shared_studies = as.integer(min(pairs$shared)), n_paired_libraries = as.integer(n_paired),
       text = text, lines = do.call(rbind, lines), pairs = pairs, imbalance = imbalance, n_no_study = n_no_study)
}

#' Selection report: composition, studies x groups and fairness of a subset
#' @param subset rc_subset
#' @param metadata sample metadata
#' @param grades NULL or data.frame(Run, grade)
#' @return list(label, organism, groups (data.frame(group, libraries, studies)), n_libraries, n_studies,
#' composition (rc_subset_composition()), studies (rc_subset_study_table()), fairness (rc_subset_fairness()))
#' @keywords internal
rc_subset_report <- function(subset, metadata, grades = NULL) {
  stopifnot(is_rc_subset(subset))
  tab <- rc_subset_annotate(subset, metadata, grades)
  groups <- tab[, .(libraries = .N, studies = data.table::uniqueN(study[!is.na(study)])), by = group]
  list(label = subset$label, organism = subset$organism, groups = as.data.frame(groups),
       n_libraries = nrow(tab), n_studies = data.table::uniqueN(tab$study[!is.na(tab$study)]),
       composition = rc_subset_composition(subset, metadata, grades, annotated = tab),
       studies = rc_subset_study_table(subset, metadata, annotated = tab),
       fairness = rc_subset_fairness(subset, metadata, grades, annotated = tab))
}

# ---- one-click fixes: each returns a new rc_subset (or NULL when nothing is left) ---------------

#' Rebuild a subset from kept runs (groups keep their order; the label gets a suffix)
#' @keywords internal
rc_subset_derive <- function(subset, keep_runs, suffix, step) {
  g <- rc_subset_group_names(subset)
  groups <- lapply(subset$groups[g], function(r) r[r %in% keep_runs])
  groups <- groups[lengths(groups) > 0L]
  if (!length(groups)) return(NULL)
  recipe <- subset$recipe[setdiff(names(subset$recipe), "source")]
  recipe$report <- c(recipe$report, step)
  rc_subset(groups, subset$organism, source = subset$source, label = paste0(subset$label, " · ", suffix),
            recipe = recipe, modality = subset$modality, colours = subset$colours)  # groups keep their colours
}

#' Keep only studies that contain every group ("paired studies only")
#' @param subset rc_subset with at least two groups
#' @param metadata sample metadata
#' @return rc_subset or NULL (no such study)
#' @keywords internal
rc_subset_keep_paired <- function(subset, metadata) {
  tab <- rc_subset_annotate(subset, metadata)
  n_groups <- length(rc_subset_group_names(subset))
  per_study <- tab[!is.na(study), .(k = data.table::uniqueN(group)), by = study]
  keep <- per_study[k == n_groups, study]
  rc_subset_derive(subset, tab[study %in% keep, Run], "paired studies", "paired_studies")
}

#' QC gate: drop libraries with the given grades (default C and D; ungraded libraries are kept)
#' @param subset rc_subset
#' @param grades data.frame(Run, grade)
#' @param drop character, grades removed
#' @return rc_subset or NULL
#' @keywords internal
rc_subset_qc_gate <- function(subset, grades, drop = c("C", "D")) {
  if (is.null(grades) || !all(c("Run", "grade") %in% names(grades))) stop("No QC grades for this collection")
  bad <- as.character(grades$Run)[as.character(grades$grade) %in% drop]
  rc_subset_derive(subset, setdiff(rc_subset_runs(subset), bad), paste("QC", paste(setdiff(c("A", "B"), drop), collapse = "/")),
                   paste0("qc_gate_drop_", paste(drop, collapse = "")))
}

#' Balance: at most n libraries per study and group (deterministic: the first n by Run)
#' @param subset rc_subset
#' @param metadata sample metadata
#' @param n integer
#' @return rc_subset
#' @keywords internal
rc_subset_cap_per_study <- function(subset, metadata, n = 6L) {
  tab <- rc_subset_annotate(subset, metadata)
  tab[, key := ifelse(is.na(study), paste0("\u0001", Run), study)]
  data.table::setorder(tab, group, key, Run)
  keep <- tab[, utils::head(Run, n), by = .(group, key)]$V1
  rc_subset_derive(subset, keep, sprintf("max %d per study", n), paste0("cap_per_study_", n))
}

# ---- UI ----------------------------------------------------------------------------------------

#' Fairness badge for group pickers of other pages
#'
#' One line next to a group picker: `rc_subset_fairness_badge(subset(), metadata)` inside a
#' renderUI. Green "Paired", amber "Partly paired", red "Confounded with study"; the tooltip holds
#' the reasons. NULL subset (all libraries, one group) gives the neutral badge.
#' @param subset rc_subset or NULL
#' @param metadata sample metadata
#' @param fairness rc_subset_fairness() result (computed when NULL)
#' @return shiny tag
#' @keywords internal
rc_subset_fairness_badge <- function(subset, metadata, fairness = NULL) {
  if (is.null(fairness)) {
    fairness <- if (is.null(subset)) list(level = "single", text = "One group: no comparison",
                                          lines = data.frame(status = "info", text = "No selection: all libraries as one group."))
                else rc_subset_fairness(subset, metadata)
  }
  icon <- switch(fairness$level, paired = "✓", partly = "!", confounded = "×", "–")
  shiny::tags$span(class = paste0("rc-fair-badge rc-fair-", fairness$level),
                   title = paste(fairness$lines$text, collapse = "\n"),
                   `data-level` = fairness$level, shiny::tags$span(`aria-hidden` = "true", icon), fairness$text)
}

#' Colours of the levels of one field of the composition (entity -> colour, fixed within the report)
#' @keywords internal
rc_subset_level_colours <- function(field, levels) {
  if (field == "grade") return(qc_grade_colours()[levels])
  neutral <- rc_neutral_colours()
  named <- setdiff(levels, names(neutral))
  cols <- rc_cat_colours()
  if (field == "YEAR") cols <- grDevices::colorRampPalette(c("#cde2fb", "#0d366b"))(max(2L, length(named)))
  out <- stats::setNames(rep(neutral[["Other"]], length(levels)), levels)
  out[named] <- cols[(seq_along(named) - 1L) %% length(cols) + 1L]
  out[intersect(levels, names(neutral))] <- neutral[intersect(levels, names(neutral))]
  out
}

#' Composition bars (HTML): one 100 \% stacked bar per group and field, legend per field
#' @param comp rc_subset_composition()
#' @keywords internal
rc_subset_composition_ui <- function(comp) {
  fields <- unique(comp$field)
  shiny::div(class = "rc-comp", lapply(fields, function(f) {
    d <- comp[field == f]
    lev <- unique(d[order(rank), level])
    cols <- rc_subset_level_colours(f, lev)
    groups <- unique(as.character(d$group))
    shiny::tagList(
      shiny::div(class = "rc-comp-field", d$label[1]),
      lapply(groups, function(gr) {
        dg <- d[as.character(group) == gr]
        shiny::tagList(
          shiny::div(class = "rc-comp-group", title = gr, gr),
          shiny::div(class = "rc-stack", role = "img",
                     `aria-label` = paste0(d$label[1], " of ", gr, ": ",
                                           paste(sprintf("%s %.0f %%", dg$level, 100 * dg$share), collapse = ", ")),
                     lapply(seq_len(nrow(dg)), function(i) shiny::tags$span(
                       style = sprintf("flex:%s 1 0;background:%s;", format(dg$n[i], scientific = FALSE), cols[[as.character(dg$level[i])]]),
                       title = sprintf("%s: %s · %.0f %% of %s (%s)", d$label[1], dg$level[i], 100 * dg$share[i], gr,
                                       rc_n_label(dg$n[i], dg$studies[i]))))))
      }),
      shiny::div(class = "rc-legend", lapply(lev, function(l) shiny::tags$span(class = "rc-leg",
        shiny::tags$span(class = "rc-swatch", style = paste0("background:", cols[[l]])), l))))
  }))
}

#' Verdict lines (HTML)
#' @keywords internal
rc_subset_verdict_ui <- function(fairness) {
  icon <- c(ok = "✓", warn = "!", bad = "×", info = "i")
  shiny::tags$ul(class = "rc-verdict", lapply(seq_len(nrow(fairness$lines)), function(i) {
    s <- fairness$lines$status[i]
    shiny::tags$li(class = paste0("rc-v-", s), shiny::tags$span(class = "rc-v-icon", `aria-hidden` = "true", icon[[s]]),
                   shiny::tags$span(fairness$lines$text[i]))
  }))
}

#' Studies x groups table (HTML, at most `max_rows` rows)
#' @keywords internal
rc_subset_study_table_ui <- function(studies, groups, max_rows = 300L) {
  if (!nrow(studies)) return(shiny::p(class = "rc-card-note", "No study ids in the metadata for these libraries."))
  shown <- utils::head(studies, max_rows)
  num <- function(x) shiny::tags$td(class = paste("rc-num", if (x == 0L) "rc-zero"), format(x, big.mark = ","))
  shiny::tagList(
    shiny::div(class = "rc-table-wrap", shiny::tags$table(class = "rc-table",
      shiny::tags$thead(shiny::tags$tr(shiny::tags$th("Study"), lapply(groups, function(g) shiny::tags$th(class = "rc-num", g)),
                                       shiny::tags$th("Tissue"), shiny::tags$th("Cell line"), shiny::tags$th("Year"))),
      shiny::tags$tbody(lapply(seq_len(nrow(shown)), function(i) shiny::tags$tr(
        shiny::tags$td(shiny::tags$a(href = paste0("?level=data&study=", shown$study[i]), title = "Open the study card", shown$study[i])),
        lapply(groups, function(g) num(shown[[g]][i])),
        shiny::tags$td(shown$tissue[i]), shiny::tags$td(shown$cell_line[i]), shiny::tags$td(shown$year[i])))))),
    if (nrow(studies) > max_rows) shiny::p(class = "rc-card-note", sprintf("First %d of %s studies (download for all).",
                                                                         max_rows, format(nrow(studies), big.mark = ","))))
}

#' "Report" button of the selection report (context bar / Select page)
#' @param id module id
#' @param label button label
#' @param class button classes
#' @param link TRUE: a text link (the context bar, next to "Edit") instead of a button
#' @keywords internal
rc_subset_report_button_ui <- function(id, label = "Report", class = "btn btn-outline-primary btn-sm", link = FALSE) {
  ns <- shiny::NS(id)
  title <- "Selection report: what is in the groups and is their comparison fair?"
  shiny::tagList(rc_pages_style(),
    if (link) shiny::actionLink(ns("open"), shiny::tagList(shiny::icon("scale-balanced"), label), class = class, title = title)
    else shiny::actionButton(ns("open"), label, icon = shiny::icon("scale-balanced"), class = class, title = title))
}

#' Selection report server (modal)
#'
#' @param id module id
#' @param subset reactive rc_subset or NULL (NULL: all libraries of the collection as one group)
#' @param metadata sample metadata (data.table)
#' @param collection reactive ORFik experiment of the active collection (QC grades, "All" fallback) or NULL
#' @param grades reactive data.frame(Run, grade) or NULL; default: the collection's QC table (read when
#' the report is opened, cached per process by qc_collection_data())
#' @return list(subset_out = reactive rc_subset or NULL): the subset made by an action button
#' @keywords internal
rc_subset_report_server <- function(id, subset, metadata, collection = shiny::reactive(NULL), grades = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    subset_out <- shiny::reactiveVal(NULL)
    if (is.null(grades)) grades <- shiny::reactive({
      col <- collection()
      if (is.null(col)) return(NULL)
      tryCatch(qc_collection_data(col)$table[, .(Run, grade)], error = function(e) NULL)
    })
    current <- shiny::reactive({
      x <- subset()
      if (!is.null(x)) return(x)
      col <- collection()
      if (is.null(col)) return(NULL)
      runs <- tryCatch(qc_collection_runs(col)$Run, error = function(e) NULL)
      if (!length(runs)) return(NULL)
      rc_subset_or_all(NULL, runs, as.character(BiocGenerics::organism(col)))
    })
    report <- shiny::reactive({
      x <- current()
      if (is.null(x)) return(NULL)
      rc_subset_report(x, metadata, grades())
    })
    shiny::observeEvent(input$open, {
      shiny::showModal(shiny::modalDialog(title = NULL, size = "xl", easyClose = TRUE,
        footer = shiny::modalButton("Close"), shiny::uiOutput(ns("body"))))
    })
    output$body <- shiny::renderUI({
      rep <- report()
      if (is.null(rep)) return(shiny::p("No collection is open yet: choose a species in Select first."))
      x <- current(); f <- rep$fairness
      g <- rc_subset_group_names(x)
      gr <- grades()
      n_paired <- if (length(g) > 1L) f$n_paired_libraries else 0L
      n_cd <- if (is.null(gr)) 0L else sum(rc_subset_runs(x) %in% as.character(gr$Run)[as.character(gr$grade) %in% c("C", "D")])
      shiny::div(class = "rc-report",
        shiny::div(class = "rc-card-head",
          shiny::div(shiny::tags$h3(style = "font-size:20px;font-weight:650;margin:0;", "Selection report: ", rep$label),
                     shiny::div(class = "rc-page-sub", style = "margin:2px 0 10px 0;",
                                shiny::tags$em(rep$organism), sprintf(" · %d group%s · %s", length(g), if (length(g) == 1L) "" else "s",
                                                                    rc_n_label(rep$n_libraries, rep$n_studies)))),
          shiny::div(class = "rc-actions", rc_subset_fairness_badge(x, metadata, f), rc_export_ui(ns("export"), figure = FALSE))),
        shiny::div(class = "rc-card", shiny::div(class = "rc-card-title", "Verdict"), rc_subset_verdict_ui(f),
          shiny::tags$details(class = "rc-card-note", shiny::tags$summary("How the verdict is made"),
            shiny::p("The unit of replication is the study (BioProject): libraries of one study share lab, protocol and batch. ",
                     "Paired = every pair of groups shares at least 3 studies and at least half of its libraries are in shared studies; ",
                     "confounded = a pair shares no study; partly = in between. Covariate imbalance is a bias-corrected Cramer's V ",
                     "(0 = same label mix in every group, 1 = label fully aligned with the groups), listed from V = 0.3. ",
                     "No p-values: thousands of non-independent libraries would make every p-value tiny and meaningless. ",
                     "CONDITION is free text per study and is not compared across studies."))),
        shiny::div(class = "rc-card", shiny::div(class = "rc-card-title", "Composition (share of the group's libraries)"),
                   rc_subset_composition_ui(rep$composition)),
        shiny::div(class = "rc-card", shiny::div(class = "rc-card-title", "Studies × groups (libraries)"),
                   rc_subset_study_table_ui(rep$studies, g),
          shiny::div(class = "rc-actions", style = "margin-top:12px;",
            if (length(g) > 1L) shiny::actionButton(ns("keep_paired"), class = "btn btn-primary btn-sm",
              sprintf("Keep only studies with %s (%s libraries)", if (length(g) == 2L) "both groups" else "all groups",
                      format(n_paired, big.mark = ",")), disabled = if (!isTRUE(n_paired > 0L)) NA),
            if (!is.null(gr)) shiny::actionButton(ns("qc_gate"), class = "btn btn-outline-primary btn-sm",
              sprintf("Drop QC grade C / D (%s libraries)", format(n_cd, big.mark = ",")), disabled = if (n_cd == 0L) NA),
            shiny::actionButton(ns("cap"), class = "btn btn-outline-primary btn-sm", "Balance: max 6 libraries per study and group"),
            shiny::downloadButton(ns("download"), "Studies table (CSV)", class = "btn btn-outline-secondary btn-sm"))))
    })
    send <- function(x, what) {
      if (is.null(x)) return(shiny::showNotification(paste0(what, ": no library would be left."), type = "warning"))
      subset_out(x)
      shiny::showNotification(sprintf("%s: %s", what, rc_n_label(length(rc_subset_runs(x)))), type = "message", duration = 3)
    }
    shiny::observeEvent(input$keep_paired, send(rc_subset_keep_paired(shiny::req(current()), metadata), "Paired studies only"))
    shiny::observeEvent(input$qc_gate, send(rc_subset_qc_gate(shiny::req(current()), grades()), "QC gate"))
    shiny::observeEvent(input$cap, send(rc_subset_cap_per_study(shiny::req(current()), metadata, 6L), "Balanced"))
    output$download <- shiny::downloadHandler(
      filename = function() paste0("ribocrypt_selection_studies_", current()$hash %||% "all", ".csv"),
      content = function(file) data.table::fwrite(shiny::req(report())$studies, file))
    rc_export_server("export", plot_id = NULL,
      data = shiny::reactive(shiny::req(report())$composition),
      provenance = shiny::reactive({
        x <- current()
        rc_export_provenance(page = "Selection report", sentence = paste0("Composition of the selection by study and metadata label. Verdict: ",
                               shiny::req(report())$fairness$text, "."),
                             collection = collection(), subset = x, metadata = metadata,
                             request = if (!is.null(subset())) rc_view_request("global", subset()) else NULL)
      }), filename = shiny::reactive("ribocrypt_selection_report"))
    list(subset_out = shiny::reactive(subset_out()))
  })
}
