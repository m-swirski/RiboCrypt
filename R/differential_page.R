# Differential expression, part 5: the page (module inside "Global / differential").
#
# Two sources:
#  - "Study design": contrasts derived from the design of one study, every modality the study has
#    (RNA, Ribo, disome, SSU) and their ratios (TE, ...). Precomputed per study on the product
#    contract (differential_index / _results / _qc); missing or stale studies are computed live
#    under a size guard. A badge shows which of the two happened.
#  - "Selection groups": two groups of the shared library subset (Ribo-seq CDS counts of the
#    collection), computed live: ~ study + group inside the studies holding both; when no study
#    holds both groups the page explains why and offers the across-study model ~ group with its
#    caveat (group and study are confounded) instead of an empty result.
# Statistics: the active backend (differential_method(), default edgeR quasi-likelihood); every
# text, caution and sanity panel of the page is written per backend.
# Views: volcano, MA, 2D (two measures, optionally of two contrasts), 3D (three measures).
# Interaction (gene search, labels, gene sets, click a gene for a card with Browser / MegaBrowser
# jumps, table with download) follows Kornel Labun's DESeq browser, see differential_plots.R.
# No private data is read here: everything comes from public count tables.

#' Gene sets offered as overlays (functions of upper-case gene symbols)
#' @keywords internal
differential_gene_sets <- function() {
  base <- global_gene_sets()
  list(`5'TOP / ribosomal proteins` = base$TOP,
       `ISR targets (ATF4 programme)` = base$ISR,
       `Histones (replication-dependent)` = function(g) grepl("^H(1|2A|2B|3|4)[-C][0-9A-Z]+$|^HIST[1-4]H", g),
       `Mitochondrially encoded` = function(g) grepl("^MT-", g),
       `Translation initiation factors` = function(g) grepl("^EIF[1-6][A-Z0-9]*$", g),
       `Aminoacyl-tRNA synthetases` = function(g) grepl("^[A-Z]ARS[12]?$|^EPRS1?$|^[A-Z]ARS1$", g))
}

#' Study choices of the picker
#' @param studies character, study names offered
#' @param catalog data.table or NULL (differential_catalog product)
#' @return named character: labels -> study, precomputed studies with tested contrasts first
#' @keywords internal
differential_study_choices <- function(studies, catalog = NULL) {
  studies <- unique(studies[!is.na(studies) & nzchar(studies)])
  if (!length(studies)) return(character())
  d <- data.table::data.table(study = studies, n = 0L, tested = 0L, measures = "", pre = FALSE)
  if (!is.null(catalog) && nrow(catalog)) {
    lab <- differential_measure_labels(short = TRUE)
    cs <- data.table::as.data.table(catalog)[study %in% studies,
      .(n = data.table::uniqueN(contrast_id), tested = data.table::uniqueN(contrast_id[tested]),
        measures = paste(lab[intersect(names(differential_modalities()), unique(measure))], collapse = " + ")), by = study]
    d[cs, on = "study", `:=`(n = i.n, tested = i.tested, measures = i.measures, pre = TRUE)]
  }
  d <- d[order(-pre, -(tested > 0L), -lengths(strsplit(measures, " + ", fixed = TRUE)), -tested, study)]
  d[, label := ifelse(pre, sprintf("%s | %s | %d contrast%s", sub("-[a-z_]+$", "", study), measures, n, ifelse(n == 1L, "", "s")),
                      sprintf("%s | not precomputed (live)", sub("-[a-z_]+$", "", study)))]
  stats::setNames(d$study, d$label)
}

#' Study the page opens with: the first choice that has a stored contrast (never a live fit on open)
#' @param choices named character from differential_study_choices() (precomputed studies first)
#' @param is_stored function(study) -> logical, differential_study_stored() for the collection
#' @param max_check integer, choices tested at most (one manifest read each)
#' @return character(1): the first stored study, else the first choice (the page then shows the "not stored"
#'  state with the "Update plot" button), "" without choices
#' @keywords internal
differential_default_study <- function(choices, is_stored, max_check = 50L) {
  ch <- unname(as.character(unlist(choices)))
  for (s in utils::head(ch, max_check)) if (isTRUE(tryCatch(is_stored(s), error = function(e) FALSE))) return(s)
  if (length(ch)) ch[[1]] else ""
}

#' Contrast choices of a study index
#' @keywords internal
differential_contrast_choices <- function(index) {
  if (is.null(index) || !nrow(index)) return(character())
  lab <- differential_measure_labels(short = TRUE)
  d <- data.table::as.data.table(index)[, .(label = label[1], tested = any(tested),
                                            m = paste(lab[intersect(names(differential_modalities()), measure)], collapse = " + "),
                                            n = paste0(max(n_cmp), " vs ", max(n_ref))), by = contrast_id]
  stats::setNames(d$contrast_id, sprintf("%s | %s | n %s%s", d$label, d$m, d$n, ifelse(d$tested, "", " | effect sizes only")))
}

#' Default measures of a view
#' @param measures character, measures of the contrast (index order)
#' @param view "volcano", "ma", "2d", "3d"
#' @return character vector of 1 to 3 measures
#' @keywords internal
differential_default_measures <- function(measures, view) {
  pick <- function(pref, n) utils::head(c(intersect(pref, measures), setdiff(measures, pref)), n)
  switch(view, `2d` = pick(c("rna", "ribo", "disome", "te"), 2L),
         `3d` = if (all(c("rna", "ribo", "disome") %in% measures)) c("rna", "ribo", "disome") else pick(c("rna", "ribo", "te", "disome", "collision"), 3L),
         pick(c("te", "ribo", "rna", "disome"), 1L))
}

#' View to show for a contrast (QA 2026-12-14 06)
#'
#' A volcano needs p-values: a contrast without any tested measure (no replicates, effect sizes only) opens as MA,
#' and a 1D view replaces 2D / 3D when the contrast has too few measures. `restore` returns to the volcano when the
#' MA was chosen automatically for an untested contrast and the new contrast is tested again.
#' @param view current view ("volcano", "ma", "2d", "3d")
#' @param tested logical, any measure of the contrast has p-values
#' @param n_measures integer, measures of the contrast
#' @param restore logical, the current MA was chosen automatically (not by the user)
#' @return character(1), the view to select
#' @keywords internal
differential_view_for <- function(view, tested, n_measures, restore = FALSE) {
  one_d <- if (isTRUE(tested)) "volcano" else "ma"
  if (n_measures < 2L && view %in% c("2d", "3d")) return(one_d)
  if (n_measures == 2L && identical(view, "3d")) return("2d")
  if (!isTRUE(tested) && identical(view, "volcano")) return("ma")
  if (isTRUE(tested) && isTRUE(restore) && identical(view, "ma")) return("volcano")
  view
}

#' Table shown under the plot (and downloaded)
#' @param full_precision retain original estimates while preserving the displayed row order
#' @param w wide table from differential_wide()
#' @param measures character
#' @keywords internal
differential_table <- function(w, measures, full_precision = FALSE) {
  out <- data.table::data.table(gene = w$gene, id = w$id)
  for (m in measures) {
    for (col in c("lfc", "se", "shrunk", "pvalue", "padj", "mean")) {
      v <- w[[paste0(col, "_", m)]]
      if (!is.null(v) && any(is.finite(v))) data.table::set(out, j = paste0(m, "_", c(lfc = "log2FC", se = "SE", shrunk = "log2FC_shrunk", pvalue = "p", padj = "FDR", mean = "mean")[[col]]),
                                                             value = if (full_precision) v else signif(v, 3))
    }
  }
  if ("class" %in% names(w) && any(!is.na(w$class))) out[, regulation := w$class]
  fdr <- grep("_FDR$", names(out), value = TRUE)
  if (!length(fdr)) return(out)
  # DT's row indices refer to the compact table, even when rounded FDRs tie.
  ranks <- lapply(out[, fdr, with = FALSE], signif, digits = 3)
  out[order(do.call(pmin, c(ranks, na.rm = TRUE)), na.last = TRUE)]
}

differential_write_precise <- function(tab, file) {
  # fwrite normally emits at most 15 significant digits. Preserve double round trips.
  out <- data.table::copy(tab)
  for (col in names(out)[vapply(out, is.double, logical(1))]) {
    x <- out[[col]]
    data.table::set(out, j = col, value = ifelse(is.na(x), NA_character_, sprintf("%.17g", x)))
  }
  data.table::fwrite(out, file)
}

#' Rows of the Differential gene table to export: those passing the table's filters (QA 2026-12-14 03)
#'
#' @param tab differential_table() as given to the DataTable (same row order)
#' @param rows_all input$<table>_rows_all: 1-based rows passing the search box and column filters (all pages)
#' @param search input$<table>_search (global search text)
#' @param search_columns input$<table>_search_columns (per-column filter texts)
#' @return list(data, filtered (logical), n, n_total, suffix (file name part: "_table_filtered_<n>_of_<N>" or
#'   "_table_all_<N>"))
#' @keywords internal
differential_table_export <- function(tab, rows_all = NULL, search = NULL, search_columns = NULL) {
  set <- function(x) any(nzchar(trimws(as.character(unlist(x)))), na.rm = TRUE)
  filtered <- set(search) || set(search_columns)
  rows <- if (filtered) {
    r <- suppressWarnings(as.integer(unlist(rows_all)))
    unique(r[!is.na(r) & r >= 1L & r <= nrow(tab)])
  } else seq_len(nrow(tab))
  n <- length(rows); n_total <- nrow(tab)
  list(data = tab[rows], filtered = filtered, n = n, n_total = n_total,
       suffix = if (filtered) sprintf("_table_filtered_%d_of_%d", n, n_total) else sprintf("_table_all_%d", n_total))
}

#' Stale state of a stored study result (QA 2026-12-14 10)
#' @param index index of differential_study_get() (carries the product provenance) or NULL
#' @return NULL when the result is current (or not a stored study table), else list(built (day), reason, text)
#' @keywords internal
differential_stale_info <- function(index) {
  info <- if (is.null(index)) NULL else rc_product_info(index)
  if (is.null(info) || !identical(info$source, "precomputed") || !identical(info$status, "stale")) return(NULL)
  day <- substr(as.character(info$built_at %||% ""), 1L, 10L)
  if (is.na(day)) day <- ""
  reason <- as.character(info$reason %||% "")
  list(built = day, reason = reason,
       text = paste0("stale: stored", if (nzchar(day)) paste0(" ", day), ", not current", if (nzchar(reason)) paste0(" (", reason, ")")))
}

#' Banner above a stale stored result: build date, what changed, Update plot
#' @param stale differential_stale_info()
#' @param ns namespace function
#' @keywords internal
differential_stale_banner <- function(stale, ns) {
  if (is.null(stale)) return(NULL)
  shiny::div(class = "rc-diff-stale", role = "status",
    style = "border:1px solid #e0b46a; background:#fdf6e9; color:#7a4a0e; border-radius:8px; padding:8px 12px; margin:6px 0; font-size:13px;",
    shiny::icon("clock-rotate-left"), shiny::tags$b(" Stored result, not current. "),
    sprintf("Fitted %s; changed since: %s. ", if (nzchar(stale$built)) stale$built else "on an unknown date",
            if (nzchar(stale$reason)) stale$reason else "unknown"),
    "It is shown as stored (a stale table is not necessarily wrong); every download of it is marked 'stale'. ",
    shiny::tagAppendAttributes(shiny::actionButton(ns("fit_live"), "Update plot", class = "btn-outline-secondary btn-sm", style = "margin-left:6px; padding:0 8px; font-size:12px;",
                        title = "Fit the model of this study live with the current parameters and inputs (seconds to a few minutes)"), `data-rc-draw` = ""))
}

#' Mark an exported table of a stale stored result (first column result_status)
#' @param tab data.table
#' @param stale differential_stale_info() or NULL (table returned unchanged)
#' @keywords internal
differential_stamp_stale <- function(tab, stale) {
  if (is.null(stale)) return(tab)
  out <- data.table::copy(data.table::as.data.table(tab))
  data.table::set(out, j = "result_status", value = rep(stale$text, nrow(out)))
  data.table::setcolorder(out, c("result_status", setdiff(names(out), "result_status")))
  out
}

#' Libraries of the two arms of a study contrast (QA 2026-12-14 11)
#'
#' From the arm manifest the fit recorded (qc params `arms`); technical runs summed into a library
#' (qc params `technical_runs`: Run, modality, library) are expanded. Stored fits built before the
#' manifest return NULL: the arms are then unknown, never guessed from today's metadata.
#' @param qc qc product of the study (list with `params`)
#' @param contrast character(1), contrast_id
#' @return NULL or data.table(modality, arm ("comparison" / "reference"), library, runs (SRA runs, ", "-separated))
#' @keywords internal
differential_contrast_arms <- function(qc, contrast) {
  a <- qc$params[["arms"]]  # [[ ]]: no partial match of arms_version
  if (is.null(a) || !NROW(a)) return(NULL)
  a <- data.table::as.data.table(a)[contrast_id == contrast]
  if (!nrow(a)) return(NULL)
  tech <- qc$params[["technical_runs"]]
  tech <- if (is.null(tech) || !NROW(tech)) data.table::data.table(Run = character(), modality = character(), library = character()) else
    data.table::as.data.table(tech)
  runs <- vapply(seq_len(nrow(a)), function(i) {
    r <- tech$Run[tech$library == a$library[i] & tech$modality == a$modality[i]]
    paste(if (length(r)) sort(r) else a$library[i], collapse = ", ")
  }, character(1))
  out <- data.table::data.table(modality = a$modality, arm = ifelse(a$arm == "cmp", "comparison", "reference"),
                                library = a$library, runs = runs)
  out[order(match(modality, names(differential_modalities())), arm != "comparison", library)]
}

#' "In this contrast" card: exact libraries and runs per arm and modality
#' @param arms differential_contrast_arms() or NULL
#' @param label character, contrast label ("a vs b (condition)")
#' @keywords internal
differential_arms_ui <- function(arms, label = "") {
  if (is.null(arms)) return(shiny::div(class = "rc-diff-arms rc-diff-arms-unknown", style = "font-size:12px; color:#a8641a; margin:6px 0;",
    "This stored fit does not record the libraries of each arm (it was built before arm manifests): the panels show the whole study. ",
    "'Update plot' on a stale or live study records them."))
  lab <- differential_modalities()
  rows <- lapply(unique(arms$modality), function(m) {
    d <- arms[modality == m]
    arm_line <- function(a) {
      x <- d[arm == a]
      if (!nrow(x)) return(NULL)
      tech <- x$runs != x$library
      shiny::tags$div(shiny::tags$b(sprintf("%s (%d librar%s): ", if (a == "comparison") "Comparison" else "Reference", nrow(x), if (nrow(x) == 1L) "y" else "ies")),
                      paste(ifelse(tech, sprintf("%s = %s", x$library, x$runs), x$library), collapse = "; "))
    }
    shiny::tags$div(style = "margin-bottom:4px;", shiny::tags$i(lab[[m]] %||% m), arm_line("comparison"), arm_line("reference"))
  })
  shiny::div(class = "rc-diff-arms rc-diff-card",
             shiny::tags$b(paste0("In this contrast", if (nzchar(label)) paste0(": ", label))),
             shiny::tags$small(style = "color:#6b6a66; margin-left:6px;", "(technical runs summed into one library are listed after '=')"),
             rows)
}

#' The study QC restricted to the libraries of the contrast (default) or the whole study
#' @param qc qc product
#' @param arms differential_contrast_arms() or NULL (unknown: whole study)
#' @param context logical, show the whole study
#' @return qc with `samples` (column `arm` added: comparison / reference / "" outside the contrast) and `cor` restricted
#' @keywords internal
differential_qc_view <- function(qc, arms, context = FALSE) {
  s <- data.table::as.data.table(qc$samples)
  key <- function(run, mod) paste(mod, run, sep = "\r")
  arm_v <- if (is.null(arms)) rep("", nrow(s)) else arms$arm[match(key(s$Run, s$modality), key(arms$library, arms$modality))]
  arm_v[is.na(arm_v)] <- ""
  data.table::set(s, j = "arm", value = arm_v)
  if (!is.null(arms) && !isTRUE(context)) {
    s <- s[nzchar(arm)]
    qc$cor <- lapply(stats::setNames(names(qc$cor), names(qc$cor)), function(m) {
      x <- qc$cor[[m]]; keep <- intersect(colnames(x), s$Run[s$modality == m])
      if (is.null(x) || length(keep) < 2L) NULL else x[keep, keep, drop = FALSE]
    })
  }
  qc$samples <- as.data.frame(s)
  qc
}

#' Opening state of the study source (QA 2026-12-14 14)
#' @param has_collection logical, a species collection is loaded
#' @param studies character or NULL (NULL = the study list is still being read)
#' @return "no_collection", "initializing", "no_studies" or "ready"
#' @keywords internal
differential_init_state <- function(has_collection, studies) {
  if (!isTRUE(has_collection)) return("no_collection")
  if (is.null(studies)) return("initializing")
  if (!length(studies)) return("no_studies")
  "ready"
}

#' UI of differential_init_state(): what the empty study picker means and the next step
#' @param state differential_init_state()
#' @param ns namespace function
#' @param organism character, species of the collection ("" when none)
#' @param subset_active logical, a selection restricts the studies
#' @keywords internal
differential_init_ui <- function(state, ns, organism = "", subset_active = FALSE) {
  switch(state,
    no_collection = rc_empty_state(paste("Initializing: no species collection is loaded yet. Choose a species on Home;",
                                         "its studies with design contrasts are listed here once the collection has loaded."),
                                   icon = "hourglass-half", id = ns("init_no_collection"),
                                   button = shiny::actionButton(ns("choose_species"), "Choose species", class = "btn-primary btn-sm")),
    initializing = shiny::div(class = "rc-diff-init", role = "status", style = "font-size:12px; color:#6b6a66; margin:4px 0;",
                              shiny::icon("hourglass-half"), sprintf(" Initializing: reading the studies of %s...", if (nzchar(organism)) organism else "the collection")),
    no_studies = rc_empty_state(paste0("No study ", if (subset_active) "of the current selection " else "", "is in the ",
                                       if (nzchar(organism)) paste0(organism, " ") else "", "collection, so there is no study contrast to show. ",
                                       if (subset_active) "Edit the selection, or compare selection groups (live)." else "Choose another species on Home."),
                                icon = "scale-unbalanced", id = ns("init_no_studies"),
                                button = if (subset_active) shiny::actionButton(ns("edit_selection"), "Edit selection", class = "btn-outline-secondary btn-sm") else
                                  shiny::actionButton(ns("choose_species"), "Choose species", class = "btn-outline-secondary btn-sm")),
    NULL)
}

#' Summary line of a contrast: arms, model and tests per measure
#' @param rows index rows of the contrast (shown measures)
#' @keywords internal
differential_summary_tags <- function(rows) {
  lab <- differential_measure_labels(short = TRUE)
  items <- lapply(seq_len(nrow(rows)), function(i) {
    r <- rows[i]
    shiny::tags$span(style = "margin-right:14px; white-space:nowrap;",
      shiny::tags$b(lab[[r$measure]]), sprintf(" %d vs %d libraries, ", r$n_cmp, r$n_ref),
      if (isTRUE(r$tested)) sprintf("%s of %s genes at FDR 5%%", format(r$n_sig, big.mark = ","), format(r$n_genes, big.mark = ",")) else
        shiny::tags$span(style = "color:#a8641a", "no replicates: effect sizes only, no p-values"))
  })
  r <- rows[1]
  method <- sub(":.*", "", r$fit_type)
  # Calibration guard for ratio tests only (few true effects expected, Kornel Labun's check): a
  # single-assay contrast with widespread real changes has a wide statistic by nature.
  scale <- rows[kind == "ratio" & is.finite(stat_scale) & (stat_scale > 1.6 | stat_scale < 0.7)]
  shiny::tagList(items, shiny::tags$br(),
    shiny::tags$small(style = "color:#6b6a66",
      if (identical(method, "none")) sprintf("No model (%s). ", sub("^none \\((.*)\\)$", "\\1", r$design)) else
        sprintf("Model: %s, %s; design %s%s. ", differential_method_info(method)$short, differential_method_info(method)$test, r$design,
                if (isTRUE(r$batch)) " (batch term from the metadata)" else ""),
      if (nrow(rows[kind == "ratio" & tested == TRUE])) "Ratios are interaction tests of a pooled model (not shrunken). ",
      differential_small_n_note(rows),
      if (nrow(scale)) shiny::tags$span(style = "color:#a8641a", sprintf("Test statistic scale of %s is %.2f (expected about 1): read p-values with care. ",
                                                                         paste(lab[scale$measure], collapse = ", "), scale$stat_scale[1])),
      if (any(nzchar(rows$note))) paste0("Note: ", paste(unique(rows$note[nzchar(rows$note)]), collapse = "; "), ".")))
}

#' Caution shown for tests with few replicates, per backend
#'
#' What the evidence supports (phase3/leadC/DE_METHOD.md sections 3.1, 3.2 and "C2 follow-up";
#' simulation with known truth at nominal FDR 5\% and label-permutation nulls on real studies):
#'  - quasi-likelihood / moderated backends (edger4, edger, limma, glmgampoi): the FDR is held with
#'    2-4 replicates per group (measured 3-6\%), so the caution is about POWER: with 2-3 replicates
#'    the test finds a minority of the true changes (simulation: 16-26\% of the main effects, 4-12\%
#'    of the TE interactions), i.e. a short list is not evidence that little changed.
#'  - DESeq2 Wald (deseq2, deseq2_gp): the FDR is not held below 4 replicates (8-10\% for one assay,
#'    14-23\% for the TE interaction): significant genes are candidates.
#' @param rows index rows of the shown measures
#' @return shiny tag or NULL
#' @keywords internal
differential_small_n_note <- function(rows) {
  r <- rows[tested == TRUE & pmin(n_cmp, n_ref) < 4L]
  if (!nrow(r)) return(NULL)
  ratio <- any(r$kind == "ratio")
  n <- min(pmin(r$n_cmp, r$n_ref))
  wald <- any(grepl("^deseq2", r$fit_type))
  text <- if (wald) {
    sprintf("Fewer than 4 replicates per group: the DESeq2 %s test is optimistic here (true FDR about %s at nominal 5%% in simulations); read the significant genes as candidates. ",
            if (ratio) "interaction (ratio)" else "Wald", if (ratio) "14-23%" else "8-10%")
  } else {
    sprintf("%d replicates in the smaller group: the FDR of this test held in simulations (about 5%%), but its power is low (about %s of simulated true %s were found): a short list does not mean that little changed. ",
            n, if (ratio) differential_small_n_power()$ratio[[as.character(n)]] else differential_small_n_power()$modality[[as.character(n)]],
            if (ratio) "ratio (TE) changes" else "changes")
  }
  shiny::tags$span(style = "color:#a8641a", class = "rc-diff-small-n", `data-kind` = if (wald) "fdr" else "power", text)
}

#' Power of the default backend at 2 and 3 replicates in the simulation (DE_METHOD.md "C2 follow-up")
#' @keywords internal
differential_small_n_power <- function() {
  # phase3/buildC2/logs/c2_sim_te.csv, 6 seeds x 10,000 genes: main effect 0.157 / 0.257, TE interaction 0.044 / 0.123
  list(modality = c(`2` = "16%", `3` = "26%"), ratio = c(`2` = "4%", `3` = "12%"))
}

#' Backend of index rows ("edger4", "deseq2", ...; "none" without a model)
#' @keywords internal
differential_index_method <- function(index) {
  m <- sub(":.*", "", index$fit_type[index$fit_type != "none"])
  if (length(m)) m[1] else differential_method()
}

#' What two selection groups allow
#'
#' @param tab data.table(Run, group, study)
#' @param ref,cmp character
#' @param within logical, "Within study" is ticked
#' @param across logical, the user chose the across-study model for this pair
#' @return list(mode = "within" | "across" | "blocked", n_shared (studies holding both groups),
#'  n_within (libraries in them), n_ref, n_cmp (all libraries), n_studies_ref, n_studies_cmp, forced
#'  (across because nothing is shared, not because the box was unticked))
#' @keywords internal
differential_pair_state <- function(tab, ref, cmp, within = TRUE, across = FALSE) {
  all <- global_pair_table(tab, ref, cmp, FALSE)
  win <- global_pair_table(tab, ref, cmp, TRUE)
  shared <- data.table::uniqueN(win$study)
  mode <- if (!within) "across" else if (shared > 0L) "within" else if (across) "across" else "blocked"
  used <- if (mode == "within") win else all
  n_ref <- sum(used$group == ref); n_cmp <- sum(used$group == cmp)
  list(mode = mode, n_shared = shared, n_within = nrow(win), n_ref = sum(all$group == ref), n_cmp = sum(all$group == cmp),
       n_studies_ref = data.table::uniqueN(all$study[all$group == ref]), n_studies_cmp = data.table::uniqueN(all$study[all$group == cmp]),
       forced = within && shared == 0L, n_ref_used = n_ref, n_cmp_used = n_cmp,
       # the rule of differential_custom(): two libraries per arm, and a shared study unless all are of one study
       testable = min(n_ref, n_cmp) >= 2L && (shared > 0L || data.table::uniqueN(used$study) == 1L))
}

#' What 'Update plot' computes for two groups: a model only when both arms have replicates and a shared study
#'
#' The page named the model also for one library against five, where none is fitted (nightly QA 2026-12-31).
#' @param st differential_pair_state() or NULL
#' @param method character(1), short name of the backend
#' @return character(1)
#' @keywords internal
differential_live_text <- function(st, method) {
  if (is.null(st) || identical(st$mode, "blocked")) return("Ribo-seq CDS counts of the collection, computed live.")
  if (isTRUE(st$testable)) return(sprintf("Ribo-seq CDS counts of the collection, %s, computed live.", method))
  "Ribo-seq CDS counts of the collection, effect sizes computed live; no model is fitted."
}

#' The explanation shown under the selection-groups source
#' @param st differential_pair_state() or NULL
#' @param ns namespace function
#' @keywords internal
differential_pair_state_ui <- function(st, ns) {
  if (is.null(st)) return(NULL)
  small <- function(...) shiny::tags$div(class = paste0("rc-diff-pair rc-diff-pair-", st$mode), style = "font-size:12px; line-height:1.45; margin-bottom:6px;", ...)
  caveat <- "Group and study (laboratory, protocol, batch) are then fully confounded, and libraries of one study are not independent replicates: the page returns effect sizes only (no p-values, FDR or significance). Good for ranking candidates, not for claiming regulation."
  if (st$mode == "within" && isFALSE(st$testable)) return(small(sprintf(
    "No model: %d vs %d libraries in the %d stud%s holding both groups, so one group has no replicate. Effect sizes only, no p-values.",
    st$n_cmp_used, st$n_ref_used, st$n_shared, if (st$n_shared == 1L) "y" else "ies")))
  if (st$mode == "within") return(small(sprintf("Model ~ study + group on %d libraries of the %d stud%s holding both groups (the study is a blocking term).",
                                                st$n_within, st$n_shared, if (st$n_shared == 1L) "y" else "ies")))
  if (st$mode == "blocked") return(small(style = "font-size:12px; line-height:1.45; margin-bottom:6px; color:#a8641a;",
    shiny::tags$b("No study holds both groups, "), sprintf("so the within-study model has no libraries (%d libraries of %d stud%s vs %d of %d). ",
                                                           st$n_cmp, st$n_studies_cmp, if (st$n_studies_cmp == 1L) "y" else "ies", st$n_ref, st$n_studies_ref),
    "You can rank the genes of the two groups across studies. ", caveat, shiny::tags$br(),
    shiny::actionButton(ns("g_across"), "Compare across studies (effect sizes only)", class = "btn-outline-secondary btn-sm", style = "margin-top:4px;")))
  small(style = "font-size:12px; line-height:1.45; margin-bottom:6px; color:#a8641a;",
        sprintf("Across-study %s on all %d libraries (%d vs %d)%s. ", if (st$n_shared == 0L) "comparison" else "model", st$n_cmp + st$n_ref, st$n_cmp, st$n_ref,
          if (st$n_shared == 0L) "" else "; the study is a blocking term only where the design allows it"),
        if (st$n_shared == 0L) caveat else "Libraries of studies holding one group only are included: differences between those studies add to the group difference.",
        if (isTRUE(st$forced)) shiny::actionLink(ns("g_within_again"), " Back to the within-study model"))
}

#' Note of a custom contrast (index column `note`)
#' @keywords internal
differential_custom_note <- function(res, st) {
  across <- if (identical(st$mode, "across") && isTRUE(res$confounded) && !isTRUE(res$tested)) "across studies: group and study fully confounded, effect sizes only (no p-values)" else
    if (identical(st$mode, "across") && isTRUE(res$confounded)) "across studies, ~ group: group and study confounded, p-values not reliable" else
    if (identical(st$mode, "across")) "across studies (libraries of studies holding one group included)" else ""
  paste(c(across[nzchar(across)], res$note[nzchar(res$note) & !isTRUE(res$confounded)]), collapse = "; ")
}

#' One line under the dispersion panel: what the panel shows for this backend
#' @param disp dispersion summary of the qc product or NULL
#' @param method backend of the shown contrast
#' @keywords internal
differential_dispersion_note <- function(disp, method = differential_method()) {
  if (is.null(disp) || !NROW(disp)) return("")
  if (identical(disp$kind[1], "ql")) {
    return(sprintf(paste0("Residual deviance / degrees of freedom of the negative binomial fit per gene (1 = the NB model with dispersion %.3g fits; above 1 = extra variability between replicates). ",
                          "The F test uses the squeezed value: prior degrees of freedom %s (large = genes share one value, small = gene-wise values are trusted)."),
                   disp$nb_dispersion[1], if (is.finite(disp$df_prior[1])) format(signif(disp$df_prior[1], 3)) else "infinite"))
  }
  "Negative binomial dispersion per gene (squared biological coefficient of variation): gene-wise estimates, the fitted trend, and the values DESeq2 uses after shrinking towards the trend."
}

#' Gene box values of a collection: transcript -> "<symbol>-<gene id>" (as get_gene_name_categories())
#' @param df ORFik experiment
#' @return data.table(tx, gene_id, symbol), cached per collection
#' @keywords internal
differential_gene_values <- function(df) {
  key <- paste("gene_values", tryCatch(ORFik::name(df), error = function(e) ""))
  rc_mem_cached("differential", key, function() {
    sym <- tryCatch(data.table::as.data.table(suppressMessages(ORFik::symbols(df))), error = function(e) NULL)
    out <- if (is.null(sym) || !nrow(sym) || !all(c("ensembl_tx_name", "ensembl_gene_id") %in% names(sym))) {
      data.table::data.table(tx = character(), gene_id = character(), symbol = character())
    } else data.table::data.table(tx = sym$ensembl_tx_name, gene_id = sym$ensembl_gene_id,
                                  symbol = if ("external_gene_name" %in% names(sym)) sym$external_gene_name else NA_character_)
    out
  })
}

# Study and custom counts are transcript based. The TE atlas already supplies gene IDs.
# Preserve the legacy id field in CSVs and for row selection.
differential_identifiers <- function(tab, source, values = NULL, display = FALSE) {
  out <- data.table::copy(tab)
  atlas <- identical(source, "atlas")
  label <- if (atlas) "gene_id" else "transcript_id"
  if (display) data.table::setnames(out, "id", label)
  else data.table::set(out, j = label, value = tab$id)
  if (!atlas) {
    ids <- values$gene_id[match(tab$id, values$tx)]
    data.table::set(out, j = "gene_id", value = as.character(ids))
  }
  out
}

#' Value of the shared gene state for a tested transcript
#'
#' "ATF4-ENSG00000128272" for a gene with a symbol, the bare gene id without one (the label rule
#' of get_gene_name_categories()); the transcript id when the collection has no symbol table.
#' @param tx character(1), transcript id of the result row
#' @param symbol character(1), gene symbol of the result row
#' @param values data.table from differential_gene_values()
#' @return character(1)
#' @keywords internal
differential_gene_value <- function(tx, symbol, values) {
  i <- match(tx, values$tx)
  if (is.na(i) || is.na(values$gene_id[i]) || !nzchar(values$gene_id[i])) return(tx)
  sym <- values$symbol[i]
  if (is.na(sym) || !nzchar(sym)) sym <- if (!is.na(symbol) && !identical(symbol, values$gene_id[i]) && !identical(symbol, tx)) symbol else ""
  if (nzchar(sym)) paste0(sym, "-", values$gene_id[i]) else values$gene_id[i]
}

#' Differential expression: UI
#' @param id module id
#' @keywords internal
differential_ui <- function(id) {
  ns <- shiny::NS(id)
  spin <- function(x) rc_spinner(x, color = "#0dc5c1")
  views <- c(Volcano = "volcano", MA = "ma", `2D` = "2d", `3D` = "3d")
  shiny::tagList(
    shiny::tags$style(shiny::HTML(paste0(
      ".rc-diff .form-group{margin-bottom:6px}.rc-diff label{font-size:12px;color:#52514e;font-weight:600;margin-bottom:2px}",
      ".rc-diff .rc-diff-bar .form-control,.rc-diff .rc-diff-bar .form-select,.rc-diff .rc-diff-bar .selectize-input{font-size:13px;min-height:32px;padding:4px 8px}",
      ".rc-diff .rc-diff-bar .selectize-input{white-space:nowrap;overflow:hidden;text-overflow:ellipsis}.rc-diff .selectize-dropdown{font-size:13px}",
      ".rc-diff .rc-page-settings{margin:2px 0 8px}",
      ".rc-diff .rc-diff-bar{background:#f7f7f5;border:1px solid #e3e2dd;border-radius:8px;padding:10px 12px 2px;margin-bottom:10px}",
      ".rc-diff .rc-diff-status{margin:6px 0 4px;font-size:13px;line-height:1.7}",
      ".rc-diff .rc-diff-card{border:1px solid #e3e2dd;border-radius:8px;padding:8px 12px;margin:6px 0;background:#fff;font-size:13px}",
      ".rc-diff .btn-group-toggle .btn, .rc-diff .btn-group .btn{padding:3px 12px;font-size:13px}",
      # QA 2026-12-14 04 (inst/js/result_pending.js): a new study / contrast hides the old summary and disables the
      # exports at once, until the new summary is sent
      # not display:none: Shiny then suspends the summary, which is the output that ends the pending state (a link that
      # opens on the live source stayed on 'Reading the new contrast...'; nightly QA 2026-12-31)
      ".rc-diff.rc-result-pending .rc-diff-summary > .shiny-html-output{position:absolute; visibility:hidden}",
      ".rc-diff.rc-result-pending .rc-diff-summary::before{content:'Reading the new contrast...';color:#8f8e88;font-size:12px}",
      ".rc-diff.rc-result-pending [data-rc-pending-action]{pointer-events:none;opacity:.45}"))),
    htmltools::singleton(shiny::includeScript(system.file("js", "result_pending.js", package = "RiboCrypt"))),
    shiny::div(class = "rc-diff", `data-rc-pending-inputs` = paste(ns(c("source", "study", "contrast", "atlas_contrast", "g_run")), collapse = " "),
               `data-rc-pending-output` = ns("status"),
      shiny::div(class = "rc-diff-bar",
        shiny::fluidRow(
          shiny::column(3, shiny::radioButtons(ns("source"), "Contrast from", inline = TRUE,
                                               choices = c(`Study design` = "study", `Selection groups (live)` = "groups"))),
          shiny::column(9, shiny::conditionalPanel("input.source == 'study'", ns = ns, shiny::fluidRow(
            shiny::column(6, shiny::selectizeInput(ns("study"), "Study", choices = NULL, width = "100%",
                                                   options = list(placeholder = "Type a BioProject / GEO id"))),
            shiny::column(6, shiny::selectizeInput(ns("contrast"), "Contrast (comparison vs reference)", choices = NULL, width = "100%")))),
            shiny::conditionalPanel("input.source == 'atlas'", ns = ns,
              shiny::selectizeInput(ns("atlas_contrast"), "TE atlas contrast (custom access)", choices = NULL, width = "100%")),
            shiny::conditionalPanel("input.source == 'groups'", ns = ns, shiny::fluidRow(
              shiny::column(9, shiny::uiOutput(ns("g_text"))),
              shiny::column(3, shiny::br(), shiny::tagAppendAttributes(shiny::actionButton(ns("g_run"), "Update plot", class = "btn-primary btn-sm"), `data-rc-draw` = "")))))),
        shiny::fluidRow(
          shiny::column(3, shinyWidgets::radioGroupButtons(ns("view"), "View", choices = views, selected = "2d", size = "sm")),
          shiny::column(2, shiny::selectInput(ns("mx"), "X / measure", choices = NULL)),
          shiny::column(2, shiny::conditionalPanel("input.view == '2d' || input.view == '3d'", ns = ns,
                                                   shiny::selectInput(ns("my"), "Y", choices = NULL))),
          shiny::column(2, shiny::conditionalPanel("input.view == '3d'", ns = ns, shiny::selectInput(ns("mz"), "Z", choices = NULL)),
                        shiny::conditionalPanel("input.view == '2d' && input.source == 'study'", ns = ns,
                                                shiny::selectizeInput(ns("contrast2"), "Y from another contrast", choices = NULL,
                                                                      options = list(placeholder = "same contrast")))),
          shiny::column(3, shiny::selectizeInput(ns("genes"), "Find / label genes", choices = NULL, multiple = TRUE,
                                                 options = list(placeholder = "Gene symbols", maxOptions = 50)))),
        rc_page_settings(ns("settings"), title = "Plot options",
          shiny::fluidRow(
            shiny::column(3, shiny::selectInput(ns("gene_set"), "Gene set overlay", choices = c(None = "", names(differential_gene_sets()), `Pasted list` = "custom"))),
            shiny::column(3, shiny::conditionalPanel("input.gene_set == 'custom'", ns = ns,
                                                     shiny::textInput(ns("gene_list"), "Genes (comma or space separated)", ""))),
            shiny::column(2, shiny::numericInput(ns("top_n"), "Label top genes", 10, min = 0, max = 50, step = 1)),
            shiny::column(2, shiny::numericInput(ns("min_lfc"), "Min |log2 FC| (volcano / MA colour)", 0, min = 0, max = 5, step = 0.5)),
            shiny::column(2, shiny::radioButtons(ns("fdr_mode"), "FDR mode (study contrasts)", choices = differential_fdr_modes(),
                                                 selected = differential_default_method())),
            shiny::column(2, shiny::br(), shiny::checkboxInput(ns("shrunk"), "Shrunken log2 FC", TRUE))))),
      shiny::div(class = "rc-diff-status", style = "display:flex; flex-wrap:wrap; gap:6px 10px; align-items:flex-start; justify-content:space-between;",
                 shiny::div(class = "rc-diff-summary", style = "flex:1 1 280px; min-width:0;", shiny::uiOutput(ns("status"))),
                 shiny::div(class = "rc-diff-export", `data-rc-pending-action` = "", style = "flex:0 0 auto;", rc_export_ui(ns("export"), label = "Download"))),
      # shown only while a draw runs ('Update plot', data-rc-draw: a live model can take minutes), not on every busy
      # moment: the 5 s unlock poll below made the server busy, the note showed and hid and the plot jumped ~1 cm
      # (Håkon 2026-12-16; same cause as the heatmap wobble, rc_states_css())
      shiny::div(class = "rc-when-drawing", rc_loading_note("Reading the stored contrast, or fitting it live after 'Update plot' (seconds to a few minutes).")),
      shiny::uiOutput(ns("init_state")),
      shiny::uiOutput(ns("stored_state")),
      spin(plotly::plotlyOutput(ns("plot"), height = "620px")),
      shiny::uiOutput(ns("gene_card")),
      go_enrichment_ui(ns("go")),
      shiny::tabsetPanel(id = ns("results"),
        shiny::tabPanel("Genes", icon = shiny::icon("dna"), shiny::div(style = "margin:8px 0;", shiny::tagAppendAttributes(shiny::downloadButton(ns("download"), "Filtered table (csv)", class = "btn-sm",
                                             title = "Three significant digits. The rows passing the table's search and column filters (every row when no filter is set)"), `data-rc-pending-action` = ""),
                                           shiny::tagAppendAttributes(shiny::downloadButton(ns("download_precise"), "Filtered table, full precision (csv)", class = "btn-sm"),
                                                                      `data-rc-pending-action` = ""),
                                           shiny::tagAppendAttributes(shiny::downloadButton(ns("download_all"), "All measures of this contrast (csv)", class = "btn-sm"),
                                                                      `data-rc-pending-action` = "")),
                        spin(rc_table_output(ns("table")))),
        shiny::tabPanel("Samples and model", icon = shiny::icon("sliders"),
          shiny::div(style = "display:flex; gap:10px; align-items:flex-start; justify-content:space-between;",
            shiny::helpText("Sanity checks of the contrast: the libraries of its two arms, their normalisation and whether replicates agree."),
            shiny::div(style = "flex:0 0 auto;", rc_export_ui(ns("export_qc"), label = "Download"))),
          shiny::uiOutput(ns("arms")),
          shiny::checkboxInput(ns("study_context"), "Show the whole study (libraries outside this contrast)", FALSE),
          shiny::h5("PCA of the libraries (log2 normalised counts of the study, 500 most variable genes; open circles: not in a model)"),
          spin(plotly::plotlyOutput(ns("pca"), height = "360px")),
          shiny::fluidRow(
            shiny::column(6, shiny::h5("Library sizes used (reads counted in the region)"), spin(plotly::plotlyOutput(ns("libsizes"), height = "320px"))),
            shiny::column(6, shiny::h5(shiny::textOutput(ns("disp_title"), inline = TRUE)), spin(plotly::plotlyOutput(ns("dispersion"), height = "320px")),
                          shiny::tags$small(style = "color:#6b6a66", shiny::textOutput(ns("disp_note"), inline = TRUE)))),
          shiny::fluidRow(
            shiny::column(3, shiny::selectInput(ns("cor_modality"), "Sample correlation of", choices = NULL)),
            shiny::column(9, spin(plotly::plotlyOutput(ns("cor"), height = "420px")))),
          shiny::h5("Libraries"), rc_table_output(ns("samples"))),
        # the same contrast in every study that has it: stored results only (differential_meta.R)
        shiny::tabPanel("Across studies", icon = shiny::icon("layer-group"), differential_meta_ui(ns("meta"))),
        shiny::tabPanel("Method", icon = shiny::icon("book"), shiny::div(style = "max-width:900px; font-size:13px; margin-top:8px;", differential_method_text())))))
}

#' Method text of the page, for the active backend
#' @param method backend (differential_method())
#' @keywords internal
differential_method_text <- function(method = differential_method()) {
  info <- differential_method_info(method)
  ql <- !grepl("^deseq2", method)
  ashr <- differential_shrink_type() == "ashr"
  p <- shiny::tags$p; b <- shiny::tags$b
  # sentences are pasted into one string per paragraph: separate tag children would be rendered with a space before punctuation
  variance <- switch(method,
    edger4 = "Variance: one negative binomial dispersion for the assay plus a gene-wise quasi-likelihood dispersion, moderated towards its abundance trend by robust empirical Bayes (edgeR::glmQLFit(robust = TRUE, legacy = FALSE)). ",
    edger = "Variance: trended negative binomial dispersion plus a gene-wise quasi-likelihood dispersion, moderated by robust empirical Bayes (edgeR::estimateDisp, glmQLFit(robust = TRUE)). ",
    limma = "Variance: precision weights from the mean-variance trend (voom), gene-wise variance moderated by robust empirical Bayes. ",
    "Variance: gene-wise quasi-likelihood overdispersion moderated towards its trend. ")
  statistics <- if (ql) p(b("Statistics. "), paste0(info$model, " per assay (backend ", method, "), design ~ 0 + group (+ batch when the metadata has one). ",
      "Normalisation: size factors by median of ratios inside the assay, used as effective library sizes. ", variance,
      "Test: ", info$test, " of the contrast (comparison - reference), which accounts for the uncertainty of the dispersion with few replicates. ",
      "Multiple testing: ", info$fdr, " (at least 10 reads in at least 2 libraries). ",
      "Groups with fewer than two libraries get effect sizes only: no p-values, no classes."))
    else p(b("Statistics. "), paste0(info$model, " per assay (backend ", method, "), design ~ 0 + group (+ batch when the metadata has one), size factors by median of ratios inside the assay, ",
      info$test, " of the contrast, ", info$fdr, ". Groups with fewer than two libraries get effect sizes only: no p-values, no classes."))
  fold <- p(b("Fold changes. "), paste0("Two log2 fold changes are stored per gene. The tested one is the maximum-likelihood estimate of the model",
      if (method %in% c("edger4", "edger")) " (edgeR adds a prior count of 0.125 so that all-zero groups stay finite)", ". ",
      if (ashr) paste0("The one shown by default (box 'Shrunken log2 FC') is its ashr posterior mean (Stephens 2017): adaptive shrinkage that pulls noisy estimates of low-count genes towards zero and leaves well-measured ones in place",
        if (ql) ", with the standard error that matches the reported p-value, so genes with few residual degrees of freedom are not over-trusted",
        ". Shrinkage changes the display and the ranking by effect size only: p-values, FDR and regulation classes always come from the unshrunken test. ")
      else "The shrunken value is not available in this installation (package ashr missing): the plots show the tested estimate. ",
      "Ratio (TE) fold changes are never shrunken."))
  why <- if (ql) p(b("Why this test, and its limits. "), paste0("In simulations with known truth at nominal FDR 5% the ", info$test, " kept the true FDR at 3-6% with 2 to 8 replicates per group, also for the TE interaction; ",
      "the DESeq2 Wald test gave 8-10%, and 14-23% for the TE interaction with 2-4 replicates. ",
      "On label-permuted real studies (six runs, four studies) it called no gene in four runs and 5 and 853 genes (of 237,000 and 976,000 tests) in the two largest designs, where DESeq2 called 126 to 2,500 genes in every run. ",
      "The price of an honest FDR is power: with 2-3 replicates per group only a minority of the true changes is found (the page says so next to such contrasts); absence of significance is not evidence of no change. ",
      "No test can repair replicates that are not comparable: when a group hides structure that is not in the metadata (donors, batches, time points), a contrast can report a burst of genes that reflects that structure ",
      "(seen with both tests when replicates of one group of real studies were split at random). Check the PCA under 'Samples and model' before trusting a long list. DESeq2 remains available as an engine option."))
    else p(b("Limits of this test. "), paste0("With 2-4 replicates per group the Wald test is optimistic: in simulations with known truth its false discovery rate was 8-10% at nominal 5% ",
      "(14-23% for the TE interaction), and it called 126 to 2,500 genes on label-permuted real studies; the page says so next to such contrasts. ",
      "The app's default backend is the edgeR quasi-likelihood F test, which holds 3-6%."))
  shiny::tagList(
    p(b("Counts. "), "Raw read counts per transcript from the public count tables of each study: RNA-seq over the whole mRNA, ",
      "Ribo-seq and disome-seq over the CDS, SSU over the leader. One transcript per gene: the canonical isoform when the reference lists one, else the one with most reads."),
    p(b("Contrasts. "), "From the curated design of the study (cell line, tissue, condition + gene, time point): two groups that differ in exactly one factor. ",
      "RNA and Ribo of a contrast are the libraries of the same two groups in each assay; inhibitor and fraction must be equal in both arms of an assay. ",
      "Factors with more than four levels are compared against their control only. A BATCH column of the metadata enters the model as a blocking term when the design stays estimable."),
    statistics, fold,
    p(b("TE and other ratios. "), paste0("One pooled model of both assays, ~ 0 + assay:group, with the size factors kept per assay",
      if (!ql) " (local dispersion trend)", "; the test is the interaction ",
      "(numerator comparison - numerator reference) - (denominator comparison - denominator reference), by the same ", info$test, ". It needs replicates of both assays in both groups.")),
    why,
    p(b("Selection groups (live). "), "Ribo-seq CDS counts of the collection for two groups of the selection, same model. Inside the studies that hold both groups the study is a blocking term (~ study + group). ",
      "When no study holds both groups, an across-study comparison is offered: group and study (laboratory, protocol, batch) are then fully confounded and libraries of one study are not independent replicates, ",
      "so no test is made: effect sizes only, to rank genes, not to claim regulation. With at least one shared study the across-study model keeps the study as a blocking term where the design allows it."),
    p(b("Regulation classes "), "(which of the RNA, Ribo and TE tests are significant at FDR 5%, and in which direction; the classes of ORFik::DTEG.analysis): ",
      shiny::tags$i("Translation"), " (TE and Ribo), ", shiny::tags$i("Forwarded"), " (RNA and Ribo, TE unchanged), ", shiny::tags$i("Intensified"),
      " (all three, TE with RNA), ", shiny::tags$i("Buffered"), " (TE against RNA, or TE and RNA without a Ribo change), ",
      shiny::tags$i("mRNA only / Ribo only / TE only"), " (one test alone). Based on: Chothani et al. 2019 (deltaTE)."),
    p(b("Credits. "), "edgeR: Chen, Chen, Lun, Baldoni and Smyth 2025; DESeq2: Love, Huber and Anders 2014; ashr: Stephens 2017. ",
      "Model invariants and browser interaction after Kornel Labun's DESeq translation browser; regulation classes after ORFik (H. Tjeldnes) and deltaTE."))
}

#' Measures of a share link (`dmeasures=rna,ribo`), NULL when absent
#' @keywords internal
differential_url_measures <- function(x) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) return(NULL)
  m <- strsplit(x, ",", fixed = TRUE)[[1]]
  m <- m[nzchar(m)]
  if (length(m)) m else NULL
}


#' Differential expression: server
#' @param id module id
#' @param subset reactive, rc_subset or NULL
#' @param collection reactive, ORFik experiment of the collection
#' @param metadata data.frame or reactive (Run, study / BioProject)
#' @param pair reactive, NULL or list(ref, cmp, within): the two selection groups chosen on the
#'  Differential tab (source "Selection groups")
#' @param te_atlas_dir character or NULL, release directory of the private Translation atlas: read only
#'  in sessions unlocked for the experimental feature "translation" (source "TE atlas")
#' @param active reactive logical, the tab is visible (data is loaded lazily)
#' @return list(view_request = reactive)
#' @keywords internal
differential_server <- function(id, subset, collection, metadata, pair = shiny::reactive(NULL), active = shiny::reactive(TRUE),
                                te_atlas_dir = getOption("RiboCrypt.translation_data_dir")) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    is_phone <- rc_session_is_cellphone(session)
    meta <- shiny::reactive(if (shiny::is.reactive(metadata)) metadata() else metadata)
    cdir <- shiny::reactive({ shiny::req(collection()); rc_collection_dir(collection()) })
    exp_dir <- getOption("RiboCrypt.differential_exp_dir")
    url <- session$userData$rc_url_query %||% list()  # query of the page load (RiboCrypt_app.R)
    pending <- shiny::reactiveValues(study = url$dstudy, contrast = url$dcontrast,
                                     measures = differential_url_measures(url$dmeasures))  # QA-02
    if (!is.null(url$dview) && url$dview %in% c("volcano", "ma", "2d", "3d")) shiny::observe({
      shinyWidgets::updateRadioGroupButtons(session, "view", selected = url$dview)
    }) |> shiny::bindEvent(active(), once = TRUE)

    # a link to a live contrast of selection groups opens on that source; the model is still fitted on 'Update plot' only
    if (identical(url$dsource, "groups")) shiny::observe({
      shiny::updateRadioButtons(session, "source", selected = "groups")
    }) |> shiny::bindEvent(active(), once = TRUE)

    # Studies: those of the subset when one is active, else all of the collection
    # FDR mode: standard = the default backend (edgeR QL), conservative = limma-voom (its own products)
    fdr_method <- shiny::reactive(if (isTRUE(input$fdr_mode %in% differential_methods())) input$fdr_mode else differential_method())
    catalog <- shiny::reactive({ shiny::req(active()); differential_catalog(cdir(), fdr_method()) })
    study_names <- shiny::reactive({
      m <- data.table::as.data.table(meta())
      df <- collection()  # first: a collection still loading stays a silent req (S4 dispatch would turn it into an error)
      org <- BiocGenerics::organism(df)
      if ("ScientificName" %in% names(m)) m <- m[ScientificName == org]
      runs <- if (is.null(subset())) NULL else rc_subset_table(subset())$Run
      if (!is.null(runs)) m <- m[Run %in% runs]
      st <- if ("study" %in% names(m)) unique(as.character(m$study)) else character()
      cat <- catalog()
      if (is.null(runs) && !is.null(cat)) st <- union(unique(cat$study), st)
      st
    })
    shiny::observe({
      ch <- differential_study_choices(study_names(), catalog())
      sel <- shiny::isolate(pending$study %||% input$study)
      # default: the first study with a stored contrast, so opening the tab never fits a model (Håkon 2026-12-08)
      if (!isTRUE(length(sel) == 1L && sel %in% ch)) {
        dir <- cdir(); m <- fdr_method()
        sel <- differential_default_study(ch, function(s) differential_study_stored(dir, s, m))
      }
      shiny::updateSelectizeInput(session, "study", choices = ch, selected = differential_selected_one(sel, ch), server = TRUE)
      pending$study <- NULL
    })

    # QA 2026-12-14 14: an explicit opening state instead of a blank picker under an indefinite 'Loading'
    output$init_state <- shiny::renderUI({
      if (!identical(input$source %||% "study", "study")) return(NULL)
      df <- tryCatch(collection(), error = function(e) NULL)  # req() of a collection still loading
      studies <- if (is.null(df)) NULL else tryCatch(study_names(), error = function(e) NULL)
      st <- differential_init_state(!is.null(df), studies)
      differential_init_ui(st, ns, organism = if (is.null(df)) "" else tryCatch(BiocGenerics::organism(df), error = function(e) ""),
                           subset_active = !is.null(tryCatch(subset(), error = function(e) NULL)))
    })
    shiny::observeEvent(input$choose_species, rc_switch_tab(session$rootScope(), "home"))
    shiny::observeEvent(input$edit_selection, rc_switch_tab(session$rootScope(), "Observatory"))

    # A model is fitted live only for the studies the user pressed "Update plot" on (this session); everything
    # else (opening the tab, the default study, share links, changing the study) reads the stored products.
    live_ok <- shiny::reactiveVal(character())
    live_key <- function() paste(ORFik::name(collection()), input$study, fdr_method(), sep = "\r")
    shiny::observeEvent(input$fit_live, live_ok(union(live_ok(), live_key())))
    study_state <- shiny::reactive({
      shiny::req(input$source == "study", input$study)
      st <- input$study
      live <- live_key() %in% live_ok()
      get <- function() differential_study_get(cdir(), st, exp_dir = exp_dir, method = fdr_method(), live = live,
                                               progress = if (live) function(f, msg) shiny::setProgress(f, detail = paste(msg, "(live)")))
      tryCatch(list(value = if (live) shiny::withProgress(message = "Differential expression", value = 0, get()) else get()),
               rc_differential_not_stored = function(e) list(not_stored = conditionMessage(e)),
               error = function(e) list(error = conditionMessage(e)))
    })
    study <- shiny::reactive({
      s <- study_state()
      shiny::validate(shiny::need(is.null(s$error), s$error %||% ""))
      shiny::req(!is.null(s$value))  # not stored: output$stored_state explains and offers the button
      s$value
    })
    output$stored_state <- shiny::renderUI({
      if (!identical(input$source, "study") || !shiny::isTruthy(input$study)) return(NULL)
      s <- study_state()
      # QA 2026-12-14 10: a stale stored result keeps a banner with build date, changed inputs and 'Update plot'
      if (is.null(s$not_stored)) return(if (!is.null(s$value)) differential_stale_banner(differential_stale_info(s$value$index), ns))
      shiny::updateSelectizeInput(session, "contrast", choices = character(), selected = character())
      rc_empty_state(paste(s$not_stored, "Nothing is fitted until you ask: 'Update plot' fits the model of this study live",
                           "(seconds to a few minutes), or choose a study that lists its contrasts."),
                     icon = "scale-unbalanced", button = shiny::tagAppendAttributes(shiny::actionButton(ns("fit_live"), "Update plot", class = "btn-primary btn-sm"), `data-rc-draw` = ""))
    })
    shiny::observe({
      ch <- differential_contrast_choices(study()$index)
      shiny::validate(shiny::need(length(ch) > 0, "This study has no contrast: no two groups of its design differ in exactly one factor."))
      sel <- shiny::isolate(pending$contrast)
      shiny::updateSelectizeInput(session, "contrast", choices = ch, selected = if (isTRUE(sel %in% ch)) sel else ch[[1]])
      shiny::updateSelectizeInput(session, "contrast2", choices = c(`same contrast` = "", ch), selected = "")
      pending$contrast <- NULL
    })

    # PRIVATE source: contrasts of the Translation atlas, offered and read only in an unlocked session
    # a plain function, evaluated on every use: the unlock state is never cached here
    atlas_ok <- function() {
      is.character(te_atlas_dir) && length(te_atlas_dir) == 1L && nzchar(te_atlas_dir) && dir.exists(te_atlas_dir) &&
        isTRUE(experimental_feature_enabled(session, "translation"))
    }
    shiny::observe({
      shiny::req(active())
      shiny::invalidateLater(5000, session)  # the unlock box lives on Home: pick the state up when it changes
      ok <- atlas_ok()
      shown <- isTRUE(session$userData$rc_diff_atlas_shown)
      if (identical(ok, shown)) return()
      session$userData$rc_diff_atlas_shown <- ok
      ch <- c(`Study design` = "study", `Selection groups (live)` = "groups", if (ok) c(`TE atlas (custom access)` = "atlas"))
      shiny::updateRadioButtons(session, "source", choices = ch, selected = if (isTRUE(shiny::isolate(input$source) %in% ch)) shiny::isolate(input$source) else "study", inline = TRUE)
      if (ok) {
        a <- differential_te_atlas_contrasts(te_atlas_dir, allow = TRUE)
        shiny::updateSelectizeInput(session, "atlas_contrast", choices = stats::setNames(a$key, sprintf("%s | %s vs %s | %d pairs%s", a$study, a$comparison, a$reference,
                                                                                                         a$n_units, ifelse(a$tested, "", " | effect sizes only"))), server = TRUE)
      }
    })
    atlas <- shiny::reactive({
      shiny::validate(shiny::need(atlas_ok(), "Custom access only"))
      shiny::req(input$atlas_contrast)
      differential_te_atlas_results(te_atlas_dir, input$atlas_contrast, allow = atlas_ok())
    })

    # Selection groups (live)
    method <- differential_method()
    minfo <- differential_method_info(method)
    group_tab <- shiny::reactive({
      m <- data.table::as.data.table(meta())
      g <- if (is.null(subset())) NULL else rc_subset_table(subset())
      shiny::validate(shiny::need(!is.null(g) && data.table::uniqueN(g$group) >= 2L,
                                  "Comparisons need two groups: split the selection above."))
      g[, study := as.character(m$BioProject[match(Run, m$Run)])]
      g
    })
    # Across-study model, chosen by the user for one pair after the page explained the caveat
    across <- shiny::reactiveVal(NULL)
    pair_key <- function(p) if (is.null(p)) "" else paste(p$ref, p$cmp, sep = "\r")
    shiny::observeEvent(input$g_across, across(pair_key(pair())))
    shiny::observeEvent(input$g_within_again, across(NULL))
    # What the two groups allow: libraries inside the studies holding both, and in total
    pair_state <- shiny::reactive({
      p <- pair()
      if (is.null(p) || is.null(subset())) return(NULL)
      differential_pair_state(group_tab(), p$ref, p$cmp, isTRUE(p$within), identical(across(), pair_key(p)))
    })
    output$g_text <- shiny::renderUI({
      p <- pair()
      if (is.null(p)) return(shiny::tags$p(style = "margin-top:22px; color:#a8641a;", "Comparisons need two groups: split the selection above."))
      st <- pair_state()
      shiny::tagList(
        shiny::tags$p(style = "margin:18px 0 4px;", shiny::tags$b(p$cmp), " vs ", shiny::tags$b(p$ref), " (reference). ",
                      differential_live_text(st, minfo$short)),
        differential_pair_state_ui(st, ns))
    })
    custom <- shiny::reactive({
      tab <- group_tab(); p <- pair(); st <- pair_state()
      shiny::validate(shiny::need(!is.null(p) && !is.null(st), "Comparisons need two groups: split the selection above."),
                      shiny::need(st$mode != "blocked", "No study holds both groups: read the note above the plot controls and choose 'Compare across studies' to continue."))
      within <- identical(st$mode, "within")
      x <- global_pair_table(tab, p$ref, p$cmp, within)
      cost <- differential_live_cost(nrow(x), getOption("RiboCrypt.differential_custom_max", 200L))
      shiny::validate(shiny::need(nrow(x) > 0, "No libraries in the two groups."),
                      shiny::need(cost$ok, sub("Not precomputed, and ", "", cost$message)))
      shiny::withProgress(message = paste(minfo$short, "on the selection groups"), detail = sprintf("%d libraries, about %d s", nrow(x), cost$seconds), value = 0.3, {
        df <- collection()
        counts <- global_collection_counts(df)
        counts <- counts[, colnames(counts) %in% x$Run, drop = FALSE]
        sym <- ORFik::symbols(df)
        genes <- differential_gene_rows(rownames(counts), rowSums(counts), sym)
        res <- differential_custom(counts[genes$id, , drop = FALSE], tab, p$ref, p$cmp, within)
        res$table[, gene := genes$gene[match(id, genes$id)]]
        res$label <- paste(p$cmp, "vs", p$ref)
        res$mode <- st$mode
        res$note <- differential_custom_note(res, st)
        res
      })
    }) |> shiny::bindCache(ORFik::name(collection()), if (is.null(subset())) "All" else subset()$hash, pair(), pair_state()$mode, method) |>
      shiny::bindEvent(input$g_run)

    # Index rows + long results of what is shown
    index <- shiny::reactive({
      if (input$source == "groups") {
        r <- custom()
        return(data.table::data.table(study = "subset", contrast_id = "custom", measure = "ribo", kind = "modality",
          label = r$label, n_cmp = r$n_cmp, n_ref = r$n_ref, tested = r$tested,
          n_genes = nrow(r$table), n_sig = sum(r$table$padj < 0.05, na.rm = TRUE), design = r$design, batch = FALSE,
          fit_type = if (isTRUE(r$tested)) paste0(method, ":", method) else "none", stat_scale = differential_stat_scale(r$table$stat), note = r$note))
      }
      if (input$source == "atlas") return(atlas()$index)
      shiny::req(input$contrast)
      idx <- study()$index
      idx[idx$contrast_id == input$contrast]
    })
    auto_ma <- shiny::reactiveVal(FALSE)  # the MA view was chosen because the contrast has no p-values (QA 06)
    shiny::observe({
      m <- index()$measure
      shiny::req(length(m) > 0)
      ch <- stats::setNames(m, differential_measure_labels()[m])
      d2 <- differential_default_measures(m, "2d"); d3 <- differential_default_measures(m, "3d")
      view <- shiny::isolate(input$view) %||% "2d"
      # QA 2026-12-14 06: a contrast without p-values never opens as a volcano; the volcano comes back for a tested one
      tested <- any(index()$tested)
      to <- differential_view_for(view, tested, length(m), restore = shiny::isolate(auto_ma()))
      auto_ma(identical(to, "ma") && !tested && (!identical(view, "ma") || shiny::isolate(auto_ma())))
      if (!identical(to, view)) {
        shinyWidgets::updateRadioGroupButtons(session, "view", selected = to)
        view <- to
      }
      # QA-02: measures of a share link (dmeasures = mx[,my[,mz]]) once, when the contrast has them
      want <- shiny::isolate(pending$measures)
      pending$measures <- NULL
      if (length(want) && all(want %in% m)) {
        d2[seq_len(min(2L, length(want)))] <- want[seq_len(min(2L, length(want)))]
        d3[seq_len(min(3L, length(want)))] <- want[seq_len(min(3L, length(want)))]
      } else want <- NULL
      shiny::updateSelectInput(session, "mx", choices = ch, selected = if (view %in% c("2d", "3d")) d2[1] else if (length(want)) want[1] else differential_default_measures(m, "volcano"))
      shiny::updateSelectInput(session, "my", choices = ch, selected = d2[min(2L, length(d2))])
      shiny::updateSelectInput(session, "mz", choices = ch, selected = d3[min(3L, length(d3))])
      shiny::updateSelectInput(session, "cor_modality", choices = ch[m %in% names(differential_modalities())])
    }) |> shiny::bindEvent(index()$contrast_id[1], index()$study[1], paste(index()$measure, collapse = ","))
    # Sensible x when switching between 1D and 2D / 3D
    shiny::observe({
      if (!identical(input$view, "ma")) auto_ma(FALSE)  # the user left the automatic MA
      m <- shiny::isolate(index()$measure)
      d <- differential_default_measures(m, if (input$view %in% c("2d", "3d")) input$view else "volcano")
      # keep the measure when it stays valid for a 1D view; 2D / 3D start from their default axes
      if (input$view %in% c("volcano", "ma")) { if (!isTRUE(input$mx %in% m)) shiny::updateSelectInput(session, "mx", selected = d[1]) } else {
        shiny::updateSelectInput(session, "mx", selected = d[1])
        shiny::updateSelectInput(session, "my", selected = d[min(2L, length(d))])
        if (input$view == "3d") shiny::updateSelectInput(session, "mz", selected = d[min(3L, length(d))])
      }
    }) |> shiny::bindEvent(input$view, ignoreInit = TRUE)

    shown <- shiny::reactive({
      m <- index()$measure
      v <- switch(input$view, `2d` = c(input$mx, input$my), `3d` = c(input$mx, input$my, input$mz), input$mx)
      v <- unique(v[!is.null(v) & nzchar(v)])
      shiny::req(length(v) > 0, all(v %in% m))
      v
    })
    long <- shiny::reactive({
      if (input$source == "groups") {
        t <- data.table::copy(custom()$table)
        return(cbind(contrast_id = "custom", measure = "ribo", t[, .(id, gene, mean, lfc, se, shrunk, stat, pvalue, padj)], class = NA_character_))
      }
      if (input$source == "atlas") return(atlas()$results)
      need <- shown()
      # classes need the TE rows; hover of the RNA / Ribo view shows TE too
      if (all(c("rna", "ribo") %in% need) && "te" %in% index()$measure) need <- union(need, "te")
      study()$results(input$contrast, need)
    })
    wide <- shiny::reactive({
      l <- long()
      shiny::validate(shiny::need(nrow(l) > 0, "No genes pass the expression filter for this contrast."))
      w <- differential_wide(l, isTRUE(input$shrunk))
      c2 <- input$contrast2
      if (input$source == "study" && identical(input$view, "2d") && !is.null(c2) && nzchar(c2) && c2 != input$contrast) {
        idx2 <- study()$index; my <- input$my
        shiny::validate(shiny::need(my %in% idx2$measure[idx2$contrast_id == c2], sprintf("The other contrast has no %s.", differential_measure_labels()[[my]])))
        w2 <- differential_wide(study()$results(c2, my), isTRUE(input$shrunk))
        cols <- setdiff(names(w2), c("id", "gene", "class"))
        data.table::setnames(w2, cols, paste0(cols, ".2"))
        w <- merge(w[, setdiff(names(w), "class"), with = FALSE], w2[, c("id", paste0(cols, ".2")), with = FALSE], by = "id")
        w[, class := NA_character_]
      }
      w
    })

    gene_choices_sent <- NULL  # same gene set (e.g. another contrast of the study): the update would be a no-op, skip it
    shiny::observe({
      g <- sort(unique(wide()$gene))
      if (identical(g, gene_choices_sent)) return(invisible())
      gene_choices_sent <<- g
      shiny::updateSelectizeInput(session, "genes", choices = g, selected = intersect(shiny::isolate(input$genes), g), server = TRUE)
    }) |> shiny::bindEvent(index()$contrast_id[1], index()$study[1], input$source)

    clicked <- shiny::reactiveVal(character())
    shiny::observeEvent(plotly::event_data("plotly_click", source = ns("plot"), session = session), {
      id <- as.character(unlist(plotly::event_data("plotly_click", source = ns("plot"), session = session)$customdata))[1]
      if (!is.na(id)) clicked(if (id %in% clicked()) setdiff(clicked(), id) else c(clicked(), id))
    })
    shiny::observeEvent(list(input$study, input$source), clicked(character()), ignoreInit = TRUE)

    set_ids <- shiny::reactive({
      w <- wide(); g <- toupper(w$gene)
      if (is.null(input$gene_set) || !nzchar(input$gene_set)) return(NULL)
      if (input$gene_set == "custom") {
        want <- toupper(strsplit(trimws(input$gene_list %||% ""), "[ ,;\t\n]+")[[1]])
        return(w$id[g %in% want | toupper(w$id) %in% want])
      }
      w$id[differential_gene_sets()[[input$gene_set]](g)]
    })
    label_ids <- shiny::reactive({
      w <- wide(); v <- shown(); n <- as.integer(input$top_n %||% 0L)
      two <- identical(input$view, "2d") && !is.null(input$contrast2) && nzchar(input$contrast2) && input$contrast2 != input$contrast
      vy <- if (two) paste0(v[2], ".2") else v[min(2L, length(v))]
      top <- if (!is.finite(n) || n <= 0L) character() else if (length(v) == 1L) {
        p <- w[[paste0("pvalue_", v)]]; x <- w[[paste0("v_", v)]]
        differential_top_genes(w, if (any(is.finite(p))) -log10(p) else abs(x), x, n)
      } else {
        x <- w[[paste0("v_", v[1])]]; y <- w[[paste0("v_", vy)]]
        te <- if (!two && "padj_te" %in% names(w) && all(c("rna", "ribo") %in% v)) -log10(w$pvalue_te) else NULL
        if (!is.null(te) && any(is.finite(te))) differential_top_genes(w, te, w$lfc_te, n) else differential_top_genes(w, sqrt(x^2 + y^2), y, n)
      }
      unique(c(top, w$id[w$gene %in% input$genes], clicked()))
    })

    title <- shiny::reactive({
      i <- index()
      if (input$source == "groups") return(sprintf("%s (selection groups, Ribo-seq)", i$label[1]))
      if (input$source == "atlas") return(sprintf("%s: %s", i$study[1], i$label[1]))
      sprintf("%s: %s", sub("-[a-z_]+$", "", input$study), i$label[1])
    })
    # The plot is a pure function of these arguments: they are also its cache key (app cache, shared by sessions),
    # so a contrast / view seen before in any session is sent without rebuilding the widget (speed 2026-12-18)
    plot_call <- shiny::reactive({
      w <- wide(); v <- shown()
      set_name <- if (identical(input$gene_set, "custom")) "Pasted list" else input$gene_set
      switch(input$view,
        volcano = , ma = list(fun = "differential_plot_1d", args = list(w, v[1], input$view, 0.05, input$min_lfc %||% 0, isTRUE(input$shrunk), label_ids(), set_ids(), set_name,
                                              title(), is_phone, ns("plot"),
                                              test = if (input$source == "atlas") "" else differential_method_info(differential_index_method(index()))$test)),
        `2d` = {
          shiny::validate(shiny::need(length(v) == 2L || nzchar(input$contrast2 %||% ""), "Choose two different measures (or a second contrast)."))
          two <- "v_" %in% substr(names(w), 1, 2) && any(grepl("\\.2$", names(w)))
          my <- if (two) paste0(input$my, ".2") else v[2]
          tags <- if (two) { ch <- differential_contrast_choices(study()$index)
            c(sub(" \\|.*", "", names(ch)[ch == input$contrast]), sub(" \\|.*", "", names(ch)[ch == input$contrast2])) } else c("", "")
          list(fun = "differential_plot_2d", args = list(w, v[1], my, 0.05, isTRUE(input$shrunk), label_ids(), set_ids(), set_name, title(), tags,
                               classes = !two && all(c("rna", "ribo") %in% v), is_cellphone = is_phone, source = ns("plot")))
        },
        `3d` = {
          shiny::validate(shiny::need(length(v) == 3L, "The 3D view needs three different measures: this contrast has fewer."))
          list(fun = "differential_plot_3d", args = list(w, v[1], v[2], v[3], 0.05, isTRUE(input$shrunk), label_ids(), title(), is_phone, ns("plot")))
        })
    })
    output$plot <- rc_render_plotly({
      pc <- plot_call()
      plotly::event_register(do.call(pc$fun, pc$args), "plotly_click")
    }) |> shiny::bindCache("differential_plot_v1", differential_hash(plot_call()))

    output$status <- shiny::renderUI({
      i <- index()
      rows <- i[i$measure %in% union(shown(), if (all(c("rna", "ribo") %in% shown())) "te")]
      badge <- if (input$source == "groups") rc_product_badge(list(id = "differential_custom", source = "live", status = "custom", reason = "custom contrast of selection groups",
                                                                  built_at = NA, path = NA, seconds = NA_real_), prefix = paste0(if (isTRUE(custom()$tested)) minfo$short else "effect sizes only, no model", " · ")) else if (input$source == "atlas")
        rc_product_badge(list(id = "te_atlas_contrasts", source = "live", status = "private", reason = paste0("TE atlas release ", basename(normalizePath(te_atlas_dir)), " (private, not a stable product)"),
                              built_at = NA, path = NA, seconds = NA_real_)) else
        rc_product_badge(study()$index, prefix = paste0(differential_method_info(differential_index_method(i))$short, " · "))
      # a stored table that is not current is shown as it is; the banner above the plot (output$stored_state) carries
      # its build date, the changed inputs and the 'Update plot' button
      shiny::tagList(badge, shiny::tags$span(style = "margin-left:10px;"), differential_summary_tags(rows),
                     if (input$source == "groups" && isTRUE(custom()$confounded)) shiny::tags$div(class = "rc-diff-confounded", style = "color:#a8641a; font-size:12px;",
                       if (!isTRUE(custom()$tested)) "Across-study comparison: no study holds both groups, so group and study are fully confounded and libraries of one study are not independent replicates. Effect sizes only: no p-values, FDR or significance; use the ranking, do not claim regulation from this plot." else
                       "Across-study comparison: group and study are confounded and libraries of one study are not independent replicates. P-values and FDR are too small by an unknown factor: use the ranking, do not claim regulation from this plot."))
    })

    view_request <- shiny::reactiveVal(NULL)
    output$gene_card <- shiny::renderUI({
      ids <- clicked()
      if (!length(ids)) return(shiny::tags$small(style = "color:#8f8e88", "Click a gene to label it and to open it in Tracks or Heatmap."))
      w <- wide(); r <- w[match(utils::tail(ids, 1L), w$id)]
      if (is.na(r$id)) return(NULL)
      lab <- differential_measure_labels(short = TRUE)
      ms <- sub("^lfc_", "", grep("^lfc_[a-z_]+$", names(w), value = TRUE))
      shiny::div(class = "rc-diff-card",
        shiny::tags$b(r$gene), shiny::tags$span(style = "color:#8f8e88; margin:0 10px;", r$id),
        lapply(ms, function(m) shiny::tags$span(style = "margin-right:12px;", sprintf("%s %s (FDR %s)", lab[[m]], differential_fmt(r[[paste0("lfc_", m)]]),
                                                                                   differential_fmt_p(r[[paste0("padj_", m)]])))),
        if (!is.na(r$class)) shiny::tags$span(style = "margin-right:12px; font-weight:600;", r$class),
        shiny::actionButton(ns("open_browser"), "Open in Tracks", class = "btn-outline-secondary btn-sm"), shiny::actionButton(ns("open_mega"), "Open in Heatmap", class = "btn-outline-secondary btn-sm"),
        shiny::actionButton(ns("clear_labels"), "Clear labels", class = "btn-sm btn-link"))
    })
    jump <- function(target) {
      id <- utils::tail(clicked(), 1L)
      shiny::req(length(id) == 1L)
      w <- wide()
      view_request(tryCatch(rc_view_request("single_locus", subset(), locus = list(id = id, gene = w$gene[match(id, w$id)]), target = target,
                                            organism = BiocGenerics::organism(collection())),
                            error = function(e) NULL))
    }
    shiny::observeEvent(input$open_browser, jump("browser"))
    shiny::observeEvent(input$open_mega, jump("megabrowser"))
    shiny::observeEvent(input$clear_labels, clicked(character()))

    make_table <- function(full_precision = FALSE) {
      ms <- sub("^lfc_", "", grep("^lfc_", names(wide()), value = TRUE))
      differential_table(wide(), ms[order(match(sub("\\..*", "", ms), names(differential_measure_labels())))], full_precision)
    }
    table <- shiny::reactive(make_table())
    identified <- function(tab, display = FALSE) {
      differential_identifiers(tab, input$source, differential_gene_values(collection()), display)
    }
    output$table <- rc_render_table({
      tab <- identified(table(), TRUE)
      # the DataTables widget (rounding, column filters) is built once per table content, for all sessions
      rc_mem_cached("differential_table", differential_hash(list("rc_table_v1", tab)), function()
        rc_table(tab, selection = "single", filter = "top", page_length = 15L, digits = 2L), max_n = 20L)
    })
    shiny::observeEvent(input$table_rows_selected, {
      id <- table()$id[input$table_rows_selected]
      if (length(id) == 1L && !id %in% clicked()) clicked(c(clicked(), id))
    })
    stale <- shiny::reactive(if (identical(input$source, "study")) differential_stale_info(study()$index))
    file_stem <- shiny::reactive(gsub("[^A-Za-z0-9._-]+", "_", paste0("RC_differential_", if (input$source == "study") paste0(input$study, "_", input$contrast) else "subset_groups",
                                                                      if (!is.null(stale())) "_stale")))
    # QA 2026-12-14 03: the table export follows the table's search box and column filters (rows_all of DT); the
    # file name says which (filtered n of N, or all N); "All measures of this contrast" stays the full export
    table_export <- shiny::reactive(differential_table_export(table(), input$table_rows_all, input$table_search,
                                                              input$table_search_columns))
    output$download <- shiny::downloadHandler(filename = function() paste0(file_stem(), table_export()$suffix, ".csv"),
                                              content = function(file) data.table::fwrite(differential_stamp_stale(identified(table_export()$data), stale()), file))
    output$download_precise <- shiny::downloadHandler(
      filename = function() paste0(file_stem(), table_export()$suffix, "_full_precision.csv"),
      content = function(file) {
        exact <- differential_table_export(make_table(TRUE), input$table_rows_all, input$table_search,
                                           input$table_search_columns)
        differential_write_precise(differential_stamp_stale(identified(exact$data), stale()), file)
      })
    output$download_all <- shiny::downloadHandler(
      filename = function() paste0(file_stem(), "_all_measures.csv"),
      content = function(file) {
        l <- if (input$source == "study") study()$results(input$contrast, index()$measure) else long()
        data.table::fwrite(differential_stamp_stale(identified(l), stale()), file)
      })

    # Samples and model
    qc_all <- shiny::reactive({ shiny::req(input$source == "study"); study()$qc() })
    # QA 2026-12-14 11: the panels lead with the exact arms of the contrast; the whole study is a deliberate toggle
    arms <- shiny::reactive({ shiny::req(input$source == "study", input$contrast); differential_contrast_arms(qc_all(), input$contrast) })
    qc <- shiny::reactive(differential_qc_view(qc_all(), arms(), isTRUE(input$study_context)))
    output$arms <- shiny::renderUI({
      need_study()
      i <- index()
      differential_arms_ui(arms(), if (nrow(i)) i$label[1] else "")
    })
    need_study <- function() shiny::validate(shiny::need(input$source == "study", "Sanity plots are shown for study contrasts."))
    contrast_runs <- shiny::reactive(qc()$samples)
    output$pca <- rc_render_plotly({ need_study(); p <- differential_plot_pca(qc()$samples, qc()$pca_var); shiny::validate(shiny::need(!is.null(p), "Too few libraries for a PCA.")); p })
    output$libsizes <- rc_render_plotly({ need_study(); differential_plot_libsizes(qc()$samples) })
    disp_model <- shiny::reactive({ m <- shown()[1]; if (m %in% names(qc()$dispersion)) m else names(qc()$dispersion)[1] })
    output$disp_title <- shiny::renderText({
      d <- qc()$dispersion[[disp_model() %||% ""]]
      sprintf("%s of the %s model", if (identical(d$kind[1], "ql")) "Quasi-likelihood dispersion" else "Dispersion",
              differential_measure_labels(short = TRUE)[[disp_model() %||% "rna"]])
    })
    output$dispersion <- rc_render_plotly({
      need_study()
      p <- differential_plot_dispersion(qc()$dispersion[[disp_model() %||% ""]])
      shiny::validate(shiny::need(!is.null(p), if (!length(qc()$dispersion) && any(index()$tested)) "This backend stores no dispersion summary." else "No model was fitted (no replicated groups)."))
      p
    })
    output$cor <- rc_render_plotly({
      need_study(); shiny::req(input$cor_modality)
      p <- differential_plot_cor(qc()$cor[[input$cor_modality]], qc()$samples)
      shiny::validate(shiny::need(!is.null(p), "No correlation matrix (fewer than 3 or more than 80 libraries)."))
      p
    })
    output$samples <- rc_render_table({
      need_study()
      s <- data.table::as.data.table(qc()$samples)
      s[, `:=`(modality = differential_modalities()[modality], size_factor = signif(size_factor, 3), PC1 = NULL, PC2 = NULL)]
      rc_table(s, page_length = 10L, digits = NULL)
    })

    output$disp_note <- shiny::renderText({
      need_study()
      differential_dispersion_note(qc()$dispersion[[disp_model() %||% ""]], differential_index_method(index()))
    })

    differential_meta_server("meta", collection_dir = cdir, metadata = meta, is_cellphone = is_phone,
      active = shiny::reactive(active() && identical(input$results, "Across studies")))
    # Export menus (R/rc_export.R): figure + plotted table with provenance
    view_now <- shiny::reactive(tryCatch(rc_view_request("global", subset(), study = if (input$source == "study") input$study), error = function(e) NULL))
    sentence <- shiny::reactive({
      i <- index(); m <- differential_index_method(i); lab <- differential_measure_labels()
      tested <- any(i$tested[i$measure %in% shown()])
      paste0("Differential expression, ", title(), ": ", paste(lab[shown()], collapse = ", "), " as log2 fold change (comparison / reference", if (isTRUE(input$shrunk) && tested) ", ashr-shrunken for display" else "",
             "). Raw counts, size factors by median of ratios per assay; ",
             if (tested) paste0(differential_method_info(m)$model, ", ", differential_method_info(m)$test, ", ", differential_method_info(m)$fdr, "; design ", i$design[1], ".") else "no replicates: effect sizes only, no p-values.",
             if (input$source == "groups" && isTRUE(custom()$confounded)) (if (!isTRUE(custom()$tested)) " Across-study comparison: group and study fully confounded; effect sizes only." else " Across-study comparison: group and study are confounded; p-values are not reliable.") else "",
             if (!is.null(stale())) paste0(" Result status: ", stale()$text, ".") else "")
    })
    rc_export_server("export", plot_id = ns("plot"), data = shiny::reactive(differential_stamp_stale(table(), stale())),
                     provenance = shiny::reactive(rc_export_provenance(page = "Differential", sentence = sentence(), collection = collection(),
                       subset = if (input$source == "groups") subset() else NULL, metadata = meta(), request = view_now(),
                       normalisation = "median-of-ratios size factors per assay",
                       n_libraries = if (input$source == "groups") NULL else max(index()$n_cmp) + max(index()$n_ref),
                       n_studies = if (input$source == "groups") NULL else 1L, restricted = identical(input$source, "atlas"))),
                     filename = shiny::reactive(file_stem()))
    rc_export_server("export_qc", plot_id = ns("pca"), data = shiny::reactive({ need_study(); data.table::as.data.table(qc()$samples) }),
                     provenance = shiny::reactive(rc_export_provenance(page = "Differential: samples and model",
                       sentence = paste0("Libraries of study ", input$study, " used by the differential models: reads counted in the region, median-of-ratios size factor, PC1 / PC2 of log2 normalised counts (500 most variable genes)."),
                       collection = collection(), subset = NULL, metadata = meta(), request = view_now(), n_libraries = nrow(qc()$samples), n_studies = 1L)),
                     filename = shiny::reactive(paste0(file_stem(), "_samples")))

    # Last clicked gene for the shared gene state of the app (v2$gene): list(id, label, organism).
    # `id` is the value format of the app's gene boxes and of the context bar, "<symbol>-<gene id>"
    # (rc_context_gene_label(); same convention as the gene card), `tx` the tested transcript.
    gene_values <- shiny::reactive(differential_gene_values(collection()))
    gene_out <- shiny::reactive({
      id <- utils::tail(clicked(), 1L)
      if (!length(id)) return(NULL)
      w <- wide()
      symbol <- w$gene[match(id, w$id)]
      list(id = differential_gene_value(id, symbol, gene_values()), label = symbol, tx = id, organism = BiocGenerics::organism(collection()))
    })
    # Enrichment panel (public, go_enrichment_module.R): stored study contrasts only
    go <- go_enrichment_server("go", collection = collection,
                               study = shiny::reactive(if (identical(input$source, "study")) input$study else NULL),
                               contrast = shiny::reactive(input$contrast),
                               index = shiny::reactive(if (identical(input$source, "study")) study()$index else NULL),
                               results = shiny::reactive(if (identical(input$source, "study")) study()$results else NULL),
                               method = fdr_method)
    shiny::observeEvent(go$highlight(), {
      h <- go$highlight()
      shiny::updateSelectInput(session, "gene_set", selected = "custom")
      shiny::updateTextInput(session, "gene_list", value = paste(h$genes, collapse = ", "))
      shiny::showNotification(sprintf("Marked %d genes of '%s' (Plot options > Gene set overlay).", length(h$genes), h$term),
                              duration = 5, session = session)
    })
    list(view_request = shiny::reactive(view_request()), gene = gene_out)
  })
}

#' FDR modes of the Differential page
#'
#' Standard: the default backend (edgeR v4 quasi-likelihood). Conservative: limma-voom, which held
#' the nominal FDR in every simulated and real-split scenario of de_method_20261202 (incl. Ribo
#' dispersion 4x RNA, where edgeR QL reached 9.4\%) at 15-50\% less power.
#' @return named character, label -> backend
#' @keywords internal
differential_fdr_modes <- function() {
  stats::setNames(c(differential_default_method(), "limma"), c("Standard (edgeR QL)", "Conservative (limma-voom)"))
}

#' Value for a single server-side selectize update: the kept value, else the first choice, else ""
#'
#' Never NULL: a server-side update without a value and without choices makes Shiny's client read the first
#' option of an empty list ("Cannot read properties of undefined (reading 'value')" on the Differential page
#' when the selection's studies have no design contrasts).
#' @param sel current value (may be NULL)
#' @param choices character choices (may be named)
#' @return character(1)
#' @keywords internal
differential_selected_one <- function(sel, choices) {
  ch <- unname(as.character(unlist(choices)))
  if (isTRUE(length(sel) == 1L && sel %in% ch)) return(as.character(sel))
  if (length(ch)) ch[[1]] else ""
}

#' Content hash of plot arguments (cache key)
#'
#' Tables are hashed as their names and columns only: a data.table carries an external pointer
#' (.internal.selfref) whose address differs between two equal tables, so rlang::hash() of the table
#' itself is never equal across computations.
#' @param x list of arguments (data.tables, vectors, NULL)
#' @return character(1)
#' @keywords internal
differential_hash <- function(x) {
  plain <- function(v) {
    if (is.data.frame(v)) return(list("rc_table", names(v), lapply(unname(as.list(v)), as.vector)))
    if (is.list(v)) return(lapply(v, plain))
    v
  }
  rlang::hash(plain(x))
}
