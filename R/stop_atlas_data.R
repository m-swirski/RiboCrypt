# Stop codons and readthrough (app v2 phase 3, tab "stop_atlas"): data layer, and the helpers shared with the
# start codon page (prefix site_atlas_).
#
# Product "stop_atlas" (inst/scripts/build_site_atlas.R, version 1; one pass over the stored P-site coverage of
# every library, all mappers, one transcript per gene):
#   stop_atlas_<org>.fst          Run x class (stop codon x +4 nucleotide, "TGA_C"): P-sites per frame in the CDS
#                                 flank (codons -50..-11: cds_f0..2), in the readthrough window (rt_f0..2) and the
#                                 window's expectation at CDS density (exp_f0..2), summed over the genes of the
#                                 class (raw: depth filters), and the same after scaling every gene with at least
#                                 40 flank P-sites to 1 P-site per flank codon (ncds_*, nrt_*, nexp_*, nt profile
#                                 pm60..p59 with 0 = first nt of the stop codon; n_g, n_g_rt = genes scaled):
#                                 the estimates use the gene-normalised sums, so every gene counts once
#   stop_atlas_classes_<org>.fst  class, stop, n4, n_genes, n_genes_rt, rt_codons
#   stop_atlas_genes_<org>.fst    gene x study pooled counts of the readthrough window (quality-filtered elongation
#                                 libraries), stop_atlas_gene_info_<org>.fst, stop_atlas_gene_studies_<org>.fst
# Readthrough window of a gene: codons +2 .. the codon before the next in-frame stop, at most +11, inside the
# annotated 3' UTR; genes with fewer than 3 such codons have none.
# Location: <collection>/app_products/, else options(RiboCrypt.site_atlas = <staging root>) holding
# <collection name>/app_products/ (or the files), else options(RiboCrypt.product_root). Without the product the
# page falls back to the stored stop-codon metaprofile table (all stop codons pooled, no context split).

#' Content version of the site atlas products this code reads
#' @keywords internal
site_atlas_version <- function() 2L


#' Cached value by key; keeps the last few
#' @keywords internal
site_atlas_cached <- function(key, compute) rc_mem_cached("site_atlas", key, compute, max_n = 6L)

#' Read an fst file with a few threads
#'
#' fst uses every core by default; on a busy many-core server that is much slower than a few threads
#' (62 MB table: 9.9 s with 48 threads at load 70, 0.7 s with 2).
#' @param path file
#' @param threads threads for this read
#' @return data.table
#' @keywords internal
site_atlas_read_fst <- function(path, threads = 2L) {
  old <- fst::threads_fst()
  on.exit(fst::threads_fst(old), add = TRUE)
  fst::threads_fst(threads)
  fst::read_fst(path, as.data.table = TRUE)
}

#' Directory holding a site atlas product of a collection, or NULL
#'
#' A product counts only with its manifest (`.<id>.manifest.rds`) at the version this code reads.
#' @param id "stop_atlas" or "tis_atlas"
#' @param organism character
#' @param collection_dir collection directory or NULL
#' @param collection_name collection name (staging sub-directory)
#' @param roots staging roots, searched in order
#' @return list(dir, manifest) or NULL
#' @keywords internal
site_atlas_dir <- function(id, organism, collection_dir = NULL,
                           collection_name = if (!is.null(collection_dir)) basename(collection_dir),
                           roots = c(getOption("RiboCrypt.site_atlas"), getOption("RiboCrypt.product_root"))) {
  file <- sprintf("%s_%s.fst", id, codon_atlas_org_key(organism))
  dirs <- c(if (!is.null(collection_dir) && !is.na(collection_dir)) rc_app_products_dir(collection_dir),
            unlist(lapply(path.expand(as.character(roots)), function(r) c(
              if (!is.null(collection_name)) file.path(r, collection_name, "app_products"), r))))
  for (d in dirs) {
    m <- file.path(d, sprintf(".%s.manifest.rds", id))
    if (!file.exists(file.path(d, file)) || !file.exists(m)) next
    man <- tryCatch(readRDS(m), error = function(e) NULL)
    if (is.list(man) && identical(as.integer(man$version), site_atlas_version())) return(list(dir = d, manifest = man))
  }
  NULL
}

#' Wide product table (Run, class, value columns) to matrices [Run x class]
#' @keywords internal
site_atlas_matrices <- function(tab, runs, classes, columns) {
  i <- cbind(match(tab$Run, runs), match(tab$class, classes))
  ok <- !is.na(i[, 1]) & !is.na(i[, 2])
  stats::setNames(lapply(columns, function(col) {
    m <- matrix(0, length(runs), length(classes), dimnames = list(runs, classes))
    m[i[ok, , drop = FALSE]] <- tab[[col]][ok]
    m
  }), columns)
}

#' Names of the profile columns of the products ("pm3" = position -3)
#' @keywords internal
site_atlas_position_columns <- function(positions) paste0("p", ifelse(positions < 0, "m", ""), abs(positions))

#' Sum matrices [Run x class] over sets of classes
#' @param m matrix [Run x class]
#' @param sets named list of class names
#' @return matrix [Run x set]
#' @keywords internal
site_atlas_pool <- function(m, sets) {
  out <- vapply(sets, function(s) rowSums(m[, intersect(s, colnames(m)), drop = FALSE]), numeric(nrow(m)))
  matrix(out, nrow = nrow(m), dimnames = list(rownames(m), names(sets)))
}

#' Study-balanced summary of a library matrix: per-study median, then median and quantiles over studies
#'
#' Libraries of one study share protocol and biology, so the study is the independent unit.
#' @param m numeric matrix [library x class]
#' @param study character per row
#' @return data.table(class, value, q25, q75, lo, hi (5 and 95 \%), n_studies, n_libs); attribute "study" = matrix
#'  [study x class] of study medians
#' @keywords internal
site_atlas_summary <- function(m, study) {
  cls <- colnames(m)
  if (!nrow(m)) return(data.table::data.table(class = cls, value = NA_real_, q25 = NA_real_, q75 = NA_real_, lo = NA_real_,
                                              hi = NA_real_, n_studies = 0L, n_libs = 0L))
  study <- as.character(study); study[is.na(study)] <- "unknown"
  m[!is.finite(m)] <- NA
  idx <- split(seq_len(nrow(m)), study)
  sm <- matrix(unlist(lapply(idx, function(i) matrixStats::colMedians(m[i, , drop = FALSE], na.rm = TRUE)), use.names = FALSE),
               nrow = length(idx), byrow = TRUE, dimnames = list(names(idx), cls))
  sm[!is.finite(sm)] <- NA
  q <- matrixStats::colQuantiles(sm, probs = c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE, drop = FALSE)
  out <- data.table::data.table(class = cls, value = q[, 3], q25 = q[, 2], q75 = q[, 4], lo = q[, 1], hi = q[, 5],
                                n_studies = as.integer(colSums(!is.na(sm))), n_libs = as.integer(colSums(!is.na(m))))
  attr(out, "study") <- sm
  out
}

#' Paired comparison of two classes with the study as the unit
#'
#' @param sm matrix [study x class] of study medians (log2 values or percentages)
#' @param a,b class names; difference = a - b
#' @return list(n = studies with both, median = median difference, n_higher = studies where a > b, q25, q75)
#' @keywords internal
site_atlas_contrast <- function(sm, a, b) {
  if (is.null(sm) || !all(c(a, b) %in% colnames(sm))) return(list(n = 0L, median = NA_real_, n_higher = 0L, q25 = NA_real_, q75 = NA_real_))
  d <- sm[, a] - sm[, b]
  d <- d[is.finite(d)]
  if (!length(d)) return(list(n = 0L, median = NA_real_, n_higher = 0L, q25 = NA_real_, q75 = NA_real_))
  list(n = length(d), median = stats::median(d), n_higher = sum(d > 0),
       q25 = unname(stats::quantile(d, 0.25)), q75 = unname(stats::quantile(d, 0.75)))
}

#' The 12 stop contexts in display order, with labels ("UGA C")
#' @keywords internal
stop_atlas_classes <- function() {
  g <- data.table::CJ(stop = c("TAA", "TAG", "TGA"), n4 = c("A", "C", "G", "T"), sorted = FALSE)
  g[, class := paste0(stop, "_", n4)]
  g[, stop_label := chartr("T", "U", stop)]
  g[, n4_label := chartr("T", "U", n4)]
  g[, label := paste0(stop_label, " ", n4_label)]
  g[]
}

#' Class sets: the 12 contexts, the three stop codons, the four +4 nucleotides and all stops
#' @keywords internal
stop_atlas_sets <- function(classes = stop_atlas_classes()$class) {
  if (!all(grepl("_", classes))) return(list(all = classes))   # metaprofile fallback: one pooled class
  stop <- sub("_.*", "", classes); n4 <- sub(".*_", "", classes)
  c(stats::setNames(as.list(classes), classes), split(classes, stop), split(classes, paste0("N_", n4)), list(all = classes))
}

#' Read the stop atlas of a collection
#'
#' @param collection_dir collection directory or NULL
#' @param organism character
#' @param collection_name collection name
#' @return list(source = "product", organism, runs, classes (data.table), cds, rt, exp (lists f0, f1, f2 of
#'  gene-normalised matrices [Run x class]), n_g, n_g_rt (genes behind them), raw (flank, exp, exp_excess: raw
#'  P-sites for the depth filters), prof (array [Run x class x position], gene-normalised), positions, manifest,
#'  dir); NULL without product
#' @keywords internal
stop_atlas_read <- function(collection_dir, organism, collection_name = if (!is.null(collection_dir)) basename(collection_dir),
                           roots = c(getOption("RiboCrypt.site_atlas"), getOption("RiboCrypt.product_root"))) {
  at <- site_atlas_dir("stop_atlas", organism, collection_dir, collection_name, roots)
  if (is.null(at)) return(NULL)
  key <- codon_atlas_org_key(organism)
  f <- file.path(at$dir, sprintf("stop_atlas_%s.fst", key))
  site_atlas_cached(paste("stop", f, file.mtime(f)), function() {
    tab <- site_atlas_read_fst(f)
    cls <- site_atlas_read_fst(file.path(at$dir, sprintf("stop_atlas_classes_%s.fst", key)))
    order <- stop_atlas_classes()
    cls <- merge(order, cls[, .(class, n_genes, n_genes_rt, rt_codons)], by = "class", sort = FALSE)
    runs <- unique(tab$Run)
    positions <- -60:59
    pcols <- site_atlas_position_columns(positions)
    m <- site_atlas_matrices(tab, runs, cls$class, c(paste0("ncds_f", 0:2), paste0("nrt_f", 0:2), paste0("nexp_f", 0:2),
                                                     paste0("cds_f", 0:2), paste0("exp_f", 0:2), "n_g", "n_g_rt"))
    raw_f0 <- m[[10]]
    raw <- list(flank = m[[10]] + m[[11]] + m[[12]], exp_excess = m[[13]] - (m[[14]] + m[[15]]) / 2,
                exp = m[[13]] + m[[14]] + m[[15]])
    i <- cbind(match(tab$Run, runs), match(tab$class, cls$class))
    ok <- !is.na(i[, 2])
    prof <- array(0, c(length(runs), nrow(cls), length(positions)), dimnames = list(runs, cls$class, positions))
    pm <- as.matrix(tab[, ..pcols])
    for (k in seq_along(positions)) prof[cbind(i[ok, , drop = FALSE], k)] <- pm[ok, k]
    list(source = "product", organism = organism, runs = runs, classes = cls,
         cds = unname(m[1:3]), rt = unname(m[4:6]), exp = unname(m[7:9]), n_g = m$n_g, n_g_rt = m$n_g_rt, raw = raw, raw_f0 = raw_f0,
         prof = prof, positions = positions,
         manifest = at$manifest, dir = at$dir)
  })
}

#' Fallback atlas from the stored stop-codon metaprofile table (all stop codons pooled)
#'
#' Used when the product is missing: one class "all" (no codon / context split), the same flank (codons -50..-11)
#' and a fixed trailer window (codons +2..+11, not cut at the next in-frame stop, so leakage is a lower-quality
#' estimate and the gene table is not available).
#' @param collection_dir collection directory
#' @param organism character
#' @return atlas list with source = "metaprofile", or NULL
#' @keywords internal
stop_atlas_from_metaprofile <- function(collection_dir, organism) {
  if (is.null(collection_dir)) return(NULL)
  files <- metalocus_motif_files(file.path(collection_dir, "meta_collection_tables"))
  if (!"TTS" %in% names(files) || is.na(files[["TTS"]])) return(NULL)
  f <- files[["TTS"]]
  site_atlas_cached(paste("stop_tts", f, file.mtime(f)), function() {
    runs <- fst::metadata_fst(f)$columnNames
    # metaprofile coordinates: 0 = first nt of the stop codon (see metalocus_peak_positions())
    m <- metalocus_read(f, runs, c(-150L, 59L), "TTS")
    pos <- as.integer(colnames(m))
    fr <- pos %% 3L
    part <- function(sel) lapply(0:2, function(k) matrix(rowSums(m[, sel & fr == k, drop = FALSE]), ncol = 1L,
                                                         dimnames = list(runs, "all")))
    cds <- part(pos <= -31L)
    rt <- part(pos >= 6L & pos <= 35L)
    expd <- lapply(cds, function(x) x * 10 / 40)
    keep <- pos >= -60L
    prof <- array(m[, keep], c(length(runs), 1L, sum(keep)), dimnames = list(runs, "all", pos[keep]))
    cls <- data.table::data.table(class = "all", stop = "all", n4 = "N", stop_label = "All stops", n4_label = "N",
                                  label = "All stop codons", n_genes = NA_integer_, n_genes_rt = NA_integer_, rt_codons = NA_integer_)
    # pooled counts, not gene-normalised: "genes" = flank codon mean, so the same formulas give the pooled ratio
    flank <- cds[[1]] + cds[[2]] + cds[[3]]
    raw <- list(flank = flank, exp_excess = expd[[1]] - (expd[[2]] + expd[[3]]) / 2, exp = flank * 10 / 40)
    list(source = "metaprofile", organism = organism, runs = runs, classes = cls, cds = cds, rt = rt, exp = expd,
         n_g = flank / 40, n_g_rt = flank / 40, raw = raw, prof = prof, positions = pos[keep], manifest = NULL, dir = dirname(f))
  })
}

#' Stop atlas of a collection: the product, else the metaprofile fallback, else NULL
#' @keywords internal
stop_atlas_load <- function(collection_dir, organism, collection_name = if (!is.null(collection_dir)) basename(collection_dir)) {
  stop_atlas_read(collection_dir, organism, collection_name) %||%
    tryCatch(stop_atlas_from_metaprofile(collection_dir, organism), error = function(e) NULL)
}

#' One-line statement of the estimators (shown on the page)
#' @keywords internal
stop_atlas_estimator_text <- function() {
  paste("Pause = P-sites on the last sense codon (stop codon in the A site) divided by the gene's mean P-sites per codon in codons",
        "-50 to -11, averaged over the genes of a context (log2).",
        "Footprints after the stop = P-sites in the 3' UTR between the stop and the next in-frame stop (codons +2 to +11 at most),",
        "as a percentage of the CDS level. In-frame leakage = the same for the in-frame excess only (frame 0 minus the mean of",
        "frames 1 and 2), the part that reads the 3' UTR in the CDS frame.",
        "Values are medians over studies.")
}

#' Per-library pause and leakage values for class sets
#'
#' Every gene with at least 40 P-sites in its CDS flank is scaled to 1 P-site per flank codon before summing, so a
#' set's pause is the mean over its genes of (P-sites on the last sense codon / the gene's flank codon mean), and
#' the leakage is the gene-averaged in-frame excess of the readthrough windows over that of the flanks.
#' @param atlas stop atlas
#' @param sets named list of class names (default: contexts, stops, +4 nucleotides, all)
#' @param min_genes minimal genes of a set in a library (else NA)
#' @param min_expected minimal expected in-frame excess (raw P-sites) of the readthrough windows at CDS density
#' @param pause_positions nt positions of the pause (P-site on the last sense codon)
#' @return list of matrices [Run x set]: pause (log2), pause_rel (log2, relative to all stops of the library),
#'  leak (\%), trailer (\% of CDS density, any frame), genes (per set), and `depth` (raw flank P-sites per library)
#' @keywords internal
stop_atlas_values <- function(atlas, sets = stop_atlas_sets(atlas$classes$class), min_genes = 30, min_expected = 50,
                              pause_positions = -3:-1) {
  sets <- sets[vapply(sets, function(s) any(s %in% atlas$classes$class), logical(1))]
  pool <- function(m) site_atlas_pool(m, sets)
  rt <- lapply(atlas$rt, pool); ex <- lapply(atlas$exp, pool)
  n_g <- pool(atlas$n_g); n_rt <- pool(atlas$n_g_rt)
  raw_flank <- pool(atlas$raw$flank)
  at <- atlas$prof[, , as.character(pause_positions), drop = FALSE]
  peak <- pool(matrix(rowSums(at, dims = 2L), nrow = dim(at)[1], dimnames = dimnames(at)[1:2]))
  half <- 0.5 * 40 * n_g / pmax(raw_flank, 1)          # half a raw P-site in normalised units
  pause <- log2((peak + half) / (n_g + half))
  pause[n_g < min_genes] <- NA
  all_set <- if ("all" %in% colnames(pause)) "all" else colnames(pause)[1]
  pause_rel <- pause - pause[, all_set]
  excess <- function(x) x[[1]] - (x[[2]] + x[[3]]) / 2
  den <- excess(ex)
  ok <- n_rt >= min_genes & pool(atlas$raw$exp_excess) >= min_expected & den > 0
  leak <- 100 * excess(rt) / den
  leak[!is.finite(leak) | !ok] <- NA
  ex_tot <- ex[[1]] + ex[[2]] + ex[[3]]
  trailer <- 100 * (rt[[1]] + rt[[2]] + rt[[3]]) / ex_tot
  trailer[!is.finite(trailer) | n_rt < min_genes | pool(atlas$raw$exp) < min_expected] <- NA
  list(pause = pause, pause_rel = pause_rel, leak = leak, trailer = trailer, genes = n_g, depth = raw_flank[, all_set])
}

#' Measures of the page: label, unit, axis title
#' @keywords internal
stop_atlas_measures <- function() {
  list(pause_rel = list(label = "Pause, relative", axis = "log2 pause relative to all stop codons of the library", diverging = TRUE, digits = 2),
       pause = list(label = "Pause, absolute", axis = "log2 P-sites on the last sense codon / CDS codon mean", diverging = FALSE, digits = 2),
       leak = list(label = "In-frame leakage", axis = "In-frame 3' UTR leakage (% of CDS)", diverging = FALSE, digits = 2),
       trailer = list(label = "3' UTR footprints", axis = "3' UTR P-sites after the stop (% of CDS density, any frame)", diverging = FALSE, digits = 1))
}

#' Libraries of a site atlas with their selection group and whether they are used
#'
#' Exclusions in code: the shared quality filter (rc_quality_preset(): register flag, frame, low depth), libraries
#' with fewer than `min_depth` P-sites in the atlas windows, and, with `protocol`, libraries of other inhibitor
#' classes or fractions (mito, disome, 40S).
#' @param runs character, libraries of the atlas
#' @param depth numeric per run: P-sites in the atlas reference windows
#' @param quality rc_quality_preset() result for the selection
#' @param metadata data.frame(Run, INHIBITOR, FRACTION) or NULL
#' @param protocol "elongation" (no drug, flash frozen, cycloheximide), "initiation" (initiation inhibitors),
#'  "all" (no protocol filter)
#' @param min_depth numeric
#' @return data.table(Run, group, study, inhibitor (class), why, used)
#' @keywords internal
site_atlas_selection <- function(runs, depth, quality, metadata = NULL, protocol = c("elongation", "initiation", "all"),
                                 min_depth = 5000) {
  protocol <- match.arg(protocol)
  q <- quality$table[Run %in% runs]
  inh <- frac <- rep("", nrow(q))
  if (!is.null(metadata) && "Run" %in% names(metadata)) {
    i <- match(q$Run, metadata$Run)
    if ("INHIBITOR" %in% names(metadata)) inh <- as.character(metadata$INHIBITOR[i])
    if ("FRACTION" %in% names(metadata)) frac <- as.character(metadata$FRACTION[i])
  }
  cls <- as.character(rc_inhibitor_class(inh))
  special <- grepl("mito|disome|^di$|ssu|40S", ifelse(is.na(frac), "", frac), ignore.case = TRUE)
  why <- q$why
  d <- depth[match(q$Run, runs)]
  why[why == "ok" & (is.na(d) | d < min_depth)] <- "low_depth"
  if (protocol == "elongation") why[why == "ok" & (!cls %in% c("none", "chx") | special)] <- "protocol"
  if (protocol == "initiation") why[why == "ok" & (cls != "initiation" | special)] <- "protocol"
  data.table::data.table(Run = q$Run, group = q$group, study = q$study, inhibitor = cls, why = why, used = why == "ok")
}

#' Counts of a site atlas selection for the chips
#' @param sel site_atlas_selection()
#' @param n_selected libraries in the selection (before matching the atlas)
#' @keywords internal
site_atlas_selection_counts <- function(sel, n_selected = nrow(sel)) {
  c(selected = n_selected, kept = sum(sel$used), studies = data.table::uniqueN(sel$study[sel$used]),
    register = sum(sel$why == "register"), frame = sum(sel$why == "frame"), low_depth = sum(sel$why == "low_depth"),
    grade = sum(sel$why == "grade"), protocol = sum(sel$why == "protocol"), unmeasured = 0L,
    missing = max(n_selected - nrow(sel), 0L))
}

#' Scope of a stop codon page tab: does the selection apply to what is shown and exported?
#'
#' Contexts / Ranked / Profile are computed on the usable libraries of the selection; Species and Genes are
#' collection-wide and never use it. The badge text, the export header line and the file name tag all come from here,
#' so the visible panel and the download cannot disagree (QA 2026-12-20).
#' @param view tab value: contexts, ranked, profile, species or genes
#' @param n_selected,n_used libraries of the selection and how many are usable (selection tabs)
#' @param organism character or NULL, species name for the collection label
#' @return list(kind = "selection" | "collection", badge, export, tag)
#' @keywords internal
stop_atlas_view_scope <- function(view, n_selected = NA_integer_, n_used = NA_integer_, organism = NULL) {
  view <- view %||% "contexts"
  tab <- c(contexts = "Contexts", ranked = "Ranked", profile = "Profile", species = "Species", genes = "Genes")[[view]] %||% view
  if (view %in% c("species", "genes")) {
    common <- c("Homo sapiens" = "human", "Mus musculus" = "mouse")
    org <- if (length(organism) && !is.na(organism[1]) && nzchar(organism[1])) unname(common[organism[1]]) else NA_character_
    if (length(organism) && is.na(org) && !is.na(organism[1]) && nzchar(organism[1])) org <- organism[1]
    what <- if (view == "genes") paste0("whole ", if (!is.na(org)) paste0(org, " "), "collection") else "all organisms with a stop codon atlas"
    return(list(kind = "collection", badge = sprintf("%s: %s (selection not applied)", tab, what),
                export = "collection-wide, selection not applied", tag = "collection-wide"))
  }
  frac <- if (is.na(n_selected) || is.na(n_used)) "selected libraries" else sprintf("%d/%d selected libraries usable", n_used, n_selected)
  list(kind = "selection", badge = sprintf("%s: %s", tab, frac),
       export = sprintf("selection, %s", if (is.na(n_selected) || is.na(n_used)) "libraries used after the filters" else
                          sprintf("%d of %d selected libraries usable", n_used, n_selected)), tag = "selection")
}

#' Reasons a selected library is not used by the stop codon page, in words
#' @keywords internal
stop_atlas_exclusion_reasons <- function() {
  c(register = "P-site register flag", frame = "frame 0 is not the best frame", low_depth = "low depth (fewer than 5,000 P-sites in the stop windows or quality filter)",
    grade = "quality grade filter", protocol = "not elongating ribosomes (drug, mito, disome or 40S)",
    missing = "not in the stop codon atlas of this collection")
}

#' QC exclusion table of the stop / readthrough summaries: one row per selected library that is not used
#' @param sel site_atlas_selection()
#' @param selected_runs character, Runs of the selection (to find libraries absent from the atlas) or NULL
#' @return data.table(Run, study, group, reason, reason_text), plus attributes n_selected, n_eligible
#' @keywords internal
stop_atlas_exclusions <- function(sel, selected_runs = NULL) {
  sel <- data.table::as.data.table(sel)
  rs <- stop_atlas_exclusion_reasons()
  out <- sel[used == FALSE, .(Run = as.character(Run), study = as.character(study), group = as.character(group), reason = as.character(why))]
  if (!is.null(selected_runs)) {
    gone <- setdiff(unique(as.character(selected_runs)), as.character(sel$Run))
    if (length(gone)) out <- rbind(out, data.table::data.table(Run = gone, study = NA_character_, group = NA_character_, reason = "missing"))
  }
  out[, reason_text := unname(rs[reason])]
  out[is.na(reason_text), reason_text := reason]
  n_sel <- if (is.null(selected_runs)) nrow(sel) else length(unique(as.character(selected_runs)))
  data.table::setattr(out, "n_selected", n_sel)
  data.table::setattr(out, "n_eligible", sum(sel$used))
  out[]
}

#' One-line reconciliation of a QC exclusion table: selected = excluded per reason + eligible
#' @param x stop_atlas_exclusions()
#' @keywords internal
stop_atlas_exclusion_summary <- function(x) {
  n_sel <- attr(x, "n_selected") %||% nrow(x); n_ok <- attr(x, "n_eligible") %||% 0L
  per <- if (nrow(x)) paste(sprintf("%s %d", unname(stop_atlas_exclusion_reasons()[names(table(x$reason))]), as.integer(table(x$reason))), collapse = "; ") else "none"
  sprintf("%d selected, %d excluded (%s), %d eligible", n_sel, nrow(x), per, n_ok)
}

#' Summary table of one measure for the classes of the page
#' @param values stop_atlas_values()
#' @param measure name of a matrix in `values`
#' @param sel data.table(Run, study) of the used libraries
#' @param classes class / set names (columns)
#' @return site_atlas_summary() table
#' @keywords internal
stop_atlas_summary <- function(values, measure, sel, classes = colnames(values[[measure]])) {
  m <- values[[measure]]
  i <- match(sel$Run, rownames(m)); ok <- !is.na(i)
  site_atlas_summary(m[i[ok], intersect(classes, colnames(m)), drop = FALSE], sel$study[ok])
}

#' Study-median nt profile around the stop codon, per class set
#'
#' Gene-normalised profile of each library (mean over genes; 1 = the genes' CDS level per nt).
#' @param atlas stop atlas
#' @param sel data.table(Run, study) of the used libraries
#' @param sets named list of class names (e.g. the three stop codons)
#' @param min_genes minimal genes of a library and set
#' @return data.table(set, position, value, q25, q75, n_studies)
#' @keywords internal
stop_atlas_profile <- function(atlas, sel, sets, min_genes = 50) {
  i <- match(sel$Run, atlas$runs); ok <- !is.na(i)
  i <- i[ok]; study <- sel$study[ok]
  data.table::rbindlist(lapply(names(sets), function(s) {
    cls <- intersect(sets[[s]], atlas$classes$class)
    p <- apply(atlas$prof[i, cls, , drop = FALSE], c(1, 3), sum)
    n <- rowSums(atlas$n_g[i, cls, drop = FALSE])
    p <- 3 * p / n
    p[n < min_genes, ] <- NA
    colnames(p) <- atlas$positions
    x <- site_atlas_summary(p, study)
    data.table::data.table(set = s, position = atlas$positions, value = x$value, q25 = x$q25, q75 = x$q75, n_studies = x$n_studies)
  }))
}

#' Readthrough candidates per gene, the study as the unit
#'
#' From the gene x study table of the product (pooled quality-filtered elongation libraries of each study).
#' Per study and gene: n = P-sites in the readthrough window, in-frame share = frame-0 P-sites / n, leakage =
#' in-frame excess of the window / (window codons / 40 x gene CDS-flank P-sites x CDS frame excess of the study).
#' Studies with too little periodicity (CDS frame excess below 0.1) are not used. A study is "tested" for a gene when the expected in-frame excess at 100 \% readthrough is at least `min_expected`
#' P-sites; it "supports" readthrough when it is tested, has at least `min_reads` P-sites in the window, an
#' in-frame share of at least `min_inframe` (one third = no periodicity) and leakage of at least `min_leak` \%.
#' Candidates: supported by at least `min_studies` studies and by at least `min_share` of the tested studies.
#' @param atlas stop atlas (source "product")
#' @param min_expected,min_reads,min_inframe,min_leak,min_studies,min_share thresholds (see above)
#' @return data.table(gene, tx_name, gene_id, stop, n4, rt_codons, next_stop_codon, studies_tested,
#'  studies_supporting, support_share, leak_median, leak_q25, leak_q75, inframe_share (pooled over tested studies),
#'  window_psites, candidate), strongest support first; NULL without the gene table
#' @keywords internal
stop_atlas_gene_table <- function(atlas, min_expected = 30, min_reads = 10, min_inframe = 0.5, min_leak = 2,
                                  min_studies = 3L, min_share = 0.25) {
  if (!identical(atlas$source, "product")) return(NULL)
  key <- codon_atlas_org_key(atlas$organism)
  f <- file.path(atlas$dir, sprintf(c("stop_atlas_genes_%s.fst", "stop_atlas_gene_info_%s.fst", "stop_atlas_gene_runs_%s.fst"), key))
  if (!all(file.exists(f))) return(NULL)
  site_atlas_cached(paste("stop_genes", f[1], file.mtime(f[1]), min_expected, min_reads, min_inframe, min_leak, min_studies, min_share), function() {
    g <- site_atlas_read_fst(f[1])
    info <- site_atlas_read_fst(f[2])
    excess <- stop_atlas_study_excess(atlas)   # CDS frame excess of each study, from its pooled libraries
    g[, e := excess[study]]
    g <- g[is.finite(e) & e >= 0.1]
    g[, ncod := info$rt_codons[match(gi, info$gi)]]
    g[, expected := ncod / 40 * cds * e]
    g[, n := rt_f0 + rt_f12]
    g[, leak := 100 * (rt_f0 - rt_f12 / 2) / expected]
    g <- g[expected >= min_expected]
    g[, support := n >= min_reads & rt_f0 / pmax(n, 1) >= min_inframe & leak >= min_leak]
    out <- g[, .(studies_tested = .N, studies_supporting = sum(support), leak_median = stats::median(leak),
                 leak_q25 = stats::quantile(leak, 0.25, names = FALSE), leak_q75 = stats::quantile(leak, 0.75, names = FALSE),
                 inframe_share = sum(rt_f0) / max(sum(n), 1), window_psites = sum(n)), by = gi]
    out <- merge(info[, .(gi, tx_name, gene_id, symbol, stop, n4, rt_codons, next_stop_codon)], out, by = "gi")
    out[, gene := ifelse(is.na(symbol) | !nzchar(symbol), gene_id, symbol)]
    out[, support_share := studies_supporting / studies_tested]
    out[, candidate := studies_supporting >= min_studies & support_share >= min_share]
    data.table::setorder(out, -candidate, -studies_supporting, -leak_median)
    out[, c("gi", "symbol") := NULL]
    data.table::setcolorder(out, c("gene", "tx_name", "gene_id", "stop", "n4"))
    out[]
  })
}

#' CDS frame excess per study: (frame 0 - mean of frames 1, 2) / all, over the CDS flanks of the libraries pooled
#' into the gene table (stop_atlas_gene_runs_<org>.fst: Run, study)
#' @param atlas stop atlas (source "product")
#' @return named numeric by study (empty without the Run -> study table)
#' @keywords internal
stop_atlas_study_excess <- function(atlas) {
  runs_file <- file.path(atlas$dir, sprintf("stop_atlas_gene_runs_%s.fst", codon_atlas_org_key(atlas$organism)))
  if (!file.exists(runs_file)) return(stats::setNames(numeric(), character()))
  map <- site_atlas_read_fst(runs_file)
  map <- map[Run %in% atlas$runs]
  i <- match(map$Run, atlas$runs)
  f0 <- rowSums(atlas$raw_f0); tot <- rowSums(atlas$raw$flank)
  agg <- data.table::data.table(study = map$study, f0 = f0[i], tot = tot[i])[, .(e = (1.5 * sum(f0) - 0.5 * sum(tot)) / sum(tot)), by = study]
  stats::setNames(agg$e, agg$study)
}

#' File of the cross-species consensus of the site atlases, or NULL
#' @keywords internal
site_atlas_consensus_file <- function(roots = c(getOption("RiboCrypt.site_atlas"), getOption("RiboCrypt.product_root"))) {
  for (r in path.expand(as.character(roots))) {
    f <- file.path(r, "site_atlas_consensus.fst")
    if (file.exists(f)) return(f)
  }
  NULL
}

#' Cross-species consensus: collection-wide study medians per organism, class and measure
#'
#' Built by site_atlas_consensus_build() from the per-collection products (elongation libraries passing the
#' standard quality filter).
#' @param kind "stop" or "tis"
#' @return data.table(kind, organism, collection, measure, class, value, q25, q75, n_studies, n_libs) or NULL
#' @keywords internal
site_atlas_consensus <- function(kind = c("stop", "tis"), file = site_atlas_consensus_file()) {
  kind <- match.arg(kind)
  if (is.null(file)) return(NULL)
  x <- site_atlas_cached(paste("consensus", file, file.mtime(file)), function() site_atlas_read_fst(file))
  x[x$kind == kind]
}

#' Build the cross-species consensus table from staged or published site atlas products
#'
#' @param root staging root holding `<collection>/app_products/`
#' @param metadata data.frame(Run, INHIBITOR, FRACTION, BioProject)
#' @param quality function(collection name) returning rc_quality_table() of the collection, or NULL (then the
#'  register / frame / depth rule is skipped for it and the study comes from `metadata$BioProject`)
#' @param out file to write (default `<root>/site_atlas_consensus.fst`); NULL = do not write
#' @return the table, invisibly
#' @keywords internal
site_atlas_consensus_build <- function(root, metadata, quality = NULL, out = file.path(root, "site_atlas_consensus.fst")) {
  metadata <- data.table::as.data.table(metadata)
  dirs <- list.dirs(root, recursive = FALSE)
  dirs <- dirs[file.exists(file.path(dirs, "app_products", ".stop_atlas.manifest.rds"))]
  one <- function(d) {
    man <- readRDS(file.path(d, "app_products", ".stop_atlas.manifest.rds"))
    org <- man$organism; coll <- basename(d)
    qc_of <- function(runs) {
      q <- if (!is.null(quality)) tryCatch(quality(coll), error = function(e) NULL)
      if (is.null(q)) q <- data.table::data.table(Run = runs, study = as.character(metadata$BioProject[match(runs, metadata$Run)]),
                                                  grade = NA_character_, register_bad = NA, best_frame_top = NA_integer_, psites = NA_real_,
                                                  INHIBITOR = as.character(metadata$INHIBITOR[match(runs, metadata$Run)]))
      q[is.na(study) | !nzchar(study), study := "unknown"]
      q
    }
    res <- list()
    a <- stop_atlas_read(NULL, org, coll, roots = root)
    if (!is.null(a)) {
      v <- stop_atlas_values(a)
      sel <- site_atlas_selection(a$runs, v$depth, rc_quality_preset(NULL, qc_of(a$runs)), metadata, "elongation")[used == TRUE]
      for (m in c("pause_rel", "pause", "leak", "trailer")) res[[paste("stop", m)]] <-
        data.table::data.table(kind = "stop", measure = m, stop_atlas_summary(v, m, sel))
    }
    t <- tis_atlas_read(NULL, org, coll, roots = root)
    if (!is.null(t)) {
      v <- tis_atlas_values(t)
      q <- rc_quality_preset(NULL, qc_of(t$runs))
      for (p in c("elongation", "initiation")) {
        sel <- site_atlas_selection(t$runs, v$depth, q, metadata, p, min_depth = tis_atlas_min_depth())[used == TRUE]
        m <- v$peak[match(sel$Run, rownames(v$peak)), , drop = FALSE]
        res[[paste("tis", p)]] <- data.table::data.table(kind = "tis", measure = paste0("peak_", p), site_atlas_summary(m, sel$study))
      }
    }
    if (!length(res)) return(NULL)
    data.table::data.table(organism = codon_atlas_org_key(org), collection = coll, data.table::rbindlist(res, fill = TRUE))
  }
  tab <- data.table::rbindlist(lapply(dirs, one), fill = TRUE)
  tab <- tab[n_studies > 0 & is.finite(value)]
  data.table::setcolorder(tab, c("kind", "organism", "collection", "measure", "class"))
  if (!is.null(out)) {
    tmp <- paste0(out, ".tmp"); fst::write_fst(tab, tmp); stopifnot(file.rename(tmp, out))
  }
  invisible(tab)
}
