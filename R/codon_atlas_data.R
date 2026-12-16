# Codon atlas (app v2 phase 3): data layer of the "Codon atlas" page.
#
# Source: the canonical codon dwell atlas (profiled-gene quasi-Poisson GLM, one fit per library, unique-mapper
# P-sites, genes with >= 100 CDS P-sites, codons 21..(n-10)). For each library the model gives, per ribosome site,
# a coefficient per sense codon: the natural-log P-site density at positions holding that codon in the site,
# relative to the gene's mean, i.e. a relative dwell time. Coefficients are sum-to-zero over the 61 sense codons
# per library and site, so a value is "relative to the average codon of the same library". Two fits per library:
# "EPA" (E, P and A site codons jointly; offsets -2, -1, 0 from the A site; gene-clustered sandwich SE) and
# "w10_5" (codons at -10..+5 from the A site jointly).
#
# The app reads a compact product (phase3/leadD/scripts/build_codon_atlas_product.R):
#   codon_atlas_epa_<org>.fst, codon_atlas_w10_5_<org>.fst, codon_atlas_libs_<org>.fst, codon_atlas_consensus.fst
# from <collection>/app_products/ or options(RiboCrypt.codon_atlas = <dir>); without it the old long product
# (codon_dwell.fst / RiboCrypt.dwell_store: Run, window, offset, codon, beta, se) is converted on the fly.
# Everything shown is log2 (beta / log(2)).

#' Sites of the E/P/A model: offset (codons from the A site) by site name
#' @keywords internal
codon_atlas_sites <- function() c(E = -2L, P = -1L, A = 0L)

#' Genetic code table in the classic 4 x 4 x 4 layout order (T, C, A, G)
#'
#' Codons are DNA (as in the atlas tables); `label` is the RNA spelling shown to users.
#' @param organism character or NULL; organisms of the CUG clade (Candida albicans) read CTG as Ser
#' @return data.table(codon, label, aa (three letters), aa1, stop, first, second, third)
#' @keywords internal
codon_atlas_code <- function(organism = NULL) {
  b <- c("T", "C", "A", "G")
  g <- data.table::CJ(first = b, second = b, third = b, sorted = FALSE)
  g[, codon := paste0(first, second, third)]
  aa1 <- strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", "")[[1]]
  g[, aa1 := aa1]
  if (isTRUE(grepl("candida[ _]albicans", organism %||% "", ignore.case = TRUE))) g[codon == "CTG", aa1 := "S"]
  three <- c(A = "Ala", R = "Arg", N = "Asn", D = "Asp", C = "Cys", Q = "Gln", E = "Glu", G = "Gly", H = "His",
             I = "Ile", L = "Leu", K = "Lys", M = "Met", F = "Phe", P = "Pro", S = "Ser", T = "Thr", W = "Trp",
             Y = "Tyr", V = "Val", `*` = "Stop")
  g[, aa := unname(three[aa1])]
  g[, stop := aa1 == "*"]
  g[, label := chartr("T", "U", codon)]
  data.table::setcolorder(g, c("codon", "label", "aa", "aa1", "stop"))
  g[]
}

#' Organism key of the product files ("Homo sapiens" -> "homo_sapiens")
#' @keywords internal
codon_atlas_org_key <- function(organism) gsub("[^a-z0-9]+", "_", tolower(trimws(as.character(organism))))

#' Display name of an organism key ("homo_sapiens" -> "Homo sapiens")
#' @keywords internal
codon_atlas_org_label <- function(key) {
  x <- gsub("_", " ", key)
  paste0(toupper(substr(x, 1, 1)), substring(x, 2))
}

#' Directory holding the codon atlas product of an organism, or NULL
#'
#' `<collection>/app_products/` first, then options(RiboCrypt.codon_atlas = <dir>).
#' @keywords internal
codon_atlas_dir <- function(organism, collection_dir = NULL, option = getOption("RiboCrypt.codon_atlas")) {
  f <- paste0("codon_atlas_libs_", codon_atlas_org_key(organism), ".fst")
  p <- rc_collection_product_path(collection_dir, f, option)
  if (is.null(p)) NULL else dirname(p)
}


#' Cached value by key (file path + mtime); keeps the last few tables
#' @keywords internal
codon_atlas_cached <- function(key, compute) rc_mem_cached("codon_atlas", key, compute, max_n = 8L)

#' Wide per-library table (Run, offset, <codon> columns) to a list of matrices by offset
#' @keywords internal
codon_atlas_wide_to_matrices <- function(w, runs, codons, prefix = "") {
  cols <- paste0(prefix, codons)
  offs <- sort(unique(w$offset))
  out <- lapply(offs, function(o) {
    x <- w[w$offset == o, , drop = FALSE]
    m <- as.matrix(x[match(runs, x$Run), cols, drop = FALSE])
    dimnames(m) <- list(runs, codons)
    m
  })
  names(out) <- as.character(offs)
  out
}

#' Read the codon atlas of one organism
#'
#' @param dir product directory (codon_atlas_dir())
#' @param organism character
#' @return list(organism, libs = data.table(Run, study, genes, cds_psites, heldout_EPA, median_se, register,
#'  inhibitor, fraction, elongation, quality), beta, se = lists of matrices [Run x 61 codons] named "E","P","A"
#'  (natural log), code, source = "product")
#' @keywords internal
codon_atlas_read <- function(dir, organism) {
  key <- codon_atlas_org_key(organism)
  f_libs <- file.path(dir, paste0("codon_atlas_libs_", key, ".fst"))
  f_epa <- file.path(dir, paste0("codon_atlas_epa_", key, ".fst"))
  stopifnot(file.exists(f_libs), file.exists(f_epa))
  codon_atlas_cached(paste(f_epa, file.mtime(f_epa)), function() {
    # read through the product contract when the files carry a contract manifest (products registered in
    # precompute_adopted.R: schema checked, provenance in attribute "rc_product"); plain read otherwise
    libs <- rc_product_read_dir("codon_atlas_libs", dir, key)
    w <- as.data.frame(rc_product_read_dir("codon_atlas_epa", dir, key))
    code <- codon_atlas_code(organism)
    codons <- code[stop == FALSE, codon]
    runs <- intersect(libs$Run, w$Run)
    libs <- libs[match(runs, Run)]
    sites <- codon_atlas_sites()
    beta <- codon_atlas_wide_to_matrices(w, runs, codons)[as.character(sites)]
    se <- codon_atlas_wide_to_matrices(w, runs, codons, "se_")[as.character(sites)]
    names(beta) <- names(se) <- names(sites)
    list(organism = organism, libs = libs, beta = beta, se = se, code = code, source = "product", dir = dir)
  })
}

#' Quality class of libraries when only the long coefficient table is available (fallback)
#'
#' Same rule order as the product: "fit" (non-finite or |beta| > 5), "register" (flag table), "low_depth"
#' (fewer than `min_genes` fitted genes, when known), "ok".
#' @param max_abs_beta numeric per library
#' @param register character per library: "ok", "bad" or "untested"
#' @param genes integer per library or NULL
#' @keywords internal
codon_atlas_quality <- function(max_abs_beta, register, genes = NULL, min_genes = 1000L, max_beta = 5) {
  q <- rep("ok", length(max_abs_beta))
  if (!is.null(genes)) q[!is.na(genes) & genes < min_genes] <- "low_depth"
  q[register %in% "bad"] <- "register"
  q[!is.finite(max_abs_beta) | max_abs_beta > max_beta] <- "fit"
  q
}

#' Register state per Run from the codon register flag table (unique mappers)
#' @param runs character
#' @param flags data.frame(Run, mapper, codon_register_bad, tested) or NULL
#' @return character: "ok", "bad", "untested"
#' @keywords internal
codon_atlas_register <- function(runs, flags = NULL) {
  out <- rep("untested", length(runs))
  if (is.null(flags) || !nrow(flags)) return(out)
  flags <- data.table::as.data.table(flags)
  if ("mapper" %in% names(flags)) flags <- flags[mapper == "unique"]
  i <- match(runs, flags$Run)
  tested <- if ("tested" %in% names(flags)) flags$tested[i] %in% TRUE else !is.na(i)
  bad <- flags$codon_register_bad[i]
  out[tested & bad %in% FALSE] <- "ok"
  out[tested & bad %in% TRUE] <- "bad"
  out
}

#' Build the atlas structure from a long coefficient table (fallback without the compact product)
#'
#' @param long data.frame(Run, window, offset, codon, beta, se), the atlas source or the old codon_dwell.fst
#' @param organism character
#' @param metadata data.frame with Run, BioProject and optionally INHIBITOR, FRACTION, or NULL
#' @param flags codon register flag table or NULL
#' @return as codon_atlas_read(), source = "long"
#' @keywords internal
codon_atlas_from_long <- function(long, organism, metadata = NULL, flags = NULL) {
  long <- data.table::as.data.table(long)
  if ("window" %in% names(long)) long <- long[window == "EPA"]
  code <- codon_atlas_code(organism)
  codons <- code[stop == FALSE, codon]
  runs <- unique(long$Run)
  sites <- codon_atlas_sites()
  mat <- function(var) {
    out <- lapply(sites, function(o) {
      x <- long[offset == o]
      m <- matrix(NA_real_, length(runs), length(codons), dimnames = list(runs, codons))
      m[cbind(match(x$Run, runs), match(x$codon, codons))] <- x[[var]]
      m
    })
    names(out) <- names(sites)
    out
  }
  beta <- mat("beta"); se <- mat("se")
  max_abs <- do.call(pmax, c(lapply(beta, function(m) apply(abs(m), 1, max)), list(na.rm = FALSE)))
  md <- if (!is.null(metadata)) metadata[match(runs, metadata$Run), , drop = FALSE]
  col <- function(n) if (!is.null(md) && n %in% names(md)) { v <- as.character(md[[n]]); v[is.na(v)] <- ""; v } else rep("", length(runs))
  study <- col("BioProject"); study[!nzchar(study)] <- "unknown"
  inhibitor <- col("INHIBITOR"); fraction <- col("FRACTION")
  register <- codon_atlas_register(runs, flags)
  libs <- data.table::data.table(
    Run = runs, study = study, genes = NA_integer_, cds_psites = NA_integer_, heldout_EPA = NA_real_,
    median_se = round(apply(se$A, 1, stats::median, na.rm = TRUE), 4), register = register,
    inhibitor = inhibitor, fraction = fraction,
    elongation = inhibitor %in% c("", "frozen", "chx") & !grepl("mito|disome|^di$|ssu|40S", fraction, ignore.case = TRUE),
    quality = codon_atlas_quality(max_abs, register))
  list(organism = organism, libs = libs, beta = beta, se = se, code = code, source = "long", dir = NULL)
}

#' Load the atlas of a collection's organism: compact product, else the long dwell store, else NULL
#'
#' @param organism character
#' @param collection_dir collection directory or NULL
#' @param collection_name character, for the named old option
#' @param metadata data.frame (fallback only)
#' @return atlas list or NULL
#' @keywords internal
codon_atlas_load <- function(organism, collection_dir = NULL, collection_name = NULL, metadata = NULL,
                             option = getOption("RiboCrypt.codon_atlas"),
                             long_option = getOption("RiboCrypt.dwell_store"),
                             flags_path = getOption("RiboCrypt.codon_register_flags")) {
  dir <- codon_atlas_dir(organism, collection_dir, option)
  if (!is.null(dir)) return(codon_atlas_read(dir, organism))
  p <- rc_collection_product_path(collection_dir, "codon_dwell.fst", long_option,
                                  collection_name %||% if (!is.null(collection_dir)) basename(collection_dir))
  if (is.null(p)) return(NULL)
  codon_atlas_cached(paste(p, file.mtime(p), "long"), function() {
    flags <- if (is.character(flags_path) && length(flags_path) == 1L && file.exists(flags_path)) fst::read_fst(flags_path)
    codon_atlas_from_long(fst::read_fst(p, as.data.table = TRUE), organism, metadata, flags)
  })
}

#' Cross-species consensus table of a product directory, or NULL
#' @return data.table(organism, window, offset, codon, beta, q25, q75, n_studies, n_libs)
#' @keywords internal
codon_atlas_consensus <- function(dir) {
  if (is.null(dir)) return(NULL)
  f <- file.path(dir, "codon_atlas_consensus.fst")
  if (!file.exists(f)) return(NULL)
  codon_atlas_cached(paste(f, file.mtime(f)), function() fst::read_fst(f, as.data.table = TRUE))
}

#' Wide-window (-10..+5) coefficients of an organism: list of matrices [Run x codon] by offset, or NULL
#' @keywords internal
codon_atlas_read_positions <- function(dir, organism) {
  if (is.null(dir)) return(NULL)
  f <- file.path(dir, paste0("codon_atlas_w10_5_", codon_atlas_org_key(organism), ".fst"))
  if (!file.exists(f)) return(NULL)
  codon_atlas_cached(paste(f, file.mtime(f)), function() {
    w <- fst::read_fst(f)
    codon_atlas_wide_to_matrices(w, unique(w$Run), codon_atlas_code()[stop == FALSE, codon])
  })
}

#' Libraries of the atlas with their subset group, and which of them are used
#'
#' Libraries with quality other than "ok" (register flag, failed fit, low depth) are never used in
#' summaries; `used` is FALSE for them and `why` says so. Non-elongation libraries (initiation
#' inhibitors, mito / disome / SSU fractions) are used only when `elongation_only` is FALSE.
#' @param atlas atlas list
#' @param subset rc_subset or NULL (all libraries, one group "All")
#' @param elongation_only logical
#' @return data.table(Run, group (factor), study, quality, elongation, used)
#' @keywords internal
codon_atlas_selection <- function(atlas, subset = NULL, elongation_only = TRUE) {
  g <- global_groups(subset, atlas$libs$Run)
  l <- atlas$libs[match(g$Run, Run)]
  out <- data.table::data.table(Run = g$Run, group = droplevels(g$group), study = l$study, quality = l$quality,
                                elongation = l$elongation)
  out[, used := quality == "ok" & (elongation | !elongation_only)]
  out[]
}

#' Counts behind a selection: what was used and what was left out, per reason
#' @return named integer: selected (subset libraries or NA), fitted, used, register, fit, low_depth, not_elongation, studies
#' @keywords internal
codon_atlas_selection_counts <- function(sel, n_subset = NA_integer_) {
  c(selected = n_subset, fitted = nrow(sel), used = sum(sel$used), register = sum(sel$quality == "register"),
    fit = sum(sel$quality == "fit"), low_depth = sum(sel$quality == "low_depth"),
    not_elongation = sum(sel$quality == "ok" & !sel$used), studies = data.table::uniqueN(sel$study[sel$used]))
}

#' Denominator chain of a selection: catalog -> with a dwell fit -> used (QA 2026-12-14 17)
#'
#' Extends codon_atlas_selection_counts() with the catalog step: the libraries of the subset, else of the collection
#' (the same Run list as the "libraries" line of the CSV header). Catalog libraries without a row in the atlas are
#' "no fit available" (not fitted or unknown), distinct from libraries with a fit that a QC filter excluded (register,
#' failed fit, low depth) and from usable libraries left out by the elongation toggle.
#' @param sel codon_atlas_selection()
#' @param catalog_runs character, Runs of the subset or the collection; NULL when unknown
#' @param n_subset integer, used as the catalog size when `catalog_runs` is NULL
#' @return named integer: codon_atlas_selection_counts() plus catalog, no_fit (catalog libraries without a fit),
#'   outside (fits of libraries not in the catalog), excluded_qc (register + fit + low_depth); NA when unknown
#' @keywords internal
codon_atlas_denominator_chain <- function(sel, catalog_runs = NULL, n_subset = NA_integer_) {
  n <- codon_atlas_selection_counts(sel, n_subset)
  qc <- unname(n[["register"]] + n[["fit"]] + n[["low_depth"]])
  if (length(catalog_runs)) {
    cat_runs <- unique(as.character(catalog_runs))
    chain <- c(catalog = length(cat_runs), no_fit = sum(!cat_runs %in% sel$Run), outside = sum(!sel$Run %in% cat_runs))
  } else {
    cat_n <- as.integer(n_subset)
    no_fit <- if (is.na(cat_n) || cat_n < nrow(sel)) NA_integer_ else cat_n - nrow(sel)
    chain <- c(catalog = cat_n, no_fit = no_fit, outside = NA_integer_)
  }
  c(n, chain, excluded_qc = qc)
}

#' Per-study medians of a library matrix
#' @param m numeric matrix [library x codon]
#' @param study character per row
#' @return matrix [study x codon]
#' @keywords internal
codon_atlas_study_medians <- function(m, study) {
  idx <- split(seq_len(nrow(m)), study)
  out <- t(vapply(idx, function(i) matrixStats::colMedians(m[i, , drop = FALSE], na.rm = TRUE), numeric(ncol(m))))
  dimnames(out) <- list(names(idx), colnames(m))
  out
}

#' Study-balanced summary of relative dwell per codon
#'
#' Libraries of one study share protocol and biology, so the study is the unit: the value of a codon is
#' the median over studies of the per-study median (log2); the spread is the quartiles over studies.
#' @param atlas atlas list
#' @param runs character, libraries to summarise (already filtered to the used ones)
#' @param site "A", "P" or "E"
#' @return data.table(codon, label, aa, aa1, value, q25, q75, lo, hi (5 and 95 \%), n_studies, n_libs), log2;
#'  attribute "study" = matrix [study x codon] of study medians (log2)
#' @keywords internal
codon_atlas_summary <- function(atlas, runs, site = "A") {
  site <- match.arg(site, names(codon_atlas_sites()))
  i <- match(runs, atlas$libs$Run); i <- i[!is.na(i)]
  code <- atlas$code[stop == FALSE]
  if (!length(i)) {
    return(data.table::data.table(code[, .(codon, label, aa, aa1)], value = NA_real_, q25 = NA_real_, q75 = NA_real_,
                                  lo = NA_real_, hi = NA_real_, n_studies = 0L, n_libs = 0L))
  }
  m <- atlas$beta[[site]][i, code$codon, drop = FALSE] / log(2)
  sm <- codon_atlas_study_medians(m, atlas$libs$study[i])
  q <- matrixStats::colQuantiles(sm, probs = c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE, drop = FALSE)
  out <- data.table::data.table(code[, .(codon, label, aa, aa1)], value = q[, 3], q25 = q[, 2], q75 = q[, 4],
                                lo = q[, 1], hi = q[, 5], n_studies = nrow(sm), n_libs = length(i))
  attr(out, "study") <- sm
  out
}

#' Compare relative codon dwell between two groups with the study as the unit where possible
#'
#' The design is chosen from the data and returned (attribute "design"):
#' * "paired": at least `min_units` studies hold both groups. Unit = study; per study the difference of the
#'   group means; one-sample t interval over studies.
#' * "within": one or two studies hold both groups. Libraries of those studies are the replicates, the
#'   study is a fixed effect (linear model group + study); the result describes these studies only.
#' * "between": no study holds both groups but each group has at least `min_units` studies. Unit = study
#'   mean; Welch interval. Study and group are confounded: protocol differences are not removed.
#' * "descriptive": too few independent units; the difference of study-balanced means, no interval, no flag.
#' P values are BH-adjusted over all codons and sites tested together. Coefficients are relative within a
#' library (sum to zero over codons), so a difference is a change of a codon relative to the others.
#' @param atlas atlas list
#' @param tab data.table(Run, group, study) of used libraries
#' @param ref,cmp group names (difference = cmp - ref)
#' @param sites character, sites to test
#' @param min_units integer, studies needed for a study-level interval
#' @return data.table(site, codon, label, aa, difference, lo, hi, se, p_value, fdr, flag, n_ref, n_cmp), log2
#' @keywords internal
codon_atlas_compare <- function(atlas, tab, ref, cmp, sites = names(codon_atlas_sites()), min_units = 3L,
                                level = 0.95, alpha = 0.05) {
  tab <- data.table::as.data.table(tab)[group %in% c(ref, cmp)]
  tab <- tab[Run %in% atlas$libs$Run]
  is_cmp <- tab$group == cmp
  n_ref <- sum(!is_cmp); n_cmp <- sum(is_cmp)
  if (!n_ref || !n_cmp) stop("Both groups need libraries with usable codon dwell estimates")
  code <- atlas$code[stop == FALSE]
  by_study <- table(tab$study, factor(is_cmp, c(FALSE, TRUE)))
  shared <- rownames(by_study)[by_study[, 1] > 0 & by_study[, 2] > 0]
  only_ref <- sum(by_study[, 1] > 0); only_cmp <- sum(by_study[, 2] > 0)
  design <- if (length(shared) >= min_units) "paired" else if (length(shared) >= 1L) "within" else
    if (only_ref >= min_units && only_cmp >= min_units) "between" else "descriptive"
  idx <- match(tab$Run, atlas$libs$Run)
  group_study_means <- function(m, rows) {
    s <- tab$study[rows]
    t(vapply(split(rows, s), function(r) colMeans(m[r, , drop = FALSE], na.rm = TRUE), numeric(ncol(m))))
  }
  res <- lapply(sites, function(site) {
    m <- atlas$beta[[site]][idx, code$codon, drop = FALSE] / log(2)
    est <- se <- df <- rep(NA_real_, ncol(m))
    if (design == "paired") {
      keep <- tab$study %in% shared
      a <- group_study_means(m, which(keep & !is_cmp)); b <- group_study_means(m, which(keep & is_cmp))
      d <- b[shared, , drop = FALSE] - a[shared, , drop = FALSE]
      est <- colMeans(d); se <- matrixStats::colSds(d) / sqrt(nrow(d)); df <- rep(nrow(d) - 1, ncol(m))
    } else if (design == "within") {
      keep <- which(tab$study %in% shared)
      x <- as.numeric(is_cmp[keep]); s <- tab$study[keep]; y <- m[keep, , drop = FALSE]
      xc <- x - stats::ave(x, s)
      yc <- y - apply(y, 2, function(v) stats::ave(v, s))
      sxx <- sum(xc^2)
      est <- as.numeric(crossprod(xc, yc)) / sxx
      rdf <- length(keep) - length(shared) - 1L
      if (rdf >= 2L) {
        resid <- yc - outer(xc, est)
        se <- sqrt(colSums(resid^2) / rdf / sxx); df <- rep(rdf, ncol(m))
      }
    } else {
      a <- group_study_means(m, which(!is_cmp)); b <- group_study_means(m, which(is_cmp))
      est <- colMeans(b) - colMeans(a)
      if (design == "between") {
        va <- matrixStats::colVars(a) / nrow(a); vb <- matrixStats::colVars(b) / nrow(b)
        se <- sqrt(va + vb)
        df <- (va + vb)^2 / (va^2 / (nrow(a) - 1) + vb^2 / (nrow(b) - 1))
      }
    }
    data.table::data.table(site = site, code[, .(codon, label, aa)], difference = est, se = se, df = df)
  })
  res <- data.table::rbindlist(res)
  res[, site := factor(site, levels = sites)]
  tq <- stats::qt(1 - (1 - level) / 2, res$df)
  res[, `:=`(lo = difference - tq * se, hi = difference + tq * se,
             p_value = 2 * stats::pt(-abs(difference / se), df))]
  res[, fdr := stats::p.adjust(p_value, "BH")]
  res[, flag := !is.na(fdr) & fdr < alpha]
  res[, `:=`(n_ref = n_ref, n_cmp = n_cmp)]
  res[, df := NULL]
  if (design == "within" && all(is.na(res$se))) design <- "descriptive"
  attr(res, "design") <- design
  attr(res, "units") <- c(shared_studies = length(shared), studies_ref = only_ref, studies_cmp = only_cmp,
                          libraries_ref = n_ref, libraries_cmp = n_cmp)
  res[]
}

#' One sentence saying what the unit of replication of a comparison was
#' @param res result of codon_atlas_compare
#' @keywords internal
codon_atlas_design_text <- function(res) {
  u <- attr(res, "units"); d <- attr(res, "design")
  n_flag <- sum(res$flag)
  tail <- if (d == "descriptive") "" else
    sprintf(" %d of %d codon-site tests pass FDR 5%% (Benjamini-Hochberg over all of them).", n_flag, sum(!is.na(res$fdr)))
  head <- switch(d,
    paired = sprintf("Paired by study: %d studies hold both groups; the study is the unit (mean within-study difference, 95%% t interval over studies).", u[["shared_studies"]]),
    within = sprintf("Within %d %s holding both groups: libraries are the replicates (%d vs %d), study as fixed effect. The interval describes %s only.",
                     u[["shared_studies"]], if (u[["shared_studies"]] == 1L) "study" else "studies", u[["libraries_ref"]], u[["libraries_cmp"]],
                     if (u[["shared_studies"]] == 1L) "this study" else "these studies"),
    between = sprintf("No study holds both groups: study means compared (%d vs %d studies, Welch interval). Group and study are confounded, so protocol differences are included.",
                      u[["studies_ref"]], u[["studies_cmp"]]),
    descriptive = sprintf("Too few independent studies for an interval (%d vs %d studies, none shared): difference of study-balanced means only, no test.",
                          u[["studies_ref"]], u[["studies_cmp"]]))
  paste0(head, tail)
}

#' Codon-by-codon agreement between organisms (consensus tables)
#'
#' @param cons consensus table (codon_atlas_consensus())
#' @param organism organism key of the reference
#' @param site "A", "P" or "E"
#' @param min_studies organisms with fewer studies are returned but marked `few = TRUE`
#' @return data.table(organism, label, r (Pearson), rho (Spearman), n_studies, n_libs, few) over the 61 sense
#'  codons, sorted by r; the reference organism is excluded
#' @keywords internal
codon_atlas_species_cor <- function(cons, organism, site = "A", min_studies = 3L) {
  o <- codon_atlas_sites()[[site]]
  keep <- cons$window == "EPA" & cons$offset == o
  x <- cons[keep]
  w <- data.table::dcast(x, codon ~ organism, value.var = "beta")
  if (!organism %in% names(w)) return(NULL)
  others <- setdiff(names(w), c("codon", organism))
  n <- unique(x[, .(organism, n_studies, n_libs)])
  out <- data.table::rbindlist(lapply(others, function(s) {
    ok <- is.finite(w[[organism]]) & is.finite(w[[s]])
    data.table::data.table(organism = s, r = stats::cor(w[[organism]][ok], w[[s]][ok]),
                           rho = stats::cor(w[[organism]][ok], w[[s]][ok], method = "spearman"))
  }))
  out <- merge(out, n, by = "organism")
  out[, `:=`(label = codon_atlas_org_label(organism), few = n_studies < min_studies)]
  out[order(-r)]
}

#' One library against the collection
#'
#' @param atlas atlas list
#' @param run character(1)
#' @param site site name
#' @param reference_runs libraries forming the reference distribution (used libraries)
#' @return data.table(codon, label, aa, value, lo, hi (value -+ 1.96 SE), q05, q25, median, q75, q95 of the
#'  reference libraries), log2; attributes "r" (Pearson r of the library with the reference median) and
#'  "r_quantile" (share of reference libraries with a lower r)
#' @keywords internal
codon_atlas_library <- function(atlas, run, site = "A", reference_runs = atlas$libs[quality == "ok" & elongation == TRUE, Run]) {
  i <- match(run, atlas$libs$Run)
  if (is.na(i)) return(NULL)
  code <- atlas$code[stop == FALSE]
  b <- atlas$beta[[site]][, code$codon, drop = FALSE] / log(2)
  s <- atlas$se[[site]][i, code$codon] / log(2)
  ref <- b[match(setdiff(reference_runs, run), atlas$libs$Run), , drop = FALSE]
  q <- matrixStats::colQuantiles(ref, probs = c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE, drop = FALSE)
  out <- data.table::data.table(code[, .(codon, label, aa)], value = b[i, ], lo = b[i, ] - 1.96 * s, hi = b[i, ] + 1.96 * s,
                                q05 = q[, 1], q25 = q[, 2], median = q[, 3], q75 = q[, 4], q95 = q[, 5])
  r_all <- if (nrow(ref) > 1L) as.numeric(stats::cor(t(ref), q[, 3])) else NA_real_
  r <- stats::cor(b[i, ], q[, 3])
  attr(out, "r") <- r
  attr(out, "r_quantile") <- if (all(is.na(r_all))) NA_real_ else mean(r_all < r, na.rm = TRUE)
  out
}

#' Matrix for the libraries x codons heatmap, rows clustered
#'
#' Up to `max_rows` libraries are shown one per row; larger selections are reduced to one row per study
#' and group (median), which is stated in attribute "rows". Rows are ordered by average-linkage
#' hierarchical clustering on 1 - Pearson correlation of the codon profiles, inside each group.
#' @param atlas atlas list
#' @param sel selection table (used libraries only are taken)
#' @param site site name
#' @return list(z = matrix [row x codon] log2, rows = data.table(id, group, study, n), unit = "library" | "study")
#' @keywords internal
codon_atlas_heatmap_matrix <- function(atlas, sel, site = "A", max_rows = 300L) {
  sel <- sel[used == TRUE]
  if (!nrow(sel)) return(NULL)
  code <- codon_atlas_column_order(atlas$code)
  m <- atlas$beta[[site]][match(sel$Run, atlas$libs$Run), code$codon, drop = FALSE] / log(2)
  unit <- "library"
  rows <- data.table::data.table(id = sel$Run, group = sel$group, study = sel$study, n = 1L)
  if (nrow(m) > max_rows) {
    unit <- "study"
    key <- paste(sel$group, sel$study, sep = "\r")
    idx <- split(seq_len(nrow(m)), factor(key, unique(key)))
    m <- t(vapply(idx, function(i) matrixStats::colMedians(m[i, , drop = FALSE], na.rm = TRUE), numeric(ncol(m))))
    first <- vapply(idx, `[`, integer(1), 1L)
    rows <- data.table::data.table(id = sel$study[first], group = sel$group[first], study = sel$study[first],
                                   n = lengths(idx))
    colnames(m) <- code$codon
  }
  ord <- unlist(lapply(split(seq_len(nrow(m)), rows$group, drop = TRUE), function(i) {
    if (length(i) < 3L) return(i)
    d <- stats::as.dist(1 - stats::cor(t(m[i, , drop = FALSE]), use = "pairwise.complete.obs"))
    d[!is.finite(d)] <- 1
    i[stats::hclust(d, "average")$order]
  }), use.names = FALSE)
  rownames(m) <- rows$id
  list(z = m[ord, , drop = FALSE], rows = rows[ord], unit = unit, code = code)
}

#' Sense codons ordered by amino acid (property groups), for axes
#' @keywords internal
codon_atlas_column_order <- function(code = codon_atlas_code()) {
  aa_order <- c("Gly", "Ala", "Val", "Leu", "Ile", "Met", "Phe", "Trp", "Pro", "Ser", "Thr", "Cys", "Tyr",
                "Asn", "Gln", "Asp", "Glu", "Lys", "Arg", "His")
  x <- code[stop == FALSE]
  x[order(match(aa, aa_order), codon)]
}

#' Position profile: study-balanced median per codon and position (-10..+5 codons from the A site)
#' @param pos list of matrices by offset (codon_atlas_read_positions())
#' @param runs character, used libraries
#' @param study character per run
#' @return matrix [codon x offset] log2, or NULL
#' @keywords internal
codon_atlas_position_matrix <- function(pos, runs, study) {
  if (is.null(pos)) return(NULL)
  i <- match(runs, rownames(pos[[1]])); ok <- !is.na(i)
  if (!any(ok)) return(NULL)
  z <- vapply(pos, function(m) {
    sm <- codon_atlas_study_medians(m[i[ok], , drop = FALSE], study[ok])
    matrixStats::colMedians(sm, na.rm = TRUE)
  }, numeric(ncol(pos[[1]])))
  dimnames(z) <- list(colnames(pos[[1]]), names(pos))
  z / log(2)
}

#' Position profile of an organism from the consensus table (fallback without per-library positions)
#' @keywords internal
codon_atlas_position_consensus <- function(cons, organism) {
  keep <- cons$organism == organism & cons$window == "w10_5"
  x <- cons[keep]
  if (!nrow(x)) return(NULL)
  w <- data.table::dcast(x, codon ~ offset, value.var = "beta")
  z <- as.matrix(w[, -1]); rownames(z) <- w$codon
  z[, order(as.integer(colnames(z))), drop = FALSE] / log(2)
}
