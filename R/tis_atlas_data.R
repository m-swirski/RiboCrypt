# Start codons (app v2 phase 3, tab "tis_atlas"): data layer.
#
# Product "tis_atlas" (inst/scripts/build_site_atlas.R, version 1): per library and site class the P-site profile
# nt -18..+17 around the first nt of the codon, summed over the sites of the class (all mappers; one transcript
# per gene; annotated 5' leaders only):
#   tis_atlas_<org>.fst          Run, class, n_used, raw_0, raw_bg, pm18..p17 (profile after scaling every leader
#                                with at least 20 P-sites to a mean of 1 P-site per nt, so every leader counts
#                                once; raw_0 / raw_bg = raw P-sites at the codon and at the four background nts)
#   tis_atlas_classes_<org>.fst  class, region ("CDS start" / "5' leader"), codon (ATG, a near-cognate, "other"),
#                                kozak (CDS start: strong = -3 purine and +4 G, medium = one of them, weak = none;
#                                leader: R = -3 purine, Y = -3 pyrimidine), n_sites (scored), n_all (in the genome)
# Leader sites: every AUG, every near-cognate codon (one nt from AUG) and the remaining codons ("other", the
# control) at least 18 nt from the cap and from the CDS start; non-AUG codons within 2 nt of an AUG are dropped;
# at most 20,000 sites per class (seeded sample). A leader site is a sequence occurrence, not a called start.
# The peak of a class in a library = leader-normalised P-sites exactly on the first nt of the codon / their mean at
# -15, -12, -9 and -6 nt (same frame, upstream), summed over the sites: 1 = no start-codon peak. Without the product the
# page falls back to the stored start-codon metaprofile table (annotated CDS starts only).

#' Near-cognate start codons (one nucleotide from AUG), DNA spelling, display order
#' @keywords internal
tis_atlas_near_cognates <- function() c("CTG", "GTG", "TTG", "ACG", "AGG", "AAG", "ATC", "ATT", "ATA")

#' Class sets of the start codon page
#'
#' @param classes data.table(class, region, codon, kozak)
#' @return named list: every class, "leader_<codon>" (both -3 classes), "CDS_ATG" (all Kozak classes)
#' @keywords internal
tis_atlas_sets <- function(classes) {
  sets <- stats::setNames(as.list(classes$class), classes$class)
  lead <- classes[region == "5' leader"]
  pooled <- split(lead$class, paste0("leader_", lead$codon))
  cds <- classes[region == "CDS start"]$class
  c(sets, pooled, if (length(cds)) list(CDS_ATG = cds))
}

#' Read the start codon atlas of a collection
#' @param collection_dir collection directory or NULL
#' @param organism character
#' @param collection_name collection name
#' @return list(source = "product", organism, runs, classes, prof (array [Run x class x position]), positions,
#'  manifest, dir) or NULL
#' @keywords internal
tis_atlas_read <- function(collection_dir, organism, collection_name = if (!is.null(collection_dir)) basename(collection_dir),
                           roots = c(getOption("RiboCrypt.site_atlas"), getOption("RiboCrypt.product_root"))) {
  at <- site_atlas_dir("tis_atlas", organism, collection_dir, collection_name, roots)
  if (is.null(at)) return(NULL)
  key <- codon_atlas_org_key(organism)
  f <- file.path(at$dir, sprintf("tis_atlas_%s.fst", key))
  site_atlas_cached(paste("tis", f, file.mtime(f)), function() {
    tab <- site_atlas_read_fst(f)
    cls <- site_atlas_read_fst(file.path(at$dir, sprintf("tis_atlas_classes_%s.fst", key)))
    runs <- unique(tab$Run)
    positions <- -18:17
    pcols <- site_atlas_position_columns(positions)
    i <- cbind(match(tab$Run, runs), match(tab$class, cls$class)); ok <- !is.na(i[, 2])
    prof <- array(0, c(length(runs), nrow(cls), length(positions)), dimnames = list(runs, cls$class, positions))
    pm <- as.matrix(tab[, ..pcols])
    for (k in seq_along(positions)) prof[cbind(i[ok, , drop = FALSE], k)] <- pm[ok, k]
    raw <- site_atlas_matrices(tab, runs, cls$class, c("raw_0", "raw_bg", "n_used"))
    list(source = "product", organism = organism, runs = runs, classes = cls, prof = prof, raw_bg = raw$raw_bg, positions = positions,
         manifest = at$manifest, dir = at$dir)
  })
}

#' Fallback from the stored start-codon metaprofile table: annotated CDS starts only, one class
#' @keywords internal
tis_atlas_from_metaprofile <- function(collection_dir, organism) {
  if (is.null(collection_dir)) return(NULL)
  files <- metalocus_motif_files(file.path(collection_dir, "meta_collection_tables"))
  if (!"TIS" %in% names(files) || is.na(files[["TIS"]])) return(NULL)
  f <- files[["TIS"]]
  site_atlas_cached(paste("tis_meta", f, file.mtime(f)), function() {
    runs <- fst::metadata_fst(f)$columnNames
    m <- metalocus_read(f, runs, c(-18L, 17L), "TIS")
    pos <- as.integer(colnames(m))
    prof <- array(m, c(length(runs), 1L, length(pos)), dimnames = list(runs, "CDS_ATG", pos))
    cls <- data.table::data.table(class = "CDS_ATG", region = "CDS start", codon = "ATG", kozak = "all", n_sites = NA_integer_, n_all = NA_integer_)
    raw_bg <- matrix(rowSums(m[, as.character(c(-15L, -12L, -9L, -6L)), drop = FALSE]), ncol = 1L, dimnames = list(runs, "CDS_ATG"))
    list(source = "metaprofile", organism = organism, runs = runs, classes = cls, prof = prof, raw_bg = raw_bg, positions = pos,
         manifest = NULL, dir = dirname(f))
  })
}

#' Start codon atlas of a collection: product, else metaprofile fallback, else NULL
#' @keywords internal
tis_atlas_load <- function(collection_dir, organism, collection_name = if (!is.null(collection_dir)) basename(collection_dir)) {
  tis_atlas_read(collection_dir, organism, collection_name) %||%
    tryCatch(tis_atlas_from_metaprofile(collection_dir, organism), error = function(e) NULL)
}

#' One-line statement of the estimator (shown on the page)
#' @keywords internal
tis_atlas_estimator_text <- function() {
  paste("Peak = P-sites exactly on the first nucleotide of the codon divided by the mean P-sites 15, 12, 9 and 6 nt upstream",
        "(same frame), each leader scaled to its own mean and summed over the sites of a class (log2; 0 = no peak). Leader sites are all occurrences of the codon in",
        "annotated 5' leaders, not called start sites: most are not used, so the peak is an average over used and unused sites.",
        "Values are medians over studies.")
}

#' Per-library start peaks for class sets
#'
#' @param atlas start codon atlas
#' @param sets named list of class names (tis_atlas_sets())
#' @param min_background minimal P-sites summed over the four background positions of a set (else NA)
#' @param background background positions (nt)
#' @return list(peak = matrix [Run x set] (log2 fold over background), background = matrix (P-sites, sum of the
#'  background positions), depth = numeric per Run (background P-sites over all leader classes, or all classes))
#' @keywords internal
tis_atlas_values <- function(atlas, sets = tis_atlas_sets(atlas$classes), min_background = 40,
                             background = c(-15L, -12L, -9L, -6L)) {
  slice <- function(pos) {
    x <- atlas$prof[, , as.character(pos), drop = FALSE]
    matrix(rowSums(x, dims = 2L), nrow = dim(x)[1], dimnames = dimnames(x)[1:2])
  }
  at0 <- site_atlas_pool(slice(0L), sets)
  bg <- site_atlas_pool(slice(background), sets)
  raw_bg <- site_atlas_pool(atlas$raw_bg, sets)
  half <- 0.5 * bg / pmax(raw_bg, 1)                   # half a raw P-site in normalised units
  peak <- log2((at0 + half) / (bg / length(background) + half))
  peak[raw_bg < min_background | bg <= 0] <- NA
  lead <- atlas$classes[region == "5' leader"]$class
  depth_classes <- if (length(lead)) lead else atlas$classes$class
  depth <- rowSums(atlas$raw_bg[, depth_classes, drop = FALSE])
  list(peak = peak, background = raw_bg, depth = depth)
}

#' Display table of the codon classes: order, label, block
#' @param classes atlas class table
#' @return data.table(class (pooled leader set or CDS set), label, block)
#' @keywords internal
tis_atlas_codon_classes <- function(classes) {
  codons <- c("ATG", tis_atlas_near_cognates(), "other")
  present <- intersect(codons, classes[region == "5' leader"]$codon)
  out <- data.table::data.table(class = paste0("leader_", present),
                                label = ifelse(present == "other", "other<br>codons", chartr("T", "U", present)),
                                block = ifelse(present == "ATG", "AUG", ifelse(present == "other", "control", "near-cognate")))
  if (any(classes$region == "CDS start")) out <- rbind(data.table::data.table(class = "CDS_ATG", label = "annotated<br>CDS AUG", block = "CDS"), out)
  out
}

#' Display table of the context (Kozak) classes
#' @param classes atlas class table
#' @param codons leader codons shown with their -3 classes
#' @keywords internal
tis_atlas_context_classes <- function(classes, codons = c("ATG", "CTG", "GTG", "TTG", "ACG")) {
  cds <- classes[region == "CDS start"]
  cds <- cds[match(intersect(c("strong", "medium", "weak"), cds$kozak), cds$kozak)]
  a <- data.table::data.table(class = cds$class, label = paste0(cds$kozak, "<br>Kozak"), block = rep("Annotated CDS AUG", nrow(cds)))
  lead <- classes[region == "5' leader" & codon %in% codons]
  lead <- lead[order(match(codon, codons), kozak)]
  b <- data.table::data.table(class = lead$class,
                              label = paste0(chartr("T", "U", lead$codon), "<br>", ifelse(lead$kozak == "R", "-3 A/G", "-3 C/U")),
                              block = paste("Leader", lead$codon))
  rbind(a, b)
}

#' Study-median nt profile around the codon for class sets, relative to the upstream background
#' @param atlas start codon atlas
#' @param sel data.table(Run, study) of the used libraries
#' @param sets named list of class names
#' @param min_background minimal background P-sites of a library and set
#' @return data.table(set, position, value, q25, q75, n_studies)
#' @keywords internal
tis_atlas_profile <- function(atlas, sel, sets, min_background = 40, background = c(-15L, -12L, -9L, -6L)) {
  i <- match(sel$Run, atlas$runs); ok <- !is.na(i)
  i <- i[ok]; study <- sel$study[ok]
  data.table::rbindlist(lapply(names(sets), function(s) {
    cls <- intersect(sets[[s]], atlas$classes$class)
    if (!length(cls)) return(NULL)
    p <- apply(atlas$prof[i, cls, , drop = FALSE], c(1, 3), sum)
    bg <- rowSums(p[, as.character(background), drop = FALSE])
    p <- p / (bg / length(background))
    p[rowSums(atlas$raw_bg[i, cls, drop = FALSE]) < min_background | bg <= 0, ] <- NA
    colnames(p) <- atlas$positions
    x <- site_atlas_summary(p, study)
    data.table::data.table(set = s, position = atlas$positions, value = x$value, q25 = x$q25, q75 = x$q75, n_studies = x$n_studies)
  }))
}

#' Minimal background P-sites (all leader classes) of a library used on the start codon page
#' @keywords internal
tis_atlas_min_depth <- function() 500
