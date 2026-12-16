# GO enrichment (Differential page > Enrichment panel): data layer. UI / server: go_enrichment_module.R.
#
# Products (massiveNGSpipe collection product "go_enrichment", R/collection_products_go.R there; read only here):
#   <collection>/app_products/go_enrichment/<study>.go.fst         contrast x axis x group x analysis x term (padj < 0.25)
#   <collection>/app_products/go_enrichment/<study>.go_groups.fst  one row per contrast x axis x group (sizes, n terms)
#   <collection>/app_products/go_enrichment_recurrence.fst         share of the collection's queries where a term is significant
#   <reference>/gene_sets/go/SOURCE.txt                            GO store: sources, versions, coverage (footer)
# Staged copies: options(RiboCrypt.go_enrichment = <root>) with <root>/<collection>/app_products/ (searched first), else
# options(RiboCrypt.product_root = <root>) after the collection; GO store: options(RiboCrypt.go_store = <dir>) holding
# <organism folder>/SOURCE.txt (or <organism folder>/go/SOURCE.txt).
#
# Unpublished work: the panel is visible, but its products are read and served only in sessions unlocked for the
# experimental feature "go_enrichment" (experimental_features.R), like Pathways.

#' Experimental feature id of the Enrichment panel
#' @keywords internal
go_enrichment_feature <- function() "go_enrichment"

#' Is the Enrichment panel available to this session (experimental unlock, no public override)
#' @keywords internal
go_enrichment_enabled <- function(session = shiny::getDefaultReactiveDomain()) {
  isTRUE(experimental_feature_enabled(session, go_enrichment_feature()))
}

#' Directories searched for the GO products of a collection, in order
#' @param collection_dir collection directory or NULL
#' @param root staging root holding <collection>/app_products (searched first)
#' @keywords internal
go_enrichment_dirs <- function(collection_dir, root = getOption("RiboCrypt.go_enrichment")) {
  if (is.null(collection_dir) || length(collection_dir) != 1L || is.na(collection_dir)) return(character())
  staged <- if (is.character(root) && length(root) == 1L && !is.na(root) && nzchar(root))
    file.path(path.expand(root), basename(path.expand(collection_dir)), "app_products")
  unique(c(staged, rc_product_dirs(collection_dir, "collection")))
}

#' Path of a GO product file (relative to app_products), or NULL
#' @keywords internal
go_enrichment_file <- function(collection_dir, file, root = getOption("RiboCrypt.go_enrichment")) {
  for (d in go_enrichment_dirs(collection_dir, root)) {
    p <- file.path(d, file)
    if (file.exists(p)) return(p)
  }
  NULL
}

#' Read an fst product once per path + mtime
#' @keywords internal
go_enrichment_read <- local({
  cache <- new.env(parent = emptyenv())
  function(path) {
    if (is.null(path) || !file.exists(path)) return(NULL)
    key <- paste(path, as.numeric(file.mtime(path)))
    if (!is.null(cache[[key]])) return(cache[[key]])
    x <- fst::read_fst(path, as.data.table = TRUE)
    if (length(ls(cache)) > 30L) rm(list = ls(cache), envir = cache)
    assign(key, x, envir = cache)
    x
  }
})

#' GO products of one study
#' @param collection_dir collection directory
#' @param study study name (<accession>-<organism>)
#' @return list(results, groups, recurrence) or NULL when the study has no GO product
#' @keywords internal
go_enrichment_load <- function(collection_dir, study, root = getOption("RiboCrypt.go_enrichment")) {
  if (is.null(study) || length(study) != 1L || is.na(study) || !nzchar(study)) return(NULL)
  f <- function(x) go_enrichment_read(go_enrichment_file(collection_dir, x, root))
  groups <- f(file.path("go_enrichment", paste0(study, ".go_groups.fst")))
  if (is.null(groups)) return(NULL)
  res <- f(file.path("go_enrichment", paste0(study, ".go.fst")))
  if (is.null(res)) res <- data.table::data.table(contrast_id = character(), axis = character(), group = character(),
                                                  analysis = character(), ontology = character(), term_id = character(),
                                                  name = character(), padj = numeric(), representative = logical())
  list(results = res, groups = groups, recurrence = f("go_enrichment_recurrence.fst"))
}

#' GO store provenance (SOURCE.txt of the organism's GO store) as a named character vector, or NULL
#' @param ref_dir reference folder of the organism (ORFik::refFolder) or NULL
#' @param organism scientific name (for the staging option layout)
#' @param option options(RiboCrypt.go_store): a SOURCE.txt, a store directory, or a directory of organism folders
#' @keywords internal
go_enrichment_store_source <- function(ref_dir = NULL, organism = NULL, option = getOption("RiboCrypt.go_store")) {
  folder <- if (length(organism) == 1L && !is.na(organism)) tolower(gsub("[^A-Za-z0-9]+", "_", organism))
  cand <- character()
  if (is.character(option) && length(option) == 1L) {
    o <- path.expand(option)
    cand <- c(if (!dir.exists(o)) o, file.path(o, "SOURCE.txt"),
              if (!is.null(folder)) file.path(o, folder, c("SOURCE.txt", file.path("go", "SOURCE.txt"))))
  }
  if (length(ref_dir) == 1L && !is.na(ref_dir)) cand <- c(cand, file.path(ref_dir, "gene_sets", "go", "SOURCE.txt"))
  cand <- cand[file.exists(cand) & !dir.exists(cand)]
  if (!length(cand)) return(NULL)
  l <- readLines(cand[1], warn = FALSE)
  l <- l[grepl(":", l, fixed = TRUE)]
  stats::setNames(trimws(sub("^[^:]*:", "", l)), trimws(sub(":.*$", "", l)))
}

#' NCBI taxon id of a GO store provenance ("organism folder: homo_sapiens (taxid 9606)"), else a small built-in table
#' @keywords internal
go_enrichment_taxid <- function(src = NULL, organism = NULL) {
  tx <- if (!is.null(src) && "organism folder" %in% names(src)) sub(".*taxid ([0-9]+).*", "\\1", src[["organism folder"]]) else NA_character_
  if (!is.na(tx) && grepl("^[0-9]+$", tx)) return(tx)
  known <- c(`Homo sapiens` = "9606", `Mus musculus` = "10090", `Rattus norvegicus` = "10116", `Danio rerio` = "7955",
             `Saccharomyces cerevisiae` = "4932", `Drosophila melanogaster` = "7227", `Caenorhabditis elegans` = "6239",
             `Arabidopsis thaliana` = "3702", `Escherichia coli` = "511145")
  if (length(organism) == 1L && organism %in% names(known)) known[[organism]] else NA_character_
}

#' g:Profiler organism id ("hsapiens") of a scientific name
#' @keywords internal
go_enrichment_gprofiler_organism <- function(organism) {
  p <- strsplit(tolower(trimws(organism %||% "")), "[ _]+")[[1]]
  if (length(p) < 2L || !all(nzchar(p[1:2]))) return(NA_character_)
  paste0(substr(p[1], 1, 1), gsub("[^a-z]", "", p[2]))
}

#' Links to g:Profiler and STRING with a gene list prefilled (port of massiveNGSpipe::go_external_links)
#' @param genes character symbols / ids (public data only)
#' @param organism_gprofiler g:Profiler organism id or NA
#' @param taxid NCBI taxon id or NA
#' @return named character (gprofiler, string), NA when not available
#' @keywords internal
go_enrichment_links <- function(genes, organism_gprofiler = NA_character_, taxid = NA_character_) {
  genes <- unique(genes[!is.na(genes) & genes != ""])
  if (!length(genes)) return(c(gprofiler = NA_character_, string = NA_character_))
  enc <- function(x, sep) utils::URLencode(paste(x, collapse = sep), reserved = TRUE)
  gp <- if (is.na(organism_gprofiler)) NA_character_ else
    paste0("https://biit.cs.ut.ee/gprofiler/gost?organism=", organism_gprofiler, "&query=", enc(utils::head(genes, 3000), "\n"),
           "&ordered=false&all_results=false&no_iea=false&combined=false&measure_underrepresentation=false",
           "&domain_scope=annotated&significance_threshold_method=g_SCS&user_threshold=0.05",
           "&sources=GO:MF,GO:CC,GO:BP,KEGG,REAC,WP")
  st <- if (is.na(taxid)) NA_character_ else
    paste0("https://string-db.org/cgi/network?identifiers=", enc(utils::head(genes, 2000), "\r"), "&species=", taxid)
  c(gprofiler = gp, string = st)
}

#' Is a collection local (private) data? Local collections never get external links.
#' @keywords internal
go_enrichment_is_local <- function(collection_name) {
  length(collection_name) != 1L || is.na(collection_name) || grepl("^local", collection_name)
}

# ---------------------------------------------------------------------------------------------------
# Groups

#' Display name of a group column (port of massiveNGSpipe go_group_label): a class says which measure gives its direction
#' @keywords internal
go_enrichment_group_label <- function(axis, group) {
  ax <- c(rna = "RNA", ribo = "Ribo", te = "TE", rot_forwarded = "RNA+Ribo rotated", rot_translational = "Ribo-RNA rotated")
  cls <- c(Forwarded = "RNA", Intensified = "RNA", `mRNA only` = "RNA", Translation = "TE", `TE only` = "TE", Buffered = "TE", `Ribo only` = "Ribo")
  out <- paste(ifelse(is.na(ax[axis]), axis, ax[axis]), group)
  ic <- axis == "class"
  if (any(ic)) {
    k <- sub(" (up|down)$", "", group[ic]); d <- sub("^.* ", "", group[ic])
    out[ic] <- paste0(k, " (", ifelse(is.na(cls[k]), "", paste0(cls[k], " ")), d, ")")
  }
  unname(out)
}

#' Column order of the groups (1D up/down, classes, ranked, rotated)
#' @keywords internal
go_enrichment_group_levels <- function() {
  one <- as.vector(t(outer(c("RNA", "Ribo", "TE"), c("up", "down"), paste)))
  cls <- c("Forwarded (RNA", "Intensified (RNA", "Translation (TE", "Buffered (TE", "mRNA only (RNA", "Ribo only (Ribo", "TE only (TE")
  c(one, paste("TE ranked"), as.vector(t(outer(cls, c("up)", "down)"), paste))), paste(c("RNA", "Ribo"), "ranked"),
    "RNA+Ribo rotated ranked", "Ribo-RNA rotated ranked")
}

#' Default heatmap columns: the six one-dimensional groups + TE ranked (Haakon 2026-12-16)
#' @keywords internal
go_enrichment_default_columns <- function() c("RNA up", "RNA down", "Ribo up", "Ribo down", "TE up", "TE down", "TE ranked")

#' Group key (selector value)
#' @keywords internal
go_enrichment_key <- function(axis, group, analysis) paste(axis, group, analysis, sep = "|")

#' Groups of one contrast with selector labels, in column order
#' @param groups go_groups table of the study
#' @param contrast contrast_id
#' @param index differential index of the study (optional; n_genes per measure gives "% annotated")
#' @return data.table(key, axis, group, analysis, column, label, kind, tested, n_group, n_universe, n_tested, n_sig_terms)
#' @keywords internal
go_enrichment_groups <- function(groups, contrast, index = NULL) {
  want <- contrast
  g <- data.table::copy(data.table::as.data.table(groups))[contrast_id == want]
  if (!nrow(g)) return(g[, key := character()])
  g[, column := go_enrichment_group_label(axis, group)]
  g[, key := go_enrichment_key(axis, group, analysis)]
  g[, kind := data.table::fcase(analysis == "rank", "Ranked tests", axis == "class", "Regulation classes", default = "Single measure")]
  g[, n_tested := NA_real_]
  if (!is.null(index) && all(c("contrast_id", "measure", "n_genes") %in% names(index))) {
    ix <- data.table::as.data.table(index)[contrast_id == want]
    m <- data.table::fifelse(g$axis %chin% c("rna", "ribo", "te"), g$axis, "te")
    g[, n_tested := as.numeric(ix$n_genes[match(m, ix$measure)])]
  }
  fmt <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
  g[, label := data.table::fifelse(analysis == "rank",
    sprintf("%s: all %s annotated genes ranked", column, fmt(n_universe)),
    sprintf("%s: %s of %s annotated tested genes", column, fmt(n_group), fmt(n_universe)))]
  g[, label := paste0(label, data.table::fifelse(!tested, " (not tested: too few genes)",
                                                 sprintf(" \u00b7 %s terms", fmt(n_sig_terms))))]
  lv <- go_enrichment_group_levels()
  g[, ord := match(column, lv)]
  data.table::setorder(g, ord, na.last = TRUE)
  g[, ord := NULL]
  g[]
}

#' Selector choices (named list by kind -> optgroups)
#' @keywords internal
go_enrichment_group_choices <- function(g) {
  if (is.null(g) || !nrow(g)) return(character())
  kinds <- intersect(c("Single measure", "Regulation classes", "Ranked tests"), unique(g$kind))
  stats::setNames(lapply(kinds, function(k) { x <- g[kind == k]; stats::setNames(x$key, x$label) }), kinds)
}

#' Default group: TE up (Ribo-only studies: Ribo up), else the first tested group
#' @keywords internal
go_enrichment_default_group <- function(g) {
  if (is.null(g) || !nrow(g)) return(NULL)
  ok <- g[(tested)]
  for (k in c("te|up|ora", "ribo|up|ora", "rna|up|ora")) if (k %in% ok$key) return(k)
  if (nrow(ok)) ok$key[1] else g$key[1]
}

# ---------------------------------------------------------------------------------------------------
# Plot data

#' Rows of the dot plot of one group (port of massiveNGSpipe go_plot_dot)
#' @param res results table of the study
#' @param contrast contrast_id; @param key group key (axis|group|analysis)
#' @param n maximum rows; @param padj_max FDR cut-off
#' @param collapse TRUE: one row per redundancy cluster (representative term, "+n similar"); FALSE: all terms
#' @return data.table (label, x, size_v, mlog, ...) ordered bottom -> top, or an empty table
#' @keywords internal
go_enrichment_dot_data <- function(res, contrast, key, n = 15L, padj_max = 0.05, collapse = TRUE) {
  k <- strsplit(key, "|", fixed = TRUE)[[1]]
  want_c <- contrast; want_a <- k[1]; want_g <- k[2]; want_an <- k[3]
  r <- data.table::copy(data.table::as.data.table(res)[contrast_id == want_c & axis == want_a & group == want_g &
                                                         analysis == want_an & padj < padj_max])
  if (!nrow(r)) return(r)
  ora <- want_an == "ora"
  if (!"cluster" %in% names(r)) r[, cluster := NA_integer_]
  if (!"representative" %in% names(r)) r[, representative := TRUE]
  members <- r[!is.na(cluster), .(n_members = .N), by = cluster]
  if (isTRUE(collapse)) r <- r[representative == TRUE | is.na(cluster)]
  r[members, n_members := i.n_members, on = "cluster"]
  r[is.na(n_members), n_members := 1L]
  data.table::setorder(r, padj, -set_size)
  if (!ora && !"direction" %in% names(r)) r[, direction := NA_character_]
  r <- if (ora) utils::head(r, n) else r[, utils::head(.SD, ceiling(n / 2)), by = direction]
  r[, label := paste0(go_enrichment_wrap(name), "  [", ontology, "]",
                      if (isTRUE(collapse)) data.table::fifelse(n_members > 1L, paste0(" +", n_members - 1L, " similar"), "") else "")]
  r[, x := if (ora) fold else t]
  r[, size_v := if (ora) n_hits else set_size]
  r[, mlog := pmin(-log10(padj), 30)]
  if (ora) data.table::setorder(r, mlog, x) else data.table::setorder(r, x)   # plotly draws the first category at the bottom
  r[, label := make.unique(label, sep = " ")]
  r[]
}

#' Shorten long term names for axis labels
#' @keywords internal
go_enrichment_wrap <- function(x, width = 60L) ifelse(nchar(x) > width, paste0(substr(x, 1, width - 1L), "\u2026"), x)

#' Heatmap rows x columns of one contrast (port of massiveNGSpipe go_plot_groups)
#'
#' Rows: representative terms of the top `n_per_group` clusters of every shown column, terms driven by the same genes
#' (overlap coefficient >= 0.5) shown once; fill: -log10 FDR signed by the group direction (down groups negative,
#' ranked tests by the set direction); NA = not enriched (FDR >= 0.25, not stored).
#' @param columns character column labels to show (go_enrichment_group_label), in order
#' @return list(z, padj, hover, rows, columns) or NULL when no term passes
#' @keywords internal
go_enrichment_heatmap_data <- function(res, contrast, columns = go_enrichment_default_columns(), n_per_group = 4L,
                                       ontologies = c("BP", "MF", "CC")) {
  want <- contrast
  r <- data.table::copy(data.table::as.data.table(res)[contrast_id == want & ontology %chin% ontologies])
  if (!nrow(r)) return(NULL)
  r[, column := go_enrichment_group_label(axis, group)]
  r <- r[column %chin% columns]
  if (!nrow(r)) return(NULL)
  if (!"direction" %in% names(r)) r[, direction := NA_character_]
  if (!"representative" %in% names(r)) r[, representative := TRUE]
  r[, sgn := data.table::fcase(analysis == "rank", data.table::fifelse(direction %chin% "Up", 1, -1),
                               grepl("down$|down\\)$", group), -1, default = 1)]
  r[, score := sgn * pmin(-log10(padj), 20)]
  top <- r[representative == TRUE & padj < 0.05][order(padj)][, utils::head(.SD, n_per_group), by = column]
  top <- top[order(padj)][!duplicated(term_id)]
  if (nrow(top) > 1L) {
    gl <- strsplit(top$genes, ",", fixed = TRUE); keep <- logical(nrow(top)); kept <- list()
    for (i in seq_len(nrow(top))) {
      red <- any(vapply(kept, function(h) length(intersect(gl[[i]], h)) / max(1, min(length(gl[[i]]), length(h))) >= 0.5, logical(1)))
      if (!red) { keep[i] <- TRUE; kept[[length(kept) + 1L]] <- gl[[i]] }
    }
    top <- top[keep]
  }
  terms <- unique(top$term_id)
  if (!length(terms)) return(NULL)
  h <- r[term_id %chin% terms & padj < 0.25]
  # one cell per term x column: the strongest row (a term can appear in one ontology only, ranked has two directions)
  h <- h[order(-abs(score))][!duplicated(h[order(-abs(score)), .(term_id, column)])]
  cols <- columns
  z <- matrix(NA_real_, length(terms), length(cols), dimnames = list(terms, cols))
  p <- z; hov <- matrix("", length(terms), length(cols), dimnames = list(terms, cols))
  ij <- cbind(match(h$term_id, terms), match(h$column, cols))
  z[ij] <- h$score; p[ij] <- h$padj
  nm <- unique(r[, .(term_id, name, ontology)], by = "term_id")
  lab <- nm[match(terms, term_id), paste0(go_enrichment_wrap(name, 55L), " [", ontology, "]")]
  hov[ij] <- sprintf("%s<br>%s<br>%s: FDR %s%s", nm$name[match(h$term_id, nm$term_id)], h$term_id, h$column,
                     formatC(h$padj, format = "g", digits = 2),
                     ifelse(h$analysis == "rank", sprintf(", %s", h$direction), sprintf(", fold %.2f, %d genes", h$fold, h$n_hits)))
  # rows clustered by their signed profile
  zz <- z; zz[is.na(zz)] <- 0
  ord <- if (nrow(zz) > 2L) stats::hclust(stats::dist(zz))$order else seq_len(nrow(zz))
  list(z = z[ord, , drop = FALSE], padj = p[ord, , drop = FALSE], hover = hov[ord, , drop = FALSE],
       rows = make.unique(lab[ord], sep = " "), term_id = terms[ord], columns = cols)
}

#' Columns of the heatmap: the default seven, or every column of the contrast (toggle)
#' @param g go_enrichment_groups() of the contrast
#' @param all logical
#' @keywords internal
go_enrichment_columns <- function(g, all = FALSE) {
  def <- go_enrichment_default_columns()
  if (!isTRUE(all) || is.null(g) || !nrow(g)) return(def)
  unique(c(def, g$column))
}

#' Genes of a group from the study's differential results (for the external links; same rule as the producer)
#' @param long differential results of the contrast (measure, gene, lfc, padj, class)
#' @param axis,group group of the GO product
#' @param alpha FDR of the gene groups
#' @return character symbols
#' @keywords internal
go_enrichment_group_genes <- function(long, axis, group, alpha = 0.05) {
  if (is.null(long) || !nrow(long)) return(character())
  l <- data.table::as.data.table(long)
  gene_col <- if ("gene" %in% names(l)) "gene" else "id"
  sym <- function(x) { s <- x[[gene_col]]; s[is.na(s) | s == ""] <- x$id[is.na(s) | s == ""]; unique(s) }
  if (axis %chin% c("rna", "ribo", "te")) {
    want <- axis
    x <- l[measure == want & !is.na(padj) & padj < alpha]
    x <- if (group == "up") x[lfc > 0] else if (group == "down") x[lfc < 0] else x[0]
    return(sym(x))
  }
  if (axis == "class" && "class" %in% names(l)) {
    w <- l[measure == "te" & !is.na(class), .(id, class, te = lfc)]
    w[l[measure == "rna"], rna := i.lfc, on = "id"]
    w[l[measure == "ribo"], ribo := i.lfc, on = "id"]
    w[, d := data.table::fcase(class %chin% c("Forwarded", "Intensified", "mRNA only"), rna,
                               class %chin% c("Translation", "TE only", "Buffered"), te,
                               class == "Ribo only", ribo, default = NA_real_)]
    w <- w[!is.na(d) & paste(class, data.table::fifelse(d > 0, "up", "down")) == group]
    g <- l[measure == "te"][match(w$id, id)]
    return(sym(g))
  }
  character()
}

#' Footer text: annotation sources and versions, % annotated, test and correction unit
#' @param src go_enrichment_store_source() or NULL
#' @param row one row of go_enrichment_groups() (selected group) or NULL
#' @keywords internal
go_enrichment_footer_text <- function(src = NULL, row = NULL) {
  get <- function(k) if (!is.null(src) && k %in% names(src)) src[[k]] else NA_character_
  ann <- if (is.null(src)) "Annotation: GO store provenance not found (SOURCE.txt)." else {
    parts <- c(if (!is.na(get("GO ontology"))) paste0("GO ", get("GO ontology")),
               if (!is.na(get("UniProt-GOA reference proteome"))) paste0("UniProt-GOA ", sub("\\.tsv\\.gz", "", get("UniProt-GOA reference proteome"))),
               if (!is.na(get("NCBI gene2go + gene_info"))) paste0("NCBI gene2go / gene_info ", sub(" \\(.*", "", get("NCBI gene2go + gene_info"))),
               if (!is.na(get("annotation file"))) paste0("genes of ", get("annotation file")))
    cov <- get("genes")
    paste0("Annotation: ", paste(parts, collapse = "; "), ". ",
           if (!is.na(cov)) paste0("Reference genes annotated: ", sub("^[0-9]+, annotated: ", "", cov), " of ", sub(",.*", "", cov), ". ") else "",
           if (!is.na(get("by source"))) paste0("Sources: ", get("by source"), ".") else "")
  }
  grp <- if (is.null(row) || !nrow(row)) "" else {
    pct <- if (!is.na(row$n_tested[1]) && row$n_tested[1] > 0) sprintf(" (%.0f%% of %s tested genes)", 100 * row$n_universe[1] / row$n_tested[1],
                                                                     format(row$n_tested[1], big.mark = ",")) else ""
    idm <- if ("id_matched" %in% names(row) && !is.na(row$id_matched[1])) sprintf("; transcript ids matched to genes: %.0f%%", 100 * row$id_matched[1]) else ""
    paste0("Universe: ", format(row$n_universe[1], big.mark = ","), " annotated tested genes", pct, idm, ". ")
  }
  test <- if (!is.null(row) && nrow(row) && row$analysis[1] == "rank")
    "Test: CAMERA on the ranked gene statistic (inter-gene correlation per term from the collection), both directions." else
    "Test: over-representation, expression-stratified (10 expression deciles) against the annotated tested genes of the axis; groups = FDR < 0.05 genes."
  paste(ann, grp, test, "Correction: Benjamini-Hochberg per contrast x axis x group x ontology (FDR); q_contrast = BH over all tests of the contrast.",
        "Terms 10-1,000 genes (ranked: 2,000), is_a + part_of propagated; redundant terms (driver-gene overlap >= 0.5) collapsed.",
        "Built on the standard (edgeR QL) differential results.")
}
