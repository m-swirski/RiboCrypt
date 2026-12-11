# All-species index of the Ortholog view (Håkon 2026-12-10): one precomputed file with one row per organism
# (paths of annotation, genome, symbols, merged tracks per modality, count tables, ortholog table, species_info
# fields, genetic code) plus one row per transcript of every organism (gene id, symbol, primary isoform, CDS reads
# of the merged RFP / RNA tracks), and per organism a small coding-locus store (CDS start/end and protein of every
# coding transcript, its exons). With it the Ortholog page
#  - lists only species that have an ortholog of the selected gene (ortholog_available_species(), all species at
#    once from the ortholog table + the index gene table, no species resources loaded),
#  - filters species by the merged RFP reads of their ortholog gene,
#  - builds species resources and gene loci without reading experiments, txdb regions or the genome.
# Built by build_ortholog_species_index() (inst/scripts/build_ortholog_species_index.R); the app never writes it.
# Found at options(RiboCrypt.ortholog_species_index) (file, or directory holding the file), else
# <processed_data>/ortholog_tables/ortholog_species_index/ortholog_species_index.qs2. FALSE switches it off.

ortholog_species_index_version <- 2L
ortholog_species_index_gene_file <- "ortholog_species_index_genes.fst"
ortholog_species_index_file <- "ortholog_species_index.qs2"

#' Path of the all-species ortholog index, or NULL when there is none (or it is switched off)
#' @return character(1) existing file or NULL
#' @keywords internal
ortholog_species_index_path <- function(option = getOption("RiboCrypt.ortholog_species_index")) {
  if (isFALSE(option)) return(NULL)
  p <- if (is.character(option) && length(option) == 1L && nzchar(option)) path.expand(option) else {
    root <- tryCatch(path.expand(unname(ORFik::config()[["bam"]])), error = function(e) NA_character_)
    if (is.na(root)) return(NULL)
    file.path(root, "ortholog_tables", "ortholog_species_index")
  }
  if (dir.exists(p)) p <- file.path(p, ortholog_species_index_file)
  if (file.exists(p)) p else NULL
}

#' Read the all-species ortholog index (once per process: shared memory cache, keyed by path + mtime)
#'
#' @param path ortholog_species_index_path()
#' @param check_inputs logical, mark organisms whose annotation / symbols / count inputs changed since the
#'  build as stale (their coding-locus store is then not used; ~1 ms per organism)
#' @return list(version, built_at, dir, species = data.table (one row per organism), gene_level = data.table (one
#'  row per organism and gene: id, symbol, best-transcript merged RFP / RNA CDS reads, upper-case keys), inputs,
#'  errors) or NULL (no file, wrong version, unreadable). Transcript rows are per organism in genes/*.fst.
#' @keywords internal
ortholog_species_index_read <- function(path = ortholog_species_index_path(), check_inputs = TRUE) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  key <- digest::digest(list("ortholog_species_index", normalizePath(path), file.mtime(path), check_inputs),
                        algo = "xxhash64")
  gfile <- file.path(dirname(path), ortholog_species_index_gene_file)
  # bytes: object.size() of the 2.7 M-row gene table takes seconds; ~10x its fst file is close
  rc_mem_cached("ortholog_index", key, max_n = 2L, bytes = function(v) 10 * file.size(gfile), compute = function() {
    x <- tryCatch(rc_product_read_file(path, "qs2"), error = function(e) NULL)
    if (!is.list(x) || !identical(x$version, ortholog_species_index_version) || !file.exists(gfile)) return(NULL)
    x$dir <- dirname(path)
    x <- ortholog_index_localize_paths(x)
    # Gene level of all species without its strings: organism, reads and 32-bit hashes of the upper-case gene id
    # and symbol (~0.3 s for 2.7 M genes). Creating the ~5 M strings of the full table took 6-9 s in a fresh
    # process; the strings of the few rows a lookup hits are read from the same file (ortholog_index_gene_rows()).
    x$gene_file <- gfile
    x$gene_level <- fst::read_fst(gfile, columns = c("organism", "org_n", "rfp", "rna", "h_id", "h_sym"),
                                  as.data.table = TRUE)
    data.table::setindexv(x$gene_level, "h_id"); data.table::setindexv(x$gene_level, "h_sym")
    sp <- x$species
    sp[, loci_ok := !is.na(loci_tx) & file.exists(file.path(x$dir, loci_tx)) &
          file.exists(file.path(x$dir, loci_exons))]
    if (check_inputs) sp[, stale := ortholog_index_inputs_changed(x$inputs, organism)] else sp[, stale := FALSE]
    x$species <- sp
    x
  })
}

#' Map the absolute paths of the index to this container's Bio_data mount
#'
#' The index is built in a processing container (paths under ~/livemount/Bio_data/) and read by the
#' ribocrypt.org container, which sees the same storage at ~/Bio_data/ (AGENTS.md: published experiment csv
#' files get the same rewrite). When the recorded reference directory does not exist
#' here but its rewrite does, every absolute path of the species table and of the inputs is rewritten; with
#' the paths left unmapped every organism would count as stale (slow path).
#' @param x index list (species, inputs)
#' @return x with mapped paths
#' @keywords internal
ortholog_index_localize_paths <- function(x) {
  sp <- x$species
  probe <- if (!is.null(sp) && "reference_dir" %in% names(sp)) sp$reference_dir[!is.na(sp$reference_dir)] else character()
  if (!length(probe) || dir.exists(probe[1])) return(x)
  swaps <- list(c("/livemount/Bio_data/", "/Bio_data/"), c("/Bio_data/", "/livemount/Bio_data/"))
  for (sw in swaps) {
    if (!grepl(sw[1], probe[1], fixed = TRUE)) next
    if (!dir.exists(sub(sw[1], sw[2], probe[1], fixed = TRUE))) next
    rewrite <- function(v) { a <- !is.na(v) & startsWith(v, "/"); v[a] <- sub(sw[1], sw[2], v[a], fixed = TRUE); v }
    sp <- data.table::copy(sp)
    for (col in names(sp)[vapply(sp, is.character, logical(1))]) data.table::set(sp, j = col, value = rewrite(sp[[col]]))
    x$species <- sp
    if (!is.null(x$inputs) && "path" %in% names(x$inputs)) {
      x$inputs <- data.table::copy(x$inputs)
      x$inputs[, path := rewrite(path)]
    }
    x$path_map <- sw
    return(x)
  }
  x
}

# Organisms whose recorded inputs (path + mtime) changed since the build
ortholog_index_inputs_changed <- function(inputs, organisms) {
  if (is.null(inputs) || !nrow(inputs)) return(rep(FALSE, length(organisms)))
  now <- as.numeric(file.mtime(inputs$path))
  changed <- unique(inputs$organism[is.na(now) | abs(now - inputs$mtime) > 1])
  organisms %in% changed
}

# 32-bit hash of upper-case keys (digest2int), NA for NA
ortholog_key_hash <- function(x) {
  h <- digest::digest2int(as.character(x))
  h[is.na(x)] <- NA_integer_
  h
}

#' Rows of the index gene level with their strings (gene_id, symbol, id_up, sym_up)
#'
#' The index read keeps only hashes in memory; the strings of the hit rows are read from the gene file (fst row
#' ranges). An in-memory gene level with strings (tests, builder) is subset directly.
#' @keywords internal
ortholog_index_gene_rows <- function(index, rows) {
  gl <- index$gene_level
  rows <- sort(unique(rows))
  if ("gene_id" %in% names(gl) || is.null(index$gene_file)) return(gl[rows])
  cols <- c("gene_id", "symbol", "id_up", "sym_up")
  if (!length(rows)) return(cbind(gl[0], data.table::data.table(gene_id = character(), symbol = character(),
                                                                id_up = character(), sym_up = character())))
  runs <- split(rows, cumsum(c(1L, diff(rows) != 1L)))
  s <- data.table::rbindlist(lapply(runs, function(r) fst::read_fst(index$gene_file, columns = cols, from = r[1],
                                                                    to = r[length(r)], as.data.table = TRUE)))
  s[, `:=`(id_up = data.table::fcoalesce(id_up, gene_id), sym_up = data.table::fcoalesce(sym_up, symbol))]
  cbind(gl[rows], s)
}

#' Gene level of the index gene table: one row per organism and gene, best transcript counts, upper-case keys
#' and their hashes
#' @keywords internal
ortholog_index_gene_level <- function(genes) {
  # GForce (symbol[1L], max(na.rm)) keeps this vectorised: a wrapped max() inside j ran once per gene (minutes
  # for the 4.4 M transcripts of all species)
  g <- suppressWarnings(genes[, .(symbol = symbol[1L], rfp = max(rfp_cds, na.rm = TRUE), rna = max(rna_cds, na.rm = TRUE)),
                              by = .(organism, gene_id)])
  g[!is.finite(rfp), rfp := NA_real_]
  g[!is.finite(rna), rna := NA_real_]
  org <- as.character(g$organism); u <- unique(org)
  g[, `:=`(organism = factor(org, levels = u), org_n = factor(ortholog_norm_organism(u)[match(org, u)]),
           id_up = toupper(gene_id), sym_up = toupper(symbol))]
  g[, `:=`(h_id = ortholog_key_hash(id_up), h_sym = ortholog_key_hash(sym_up))]
  g[]
}

#' Merged-track experiments per organism and modality from the index (ortholog_species_table() layout)
#' @param index ortholog_species_index_read()
#' @param exp_names character, experiments the app lists (all_exp$name); NULL = all of the index
#' @keywords internal
ortholog_species_index_table <- function(index, exp_names = NULL) {
  sp <- index$species
  mods <- names(ortholog_modality_suffix)
  dt <- data.table::rbindlist(lapply(mods, function(m) {
    col <- paste0("exp_", m)
    data.table::data.table(organism = sp$organism, modality = m, experiment = sp[[col]])
  }))
  dt <- dt[!is.na(experiment)]
  if (!is.null(exp_names)) dt <- dt[experiment %in% exp_names]
  dt <- dt[organism %in% dt[modality == "RFP"]$organism]
  dt[order(organism, match(modality, mods))]
}

#' Species resources from the index (ortholog_species_resources() layout; experiments read on demand)
#' @return list or NULL when the organism is not (or not freshly) in the index
#' @keywords internal
ortholog_index_resources <- function(index, organism, rows, exps_dir) {
  org <- organism
  i <- match(org, index$species$organism)
  if (is.na(i) || isTRUE(index$species$stale[i])) return(NULL)
  s <- index$species[i]
  genes <- if (!is.na(s$genes_file) && file.exists(file.path(index$dir, s$genes_file))) {
    fst::read_fst(file.path(index$dir, s$genes_file), columns = c("gene_id", "symbol", "tx", "primary"), as.data.table = TRUE)
  } else return(NULL)
  tracks <- stats::setNames(lapply(rows$modality, function(m) {
    list(experiment = rows$experiment[rows$modality == m],
         bigwig = c(s[[paste0("bigwig_fwd_", m)]], s[[paste0("bigwig_rev_", m)]]))
  }), rows$modality)
  # base hashing (duplicated() of one key) instead of data.table unique(): no string sort (seconds for 250 k human
  # transcripts on a busy server); same rows in the same order
  key3 <- paste(genes$gene_id, genes$symbol, genes$tx, sep = "\r")
  genes3 <- genes[!duplicated(key3), .(gene_id, symbol, tx)]
  gene_table <- genes3[!duplicated(paste(genes3$gene_id, genes3$symbol, sep = "\r")), .(gene_id, symbol)]
  list(organism = org, experiments = NULL, exp_names = stats::setNames(rows$experiment, rows$modality),
       exps_dir = exps_dir, tracks = tracks, genes = genes3, gene_table = gene_table,
       primary = genes$tx[genes$primary %in% TRUE],
       loci_store = if (isTRUE(s$loci_ok)) c(tx = file.path(index$dir, s$loci_tx), exons = file.path(index$dir, s$loci_exons)),
       info = s)
}

#' Experiment of one modality of species resources (read on demand when the resources came from the index)
#' @keywords internal
ortholog_res_experiment <- function(res, modality = "RFP") {
  if (!is.null(res$experiments[[modality]])) return(res$experiments[[modality]])
  name <- res$exp_names[[modality]]
  if (is.null(name) || is.na(name)) stop("No ", modality, " track for ", res$organism)
  ortholog_cached(list("experiment", name, res$exps_dir), function()
    rc_read_experiment(name, in.dir = res$exps_dir, validate = FALSE, output.env = new.env()))
}

# Modalities of species resources
ortholog_res_modalities <- function(res) {
  if (!is.null(res$exp_names)) names(res$exp_names) else names(res$experiments)
}

#' Coding loci (retain_introns = 0) of transcripts from the coding-locus store of the index
#'
#' Same list as the annotation path of ortholog_gene_loci() (transcripts in annotation order, tx ranges, CDS
#' start / end in tx coordinates, protein), read from two fst files without txdb regions or the genome.
#' @keywords internal
ortholog_loci_from_store <- function(res, txs) {
  st <- res$loci_store
  idx <- ortholog_cached(list("loci_store_tx", st[["tx"]], file.mtime(st[["tx"]])), function()
    fst::read_fst(st[["tx"]], columns = c("tx", "exon_from", "exon_to"), as.data.table = TRUE))
  rows <- which(idx$tx %in% txs)
  if (!length(rows)) return(list())
  tt <- data.table::rbindlist(lapply(rows, function(r) fst::read_fst(st[["tx"]], from = r, to = r, as.data.table = TRUE)))
  # all exons in one GRanges, split once (a GRangesList() per transcript took ~0.1 s each)
  ex <- data.table::rbindlist(lapply(seq_len(nrow(tt)), function(i)
    fst::read_fst(st[["exons"]], from = tt$exon_from[i], to = tt$exon_to[i], as.data.table = TRUE)))
  gr <- GenomicRanges::GRanges(as.character(ex$seqnames), IRanges::IRanges(ex$start, ex$end),
                               strand = as.character(ex$strand))
  grl <- S4Vectors::split(gr, factor(rep(seq_len(nrow(tt)), tt$exon_to - tt$exon_from + 1L), levels = seq_len(nrow(tt))))
  loci <- lapply(seq_len(nrow(tt)), function(i) {
    tx <- grl[i]
    names(tx) <- tt$tx[i]
    g <- match(tt$tx[i], res$genes$tx)
    list(organism = res$organism, tx_id = tt$tx[i], gene_id = res$genes$gene_id[g], symbol = res$genes$symbol[g],
         tx = tx, cds_start = tt$cds_start[i], cds_end = tt$cds_end[i], n_codons = tt$n_codons[i],
         protein = tt$protein[i], primary = tt$tx[i] %in% res$primary)
  })
  names(loci) <- tt$tx
  loci
}

#' Species with an ortholog of a reference gene, all species at once
#'
#' Same rules as ortholog_candidate_genes() per target (ortholog table pairs, then hub routes of the table, then
#' the same symbol within a kingdom), evaluated for every organism of the index in one pass over the table,
#' with the merged RFP / RNA reads (CDS, best transcript) of the best ortholog gene of each species.
#' @param index ortholog_species_index_read()
#' @param ref_organism character(1)
#' @param gene_ids character, reference gene id(s)
#' @param ref_symbol character(1) or NA
#' @param table ortholog_read_table() output or NULL
#' @param organisms character, organisms to consider (default: all of the index except the reference)
#' @return data.table(organism, n_genes, gene_id, symbol, rfp, rna, route), best RFP gene per organism,
#'  ordered by organism
#' @keywords internal
ortholog_available_species <- function(index, ref_organism, gene_ids, ref_symbol, table = NULL,
                                       organisms = index$species$organism) {
  empty <- data.table::data.table(organism = character(), n_genes = integer(), gene_id = character(),
                                  symbol = character(), rfp = numeric(), rna = numeric(), route = character())
  if (is.null(index)) return(empty)
  pending <- setdiff(organisms, ref_organism)
  pending <- pending[ortholog_norm_organism(pending) != ortholog_norm_organism(ref_organism)]
  gl <- index$gene_level   # indexed on the key hashes (ortholog_species_index_read()): lookups are binary searches
  lookup <- function(k, col) {
    # rows whose id (col "h_id") or symbol ("h_sym") hash is one of the keys' hashes; exact strings checked by callers
    h <- unique(ortholog_key_hash(k)); h <- h[!is.na(h)]
    if (!length(h)) return(integer())
    gl[list(h), on = col, which = TRUE, nomatch = NULL]
  }
  ref_n <- ortholog_norm_organism(ref_organism)
  keys <- toupper(stats::na.omit(c(gene_ids, ref_symbol)))
  found <- list()
  take <- function(b, orgs_n, route) {
    # target genes whose upper-case id or symbol is a gene_b of the route, per organism
    if (!nrow(b)) return(invisible())
    b <- unique(b[organism_b %in% orgs_n])
    if (!nrow(b)) return(invisible())
    k <- unique(b$gene_b)
    rows <- unique(c(lookup(k, "h_id"), lookup(k, "h_sym")))
    rows <- rows[as.character(gl$org_n[rows]) %in% orgs_n & as.character(gl$organism[rows]) %in% pending]
    sub <- ortholog_index_gene_rows(index, rows)
    pairs <- paste(b$organism_b, b$gene_b)
    hit <- sub[(paste(org_n, id_up) %chin% pairs) | (!is.na(sym_up) & paste(org_n, sym_up) %chin% pairs)]
    hit <- hit[!(as.character(organism) %in% names(found))]
    for (o in unique(as.character(hit$organism))) found[[o]] <<- cbind(hit[organism == o], route = route)
    pending <<- setdiff(pending, names(found))
  }
  if (!is.null(table) && length(keys)) {
    direct <- table[organism_a == ref_n & gene_a %in% keys, .(organism_b, gene_b)]
    take(direct, ortholog_norm_organism(pending), "ortholog table")
    hubs_all <- getOption("RiboCrypt.ortholog_hubs", ortholog_default_hubs)
    hubs <- setdiff(hubs_all, ref_n)
    routes <- c(lapply(hubs, function(h) h),
                unlist(lapply(hubs, function(a) lapply(setdiff(hubs, a), function(b) c(a, b))), recursive = FALSE))
    for (route in routes) {
      if (!length(pending)) break
      genes <- keys; path <- c(ref_n, route); ok <- TRUE
      for (i in seq_len(length(path) - 1L)) {
        genes <- unique(table[organism_a == path[i] & gene_a %in% genes][organism_b == path[i + 1L]]$gene_b)
        if (!length(genes)) { ok <- FALSE; break }
      }
      if (!ok) next
      targets_n <- setdiff(ortholog_norm_organism(pending), route)
      if (!length(targets_n)) next
      last <- table[organism_a == route[length(route)] & gene_a %in% genes][organism_b %in% targets_n, .(organism_b, gene_b)]
      take(last, targets_n, paste0("ortholog table (via ", paste(route, collapse = " -> "), ")"))
    }
  }
  if (length(pending) && !is.na(ref_symbol) && nzchar(ref_symbol)) {
    same_kingdom <- pending[ortholog_kingdom(pending) == ortholog_kingdom(ref_organism)]
    rows <- lookup(toupper(ref_symbol), "h_sym")
    rows <- rows[as.character(gl$organism[rows]) %in% same_kingdom]
    hit <- ortholog_index_gene_rows(index, rows)
    hit <- hit[!is.na(sym_up) & sym_up == toupper(ref_symbol)]
    for (o in unique(as.character(hit$organism))) found[[o]] <- cbind(hit[organism == o], route = "same symbol")
  }
  if (!length(found)) return(empty)
  out <- data.table::rbindlist(lapply(found, function(h) {
    h <- h[order(-data.table::fcoalesce(rfp, -1), gene_id)]
    data.table::data.table(organism = as.character(h$organism[1]), n_genes = nrow(h), gene_id = h$gene_id[1],
                           symbol = h$symbol[1], rfp = h$rfp[1], rna = h$rna[1], route = h$route[1])
  }))
  out[order(organism)]
}

#' Species of an ortholog_available_species() table that pass the read filter
#' @param avail ortholog_available_species() table
#' @param min_rfp numeric, minimum merged RFP reads (CDS, best transcript) of the ortholog gene; species without
#'  a count table (NA) pass only when min_rfp <= 0
#' @return character, organisms
#' @keywords internal
ortholog_filter_species <- function(avail, min_rfp = 0) {
  if (is.null(avail) || !nrow(avail)) return(character())
  min_rfp <- suppressWarnings(as.numeric(min_rfp))
  if (!length(min_rfp) || is.na(min_rfp) || min_rfp <= 0) return(avail$organism)
  avail[!is.na(rfp) & rfp >= min_rfp]$organism
}

#' Labels of the "Compare with" choices: organism, ortholog symbol and merged RFP reads
#' @keywords internal
ortholog_species_labels <- function(avail) {
  if (is.null(avail) || !nrow(avail)) return(character())
  reads <- ifelse(is.na(avail$rfp), "no counts", paste(format(round(avail$rfp), big.mark = ",", trim = TRUE), "RFP reads"))
  sym <- ifelse(is.na(avail$symbol) | !nzchar(avail$symbol), avail$gene_id, avail$symbol)
  stats::setNames(avail$organism, sprintf("%s (%s, %s)", avail$organism, sym, reads))
}

# ---- builder -----------------------------------------------------------------------------------

#' Build the all-species index of the Ortholog view
#'
#' One file `ortholog_species_index.qs2` with one row per organism that has a merged RFP track
#' (`all_merged-<Organism>`): experiment names per modality (RFP, RNA, disome, SSU), the collection name, paths of
#' the txdb, GTF, genome FASTA + fai, gene symbol table, primary isoforms, ORFik optimized regions, merged bigWig
#' (forward / reverse) and covRle files and CDS count tables per modality, the ortholog table, species_info fields
#' (display / common name, taxid, kingdom, group, phylum, genetic code, assembly, annotation), gene / transcript
#' numbers; one row per organism and gene (id, symbol, merged RFP and RNA CDS reads of its best transcript); per
#' organism a transcript table `genes/<organism>_genes.fst` (gene, symbol, primary isoform, CDS reads); and per organism a coding-locus store `loci/<organism>_tx.fst` (+ `_exons.fst`): CDS start / end in
#' transcript coordinates, codons and protein of every coding transcript and its exons, so the app needs neither
#' txdb regions nor the genome for the loci of the view. Inputs (path + mtime) are recorded: organisms whose
#' inputs changed are used through the slow path until the index is built again.
#'
#' Refresh: after merged tracks / collections are rebuilt (massiveNGSpipe merge + collection step), or when
#' organisms are added: `Rscript inst/scripts/build_ortholog_species_index.R <out_dir>`.
#' @param out_dir directory to write (created); the app reads it via options(RiboCrypt.ortholog_species_index)
#'  or from `<processed_data>/ortholog_tables/ortholog_species_index/`
#' @param all_exp data.table of experiments (ORFik::list.experiments(validate = FALSE))
#' @param exps_dir directory of the experiment csv files
#' @param organisms NULL (all with a merged RFP track) or character subset
#' @param loci logical, write the coding-locus stores (most of the build time)
#' @param cores integer, organisms built in parallel (forked)
#' @param allow_bio_data logical, must be TRUE to write under a Bio_data directory (published data)
#' @param update logical, keep the organisms of an existing index in out_dir that are not rebuilt (refresh of
#'  `organisms` only, e.g. after one species' merged tracks changed)
#' @return path of the index file, invisibly
#' @export
build_ortholog_species_index <- function(out_dir, all_exp = ORFik::list.experiments(dir = exps_dir, validate = FALSE),
                                         exps_dir = ORFik::config()["exp"], organisms = NULL, loci = TRUE,
                                         cores = 1L, allow_bio_data = FALSE, update = FALSE) {
  out_dir <- path.expand(out_dir)
  if (!allow_bio_data && grepl("Bio_data", normalizePath(out_dir, mustWork = FALSE), fixed = TRUE))
    stop("out_dir is under Bio_data (published data): set allow_bio_data = TRUE in the collection build step")
  dir.create(file.path(out_dir, "loci"), recursive = TRUE, showWarnings = FALSE)
  species <- ortholog_species_table(all_exp$name, all_exp$organism)
  orgs <- unique(species$organism)
  if (!is.null(organisms)) orgs <- intersect(orgs, organisms)
  info <- tryCatch(rc_species_info(all_exp[all_exp$organism %in% orgs, ], exp_dir = exps_dir),
                   error = function(e) NULL)
  one <- function(o) {
    t0 <- proc.time()[["elapsed"]]
    r <- tryCatch(ortholog_index_build_one(o, species[organism == o], exps_dir, out_dir, loci, all_exp$name),
                  error = function(e) list(error = conditionMessage(e)))
    r$seconds <- proc.time()[["elapsed"]] - t0
    message(sprintf("[ortholog index] %s: %s (%.1f s)", o, if (is.null(r$error)) "ok" else paste("ERROR", r$error), r$seconds))
    r
  }
  res <- if (cores > 1L) parallel::mclapply(orgs, one, mc.cores = cores, mc.preschedule = FALSE) else lapply(orgs, one)
  names(res) <- orgs
  ok <- vapply(res, function(r) is.list(r) && is.null(r$error), logical(1))
  if (!any(ok)) stop("No organism could be indexed")
  sp <- data.table::rbindlist(lapply(res[ok], `[[`, "row"), fill = TRUE)
  if (!is.null(info) && nrow(info)) {
    keep <- c("organism", "display_name", "common_name", "species_taxid", "kingdom", "domain", "group", "phylum",
              "class", "order", "family", "genus", "genetic_code", "mito_genetic_code", "assembly_accession",
              "assembly_name", "annotation_source", "annotation_release")
    sp <- merge(sp, info[, intersect(keep, names(info)), with = FALSE], by = "organism", all.x = TRUE, sort = FALSE)
  }
  sp[, ortholog_kingdom := ortholog_kingdom(organism)]
  gene_level <- data.table::rbindlist(lapply(res[ok], `[[`, "gene_level"))
  inputs <- data.table::rbindlist(lapply(res[ok], `[[`, "inputs"))
  errors <- data.table::data.table(organism = names(res)[!ok],
                                   error = vapply(res[!ok], function(r) as.character(r$error %||% "failed"), ""))
  path <- file.path(out_dir, ortholog_species_index_file)
  old <- if (update && file.exists(path)) tryCatch(qs2::qs_read(path), error = function(e) NULL)
  if (is.list(old) && identical(old$version, ortholog_species_index_version)) {
    keep_o <- setdiff(as.character(old$species$organism), sp$organism)
    sp <- data.table::rbindlist(list(sp, old$species[organism %in% keep_o]), fill = TRUE)
    old_gl <- fst::read_fst(file.path(out_dir, ortholog_species_index_gene_file), as.data.table = TRUE)
    old_gl[, `:=`(id_up = data.table::fcoalesce(id_up, gene_id), sym_up = data.table::fcoalesce(sym_up, symbol))]
    gene_level <- data.table::rbindlist(list(gene_level[, `:=`(organism = as.character(organism), org_n = as.character(org_n))],
                                             old_gl[as.character(organism) %in% keep_o][, `:=`(organism = as.character(organism),
                                                                                                 org_n = as.character(org_n))]),
                                        use.names = TRUE, fill = TRUE)
    inputs <- data.table::rbindlist(list(inputs, old$inputs[organism %in% keep_o]), use.names = TRUE)
    errors <- data.table::rbindlist(list(errors, old$errors[organism %in% setdiff(keep_o, sp$organism)]))
  }
  gene_level[, `:=`(organism = factor(as.character(organism)), org_n = factor(as.character(org_n)))]
  # id_up / sym_up only where they differ from gene_id / symbol (fewer strings to read); hashes for the lookups
  stored <- data.table::copy(gene_level)
  stored[, `:=`(h_id = ortholog_key_hash(id_up), h_sym = ortholog_key_hash(sym_up))]
  stored[id_up == gene_id, id_up := NA_character_]
  stored[!is.na(symbol) & sym_up == symbol, sym_up := NA_character_]
  data.table::setcolorder(stored, c("organism", "org_n", "rfp", "rna", "h_id", "h_sym", "gene_id", "symbol", "id_up", "sym_up"))
  fst::write_fst(stored, file.path(out_dir, ortholog_species_index_gene_file), compress = 50)
  value <- list(version = ortholog_species_index_version, built_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
                species = sp[order(organism)], inputs = inputs, errors = errors,
                ribocrypt = as.character(utils::packageVersion("RiboCrypt")))
  tmp <- paste0(path, ".tmp")
  qs2::qs_save(value, tmp)
  file.rename(tmp, path)
  data.table::fwrite(sp, file.path(out_dir, "ortholog_species_index_species.csv"))
  invisible(path)
}

#' Index row, transcript rows, inputs and coding-locus store of one organism
#' @keywords internal
ortholog_index_build_one <- function(organism, rows, exps_dir, out_dir, loci = TRUE, exp_names = character()) {
  org <- organism
  read_exp <- function(x) rc_read_experiment(x, in.dir = exps_dir, validate = FALSE, output.env = new.env())
  dfs <- stats::setNames(lapply(rows$experiment, read_exp), rows$modality)
  df <- dfs$RFP
  txdb <- path.expand(df@txdb); fasta <- path.expand(df@fafile); ref_dir <- dirname(txdb)
  existing <- function(p) { p <- p[!is.na(p) & nzchar(p)]; if (length(p) && file.exists(p[1])) p[1] else NA_character_ }
  folder <- gsub("[^A-Za-z0-9._-]+", "_", gsub(" ", "_", org))
  row <- data.table::data.table(organism = org, folder = basename(ref_dir), reference_dir = ref_dir,
                                collection = { cn <- paste0("all_samples-", gsub(" ", "_", org)); if (cn %in% exp_names) cn else NA_character_ },
                                txdb = txdb, gtf = existing(sub("\\.db$", "", txdb)), fasta = fasta,
                                fai = existing(paste0(fasta, ".fai")),
                                symbols = existing(file.path(ref_dir, "gene_symbol_tx_table.fst")),
                                primary_isoforms = existing(file.path(ref_dir, "primary_isoforms.csv")),
                                species_info = existing(file.path(ref_dir, "species_info.csv")))
  # ortholog table product of the collection (symlink to the shared table) and its precomputed ready table
  prod <- if (!is.na(row$collection)) file.path(dirname(ORFik::resFolder(df)), row$collection, "app_products") else NA_character_
  row[, `:=`(ortholog_table = existing(file.path(prod, "ortholog_table.fst")),
             ortholog_table_ready = existing(file.path(prod, "ortholog_table_ready.qs2")))]
  counts <- list()
  for (m in names(ortholog_modality_suffix)) {
    d <- dfs[[m]]
    row[, (paste0("exp_", m)) := if (is.null(d)) NA_character_ else ORFik::name(d)]
    bw <- if (is.null(d)) character() else tryCatch(unlist(ORFik::filepath(d, "bigwig", suffix_stem = c("_pshifted", ""))),
                                                    error = function(e) character())
    row[, (paste0("bigwig_fwd_", m)) := if (length(bw) >= 1) bw[1] else NA_character_]
    row[, (paste0("bigwig_rev_", m)) := if (length(bw) >= 2) bw[2] else NA_character_]
    cov <- if (is.null(d)) NA_character_ else tryCatch(existing(unlist(ORFik::filepath(d, "cov"))), error = function(e) NA_character_)
    row[, (paste0("covrle_", m)) := cov]
    ct <- if (is.null(d)) NA_character_ else existing(file.path(ORFik::QCfolder(d), "countTable_cds.qs"))
    row[, (paste0("counts_cds_", m)) := ct]
    if (!is.na(ct)) counts[[m]] <- tryCatch({
      se <- ORFik::countTable(d, "cds", type = "summarized")
      v <- rowSums(as.matrix(SummarizedExperiment::assay(se)))
      data.table::data.table(tx = names(v), count = as.numeric(v))
    }, error = function(e) NULL)
  }
  s <- suppressMessages(ORFik::symbols(df))
  genes <- if (nrow(s)) {
    unique(data.table::data.table(gene_id = s$ensembl_gene_id, symbol = s$external_gene_name, tx = s$ensembl_tx_name))
  } else {
    tx <- GenomicFeatures::transcripts(ORFik::loadTxdb(df), columns = c("gene_id", "tx_name"))
    data.table::data.table(gene_id = unlist(tx$gene_id), symbol = NA_character_, tx = tx$tx_name)
  }
  primary <- if (!is.na(row$primary_isoforms)) data.table::fread(row$primary_isoforms, select = "tx_name")$tx_name else character()
  genes[, primary := tx %in% primary]
  genes[, rfp_cds := if (!is.null(counts$RFP)) counts$RFP$count[match(tx, counts$RFP$tx)] else NA_real_]
  genes[, rna_cds := if (!is.null(counts$RNA)) counts$RNA$count[match(tx, counts$RNA$tx)] else NA_real_]
  dir.create(file.path(out_dir, "genes"), showWarnings = FALSE)
  fgenes <- file.path("genes", paste0(folder, "_genes.fst"))
  fst::write_fst(genes, file.path(out_dir, fgenes), compress = 50)
  row[, genes_file := fgenes]
  gene_level <- ortholog_index_gene_level(cbind(organism = org, genes))
  row[, `:=`(n_genes = data.table::uniqueN(genes$gene_id), n_tx = nrow(genes), n_symbols = sum(!is.na(genes$symbol)),
             rfp_total_cds = if (!is.null(counts$RFP)) sum(counts$RFP$count) else NA_real_,
             loci_tx = NA_character_, loci_exons = NA_character_, n_coding_tx = NA_integer_)]
  row[, loci_error := NA_character_]
  if (loci) {
    # a broken genome / annotation only costs the store (the organism then uses the slow path for its loci)
    store <- tryCatch(ortholog_index_loci_store(df), error = function(e) conditionMessage(e))
    if (is.character(store)) {
      row[, loci_error := store]
    } else {
      ftx <- file.path("loci", paste0(folder, "_tx.fst")); fex <- file.path("loci", paste0(folder, "_exons.fst"))
      fst::write_fst(store$tx, file.path(out_dir, ftx), compress = 50)
      fst::write_fst(store$exons, file.path(out_dir, fex), compress = 50)
      row[, `:=`(loci_tx = ftx, loci_exons = fex, n_coding_tx = nrow(store$tx))]
    }
  }
  in_paths <- unique(stats::na.omit(c(txdb, row$symbols, row$primary_isoforms, unlist(row[, grep("^counts_cds_", names(row)), with = FALSE]))))
  inputs <- data.table::data.table(organism = org, path = in_paths, mtime = as.numeric(file.mtime(in_paths)))
  list(row = row, gene_level = gene_level, inputs = inputs)
}

#' Coding-locus store of one organism (annotation path of ortholog_gene_loci() for every coding transcript)
#' @return list(tx = data.table(tx, cds_start, cds_end, n_codons, protein, exon_from, exon_to),
#'  exons = data.table(seqnames, start, end, strand)), transcripts in annotation (cds) order
#' @keywords internal
ortholog_index_loci_store <- function(df) {
  cds <- ORFik::loadRegion(df, "cds")
  mrna <- ORFik::loadRegion(df, "mrna", names.keep = names(cds))[names(cds)]
  start_gr <- ORFik::startSites(cds, asGR = TRUE, is.sorted = TRUE)
  cds_start <- GenomicRanges::start(ORFik::pmapToTranscriptF(start_gr, mrna))
  seqs <- as.character(ORFik::txSeqsFromFa(mrna, df, is.sorted = TRUE))
  cds_end <- cds_start + sum(BiocGenerics::width(cds)) - 1L
  prot <- ortholog_translate(unname(seqs), cds_start, cds_end)
  ex <- unlist(mrna, use.names = FALSE)
  n <- lengths(mrna)
  to <- cumsum(n); from <- to - n + 1L
  list(tx = data.table::data.table(tx = names(cds), cds_start = as.integer(cds_start), cds_end = as.integer(cds_end),
                                   n_codons = as.integer((cds_end - cds_start + 1L) %/% 3L), protein = prot,
                                   exon_from = as.integer(from), exon_to = as.integer(to)),
       exons = data.table::data.table(seqnames = factor(as.character(GenomicRanges::seqnames(ex))),
                                      start = GenomicRanges::start(ex), end = GenomicRanges::end(ex),
                                      strand = factor(as.character(GenomicRanges::strand(ex)))))
}
