# Ortholog view (app v2, single-locus level): one gene of a reference organism next to its
# orthologs in other organisms that have merged tracks (all_merged-<Organism>[_disome|_RNA|_SSU]).
# Signal per codon is placed on the codon axis of the reference protein through a global protein
# alignment (BLOSUM62, gap opening 10, extension 0.5; paper Fig. 2E, Methods "XBP1u heatmap").
# Pure helpers first (tested in test_ortholog.R), then the I/O layer (annotation, sequences,
# bigWig coverage) with a bounded in-memory cache, then the plotly figure.

# Suffix of the merged experiment of each modality, in display order
ortholog_modality_suffix <- c(disome = "_disome", RFP = "", RNA = "_RNA", SSU = "_SSU")

#' Merged-track experiments per organism and modality
#' @param exp_names character, experiment names (all_exp$name)
#' @param organisms character, organisms (scientific names, all_exp$organism)
#' @return data.table(organism, modality, experiment); only organisms with an RFP track
#' @keywords internal
ortholog_species_table <- function(exp_names, organisms) {
  organisms <- sort(unique(organisms[!is.na(organisms) & nzchar(organisms)]))
  dt <- data.table::CJ(organism = organisms, modality = names(ortholog_modality_suffix),
                       sorted = FALSE)
  dt[, experiment := paste0("all_merged-", gsub(" ", "_", organism),
                            ortholog_modality_suffix[modality])]
  dt <- dt[experiment %in% exp_names]
  dt[organism %in% dt[modality == "RFP"]$organism]
}

ortholog_norm_organism <- function(x) tolower(gsub("[ _]+", "_", trimws(x)))

# Hub organisms for indirect ortholog routes: vertebrate hubs + kingdom hubs of the DIAMOND RBH layer
# (fungi -> S. cerevisiae, plants -> A. thaliana, bacteria -> E. coli)
ortholog_default_hubs <- c("homo_sapiens", "mus_musculus", "saccharomyces_cerevisiae", "arabidopsis_thaliana",
                           "escherichia_coli")

#' Kingdom group of an organism (animals, fungi, plants, prokaryotes), matching the kingdom hubs
#'
#' By genus; override or extend with options(RiboCrypt.ortholog_kingdoms = c(genus_or_organism = "fungi")).
#' Genera not listed are treated as animals.
#' @param x character, scientific name(s)
#' @return character kingdom group
#' @keywords internal
ortholog_kingdom <- function(x) {
  genus_of <- list(
    fungi = c("saccharomyces", "schizosaccharomyces", "candida", "neurospora", "aspergillus", "kluyveromyces",
              "cryptococcus", "fusarium", "magnaporthe", "pichia", "komagataella", "yarrowia"),
    plants = c("arabidopsis", "oryza", "zea", "solanum", "glycine", "nicotiana", "triticum", "hordeum", "brassica",
               "physcomitrium", "physcomitrella", "marchantia", "chlamydomonas", "sorghum", "medicago"),
    prokaryotes = c("escherichia", "bacillus", "salmonella", "mycobacterium", "pseudomonas", "staphylococcus",
                    "streptococcus", "vibrio", "helicobacter", "listeria", "clostridium", "synechocystis"))
  extra <- getOption("RiboCrypt.ortholog_kingdoms")
  n <- ortholog_norm_organism(x)
  genus <- sub("_.*$", "", n)
  res <- rep("animals", length(n))
  for (k in names(genus_of)) res[genus %in% genus_of[[k]]] <- k
  if (length(extra)) {
    en <- ortholog_norm_organism(names(extra))
    for (i in seq_along(n)) {
      j <- match(n[i], en); if (is.na(j)) j <- match(genus[i], en)
      if (!is.na(j)) res[i] <- unname(extra[j])
    }
  }
  res
}

# "ortholog table" plus the table's source column (Compara116, EnsemblGenomes63-plants, DIAMOND-RBH-<hub>)
ortholog_source_label <- function(label, src) {
  ifelse(is.na(src) | !nzchar(src), label, paste0(label, ": ", src))
}

#' Read an ortholog table (options(RiboCrypt.ortholog_table =))
#'
#' Columns organism_1, gene_1, organism_2, gene_2 (gene = gene id or symbol), optional type.
#' Returned symmetric (both directions) with normalised organism names.
#' @param x data.frame, or path to a csv/tsv/fst file, or NULL
#' @return data.table(organism_a, gene_a, organism_b, gene_b, type) or NULL
#' @keywords internal
ortholog_read_table <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.character(x)) {
    x <- if (grepl("\\.fst$", x)) {
      # only the columns used (the product also has identity / score columns): ~2x faster read
      cols <- intersect(c("organism_1", "gene_1", "organism_2", "gene_2", "type", "source"), fst::metadata_fst(x)$columnNames)
      fst::read_fst(x, columns = cols, as.data.table = TRUE)
    } else data.table::fread(x)
  }
  x <- data.table::as.data.table(x)
  need <- c("organism_1", "gene_1", "organism_2", "gene_2")
  if (!all(need %in% names(x))) stop("Ortholog table needs columns: ", paste(need, collapse = ", "))
  n <- nrow(x)
  type <- rep_len(if ("type" %in% names(x)) as.character(x$type) else NA_character_, n)
  src <- rep_len(if ("source" %in% names(x)) as.character(x$source) else NA_character_, n)
  # Speed (2.4 M pairs: 30-45 s -> ~7 s, same result as unique() over the normalised string columns):
  # normalise each distinct value once, and find duplicate rows by integer codes (base hashing of one
  # complex key per row) instead of sorting six string columns.
  by_unique <- function(v, f) { u <- unique(v); f(u)[match(v, u)] }
  o1 <- by_unique(as.character(x$organism_1), ortholog_norm_organism)
  o2 <- by_unique(as.character(x$organism_2), ortholog_norm_organism)
  g1 <- by_unique(as.character(x$gene_1), toupper)
  g2 <- by_unique(as.character(x$gene_2), toupper)
  codes <- function(a, b) { lv <- unique(c(a, b)); list(match(a, lv), match(b, lv), length(lv)) }
  oc <- codes(o1, o2); gc <- codes(g1, g2)
  tc <- match(type, unique(type)); sc <- match(src, unique(src))
  no <- as.numeric(oc[[3]]); ng <- as.numeric(gc[[3]])
  # organism pair, type and source in the real part (< 2^53 for any realistic table), gene pair in the imaginary part
  small <- ((tc - 1) * max(sc, 1L) + (sc - 1)) * no * no
  if (max(small, 0) + no * no >= 2^53 || ng * ng >= 2^53) {
    keep <- !duplicated(data.table::data.table(c(o1, o2), c(g1, g2), c(o2, o1), c(g2, g1), c(type, type), c(src, src)))
  } else {
    keep <- !duplicated(complex(real = c(small + (oc[[1]] - 1) * no + oc[[2]], small + (oc[[2]] - 1) * no + oc[[1]]),
                                imaginary = c((gc[[1]] - 1) * ng + gc[[2]], (gc[[2]] - 1) * ng + gc[[1]])))
  }
  data.table::data.table(organism_a = c(o1, o2)[keep], gene_a = c(g1, g2)[keep], organism_b = c(o2, o1)[keep],
                         gene_b = c(g2, g1)[keep], type = c(type, type)[keep], table_source = c(src, src)[keep])
}

#' Candidate ortholog genes in a target organism
#'
#' First from the ortholog table (if given and it has hits), then through a hub organism (human, mouse)
#' of the table when the pair itself is absent, else (same kingdom only) the same gene symbol (case-insensitive).
#' @param gene_ids character, gene id(s) of the reference gene
#' @param ref_symbol character, symbol of the reference gene (may be NA)
#' @param ref_organism,target_organism character, scientific names
#' @param target_genes data.table(gene_id, symbol), unique genes of the target organism
#' @param table output of ortholog_read_table or NULL
#' @return data.table(gene_id, symbol, source, type)
#' @keywords internal
ortholog_candidate_genes <- function(gene_ids, ref_symbol, ref_organism, target_organism,
                                     target_genes, table = NULL) {
  hits <- target_genes[0, .(gene_id, symbol)][, `:=`(source = character(), type = character())]
  if (!is.null(table)) {
    keys <- toupper(stats::na.omit(c(gene_ids, ref_symbol)))
    # two steps: (organism_a, gene_a) uses the table index (~20 ms); with organism_b in the same
    # expression data.table scans all 4.9 M rows (~0.3 s per call, once per target and hub leg)
    t <- table[organism_a == ortholog_norm_organism(ref_organism) & gene_a %in% keys]
    t <- t[organism_b == ortholog_norm_organism(target_organism)]
    if (nrow(t)) {
      hit_id <- match(toupper(target_genes$gene_id), t$gene_b)
      hit_sym <- match(toupper(target_genes$symbol), t$gene_b)
      hit <- data.table::fcoalesce(hit_id, hit_sym)
      hits <- target_genes[!is.na(hit), .(gene_id, symbol)][, `:=`(source = ortholog_source_label("ortholog table", t$table_source[hit[!is.na(hit)]]),
                                                                    type = t$type[hit[!is.na(hit)]])]
    }
  }
  if (!nrow(hits) && !is.null(table)) {
    # No direct pair in the table (e.g. gorilla vs macaque, or a yeast species vs a plant): route through hub
    # organisms (getOption("RiboCrypt.ortholog_hubs"), kingdom hubs of the ortholog table). One hub first
    # (reference -> hub -> target), then two hubs (reference -> hub A -> hub B -> target, e.g.
    # S. paradoxus -> S. cerevisiae -> human -> gorilla). Only used when nothing else hit.
    ref_n <- ortholog_norm_organism(ref_organism); tgt_n <- ortholog_norm_organism(target_organism)
    keys <- toupper(stats::na.omit(c(gene_ids, ref_symbol)))
    hubs <- setdiff(getOption("RiboCrypt.ortholog_hubs", ortholog_default_hubs), c(ref_n, tgt_n))
    leg <- function(from, to, genes) table[organism_a == from & gene_a %in% genes][organism_b == to]  # indexed, see above
    routes <- c(lapply(hubs, function(h) h),
                unlist(lapply(hubs, function(a) lapply(setdiff(hubs, a), function(b) c(a, b))), recursive = FALSE))
    for (route in routes) {
      path <- c(ref_n, route, tgt_n); genes <- keys; last <- NULL
      for (i in seq_len(length(path) - 1L)) {
        last <- leg(path[i], path[i + 1L], genes)
        if (!nrow(last)) break
        genes <- unique(last$gene_b)
      }
      if (is.null(last) || !nrow(last)) next
      hit <- data.table::fcoalesce(match(toupper(target_genes$gene_id), last$gene_b),
                                   match(toupper(target_genes$symbol), last$gene_b))
      if (all(is.na(hit))) next
      lab <- paste0("ortholog table (via ", paste(route, collapse = " -> "), ")")
      hits <- target_genes[!is.na(hit), .(gene_id, symbol)][, `:=`(source = ortholog_source_label(lab, last$table_source[hit[!is.na(hit)]]),
                                                                    type = last$type[hit[!is.na(hit)]])]
      break
    }
  }
  # Same-symbol fallback: only when no table pair (direct or hub route) hit and both organisms share a kingdom
  # (cross-kingdom same symbols are false matches, e.g. human XBP1 vs yeast XBP1; the counterpart is HAC1)
  if (!nrow(hits) && !is.na(ref_symbol) && nzchar(ref_symbol) &&
      ortholog_kingdom(ref_organism) == ortholog_kingdom(target_organism)) {
    hits <- target_genes[!is.na(symbol) & toupper(symbol) == toupper(ref_symbol), .(gene_id, symbol)]
    hits[, `:=`(source = "same symbol", type = NA_character_)]
  }
  hits[order(gene_id)]
}

#' Merge exons separated by introns of at most max_gap nt (e.g. the 26-nt IRE1 intron of XBP1)
#' @param grl GRangesList with one transcript
#' @param max_gap integer, 0 = unchanged
#' @return GRangesList with one element, exons in transcript order
#' @keywords internal
ortholog_merge_short_introns <- function(grl, max_gap = 0L) {
  if (max_gap <= 0L) return(grl)
  gr <- grl[[1]]
  minus <- as.character(GenomicRanges::strand(gr))[1] == "-"
  red <- GenomicRanges::reduce(gr, min.gapwidth = as.integer(max_gap) + 1L)
  red <- red[order(GenomicRanges::start(red), decreasing = minus)]
  out <- GenomicRanges::GRangesList(red)
  names(out) <- names(grl)
  out
}

#' End (tx coordinate, last nt of the stop codon) of the ORF starting at cds_start
#'
#' Standard genetic code; without a stop the last complete codon is the end.
#' @param tx_seq character, transcript sequence
#' @param cds_start integer, tx coordinate of the first start codon nt
#' @keywords internal
ortholog_orf_end <- function(tx_seq, cds_start) {
  n <- (nchar(tx_seq) - cds_start + 1L) %/% 3L
  starts <- cds_start + 3L * (seq_len(n) - 1L)
  codons <- substring(tx_seq, starts, starts + 2L)
  stop <- which(codons %in% c("TAA", "TAG", "TGA"))[1]
  if (is.na(stop)) stop <- n
  cds_start + 3L * stop - 1L
}

#' Protein of an ORF on a transcript sequence (without the trailing stop)
#' @keywords internal
ortholog_translate <- function(tx_seq, cds_start, cds_end) {
  # vectorised: one translate() call for all sequences (each call builds the fuzzy genetic code, ~0.1 s)
  if (!length(tx_seq)) return(character())
  cds_end <- cds_start + 3L * ((cds_end - cds_start + 1L) %/% 3L) - 1L
  dna <- Biostrings::DNAStringSet(substr(tx_seq, cds_start, cds_end))
  unname(sub("\\*$", "", as.character(suppressWarnings(Biostrings::translate(dna, if.fuzzy.codon = "X")))))
}

ortholog_require_pwalign <- function() {
  if (!requireNamespace("pwalign", quietly = TRUE)) {
    stop("The ortholog view needs the Bioconductor package 'pwalign': BiocManager::install('pwalign')",
         call. = FALSE)
  }
}

ortholog_blosum62 <- function() {
  ortholog_require_pwalign()
  e <- new.env()
  utils::data("BLOSUM62", package = "pwalign", envir = e)
  e$BLOSUM62
}

#' Column table of a pairwise alignment
#' @param a,b character vectors (one residue or "-" per alignment column), reference and target
#' @param blosum substitution matrix (similar = positive score)
#' @return data.table(col, ref_aa, target_aa, ref_codon, target_codon, class); class is
#'  identical / similar / different / gap
#' @keywords internal
ortholog_alignment_map <- function(a, b, blosum) {
  map <- data.table::data.table(col = seq_along(a), ref_aa = a, target_aa = b)
  map[, ref_codon := ifelse(ref_aa == "-", NA_integer_, cumsum(ref_aa != "-"))]
  map[, target_codon := ifelse(target_aa == "-", NA_integer_, cumsum(target_aa != "-"))]
  pair <- map$ref_aa != "-" & map$target_aa != "-"
  ra <- ifelse(map$ref_aa %in% rownames(blosum), map$ref_aa, "X")
  ta <- ifelse(map$target_aa %in% colnames(blosum), map$target_aa, "X")
  sc <- rep(NA_real_, nrow(map))
  sc[pair] <- blosum[cbind(ra[pair], ta[pair])]
  map[, class := data.table::fifelse(!pair, "gap", data.table::fifelse(
    ref_aa == target_aa, "identical", data.table::fifelse(sc > 0, "similar", "different")))]
  map[]
}

#' Global protein alignment (BLOSUM62, gap opening 10, extension 0.5), cached per sequence pair
#' @param ref,target character, protein sequences without stop
#' @return list(map = ortholog_alignment_map(), score)
#' @keywords internal
ortholog_align <- function(ref, target, gap_opening = 10, gap_extension = 0.5) {
  ortholog_require_pwalign()
  ortholog_cached(list("align", ref, target, gap_opening, gap_extension), function() {
    al <- pwalign::pairwiseAlignment(ref, target, type = "global", substitutionMatrix = "BLOSUM62",
                                     gapOpening = gap_opening, gapExtension = gap_extension)
    a <- strsplit(as.character(pwalign::alignedPattern(al)), "")[[1]]
    b <- strsplit(as.character(pwalign::alignedSubject(al)), "")[[1]]
    list(map = ortholog_alignment_map(a, b, ortholog_blosum62()), score = pwalign::score(al))
  })
}

#' Alignment scores of one reference protein against several target proteins (choose isoform)
#' @keywords internal
ortholog_align_scores <- function(ref, targets, gap_opening = 10, gap_extension = 0.5) {
  ortholog_require_pwalign()
  if (!length(targets)) return(numeric())
  pwalign::pairwiseAlignment(targets, ref, type = "global", substitutionMatrix = "BLOSUM62",
                             gapOpening = gap_opening, gapExtension = gap_extension, scoreOnly = TRUE)
}

#' Summary of an alignment: identity, coverage, dropped insertions, weak flag
#' @param map ortholog_alignment_map() table
#' @param min_identity,min_coverage thresholds below which the alignment is marked weak
#' @keywords internal
ortholog_alignment_summary <- function(map, min_identity = 0.3, min_coverage = 0.5) {
  pairs <- map[class != "gap"]
  n_ref <- sum(map$ref_aa != "-"); n_target <- sum(map$target_aa != "-")
  first <- if (nrow(pairs)) min(pairs$col) else 0L
  last <- if (nrow(pairs)) max(pairs$col) else 0L
  identity <- if (nrow(pairs)) mean(pairs$class == "identical") else 0
  coverage <- if (n_ref) nrow(pairs) / n_ref else 0
  data.table::data.table(
    ref_aa = n_ref, target_aa = n_target, aligned = nrow(pairs), identity = identity,
    ref_coverage = coverage,
    insertions_dropped = map[ref_aa == "-" & col > first & col < last, .N],
    weak = identity < min_identity || coverage < min_coverage)
}

#' Position of reference codons on the reference axis (x = codon), with flanks
#' @keywords internal
ortholog_ref_axis <- function(n_codons, flank = 0L) {
  codon <- seq.int(1L - flank, n_codons + flank)
  data.table::data.table(x = codon, codon = codon, aligned = TRUE)
}

#' Position of target codons on the reference codon axis
#'
#' Aligned codons take the reference codon index; codons before the first and after the last
#' aligned pair (leader, unaligned N/C-termini, stop, trailer) are placed by distance to it
#' (codons beyond the reference stop are appended); internal insertions relative to the
#' reference are dropped.
#' @param map ortholog_alignment_map() table
#' @param n_codons integer, number of target codons including the stop
#' @param flank integer, codons of leader / trailer shown
#' @return data.table(x, codon, aligned)
#' @keywords internal
ortholog_target_axis <- function(map, n_codons, flank = 0L) {
  al <- map[class != "gap", .(x = ref_codon, codon = target_codon, aligned = TRUE)]
  if (!nrow(al)) return(data.table::data.table(x = integer(), codon = integer(), aligned = logical()))
  first <- al[1]; last <- al[.N]
  lead <- data.table::data.table(codon = seq.int(1L - flank, length.out = max(0L, first$codon - 1L + flank)))
  lead[, `:=`(x = first$x - (first$codon - codon), aligned = FALSE)]
  tail <- data.table::data.table(codon = seq.int(last$codon + 1L, length.out = max(0L, n_codons + flank - last$codon)))
  tail[, `:=`(x = last$x + (codon - last$codon), aligned = FALSE)]
  rbind(lead, al, tail, use.names = TRUE)[order(x)]
}

#' Signal per codon from a per-nucleotide transcript coverage vector
#'
#' Codon k covers tx nt cds_start + 3(k - 1) + 0:2; f0..f2 = signal per codon nucleotide
#' (reading frame relative to the CDS start); NA outside the transcript.
#' @keywords internal
ortholog_codon_counts <- function(cov, cds_start, codons) {
  pos <- cds_start + 3L * (codons - 1L)
  f <- vapply(0:2, function(o) {
    p <- pos + o
    v <- rep(NA_real_, length(p))
    ok <- p >= 1L & p <= length(cov)
    v[ok] <- cov[p[ok]]
    v
  }, numeric(length(codons)))
  f <- matrix(f, ncol = 3L)
  data.table::data.table(codon = codons, f0 = f[, 1], f1 = f[, 2], f2 = f[, 3], total = rowSums(f))
}

#' Per-codon track of one species and modality on the reference axis, scaled to its max CDS codon
#' @param axis ortholog_ref_axis() / ortholog_target_axis() table
#' @param counts ortholog_codon_counts() table
#' @param n_codons integer, CDS codons including the stop (scaling range)
#' @return data.table(species, modality, x, codon, aligned, f0, f1, f2, total, scaled, value);
#'  value = sqrt(scaled) (colour scale)
#' @keywords internal
ortholog_track <- function(axis, counts, n_codons, species, modality) {
  dt <- merge(axis, counts, by = "codon", all.x = TRUE, sort = FALSE)
  cds_max <- suppressWarnings(max(dt[codon >= 1L & codon <= n_codons]$total, na.rm = TRUE))
  if (!is.finite(cds_max) || cds_max <= 0) cds_max <- 1
  dt[, `:=`(species = species, modality = modality, scaled = total / cds_max)]
  dt[, value := sqrt(scaled)]
  data.table::setcolorder(dt, c("species", "modality", "x", "codon", "aligned"))
  dt[order(x)]
}

# ---- I/O layer ---------------------------------------------------------------------------------

#' Bounded in-memory cache shared by all sessions: the app's shared memory cache (store "ortholog",
#' at most max_items entries, size budget and LRU eviction of rc_mem_set())
#' @keywords internal
ortholog_cached <- function(key, compute, max_items = 4000L) {
  # 4000 (was 400): "Add all" draws ~100 species, each with resources, loci, candidates and up to four coverage
  # entries; with 400 one view evicted its own entries. Memory stays bounded by the cache's size budget.
  rc_mem_cached("ortholog", digest::digest(key, algo = "xxhash64"), compute, max_n = max_items)
}

#' Source of the ortholog table: `<collection>/app_products/ortholog_table.fst` of the reference
#' organism's collection, else options(RiboCrypt.ortholog_table =) (path or data.frame), else NULL
#' @param collection_dir character or NULL
#' @keywords internal
ortholog_table_source <- function(collection_dir = NULL) {
  x <- getOption("RiboCrypt.ortholog_table")
  p <- rc_collection_product_path(collection_dir, "ortholog_table.fst", if (is.character(x)) x)
  if (!is.null(p)) return(p)
  if (is.data.frame(x)) x else NULL
}

# Cache key of an ortholog table source: path + mtime, or a digest of a data.frame
ortholog_table_key <- function(x = ortholog_table_source()) {
  if (is.null(x)) return(NULL)
  # symlinked copies of one table share one cache entry
  if (is.character(x)) { x <- normalizePath(x, mustWork = FALSE); list(x, file.mtime(x)) } else digest::digest(x, algo = "xxhash64")
}

#' Ortholog table of a source, read once per process (shared memory cache)
#'
#' Uses the precomputed product "ortholog_table_ready" (build_ortholog_table_product()) when it is a hit
#' (~2 s), else reads and prepares the source table (ortholog_read_table(), ~7-10 s for the human table).
#' Kept in its own store ("ortholog_table"), so the at most 400 per-gene entries of the "ortholog" store
#' (loci, coverage, candidates) cannot evict it. The index on (gene_a, organism_a) that every lookup
#' (`organism_a == x & gene_a \%in\% ids`: gene card, Translon card conservation, Orthologs candidates) would
#' build on first use (~2 s for 4.9 M rows) is part of the load (stored in the product), so the first
#' visitor does not pay it. The index does not change the result of any subset.
#' @param x ortholog_table_source() value
#' @return ortholog_read_table() output or NULL (how it was loaded: ortholog_table_info())
#' @keywords internal
ortholog_table_option <- function(x = ortholog_table_source()) {
  if (is.null(x)) return(NULL)
  key <- ortholog_table_cache_key(x)
  rc_mem_cached("ortholog_table", key, function() ortholog_table_load(x, key), max_n = 4L,
                bytes = function(v) .rc_ortholog_state[[key]]$bytes)  # stored in the product: object.size() takes ~1 s
}

.rc_ortholog_state <- new.env(parent = emptyenv())
ortholog_table_cache_key <- function(x) digest::digest(list("table", ortholog_table_key(x)), algo = "xxhash64")

#' How the ortholog table of a source was last loaded (kept outside the table: an attribute on it
#' would be copied into every subset)
#' @return list(id, source = "precomputed" | "live", status, reason, built_at, path, seconds, bytes) or NULL
#' @keywords internal
ortholog_table_info <- function(x = ortholog_table_source()) {
  if (is.null(x)) return(NULL)
  .rc_ortholog_state[[ortholog_table_cache_key(x)]]
}

# ---- Precomputed ortholog table (product "ortholog_table_ready") --------------------------------

#' Register the precomputed ortholog table product (called from rc_register_default_products())
#'
#' Version = schema version of the stored value: bump it whenever ortholog_read_table()'s output or
#' ortholog_ready_build()'s layout changes, so older files are stale.
#' @keywords internal
rc_register_ortholog_products <- function() {
  rc_product_register("ortholog_table_ready", "ortholog_table_ready.qs2", version = 1L, format = "qs2",
                      schema = c(table = "data.table", index = "any", datatable = "character", bytes = "numeric"),
                      description = paste("Ortholog table as the app uses it (symmetric, normalised, deduplicated;",
                                          "factor-encoded) with its (gene_a, organism_a) index"))
  invisible()
}

# Source identity stored in the manifest: the same file seen from a processing container
# (~/livemount/Bio_data) and from the live app (~/Bio_data) has one id
ortholog_ready_params <- function(source) {
  list(source = sub("/livemount/", "/", normalizePath(path.expand(source), mustWork = FALSE), fixed = TRUE))
}

#' Directories searched for the precomputed ortholog table: options(RiboCrypt.ortholog_product_dir),
#' the source table's directory, the directory of options(RiboCrypt.ortholog_table) (staged products)
#' @keywords internal
ortholog_ready_dirs <- function(source) {
  opt <- getOption("RiboCrypt.ortholog_table")
  opt_dirs <- if (is.character(opt)) vapply(path.expand(opt), function(p) if (dir.exists(p)) p else dirname(p), "")
  d <- c(getOption("RiboCrypt.ortholog_product_dir"), dirname(path.expand(source)), unname(opt_dirs))
  d <- d[!is.na(d) & nzchar(d)]
  unique(d)
}

#' State of the precomputed ortholog table for a source (first hit of ortholog_ready_dirs())
#' @return list(status, reason, path, built_at, manifest), see rc_product_status()
#' @keywords internal
ortholog_ready_status <- function(source) {
  params <- ortholog_ready_params(source)
  first <- NULL
  for (d in ortholog_ready_dirs(source)) {
    st <- rc_product_status_dir("ortholog_table_ready", d, params = params)
    if (st$status == "hit") return(st)
    if (is.null(first) || (first$status == "miss" && st$status != "miss")) first <- st
  }
  first %||% list(status = "miss", reason = "not built", path = NA_character_, built_at = NA_character_, manifest = NULL)
}

#' Value of the precomputed ortholog table: list(table = factor-encoded ortholog_read_table() output,
#' index = its data.table index on (gene_a, organism_a), datatable = data.table version that built it)
#' @keywords internal
ortholog_ready_build <- function(source) {
  tab <- ortholog_read_table(source)
  data.table::setindexv(tab, c("gene_a", "organism_a"))
  idx <- attr(tab, "index", exact = TRUE)
  enc <- data.table::as.data.table(lapply(tab, function(v) factor(v, levels = unique(v[!is.na(v)]))))
  list(table = enc, index = idx, datatable = as.character(utils::packageVersion("data.table")),
       bytes = as.numeric(utils::object.size(tab)))
}

#' Read the precomputed ortholog table: character columns again (identical to ortholog_read_table()),
#' with the stored index when the running data.table version built it (else the index is rebuilt)
#' @keywords internal
ortholog_ready_load <- function(path) {
  o <- rc_product_read_file(path, "qs2")  # qs2: 0.7-0.9 s for the human table (readRDS of the gzip rds: 1.8 s)
  tab <- o$table
  data.table::setalloccol(tab)
  for (j in names(tab)) data.table::set(tab, j = j, value = as.character(tab[[j]]))
  if (isTRUE(getOption("datatable.auto.index", TRUE)) && nrow(tab)) {
    if (!is.null(o$index) && identical(o$datatable, as.character(utils::packageVersion("data.table")))) {
      data.table::setattr(tab, "index", o$index)
    } else data.table::setindexv(tab, c("gene_a", "organism_a"))
  }
  data.table::setattr(tab, "rc_bytes", o$bytes)
  tab
}

#' Load the ortholog table of a source: the precomputed product when it is a hit, else the live path
#' @param key NULL or the cache key under which the load information is kept (ortholog_table_info())
#' @return ortholog_read_table() output
#' @keywords internal
ortholog_table_load <- function(x, key = NULL) {
  keep <- function(info) if (!is.null(key)) assign(key, info, envir = .rc_ortholog_state)
  t0 <- proc.time()[["elapsed"]]
  st <- if (is.character(x)) ortholog_ready_status(x) else
    list(status = "miss", reason = "table given as a data.frame", path = NA_character_, built_at = NA_character_)
  info <- list(id = "ortholog_table_ready", key = NULL, source = "precomputed", status = st$status, reason = st$reason,
               built_at = st$built_at, path = st$path, seconds = NA_real_)
  if (st$status == "hit") {
    tab <- tryCatch(ortholog_ready_load(st$path), error = function(e) e)
    if (!inherits(tab, "error")) {
      info$seconds <- proc.time()[["elapsed"]] - t0
      info$bytes <- attr(tab, "rc_bytes", exact = TRUE)
      data.table::setattr(tab, "rc_bytes", NULL)
      keep(info)
      return(tab)
    }
    info$status <- "corrupt"; info$reason <- conditionMessage(tab)
  }
  tab <- ortholog_read_table(x)
  if (is.null(tab)) return(NULL)
  if (nrow(tab) && isTRUE(getOption("datatable.auto.index", TRUE))) data.table::setindexv(tab, c("gene_a", "organism_a"))
  info$source <- "live"; info$seconds <- proc.time()[["elapsed"]] - t0
  keep(info)
  tab
}

#' Build the precomputed ortholog table of the RiboCrypt app
#'
#' The app prepares the ortholog table (`ortholog_table.fst` of a collection's `app_products`, or
#' `options(RiboCrypt.ortholog_table =)`) for its lookups: both directions, normalised organism names,
#' upper-case genes, duplicates removed, plus a lookup index. For the human collection that takes
#' 7-10 s at every app start; this builder stores the ready table, and the app then loads it in 1-2 s.
#' The file (`ortholog_table_ready.qs2` with the manifest `.ortholog_table_ready.manifest.rds`)
#' records the source path, size and modification time and a schema version: when the source table
#' changes, or a new RiboCrypt version changes the layout, the app ignores the file (falls back to
#' the slow path and says so in its init log) until the product is built again.
#'
#' The app looks for the file in `options(RiboCrypt.ortholog_product_dir)`, in the source table's
#' directory, and in the directory of `options(RiboCrypt.ortholog_table)`. The app never writes it.
#' @param source character, path of the ortholog table (fst, csv or tsv with columns organism_1,
#'  gene_1, organism_2, gene_2, optional type and source)
#' @param out_dir character, directory to write to (default: next to the source table)
#' @param allow_bio_data logical, must be TRUE to write under a Bio_data directory (that data is
#'  published: the collection build step)
#' @return the path of the written file, invisibly
#' @export
#' @examples
#' \dontrun{
#' build_ortholog_table_product(
#'   "~/livemount/Bio_data/processed_data/all_samples-Homo_sapiens/app_products/ortholog_table.fst",
#'   allow_bio_data = TRUE)
#' }
build_ortholog_table_product <- function(source, out_dir = dirname(source), allow_bio_data = FALSE) {
  stopifnot(is.character(source), length(source) == 1L, file.exists(source))
  t0 <- proc.time()[["elapsed"]]
  value <- ortholog_ready_build(source)
  rc_product_write("ortholog_table_ready", value, out_dir, inputs = source, params = ortholog_ready_params(source),
                   seconds = proc.time()[["elapsed"]] - t0, allow_bio_data = allow_bio_data)
}

#' Experiments, gene symbols and primary isoforms of one organism (cached)
#' @keywords internal
ortholog_species_resources <- function(organism, species, exps_dir, index = NULL) {
  org <- organism
  rows <- species[species$organism == org]
  if (!nrow(rows)) stop("No merged tracks for ", organism)
  if (!is.null(index)) {
    # all-species index (R/ortholog_species_index.R): no experiment, symbol or primary-isoform file is read
    res <- ortholog_cached(list("resources_index", organism, rows$experiment, exps_dir, index$built_at), function()
      ortholog_index_resources(index, organism, rows, exps_dir))
    if (!is.null(res)) return(res)
  }
  ortholog_cached(list("resources", organism, rows$experiment, exps_dir), function() {
    dfs <- lapply(rows$experiment, function(x) rc_read_experiment(x, in.dir = exps_dir, validate = FALSE,
                                                                   output.env = new.env()))
    names(dfs) <- rows$modality
    s <- suppressMessages(ORFik::symbols(dfs$RFP))
    genes <- if (nrow(s)) {
      unique(data.table::data.table(gene_id = s$ensembl_gene_id, symbol = s$external_gene_name,
                                    tx = s$ensembl_tx_name))
    } else {
      tx <- GenomicFeatures::transcripts(ORFik::loadTxdb(dfs$RFP), columns = c("gene_id", "tx_name"))
      data.table::data.table(gene_id = unlist(tx$gene_id), symbol = NA_character_, tx = tx$tx_name)
    }
    primary_file <- file.path(dirname(dfs$RFP@txdb), "primary_isoforms.csv")
    primary <- if (file.exists(primary_file)) data.table::fread(primary_file, select = "tx_name")$tx_name else character()
    list(organism = organism, experiments = dfs, exp_names = stats::setNames(rows$experiment, rows$modality),
         exps_dir = exps_dir, genes = genes, gene_table = unique(genes[, .(gene_id, symbol)]), primary = primary)
  })
}

#' Coding isoforms of genes as loci (tx ranges, CDS start/end in tx coordinates, protein)
#' @param res ortholog_species_resources()
#' @param gene_ids character
#' @param retain_introns integer, merge introns of at most this many nt (0 = annotation); the ORF
#'  then runs from the annotated start to the first in-frame stop
#' @return named list of loci (one per coding transcript)
#' @keywords internal
ortholog_gene_loci <- function(res, gene_ids, retain_introns = 0L) {
  # a logical vector, not `gene_id %in% x` inside [ ]: data.table would build an auto-index on gene_id (a string sort)
  txs <- sort(unique(res$genes$tx[res$genes$gene_id %in% gene_ids]))
  if (!length(txs)) return(list())
  if (!is.null(res$loci_store) && retain_introns <= 0L) {
    # coding-locus store of the all-species index: same loci without txdb regions or the genome
    return(ortholog_cached(list("loci_store", res$organism, txs, res$loci_store), function()
      ortholog_loci_from_store(res, txs)))
  }
  ortholog_cached(list("loci", res$organism, txs, retain_introns), function() {
    df <- ortholog_res_experiment(res, "RFP")
    cds <- ORFik::loadRegion(df, "cds", names.keep = txs)
    if (!length(cds)) return(list())
    mrna <- ORFik::loadRegion(df, "mrna", names.keep = names(cds))[names(cds)]
    start_gr <- ORFik::startSites(cds, asGR = TRUE, is.sorted = TRUE)
    loci <- lapply(seq_along(cds), function(i) {
      tx <- ortholog_merge_short_introns(mrna[i], retain_introns)
      cds_start <- GenomicRanges::start(ORFik::pmapToTranscriptF(start_gr[i], tx))
      seq <- as.character(ORFik::txSeqsFromFa(tx, df, is.sorted = TRUE)[[1]])
      cds_end <- if (retain_introns > 0L) ortholog_orf_end(seq, cds_start) else cds_start + sum(BiocGenerics::width(cds[[i]])) - 1L
      g <- match(names(cds)[i], res$genes$tx)
      list(organism = res$organism, tx_id = names(cds)[i],
           gene_id = res$genes$gene_id[g], symbol = res$genes$symbol[g], tx = tx, seq = seq,
           cds_start = cds_start, cds_end = cds_end, n_codons = (cds_end - cds_start + 1L) %/% 3L,
           primary = names(cds)[i] %in% res$primary)
    })
    prot <- ortholog_translate(vapply(loci, `[[`, character(1), "seq"), vapply(loci, `[[`, numeric(1), "cds_start"),
                               vapply(loci, `[[`, numeric(1), "cds_end"))
    loci <- lapply(seq_along(loci), function(i) {
      l <- loci[[i]]; l$seq <- NULL
      append(l, list(protein = prot[i]), after = which(names(l) == "n_codons"))
    })
    names(loci) <- names(cds)
    loci
  })
}

#' Default reference isoform
#'
#' When the gene has a built-in motif (inst/motifs/known_motifs.csv, e.g. the XBP1u arrest peptide) and some
#' isoforms carry it, the choice is restricted to those isoforms (Håkon 2026-12-11: XBP1 opens on XBP1u
#' ENST00000216037 so the arrest-peptide box shows on first open). Then: primary isoform, else the longest CDS.
#' @param loci named list of loci (ortholog_gene_loci())
#' @param known ortholog_known_motifs() table, NULL or empty for no motif preference
#' @keywords internal
ortholog_default_isoform <- function(loci, known = ortholog_known_motifs()) {
  if (!length(loci)) return(NULL)
  with_motif <- ortholog_isoforms_with_motif(loci, known)
  if (length(with_motif)) {
    loci <- loci[with_motif]
    # the isoform the motif was published on (same organism, motif at its published residues), if present
    published <- attr(with_motif, "published")
    if (length(published)) return(published[1])
  }
  primary <- names(loci)[vapply(loci, function(l) isTRUE(l$primary), logical(1))]
  if (length(primary)) return(primary[1])
  names(loci)[which.max(vapply(loci, function(l) as.numeric(l$n_codons %||% 0), numeric(1)))]
}

#' Isoforms of a gene that carry one of its built-in motifs (same peptide match as ortholog_motifs_resolve())
#' @return character, names of loci (empty when the gene has no built-in motif or no isoform carries it), with
#'  attribute "published": the subset with the motif exactly at its published residues in the published organism
#' @keywords internal
ortholog_isoforms_with_motif <- function(loci, known = ortholog_known_motifs()) {
  if (!length(loci) || is.null(known) || !nrow(known)) return(character())
  sym <- toupper(as.character(loci[[1]]$symbol %||% NA_character_))
  if (!length(sym) || is.na(sym)) return(character())
  hit <- vapply(strsplit(toupper(known$gene_symbol), "|", fixed = TRUE), function(a) sym %in% trimws(a), logical(1))
  k <- known[hit & nzchar(known$peptide)]
  if (!nrow(k)) return(character())
  has <- vapply(loci, function(l) any(!is.na(vapply(k$peptide, ortholog_find_peptide, integer(1),
                                                      protein = l$protein %||% ""))), logical(1))
  published <- vapply(loci, function(l) {
    p <- l$protein %||% ""
    any(k$organism == (l$organism %||% "") & !is.na(k$start_aa) & substr(p, k$start_aa, k$end_aa) == k$peptide)
  }, logical(1))
  structure(names(loci)[has], published = names(loci)[has & published])
}

#' Candidate ortholog isoforms in a target organism, ranked by alignment score to the reference
#' @return data.table(tx_id, gene_id, symbol, source, aa, score), best first
#' @keywords internal
ortholog_target_candidates <- function(ref_locus, ref_gene_ids, target_res, retain_introns = 0L,
                                       table_source = ortholog_table_source()) {
  key <- list("candidates", ref_gene_ids, ref_locus$protein, ref_locus$symbol, ref_locus$organism,
              target_res$organism, retain_introns, ortholog_table_key(table_source))
  ortholog_cached(key, function() {
    genes <- ortholog_candidate_genes(ref_gene_ids, ref_locus$symbol, ref_locus$organism,
                                      target_res$organism, target_res$gene_table, ortholog_table_option(table_source))
    if (!nrow(genes)) return(data.table::data.table())
    loci <- ortholog_gene_loci(target_res, genes$gene_id, retain_introns)
    if (!length(loci)) return(data.table::data.table())
    prot <- vapply(loci, `[[`, character(1), "protein")
    dt <- data.table::data.table(tx_id = names(loci), gene_id = vapply(loci, `[[`, character(1), "gene_id"),
                                 aa = nchar(prot), score = ortholog_align_scores(ref_locus$protein, unname(prot)))
    dt <- merge(dt, genes[, .(gene_id, symbol, source)], by = "gene_id", sort = FALSE)
    dt[order(-score)]
  })
}

#' Per-nucleotide coverage of a merged track over one transcript (cached)
#' @keywords internal
ortholog_tx_coverage <- function(df, tx) {
  key <- list("coverage", ORFik::name(df), as.character(tx[[1]]))
  ortholog_cached(key, function() {
    paths <- ORFik::filepath(df, "bigwig", suffix_stem = c("_pshifted", ""))[[1]]
    as.numeric(ORFik::coveragePerTiling(tx, paths, as.data.table = TRUE)$count)
  })
}

#' Per-nucleotide coverage of one modality of species resources over one transcript (cached): bigWig paths of
#' the all-species index when present (no experiment read), else those of the experiment
#' @keywords internal
ortholog_res_coverage <- function(res, modality, tx) {
  tr <- res$tracks[[modality]]
  paths <- if (!is.null(tr)) stats::na.omit(tr$bigwig) else character()
  if (length(paths) < 1L || !all(file.exists(paths))) return(ortholog_tx_coverage(ortholog_res_experiment(res, modality), tx))
  key <- list("coverage", tr$experiment, as.character(tx[[1]]))  # same key as ortholog_tx_coverage()
  ortholog_cached(key, function() as.numeric(ORFik::coveragePerTiling(tx, unname(paths), as.data.table = TRUE)$count))
}

#' Read the uncached bigWig coverage of many species in parallel (forked workers), into the shared cache
#'
#' Many species ("Add all") meant one bigWig read after the other (~0.1-0.3 s each, 2-4 per species). Workers:
#' options(RiboCrypt.ortholog_cores), default min(4, cores); only with at least 4 uncached reads, never on Windows.
#' @param items list of list(res, locus)
#' @keywords internal
ortholog_prefetch_coverage <- function(items, modalities) {
  cores <- getOption("RiboCrypt.ortholog_cores", min(4L, parallel::detectCores(logical = FALSE), na.rm = TRUE))
  if (.Platform$OS.type == "windows" || !is.finite(cores) || cores < 2L) return(invisible(0L))
  jobs <- list()
  for (it in items) for (m in intersect(modalities, ortholog_res_modalities(it$res))) {
    tr <- it$res$tracks[[m]]
    paths <- if (!is.null(tr)) unname(stats::na.omit(tr$bigwig)) else character()
    if (!length(paths) || !all(file.exists(paths))) next  # experiment path: read on use
    key <- digest::digest(list("coverage", tr$experiment, as.character(it$locus$tx[[1]])), algo = "xxhash64")
    if (is.null(rc_mem_get("ortholog", key))) jobs[[length(jobs) + 1L]] <- list(key = key, tx = it$locus$tx, paths = paths)
  }
  jobs <- jobs[!duplicated(vapply(jobs, `[[`, "", "key"))]
  if (length(jobs) < 4L) return(invisible(0L))
  vals <- parallel::mclapply(jobs, function(j) tryCatch(
    as.numeric(ORFik::coveragePerTiling(j$tx, j$paths, as.data.table = TRUE)$count), error = function(e) NULL),
    mc.cores = cores, mc.preschedule = TRUE)
  n <- 0L
  for (i in seq_along(jobs)) if (is.numeric(vals[[i]])) {
    rc_mem_set("ortholog", jobs[[i]]$key, vals[[i]], max_n = 4000L); n <- n + 1L
  }
  invisible(n)
}

#' All per-codon tracks of one species on the reference axis
#' @keywords internal
ortholog_species_tracks <- function(res, locus, axis, modalities) {
  modalities <- intersect(modalities, ortholog_res_modalities(res))
  data.table::rbindlist(lapply(modalities, function(m) {
    cov <- ortholog_res_coverage(res, m, locus$tx)
    counts <- ortholog_codon_counts(cov, locus$cds_start, axis$codon)
    ortholog_track(axis, counts, locus$n_codons, res$organism, m)
  }))
}

#' Data of the ortholog view: reference + targets on the reference codon axis
#' @param ref_res,ref_locus reference resources and locus
#' @param targets list of list(res = ortholog_species_resources(), locus = locus)
#' @param modalities character, subset of names(ortholog_modality_suffix)
#' @param flank integer, leader / trailer codons shown
#' @return list(tracks, alignments (per target: map + summary), species, stops (x of each stop))
#' @keywords internal
ortholog_view_data <- function(ref_res, ref_locus, targets, modalities, flank = 20L) {
  ortholog_prefetch_coverage(c(list(list(res = ref_res, locus = ref_locus)), targets), modalities)
  ref_axis <- ortholog_ref_axis(ref_locus$n_codons, flank)
  tracks <- list(ortholog_species_tracks(ref_res, ref_locus, ref_axis, modalities))
  stops <- c(ref_locus$n_codons); alignments <- list()
  for (t in targets) {
    al <- ortholog_align(ref_locus$protein, t$locus$protein)
    axis <- ortholog_target_axis(al$map, t$locus$n_codons, flank)
    tracks[[length(tracks) + 1L]] <- ortholog_species_tracks(t$res, t$locus, axis, modalities)
    stops <- c(stops, axis[codon == t$locus$n_codons]$x)
    alignments[[t$res$organism]] <- list(map = al$map, summary = cbind(
      data.table::data.table(organism = t$res$organism, tx_id = t$locus$tx_id, symbol = t$locus$symbol,
                             score = al$score), ortholog_alignment_summary(al$map)))
  }
  species <- c(ref_locus$organism, vapply(targets, function(t) t$res$organism, character(1)))
  names(stops) <- species
  list(tracks = data.table::rbindlist(tracks), alignments = alignments, species = species,
       stops = stops, ref = ref_locus)
}

# ---- plot --------------------------------------------------------------------------------------

#' Matrix (rows = modalities of one species, columns = reference axis) for the heatmap
#' @keywords internal
ortholog_heatmap_matrix <- function(tracks, species, xs) {
  sp <- species
  d <- tracks[tracks$species == sp]
  mods <- intersect(names(ortholog_modality_suffix), unique(d$modality))
  z <- matrix(NA_real_, nrow = length(mods), ncol = length(xs), dimnames = list(mods, xs))
  text <- matrix("no aligned residue", nrow = length(mods), ncol = length(xs), dimnames = dimnames(z))
  for (i in seq_along(mods)) {
    r <- d[modality == mods[i] & !is.na(total)]
    j <- match(r$x, xs)
    z[i, j] <- r$value
    text[i, j] <- sprintf("%s %s<br>codon %d%s<br>signal %s (%.0f%% of max CDS codon)",
                          species, mods[i], r$codon, ifelse(r$aligned, "", " (not aligned)"),
                          format(r$total, big.mark = ","), 100 * r$scaled)
  }
  list(z = z, text = text)
}

#' Identity strip matrix: rows = target species, columns = reference codons
#' @keywords internal
ortholog_identity_matrix <- function(alignments, xs) {
  classes <- c(gap = 0, different = 1, similar = 2, identical = 3)
  z <- matrix(NA_real_, nrow = length(alignments), ncol = length(xs),
              dimnames = list(names(alignments), xs))
  for (i in seq_along(alignments)) {
    m <- alignments[[i]]$map[!is.na(ref_codon)]
    z[i, match(m$ref_codon, xs)] <- classes[m$class]
  }
  z
}

#' Plotly figure of the ortholog view
#' @param data ortholog_view_data()
#' @param frames logical, add frame-coloured stacked RFP bars per species
#' @param is_cellphone logical, smaller figure on phones (all traces are SVG, no WebGL)
#' @param motifs ortholog_motifs_resolve() table or NULL: a motif row (boxes, e.g. the XBP1u arrest peptide) on top
#' @return plotly figure; its height (px) is in fig$height
#' @keywords internal
ortholog_plot <- function(data, frames = FALSE, is_cellphone = FALSE, motifs = NULL) {
  tracks <- data$tracks
  xs <- seq.int(min(tracks$x), max(tracks$x))
  colorscale <- list(c(0, "#ffffff"), c(1, "#0b2559"))
  ink <- "#253f47"; muted <- "#74888a"
  label <- function(x) sub("^(\\w)\\w* (\\w+)$", "\\1. \\2", x)
  # many species (e.g. "Add all"): rows are labelled "<species> <track>" on the y ticks instead of a
  # rotated title per panel (titles of thin panels overlap), and the row height shrinks (below).
  # Phones always label the rows (a rotated title next to the tick labels leaves no room for the tracks).
  compact <- length(data$species) > getOption("RiboCrypt.ortholog_compact_species", 8L)
  row_labels <- compact || is_cellphone
  tick_size <- if (is_cellphone) 10 else 11
  panels <- list(); rows <- numeric(); kind <- character()
  if (!is.null(motifs) && nrow(motifs)) {
    mp <- ortholog_motif_panel(motifs, xs, is_cellphone)
    panels[[1L]] <- mp$panel; rows <- mp$lanes; kind <- "motif"
  }
  for (s in data$species) {
    h <- ortholog_heatmap_matrix(tracks, s, xs)
    k <- nrow(h$z)
    p <- plotly::plot_ly(x = xs, y = seq_len(k) - 1L, z = h$z, text = h$text, type = "heatmap",
                         hoverinfo = "text", colorscale = colorscale, zmin = 0, zmax = 1,
                         # phones: no colour bar (it took a third of the width; the hover gives the value)
                         showscale = s == data$species[1] && !is_cellphone,
                         colorbar = list(title = list(text = "sqrt(signal / max)", side = "top", font = list(size = 11, color = muted)),
                                         lenmode = "pixels", len = 150, thickness = 12, y = 1, yanchor = "top", outlinewidth = 0,
                                         tickvals = c(0, 0.5, 1), tickfont = list(size = 10, color = muted)))
    stop_x <- data$stops[[s]] + 0.5
    p <- plotly::add_trace(p, x = c(0.5, NA, stop_x, stop_x), y = c(-0.5, NA, -0.5, k - 0.5),
                           type = "scatter", mode = "lines", inherit = FALSE, hoverinfo = "skip",
                           showlegend = FALSE, line = list(color = "black", width = 1.5))
    p <- plotly::add_trace(p, x = c(0.5, 0.5), y = c(-0.5, k - 0.5), type = "scatter", mode = "lines",
                           inherit = FALSE, hoverinfo = "skip", showlegend = FALSE,
                           line = list(color = "black", width = 1, dash = "dot"))
    p <- plotly::layout(p, yaxis = list(tickvals = seq_len(k) - 1L,
                                        ticktext = if (row_labels) paste0("<i>", label(s), "</i> ", rownames(h$z)) else rownames(h$z),
                                        tickfont = list(size = tick_size, color = ink), ticks = "",
                                        title = list(text = if (row_labels) "" else paste0("<i>", label(s), "</i>"),
                                                     font = list(size = 13, color = ink)), zeroline = FALSE,
                                        showgrid = FALSE, autorange = "reversed"))
    panels[[length(panels) + 1L]] <- p; rows <- c(rows, k); kind <- c(kind, "track")
    if (frames && "RFP" %in% rownames(h$z)) {
      d <- tracks[species == s & modality == "RFP" & !is.na(total)]
      cds_max <- max(d[codon >= 1 & codon <= max(1, data$stops[[s]])]$total, 1)
      cols <- frame_color_themes("R")
      f <- plotly::plot_ly()
      for (fr in 0:2) {
        f <- plotly::add_bars(f, x = d$x, y = d[[paste0("f", fr)]] / cds_max, marker = list(color = cols[fr + 1L]),
                              name = paste0("frame ", fr), legendgroup = paste0("frame", fr),
                              showlegend = s == data$species[1], hoverinfo = "x+y")
      }
      f <- plotly::layout(f, yaxis = list(title = list(text = paste0("<i>", label(s), "</i> RFP"), font = list(size = 11, color = ink)),
                                          showgrid = FALSE, tickfont = list(size = 10, color = muted)))
      panels[[length(panels) + 1L]] <- f; rows <- c(rows, 2); kind <- c(kind, "frames")
    }
  }
  if (length(data$alignments)) {
    z <- ortholog_identity_matrix(data$alignments, xs)
    strip <- plotly::plot_ly(x = xs, y = seq_len(nrow(z)) - 1L, z = z, type = "heatmap", showscale = FALSE,
                             zmin = 0, zmax = 3, hovertemplate = "codon %{x}: %{z}<extra></extra>", ygap = 1,
                             colorscale = list(c(0, "#ffffff"), c(0.33, "#ffffff"), c(0.34, "#d9d9d9"),
                                               c(0.66, "#9e9e9e"), c(0.67, "#9e9e9e"), c(1, "#252525")))
    strip <- plotly::layout(strip, yaxis = list(tickvals = seq_len(nrow(z)) - 1L, autorange = "reversed", ticks = "",
                                                ticktext = paste0("<i>", label(rownames(z)), "</i> identity"), showgrid = FALSE,
                                                tickfont = list(size = tick_size, color = ink)))
    panels[[length(panels) + 1L]] <- strip; rows <- c(rows, nrow(z)); kind <- c(kind, "identity")
  }
  # Sizes in pixels: a track row is `unit` high, an identity row `id_row`, panels are `gap` apart. Few species: tall rows;
  # many (compact): the stack is kept near 1600 px (phones 1100) with rows of at least 20 px (phones 15), so the labels
  # (11 px) never touch and the gaps stay smaller than the rows they separate.
  n_track_rows <- sum(rows[!kind %in% c("identity", "motif")])
  unit <- if (is_cellphone) 45 else 60
  if (compact) unit <- max(if (is_cellphone) 15 else 20, min(if (is_cellphone) 26 else 34, (if (is_cellphone) 1100 else 1600) / max(1, n_track_rows)))
  id_row <- if (compact) (if (is_cellphone) 12 else 14) else max(14, 0.4 * unit)
  gap <- if (compact) 7 else if (is_cellphone) 10 else 14
  px <- ifelse(kind == "identity", rows * id_row, rows * unit)
  px[kind == "motif"] <- rows[kind == "motif"] * (if (is_cellphone) 24 else 28)
  if (any(kind == "identity")) px[kind == "identity"] <- px[kind == "identity"] + (if (compact) 0 else 0.3 * unit)
  top <- 24; bottom <- if (is_cellphone) 46 else 52
  # plotly::subplot() cuts `margin` (a fraction of the figure) from both sides of every inner panel edge
  share <- px + gap; share[c(1, length(share))] <- share[c(1, length(share))] - gap / 2
  if (length(share) == 1L) share <- px
  area <- sum(share)
  fig <- plotly::subplot(panels, nrows = length(panels), shareX = TRUE, titleY = TRUE,
                         heights = share / area, margin = if (length(panels) > 1L) (gap / 2) / area else 0)
  ref_label <- paste0("Codon of <i>", label(data$species[1]), "</i> ", data$ref$tx_id,
                      if (is_cellphone) "" else " (leader and trailer not aligned)")
  fig <- plotly::layout(fig, barmode = "stack", bargap = 0, plot_bgcolor = "#edf1f0", paper_bgcolor = "#ffffff",
                 font = list(color = ink),
                 xaxis = list(title = list(text = ref_label, font = list(size = if (is_cellphone) 11 else 12, color = muted)),
                              zeroline = FALSE, showgrid = FALSE, tickangle = 0, nticks = if (is_cellphone) 5 else 10,
                              tickfont = list(size = 11, color = muted), ticks = "outside", ticklen = 3, tickcolor = "#c3d2ce"),
                 legend = list(orientation = "h", y = 1, yanchor = "bottom", x = 0, font = list(size = 11)),
                 margin = list(l = 10, r = if (is_cellphone) 6 else 10, t = top, b = bottom))
  fig$height <- round(top + bottom + area)
  fig
}
