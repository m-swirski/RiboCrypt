# Standardized genome metadata (Data > Genomes; Håkon 2026-12-18 after a request from GENCODE/Ensembl): one row per
# reference folder with the assembly accession (GCA_ / GCF_ with version) and name of the genome we actually used, the
# annotation source + release + file + date, taxonomy and links (NCBI Assembly, ENA, Ensembl / NCBI FTP).
#
# Stored product (written by inst/scripts/build_genome_metadata.R, read only here):
#   <ORFik ref dir>/genome_metadata/genome_metadata.csv  (pointer / symlink to a versioned genome_metadata_<date>.csv)
#   option RiboCrypt.genome_metadata = <file>: read this file instead (staging); FALSE: do not read
# The accession is derived from what the pipeline used, never from the name alone, in this order: the
# genome-build-accession line of the annotation file the experiments point to (Ensembl and NCBI write it), the
# accession recorded by add_custom_genome() (reference_source.rds) or the biomartr download record (doc_*_db_*.tsv),
# and accession-bearing file names. Sources that disagree, or none, give assembly_status "unverified" with the reason.
# GO support (per genome: GO store coverage from <ref>/gene_sets/go/SOURCE.txt) is read live by the page.

#' Columns of the genome metadata table
#' @keywords internal
rc_genome_metadata_columns <- function() {
  c("folder", "organism", "common_name", "assembly_accession", "assembly_accession_genbank", "assembly_accession_refseq",
    "assembly_pair", "assembly_name", "assembly_status", "assembly_evidence", "assembly_level", "refseq_category", "assembly_date",
    "annotation_source", "annotation_release", "annotation_file", "annotation_date", "genome_file",
    "taxid", "kingdom", "group", "lineage", "strain", "composite_parts",
    "assembly_url", "ena_url", "annotation_url", "ncbi_ftp_url",
    "go_genes", "go_annotated", "go_annotated_pct", "go_sources", "go_ontology", "go_written", "notes", "built")
}

#' Normalised assembly accessions in a character vector ("NCBI_Assembly:GCF_000001405.39" -> "GCF_000001405.39")
#' @param x character
#' @param versioned only accessions with a version
#' @return character, unique accessions found (possibly empty)
#' @keywords internal
rc_assembly_accessions <- function(x, versioned = TRUE) {
  x <- x[!is.na(x)]
  if (!length(x)) return(character())
  pat <- if (versioned) "GC[AF]_[0-9]{9}\\.[0-9]+" else "GC[AF]_[0-9]{9}(\\.[0-9]+)?"
  unique(unlist(regmatches(x, gregexpr(pat, x))))
}

#' Header of a GTF / GFF file as a named character vector ("#!genome-build GRCh38.p13" -> c("genome-build" = "GRCh38.p13"))
#' @param file annotation file
#' @param n lines read
#' @return named character (empty when the file is missing or has no key-value header)
#' @keywords internal
rc_annotation_header <- function(file, n = 60L) {
  if (length(file) != 1L || is.na(file) || !file.exists(file)) return(character())
  l <- tryCatch(readLines(file, n = n, warn = FALSE), error = function(e) character())
  l <- l[validUTF8(l)]
  l <- l[startsWith(l, "#")]
  l <- sub("^#[#!]*", "", l)
  l <- l[grepl("^[A-Za-z][A-Za-z0-9_-]*[ \t]+\\S", l)]
  if (!length(l)) return(character())
  key <- sub("[ \t].*$", "", l); val <- trimws(sub("^\\S+[ \t]+", "", l))
  ok <- !duplicated(key)
  stats::setNames(val[ok], key[ok])
}

#' Ensembl release of an Ensembl annotation file name ("Homo_sapiens.GRCh38.108_ensembl.gtf" -> "108")
#' @param file file name
#' @keywords internal
rc_ensembl_release <- function(file) {
  b <- basename(file)
  m <- regmatches(b, regexec("\\.([0-9]{2,3})\\.?_?(ensembl)?\\.(gtf|gff3?)(\\.gz)?$", b))
  vapply(m, function(x) if (length(x)) x[2] else NA_character_, character(1))
}

#' Ensembl Genomes division of a species group (species_info.csv group / kingdom)
#' @keywords internal
rc_ensembl_division <- function(group, kingdom = NA_character_) {
  g <- tolower(paste(group, kingdom))
  ifelse(grepl("plant", g), "plants", ifelse(grepl("fung", g), "fungi", ifelse(grepl("bacteri|archae", g), "bacteria",
    ifelse(grepl("protist", g), "protists", "metazoa"))))
}

#' Annotation source of an annotation file: "Ensembl", "Ensembl Genomes (<division>)", "NCBI RefSeq", "NCBI GenBank",
#' or the label of a custom reference
#' @param file annotation file
#' @param header rc_annotation_header() of the file
#' @param fasta_header first line of the genome FASTA
#' @param group,kingdom species_info.csv fields (Ensembl Genomes division)
#' @param source_label reference_source.rds source_label or NA
#' @return list(source, release, date, division, ensembl_species)
#' @keywords internal
rc_annotation_source <- function(file, header = character(), fasta_header = NA_character_, group = NA_character_,
                                 kingdom = NA_character_, source_label = NA_character_) {
  h <- function(k) if (k %in% names(header)) header[[k]] else NA_character_
  if (length(file) != 1L || is.na(file)) return(list(source = NA_character_, release = NA_character_, date = NA_character_,
                                                     division = NA_character_, ensembl_species = NA_character_))
  b <- basename(file)
  rel <- rc_ensembl_release(b)
  ens_fa <- !is.na(fasta_header) && grepl("^>\\S+ dna(_sm|_rm)?:", fasta_header)
  is_ens <- !is.na(rel) && (grepl("_ensembl\\.", b) || !is.na(h("genebuild-last-updated")) || ens_fa)
  out <- list(source = NA_character_, release = NA_character_, date = NA_character_, division = NA_character_,
              ensembl_species = NA_character_)
  if (is_ens) {
    r <- as.integer(rel)
    out$release <- rel
    out$ensembl_species <- tolower(sub("\\..*$", "", b))
    if (r >= 70L) out$source <- "Ensembl" else {
      out$division <- rc_ensembl_division(group, kingdom)
      out$source <- paste0("Ensembl Genomes (", out$division, ")")
    }
    out$date <- h("genebuild-last-updated")
    return(out)
  }
  acc <- rc_assembly_accessions(c(h("genome-build-accession"), b))
  ncbi <- grepl("NCBI", paste(h("processor"), h("annotation-source"), h("genome-build-accession"))) ||
    grepl("_genomic(_refseq|_genbank|_ncbi)?\\.(gtf|gff3?)$", b)
  if (ncbi && length(acc)) {
    out$source <- if (startsWith(acc[1], "GCF_")) "NCBI RefSeq" else "NCBI GenBank"
    as <- h("annotation-source")
    if (!is.na(as)) out$release <- as
    out$date <- h("annotation-date")
    return(out)
  }
  out$source <- if (!is.na(source_label) && nzchar(source_label)) paste0("Custom: ", source_label) else "Custom"
  out$date <- h("annotation-date")
  out
}

#' Resolve the assembly accession of a reference from its evidence
#' @param candidates data.frame(source, accession): accessions found per evidence source, the annotation header first
#' @param build assembly name in the annotation header (genome-build) or NA
#' @param fasta_build assembly name in the genome FASTA header (Ensembl "chromosome:GRCh38:..."), or NA
#' @param ncbi NULL or the NCBI record table (rc_genome_metadata_build()); a primary accession missing there is unverified
#' @return list(accession, status, evidence)
#' @keywords internal
rc_genome_assembly_resolve <- function(candidates, build = NA_character_, fasta_build = NA_character_, ncbi = NULL) {
  cand <- as.data.frame(candidates, stringsAsFactors = FALSE)
  cand <- cand[!is.na(cand$accession) & nzchar(cand$accession), , drop = FALSE]
  if (!nrow(cand)) return(list(accession = NA_character_, status = "unverified",
    evidence = "no assembly accession in the annotation header, reference_source.rds, download record or file names"))
  acc <- unique(cand$accession)
  primary <- cand$accession[1]
  base <- function(x) sub("^GC[AF]_([0-9]{9})\\..*$", "\\1", x)
  ev <- paste0(primary, " from ", paste(unique(cand$source[cand$accession == primary]), collapse = " + "))
  other <- setdiff(acc, primary)
  # a GCA/GCF twin of the same assembly (same number) agrees; a different number or version of the same type conflicts
  pair <- other[base(other) == base(primary) & substr(other, 1, 3) != substr(primary, 1, 3)]
  conflict <- setdiff(other, pair)
  if (length(conflict)) return(list(accession = primary, status = "unverified", evidence = paste0(ev, "; conflicting ",
    paste(conflict, "from", cand$source[match(conflict, cand$accession)], collapse = ", "))))
  if (length(pair)) ev <- paste0(ev, "; paired ", paste(pair, collapse = ", "))
  # Ensembl writes the build name into FASTA headers with '#' etc. replaced and may prefix it ("PomBase ASM294v2")
  strip <- function(x) gsub("[^a-z0-9]", "", tolower(sub("\\.p[0-9]+$", "", x)))
  if (!is.na(fasta_build) && !is.na(build) && !grepl(strip(fasta_build), strip(build), fixed = TRUE) &&
      !grepl(strip(build), strip(fasta_build), fixed = TRUE) && !grepl("^GC[AF]_", fasta_build))
    return(list(accession = primary, status = "unverified",
                evidence = paste0(ev, "; genome FASTA assembly '", fasta_build, "' differs from annotation build '", build, "'")))
  if (!is.null(ncbi) && nrow(ncbi)) {
    if (!primary %in% ncbi$accession) return(list(accession = primary, status = "unverified",
      evidence = paste0(ev, "; no NCBI Assembly record found")))
    ev <- paste0(ev, "; NCBI Assembly record")
  }
  list(accession = primary, status = "verified", evidence = ev)
}

#' Assembly name in an Ensembl genome FASTA header (">1 dna:chromosome chromosome:GRCh38:1:1:248956422:1 REF" -> "GRCh38")
#' @keywords internal
rc_fasta_assembly <- function(fasta_header) {
  if (length(fasta_header) != 1L || is.na(fasta_header) || !validUTF8(fasta_header)) return(NA_character_)
  m <- regmatches(fasta_header, regexec("^>\\S+ dna(_sm|_rm)?:\\S+ [A-Za-z_]+:([^:]+):", fasta_header))[[1]]
  if (length(m)) m[3] else NA_character_
}

#' NCBI FTP directory of an assembly accession (the accession's prefix directory, or the exact directory from a URL)
#' @keywords internal
rc_ncbi_ftp_dir <- function(accession, known = NA_character_) {
  out <- rep(NA_character_, length(accession))
  ok <- !is.na(accession) & grepl("^GC[AF]_[0-9]{9}", accession)
  n <- substr(accession[ok], 5, 13)
  out[ok] <- sprintf("https://ftp.ncbi.nlm.nih.gov/genomes/all/%s/%s/%s/%s/", substr(accession[ok], 1, 3),
                     substr(n, 1, 3), substr(n, 4, 6), substr(n, 7, 9))
  k <- !is.na(known) & grepl("^(https?|ftp)://ftp\\.ncbi\\.nlm\\.nih\\.gov/genomes/all/", known)
  out[k] <- paste0(sub("^ftp://", "https://", sub("/+$", "", known[k])), "/")
  out
}

#' Links of a genome row: NCBI Assembly, ENA, annotation (Ensembl / Ensembl Genomes FTP release directory, NCBI FTP)
#' @param accession primary accession; genbank GCA_ accession (ENA)
#' @param src rc_annotation_source() result; ftp NCBI FTP directory (rc_ncbi_ftp_dir)
#' @param annotation_url_known an http(s) URL the annotation was downloaded from, or NA
#' @return list(assembly_url, ena_url, annotation_url)
#' @keywords internal
rc_genome_links <- function(accession, genbank, src, ftp = NA_character_, annotation_url_known = NA_character_) {
  asm <- if (!is.na(accession) && grepl("^GC[AF]_", accession))
    paste0("https://www.ncbi.nlm.nih.gov/datasets/genome/", accession, "/") else NA_character_
  ena <- if (!is.na(genbank) && startsWith(genbank, "GCA_")) paste0("https://www.ebi.ac.uk/ena/browser/view/", genbank) else NA_character_
  ann <- NA_character_
  if (!is.na(src$source) && src$source == "Ensembl")
    ann <- sprintf("https://ftp.ensembl.org/pub/release-%s/gtf/%s/", src$release, src$ensembl_species)
  else if (!is.na(src$source) && startsWith(src$source, "Ensembl Genomes"))
    ann <- if (identical(src$division, "bacteria")) sprintf("https://ftp.ensemblgenomes.ebi.ac.uk/pub/bacteria/release-%s/gtf/", src$release)
           else sprintf("https://ftp.ensemblgenomes.ebi.ac.uk/pub/%s/release-%s/gtf/%s/", src$division, src$release, src$ensembl_species)
  else if (!is.na(annotation_url_known) && grepl("^https?://", annotation_url_known)) ann <- annotation_url_known
  else if (!is.na(src$source) && startsWith(src$source, "NCBI")) ann <- ftp
  list(assembly_url = asm, ena_url = ena, annotation_url = ann)
}

#' GO store metrics of a reference folder from <folder>/gene_sets/go/SOURCE.txt
#' @param ref_dir reference folder
#' @return one-row data.frame: go_genes, go_annotated, go_annotated_pct, go_sources, go_ontology, go_written (NA when no store)
#' @keywords internal
rc_genome_go_metrics <- function(ref_dir, src = NULL) {
  if (is.null(src)) src <- tryCatch(go_enrichment_store_source(ref_dir = ref_dir, option = NULL), error = function(e) NULL)
  na <- data.frame(go_genes = NA_integer_, go_annotated = NA_integer_, go_annotated_pct = NA_real_,
                   go_sources = NA_character_, go_ontology = NA_character_, go_written = NA_character_,
                   stringsAsFactors = FALSE)
  if (is.null(src) || !length(src) || !"genes" %in% names(src)) return(na)
  g <- src[["genes"]]
  num <- function(re) suppressWarnings(as.numeric(sub(re, "\\1", g)))
  genes <- num("^([0-9]+).*$"); ann <- num("^.*annotated: *([0-9]+).*$")
  srcs <- c(if (any(startsWith(names(src), "UniProt-GOA"))) "UniProt-GOA",
            if (any(startsWith(names(src), "NCBI gene2go"))) "NCBI gene2go",
            if (any(startsWith(names(src), "ortholog transfer"))) "ortholog transfer")
  data.frame(go_genes = as.integer(genes), go_annotated = as.integer(ann),
             go_annotated_pct = if (isTRUE(genes > 0)) round(100 * ann / genes, 1) else NA_real_,
             go_sources = if (length(srcs)) paste(srcs, collapse = " + ") else NA_character_,
             go_ontology = if ("GO ontology" %in% names(src)) sub("^releases/", "", src[["GO ontology"]]) else NA_character_,
             go_written = if ("written" %in% names(src)) substr(src[["written"]], 1, 10) else NA_character_,
             stringsAsFactors = FALSE)
}

#' gff / fasta paths of every experiment CSV header in a directory
#' @param exp_dir directory of experiment CSVs
#' @return data.table(experiment, gff, fasta, folder)
#' @keywords internal
rc_experiment_reference_files <- function(exp_dir) {
  files <- list.files(exp_dir, pattern = "\\.csv$", full.names = TRUE)
  rows <- lapply(files, function(f) {
    h <- tryCatch(readLines(f, n = 4L, warn = FALSE), error = function(e) character())
    get <- function(k) { l <- grep(paste0('^"?', k, '"?,'), h, value = TRUE)[1]
      if (is.na(l)) NA_character_ else gsub('"', "", strsplit(l, ",", fixed = TRUE)[[1]][2], fixed = TRUE) }
    # the gff field may name the TxDb (<gtf>.db) next to the annotation file
    list(experiment = sub("\\.csv$", "", basename(f)), gff = sub("\\.db$", "", get("gff")), fasta = get("fasta"))
  })
  x <- data.table::rbindlist(rows)
  if (!nrow(x)) return(data.table::data.table(experiment = character(), gff = character(), fasta = character(),
                                              folder = character()))
  x[, folder := basename(dirname(gff))]
  x[]
}

#' Build the genome metadata table (one row per reference folder)
#' @param ref_dir reference directory (folders with species_info.csv)
#' @param exp_dir directory of experiment CSVs (the annotation each folder's experiments point to), or NULL
#' @param folders folder names (default: every folder with species_info.csv)
#' @param ncbi NULL or data.frame of NCBI Assembly records: accession, assembly_name, genbank, refseq, assembly_level,
#'  refseq_category, submission_date, ftp_genbank, ftp_refseq
#' @param path_map named character c(from = to) applied to header paths (live container paths -> this mount)
#' @return data.table with rc_genome_metadata_columns()
#' @keywords internal
rc_genome_metadata_build <- function(ref_dir, exp_dir = NULL, folders = NULL, ncbi = NULL, path_map = NULL) {
  if (is.null(folders)) folders <- basename(dirname(list.files(ref_dir, pattern = "^species_info\\.csv$",
                                                              recursive = TRUE, full.names = TRUE)))
  folders <- folders[basename(dirname(file.path(ref_dir, folders, "x"))) == folders]
  folders <- folders[!duplicated(folders)]
  used <- if (!is.null(exp_dir)) rc_experiment_reference_files(exp_dir) else NULL
  remap <- function(p) { if (!is.null(path_map)) for (k in names(path_map)) p <- sub(k, path_map[[k]], p, fixed = TRUE); p }
  ncbi <- if (is.null(ncbi)) NULL else data.table::as.data.table(ncbi)
  rows <- lapply(folders, function(fo) {
    dir <- file.path(ref_dir, fo)
    info <- rc_species_info_read(file.path(dir, "species_info.csv"))
    iv <- function(col) if (is.null(info) || !col %in% names(info)) NA_character_ else info[[col]][1]
    notes <- character()
    # the annotation / genome the experiments use (most frequent), else outputs.rds of the folder
    gtf <- NA_character_; fa <- NA_character_
    if (!is.null(used) && nrow(used)) {
      u <- used[folder == fo & !is.na(gff)]
      if (nrow(u)) {
        tab <- sort(table(basename(u$gff)), decreasing = TRUE)
        gtf <- file.path(dir, names(tab)[1])
        if (length(tab) > 1L) notes <- c(notes, paste0("experiments use ", length(tab), " annotation files (",
                                                        paste(names(tab), collapse = ", "), "); the most used is shown"))
        f <- u$fasta[basename(u$gff) == names(tab)[1] & !is.na(u$fasta)]
        if (length(f)) fa <- file.path(dir, basename(remap(f[1])))
      }
    }
    out_rds <- file.path(dir, "outputs.rds")
    if ((is.na(gtf) || is.na(fa)) && file.exists(out_rds)) {
      o <- tryCatch(readRDS(out_rds), error = function(e) NULL)
      if (is.na(gtf) && !is.null(o) && "gtf" %in% names(o)) gtf <- file.path(dir, sub("\\.db$", "", basename(o[["gtf"]])))
      if (is.na(fa) && !is.null(o) && "genome" %in% names(o)) fa <- file.path(dir, basename(o[["genome"]]))
    }
    if (is.na(gtf)) {   # no experiment and no outputs.rds: the folder's only annotation file, if there is exactly one
      cand_gtf <- list.files(dir, pattern = "\\.(gtf|gff3?)$")
      if (length(cand_gtf) == 1L) gtf <- file.path(dir, cand_gtf)
      cand_fa <- list.files(dir, pattern = "_genomic(_refseq|_genbank)?\\.(fna|fa)$")
      if (is.na(fa) && length(cand_fa) == 1L) fa <- file.path(dir, cand_fa)
    }
    if (!is.na(gtf) && !file.exists(gtf)) { notes <- c(notes, paste0("annotation file missing: ", basename(gtf))); }
    header <- rc_annotation_header(gtf)
    fa_head <- if (!is.na(fa) && file.exists(fa)) tryCatch(readLines(fa, n = 1L, warn = FALSE), error = function(e) NA_character_) else NA_character_
    if (!length(fa_head)) fa_head <- NA_character_
    rs <- file.path(dir, "reference_source.rds")
    rsrc <- if (file.exists(rs)) tryCatch(readRDS(rs), error = function(e) NULL) else NULL
    docs <- list.files(dir, pattern = "^doc_.*_db_.*\\.tsv$", full.names = TRUE)
    doc_all <- unlist(lapply(docs, function(d) {
      x <- tryCatch(data.table::fread(d, colClasses = "character", showProgress = FALSE), error = function(e) NULL)
      if (is.null(x) || !"assembly_accession" %in% names(x)) character() else x$assembly_accession
    }))
    # a biomartr download record (doc_<Org>_db_<refseq|genbank>.tsv) describes only the <Org>_genomic_<db> files
    doc_db <- sub("^.*_db_([a-z]+)\\.tsv$", "\\1", basename(docs))
    doc_use <- vapply(doc_db, function(db) any(grepl(paste0("_", db, "\\."), basename(stats::na.omit(c(gtf, fa))))), logical(1))
    doc_acc <- if (any(doc_use)) doc_all else character()
    other_acc <- setdiff(rc_assembly_accessions(doc_all), rc_assembly_accessions(doc_acc))
    if (length(other_acc)) notes <- c(notes, paste0("the folder also holds a ", paste(unique(doc_db[!doc_use]), collapse = "/"),
                                                    " download of ", paste(other_acc, collapse = ", "), " that the experiments do not use"))
    h <- function(k) if (k %in% names(header)) header[[k]] else NA_character_
    cand <- rbind(
      data.frame(source = "annotation header", accession = rc_assembly_accessions(h("genome-build-accession"))[1]),
      data.frame(source = "reference_source.rds", accession = rc_assembly_accessions(c(rsrc$accession, rsrc$genome_source))[1]),
      data.frame(source = "download record", accession = rc_assembly_accessions(doc_acc)[1]),
      data.frame(source = "annotation file name", accession = rc_assembly_accessions(basename(gtf))[1]),
      data.frame(source = "genome file name", accession = rc_assembly_accessions(basename(fa))[1]))
    build <- h("genome-build")
    res <- rc_genome_assembly_resolve(cand, build = build, fasta_build = rc_fasta_assembly(fa_head), ncbi = ncbi)
    if (is.na(res$accession)) {
      seqacc <- sub("^GenBank:", "", h("genome-build-accession"))
      if (!is.na(seqacc)) res$evidence <- paste0(res$evidence, " (single sequence record ", seqacc, ", no assembly)")
      if (!is.na(build)) res$evidence <- paste0(res$evidence, "; annotation header build '", build, "'")
      lab <- rsrc$source_label %||% (if (!is.null(rsrc$genome_source)) basename(rsrc$genome_source))
      if (!is.null(lab)) res$evidence <- paste0(res$evidence, "; genome source: ", lab)
      if (!is.na(fa_head) && validUTF8(fa_head) && is.null(lab))
        res$evidence <- paste0(res$evidence, "; first FASTA record ", sub("^>(\\S+).*$", "\\1", fa_head))
      if (is.na(gtf) && is.na(fa)) res$evidence <- "no genome or annotation file in the reference folder"
    }
    rec <- if (!is.null(ncbi) && !is.na(res$accession)) ncbi[accession == res$accession][1] else NULL
    if (!is.null(rec) && is.na(rec$accession)) rec <- NULL
    rv <- function(col) if (is.null(rec) || !col %in% names(rec)) NA_character_ else as.character(rec[[col]][1])
    acc <- res$accession
    gb <- if (!is.na(acc) && startsWith(acc, "GCA_")) acc else rv("genbank")
    rf <- if (!is.na(acc) && startsWith(acc, "GCF_")) acc else rv("refseq")
    gb[!is.na(gb) & !grepl("^GCA_", gb)] <- NA_character_; rf[!is.na(rf) & !grepl("^GCF_", rf)] <- NA_character_
    src <- rc_annotation_source(gtf, header, fa_head, iv("group"), iv("kingdom"), rsrc$source_label %||% NA_character_)
    geo <- if (!is.null(rsrc$annotation_source)) regmatches(basename(rsrc$annotation_source),
                                                           regexpr("GSE[0-9]+", basename(rsrc$annotation_source))) else character()
    if (length(geo)) {   # author annotation from a GEO series (on the GenBank assembly)
      src$source <- paste0("GEO ", geo, " (author annotation)"); src$release <- NA_character_
    }
    ftp_known <- if (!is.na(acc) && startsWith(acc, "GCF_")) rv("ftp_refseq") else rv("ftp_genbank")
    if (is.na(ftp_known) && !is.null(rsrc$genome_source)) ftp_known <- dirname(rsrc$genome_source)
    ftp <- if (is.na(acc)) NA_character_ else rc_ncbi_ftp_dir(acc, ftp_known)
    ann_known <- if (!is.null(rsrc$annotation_source) && grepl("^https?://", rsrc$annotation_source)) rsrc$annotation_source else
      if (length(geo)) paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", geo) else NA_character_
    links <- rc_genome_links(acc, gb, src, ftp, ann_known)
    name <- if (!is.na(build) && !grepl("^(GC[AF]_|GenBank:)", build) && !is.na(acc)) build else
      if (!is.na(rv("assembly_name"))) rv("assembly_name") else if (!is.na(build)) build else iv("assembly_name")
    go <- rc_genome_go_metrics(dir)
    lineage <- paste(stats::na.omit(c(iv("phylum"), iv("class"), iv("order"), iv("family"), iv("genus"))), collapse = " > ")
    data.table::data.table(folder = fo, organism = iv("scientific_name") %|NA|% gsub("_", " ", fo),
      common_name = iv("common_name"),
      assembly_accession = acc, assembly_accession_genbank = gb, assembly_accession_refseq = rf,
      assembly_pair = rv("similarity"), assembly_name = name, assembly_status = res$status, assembly_evidence = res$evidence,
      assembly_level = rv("assembly_level"), refseq_category = if (rv("refseq_category") %in% "na") NA_character_ else rv("refseq_category"), assembly_date = rv("submission_date"),
      annotation_source = src$source, annotation_release = src$release,
      annotation_file = if (is.na(gtf)) NA_character_ else basename(gtf),
      annotation_date = src$date, genome_file = if (is.na(fa)) NA_character_ else basename(fa),
      taxid = iv("species_taxid"), kingdom = iv("kingdom"), group = iv("group"),
      lineage = if (nzchar(lineage)) lineage else NA_character_, strain = iv("strain"),
      composite_parts = iv("composite_parts"),
      assembly_url = links$assembly_url, ena_url = links$ena_url, annotation_url = links$annotation_url,
      ncbi_ftp_url = ftp,
      go_genes = go$go_genes, go_annotated = go$go_annotated, go_annotated_pct = go$go_annotated_pct,
      go_sources = go$go_sources, go_ontology = go$go_ontology, go_written = go$go_written,
      notes = if (length(notes)) paste(notes, collapse = "; ") else NA_character_,
      built = format(Sys.Date()))
  })
  if (!length(rows)) {
    cols <- rc_genome_metadata_columns()
    return(data.table::as.data.table(stats::setNames(rep(list(character()), length(cols)), cols)))
  }
  out <- data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
  rc_genome_metadata_composites(out)[, rc_genome_metadata_columns(), with = FALSE]
}

#' Composite references (host x added sequences): the annotation fields of the host folder when the accession matches
#' @param x rc_genome_metadata_build() rows
#' @keywords internal
rc_genome_metadata_composites <- function(x) {
  x <- data.table::copy(x)
  comp <- which(!is.na(x$composite_parts) & nzchar(x$composite_parts))
  for (i in comp) {
    parts <- trimws(strsplit(x$composite_parts[i], "+", fixed = TRUE)[[1]])
    host <- match(tolower(gsub(" ", "_", parts[1])), x$folder)
    added <- paste(parts[-1], collapse = ", ")
    if (!is.na(host) && !is.na(x$assembly_accession[i]) && identical(x$assembly_accession[host], x$assembly_accession[i])) {
      for (col in c("annotation_source", "annotation_release", "annotation_date", "annotation_url"))
        data.table::set(x, i, col, x[[col]][host])
      data.table::set(x, i, "annotation_source", paste0(x$annotation_source[host], " + added sequences"))
    }
    data.table::set(x, i, "notes", paste(c(if (!is.na(x$notes[i])) x$notes[i],
      paste0("composite reference: the assembly is the host (", parts[1], "); added sequences: ", added)), collapse = "; "))
  }
  x
}

#' NA-coalescing helper (x if not NA / empty, else y)
#' @keywords internal
`%|NA|%` <- function(x, y) if (length(x) != 1L || is.na(x) || !nzchar(x)) y else x

#' Path of the stored genome metadata table (option RiboCrypt.genome_metadata, else <ref dir>/genome_metadata/genome_metadata.csv)
#' @keywords internal
rc_genome_metadata_path <- function(ref_dir = rc_config_dir("ref"), option = getOption("RiboCrypt.genome_metadata")) {
  if (isFALSE(option)) return(NA_character_)
  if (is.character(option) && length(option) == 1L && nzchar(option)) return(path.expand(option))
  if (length(ref_dir) != 1L || is.na(ref_dir)) return(NA_character_)
  file.path(ref_dir, "genome_metadata", "genome_metadata.csv")
}

#' Read the stored genome metadata table (NULL when missing)
#' @param file path (rc_genome_metadata_path())
#' @return data.table with rc_genome_metadata_columns() (character except the GO counts), or NULL
#' @keywords internal
rc_genome_metadata_read <- function(file = rc_genome_metadata_path()) {
  if (length(file) != 1L || is.na(file) || !file.exists(file)) return(NULL)
  key <- paste("genome_metadata", file, as.numeric(file.mtime(file)))
  rc_app_memo(key, {
    x <- tryCatch(data.table::fread(file, colClasses = "character", na.strings = c("", "NA"), showProgress = FALSE),
                  error = function(e) NULL)
    if (is.null(x)) return(NULL)
    for (col in setdiff(rc_genome_metadata_columns(), names(x))) x[, (col) := NA_character_]
    for (col in c("go_genes", "go_annotated")) x[, (col) := suppressWarnings(as.integer(get(col)))]
    x[, go_annotated_pct := suppressWarnings(as.numeric(go_annotated_pct))]
    x[]
  }, store = "genome_metadata", max_n = 2L)
}
