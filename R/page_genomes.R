# Data > Genomes (Hakon 2026-12-08): one row per genome (organism of the experiment catalog) with its
# species_info.csv fields (rc_species_info(), species_info.R), a link to NCBI Taxonomy and how many studies,
# libraries and experiments the app has for it. A row click opens a card with every field and, when the
# species has a collection, a button that opens it in Select. Genomes without species_info.csv are listed
# with their counts only.
# 2026-12-18 (Håkon, after a request from GENCODE/Ensembl): standardized genome metadata (R/genome_metadata.R, stored
# table <ref>/genome_metadata/genome_metadata.csv): main columns organism, common name, assembly accession (GCA_ / GCF_
# with version, linked), assembly name, annotation source + release (linked), GO coverage, counts, taxid last; the
# lineage moved to the organism tooltip and the card. The card adds the assembly evidence, links and GO support.

#' NCBI Taxonomy browser link of a taxid
#' @param taxid character
#' @return character URL (NA where taxid is missing or not a number)
#' @keywords internal
rc_taxonomy_url <- function(taxid) {
  ok <- !is.na(taxid) & grepl("^[0-9]+$", taxid)
  out <- rep(NA_character_, length(taxid))
  out[ok] <- paste0("https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=", taxid[ok])
  out
}

#' Genomes table of the Data > Genomes page
#' @param all_exp data.table of experiments (columns name, organism)
#' @param metadata sample metadata (ScientificName, Run, BioProject / study_accession) or NULL
#' @param species_info rc_species_info() table or NULL
#' @param collections character, experiment names usable as Select collections
#' @return data.table, one row per organism: organism, display, binomial, common_name, taxid, group, kingdom,
#'  lineage, strain, assembly, annotation, genetic_code, mito_genetic_code, organelles, genome_mb, sequences,
#'  studies, libraries, experiments, collection, status, info_found, then the genome metadata columns (folder,
#'  assembly_accession, assembly_accession_genbank / _refseq, assembly_pair, assembly_name, assembly_status / _evidence,
#'  annotation_source / _release / _url / _file / _date, assembly / ena / ncbi_ftp urls, go_*; meta_found) (sorted by libraries)
#' @param genome_meta rc_genome_metadata_read() table or NULL (joined by reference folder, else organism name)
#' @param go live GO metrics (rc_genomes_go_live()) or NULL: replace the stored go_* columns per folder
#' @keywords internal
rc_genomes_table <- function(all_exp, metadata = NULL, species_info = rc_species_info(all_exp),
                             collections = all_exp$name, genome_meta = NULL, go = NULL) {
  org <- as.character(all_exp$organism)
  orgs <- sort(unique(org[!is.na(org) & nzchar(org)]))
  si <- if (is.null(species_info)) NULL else data.table::as.data.table(species_info)
  v <- function(col) if (is.null(si) || !col %in% names(si)) rep(NA_character_, length(orgs)) else si[[col]][match(orgs, si$organism)]
  nz <- function(x) !is.na(x) & nzchar(x)
  join <- function(..., sep = " ") {
    m <- cbind(...)
    apply(m, 1, function(r) { r <- unique(r[nz(r)]); if (length(r)) paste(r, collapse = sep) else NA_character_ })
  }
  display <- v("display_name"); binomial <- v("scientific_name")
  display[!nz(display)] <- rc_home_host(orgs)[!nz(display)]
  binomial[!nz(binomial)] <- orgs[!nz(binomial)]
  size <- suppressWarnings(as.numeric(v("genome_size_bp")))
  out <- data.table::data.table(
    organism = orgs, display = display, binomial = binomial, common_name = v("common_name"), taxid = v("species_taxid"),
    group = v("group"), kingdom = v("kingdom"),
    lineage = if (length(orgs)) join(v("phylum"), v("class"), v("order"), v("family"), v("genus"), sep = " › ") else character(),
    strain = v("strain"),
    assembly = if (length(orgs)) join(v("assembly_name"), v("assembly_accession")) else character(),
    annotation = if (length(orgs)) join(v("annotation_source"), v("annotation_release")) else character(),
    genetic_code = v("genetic_code"),
    mito_genetic_code = ifelse(v("mito_genetic_code") %in% "0", NA_character_, v("mito_genetic_code")),
    organelles = v("organelle_sequences"),
    genome_mb = round(size / 1e6, 2), sequences = suppressWarnings(as.integer(v("n_sequences"))),
    studies = 0L, libraries = 0L,
    experiments = as.integer(table(factor(org, levels = orgs))),
    status = v("name_status"),
    info_found = if (is.null(si)) rep(FALSE, length(orgs)) else si$info_found[match(orgs, si$organism)] %in% TRUE)
  out$collection <- vapply(orgs, function(o) rc_organism_collection(o, collections) %||% NA_character_, character(1),
                           USE.NAMES = FALSE)
  out <- rc_genomes_join_meta(out, v("folder"), genome_meta, go)
  if (!is.null(metadata) && nrow(metadata) && "ScientificName" %in% names(metadata)) {
    study_col <- intersect(c("BioProject", "study_accession"), names(metadata))[1]
    m <- data.table::data.table(organism = as.character(metadata$ScientificName),
      run = if ("Run" %in% names(metadata)) as.character(metadata$Run) else as.character(seq_len(nrow(metadata))),
      study = if (is.na(study_col)) NA_character_ else as.character(metadata[[study_col]]))
    k <- m[, .(libraries = data.table::uniqueN(run), studies = data.table::uniqueN(study[!is.na(study) & nzchar(study)])),
           by = organism]
    i <- match(out$organism, k$organism); ok <- !is.na(i)
    out$libraries[ok] <- k$libraries[i[ok]]; out$studies[ok] <- k$studies[i[ok]]
  }
  data.table::setorder(out, -libraries, -experiments, display)
  out[]
}

#' Join the genome metadata table (and live GO metrics) to the Genomes table
#' @param out rc_genomes_table() rows; folder reference folder per row (species_info.csv folder) or NA
#' @keywords internal
rc_genomes_join_meta <- function(out, folder, genome_meta = NULL, go = NULL) {
  cols <- setdiff(rc_genome_metadata_columns(), c("organism", "common_name", "taxid", "kingdom", "group", "lineage",
                                                   "strain", "composite_parts", "built"))
  folder <- ifelse(is.na(folder) | !nzchar(folder), NA_character_, folder)
  i <- rep(NA_integer_, nrow(out))
  if (!is.null(genome_meta) && nrow(genome_meta)) {
    i <- match(folder, genome_meta$folder)
    j <- is.na(i)   # no folder: the organism name (binomial) of the row
    i[j] <- match(out$binomial[j], genome_meta$organism)
  }
  for (col in cols) {
    val <- if (!is.null(genome_meta) && col %in% names(genome_meta)) as.character(genome_meta[[col]][i]) else rep(NA_character_, nrow(out))
    if (col == "folder") val <- ifelse(is.na(val), folder, val)
    data.table::set(out, j = col, value = val)
  }
  for (col in c("go_genes", "go_annotated")) data.table::set(out, j = col, value = suppressWarnings(as.integer(out[[col]])))
  data.table::set(out, j = "go_annotated_pct", value = suppressWarnings(as.numeric(out$go_annotated_pct)))
  if (!is.null(go) && nrow(go)) {
    k <- match(out$folder, go$folder); ok <- !is.na(k)
    for (col in setdiff(names(go), "folder")) {
      v <- out[[col]]; v[ok] <- go[[col]][k[ok]]; data.table::set(out, j = col, value = v)
    }
  }
  data.table::set(out, j = "meta_found", value = !is.na(i))
  out
}

#' Live GO store metrics of reference folders (<ref_dir>/<folder>/gene_sets/go/SOURCE.txt), cached per process
#' @param folders reference folder names
#' @param ref_dir ORFik reference directory
#' @return data.table(folder, go_*) for folders with a GO store, or NULL
#' @keywords internal
rc_genomes_go_live <- function(folders, ref_dir = rc_config_dir("ref")) {
  folders <- unique(folders[!is.na(folders) & nzchar(folders)])
  if (!length(folders) || length(ref_dir) != 1L || is.na(ref_dir)) return(NULL)
  rc_app_memo(rlang::hash(list(folders, ref_dir, "go_live")), {
    rows <- lapply(folders, function(f) {
      m <- rc_genome_go_metrics(file.path(ref_dir, f))
      if (is.na(m$go_genes)) NULL else cbind(data.table::data.table(folder = f), m)
    })
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (length(rows)) data.table::rbindlist(rows) else NULL
  }, store = "genomes_go", max_n = 2L)
}

#' Short annotation label: source + release ("Ensembl 108", "NCBI RefSeq RS_2025_04")
#' @keywords internal
rc_genomes_annotation_label <- function(source, release) {
  rel <- ifelse(!is.na(release) & grepl("-(RS|GB)_[0-9_]+$", release), sub("^.*-((RS|GB)_[0-9_]+)$", "\\1", release), release)
  rel <- ifelse(!is.na(rel) & nchar(rel) > 24, NA_character_, rel)   # long free-text releases stay in the card
  out <- ifelse(is.na(rel) | !nzchar(rel), source, paste(source, rel))
  ifelse(is.na(source), NA_character_, out)
}

#' Displayed table of the Genomes page: organism, common name, assembly accession (linked), assembly name, annotation
#' (linked), GO coverage, counts, taxid last; lineage in the organism tooltip
#' @param x rc_genomes_table()
#' @return data.frame for rc_table(escape = FALSE)
#' @keywords internal
rc_genomes_display <- function(x) {
  e <- function(v) htmltools::htmlEscape(ifelse(is.na(v), "", as.character(v)), attribute = TRUE)
  link <- function(url, text) ifelse(is.na(url) | !nzchar(url), e(text),
    sprintf("<a href='%s' target='_blank' rel='noopener'>%s</a>", e(url), e(text)))
  col <- function(name) if (name %in% names(x)) x[[name]] else rep(NA_character_, nrow(x))
  nz <- function(v) !is.na(v) & nzchar(v)
  tip <- trimws(paste0(ifelse(nz(x$group), paste0(x$group, ". "), ""), ifelse(nz(x$lineage), x$lineage, "")))
  name <- ifelse(x$display != x$binomial, paste0(e(x$display), " <i class='rc-genomes-bin'>", e(x$binomial), "</i>"),
                 paste0("<i>", e(x$binomial), "</i>"))
  name <- ifelse(nzchar(tip), paste0("<span title='", e(tip), "'>", name, "</span>"), name)
  url <- rc_taxonomy_url(x$taxid)
  taxid <- ifelse(is.na(url), "", sprintf("<a href='%s' target='_blank' rel='noopener'>%s</a>", url, e(x$taxid)))
  # assembly accession: the one we used, linked to NCBI; its GenBank / RefSeq twin below; unverified flagged with the reason
  acc <- col("assembly_accession"); st <- col("assembly_status"); ev <- col("assembly_evidence")
  gb <- col("assembly_accession_genbank"); rf <- col("assembly_accession_refseq")
  twin <- ifelse(!is.na(acc) & startsWith(acc, "GCA_"), rf, ifelse(!is.na(acc) & startsWith(acc, "GCF_"), gb, NA_character_))
  twin_url <- ifelse(is.na(twin), NA_character_, paste0("https://www.ncbi.nlm.nih.gov/datasets/genome/", twin, "/"))
  pair <- col("assembly_pair")
  twin_html <- ifelse(is.na(twin), "", paste0("<br><span class='rc-genomes-twin' title='",
    e(ifelse(pair %in% "identical", "GenBank / RefSeq twin, identical sequences (NCBI)",
             "GenBank / RefSeq twin; NCBI reports the sequence sets differ")), "'>", link(twin_url, twin), "</span>"))
  flag <- ifelse(st %in% "unverified", paste0(" <span class='rc-genomes-unverified' title='", e(ev), "'>unverified</span>"), "")
  accession <- ifelse(is.na(acc), ifelse(st %in% "unverified",
                        paste0("<span class='rc-genomes-unverified' title='", e(ev), "'>no accession</span>"), ""),
                      paste0(link(col("assembly_url"), acc), flag, twin_html))
  old_asm <- if ("assembly" %in% names(x)) x$assembly else rep(NA_character_, nrow(x))
  asm_name <- ifelse(is.na(col("assembly_name")), old_asm, col("assembly_name"))
  ann_label <- rc_genomes_annotation_label(col("annotation_source"), col("annotation_release"))
  if ("annotation" %in% names(x)) ann_label <- ifelse(is.na(ann_label), x$annotation, ann_label)
  ann_tip <- trimws(paste(ifelse(is.na(col("annotation_file")), "", col("annotation_file")),
                          ifelse(is.na(col("annotation_date")), "", paste0("(", col("annotation_date"), ")"))))
  annotation <- ifelse(is.na(ann_label), "", ifelse(nzchar(ann_tip),
    paste0("<span title='", e(ann_tip), "'>", link(col("annotation_url"), ann_label), "</span>"), link(col("annotation_url"), ann_label)))
  data.frame(Organism = name, `Common name` = e(x$common_name), `Assembly accession` = accession,
             `Assembly name` = e(asm_name), Annotation = annotation,
             `GO annotated (%)` = suppressWarnings(as.numeric(col("go_annotated_pct"))),
             Studies = x$studies, Libraries = x$libraries, Experiments = x$experiments, Taxid = taxid,
             check.names = FALSE, stringsAsFactors = FALSE)
}

#' Number of studies with a stored GO enrichment product in a collection (Differential > Enrichment), NA without one
#' @param collection collection name or NA
#' @keywords internal
rc_genomes_go_studies <- function(collection) {
  if (length(collection) != 1L || is.na(collection)) return(NA_integer_)
  dir <- tryCatch(rc_collection_dir(ORFik::read.experiment(collection, validate = FALSE)), error = function(e) NULL)
  if (is.null(dir)) return(NA_integer_)
  d <- file.path(rc_product_dirs(dir, "collection"), "go_enrichment")
  as.integer(length(unique(list.files(d[dir.exists(d)], pattern = "\\.go_groups\\.fst$"))))
}

#' Assembly, annotation and GO sections of the genome card
#' @param row one row of rc_genomes_table()
#' @param go_studies number of studies with stored GO enrichment (rc_genomes_go_studies()) or NA
#' @return list(assembly = named list of fields, go = named list of fields)
#' @keywords internal
rc_genomes_meta_fields <- function(row, go_studies = NA_integer_) {
  g <- function(k) if (k %in% names(row) && !is.na(row[[k]][1]) && nzchar(as.character(row[[k]][1]))) as.character(row[[k]][1]) else NULL
  a <- function(url, text) if (is.null(url)) text else shiny::tags$a(href = url, target = "_blank", rel = "noopener", text)
  acc <- g("assembly_accession")
  twin_txt <- function(x) if (!is.null(x) && !identical(x, acc)) a(paste0("https://www.ncbi.nlm.nih.gov/datasets/genome/", x, "/"), x)
  links <- list(if (!is.null(g("assembly_url"))) a(g("assembly_url"), "NCBI Assembly"),
                if (!is.null(g("ena_url"))) a(g("ena_url"), "ENA"),
                if (!is.null(g("ncbi_ftp_url"))) a(g("ncbi_ftp_url"), "NCBI FTP"),
                if (!is.null(g("annotation_url")) && !identical(g("annotation_url"), g("ncbi_ftp_url")))
                  a(g("annotation_url"), "Annotation source"))
  links <- links[!vapply(links, is.null, logical(1))]
  sep_links <- if (length(links)) do.call(shiny::tagList, unlist(lapply(seq_along(links), function(i)
    if (i < length(links)) list(links[[i]], " · ") else list(links[[i]])), recursive = FALSE))
  asm <- list(
    `Assembly accession` = if (!is.null(acc)) shiny::tagList(a(g("assembly_url"), acc), paste0(" (", g("assembly_status"), ")"))
                           else g("assembly_status"),
    `GenBank accession` = twin_txt(g("assembly_accession_genbank")),
    `RefSeq accession` = twin_txt(g("assembly_accession_refseq")),
    `GenBank / RefSeq` = if (!is.null(g("assembly_accession_genbank")) && !is.null(g("assembly_accession_refseq")))
      switch(g("assembly_pair") %||% "none", identical = "identical sequences (NCBI)", different = "sequence sets differ (NCBI)", NULL),
    `Assembly name` = g("assembly_name"), `Assembly level` = g("assembly_level"), `RefSeq category` = g("refseq_category"),
    `Assembly submitted` = g("assembly_date"), `Accession evidence` = g("assembly_evidence"),
    Annotation = if (!is.null(g("annotation_source")))
      a(g("annotation_url"), rc_genomes_annotation_label(g("annotation_source"), g("annotation_release"))),
    `Annotation release` = g("annotation_release"), `Annotation file` = g("annotation_file"),
    `Annotation date` = g("annotation_date"), `Genome file` = g("genome_file"),
    Links = sep_links, Notes = g("notes"))
  pct <- suppressWarnings(as.numeric(g("go_annotated_pct") %||% NA))
  go <- list(
    `GO store` = if (is.null(g("go_genes"))) "none for this genome" else
      sprintf("%s of %s protein-coding genes annotated (%s%%)", format(as.integer(g("go_annotated")), big.mark = ","),
              format(as.integer(g("go_genes")), big.mark = ","), format(pct)),
    `GO sources` = g("go_sources"), `GO ontology release` = g("go_ontology"), `GO store built` = g("go_written"),
    `GO enrichment` = if (!is.na(go_studies)) sprintf("%d stud%s with stored enrichment (Differential > Enrichment)",
                                                      go_studies, if (go_studies == 1L) "y" else "ies"))
  drop <- function(l) l[!vapply(l, is.null, logical(1))]
  list(assembly = drop(asm), go = drop(go))
}

#' Card of one genome: all species_info fields and the app counts
#' @param row one row of rc_genomes_table()
#' @param info one row of rc_species_info() or NULL
#' @param ns namespace function (for the Open in Select button)
#' @param go_studies number of studies with stored GO enrichment, or NA
#' @keywords internal
rc_genomes_card <- function(row, info = NULL, ns = shiny::NS(NULL), go_studies = NA_integer_) {
  meta <- rc_genomes_meta_fields(row, go_studies)
  dl <- function(l) shiny::tags$dl(class = "rc-genomes-fields",
    lapply(names(l), function(k) shiny::tagList(shiny::tags$dt(k), shiny::tags$dd(l[[k]]))))
  fields <- if (!is.null(info) && nrow(info) && isTRUE(info$info_found[1])) {
    x <- as.list(info[1, rc_species_info_columns(), with = FALSE])
    x[vapply(x, function(v) !is.na(v) && nzchar(v), logical(1))]
  } else list()
  url <- rc_taxonomy_url(row$taxid)
  shiny::div(class = "rc-card rc-genomes-card",
    shiny::div(class = "rc-card-head",
      shiny::div(shiny::tags$h3(class = "rc-genomes-name", row$display,
        if (row$display != row$binomial) shiny::tags$i(class = "rc-genomes-bin", row$binomial)),
        if (!is.na(row$common_name)) shiny::div(class = "rc-genomes-common", row$common_name)),
      shiny::div(class = "rc-genomes-actions",
        if (!is.na(url)) shiny::tags$a(class = "btn btn-default btn-sm", href = url, target = "_blank", rel = "noopener",
                                       shiny::icon("up-right-from-square"), "NCBI Taxonomy"),
        if (!is.na(row$collection)) shiny::actionButton(ns("open_select"), "Open in Select", class = "btn-primary btn-sm",
                                                        icon = shiny::icon("table-list")))),
    shiny::p(class = "rc-card-note", sprintf("%s studies, %s libraries and %s experiments in this app.",
      format(row$studies, big.mark = ","), format(row$libraries, big.mark = ","), format(row$experiments, big.mark = ","))),
    shiny::tags$h4(class = "rc-genomes-sec", "Assembly and annotation"),
    if (length(meta$assembly)) dl(meta$assembly) else shiny::p(class = "rc-card-note", "No genome metadata for this genome."),
    shiny::tags$h4(class = "rc-genomes-sec", "GO support"), dl(meta$go),
    if (!is.na(row$lineage)) shiny::tagList(shiny::tags$h4(class = "rc-genomes-sec", "Lineage"),
                                            shiny::p(class = "rc-genomes-lineage", row$lineage)),
    shiny::tags$h4(class = "rc-genomes-sec", "Species information"),
    if (length(fields)) shiny::tags$dl(class = "rc-genomes-fields",
      lapply(names(fields), function(k) shiny::tagList(shiny::tags$dt(rc_genomes_field_label(k)), shiny::tags$dd(fields[[k]]))))
    else shiny::p(class = "rc-card-note", "No species_info.csv in the reference folder of this genome."))
}

#' Label of a species_info.csv column in the genome card ("ncbi_scientific_name" -> "NCBI scientific name")
#' @param x character, column names
#' @keywords internal
rc_genomes_field_label <- function(x) {
  special <- c(species_taxid = "Species taxid", ncbi_scientific_name = "NCBI scientific name", gtf_file = "GTF file",
               n_sequences = "Sequences", genome_size_bp = "Genome size (bp)", star_index = "STAR index",
               sheet_taxids = "Sheet taxids (rows)", mito_genetic_code = "Mitochondrial genetic code")
  out <- gsub("_", " ", x); out <- paste0(toupper(substr(out, 1, 1)), substring(out, 2))
  i <- x %in% names(special); out[i] <- unname(special[x[i]])
  out
}

#' Genomes page UI (Data menu, tab value "genomes")
#' @param id module id
#' @keywords internal
genomes_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tabPanel(title = "Genomes", value = "genomes", icon = shiny::icon("sitemap"),
    rc_pages_style(), rc_data_page_css(),
    shiny::tags$style(shiny::HTML("
      .rc-genomes .rc-genomes-bin { color: var(--rc-muted, #74888a); margin-left: 4px; }
      .rc-genomes-card h3.rc-genomes-name { font-size: 20px; margin: 0; font-weight: 650; }
      .rc-genomes-card h3 .rc-genomes-bin { font-size: 15px; font-weight: 400; }
      .rc-genomes-common { color: var(--rc-muted, #74888a); font-size: 13px; }
      .rc-genomes-actions { display: flex; gap: 8px; flex-wrap: wrap; }
      .rc-genomes-fields { display: grid; grid-template-columns: minmax(120px, max-content) 1fr; gap: 3px 14px;
        margin: 12px 0 0 0; font-size: 13px; }
      .rc-genomes-fields dt { color: var(--rc-muted, #74888a); font-weight: 500; }
      .rc-genomes-fields dd { margin: 0; overflow-wrap: anywhere; }
      .rc-genomes-twin { font-size: 12px; color: var(--rc-muted, #74888a); }
      .rc-genomes-unverified { font-size: 11px; padding: 0 4px; border-radius: 3px; background: #f6e7c8; color: #7a5200;
        cursor: help; white-space: nowrap; }
      .rc-genomes-card h4.rc-genomes-sec { font-size: 14px; font-weight: 650; margin: 14px 0 0 0; }
      .rc-genomes-lineage { font-size: 13px; margin: 4px 0 0 0; }
      @media (max-width: 640px) { .rc-genomes-fields { grid-template-columns: 1fr; } .rc-genomes-fields dd { margin-bottom: 6px; } }")),
    shiny::div(class = "rc-page rc-genomes rc-data-page",
      shiny::tags$h2(class = "rc-page-title", "Genomes"),
      shiny::p(class = "rc-page-sub", "The reference genomes of the atlas: one row per genome with the assembly accession and ",
               "annotation release we used, GO coverage, and the studies and libraries available here. ",
               "Hover a name for its lineage; click a row for links, evidence and all fields."),
      shiny::uiOutput(ns("summary")),
      shiny::div(class = "rc-card", rc_table_output(ns("table"))),
      shiny::uiOutput(ns("card"))))
}

#' Genomes page server
#' @param id module id
#' @param all_exp data.table of experiments
#' @param metadata sample metadata or NULL
#' @param collections character, experiment names usable as Select collections
#' @return list(select_request) for rc_connect_feature()
#' @keywords internal
genomes_server <- function(id, all_exp, metadata, collections = all_exp$name) {
  shiny::moduleServer(id, function(input, output, session) {
    info <- rc_species_info(all_exp)
    meta <- tryCatch(rc_genome_metadata_read(), error = function(e) NULL)
    go <- tryCatch(rc_genomes_go_live(info$folder), error = function(e) NULL)
    tab <- rc_genomes_table(all_exp, metadata, info, collections, genome_meta = meta, go = go)
    select_request <- shiny::reactiveVal(NULL)
    output$summary <- shiny::renderUI({
      n_info <- sum(tab$info_found)
      shiny::p(class = "rc-card-note", sprintf("%d genomes%s.", nrow(tab),
        if (n_info < nrow(tab)) sprintf(" (%d with species information)", n_info) else ""))
    })
    output$table <- rc_render_table(rc_table(rc_genomes_display(tab), selection = "single", page_length = 25L,
                                             export = TRUE, escape = FALSE, digits = NULL))
    row <- shiny::reactive({
      i <- input$table_rows_selected
      # QA round 3, 10: a selected row the search / column filters hide has no details card and no action
      shown <- input$table_rows_all
      if (!is.null(shown) && !isTRUE(i %in% shown)) return(NULL)
      if (length(i) == 1L && i <= nrow(tab)) tab[i] else NULL
    })
    output$card <- shiny::renderUI({
      r <- row(); if (is.null(r)) return(NULL)
      n_go <- tryCatch(rc_genomes_go_studies(r$collection), error = function(e) NA_integer_)
      shiny::tagList(rc_genomes_card(r, info[organism == r$organism], session$ns, go_studies = n_go),
        shiny::tags$script(shiny::HTML("setTimeout(function(){var c=document.querySelector('.rc-genomes-card');if(c)c.scrollIntoView({behavior:'smooth',block:'nearest'});},50);")))
    })
    shiny::observeEvent(input$open_select, {
      r <- row(); shiny::req(r, !is.na(r$collection))
      select_request(rc_select_request(NULL, r$collection))
    })
    list(select_request = shiny::reactive(select_request()))
  })
}
