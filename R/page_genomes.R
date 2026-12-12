# Data > Genomes (Hakon 2026-12-08): one row per genome (organism of the experiment catalog) with its
# species_info.csv fields (rc_species_info(), species_info.R), a link to NCBI Taxonomy and how many studies,
# libraries and experiments the app has for it. A row click opens a card with every field and, when the
# species has a collection, a button that opens it in Select. Genomes without species_info.csv are listed
# with their counts only.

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
#'  studies, libraries, experiments, collection, status, info_found (sorted by libraries)
#' @keywords internal
rc_genomes_table <- function(all_exp, metadata = NULL, species_info = rc_species_info(all_exp),
                             collections = all_exp$name) {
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

#' Displayed table of the Genomes page (HTML name and taxid link, user-facing column names)
#' @param x rc_genomes_table()
#' @return data.frame for rc_table(escape = FALSE)
#' @keywords internal
rc_genomes_display <- function(x) {
  e <- function(v) { v <- htmltools::htmlEscape(ifelse(is.na(v), "", as.character(v))); v }
  name <- ifelse(x$display != x$binomial, paste0(e(x$display), " <i class='rc-genomes-bin'>", e(x$binomial), "</i>"),
                 paste0("<i>", e(x$binomial), "</i>"))
  url <- rc_taxonomy_url(x$taxid)
  taxid <- ifelse(is.na(url), "", sprintf("<a href='%s' target='_blank' rel='noopener'>%s</a>", url, e(x$taxid)))
  gc <- ifelse(is.na(x$genetic_code), "", ifelse(is.na(x$mito_genetic_code), e(x$genetic_code),
               paste0(e(x$genetic_code), " / ", e(x$mito_genetic_code))))
  data.frame(Species = name, `Common name` = e(x$common_name), Taxid = taxid, Group = e(x$group),
             Kingdom = e(x$kingdom), Lineage = e(x$lineage), Strain = e(x$strain), Assembly = e(x$assembly),
             Annotation = e(x$annotation), `Genetic code (mito)` = gc, Organelles = e(x$organelles),
             `Genome (Mb)` = x$genome_mb, Sequences = x$sequences, Studies = x$studies, Libraries = x$libraries,
             Experiments = x$experiments, check.names = FALSE, stringsAsFactors = FALSE)
}

#' Card of one genome: all species_info fields and the app counts
#' @param row one row of rc_genomes_table()
#' @param info one row of rc_species_info() or NULL
#' @param ns namespace function (for the Open in Select button)
#' @keywords internal
rc_genomes_card <- function(row, info = NULL, ns = shiny::NS(NULL)) {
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
      @media (max-width: 640px) { .rc-genomes-fields { grid-template-columns: 1fr; } .rc-genomes-fields dd { margin-bottom: 6px; } }")),
    shiny::div(class = "rc-page rc-genomes rc-data-page",
      shiny::tags$h2(class = "rc-page-title", "Genomes"),
      shiny::p(class = "rc-page-sub", "The reference genomes of the atlas: one row per genome with its taxonomy, assembly ",
               "and annotation, and the studies and libraries available here. Click a row for all fields."),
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
    tab <- rc_genomes_table(all_exp, metadata, info, collections)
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
      shiny::tagList(rc_genomes_card(r, info[organism == r$organism], session$ns),
        shiny::tags$script(shiny::HTML("setTimeout(function(){var c=document.querySelector('.rc-genomes-card');if(c)c.scrollIntoView({behavior:'smooth',block:'nearest'});},50);")))
    })
    shiny::observeEvent(input$open_select, {
      r <- row(); shiny::req(r, !is.na(r$collection))
      select_request(rc_select_request(NULL, r$collection))
    })
    list(select_request = shiny::reactive(select_request()))
  })
}
