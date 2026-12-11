# Translon card (app v2, Translons -> Card): one translon with coordinates, sequence, evidence,
# start-site support, conservation and jumps to the other levels (rc_view_request()).

#' View request of a card jump
#'
#' browser: track browser at the translon's transcript; megabrowser: same locus with the active
#' subset; metaloci: the annotation class set of this translon's class (anchored at the start);
#' ortholog: the gene in the Ortholog view (needs target "ortholog" in rc_view_request(); NULL
#' until the app supports it).
#' @param kind one of "browser", "megabrowser", "metaloci", "ortholog"
#' @param row one-row translon table (translon_prepare_table)
#' @param subset active rc_subset or NULL
#' @return rc_view_request or NULL
#' @keywords internal
translon_view_request <- function(kind, row, subset = NULL) {
  kind <- match.arg(kind, c("browser", "megabrowser", "metaloci", "ortholog"))
  tx <- if ("ensembl_tx_name" %in% names(row)) as.character(row$ensembl_tx_name) else NA_character_
  gene <- if ("ensembl_gene_id" %in% names(row)) as.character(row$ensembl_gene_id) else NA_character_
  locus <- if (!is.na(tx) && nzchar(tx)) list(id = tx, gene = gene) else if (!is.na(gene)) list(id = gene) else NULL
  if (is.null(locus) && kind != "metaloci") return(NULL)
  tryCatch(switch(kind,
    browser = rc_view_request("single_locus", subset, locus = locus, target = "browser"),
    megabrowser = rc_view_request("single_locus", subset, locus = locus, target = "megabrowser"),
    metaloci = rc_view_request("meta_loci", subset, locus = locus,
                               locus_set = list(source = "annotation", id = as.character(row$rc_class), anchor = "start")),
    ortholog = rc_view_request("single_locus", subset, locus = list(id = gene %|NA|% tx, gene = gene), target = "ortholog")),
    error = function(e) NULL)
}

#' Translon id shown in the card title: gene symbol (or gene id) + class + coordinates
#' @keywords internal
translon_card_title <- function(row) {
  gene <- if ("external_gene_name" %in% names(row)) row$external_gene_name else NA
  if (is.na(gene) || !nzchar(gene)) gene <- if ("ensembl_gene_id" %in% names(row)) row$ensembl_gene_id else ""
  sprintf("%s %s", gene, translon_class_label(row$rc_class))
}

#' Gene -> translon classes of one species table (cached by path + mtime)
#' @param path translon table
#' @return data.table(gene (upper case id), symbol (upper case), class)
#' @keywords internal
translon_species_gene_classes <- function(path) {
  key <- paste0("genes|", path, "|", format(as.numeric(file.mtime(path)), digits = 15))
  if (rc_mem_has("translon_atlas", key)) return(rc_mem_get("translon_atlas", key))
  cols <- intersect(c("ensembl_gene_id", "external_gene_name", "type"), fst::metadata_fst(path)$columnNames)
  x <- fst::read_fst(path, columns = cols, as.data.table = TRUE)
  out <- unique(data.table::data.table(
    gene = if ("ensembl_gene_id" %in% cols) toupper(x$ensembl_gene_id) else NA_character_,
    symbol = if ("external_gene_name" %in% cols) toupper(x$external_gene_name) else NA_character_,
    class = if ("type" %in% cols) x$type else NA_character_))
  rc_mem_set("translon_atlas", key, out)
  out
}

#' Conservation of a translon across species
#'
#' Orthologous genes come from the ortholog table product (ortholog_read_table format; matched
#' by gene id or symbol). For each target species with a translon table: does the orthologous
#' gene carry a translon of the same class, of another class, or none?
#' @param row one-row translon table
#' @param organism character, organism of the translon
#' @param orthologs output of ortholog_read_table (or NULL = no ortholog table)
#' @param tables output of translon_atlas_tables (target species tables)
#' @param gene_classes function(path) -> translon_species_gene_classes(path)
#' @return data.table(organism, ortholog, status) with status "same class", "other class:
#' <classes>", "no translon", or NULL when there is no ortholog table / no hit
#' @keywords internal
translon_conservation <- function(row, organism, orthologs, tables, gene_classes = translon_species_gene_classes) {
  if (is.null(orthologs) || !nrow(orthologs)) return(NULL)
  ids <- toupper(stats::na.omit(c(if ("ensembl_gene_id" %in% names(row)) row$ensembl_gene_id,
                                   if ("external_gene_name" %in% names(row)) row$external_gene_name)))
  hits <- orthologs[organism_a == ortholog_norm_organism(organism) & gene_a %in% ids]
  if (!nrow(hits)) return(NULL)
  tables <- data.table::copy(tables)[, norm := ortholog_norm_organism(organism)]
  out <- data.table::rbindlist(lapply(split(hits, hits$organism_b), function(h) {
    t <- tables[norm == h$organism_b[1]]
    org <- if (nrow(t)) t$organism[1] else translon_organism_name(h$organism_b[1])
    if (!nrow(t)) return(data.table::data.table(organism = org, ortholog = paste(unique(h$gene_b), collapse = ", "),
                                                status = "no translon table"))
    g <- gene_classes(t$path[1])
    cl <- unique(g[gene %in% h$gene_b | symbol %in% h$gene_b]$class)
    status <- if (row$rc_class %in% cl) "same class" else if (length(cl))
      paste("other class:", paste(translon_class_label(translon_class_order(cl)), collapse = ", ")) else "no translon"
    data.table::data.table(organism = org, ortholog = paste(unique(h$gene_b), collapse = ", "), status = status)
  }))
  out[order(match(status, c("same class", "no translon table", "no translon")), organism)]
}

#' Format a DNA / protein sequence for display (blocks of `width`)
#' @keywords internal
translon_wrap_sequence <- function(x, width = 60L) {
  if (is.null(x) || is.na(x) || !nzchar(x)) return("")
  starts <- seq(1L, nchar(x), by = width)
  paste(substring(x, starts, pmin(starts + width - 1L, nchar(x))), collapse = "\n")
}

#' Badge of a TI support class
#' @keywords internal
translon_ti_badge <- function(support) {
  col <- c(strong = "#0072B2", peak = "#56B4E9", none = "#D55E00", `low coverage` = "#999999")
  shiny::tags$span(class = "badge rc-translon-badge", style = sprintf("background:%s", col[[support]] %||% "#999999"), support)
}

#' Card body (pure: builds tags from computed pieces)
#' @param row one-row translon table
#' @param evidence translon_evidence_items(row)
#' @param ti NULL, a character message, or data.table of candidate starts (start_codon,
#' coordinates, ti_start, ti_ratio, ti_support, ti_rank, is_this)
#' @param conservation NULL, a character message, or output of translon_conservation
#' @param ns namespace function (jump button ids)
#' @param classic_url character or NULL, classic browser link (zoomed on the translon)
#' @param structure logical, a structure prediction exists
#' @keywords internal
translon_card_body <- function(row, evidence, ti, conservation, ns, classic_url = NULL, structure = FALSE) {
  tags <- shiny::tags
  facts <- list(
    c("Class", sprintf("%s (%s)", translon_class_label(row$rc_class), translon_class_help()[row$rc_class] %|NA|% "")),
    c("Coordinates", row$coordinates),
    if ("ensembl_tx_name" %in% names(row)) c("Transcript", row$ensembl_tx_name),
    if ("ensembl_gene_id" %in% names(row)) c("Gene", paste(stats::na.omit(c(row$ensembl_gene_id,
      if ("external_gene_name" %in% names(row) && nzchar(row$external_gene_name %|NA|% "")) row$external_gene_name)), collapse = " / ")),
    if ("biotype" %in% names(row)) c("Biotype", row$biotype),
    if (!is.na(row$rc_length)) c("Length", sprintf("%s nt, %s aa", format(row$rc_length, big.mark = ","), format(row$rc_length %/% 3L - 1L, big.mark = ","))),
    c("Start codon", if (is.na(row$rc_start_codon)) "not stored in this table" else sprintf("%s (%s)", row$rc_start_codon, row$rc_start_class)))
  facts <- facts[!vapply(facts, is.null, logical(1))]
  dl <- tags$dl(class = "rc-translon-facts", lapply(facts, function(f) tagList(tags$dt(f[1]), tags$dd(f[2]))))
  ev <- if (nrow(evidence)) tags$div(class = "rc-translon-evidence", lapply(seq_len(nrow(evidence)), function(i)
    tags$div(class = "rc-translon-stat", title = evidence$help[i],
             tags$div(class = "rc-translon-stat-value", evidence$value[i]),
             tags$div(class = "rc-translon-stat-label", evidence$label[i])))) else tags$p("No evidence columns in this table.")
  ti_ui <- if (is.null(ti)) tags$p(class = "text-muted", "Start-site support not computed yet.") else
    if (is.character(ti)) tags$p(class = "text-muted", ti) else {
      tags$table(class = "table table-sm rc-translon-ti",
        tags$thead(tags$tr(tags$th("Rank"), tags$th("Start"), tags$th("Codon"), tags$th("TI reads"), tags$th("Ratio"), tags$th("Support"))),
        tags$tbody(lapply(seq_len(nrow(ti)), function(i) tags$tr(class = if (isTRUE(ti$is_this[i])) "table-active" else NULL,
          tags$td(ti$ti_rank[i]), tags$td(ti$coordinates[i]), tags$td(ti$start_codon[i] %|NA|% "?"),
          tags$td(format(round(ti$ti_start[i]), big.mark = ",")), tags$td(sprintf("%.1f", ti$ti_ratio[i])),
          tags$td(translon_ti_badge(ti$ti_support[i]),
                  if (translon_ti_flag(translon_start_class(ti$start_codon[i]), ti$ti_support[i]))
                    tags$span(class = "rc-translon-flag", title = "Near-cognate start without TI support", "⚠"))))))
    }
  cons_ui <- if (is.null(conservation)) tags$p(class = "text-muted", "No ortholog data for this gene.") else
    if (is.character(conservation)) tags$p(class = "text-muted", conservation) else
      tags$table(class = "table table-sm", tags$thead(tags$tr(tags$th("Species"), tags$th("Ortholog"), tags$th("Translon in ortholog"))),
                 tags$tbody(lapply(seq_len(nrow(conservation)), function(i) tags$tr(
                   tags$td(tags$i(conservation$organism[i])), tags$td(conservation$ortholog[i]),
                   tags$td(class = if (conservation$status[i] == "same class") "rc-translon-conserved" else NULL, conservation$status[i])))))
  jump <- function(id, label, icon_name, help) shiny::actionButton(ns(id), label, icon = shiny::icon(icon_name),
                                                                   class = "btn btn-outline-primary btn-sm", title = help)
  shiny::tagList(
    tags$div(class = "rc-translon-jumps",
      jump("jump_browser", "Browser", "chart-line", "Track browser at this transcript"),
      jump("jump_megabrowser", "MegaBrowser", "table-cells", "All libraries at this locus, grouped by the active subset"),
      jump("jump_metaloci", "Meta-loci", "layer-group", sprintf("Meta-loci over all %s translons (start-anchored)", translon_class_label(row$rc_class))),
      jump("jump_ortholog", "Ortholog", "code-branch", "This gene next to its orthologs"),
      if (!is.null(classic_url)) tags$a(class = "btn btn-outline-secondary btn-sm", href = classic_url, target = "_blank",
                                        shiny::icon("up-right-from-square"), "Classic browser (zoomed)"),
      if (structure) jump("jump_structure", "Structure", "cube", "Predicted protein structure") else
        tags$span(class = "btn btn-outline-secondary btn-sm disabled rc-structure-missing", `aria-disabled` = "true",
                  title = structure_missing_text("T1")$detail, shiny::icon("cube"),
                  structure_missing_text("T1")$title)),
    bslib::layout_columns(col_widths = bslib::breakpoints(sm = 12, lg = c(5, 7)),
      bslib::card(bslib::card_header("Translon"), dl,
                  if ("sequence_AA" %in% names(row)) tags$details(tags$summary("Protein sequence"),
                    tags$pre(class = "rc-translon-seq", translon_wrap_sequence(row$sequence_AA))),
                  if ("sequence_DNA" %in% names(row)) tags$details(tags$summary("DNA sequence"),
                    tags$pre(class = "rc-translon-seq", translon_wrap_sequence(row$sequence_DNA)))),
      bslib::card(bslib::card_header("Evidence (merged track of all libraries)"), ev)),
    bslib::layout_columns(col_widths = bslib::breakpoints(sm = 12, lg = c(7, 5)),
      bslib::card(bslib::card_header(tags$span("Start-site support (TI libraries)",
                                               tags$span(class = "rc-translon-help", title = translon_ti_help(), "?"))),
                  ti_ui, tags$p(class = "rc-translon-note", translon_ti_help())),
      bslib::card(bslib::card_header("Conservation"), cons_ui,
                  tags$p(class = "rc-translon-note", "Orthologs from the collection's ortholog table; a translon of the same class in the orthologous gene counts as conserved.")))
  )
}
