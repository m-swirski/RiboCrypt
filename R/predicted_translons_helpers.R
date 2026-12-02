# Generalized function to handle download trigger buttons.
# 'format' should be either "csv" or "xlsx".
# 'trigger_input' is the name of the visible actionButton (e.g. "trigger_download_csv").
# 'download_button' is the id (as a string) of the hidden downloadButton (e.g. "download_csv").
handle_download_trigger <- function(input, output, current_format, trigger_input, download_button, md, session) {
  with(rlang::caller_env(), {
    observeEvent(input[[trigger_input]], {
      exp_to_use <- isolate(input$dff)
      if (!isTruthy(exp_to_use)) exp_to_use <- browser_options["default_experiment_translon"]
      if (is.null(md()) || exp_to_use != name(md()$df)) md(load_data(exp_to_use))
      req(md()$df)
      # For Excel, check that a table is available (otherwise abort)
      if (is.null(md()$translon_table)) {
        showNotification("No translon predictions for this dataset!", type = "warning")
        req(md()$translon_table)
      }
      # Compute the filename for this dataset
      filename <- generate_filename(md()$df, current_format, FALSE)
      current_downloads <- downloaded_files()
      if (filename %in% current_downloads) {
        showNotification(
          paste("You have already downloaded the", ifelse(current_format == "csv", "CSV", "Excel"),
                "for this dataset!"),
          type = "warning"
        )
      } else {
        downloaded_files(c(current_downloads, filename))
        message("Clicking hidden button for ", current_format)
        shinyjs::click(download_button)
      }
    })
  })
}

# Generalized function for download handlers.
# 'write_fun' is a function that writes the table to a file.
make_download_handler <- function(format, write_fun, md) {
  rc_download_handler(
    filename = function() {
      generate_filename(md()$df, format)
    },
    content = function(file) {
      showNotification(paste("Preparing", format, "file.."), type = "message")
      write_fun(file)
    }
  )
}

#' Download file name: species, table date (mtime of the translon table) and an optional suffix
#' @keywords internal
generate_filename <- function(df, format, show_message = TRUE, suffix = "") {
  path <- translon_table_file(refFolder(df))
  date <- if (file.exists(path)) format(file.mtime(path), "%Y-%m-%d") else format(Sys.Date())
  file <- gsub(" ", "_", paste0(organism(df), "_predicted_translons_RiboCrypt", suffix, "_", date, ".", format))
  if (show_message) message("Generated filename: ", file)
  file
}

#' Write a translon table as CSV or Excel
#' @keywords internal
translon_write_table <- function(x, file, format) {
  if (format == "xlsx") write_xlsx(x, file) else if (format == "csv") fwrite(x, file) else
    stop("Invalid format for translon download!")
}

#' Columns shown and downloaded: the stored columns (derived rc_ columns dropped)
#' @param link logical, keep the "exp" attribute for the link column of the table widget
#' @keywords internal
translon_display_columns <- function(x, link = TRUE) {
  out <- x[, !startsWith(names(x), "rc_"), with = FALSE]
  data.table::setattr(out, "exp", if (link) attr(x, "exp"))
  out
}

#' Merged experiment of a species directory ("homo_sapiens" -> "all_merged-Homo_sapiens"), NA if absent
#' @keywords internal
translon_experiment_of_species <- function(species_dir, exp_names) {
  name <- paste0("all_merged-", gsub(" ", "_", translon_organism_name(species_dir)))
  if (name %in% exp_names) name else NA_character_
}

#' Classic browser URLs of translons (zoomed on the translon, translon track on)
#' @keywords internal
translon_rc_urls <- function(data, host, exp = attr(data, "exp")) {
  symbols <- if (!is.null(data$external_gene_name)) data$external_gene_name else NULL
  gene_ids <- if (!is.null(data$ensembl_gene_id)) data$ensembl_gene_id else data$GENE
  tx_ids <- if (!is.null(data$ensembl_tx_name)) data$ensembl_tx_name else data$TX
  make_rc_url(symbol = symbols, gene_id = gene_ids, tx_id = tx_ids, exp = exp,
              libraries = NULL, leader_extension = 2000, trailer_extension = 0,
              viewMode = FALSE, other_tx = FALSE, plot_on_start = TRUE, frames_type = "columns", kmer = 1,
              add_translons = TRUE, zoom_range = data$coordinates, host = host)
}

#' Classic browser URL of one translon (card), NULL without an experiment
#' @keywords internal
translon_classic_url <- function(row, session, exp = attr(row, "exp")) {
  if (is.null(exp)) return(NULL)
  tryCatch(translon_rc_urls(row, getHostFromURL(session), exp), error = function(e) NULL)
}

#' Peptide ids with a predicted structure (cached by directory + mtime)
#' @param pep_dir protein_structure_predictions directory of the reference
#' @return character ids ("pep123")
#' @keywords internal
translon_structure_ids <- function(pep_dir) {
  if (!dir.exists(pep_dir)) return(character())
  key <- paste0("structures|", pep_dir, "|", format(as.numeric(file.mtime(pep_dir)), digits = 15))
  if (exists(key, envir = translon_atlas_cache, inherits = FALSE)) return(get(key, envir = translon_atlas_cache))
  dirs <- file.path(pep_dir, c(seq(0:17), paste0("nRNA_", seq(9))), "predictions")
  files <- unlist(lapply(dirs[dir.exists(dirs)], list.files, pattern = "_unrelaxed_rank_001_alphafold2_ptm_.*\\.pdb$"))
  ids <- unique(sub("_unrelaxed_rank_001_alphafold2_ptm_.*$", "", files))
  assign(key, ids, envir = translon_atlas_cache)
  ids
}

#' Start codons from the genome for tables that store none (cached by table path + mtime)
#'
#' Uses the translon ranges (`predicted_translons_with_sequence_ranges.rds`, same row order as
#' the table) and the reference genome. NULL when the table has a start codon column or the ranges
#' file is missing.
#' @param df ORFik experiment of the species
#' @param table translon table
#' @return character or NULL
#' @keywords internal
translon_genome_start_codons <- function(df, table) {
  if (any(c("start_codons", "sequence_DNA") %in% names(table))) return(NULL)
  path <- translon_table_file(refFolder(df))
  ranges <- sub("\\.fst$", "_ranges.rds", path)
  if (!file.exists(ranges)) return(NULL)
  key <- paste0("startcodons|", path, "|", format(as.numeric(file.mtime(path)), digits = 15))
  if (exists(key, envir = translon_atlas_cache, inherits = FALSE)) return(get(key, envir = translon_atlas_cache))
  grl <- readRDS(ranges)
  out <- if (length(grl) != nrow(table)) NULL else tryCatch({
    sc <- ORFik::startCodons(grl, is.sorted = TRUE)  # a codon over an exon junction has 2 pieces
    seqs <- as.character(Biostrings::getSeq(Rsamtools::FaFile(df@fafile), unlist(sc, use.names = FALSE)))
    toupper(vapply(split(seqs, rep(seq_along(sc), lengths(sc))), paste, character(1), collapse = ""))
  }, error = function(e) NULL)
  assign(key, out, envir = translon_atlas_cache)
  out
}

#' Read the TI support product (cached by path + mtime)
#' @keywords internal
translon_ti_read_product <- function(path) {
  key <- paste0("ti|", path, "|", format(as.numeric(file.mtime(path)), digits = 15))
  if (exists(key, envir = translon_atlas_cache, inherits = FALSE)) return(get(key, envir = translon_atlas_cache))
  out <- fst::read_fst(path, as.data.table = TRUE)
  assign(key, out, envir = translon_atlas_cache)
  out
}

#' Keep the first three displayed columns, requested annotations and localization fields.
#' @noRd
translon_simplified_columns <- function(columns) {
  which(seq_along(columns) <= 3L | columns %in% c(
    "external_gene_name", "type", "length", "mapability_score", "biotype"
  ) | startsWith(toupper(columns), "LOC_"))   # tables use loc_prediction / loc_prediction_score (lower case)
}

#' @noRd
translon_simplified_callback <- function(columns, ns) {
  hidden <- setdiff(seq_along(columns), translon_simplified_columns(columns)) - 1L
  sprintf("(%s)(table, %s, %s);", fetchJS("translon_table_controls.js"),
          jsonlite::toJSON(ns("simplified"), auto_unbox = TRUE), jsonlite::toJSON(hidden))
}

#' Translon table with the browser link column first and the ID column second
#'
#' The link and column order of render_translon_datatable(add_links = TRUE); a separate step so the
#' page can compute it once per table and filter set for all sessions (60,000 URLs and two copies of
#' a ~40 MB table per render otherwise).
#' @param data data.table of display columns (attribute "exp": experiment of the links)
#' @param host character(1), app URL (getHostFromURL(session))
#' @return data.table link, ID, other columns
#' @keywords internal
translon_table_with_links <- function(data, host) {
  urls <- translon_rc_urls(data, host)
  data <- cbind(link = paste0('<a href=', urls, ' target=\"_blank\">',
                              "Translon_", seq(length(urls)), '</a>'),
                data)
  if ("ID" %in% colnames(data)) {
    cbind(data[, .(link, ID)], data[, !(colnames(data) %in% c("link", "ID")), with = FALSE])
  } else {
    cbind(data[, .(link)], ID = "", data[, !(colnames(data) %in% c("link", "ID")), with = FALSE])
  }
}

# Generalized function to render the DT table.
render_translon_datatable <- function(data, session, add_links = TRUE, selection = "none") {
  ns <- session$ns
  # Add URL
  if (add_links) data <- translon_table_with_links(data, getHostFromURL(session))

  # Which column is ID?
  id_target <- which(names(data) == "ID")
  if (length(id_target) != 1) stop("ID column not found or ambiguous")

  datatable(
    data,
    escape = FALSE,
    filter = "top",
    rownames = FALSE,
    selection = selection,
    extensions = "Buttons",
    options = list(
      dom = "Bfrtip",
      scrollX = TRUE,
      buttons = rc_access_export_buttons(list(
        list(
          extend = "csv",
          text = "Download current page (CSV)",
          filename = "current",
          exportOptions = list(modifier = list(page = "current"), columns = ":visible")
        ),
        list(
          extend = "excel",
          text = "Download current page (Excel)",
          filename = "current",
          exportOptions = list(modifier = list(page = "current"), columns = ":visible")
        )
      )),
      # Tag the ID column's cells so we can bind a click handler only there
      columnDefs = list(list(
        targets = id_target - 1,     # DataTables is 0-based
        className = "dt-id"
      ))
    ),
    # JS callback: fire event when clicking on ID cells
    callback = DT::JS(translon_simplified_callback(names(data), ns), sprintf("
      var tbl = table.table().node();
      $(tbl).on('click.dt', 'td.dt-id', function() {
        var info    = table.cell(this).index();         // {row, column}
        var rowData = table.row(info.row).data();       // array of cell values
        var theID   = rowData[info.column];             // value in ID cell

        // send to Shiny (module-safe)
        Shiny.setInputValue('%s', {
          id:  theID,
          row: info.row + 1,
          col: info.column + 1
        }, {priority: 'event'});
      });
    ", ns("translon_id_click")))
  )
}

translon_name_regex <- function() "^(?:TC|T)\\d+$"
