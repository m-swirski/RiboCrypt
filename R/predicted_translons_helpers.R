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

#' Folders of the legacy translon structure predictions
#'
#' `<pep_dir>/0` holds its models directly, `<pep_dir>/1..17` and `<pep_dir>/nRNA_1..9` in a
#' `predictions` sub folder. (Was `seq(0:17)`, i.e. 1..18: folder 0 was never searched.)
#' @param pep_dir protein_structure_predictions directory of the reference
#' @return character, existing folders
#' @keywords internal
translon_structure_dirs <- function(pep_dir) {
  dirs <- c(file.path(pep_dir, "0"),
            file.path(pep_dir, c(as.character(0:17), paste0("nRNA_", seq_len(9))), "predictions"))
  dirs[dir.exists(dirs)]
}

#' Peptide ids with a predicted structure (cached by directory + mtime)
#' @param pep_dir protein_structure_predictions directory of the reference
#' @return character ids ("pep123")
#' @keywords internal
translon_structure_ids <- function(pep_dir) {
  indexed <- names(structure_cache_translons(dirname(pep_dir)))  # protein_structures/index.csv
  if (!dir.exists(pep_dir)) return(unique(indexed))
  key <- paste0("structures|", pep_dir, "|", format(as.numeric(file.mtime(pep_dir)), digits = 15))
  if (length(indexed)) return(unique(c(indexed, translon_structure_ids_folders(pep_dir, key))))
  translon_structure_ids_folders(pep_dir, key)
}

#' @rdname translon_structure_ids
#' @param key memory cache key
#' @keywords internal
translon_structure_ids_folders <- function(pep_dir, key) {
  if (rc_mem_has("translon_atlas", key)) return(rc_mem_get("translon_atlas", key))
  files <- unlist(lapply(translon_structure_dirs(pep_dir), list.files, pattern = "_unrelaxed_rank_001_alphafold2_ptm_.*\\.pdb$"))
  ids <- unique(sub("_unrelaxed_rank_001_alphafold2_ptm_.*$", "", files))
  rc_mem_set("translon_atlas", key, ids)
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
  if (rc_mem_has("translon_atlas", key)) return(rc_mem_get("translon_atlas", key)$value)  # boxed: NULL is a result
  # precomputed product (translon_start_codons_build()): the genome FASTA read took 3-14 s per species
  out <- translon_start_codons_read(path, nrow(table))
  if (is.null(out)) out <- translon_genome_start_codons_compute(df, ranges, nrow(table))
  rc_mem_set("translon_atlas", key, list(value = out))
  out
}

#' Start codons of the translon ranges from the genome (translon_genome_start_codons() without cache)
#' @param df ORFik experiment of the species (genome: df@fafile)
#' @param ranges path of the translon ranges (.rds, same row order as the table)
#' @param n rows of the table (NULL is returned when the ranges differ)
#' @return named character ("1", "2", ...) or NULL
#' @keywords internal
translon_genome_start_codons_compute <- function(df, ranges, n) {
  grl <- readRDS(ranges)
  if (length(grl) != n) return(NULL)
  tryCatch({
    sc <- ORFik::startCodons(grl, is.sorted = TRUE)  # a codon over an exon junction has 2 pieces
    seqs <- as.character(Biostrings::getSeq(Rsamtools::FaFile(df@fafile), unlist(sc, use.names = FALSE)))
    translon_join_codon_pieces(seqs, lengths(sc))
  }, error = function(e) NULL)
}

#' Join the genome pieces of each start codon (upper case, named by translon index)
#'
#' Same result as `toupper(vapply(split(seqs, rep(seq_along(n), n)), paste, character(1), collapse = ""))`
#' (2.2 s for 28,657 mouse translons) without splitting: single-piece codons are taken as they are.
#' @param seqs character, one per piece (unlist of ORFik::startCodons())
#' @param n integer, pieces per codon
#' @keywords internal
translon_join_codon_pieces <- function(seqs, n) {
  if (!length(n) || any(n == 0L)) return(toupper(vapply(split(seqs, rep(seq_along(n), n)), paste, character(1), collapse = "")))
  end <- cumsum(n)
  out <- seqs[end]
  multi <- which(n > 1L)
  if (length(multi)) out[multi] <- vapply(multi, function(i) paste(seqs[(end[i] - n[i] + 1L):end[i]], collapse = ""), character(1))
  names(out) <- as.character(seq_along(n))
  toupper(out)
}

#' File of the precomputed start codons of a translon table (product `translon_start_codons`, schema v1)
#' @param path translon table (.fst)
#' @keywords internal
translon_start_codons_file <- function(path) sub("\\.fst$", "_start_codons_v1.fst", path)

#' Read the precomputed start codons of a translon table, or NULL when absent or stale
#'
#' Valid when it has one row per table row and is not older than the table and its ranges file.
#' @param path translon table (.fst)
#' @param n rows of the table
#' @return named character (as translon_genome_start_codons_compute()) or NULL
#' @keywords internal
translon_start_codons_read <- function(path, n) {
  f <- translon_start_codons_file(path)
  if (!file.exists(f)) return(NULL)
  ranges <- sub("\\.fst$", "_ranges.rds", path)
  newest <- max(file.mtime(c(path, ranges[file.exists(ranges)])))
  if (file.mtime(f) < newest) return(NULL)
  x <- tryCatch(fst::read_fst(f, columns = "start_codon")$start_codon, error = function(e) NULL)
  if (length(x) != n) return(NULL)
  names(x) <- as.character(seq_len(n))
  x
}

#' Build the start-codon product of every translon table that stores no start codon
#'
#' Writes `<table>_start_codons_v1.fst` (one column `start_codon`, row order of the table) beside each
#' `predicted_translons_with_sequence.fst` that has neither `start_codons` nor `sequence_DNA` but has a
#' ranges file; existing tables are not changed. A product that is up to date is kept.
#' @param ref_root references directory (parent of the organism directories)
#' @param experiment_of function(species_dir) -> ORFik experiment of the species (genome)
#' @param force logical, rebuild up-to-date products too
#' @return data.table(species_dir, path, rows, status, seconds)
#' @keywords internal
translon_start_codons_build <- function(ref_root, experiment_of, force = FALSE) {
  tables <- translon_atlas_tables(ref_root)
  data.table::rbindlist(lapply(seq_len(nrow(tables)), function(i) {
    path <- tables$path[i]
    t0 <- Sys.time()
    status <- tryCatch({
      cols <- fst::metadata_fst(path)$columnNames
      n <- fst::metadata_fst(path)$nrOfRows
      ranges <- sub("\\.fst$", "_ranges.rds", path)
      if (any(c("start_codons", "sequence_DNA") %in% cols)) "has start codon column" else
      if (!file.exists(ranges)) "no ranges file" else
      if (!force && !is.null(translon_start_codons_read(path, n))) "up to date" else {
        sc <- translon_genome_start_codons_compute(experiment_of(tables$species_dir[i]), ranges, n)
        if (is.null(sc)) "ranges do not match the table" else {
          out <- translon_start_codons_file(path)
          tmp <- paste0(out, ".tmp", Sys.getpid())
          fst::write_fst(data.frame(start_codon = unname(sc), stringsAsFactors = FALSE), tmp, compress = 75)
          if (!file.rename(tmp, out)) stop("could not move ", tmp)
          "written"
        }
      }
    }, error = function(e) paste("error:", conditionMessage(e)))
    data.table::data.table(species_dir = tables$species_dir[i], path = path,
                           rows = tryCatch(fst::metadata_fst(path)$nrOfRows, error = function(e) NA_integer_),
                           status = status, seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2))
  }))
}

#' Read the TI support product (cached by path + mtime)
#' @keywords internal
translon_ti_read_product <- function(path) {
  key <- paste0("ti|", path, "|", format(as.numeric(file.mtime(path)), digits = 15))
  if (rc_mem_has("translon_atlas", key)) return(rc_mem_get("translon_atlas", key))
  out <- fst::read_fst(path, as.data.table = TRUE)
  rc_mem_set("translon_atlas", key, out)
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
translon_table_with_links <- function(data, host, tails = translon_link_tails(data)) {
  # the host is a plain prefix of every URL (make_rc_url()), so '<a href=' + host + tail is the link
  data <- cbind(link = paste0('<a href=', host, tails), data)
  if ("ID" %in% colnames(data)) {
    cbind(data[, .(link, ID)], data[, !(colnames(data) %in% c("link", "ID")), with = FALSE])
  } else {
    cbind(data[, .(link)], ID = "", data[, !(colnames(data) %in% c("link", "ID")), with = FALSE])
  }
}

#' Link column of translon_table_with_links() without the app URL: URL path + query, target and label
#'
#' Host-independent, so it is computed once per table and filter set (60,784 URLs, ~0.7 s) and each app
#' URL only prefixes it (translon_table_widget()).
#' @param data data.table of display columns (attribute "exp")
#' @return character, one per row
#' @keywords internal
translon_link_tails <- function(data) {
  urls <- translon_rc_urls(data, "")
  paste0(urls, ' target=\"_blank\">', translon_link_labels(data, length(urls)), '</a>')
}

#' Text of the translon link column: the translon's ID, the same in every filter, sort and export
#'
#' Was "Translon_<row number>" of the current filter set, so one translon had a different label per filter
#' and the label was exported as if it identified the translon (nightly QA 2026-12-26). Rows without an ID
#' read "Open".
#' @param data data.table of display columns
#' @param n integer, number of rows
#' @return character(n)
#' @keywords internal
translon_link_labels <- function(data, n = nrow(data)) {
  id <- if ("ID" %in% names(data)) as.character(data[["ID"]]) else rep(NA_character_, n)
  id[is.na(id) | !nzchar(trimws(id))] <- "Open"
  htmltools::htmlEscape(id)
}

# Generalized function to render the DT table.
render_translon_datatable <- function(data, session, add_links = TRUE, selection = "none") {
  ns <- session$ns
  # Add URL
  if (add_links) data <- translon_table_with_links(data, getHostFromURL(session))

  # Which column is ID?
  id_target <- which(names(data) == "ID")
  if (length(id_target) != 1) stop("ID column not found or ambiguous")

  rc_table(
    data,
    filter = "top",
    selection = selection,
    escape = FALSE,
    export = list(
      list(
        extend = "csv",
        text = "CSV (page)",
        filename = "current",
        action = translon_settled_export_action("csv"),
        exportOptions = list(modifier = list(page = "current"), columns = ":visible")
      ),
      list(
        extend = "excel",
        text = "Excel (page)",
        filename = "current",
        action = translon_settled_export_action("excel"),
        exportOptions = list(modifier = list(page = "current"), columns = ":visible")
      )
    ),
    # Tag the ID column's cells so we can bind a click handler only there
    options = list(columnDefs = list(list(
      targets = id_target - 1,     # DataTables is 0-based
      className = "dt-id"
    ))),
    # JS callback: fire event when clicking on ID cells
    callback = DT::JS(translon_simplified_callback(names(data), ns), translon_pending_tracker_js(),
      # link audit 2026-12-16 (1c): the sort order reaches the server (Copy link carries it)
      sprintf("table.on('order.dt', function() { Shiny.setInputValue('%s', table.order().map(function(o) { return [o[0], o[1]]; })); });",
              ns("translon_table_order")), sprintf("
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

#' Page exports of the translon table wait for a pending filter (QA round 2, 03)
#'
#' The table is server-side: after a column filter or search is typed, DataTables keeps the previous page
#' until the server answers, and a client-side "CSV (page)" export clicked in between saved that old page.
#' translon_pending_tracker_js() marks the table pending from the moment a filter / search box changes (or a
#' request is sent) until the next draw; translon_settled_export_action() runs the normal Buttons export
#' at once when nothing is pending, else after that draw (the button is disabled meanwhile; at most 15 s).
#' @param kind "csv" or "excel"
#' @return DT::JS
#' @keywords internal
translon_settled_export_action <- function(kind = c("csv", "excel")) {
  kind <- match.arg(kind)
  DT::JS(sprintf("function(e, dt, node, config, cb) {
  var self = this, base = $.fn.dataTable.ext.buttons['%sHtml5'] || $.fn.dataTable.ext.buttons['%s'];
  var run = function() { base.action.call(self, e, dt, node, config, cb); };
  var $t = $(dt.table().node());
  if (!$t.data('rcPending')) return run();
  var done = false, $b = $(node).addClass('disabled').attr('aria-busy', 'true');
  var fire = function() {
    if (done) return; done = true; clearTimeout(tm); dt.off('draw.rcexport');
    $b.removeClass('disabled').removeAttr('aria-busy'); run();
  };
  var tm = setTimeout(fire, 15000);
  dt.on('draw.rcexport', function() { if (!$t.data('rcPending')) fire(); });
}", kind, kind))
}

#' @rdname translon_settled_export_action
#' @keywords internal
translon_pending_tracker_js <- function() {
  "(function(table) {
  var $n = $(table.table().node()), $c = $(table.table().container());
  $c.on('input.rcpending', 'thead input, .dataTables_filter input, .dt-search input', function() { $n.data('rcPending', true); });
  table.on('preXhr.dt', function() { $n.data('rcPending', true); });
  table.on('draw.dt', function() { $n.data('rcPending', false); });
})(table);"
}
