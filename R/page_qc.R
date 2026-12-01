# "Periodicity at a gene" (collapsed panel of QC -> Library): the per-gene frame / periodogram view
# of the old "Frame bias" page, now read from the indexed collection coverage of one library
# (collection_tables_indexed/coverage_index.fst) instead of loading the library's reads.

#' Frame shares and periodogram of a P-site coverage vector along a CDS
#' @param counts numeric, P-sites per CDS nt (first nt = first nt of the start codon)
#' @return list(frames = data.table(frame, psites, share), spectrum = data.table(period, amplitude),
#' psites = total)
#' @keywords internal
qc_gene_periodicity <- function(counts) {
  counts <- as.numeric(counts)
  counts[!is.finite(counts)] <- 0
  frame <- (seq_along(counts) - 1L) %% 3L
  f <- vapply(0:2, function(i) sum(counts[frame == i]), numeric(1))
  frames <- data.table::data.table(frame = 0:2, psites = f, share = f / max(sum(f), 1))
  spectrum <- data.table::data.table(period = numeric(), amplitude = numeric())
  if (length(counts) >= 12L && sum(counts) > 0 && stats::var(counts) > 0) {
    s <- stats::spec.pgram(counts, taper = 0, detrend = FALSE, plot = FALSE)
    spectrum <- data.table::data.table(period = 1 / s$freq, amplitude = s$spec)[period <= 10]
  }
  list(frames = frames, spectrum = spectrum, psites = sum(counts))
}

#' Plot of qc_gene_periodicity(): frame bars and periodogram (3-nt period marked)
#' @param res qc_gene_periodicity()
#' @param title character
#' @keywords internal
qc_gene_periodicity_plot <- function(res, title = "") {
  cols <- frame_color_themes("R")
  bars <- plotly::plot_ly(x = c("Frame 0", "Frame +1", "Frame +2"), y = 100 * res$frames$share, type = "bar",
                          marker = list(color = cols), showlegend = FALSE,
                          text = sprintf("%.1f%% (%s P-sites)", 100 * res$frames$share, qc_format_count(res$frames$psites)),
                          hoverinfo = "text", textposition = "none")
  bars <- plotly::layout(bars, yaxis = list(title = "% of CDS P-sites"))
  spec <- plotly::plot_ly(x = res$spectrum$period, y = res$spectrum$amplitude, type = "scatter", mode = "lines",
                          line = list(color = qc_colours()[["library"]]), showlegend = FALSE,
                          hoverinfo = "x+y")
  spec <- plotly::layout(spec, xaxis = list(title = "Period (nt)"), yaxis = list(title = "Amplitude"),
                         shapes = list(list(type = "line", x0 = 3, x1 = 3, y0 = 0, y1 = 1, yref = "paper",
                                            line = list(dash = "dot", color = "#444444"))))
  p <- plotly::subplot(bars, spec, widths = c(0.35, 0.65), titleX = TRUE, titleY = TRUE, margin = 0.06)
  qc_plotly_finish(plotly::layout(p, title = list(text = title, font = list(size = 13))), "RC_qc_gene_periodicity",
                   margin = list(l = 60, r = 20, t = 40, b = 50))
}

#' Transcript of a gene or transcript id with the longest CDS
#' @param id character, gene symbol, gene id or transcript id
#' @param cds GRangesList of CDSs (names = transcript ids)
#' @param symbols data.table from ORFik::symbols() (may be empty)
#' @return character transcript id or NULL
#' @keywords internal
qc_gene_transcript <- function(id, cds, symbols = NULL) {
  id <- trimws(id)
  if (!nzchar(id)) return(NULL)
  if (id %in% names(cds)) return(id)
  tx <- character()
  if (!is.null(symbols) && nrow(symbols)) {
    hit <- vapply(symbols, function(col) is.character(col) && any(toupper(col) == toupper(id), na.rm = TRUE), logical(1))
    tx_col <- intersect(c("ensembl_tx_name", "tx_name"), names(symbols))
    if (any(hit) && length(tx_col)) {
      rows <- Reduce(`|`, lapply(names(symbols)[hit], function(n) toupper(symbols[[n]]) %in% toupper(id)))
      tx <- intersect(symbols[[tx_col[1]]][rows], names(cds))
    }
  }
  if (!length(tx)) return(NULL)
  w <- sum(BiocGenerics::width(cds[tx]))
  tx[which.max(w)]
}

#' CDS ranges and gene symbols of a collection, loaded once per process
#' @param df ORFik experiment
#' @return list(cds, symbols)
#' @keywords internal
qc_gene_annotation <- function(df) {
  key <- paste("gene_annotation", ORFik::name(df), df@txdb)
  hit <- qc_cache[[key]]
  if (!is.null(hit)) return(hit)
  value <- list(cds = ORFik::loadRegion(df, "cds"), symbols = suppressMessages(ORFik::symbols(df)))
  assign(key, value, envir = qc_cache)
  value
}

#' Periodicity at a gene: UI (collapsed accordion panel)
#' @keywords internal
qc_gene_periodicity_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::accordion(open = FALSE, bslib::accordion_panel(
    "Periodicity at a gene", icon = shiny::icon("wave-square"),
    bslib::layout_columns(col_widths = c(6, 3),
      shiny::textInput(ns("gene"), NULL, placeholder = "Gene symbol or transcript id, e.g. ACTB"),
      shiny::actionButton(ns("go"), "Show", icon = shiny::icon("magnifying-glass"))),
    shinycssloaders::withSpinner(plotly::plotlyOutput(ns("plot"), height = "300px"), color = "#0dc5c1"),
    shiny::helpText("P-sites of this library along the CDS (longest isoform) from the indexed collection coverage:",
                    "share per frame and the periodogram; a peak at 3 nt is codon periodicity.")))
}

#' Periodicity at a gene: server
#' @param id module id
#' @param collection reactive ORFik experiment (collection)
#' @param run reactive Run
#' @keywords internal
qc_gene_periodicity_server <- function(id, collection, run) {
  shiny::moduleServer(id, function(input, output, session) {
    annotation <- shiny::reactive(qc_gene_annotation(collection()))
    output$plot <- plotly::renderPlotly({
      df <- collection()
      index <- file.path(collection_dir_from_exp(df), "coverage_index.fst")
      shiny::validate(shiny::need(file.exists(index), "This collection has no indexed coverage."))
      a <- annotation()
      tx <- qc_gene_transcript(input$gene, a$cds, a$symbols)
      shiny::validate(shiny::need(!is.null(tx), paste("No coding transcript found for", input$gene)))
      cov <- load_collection(index, grl = a$cds[tx], columns = run())
      shiny::validate(shiny::need(ncol(cov) >= 1L, "This library is not in the indexed coverage."))
      res <- qc_gene_periodicity(cov[[1]])
      qc_gene_periodicity_plot(res, sprintf("%s at %s (%s), %s CDS P-sites", run(), input$gene, tx,
                                            qc_format_count(res$psites)))
    }) |> shiny::bindCache(ORFik::name(collection()), run(), toupper(trimws(input$gene))) |>
      shiny::bindEvent(input$go)
  })
}
