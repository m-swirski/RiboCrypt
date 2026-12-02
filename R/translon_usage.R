# Translon usage across libraries (app v2 phase 3, builder F1; design_features/SPECS.md item 4):
# for one translon, in which tissues / cell lines / selections it is used relative to its host CDS
# and in how much of the atlas it is seen at all. Coverage comes from the collection megafst tiles
# through the loader of the MegaBrowser (collection_path_from_exp() + load_collection()).
#
# Rules:
#   - Per library: density = P-sites per nt of the translon and of the CDS. Where translon and CDS
#     overlap, both regions are counted on their NON-overlapping part (megabrowser_clean_cds()
#     rule); a translon inside the CDS has no separable region and gets no ratio.
#   - No pseudo-counts. A library enters the ratio with >= 30 P-sites in the CDS region; its ratio
#     may be 0. A study's value = log2 of the MEDIAN ratio of its libraries; a study whose median
#     is 0 has no log ratio and is counted as "translon not detected".
#   - Groups are summarised over study values (>= 3 studies for a box). No library-level test
#     (megabrowser_translon_test() treats libraries as replicates: not used here).
#   - Two selection groups: only studies that contain both; statistic = median of the per-study
#     differences; 95 % CI = percentile bootstrap over studies; shown from 5 shared studies.
#   - Libraries with an initiation inhibitor (harringtonine, lactimidomycin) are excluded from the
#     tissue | cell line ratios by default: they raise start-site and leader signal by design. The
#     user's own selection groups are used as given (a chx vs harr contrast is legitimate), with a note.

#' Transcript-coordinate regions of a translon and its host CDS
#' @param translon IRanges of the translon in transcript coordinates (exons already joined)
#' @param cds IRanges of the CDS in transcript coordinates, or NULL (non-coding transcript)
#' @return list(translon = counted translon part, cds = counted CDS part or NULL, start = first nt of
#' the translon (frame anchor), cds_start = first nt of the CDS (its frame anchor), translon_nt, cds_nt, overlap_nt, note = NULL or a sentence about
#' the overlap handling)
#' @keywords internal
translon_usage_regions <- function(translon, cds = NULL) {
  translon <- IRanges::reduce(translon)
  start <- min(IRanges::start(translon))
  full_nt <- sum(IRanges::width(translon))
  if (is.null(cds) || !length(cds)) {
    return(list(translon = translon, cds = NULL, start = start, cds_start = NA_integer_, translon_nt = full_nt, cds_nt = 0L, overlap_nt = 0L,
                note = "The transcript has no annotated CDS: no translon : CDS ratio."))
  }
  cds <- IRanges::reduce(cds)
  overlap_nt <- sum(IRanges::width(IRanges::intersect(translon, cds)))
  clean_translon <- IRanges::setdiff(translon, cds)
  clean_cds <- IRanges::setdiff(cds, translon)
  note <- if (overlap_nt == 0L) NULL else if (!length(clean_translon))
    "The translon lies inside the CDS: its P-sites cannot be separated from the CDS, so no ratio and no frame share are given." else
    sprintf("The translon overlaps the CDS by %s nt: translon and CDS are counted on their non-overlapping parts (%s nt and %s nt).",
            format(overlap_nt, big.mark = ","), format(sum(IRanges::width(clean_translon)), big.mark = ","),
            format(sum(IRanges::width(clean_cds)), big.mark = ","))
  list(translon = clean_translon, cds = clean_cds, start = start, cds_start = min(IRanges::start(cds)), translon_nt = sum(IRanges::width(clean_translon)),
       cds_nt = sum(IRanges::width(clean_cds)), overlap_nt = overlap_nt, note = note)
}

#' Per-library usage of a translon from the raw coverage of its transcript
#'
#' @param raw positions x libraries count matrix (row i = transcript position i, column names = Run)
#' @param regions translon_usage_regions()
#' @param min_cds P-sites in the counted CDS region a library needs for a ratio
#' @return data.table(Run, translon_psites, cds_psites, in_frame (P-sites in the translon's frame),
#' cds_in_frame (CDS P-sites in the CDS frame: the reference for the frame share),
#' translon_density, cds_density, ratio (translon / CDS density; NA below `min_cds` or without a
#' separable region; 0 allowed))
#' @keywords internal
translon_usage_table <- function(raw, regions, min_cds = 30) {
  raw <- as.matrix(raw)
  if (is.null(colnames(raw)) || anyDuplicated(colnames(raw))) stop("Coverage columns must be unique Runs")
  pos <- function(ranges) {
    if (is.null(ranges) || !length(ranges)) return(integer())
    p <- unlist(lapply(seq_along(ranges), function(i) seq.int(IRanges::start(ranges)[i], IRanges::end(ranges)[i])))
    p[p >= 1L & p <= nrow(raw)]
  }
  tp <- pos(regions$translon); cp <- pos(regions$cds)
  sums <- function(p) if (length(p)) colSums(raw[p, , drop = FALSE]) else rep(0, ncol(raw))
  translon_psites <- sums(tp); cds_psites <- sums(cp)
  in_frame <- sums(tp[(tp - regions$start) %% 3L == 0L])
  cds_in_frame <- if (length(cp)) sums(cp[(cp - regions$cds_start) %% 3L == 0L]) else rep(0, ncol(raw))
  out <- data.table::data.table(Run = colnames(raw), translon_psites = as.numeric(translon_psites), cds_psites = as.numeric(cds_psites),
                                in_frame = as.numeric(in_frame), cds_in_frame = as.numeric(cds_in_frame))
  out[, translon_density := if (length(tp)) translon_psites / length(tp) else NA_real_]
  out[, cds_density := if (length(cp)) cds_psites / length(cp) else NA_real_]
  out[, ratio := ifelse(length(tp) > 0L & length(cp) > 0L & cds_psites >= min_cds, translon_density / cds_density, NA_real_)]
  out[]
}

#' Headline numbers of the usage panel
#' @param libs usage table joined to metadata (translon_usage_libraries())
#' @param min_psites P-sites in the translon for "seen"
#' @param min_frame P-sites in the translon a study needs for its frame share
#' @return list(n_libraries, n_seen, n_studies, n_studies_seen, frame_pooled, frame_q25, frame_q75,
#' frame_studies, frame_cds (pooled in-frame share of the host CDS in the same libraries), n_ratio (libraries with a ratio), n_ratio_zero, min_psites)
#' @keywords internal
translon_usage_stats <- function(libs, min_psites = 10, min_frame = 30) {
  per_study <- libs[, .(seen = any(translon_psites >= min_psites), psites = sum(translon_psites), in_frame = sum(in_frame)), by = study]
  fr <- per_study[psites >= min_frame, in_frame / psites]
  q <- if (length(fr)) stats::quantile(fr, c(.25, .75), names = FALSE) else c(NA_real_, NA_real_)
  total <- sum(libs$translon_psites)
  list(n_libraries = nrow(libs), n_seen = sum(libs$translon_psites >= min_psites), n_studies = nrow(per_study),
       n_studies_seen = sum(per_study$seen), frame_pooled = if (total > 0) sum(libs$in_frame) / total else NA_real_,
       frame_q25 = q[1], frame_q75 = q[2], frame_studies = length(fr),
       frame_cds = if (sum(libs$cds_psites) > 0) sum(libs$cds_in_frame) / sum(libs$cds_psites) else NA_real_, n_ratio = sum(!is.na(libs$ratio)),
       n_ratio_zero = sum(libs$ratio %in% 0), min_psites = min_psites)
}

#' Join the usage table to the sample metadata by Run
#' @param usage translon_usage_table()
#' @param metadata data.frame(Run, BioProject, TISSUE, CELL_LINE, INHIBITOR, LIBRARYTYPE)
#' @return data.table: usage columns + study, group (tissue | cell line), inhibitor, initiation
#' (logical); Ribo-seq libraries with metadata only (attribute "n_no_metadata")
#' @keywords internal
translon_usage_libraries <- function(usage, metadata) {
  metadata <- data.table::as.data.table(metadata)
  i <- match(usage$Run, metadata$Run)
  col <- function(name) if (name %in% names(metadata)) as.character(metadata[[name]])[i] else rep(NA_character_, length(i))
  x <- data.table::copy(usage)
  study <- col("BioProject")
  if (all(is.na(study))) study <- col("study_accession")
  x[, `:=`(study = study, group = gene_group_label(metadata)[i], inhibitor = gene_card_inhibitor_label(col("INHIBITOR")))]
  x[, initiation := gene_card_is_initiation_inhibitor(inhibitor)]
  type <- col("LIBRARYTYPE")
  keep <- !is.na(i) & !is.na(x$study) & nzchar(x$study) & (is.na(type) | type %in% gene_card_ribo_types())
  out <- x[keep]
  data.table::setattr(out, "n_no_metadata", sum(!keep))
  out[]
}

#' Study values of the translon : CDS ratio within groups
#'
#' Study value = log2(median ratio of the study's libraries in the group); studies whose median
#' ratio is 0 have no value and are counted in `n_zero`.
#' @param libs translon_usage_libraries()
#' @param by "group" (tissue | cell line), "inhibitor", or a named character vector Run -> group
#' (selection groups)
#' @param include_initiation keep libraries with an initiation inhibitor (always kept for by = "inhibitor")
#' @return list(studies = data.table(group, study, n_libraries, value), stats = gene_group_stats(),
#' n_zero = studies with median ratio 0, n_libraries)
#' @keywords internal
translon_usage_groups <- function(libs, by = "group", include_initiation = FALSE, min_studies = 3L) {
  x <- libs[!is.na(ratio)]
  if (!include_initiation && !identical(by, "inhibitor")) x <- x[initiation == FALSE]
  x[, g := if (length(by) == 1L && is.null(names(by))) as.character(x[[by]]) else as.character(by[Run])]
  x <- x[!is.na(g) & nzchar(g)]
  med <- x[, .(n_libraries = .N, ratio = stats::median(ratio)), by = .(group = g, study)]
  studies <- med[ratio > 0, .(group, study, n_libraries, value = log2(ratio))]
  list(studies = studies, stats = if (nrow(studies)) gene_group_stats(studies, min_studies) else NULL,
       n_zero = sum(med$ratio <= 0), n_libraries = nrow(x))
}

#' Paired-study difference of translon usage between two groups of libraries
#'
#' Only studies that contain both groups are used. Per study: log2(median ratio in B) -
#' log2(median ratio in A) (both medians must be > 0). Estimate = median of the per-study
#' differences; CI = percentile bootstrap over studies. One translon = one comparison: exploratory,
#' no p-value.
#' @param libs translon_usage_libraries() (Run, study, ratio, initiation)
#' @param groups named list of two character vectors of Runs (A first, B second)
#' @param n_boot bootstrap resamples
#' @param seed fixed seed (the global RNG state is restored)
#' @param min_studies shared studies needed for an estimate
#' @param include_initiation keep libraries with an initiation inhibitor
#' @return list(a, b (group names), n_shared (studies with both groups and a defined difference),
#' n_both (studies containing both groups), diffs = data.table(study, a, b, diff, n_a, n_b),
#' estimate, lo, hi, message (NULL or why there is no estimate))
#' @keywords internal
translon_usage_paired_diff <- function(libs, groups, n_boot = 2000L, seed = 1L, min_studies = 5L, include_initiation = FALSE) {
  stopifnot(is.list(groups), length(groups) == 2L, !is.null(names(groups)))
  x <- libs[!is.na(ratio)]
  if (!include_initiation) x <- x[initiation == FALSE]
  x[, g := ifelse(Run %in% groups[[1]], "a", ifelse(Run %in% groups[[2]], "b", NA_character_))]
  x <- x[!is.na(g)]
  med <- x[, .(n = .N, ratio = stats::median(ratio)), by = .(study, g)]
  wide <- merge(med[g == "a", .(study, a = ratio, n_a = n)], med[g == "b", .(study, b = ratio, n_b = n)], by = "study")
  n_both <- nrow(wide)
  diffs <- wide[a > 0 & b > 0][, diff := log2(b) - log2(a)]
  out <- list(a = names(groups)[1], b = names(groups)[2], n_shared = nrow(diffs), n_both = n_both, diffs = diffs,
              estimate = NA_real_, lo = NA_real_, hi = NA_real_, message = NULL)
  if (nrow(diffs) < min_studies) {
    out$message <- sprintf("Too few studies with both groups (%d with a defined ratio in both; %d needed): no paired comparison.",
                           nrow(diffs), as.integer(min_studies))
    return(out)
  }
  d <- diffs$diff
  boot <- local({
    old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (is.null(old)) suppressWarnings(rm(".Random.seed", envir = globalenv())) else assign(".Random.seed", old, envir = globalenv()))
    set.seed(seed)
    idx <- matrix(sample.int(length(d), length(d) * n_boot, replace = TRUE), nrow = n_boot)
    apply(idx, 1L, function(i) stats::median(d[i]))
  })
  ci <- stats::quantile(boot, c(0.025, 0.975), names = FALSE)
  out$estimate <- stats::median(d); out$lo <- ci[1]; out$hi <- ci[2]
  out
}

#' Dot plot of the per-study differences with the bootstrap interval
#' @param paired translon_usage_paired_diff() with an estimate
#' @return plotly htmlwidget
#' @keywords internal
translon_usage_paired_plot <- function(paired, is_cellphone = FALSE) {
  col <- gene_card_colours()
  d <- paired$diffs[order(diff)]
  set.seed(1L)
  y <- stats::runif(nrow(d), -0.25, 0.25)
  p <- plotly::plot_ly(height = 150)
  p <- plotly::add_trace(p, type = "scatter", mode = "lines", x = c(paired$lo, paired$hi), y = c(0, 0), hoverinfo = "skip",
                         showlegend = FALSE, line = list(color = grDevices::adjustcolor(col[["main"]], alpha.f = 0.25), width = 18))
  p <- plotly::add_trace(p, type = "scatter", mode = "markers", x = d$diff, y = y, showlegend = FALSE, hoverinfo = "text",
    marker = list(color = col[["main"]], size = 9, opacity = 0.85, line = list(color = "#ffffff", width = 1)),
    text = sprintf("<b>%s</b><br>log2 ratio %s: %.2f (%d libraries)<br>log2 ratio %s: %.2f (%d libraries)<br>difference: %+.2f",
                   htmltools::htmlEscape(d$study), htmltools::htmlEscape(paired$b), log2(d$b), d$n_b,
                   htmltools::htmlEscape(paired$a), log2(d$a), d$n_a, d$diff))
  p <- plotly::add_trace(p, type = "scatter", mode = "lines", x = rep(paired$estimate, 2), y = c(-0.4, 0.4), hoverinfo = "skip",
                         showlegend = FALSE, line = list(color = col[["ink"]], width = 2))
  p <- plotly::layout(p, hovermode = "closest", dragmode = FALSE,
    shapes = list(list(type = "line", xref = "x", yref = "paper", x0 = 0, x1 = 0, y0 = 0, y1 = 1, layer = "below",
                       line = list(color = "#74888a", width = 1, dash = "dot"))),
    xaxis = list(title = list(text = if (is_cellphone) "per-study difference (log2)" else
                                sprintf("per-study difference of log2 translon : CDS ratio (%s - %s)", paired$b, paired$a), font = list(size = 12)),
                 zeroline = FALSE, gridcolor = col[["grid"]], fixedrange = TRUE),
    yaxis = list(visible = FALSE, range = c(-0.6, 0.6), fixedrange = TRUE),
    margin = list(l = 8, r = 8, t = 6, b = 44), paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
    hoverlabel = list(bgcolor = "#ffffff", bordercolor = col[["grid"]], font = list(color = col[["ink"]], size = 12)))
  plotly::config(p, displayModeBar = FALSE, responsive = TRUE)
}

#' Regions of a translon row in transcript coordinates, from the annotation
#' @param translon_gr GRanges / GRangesList (one element) of the translon (genomic)
#' @param tx character, transcript id
#' @param tx_grl GRangesList of transcript exons (contains `tx`)
#' @param cds_grl GRangesList of CDS exons (may lack `tx`)
#' @return translon_usage_regions()
#' @keywords internal
translon_usage_map_regions <- function(translon_gr, tx, tx_grl, cds_grl) {
  to_tx <- function(grl) IRanges::ranges(unlist(ORFik::pmapToTranscriptF(grl, tx_grl[tx]), use.names = FALSE))
  if (methods::is(translon_gr, "GRanges")) translon_gr <- GenomicRanges::GRangesList(translon_gr)
  names(translon_gr) <- tx
  cds <- if (tx %in% names(cds_grl)) to_tx(cds_grl[tx]) else NULL
  translon_usage_regions(to_tx(translon_gr), cds)
}

translon_usage_cache <- new.env(parent = emptyenv())

#' Raw coverage of one transcript in every library of a collection (one transcript kept per process)
#' @param df collection experiment
#' @param tx transcript id
#' @param tx_grl GRangesList of transcripts
#' @return integer matrix positions x libraries (column names = Run)
#' @keywords internal
translon_usage_coverage <- function(df, tx, tx_grl) {
  key <- paste(ORFik::name(df), tx)
  if (!identical(translon_usage_cache$key, key)) {
    path <- collection_path_from_exp(df, tx, grl_all = tx_grl)
    translon_usage_cache$value <- as.matrix(load_collection(path))
    translon_usage_cache$key <- key
  }
  translon_usage_cache$value
}

#' Usage panel UI (one block of the translon card)
#' @keywords internal
translon_usage_ui <- function(id) {
  ns <- shiny::NS(id)
  tags <- shiny::tags
  bslib::card(class = "rc-translon-usage",
    bslib::card_header(tags$span("Usage across libraries",
      tags$span(class = "rc-translon-help", title = paste("Translon : CDS P-site density per library from the collection coverage (all libraries of the",
        "active collection). Summaries are made over studies, the independent unit. Descriptive; no library-level test."), "?"))),
    tags$style(shiny::HTML(".rc-translon-usage .rc-gene-tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:12px;margin-bottom:10px}
      .rc-translon-usage .rc-gene-tile{border:1px solid var(--rc-border,#e2ebe8);border-radius:var(--rc-radius,14px);padding:12px 14px;min-width:0}
      .rc-translon-usage .rc-gene-tile-label{font-size:11px;text-transform:uppercase;letter-spacing:.08em;color:var(--rc-muted,#74888a)}
      .rc-translon-usage .rc-gene-tile-value{font-size:22px;font-weight:700;font-variant-numeric:tabular-nums;line-height:1.2}
      .rc-translon-usage .rc-gene-tile-value small{font-size:13px;font-weight:500;color:var(--rc-muted,#74888a)}
      .rc-translon-usage .rc-gene-tile-sub,.rc-translon-usage .rc-gene-note{font-size:12.5px;color:var(--rc-muted,#74888a);margin:4px 0 0}
      .rc-translon-usage .rc-usage-controls{display:flex;flex-wrap:wrap;gap:6px 16px;align-items:flex-end;margin:6px 0}
      .rc-translon-usage .rc-usage-controls .form-group{margin-bottom:0}
      .rc-translon-usage .rc-usage-controls label{font-size:12px;color:var(--rc-muted,#74888a);font-weight:500;margin-bottom:2px}
      @media (max-width:600px){.rc-translon-usage{border:0;box-shadow:none;margin-left:-18px;margin-right:-18px}
        .rc-translon-usage>.card-body,.rc-translon-usage>.card-header{padding-left:0;padding-right:0}}
      .rc-translon-usage .rc-usage-paired{font-size:14px;border-left:3px solid var(--rc-accent,#218477);background:var(--rc-surface,#f6faf8);border-radius:8px;padding:10px 12px;margin-top:10px}")),
    shiny::uiOutput(ns("body")))
}

#' Usage panel server
#'
#' Lazy: nothing is loaded until the user presses "Show usage" (cold ~5-10 s for a long gene: the
#' coverage of the transcript in every library; warm ~1 s); it then follows the selected translon.
#' @param id module id
#' @param row reactive one-row translon table (ensembl_tx_name, rc_row, coordinates) or NULL
#' @param ranges reactive GRangesList of the translon table (row order) or NULL
#' @param collection reactive collection experiment (all_samples-<Organism>) or NULL
#' @param organism reactive character, organism of the translon table
#' @param subset reactive rc_subset or NULL
#' @param metadata data.frame of sample metadata, or NULL (then the QC library table is used)
#' @return list(subset_out = reactive rc_subset or NULL)
#' @keywords internal
translon_usage_server <- function(id, row, ranges, collection, organism, subset = shiny::reactive(NULL), metadata = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    tags <- shiny::tags
    is_phone <- rc_session_is_cellphone(session)
    open <- shiny::reactiveVal(FALSE)
    subset_out <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$show, open(TRUE))
    meta <- shiny::reactive({
      m <- if (shiny::is.reactive(metadata)) metadata() else metadata
      if (is.null(m)) m <- tryCatch(qc_library_table(), error = function(e) NULL)
      m
    })
    problem <- shiny::reactive({
      r <- row()
      if (is.null(r)) return("Select a translon.")
      df <- tryCatch(collection(), error = function(e) NULL)
      if (is.null(df)) return("No collection is open: choose a species in Select first.")
      if (grepl("^local", ORFik::name(df))) return("Usage across libraries is shown for public collections only.")
      active <- as.character(BiocGenerics::organism(df))
      if (!identical(active, organism())) return(sprintf("The active collection is %s, this translon is from %s: select %s in Select to see its usage.",
                                                         active, organism(), organism()))
      if (!"ensembl_tx_name" %in% names(r) || is.na(r$ensembl_tx_name) || !nzchar(r$ensembl_tx_name)) return("This translon has no transcript id.")
      if (is.null(ranges())) return("No translon ranges file for this table.")
      if (is.null(meta())) return("No sample metadata is available.")
      NULL
    })
    annotation <- shiny::reactive({
      df <- collection()
      list(tx = ORFik::loadRegion(df, "tx"), cds = ORFik::loadRegion(df, "cds"))
    })
    usage <- shiny::reactive({
      shiny::req(open(), is.null(problem()))
      r <- row(); df <- collection(); tx <- r$ensembl_tx_name
      ann <- annotation()
      shiny::validate(shiny::need(tx %in% names(ann$tx), "The translon's transcript is not in the collection annotation."))
      t0 <- proc.time()[["elapsed"]]
      regions <- translon_usage_map_regions(ranges()[[r$rc_row]], tx, ann$tx, ann$cds)
      raw <- translon_usage_coverage(df, tx, ann$tx)
      libs <- translon_usage_libraries(translon_usage_table(raw, regions), meta())
      list(libs = libs, regions = regions, seconds = proc.time()[["elapsed"]] - t0)
    })
    by <- shiny::reactive(input$by %||% "group")
    selection_groups <- shiny::reactive({
      s <- subset()
      if (is.null(s) || !is_rc_subset(s)) return(NULL)
      tab <- rc_subset_table(s)
      stats::setNames(as.character(tab$group), tab$Run)
    })
    grouped <- shiny::reactive({
      b <- by()
      translon_usage_groups(usage()$libs, if (identical(b, "selection")) shiny::req(selection_groups()) else b,
                            include_initiation = isTRUE(input$ti) || identical(b, "selection"))
    })
    paired <- shiny::reactive({
      s <- subset()
      if (is.null(s) || length(rc_subset_group_names(s)) != 2L) return(NULL)
      g <- rc_subset_group_names(s)
      # the user's groups define the contrast (e.g. chx vs harr): every library of the selection is used
      out <- translon_usage_paired_diff(usage()$libs, s$groups[g], include_initiation = TRUE)
      out$n_initiation <- usage()$libs[Run %in% unlist(s$groups[g]) & initiation == TRUE, .N]
      out
    })
    output$body <- shiny::renderUI({
      if (!is.null(problem())) return(tags$p(class = "text-muted", problem()))
      if (!open()) return(tagList(
        tags$p(class = "rc-gene-note", "In which tissues, cell lines and selections is this translon used relative to its host CDS, and in how many libraries and studies is it seen?"),
        shiny::actionButton(ns("show"), "Show usage across libraries", icon = shiny::icon("chart-simple"), class = "btn btn-primary btn-sm"),
        tags$span(class = "rc-gene-note", style = "margin-left:8px", "Loads the transcript's coverage in every library (about 5-10 s the first time).")))
      choices <- c("Tissue | cell line" = "group", "Inhibitor" = "inhibitor", if (!is.null(shiny::isolate(selection_groups()))) c("Active selection" = "selection"))
      tagList(
        shinycssloaders::withSpinner(shiny::uiOutput(ns("tiles")), type = 8, size = 0.5, color = "#218477", proxy.height = "90px"),
        tags$div(class = "rc-usage-controls",
          shiny::selectInput(ns("by"), "Group by", choices, selected = shiny::isolate(input$by) %||% "group", width = "200px"),
          shiny::checkboxInput(ns("ti"), "Include initiation-inhibitor libraries", value = isTRUE(shiny::isolate(input$ti)))),
        # a plain block wrapper: inside the card's flex body the widget would shrink to its content width
        tags$div(style = "display:block;width:100%;min-width:0", plotly::plotlyOutput(ns("plot"), width = "100%", height = "auto")),
        shiny::uiOutput(ns("notes")),
        shiny::uiOutput(ns("paired")),
        tags$div(style = "display:flex;flex-wrap:wrap;gap:8px;margin-top:10px",
          shiny::actionButton(ns("use_seen"), "Use libraries where it is seen as selection", icon = shiny::icon("layer-group"), class = "btn btn-outline-primary btn-sm"),
          shiny::downloadButton(ns("download"), "Library table (csv)", class = "btn btn-outline-secondary btn-sm")))
    })
    shiny::observe({
      # offer "Active selection" as soon as a selection exists
      sel <- selection_groups()
      shiny::req(open())
      choices <- c("Tissue | cell line" = "group", "Inhibitor" = "inhibitor", if (!is.null(sel)) c("Active selection" = "selection"))
      current <- shiny::isolate(input$by) %||% "group"
      shiny::updateSelectInput(session, "by", choices = choices, selected = if (current %in% choices) current else "group")
    })
    output$tiles <- shiny::renderUI({
      u <- usage(); s <- translon_usage_stats(u$libs)
      big <- function(x) format(x, big.mark = ",")
      tile <- function(label, value, sub) tags$div(class = "rc-gene-tile", tags$div(class = "rc-gene-tile-label", label),
                                                   tags$div(class = "rc-gene-tile-value", value), tags$div(class = "rc-gene-tile-sub", sub))
      separable <- u$regions$translon_nt > 0L
      tags$div(class = "rc-gene-tiles",
        tile(sprintf("Seen (>= %d P-sites)", as.integer(s$min_psites)), tagList(big(s$n_seen), tags$small(paste0(" / ", big(s$n_libraries), " libraries"))),
             sprintf("%s of %s studies have a library with it", big(s$n_studies_seen), big(s$n_studies))),
        tile("In-frame share (pooled)", if (!separable || is.na(s$frame_pooled)) "n/a" else sprintf("%.0f %%", 100 * s$frame_pooled),
             if (!separable || !s$frame_studies) "P-sites in the translon's reading frame" else
               sprintf("of P-sites in the translon; quartiles over %s studies: %.0f to %.0f %%.%s 33 %% = no periodicity", big(s$frame_studies),
                       100 * s$frame_q25, 100 * s$frame_q75, if (is.na(s$frame_cds)) "" else sprintf(" Host CDS, same libraries: %.0f %%.", 100 * s$frame_cds))),
        tile("Libraries with a ratio", big(s$n_ratio), sprintf(">= 30 P-sites in the CDS; %s of them have 0 in the translon", big(s$n_ratio_zero))))
    })
    output$plot <- plotly::renderPlotly({
      g <- grouped()
      if (is.null(g$stats)) return(rc_empty_plot("No study has a defined translon : CDS ratio."))
      col <- gene_card_colours()
      b <- by()
      stats <- if (identical(b, "selection")) g$stats[order(match(group, rc_subset_group_names(subset())))] else if (identical(b, "inhibitor"))
        g$stats[order(-n_studies, group)] else g$stats
      rows <- rc_strip_rows(stats, NULL, max_rows = 25L, only_boxes = identical(b, "group") && sum(stats$box) > 0L)
      colours <- if (identical(b, "inhibitor")) stats::setNames(ifelse(gene_card_is_initiation_inhibitor(rows$group), col[["selection"]], col[["main"]]), rows$group)
                 else if (identical(b, "selection")) stats::setNames(rep(col[["selection"]], nrow(rows)), rows$group) else NULL
      rc_study_strip_plot(g$studies, rows, scale = "linear",
        x_title = if (is_phone) "log2 translon : CDS" else "log2 translon : CDS P-site density (0 = same density as the CDS)",
        value_label = "log2 ratio", digits = 2L, row_colours = colours, zero_line = TRUE, is_cellphone = is_phone)
    })
    output$notes <- shiny::renderUI({
      u <- usage(); g <- grouped()
      tagList(
        tags$p(class = "rc-gene-note", "One dot = one study: log2 of the median translon : CDS density ratio of its libraries. Box = quartiles over studies, from 3 studies.",
               sprintf("%s studies have a median ratio of 0 (translon not detected) and are not drawn.", format(g$n_zero, big.mark = ",")),
               if (!isTRUE(input$ti) && !by() %in% c("inhibitor", "selection")) "Harringtonine / lactimidomycin libraries are excluded (they raise start-site signal by design)."),
        if (!is.null(u$regions$note)) tags$p(class = "rc-gene-note", shiny::icon("circle-info"), u$regions$note),
        if (attr(u$libs, "n_no_metadata") > 0L) tags$p(class = "rc-gene-note", sprintf("%s libraries of the collection have no curated metadata and are not shown.",
                                                                                 format(attr(u$libs, "n_no_metadata"), big.mark = ","))))
    })
    output$paired <- shiny::renderUI({
      p <- paired()
      if (is.null(p)) {
        s <- subset()
        return(if (!is.null(s)) tags$p(class = "rc-gene-note", sprintf("The active selection has %d group%s: a paired-study comparison needs exactly 2.",
                                                                     length(rc_subset_group_names(s)), if (length(rc_subset_group_names(s)) == 1L) "" else "s")))
      }
      tags$div(class = "rc-usage-paired",
        tags$strong(sprintf("Paired-study difference: %s vs %s", p$b, p$a)),
        if (!is.null(p$message)) tags$p(class = "rc-gene-note", p$message, sprintf("(%d studies contain both groups.)", p$n_both)) else tagList(
          tags$p(style = "margin:4px 0 0", sprintf("Median per-study difference of log2 translon : CDS ratio (%s - %s) = %+.2f, 95 %% bootstrap interval %+.2f to %+.2f, from %d studies that contain both groups.",
                                                 p$b, p$a, p$estimate, p$lo, p$hi, p$n_shared)),
          tags$div(style = "display:block;width:100%;min-width:0", plotly::plotlyOutput(ns("paired_plot"), width = "100%", height = "150px")),
          tags$p(class = "rc-gene-note", "Dots = per-study differences, bar = bootstrap interval over studies (2,000 resamples), line = median. Exploratory: one translon, no p-value;",
                 "studies with only one of the groups are not used.",
                 if (isTRUE(p$n_initiation > 0L)) sprintf("The selection holds %s initiation-inhibitor libraries: they raise start-site signal by design.",
                                                          format(p$n_initiation, big.mark = ",")))))
    })
    output$paired_plot <- plotly::renderPlotly({
      p <- shiny::req(paired())
      shiny::req(is.null(p$message))
      translon_usage_paired_plot(p, is_phone)
    })
    shiny::observeEvent(input$use_seen, {
      x <- usage()$libs[translon_psites >= 10]
      if (!nrow(x)) return(shiny::showNotification("No library has >= 10 P-sites in this translon.", type = "warning"))
      r <- row()
      label <- sprintf("Translon seen: %s", if ("ID" %in% names(r) && !is.na(r$ID) && nzchar(r$ID)) r$ID else r$coordinates)
      subset_out(rc_subset(stats::setNames(list(x$Run), label), organism(), source = "manual", label = label,
                           recipe = list(translon_usage = list(coordinates = as.character(r$coordinates), min_psites = 10))))
      shiny::showNotification(sprintf("Selection '%s' (%s libraries) is now active on every level.", label, format(nrow(x), big.mark = ",")),
                              type = "message", duration = 4)
    })
    output$download <- shiny::downloadHandler(
      filename = function() "translon_usage_libraries.csv",
      content = function(file) data.table::fwrite(usage()$libs, file))
    list(subset_out = shiny::reactive(subset_out()), usage = usage, paired = paired, open = open)
  })
}
