# Differential expression, part 5: the page (module inside "Global / differential").
#
# Two sources:
#  - "Study design": contrasts derived from the design of one study, every modality the study has
#    (RNA, Ribo, disome, SSU) and their ratios (TE, ...). Precomputed per study on the product
#    contract (differential_index / _results / _qc); missing or stale studies are computed live
#    under a size guard. A badge shows which of the two happened.
#  - "Subset groups": two groups of the shared library subset (Ribo-seq CDS counts of the
#    collection), computed live: ~ group, or ~ study + group inside the studies holding both.
# Views: volcano, MA, 2D (two measures, optionally of two contrasts), 3D (three measures).
# Interaction (gene search, labels, gene sets, click a gene for a card with Browser / MegaBrowser
# jumps, table with download) follows Kornel Labun's DESeq browser, see differential_plots.R.
# No private data is read here: everything comes from public count tables.

#' Gene sets offered as overlays (functions of upper-case gene symbols)
#' @keywords internal
differential_gene_sets <- function() {
  base <- global_gene_sets()
  list(`5'TOP / ribosomal proteins` = base$TOP,
       `ISR targets (ATF4 programme)` = base$ISR,
       `Histones (replication-dependent)` = function(g) grepl("^H(1|2A|2B|3|4)[-C][0-9A-Z]+$|^HIST[1-4]H", g),
       `Mitochondrially encoded` = function(g) grepl("^MT-", g),
       `Translation initiation factors` = function(g) grepl("^EIF[1-6][A-Z0-9]*$", g),
       `Aminoacyl-tRNA synthetases` = function(g) grepl("^[A-Z]ARS[12]?$|^EPRS1?$|^[A-Z]ARS1$", g))
}

#' Study choices of the picker
#' @param studies character, study names offered
#' @param catalog data.table or NULL (differential_catalog product)
#' @return named character: labels -> study, precomputed studies with tested contrasts first
#' @keywords internal
differential_study_choices <- function(studies, catalog = NULL) {
  studies <- unique(studies[!is.na(studies) & nzchar(studies)])
  if (!length(studies)) return(character())
  d <- data.table::data.table(study = studies, n = 0L, tested = 0L, measures = "", pre = FALSE)
  if (!is.null(catalog) && nrow(catalog)) {
    lab <- differential_measure_labels(short = TRUE)
    cs <- data.table::as.data.table(catalog)[study %in% studies,
      .(n = data.table::uniqueN(contrast_id), tested = data.table::uniqueN(contrast_id[tested]),
        measures = paste(lab[intersect(names(differential_modalities()), unique(measure))], collapse = " + ")), by = study]
    d[cs, on = "study", `:=`(n = i.n, tested = i.tested, measures = i.measures, pre = TRUE)]
  }
  d <- d[order(-pre, -(tested > 0L), -lengths(strsplit(measures, " + ", fixed = TRUE)), -tested, study)]
  d[, label := ifelse(pre, sprintf("%s | %s | %d contrast%s", sub("-[a-z_]+$", "", study), measures, n, ifelse(n == 1L, "", "s")),
                      sprintf("%s | not precomputed (live)", sub("-[a-z_]+$", "", study)))]
  stats::setNames(d$study, d$label)
}

#' Contrast choices of a study index
#' @keywords internal
differential_contrast_choices <- function(index) {
  if (is.null(index) || !nrow(index)) return(character())
  lab <- differential_measure_labels(short = TRUE)
  d <- data.table::as.data.table(index)[, .(label = label[1], tested = any(tested),
                                            m = paste(lab[intersect(names(differential_modalities()), measure)], collapse = " + "),
                                            n = paste0(max(n_cmp), " vs ", max(n_ref))), by = contrast_id]
  stats::setNames(d$contrast_id, sprintf("%s | %s | n %s%s", d$label, d$m, d$n, ifelse(d$tested, "", " | effect sizes only")))
}

#' Default measures of a view
#' @param measures character, measures of the contrast (index order)
#' @param view "volcano", "ma", "2d", "3d"
#' @return character vector of 1 to 3 measures
#' @keywords internal
differential_default_measures <- function(measures, view) {
  pick <- function(pref, n) utils::head(c(intersect(pref, measures), setdiff(measures, pref)), n)
  switch(view, `2d` = pick(c("rna", "ribo", "disome", "te"), 2L),
         `3d` = if (all(c("rna", "ribo", "disome") %in% measures)) c("rna", "ribo", "disome") else pick(c("rna", "ribo", "te", "disome", "collision"), 3L),
         pick(c("te", "ribo", "rna", "disome"), 1L))
}

#' Table shown under the plot (and downloaded)
#' @param w wide table from differential_wide()
#' @param measures character
#' @keywords internal
differential_table <- function(w, measures) {
  out <- data.table::data.table(gene = w$gene, id = w$id)
  for (m in measures) {
    for (col in c("lfc", "se", "shrunk", "pvalue", "padj", "mean")) {
      v <- w[[paste0(col, "_", m)]]
      if (!is.null(v) && any(is.finite(v))) data.table::set(out, j = paste0(m, "_", c(lfc = "log2FC", se = "SE", shrunk = "log2FC_shrunk", pvalue = "p", padj = "FDR", mean = "mean")[[col]]),
                                                             value = signif(v, 3))
    }
  }
  if ("class" %in% names(w) && any(!is.na(w$class))) out[, regulation := w$class]
  fdr <- grep("_FDR$", names(out), value = TRUE)
  if (length(fdr)) out[order(do.call(pmin, c(out[, fdr, with = FALSE], na.rm = TRUE)), na.last = TRUE)] else out
}

#' Summary line of a contrast: arms, model and tests per measure
#' @param rows index rows of the contrast (shown measures)
#' @keywords internal
differential_summary_tags <- function(rows) {
  lab <- differential_measure_labels(short = TRUE)
  items <- lapply(seq_len(nrow(rows)), function(i) {
    r <- rows[i]
    shiny::tags$span(style = "margin-right:14px; white-space:nowrap;",
      shiny::tags$b(lab[[r$measure]]), sprintf(" %d vs %d libraries, ", r$n_cmp, r$n_ref),
      if (isTRUE(r$tested)) sprintf("%s of %s genes at FDR 5%%", format(r$n_sig, big.mark = ","), format(r$n_genes, big.mark = ",")) else
        shiny::tags$span(style = "color:#a8641a", "no replicates: effect sizes only, no p-values"))
  })
  r <- rows[1]
  # Calibration guard for ratio tests only (few true effects expected, Kornel Labun's check): a
  # single-assay contrast with widespread real changes has a wide statistic by nature.
  scale <- rows[kind == "ratio" & is.finite(stat_scale) & (stat_scale > 1.6 | stat_scale < 0.7)]
  shiny::tagList(items, shiny::tags$br(),
    shiny::tags$small(style = "color:#6b6a66",
      sprintf("Model: %s; design %s%s. ", sub(":.*", "", r$fit_type), r$design, if (isTRUE(r$batch)) " (batch term from the metadata)" else ""),
      if (nrow(rows[kind == "ratio" & tested == TRUE])) "Ratios are interaction tests of a pooled model (not shrunken). ",
      differential_small_n_note(rows),
      if (nrow(scale)) shiny::tags$span(style = "color:#a8641a", sprintf("Wald statistic scale of %s is %.2f (expected about 1): read p-values with care. ",
                                                                         paste(lab[scale$measure], collapse = ", "), scale$stat_scale[1])),
      if (any(nzchar(rows$note))) paste0("Note: ", paste(unique(rows$note[nzchar(rows$note)]), collapse = "; "), ".")))
}

#' Caution shown for tests with few replicates (DESeq2 backend)
#'
#' Measured in phase3/leadC/DE_METHOD.md (simulation with known truth, nominal FDR 5%): the DESeq2
#' Wald test gives a true FDR of 8-10% for single-assay contrasts and 15-23% for the TE interaction
#' with 2-3 replicates per arm (8% with 6-8); the quasi-likelihood backends stay at 3-6%.
#' @param rows index rows of the shown measures
#' @return shiny tag or NULL
#' @keywords internal
differential_small_n_note <- function(rows) {
  r <- rows[tested == TRUE & pmin(n_cmp, n_ref) < 4L & grepl("^deseq2", fit_type)]
  if (!nrow(r)) return(NULL)
  ratio <- any(r$kind == "ratio")
  shiny::tags$span(style = "color:#a8641a", class = "rc-diff-small-n",
    sprintf("Fewer than 4 replicates per group: the %s test is optimistic here (true FDR about %s at nominal 5%% in simulations); read the significant genes as candidates. ",
            if (ratio) "interaction (ratio)" else "Wald", if (ratio) "15-23%" else "8-10%"))
}

#' Differential expression: UI
#' @param id module id
#' @keywords internal
differential_ui <- function(id) {
  ns <- shiny::NS(id)
  spin <- function(x) shinycssloaders::withSpinner(x, color = "#0dc5c1")
  views <- c(Volcano = "volcano", MA = "ma", `2D` = "2d", `3D` = "3d")
  shiny::tagList(
    shiny::tags$style(shiny::HTML(paste0(
      ".rc-diff .form-group{margin-bottom:6px}.rc-diff label{font-size:12px;color:#52514e;font-weight:600;margin-bottom:2px}",
      ".rc-diff .rc-diff-bar .form-control,.rc-diff .rc-diff-bar .form-select,.rc-diff .rc-diff-bar .selectize-input{font-size:13px;min-height:32px;padding:4px 8px}",
      ".rc-diff .rc-diff-bar .selectize-input{white-space:nowrap;overflow:hidden;text-overflow:ellipsis}.rc-diff .selectize-dropdown{font-size:13px}",
      ".rc-diff .rc-page-settings{margin:2px 0 8px}",
      ".rc-diff .rc-diff-bar{background:#f7f7f5;border:1px solid #e3e2dd;border-radius:8px;padding:10px 12px 2px;margin-bottom:10px}",
      ".rc-diff .rc-diff-status{margin:6px 0 4px;font-size:13px;line-height:1.7}",
      ".rc-diff .rc-diff-card{border:1px solid #e3e2dd;border-radius:8px;padding:8px 12px;margin:6px 0;background:#fff;font-size:13px}",
      ".rc-diff .btn-group-toggle .btn, .rc-diff .btn-group .btn{padding:3px 12px;font-size:13px}"))),
    shiny::div(class = "rc-diff",
      shiny::div(class = "rc-diff-bar",
        shiny::fluidRow(
          shiny::column(3, shiny::radioButtons(ns("source"), "Contrast from", inline = TRUE,
                                               choices = c(`Study design` = "study", `Selection groups (live)` = "groups"))),
          shiny::column(9, shiny::conditionalPanel("input.source == 'study'", ns = ns, shiny::fluidRow(
            shiny::column(6, shiny::selectizeInput(ns("study"), "Study", choices = NULL, width = "100%",
                                                   options = list(placeholder = "Type a BioProject / GEO id"))),
            shiny::column(6, shiny::selectizeInput(ns("contrast"), "Contrast (comparison vs reference)", choices = NULL, width = "100%")))),
            shiny::conditionalPanel("input.source == 'atlas'", ns = ns,
              shiny::selectizeInput(ns("atlas_contrast"), "TE atlas contrast (custom access)", choices = NULL, width = "100%")),
            shiny::conditionalPanel("input.source == 'groups'", ns = ns, shiny::fluidRow(
              shiny::column(8, shiny::uiOutput(ns("g_text"))),
              shiny::column(4, shiny::br(), shiny::actionButton(ns("g_run"), "Update plot", class = "btn-primary btn-sm")))))),
        shiny::fluidRow(
          shiny::column(3, shinyWidgets::radioGroupButtons(ns("view"), "View", choices = views, selected = "2d", size = "sm")),
          shiny::column(2, shiny::selectInput(ns("mx"), "X / measure", choices = NULL)),
          shiny::column(2, shiny::conditionalPanel("input.view == '2d' || input.view == '3d'", ns = ns,
                                                   shiny::selectInput(ns("my"), "Y", choices = NULL))),
          shiny::column(2, shiny::conditionalPanel("input.view == '3d'", ns = ns, shiny::selectInput(ns("mz"), "Z", choices = NULL)),
                        shiny::conditionalPanel("input.view == '2d' && input.source == 'study'", ns = ns,
                                                shiny::selectizeInput(ns("contrast2"), "Y from another contrast", choices = NULL,
                                                                      options = list(placeholder = "same contrast")))),
          shiny::column(3, shiny::selectizeInput(ns("genes"), "Find / label genes", choices = NULL, multiple = TRUE,
                                                 options = list(placeholder = "Gene symbols", maxOptions = 50)))),
        rc_page_settings(ns("settings"), title = "Plot options",
          shiny::fluidRow(
            shiny::column(3, shiny::selectInput(ns("gene_set"), "Gene set overlay", choices = c(None = "", names(differential_gene_sets()), `Pasted list` = "custom"))),
            shiny::column(3, shiny::conditionalPanel("input.gene_set == 'custom'", ns = ns,
                                                     shiny::textInput(ns("gene_list"), "Genes (comma or space separated)", ""))),
            shiny::column(2, shiny::numericInput(ns("top_n"), "Label top genes", 10, min = 0, max = 50, step = 1)),
            shiny::column(2, shiny::numericInput(ns("min_lfc"), "Min |log2 FC| (volcano / MA colour)", 0, min = 0, max = 5, step = 0.5)),
            shiny::column(2, shiny::br(), shiny::checkboxInput(ns("shrunk"), "Shrunken log2 FC", TRUE))))),
      shiny::div(class = "rc-diff-status", shiny::uiOutput(ns("status"))),
      spin(plotly::plotlyOutput(ns("plot"), height = "620px")),
      shiny::uiOutput(ns("gene_card")),
      shiny::tabsetPanel(
        shiny::tabPanel("Genes", shiny::div(style = "margin:8px 0;", shiny::downloadButton(ns("download"), "Download table (csv)", class = "btn-sm"),
                                           shiny::downloadButton(ns("download_all"), "All measures of this contrast (csv)", class = "btn-sm")),
                        spin(DT::DTOutput(ns("table")))),
        shiny::tabPanel("Samples and model",
          shiny::helpText("Sanity checks of the study: the libraries the models used, their normalisation and whether replicates agree."),
          shiny::h5("PCA of the libraries (log2 normalised counts, 500 most variable genes; open circles: not in a model)"),
          spin(plotly::plotlyOutput(ns("pca"), height = "360px")),
          shiny::fluidRow(
            shiny::column(6, shiny::h5("Library sizes used (reads counted in the region)"), spin(plotly::plotlyOutput(ns("libsizes"), height = "320px"))),
            shiny::column(6, shiny::h5(shiny::textOutput(ns("disp_title"), inline = TRUE)), spin(plotly::plotlyOutput(ns("dispersion"), height = "320px")))),
          shiny::fluidRow(
            shiny::column(3, shiny::selectInput(ns("cor_modality"), "Sample correlation of", choices = NULL)),
            shiny::column(9, spin(plotly::plotlyOutput(ns("cor"), height = "420px")))),
          shiny::h5("Libraries"), DT::DTOutput(ns("samples"))),
        shiny::tabPanel("Method", shiny::div(style = "max-width:900px; font-size:13px; margin-top:8px;", differential_method_text())))))
}

#' Method text of the page
#' @keywords internal
differential_method_text <- function() {
  shiny::tagList(
    shiny::tags$p(shiny::tags$b("Counts. "), "Raw read counts per transcript from the public count tables of each study: RNA-seq over the whole mRNA, ",
                  "Ribo-seq and disome-seq over the CDS, SSU over the leader. One transcript per gene: the canonical isoform when the reference lists one, else the one with most reads."),
    shiny::tags$p(shiny::tags$b("Contrasts. "), "From the curated design of the study (cell line, tissue, condition + gene, time point): two groups that differ in exactly one factor. ",
                  "RNA and Ribo of a contrast are the libraries of the same two groups in each assay; inhibitor and fraction must be equal in both arms of an assay. ",
                  "Factors with more than four levels are compared against their control only."),
    shiny::tags$p(shiny::tags$b("Statistics. "), "DESeq2 negative binomial model per assay, design ~ 0 + group (+ batch when the metadata has one), size factors by median of ratios inside the assay, ",
                  "Wald test of the contrast, Benjamini-Hochberg FDR with independent filtering. Shown fold changes are shrunken with ashr when the box is ticked; tests always use the unshrunken estimate. ",
                  "Groups with fewer than two libraries get effect sizes only: no p-values, no classes. ",
                  "With 2-3 replicates per group the Wald test is optimistic: in simulations with known truth its false discovery rate was 8-10% at nominal 5% ",
                  "(15-23% for the TE interaction); the page says so next to such contrasts. Quasi-likelihood backends (edgeR) hold 3-6% and are available as an engine option."),
    shiny::tags$p(shiny::tags$b("TE and other ratios. "), "One pooled model of both assays (size factors kept per assay, local dispersion trend); the test is the interaction ",
                  "(numerator comparison - numerator reference) - (denominator comparison - denominator reference). The interaction estimate is not shrunken."),
    shiny::tags$p(shiny::tags$b("Regulation classes "), "(deltaTE, Chothani et al. 2019; as ORFik::DTEG.analysis) at FDR 5% of the RNA, Ribo and TE tests: ",
                  shiny::tags$i("Translation"), " (TE and Ribo), ", shiny::tags$i("Forwarded"), " (RNA and Ribo, TE unchanged), ", shiny::tags$i("Intensified"),
                  " (all three, TE with RNA), ", shiny::tags$i("Buffered"), " (TE against RNA, or TE and RNA without a Ribo change), ",
                  shiny::tags$i("mRNA only / Ribo only / TE only"), " (one test alone). Absence of significance is not evidence of no change."),
    shiny::tags$p(shiny::tags$b("Credits. "), "Model invariants and browser interaction after Kornel Labun's DESeq translation browser; regulation classes after ORFik (H. Tjeldnes) and deltaTE."))
}

#' Differential expression: server
#' @param id module id
#' @param subset reactive, rc_subset or NULL
#' @param collection reactive, ORFik experiment of the collection
#' @param metadata data.frame or reactive (Run, study / BioProject)
#' @param pair reactive, NULL or list(ref, cmp, within): the two selection groups chosen on the
#'  Differential tab (source "Selection groups")
#' @param te_atlas_dir character or NULL, release directory of the private Translation atlas: read only
#'  in sessions unlocked for the experimental feature "translation" (source "TE atlas")
#' @param active reactive logical, the tab is visible (data is loaded lazily)
#' @return list(view_request = reactive)
#' @keywords internal
differential_server <- function(id, subset, collection, metadata, pair = shiny::reactive(NULL), active = shiny::reactive(TRUE),
                                te_atlas_dir = getOption("RiboCrypt.translation_data_dir")) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    is_phone <- rc_session_is_cellphone(session)
    meta <- shiny::reactive(if (shiny::is.reactive(metadata)) metadata() else metadata)
    cdir <- shiny::reactive({ shiny::req(collection()); rc_collection_dir(collection()) })
    exp_dir <- getOption("RiboCrypt.differential_exp_dir")
    url <- session$userData$rc_url_query %||% list()  # query of the page load (RiboCrypt_app.R)
    pending <- shiny::reactiveValues(study = url$dstudy, contrast = url$dcontrast)
    if (!is.null(url$dview) && url$dview %in% c("volcano", "ma", "2d", "3d")) shiny::observe({
      shinyWidgets::updateRadioGroupButtons(session, "view", selected = url$dview)
    }) |> shiny::bindEvent(active(), once = TRUE)

    # Studies: those of the subset when one is active, else all of the collection
    catalog <- shiny::reactive({ shiny::req(active()); differential_catalog(cdir()) })
    study_names <- shiny::reactive({
      m <- data.table::as.data.table(meta())
      org <- BiocGenerics::organism(collection())
      if ("ScientificName" %in% names(m)) m <- m[ScientificName == org]
      runs <- if (is.null(subset())) NULL else rc_subset_table(subset())$Run
      if (!is.null(runs)) m <- m[Run %in% runs]
      st <- if ("study" %in% names(m)) unique(as.character(m$study)) else character()
      cat <- catalog()
      if (is.null(runs) && !is.null(cat)) st <- union(unique(cat$study), st)
      st
    })
    shiny::observe({
      ch <- differential_study_choices(study_names(), catalog())
      sel <- shiny::isolate(pending$study %||% input$study)
      shiny::updateSelectizeInput(session, "study", choices = ch, selected = if (isTRUE(sel %in% ch)) sel else if (length(ch)) ch[[1]], server = TRUE)
      pending$study <- NULL
    })

    study <- shiny::reactive({
      shiny::req(input$source == "study", input$study)
      st <- input$study
      shiny::withProgress(message = "Differential expression", value = 0, {
        tryCatch(differential_study_get(cdir(), st, exp_dir = exp_dir,
                                        progress = function(f, msg) shiny::setProgress(f, detail = paste(msg, "(live)"))),
                 error = function(e) shiny::validate(shiny::need(FALSE, conditionMessage(e))))
      })
    })
    shiny::observe({
      ch <- differential_contrast_choices(study()$index)
      shiny::validate(shiny::need(length(ch) > 0, "This study has no contrast: no two groups of its design differ in exactly one factor."))
      sel <- shiny::isolate(pending$contrast)
      shiny::updateSelectizeInput(session, "contrast", choices = ch, selected = if (isTRUE(sel %in% ch)) sel else ch[[1]])
      shiny::updateSelectizeInput(session, "contrast2", choices = c(`same contrast` = "", ch), selected = "")
      pending$contrast <- NULL
    })

    # PRIVATE source: contrasts of the Translation atlas, offered and read only in an unlocked session
    # a plain function, evaluated on every use: the unlock state is never cached here
    atlas_ok <- function() {
      is.character(te_atlas_dir) && length(te_atlas_dir) == 1L && nzchar(te_atlas_dir) && dir.exists(te_atlas_dir) &&
        isTRUE(experimental_feature_enabled(session, "translation"))
    }
    shiny::observe({
      shiny::req(active())
      shiny::invalidateLater(5000, session)  # the unlock box lives on Home: pick the state up when it changes
      ok <- atlas_ok()
      shown <- isTRUE(session$userData$rc_diff_atlas_shown)
      if (identical(ok, shown)) return()
      session$userData$rc_diff_atlas_shown <- ok
      ch <- c(`Study design` = "study", `Selection groups (live)` = "groups", if (ok) c(`TE atlas (custom access)` = "atlas"))
      shiny::updateRadioButtons(session, "source", choices = ch, selected = if (isTRUE(shiny::isolate(input$source) %in% ch)) shiny::isolate(input$source) else "study", inline = TRUE)
      if (ok) {
        a <- differential_te_atlas_contrasts(te_atlas_dir, allow = TRUE)
        shiny::updateSelectizeInput(session, "atlas_contrast", choices = stats::setNames(a$key, sprintf("%s | %s vs %s | %d pairs%s", a$study, a$comparison, a$reference,
                                                                                                         a$n_units, ifelse(a$tested, "", " | effect sizes only"))), server = TRUE)
      }
    })
    atlas <- shiny::reactive({
      shiny::validate(shiny::need(atlas_ok(), "Custom access only"))
      shiny::req(input$atlas_contrast)
      differential_te_atlas_results(te_atlas_dir, input$atlas_contrast, allow = atlas_ok())
    })

    # Subset groups (live)
    group_tab <- shiny::reactive({
      m <- data.table::as.data.table(meta())
      runs <- if (is.null(subset())) character() else rc_subset_table(subset())$Run
      g <- if (is.null(subset())) NULL else rc_subset_table(subset())
      shiny::validate(shiny::need(!is.null(g) && data.table::uniqueN(g$group) >= 2L,
                                  "Comparisons need two groups: split the selection above."))
      g[, study := as.character(m$BioProject[match(Run, m$Run)])]
      g
    })
    output$g_text <- shiny::renderUI({
      p <- pair()
      if (is.null(p)) return(shiny::tags$p(style = "margin-top:22px; color:#a8641a;", "Comparisons need two groups: split the selection above."))
      shiny::tags$p(style = "margin-top:22px;", shiny::tags$b(p$cmp), " vs ", shiny::tags$b(p$ref), " (reference)",
                    if (p$within) ", inside the studies holding both groups (study as blocking term)" else ", all libraries",
                    ". Ribo-seq CDS counts of the collection, DESeq2, computed live.")
    })
    custom <- shiny::reactive({
      tab <- group_tab(); p <- pair()
      shiny::validate(shiny::need(!is.null(p), "Comparisons need two groups: split the selection above."))
      x <- global_pair_table(tab, p$ref, p$cmp, p$within)
      cost <- differential_live_cost(nrow(x), getOption("RiboCrypt.differential_custom_max", 200L))
      shiny::validate(shiny::need(nrow(x) > 0, "No libraries left: the groups share no study (untick 'Within study')."),
                      shiny::need(cost$ok, sub("Not precomputed, and ", "", cost$message)))
      shiny::withProgress(message = "DESeq2 on the subset groups", detail = sprintf("%d libraries, about %d s", nrow(x), cost$seconds), value = 0.3, {
        df <- collection()
        counts <- global_collection_counts(df)
        counts <- counts[, colnames(counts) %in% x$Run, drop = FALSE]
        sym <- ORFik::symbols(df)
        genes <- differential_gene_rows(rownames(counts), rowSums(counts), sym)
        res <- differential_custom(counts[genes$id, , drop = FALSE], tab, p$ref, p$cmp, p$within)
        res$table[, gene := genes$gene[match(id, genes$id)]]
        res$label <- paste(p$cmp, "vs", p$ref)
        res
      })
    }) |> shiny::bindCache(ORFik::name(collection()), if (is.null(subset())) "All" else subset()$hash, pair()) |>
      shiny::bindEvent(input$g_run)

    # Index rows + long results of what is shown
    index <- shiny::reactive({
      if (input$source == "groups") {
        r <- custom()
        return(data.table::data.table(study = "subset", contrast_id = "custom", measure = "ribo", kind = "modality",
          label = r$label, n_cmp = r$n_cmp, n_ref = r$n_ref, tested = r$tested,
          n_genes = nrow(r$table), n_sig = sum(r$table$padj < 0.05, na.rm = TRUE), design = r$design, batch = FALSE,
          fit_type = differential_method(), stat_scale = differential_stat_scale(r$table$stat), note = r$note))
      }
      if (input$source == "atlas") return(atlas()$index)
      shiny::req(input$contrast)
      idx <- study()$index
      idx[idx$contrast_id == input$contrast]
    })
    shiny::observe({
      m <- index()$measure
      shiny::req(length(m) > 0)
      ch <- stats::setNames(m, differential_measure_labels()[m])
      d2 <- differential_default_measures(m, "2d"); d3 <- differential_default_measures(m, "3d")
      view <- shiny::isolate(input$view)
      if (length(m) < 2L && view %in% c("2d", "3d")) shinyWidgets::updateRadioGroupButtons(session, "view", selected = "volcano")
      if (length(m) == 2L && identical(view, "3d")) shinyWidgets::updateRadioGroupButtons(session, "view", selected = "2d")
      shiny::updateSelectInput(session, "mx", choices = ch, selected = if (view %in% c("2d", "3d")) d2[1] else differential_default_measures(m, "volcano"))
      shiny::updateSelectInput(session, "my", choices = ch, selected = d2[min(2L, length(d2))])
      shiny::updateSelectInput(session, "mz", choices = ch, selected = d3[min(3L, length(d3))])
      shiny::updateSelectInput(session, "cor_modality", choices = ch[m %in% names(differential_modalities())])
    }) |> shiny::bindEvent(index()$contrast_id[1], index()$study[1], paste(index()$measure, collapse = ","))
    # Sensible x when switching between 1D and 2D / 3D
    shiny::observe({
      m <- shiny::isolate(index()$measure)
      d <- differential_default_measures(m, if (input$view %in% c("2d", "3d")) input$view else "volcano")
      # keep the measure when it stays valid for a 1D view; 2D / 3D start from their default axes
      if (input$view %in% c("volcano", "ma")) { if (!isTRUE(input$mx %in% m)) shiny::updateSelectInput(session, "mx", selected = d[1]) } else {
        shiny::updateSelectInput(session, "mx", selected = d[1])
        shiny::updateSelectInput(session, "my", selected = d[min(2L, length(d))])
        if (input$view == "3d") shiny::updateSelectInput(session, "mz", selected = d[min(3L, length(d))])
      }
    }) |> shiny::bindEvent(input$view, ignoreInit = TRUE)

    shown <- shiny::reactive({
      m <- index()$measure
      v <- switch(input$view, `2d` = c(input$mx, input$my), `3d` = c(input$mx, input$my, input$mz), input$mx)
      v <- unique(v[!is.null(v) & nzchar(v)])
      shiny::req(length(v) > 0, all(v %in% m))
      v
    })
    long <- shiny::reactive({
      if (input$source == "groups") {
        t <- data.table::copy(custom()$table)
        return(cbind(contrast_id = "custom", measure = "ribo", t[, .(id, gene, mean, lfc, se, shrunk, stat, pvalue, padj)], class = NA_character_))
      }
      if (input$source == "atlas") return(atlas()$results)
      need <- shown()
      # classes need the TE rows; hover of the RNA / Ribo view shows TE too
      if (all(c("rna", "ribo") %in% need) && "te" %in% index()$measure) need <- union(need, "te")
      study()$results(input$contrast, need)
    })
    wide <- shiny::reactive({
      l <- long()
      shiny::validate(shiny::need(nrow(l) > 0, "No genes pass the expression filter for this contrast."))
      w <- differential_wide(l, isTRUE(input$shrunk))
      c2 <- input$contrast2
      if (input$source == "study" && identical(input$view, "2d") && !is.null(c2) && nzchar(c2) && c2 != input$contrast) {
        idx2 <- study()$index; my <- input$my
        shiny::validate(shiny::need(my %in% idx2$measure[idx2$contrast_id == c2], sprintf("The other contrast has no %s.", differential_measure_labels()[[my]])))
        w2 <- differential_wide(study()$results(c2, my), isTRUE(input$shrunk))
        cols <- setdiff(names(w2), c("id", "gene", "class"))
        data.table::setnames(w2, cols, paste0(cols, ".2"))
        w <- merge(w[, setdiff(names(w), "class"), with = FALSE], w2[, c("id", paste0(cols, ".2")), with = FALSE], by = "id")
        w[, class := NA_character_]
      }
      w
    })

    shiny::observe({
      g <- sort(unique(wide()$gene))
      shiny::updateSelectizeInput(session, "genes", choices = g, selected = intersect(shiny::isolate(input$genes), g), server = TRUE)
    }) |> shiny::bindEvent(index()$contrast_id[1], index()$study[1], input$source)

    clicked <- shiny::reactiveVal(character())
    shiny::observeEvent(plotly::event_data("plotly_click", source = ns("plot"), session = session), {
      id <- as.character(unlist(plotly::event_data("plotly_click", source = ns("plot"), session = session)$customdata))[1]
      if (!is.na(id)) clicked(if (id %in% clicked()) setdiff(clicked(), id) else c(clicked(), id))
    })
    shiny::observeEvent(list(input$study, input$source), clicked(character()), ignoreInit = TRUE)

    set_ids <- shiny::reactive({
      w <- wide(); g <- toupper(w$gene)
      if (is.null(input$gene_set) || !nzchar(input$gene_set)) return(NULL)
      if (input$gene_set == "custom") {
        want <- toupper(strsplit(trimws(input$gene_list %||% ""), "[ ,;\t\n]+")[[1]])
        return(w$id[g %in% want | toupper(w$id) %in% want])
      }
      w$id[differential_gene_sets()[[input$gene_set]](g)]
    })
    label_ids <- shiny::reactive({
      w <- wide(); v <- shown(); n <- as.integer(input$top_n %||% 0L)
      two <- identical(input$view, "2d") && !is.null(input$contrast2) && nzchar(input$contrast2) && input$contrast2 != input$contrast
      vy <- if (two) paste0(v[2], ".2") else v[min(2L, length(v))]
      top <- if (!is.finite(n) || n <= 0L) character() else if (length(v) == 1L) {
        p <- w[[paste0("pvalue_", v)]]; x <- w[[paste0("v_", v)]]
        differential_top_genes(w, if (any(is.finite(p))) -log10(p) else abs(x), x, n)
      } else {
        x <- w[[paste0("v_", v[1])]]; y <- w[[paste0("v_", vy)]]
        te <- if (!two && "padj_te" %in% names(w) && all(c("rna", "ribo") %in% v)) -log10(w$pvalue_te) else NULL
        if (!is.null(te) && any(is.finite(te))) differential_top_genes(w, te, w$lfc_te, n) else differential_top_genes(w, sqrt(x^2 + y^2), y, n)
      }
      unique(c(top, w$id[w$gene %in% input$genes], clicked()))
    })

    title <- shiny::reactive({
      i <- index()
      if (input$source == "groups") return(sprintf("%s (selection groups, Ribo-seq)", i$label[1]))
      if (input$source == "atlas") return(sprintf("%s: %s", i$study[1], i$label[1]))
      sprintf("%s: %s", sub("-[a-z_]+$", "", input$study), i$label[1])
    })
    output$plot <- plotly::renderPlotly({
      w <- wide(); v <- shown()
      set_name <- if (identical(input$gene_set, "custom")) "Pasted list" else input$gene_set
      p <- switch(input$view,
        volcano = , ma = differential_plot_1d(w, v[1], input$view, 0.05, input$min_lfc %||% 0, isTRUE(input$shrunk), label_ids(), set_ids(), set_name,
                                              title(), is_phone, ns("plot")),
        `2d` = {
          shiny::validate(shiny::need(length(v) == 2L || nzchar(input$contrast2 %||% ""), "Choose two different measures (or a second contrast)."))
          two <- "v_" %in% substr(names(w), 1, 2) && any(grepl("\\.2$", names(w)))
          my <- if (two) paste0(input$my, ".2") else v[2]
          tags <- if (two) { ch <- differential_contrast_choices(study()$index)
            c(sub(" \\|.*", "", names(ch)[ch == input$contrast]), sub(" \\|.*", "", names(ch)[ch == input$contrast2])) } else c("", "")
          differential_plot_2d(w, v[1], my, 0.05, isTRUE(input$shrunk), label_ids(), set_ids(), set_name, title(), tags,
                               classes = !two && all(c("rna", "ribo") %in% v), is_cellphone = is_phone, source = ns("plot"))
        },
        `3d` = {
          shiny::validate(shiny::need(length(v) == 3L, "The 3D view needs three different measures: this contrast has fewer."))
          differential_plot_3d(w, v[1], v[2], v[3], 0.05, isTRUE(input$shrunk), label_ids(), title(), is_phone, ns("plot"))
        })
      plotly::event_register(p, "plotly_click")
    })

    output$status <- shiny::renderUI({
      i <- index()
      rows <- i[i$measure %in% union(shown(), if (all(c("rna", "ribo") %in% shown())) "te")]
      badge <- if (input$source == "groups") rc_product_badge(list(id = "differential_custom", source = "live", status = "custom", reason = "custom contrast of subset groups",
                                                                  built_at = NA, path = NA, seconds = NA_real_)) else if (input$source == "atlas")
        rc_product_badge(list(id = "te_atlas_contrasts", source = "live", status = "private", reason = paste0("TE atlas release ", basename(normalizePath(te_atlas_dir)), " (private, not a stable product)"),
                              built_at = NA, path = NA, seconds = NA_real_)) else rc_product_badge(study()$index)
      shiny::tagList(badge, shiny::tags$span(style = "margin-left:10px;"), differential_summary_tags(rows))
    })

    view_request <- shiny::reactiveVal(NULL)
    output$gene_card <- shiny::renderUI({
      ids <- clicked()
      if (!length(ids)) return(shiny::tags$small(style = "color:#8f8e88", "Click a gene to label it and to open it in Tracks or Heatmap."))
      w <- wide(); r <- w[match(utils::tail(ids, 1L), w$id)]
      if (is.na(r$id)) return(NULL)
      lab <- differential_measure_labels(short = TRUE)
      ms <- sub("^lfc_", "", grep("^lfc_[a-z_]+$", names(w), value = TRUE))
      shiny::div(class = "rc-diff-card",
        shiny::tags$b(r$gene), shiny::tags$span(style = "color:#8f8e88; margin:0 10px;", r$id),
        lapply(ms, function(m) shiny::tags$span(style = "margin-right:12px;", sprintf("%s %s (FDR %s)", lab[[m]], differential_fmt(r[[paste0("lfc_", m)]]),
                                                                                   differential_fmt_p(r[[paste0("padj_", m)]])))),
        if (!is.na(r$class)) shiny::tags$span(style = "margin-right:12px; font-weight:600;", r$class),
        shiny::actionButton(ns("open_browser"), "Open in Tracks", class = "btn-outline-secondary btn-sm"), shiny::actionButton(ns("open_mega"), "Open in Heatmap", class = "btn-outline-secondary btn-sm"),
        shiny::actionButton(ns("clear_labels"), "Clear labels", class = "btn-sm btn-link"))
    })
    jump <- function(target) {
      id <- utils::tail(clicked(), 1L)
      shiny::req(length(id) == 1L)
      w <- wide()
      view_request(tryCatch(rc_view_request("single_locus", subset(), locus = list(id = id, gene = w$gene[match(id, w$id)]), target = target),
                            error = function(e) NULL))
    }
    shiny::observeEvent(input$open_browser, jump("browser"))
    shiny::observeEvent(input$open_mega, jump("megabrowser"))
    shiny::observeEvent(input$clear_labels, clicked(character()))

    table <- shiny::reactive({
      ms <- sub("^lfc_", "", grep("^lfc_", names(wide()), value = TRUE))
      differential_table(wide(), ms[order(match(sub("\\..*", "", ms), names(differential_measure_labels())))])
    })
    output$table <- DT::renderDT({
      t <- table()
      small <- grep("_(p|FDR)$", names(t), value = TRUE)
      dt <- DT::datatable(t, rownames = FALSE, selection = "single", filter = "top",
                          options = list(pageLength = 15, scrollX = TRUE, dom = "tip"))
      if (length(small)) DT::formatSignif(dt, small, digits = 2) else dt
    })
    shiny::observeEvent(input$table_rows_selected, {
      id <- table()$id[input$table_rows_selected]
      if (length(id) == 1L && !id %in% clicked()) clicked(c(clicked(), id))
    })
    file_stem <- shiny::reactive(gsub("[^A-Za-z0-9._-]+", "_", paste0("RC_differential_", if (input$source == "study") paste0(input$study, "_", input$contrast) else "subset_groups")))
    output$download <- shiny::downloadHandler(filename = function() paste0(file_stem(), ".csv"),
                                              content = function(file) data.table::fwrite(table(), file))
    output$download_all <- shiny::downloadHandler(
      filename = function() paste0(file_stem(), "_all_measures.csv"),
      content = function(file) {
        l <- if (input$source == "study") study()$results(input$contrast, index()$measure) else long()
        data.table::fwrite(l, file)
      })

    # Samples and model
    qc <- shiny::reactive({ shiny::req(input$source == "study"); study()$qc() })
    need_study <- function() shiny::validate(shiny::need(input$source == "study", "Sanity plots are shown for study contrasts."))
    contrast_runs <- shiny::reactive(qc()$samples)
    output$pca <- plotly::renderPlotly({ need_study(); p <- differential_plot_pca(qc()$samples, qc()$pca_var); shiny::validate(shiny::need(!is.null(p), "Too few libraries for a PCA.")); p })
    output$libsizes <- plotly::renderPlotly({ need_study(); differential_plot_libsizes(qc()$samples) })
    disp_model <- shiny::reactive({ m <- shown()[1]; if (m %in% names(qc()$dispersion)) m else names(qc()$dispersion)[1] })
    output$disp_title <- shiny::renderText(sprintf("Dispersion of the %s model", differential_measure_labels(short = TRUE)[[disp_model() %||% "rna"]]))
    output$dispersion <- plotly::renderPlotly({
      need_study()
      p <- differential_plot_dispersion(qc()$dispersion[[disp_model() %||% ""]])
      shiny::validate(shiny::need(!is.null(p), "No model was fitted (no replicated groups)."))
      p
    })
    output$cor <- plotly::renderPlotly({
      need_study(); shiny::req(input$cor_modality)
      p <- differential_plot_cor(qc()$cor[[input$cor_modality]], qc()$samples)
      shiny::validate(shiny::need(!is.null(p), "No correlation matrix (fewer than 3 or more than 80 libraries)."))
      p
    })
    output$samples <- DT::renderDT({
      need_study()
      s <- data.table::as.data.table(qc()$samples)
      s[, `:=`(modality = differential_modalities()[modality], size_factor = signif(size_factor, 3), PC1 = NULL, PC2 = NULL)]
      DT::datatable(s, rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE, dom = "tip"))
    })

    # Last clicked gene for the shared gene state of the app (v2$gene): list(id, label, organism)
    gene_out <- shiny::reactive({
      id <- utils::tail(clicked(), 1L)
      if (!length(id)) return(NULL)
      w <- wide()
      list(id = id, label = w$gene[match(id, w$id)], organism = BiocGenerics::organism(collection()))
    })
    list(view_request = shiny::reactive(view_request()), gene = gene_out)
  })
}
