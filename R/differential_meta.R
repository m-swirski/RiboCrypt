# Differential expression, part 7: the same contrast across studies ("Across studies" tab).
#
# Reads the stored per-study contrast blocks only (differential_catalog + differential_results of the
# collections that have them, e.g. human and mouse); no model is fitted here.
#
#  differential_meta_collections()  collections with a stored catalog (the shown one first)
#  differential_meta_catalog()      their contrasts of one measure, one row per contrast, with a uid
#  differential_meta_search()       contrasts whose study / arms / label hold all typed words
#  differential_meta_read()         the result blocks of the chosen contrasts, long (gene = upper-case symbol)
#  differential_meta_forest()       per contrast: median and quartiles of log2 FC of a gene set and of the other genes
#  differential_meta_genes()        per gene: inverse-variance mean log2 FC over studies, number of studies, sign share
#  differential_meta_plot_*()       forest plot and per-gene plot
#  differential_meta_ui() / differential_meta_server()   the tab
#
# Caveats stated in the tab: contrasts of one study share libraries (they are combined inside the study
# before the across-study mean), genes of two species are matched by gene symbol, and "Ribo" is CDS
# footprints (not translation efficiency). The data functions need data.table and fst only, so a
# figure script can source this file (with global_metrics.R for the gene sets) and get the app's numbers.

#' Collections with stored study contrasts
#' @param collection_dir character(1), directory of the shown collection (`.../all_samples-<Organism>`)
#' @param others logical, also the sibling `all_samples-<Organism>` collections that have a catalog
#' @return named character vector of collection directories, names = organism ("Homo sapiens"); the shown one first
#' @keywords internal
differential_meta_collections <- function(collection_dir, others = TRUE) {
  if (is.null(collection_dir) || !length(collection_dir) || is.na(collection_dir[1])) return(character())
  dirs <- path.expand(collection_dir[1])
  if (isTRUE(others)) {
    sib <- dirname(dirname(Sys.glob(file.path(dirname(dirs), "all_samples-*", "app_products", "differential_catalog.fst"))))
    sib <- sib[grepl("^all_samples-[A-Z][a-z]+_[a-z]+$", basename(sib))]
    dirs <- unique(c(dirs, sort(sib)))
  }
  stats::setNames(dirs, gsub("_", " ", sub("^all_samples-", "", basename(dirs))))
}

# Stored product file of a collection: through the product directories of the app when the package
# is loaded (staging roots), else `<collection>/app_products/<file>`
differential_meta_file <- function(collection_dir, file) {
  dirs <- if (exists("rc_product_dirs", mode = "function")) rc_product_dirs(collection_dir) else
    file.path(path.expand(collection_dir), "app_products")
  p <- file.path(dirs, file)
  p <- p[file.exists(p)]
  if (length(p)) p[1] else NA_character_
}

#' Stored contrasts of one measure in several collections
#' @param dirs named character, differential_meta_collections()
#' @param measure character(1), measure of the catalog ("ribo" = CDS footprints, "rna", "te", ...)
#' @return data.table, the catalog rows plus `species`, `collection_dir`, `uid` (species | study | contrast id)
#'  and `n_studies` per species as attribute-free columns; zero rows when nothing is stored
#' @keywords internal
differential_meta_catalog <- function(dirs, measure = "ribo") {
  want <- measure
  parts <- lapply(seq_along(dirs), function(i) {
    path <- differential_meta_file(dirs[[i]], "differential_catalog.fst")
    if (is.na(path)) return(NULL)
    cat <- data.table::as.data.table(fst::read_fst(path))
    cat <- cat[cat$measure == want]
    if (!nrow(cat)) return(NULL)
    cat[, `:=`(species = names(dirs)[i] %||% basename(dirs[[i]]), collection_dir = dirs[[i]])]
    cat
  })
  out <- data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
  if (!nrow(out)) return(data.table::data.table(uid = character(), species = character(), study = character(),
                                                 contrast_id = character(), measure = character(), label = character(),
                                                 cmp = character(), ref = character(), stratum = character(),
                                                 n_cmp = integer(), n_ref = integer(), tested = logical(),
                                                 row_from = integer(), row_to = integer(), collection_dir = character()))
  out[, uid := paste(species, study, contrast_id, sep = " | ")]
  data.table::setcolorder(out, c("uid", "species"))
  out[]
}

#' Contrasts matching a text search
#' @param catalog data.table, differential_meta_catalog()
#' @param text character(1): words (space separated); a contrast must hold all of them, in any of study,
#'  comparison, reference, stratum or label; case is ignored. Empty = no row (the catalog is long).
#' @return the matching rows
#' @keywords internal
differential_meta_search <- function(catalog, text) {
  words <- unique(tolower(strsplit(trimws(text %||% ""), "[[:space:],;]+")[[1]]))
  words <- words[nzchar(words)]
  if (!length(words) || !nrow(catalog)) return(catalog[0])
  hay <- tolower(paste(catalog$study, catalog$cmp, catalog$ref, catalog$stratum, catalog$label, catalog$species))
  hit <- Reduce(`&`, lapply(words, function(w) grepl(w, hay, fixed = TRUE)))
  catalog[hit]
}

#' Short label of a contrast: "PRJNA1 · torin vs control (in KO X)"
#' @param contrasts data.table with study, cmp, ref, stratum
#' @keywords internal
differential_meta_labels <- function(contrasts) {
  if (!nrow(contrasts)) return(character())
  ref <- ifelse(is.na(contrasts$ref) | !nzchar(contrasts$ref), "none", contrasts$ref)
  flip <- if ("flip" %in% names(contrasts)) contrasts$flip %in% TRUE else rep(FALSE, nrow(contrasts))
  a <- ifelse(flip, ref, contrasts$cmp); b <- ifelse(flip, contrasts$cmp, ref)
  paste0(sub("-[a-z_]+$", "", contrasts$study), " · ", a, " vs ", b,
         ifelse(is.na(contrasts$stratum) | !nzchar(contrasts$stratum), "", paste0(" (in ", contrasts$stratum, ")")))
}

#' Result blocks of the chosen contrasts
#'
#' One fst block read per contrast (catalog `row_from` / `row_to`).
#' @param contrasts data.table: rows of differential_meta_catalog(), optionally with a logical column
#'  `flip` (TRUE = report reference vs comparison: the sign of the log2 FC is reversed and the arm sizes swap)
#' @return data.table(uid, species, study, gene, id, mean, lfc, se, padj): gene = upper-case symbol, one row
#'  per contrast and gene (the transcript with the highest mean when a symbol occurs twice); attribute
#'  "missing" = uids whose block could not be read
#' @keywords internal
differential_meta_read <- function(contrasts) {
  empty <- data.table::data.table(uid = character(), species = character(), study = character(), gene = character(),
                                  id = character(), mean = numeric(), lfc = numeric(), se = numeric(), padj = numeric())
  if (is.null(contrasts) || !nrow(contrasts)) return(empty)
  flip <- if ("flip" %in% names(contrasts)) contrasts$flip %in% TRUE else rep(FALSE, nrow(contrasts))
  missing <- character()
  parts <- lapply(seq_len(nrow(contrasts)), function(i) {
    r <- contrasts[i]
    stem <- gsub("[^A-Za-z0-9._-]+", "_", r$study)
    path <- differential_meta_file(r$collection_dir, file.path("differential", paste0(stem, ".results.fst")))
    b <- if (is.na(path)) NULL else tryCatch(
      fst::read_fst(path, columns = c("contrast_id", "measure", "id", "gene", "mean", "lfc", "se", "padj"),
                    from = r$row_from, to = r$row_to, as.data.table = TRUE), error = function(e) NULL)
    # the block must be the catalog's contrast: a catalog newer or older than the results file is not read
    if (is.null(b) || !nrow(b) || any(b$contrast_id != r$contrast_id) || any(b$measure != r$measure)) {
      missing <<- c(missing, r$uid)
      return(NULL)
    }
    b <- b[is.finite(b$lfc) & !is.na(b$gene) & nzchar(b$gene)]
    b[, gene := toupper(gene)]
    b <- b[order(-mean)][!duplicated(gene)]
    data.table::data.table(uid = r$uid, species = r$species, study = r$study, gene = b$gene, id = b$id, mean = b$mean,
                           lfc = if (flip[i]) -b$lfc else b$lfc, se = b$se, padj = b$padj)
  })
  out <- data.table::rbindlist(c(list(empty), parts), use.names = TRUE)
  data.table::setattr(out, "missing", missing)
  out
}

#' Gene set membership of upper-case symbols
#' @param genes character, upper-case gene symbols
#' @param set character(1): a name of differential_gene_sets(), "custom" or ""
#' @param custom character(1), pasted symbols (comma / space separated) for set = "custom"
#' @return logical along `genes` (all FALSE without a set)
#' @keywords internal
differential_meta_in_set <- function(genes, set = "", custom = "") {
  if (is.null(set) || !length(set) || !nzchar(set)) return(rep(FALSE, length(genes)))
  if (identical(set, "custom")) {
    ids <- toupper(strsplit(trimws(custom %||% ""), "[[:space:],;]+")[[1]])
    return(genes %in% ids[nzchar(ids)])
  }
  sets <- differential_gene_sets()
  if (!set %in% names(sets)) return(rep(FALSE, length(genes)))
  as.logical(sets[[set]](genes))
}

#' Per contrast: log2 FC of a gene set against the other genes
#' @param long data.table, differential_meta_read()
#' @param in_set logical along `long` rows (differential_meta_in_set(long$gene, ...))
#' @return data.table(uid, n_set, set_median, set_q25, set_q75, n_other, other_median, other_q25, other_q75,
#'  share_below): share_below = share of the set's genes below the median of the other genes
#' @keywords internal
differential_meta_forest <- function(long, in_set) {
  d <- data.table::data.table(uid = long$uid, lfc = long$lfc, set = as.logical(in_set))
  q <- function(x, p) if (length(x)) as.numeric(stats::quantile(x, p, names = FALSE)) else NA_real_
  out <- d[, {
    s <- lfc[set]; o <- lfc[!set]; om <- q(o, 0.5)
    list(n_set = length(s), set_median = q(s, 0.5), set_q25 = q(s, 0.25), set_q75 = q(s, 0.75),
         n_other = length(o), other_median = om, other_q25 = q(o, 0.25), other_q75 = q(o, 0.75),
         share_below = if (length(s) && is.finite(om)) mean(s < om) else NA_real_)
  }, by = uid]
  out[]
}

#' Per gene: mean log2 FC over studies
#'
#' Contrasts of one study share libraries, so they are first combined inside the study (inverse-variance
#' mean; the study then counts once, with the mean precision of its contrasts). Across studies: fixed-effect
#' inverse-variance mean. A contrast without replicates has no standard error; it takes the gene's median
#' weight of the other contrasts (equal weights when no contrast has one), and the standard error of the
#' mean is then not reported.
#' @param long data.table, differential_meta_read()
#' @param min_studies integer, genes measured in fewer studies are dropped
#' @return data.table(gene, mean_lfc, se, z, n_studies, n_contrasts, sign_share, n_species, min_lfc, max_lfc):
#'  sign_share = share of studies whose log2 FC has the sign of the mean
#' @keywords internal
differential_meta_genes <- function(long, min_studies = 1L) {
  empty <- data.table::data.table(gene = character(), mean_lfc = numeric(), se = numeric(), z = numeric(),
                                  n_studies = integer(), n_contrasts = integer(), sign_share = numeric(),
                                  n_species = integer(), min_lfc = numeric(), max_lfc = numeric())
  if (is.null(long) || !nrow(long)) return(empty)
  d <- data.table::data.table(gene = long$gene, study = paste(long$species, long$study), species = long$species,
                              lfc = long$lfc, w = 1 / long$se^2)
  d[!is.finite(w), w := NA_real_]
  d[, has_se := !is.na(w)]
  d[, w_fill := { m <- stats::median(w, na.rm = TRUE); if (is.na(m)) 1 else m }, by = gene]
  d[is.na(w), w := w_fill]
  st <- d[, list(lfc = sum(w * lfc) / sum(w), w = mean(w), n = .N, all_se = all(has_se), species = species[1]),
          by = list(gene, study)]
  out <- st[, {
    m <- sum(w * lfc) / sum(w)
    list(mean_lfc = m, se = if (all(all_se)) sqrt(1 / sum(w)) else NA_real_, n_studies = .N, n_contrasts = sum(n),
         sign_share = mean(sign(lfc) == sign(m)), n_species = data.table::uniqueN(species),
         min_lfc = min(lfc), max_lfc = max(lfc))
  }, by = gene]
  out[, z := mean_lfc / se]
  out <- out[n_studies >= min_studies]
  data.table::setcolorder(out, names(empty))
  out[order(mean_lfc)]
}

#' Table of the forest plot: catalog columns + the per-contrast summary, in plot order
#' @param contrasts data.table, the chosen catalog rows (optionally with `flip`)
#' @param forest data.table, differential_meta_forest()
#' @return data.table, one row per contrast that was read: species, study, contrast, n_cmp, n_ref (after a
#'  flip), tested, the summary columns; ordered by species, then set median (other median without a set)
#' @keywords internal
differential_meta_forest_table <- function(contrasts, forest) {
  ct <- data.table::as.data.table(contrasts)
  flip <- if ("flip" %in% names(ct)) ct$flip %in% TRUE else rep(FALSE, nrow(ct))
  tab <- data.table::data.table(uid = ct$uid, species = ct$species, study = sub("-[a-z_]+$", "", ct$study),
                                contrast = sub("^[^·]*· ", "", differential_meta_labels(ct)), flipped = flip,
                                n_cmp = ifelse(flip, ct$n_ref, ct$n_cmp), n_ref = ifelse(flip, ct$n_cmp, ct$n_ref),
                                tested = ct$tested)
  tab <- merge(tab, forest, by = "uid", sort = FALSE)
  ord <- if (nrow(tab) && any(tab$n_set > 0L)) tab$set_median else tab$other_median
  tab[order(match(species, unique(ct$species)), ord)]
}

#' Forest plot: one row per contrast
#' @param tab data.table, differential_meta_forest_table()
#' @param set_name character(1), name of the gene set ("" = none: only the all-gene quartiles are drawn)
#' @param measure_label character(1), x axis measure
#' @param height plot height in pixels (default: by the number of contrasts)
#' @return plotly
#' @keywords internal
differential_meta_plot_forest <- function(tab, set_name = "", measure_label = "Ribo (CDS footprints)", height = max(260, 110 + 26 * nrow(tab))) {
  font <- list(family = "Inter, 'Helvetica Neue', Arial, sans-serif", size = 12, color = "#3b3a37")
  tab <- data.table::as.data.table(tab)
  many <- data.table::uniqueN(tab$species) > 1L
  ylab <- paste0(if (many) paste0(sub("^([A-Z])[a-z]+ ", "\\1. ", tab$species), " · "), tab$study, " · ", tab$contrast,
                 " [n = ", tab$n_cmp, "/", tab$n_ref, "]")
  ylab <- make.unique(ylab)
  y <- factor(ylab, levels = rev(ylab))
  fmt <- function(x) formatC(x, format = "f", digits = 2, flag = "+")
  has_set <- nzchar(set_name) && any(tab$n_set > 0L)
  p <- plotly::plot_ly(height = height)
  p <- plotly::add_trace(p, type = "scatter", mode = "markers", x = tab$other_median, y = y, name = if (has_set) "Other genes" else "All genes",
                         marker = list(color = "#a9a8a2", size = 8, symbol = "diamond"),
                         error_x = list(type = "data", symmetric = FALSE, array = tab$other_q75 - tab$other_median,
                                        arrayminus = tab$other_median - tab$other_q25, color = "#c9c8c2", thickness = 4, width = 0),
                         hoverinfo = "text",
                         text = paste0(ylab, "<br>", if (has_set) "Other genes" else "All genes", " (", format(tab$n_other, big.mark = ","), "): median ",
                                       fmt(tab$other_median), ", quartiles ", fmt(tab$other_q25), " to ", fmt(tab$other_q75)))
  if (has_set) p <- plotly::add_trace(p, type = "scatter", mode = "markers", x = tab$set_median, y = y, name = set_name,
                         marker = list(color = "#6250d6", size = 10, symbol = ifelse(tab$tested, "circle", "circle-open"),
                                       line = list(color = "#6250d6", width = 2)),
                         error_x = list(type = "data", symmetric = FALSE, array = tab$set_q75 - tab$set_median,
                                        arrayminus = tab$set_median - tab$set_q25, color = "#6250d6", thickness = 2, width = 4),
                         hoverinfo = "text",
                         text = paste0(ylab, "<br>", set_name, " (", tab$n_set, " genes): median ", fmt(tab$set_median), ", quartiles ",
                                       fmt(tab$set_q25), " to ", fmt(tab$set_q75), "<br>", round(100 * tab$share_below),
                                       "% of them below the median of the other genes", ifelse(tab$tested, "", "<br>no replicates in this contrast")))
  plotly::layout(p, font = font, margin = list(l = 10, r = 10, t = 40, b = 50),
                 title = list(text = sprintf("%d contrast%s, %d stud%s, %d species", nrow(tab), if (nrow(tab) == 1L) "" else "s",
                                             data.table::uniqueN(paste(tab$species, tab$study)), if (data.table::uniqueN(paste(tab$species, tab$study)) == 1L) "y" else "ies",
                                             data.table::uniqueN(tab$species)), x = 0, xanchor = "left", font = list(size = 14)),
                 xaxis = list(title = paste0("log2 fold change, ", measure_label, " (point: median, bar: quartiles)"), zeroline = TRUE,
                              zerolinecolor = "#8f8e88", gridcolor = "#ecebe7"),
                 yaxis = list(title = "", automargin = TRUE, gridcolor = "#ecebe7", categoryorder = "array", categoryarray = rev(ylab)),
                 legend = list(orientation = "h", x = 0, y = -0.12), plot_bgcolor = "#ffffff", paper_bgcolor = "#ffffff")
}

#' Per-gene plot: mean log2 FC over studies against the share of studies with the same sign
#' @param genes data.table, differential_meta_genes()
#' @param in_set logical along `genes` rows
#' @param set_name character(1)
#' @param max_points integer, other genes drawn at most (the most extreme mean log2 FC are kept)
#' @return plotly
#' @keywords internal
differential_meta_plot_genes <- function(genes, in_set = rep(FALSE, nrow(genes)), set_name = "", max_points = 6000L) {
  font <- list(family = "Inter, 'Helvetica Neue', Arial, sans-serif", size = 12, color = "#3b3a37")
  g <- data.table::as.data.table(genes)
  g[, set := as.logical(in_set)]
  bg <- g[!g$set]
  if (nrow(bg) > max_points) bg <- bg[order(-abs(mean_lfc))][seq_len(max_points)]
  hover <- function(d) paste0("<b>", d$gene, "</b><br>mean log2 FC ", formatC(d$mean_lfc, format = "f", digits = 2, flag = "+"),
                              ifelse(is.finite(d$se), paste0(" ± ", formatC(d$se, format = "f", digits = 2)), ""),
                              "<br>", d$n_studies, " studies, same sign in ", round(100 * d$sign_share), "%")
  jit <- function(d) d$sign_share + (((seq_len(nrow(d)) * 7919L) %% 101L) / 100 - 0.5) * 0.04  # fixed jitter: shares are few distinct values
  p <- plotly::plot_ly()
  p <- plotly::add_trace(p, type = "scattergl", mode = "markers", x = bg$mean_lfc, y = jit(bg), name = if (nzchar(set_name)) "Other genes" else "Genes",
                         marker = list(color = "rgba(143,142,136,0.35)", size = 4), hoverinfo = "text", text = hover(bg))
  fg <- g[g$set]
  if (nrow(fg)) p <- plotly::add_trace(p, type = "scattergl", mode = "markers", x = fg$mean_lfc, y = jit(fg), name = set_name,
                                       marker = list(color = "#6250d6", size = 7), hoverinfo = "text", text = hover(fg))
  plotly::layout(p, font = font, margin = list(l = 10, r = 10, t = 20, b = 50),
                 xaxis = list(title = "Mean log2 fold change over studies (inverse-variance weights)", zerolinecolor = "#8f8e88", gridcolor = "#ecebe7"),
                 yaxis = list(title = "Share of studies with the sign of the mean", range = c(0.4, 1.05), tickformat = ".0%", gridcolor = "#ecebe7"),
                 legend = list(orientation = "h", x = 0, y = -0.18), plot_bgcolor = "#ffffff", paper_bgcolor = "#ffffff")
}

#' Across studies: UI
#' @param id module id
#' @keywords internal
differential_meta_ui <- function(id) {
  ns <- shiny::NS(id)
  spin <- function(x) shinycssloaders::withSpinner(x, color = "#0dc5c1")
  shiny::div(class = "rc-diff-meta", style = "margin-top:8px;",
    shiny::helpText("The same kind of contrast in every study that has it: search the stored study contrasts, tick the ones that ask your question, ",
                    "and compare a gene set with the other genes. Only stored results are read, no model is fitted. ",
                    "Check the arms of each contrast: the search matches words, not designs."),
    shiny::div(class = "rc-diff-bar",
      shiny::fluidRow(
        shiny::column(4, shiny::textInput(ns("search"), "Find contrasts (words in study, arms or label)", "", placeholder = "e.g. torin", width = "100%")),
        shiny::column(2, shiny::selectInput(ns("measure"), "Measure", choices = c(`Ribo (CDS footprints)` = "ribo", RNA = "rna", `TE (Ribo / RNA)` = "te"))),
        shiny::column(3, shiny::selectInput(ns("gene_set"), "Gene set", choices = c(None = "", names(differential_gene_sets()), `Pasted list` = "custom"),
                                            selected = names(differential_gene_sets())[1])),
        shiny::column(3, shiny::conditionalPanel("input.gene_set == 'custom'", ns = ns,
                                                 shiny::textInput(ns("gene_list"), "Genes (comma or space separated)", "")))),
      shiny::fluidRow(
        shiny::column(8, shiny::div(style = "max-height:220px; overflow-y:auto; border:1px solid #e3e2dd; border-radius:6px; background:#fff; padding:4px 10px;",
                                    shiny::uiOutput(ns("matches")))),
        shiny::column(4, shiny::checkboxInput(ns("others"), "Other species with stored contrasts (genes matched by symbol)", TRUE),
                      shiny::selectizeInput(ns("flip"), "Reverse the direction of", choices = NULL, multiple = TRUE, width = "100%",
                                            options = list(placeholder = "contrasts stored as control vs treated")),
                      shiny::actionButton(ns("all"), "Tick all shown", class = "btn-sm"), shiny::actionButton(ns("none"), "Clear", class = "btn-sm"),
                      shiny::actionButton(ns("run"), "Update plot", class = "btn-primary btn-sm")))),
    shiny::uiOutput(ns("status")),
    shiny::div(style = "margin:6px 0;", shiny::downloadButton(ns("csv_contrasts"), "Contrasts (csv)", class = "btn-sm"),
               shiny::downloadButton(ns("csv_genes"), "Genes (csv)", class = "btn-sm")),
    spin(plotly::plotlyOutput(ns("forest"), height = "auto")),
    shiny::h5("Genes: mean over studies"),
    spin(plotly::plotlyOutput(ns("gene_plot"), height = "380px")),
    spin(rc_table_output(ns("gene_table"))))
}

#' Across studies: server
#' @param id module id
#' @param collection_dir reactive character(1), directory of the shown collection
#' @return list(contrasts, forest, genes) of reactives (tests)
#' @keywords internal
differential_meta_server <- function(id, collection_dir) {
  shiny::moduleServer(id, function(input, output, session) {
    max_shown <- 150L
    dirs <- shiny::reactive({ shiny::req(collection_dir()); differential_meta_collections(collection_dir(), others = isTRUE(input$others)) })
    catalog <- shiny::reactive(differential_meta_catalog(dirs(), input$measure %||% "ribo"))
    search <- shiny::reactive(input$search %||% "")  # cheap: a text match on a few thousand catalog rows
    matches <- shiny::reactive(differential_meta_search(catalog(), search()))
    shown <- shiny::reactive(utils::head(matches(), max_shown))
    output$matches <- shiny::renderUI({
      m <- shown()
      if (!nrow(catalog())) return(shiny::tags$small("No stored study contrasts for this collection and measure."))
      if (!nrow(m)) return(shiny::tags$small(if (nzchar(trimws(search()))) "No stored contrast holds these words." else
        sprintf("Type one or more words: %s stored contrasts in %s studies.", format(nrow(catalog()), big.mark = ","),
                format(data.table::uniqueN(paste(catalog()$species, catalog()$study)), big.mark = ","))))
      lab <- paste0(if (length(dirs()) > 1L) paste0(m$species, " · "), differential_meta_labels(m), " [n = ", m$n_cmp, "/", m$n_ref, "]")
      shiny::tagList(
        if (nrow(matches()) > max_shown) shiny::tags$small(sprintf("%d contrasts match, the first %d are listed: add a word.", nrow(matches()), max_shown)),
        shiny::checkboxGroupInput(session$ns("pick"), NULL, choices = stats::setNames(m$uid, lab), width = "100%",
                                  selected = intersect(shiny::isolate(input$pick), m$uid)))
    })
    shiny::observeEvent(input$all, shiny::updateCheckboxGroupInput(session, "pick", selected = shown()$uid))
    shiny::observeEvent(input$none, shiny::updateCheckboxGroupInput(session, "pick", selected = character()))
    shiny::observe({
      m <- shown(); m <- m[m$uid %in% input$pick]
      shiny::updateSelectizeInput(session, "flip", choices = stats::setNames(m$uid, differential_meta_labels(m)),
                                  selected = intersect(shiny::isolate(input$flip), m$uid))
    })
    contrasts <- shiny::eventReactive(input$run, {
      m <- data.table::copy(catalog()[catalog()$uid %in% input$pick])
      m[, flip := uid %in% input$flip]
      m[]
    })
    long <- shiny::reactive({ shiny::req(nrow(contrasts()) > 0L); differential_meta_read(contrasts()) })
    set_name <- shiny::eventReactive(input$run, if (identical(input$gene_set, "custom")) "Pasted list" else input$gene_set %||% "")
    in_set <- shiny::eventReactive(input$run, list(set = input$gene_set %||% "", custom = input$gene_list %||% ""))
    forest <- shiny::reactive({
      l <- long()
      differential_meta_forest_table(contrasts(), differential_meta_forest(l, differential_meta_in_set(l$gene, in_set()$set, in_set()$custom)))
    })
    genes <- shiny::reactive({
      g <- differential_meta_genes(long())
      g[, in_set := differential_meta_in_set(gene, in_set()$set, in_set()$custom)]
      g[]
    })
    measure_label <- shiny::reactive(c(ribo = "Ribo (CDS footprints)", rna = "RNA", te = "TE (Ribo / RNA)")[[shiny::isolate(input$measure) %||% "ribo"]])
    output$status <- shiny::renderUI({
      if (!shiny::isTruthy(input$run)) return(shiny::tags$p(class = "rc-note", "Tick contrasts and press 'Update plot'."))
      shiny::validate(shiny::need(nrow(contrasts()) > 0L, "No contrast is ticked."))
      miss <- attr(long(), "missing")
      t <- forest()
      shared <- t[, .N, by = list(species, study)][N > 1L]
      shiny::tags$p(class = "rc-note",
        sprintf("%d contrasts of %d studies read from the stored results. ", nrow(t), data.table::uniqueN(paste(t$species, t$study))),
        if (nrow(shared)) sprintf("%d studies give more than one contrast: these share libraries and are combined inside the study before the mean over studies. ", nrow(shared)),
        if (any(!t$tested)) "Open symbols: contrasts without replicates (effect sizes only). ",
        if (data.table::uniqueN(t$species) > 1L) "Genes of the species are matched by upper-case gene symbol. ",
        if (length(miss)) shiny::tags$b(sprintf("%d contrasts could not be read (stored results do not match the catalog).", length(miss))))
    })
    output$forest <- plotly::renderPlotly({
      t <- forest()
      shiny::validate(shiny::need(nrow(t) > 0L, "No stored result for the ticked contrasts."))
      differential_meta_plot_forest(t, set_name(), measure_label())
    })
    output$gene_plot <- plotly::renderPlotly({
      g <- genes()
      shiny::validate(shiny::need(nrow(g) > 0L, "No genes."))
      differential_meta_plot_genes(g, g$in_set, set_name())
    })
    output$gene_table <- rc_render_table({
      g <- genes()
      rc_table(g[order(-in_set, mean_lfc)], filter = "top", page_length = 15L)
    })
    stem <- function(what) paste0("ribocrypt_across_studies_", what, "_", format(Sys.Date(), "%Y%m%d"), ".csv")
    output$csv_contrasts <- shiny::downloadHandler(filename = function() stem("contrasts"),
      content = function(file) data.table::fwrite(cbind(forest(), gene_set = set_name(), measure = shiny::isolate(input$measure)), file))
    output$csv_genes <- shiny::downloadHandler(filename = function() stem("genes"),
      content = function(file) data.table::fwrite(cbind(genes(), gene_set = set_name(), measure = shiny::isolate(input$measure)), file))
    list(contrasts = contrasts, forest = forest, genes = genes, catalog = catalog, matches = matches)
  })
}
