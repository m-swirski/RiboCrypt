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
  if (!length(collection_dir) || is.na(collection_dir[1]) || !nzchar(collection_dir[1])) return(character())
  dirs <- sub("/+$", "", path.expand(collection_dir[1]))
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
    cat <- tryCatch(fst::read_fst(path, as.data.table = TRUE), error = function(e) NULL)
    if (!all(c("study", "contrast_id", "measure", "cmp", "ref", "label", "stratum", "tested",
               "n_cmp", "n_ref", "row_from", "row_to") %in% names(cat))) return(NULL)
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
  hay <- tolower(paste(catalog$study, catalog$cmp, catalog$ref, catalog$stratum, catalog$label, catalog$species,
                       catalog$cell %||% "", catalog$drug %||% ""))
  hit <- Reduce(`&`, lapply(words, function(w) grepl(w, hay, fixed = TRUE)))
  catalog[(hit)]
}

#' Short label of a contrast: "PRJNA1 · torin vs control (in KO X)"
#' @param contrasts data.table with study, cmp, ref, stratum
#' @keywords internal
differential_meta_labels <- function(contrasts) {
  if (!nrow(contrasts)) return(character())
  ref <- ifelse(is.na(contrasts$ref) | !nzchar(contrasts$ref), "none", contrasts$ref)
  flip <- if ("flip" %in% names(contrasts)) contrasts$flip %in% TRUE else rep(FALSE, nrow(contrasts))
  cmp <- ifelse(is.na(contrasts$cmp) | !nzchar(contrasts$cmp), "none", contrasts$cmp)
  a <- ifelse(flip, ref, cmp); b <- ifelse(flip, cmp, ref)
  paste0(sub("-[a-z_]+$", "", contrasts$study), " · ", a, " vs ", b,
         ifelse(is.na(contrasts$stratum) | !nzchar(contrasts$stratum), "", paste0(" (in ", contrasts$stratum, ")")))
}

differential_meta_result_path <- function(r) {
  stem <- gsub("[^A-Za-z0-9._-]+", "_", r$study)
  differential_meta_file(r$collection_dir, file.path("differential", paste0(stem, ".results.fst")))
}

# Check the same file the block reader uses. A stale input is reported without
# fitting anything. Keep the standalone figure reader independent of the app.
differential_meta_stored <- function(r) {
  path <- differential_meta_result_path(r)
  if (is.na(path)) return("missing")
  st <- rc_product_status_at(rc_products("differential_results"), path, r$study, NULL,
    differential_params(method = differential_default_method()), isTRUE(getOption("RiboCrypt.product_check_inputs", TRUE)))
  if (st$status == "hit") return("current")
  paste(st$status, st$reason, sep = " - ")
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
    path <- differential_meta_result_path(r)
    n <- r$row_to - r$row_from + 1
    valid <- isTRUE(r$row_from >= 1 && n > 0) && (is.null(r$n_genes) || isTRUE(n == r$n_genes))
    b <- if (!valid || is.na(path)) NULL else tryCatch(
      fst::read_fst(path, columns = c("contrast_id", "measure", "id", "gene", "mean", "lfc", "se", "padj"),
                    from = r$row_from, to = r$row_to, as.data.table = TRUE), error = function(e) NULL)
    # the block must be the catalog's contrast: a catalog newer or older than the results file is not read
    if (is.null(b) || nrow(b) != n || !isTRUE(all(b$contrast_id == r$contrast_id & b$measure == r$measure))) {
      missing <<- c(missing, r$uid)
      return(NULL)
    }
    b <- b[is.finite(b$lfc) & !is.na(b$gene) & nzchar(b$gene)]
    if (!nrow(b)) {
      missing <<- c(missing, r$uid)
      return(NULL)
    }
    b[, gene := toupper(gene)]
    b <- b[order(-mean)][!duplicated(gene)]
    data.table::data.table(uid = r$uid, species = r$species, study = r$study, gene = b$gene, id = b$id, mean = b$mean,
                           lfc = if (flip[i]) -b$lfc else b$lfc, se = if (isTRUE(r$tested)) b$se else NA_real_, padj = b$padj)
  })
  out <- data.table::rbindlist(c(list(empty), parts), use.names = TRUE)
  data.table::setattr(out, "missing", missing)
  out
}

#' Gene set membership of upper-case symbols
#' @param genes character, upper-case gene symbols
#' @param set character(1): a name of differential_gene_sets(), "gene", "custom" or ""
#' @param custom character(1), one symbol for "gene" or pasted symbols for "custom"
#' @return logical along `genes` (all FALSE without a set)
#' @keywords internal
differential_meta_in_set <- function(genes, set = "", custom = "") {
  if (is.null(set) || !length(set) || !nzchar(set)) return(rep(FALSE, length(genes)))
  if (identical(set, "gene")) return(genes %in% toupper(trimws(custom)))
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
#' @param single logical, use the stored SE for a single gene. Otherwise the median
#'  interval inverts a two-sided sign test, assuming independent genes.
#' @return data.table(uid, lower, upper, n_set, set_median, set_q25, set_q75, n_other, other_median, other_q25, other_q75,
#'  share_below): share_below = share of the set's genes below the median of the other genes
#' @keywords internal
differential_meta_forest <- function(long, in_set, single = FALSE) {
  stopifnot(length(in_set) == nrow(long))
  d <- data.table::data.table(uid = long$uid, lfc = long$lfc, se = long$se, set = as.logical(in_set))
  q <- function(x, p) if (length(x)) as.numeric(stats::quantile(x, p, names = FALSE)) else NA_real_
  out <- d[, {
    s <- lfc[set]; o <- lfc[!set]; om <- q(o, 0.5)
    ci <- c(NA_real_, NA_real_)
    if (single) {
      err <- se[set]
      if (length(s) == 1L && is.finite(err) && err > 0)
        ci <- s + c(-1, 1) * stats::qnorm(.975) * err
    } else {
      # A finite two-sided 95% interval requires at least six observations.
      k <- stats::qbinom(.025, length(s), .5)
      if (k > 0) ci <- sort(s)[c(k, length(s) + 1 - k)]
    }
    list(lower = as.numeric(ci[1]), upper = as.numeric(ci[2]), n_set = length(s), set_median = q(s, 0.5), set_q25 = q(s, 0.25), set_q75 = q(s, 0.75),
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
  # vectorised (grouped sums only): a per-gene `{}` block takes ~10 s for 20 contrasts x 19k genes
  d <- data.table::data.table(gene = long$gene, study = paste(long$species, long$study), species = long$species,
                              lfc = long$lfc, w = 1 / long$se^2)
  d[!is.finite(w) | w <= 0, w := NA_real_]
  d[, has_se := as.integer(!is.na(w))]
  fill <- d[, list(w_fill = stats::median(w, na.rm = TRUE)), by = gene]
  fill[is.na(w_fill), w_fill := 1]
  d[fill, w_fill := i.w_fill, on = "gene"]
  d[is.na(w), w := w_fill]
  d[, wl := w * lfc]
  st <- d[, list(swl = sum(wl), sw = sum(w), w = mean(w), n = .N, all_se = min(has_se), species = data.table::first(species)),
          by = list(gene, study)]
  st[, lfc := swl / sw]
  st[, wl := w * lfc]
  out <- st[, list(swl = sum(wl), sw = sum(w), all_se = min(all_se), n_studies = .N, n_contrasts = sum(n),
                   min_lfc = min(lfc), max_lfc = max(lfc)), by = gene]
  out[, mean_lfc := swl / sw]
  out[, se := ifelse(all_se == 1L, sqrt(1 / sw), NA_real_)]
  st[out, m := i.mean_lfc, on = "gene"]
  st[, same := as.numeric(sign(lfc) == sign(m))]
  share <- st[, list(sign_share = mean(same)), by = gene]
  nsp <- unique(st[, list(gene, species)])[, list(n_species = .N), by = gene]
  out[share, sign_share := i.sign_share, on = "gene"]
  out[nsp, n_species := i.n_species, on = "gene"]
  out[, z := mean_lfc / se]
  out <- out[n_studies >= min_studies, names(empty), with = FALSE]
  out[order(mean_lfc)]
}

#' Table of the forest plot: catalog columns + the per-contrast summary, in plot order
#' @param contrasts data.table, the chosen catalog rows (optionally with `flip`)
#' @param forest data.table, differential_meta_forest()
#' @return data.table, one row per contrast that was read: species, study, contrast, n_cmp, n_ref (after a
#'  flip), tested and summary columns. Sorted by species, then drug class and median.
#' @keywords internal
differential_meta_forest_table <- function(contrasts, forest) {
  ct <- data.table::as.data.table(contrasts)
  flip <- if ("flip" %in% names(ct)) ct$flip %in% TRUE else rep(FALSE, nrow(ct))
  tab <- data.table::data.table(uid = ct$uid, species = ct$species, study = sub("-[a-z_]+$", "", ct$study),
                                contrast = sub("^[^·]*· ", "", differential_meta_labels(ct)), flipped = flip,
                                n_cmp = ifelse(flip, ct$n_ref, ct$n_cmp), n_ref = ifelse(flip, ct$n_cmp, ct$n_ref),
                                tested = ct$tested)
  for (field in intersect(c("cell", "drug", "background", "stored"), names(ct))) tab[, (field) := ct[[field]]]
  tab <- tab[forest, on = "uid", nomatch = NULL]
  ord <- if (nrow(tab) && any(tab$n_set > 0L)) tab$set_median else tab$other_median
  rapa <- if ("drug" %in% names(tab)) tab$drug %in% "Rapamycin" else rep(FALSE, nrow(tab))
  tab[order(match(species, unique(ct$species)), rapa, ord)]
}

#' Forest plot: one row per contrast
#' @param tab data.table, differential_meta_forest_table()
#' @param set_name character(1), selected gene or gene set
#' @param measure_label character(1), x axis measure
#' @param height plot height in pixels (default: by the number of contrasts)
#' @param interval "iqr" for the set quartiles, "ci" for the median CI or "gene" for the single-gene CI
#' @param compact logical, phone layout: short row labels (species, drug, cell; the study is in the hover)
#' @return plotly
#' @keywords internal
differential_meta_plot_forest <- function(tab, set_name = "", measure_label = "Ribo (CDS footprints)",
                                           height = max(300, 150 + 28 * nrow(tab)), interval = "iqr",
                                           compact = FALSE) {
  fmt <- function(x) formatC(x, format = "f", digits = 2, flag = "+")
  escape <- htmltools::htmlEscape
  sp <- sub("^Mus musculus$", "Mouse", sub("^Homo sapiens$", "Human", tab$species))
  drug <- tab$drug %||% rep(NA_character_, nrow(tab))
  ko <- !is.na(tab$background) & nzchar(tab$background)
  if (!length(ko)) ko <- rep(FALSE, nrow(tab))
  arm <- ifelse(is.na(drug), tab$contrast, paste0(drug, ifelse(ko, paste0(" ", tab$background), "")))
  arm <- ifelse(nchar(arm) > 36, paste0(substr(arm, 1, 33), "..."), arm)
  cell <- if (is.null(tab$cell)) "" else paste0(tab$cell, ", ")
  label <- paste0(sp, " · ", arm, " · ", cell, tab$study, " [n = ", tab$n_cmp, "/", tab$n_ref, "]")
  if (compact) {  # phones: the full label would take most of the screen width
    short <- paste0(sp, " · ", arm, if (is.null(tab$cell)) "" else paste0(" · ", tab$cell))
    y <- escape(ifelse(nchar(short) > 30, paste0(substr(short, 1, 28), "..."), short))
    y <- paste0(y, strrep("\u200b", stats::ave(seq_along(y), y, FUN = seq_along) - 1L))  # unique, no visible suffix
  } else y <- make.unique(escape(label))
  detail <- paste0(escape(label), "<br>", escape(tab$contrast), ifelse(tab$tested, "", " (effect only)"))
  if ("stored" %in% names(tab)) detail <- paste0(detail, "<br>Stored result: ", escape(tab$stored))
  has_set <- nzchar(set_name)
  bars <- function(mid, lo, hi, color, width) {
    list(type = "data", symmetric = FALSE, array = I(ifelse(is.finite(hi), hi - mid, 0)),
         arrayminus = I(ifelse(is.finite(lo), mid - lo, 0)), color = color, thickness = width, width = 0)
  }
  p <- plotly::plot_ly(height = height)
  i <- which(is.finite(tab$other_median))
  if (length(i)) {
    m <- tab$other_median[i]
    p <- plotly::add_trace(p, type = "scatter", mode = "markers", x = m, y = y[i],
      name = if (has_set) "Other genes (IQR)" else "All genes (IQR)",
      marker = list(color = "#767676", size = 10, symbol = "line-ns", line = list(width = 2)),
      error_x = bars(m, tab$other_q25[i], tab$other_q75[i], "#d1d1d1", 9),
      hoverinfo = "text", text = paste0(detail[i], "<br>", tab$n_other[i], " genes, median ", fmt(m),
                                        ", IQR ", fmt(tab$other_q25[i]), " to ", fmt(tab$other_q75[i])))
  }
  lo <- if (interval == "iqr") tab$set_q25 else tab$lower
  hi <- if (interval == "iqr") tab$set_q75 else tab$upper
  group <- ifelse(is.na(drug), "selection", ifelse(drug == "Rapamycin", "rapa", "active"))
  for (kind in unique(group[has_set & is.finite(tab$set_median)])) {
    i <- which(group == kind & is.finite(tab$set_median))
    color <- switch(kind, active = "#2879db", rapa = "#e48a19", selection = "#6250d6")
    name <- switch(kind, active = "Active-site inhibitors", rapa = "Rapamycin", selection = escape(set_name))
    m <- tab$set_median[i]
    p <- plotly::add_trace(p, type = "scatter", mode = "markers", x = m, y = y[i], name = name,
      marker = list(color = color, size = 10, symbol = ifelse(ko[i], "circle-open", "circle"),
                    line = list(color = color, width = 2)),
      error_x = bars(m, lo[i], hi[i], color, 2.5), hoverinfo = "text",
      text = paste0(detail[i], "<br>", escape(set_name),
                    if (interval == "gene") " log2 FC " else paste0(" (", tab$n_set[i], " genes), median "),
                    fmt(m), ifelse(is.finite(lo[i]), paste0(if (interval == "iqr") ", IQR " else ", 95% CI ",
                       fmt(lo[i]), " to ", fmt(hi[i])), ", CI unavailable")))
  }
  n <- data.table::uniqueN(paste(tab$species, tab$study))
  title <- sprintf("%d contrast%s, %d stud%s, %d species", nrow(tab), if (nrow(tab) == 1) "" else "s",
                   n, if (n == 1) "y" else "ies", data.table::uniqueN(tab$species))
  if (has_set && !compact) title <- paste0(title, " · ", escape(set_name), if (interval == "iqr") " (median and IQR)" else " (95% CI)")
  font <- differential_font()
  if (compact) font$size <- 10
  p <- plotly::layout(p, font = font, margin = list(l = 4, r = if (compact) 6 else 18, t = 50, b = 90),
    title = list(text = title, x = 0, xanchor = "left", font = list(size = if (compact) 11 else 14)),
    xaxis = list(title = if (compact) paste0("log2 FC, ", sub(" .*$", "", measure_label)) else paste0("log2 fold change, ", measure_label), zeroline = TRUE, rangemode = "tozero",
                 zerolinecolor = "#8f8e88", gridcolor = "#ecebe7"),
    yaxis = list(title = "", type = "category", automargin = TRUE, gridcolor = "#ecebe7", categoryorder = "array",
                 categoryarray = rev(y), tickmode = "array", tickvals = seq_along(y) - 1L, ticktext = rev(y)),
    legend = list(orientation = "h", x = 0, y = -55 / (height - 140)), plot_bgcolor = "#ffffff", paper_bgcolor = "#ffffff")
  plotly::config(p, displaylogo = FALSE, displayModeBar = !compact, toImageButtonOptions = list(format = "svg", filename = "RC_across_studies"))
}

#' Per-gene plot: mean log2 FC over studies against the share of studies with the same sign
#' @param genes data.table, differential_meta_genes()
#' @param in_set logical along `genes` rows
#' @param set_name character(1)
#' @param max_points integer, other genes drawn at most (the most extreme mean log2 FC are kept)
#' @param is_cellphone logical, use SVG on phones
#' @return plotly
#' @keywords internal
differential_meta_plot_genes <- function(genes, in_set = rep(FALSE, nrow(genes)), set_name = "", max_points = 6000L,
                                         is_cellphone = FALSE) {
  font <- list(family = "Inter, 'Helvetica Neue', Arial, sans-serif", size = 12, color = "#3b3a37")
  g <- data.table::copy(data.table::as.data.table(genes))
  g[, set := as.logical(in_set)]
  bg <- g[!(set)]
  if (nrow(bg) > max_points) bg <- bg[order(-abs(mean_lfc))][seq_len(max_points)]
  hover <- function(d) paste0("<b>", d$gene, "</b><br>mean log2 FC ", formatC(d$mean_lfc, format = "f", digits = 2, flag = "+"),
                              ifelse(is.finite(d$se), paste0(" ± ", formatC(d$se, format = "f", digits = 2)), ""),
                              "<br>", d$n_studies, " studies, same sign in ", round(100 * d$sign_share), "%")
  jit <- function(d) d$sign_share + (((seq_len(nrow(d)) * 7919L) %% 101L) / 100 - 0.5) * 0.04  # fixed jitter: shares are few distinct values
  renderer <- if (is_cellphone) "scatter" else "scattergl"
  p <- plotly::plot_ly()
  if (nrow(bg)) p <- plotly::add_trace(p, type = renderer, mode = "markers", x = bg$mean_lfc, y = jit(bg), name = if (nzchar(set_name)) "Other genes" else "Genes",
                         marker = list(color = "rgba(143,142,136,0.35)", size = 4), hoverinfo = "text", text = hover(bg))
  fg <- g[(set)]
  if (nrow(fg)) p <- plotly::add_trace(p, type = renderer, mode = "markers", x = fg$mean_lfc, y = jit(fg), name = set_name,
                                       marker = list(color = "#6250d6", size = 7), hoverinfo = "text", text = hover(fg))
  plotly::layout(p, font = font, margin = list(l = 10, r = 10, t = 20, b = 50),
                 xaxis = list(title = "Mean log2 fold change over studies (inverse-variance weights)", zerolinecolor = "#8f8e88", gridcolor = "#ecebe7"),
                 yaxis = list(title = "Share of studies with the sign of the mean", range = c(-0.03, 1.05), tickformat = ".0%", gridcolor = "#ecebe7"),
                 legend = list(orientation = "h", x = 0, y = -0.18), plot_bgcolor = "#ffffff", paper_bgcolor = "#ffffff")
}

# Study context for contrasts outside the curated example
differential_meta_cells <- function(metadata, studies) {
  unknown <- rep("unknown", length(studies))
  if (!length(studies) || !NROW(metadata)) return(unknown)
  if (!"study" %in% names(metadata)) {
    if (!"BioProject" %in% names(metadata)) return(unknown)
    metadata <- data.table::copy(data.table::as.data.table(metadata))
    metadata[, study := as.character(BioProject)]
    studies <- sub("-[a-z_]+$", "", studies)
  }
  if (!any(c("CELL_LINE", "TISSUE") %in% names(metadata))) return(unknown)
  m <- data.table::as.data.table(metadata)
  label <- function(x) {
    x <- unique(trimws(as.character(x)))
    x <- x[!is.na(x) & nzchar(x)]
    if (length(x) > 1L) "multiple" else if (length(x)) x else ""
  }
  cells <- m[study %in% studies, {
    line <- label(.SD[["CELL_LINE"]])
    list(context = if (nzchar(line)) line else label(.SD[["TISSUE"]]))
  }, by = study, .SDcols = intersect(c("CELL_LINE", "TISSUE"), names(m))]
  x <- cells$context[match(studies, cells$study)]
  ifelse(is.na(x) | !nzchar(x), unknown, x)
}

# The Fig. 2K preset contains only identifiers, orientation and annotations.
# Use the study's cell line (or tissue) for other contrasts when unambiguous.
differential_meta_annotate <- function(catalog, metadata) {
  d <- data.table::copy(catalog)
  preset <- data.table::fread(system.file("differential", "mtor.csv", package = "RiboCrypt"), integer64 = "double")
  i <- match(paste(d$study, d$contrast_id, sep = "|"), paste(preset$study, preset$contrast_id, sep = "|"))
  cells <- differential_meta_cells(metadata, d$study)
  cells[!is.na(i)] <- preset$cell[i[!is.na(i)]]
  d[, `:=`(cell = cells, drug = preset$drug[i], background = preset$background[i],
           flip = !is.na(i) & preset$flipped[i])]
  d[]
}

#' Across studies: UI
#' @param id module id
#' @keywords internal
differential_meta_ui <- function(id) {
  ns <- shiny::NS(id)
  spin <- function(x) shinycssloaders::withSpinner(x, color = "#0dc5c1")
  shiny::div(class = "rc-diff-meta", style = "margin-top:8px;",
    shiny::helpText("Compare stored contrasts across public studies. This view uses the full catalogs regardless of the library selection. ",
                    "Only saved estimates are read and no model is fitted. Check the comparison and reference arms before combining studies."),
    shiny::div(class = "rc-diff-bar",
      shiny::fluidRow(
        shiny::column(4, shiny::textInput(ns("search"), "Filter by inhibitor, condition, cell or study", "",
                                          placeholder = "Blank shows the mTOR example", width = "100%")),
        shiny::column(2, shiny::selectInput(ns("measure"), "Measure", choices = c(`Ribo (CDS footprints)` = "ribo", RNA = "rna", `TE (Ribo / RNA)` = "te"))),
        shiny::column(3, shiny::selectInput(ns("gene_set"), "Gene set or single gene",
          choices = c(names(differential_gene_sets()), `Single gene` = "gene", `Pasted list` = "custom"))),
        shiny::column(3,
          shiny::conditionalPanel("input.gene_set == 'gene'", ns = ns, shiny::textInput(ns("gene"), "Gene symbol", "RPL3")),
          shiny::conditionalPanel("input.gene_set == 'custom'", ns = ns, shiny::textInput(ns("gene_list"), "Genes (comma or space separated)", "")),
          shiny::conditionalPanel("input.gene_set != 'gene'", ns = ns,
            shiny::selectInput(ns("interval"), "Gene set bars", c("Quartiles (IQR)" = "iqr", "95% CI of median" = "ci"))))),
      shiny::fluidRow(
        shiny::column(8, shiny::div(style = "max-height:220px; overflow-y:auto; border:1px solid #e3e2dd; border-radius:6px; background:#fff; padding:4px 10px;",
                                    shiny::uiOutput(ns("matches")))),
        shiny::column(4, shiny::checkboxInput(ns("others"), "Include other species with stored contrasts", TRUE),
          shiny::selectizeInput(ns("flip"), "Reverse these displayed comparisons", choices = NULL, multiple = TRUE, width = "100%"),
          shiny::actionButton(ns("all"), "Tick all shown", class = "btn-sm"),
          shiny::actionButton(ns("none"), "Clear", class = "btn-sm"),
          shiny::actionButton(ns("run"), "Update plot", class = "btn-primary btn-sm")))),
    shiny::uiOutput(ns("status")),
    shiny::div(style = "margin:6px 0;", shiny::downloadButton(ns("csv_contrasts"), "Contrasts (csv)", class = "btn-sm"),
               shiny::downloadButton(ns("csv_genes"), "Genes (csv)", class = "btn-sm")),
    shiny::tags$style(".rc-meta-forest-inner { min-width: 860px; } @media (max-width: 767px) { .rc-meta-forest-inner { min-width: 0; } }"),
    shiny::div(style = "overflow-x:auto;", shiny::div(class = "rc-meta-forest-inner", spin(plotly::plotlyOutput(ns("forest"), height = "auto")))),
    shiny::tags$details(shiny::tags$summary("Genes and mean effects over studies"),
      shiny::helpText("Inverse-variance means combine contrasts within studies first. Missing precisions use the gene's median precision ",
                      "or equal weights if none are available. The mean SE is omitted when any precision is missing."),
      spin(plotly::plotlyOutput(ns("gene_plot"), height = "380px")),
      spin(rc_table_output(ns("gene_table")))))
}

#' Across studies: server
#' @param id module id
#' @param collection_dir reactive character(1), directory of the shown collection
#' @param metadata reactive study metadata for cell line and tissue labels
#' @param active reactive logical, load catalogs only while the tab is visible
#' @param is_cellphone logical, use SVG for the per-gene plot
#' @return list of reactives for the selected contrasts, forest, genes, catalog and matches
#' @keywords internal
differential_meta_server <- function(id, collection_dir, metadata = shiny::reactive(NULL),
                                     active = shiny::reactive(TRUE), is_cellphone = FALSE) {
  shiny::moduleServer(id, function(input, output, session) {
    dirs <- shiny::reactive({
      shiny::req(active(), collection_dir())
      differential_meta_collections(collection_dir(), others = isTRUE(input$others))
    })
    catalog <- shiny::reactive({
      d <- differential_meta_catalog(dirs(), input$measure %||% "ribo")
      differential_meta_annotate(d, metadata())
    })
    example <- shiny::reactive(!nzchar(trimws(input$search %||% "")))
    matches <- shiny::reactive({
      if (example()) catalog()[!is.na(drug)] else differential_meta_search(catalog(), input$search)
    })
    # Keep ticked contrasts visible across successive searches, e.g. torin then rapamycin.
    shown <- shiny::reactive({
      ids <- union(shiny::isolate(input$pick), utils::head(matches()$uid, 150L))
      catalog()[uid %in% ids]
    })
    output$matches <- shiny::renderUI({
      m <- shown()
      if (!nrow(catalog())) return(shiny::tags$small("No stored contrasts for this collection and measure."))
      lab <- paste0(m$species, " · ", differential_meta_labels(m), " · ", m$cell,
                    " [n = ", ifelse(m$flip, m$n_ref, m$n_cmp), "/", ifelse(m$flip, m$n_cmp, m$n_ref), "]")
      shiny::tagList(
        shiny::tags$small(if (example() && nrow(matches())) "mTOR inhibition example, oriented as treated vs control. "
          else if (example()) "Enter one or more words to find contrasts. "
          else sprintf("%d matches. ", nrow(matches())),
          if (nrow(matches()) > 150L) "First 150 shown. Refine the search. ",
          "Ticked contrasts stay selected across searches."),
        if (nrow(m)) shiny::checkboxGroupInput(session$ns("pick"), NULL, choices = stats::setNames(m$uid, lab),
          selected = intersect(shiny::isolate(input$pick), m$uid), width = "100%"))
    })
    shiny::observeEvent(input$all, {
      ids <- union(input$pick, utils::head(matches()$uid, 150L))
      shiny::updateCheckboxGroupInput(session, "pick", selected = ids)
    })
    shiny::observeEvent(input$none, shiny::updateCheckboxGroupInput(session, "pick", selected = character()))
    shiny::observe({
      m <- catalog()[uid %in% input$pick]
      shiny::updateSelectizeInput(session, "flip", choices = stats::setNames(m$uid, differential_meta_labels(m)),
                                  selected = intersect(shiny::isolate(input$flip), m$uid))
    })
    # Freeze all labels and exports together with the rows on Update plot.
    request <- shiny::eventReactive(input$run, {
      set <- input$gene_set
      single <- identical(set, "gene")
      custom <- if (single) toupper(trimws(input$gene %||% "")) else input$gene_list %||% ""
      name <- switch(set, gene = custom, custom = "Pasted list", set)
      list(set = set, name = name, custom = custom, single = single, measure = input$measure,
           interval = if (single) "gene" else input$interval %||% "iqr")
    })
    contrasts <- shiny::eventReactive(input$run, {
      m <- data.table::copy(catalog()[uid %in% input$pick])
      # A manually reversed preset must show both arms instead of the drug shorthand.
      m[uid %in% input$flip, `:=`(flip = !flip, drug = NA_character_)]
      if (nrow(m)) m[, stored := differential_meta_stored(.BY), by = list(collection_dir, study)]
      m
    })
    long <- shiny::reactive({
      shiny::validate(shiny::need(nrow(contrasts()) > 0L, "Tick one or more contrasts."),
                      shiny::need(nrow(contrasts()) <= 150L, "Tick at most 150 contrasts (each one is a stored block read)."))
      differential_meta_read(contrasts())
    })
    member <- function(x) differential_meta_in_set(x, request()$set, request()$custom)
    forest <- shiny::reactive({
      l <- long()
      differential_meta_forest_table(contrasts(), differential_meta_forest(l, member(l$gene), request()$single))
    })
    genes <- shiny::reactive({
      g <- differential_meta_genes(long())
      g[, in_set := member(gene)]
      g[]
    })
    output$status <- shiny::renderUI({
      if (!shiny::isTruthy(input$run)) return(shiny::tags$p(class = "rc-note", "Tick contrasts and press 'Update plot'."))
      t <- forest()
      miss <- attr(long(), "missing")
      shiny::tags$p(class = "rc-note",
        paste0("Last update for ", request()$name, "."), " Grey bars show the other genes' IQR. Counts are [n = comparison/reference]. ",
        switch(request()$interval,
          gene = "Approximate 95% CI from the stored log2 FC and SE. Points without a valid SE have no interval. ",
          ci = "Sign-test 95% CI across genes assumes independent genes and requires at least six. Gene correlations can make the interval too narrow. ",
          iqr = "Points show gene set medians and bars show the middle 50% of genes. "),
        if (anyDuplicated(paste(t$species, t$study))) "Contrasts from one study may share libraries. ",
        if (any(t$stored != "current")) shiny::tags$b(sprintf("%d stored contrasts are stale or unverified. See hover or CSV for details. ",
                                                               sum(t$stored != "current"))),
        if (any(!t$tested)) "Some contrasts have effect sizes only. ",
        if (any(nzchar(t$background) & !is.na(t$background))) "Open circles mark LARP1-deficient cells. ",
        if (data.table::uniqueN(t$species) > 1L) "Species are matched by upper-case gene symbol. ",
        if (any(t$n_set == 0L)) sprintf("%d contrasts lack a matching gene. ", sum(t$n_set == 0L)),
        if (length(miss)) shiny::tags$b(sprintf("%d stored blocks unavailable or inconsistent with the catalog.", length(miss))))
    })
    output$forest <- rc_render_plotly({
      t <- forest()
      shiny::validate(shiny::need(nrow(t) > 0L, "No stored result for the ticked contrasts."),
                      shiny::need(any(t$n_set > 0L), "No matching gene in the selected contrasts."))
      label <- c(ribo = "Ribo (CDS footprints)", rna = "RNA", te = "TE (Ribo / RNA)")[[request()$measure]]
      differential_meta_plot_forest(t, request()$name, label, interval = request()$interval, compact = isTRUE(is_cellphone))
    })
    output$gene_plot <- rc_render_plotly({
      g <- genes()
      shiny::validate(shiny::need(nrow(g) > 0L, "No genes."))
      differential_meta_plot_genes(g, g$in_set, request()$name, is_cellphone = is_cellphone)
    })
    output$gene_table <- rc_render_table({
      rc_table(genes()[order(-in_set, mean_lfc)], filter = "top", page_length = 15L)
    })
    download <- function(what, rows) shiny::downloadHandler(
      filename = function() paste0("ribocrypt_across_studies_", what, "_", format(Sys.Date(), "%Y%m%d"), ".csv"),
      content = function(file) {
        shiny::req(input$run)
        data.table::fwrite(cbind(rows(), gene_set = request()$name, measure = request()$measure), file)
      })
    output$csv_contrasts <- download("contrasts", forest)
    output$csv_genes <- download("genes", genes)
    list(contrasts = contrasts, forest = forest, genes = genes, catalog = catalog, matches = matches)
  })
}
