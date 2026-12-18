# Differential expression, part 4: plots (plotly).
#
# Views: volcano and MA of one measure; 2D scatter of two measures (RNA vs Ribo with the
# regulation classes, or any two measures / contrasts); 3D scatter of three measures (WebGL, with
# a 2D colour-coded fallback for phones); sanity plots (PCA, sample correlation, dispersion,
# library sizes).
#
# Interaction ideas taken from Kornel Labun's DESeq browser (kornel_workspace/experimental/
# selected_skills/skills/deseq-translation-browser/, references/browser.md and
# Warsaw/browser_copied/10_deseq_browser.R): RNA-versus-Ribo scatter with equality and zero guides,
# hover with raw and shrunken estimates and the testing status, click a gene for a permanent
# label, "Top N" labels by a directional rule, gene groups drawn above the cloud.
# ORFik::DTEG.plot / te_rna.plot (Dif_expression_plots.R) and RiboCrypt::DEG_plot are the earlier
# versions of the 2D view.
# Colours: three categorical hues that stay distinguishable under colour-vision deficiency
# (blue, orange, aqua) plus marker shape for the remaining classes; greys for "no change".

#' Style of the regulation classes (colour, marker symbol valid in 2D and 3D)
#' @keywords internal
differential_class_style <- function() {
  data.table::data.table(
    class = differential_regulation_levels(),
    color = c("#2a78d6", "#2a78d6", "#eb6834", "#1baf7a", "#1baf7a", "#5d5c58", "#5d5c58", "#c4c3bd", "#e1e0db"),
    symbol = c("circle", "diamond", "circle", "circle", "circle-open", "square", "x", "circle", "circle"),
    size = c(7, 7, 7, 7, 6, 6, 6, 4, 4), opacity = c(.85, .85, .85, .85, .85, .8, .8, .4, .3),
    hint = c("TE and Ribo change, RNA does not", "RNA changes and TE amplifies it", "RNA changes and TE opposes it",
             "RNA and Ribo change together, TE unchanged", "only RNA is significant", "only Ribo is significant",
             "only TE is significant", "", "filtered or no replicates"))
}

#' Style of significance groups (single measure and generic two-measure views)
#' @keywords internal
differential_sig_style <- function() {
  data.table::data.table(
    class = c("Up", "Down", "Both", "X only", "Y only", "Not significant", "Effect size only"),
    color = c("#e34948", "#2a78d6", "#2a78d6", "#eb6834", "#1baf7a", "#c4c3bd", "#8f8e88"),
    symbol = c("circle", "circle", "circle", "circle", "circle", "circle", "circle"),
    size = c(7, 7, 7, 7, 7, 4, 5), opacity = c(.85, .85, .85, .85, .85, .4, .55), hint = "")
}

differential_font <- function() list(family = "Inter, 'Helvetica Neue', Arial, sans-serif", size = 12, color = "#3b3a37")
differential_grid <- function() "#ecebe7"

#' Wide table of a contrast: one row per gene, columns per measure
#' @param results data.table, long results of one or more measures (one contrast each)
#' @param use_shrunk logical, use the shrunken log2 fold change where one exists
#' @return data.table(id, gene, class, v_<m> (plotted value), lfc_<m>, se_<m>, shrunk_<m>, padj_<m>,
#'  pvalue_<m>, mean_<m>)
#' @keywords internal
differential_wide <- function(results, use_shrunk = TRUE) {
  if (!nrow(results)) return(NULL)
  w <- data.table::dcast(results, id + gene ~ measure, value.var = c("lfc", "se", "shrunk", "padj", "pvalue", "mean"))
  for (m in unique(results$measure)) {
    lfc <- w[[paste0("lfc_", m)]]; sh <- w[[paste0("shrunk_", m)]]
    # one estimator per axis: never a per-gene mix of shrunken and unshrunken values
    data.table::set(w, j = paste0("v_", m), value = if (use_shrunk && any(is.finite(sh))) sh else lfc)
  }
  cls <- results[!is.na(class), .(id, class)]
  w[, class := cls$class[match(id, cls$id)]]
  w[]
}

#' Was the shrunken estimate used for a measure?
#' @keywords internal
differential_uses_shrunk <- function(w, m, use_shrunk = TRUE) {
  col <- paste0("shrunk_", m)
  use_shrunk && col %in% names(w) && any(is.finite(w[[col]]))
}

#' Axis title of a measure
#' @keywords internal
differential_axis_title <- function(m, shrunk = FALSE, tag = NULL) {
  paste0(differential_measure_labels()[[m]], " log2 fold change", if (shrunk) " (shrunken)" else "",
         if (!is.null(tag) && nzchar(tag)) paste0("<br><span style='font-size:10px;color:#8f8e88'>", tag, "</span>"))
}

differential_fmt <- function(x, digits = 2) ifelse(is.finite(x), formatC(x, format = "f", digits = digits, flag = "+"), "n/a")
differential_fmt_p <- function(p) ifelse(is.finite(p), formatC(p, format = "g", digits = 2), "not tested")

#' Hover text of the genes
#' @param w wide table
#' @param measures character, measures shown
#' @keywords internal
differential_hover <- function(w, measures) {
  lab <- differential_measure_labels(short = TRUE)
  txt <- paste0("<b>", w$gene, "</b>  <span style='color:#8f8e88'>", w$id, "</span>")
  for (m in measures) {
    lfc <- w[[paste0("lfc_", m)]]; se <- w[[paste0("se_", m)]]; sh <- w[[paste0("shrunk_", m)]]
    txt <- paste0(txt, "<br>", lab[[m]], ": ", differential_fmt(lfc),
                  ifelse(is.finite(se), paste0(" ± ", formatC(se, format = "f", digits = 2)), ""),
                  ifelse(is.finite(sh), paste0(" (shrunken ", differential_fmt(sh), ")"), ""),
                  ", FDR ", differential_fmt_p(w[[paste0("padj_", m)]]))
  }
  if ("class" %in% names(w) && any(!is.na(w$class))) txt <- paste0(txt, ifelse(is.na(w$class), "", paste0("<br>", w$class)))
  txt
}

#' Genes to label: the strongest in each direction
#' @param w wide table
#' @param score numeric, ranking value (larger = stronger)
#' @param direction numeric, sign splits the ranking
#' @param n integer, total number of labels
#' @keywords internal
differential_top_genes <- function(w, score, direction, n = 15L) {
  if (n <= 0L) return(character())
  ok <- is.finite(score) & is.finite(direction)
  up <- utils::head(w$id[ok & direction > 0][order(-score[ok & direction > 0])], ceiling(n / 2))
  down <- utils::head(w$id[ok & direction < 0][order(-score[ok & direction < 0])], floor(n / 2))
  c(up, down)
}

#' Hover of the genes as one plotly hovertemplate + per-gene fields
#'
#' Shows the same text as differential_hover(), but the constant HTML (tags, measure names, "FDR") is sent
#' once per trace in the template instead of once per gene: the plot message is about a third smaller
#' (speed 2026-12-18). customdata column 0 is the transcript id (read by the click handler), 1 the gene,
#' then per measure the formatted estimate and FDR, then the class line.
#' @param w wide table (rows = drawn genes)
#' @param measures character, measures shown
#' @return list(template = character(1), custom = character matrix, one row per gene)
#' @keywords internal
differential_hover_data <- function(w, measures) {
  lab <- differential_measure_labels(short = TRUE)
  chr <- function(x) { x <- as.character(x); x[is.na(x)] <- "NA"; x }  # paste0() writes NA as "NA"
  cols <- list(chr(w$id), chr(w$gene))
  tpl <- "<b>%{customdata[1]}</b>  <span style='color:#8f8e88'>%{customdata[0]}</span>"
  for (m in measures) {
    lfc <- w[[paste0("lfc_", m)]]; se <- w[[paste0("se_", m)]]; sh <- w[[paste0("shrunk_", m)]]
    est <- paste0(differential_fmt(lfc), ifelse(is.finite(se), paste0(" ± ", formatC(se, format = "f", digits = 2)), ""),
                  ifelse(is.finite(sh), paste0(" (shrunken ", differential_fmt(sh), ")"), ""))
    k <- length(cols)
    cols <- c(cols, list(chr(est), chr(differential_fmt_p(w[[paste0("padj_", m)]]))))
    tpl <- paste0(tpl, "<br>", lab[[m]], ": %{customdata[", k, "]}, FDR %{customdata[", k + 1L, "]}")
  }
  if ("class" %in% names(w) && any(!is.na(w$class))) {
    tpl <- paste0(tpl, "%{customdata[", length(cols), "]}")
    cols <- c(cols, list(ifelse(is.na(w$class), "", paste0("<br>", w$class))))
  }
  custom <- matrix(unlist(cols, use.names = FALSE), nrow = nrow(w))
  list(template = paste0(tpl, "<extra></extra>"), custom = custom)
}

#' Put the hover template and fields of differential_hover_data() on the class traces of a plot
#'
#' Builds the plot (plotly_build: the R side would otherwise repeat a template per point) and gives every
#' class trace (hoverinfo "text" without text, customdata = transcript ids) the template and its rows of
#' fields. Rendering builds again; a built plot keeps its traces as they are.
#' @param p plotly object from differential_class_traces(..., hover = differential_hover_data(...))
#' @param hover list from differential_hover_data()
#' @return built plotly object
#' @keywords internal
differential_hover_finish <- function(p, hover) {
  p <- plotly::plotly_build(p)
  ids <- hover$custom[, 1L]
  for (k in seq_along(p$x$data)) {
    tr <- p$x$data[[k]]
    # (plotly_build repeats hoverinfo per point)
    if (!identical(unique(unlist(tr$hoverinfo, use.names = FALSE)), "text") || !is.null(tr$text) || is.null(tr$customdata)) next
    rows <- match(as.character(unlist(tr$customdata, use.names = FALSE)), ids)
    if (anyNA(rows)) next
    tr$hoverinfo <- NULL
    tr$hovertemplate <- hover$template
    tr$customdata <- hover$custom[rows, , drop = FALSE]
    p$x$data[[k]] <- tr
  }
  p
}

# The hover text of differential_hover_data() spelled out per gene (tests: same text as differential_hover())
differential_hover_expand <- function(h) {
  out <- rep(h$template, nrow(h$custom))
  for (k in rev(seq_len(ncol(h$custom)) - 1L)) out <- mapply(function(s, v) gsub(paste0("%{customdata[", k, "]}"), v, s, fixed = TRUE),
                                                           out, h$custom[, k + 1L], USE.NAMES = FALSE)
  sub("<extra></extra>", "", out, fixed = TRUE)
}

# One marker trace per class, drawn in the order of `style` reversed (background first).
# `n` (named by class) gives the legend counts when the drawn points are a thinned subset (phones).
# `hover`: per-gene text (hoverinfo "text", customdata = id) or differential_hover_data() of the rows of `w`
# (hovertemplate, customdata = its fields with the id first).
differential_class_traces <- function(p, w, x, y, z = NULL, style, hover, type, classes = w$class, scale = 1, n = NULL) {
  for (cl in rev(style$class)) {
    i <- which(classes == cl)
    if (!length(i)) next
    st <- style[class == cl]
    shown <- if (is.null(n) || is.na(n[cl])) length(i) else n[[cl]]
    # hover data: the template and fields are put on the built traces by differential_hover_finish()
    tip <- if (is.list(hover)) list(customdata = w$id[i], hoverinfo = "text") else list(text = hover[i], hoverinfo = "text", customdata = w$id[i])
    args <- c(list(p, x = x[i], y = y[i], type = type, mode = "markers", name = sprintf("%s (%s)", cl, format(shown, big.mark = ","))),
              tip, list(legendgroup = cl,
                 marker = list(color = st$color, symbol = st$symbol, size = st$size * scale, opacity = st$opacity,
                               line = list(width = if (grepl("open", st$symbol)) 1.2 else 0, color = st$color))))
    if (!is.null(z)) args$z <- z[i]
    p <- do.call(plotly::add_trace, args)
  }
  p
}

# Highlighted genes: ring + label; `errors` adds +-1 SE bars (2D).
differential_highlight <- function(p, w, x, y, ids, set_ids = NULL, set_name = NULL, type = "scatter", ex = NULL, ey = NULL) {
  if (length(set_ids)) {
    i <- which(w$id %in% set_ids & is.finite(x) & is.finite(y))
    if (length(i)) p <- plotly::add_trace(p, x = x[i], y = y[i], type = type, mode = "markers",
      name = sprintf("%s (%d)", set_name, length(i)), text = w$gene[i], hoverinfo = "skip", customdata = w$id[i],
      marker = list(color = "rgba(0,0,0,0)", size = 9, symbol = "circle", line = list(width = 1.6, color = "#0b0b0b")))
  }
  i <- which(w$id %in% ids & is.finite(x) & is.finite(y))
  if (!length(i)) return(p)
  args <- list(p, x = x[i], y = y[i], type = "scatter", mode = "markers+text", name = "Labelled", showlegend = FALSE,
               text = w$gene[i], textposition = "top center", textfont = list(size = 11, color = "#0b0b0b"),
               hoverinfo = "skip", customdata = w$id[i], cliponaxis = FALSE,
               marker = list(color = "rgba(0,0,0,0)", size = 10, line = list(width = 1.4, color = "#0b0b0b")))
  if (!is.null(ex)) args$error_x <- list(type = "data", array = ifelse(is.finite(ex[i]), ex[i], 0), thickness = 1, width = 0, color = "#52514e")
  if (!is.null(ey)) args$error_y <- list(type = "data", array = ifelse(is.finite(ey[i]), ey[i], 0), thickness = 1, width = 0, color = "#52514e")
  do.call(plotly::add_trace, args)
}

differential_layout <- function(p, title, subtitle, xaxis, yaxis, shapes = NULL, annotations = NULL, is_cellphone = FALSE,
                                filename = "RC_differential") {
  axis <- function(a) utils::modifyList(list(gridcolor = differential_grid(), zerolinecolor = "#b5b4ae", zerolinewidth = 1,
                                             linecolor = "#b5b4ae", ticks = "outside", tickcolor = "#b5b4ae",
                                             title = list(font = list(size = 13))), a)
  if (is_cellphone) {  # narrow screens: wrapped title and subtitle
    title <- paste(strwrap(title, 36), collapse = "<br>")
    subtitle <- paste(strwrap(subtitle, 46), collapse = "<br>")
  }
  p <- plotly::layout(
    p, font = differential_font(), plot_bgcolor = "#ffffff", paper_bgcolor = "#ffffff",
    title = list(text = paste0("<b>", title, "</b><br><span style='font-size:12px;color:#52514e'>", subtitle, "</span>"),
                 x = 0, xanchor = "left", xref = "paper", font = list(size = if (is_cellphone) 12 else 15), pad = list(l = 2, t = if (is_cellphone) 18 else 8),
                 y = if (is_cellphone) 1 else NULL, yref = if (is_cellphone) "container" else NULL,
                 yanchor = if (is_cellphone) "top" else NULL),
    xaxis = axis(xaxis), yaxis = axis(yaxis), shapes = shapes, annotations = annotations,
    legend = if (is_cellphone) list(orientation = "h", y = -0.22, font = list(size = 10)) else
      list(orientation = "v", x = 1.01, y = 1, bgcolor = "rgba(255,255,255,0.6)", font = list(size = 11), traceorder = "reversed"),
    margin = list(t = if (is_cellphone) 125 else 70, l = 60, r = if (is_cellphone) 10 else 20, b = 55), hoverlabel = list(bgcolor = "#ffffff", bordercolor = "#b5b4ae",
                                                                                       font = list(size = 12, color = "#0b0b0b"), align = "left"),
    dragmode = if (is_cellphone) FALSE else "zoom")
  plotly::config(p, displaylogo = FALSE, displayModeBar = !is_cellphone, modeBarButtonsToRemove = c("lasso2d", "select2d", "autoScale2d"),
                 toImageButtonOptions = list(format = "svg", filename = filename))
}

differential_line <- function(x0, x1, y0, y1, dash = "dot", color = "#8f8e88", width = 1) {
  list(type = "line", x0 = x0, x1 = x1, y0 = y0, y1 = y1, xref = "x", yref = "y", layer = "below",
       line = list(color = color, width = width, dash = dash))
}

# Thin the background class on phones (SVG traces): keep every coloured gene.
differential_thin <- function(w, classes, background, max_points = 2500L) {
  i <- which(classes %in% background)
  if (length(i) <= max_points) return(rep(TRUE, nrow(w)))
  keep <- rep(TRUE, nrow(w))
  keep[i[-round(seq(1, length(i), length.out = max_points))]] <- FALSE
  keep
}

#' Volcano or MA plot of one measure
#'
#' @param w wide table from differential_wide()
#' @param m character, measure
#' @param view "volcano" (log2 fold change vs -log10 p) or "ma" (mean normalised count vs log2 fold change)
#' @param alpha,min_lfc numeric thresholds of the coloured groups (FDR and absolute log2 fold change)
#' @param use_shrunk logical
#' @param label_ids,set_ids character, genes to label / to ring; `set_name` names the ring trace
#' @param title character
#' @param is_cellphone logical (SVG traces, thinned background)
#' @param source character, plotly event source
#' @return plotly object
#' @keywords internal
differential_plot_1d <- function(w, m, view = c("volcano", "ma"), alpha = 0.05, min_lfc = 0, use_shrunk = TRUE,
                                 label_ids = character(), set_ids = NULL, set_name = "Gene set", title = "",
                                 is_cellphone = FALSE, source = "differential", test = "") {
  view <- match.arg(view)
  v <- w[[paste0("v_", m)]]; padj <- w[[paste0("padj_", m)]]; p <- w[[paste0("pvalue_", m)]]; mean <- w[[paste0("mean_", m)]]
  tested <- any(is.finite(p))
  sig <- is.finite(padj) & padj < alpha & abs(v) >= min_lfc
  classes <- if (!tested) rep("Effect size only", nrow(w)) else ifelse(sig & v > 0, "Up", ifelse(sig & v < 0, "Down", "Not significant"))
  shrunk <- differential_uses_shrunk(w, m, use_shrunk)
  as_ma <- view == "volcano" && !tested
  if (as_ma) view <- "ma"
  if (view == "ma" && !any(is.finite(mean))) { x <- rank(v, ties.method = "first"); xt <- list(title = list(text = "Genes ranked by effect")) } else
    if (view == "ma") { x <- mean + 1; xt <- list(title = list(text = "Mean normalised count + 1"), type = "log") }
  if (view == "volcano") {
    y <- -log10(pmax(p, 1e-300)); x <- v
    xt <- list(title = list(text = differential_axis_title(m, shrunk)))
    yt <- list(title = list(text = paste0("-log10 p-value", if (nzchar(test)) paste0(" (", test, ")"))), rangemode = "tozero")
  } else { y <- v; yt <- list(title = list(text = differential_axis_title(m, shrunk))) }
  ok <- is.finite(x) & is.finite(y)
  n_class <- table(classes[ok])
  if (is_cellphone) ok <- ok & differential_thin(w, classes, c("Not significant", "Effect size only"))
  type <- if (is_cellphone) "scatter" else "scattergl"
  pl <- plotly::plot_ly(source = source)
  hover <- differential_hover_data(w[ok], m)
  pl <- differential_class_traces(pl, w[ok], x[ok], y[ok], style = differential_sig_style(), hover = hover, type = type, classes = classes[ok], n = n_class)
  pl <- differential_highlight(pl, w[ok], x[ok], y[ok], label_ids, set_ids, set_name, type)
  shapes <- list()
  if (view == "volcano") {
    xr <- range(x[ok]); yr <- c(0, max(y[ok]))
    if (min_lfc > 0) shapes <- list(differential_line(-min_lfc, -min_lfc, 0, yr[2]), differential_line(min_lfc, min_lfc, 0, yr[2]))
    cut <- suppressWarnings(max(p[is.finite(padj) & padj < alpha]))
    if (is.finite(cut)) shapes <- c(shapes, list(differential_line(xr[1], xr[2], -log10(cut), -log10(cut))))
  } else if (min_lfc > 0) {
    xr <- range(x[ok])
    shapes <- list(differential_line(xr[1], xr[2], min_lfc, min_lfc), differential_line(xr[1], xr[2], -min_lfc, -min_lfc))
  }
  sub <- if (!tested) paste0(if (as_ma) "Volcano needs p-values, shown as MA. " else "",
                             "No replicates in an arm: effect sizes only, no p-values, no significance") else
    sprintf("%s up, %s down at FDR %s%s (BH, of %s tested genes)", format(sum(classes == "Up"), big.mark = ","),
            format(sum(classes == "Down"), big.mark = ","), format(alpha),
            if (min_lfc > 0) sprintf(" and |log2 FC| ≥ %s", format(min_lfc)) else "", format(sum(is.finite(padj)), big.mark = ","))
  differential_hover_finish(differential_layout(pl, title, sub, xt, yt, shapes, is_cellphone = is_cellphone, filename = paste0("RC_differential_", view, "_", m)), hover)
}

#' Two-measure scatter of log2 fold changes
#'
#' RNA (x) against Ribo (y) of one contrast with a tested TE is coloured by regulation class and
#' gets the guides x = 0, y = 0 and y = x (TE unchanged). Any other pair is coloured by which of
#' the two measures is significant. Labelled genes carry +-1 standard error bars.
#' @inheritParams differential_plot_1d
#' @param mx,my character, measures of the axes (suffix columns of `w`)
#' @param tags character(2), text under the axis titles (contrast when the axes differ in contrast)
#' @param classes logical, colour by regulation class when available
#' @return plotly object
#' @keywords internal
differential_plot_2d <- function(w, mx, my, alpha = 0.05, use_shrunk = TRUE, label_ids = character(), set_ids = NULL,
                                 set_name = "Gene set", title = "", tags = c("", ""), classes = TRUE, is_cellphone = FALSE,
                                 source = "differential") {
  x <- w[[paste0("v_", mx)]]; y <- w[[paste0("v_", my)]]
  px <- w[[paste0("padj_", mx)]]; py <- w[[paste0("padj_", my)]]
  ok <- is.finite(x) & is.finite(y)
  by_class <- classes && "class" %in% names(w) && any(!is.na(w$class))
  if (by_class) {
    cl <- ifelse(is.na(w$class), "Not tested", w$class); style <- differential_class_style()
  } else {
    sx <- is.finite(px) & px < alpha; sy <- is.finite(py) & py < alpha
    tested <- any(is.finite(px)) || any(is.finite(py))
    cl <- if (!tested) rep("Effect size only", nrow(w)) else ifelse(sx & sy, "Both", ifelse(sx, "X only", ifelse(sy, "Y only", "Not significant")))
    style <- differential_sig_style()
    lab <- differential_measure_labels(short = TRUE)
    style[class == "X only", class := paste(lab[[sub("\\..*", "", mx)]], "only")]
    style[class == "Y only", class := paste(lab[[sub("\\..*", "", my)]], "only")]
    cl[cl == "X only"] <- paste(lab[[sub("\\..*", "", mx)]], "only"); cl[cl == "Y only"] <- paste(lab[[sub("\\..*", "", my)]], "only")
    if (style$class[4] == style$class[5]) { style$class[4:5] <- c("X only", "Y only"); cl <- sub(".* only$", "X only", cl); cl[sy & !sx] <- "Y only" }
  }
  n_class <- table(cl[ok]); n_all <- sum(ok); r <- suppressWarnings(stats::cor(x[ok], y[ok]))
  if (is_cellphone) ok <- ok & differential_thin(w, cl, c("No change", "Not significant", "Not tested", "Effect size only"))
  hover <- differential_hover_data(w[ok], unique(c(mx, my, if (by_class) "te")[c(mx, my, if (by_class) "te") %in% sub("^v_", "", grep("^v_", names(w), value = TRUE))]))
  type <- if (is_cellphone) "scatter" else "scattergl"
  pl <- plotly::plot_ly(source = source)
  pl <- differential_class_traces(pl, w[ok], x[ok], y[ok], style = style, hover = hover, type = type, classes = cl[ok], n = n_class)
  pl <- differential_highlight(pl, w[ok], x[ok], y[ok], label_ids, set_ids, set_name, type,
                               ex = w[[paste0("se_", mx)]][ok], ey = w[[paste0("se_", my)]][ok])
  # range: the bulk of the cloud, widened to hold every coloured gene (up to |log2 FC| 12)
  coloured <- ok & !cl %in% c("No change", "Not significant", "Not tested", "Effect size only")
  lim <- max(abs(stats::quantile(c(x[ok], y[ok]), c(0.0005, 0.9995), names = FALSE)), 1,
             min(max(abs(c(x[coloured], y[coloured])), 0), 12)) * 1.08
  shapes <- list(differential_line(-lim, lim, 0, 0, "solid", "#b5b4ae"), differential_line(0, 0, -lim, lim, "solid", "#b5b4ae"),
                 differential_line(-lim, lim, -lim, lim, "dash"))
  same_scale <- list(range = c(-lim, lim), zeroline = FALSE)
  ann <- list(list(x = lim * 0.8, y = lim * 0.8, text = if (by_class) "TE unchanged" else "y = x", showarrow = FALSE, textangle = -45,
                   font = list(size = 10, color = "#8f8e88"), xanchor = "right", yanchor = "bottom", xshift = -6, yshift = 6))
  sub <- sprintf("%s genes; Pearson r = %.2f%s", format(n_all, big.mark = ","), r,
                 if (by_class) sprintf("; classes at FDR %s (RNA, Ribo and TE tests)", format(alpha)) else sprintf("; colour: FDR < %s", format(alpha)))
  differential_hover_finish(differential_layout(pl, title, sub,
                      c(list(title = list(text = differential_axis_title(sub("\\..*", "", mx), differential_uses_shrunk(w, mx, use_shrunk), tags[1]))), same_scale),
                      c(list(title = list(text = differential_axis_title(sub("\\..*", "", my), differential_uses_shrunk(w, my, use_shrunk), tags[2]))), same_scale),
                      shapes, ann, is_cellphone, paste0("RC_differential_", mx, "_vs_", my)), hover)
}

#' Three-measure scatter of log2 fold changes (WebGL); phones get the 2D view coloured by z
#' @inheritParams differential_plot_2d
#' @param mz character, third measure
#' @return plotly object
#' @keywords internal
differential_plot_3d <- function(w, mx, my, mz, alpha = 0.05, use_shrunk = TRUE, label_ids = character(), title = "",
                                 is_cellphone = FALSE, source = "differential") {
  x <- w[[paste0("v_", mx)]]; y <- w[[paste0("v_", my)]]; z <- w[[paste0("v_", mz)]]
  ok <- is.finite(x) & is.finite(y) & is.finite(z)
  lab <- differential_measure_labels(short = TRUE)
  lim <- max(abs(stats::quantile(c(x[ok], y[ok], z[ok]), c(0.0005, 0.9995), names = FALSE)), 1) * 1.05
  if (is_cellphone) {
    # 2D fallback: z as a diverging colour (blue - grey - red), strongest |z| on top
    o <- which(ok); o <- o[order(abs(z[o]))]
    if (length(o) > 3000L) o <- utils::tail(o, 3000L)
    zl <- max(stats::quantile(abs(z[o]), 0.99, names = FALSE), 0.5)
    pl <- plotly::plot_ly(source = source)
    pl <- plotly::add_trace(pl, x = x[o], y = y[o], type = "scatter", mode = "markers", text = differential_hover(w[o], unique(c(mx, my, mz))), hoverinfo = "text",
                            customdata = w$id[o], showlegend = FALSE,
                            marker = list(color = z[o], cmin = -zl, cmax = zl, size = 6, opacity = 0.85,
                                          colorscale = list(c(0, "#2a78d6"), c(0.5, "#e6e5e0"), c(1, "#e34948")),
                                          colorbar = list(title = list(text = paste(lab[[mz]], "log2 FC"), side = "right"), thickness = 10, len = 0.6)))
    return(differential_layout(pl, title, sprintf("Phone view: %s as colour (strongest %s genes); open on a desktop for the 3D view",
                                                 lab[[mz]], format(length(o), big.mark = ",")),
                               list(title = list(text = differential_axis_title(mx, differential_uses_shrunk(w, mx, use_shrunk))), range = c(-lim, lim)),
                               list(title = list(text = differential_axis_title(my, differential_uses_shrunk(w, my, use_shrunk))), range = c(-lim, lim)),
                               list(differential_line(-lim, lim, -lim, lim, "dash")), is_cellphone = TRUE))
  }
  by_class <- "class" %in% names(w) && any(!is.na(w$class))
  if (by_class) { cl <- ifelse(is.na(w$class), "Not tested", w$class); style <- differential_class_style() } else {
    n_sig <- rowSums(cbind(w[[paste0("padj_", mx)]], w[[paste0("padj_", my)]], w[[paste0("padj_", mz)]]) < alpha, na.rm = TRUE)
    cl <- c("Not significant", "One measure", "Two measures", "Three measures")[n_sig + 1L]
    style <- data.table::data.table(class = c("Three measures", "Two measures", "One measure", "Not significant"),
                                    color = c("#2a78d6", "#eb6834", "#1baf7a", "#c4c3bd"), symbol = "circle",
                                    size = c(7, 7, 7, 4), opacity = c(.9, .85, .8, .35), hint = "")
  }
  pl <- plotly::plot_ly(source = source)
  hover <- differential_hover_data(w[ok], unique(c(mx, my, mz)))
  pl <- differential_class_traces(pl, w[ok], x[ok], y[ok], z[ok], style = style, hover = hover, type = "scatter3d", classes = cl[ok], scale = 0.5)
  i <- which(w$id %in% label_ids & ok)
  if (length(i)) pl <- plotly::add_trace(pl, x = x[i], y = y[i], z = z[i], type = "scatter3d", mode = "markers+text", text = w$gene[i],
                                         textfont = list(size = 11, color = "#0b0b0b"), hoverinfo = "skip", showlegend = FALSE,
                                         marker = list(color = "#0b0b0b", size = 4, symbol = "circle-open"))
  ax <- function(m) list(title = list(text = paste(lab[[m]], "log2 FC", if (differential_uses_shrunk(w, m, use_shrunk)) "(shrunken)" else ""),
                                      font = list(size = 12)), range = c(-lim, lim), gridcolor = "#dddcd6",
                         zerolinecolor = "#8f8e88", zerolinewidth = 2, backgroundcolor = "#fafaf8", showbackground = TRUE)
  pl <- plotly::layout(pl, font = differential_font(), paper_bgcolor = "#ffffff",
    title = list(text = paste0("<b>", title, "</b><br><span style='font-size:12px;color:#52514e'>",
                               format(sum(ok), big.mark = ","), " genes with all three measures; drag to rotate, scroll to zoom</span>"),
                 x = 0, xanchor = "left", xref = "paper", font = list(size = 15)),
    scene = list(xaxis = ax(mx), yaxis = ax(my), zaxis = ax(mz), aspectmode = "cube",
                 camera = list(eye = list(x = 1.55, y = -1.55, z = 0.9))),
    legend = list(x = 1.0, y = 0.95, font = list(size = 11), itemsizing = "constant", traceorder = "reversed"), margin = list(t = 60, l = 0, r = 0, b = 0))
  differential_hover_finish(plotly::config(pl, displaylogo = FALSE, toImageButtonOptions = list(format = "png", filename = "RC_differential_3d", scale = 2)), hover)
}

# Sanity plots ---------------------------------------------------------------------------------------

differential_categorical <- function() c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")

#' PCA of the libraries, one panel per modality, colour by design cell
#' @param samples data.frame of the qc product
#' @param pca_var named list, percent variance of PC1 / PC2 per modality
#' @keywords internal
differential_plot_pca <- function(samples, pca_var = NULL) {
  s <- data.table::as.data.table(samples)[is.finite(PC1) & is.finite(PC2)]
  if (!nrow(s)) return(NULL)
  cells <- s[, .N, by = cell][order(-N), cell]
  pal <- differential_categorical()
  s[, colour_group := ifelse(cell %in% utils::head(cells, length(pal)), cell, sprintf("other (%d cells)", max(0L, length(cells) - length(pal))))]
  groups <- c(utils::head(cells, length(pal)), if (length(cells) > length(pal)) unique(s$colour_group[!s$cell %in% utils::head(cells, length(pal))]))
  cols <- stats::setNames(c(pal, "#8f8e88")[seq_along(groups)], groups)
  mods <- intersect(names(differential_modalities()), unique(s$modality))
  plots <- lapply(seq_along(mods), function(k) {
    m <- mods[k]; d <- s[modality == m]
    pl <- plotly::plot_ly()
    for (g in groups) {
      i <- d$colour_group == g
      if (!any(i)) next
      pl <- plotly::add_trace(pl, x = d$PC1[i], y = d$PC2[i], type = "scatter", mode = "markers", name = g, legendgroup = g,
                              showlegend = !g %in% unlist(lapply(mods[seq_len(k - 1L)], function(mm) s[modality == mm, colour_group])),
                              text = paste0(d$Run[i], "<br>", d$cell[i], "<br>size factor ", signif(d$size_factor[i], 3)),
                              hoverinfo = "text", marker = list(color = cols[[g]], size = 9, line = list(color = "#ffffff", width = 1.5),
                                                                symbol = ifelse(d$in_model[i], "circle", "circle-open")))
    }
    v <- pca_var[[m]]
    plotly::layout(pl, xaxis = list(title = sprintf("%s PC1%s", differential_modalities()[[m]], if (length(v) && is.finite(v[1])) sprintf(" (%.0f%%)", v[1]) else ""),
                                    gridcolor = differential_grid(), zerolinecolor = "#dddcd6"),
                   yaxis = list(title = sprintf("PC2%s", if (length(v) && is.finite(v[2])) sprintf(" (%.0f%%)", v[2]) else ""),
                                gridcolor = differential_grid(), zerolinecolor = "#dddcd6"))
  })
  p <- plotly::subplot(plots, nrows = 1, titleX = TRUE, titleY = TRUE, margin = 0.06)
  p <- plotly::layout(p, font = differential_font(), plot_bgcolor = "#ffffff", legend = list(orientation = "h", y = -0.25, font = list(size = 10)),
                      margin = list(t = 20))
  plotly::config(p, displaylogo = FALSE)
}

#' Sample correlation heatmap of one modality (Spearman, log2 normalised counts)
#' @param cor matrix
#' @param samples data.frame of the qc product
#' @keywords internal
differential_plot_cor <- function(cor, samples) {
  if (is.null(cor)) return(NULL)
  s <- data.table::as.data.table(samples)
  o <- stats::hclust(stats::as.dist(1 - cor))$order
  cor <- cor[o, o]
  lab <- paste0(rownames(cor), " | ", s$cell[match(rownames(cor), s$Run)])
  p <- plotly::plot_ly(x = rownames(cor), y = rownames(cor), z = cor, type = "heatmap", zmax = 1, zmin = min(cor),
                       colorscale = list(c(0, "#f3f7fd"), c(0.5, "#86b6ef"), c(1, "#0d366b")),
                       text = matrix(paste0(rep(lab, each = nrow(cor)), "<br>", rep(lab, nrow(cor)), "<br>Spearman ", round(cor, 3)), nrow(cor), byrow = TRUE),
                       hoverinfo = "text", colorbar = list(title = "Spearman", thickness = 10, len = 0.7))
  p <- plotly::layout(p, font = differential_font(), xaxis = list(showticklabels = nrow(cor) <= 30, tickfont = list(size = 9)),
                      yaxis = list(showticklabels = nrow(cor) <= 30, tickfont = list(size = 9), autorange = "reversed"), margin = list(t = 10))
  plotly::config(p, displaylogo = FALSE)
}

#' Dispersion panel of a model, for the quantity the backend estimates
#'
#' `disp$kind` (differential_dispersion_summary()): "nb" = negative binomial dispersion (DESeq2:
#' gene-wise estimate, fitted trend, final value); "ql" = quasi-likelihood dispersion (edgeR:
#' gene-wise residual deviance / df, prior trend, squeezed value used by the F test; reference
#' line at 1 = the NB model fits). Products built before `kind` existed are "nb".
#' @param disp data.table from differential_dispersion_summary()
#' @param name character, appended to the y axis title
#' @keywords internal
differential_plot_dispersion <- function(disp, name = "") {
  if (is.null(disp) || !NROW(disp)) return(NULL)
  disp <- data.table::as.data.table(disp)
  ql <- identical(disp$kind[1], "ql")
  what <- if (ql) "QL dispersion" else "dispersion"
  p <- plotly::plot_ly(disp, x = ~mean)
  p <- plotly::add_ribbons(p, ymin = ~gene_q10, ymax = ~gene_q90, name = "gene-wise, 10-90%", line = list(width = 0),
                           fillcolor = "rgba(42,120,214,0.18)", hoverinfo = "skip")
  p <- plotly::add_trace(p, y = ~gene_median, type = "scatter", mode = "markers", name = "gene-wise median",
                         marker = list(color = "#2a78d6", size = 7), hovertemplate = paste0("mean %{x:.3g}<br>", what, " %{y:.3g}<extra></extra>"))
  p <- plotly::add_trace(p, y = ~trend, type = "scatter", mode = "lines", name = if (ql) "prior (trend)" else "fitted trend",
                         line = list(color = "#eb6834", width = 2), hovertemplate = "mean %{x:.3g}<br>trend %{y:.3g}<extra></extra>")
  if (any(is.finite(disp$final_median))) {
    p <- plotly::add_trace(p, y = ~final_median, type = "scatter", mode = "lines", name = if (ql) "used by the test (squeezed), median" else "final (shrunken), median",
                           line = list(color = "#1baf7a", width = 2, dash = "dot"), hovertemplate = "mean %{x:.3g}<br>used %{y:.3g}<extra></extra>")
  }
  shapes <- if (ql) list(list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = 1, y1 = 1, line = list(color = "#8f8e88", width = 1, dash = "dash")))
  p <- plotly::layout(p, font = differential_font(), plot_bgcolor = "#ffffff", shapes = shapes,
                      xaxis = list(type = "log", title = "Mean normalised count", gridcolor = differential_grid()),
                      yaxis = list(type = "log", title = trimws(paste(if (ql) "QL dispersion (deviance / df)" else "NB dispersion", name)),
                                   gridcolor = differential_grid()),
                      legend = list(orientation = "h", y = -0.3, font = list(size = 10)), margin = list(t = 10))
  plotly::config(p, displaylogo = FALSE)
}

#' Library sizes used by the models (reads counted in the region), bars per library
#' @param samples data.frame of the qc product
#' @keywords internal
differential_plot_libsizes <- function(samples) {
  s <- data.table::as.data.table(samples)
  if (!nrow(s)) return(NULL)
  mods <- intersect(names(differential_modalities()), unique(s$modality))
  cols <- stats::setNames(differential_categorical()[seq_along(mods)], mods)
  s <- s[order(match(modality, mods), cell, Run)]
  p <- plotly::plot_ly()
  for (m in mods) {
    d <- s[modality == m]
    p <- plotly::add_trace(p, x = d$Run, y = d$counts / 1e6, type = "bar", name = differential_modalities()[[m]],
                           marker = list(color = cols[[m]], line = list(color = "#ffffff", width = 1)),
                           text = paste0(d$Run, "<br>", d$cell, "<br>", format(round(d$counts), big.mark = ","), " reads in ",
                                         differential_count_regions()[[m]], "<br>size factor ", signif(d$size_factor, 3),
                                         ifelse(d$in_model, "", "<br>not in the model (no replicate)")),
                           hoverinfo = "text", textposition = "none")
  }
  p <- plotly::layout(p, font = differential_font(), plot_bgcolor = "#ffffff", bargap = 0.25,
                      xaxis = list(title = "", categoryorder = "array", categoryarray = s$Run, showticklabels = nrow(s) <= 40, tickangle = -60,
                                   tickfont = list(size = 9)),
                      yaxis = list(title = "Counted reads (millions)", gridcolor = differential_grid()),
                      legend = list(orientation = "h", y = 1.12, font = list(size = 11)), margin = list(t = 10))
  plotly::config(p, displaylogo = FALSE)
}
