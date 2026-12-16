# Pathways (Global / differential > Pathways): data layer.
#
# Products (massiveNGSpipe collection product "library_geneset_scores" version 2, R/collection_products_pathways.R
# there; the computation of the RiboCrypt paper Fig. 6):
#   <collection>/app_products/library_geneset_scores.fst  one row per Run: study, flags, abs_/rel_/ctr_/fig6_<module>
#                                                         (version 1 files, score_TOP / score_ISR only, are ignored)
#   <collection>/app_products/pathway_coupling.fst        module coupling of the species
#   <collection>/app_products/pathway_members.fst         member genes per module
#   <collection>/app_products/pathway_gene_coupling.fst   per gene: r_<module>
#   <collection>/app_products/pathway_per_study.fst       per study x module coupling
#   <processed_data>/pathway_atlas/pathway_atlas.fst      species x module state (massiveNGSpipe::pathway_atlas_build)
# Staged copies: options(RiboCrypt.pathways = <root>) with <root>/<collection>/app_products/ and
# <root>/pathway_atlas.fst (the staging layout of the builder).
#
# The page is unpublished work (paper Fig. 6): the tab is visible, but its data are read and served only in
# sessions unlocked for the experimental feature "pathways" (no public override, until the paper is out).

#' Is the Pathways page available to this session (experimental unlock "pathways")
#' @keywords internal
pathways_enabled <- function(session = shiny::getDefaultReactiveDomain()) {
  isTRUE(experimental_feature_enabled(session, "pathways"))
}

#' Path of a pathway product of a collection, or NULL
#' @param collection_dir collection result folder (ORFik::resFolder) or NULL
#' @param collection_name collection name (all_samples-<Organism>)
#' @param file product file name
#' @param root staging root, options(RiboCrypt.pathways)
#' @keywords internal
pathways_file <- function(collection_dir, collection_name, file, root = getOption("RiboCrypt.pathways")) {
  if (!is.null(root) && length(root) == 1L && !is.na(root) && length(collection_name) == 1L) {
    for (sub in c("collections", "")) {   # builder staging layout: <root>/collections/<collection>/app_products/
      p <- file.path(path.expand(root), sub, collection_name, "app_products", file)
      if (file.exists(p)) return(p)
    }
  }
  rc_collection_product_path(collection_dir, file)
}

#' Path of the pathway atlas (species x module), or NULL
#' @keywords internal
pathways_atlas_file <- function(collection_dir = NULL, root = getOption("RiboCrypt.pathways"),
                                option = getOption("RiboCrypt.pathway_atlas")) {
  cand <- c(option, if (!is.null(root)) file.path(path.expand(root), "pathway_atlas.fst"),
            if (!is.null(collection_dir)) file.path(dirname(path.expand(collection_dir)), "pathway_atlas", "pathway_atlas.fst"))
  cand <- cand[!is.na(cand) & file.exists(cand)]
  if (length(cand)) cand[1] else NULL
}

#' Read an fst product once per path + mtime
#' @keywords internal
pathways_read <- local({
  cache <- new.env(parent = emptyenv())
  function(path) {
    if (is.null(path) || !file.exists(path)) return(NULL)
    key <- paste(path, as.numeric(file.mtime(path)))
    if (!is.null(cache[[key]])) return(cache[[key]])
    x <- fst::read_fst(path, as.data.table = TRUE)
    if (length(ls(cache)) > 40L) rm(list = ls(cache), envir = cache)
    assign(key, x, envir = cache)
    x
  }
})

#' All pathway products of one collection (NULL members when missing)
#' @return list(scores, coupling, members, genes, per_study, pairs, filter) or NULL without scores
#' @keywords internal
pathways_load <- function(collection_dir, collection_name, root = getOption("RiboCrypt.pathways")) {
  f <- function(x) pathways_read(pathways_file(collection_dir, collection_name, x, root))
  scores <- f("library_geneset_scores.fst")
  if (is.null(scores) || !nrow(scores) || !any(startsWith(names(scores), "abs_"))) return(NULL)   # v1 file: no modules
  list(scores = scores, coupling = f("pathway_coupling.fst"), members = f("pathway_members.fst"),
       genes = f("pathway_gene_coupling.fst"), per_study = f("pathway_per_study.fst"),
       pairs = f("pathway_pairs.fst"), filter = f("pathway_filter.fst"))
}

#' Modules scored in a library score table, in product order
#' @keywords internal
pathways_score_modules <- function(scores) sub("^abs_", "", grep("^abs_", names(scores), value = TRUE))

#' Module labels (module -> label), from the atlas or coupling table, else the ids
#' @keywords internal
pathways_module_labels <- function(modules, tab = NULL) {
  modules <- as.character(modules)
  if (!length(modules)) return(stats::setNames(character(0), character(0)))
  lab <- if (!is.null(tab) && all(c("module", "label") %in% names(tab))) tab$label[match(modules, tab$module)] else NULL
  if (is.null(lab)) lab <- rep(NA_character_, length(modules))
  lab[is.na(lab)] <- modules[is.na(lab)]
  stats::setNames(pathways_relabel(modules, lab), modules)
}

#' Display labels of the paper figure (06i relabels the stored module labels)
#' @keywords internal
pathways_relabel <- function(module, label) {
  fig <- c(TOP_nonRP = "5\u2032TOP, non-RP", ER_UPR = "ER stress (UPR)", OXPHOS = "Nuclear OXPHOS")
  ifelse(module %in% names(fig), fig[module], label)
}

#' Score types of the library scores
#' @keywords internal
pathways_score_types <- function() {
  c(`Background-corrected (rel, default)` = "rel", `Within study (ctr)` = "ctr", `Absolute (abs)` = "abs",
    `Paper Fig. 6 (fig6, reproduction only)` = "fig6")
}

#' Species order of the atlas: tips of the home tree (paper Fig. 1A), unknown species last
#' @keywords internal
pathways_species_order <- function(species) {
  f <- system.file("home", "atlas_tree.json", package = "RiboCrypt")
  tips <- if (nzchar(f)) tryCatch(jsonlite::fromJSON(f)$tips, error = function(e) NULL) else NULL
  pos <- if (is.data.frame(tips)) tips$y[match(sub("pcc6803$", "", species), sub("pcc6803$", "", tips$species))] else rep(NA_real_, length(species))
  # Synechocystis is "Synechocystis pcc6803" in the products and "Synechocystis" on the tree
  miss <- is.na(pos) & is.data.frame(tips)
  if (any(miss)) pos[miss] <- tips$y[match(sub(" .*", "", species[miss]), tips$species)]
  species[order(is.na(pos), pos, species)]
}

# ---------------------------------------------------------------------------------------------------
# Atlas (Fig. 6A)

#' Display table of the atlas: one row per drawn cell with x / y positions and marker style
#' @param atlas pathway_atlas.fst
#' @return data.table with sp, module, label, group, state, x, y, colour value, size, symbol, hover text
#' @keywords internal
pathways_atlas_grid <- function(atlas) {
  a <- data.table::copy(atlas)
  a[, label := pathways_relabel(module, label)]
  mods <- unique(a[, .(module, label, group)])
  grp_order <- c("Translation machinery", "Stress response", "Organelle and metabolism", "Proliferation")
  mods[, g := match(group, grp_order)]
  ref <- pathways_modules_order()
  mods[, o := match(module, ref)]
  data.table::setorder(mods, g, o, na.last = TRUE)
  mods[, x := seq_len(.N)]
  sp_order <- pathways_species_order(unique(a$sp))   # not named `sp`: inside a[...] that is the column
  a[, x := mods$x[match(module, mods$module)]]
  a[, y := match(sp, rev(sp_order))]
  a[, prok_rp := module == "RP" & clade %in% c("Bacteria", "Archaea")]
  a[, cov := pmin(data.table::fcoalesce(coverage, 0), 1)]
  a[, hover := sprintf("<b>%s</b> · %s<br>%s%s%s", sp, label, state,
                       ifelse(is.na(excess), "", sprintf("<br>excess coupling %.3f (P %s)", excess, signif(p_emp, 2))),
                       ifelse(is.na(coverage), "", sprintf("<br>%d genes, %d%% of human members with an expressed ortholog%s",
                                                           as.integer(n_genes), round(100 * coverage),
                                                           ifelse(is.na(n_st), "", sprintf("<br>%d studies with >= 6 libraries", as.integer(n_st))))))]
  a[!is.na(absent_reason), hover := paste0(hover, "<br><i>", absent_reason, "</i>")]
  list(cells = a[], modules = mods[], species = sp_order)
}

#' Fig. 6 module order (columns)
#' @keywords internal
pathways_modules_order <- function() {
  c("RP", "TOP_nonRP", "TransFactors", "RiBi", "aaRS", "ISR", "ER_UPR", "HeatShock", "ISG", "MitoRP", "OXPHOS",
    "Proteasome", "Glycolysis", "Sterol", "CellCycle", "Histones")
}

#' Colour ramp of the excess coupling (paper Fig. 6A: 0 .. >= 0.6)
#' @keywords internal
pathways_ramp <- function() c("#F3E7C9", "#F6D5A5", "#DF813F", "#9A3C36", "#4D1834")

#' The atlas plot (paper Fig. 6A) in plotly
#'
#' Circles: significant coupling (fill = excess, area = share of human members with an expressed ortholog);
#' open circle: not detected; open circle with dot: underpowered; cross: not evaluated; dash: absent;
#' diamond: bacterial ribosome (cytoplasmic + mitochondrial RP orthologs). customdata = "species|module".
#' @param atlas pathway_atlas.fst
#' @param active character, species of the active collection (bold row) or NULL
#' @param is_phone logical
#' @keywords internal
pathways_atlas_plot <- function(atlas, active = NULL, is_phone = FALSE) {
  g <- pathways_atlas_grid(atlas)
  a <- g$cells; mods <- g$modules; lim <- 0.6
  size_of <- function(cov) 6 + 16 * sqrt(pmax(cov, 0.05))
  ramp <- grDevices::colorRamp(pathways_ramp(), space = "Lab")
  col_of <- function(v) { v <- pmin(pmax(v, 0), lim) / lim; m <- ramp(v); grDevices::rgb(m[, 1], m[, 2], m[, 3], maxColorValue = 255) }
  cd <- function(d) paste(d$sp, d$module, sep = "|")
  p <- plotly::plot_ly(source = "pathways_atlas")
  sig <- a[state == "significant"]
  if (nrow(sig)) p <- plotly::add_markers(p, data = sig, x = ~x, y = ~y, text = ~hover, hoverinfo = "text", customdata = cd(sig),
    marker = list(symbol = ifelse(sig$prok_rp, "diamond", "circle"), size = ifelse(sig$prok_rp, 15, size_of(sig$cov)),
                  color = col_of(sig$excess), line = list(color = "#333333", width = 0.6)), name = "significant", showlegend = FALSE)
  nd <- a[state %in% c("not detected", "underpowered")]
  if (nrow(nd)) p <- plotly::add_markers(p, data = nd, x = ~x, y = ~y, text = ~hover, hoverinfo = "text", customdata = cd(nd),
    marker = list(symbol = "circle-open", size = size_of(nd$cov), color = "#8c8c8c", line = list(width = 1)), name = "not detected", showlegend = FALSE)
  up <- a[state == "underpowered"]
  if (nrow(up)) p <- plotly::add_markers(p, data = up, x = ~x, y = ~y, hoverinfo = "skip", marker = list(symbol = "circle", size = 4, color = "#737373"),
                                         name = "underpowered", showlegend = FALSE)
  ne <- a[state == "not evaluated"]
  if (nrow(ne)) p <- plotly::add_markers(p, data = ne, x = ~x, y = ~y, text = ~hover, hoverinfo = "text", customdata = cd(ne),
    marker = list(symbol = "x-thin-open", size = 7, color = "#adadad", line = list(width = 1.2, color = "#adadad")), name = "not evaluated", showlegend = FALSE)
  ab <- a[state == "absent"]
  if (nrow(ab)) p <- plotly::add_markers(p, data = ab, x = ~x, y = ~y, text = ~hover, hoverinfo = "text", customdata = cd(ab),
    marker = list(symbol = "line-ew-open", size = 10, color = "#595959", line = list(width = 1.6, color = "#595959")), name = "absent", showlegend = FALSE)
  # colour bar: an invisible trace carries the scale
  p <- plotly::add_markers(p, x = mods$x[1], y = 0.5 - 50, hoverinfo = "skip", showlegend = FALSE,
    marker = list(color = c(0), cmin = 0, cmax = lim, size = 0.1, opacity = 0,
                  colorscale = lapply(seq_along(pathways_ramp()), function(i) list((i - 1) / (length(pathways_ramp()) - 1), pathways_ramp()[i])),
                  showscale = TRUE, colorbar = list(title = list(text = "Excess<br>coupling (Δρ)", font = list(size = 11)), len = 0.35, thickness = 10,
                                                    tickvals = c(0, 0.2, 0.4, 0.6), ticktext = c("0", "0.2", "0.4", "≥ 0.6"),
                                                    y = 0.02, yanchor = "bottom")))
  sp <- rev(g$species)
  clades <- atlas$clade[match(sp, atlas$sp)]
  ccol <- rc_clade_colours()[clades]; ccol[is.na(ccol)] <- "#555555"
  ticks <- sprintf("<span style='color:%s'>%s</span>", ccol,
                   ifelse(!is.null(active) & sp %in% active, paste0("<b><i>", sp, "</i></b>"), paste0("<i>", sp, "</i>")))
  stripes <- lapply(seq(2, length(sp), by = 2), function(i) list(type = "rect", xref = "paper", x0 = 0, x1 = 1, y0 = i - 0.5, y1 = i + 0.5,
                                                                 fillcolor = "rgba(0,0,0,0.035)", line = list(width = 0), layer = "below"))
  grp <- mods[, .(x0 = min(x) - 0.4, x1 = max(x) + 0.4), by = group]
  lines <- lapply(seq_len(nrow(grp)), function(i) list(type = "line", x0 = grp$x0[i], x1 = grp$x1[i], y0 = length(sp) + 0.75, y1 = length(sp) + 0.75,
                                                       line = list(color = "#666666", width = 1.2)))
  ann <- lapply(seq_len(nrow(grp)), function(i) list(x = (grp$x0[i] + grp$x1[i]) / 2, y = 0.1, yref = "y", xref = "x", yanchor = "top",
                                                     text = grp$group[i], showarrow = FALSE, font = list(size = 11, color = "#555555")))
  plotly::layout(p,
    xaxis = list(title = "", tickvals = mods$x, ticktext = mods$label, tickangle = -40, side = "top", range = c(0.4, nrow(mods) + 0.6),
                 showgrid = FALSE, zeroline = FALSE, fixedrange = TRUE, tickfont = list(size = if (is_phone) 9 else 11)),
    yaxis = list(title = "", tickvals = seq_along(sp), ticktext = ticks, range = c(-0.6, length(sp) + 1), showgrid = FALSE, zeroline = FALSE,
                 fixedrange = TRUE, tickfont = list(size = if (is_phone) 9 else 12)),
    shapes = c(stripes, lines), annotations = ann, hovermode = "closest", dragmode = FALSE,
    margin = list(l = 10, r = 10, t = 10, b = 10), plot_bgcolor = "rgba(0,0,0,0)", paper_bgcolor = "rgba(0,0,0,0)") |>
    plotly::event_register("plotly_click") |>
    plotly::config(displaylogo = FALSE, modeBarButtonsToRemove = c("lasso2d", "select2d", "autoScale2d", "zoom2d", "pan2d"))
}

#' Detail of one atlas cell: members ranked by leave-one-out coupling, per-study coupling and the
#' non-member genes most coupled to the module
#' @param prod pathways_load() of the cell's species
#' @param module module id
#' @param n_top non-members shown
#' @return list(members, studies, partners) data.tables
#' @keywords internal
pathways_cell_detail <- function(prod, module, n_top = 25L) {
  mo <- module
  mem <- if (!is.null(prod$members) && nrow(prod$members)) prod$members[module == mo] else NULL
  if (!is.null(mem)) mem <- mem[order(-r_loo), .(gene, symbol, human_gene = hgene, identity, type, mean_log2cpm, r_loo)]
  st <- if (!is.null(prod$per_study) && nrow(prod$per_study)) prod$per_study[module == mo, .(study, libraries = n, genes = k, rho_bar)] else NULL
  if (!is.null(st)) {
    nm <- if (!is.null(prod$coupling) && nrow(prod$coupling)) prod$coupling[module == mo, null_mean] else numeric()
    st[, excess := rho_bar - if (length(nm)) nm[1] else NA_real_]
    data.table::setorder(st, -excess)
  }
  rc <- paste0("r_", mo)
  part <- if (!is.null(prod$genes) && rc %in% names(prod$genes)) {
    gg <- prod$genes[!(gene %in% mem$gene), c("gene", "symbol", "mean_log2cpm", rc), with = FALSE]
    data.table::setnames(gg, rc, "r")
    utils::head(gg[order(-r)], n_top)
  } else NULL
  list(members = mem, studies = st, partners = part)
}

# ---------------------------------------------------------------------------------------------------
# Select by pathway

#' Apply pathway rules to library scores
#'
#' @param scores library_geneset_scores.fst (v2)
#' @param clauses list of list(module, type, op, value): op one of "top", "bottom" (value = percent of the
#'   libraries in scope, by the score within that scope), "above", "below" (value = score)
#' @param scope character Run ids the rules are applied to (NULL = every scored library)
#' @param elongation_only logical, drop libraries outside the elongation set (inhibitors) and low depth
#' @return data.table(Run, study, match) for the libraries in scope with a value for every clause
#' @keywords internal
pathways_rule_apply <- function(scores, clauses, scope = NULL, elongation_only = TRUE) {
  s <- scores
  if (!is.null(scope)) s <- s[Run %in% scope]
  if (elongation_only && all(c("elongation", "low_depth") %in% names(s))) s <- s[(elongation) & !(low_depth)]
  keep <- rep(TRUE, nrow(s)); hit <- rep(TRUE, nrow(s))
  for (cl in clauses) {
    col <- paste0(cl$type, "_", cl$module)
    if (!col %in% names(s)) stop("Unknown score column: ", col)
    v <- s[[col]]
    keep <- keep & !is.na(v)
    pct <- 100 * (rank(v, na.last = "keep", ties.method = "average") - 0.5) / sum(!is.na(v))
    h <- switch(cl$op, top = pct >= 100 - cl$value, bottom = pct <= cl$value, above = v > cl$value, below = v < cl$value,
                stop("Unknown op: ", cl$op))
    hit <- hit & !is.na(h) & h
  }
  data.table::data.table(Run = s$Run[keep], study = s$study[keep], match = hit[keep])
}

#' Groups of a pathway rule result
#'
#' mode "match": one group of matching libraries; "match_rest": matching vs the other libraries in scope;
#' "within_study": matching vs the rest, only studies with at least `min_each` libraries on both sides
#' (a contrast with study as the unit)
#' @param res pathways_rule_apply()
#' @return named list of Run vectors (empty groups dropped)
#' @keywords internal
pathways_rule_groups <- function(res, mode = c("match", "match_rest", "within_study"), name = "Pathway rule", min_each = 2L) {
  mode <- match.arg(mode)
  if (mode == "within_study") {
    ok <- res[, .(n1 = sum(match), n0 = sum(!match)), by = study][n1 >= min_each & n0 >= min_each, study]
    res <- res[study %in% ok]
  }
  out <- if (mode == "match") stats::setNames(list(res[(match), Run]), name) else
    stats::setNames(list(res[(match), Run], res[!(match), Run]), c(name, "Other libraries"))
  out[lengths(out) > 0L]
}

#' Preview of a rule result: counts, largest study share and over-represented metadata values
#' @param res pathways_rule_apply()
#' @param metadata data.frame with Run and metadata columns (or NULL)
#' @return list(n, n_scope, studies, top_study, top_share, enriched = data.table(column, value, in_match, in_scope, fold))
#' @keywords internal
pathways_rule_preview <- function(res, metadata = NULL, columns = c("CONDITION", "INHIBITOR", "TISSUE", "CELL_LINE", "FRACTION")) {
  m <- res[(match)]
  st <- m[, .N, by = study][order(-N)]
  enr <- NULL
  if (!is.null(metadata) && nrow(m) && "Run" %in% names(metadata)) {
    md <- data.table::as.data.table(metadata)[Run %in% res$Run]
    cols <- intersect(columns, names(md))
    enr <- data.table::rbindlist(lapply(cols, function(cn) {
      v <- as.character(md[[cn]]); v[is.na(v) | !nzchar(v)] <- "(none)"
      inm <- md$Run %in% m$Run
      t1 <- table(v[inm]); t0 <- table(v)
      d <- data.table::data.table(column = cn, value = names(t1), in_match = as.integer(t1), in_scope = as.integer(t0[names(t1)]))
      d[, fold := (in_match / sum(inm)) / (in_scope / length(v))]
      d[in_match >= 3L & fold >= 1.5 & value != "(none)"]
    }))
    if (nrow(enr)) data.table::setorder(enr, -fold) else enr <- NULL
  }
  list(n = nrow(m), n_scope = nrow(res), studies = nrow(st), top_study = if (nrow(st)) st$study[1] else NA_character_,
       top_share = if (nrow(st)) st$N[1] / nrow(m) else NA_real_, enriched = enr)
}

# ---------------------------------------------------------------------------------------------------
# Compare groups

#' Per-module difference between two groups, study as the unit
#'
#' For every study holding libraries of both groups: difference of the group medians; summary = median of
#' the study differences with a bootstrap 90 \% interval over studies (>= 3 studies). Without shared studies
#' the difference of the pooled medians is reported (between = TRUE).
#' @param scores library_geneset_scores.fst (v2)
#' @param groups data.table(Run, group)
#' @param ref,cmp group names
#' @param type score type (rel, ctr, abs, fig6)
#' @return data.table(module, n_studies, diff, lo, hi, between, n_ref, n_cmp)
#' @keywords internal
pathways_compare <- function(scores, groups, ref, cmp, type = "rel", modules = pathways_score_modules(scores), seed = 1L) {
  d <- merge(groups[group %in% c(ref, cmp)], scores, by = "Run", sort = FALSE)
  d[, grp := ifelse(group == ref, "ref", "cmp")]
  data.table::rbindlist(lapply(modules, function(mo) {
    col <- paste0(type, "_", mo)
    x <- d[!is.na(get(col)), .(study, grp, v = get(col))]
    per <- x[, if (any(grp == "ref") && any(grp == "cmp")) .(dd = stats::median(v[grp == "cmp"]) - stats::median(v[grp == "ref"])), by = study]
    n_ref <- sum(x$grp == "ref"); n_cmp <- sum(x$grp == "cmp")
    if (nrow(per)) {
      lo <- hi <- NA_real_
      if (nrow(per) >= 3L) { set.seed(seed); b <- replicate(500L, stats::median(sample(per$dd, replace = TRUE)))
        lo <- unname(stats::quantile(b, 0.05)); hi <- unname(stats::quantile(b, 0.95)) }
      data.table::data.table(module = mo, n_studies = nrow(per), diff = stats::median(per$dd), lo = lo, hi = hi, between = FALSE,
                             n_ref = n_ref, n_cmp = n_cmp)
    } else {
      dd <- if (n_ref && n_cmp) stats::median(x[grp == "cmp", v]) - stats::median(x[grp == "ref", v]) else NA_real_
      data.table::data.table(module = mo, n_studies = 0L, diff = dd, lo = NA_real_, hi = NA_real_, between = TRUE, n_ref = n_ref, n_cmp = n_cmp)
    }
  }))
}

#' Forest-style plot of pathways_compare()
#' @keywords internal
pathways_compare_plot <- function(res, labels, ref, cmp, is_phone = FALSE) {
  r <- data.table::copy(res)[!is.na(diff)]
  r[, label := labels[module]]
  data.table::setorder(r, diff)
  r[, y := seq_len(.N)]
  col <- ifelse(r$between, "#9e9e9e", ifelse(r$diff > 0, "#c8502c", "#2a78d6"))
  hover <- sprintf("<b>%s</b><br>%s minus %s: %.3f%s<br>%s", r$label, cmp, ref, r$diff,
                   ifelse(is.na(r$lo), "", sprintf(" (90%% %.3f to %.3f)", r$lo, r$hi)),
                   ifelse(r$between, "no study holds both groups: between-study difference",
                          sprintf("%d studies with both groups", r$n_studies)))
  p <- plotly::plot_ly(source = "pathways_compare")
  ci <- r[!is.na(lo)]
  if (nrow(ci)) p <- plotly::add_segments(p, data = ci, x = ~lo, xend = ~hi, y = ~y, yend = ~y, hoverinfo = "skip",
                                          line = list(color = "#9e9e9e", width = 3), showlegend = FALSE)
  p <- plotly::add_markers(p, data = r, x = ~diff, y = ~y, text = hover, hoverinfo = "text", customdata = r$module,
                           marker = list(size = 10 + 1.5 * sqrt(pmax(r$n_studies, 0)), color = col,
                                         symbol = ifelse(r$between, "circle-open", "circle")), showlegend = FALSE)
  plotly::layout(p, xaxis = list(title = sprintf("%s minus %s (log2 footprint score)", cmp, ref), zeroline = TRUE, zerolinecolor = "#555555"),
                 yaxis = list(tickvals = r$y, ticktext = r$label, title = "", fixedrange = TRUE),
                 margin = list(l = 10, r = 10, t = 10, b = 50), hovermode = "closest") |>
    plotly::event_register("plotly_click") |>
    plotly::config(displaylogo = FALSE)
}

#' Score distribution of one module per group, libraries of one study joined
#' @keywords internal
pathways_group_plot <- function(scores, groups, module, type = "rel", label = module, colours = NULL, is_phone = FALSE) {
  col <- paste0(type, "_", module)
  d <- merge(groups, scores[, c("Run", "study", col), with = FALSE], by = "Run", sort = FALSE)
  d <- d[!is.na(get(col))]
  data.table::setnames(d, col, "v")
  lev <- levels(droplevels(as.factor(d$group)))
  if (is.null(colours)) colours <- stats::setNames(rep(rc_subset_palette(), length.out = length(lev)), lev)
  p <- plotly::plot_ly(source = "pathways_groups")
  for (g in lev) {
    dg <- d[group == g]
    p <- plotly::add_trace(p, type = "box", y = dg$v, x = rep(g, nrow(dg)), name = g, boxpoints = "all", jitter = 0.4, pointpos = 0,
                           marker = list(size = 4, color = colours[[g]] %||% "#2a78d6", opacity = 0.6),
                           line = list(color = colours[[g]] %||% "#2a78d6"), fillcolor = "rgba(0,0,0,0)",
                           text = paste(dg$Run, dg$study), hoverinfo = "text+y", showlegend = FALSE)
  }
  plotly::layout(p, yaxis = list(title = paste(label, sprintf("(%s)", type))), xaxis = list(title = ""),
                 margin = list(l = 60, r = 10, t = 10, b = 40)) |>
    plotly::config(displaylogo = FALSE)
}
