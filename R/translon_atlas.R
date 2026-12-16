# Translon atlas (app v2, Translons -> Atlas): one row per species with a predicted translon table
# (references/<organism>/predicted_translons/predicted_translons_with_sequence.fst; 112 public
# tables since 2026-11-27, primary-isoform tier tables since 2026-11-30). The summary per table is
# cached by path + mtime (process cache, so a swapped table is re-read); an optional precomputed
# product `translon_atlas_summary.fst` (product id `translon_atlas`, builder
# inst/scripts/build_translon_atlas.R) is read first and only stale or missing species are read.


#' File name of the translon table inside a reference directory
#' @keywords internal
translon_table_file <- function(ref_dir) {
  file.path(ref_dir, "predicted_translons", "predicted_translons_with_sequence.fst")
}

#' Species reference directories with a translon table
#'
#' Symlinked alias directories (e.g. `cryptococcus_neoformans_var._grubii -> cryptococcus_neoformans`)
#' reach the same table: one row per real table, named by the directory that is not a symlink
#' (else the name of the link target, else the first name in sort order).
#' @param ref_root character, the references directory (parent of the organism directories)
#' @return data.table(species_dir, organism, path, mtime)
#' @keywords internal
translon_atlas_tables <- function(ref_root) {
  paths <- Sys.glob(translon_table_file(file.path(ref_root, "*")))
  dirs <- basename(dirname(dirname(paths)))
  if (length(paths) > 1L) {
    real <- normalizePath(paths, mustWork = FALSE)
    is_link <- nzchar(Sys.readlink(dirname(dirname(paths))))
    target_name <- basename(dirname(dirname(real)))
    rank <- ifelse(!is_link, 0L, ifelse(dirs == target_name, 1L, 2L))
    keep <- unlist(lapply(split(seq_along(paths), real), function(i) i[order(rank[i], dirs[i])][1L]), use.names = FALSE)
    keep <- sort(keep)
    paths <- paths[keep]; dirs <- dirs[keep]
  }
  data.table::data.table(species_dir = dirs, organism = translon_organism_name(dirs), path = paths,
                         mtime = as.numeric(file.mtime(paths)))
}

#' "homo_sapiens" -> "Homo sapiens"
#' @keywords internal
translon_organism_name <- function(species_dir) {
  x <- gsub("_", " ", species_dir)
  paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
}

#' Summary of one translon table: one row per class
#'
#' Reads only the needed columns. Start codon mix from `start_codons` / `sequence_DNA`
#' (translon_table_start_codons), else from `start_codons` given by the caller (genome, builder
#' script); otherwise "unknown".
#' @param start_codons NULL or character per row (translon_genome_start_codons)
#' @param path character, translon table (.fst)
#' @return data.table(class, n, n_genes, median_length (nt), atg, near_cognate, other_start,
#' unknown_start, median_orfscore, species_median_length (nt, all classes), columns (number of columns))
#' @keywords internal
translon_atlas_summarise <- function(path, start_codons = NULL) {
  cols <- fst::metadata_fst(path)$columnNames
  want <- intersect(c("type", "length", "sequence_AA", "start_codons", "ensembl_gene_id", "ORFScores"), cols)
  x <- fst::read_fst(path, columns = want, as.data.table = TRUE)
  if (!"start_codons" %in% cols && "sequence_DNA" %in% cols) {
    x[, start_codons := substr(fst::read_fst(path, columns = "sequence_DNA")$sequence_DNA, 1L, 3L)]
  }
  if (!"start_codons" %in% names(x) && length(start_codons) == nrow(x)) x[, start_codons := start_codons]
  if (!"type" %in% names(x)) x[, type := "unclassified"]
  sc <- translon_start_class(translon_table_start_codons(x))
  gene <- if ("ensembl_gene_id" %in% names(x)) x$ensembl_gene_id else rep(NA_character_, nrow(x))
  # length from the protein sequence, as translon_prepare_table (rc_length)
  len <- if ("sequence_AA" %in% names(x)) 3 * nchar(x$sequence_AA) else if ("length" %in% names(x)) x$length else rep(NA_real_, nrow(x))
  orf <- if ("ORFScores" %in% names(x)) x$ORFScores else rep(NA_real_, nrow(x))
  d <- data.table::data.table(class = as.character(x$type), sc, gene, len, orf)
  out <- d[, .(n = .N, n_genes = data.table::uniqueN(gene, na.rm = TRUE), median_length = as.numeric(stats::median(len, na.rm = TRUE)),
               atg = sum(sc == "ATG"), near_cognate = sum(sc == "near-cognate"), other_start = sum(sc == "other"),
               unknown_start = sum(sc == "unknown"), median_orfscore = as.numeric(stats::median(orf, na.rm = TRUE))), by = class]
  out[, `:=`(species_median_length = as.numeric(stats::median(len, na.rm = TRUE)), columns = length(cols))]
  out[]
}

#' Atlas summary over all species tables
#'
#' Order of sources per table: process cache (path + mtime), the precomputed product (rows whose
#' recorded mtime equals the table's mtime), else the table itself.
#' @param tables output of translon_atlas_tables
#' @param product NULL or path of a precomputed summary (.fst, columns of translon_atlas_summarise
#' + species_dir, mtime)
#' @param progress NULL or function(i, n, species) called before each table that is read
#' @return data.table, one row per species x class (+ species_dir, organism, mtime, source)
#' @keywords internal
translon_atlas_summary <- function(tables, product = NULL, progress = NULL) {
  if (!nrow(tables)) return(data.table::data.table())
  pre <- if (!is.null(product) && file.exists(product)) {
    tryCatch(fst::read_fst(product, as.data.table = TRUE), error = function(e) NULL)
  }
  keys <- vapply(seq_len(nrow(tables)), function(i) translon_atlas_key(tables$path[i], tables$mtime[i]), character(1))
  sums <- lapply(keys, function(k) rc_mem_get("translon_atlas", k))
  todo <- which(vapply(sums, is.null, logical(1)))
  for (k in seq_along(todo)) {
    i <- todo[k]
    hit <- if (!is.null(pre)) pre[species_dir == tables$species_dir[i] & abs(mtime - tables$mtime[i]) < 1] else NULL
    s <- if (!is.null(hit) && nrow(hit)) {
      data.table::copy(hit)[, source := "product"]
    } else {
      if (is.function(progress)) progress(k, length(todo), tables$species_dir[i])
      tryCatch(translon_atlas_summarise(tables$path[i])[, source := "table"],
               error = function(e) data.table::data.table(class = character(), n = integer(), source = character()))
    }
    rc_mem_set("translon_atlas", keys[i], s)
    sums[[i]] <- s
  }
  out <- data.table::rbindlist(lapply(seq_len(nrow(tables)), function(i) {
    s <- data.table::copy(sums[[i]])
    s[, `:=`(species_dir = tables$species_dir[i], organism = tables$organism[i], mtime = tables$mtime[i])]
  }), fill = TRUE)
  out[]
}

#' @keywords internal
translon_atlas_key <- function(path, mtime) paste0("atlas|", path, "|", format(mtime, digits = 15))

#' Build the precomputed atlas summary (product `translon_atlas`)
#' @param ref_root references directory
#' @param out_file output .fst file
#' @param experiment_of NULL or function(species_dir) -> ORFik experiment of the species (used to
#' read start codons from the genome for tables that store none)
#' @return the summary, invisibly
#' @keywords internal
translon_atlas_build <- function(ref_root, out_file, experiment_of = NULL) {
  tables <- translon_atlas_tables(ref_root)
  out <- data.table::rbindlist(lapply(seq_len(nrow(tables)), function(i) {
    sc <- NULL
    if (is.function(experiment_of)) {
      df <- tryCatch(experiment_of(tables$species_dir[i]), error = function(e) NULL)
      cols <- intersect(c("type", "start_codons", "sequence_DNA"), fst::metadata_fst(tables$path[i])$columnNames)
      if (!is.null(df)) sc <- translon_genome_start_codons(df, fst::read_fst(tables$path[i], columns = cols))
    }
    message(tables$species_dir[i])
    translon_atlas_summarise(tables$path[i], sc)[, `:=`(species_dir = tables$species_dir[i], mtime = tables$mtime[i])]
  }), fill = TRUE)
  fst::write_fst(out, out_file)
  invisible(out)
}

#' Path of the optional atlas product: options(RiboCrypt.translon_atlas = file or directory), else
#' `<references>/translon_atlas_summary.fst`
#' @keywords internal
translon_atlas_product_path <- function(ref_root = NULL, option = getOption("RiboCrypt.translon_atlas")) {
  file <- "translon_atlas_summary.fst"
  if (is.character(option) && length(option) == 1L && nzchar(option)) {
    p <- path.expand(option)
    if (dir.exists(p)) p <- file.path(p, file)
    if (file.exists(p)) return(p)
  }
  if (!is.null(ref_root) && file.exists(file.path(ref_root, file))) return(file.path(ref_root, file))
  NULL
}

#' Species order and clade (the home tree file inst/home/species_clades.csv; species missing there
#' go last, alphabetically, clade "Other")
#' @param organisms character, scientific names
#' @param clades data.frame(species, clade) or NULL (read from the package)
#' @return data.table(organism, clade, order)
#' @keywords internal
translon_atlas_order <- function(organisms, clades = NULL) {
  if (is.null(clades)) {
    f <- system.file("home", "species_clades.csv", package = "RiboCrypt")
    clades <- if (nzchar(f)) utils::read.csv(f, stringsAsFactors = FALSE) else data.frame(species = character(), clade = character())
  }
  norm <- function(x) tolower(gsub("[ _]+", " ", trimws(x)))
  organisms <- unique(organisms)
  hit <- match(norm(organisms), norm(clades$species))
  clade <- ifelse(is.na(hit), "Other", clades$clade[hit])
  ord <- order(is.na(hit), hit, organisms)
  data.table::data.table(organism = organisms[ord], clade = clade[ord], order = seq_along(ord))
}

#' Species-level atlas table (one row per species)
#' @param summary output of translon_atlas_summary
#' @return data.table(organism, species_dir, clade, translons, genes, median_length (codons),
#' atg_share (\% of translons with a known start codon), class columns n_<class>)
#' @keywords internal
translon_atlas_species <- function(summary) {
  if (!nrow(summary)) return(data.table::data.table())
  s <- summary[, .(translons = sum(n), genes = sum(n_genes),
                   median_length = round(species_median_length[1] / 3, 1),
                   atg_share = ifelse(sum(n - unknown_start) > 0, round(100 * sum(atg) / sum(n - unknown_start), 1), NA_real_),
                   near_cognate_share = ifelse(sum(n - unknown_start) > 0,
                                               round(100 * sum(near_cognate) / sum(n - unknown_start), 1), NA_real_),
                   mtime = mtime[1]),
               by = .(organism, species_dir)]
  wide <- data.table::dcast(summary, organism ~ class, value.var = "n", fill = 0L)
  classes <- translon_class_order(summary$class)
  data.table::setnames(wide, classes, paste0("n_", classes))
  s <- merge(s, wide, by = "organism")
  ord <- translon_atlas_order(s$organism)
  s <- merge(ord, s, by = "organism")[order(order)]
  s[, order := NULL]
  s[, table_date := format(as.POSIXct(mtime, origin = "1970-01-01", tz = "UTC"), "%Y-%m-%d")]
  s[, mtime := NULL]
  s[]
}

#' Atlas figure: stacked class bars per species (tree order), median length and ATG share panels
#' @param species output of translon_atlas_species
#' @param mode "count" (translons, log axis) or "share" (\% of the species' translons)
#' @param is_cellphone logical (narrower panels, smaller font)
#' @param source plotly source id (click -> species)
#' @keywords internal
translon_atlas_plot <- function(species, mode = c("share", "count"), is_cellphone = FALSE, source = "translon_atlas") {
  mode <- match.arg(mode)
  if (!nrow(species)) return(translon_empty_plot("No translon tables found"))
  classes <- sub("^n_", "", grep("^n_", names(species), value = TRUE))
  classes <- translon_class_order(classes)
  cols <- translon_class_colors(classes)
  ccol <- translon_clade_colors()
  y <- species$organism
  lab <- sprintf("<span style='color:%s'>●</span> <i>%s</i>", ccol[species$clade] %|NA|% "#B0B0B0", y)
  yaxis <- list(title = "", categoryorder = "array", categoryarray = rev(y), tickmode = "array", tickvals = y,
                ticktext = lab, tickfont = list(size = if (is_cellphone) 8 else 10), automargin = TRUE, fixedrange = TRUE)
  height <- max(400, 16 * nrow(species) + 140)
  bars <- plotly::plot_ly(source = source, height = height)
  for (cl in classes) {
    n <- species[[paste0("n_", cl)]]
    v <- if (mode == "share") 100 * n / pmax(species$translons, 1) else n
    bars <- plotly::add_trace(bars, x = v, y = y, type = "bar", orientation = "h", name = translon_class_label(cl),
                              legendgroup = cl, marker = list(color = cols[[cl]]), customdata = species$species_dir,
                              hoverinfo = "text", hovertext = sprintf("<i>%s</i> (%s)<br>%s: %s (%.1f%%)", y, species$clade,
                                                                       translon_class_label(cl), format(n, big.mark = ","),
                                                                       100 * n / pmax(species$translons, 1)))
  }
  bars <- plotly::layout(bars, barmode = "stack", yaxis = yaxis,
                         xaxis = list(title = if (mode == "share") "Share of translons (%)" else "Translons",
                                      type = if (mode == "count") "log" else "linear", side = "top"))
  dots <- function(v, title, color, hover) {
    ok <- !is.na(v)
    plotly::plot_ly(source = source, x = v[ok], y = y[ok], type = "scatter", mode = "markers", showlegend = FALSE,
                    customdata = species$species_dir[ok], marker = list(color = color, size = 7),
                    hoverinfo = "text", hovertext = hover[ok]) |>
      plotly::layout(xaxis = list(title = title, side = "top", zeroline = FALSE), yaxis = yaxis)
  }
  len <- dots(species$median_length, "Median length (codons)", "#555555",
              sprintf("<i>%s</i><br>median length %.1f codons<br>%s translons in %s genes", y, species$median_length,
                      format(species$translons, big.mark = ","), format(species$genes, big.mark = ",")))
  atg <- dots(species$atg_share, "ATG starts (%)", "#0072B2",
              ifelse(is.na(species$atg_share), sprintf("<i>%s</i><br>no start codon column", y),
                     sprintf("<i>%s</i><br>ATG %.1f%%, near-cognate %.1f%%<br>(table of %s)", y, species$atg_share,
                             species$near_cognate_share, species$table_date)))
  p <- plotly::subplot(bars, len, atg, nrows = 1, shareY = TRUE, titleX = TRUE,
                       widths = if (is_cellphone) c(0.7, 0.15, 0.15) else c(0.64, 0.18, 0.18), margin = 0.01)
  translon_plot_layout(p, legend = list(orientation = "h", x = 0, y = -40 / height, yanchor = "top"),
                       margin = list(l = 10, r = 10, t = 50, b = 60), hovermode = "closest") |>
    plotly::event_register("plotly_click")
}
