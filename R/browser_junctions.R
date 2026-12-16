# Splice-junction track: browser bottom row of STAR junctions (SJ.out.tab) from the tables massiveNGSpipe writes.
#
# Tables (massiveNGSpipe R/junctions.R, format_version 1): a folder with junctions.fst (sorted by seqnames, start),
# junctions_index.fst (seqnames, bin, row_from, row_to, cummax_end) and junctions_meta.rds (bin_size, runs, ...).
#   study:      <study>/aligned/junctions/merged/
#   collection: <processed_data>/all_samples-<Genus_species>/app_products/junctions/
# Design: open_workspace/claude-megafst/junctions_20261210/design/DESIGN.md. In transcript view a junction of the
# shown transcript has zero width (introns removed), so four glyphs are used:
#   stem  = donor and acceptor adjacent in the display (junction of the shown transcript)
#   arc   = both ends in displayed exons, not adjacent (skipping, alternative site inside a shown exon)
#   hook  = one end displayed, the other inside an intron of the shown transcript (open circle at that intron)
#   exit  = other end outside the displayed range (< or >)
# Height = log10(1 + support); support = unique reads (study) or libraries (collection).
# Off by default: option RiboCrypt.junction_track (default FALSE) sets the checkbox default.

#' Default of the junction track checkbox (`options(RiboCrypt.junction_track = FALSE)`)
#' @noRd
rc_junction_track_default <- function() isTRUE(getOption("RiboCrypt.junction_track", FALSE))

junction_classes <- function() c(own = "#4D4D4D", annotated = "#0072B2", novel_canonical = "#E69F00",
                                 novel_noncanonical = "#CC79A7")
junction_class_labels <- function() c(own = "shown transcript", annotated = "annotated, other isoform",
                                      novel_canonical = "novel, canonical motif",
                                      novel_noncanonical = "novel, non-canonical")

#' Folder of an indexed junction table, NULL when missing.
#' @noRd
junction_table_ok <- function(dir) {
  if (is.null(dir) || !length(dir) || is.na(dir)) return(NULL)
  if (all(file.exists(file.path(dir, c("junctions.fst", "junctions_index.fst"))))) normalizePath(dir) else NULL
}

#' Junction table folder for an experiment.
#'
#' study: the merged table of the experiment's study (one study folder only); collection (or an experiment over
#' several studies): processed_data/all_samples-<organism>/app_products/junctions, also for all_merged-<organism>.
#' Option `RiboCrypt.junction_dir` (folder) overrides both.
#' @return folder or NULL
#' @noRd
junction_source_dir <- function(df, source = c("study", "collection")) {
  source <- match.arg(source)
  opt <- getOption("RiboCrypt.junction_dir", NULL)
  if (!is.null(opt)) return(junction_table_ok(opt))
  lib_dirs <- tryCatch(unique(dirname(filepath(df, "default"))), error = function(e) character())
  if (source == "study" && length(lib_dirs) == 1L) {
    d <- junction_table_ok(file.path(sub("/unique_mappers$", "", lib_dirs), "junctions", "merged"))
    if (!is.null(d)) return(d)
  }
  res <- tryCatch(resFolder(df), error = function(e) NULL)
  if (!is.null(res) && length(res) == 1L) {
    d <- junction_table_ok(file.path(res, "app_products", "junctions"))
    if (!is.null(d)) return(d)
  }
  org <- tryCatch(gsub(" ", "_", organism(df)), error = function(e) NA_character_)
  base <- c(res, lib_dirs, tryCatch(libFolder(df), error = function(e) NULL))
  base <- unique(sub("(/processed_data)/.*$", "\\1", base[grepl("/processed_data/", base)]))
  if (!length(base) || is.na(org)) return(NULL)
  for (b in base) {
    d <- junction_table_ok(file.path(b, paste0("all_samples-", org), "app_products", "junctions"))
    if (!is.null(d)) return(d)
  }
  NULL
}

#' Open (and cache) an indexed junction table: index + meta.
#' @noRd
junction_store_open <- function(dir) {
  if (is.null(dir)) return(NULL)
  key <- paste0("store:", dir, ":", file.mtime(file.path(dir, "junctions_index.fst")))
  s <- rc_mem_get("junctions", key)
  if (!is.null(s)) return(s)
  s <- tryCatch({
    meta_file <- file.path(dir, "junctions_meta.rds")
    meta <- if (file.exists(meta_file)) readRDS(meta_file) else list()
    if (is.null(meta$bin_size)) meta$bin_size <- 100000L
    idx <- fst::read_fst(file.path(dir, "junctions_index.fst"), as.data.table = TRUE)
    idx$seqnames <- as.character(idx$seqnames)
    list(dir = dir, meta = meta, index = idx, n_runs = length(meta$runs))
  }, error = function(e) { warning("Junction table unreadable: ", conditionMessage(e), call. = FALSE); NULL })
  rc_mem_set("junctions", key, s)
  s
}

#' Match a display seqname to the table's ("chr1" / "1", "chrM" / "MT").
#' @noRd
junction_chr <- function(chr, seqlevels) {
  if (chr %in% seqlevels) return(chr)
  alt <- c(sub("^chr", "", chr), paste0("chr", chr), if (chr %in% c("chrM", "M")) "MT", if (chr == "MT") "chrM")
  hit <- alt[alt %in% seqlevels]
  if (length(hit)) hit[1] else NA_character_
}

#' Junctions whose intron overlaps [start, end] on one chromosome (index lookup, a few ms).
#' @return data.table (possibly 0 rows) or NULL without a table
#' @noRd
junction_read_region <- function(store, chr, start, end) {
  if (is.null(store)) return(NULL)
  idx <- store$index
  q <- junction_chr(as.character(chr), unique(idx$seqnames))
  file <- file.path(store$dir, "junctions.fst")
  ix <- if (is.na(q)) idx[0L] else idx[idx$seqnames == q]
  if (!nrow(ix)) return(fst::read_fst(file, from = 1L, to = 1L, as.data.table = TRUE)[0L])
  first <- which(ix$cummax_end >= start)[1]
  last <- utils::tail(which(ix$bin <= (end - 1L) %/% store$meta$bin_size), 1L)
  if (is.na(first) || !length(last) || last < first)
    return(fst::read_fst(file, from = 1L, to = 1L, as.data.table = TRUE)[0L])
  x <- fst::read_fst(file, from = ix$row_from[first], to = ix$row_to[last], as.data.table = TRUE)
  q_start <- start; q_end <- end  # start / end are also column names inside [.data.table
  x[x$start <= q_end & x$end >= q_start]
}

#' Map genomic positions to display x (1..W) of the displayed pieces.
#' @param pieces data.frame(start, end) of the display, any order; strand "-" displays 3' -> 5' genomic order reversed
#' @return list(x = display x or NA, inside, gap = genomic gap index (0 = left of all, n = right of all),
#'  boundary = display x between the two pieces around a gap (NA outside), side = -1 / +1 display side when outside)
#' @noRd
junction_map_positions <- function(g, pieces, strand = "+") {
  o <- order(pieces$start)
  st <- pieces$start[o]; en <- pieces$end[o]; w <- en - st + 1L
  n <- length(st)
  minus <- identical(strand, "-")
  disp_order <- if (minus) rev(seq_len(n)) else seq_len(n)
  off <- numeric(n); off[disp_order] <- c(0, cumsum(w[disp_order]))[seq_len(n)]
  xpos <- function(k, gg) if (minus) off[k] + en[k] - gg + 1 else off[k] + gg - st[k] + 1
  k <- findInterval(g, st)
  inside <- k > 0L & g <= en[pmax(k, 1L)]
  x <- rep(NA_real_, length(g))
  x[inside] <- xpos(k[inside], g[inside])
  gap <- ifelse(inside, NA_integer_, k)
  boundary <- rep(NA_real_, length(g))
  mid <- !inside & k > 0L & k < n
  if (any(mid)) boundary[mid] <- (xpos(k[mid], en[k[mid]]) + xpos(k[mid] + 1L, st[k[mid] + 1L])) / 2
  side <- rep(NA_integer_, length(g))
  left <- !inside & k == 0L; right <- !inside & k == n
  side[left] <- if (minus) 1L else -1L
  side[right] <- if (minus) -1L else 1L
  list(x = x, inside = inside, gap = gap, boundary = boundary, side = side, width = sum(w))
}

#' Classify junctions into the four transcript-view glyphs.
#'
#' Donor / acceptor = the exonic bases flanking the intron (start - 1, end + 1).
#' @param x junction rows (start, end = intron, 1-based)
#' @param pieces displayed genomic pieces, data.frame(start, end)
#' @return data.table: row (in x), glyph (stem / arc / hook / hook_stem / exit / hidden), x0, x1 (display x of the
#'  glyph's start and head), side (exits), other (genomic coordinate of the undisplayed end)
#' @noRd
junction_to_tx_glyphs <- function(x, pieces, strand = "+") {
  n <- nrow(x)
  out <- data.table::data.table(row = seq_len(n), glyph = rep("hidden", n), x0 = NA_real_, x1 = NA_real_,
                                side = NA_integer_, other = NA_real_)
  if (!n) return(out)
  L <- junction_map_positions(x$start - 1, pieces, strand)
  R <- junction_map_positions(x$end + 1, pieces, strand)
  W <- L$width
  both <- L$inside & R$inside
  stem <- both & abs(L$x - R$x) == 1
  arc <- both & !stem
  out$glyph[stem] <- "stem"; out$x0[stem] <- out$x1[stem] <- (L$x[stem] + R$x[stem]) / 2
  out$glyph[arc] <- "arc"; out$x0[arc] <- pmin(L$x[arc], R$x[arc]); out$x1[arc] <- pmax(L$x[arc], R$x[arc])
  one <- xor(L$inside, R$inside)
  if (any(one)) {
    i <- which(one)
    useL <- L$inside[i]
    xm <- ifelse(useL, L$x[i], R$x[i])
    b <- ifelse(useL, R$boundary[i], L$boundary[i])
    sd <- ifelse(useL, R$side[i], L$side[i])
    out$other[i] <- ifelse(useL, x$end[i] + 1, x$start[i] - 1)
    hk <- !is.na(b)
    hs <- hk & abs(xm - b) <= 0.5
    out$glyph[i[hs]] <- "hook_stem"; out$x0[i[hs]] <- out$x1[i[hs]] <- b[hs]
    h <- hk & !hs
    out$glyph[i[h]] <- "hook"; out$x0[i[h]] <- xm[h]; out$x1[i[h]] <- b[h]
    ex <- !hk
    len <- 0.12 * W
    out$glyph[i[ex]] <- "exit"; out$x0[i[ex]] <- xm[ex]; out$side[i[ex]] <- sd[ex]
    out$x1[i[ex]] <- pmin(pmax(xm[ex] + sd[ex] * len, 1), W)
  }
  out
}

#' Support column for a source: unique reads (study) or libraries (collection).
#' @noRd
junction_support <- function(x, source) {
  as.numeric(if (identical(source, "collection")) x$n_libraries else x$unique_reads)
}

#' Filter junctions by preset (DESIGN.md table), strand and the 1\% relative floor for novel ones.
#' @param n_runs libraries behind the table (collection library rule: max(5, 0.5\%))
#' @return list(x = kept rows, hidden = number dropped)
#' @noRd
junction_filter <- function(x, preset = c("default", "strict", "all"), source = "study", strand = "+",
                            n_runs = 0L) {
  preset <- match.arg(preset)
  if (!nrow(x)) return(list(x = x, hidden = 0L))
  type <- as.character(x$type)
  st <- as.character(x$strand)
  u <- as.numeric(x$unique_reads); nl <- as.numeric(x$n_libraries); ov <- as.numeric(x$max_overhang)
  coll <- identical(source, "collection")
  lib_min <- function(k) if (coll) max(5, 0.005 * n_runs) else k
  ann <- type == "annotated"; can <- type == "novel_canonical"; non <- type == "novel_noncanonical"
  read_ok <- function(k) if (coll) TRUE else u >= k
  keep <- switch(preset,
    strict = (ann & (if (coll) nl >= 1 else u >= 3)) | (can & read_ok(10) & nl >= lib_min(3) & ov >= 12),
    default = (ann & (if (coll) nl >= 1 else u >= 1)) | (can & read_ok(3) & nl >= lib_min(2) & ov >= 10),
    all = (ann & (if (coll) nl >= 1 else u >= 1)) | (can & (if (coll) nl >= 1 else u >= 1)) |
      (non & read_ok(3) & nl >= lib_min(2) & ov >= 12))
  if (!is.null(strand) && strand %in% c("+", "-"))
    keep <- keep & (st == strand | (st == "*" & preset == "all"))
  keep[is.na(keep)] <- FALSE
  s <- junction_support(x, source)
  if (any(keep)) {
    floor <- 0.01 * max(s[keep])
    keep <- keep & (ann | s >= floor)
  }
  list(x = x[keep], hidden = sum(!keep))
}

#' Keep the strongest glyphs; stems of the shown transcript always stay.
#' @noRd
junction_cap <- function(g, support, n_max) {
  if (nrow(g) <= n_max) return(g)
  own <- g$glyph == "stem"
  ord <- order(-support)
  rest <- ord[!own[ord]]
  keep <- c(which(own), utils::head(rest, max(0L, n_max - sum(own))))
  g[sort(keep)]
}

#' Points of one glyph polyline (arc: full; hook / exit: rising half).
#' @noRd
junction_glyph_xy <- function(glyph, x0, x1, h, nv = 17L) {
  if (glyph %in% c("stem", "hook_stem")) return(list(x = c(x0, x0), y = c(0, h)))
  t <- seq(0, 1, length.out = nv)
  u <- if (glyph == "arc") t else t / 2
  list(x = x0 + (x1 - x0) * t, y = h * sin(pi * u)^0.75)
}

junction_motif_name <- function(m) {
  c("non-canonical", "GT/AG", "CT/AC", "GC/AG", "CT/GC", "AT/AC", "GT/AT")[pmin(pmax(as.integer(m), 0L), 6L) + 1L]
}

#' Plotly traces of the junction row: one line trace per class, one head trace (hover), one label trace.
#' The number of traces does not depend on the number of junctions (at most 6).
#' @param x junction rows, g glyph table (rows of x in g$row), support numeric (per row of g)
#' @noRd
junction_traces <- function(x, g, support, source = "study", n_runs = 0L, is_cellphone = FALSE,
                            chr = "", n_labels = if (isTRUE(is_cellphone)) 3L else 8L) {
  if (!nrow(g)) return(list())
  cols <- junction_classes()
  xr <- x[g$row]
  cls <- ifelse(g$glyph == "stem", "own", as.character(xr$type))
  h <- log10(1 + support)
  nv <- if (isTRUE(is_cellphone)) 9L else 17L
  traces <- list()
  for (cl in names(cols)) {
    sel <- which(cls == cl)
    if (!length(sel)) next
    xy <- lapply(sel, function(i) {
      p <- junction_glyph_xy(g$glyph[i], g$x0[i], g$x1[i], h[i], nv)
      list(x = c(p$x, NA), y = c(p$y, NA))
    })
    traces[[length(traces) + 1L]] <- list(
      type = "scatter", mode = "lines", x = I(unlist(lapply(xy, `[[`, "x"))), y = I(unlist(lapply(xy, `[[`, "y"))),
      connectgaps = FALSE, line = list(color = unname(cols[cl]), width = 1.5), hoverinfo = "skip",
      name = junction_class_labels()[[cl]], showlegend = FALSE, xaxis = "x", yaxis = "y",
      meta = list(rc_track = "junctions"))
  }
  head_x <- ifelse(g$glyph == "arc", (g$x0 + g$x1) / 2, g$x1)
  head_y <- h  # arcs peak at the midpoint, hooks / exits rise to h at their end
  symbol <- ifelse(g$glyph %in% c("hook", "hook_stem"), "circle-open",
                   ifelse(g$glyph == "exit", ifelse(g$side < 0, "triangle-left", "triangle-right"), "circle"))
  where <- ifelse(g$glyph %in% c("hook", "hook_stem"),
                  paste0("<br>other end inside an intron of the shown transcript (", chr, ":",
                         format(g$other, big.mark = ",", scientific = FALSE, trim = TRUE), ")"),
                  ifelse(g$glyph == "exit",
                         paste0("<br>other end outside the view (", chr, ":",
                                format(g$other, big.mark = ",", scientific = FALSE, trim = TRUE), ")"), ""))
  total <- if (identical(source, "collection") && n_runs > 0) paste0(" / ", format(n_runs, big.mark = ",")) else ""
  hover <- paste0(
    "<b>", junction_class_labels()[cls], "</b><br>",
    chr, ":", format(xr$start - 1L, big.mark = ",", scientific = FALSE, trim = TRUE), "-",
    format(xr$end + 1L, big.mark = ",", scientific = FALSE, trim = TRUE), " (", xr$strand, ")",
    "<br>intron: ", format(xr$end - xr$start + 1L, big.mark = ",", trim = TRUE), " nt, motif ", junction_motif_name(xr$motif),
    "<br>unique / multi reads: ", format(xr$unique_reads, big.mark = ",", trim = TRUE), " / ", format(xr$multi_reads, big.mark = ",", trim = TRUE),
    "<br>libraries: ", format(xr$n_libraries, big.mark = ",", trim = TRUE), total,
    "<br>max overhang: ", xr$max_overhang,
    "<br>donor / acceptor annotated: ", ifelse(xr$donor_annotated, "yes", "no"), " / ",
    ifelse(xr$acceptor_annotated, "yes", "no"), where)
  pc <- unname(cols[cls])
  traces[[length(traces) + 1L]] <- list(
    type = "scatter", mode = "markers", x = I(head_x), y = I(head_y),
    marker = list(color = I(pc), symbol = I(symbol), size = if (isTRUE(is_cellphone)) 9 else 7,
                  line = list(color = I(pc), width = 1.5)),
    hovertext = I(hover), hoverinfo = "text", showlegend = FALSE, xaxis = "x", yaxis = "y",
    name = "junctions", meta = list(rc_track = "junctions"))
  top <- utils::head(order(-support), n_labels)
  traces[[length(traces) + 1L]] <- list(
    type = "scatter", mode = "text", x = I(head_x[top]), y = I(head_y[top] + 0.06 * max(h)),
    text = I(format(support[top], big.mark = ",", scientific = FALSE, trim = TRUE)),
    textposition = "top center", textfont = list(size = 10, color = I(pc[top])), hoverinfo = "skip",
    showlegend = FALSE, xaxis = "x", yaxis = "y", name = "junction labels", meta = list(rc_track = "junctions"))
  traces
}

#' Displayed genomic pieces and strand of a browser display range.
#' @noRd
junction_display_pieces <- function(display_range) {
  gr <- if (is(display_range, "GRangesList")) unlist(display_range, use.names = FALSE) else display_range
  if (!length(gr)) return(NULL)
  list(chr = as.character(GenomicRanges::seqnames(gr))[1],
       strand = as.character(BiocGenerics::strand(gr))[1],
       pieces = data.frame(start = BiocGenerics::start(gr), end = BiocGenerics::end(gr)))
}

#' Junction data for a view: rows, glyphs, support and the note.
#' @return list or NULL (no table / nothing in view)
#' @noRd
junction_track_data <- function(store, display_range, preset = "default", source = "study",
                                is_cellphone = FALSE, n_max = NULL) {
  d <- junction_display_pieces(display_range)
  if (is.null(d) || is.null(store)) return(NULL)
  x <- junction_read_region(store, d$chr, min(d$pieces$start), max(d$pieces$end))
  if (is.null(x) || !nrow(x)) return(NULL)
  f <- junction_filter(x, preset, source, d$strand, store$n_runs)
  g <- junction_to_tx_glyphs(f$x, d$pieces, d$strand)
  not_drawn <- sum(g$glyph == "hidden")
  g <- g[g$glyph != "hidden"]
  if (is.null(n_max)) n_max <- if (isTRUE(is_cellphone)) 12L else 150L
  s <- junction_support(f$x[g$row], source)
  g2 <- junction_cap(g, s, n_max)
  capped <- nrow(g) - nrow(g2)
  list(x = f$x, g = g2, support = junction_support(f$x[g2$row], source), chr = d$chr,
       hidden = f$hidden, not_drawn = not_drawn, capped = capped, preset = preset, source = source,
       n_runs = store$n_runs)
}

#' Junction bottom panel for the controller state, NULL when off, without a table or nothing in view.
#' @noRd
junction_track_panel <- function(ctrl, df, display_range, is_cellphone = FALSE) {
  if (!isTRUE(ctrl$active)) return(NULL)
  tryCatch({
    store <- junction_store_open(junction_source_dir(df, ctrl$source %||% "study"))
    jd <- junction_track_data(store, display_range, ctrl$preset %||% "default", ctrl$source %||% "study",
                              is_cellphone)
    if (is.null(jd) || !nrow(jd$g)) return(NULL)
    junction_panel(jd, display_range, is_cellphone)
  }, error = function(e) {
    warning("Junction track: ", conditionMessage(e), call. = FALSE)
    NULL
  })
}

#' Plotly panel of junction data (explain_panel layout + log y ticks + note).
#' @noRd
junction_panel <- function(jd, display_range, is_cellphone = FALSE) {
  traces <- junction_traces(jd$x, jd$g, jd$support, jd$source, jd$n_runs, is_cellphone, jd$chr)
  hmax <- max(log10(1 + jd$support), 1)
  # the left margin is too narrow for a title: label inside the row (top left), note top right
  label <- paste0("Splice junctions (", if (identical(jd$source, "collection"))
    paste0("libraries, collection", if (jd$n_runs > 0) paste0(" of ", format(jd$n_runs, big.mark = ",")) else "")
    else "unique reads, study", ")")
  p <- explain_panel(traces, display_range, "", c(0, 1.4 * hmax))
  p$x$layout$annotations <- if (isTRUE(is_cellphone)) list() else list(list(text = label, xref = "paper", x = 0, xanchor = "left", yref = "y domain",
                                      y = 1, yanchor = "top", showarrow = FALSE,
                                      font = list(size = 10, color = "#333333")))
  ticks <- c(0, 10, 100, 1000, 10000, 1e5)
  ticks <- ticks[log10(1 + ticks) <= 1.2 * hmax]
  p$x$layout$yaxis$showticklabels <- TRUE
  p$x$layout$yaxis$tickvals <- log10(1 + ticks)
  p$x$layout$yaxis$ticktext <- c("0", "10", "100", "1k", "10k", "100k")[seq_along(ticks)]
  p$x$layout$yaxis$tickfont <- list(size = 8)
  p$x$layout$yaxis$showgrid <- TRUE
  p$x$layout$yaxis$gridcolor <- "#ececec"
  parts <- if (isTRUE(is_cellphone)) {  # phone: no title, one short note
    c("Junctions", if (jd$hidden + jd$capped > 0) paste0(jd$hidden + jd$capped, " hidden"))
  } else c(if (jd$hidden > 0) paste0(format(jd$hidden, big.mark = ","), " low-support hidden (", jd$preset, ")"),
           if (jd$capped > 0) paste0(jd$capped, " weaker not drawn (top ", nrow(jd$g), ")"),
           if (jd$not_drawn > 0) paste0(jd$not_drawn, " outside shown exons"))
  if (length(parts)) {
    p$x$layout$annotations <- c(p$x$layout$annotations, list(list(
      text = paste(parts, collapse = "; "), xref = "paper", x = 1, xanchor = "right",
      yref = "y domain", y = 1, yanchor = "top", showarrow = FALSE, font = list(size = 9, color = "#666666"))))
  }
  p
}

#' Controller snapshot of the junction inputs (NULL when off).
#' @noRd
junction_controller <- function(input) {
  if (!isTRUE(browser_input_or_default(input, "junction_track", FALSE))) return(NULL)
  list(active = TRUE,
       source = match.arg(browser_input_or_default(input, "junction_source", "study"), c("study", "collection")),
       preset = match.arg(browser_input_or_default(input, "junction_preset", "default"),
                          c("default", "strict", "all")))
}

#' Cache-key part of the junction inputs: NULL when off, so default hashes are unchanged.
#' @noRd
junction_track_hash <- function(input) {
  ctrl <- junction_controller(input)
  if (is.null(ctrl)) return(NULL)
  paste("junctions", ctrl$source, ctrl$preset, sep = ":")
}

#' Colour key of the junction track (HTML, under the checkbox; no legend in the plot).
#' @noRd
junction_legend_ui <- function() {
  cols <- junction_classes(); labs <- junction_class_labels()
  items <- lapply(names(cols), function(s) tags$span(
    style = "display:inline-block; margin-right:8px; white-space:nowrap;",
    tags$span(style = paste0("display:inline-block; width:14px; height:3px; margin-right:3px; ",
                             "vertical-align:middle; background:", cols[[s]], ";")), labs[[s]]))
  tags$div(class = "junction-legend", style = "font-size:12px;", items, tags$br(),
           tags$small("Stem = junction of the shown transcript; arc = both ends in shown exons; ",
                      "open circle = other end in an intron; ◂ ▸ = other end outside the view. ",
                      "Height = log10(1 + unique reads) (study) or libraries (collection)."))
}

#' Settings UI of the junction track.
#' @noRd
junction_setting_ui <- function(ns) {
  tagList(
    checkboxInput(ns("junction_track"), "Splice junctions (STAR)", rc_junction_track_default()),
    conditionalPanel(sprintf("input['%s'] == true", ns("junction_track")),
      radioButtons(ns("junction_source"), "Source", choices = c("Study" = "study", "Collection" = "collection"),
                   selected = "study", inline = TRUE),
      radioButtons(ns("junction_preset"), "Filter", choices = c("Default" = "default", "Strict" = "strict",
                                                                "All" = "all"),
                   selected = "default", inline = TRUE),
      junction_legend_ui()))
}
