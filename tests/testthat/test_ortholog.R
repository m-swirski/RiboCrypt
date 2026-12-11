library(data.table)

test_that("ortholog_species_table keeps organisms with an RFP merged track", {
  exps <- c("all_merged-Homo_sapiens", "all_merged-Homo_sapiens_RNA", "all_merged-Homo_sapiens_disome",
            "all_merged-Homo_sapiens_noinit", "all_merged-Rattus_norvegicus_disome", "all_samples-Mus_musculus",
            "all_merged-Mus_musculus")
  orgs <- c("Homo sapiens", "Homo sapiens", "Homo sapiens", "Homo sapiens", "Rattus norvegicus",
            "Mus musculus", "Mus musculus")
  sp <- ortholog_species_table(exps, orgs)
  expect_equal(sort(unique(sp$organism)), c("Homo sapiens", "Mus musculus"))
  expect_equal(sp[organism == "Homo sapiens"]$modality, c("disome", "RFP", "RNA"))
  expect_false(any(grepl("noinit", sp$experiment)))
})

test_that("ortholog_read_table is symmetric and validates columns", {
  tab <- data.frame(organism_1 = "Homo sapiens", gene_1 = "ENSG1", organism_2 = "Mus_musculus",
                    gene_2 = "ensmusg1", type = "one2one")
  t <- ortholog_read_table(tab)
  expect_equal(nrow(t), 2L)
  expect_true(all(c("homo_sapiens", "mus_musculus") %in% t$organism_a))
  expect_equal(t[organism_a == "mus_musculus"]$gene_b, "ENSG1")
  expect_null(ortholog_read_table(NULL))
  expect_error(ortholog_read_table(data.frame(a = 1)), "organism_1")
})

test_that("ortholog_candidate_genes uses the table first, then the symbol", {
  genes <- data.table(gene_id = c("M1", "M2", "M3"), symbol = c("Xbp1", "Atf4", NA))
  by_symbol <- ortholog_candidate_genes("H1", "XBP1", "Homo sapiens", "Mus musculus", genes)
  expect_equal(by_symbol$gene_id, "M1")
  expect_equal(by_symbol$source, "same symbol")
  tab <- ortholog_read_table(data.frame(organism_1 = "Homo sapiens", gene_1 = "H1",
                                        organism_2 = "Mus musculus", gene_2 = "M3"))
  by_table <- ortholog_candidate_genes("H1", "XBP1", "Homo sapiens", "Mus musculus", genes, tab)
  expect_equal(by_table$gene_id, "M3")
  expect_equal(by_table$source, "ortholog table")
  none <- ortholog_candidate_genes("H9", NA, "Homo sapiens", "Mus musculus", genes, tab)
  expect_equal(nrow(none), 0L)
})

test_that("ortholog_candidate_genes goes through a human/mouse hub when the pair is not in the table", {
  tab <- ortholog_read_table(data.frame(
    organism_1 = c("Homo sapiens", "Homo sapiens"), gene_1 = c("H1", "H1"),
    organism_2 = c("Gorilla gorilla", "Macaca mulatta"), gene_2 = c("ATF4", "ENSMMU1"),
    type = c("ortholog_one2one", "ortholog_one2one")))
  mac <- data.table(gene_id = c("ENSMMU1", "ENSMMU2"), symbol = NA_character_)
  r <- ortholog_candidate_genes("ATF4", NA, "Gorilla gorilla", "Macaca mulatta", mac, tab)
  expect_equal(r$gene_id, "ENSMMU1")
  expect_match(r$source, "via homo_sapiens")
  expect_equal(r$type, "ortholog_one2one")
  # direct pair still wins, and an unknown gene stays empty
  expect_equal(ortholog_candidate_genes("H1", NA, "Homo sapiens", "Macaca mulatta", mac, tab)$source, "ortholog table")
  expect_equal(nrow(ortholog_candidate_genes("NOPE", NA, "Gorilla gorilla", "Macaca mulatta", mac, tab)), 0L)
})

test_that("ortholog_merge_short_introns merges only short introns, keeps tx order", {
  gr <- GenomicRanges::GRanges("1", IRanges::IRanges(c(300, 200, 100), c(350, 273, 150)), strand = "-")
  grl <- GenomicRanges::GRangesList(tx1 = gr)
  expect_identical(ortholog_merge_short_introns(grl, 0L), grl)
  m <- ortholog_merge_short_introns(grl, 30L)[[1]]
  expect_equal(GenomicRanges::start(m), c(200, 100))
  expect_equal(GenomicRanges::end(m), c(350, 150))
  expect_equal(names(ortholog_merge_short_introns(grl, 30L)), "tx1")
})

test_that("ORF end and translation", {
  seq <- "GGATGAAATTTTGACCC"
  expect_equal(ortholog_orf_end(seq, 3L), 14L)
  expect_equal(ortholog_translate(seq, 3L, 14L), "MKF")
  expect_equal(ortholog_orf_end("ATGAAAT", 1L), 6L)
})

test_that("alignment map classes, axis and summary", {
  blosum <- matrix(-1, 4, 4, dimnames = list(c("M", "K", "R", "X"), c("M", "K", "R", "X")))
  diag(blosum) <- 5; blosum["K", "R"] <- blosum["R", "K"] <- 2
  a <- c("M", "K", "-", "K", "L")
  b <- c("M", "R", "G", "K", "-")
  map <- ortholog_alignment_map(a, b, blosum)
  expect_equal(map$class, c("identical", "similar", "gap", "identical", "gap"))
  expect_equal(map$ref_codon, c(1L, 2L, NA, 3L, 4L))
  expect_equal(map$target_codon, c(1L, 2L, 3L, 4L, NA))
  s <- ortholog_alignment_summary(map)
  expect_equal(s$aligned, 3L)
  expect_equal(s$insertions_dropped, 1L)
  expect_equal(s$identity, 2 / 3)
  expect_false(s$weak)
  # target has 4 aa + stop = 5 codons; insertion (codon 3) dropped; stop appended after codon 4
  axis <- ortholog_target_axis(map, n_codons = 5L, flank = 2L)
  expect_equal(axis$codon, c(-1L, 0L, 1L, 2L, 4L, 5L, 6L, 7L))
  expect_equal(axis$x, c(-1L, 0L, 1L, 2L, 3L, 4L, 5L, 6L))
  expect_equal(axis$aligned, c(FALSE, FALSE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_false(anyDuplicated(axis$x) > 0)
  expect_equal(ortholog_ref_axis(3L, 1L)$x, 0:4)
  empty <- ortholog_target_axis(ortholog_alignment_map(c("M", "-"), c("-", "K"), blosum), 2L, 1L)
  expect_equal(nrow(empty), 0L)
})

test_that("codon counts split frames and mark off-transcript codons NA", {
  cov <- c(1, 1, 5, 0, 0, 2, 3, 1, 0, 4)  # cds starts at nt 3
  cc <- ortholog_codon_counts(cov, 3L, c(0L, 1L, 2L, 3L))
  expect_equal(cc$f0, c(NA, 5, 2, 0))
  expect_equal(cc$f2, c(1, 0, 1, NA))
  expect_equal(cc$total, c(NA, 5, 6, NA))
})

test_that("tracks are scaled to the max CDS codon and plotted", {
  axis <- ortholog_ref_axis(3L, 1L)
  counts <- data.table(codon = 0:4, f0 = c(9, 1, 2, 4, 50), f1 = 0, f2 = 0, total = c(9, 1, 2, 4, 50))
  tr <- ortholog_track(axis, counts, n_codons = 3L, species = "Homo sapiens", modality = "RFP")
  expect_equal(tr$scaled, c(9, 1, 2, 4, 50) / 4)
  expect_equal(tr$value, sqrt(tr$scaled))
  tr2 <- copy(tr)[, `:=`(species = "Mus musculus", x = x + 0L)][codon == 2, total := NA]
  tracks <- rbind(tr, tr2)
  h <- ortholog_heatmap_matrix(tracks, "Mus musculus", -1:5)
  expect_equal(dim(h$z), c(1L, 7L))
  expect_true(is.na(h$z[1, "2"]))
  expect_equal(h$text[1, "2"], "no aligned residue")
  map <- data.table(ref_codon = c(1L, 2L, NA, 3L), class = c("identical", "similar", "gap", "gap"))
  z <- ortholog_identity_matrix(list(`Mus musculus` = list(map = map)), 0:3)
  expect_equal(unname(z[1, ]), c(NA, 3, 2, 0))
  data <- list(tracks = tracks, species = c("Homo sapiens", "Mus musculus"),
               stops = c(`Homo sapiens` = 3L, `Mus musculus` = 3L),
               alignments = list(`Mus musculus` = list(map = map)), ref = list(tx_id = "TX1"))
  fig <- ortholog_plot(data, frames = TRUE)
  built <- plotly::plotly_build(fig)
  types <- vapply(built$x$data, function(t) t$type %||% "", character(1))
  expect_true(all(c("heatmap", "bar", "scatter") %in% types))
  expect_false(any(types == "scattergl"))
  expect_gt(fig$height, ortholog_plot(data, is_cellphone = TRUE)$height)
})

test_that("global protein alignment (pwalign) and bounded cache", {
  skip_if_not_installed("pwalign")
  al <- ortholog_align("MKTAYIAKQRQISFVKSHFSRQ", "MKTAYIAKQRQISFVKSHFSRQ")
  expect_true(all(al$map$class == "identical"))
  al2 <- ortholog_align("MKTAYIAKQRQISFVKSHFSRQ", "MKTAYIAKQISFVKSHFSRQLE")
  s <- ortholog_alignment_summary(al2$map)
  expect_gt(s$identity, 0.8)
  sc <- ortholog_align_scores("MKTAYIAKQRQ", c("MKTAYIAKQRQ", "GGGGGGG"))
  expect_gt(sc[1], sc[2])
  n <- 0L
  f <- function() { n <<- n + 1L; n }
  expect_equal(ortholog_cached(list("test_ortholog", 1), f), 1L)
  expect_equal(ortholog_cached(list("test_ortholog", 1), f), 1L)
  for (i in 1:5) ortholog_cached(list("test_ortholog_fill", i), f, max_items = 3L)
  expect_lte(sum(rc_mem_info()$store == "ortholog"), 3L)
})

test_that("ortholog routes through kingdom hubs (two legs) and labels the table source", {
  tab <- ortholog_read_table(data.frame(
    organism_1 = c("Saccharomyces paradoxus", "Saccharomyces cerevisiae", "Homo sapiens"),
    gene_1 = c("SPAR_TDH3", "YGR192C", "ENSG00000111640"),
    organism_2 = c("Saccharomyces cerevisiae", "Homo sapiens", "Gorilla gorilla"),
    gene_2 = c("YGR192C", "ENSG00000111640", "GAPDH"),
    type = c("rbh", "rbh", "ortholog_one2one"),
    source = c("DIAMOND-RBH-saccharomyces_cerevisiae", "DIAMOND-RBH-saccharomyces_cerevisiae", "Compara116")))
  gor <- data.table(gene_id = c("GAPDH", "ATF4"), symbol = c("GAPDH", "ATF4"))
  r <- ortholog_candidate_genes("SPAR_TDH3", NA, "Saccharomyces paradoxus", "Gorilla gorilla", gor, tab)
  expect_equal(r$gene_id, "GAPDH")
  expect_match(r$source, "via saccharomyces_cerevisiae -> homo_sapiens")
  expect_match(r$source, "Compara116")
  d <- ortholog_candidate_genes("ENSG00000111640", NA, "Homo sapiens", "Gorilla gorilla", gor, tab)
  expect_equal(d$source, "ortholog table: Compara116")
  op <- options(RiboCrypt.ortholog_hubs = "homo_sapiens"); on.exit(options(op))
  expect_equal(nrow(ortholog_candidate_genes("SPAR_TDH3", NA, "Saccharomyces paradoxus", "Gorilla gorilla", gor, tab)), 0L)
})

test_that("same-symbol fallback needs the same kingdom and no table pair", {
  yeast <- data.table(gene_id = c("Y1", "Y2"), symbol = c("XBP1", "HAC1"))
  expect_equal(nrow(ortholog_candidate_genes("H1", "XBP1", "Homo sapiens", "Saccharomyces cerevisiae", yeast)), 0L)
  mus <- data.table(gene_id = c("M1", "M3"), symbol = c("Xbp1", "Other"))
  r <- ortholog_candidate_genes("H1", "XBP1", "Homo sapiens", "Mus musculus", mus)
  expect_equal(r$gene_id, "M1"); expect_equal(r$source, "same symbol")
  fungi <- data.table(gene_id = "S1", symbol = "XBP1")
  expect_equal(ortholog_candidate_genes("Y9", "XBP1", "Saccharomyces cerevisiae", "Schizosaccharomyces pombe", fungi)$gene_id, "S1")
  tab <- ortholog_read_table(data.frame(organism_1 = "Homo sapiens", gene_1 = "H1",
                                        organism_2 = "Mus musculus", gene_2 = "M3"))
  r <- ortholog_candidate_genes("H1", "XBP1", "Homo sapiens", "Mus musculus", mus, tab)
  expect_equal(r$gene_id, "M3"); expect_equal(r$source, "ortholog table")
  tab2 <- ortholog_read_table(data.frame(organism_1 = "Homo sapiens", gene_1 = "H1",
                                         organism_2 = "Saccharomyces cerevisiae", gene_2 = "Y2"))
  expect_equal(ortholog_candidate_genes("H1", "XBP1", "Homo sapiens", "Saccharomyces cerevisiae", yeast, tab2)$gene_id, "Y2")
})

test_that("design pass: Update plot on top, sidebar blocks keep every input id; the alignment table is not behind the has_view panel", {
  ui <- as.character(ortholog_ui("ortholog"))
  for (id in c("ref_organism", "gene", "ref_tx", "targets", "add_all", "clear_targets", "min_rfp", "only_orthologs",
               "modalities", "flank", "retain_introns", "frames", "go", "target_summary", "target_choices", "plot_ui", "summary", "download"))
    expect_match(ui, sprintf('id="ortholog-%s"', id), fixed = TRUE, label = id)
  pos <- function(x) regexpr(x, ui, fixed = TRUE)[1]
  ord <- c(pos('id="ortholog-go"'), pos('rc-ortholog-block-ref"'), pos('id="ortholog-ref_tx"'), pos('rc-ortholog-block-compare"'), pos('id="ortholog-targets"'),
           pos('id="ortholog-target_choices"'), pos('rc-ortholog-block-tracks"'), pos('id="ortholog-modalities"'))
  expect_true(all(ord > 0)); expect_false(is.unsorted(ord))
  # view_data() is bindEvent(ignoreInit = TRUE): the table must read it before the first plot request, so it may not sit
  # inside the conditional panel (hidden outputs are suspended; the first plot stayed empty)
  expect_gt(pos('data-display-if="output.has_view"'), 0)
  panel <- substr(ui, pos('data-display-if="output.has_view"'), pos('id="ortholog-download"'))
  expect_false(grepl('id="ortholog-summary"', panel, fixed = TRUE))
  expect_lt(pos('id="ortholog-download"'), pos('id="ortholog-summary"'))
})

test_that("ortholog_plot: pixel sizing; compact rows are at least 20 px with small gaps; phones label rows and have no colour bar", {
  axis <- ortholog_ref_axis(3L, 1L)
  counts <- data.table(codon = 0:4, f0 = c(9, 1, 2, 4, 50), f1 = 0, f2 = 0, total = c(9, 1, 2, 4, 50))
  sp <- c("Homo sapiens", paste("Aaa", paste0("b", letters[1:11])))
  tracks <- data.table::rbindlist(lapply(sp, function(s) ortholog_track(axis, counts, 3L, s, "RFP")))
  map <- data.table(ref_codon = 1:3, class = "identical")
  data <- list(tracks = tracks, species = sp, stops = stats::setNames(rep(3L, length(sp)), sp),
               alignments = stats::setNames(rep(list(list(map = map)), 11), sp[-1]), ref = list(tx_id = "TX1"))
  fig <- ortholog_plot(data)
  b <- plotly::plotly_build(fig)$x
  axes <- b$layout[grep("^yaxis", names(b$layout))]
  dom <- do.call(rbind, lapply(axes, function(a) unlist(a$domain)))
  area <- fig$height - b$layout$margin$t - b$layout$margin$b
  h <- sort((dom[, 2] - dom[, 1]) * area)
  expect_equal(nrow(dom), 13L)                                 # 12 species + identity strip
  expect_true(all(h[1:12] >= 20))                              # every one-track panel
  gaps <- diff(sort(c(dom[, 1], dom[, 2])))[seq(2, 2 * nrow(dom) - 1, by = 2)] * area
  expect_true(all(gaps > 3 & gaps < 12))
  expect_identical(as.character(b$layout$yaxis$ticktext), "<i>H. sapiens</i> RFP")
  phone <- plotly::plotly_build(ortholog_plot(data, is_cellphone = TRUE))$x
  expect_false(any(vapply(phone$data, function(t) isTRUE(t$showscale), logical(1))))
  few <- utils::modifyList(data, list(species = sp[1:2], alignments = data$alignments[1]))
  few$tracks <- tracks[species %in% sp[1:2]]
  expect_identical(as.character(plotly::plotly_build(ortholog_plot(few))$x$layout$yaxis$ticktext), "RFP")                  # desktop: rotated title
  expect_match(plotly::plotly_build(ortholog_plot(few, is_cellphone = TRUE))$x$layout$yaxis$ticktext, "H. sapiens")
})
