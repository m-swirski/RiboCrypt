# Motif row of the ortholog view (Håkon 2026-12-11): built-in conserved motifs + custom motif drawer

xbp1u_human <- paste0("MVVVAAAPNPADGTPKVLLLSGQPASAAGAPAGQALPLMVPAQRGASPEAASGGLPQARKRQRLTHLSPEEKALRRKLKNRVAAQTARDRKKARMSELEQQVVDLEEENQKLLL",
                      "ENQLLREKTHGLVVENQELRQRLGMDALVAEEEAEAKGNEVRPVAGSAESAALRLRAPLQQVQAQLSPLQNISPWILAVLTLQIQSLISCWAFWTTWTQSCSSNALPQSLPAWRSSQ",
                      "RSTQKDPVPYQPPFLCQWGRHQPSWKPLMN")

test_that("built-in table has the XBP1u arrest peptide with a source, consistent with its coordinates", {
  k <- ortholog_known_motifs()
  expect_true(all(c("motif_id", "organism", "gene_symbol", "peptide", "start_aa", "end_aa", "marker_aa", "label", "pmids") %in% names(k)))
  expect_true(all(nzchar(k$pmids)))
  x <- k[motif_id == "XBP1u_AP"]
  expect_identical(nrow(x), 1L)
  expect_identical(substr(xbp1u_human, x$start_aa, x$end_aa), x$peptide)
  expect_identical(substr(xbp1u_human, x$marker_aa, x$marker_aa), "M")
  # every peptide spans its coordinates
  with_pep <- k[nzchar(peptide)]
  expect_equal(nchar(with_pep$peptide), with_pep$end_aa - with_pep$start_aa + 1L)
})

test_that("peptide search: exact, then with few mismatches (orthologs), else NA", {
  expect_identical(ortholog_find_peptide("KDPVPYQPPFLCQWGRHQPSWKPLMN", xbp1u_human), 236L)
  mouse_like <- sub("KDPVPYQPPFLCQWGRHQPSWKPLMN", "KDLVPYQPPFLCQWGPHQPSWKPLMN", xbp1u_human)
  expect_identical(ortholog_find_peptide("KDPVPYQPPFLCQWGRHQPSWKPLMN", mouse_like), 236L)
  expect_true(is.na(ortholog_find_peptide("KDPVPYQPPFLCQWGRHQPSWKPLMN", mouse_like, max_mismatch_frac = 0)))
  expect_true(is.na(ortholog_find_peptide("WWWWWWWWWW", xbp1u_human)))
  expect_true(is.na(ortholog_find_peptide("", xbp1u_human)))
})

test_that("custom motif lines: ranges, single codons, peptides, markers, colours; bad lines reported", {
  p <- ortholog_motif_parse("236-261 arrest peptide @260\n# comment\n10 one codon #123456\nPPFLCQWG my motif\n1,000..1,010 commas\nnonsense here\n20-10 backwards")
  m <- p$motifs
  expect_identical(m$start, c(236L, 10L, NA, 1000L))
  expect_identical(m$end, c(261L, 10L, NA, 1010L))
  expect_identical(m$marker, c(260L, NA, NA, NA))
  expect_identical(m$label, c("arrest peptide", "one codon", "my motif", "commas"))
  expect_identical(m$color[2], "#123456")
  expect_identical(m$peptide[3], "PPFLCQWG")
  expect_identical(p$bad, c("nonsense here", "20-10 backwards"))
  expect_identical(nrow(ortholog_motif_parse("")$motifs), 0L)
  expect_identical(nrow(ortholog_motif_parse(NULL)$motifs), 0L)
})

test_that("resolve: built-in motifs follow the gene (any species), custom motifs are placed, absent ones are noted", {
  ref <- list(organism = "Homo sapiens", symbol = "XBP1", tx_id = "TXU", protein = xbp1u_human, n_codons = 262L)
  r <- ortholog_motifs_resolve(ref)
  expect_identical(r$start, 236L); expect_identical(r$end, 261L); expect_identical(r$marker, 260L)
  expect_identical(r$marker_label, "pause, P site M260"); expect_identical(r$source, "built-in")
  expect_length(ortholog_motifs_resolve(ref, builtin = FALSE)$start, 0L)
  # mouse ortholog (lower-case symbol, a few substitutions)
  mouse <- list(organism = "Mus musculus", symbol = "Xbp1", tx_id = "TXM",
                protein = paste0("MSF", sub("KDPVPYQPPFLCQWGRHQPSWKPLMN", "KDLVPYQPPFLCQWGPHQPSWKPLMN", xbp1u_human)))
  rm <- ortholog_motifs_resolve(mouse)
  expect_identical(rm$start, 239L); expect_identical(rm$marker, 263L); expect_match(rm$marker_label, "M263$")
  # XBP1s (other C-terminus): no box, a note names the isoform that has it
  xbp1s <- list(organism = "Homo sapiens", symbol = "XBP1", tx_id = "TXS", protein = substr(xbp1u_human, 1, 200))
  rs <- ortholog_motifs_resolve(xbp1s, other_loci = list(TXU = list(protein = xbp1u_human)))
  expect_identical(nrow(rs), 0L)
  expect_match(attr(rs, "missing"), "arrest peptide: not on TXS \\(on TXU\\)")
  expect_match(as.character(ortholog_motif_note(rs)), "Choose that isoform")
  expect_null(ortholog_motif_note(r))
  # other genes: nothing built in
  expect_identical(nrow(ortholog_motifs_resolve(list(symbol = "ACTB", protein = "MDDDIAALVVDNGSGMCK"))), 0L)
  # custom
  cm <- ortholog_motif_parse("5-9 box A @7\nGRHQPSW box B\nAAAAAAAAAAAAAAAAAAAAA absent")$motifs
  rc <- ortholog_motifs_resolve(ref, cm, builtin = FALSE)
  expect_identical(rc$start, c(5L, 250L)); expect_identical(rc$end, c(9L, 256L)); expect_identical(rc$marker, c(7L, NA))
  expect_match(attr(rc, "missing"), "absent: peptide")
})

test_that("motif lanes: overlapping boxes go to separate lanes", {
  expect_identical(ortholog_motif_lanes(c(1, 5, 20), c(10, 12, 30)), c(1L, 2L, 1L))
  expect_identical(ortholog_motif_lanes(integer(), integer()), integer())
})

test_that("ortholog_plot draws the motif row on top (box, label, marker), SVG only", {
  axis <- ortholog_ref_axis(30L, 2L)
  counts <- data.table::data.table(codon = axis$codon, f0 = 1, f1 = 0, f2 = 0, total = 1)
  tracks <- ortholog_track(axis, counts, n_codons = 30L, species = "Homo sapiens", modality = "RFP")
  data <- list(tracks = tracks, species = "Homo sapiens", stops = c(`Homo sapiens` = 30L), alignments = list(),
               ref = list(tx_id = "TX1"))
  mot <- ortholog_motifs_resolve(list(symbol = "G", tx_id = "TX1", protein = strrep("A", 30)),
                                 ortholog_motif_parse("20-28 arrest peptide @27")$motifs, builtin = FALSE)
  base <- ortholog_plot(data)
  fig <- ortholog_plot(data, motifs = mot)
  expect_gt(fig$height, base$height)
  b <- plotly::plotly_build(fig)$x
  metas <- vapply(b$data, function(t) as.character(t$meta$rc_ortholog %||% ""), character(1))
  box <- b$data[[which(metas == "motif")]]
  expect_equal(range(unlist(box$x)), c(19.5, 28.5))
  expect_identical(box$fill, "toself")
  expect_true(any(vapply(b$data, function(t) identical(t$text, "arrest peptide"), logical(1))))
  expect_true(any(vapply(b$data, function(t) identical(t$marker$symbol, "triangle-down"), logical(1))))
  expect_false(any(vapply(b$data, function(t) identical(t$type, "scattergl"), logical(1))))
  # the motif row is the top panel
  expect_identical(as.character(b$layout$yaxis$ticktext), "Motifs")
  # nothing to show: no row
  expect_identical(ortholog_plot(data, motifs = ortholog_motifs_resolve(list(symbol = "G", protein = "AAA")))$height, base$height)
})

test_that("built-in motifs: peptides checked against the annotated proteins (2026-12-11)", {
  k <- ortholog_known_motifs()
  # annotated proteins of the app references (SecM AAC73208, TnaC AAC76730, MifM CAE01460, CGS1 AT3G01120.1 prefix)
  prot <- list(SecM_AS = paste0("VSGILTRWRQFGKRYFWPHLLLGMVAASLGLPALSNAAEPNAPAKATTRNHEPSAKVNFGQLALLEANTRRPNSNYSVDYWHQHAIRTVIRH",
                                "LSFAMAPQTLPVAEESLPLQAQHLALLDTLSALLTQEGTPSEKGYRIDYAHFTPQAKFSTPVWISQAQGIRAGPQRLT"),
               TnaC_AP = "MNILHICVTSKWFNIDNKIVDHRP",
               MifM_AS = "MTMFVESINDVLFLVDFFTIILPALTAIGIAFLLRECRAGEQWKSKRTDEHQTVFHINRTDFLIIIYHRITTWIRKVFRMNSPVNDEEDAGSLLL",
               CGS1_MTO1 = "MAVSSFQCPTIFSSSSISGFQCRSDPDLVGSPVGGSSRRRVHASAGISSSFTGDAGLSSRILRFPPNFVRQLSIKARRNCSNIGVAQIVAAKWSNNPSS")
  for (id in names(prot)) {
    x <- k[motif_id == id]
    expect_identical(ortholog_find_peptide(x$peptide, prot[[id]], 0), x$start_aa, info = id)
  }
  expect_identical(substr(prot$SecM_AS, 165, 165), "G")
  expect_identical(substr(prot$MifM_AS, 89, 89), "D")
  expect_identical(substr(prot$CGS1_MTO1, 94, 94), "S")
})
