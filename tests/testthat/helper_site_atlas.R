# Synthetic site atlas products (stop_atlas / tis_atlas, version 2 schema) with known answers; no server data.

sa_toy_design <- function(n_studies = 3L, groups = c("ctrl", "drug"), reps = 2L) {
  d <- data.table::CJ(study = paste0("PRJ", seq_len(n_studies)), group = groups, rep = seq_len(reps))
  d[, Run := sprintf("SRR%03d", .I)]
  d[]
}

# pause: TAA 2, TAG 2.25, TGA 2.5 (log2), +0.3 in group "drug"; leakage 1 % everywhere, 3 % for TGA_C
sa_toy_stop <- function(dir, organism = "Homo sapiens", design = sa_toy_design(), version = site_atlas_version()) {
  key <- codon_atlas_org_key(organism)
  cls <- stop_atlas_classes()
  pos <- site_atlas_position_columns(-60:59)
  rows <- data.table::CJ(Run = design$Run, class = cls$class, sorted = FALSE)
  rows[, stop := sub("_.*", "", class)]
  rows[, pause := c(TAA = 2, TAG = 2.25, TGA = 2.5)[stop] + ifelse(design$group[match(Run, design$Run)] == "drug", 0.3, 0)]
  rows[, leak := ifelse(class == "TGA_C", 3, 1)]
  rows[, `:=`(n_g = 100, n_g_rt = 80, ncds_f0 = 2400, ncds_f1 = 800, ncds_f2 = 800, cds_f0 = 24000, cds_f1 = 8000, cds_f2 = 8000,
              nexp_f0 = 480, nexp_f1 = 160, nexp_f2 = 160, exp_f0 = 4800, exp_f1 = 1600, exp_f2 = 1600,
              nrt_f0 = 8 + leak * 3.2, nrt_f1 = 8, nrt_f2 = 8, rt_f0 = 80 + leak * 32, rt_f1 = 80, rt_f2 = 80)]
  for (p in pos) data.table::set(rows, j = p, value = 100 / 3)       # CDS level: 1 P-site per codon and gene
  rows[, pm3 := 100 * 2^pause][, pm2 := 0][, pm1 := 0]
  for (p in site_atlas_position_columns(0:59)) data.table::set(rows, j = p, value = 0.5)
  rows[, c("stop", "pause", "leak") := NULL]
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  fst::write_fst(rows, file.path(dir, sprintf("stop_atlas_%s.fst", key)))
  fst::write_fst(cls[, .(class, stop, n4, n_genes = 100L, n_genes_rt = 80L, rt_codons = 640L)], file.path(dir, sprintf("stop_atlas_classes_%s.fst", key)))
  # genes: g1 supported in every study, g2 tested but flat, g3 too shallow, g4 supported in 2 of 4 studies
  st <- paste0("S", 1:4)
  genes <- rbind(
    data.table::data.table(gi = 1L, study = st, rt_f0 = 40, rt_f12 = 10, cds = 3000),
    data.table::data.table(gi = 2L, study = st, rt_f0 = 3, rt_f12 = 6, cds = 3000),
    data.table::data.table(gi = 3L, study = st, rt_f0 = 5, rt_f12 = 1, cds = 200),
    data.table::data.table(gi = 4L, study = st, rt_f0 = c(40, 40, 0, 1), rt_f12 = c(10, 10, 0, 2), cds = 3000))
  fst::write_fst(genes, file.path(dir, sprintf("stop_atlas_genes_%s.fst", key)))
  fst::write_fst(data.table::data.table(gi = 1:4, tx_name = paste0("ENST", 1:4), gene_id = paste0("ENSG", 1:4), symbol = c("RT1", "FLAT", "LOW", "HALF"),
                                        stop = "TGA", n4 = "C", last_codon = "AAA", rt_codons = 10L, next_stop_codon = 12L, cds_len = 900L, utr3_len = 300L),
                 file.path(dir, sprintf("stop_atlas_gene_info_%s.fst", key)))
  fst::write_fst(data.table::data.table(Run = design$Run, study = rep(st, length.out = nrow(design))),
                 file.path(dir, sprintf("stop_atlas_gene_runs_%s.fst", key)))
  saveRDS(list(id = "stop_atlas", version = version, organism = organism, collection = "all_samples-Homo_sapiens"),
          file.path(dir, ".stop_atlas.manifest.rds"))
  invisible(design)
}

# peaks (fold over background): CDS AUG 16, leader AUG 4, CUG 2, UUG 1.25, others 1; initiation libraries x4 on starts
sa_toy_tis <- function(dir, organism = "Homo sapiens", design = sa_toy_design(), version = site_atlas_version()) {
  key <- codon_atlas_org_key(organism)
  codons <- c("ATG", tis_atlas_near_cognates(), "other")
  cls <- rbind(
    data.table::data.table(class = paste0("CDS_ATG_", c("strong", "medium", "weak")), region = "CDS start", codon = "ATG",
                           kozak = c("strong", "medium", "weak"), n_sites = 1000L, n_all = 1000L),
    data.table::CJ(codon = codons, kozak = c("R", "Y"), sorted = FALSE)[, .(class = paste0("leader_", codon, "_", kozak), region = "5' leader",
                                                                             codon, kozak, n_sites = 5000L, n_all = 9000L)])
  fold <- function(class) {
    f <- rep(1, length(class))
    f[grepl("^CDS", class)] <- 16; f[grepl("leader_ATG", class)] <- 4; f[grepl("leader_CTG", class)] <- 2; f[grepl("leader_TTG", class)] <- 1.25
    f
  }
  rows <- data.table::CJ(Run = design$Run, class = cls$class, sorted = FALSE)
  rows[, n_used := 1000][, raw_0 := 500][, raw_bg := 400]
  for (p in site_atlas_position_columns(-18:17)) data.table::set(rows, j = p, value = 50)
  boost <- ifelse(design$inhibitor[match(rows$Run, design$Run)] %in% "harr" & fold(rows$class) > 1, 4, 1)
  rows[, p0 := 50 * fold(class) * boost]
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  fst::write_fst(rows, file.path(dir, sprintf("tis_atlas_%s.fst", key)))
  fst::write_fst(cls, file.path(dir, sprintf("tis_atlas_classes_%s.fst", key)))
  saveRDS(list(id = "tis_atlas", version = version, organism = organism, collection = "all_samples-Homo_sapiens"),
          file.path(dir, ".tis_atlas.manifest.rds"))
  invisible(design)
}

# QC columns of the quality filter for a toy design
sa_toy_qc <- function(design, register_bad = character(), low = character()) {
  data.table::data.table(Run = design$Run, study = design$study, grade = "B", register_bad = design$Run %in% register_bad,
                         best_frame_top = 0L, psites = ifelse(design$Run %in% low, 5e4, 2e6), INHIBITOR = design$inhibitor %||% "")
}
